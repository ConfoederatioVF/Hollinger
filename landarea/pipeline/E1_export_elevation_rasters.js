"use strict";

//Import libraries
let fs = require("node:fs");
let path = require("node:path");

let C_BuildPaleoGiaIce = require("./C_build_paleo_gia_ice.js");
let hc = require("../../core/hollinger_core.js");
let { bilinearUpsamplePeriodic } = require("../../climate/pipeline/B_extract_climatologies.js");
let { loadGlac1dElevation } = require("../../climate/pipeline/C_classify_climate.js");

let WIDTH_5M = 4320;
let HEIGHT_5M = 2160;
let TOTAL_5M = WIDTH_5M*HEIGHT_5M;

/**
 * Interpolates full GLAC-1D surface elevation anomaly (`HDC(t) - HDC(0ka)`) without zero-clamping
 * so submarine shelf emergence and continental ice-sheet thickness are both captured accurately.
 *
 * @param {number} arg0_year
 * @param {Float64Array} arg1_t_ka
 * @param {Float32Array} arg2_hdc
 * @param {Float32Array} arg3_hdc_modern
 *
 * @returns {Float32Array}
 */
function interpGlac1dSurfaceDz (arg0_year, arg1_t_ka, arg2_hdc, arg3_hdc_modern) {
  //Convert from parameters
  let year = arg0_year;
  let t_ka = arg1_t_ka;
  let hdc = arg2_hdc;
  let hdc_modern = arg3_hdc_modern;

  //Declare local instance variables
  let band_sz = hdc_modern.length;
  let idx = 0;
  let ka = 0.0;
  let out = new Float32Array(band_sz);

  //Guard clauses
  if (year >= 1950)
    return out;

  //Function body
  ka = Math.max(Number(t_ka[0]), Math.min(0.0, (Number(year) - 1950.0)/1000.0));
  while (idx < t_ka.length && t_ka[idx] < ka) idx++;

  if (idx <= 0) {
    for (let i = 0; i < band_sz; i++) out[i] = hdc[i] - hdc_modern[i];
  } else if (idx >= t_ka.length) {
    let off = (t_ka.length - 1)*band_sz;
    for (let i = 0; i < band_sz; i++) out[i] = hdc[off + i] - hdc_modern[i];
  } else {
    let off0 = (idx - 1)*band_sz;
    let off1 = idx*band_sz;
    let t0 = t_ka[idx - 1];
    let t1 = t_ka[idx];
    let w = (t1 > t0) ? (ka - t0)/(t1 - t0) : 0.0;

    for (let i = 0; i < band_sz; i++) {
      let hy = (1.0 - w)*hdc[off0 + i] + w*hdc[off1 + i];
      out[i] = hy - hdc_modern[i];
    }
  }

  //Return statement
  return out;
}


/**
 * Exports single canonical surface elevation GeoPNGs (`m` relative to contemporaneous sea level)
 * for all 219 Hollinger timesteps (`landarea/3.rasters/elevation_${year}.png`).
 *
 * @param {Object} [arg0_options]
 *  @param {boolean} [arg0_options.force=false]
 *
 * @returns {Promise<void>}
 */
async function main (arg0_options) {
  //Convert from parameters
  let options = arg0_options ? arg0_options : {};

  //Declare local instance variables
  let etopo_npz_path = path.resolve(
    __dirname,
    "../../../../3.data_transform/population_Substrata.viscount/config/carrying_capacity/_static_5m/etopo30s_5m_stats.npz"
  );
  let force = Boolean(options.force);
  let glac_nc_path = path.join(hc.resolvePaths("landarea").raw_dir, "TOPicemsk.GLACD26kN9894GE90227A6005GGrBgic.nc");
  let paths = hc.resolvePaths("landarea");
  let rasters_dir = paths.rasters_dir;
  let t_start = Date.now();
  let todo = [];
  let years = hc.getTimestepYears();

  //Guard clauses
  if (!fs.existsSync(etopo_npz_path))
    throw new Error(`Missing Viscount ETOPO 5m cache: ${etopo_npz_path}`);
  if (!fs.existsSync(glac_nc_path))
    throw new Error(`Missing GLAC-1D dataset: ${glac_nc_path}`);

  //Function body
  fs.mkdirSync(rasters_dir, { recursive: true });

  for (let i = 0; i < years.length; i++) {
    let y = years[i];
    let out_path = path.join(rasters_dir, `elevation_${y}.png`);
    if (force || !fs.existsSync(out_path))
      todo.push({ out_path: out_path, year: y });
  }

  if (todo.length === 0) {
    console.log(`[E1_elevation] All ${years.length} elevation GeoPNGs already present (--force to regenerate).`);
    return;
  }

  let { lat: lat_5m, lon: lon_5m } = hc.getGridCoords(WIDTH_5M, HEIGHT_5M);
  let etopo_npz = hc.readNpz(etopo_npz_path);
  let glac = await loadGlac1dElevation(glac_nc_path);
  let glac_band_sz = glac.lat.length*glac.lon.length;
  let glac_modern = glac.hdc.subarray((glac.t_ka.length - 1)*glac_band_sz);
  let z_mean_5m = etopo_npz.z_mean.data;

  console.log(`[E1_elevation] Exporting ${todo.length}/${years.length} elevation GeoPNGs...`);

  let batch_tasks = [];
  for (let i = 0; i < todo.length; i++) {
    let item = todo[i];
    let y = item.year;
    let elev = new Float32Array(TOTAL_5M);

    if (y >= 1950) {
      elev.set(z_mean_5m);
    } else {
      let dz_glac = interpGlac1dSurfaceDz(y, glac.t_ka, glac.hdc, glac_modern);
      let dz_5m = bilinearUpsamplePeriodic(dz_glac, 1, glac.lat, glac.lon, lat_5m, lon_5m);
      let eustatic_cal = C_BuildPaleoGiaIce.getCalibratedEustaticOffsetM(y);

      for (let p = 0; p < TOTAL_5M; p++)
        elev[p] = z_mean_5m[p] + dz_5m[p] + eustatic_cal;
    }

    batch_tasks.push(
      hc.encodeFloat32GeoPNG(item.out_path, elev, {
        compression_level: 2,
        height: HEIGHT_5M,
        preserve_nan: true,
        width: WIDTH_5M,
      })
    );

    if (batch_tasks.length >= 6) {
      await Promise.all(batch_tasks);
      batch_tasks = [];
    }
    if ((i + 1) % 30 === 0 || i === todo.length - 1)
      console.log(`[E1_elevation] Exported ${i + 1}/${todo.length} (year ${y})`);
  }

  if (batch_tasks.length > 0)
    await Promise.all(batch_tasks);

  console.log(`[E1_elevation] Done in ${((Date.now() - t_start)/1000).toFixed(1)}s.`);
}

module.exports = {
  interpGlac1dSurfaceDz: interpGlac1dSurfaceDz,
  main: main,
};

if (require.main === module) {
  let force = process.argv.includes("--force");
  main({ force: force }).catch((arg0_err) => {
    console.error("[E1_elevation] Failed:", arg0_err);
    process.exit(1);
  });
}
