//Import libraries
let fs = require("node:fs");
let path = require("node:path");
let hc = require("../../core/hollinger_core.js");

let WIDTH_5M = 4320;
let HEIGHT_5M = 2160;
let TOTAL_5M = WIDTH_5M*HEIGHT_5M;

/**
 * Returns the canonical 128 HYDE 3.5 signed calendar years (`-10000..2025`, `0 = 1 AD`).
 * @alias anthromes_B.getHydeYears
 *
 * @returns {Array<number>}
 */
function getHydeYears () {
  //Declare local instance variables.
  let out = [];

  //Function body
  for (let i = 0; i < 10; i++) out.push(-10000 + i*1000);
  for (let i = 0; i < 18; i++) out.push(i*100);
  for (let i = 0; i < 25; i++) out.push(1710 + i*10);
  for (let i = 0; i < 75; i++) out.push(1951 + i);

  //Return statement
  return out;
}

/**
 * Builds the HYDE 3.5 timestep interpolation mapping across all 219 Hollinger years.
 * @alias anthromes_B.buildHydeTimeMapping
 *
 * @param {Array<number>} arg0_hollinger_years
 * @param {Array<number>} arg1_hyde_years
 *
 * @returns {Array<Object>}
 */
function buildHydeTimeMapping (arg0_hollinger_years, arg1_hyde_years) {
  //Convert from parameters
  let hollinger_years = arg0_hollinger_years;
  let hyde_years = arg1_hyde_years;

  //Declare local instance variables.
  let hyde_idx = new Map();
  let mapping = [];

  for (let i = 0; i < hyde_years.length; i++) hyde_idx.set(hyde_years[i], i);

  //Function body
  for (let i = 0; i < hollinger_years.length; i++) {
    let y = hollinger_years[i];
    if (y > hyde_years[hyde_years.length - 1]) {
      let last_i = hyde_years.length - 1;
      mapping.push({ idx0: last_i, idx1: last_i, post_hyde: true, weight: 0.0, year: y });
    } else if (hyde_idx.has(y)) {
      let idx = hyde_idx.get(y);
      mapping.push({ idx0: idx, idx1: idx, weight: 0.0, year: y });
    } else {
      let pos = hyde_years.findIndex((hy) => hy >= y);
      if (pos <= 0) throw new Error(`Hollinger year ${y} outside HYDE range`);
      let i0 = pos - 1;
      let i1 = pos;
      let y0 = hyde_years[i0];
      let y1 = hyde_years[i1];
      mapping.push({ idx0: i0, idx1: i1, weight: (y - y0)/(y1 - y0), year: y });
    }
  }

  //Return statement
  return mapping;
}

/**
 * Builds dynamic biome masks, extended `pot_vill` mask, Hollinger/HYDE land-area coastline
 * nearest-neighbour index, GHSL coastal supplement, and 2025->2026 population growth multipliers.
 * @alias anthromes_B.main
 *
 * @returns {Promise<void>}
 */
async function main () {
  let t0 = Date.now();
  let cfg = hc.loadJson5("anthromes_config.json5");
  let paths = hc.resolvePaths("anthromes");
  let raw_dir = paths.raw_dir;
  let grids_dir = path.join(raw_dir, "supporting_5m_grids");
  let inter_dir = paths.intermediate_dir;
  let base_dir = paths.base_dir;
  let cls_cfg = cfg.classification;
  let src_cfg = cfg.sources;

  fs.mkdirSync(inter_dir, { recursive: true });

  //1. Extended pot_vill mask via Felzenszwalb-Huttenlocher EDT
  let potvill_img = await hc.readGeoTiff2D(path.join(grids_dir, "potvill20.tif"));
  let { lat: lat_1d, lon: lon_1d } = hc.getGridCoords(WIDTH_5M, HEIGHT_5M);
  let potvill_valid = new Uint8Array(TOTAL_5M);
  let potvill_bool = new Uint8Array(TOTAL_5M);
  let non_valid_mask = new Uint8Array(TOTAL_5M);

  for (let r = 0; r < HEIGHT_5M; r++) {
    let lat_v = lat_1d[r];
    let is_ant = lat_v <= -60.0;

    for (let c = 0; c < WIDTH_5M; c++) {
      let idx = r*WIDTH_5M + c;
      let lon_v = lon_1d[c];
      let raw_v = potvill_img.data[idx];
      let is_iceland = (lat_v >= 63.0 && lat_v <= 67.0 && lon_v >= -25.0 && lon_v <= -13.0);
      let is_greenland = (lat_v >= 59.0 && lon_v >= -74.0 && lon_v <= -11.0 && !is_iceland);

      let v_ok = (raw_v === 0 || raw_v === 1 || is_ant) ? 1 : 0;
      potvill_valid[idx] = v_ok;
      potvill_bool[idx] = (raw_v === 1 && !is_greenland && !is_ant) ? 1 : 0;
      non_valid_mask[idx] = v_ok ? 0 : 1;
    }
  }

  let { nn_col: pv_nc, nn_row: pv_nr } = hc.distanceTransformEDT(non_valid_mask, HEIGHT_5M, WIDTH_5M);
  let pot_vill = new Uint8Array(TOTAL_5M);

  for (let r = 0; r < HEIGHT_5M; r++) {
    let lat_v = lat_1d[r];
    let is_ant = lat_v <= -60.0;
    for (let c = 0; c < WIDTH_5M; c++) {
      let idx = r*WIDTH_5M + c;
      let lon_v = lon_1d[c];
      let is_iceland = (lat_v >= 63.0 && lat_v <= 67.0 && lon_v >= -25.0 && lon_v <= -13.0);
      let is_greenland = (lat_v >= 59.0 && lon_v >= -74.0 && lon_v <= -11.0 && !is_iceland);
      if (is_ant || is_greenland) continue;
      pot_vill[idx] = potvill_bool[pv_nr[idx]*WIDTH_5M + pv_nc[idx]];
    }
  }

  //2. potveg15 modern woodland/forest (1..8) and ice/barren (15)
  let potveg_img = await hc.readGeoTiff2D(path.join(grids_dir, "potveg15.tif"));
  let tree_set = new Set(cls_cfg.potveg15_tree_ids.map(Number));
  let ice_id = Number(cls_cfg.potveg15_ice_id);
  let potveg15_valid = new Uint8Array(TOTAL_5M);
  let potveg15_u8 = new Uint8Array(TOTAL_5M);
  let trees_base_modern = new Uint8Array(TOTAL_5M);
  let ice_barren_modern = new Uint8Array(TOTAL_5M);

  for (let i = 0; i < TOTAL_5M; i++) {
    let v = potveg_img.data[i];
    if (Number.isFinite(v) && v >= 1 && v <= 15) {
      let u = Math.trunc(v);
      potveg15_valid[i] = 1;
      potveg15_u8[i] = u;
      if (tree_set.has(u)) trees_base_modern[i] = 1;
      if (u === ice_id) ice_barren_modern[i] = 1;
    }
  }

  //3. Holdridge Life Zones modern anchor
  let anchor_year = Number(cls_cfg.biome_anchor_year);
  let ds_hlz = await hc.NetCDF4Writer.openRead(path.join(paths.exports_dir, "holdridge_lifezones.nc"));
  let hlz_years = Array.from(ds_hlz.getValue("time")).map(Number);
  let t_anchor = hlz_years.indexOf(anchor_year);
  if (t_anchor < 0) throw new Error(`Anchor year ${anchor_year} not in holdridge_lifezones.nc`);
  let hlz_modern = ds_hlz.getSlice("holdridge_lifezones", [[t_anchor, t_anchor + 1], [0, HEIGHT_5M], [0, WIDTH_5M]]);
  ds_hlz.close();

  let hlz_tree_set = new Set(cls_cfg.holdridge_tree_ids.map(Number));
  let trees_hlz_modern = new Uint8Array(TOTAL_5M);
  for (let i = 0; i < TOTAL_5M; i++) if (hlz_tree_set.has(hlz_modern[i])) trees_hlz_modern[i] = 1;

  //4. Hollinger modern baseline land area grid (2026) as coastline mask reference
  let la_ref = hc.decodeFloat32GeoPNG(path.join(base_dir, "landarea/3.rasters/land_area_2026.png")).data;
  let la_hyde = new Float32Array(TOTAL_5M);
  let non_land = new Uint8Array(TOTAL_5M);
  for (let i = 0; i < TOTAL_5M; i++) {
    let v = (la_ref[i] > 0) ? la_ref[i] : 0;
    la_hyde[i] = v;
    non_land[i] = (v <= 0) ? 1 : 0;
  }

  let { dist: hyde_dist_px, nn_col: nn_c_i32, nn_row: nn_r_i32 } = hc.distanceTransformEDT(non_land, HEIGHT_5M, WIDTH_5M);
  let hyde_nn_row = new Int16Array(TOTAL_5M);
  let hyde_nn_col = new Int16Array(TOTAL_5M);
  for (let i = 0; i < TOTAL_5M; i++) {
    hyde_nn_row[i] = nn_r_i32[i];
    hyde_nn_col[i] = nn_c_i32[i];
  }

  hc.writeNpz(path.join(inter_dir, "static_masks.npz"), {
    hyde_dist_px: { data: hyde_dist_px, shape: [HEIGHT_5M, WIDTH_5M] },
    hyde_nn_col: { data: hyde_nn_col, shape: [HEIGHT_5M, WIDTH_5M] },
    hyde_nn_row: { data: hyde_nn_row, shape: [HEIGHT_5M, WIDTH_5M] },
    ice_barren_modern: { data: ice_barren_modern, descr: "|b1", shape: [HEIGHT_5M, WIDTH_5M] },
    la_hyde: { data: la_hyde, shape: [HEIGHT_5M, WIDTH_5M] },
    pot_vill: { data: pot_vill, descr: "|b1", shape: [HEIGHT_5M, WIDTH_5M] },
    potveg15_raw: { data: potveg15_u8, shape: [HEIGHT_5M, WIDTH_5M] },
    potveg15_valid: { data: potveg15_valid, descr: "|b1", shape: [HEIGHT_5M, WIDTH_5M] },
    trees_base_modern: { data: trees_base_modern, descr: "|b1", shape: [HEIGHT_5M, WIDTH_5M] },
    trees_hlz_modern: { data: trees_hlz_modern, descr: "|b1", shape: [HEIGHT_5M, WIDTH_5M] }
  });

  //5. Save HYDE time mapping
  let hollinger_years = hc.getTimestepYears();
  let hyde_years = getHydeYears();
  let mapping = buildHydeTimeMapping(hollinger_years, hyde_years);
  fs.writeFileSync(path.join(inter_dir, "hyde_time_mapping.json"), JSON.stringify(mapping, null, 2), "utf8");

  //6. 2025->2026 multiplier grid from faostat_wdi_growth_multipliers.json + extended_iso.u16
  let gm_mult_path = path.join(base_dir, "landuse/2.intermediates/faostat_wdi_growth_multipliers.json");
  let ext_iso_path = path.join(base_dir, "landuse/2.intermediates/extended_iso.u16");
  if (fs.existsSync(gm_mult_path) && fs.existsSync(ext_iso_path)) {
    let gm_mult = JSON.parse(fs.readFileSync(gm_mult_path, "utf8"));
    let ext_buf = fs.readFileSync(ext_iso_path);
    let ext_iso = new Uint16Array(ext_buf.buffer, ext_buf.byteOffset, TOTAL_5M);
    let iso_mult_lut = new Float32Array(65536).fill(1.0);

    for (let rec of Object.values(gm_mult.countries || {})) {
      let iso_num = rec && rec.iso_num;
      let p_info = rec && rec.multipliers_2024_2026 && rec.multipliers_2024_2026.population;
      if (iso_num > 0 && iso_num < 65536 && p_info && p_info.has_signal && p_info.mult_2025_2026 != null)
        iso_mult_lut[iso_num] = Math.min(1.05, Math.max(0.95, Number(p_info.mult_2025_2026)));
    }

    let pop_mult = new Float32Array(TOTAL_5M);
    for (let i = 0; i < TOTAL_5M; i++) pop_mult[i] = iso_mult_lut[ext_iso[i]];
    hc.writeNpy(path.join(inter_dir, "pop_mult_2025_2026.npy"), pop_mult, [HEIGHT_5M, WIDTH_5M]);
  }

  console.log(`=== Step B complete in ${((Date.now() - t0)/1000).toFixed(1)}s ===`);
}

module.exports = {
  buildHydeTimeMapping: buildHydeTimeMapping,
  getHydeYears: getHydeYears,
  main: main
};

if (require.main === module) {
  main().catch((e) => {
    console.error("[anthromes/B_build_dynamic_biomes_and_masks] Failed:", e);
    process.exit(1);
  });
}
