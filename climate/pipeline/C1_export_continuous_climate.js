"use strict";

//Import libraries
let fs = require("node:fs");
let path = require("node:path");

let hc = require("../../core/hollinger_core.js");
let { bilinearUpsamplePeriodic } = require("./B_extract_climatologies.js");
let {
  applyBeyer2020AfricaIntegration,
  correctTraceHudsonBayArtifact,
  interpGlac1dDz,
  loadBeyer2020AfricaContext,
  loadGlac1dElevation,
} = require("./C_classify_climate.js");

let DAYS_IN_MONTH = [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31];
let GRID_H = 2160;
let GRID_W = 4320;
let MID_DOY = [15.5, 45.0, 74.5, 105.0, 135.5, 166.0, 196.5, 227.5, 258.0, 288.5, 319.0, 349.5];
let MONTH_KEYS = ["01", "02", "03", "04", "05", "06", "07", "08", "09", "10", "11", "12"];
let TOTAL_5M = GRID_W*GRID_H;

/**
 * Computes solar daylength rows (`hours/day`) per latitude row for all 12 months.
 *
 * @param {Float32Array} arg0_lat_5m
 *
 * @returns {Array<Float32Array>}
 */
function buildDaylengthByMonth (arg0_lat_5m) {
  //Convert from parameters
  let lat_5m = arg0_lat_5m;

  //Declare local instance variables
  let dl_m = [];

  //Function body
  for (let m = 0; m < 12; m++) {
    let decl = 0.4093*Math.sin(2.0*Math.PI*(284.0 + MID_DOY[m])/365.0);
    let row = new Float32Array(GRID_H);
    let td = Math.tan(decl);

    for (let r = 0; r < GRID_H; r++) {
      let tp = Math.max(-1.0, Math.min(1.0, -Math.tan(lat_5m[r]*Math.PI/180.0)*td));
      row[r] = (24.0/Math.PI)*Math.acos(tp);
    }
    dl_m.push(row);
  }

  //Return statement
  return dl_m;
}


/**
 * Computes Thornthwaite (1948) + Willmott et al. (1985) monthly PET (`mm/month`) and annual sum (`mm/yr`)
 * across land pixels, plus seasonal 2-year spin-up snowpack + Budyko-Fu (`omega=2,6`) monthly AET (`mm/month`)
 * and annual AET (`mm/yr`).
 *
 * @param {Array<Float32Array>} arg0_t_land
 * @param {Array<Float32Array>} arg1_p_land
 * @param {Array<number>} arg2_land_idx_list
 * @param {Array<Float32Array>} arg3_dl_m
 * @param {number} [arg4_omega=2.6]
 *
 * @returns {{ aet_ann: Float32Array, aet_m: Array<Float32Array>, pet_ann: Float32Array, pet_m: Array<Float32Array> }}
 */
function computeLandPetAndAet (arg0_t_land, arg1_p_land, arg2_land_idx_list, arg3_dl_m, arg4_omega) {
  //Convert from parameters
  let t_land = arg0_t_land;
  let p_land = arg1_p_land;
  let land_idx_list = arg2_land_idx_list;
  let dl_m = arg3_dl_m;
  let omega = (arg4_omega !== undefined) ? arg4_omega : 2.6;

  //Declare local instance variables
  let n_land = land_idx_list.length;
  let aet_ann = new Float32Array(n_land);
  let aet_m = Array.from({ length: 12 }, () => new Float32Array(n_land));
  let i_heat = new Float32Array(n_land);
  let pet_ann = new Float32Array(n_land);
  let pet_m = Array.from({ length: 12 }, () => new Float32Array(n_land));
  let row_of = new Int32Array(n_land);
  let swe = new Float32Array(n_land);

  //Function body
  for (let li = 0; li < n_land; li++)
    row_of[li] = (land_idx_list[li]/GRID_W) | 0;

  //1. Annual Thornthwaite heat index I
  for (let m = 0; m < 12; m++) {
    let tm = t_land[m];
    for (let li = 0; li < n_land; li++) {
      let tp = (tm[li] > 0.0) ? tm[li] : 0.0;
      if (tp > 0.0)
        i_heat[li] += (tp/5.0)**1.514;
    }
  }

  //2. Monthly & annual Thornthwaite-Willmott PET (mm/month; annual sum mm/yr)
  for (let m = 0; m < 12; m++) {
    let d_mul = DAYS_IN_MONTH[m]/30.0;
    let dl_row = dl_m[m];
    let pm = pet_m[m];
    let tm = t_land[m];

    for (let li = 0; li < n_land; li++) {
      let t = tm[li];
      if (t <= 0.0)
        continue;
      let corr = (dl_row[row_of[li]]/12.0)*d_mul;
      let isafe = Math.max(i_heat[li], 1e-3);
      let a_exp = 6.75e-7*(isafe**3) - 7.71e-5*(isafe**2) + 1.792e-2*isafe + 0.49239;
      let pu = (t < 26.5) ? (16.0*((10.0*t/isafe)**a_exp)) : (-415.85 + 32.24*t - 0.43*(t*t));
      let pv = Math.max(0.0, pu)*corr;
      pm[li] = pv;
      pet_ann[li] += pv;
    }
  }

  //3. 2-year seasonal spin-up snowpack + Budyko-Fu monthly & annual AET (0 <= AET <= PET)
  for (let yr_it = 0; yr_it < 2; yr_it++) {
    if (yr_it === 1)
      aet_ann.fill(0.0);

    for (let m = 0; m < 12; m++) {
      let aetm = aet_m[m];
      let petm = pet_m[m];
      let pm = p_land[m];
      let tm = t_land[m];

      for (let li = 0; li < n_land; li++) {
        let p = pm[li];
        let t = tm[li];
        let mc = Math.max(0.0, Math.min(1.0, (t + 1.0)/5.0));
        let p_rain = (t > 0.0) ? p : 0.0;
        let p_snow = (t <= 0.0) ? p : 0.0;
        swe[li] += p_snow;
        let melt = swe[li]*mc;
        swe[li] -= melt;
        let wm = p_rain + melt;
        let aet_val = 0.0;

        if (wm > 0.0 && petm[li] > 0.0) {
          let phi = petm[li]/Math.max(1.0, wm);
          aet_val = wm*(1.0 + phi - ((1.0 + (phi**omega))**(1.0/omega)));
          aet_val = Math.max(0.0, Math.min(petm[li], aet_val));
        }
        if (yr_it === 1) {
          aetm[li] = aet_val;
          aet_ann[li] += aet_val;
        }
      }
    }
  }

  //Return statement
  return {
    aet_ann: aet_ann,
    aet_m: aet_m,
    pet_ann: pet_ann,
    pet_m: pet_m,
  };
}


/**
 * Exports continuous climate rasters (`temperature`, `precipitation`, and monthly/annual `PET` & `AET`
 * evapotranspiration in `mm/yr`) across all 219 Hollinger timesteps.
 *
 * @param {Object} [arg0_options]
 *  @param {boolean} [arg0_options.force=false]
 *  @param {number} [arg0_options.from_year=null]
 *
 * @returns {Promise<void>}
 */
async function main (arg0_options) {
  //Convert from parameters
  let options = arg0_options ? arg0_options : {};

  //Declare local instance variables
  let cfg = hc.loadJson5("climate_config.json5");
  let force = Boolean(options.force);
  let from_year = (options.from_year !== undefined && options.from_year !== null) ? Number(options.from_year) : null;
  let paths = hc.resolvePaths("climate");
  let rasters_dir = paths.rasters_dir;
  let t_start = Date.now();
  let todo = [];
  let years = hc.getTimestepYears();

  let buildOutputTargets = (arg0_y) => {
    let targets = [
      path.join(rasters_dir, `temperature_${arg0_y}.png`),
      path.join(rasters_dir, `precipitation_${arg0_y}.png`),
      path.join(rasters_dir, "precipitation", "annual", `precipitation_annual_${arg0_y}.png`),
      path.join(rasters_dir, "temperature", "annual", `temperature_annual_${arg0_y}.png`),
    ];
    for (let mo = 0; mo < MONTH_KEYS.length; mo++) {
      let mk = MONTH_KEYS[mo];
      targets.push(path.join(rasters_dir, "precipitation", mk, `precipitation_${mk}_${arg0_y}.png`));
      targets.push(path.join(rasters_dir, "temperature", mk, `temperature_${mk}_${arg0_y}.png`));
    }
    let metrics = ["aet", "pet"];
    for (let mi = 0; mi < metrics.length; mi++) {
      let metric = metrics[mi];
      targets.push(path.join(rasters_dir, "evapotranspiration", metric, "annual", `evapotranspiration_${metric}_annual_${arg0_y}.png`));
      for (let mo = 0; mo < MONTH_KEYS.length; mo++) {
        let mk = MONTH_KEYS[mo];
        targets.push(path.join(rasters_dir, "evapotranspiration", metric, mk, `evapotranspiration_${metric}_${mk}_${arg0_y}.png`));
      }
    }
    return targets;
  };

  //Function body
  for (let ti = 0; ti < years.length; ti++) {
    let y = years[ti];
    let in_range = (from_year !== null && y >= from_year);
    let expected = buildOutputTargets(y);
    let missing = expected.some((arg0_p) => !fs.existsSync(arg0_p) || fs.statSync(arg0_p).size <= 1000);
    if (force || in_range || missing)
      todo.push([ti, y]);
  }

  if (todo.length === 0) {
    console.log(`[C1_continuous] All ${years.length} continuous climate timesteps already present (--force to recompute).`);
    return;
  }

  let { lat: lat_5m, lon: lon_5m } = hc.getGridCoords(GRID_W, GRID_H);
  let dl_m = buildDaylengthByMonth(lat_5m);
  let ds_la = await hc.NetCDF4Writer.openRead(path.join(paths.exports_dir, "landarea.nc"));
  let inter_dir = paths.intermediate_dir;
  let wc = hc.readNpz(path.join(inter_dir, "worldclim_base_5m.npz"));
  let ccsm = hc.readNpz(path.join(inter_dir, "ccsm3_climatologies.npz"));
  let cru = hc.readNpz(path.join(inter_dir, "cru_climatologies.npz"));
  let glac = await loadGlac1dElevation(path.join(paths.base_dir, "landarea/1.raw_data/TOPicemsk.GLACD26kN9894GE90227A6005GGrBgic.nc"));
  let beyer = loadBeyer2020AfricaContext(cfg, inter_dir, lat_5m, lon_5m);

  let ds_cfg = cfg.downscaling;
  let ant_cut = Number(ds_cfg.antarctica_lat_cutoff);
  let lapse = Number(ds_cfg.lapse_rate_c_per_m);
  let p_floor = Number(ds_cfg.precip_floor_mm_month);
  let r_max = Number(ds_cfg.precip_ratio_max);
  let r_min = Number(ds_cfg.precip_ratio_min);
  let splice_end = Number(ds_cfg.cru_splice_end);
  let splice_start = Number(ds_cfg.cru_splice_start);

  let ant_row_mask = new Uint8Array(TOTAL_5M);
  for (let r = 0; r < GRID_H; r++) {
    if (lat_5m[r] < ant_cut)
      ant_row_mask.fill(1, r*GRID_W, (r + 1)*GRID_W);
  }

  let ccsm_corr = correctTraceHudsonBayArtifact(
    ccsm.years.data,
    ccsm.lat.data,
    ccsm.lon.data,
    ccsm.T_clim.data,
    ccsm.P_clim.data,
    ccsm.Z_clim.data
  );
  let ccsm_idx = new Map(Array.from(ccsm.years.data).map((y, idx) => [Number(y), idx]));
  let cru_idx = new Map(Array.from(cru.years.data).map((y, idx) => [Number(y), idx]));
  let glac_band_sz = glac.lat.length*glac.lon.length;
  let glac_modern = glac.hdc.subarray((glac.t_ka.length - 1)*glac_band_sz);
  let n_ccsm_sz = ccsm.lat.data.length*ccsm.lon.data.length;
  let n_cru_sz = cru.lat.data.length*cru.lon.data.length;

  let dt_sp_r = new Float32Array(12*n_cru_sz);
  let rp_sp_r = new Float32Array(12*n_cru_sz);
  for (let k = 0; k < 12*n_cru_sz; k++) {
    dt_sp_r[k] = cru.T_ref_60_90.data[k] - cru.T_ref_70_00.data[k];
    rp_sp_r[k] = Math.min(r_max, Math.max(r_min, cru.P_ref_60_90.data[k]/Math.max(cru.P_ref_70_00.data[k], p_floor)));
  }
  let dt_splice_5m = bilinearUpsamplePeriodic(dt_sp_r, 12, cru.lat.data, cru.lon.data, lat_5m, lon_5m);
  let rp_splice_5m = bilinearUpsamplePeriodic(rp_sp_r, 12, cru.lat.data, cru.lon.data, lat_5m, lon_5m);
  for (let mo = 0; mo < 12; mo++) {
    let m_off = mo*TOTAL_5M;
    for (let p = 0; p < TOTAL_5M; p++) {
      if (ant_row_mask[p]) {
        dt_splice_5m[m_off + p] = 0.0;
        rp_splice_5m[m_off + p] = 1.0;
      }
    }
  }

  let getCcsmAnom5m = (arg0_ci) => {
    let c_off = arg0_ci*12*n_ccsm_sz;
    let dt_c = new Float32Array(12*n_ccsm_sz);
    let rp_c = new Float32Array(12*n_ccsm_sz);
    for (let k = 0; k < 12*n_ccsm_sz; k++) {
      dt_c[k] = ccsm_corr.T_clim[c_off + k] - ccsm.T_ref.data[k];
      rp_c[k] = Math.min(r_max, Math.max(r_min, ccsm_corr.P_clim[c_off + k]/Math.max(ccsm.P_ref.data[k], p_floor)));
    }
    return {
      dt: bilinearUpsamplePeriodic(dt_c, 12, ccsm.lat.data, ccsm.lon.data, lat_5m, lon_5m),
      rp: bilinearUpsamplePeriodic(rp_c, 12, ccsm.lat.data, ccsm.lon.data, lat_5m, lon_5m),
    };
  };

  let getCruAnom5m = (arg0_ri) => {
    let dt_r = new Float32Array(12*n_cru_sz);
    let r_off = arg0_ri*12*n_cru_sz;
    let rp_r = new Float32Array(12*n_cru_sz);
    for (let k = 0; k < 12*n_cru_sz; k++) {
      dt_r[k] = cru.T_clim.data[r_off + k] - cru.T_ref_70_00.data[k];
      rp_r[k] = Math.min(r_max, Math.max(r_min, cru.P_clim.data[r_off + k]/Math.max(cru.P_ref_70_00.data[k], p_floor)));
    }
    return {
      dt: bilinearUpsamplePeriodic(dt_r, 12, cru.lat.data, cru.lon.data, lat_5m, lon_5m),
      rp: bilinearUpsamplePeriodic(rp_r, 12, cru.lat.data, cru.lon.data, lat_5m, lon_5m),
    };
  };

  console.log(`[C1_continuous] Exporting ${todo.length}/${years.length} timesteps (T, P, AET & PET monthly+annual)...`);

  try {
    let temp_grid = new Float32Array(TOTAL_5M);
    let precip_grid = new Float32Array(TOTAL_5M);
    let et_grid = new Float32Array(TOTAL_5M);

    for (let i = 0; i < todo.length; i++) {
      let [ti, y] = todo[i];
      let la = ds_la.getSlice("land_area", [[ti, ti + 1], [0, GRID_H], [0, GRID_W]]);
      let land_idx_list = [];
      for (let p = 0; p < TOTAL_5M; p++)
        if (la[p] !== 0) land_idx_list.push(p);

      let n_land = land_idx_list.length;
      let t_land = Array.from({ length: 12 }, () => new Float32Array(n_land));
      let p_land = Array.from({ length: 12 }, () => new Float32Array(n_land));

      let dt_5m, rp_5m;
      if (y < splice_start) {
        let { dt, rp } = getCcsmAnom5m(ccsm_idx.get(y));
        for (let k = 0; k < 12*TOTAL_5M; k++) {
          dt[k] += dt_splice_5m[k];
          rp[k] = Math.min(r_max, Math.max(r_min, rp[k]*rp_splice_5m[k]));
        }
        dt_5m = dt;
        rp_5m = rp;
      } else if (y <= splice_end) {
        let ca = getCcsmAnom5m(ccsm_idx.get(y));
        let cr = getCruAnom5m(cru_idx.get(y));
        let w = (y - splice_start)/(splice_end - splice_start);
        let omw = 1.0 - w;
        dt_5m = new Float32Array(12*TOTAL_5M);
        rp_5m = new Float32Array(12*TOTAL_5M);
        for (let mo = 0; mo < 12; mo++) {
          let m_off = mo*TOTAL_5M;
          for (let p = 0; p < TOTAL_5M; p++) {
            let k = m_off + p;
            let dt_anc = ca.dt[k] + dt_splice_5m[k];
            let rp_anc = Math.min(r_max, Math.max(r_min, ca.rp[k]*rp_splice_5m[k]));
            dt_5m[k] = ant_row_mask[p] ? dt_anc : (omw*dt_anc + w*cr.dt[k]);
            rp_5m[k] = ant_row_mask[p] ? rp_anc : (omw*rp_anc + w*cr.rp[k]);
          }
        }
      } else {
        let ca = getCcsmAnom5m(ccsm_idx.get(Math.min(y, 1990)));
        let cr = getCruAnom5m(cru_idx.get(y));
        dt_5m = cr.dt;
        rp_5m = cr.rp;
        for (let mo = 0; mo < 12; mo++) {
          let m_off = mo*TOTAL_5M;
          for (let p = 0; p < TOTAL_5M; p++) {
            if (ant_row_mask[p]) {
              dt_5m[m_off + p] = ca.dt[m_off + p];
              rp_5m[m_off + p] = ca.rp[m_off + p];
            }
          }
        }
      }

      let dz_res = null;
      if (y < 1950) {
        let ci_z = ccsm_idx.get(y);
        let dz_c = new Float32Array(n_ccsm_sz);
        let z_off = ci_z*n_ccsm_sz;
        for (let p = 0; p < n_ccsm_sz; p++) dz_c[p] = ccsm_corr.Z_clim[z_off + p] - ccsm.Z_ref.data[p];
        let dz_ccsm_5m = bilinearUpsamplePeriodic(dz_c, 1, ccsm.lat.data, ccsm.lon.data, lat_5m, lon_5m);
        let dz_glac = interpGlac1dDz(y, glac.t_ka, glac.hdc, glac_modern);
        let dz_glac_5m = bilinearUpsamplePeriodic(dz_glac, 1, glac.lat, glac.lon, lat_5m, lon_5m);
        dz_res = new Float32Array(TOTAL_5M);
        for (let p = 0; p < TOTAL_5M; p++) dz_res[p] = dz_glac_5m[p] - dz_ccsm_5m[p];
      }

      for (let mo = 0; mo < 12; mo++) {
        let m_off = mo*TOTAL_5M;
        for (let li = 0; li < n_land; li++) {
          let px = land_idx_list[li];
          let tv = wc.T_base_5m.data[m_off + px] + dt_5m[m_off + px];
          if (dz_res) tv -= lapse*dz_res[px];
          t_land[mo][li] = tv;
          p_land[mo][li] = Math.max(0.0, wc.P_base_5m.data[m_off + px]*rp_5m[m_off + px]);
        }
      }
      if (beyer && y < Number(cfg.beyer2020_africa_integration.end_year_cutoff))
        applyBeyer2020AfricaIntegration(y, t_land, p_land, land_idx_list, wc, beyer, cfg);

      let needs_et = force || ["aet", "pet"].some((arg0_m) => {
        let ann_p = path.join(rasters_dir, "evapotranspiration", arg0_m, "annual", `evapotranspiration_${arg0_m}_annual_${y}.png`);
        if (!fs.existsSync(ann_p) || fs.statSync(ann_p).size <= 1000)
          return true;
        return MONTH_KEYS.some((arg1_mk) => {
          let mp = path.join(rasters_dir, "evapotranspiration", arg0_m, arg1_mk, `evapotranspiration_${arg0_m}_${arg1_mk}_${y}.png`);
          return !fs.existsSync(mp) || fs.statSync(mp).size <= 1000;
        });
      });
      let et_res = needs_et ? computeLandPetAndAet(t_land, p_land, land_idx_list, dl_m, 2.6) : null;

      //1. Temperature & Precipitation (ocean = NaN)
      let precip_ann = new Float32Array(n_land);
      let temp_ann = new Float32Array(n_land);
      temp_grid.fill(Number.NaN);
      precip_grid.fill(Number.NaN);
      for (let li = 0; li < n_land; li++) {
        let p_acc = 0.0;
        let px = land_idx_list[li];
        let t_acc = 0.0;
        for (let mo = 0; mo < 12; mo++) {
          t_acc += t_land[mo][li];
          p_acc += p_land[mo][li];
        }
        let t_mean = t_acc/12.0;
        precip_ann[li] = p_acc;
        temp_ann[li] = t_mean;
        temp_grid[px] = t_mean;
        precip_grid[px] = p_acc;
      }

      let write_jobs = [];
      let queueEncode = (arg0_out_path, arg1_land_arr, arg2_scale) => {
        if (!force && fs.existsSync(arg0_out_path) && fs.statSync(arg0_out_path).size > 1000)
          return;
        et_grid.fill(Number.NaN);
        for (let li = 0; li < n_land; li++)
          et_grid[land_idx_list[li]] = arg1_land_arr[li]*arg2_scale;
        let snapshot = new Float32Array(et_grid);
        write_jobs.push(
          hc.encodeFloat32GeoPNG(arg0_out_path, snapshot, {
            compression_level: 1,
            height: GRID_H,
            preserve_nan: true,
            width: GRID_W,
          })
        );
      };

      let flat_t_path = path.join(rasters_dir, `temperature_${y}.png`);
      let flat_p_path = path.join(rasters_dir, `precipitation_${y}.png`);
      if (force || !fs.existsSync(flat_t_path) || fs.statSync(flat_t_path).size <= 1000) {
        write_jobs.push(
          hc.encodeFloat32GeoPNG(flat_t_path, new Float32Array(temp_grid), {
            compression_level: 1,
            height: GRID_H,
            preserve_nan: true,
            width: GRID_W,
          })
        );
      }
      if (force || !fs.existsSync(flat_p_path) || fs.statSync(flat_p_path).size <= 1000) {
        write_jobs.push(
          hc.encodeFloat32GeoPNG(flat_p_path, new Float32Array(precip_grid), {
            compression_level: 1,
            height: GRID_H,
            preserve_nan: true,
            width: GRID_W,
          })
        );
      }

      queueEncode(
        path.join(rasters_dir, "precipitation", "annual", `precipitation_annual_${y}.png`),
        precip_ann,
        1.0
      );
      queueEncode(
        path.join(rasters_dir, "temperature", "annual", `temperature_annual_${y}.png`),
        temp_ann,
        1.0
      );
      if (et_res) {
        queueEncode(
          path.join(rasters_dir, "evapotranspiration", "pet", "annual", `evapotranspiration_pet_annual_${y}.png`),
          et_res.pet_ann,
          1.0
        );
        queueEncode(
          path.join(rasters_dir, "evapotranspiration", "aet", "annual", `evapotranspiration_aet_annual_${y}.png`),
          et_res.aet_ann,
          1.0
        );
      }

      for (let mo = 0; mo < 12; mo++) {
        let mk = MONTH_KEYS[mo];
        let ann_scale = 365.0/DAYS_IN_MONTH[mo];
        queueEncode(
          path.join(rasters_dir, "precipitation", mk, `precipitation_${mk}_${y}.png`),
          p_land[mo],
          ann_scale
        );
        queueEncode(
          path.join(rasters_dir, "temperature", mk, `temperature_${mk}_${y}.png`),
          t_land[mo],
          1.0
        );
        if (et_res) {
          queueEncode(
            path.join(rasters_dir, "evapotranspiration", "pet", mk, `evapotranspiration_pet_${mk}_${y}.png`),
            et_res.pet_m[mo],
            ann_scale
          );
          queueEncode(
            path.join(rasters_dir, "evapotranspiration", "aet", mk, `evapotranspiration_aet_${mk}_${y}.png`),
            et_res.aet_m[mo],
            ann_scale
          );
        }
      }

      //Flush writes in batches of 16 concurrent sharp PNG encoders
      for (let b = 0; b < write_jobs.length; b += 16)
        await Promise.all(write_jobs.slice(b, b + 16));

      if ((i + 1) % 10 === 0 || i === todo.length - 1)
        console.log(`[C1_continuous] Exported ${i + 1}/${todo.length} (year ${y}) in ${((Date.now() - t_start)/1000).toFixed(1)}s`);
    }
  } finally {
    ds_la.close();
  }

  console.log(`[C1_continuous] Complete in ${((Date.now() - t_start)/1000).toFixed(1)}s.`);
}

module.exports = {
  buildDaylengthByMonth: buildDaylengthByMonth,
  computeLandPetAndAet: computeLandPetAndAet,
  main: main,
};

if (require.main === module) {
  let force = process.argv.includes("--force");
  main({ force: force }).catch((arg0_err) => {
    console.error("[C1_continuous] Failed:", arg0_err);
    process.exit(1);
  });
}
