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
let KM_PER_CELL_LAT = 111.195/12.0;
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
 * Computes monthly sea-level bias (`WorldClim - CCSM3_ref`, deg C) per latitude row over low-elevation land.
 * @alias climate_C1.buildCoastalSeaLevelBiasByRow
 *
 * @param {Float32Array} arg0_la_mod
 * @param {Float32Array} arg1_t_wc_5m
 * @param {Float32Array} arg2_z_wc_5m
 * @param {Float32Array} arg3_t_cc_ref_5m
 * @param {Float32Array} arg4_z_cc_ref_5m
 * @param {Float32Array} arg5_lat_5m
 * @param {number} arg6_lapse
 *
 * @returns {Array<Float32Array>}
 */
function buildCoastalSeaLevelBiasByRow (arg0_la_mod, arg1_t_wc_5m, arg2_z_wc_5m, arg3_t_cc_ref_5m, arg4_z_cc_ref_5m, arg5_lat_5m, arg6_lapse) {
  //Convert from parameters
  let la_mod = arg0_la_mod;
  let t_wc_5m = arg1_t_wc_5m;
  let z_wc_5m = arg2_z_wc_5m;
  let t_cc_ref_5m = arg3_t_cc_ref_5m;
  let z_cc_ref_5m = arg4_z_cc_ref_5m;
  let lat_5m = arg5_lat_5m;
  let lapse = arg6_lapse;

  //Declare local instance variables
  let band_centers = [];
  let n_bands = 36;
  let out = Array.from({ length: 12 }, () => new Float32Array(GRID_H));

  for (let b = 0; b < n_bands; b++) band_centers.push(87.5 - b*5.0);

  //Function body
  for (let mo = 0; mo < 12; mo++) {
    let band_samples = Array.from({ length: n_bands }, () => []);
    let m_off = mo*TOTAL_5M;

    for (let r = 0; r < GRID_H; r += 4) {
      let b_idx = Math.max(0, Math.min(n_bands - 1, Math.floor((90.0 - lat_5m[r])/5.0)));
      let row_off = r*GRID_W;
      for (let c = 0; c < GRID_W; c += 4) {
        let px = row_off + c;
        if (!(la_mod[px] > 0.0)) continue;
        let zv = z_wc_5m[px];
        if (zv < 0.0 || zv > 250.0) continue;
        let t_sl_wc = t_wc_5m[m_off + px] + lapse*zv;
        let t_sl_cc = t_cc_ref_5m[m_off + px] + lapse*z_cc_ref_5m[px];
        let diff = t_sl_wc - t_sl_cc;
        if (Number.isFinite(diff)) band_samples[b_idx].push(diff);
      }
    }

    let band_med = new Float32Array(n_bands);
    let band_valid = new Uint8Array(n_bands);
    for (let b = 0; b < n_bands; b++) {
      let arr = band_samples[b];
      if (arr.length > 0) {
        arr.sort((a, x) => a - x);
        let raw_med = arr[Math.trunc(arr.length/2)];
        band_med[b] = Math.max(0.5, Math.min(3.5, raw_med));
        band_valid[b] = 1;
      }
    }

    //Fill missing polar ocean bands by nearest valid band
    for (let b = 0; b < n_bands; b++) {
      if (band_valid[b]) continue;
      let best_val = 1.8;
      let best_d = 999;
      for (let k = 0; k < n_bands; k++) {
        if (band_valid[k] && Math.abs(k - b) < best_d) {
          best_d = Math.abs(k - b);
          best_val = band_med[k];
        }
      }
      band_med[b] = best_val;
    }

    //Smooth band medians across neighbours [0.25, 0.5, 0.25] and linearly interpolate per row
    let smoothed = new Float32Array(n_bands);
    for (let b = 0; b < n_bands; b++) {
      let bl = band_med[Math.max(0, b - 1)];
      let br = band_med[Math.min(n_bands - 1, b + 1)];
      smoothed[b] = 0.25*bl + 0.5*band_med[b] + 0.25*br;
    }

    let row_bias = out[mo];
    for (let r = 0; r < GRID_H; r++) {
      let la = lat_5m[r];
      if (la >= band_centers[0]) { row_bias[r] = smoothed[0]; continue; }
      if (la <= band_centers[n_bands - 1]) { row_bias[r] = smoothed[n_bands - 1]; continue; }
      let pos = (band_centers[0] - la)/5.0;
      let b0 = Math.max(0, Math.min(n_bands - 2, Math.floor(pos)));
      let f = pos - b0;
      row_bias[r] = (1.0 - f)*smoothed[b0] + f*smoothed[b0 + 1];
    }
  }

  //Return statement
  return out;
}


/**
 * Builds zonal-mean CRU anomalies relative to 1990 over land cells for post-1990 oceanic extrapolation.
 * @alias climate_C1.buildPost1990ZonalCruAnomalies
 *
 * @param {Object} arg0_cru
 * @param {Float32Array} arg1_la_1990
 * @param {Float32Array} arg2_lat_5m
 *
 * @returns {Map<number, { dt_by_row: Array<Float32Array>, rp_by_row: Array<Float32Array> }>}
 */
function buildPost1990ZonalCruAnomalies (arg0_cru, arg1_la_1990, arg2_lat_5m) {
  //Convert from parameters
  let cru = arg0_cru;
  let la_1990 = arg1_la_1990;
  let lat_5m = arg2_lat_5m;

  //Declare local instance variables
  let cru_lat = cru.lat.data;
  let cru_lon = cru.lon.data;
  let cru_yrs = Array.from(cru.years.data).map(Number);
  let idx_1990 = cru_yrs.indexOf(1990);
  let n_cru_lat = cru_lat.length;
  let n_cru_lon = cru_lon.length;
  let n_cru_sz = n_cru_lat*n_cru_lon;
  let result = new Map();

  //Guard clause
  if (idx_1990 === -1) return result;

  //Determine true land cells on CRU 0.5-deg grid from Hollinger 1990 land_area
  let cru_land = new Uint8Array(n_cru_sz);
  for (let cr = 0; cr < n_cru_lat; cr++) {
    let r5 = Math.max(0, Math.min(GRID_H - 1, Math.floor((90.0 - cru_lat[cr])/180.0*GRID_H)));
    for (let cc = 0; cc < n_cru_lon; cc++) {
      let c5 = Math.max(0, Math.min(GRID_W - 1, Math.floor((cru_lon[cc] + 180.0)/360.0*GRID_W)));
      if (la_1990[r5*GRID_W + c5] > 0.0) cru_land[cr*n_cru_lon + cc] = 1;
    }
  }

  let off_1990 = idx_1990*12*n_cru_sz;

  for (let yi = 0; yi < cru_yrs.length; yi++) {
    let y = cru_yrs[yi];
    if (y <= 1990) continue;

    let y_off = yi*12*n_cru_sz;
    let dt_by_row = Array.from({ length: 12 }, () => new Float32Array(GRID_H));
    let rp_by_row = Array.from({ length: 12 }, () => new Float32Array(GRID_H).fill(1.0));

    for (let mo = 0; mo < 12; mo++) {
      let m_off = mo*n_cru_sz;
      let dt_raw_lat = new Float32Array(n_cru_lat);
      let rp_raw_lat = new Float32Array(n_cru_lat).fill(1.0);
      let cnt_lat = new Int32Array(n_cru_lat);

      for (let cr = 0; cr < n_cru_lat; cr++) {
        let dt_sum = 0.0;
        let p_y_sum = 0.0;
        let p_0_sum = 0.0;
        let cnt = 0;
        let r0 = cr*n_cru_lon;
        for (let cc = 0; cc < n_cru_lon; cc++) {
          let px = r0 + cc;
          if (!cru_land[px]) continue;
          let tv0 = cru.T_clim.data[off_1990 + m_off + px];
          let tvy = cru.T_clim.data[y_off + m_off + px];
          let pv0 = cru.P_clim.data[off_1990 + m_off + px];
          let pvy = cru.P_clim.data[y_off + m_off + px];
          if (Number.isFinite(tv0) && Number.isFinite(tvy) && Number.isFinite(pv0) && Number.isFinite(pvy)) {
            dt_sum += (tvy - tv0);
            p_y_sum += Math.max(0.0, pvy);
            p_0_sum += Math.max(0.0, pv0);
            cnt++;
          }
        }
        if (cnt > 0) {
          dt_raw_lat[cr] = dt_sum/cnt;
          rp_raw_lat[cr] = (p_0_sum > 5.0*cnt) ? Math.min(1.15, Math.max(0.85, p_y_sum/p_0_sum)) : 1.0;
          cnt_lat[cr] = cnt;
        }
      }

      //Smooth across +/-5 deg window and map to 5-arcminute rows
      let dt_smooth = new Float32Array(n_cru_lat);
      let rp_smooth = new Float32Array(n_cru_lat).fill(1.0);
      for (let cr = 0; cr < n_cru_lat; cr++) {
        let wsum = 0;
        let dts = 0.0;
        let rps = 0.0;
        let cr0 = Math.max(0, cr - 10);
        let cr1 = Math.min(n_cru_lat - 1, cr + 10);
        for (let k = cr0; k <= cr1; k++) {
          let w = cnt_lat[k];
          if (w > 0) {
            dts += w*dt_raw_lat[k];
            rps += w*rp_raw_lat[k];
            wsum += w;
          }
        }
        if (wsum > 0) {
          dt_smooth[cr] = 0.72*(dts/wsum);
          rp_smooth[cr] = Math.min(1.15, Math.max(0.85, rps/wsum));
        }
      }

      let row_dt = dt_by_row[mo];
      let row_rp = rp_by_row[mo];
      for (let r = 0; r < GRID_H; r++) {
        let cr = Math.max(0, Math.min(n_cru_lat - 1, Math.floor((90.0 - lat_5m[r])/180.0*n_cru_lat)));
        row_dt[r] = dt_smooth[cr];
        row_rp[r] = rp_smooth[cr];
      }
    }

    result.set(y, { dt_by_row: dt_by_row, rp_by_row: rp_by_row });
  }

  //Return statement
  return result;
}


/**
 * Computes exact longitude-periodic metric Euclidean distance (`km`) and nearest land pixel index
 * for every grid cell using a 2D separable Felzenszwalb-Huttenlocher parabolic lower envelope
 * weighted by longitudinal `cos(lat)` metric spacing.
 * @alias climate_C1.computeMetricPeriodicCoastEDT
 *
 * @param {Float32Array|Uint8Array} arg0_la
 * @param {Float32Array} arg1_lat_5m
 * @param {number} arg2_limit_km
 * @param {number} arg3_min_cos_lat
 * @param {Object} arg4_scratch
 *
 * @returns {{ dist_km: Float32Array, nearest_land_px: Int32Array }}
 */
function computeMetricPeriodicCoastEDT (arg0_la, arg1_lat_5m, arg2_limit_km, arg3_min_cos_lat, arg4_scratch) {
  //Convert from parameters
  let la = arg0_la;
  let lat_5m = arg1_lat_5m;
  let limit_km = arg2_limit_km;
  let min_cos_lat = arg3_min_cos_lat;
  let scratch = arg4_scratch;

  //Declare local instance variables
  let d1_km2 = scratch.d1_km2;
  let dist_km = scratch.dist_km;
  let f_ext = scratch.f_ext;
  let g_sr = scratch.g_sr;
  let INF = 1e12;
  let nearest_land_px = scratch.nearest_land_px;
  let src_r = scratch.src_r;
  let sy = KM_PER_CELL_LAT;
  let sy2 = sy*sy;
  let v = scratch.edt_v;
  let z = scratch.edt_z;

  //Pass 1: exact 1D vertical distance squared (km^2) per column tracking nearest land row
  for (let c = 0; c < GRID_W; c++) {
    let last_land = -1;
    for (let r = 0; r < GRID_H; r++) {
      let idx = r*GRID_W + c;
      if (la[idx] !== 0) last_land = r;
      if (last_land >= 0) {
        let dr = r - last_land;
        d1_km2[idx] = dr*dr*sy2;
        src_r[idx] = last_land;
      } else {
        d1_km2[idx] = INF;
        src_r[idx] = -1;
      }
    }

    last_land = -1;
    for (let r = GRID_H - 1; r >= 0; r--) {
      let idx = r*GRID_W + c;
      if (la[idx] !== 0) last_land = r;
      if (last_land >= 0) {
        let dr = last_land - r;
        let d2 = dr*dr*sy2;
        if (d2 < d1_km2[idx]) {
          d1_km2[idx] = d2;
          src_r[idx] = last_land;
        }
      }
    }
  }

  //Pass 2: exact 1D longitude-periodic parabolic lower envelope per row in metric km^2
  for (let r = 0; r < GRID_H; r++) {
    let cos_lat = Math.max(min_cos_lat, Math.cos(lat_5m[r]*Math.PI/180.0));
    let inv_sx2 = 1.0/(sy2*cos_lat*cos_lat);
    let pad = Math.min(GRID_W >> 1, Math.ceil(limit_km/(sy*cos_lat)) + 2);
    let ext_w = GRID_W + 2*pad;
    let row_off = r*GRID_W;
    let sx2 = sy2*cos_lat*cos_lat;

    for (let q = 0; q < ext_w; q++) {
      let sc = q - pad;
      if (sc < 0) sc += GRID_W;
      else if (sc >= GRID_W) sc -= GRID_W;
      let idx = row_off + sc;
      let val = d1_km2[idx];
      f_ext[q] = (val < INF*0.5) ? val*inv_sx2 : INF;
      g_sr[q] = src_r[idx];
    }

    let k = -1;

    for (let q = 0; q < ext_w; q++) {
      let fq = f_ext[q];
      if (fq >= INF*0.5) continue;
      if (k < 0) {
        k = 0;
        v[0] = q;
        z[0] = -INF;
        z[1] = INF;
        continue;
      }
      let s = ((fq + q*q) - (f_ext[v[k]] + v[k]*v[k]))/(2*q - 2*v[k]);
      while (k > 0 && s <= z[k]) {
        k--;
        s = ((fq + q*q) - (f_ext[v[k]] + v[k]*v[k]))/(2*q - 2*v[k]);
      }
      k++;
      v[k] = q;
      z[k] = s;
      z[k + 1] = INF;
    }

    if (k < 0) {
      for (let c = 0; c < GRID_W; c++) {
        let out_idx = row_off + c;
        dist_km[out_idx] = 1e6;
        nearest_land_px[out_idx] = -1;
      }
      continue;
    }

    let kk = 0;
    for (let c = 0; c < GRID_W; c++) {
      let q_pos = c + pad;
      while (z[kk + 1] < q_pos) kk++;
      let best_q = v[kk];
      let dc = q_pos - best_q;
      let d2_col = dc*dc + f_ext[best_q];
      let out_idx = row_off + c;

      if (d2_col < INF*0.5 && g_sr[best_q] >= 0) {
        let nc = best_q - pad;
        if (nc < 0) nc += GRID_W;
        else if (nc >= GRID_W) nc -= GRID_W;
        dist_km[out_idx] = Math.sqrt(d2_col*sx2);
        nearest_land_px[out_idx] = g_sr[best_q]*GRID_W + nc;
      } else {
        dist_km[out_idx] = 1e6;
        nearest_land_px[out_idx] = -1;
      }
    }
  }

  //Return statement
  return { dist_km: dist_km, nearest_land_px: nearest_land_px };
}


/**
 * Blends land T/P organically offshore using longitude-periodic metric Euclidean distance,
 * DEM elevation / orographic barrier attenuation (preventing highland precipitation and steep
 * island microclimates from bleeding artificially over open sea), and sea-only isotropic
 * harmonic smoothing to eliminate Voronoi/diagonal creases while leaving every land pixel invariant.
 * @alias climate_C1.populateGlobalFieldsWithCoastBlend
 */
function populateGlobalFieldsWithCoastBlend (
  arg0_la,
  arg1_land_idx_list,
  arg2_t_land,
  arg3_p_land,
  arg4_wc_z_base,
  arg5_dz_res,
  arg6_lapse,
  arg7_t_ocean_m,
  arg8_p_ocean_m,
  arg9_t_full,
  arg10_p_full,
  arg11_scratch,
  arg12_lat_5m,
  arg13_blend_cfg
) {
  //Convert from parameters
  let la = arg0_la;
  let land_idx_list = arg1_land_idx_list;
  let t_land = arg2_t_land;
  let p_land = arg3_p_land;
  let wc_z_base = arg4_wc_z_base;
  let dz_res = arg5_dz_res;
  let lapse = arg6_lapse;
  let t_ocean_m = arg7_t_ocean_m;
  let p_ocean_m = arg8_p_ocean_m;
  let t_full = arg9_t_full;
  let p_full = arg10_p_full;
  let scratch = arg11_scratch;
  let lat_5m = arg12_lat_5m;
  let bcfg = arg13_blend_cfg ? arg13_blend_cfg : {};

  //Declare local instance variables
  let band_outer_km = 0.0;
  let band_px = [];
  let barrier_relief_weight = (bcfg.barrier_relief_weight !== undefined) ? Number(bcfg.barrier_relief_weight) : 0.65;
  let barrier_search_cells = (bcfg.barrier_search_cells !== undefined) ? Number(bcfg.barrier_search_cells) : 2;
  let coast_land_px = [];
  let coast_smooth_passes = (bcfg.coast_smooth_passes !== undefined) ? Number(bcfg.coast_smooth_passes) : 6;
  let cos_lat_row = scratch.cos_lat_row;
  let f_land_coast = scratch.f_land_coast;
  let island_mass_cells = (bcfg.island_mass_cells !== undefined) ? Number(bcfg.island_mass_cells) : 4;
  let island_mass_half_sat = (bcfg.island_mass_half_sat !== undefined) ? Number(bcfg.island_mass_half_sat) : 0.45;
  let land_pos_map = scratch.land_pos_map;
  let max_distance_km = (bcfg.max_distance_km !== undefined) ? Number(bcfg.max_distance_km) : 55.0;
  let max_island_temp_delta_c = (bcfg.max_island_temp_delta_c !== undefined) ? Number(bcfg.max_island_temp_delta_c) : 2.5;
  let min_cos_lat = (bcfg.min_cos_lat !== undefined) ? Number(bcfg.min_cos_lat) : 0.08;
  let n_land = land_idx_list.length;
  let p_coast_smooth = scratch.p_coast_smooth;
  let precip_oro_scale = (bcfg.precip_orographic_scale_m !== undefined) ? Number(bcfg.precip_orographic_scale_m) : 380.0;
  let r_eff_p = scratch.r_eff_p;
  let r_eff_t = scratch.r_eff_t;
  let smooth_tmp_p = scratch.smooth_tmp_p;
  let smooth_tmp_t = scratch.smooth_tmp_t;
  let t_csl_coast = scratch.t_csl_coast;
  let temp_oro_scale = (bcfg.temp_orographic_scale_m !== undefined) ? Number(bcfg.temp_orographic_scale_m) : 1100.0;
  let z_total = scratch.z_total;

  //Function body
  band_outer_km = max_distance_km + 18.0;
  land_pos_map.fill(-1);

  for (let r = 0; r < GRID_H; r++)
    cos_lat_row[r] = Math.max(min_cos_lat, Math.cos(lat_5m[r]*Math.PI/180.0));

  for (let li = 0; li < n_land; li++) {
    let px = land_idx_list[li];
    land_pos_map[px] = li;
    let zv = wc_z_base[px] + (dz_res ? dz_res[px] : 0.0);
    z_total[px] = (zv > 0.0) ? zv : 0.0;
  }

  //1. Compute exact longitude-periodic metric Euclidean coastal distance (km)
  let { dist_km, nearest_land_px } = computeMetricPeriodicCoastEDT(la, lat_5m, band_outer_km, min_cos_lat, scratch);

  //2. Collect active coastal sea band pixels and referenced coastal land pixels
  let coast_seen = scratch.coast_seen;
  coast_seen.fill(0);

  for (let p = 0; p < TOTAL_5M; p++) {
    if (la[p] !== 0) continue;
    let dk = dist_km[p];
    if (dk > 0.0 && dk <= band_outer_km) {
      band_px.push(p);
      let cpx = nearest_land_px[p];
      if (cpx >= 0 && coast_seen[cpx] === 0) {
        coast_seen[cpx] = 1;
        coast_land_px.push(cpx);
      }
    }
  }

  //3. Compute DEM elevation, backing mountain barrier height, and local landmass fraction per coastal land cell
  let mass_step_lat = Math.max(1, Math.round(island_mass_cells/2.0));
  for (let ci = 0; ci < coast_land_px.length; ci++) {
    let cpx = coast_land_px[ci];
    let r = (cpx/GRID_W) | 0;
    let c = cpx - r*GRID_W;
    let z_coast = z_total[cpx];
    let z_bar = z_coast;

    for (let dr = -barrier_search_cells; dr <= barrier_search_cells; dr++) {
      let rr = r + dr;
      if (rr < 0 || rr >= GRID_H) continue;
      let r_off = rr*GRID_W;
      for (let dc = -barrier_search_cells; dc <= barrier_search_cells; dc++) {
        let cc = c + dc;
        if (cc < 0) cc += GRID_W;
        else if (cc >= GRID_W) cc -= GRID_W;
        let nb = r_off + cc;
        if (la[nb] !== 0 && z_total[nb] > z_bar)
          z_bar = z_total[nb];
      }
    }

    //Sample a 5x5 metric-balanced stencil (~ +/-37 km) to distinguish continental coasts from small oceanic islands
    let c_step_lon = Math.max(1, Math.min(12, Math.round(mass_step_lat/Math.max(0.25, cos_lat_row[r]))));
    let land_hits = 0;
    let total_hits = 0;
    for (let sr = -2; sr <= 2; sr++) {
      let rr = r + sr*mass_step_lat;
      if (rr < 0 || rr >= GRID_H) continue;
      let r_off = rr*GRID_W;
      for (let sc = -2; sc <= 2; sc++) {
        let cc = c + sc*c_step_lon;
        if (cc < 0) cc += GRID_W;
        else if (cc >= GRID_W) cc -= GRID_W;
        total_hits++;
        if (la[r_off + cc] !== 0) land_hits++;
      }
    }

    let f_land = (total_hits > 0) ? (land_hits/total_hits) : 0.0;
    let mass_scale = Math.min(1.0, Math.sqrt(f_land/Math.max(0.05, island_mass_half_sat)));
    let z_eff_p = z_coast + barrier_relief_weight*Math.max(0.0, z_bar - z_coast);

    f_land_coast[cpx] = f_land;
    r_eff_p[cpx] = max_distance_km*mass_scale*Math.exp(-z_eff_p/precip_oro_scale);
    r_eff_t[cpx] = max_distance_km*mass_scale*Math.exp(-z_coast/temp_oro_scale);
  }

  //4. Assemble monthly global T/P fields (land invariant; metric Euclidean + DEM coastal blend + sea-band diffusion)
  let n_band = band_px.length;
  let n_coast = coast_land_px.length;

  for (let mo = 0; mo < 12; mo++) {
    let tl = t_land[mo];
    let pl = p_land[mo];
    let to_m = t_ocean_m.subarray(mo*TOTAL_5M, (mo + 1)*TOTAL_5M);
    let po_m = p_ocean_m.subarray(mo*TOTAL_5M, (mo + 1)*TOTAL_5M);
    let tf = t_full[mo];
    let pf = p_full[mo];

    //Fill baseline ocean globally and stamp invariant contemporaneous land pixels
    for (let p = 0; p < TOTAL_5M; p++) {
      if (la[p] !== 0) {
        let li = land_pos_map[p];
        tf[p] = tl[li];
        pf[p] = pl[li];
      } else {
        tf[p] = to_m[p];
        pf[p] = (po_m[p] > 0.0) ? po_m[p] : 0.0;
      }
    }

    //Compute elevation-weighted local coastal sea-level T and shoreline P for each coastal land pixel
    for (let ci = 0; ci < n_coast; ci++) {
      let cpx = coast_land_px[ci];
      let r = (cpx/GRID_W) | 0;
      let c = cpx - r*GRID_W;
      let p_sum = 0.0;
      let t_sum = 0.0;
      let w_sum = 0.0;

      for (let dr = -1; dr <= 1; dr++) {
        let rr = r + dr;
        if (rr < 0 || rr >= GRID_H) continue;
        let r_off = rr*GRID_W;
        for (let dc = -1; dc <= 1; dc++) {
          let cc = c + dc;
          if (cc < 0) cc += GRID_W;
          else if (cc >= GRID_W) cc -= GRID_W;
          let nb = r_off + cc;
          let li = land_pos_map[nb];
          if (li < 0) continue;
          let zn = z_total[nb];
          let wn = ((dr === 0 && dc === 0) ? 2.0 : 1.0)/(1.0 + zn/400.0);
          t_sum += wn*(tl[li] + lapse*zn);
          p_sum += wn*pl[li];
          w_sum += wn;
        }
      }

      if (w_sum > 0.0) {
        t_csl_coast[cpx] = t_sum/w_sum;
        p_coast_smooth[cpx] = Math.max(0.0, p_sum/w_sum);
      } else {
        let li = land_pos_map[cpx];
        t_csl_coast[cpx] = tl[li] + lapse*z_total[cpx];
        p_coast_smooth[cpx] = Math.max(0.0, pl[li]);
      }
    }

    //Initialise coastal sea band via smooth metric Euclidean cosine transition modulated by DEM & landmass
    for (let bi = 0; bi < n_band; bi++) {
      let p = band_px[bi];
      let cpx = nearest_land_px[p];
      if (cpx < 0) continue;

      let dk = dist_km[p];
      let ocean_t = to_m[p];
      let ocean_p = (po_m[p] > 0.0) ? po_m[p] : 0.0;
      let rp = r_eff_p[cpx];
      let rt = r_eff_t[cpx];

      if (rt > 1.5 && dk < rt) {
        let t_target = t_csl_coast[cpx];
        let fl = f_land_coast[cpx];
        if (fl < 0.25) {
          let island_damp = 1.0 - fl/0.25;
          let dt = t_target - ocean_t;
          let dt_cap = max_island_temp_delta_c*Math.tanh(dt/max_island_temp_delta_c);
          t_target = ocean_t + (1.0 - island_damp)*dt + island_damp*dt_cap;
        }
        let wt = 0.5*(1.0 - Math.cos(Math.PI*(dk/rt)));
        tf[p] = (1.0 - wt)*t_target + wt*ocean_t;
      }

      if (rp > 1.5 && dk < rp) {
        let wp = 0.5*(1.0 - Math.cos(Math.PI*(dk/rp)));
        pf[p] = Math.max(0.0, (1.0 - wp)*p_coast_smooth[cpx] + wp*ocean_p);
      }
    }

    //Run isotropic sea-only 9-point Gaussian diffusion strictly within the coastal sea apron to remove Voronoi/X-seams
    for (let pass = 0; pass < coast_smooth_passes; pass++) {
      for (let bi = 0; bi < n_band; bi++) {
        let p = band_px[bi];
        let r = (p/GRID_W) | 0;
        let c = p - r*GRID_W;
        let acc_p = 4.0*pf[p];
        let acc_t = 4.0*tf[p];
        let acc_w = 4.0;

        for (let dr = -1; dr <= 1; dr++) {
          let rr = r + dr;
          if (rr < 0 || rr >= GRID_H) continue;
          let r_off = rr*GRID_W;
          for (let dc = -1; dc <= 1; dc++) {
            if (dr === 0 && dc === 0) continue;
            let cc = c + dc;
            if (cc < 0) cc += GRID_W;
            else if (cc >= GRID_W) cc -= GRID_W;
            let nb = r_off + cc;
            if (la[nb] !== 0) continue;
            let w_nb = (dr === 0 || dc === 0) ? 2.0 : 1.0;
            acc_t += w_nb*tf[nb];
            acc_p += w_nb*pf[nb];
            acc_w += w_nb;
          }
        }

        smooth_tmp_t[bi] = acc_t/acc_w;
        smooth_tmp_p[bi] = acc_p/acc_w;
      }

      for (let bi = 0; bi < n_band; bi++) {
        let p = band_px[bi];
        tf[p] = smooth_tmp_t[bi];
        pf[p] = smooth_tmp_p[bi];
      }
    }
  }
}


/**
 * Exports continuous climate rasters (`temperature`, `precipitation`, and monthly/annual `PET` & `AET`
 * evapotranspiration in `mm/yr`) across all 219 Hollinger timesteps.
 * Temperature & precipitation are exported with global cover (land + sea); AET & PET remain strictly landbound.
 *
 * @param {Object} [arg0_options]
 *  @param {boolean} [arg0_options.force=false]
 *  @param {boolean} [arg0_options.force_tp=false]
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
  let force_tp = Boolean(options.force_tp);
  let from_year = (options.from_year !== undefined && options.from_year !== null) ? Number(options.from_year) : null;
  let only_years = (Array.isArray(options.only_years) && options.only_years.length > 0) ? new Set(options.only_years.map(Number)) : null;
  let paths = hc.resolvePaths("climate");
  let rasters_dir = paths.rasters_dir;
  let shard_idx = (options.shard_idx !== undefined && options.shard_idx !== null) ? Number(options.shard_idx) : null;
  let shard_total = (options.shard_total !== undefined && options.shard_total !== null) ? Number(options.shard_total) : null;
  let t_start = Date.now();
  let todo = [];
  let years = hc.getTimestepYears();

  let buildTpTargets = (arg0_y) => {
    let targets = [
      path.join(rasters_dir, "precipitation", `precipitation_annual_${arg0_y}.png`),
      path.join(rasters_dir, "temperature", `temperature_annual_${arg0_y}.png`),
    ];
    for (let mo = 0; mo < MONTH_KEYS.length; mo++) {
      let mk = MONTH_KEYS[mo];
      targets.push(path.join(rasters_dir, "precipitation", `precipitation_${mk}_${arg0_y}.png`));
      targets.push(path.join(rasters_dir, "temperature", `temperature_${mk}_${arg0_y}.png`));
    }
    return targets;
  };

  let buildEtTargets = (arg0_y) => {
    let targets = [];
    let metrics = ["aet", "pet"];
    for (let mi = 0; mi < metrics.length; mi++) {
      let metric = metrics[mi];
      targets.push(path.join(rasters_dir, "evapotranspiration", `evapotranspiration_${metric}_annual_${arg0_y}.png`));
      for (let mo = 0; mo < MONTH_KEYS.length; mo++) {
        let mk = MONTH_KEYS[mo];
        targets.push(path.join(rasters_dir, "evapotranspiration", `evapotranspiration_${metric}_${mk}_${arg0_y}.png`));
      }
    }
    return targets;
  };

  //Function body
  for (let ti = 0; ti < years.length; ti++) {
    let y = years[ti];
    if (only_years && !only_years.has(y)) continue;
    if (shard_total && shard_total > 1 && (ti % shard_total) !== shard_idx) continue;
    let in_range = (from_year !== null && y >= from_year);
    let tp_expected = buildTpTargets(y);
    let et_expected = buildEtTargets(y);
    let missing_tp = tp_expected.some((arg0_p) => !fs.existsSync(arg0_p) || fs.statSync(arg0_p).size <= 1000);
    let missing_et = et_expected.some((arg0_p) => !fs.existsSync(arg0_p) || fs.statSync(arg0_p).size <= 1000);
    if (force || force_tp || in_range || missing_tp || missing_et)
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
  let ti_1990 = years.indexOf(1990);
  let la_1990 = ds_la.getSlice("land_area", [[ti_1990, ti_1990 + 1], [0, GRID_H], [0, GRID_W]]);
  let t_cc_ref_5m = bilinearUpsamplePeriodic(ccsm.T_ref.data, 12, ccsm.lat.data, ccsm.lon.data, lat_5m, lon_5m);
  let z_cc_ref_5m = bilinearUpsamplePeriodic(ccsm.Z_ref.data, 1, ccsm.lat.data, ccsm.lon.data, lat_5m, lon_5m);
  let ocean_bt_by_row = buildCoastalSeaLevelBiasByRow(
    la_1990,
    wc.T_base_5m.data,
    wc.Z_base_5m.data,
    t_cc_ref_5m,
    z_cc_ref_5m,
    lat_5m,
    lapse
  );
  let post_1990_zonal_anom = buildPost1990ZonalCruAnomalies(cru, la_1990, lat_5m);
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

  let getCcsmOceanFields5m = (arg0_ci) => {
    let c_off = arg0_ci*12*n_ccsm_sz;
    let t_slice = ccsm_corr.T_clim.subarray(c_off, c_off + 12*n_ccsm_sz);
    let p_slice = ccsm_corr.P_clim.subarray(c_off, c_off + 12*n_ccsm_sz);
    let t_5m = bilinearUpsamplePeriodic(t_slice, 12, ccsm.lat.data, ccsm.lon.data, lat_5m, lon_5m);
    let p_5m = bilinearUpsamplePeriodic(p_slice, 12, ccsm.lat.data, ccsm.lon.data, lat_5m, lon_5m);
    for (let mo = 0; mo < 12; mo++) {
      let row_bias = ocean_bt_by_row[mo];
      let m_off = mo*TOTAL_5M;
      for (let r = 0; r < GRID_H; r++) {
        let bv = row_bias[r];
        let row_off = m_off + r*GRID_W;
        for (let c = 0; c < GRID_W; c++) t_5m[row_off + c] += bv;
      }
    }
    return { p_ocean_m: p_5m, t_ocean_m: t_5m };
  };

  let ci_1990 = ccsm_idx.get(1990);
  let ocean_1990_base = (ci_1990 !== undefined) ? getCcsmOceanFields5m(ci_1990) : null;

  console.log(`[C1_continuous] Exporting ${todo.length}/${years.length} timesteps (global T/P + landbound AET/PET)...`);

  try {
    let et_grid = new Float32Array(TOTAL_5M);
    let p_ann_full = new Float32Array(TOTAL_5M);
    let p_full = Array.from({ length: 12 }, () => new Float32Array(TOTAL_5M));
    let t_ann_full = new Float32Array(TOTAL_5M);
    let t_full = Array.from({ length: 12 }, () => new Float32Array(TOTAL_5M));
    let max_ext_w = GRID_W*2;
    let scratch = {
      coast_seen: new Uint8Array(TOTAL_5M),
      cos_lat_row: new Float32Array(GRID_H),
      d1_km2: new Float64Array(TOTAL_5M),
      dist_km: new Float32Array(TOTAL_5M),
      edt_v: new Int32Array(max_ext_w),
      edt_z: new Float64Array(max_ext_w + 1),
      f_ext: new Float64Array(max_ext_w),
      f_land_coast: new Float32Array(TOTAL_5M),
      g_sr: new Int32Array(max_ext_w),
      land_pos_map: new Int32Array(TOTAL_5M),
      nearest_land_px: new Int32Array(TOTAL_5M),
      p_coast_smooth: new Float32Array(TOTAL_5M),
      r_eff_p: new Float32Array(TOTAL_5M),
      r_eff_t: new Float32Array(TOTAL_5M),
      smooth_tmp_p: new Float32Array(TOTAL_5M),
      smooth_tmp_t: new Float32Array(TOTAL_5M),
      src_r: new Int32Array(TOTAL_5M),
      t_csl_coast: new Float32Array(TOTAL_5M),
      z_total: new Float32Array(TOTAL_5M),
    };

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
        let ann_p = path.join(rasters_dir, "evapotranspiration", `evapotranspiration_${arg0_m}_annual_${y}.png`);
        if (!fs.existsSync(ann_p) || fs.statSync(ann_p).size <= 1000)
          return true;
        return MONTH_KEYS.some((arg1_mk) => {
          let mp = path.join(rasters_dir, "evapotranspiration", `evapotranspiration_${arg0_m}_${arg1_mk}_${y}.png`);
          return !fs.existsSync(mp) || fs.statSync(mp).size <= 1000;
        });
      });
      let et_res = needs_et ? computeLandPetAndAet(t_land, p_land, land_idx_list, dl_m, 2.6) : null;

      //1. Global Temperature & Precipitation (land invariant + coastal blend + open ocean)
      let ocean_fields = null;
      if (y <= 1990 && ccsm_idx.has(y)) {
        ocean_fields = getCcsmOceanFields5m(ccsm_idx.get(y));
      } else if (ocean_1990_base) {
        let p_o = new Float32Array(ocean_1990_base.p_ocean_m);
        let t_o = new Float32Array(ocean_1990_base.t_ocean_m);
        let z_anom = post_1990_zonal_anom.get(y);
        if (z_anom) {
          for (let mo = 0; mo < 12; mo++) {
            let dt_r = z_anom.dt_by_row[mo];
            let rp_r = z_anom.rp_by_row[mo];
            let m_off = mo*TOTAL_5M;
            for (let r = 0; r < GRID_H; r++) {
              let dv = dt_r[r];
              let rv = rp_r[r];
              let r_off = m_off + r*GRID_W;
              for (let c = 0; c < GRID_W; c++) {
                t_o[r_off + c] += dv;
                p_o[r_off + c] *= rv;
              }
            }
          }
        }
        ocean_fields = { p_ocean_m: p_o, t_ocean_m: t_o };
      }

      populateGlobalFieldsWithCoastBlend(
        la,
        land_idx_list,
        t_land,
        p_land,
        wc.Z_base_5m.data,
        dz_res,
        lapse,
        ocean_fields.t_ocean_m,
        ocean_fields.p_ocean_m,
        t_full,
        p_full,
        scratch,
        lat_5m,
        cfg.coastal_blend
      );

      for (let p = 0; p < TOTAL_5M; p++) {
        let p_acc = 0.0;
        let t_acc = 0.0;
        for (let mo = 0; mo < 12; mo++) {
          t_acc += t_full[mo][p];
          p_acc += p_full[mo][p];
        }
        p_ann_full[p] = p_acc;
        t_ann_full[p] = t_acc/12.0;
      }

      let write_jobs = [];
      let should_write_tp = force || force_tp || (from_year !== null && y >= from_year);
      let queueEncodeFull = (arg0_out_path, arg1_full_arr, arg2_scale) => {
        if (!should_write_tp && fs.existsSync(arg0_out_path) && fs.statSync(arg0_out_path).size > 1000)
          return;
        let payload = arg1_full_arr;
        if (arg2_scale !== 1.0) {
          payload = new Float32Array(TOTAL_5M);
          for (let p = 0; p < TOTAL_5M; p++) payload[p] = arg1_full_arr[p]*arg2_scale;
        }
        write_jobs.push(
          hc.encodeFloat32GeoPNG(arg0_out_path, payload, {
            compression_level: 1,
            height: GRID_H,
            preserve_nan: false,
            width: GRID_W,
          })
        );
      };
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

      queueEncodeFull(
        path.join(rasters_dir, "precipitation", `precipitation_annual_${y}.png`),
        p_ann_full,
        1.0
      );
      queueEncodeFull(
        path.join(rasters_dir, "temperature", `temperature_annual_${y}.png`),
        t_ann_full,
        1.0
      );
      if (et_res) {
        queueEncode(
          path.join(rasters_dir, "evapotranspiration", `evapotranspiration_pet_annual_${y}.png`),
          et_res.pet_ann,
          1.0
        );
        queueEncode(
          path.join(rasters_dir, "evapotranspiration", `evapotranspiration_aet_annual_${y}.png`),
          et_res.aet_ann,
          1.0
        );
      }

      for (let mo = 0; mo < 12; mo++) {
        let mk = MONTH_KEYS[mo];
        let ann_scale = 365.0/DAYS_IN_MONTH[mo];
        queueEncodeFull(
          path.join(rasters_dir, "precipitation", `precipitation_${mk}_${y}.png`),
          p_full[mo],
          ann_scale
        );
        queueEncodeFull(
          path.join(rasters_dir, "temperature", `temperature_${mk}_${y}.png`),
          t_full[mo],
          1.0
        );
        if (et_res) {
          queueEncode(
            path.join(rasters_dir, "evapotranspiration", `evapotranspiration_pet_${mk}_${y}.png`),
            et_res.pet_m[mo],
            ann_scale
          );
          queueEncode(
            path.join(rasters_dir, "evapotranspiration", `evapotranspiration_aet_${mk}_${y}.png`),
            et_res.aet_m[mo],
            ann_scale
          );
        }
      }

      //Flush writes in bounded concurrent batches (respecting geopng_compute limits when sharded)
      let batch_sz = (shard_total && shard_total > 1) ? Math.max(2, Math.floor(16/shard_total)) : 16;
      for (let b = 0; b < write_jobs.length; b += batch_sz)
        await Promise.all(write_jobs.slice(b, b + batch_sz));

      if ((i + 1) % 10 === 0 || i === todo.length - 1)
        console.log(`[C1_continuous] Exported ${i + 1}/${todo.length} (year ${y}) in ${((Date.now() - t_start)/1000).toFixed(1)}s`);
    }
  } finally {
    ds_la.close();
  }

  console.log(`[C1_continuous] Complete in ${((Date.now() - t_start)/1000).toFixed(1)}s.`);
}

module.exports = {
  buildCoastalSeaLevelBiasByRow: buildCoastalSeaLevelBiasByRow,
  buildDaylengthByMonth: buildDaylengthByMonth,
  buildPost1990ZonalCruAnomalies: buildPost1990ZonalCruAnomalies,
  computeLandPetAndAet: computeLandPetAndAet,
  computeMetricPeriodicCoastEDT: computeMetricPeriodicCoastEDT,
  main: main,
  populateGlobalFieldsWithCoastBlend: populateGlobalFieldsWithCoastBlend,
};

if (require.main === module) {
  let force = process.argv.includes("--force");
  let force_tp = process.argv.includes("--force-tp");
  let shard_arg = process.argv.find((arg0_a) => arg0_a.startsWith("--shard="));
  let shard_idx = null;
  let shard_total = null;
  if (shard_arg) {
    let parts = shard_arg.slice(8).split("/").map(Number);
    if (parts.length === 2 && Number.isFinite(parts[0]) && Number.isFinite(parts[1]) && parts[1] > 1) {
      shard_idx = parts[0];
      shard_total = parts[1];
    }
  }
  let years_arg = process.argv.find((arg0_a) => arg0_a.startsWith("--years="));
  let only_years = years_arg ? years_arg.slice(8).split(",").map(Number).filter(Number.isFinite) : null;
  main({
    force: force,
    force_tp: force_tp,
    only_years: only_years,
    shard_idx: shard_idx,
    shard_total: shard_total
  }).catch((arg0_err) => {
    console.error("[C1_continuous] Failed:", arg0_err);
    process.exit(1);
  });
}
