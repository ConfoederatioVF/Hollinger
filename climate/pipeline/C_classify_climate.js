//Import libraries
let fs = require("node:fs");
let path = require("node:path");
let hc = require("../../core/hollinger_core.js");
let { bilinearUpsamplePeriodic } = require("./B_extract_climatologies.js");

let WIDTH_5M = 4320;
let HEIGHT_5M = 2160;
let TOTAL_5M = WIDTH_5M*HEIGHT_5M;

/**
 * Loads GLAC-1D HDC elevation (`masl`) oriented N->S and wrapped to `[-180, 180)`.
 * @alias climate_C.loadGlac1dElevation
 *
 * @param {string} arg0_glac_nc
 *
 * @returns {Promise<{ hdc: Float32Array, lat: Float32Array, lon: Float32Array, t_ka: Float64Array }>}
 */
async function loadGlac1dElevation (arg0_glac_nc) {
  let h = await hc.NetCDF4Writer.openRead(arg0_glac_nc);
  try {
    let t_ka = Float64Array.from(h.getValue("T122KP11"));
    let raw_lat = Array.from(h.getValue("YLATGLOBP5")).map(Number);
    let raw_lon = Array.from(h.getValue("XLONGLOB1")).map(Number);
    let hdc_raw = h.getValue("HDC");

    let nt = t_ka.length;
    let nlat = raw_lat.length;
    let nlon = raw_lon.length;
    let flip_lat = raw_lat[0] < raw_lat[nlat - 1];
    let lat = Float32Array.from(flip_lat ? raw_lat.slice().reverse() : raw_lat);
    let lon_w = raw_lon.map((v) => (v >= 180.0 ? v - 360.0 : v));
    let lon_order = lon_w.map((v, i) => [v, i]).sort((a, b) => a[0] - b[0]).map((p) => p[1]);
    let lon = Float32Array.from(lon_order.map((i) => lon_w[i]));
    let hdc = new Float32Array(nt*nlat*nlon);
    let band_sz = nlat*nlon;

    for (let ti = 0; ti < nt; ti++) {
      let t_off = ti*band_sz;
      for (let dr = 0; dr < nlat; dr++) {
        let sr = flip_lat ? (nlat - 1 - dr) : dr;
        for (let dc = 0; dc < nlon; dc++)
          hdc[t_off + dr*nlon + dc] = hdc_raw[t_off + sr*nlon + lon_order[dc]];
      }
    }

    //Return statement
    return { hdc: hdc, lat: lat, lon: lon, t_ka: t_ka };
  } finally {
    h.close();
  }
}


/**
 * Returns GLAC-1D elevation anomaly (m) relative to 0 ka BP (1950 CE) for a signed year.
 * @alias climate_C.interpGlac1dDz
 */
function interpGlac1dDz (arg0_year, arg1_t_ka, arg2_hdc, arg3_hdc_modern) {
  let year = arg0_year;
  let t_ka = arg1_t_ka;
  let hdc = arg2_hdc;
  let hdc_modern = arg3_hdc_modern;
  let band_sz = hdc_modern.length;
  let out = new Float32Array(band_sz);
  if (year >= 1950) return out;

  let ka = Math.max(Number(t_ka[0]), Math.min(0.0, (Number(year) - 1950.0)/1000.0));
  let idx = 0;
  while (idx < t_ka.length && t_ka[idx] < ka) idx++;

  if (idx <= 0) {
    for (let i = 0; i < band_sz; i++) out[i] = Math.max(0.0, hdc[i]) - Math.max(0.0, hdc_modern[i]);
  } else if (idx >= t_ka.length) {
    let off = (t_ka.length - 1)*band_sz;
    for (let i = 0; i < band_sz; i++) out[i] = Math.max(0.0, hdc[off + i]) - Math.max(0.0, hdc_modern[i]);
  } else {
    let t0 = t_ka[idx - 1];
    let t1 = t_ka[idx];
    let w = (t1 > t0) ? (ka - t0)/(t1 - t0) : 0.0;
    let off0 = (idx - 1)*band_sz;
    let off1 = idx*band_sz;
    for (let i = 0; i < band_sz; i++) {
      let hy = (1.0 - w)*hdc[off0 + i] + w*hdc[off1 + i];
      out[i] = Math.max(0.0, hy) - Math.max(0.0, hdc_modern[i]);
    }
  }

  //Return statement
  return out;
}


/**
 * Smooths the unphysical TraCE-21ka 8.0-7.6 ka BP (-6000..-5700) dry-soil Hudson Bay heatwave.
 * @alias climate_C.correctTraceHudsonBayArtifact
 */
function correctTraceHudsonBayArtifact (arg0_years, arg1_lat, arg2_lon, arg3_t_clim, arg4_p_clim, arg5_z_clim) {
  let yrs = Array.from(arg0_years).map(Number);
  let i_pre = yrs.indexOf(-6100);
  let i_post = yrs.indexOf(-5600);
  if (i_pre === -1 || i_post === -1)
    return { P_clim: arg4_p_clim, T_clim: arg3_t_clim, Z_clim: arg5_z_clim };

  let lat = arg1_lat;
  let lon = arg2_lon;
  let nlat = lat.length;
  let nlon = lon.length;
  let grid_sz = nlat*nlon;
  let t_out = new Float32Array(arg3_t_clim);
  let p_out = new Float32Array(arg4_p_clim);
  let z_out = new Float32Array(arg5_z_clim);

  let w_lat = new Float32Array(nlat).fill(1.0);
  for (let r = 0; r < nlat; r++) {
    let la = lat[r];
    if (la < 42.0 || la > 82.0) w_lat[r] = 0.0;
    else if (la < 50.0) w_lat[r] = 0.5*(1.0 - Math.cos(Math.PI*(la - 42.0)/8.0));
    else if (la > 74.0) w_lat[r] = 0.5*(1.0 + Math.cos(Math.PI*(la - 74.0)/8.0));
  }
  let w_lon = new Float32Array(nlon).fill(1.0);
  for (let c = 0; c < nlon; c++) {
    let lo = lon[c];
    if (lo < -115.0 || lo > -52.0) w_lon[c] = 0.0;
    else if (lo < -105.0) w_lon[c] = 0.5*(1.0 - Math.cos(Math.PI*(lo + 115.0)/10.0));
    else if (lo > -62.0) w_lon[c] = 0.5*(1.0 + Math.cos(Math.PI*(lo + 62.0)/10.0));
  }

  let w_spat = new Float32Array(grid_sz);
  for (let r = 0; r < nlat; r++)
    for (let c = 0; c < nlon; c++) w_spat[r*nlon + c] = w_lat[r]*w_lon[c];

  for (let y of [-6000, -5900, -5800, -5700]) {
    let iy = yrs.indexOf(y);
    if (iy === -1) continue;
    let alpha = (y - (-6100))/((-5600) - (-6100));
    let oma = 1.0 - alpha;
    for (let m = 0; m < 12; m++) {
      let m_off = m*grid_sz;
      let o_iy = iy*12*grid_sz + m_off;
      let o_pre = i_pre*12*grid_sz + m_off;
      let o_post = i_post*12*grid_sz + m_off;
      for (let px = 0; px < grid_sz; px++) {
        let w = w_spat[px];
        let omw = 1.0 - w;
        let ti = oma*arg3_t_clim[o_pre + px] + alpha*arg3_t_clim[o_post + px];
        let pi = oma*arg4_p_clim[o_pre + px] + alpha*arg4_p_clim[o_post + px];
        t_out[o_iy + px] = omw*arg3_t_clim[o_iy + px] + w*ti;
        p_out[o_iy + px] = omw*arg4_p_clim[o_iy + px] + w*pi;
      }
    }
    let z_iy = iy*grid_sz, z_pre = i_pre*grid_sz, z_post = i_post*grid_sz;
    for (let px = 0; px < grid_sz; px++) {
      let w = w_spat[px];
      let zi = oma*arg5_z_clim[z_pre + px] + alpha*arg5_z_clim[z_post + px];
      z_out[z_iy + px] = (1.0 - w)*arg5_z_clim[z_iy + px] + w*zi;
    }
  }

  //Return statement
  return { P_clim: p_out, T_clim: t_out, Z_clim: z_out };
}


/**
 * Smooth cosine ramp clipped cleanly to `[0.0, 1.0]`.
 * @alias climate_C.smoothstepCos
 */
function smoothstepCos (arg0_x, arg1_e0, arg2_e1) {
  let t = Math.max(0.0, Math.min(1.0, (arg0_x - arg1_e0)/(arg2_e1 - arg1_e0)));
  return 0.5*(1.0 - Math.cos(Math.PI*t));
}


/**
 * Builds Beyer et al. (2020) Africa-Arabia Holocene downscaling context when enabled.
 * @alias climate_C.loadBeyer2020AfricaContext
 */
function loadBeyer2020AfricaContext (arg0_cfg, arg1_inter_dir, arg2_lat_5m, arg3_lon_5m) {
  let bcfg = arg0_cfg.beyer2020_africa_integration;
  let beyer_path = path.join(arg1_inter_dir, "beyer2020_holocene_climatologies.npz");
  if (!bcfg || !bcfg.enabled || !fs.existsSync(beyer_path)) return null;

  let lat_5m = arg2_lat_5m;
  let lon_5m = arg3_lon_5m;
  let lat_min = Number(bcfg.domain_lat_min), lat_max = Number(bcfg.domain_lat_max);
  let lon_min = Number(bcfg.domain_lon_min), lon_max = Number(bcfg.domain_lon_max);
  let apron_lat = Number(bcfg.apron_lat_deg), apron_lon = Number(bcfg.apron_lon_deg);

  let r0 = -1, r1 = -1, c0 = -1, c1 = -1;
  for (let r = 0; r < lat_5m.length; r++) {
    if (lat_5m[r] <= lat_max && r0 === -1) r0 = r;
    if (lat_5m[r] >= lat_min) r1 = r + 1;
  }
  for (let c = 0; c < lon_5m.length; c++) {
    if (lon_5m[c] >= lon_min && c0 === -1) c0 = c;
    if (lon_5m[c] <= lon_max) c1 = c + 1;
  }

  let sub_lat = lat_5m.slice(r0, r1);
  let sub_lon = lon_5m.slice(c0, c1);
  let sh = sub_lat.length;
  let sw = sub_lon.length;
  let sub_sz = sh*sw;
  let w_spat = new Float32Array(sub_sz);
  for (let r = 0; r < sh; r++) {
    let wl = smoothstepCos(sub_lat[r], lat_min, lat_min + apron_lat)*(1.0 - smoothstepCos(sub_lat[r], lat_max - apron_lat, lat_max));
    for (let c = 0; c < sw; c++) {
      let wc_v = smoothstepCos(sub_lon[c], lon_min, lon_min + apron_lon)*(1.0 - smoothstepCos(sub_lon[c], lon_max - apron_lon, lon_max));
      w_spat[r*sw + c] = wl*wc_v;
    }
  }

  let bf = hc.readNpz(beyer_path);
  let b_lat = bf.lat.data;
  let b_lon = bf.lon.data;
  let p_ref_5m = bilinearUpsamplePeriodic(bf.P_ref.data, 12, b_lat, b_lon, sub_lat, sub_lon);
  let arid_lo = Number(bcfg.arid_blend_lo_mm_month);
  let arid_hi = Number(bcfg.arid_blend_hi_mm_month);
  let w_wet_5m = new Float32Array(12*sub_sz);
  for (let i = 0; i < 12*sub_sz; i++) w_wet_5m[i] = smoothstepCos(p_ref_5m[i], arid_lo, arid_hi);

  //Return statement
  return {
    P_clim: bf.P_clim.data, T_clim: bf.T_clim.data, T_ref: bf.T_ref.data,
    b_lat: b_lat, b_lon: b_lon, c0: c0, c1: c1, p_ref_5m: p_ref_5m,
    precip_ratio_max: Number(bcfg.precip_ratio_max),
    r0: r0, r1: r1, sh: sh, sub_lat: sub_lat, sub_lon: sub_lon, sw: sw,
    w_spat: w_spat, w_wet_5m: w_wet_5m,
    years_cal: Array.from(bf.years_cal.data).map(Number)
  };
}


/**
 * Blends WorldClim-downscaled Beyer et al. (2020) Holocene climatologies over Africa-Arabia in-place on land vectors.
 * @alias climate_C.applyBeyer2020AfricaIntegration
 */
function applyBeyer2020AfricaIntegration (arg0_y, arg1_t_land, arg2_p_land, arg3_land_idx, arg4_wc, arg5_bey, arg6_cfg) {
  let y = arg0_y;
  let bcfg = arg6_cfg.beyer2020_africa_integration;
  let bey = arg5_bey;
  if (!bey || !bcfg || !bcfg.enabled || y >= Number(bcfg.end_year_cutoff)) return;

  let fade_start = Number(bcfg.fade_start_year);
  let end_cut = Number(bcfg.end_year_cutoff);
  let w_time = (y <= fade_start) ? 1.0 : (1.0 - smoothstepCos(y, fade_start, end_cut));
  if (w_time <= 0.0) return;

  let by_yrs = bey.years_cal;
  let n_grid = bey.b_lat.length*bey.b_lon.length;
  let t_b = new Float32Array(12*n_grid);
  let p_b = new Float32Array(12*n_grid);

  if (y <= by_yrs[0]) {
    t_b.set(bey.T_clim.subarray(0, 12*n_grid));
    p_b.set(bey.P_clim.subarray(0, 12*n_grid));
  } else if (y >= by_yrs[by_yrs.length - 1]) {
    let off = (by_yrs.length - 1)*12*n_grid;
    t_b.set(bey.T_clim.subarray(off, off + 12*n_grid));
    p_b.set(bey.P_clim.subarray(off, off + 12*n_grid));
  } else {
    let idx = 0;
    while (idx + 1 < by_yrs.length && by_yrs[idx + 1] <= y) idx++;
    let alpha = (y - by_yrs[idx])/(by_yrs[idx + 1] - by_yrs[idx]);
    let oma = 1.0 - alpha;
    let o0 = idx*12*n_grid;
    let o1 = (idx + 1)*12*n_grid;
    for (let i = 0; i < 12*n_grid; i++) {
      t_b[i] = oma*bey.T_clim[o0 + i] + alpha*bey.T_clim[o1 + i];
      p_b[i] = oma*bey.P_clim[o0 + i] + alpha*bey.P_clim[o1 + i];
    }
  }

  let dt_diff = new Float32Array(12*n_grid);
  for (let i = 0; i < 12*n_grid; i++) dt_diff[i] = t_b[i] - bey.T_ref[i];

  let dt_beyer_5m = bilinearUpsamplePeriodic(dt_diff, 12, bey.b_lat, bey.b_lon, bey.sub_lat, bey.sub_lon);
  let p_beyer_raw = bilinearUpsamplePeriodic(p_b, 12, bey.b_lat, bey.b_lon, bey.sub_lat, bey.sub_lon);

  let sub_sz = bey.sh*bey.sw;
  let r0 = bey.r0, r1 = bey.r1, c0 = bey.c0, c1 = bey.c1, sw = bey.sw;
  let n_land = arg3_land_idx.length;
  let t_base_all = arg4_wc.T_base_5m.data;
  let p_base_all = arg4_wc.P_base_5m.data;
  let pr_max = bey.precip_ratio_max;

  for (let li = 0; li < n_land; li++) {
    let px = arg3_land_idx[li];
    let r = Math.trunc(px/WIDTH_5M);
    if (r < r0 || r >= r1) continue;
    let c = px - r*WIDTH_5M;
    if (c < c0 || c >= c1) continue;
    let s_px = (r - r0)*sw + (c - c0);
    let w_eff = w_time*bey.w_spat[s_px];
    if (w_eff <= 0.0) continue;
    let omw = 1.0 - w_eff;

    for (let mo = 0; mo < 12; mo++) {
      let s_idx = mo*sub_sz + s_px;
      let g_idx = mo*TOTAL_5M + px;
      let tb_down = t_base_all[g_idx] + dt_beyer_5m[s_idx];
      let pb_base = p_base_all[g_idx];
      let p_raw = p_beyer_raw[s_idx];
      let p_ref = bey.p_ref_5m[s_idx];
      let pb_down;
      if (p_raw <= p_ref) {
        pb_down = pb_base*(p_raw/Math.max(p_ref, 0.1));
      } else {
        let p_add = pb_base + (p_raw - p_ref);
        let p_rat = pb_base*Math.min(p_raw/Math.max(p_ref, 1.0), pr_max);
        let ww = bey.w_wet_5m[s_idx];
        pb_down = (1.0 - ww)*p_add + ww*p_rat;
      }
      if (pb_down < 0.0) pb_down = 0.0;

      arg1_t_land[mo][li] = omw*arg1_t_land[mo][li] + w_eff*tb_down;
      arg2_p_land[mo][li] = omw*arg2_p_land[mo][li] + w_eff*pb_down;
    }
  }
}

/**
 * Computes common monthly summary metrics for Köppen-Geiger and Trewartha across `N` points.
 * `t_m` and `p_m` are arrays of 12 Float32Arrays of length `N`.
 * @alias climate_C.computeSeasonalMetrics
 *
 * @param {Array<Float32Array>} arg0_t_m
 * @param {Array<Float32Array>} arg1_p_m
 * @param {Uint8Array} arg2_nh_mask
 * @param {number} [arg3_n]
 *
 * @returns {Object}
 */
function computeSeasonalMetrics (arg0_t_m, arg1_p_m, arg2_nh_mask, arg3_n) {
  let t_m = arg0_t_m;
  let p_m = arg1_p_m;
  let nh_mask = arg2_nh_mask;
  let n = (arg3_n !== undefined) ? arg3_n : t_m[0].length;

  let mat = new Float32Array(n);
  let map = new Float32Array(n);
  let t_hot = new Float32Array(n);
  let t_cold = new Float32Array(n);
  let t_mon10 = new Uint8Array(n);
  let p_dry = new Float32Array(n);
  let p_sdry = new Float32Array(n);
  let p_swet = new Float32Array(n);
  let p_ssum = new Float32Array(n);
  let p_wdry = new Float32Array(n);
  let p_wwet = new Float32Array(n);
  let p_wsum = new Float32Array(n);

  for (let i = 0; i < n; i++) {
    let t_s = 0;
    let p_s = 0;
    let th = -1e9;
    let tc = 1e9;
    let tm10 = 0;
    let pd = 1e9;
    let am_min = 1e9, am_max = -1e9, am_sum = 0;
    let on_min = 1e9, on_max = -1e9, on_sum = 0;

    for (let m = 0; m < 12; m++) {
      let tv = t_m[m][i];
      let pv = p_m[m][i];
      t_s += tv;
      p_s += pv;
      if (tv > th) th = tv;
      if (tv < tc) tc = tv;
      if (tv >= 10.0) tm10++;
      if (pv < pd) pd = pv;

      if (m >= 3 && m <= 8) {
        if (pv < am_min) am_min = pv;
        if (pv > am_max) am_max = pv;
        am_sum += pv;
      } else {
        if (pv < on_min) on_min = pv;
        if (pv > on_max) on_max = pv;
        on_sum += pv;
      }
    }

    mat[i] = t_s/12.0;
    map[i] = p_s;
    t_hot[i] = th;
    t_cold[i] = tc;
    t_mon10[i] = tm10;
    p_dry[i] = pd;

    if (nh_mask[i]) {
      p_sdry[i] = am_min; p_swet[i] = am_max; p_ssum[i] = am_sum;
      p_wdry[i] = on_min; p_wwet[i] = on_max; p_wsum[i] = on_sum;
    } else {
      p_sdry[i] = on_min; p_swet[i] = on_max; p_ssum[i] = on_sum;
      p_wdry[i] = am_min; p_wwet[i] = am_max; p_wsum[i] = am_sum;
    }
  }

  //Return statement
  return {
    map: map, mat: mat, p_dry: p_dry,
    p_sdry: p_sdry, p_ssum: p_ssum, p_swet: p_swet,
    p_wdry: p_wdry, p_wsum: p_wsum, p_wwet: p_wwet,
    t_cold: t_cold, t_hot: t_hot, t_mon10: t_mon10
  };
}

/**
 * Classifies Köppen-Geiger (Peel et al. 2007) into `Uint8Array` codes `0..30`.
 * @alias climate_C.classifyKoeppenGeiger
 */
function classifyKoeppenGeiger (arg0_t_m, arg1_p_m, arg2_metrics, arg3_water_mask, arg4_n) {
  let t_m = arg0_t_m;
  let m = arg2_metrics;
  let water_mask = arg3_water_mask;
  let n = (arg4_n !== undefined) ? arg4_n : water_mask.length;
  let out = new Uint8Array(n);

  for (let i = 0; i < n; i++) {
    if (water_mask[i]) continue;
    let mat = m.mat[i];
    let map_ann = m.map[i];
    let t_hot = m.t_hot[i];
    let t_cold = m.t_cold[i];
    let p_dry = m.p_dry[i];
    let p_sdry = m.p_sdry[i], p_swet = m.p_swet[i], p_ssum = m.p_ssum[i];
    let p_wdry = m.p_wdry[i], p_wwet = m.p_wwet[i], p_wsum = m.p_wsum[i];

    let t_mon10_gt = 0;
    for (let mo = 0; mo < 12; mo++) if (t_m[mo][i] > 10.0) t_mon10_gt++;

    let p_thresh = (p_wsum >= 0.7*map_ann) ? 2.0*mat :
      ((p_ssum >= 0.7*map_ann) ? (2.0*mat + 28.0) : (2.0*mat + 14.0));
    let raw_s = (p_sdry < 40.0) && (p_sdry < (p_wwet/3.0));
    let raw_w = p_wdry < (p_swet/10.0);
    let is_s = raw_s && (!raw_w || (p_wsum >= p_ssum));
    let is_w = raw_w && !is_s;

    if (t_hot < 10.0) {
      out[i] = (t_hot >= 0.0) ? 29 : 30;
    } else if (map_ann < 10.0*p_thresh) {
      let is_bw = map_ann < 5.0*p_thresh;
      let is_bh = mat >= 18.0;
      if (is_bw) out[i] = is_bh ? 4 : 5;
      else out[i] = is_bh ? 6 : 7;
    } else if (t_cold >= 18.0) {
      if (p_dry >= 60.0) out[i] = 1;
      else if (p_dry >= (100.0 - map_ann/25.0)) out[i] = 2;
      else out[i] = 3;
    } else if (t_cold > 0.0) {
      let cls_sz = (t_hot >= 22.0) ? 0 : ((t_mon10_gt >= 4) ? 1 : 2);
      if (is_s) out[i] = 8 + cls_sz;
      else if (is_w) out[i] = 11 + cls_sz;
      else out[i] = 14 + cls_sz;
    } else {
      let cls_sz = (t_hot >= 22.0) ? 0 : ((t_mon10_gt >= 4) ? 1 : ((t_cold < -38.0) ? 3 : 2));
      if (is_s) out[i] = 17 + cls_sz;
      else if (is_w) out[i] = 21 + cls_sz;
      else out[i] = 25 + cls_sz;
    }
  }

  //Return statement
  return out;
}

/**
 * Classifies Trewartha (1980) climate codes `0..17`.
 * @alias climate_C.classifyTrewartha
 */
function classifyTrewartha (arg0_t_m, arg1_p_m, arg2_metrics, arg3_water_mask, arg4_n) {
  let p_m = arg1_p_m;
  let m = arg2_metrics;
  let water_mask = arg3_water_mask;
  let n = (arg4_n !== undefined) ? arg4_n : water_mask.length;
  let out = new Uint8Array(n);

  for (let i = 0; i < n; i++) {
    if (water_mask[i]) continue;
    let mat = m.mat[i];
    let map_ann = m.map[i];
    let t_hot = m.t_hot[i];
    let t_cold = m.t_cold[i];
    let t_mon10 = m.t_mon10[i];
    let p_dry = m.p_dry[i];
    let p_sdry = m.p_sdry[i], p_ssum = m.p_ssum[i];
    let p_wdry = m.p_wdry[i], p_wwet = m.p_wwet[i], p_swet = m.p_swet[i], p_wsum = m.p_wsum[i];

    let pw_pct = 100.0*p_wsum/Math.max(map_ann, 1e-3);
    let r_cm = 2.3*mat - 0.64*pw_pct + 41.0;
    let p_thresh_mm = 10.0*r_cm;

    if (t_hot < 10.0) {
      out[i] = (t_hot >= 0.0) ? 16 : 17;
    } else if (map_ann < p_thresh_mm) {
      let is_bw = map_ann < (0.5*p_thresh_mm);
      let is_bh = t_mon10 >= 8;
      if (is_bw) out[i] = is_bh ? 5 : 6;
      else out[i] = is_bh ? 7 : 8;
    } else if (t_cold >= 18.0) {
      let n_dry = 0;
      for (let mo = 0; mo < 12; mo++) if (p_m[mo][i] < 60.0) n_dry++;
      if (n_dry <= 2) out[i] = 1;
      else if (p_dry >= (100.0 - map_ann/25.0)) out[i] = 2;
      else if (p_ssum < p_wsum) out[i] = 4;
      else out[i] = 3;
    } else if (t_mon10 >= 8) {
      let is_cs = (p_sdry < 30.0) && (p_sdry < (p_wwet/3.0)) && (p_ssum < p_wsum) && (map_ann < 890.0);
      let is_cw = (!is_cs) && (p_wdry < (p_swet/10.0)) && (p_wsum < p_ssum);
      if (is_cs) out[i] = 9;
      else if (is_cw) out[i] = 10;
      else out[i] = 11;
    } else if (t_mon10 >= 4) {
      out[i] = (t_cold > 0.0) ? 12 : 13;
    } else if (t_mon10 >= 1) {
      out[i] = (t_cold > 0.0) ? 14 : 15;
    }
  }

  //Return statement
  return out;
}

/**
 * Builds canonical Holdridge Life Zones centroids from `climate_config.json5`.
 * @alias climate_C.buildHoldridgeCentroids
 */
function buildHoldridgeCentroids (arg0_cfg) {
  let classes = arg0_cfg.holdridge_lifezones.classes;
  let ids = [];
  let log_t = [];
  let log_p = [];

  for (let i = 0; i < classes.length; i++) {
    let cid = Number(classes[i].id);
    if (cid <= 1 || (cid >= 24 && cid <= 30)) continue;
    ids.push(cid);
    log_t.push(Math.log2(Number(classes[i].t_c)));
    log_p.push(Math.log2(Number(classes[i].p_c)));
  }

  //Return statement
  return {
    ids: Uint8Array.from(ids),
    log_p: Float32Array.from(log_p),
    log_t: Float32Array.from(log_t)
  };
}

/**
 * Classifies Holdridge Life Zones (`0..38`) via `log2` nearest-centroid + frost line.
 * @alias climate_C.classifyHoldridge
 */
function classifyHoldridge (arg0_t_m, arg1_p_m, arg2_t_cold, arg3_water_mask, arg4_n, arg5_c_ids, arg6_c_log_t, arg7_c_log_p, arg8_polar_tbio_c, arg9_frost_tcold_c) {
  let t_m = arg0_t_m;
  let p_m = arg1_p_m;
  let t_cold = arg2_t_cold;
  let water_mask = arg3_water_mask;
  let n = arg4_n;
  let c_ids = arg5_c_ids;
  let c_log_t = arg6_c_log_t;
  let c_log_p = arg7_c_log_p;
  let polar_tbio_c = arg8_polar_tbio_c;
  let frost_tcold_c = arg9_frost_tcold_c;
  let n_c = c_ids.length;
  let out = new Uint8Array(n);

  for (let i = 0; i < n; i++) {
    if (water_mask[i]) continue;
    let tb_sum = 0;
    let p_sum = 0;
    for (let mo = 0; mo < 12; mo++) {
      let tv = t_m[mo][i];
      tb_sum += (tv > 30.0) ? 30.0 : ((tv > 0.0) ? tv : 0.0);
      p_sum += p_m[mo][i];
    }
    let t_bio = tb_sum/12.0;
    if (t_bio < polar_tbio_c) {
      out[i] = 1;
      continue;
    }

    let lt = Math.log2(Math.max(t_bio, 1e-3));
    let lp = Math.log2(Math.max(p_sum, 1.0));
    let best_d2 = Infinity;
    let best_id = c_ids[0];

    for (let c = 0; c < n_c; c++) {
      let dt = lt - c_log_t[c];
      let dp = lp - c_log_p[c];
      let d2 = dt*dt + dp*dp;
      if (d2 < best_d2) {
        best_d2 = d2;
        best_id = c_ids[c];
      }
    }

    if (best_id >= 17 && best_id <= 23 && t_cold[i] >= frost_tcold_c) best_id += 7;
    out[i] = best_id;
  }

  //Return statement
  return out;
}

/**
 * Classifies all requested climate indicators (`koeppen_geiger`, `trewartha`, `holdridge_lifezones`).
 * Reuses existing GeoPNGs when `--force` / `--from-year` are unset.
 * @alias climate_C.main
 */
async function main (arg0_options) {
  let options = arg0_options || {};
  let all_keys = ["koeppen_geiger", "trewartha", "holdridge_lifezones"];
  let active_keys = Array.isArray(options.only) && options.only.length > 0 ? options.only : all_keys;
  let force = Boolean(options.force);
  let from_year = (options.from_year !== undefined && options.from_year !== null) ? Number(options.from_year) : null;

  let t_start = Date.now();
  let paths = hc.resolvePaths("climate");
  let cfg = hc.loadJson5("climate_config.json5");
  let years = hc.getTimestepYears();
  let { lat: lat_5m, lon: lon_5m } = hc.getGridCoords(WIDTH_5M, HEIGHT_5M);
  let cell_area = hc.computeCellAreaByRow(WIDTH_5M, HEIGHT_5M);
  let rasters_dir = paths.rasters_dir;

  fs.mkdirSync(rasters_dir, { recursive: true });

  let todo = [];
  for (let ti = 0; ti < years.length; ti++) {
    let y = years[ti];
    let in_range = (from_year !== null && y >= from_year);
    let missing = active_keys.some((k) => !fs.existsSync(path.join(rasters_dir, `${cfg[k].geopng_prefix}${y}.png`)));
    if (force || in_range || missing) todo.push([ti, y]);
  }

  let new_slices = {};
  for (let k of active_keys) new_slices[k] = new Map();

  if (todo.length > 0) {
    let ds_la = await hc.NetCDF4Writer.openRead(path.join(paths.exports_dir, "landarea.nc"));
    let inter_dir = paths.intermediate_dir;
    let wc = hc.readNpz(path.join(inter_dir, "worldclim_base_5m.npz"));
    let ccsm = hc.readNpz(path.join(inter_dir, "ccsm3_climatologies.npz"));
    let cru = hc.readNpz(path.join(inter_dir, "cru_climatologies.npz"));
    let glac = await loadGlac1dElevation(path.join(paths.base_dir, "landarea/1.raw_data/TOPicemsk.GLACD26kN9894GE90227A6005GGrBgic.nc"));
    let beyer = loadBeyer2020AfricaContext(cfg, inter_dir, lat_5m, lon_5m);
    let ds_cfg = cfg.downscaling;
    let p_floor = Number(ds_cfg.precip_floor_mm_month);
    let r_min = Number(ds_cfg.precip_ratio_min);
    let r_max = Number(ds_cfg.precip_ratio_max);
    let lapse = Number(ds_cfg.lapse_rate_c_per_m);
    let ant_cut = Number(ds_cfg.antarctica_lat_cutoff);
    let { ids: c_ids, log_p: c_log_p, log_t: c_log_t } = buildHoldridgeCentroids(cfg);
    let polar_tbio = Number(cfg.holdridge_lifezones.polar_tbio_threshold_c);
    let frost_tcold = Number(cfg.holdridge_lifezones.subtropical_frost_tcold_c);
    let nh_row_mask = new Uint8Array(TOTAL_5M);
    let ant_row_mask = new Uint8Array(TOTAL_5M);
    for (let r = 0; r < HEIGHT_5M; r++) {
      if (lat_5m[r] >= 0.0) nh_row_mask.fill(1, r*WIDTH_5M, (r + 1)*WIDTH_5M);
      if (lat_5m[r] < ant_cut) ant_row_mask.fill(1, r*WIDTH_5M, (r + 1)*WIDTH_5M);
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
    let n_ccsm_sz = ccsm.lat.data.length*ccsm.lon.data.length;
    let n_cru_sz = cru.lat.data.length*cru.lon.data.length;
    let splice_start = Number(ds_cfg.cru_splice_start);
    let splice_end = Number(ds_cfg.cru_splice_end);
    let glac_band_sz = glac.lat.length*glac.lon.length;
    let glac_modern = glac.hdc.subarray((glac.t_ka.length - 1)*glac_band_sz);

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
        if (ant_row_mask[p]) { dt_splice_5m[m_off + p] = 0.0; rp_splice_5m[m_off + p] = 1.0; }
      }
    }

    let getCcsmAnom5m = (arg0_ci) => {
      let dt_c = new Float32Array(12*n_ccsm_sz);
      let rp_c = new Float32Array(12*n_ccsm_sz);
      let c_off = arg0_ci*12*n_ccsm_sz;
      for (let k = 0; k < 12*n_ccsm_sz; k++) {
        dt_c[k] = ccsm_corr.T_clim[c_off + k] - ccsm.T_ref.data[k];
        rp_c[k] = Math.min(r_max, Math.max(r_min, ccsm_corr.P_clim[c_off + k]/Math.max(ccsm.P_ref.data[k], p_floor)));
      }
      return {
        dt: bilinearUpsamplePeriodic(dt_c, 12, ccsm.lat.data, ccsm.lon.data, lat_5m, lon_5m),
        rp: bilinearUpsamplePeriodic(rp_c, 12, ccsm.lat.data, ccsm.lon.data, lat_5m, lon_5m)
      };
    };
    let getCruAnom5m = (arg0_ri) => {
      let dt_r = new Float32Array(12*n_cru_sz);
      let rp_r = new Float32Array(12*n_cru_sz);
      let r_off = arg0_ri*12*n_cru_sz;
      for (let k = 0; k < 12*n_cru_sz; k++) {
        dt_r[k] = cru.T_clim.data[r_off + k] - cru.T_ref_70_00.data[k];
        rp_r[k] = Math.min(r_max, Math.max(r_min, cru.P_clim.data[r_off + k]/Math.max(cru.P_ref_70_00.data[k], p_floor)));
      }
      return {
        dt: bilinearUpsamplePeriodic(dt_r, 12, cru.lat.data, cru.lon.data, lat_5m, lon_5m),
        rp: bilinearUpsamplePeriodic(rp_r, 12, cru.lat.data, cru.lon.data, lat_5m, lon_5m)
      };
    };

    try {
      for (let i = 0; i < todo.length; i++) {
        let [ti, y] = todo[i];
        let la = ds_la.getSlice("land_area", [[ti, ti + 1], [0, HEIGHT_5M], [0, WIDTH_5M]]);
        let land_idx_list = [];
        for (let p = 0; p < TOTAL_5M; p++) if (la[p] !== 0) land_idx_list.push(p);
        let n_land = land_idx_list.length;
        let t_land = Array.from({ length: 12 }, () => new Float32Array(n_land));
        let p_land = Array.from({ length: 12 }, () => new Float32Array(n_land));
        let nh_land = new Uint8Array(n_land);
        let water_false = new Uint8Array(n_land);

        let dt_5m, rp_5m;
        if (y < splice_start) {
          let { dt, rp } = getCcsmAnom5m(ccsm_idx.get(y));
          for (let k = 0; k < 12*TOTAL_5M; k++) {
            dt[k] += dt_splice_5m[k];
            rp[k] = Math.min(r_max, Math.max(r_min, rp[k]*rp_splice_5m[k]));
          }
          dt_5m = dt; rp_5m = rp;
        } else if (y <= splice_end) {
          let w = (y - splice_start)/(splice_end - splice_start);
          let omw = 1.0 - w;
          let ca = getCcsmAnom5m(ccsm_idx.get(y));
          let cr = getCruAnom5m(cru_idx.get(y));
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
          let cr = getCruAnom5m(cru_idx.get(y));
          let ca = getCcsmAnom5m(ccsm_idx.get(Math.min(y, 1990)));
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

        for (let li = 0; li < n_land; li++) nh_land[li] = nh_row_mask[land_idx_list[li]];

        let metrics = computeSeasonalMetrics(t_land, p_land, nh_land, n_land);
        if (active_keys.includes("koeppen_geiger")) {
          let arr1d = classifyKoeppenGeiger(t_land, p_land, metrics, water_false, n_land);
          let full = new Uint8Array(TOTAL_5M);
          let u32 = new Uint32Array(TOTAL_5M);
          for (let li = 0; li < n_land; li++) full[land_idx_list[li]] = arr1d[li];
          for (let p = 0; p < TOTAL_5M; p++) { if (la[p] < 0) full[p] = 30; u32[p] = full[p]; }
          await hc.encodeUint32GeoPNG(path.join(rasters_dir, `${cfg.koeppen_geiger.geopng_prefix}${y}.png`), u32);
          new_slices.koeppen_geiger.set(ti, full);
        }
        if (active_keys.includes("trewartha")) {
          let arr1d = classifyTrewartha(t_land, p_land, metrics, water_false, n_land);
          let full = new Uint8Array(TOTAL_5M);
          let u32 = new Uint32Array(TOTAL_5M);
          for (let li = 0; li < n_land; li++) full[land_idx_list[li]] = arr1d[li];
          for (let p = 0; p < TOTAL_5M; p++) { if (la[p] < 0) full[p] = 17; u32[p] = full[p]; }
          await hc.encodeUint32GeoPNG(path.join(rasters_dir, `${cfg.trewartha.geopng_prefix}${y}.png`), u32);
          new_slices.trewartha.set(ti, full);
        }
        if (active_keys.includes("holdridge_lifezones")) {
          let arr1d = classifyHoldridge(t_land, p_land, metrics.t_cold, water_false, n_land, c_ids, c_log_t, c_log_p, polar_tbio, frost_tcold);
          let full = new Uint8Array(TOTAL_5M);
          let u32 = new Uint32Array(TOTAL_5M);
          for (let li = 0; li < n_land; li++) full[land_idx_list[li]] = arr1d[li];
          for (let p = 0; p < TOTAL_5M; p++) { if (la[p] < 0) full[p] = 1; u32[p] = full[p]; }
          await hc.encodeUint32GeoPNG(path.join(rasters_dir, `${cfg.holdridge_lifezones.geopng_prefix}${y}.png`), u32);
          new_slices.holdridge_lifezones.set(ti, full);
        }
      }
    } finally {
      ds_la.close();
    }
  } else {
    console.log(`=== Step C: All ${years.length} climate GeoPNGs present (--force to recompute) ===`);
  }

  for (let k of active_keys) {
    let sub_cfg = cfg[k];
    let nc_path = path.join(paths.exports_dir, sub_cfg.nc_filename);
    let nc_tmp = `${nc_path}.tmp`;
    await hc.writeCategoricalNetCDF4(nc_tmp, {
      cell_area_km2: cell_area,
      chunk_shape: cfg.encoding.netcdf_chunk_shape.map(Number),
      compression_level: Number(cfg.encoding.netcdf_compression_level),
      flag_meanings: sub_cfg.classes.map((c) => c.code).join(" "),
      flag_values: sub_cfg.classes.map((c) => Number(c.id)),
      global_attrs: {
        history: "Generated by climate/pipeline/C_classify_climate.js",
        institution: "SVEA / landuse_Hollinger",
        source: "CCSM3 TraCE-21ka + Beyer 2020 + WorldClim 2.1 + CRU TS 4.10 + NOAA CPC 2026 + GLAC-1D + landarea.nc",
        title: `${k} climate classification`
      },
      lat: lat_5m,
      lon: lon_5m,
      var_long_name: k,
      var_name: sub_cfg.var_name,
      years: years
    }, async (arg0_y, arg1_ti) => {
      if (new_slices[k].has(arg1_ti)) return new_slices[k].get(arg1_ti);
      return Uint8Array.from(hc.decodeUint32GeoPNG(path.join(rasters_dir, `${sub_cfg.geopng_prefix}${arg0_y}.png`)).data);
    });
    fs.renameSync(nc_tmp, nc_path);
  }

  console.log(`=== Step C complete in ${((Date.now() - t_start)/1000).toFixed(1)}s ===`);
}

module.exports = {
  applyBeyer2020AfricaIntegration: applyBeyer2020AfricaIntegration,
  buildHoldridgeCentroids: buildHoldridgeCentroids,
  classifyHoldridge: classifyHoldridge,
  classifyKoeppenGeiger: classifyKoeppenGeiger,
  classifyTrewartha: classifyTrewartha,
  computeSeasonalMetrics: computeSeasonalMetrics,
  correctTraceHudsonBayArtifact: correctTraceHudsonBayArtifact,
  interpGlac1dDz: interpGlac1dDz,
  loadBeyer2020AfricaContext: loadBeyer2020AfricaContext,
  loadGlac1dElevation: loadGlac1dElevation,
  main: main,
  smoothstepCos: smoothstepCos
};

if (require.main === module) {
  let force = process.argv.includes("--force");
  main({ force: force }).catch((e) => {
    console.error("[climate/C_classify_climate] Failed:", e);
    process.exit(1);
  });
}
