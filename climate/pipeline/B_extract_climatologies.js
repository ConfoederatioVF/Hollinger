//Import libraries
let fs = require("node:fs");
let path = require("node:path");
let hc = require("../../core/hollinger_core.js");
let {
  alignHalfdegToCru,
  buildObserved2026CruSlice,
  decodeCfDates,
  ensureNoaa2026Sources,
  getVarAttrs,
  inpaintPeriodic2D,
  readUnpackedVar
} = require("./B_noaa_2026_helper.js");

let DAYS_IN_MONTH = [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31];

/**
 * Parses segment number and signed calendar start/end years from a TraCE-21ka filename.
 * @alias climate_B.parseTraceSegmentYears
 *
 * @param {string} arg0_fname
 *
 * @returns {{ end_ce: number, seg: number, start_ce: number }}
 */
function parseTraceSegmentYears (arg0_fname) {
  //Convert from parameters
  let fname = arg0_fname;

  //Function body
  let m_bp = fname.match(/trace\.(\d+)\.(\d+)-(\d+)BP\.cam2\.h0\./);
  if (m_bp) return { end_ce: 1950 - Number(m_bp[3]), seg: Number(m_bp[1]), start_ce: 1950 - Number(m_bp[2]) };

  let m_ce = fname.match(/trace\.(\d+)\.(\d+)BP-(\d+)CE\.cam2\.h0\./);
  if (m_ce) return { end_ce: Number(m_ce[3]) - 1, seg: Number(m_ce[1]), start_ce: 1950 - Number(m_ce[2]) };

  throw new Error(`Unrecognised TraCE-21ka filename format: ${fname}`);
}


/**
 * Linearly interpolates `xq` over ascending sorted axis array `xp` returning fractional index position.
 * @alias climate_B.interpIndex
 *
 * @param {Float32Array|Array<number>} arg0_xq
 * @param {Array<number>} arg1_xp
 * @param {number} arg2_offset
 *
 * @returns {Float64Array}
 */
function interpIndex (arg0_xq, arg1_xp, arg2_offset) {
  let xq = arg0_xq;
  let xp = arg1_xp;
  let offset = arg2_offset || 0;
  let n = xp.length;
  let out = new Float64Array(xq.length);

  for (let i = 0; i < xq.length; i++) {
    let v = xq[i];
    if (v <= xp[0]) { out[i] = offset; continue; }
    if (v >= xp[n - 1]) { out[i] = (n - 1) + offset; continue; }
    let lo = 0;
    let hi = n - 1;
    while (hi - lo > 1) {
      let mid = (lo + hi) >> 1;
      if (xp[mid] <= v) lo = mid; else hi = mid;
    }
    let t = (v - xp[lo])/(xp[hi] - xp[lo]);
    out[i] = lo + t + offset;
  }

  //Return statement
  return out;
}

/**
 * Longitude-periodic bilinear interpolation from `(n_bands, nlat, nlon)` (or 2D `nlat x nlon`)
 * N->S grid to `(n_bands, H, W)` (or `H x W`) N->S grid.
 * @alias climate_B.bilinearUpsamplePeriodic
 *
 * @param {Float32Array} arg0_src
 * @param {number} arg1_n_bands
 * @param {Float32Array|Array<number>} arg2_src_lat
 * @param {Float32Array|Array<number>} arg3_src_lon
 * @param {Float32Array|Array<number>} arg4_dst_lat
 * @param {Float32Array|Array<number>} arg5_dst_lon
 *
 * @returns {Float32Array}
 */
function bilinearUpsamplePeriodic (arg0_src, arg1_n_bands, arg2_src_lat, arg3_src_lon, arg4_dst_lat, arg5_dst_lon) {
  //Convert from parameters
  let src = arg0_src;
  let n_bands = arg1_n_bands;
  let src_lat_raw = Array.from(arg2_src_lat).map(Number);
  let src_lon = Array.from(arg3_src_lon).map(Number);
  let dst_lat = arg4_dst_lat;
  let dst_lon = arg5_dst_lon;

  //Declare local instance variables.
  let nlat = src_lat_raw.length;
  let nlon = src_lon.length;
  let H = dst_lat.length;
  let W = dst_lon.length;
  let flip_lat = src_lat_raw[0] > src_lat_raw[nlat - 1];
  let lat_asc = flip_lat ? src_lat_raw.slice().reverse() : src_lat_raw;

  let y_pos = interpIndex(dst_lat, lat_asc, 0);
  let y0_arr = new Int32Array(H);
  let y1_arr = new Int32Array(H);
  let wy_arr = new Float32Array(H);
  for (let r = 0; r < H; r++) {
    let y0 = Math.min(nlat - 1, Math.max(0, Math.floor(y_pos[r])));
    y0_arr[r] = flip_lat ? (nlat - 1 - y0) : y0;
    let y1 = Math.min(nlat - 1, y0 + 1);
    y1_arr[r] = flip_lat ? (nlat - 1 - y1) : y1;
    wy_arr[r] = y_pos[r] - y0;
  }

  let lon_ext = [src_lon[nlon - 1] - 360.0].concat(src_lon, [src_lon[0] + 360.0]);
  let x_pos = interpIndex(dst_lon, lon_ext, -1);
  let x0_arr = new Int32Array(W);
  let x1_arr = new Int32Array(W);
  let wx_arr = new Float32Array(W);
  for (let c = 0; c < W; c++) {
    let fx = Math.floor(x_pos[c]);
    wx_arr[c] = x_pos[c] - fx;
    x0_arr[c] = ((fx % nlon) + nlon) % nlon;
    x1_arr[c] = (((fx + 1) % nlon) + nlon) % nlon;
  }

  let out = new Float32Array(n_bands*H*W);
  let src_band_stride = nlat*nlon;
  let dst_band_stride = H*W;

  //Function body
  for (let b = 0; b < n_bands; b++) {
    let s_off = b*src_band_stride;
    let d_off = b*dst_band_stride;

    for (let r = 0; r < H; r++) {
      let sy0 = y0_arr[r]*nlon;
      let sy1 = y1_arr[r]*nlon;
      let wy = wy_arr[r];
      let owy = 1.0 - wy;
      let dr_off = d_off + r*W;

      for (let c = 0; c < W; c++) {
        let sx0 = x0_arr[c];
        let sx1 = x1_arr[c];
        let wx = wx_arr[c];
        let owx = 1.0 - wx;
        let v00 = src[s_off + sy0 + sx0];
        let v01 = src[s_off + sy0 + sx1];
        let v10 = src[s_off + sy1 + sx0];
        let v11 = src[s_off + sy1 + sx1];
        let top_v = v00*owx + v01*wx;
        let bot_v = v10*owx + v11*wx;
        out[dr_off + c] = top_v*owy + bot_v*wy;
      }
    }
  }

  //Return statement
  return out;
}

/**
 * Extracts CCSM3 TraCE-21ka climatologies across segments `min_seg..max_seg` and writes `.npz`.
 * @alias climate_B.extractCcsm3Climatologies
 */
async function extractCcsm3Climatologies (arg0_cfg, arg1_years, arg2_raw_trace_dir, arg3_out_npz) {
  let ds_cfg = arg0_cfg.downscaling;
  let min_seg = Number(arg0_cfg.sources.trace21k_min_segment);
  let max_seg = Number(arg0_cfg.sources.trace21k_max_segment);
  let ancient_cutoff = Number(ds_cfg.ancient_cutoff_year);
  let ancient_half = Number(ds_cfg.ancient_window_half_yrs);
  let modern_half = Number(ds_cfg.modern_window_half_yrs);
  let ref_start = Number(ds_cfg.ccsm3_ref_start);
  let ref_end = Number(ds_cfg.ccsm3_ref_end);

  let ccsm_years = arg1_years.filter((y) => y <= 1990);
  let n_targets = ccsm_years.length;
  let windows = ccsm_years.map((y) => {
    let hw = (y <= ancient_cutoff) ? ancient_half : modern_half;
    return [y - hw, y + hw];
  });

  let seg_files = {};
  for (let seg = min_seg; seg <= max_seg; seg++) {
    seg_files[seg] = {};
    let pad = String(seg).padStart(2, "0");
    for (let v of ["TREFHT", "PRECC", "PRECL", "PHIS"]) {
      let dir_v = path.join(arg2_raw_trace_dir, v);
      let matches = fs.readdirSync(dir_v).filter((f) => f.startsWith(`trace.${pad}.`) && f.endsWith(".nc")).sort();
      if (matches.length !== 1) throw new Error(`Expected 1 file for seg ${seg} ${v}`);
      seg_files[seg][v] = path.join(dir_v, matches[0]);
    }
  }

  let h0 = await hc.NetCDF4Writer.openRead(seg_files[min_seg].TREFHT);
  let raw_lat = Array.from(h0.getValue("lat")).map(Number);
  let raw_lon = Array.from(h0.getValue("lon")).map(Number);
  h0.close();

  let flip_lat = raw_lat[0] < raw_lat[raw_lat.length - 1];
  let lat = Float32Array.from(flip_lat ? raw_lat.slice().reverse() : raw_lat);
  let lon_wrapped = raw_lon.map((v) => (v >= 180.0 ? v - 360.0 : v));
  let lon_order = lon_wrapped.map((v, i) => [v, i]).sort((a, b) => a[0] - b[0]).map((p) => p[1]);
  let lon = Float32Array.from(lon_order.map((i) => lon_wrapped[i]));
  let nlat = lat.length;
  let nlon = lon.length;
  let grid_sz = nlat*nlon;

  let t_sum = new Float64Array(n_targets*12*grid_sz);
  let p_sum = new Float64Array(n_targets*12*grid_sz);
  let z_sum = new Float64Array(n_targets*grid_sz);
  let counts = new Int32Array(n_targets);
  let t_ref_sum = new Float64Array(12*grid_sz);
  let p_ref_sum = new Float64Array(12*grid_sz);
  let z_ref_sum = new Float64Array(grid_sz);
  let ref_count = 0;

  for (let seg = min_seg; seg <= max_seg; seg++) {
    let fname = path.basename(seg_files[seg].TREFHT);
    let { end_ce, start_ce } = parseTraceSegmentYears(fname);
    let n_seg_years = end_ce - start_ce + 1;

    let ht = await hc.NetCDF4Writer.openRead(seg_files[seg].TREFHT);
    let hpc = await hc.NetCDF4Writer.openRead(seg_files[seg].PRECC);
    let hpl = await hc.NetCDF4Writer.openRead(seg_files[seg].PRECL);
    let hz = await hc.NetCDF4Writer.openRead(seg_files[seg].PHIS);

    let t_raw = ht.getValue("TREFHT");
    let pc_raw = hpc.getValue("PRECC");
    let pl_raw = hpl.getValue("PRECL");
    let z_raw = hz.getValue("PHIS");
    ht.close();
    hpc.close();
    hpl.close();
    hz.close();

    for (let y_off = 0; y_off < n_seg_years; y_off++) {
      let yr = start_ce + y_off;
      let matching_ti = [];
      for (let ti = 0; ti < n_targets; ti++)
        if (yr >= windows[ti][0] && yr <= windows[ti][1]) matching_ti.push(ti);
      let in_ref = (yr >= ref_start && yr <= ref_end);
      if (matching_ti.length === 0 && !in_ref) continue;

      for (let m = 0; m < 12; m++) {
        let mo_idx = y_off*12 + m;
        let mo_off = mo_idx*grid_sz;
        let p_mul = DAYS_IN_MONTH[m]*86400.0*1000.0;

        for (let dr = 0; dr < nlat; dr++) {
          let sr = flip_lat ? (nlat - 1 - dr) : dr;
          let s_row = mo_off + sr*nlon;
          let d_row = dr*nlon;

          for (let dc = 0; dc < nlon; dc++) {
            let sc = lon_order[dc];
            let tv = t_raw[s_row + sc] - 273.15;
            let pv = (pc_raw[s_row + sc] + pl_raw[s_row + sc])*p_mul;
            let zv = z_raw[s_row + sc]/9.80665/12.0;
            let px = d_row + dc;
            let m_px = m*grid_sz + px;

            for (let k = 0; k < matching_ti.length; k++) {
              let ti = matching_ti[k];
              t_sum[ti*12*grid_sz + m_px] += tv;
              p_sum[ti*12*grid_sz + m_px] += pv;
              z_sum[ti*grid_sz + px] += zv;
            }
            if (in_ref) {
              t_ref_sum[m_px] += tv;
              p_ref_sum[m_px] += pv;
              z_ref_sum[px] += zv;
            }
          }
        }
      }

      for (let k = 0; k < matching_ti.length; k++) counts[matching_ti[k]]++;
      if (in_ref) ref_count++;
    }
  }

  let t_clim = new Float32Array(n_targets*12*grid_sz);
  let p_clim = new Float32Array(n_targets*12*grid_sz);
  let z_clim = new Float32Array(n_targets*grid_sz);
  for (let ti = 0; ti < n_targets; ti++) {
    let inv = 1.0/counts[ti];
    for (let m_px = 0; m_px < 12*grid_sz; m_px++) {
      let i = ti*12*grid_sz + m_px;
      t_clim[i] = t_sum[i]*inv;
      p_clim[i] = p_sum[i]*inv;
    }
    for (let px = 0; px < grid_sz; px++) z_clim[ti*grid_sz + px] = z_sum[ti*grid_sz + px]*inv;
  }

  let t_ref = new Float32Array(12*grid_sz);
  let p_ref = new Float32Array(12*grid_sz);
  let z_ref = new Float32Array(grid_sz);
  for (let i = 0; i < 12*grid_sz; i++) {
    t_ref[i] = t_ref_sum[i]/ref_count;
    p_ref[i] = p_ref_sum[i]/ref_count;
  }
  for (let px = 0; px < grid_sz; px++) z_ref[px] = z_ref_sum[px]/ref_count;

  hc.writeNpz(arg3_out_npz, {
    P_clim: { data: p_clim, shape: [n_targets, 12, nlat, nlon] },
    P_ref: { data: p_ref, shape: [12, nlat, nlon] },
    T_clim: { data: t_clim, shape: [n_targets, 12, nlat, nlon] },
    T_ref: { data: t_ref, shape: [12, nlat, nlon] },
    Z_clim: { data: z_clim, shape: [n_targets, nlat, nlon] },
    Z_ref: { data: z_ref, shape: [nlat, nlon] },
    lat: { data: lat, shape: [nlat] },
    lon: { data: lon, shape: [nlon] },
    years: { data: Int32Array.from(ccsm_years), shape: [n_targets] }
  });

  //Return statement
  return { P_clim: p_clim, P_ref: p_ref, T_clim: t_clim, T_ref: t_ref, Z_clim: z_clim, Z_ref: z_ref, lat: lat, lon: lon, years: ccsm_years };
}

/**
 * Extracts WorldClim 2.1 gap-free 5' reference into `worldclim_base_5m.npz`.
 * @alias climate_B.buildWorldclimReference
 */
async function buildWorldclimReference (arg0_cfg, arg1_wc_dir, arg2_ccsm, arg3_out_npz) {
  let ds_cfg = arg0_cfg.downscaling;
  let lapse = Number(ds_cfg.lapse_rate_c_per_m);
  let p_floor = Number(ds_cfg.precip_floor_mm_month);
  let r_min = Number(ds_cfg.precip_ratio_min);
  let r_max = Number(ds_cfg.precip_ratio_max);
  let H = 2160;
  let W = 4320;
  let TOTAL = H*W;
  let { lat: lat_5m, lon: lon_5m } = hc.getGridCoords(W, H);

  let elev_tif = await hc.readGeoTiff2D(path.join(arg1_wc_dir, "wc2.1_5m_elev.tif"));
  let z_base = new Float32Array(TOTAL);
  let valid_elev = new Uint8Array(TOTAL);
  for (let i = 0; i < TOTAL; i++) {
    let v = elev_tif.data[i];
    if (v > -30000.0 && Number.isFinite(v)) {
      valid_elev[i] = 1;
      z_base[i] = v;
    }
  }

  let p_ccsm_5m = bilinearUpsamplePeriodic(arg2_ccsm.P_ref, 12, arg2_ccsm.lat, arg2_ccsm.lon, lat_5m, lon_5m);
  let t_base = new Float32Array(12*TOTAL);
  let p_base = new Float32Array(12*TOTAL);

  for (let m = 1; m <= 12; m++) {
    let pad = String(m).padStart(2, "0");
    let t_raw = (await hc.readGeoTiff2D(path.join(arg1_wc_dir, `wc2.1_5m_tavg_${pad}.tif`))).data;
    let p_raw = (await hc.readGeoTiff2D(path.join(arg1_wc_dir, `wc2.1_5m_prec_${pad}.tif`))).data;
    let vt = new Uint8Array(TOTAL);
    let t_sl = new Float32Array(TOTAL);
    let vp = new Uint8Array(TOTAL);
    let ratio = new Float32Array(TOTAL);
    let m_off = (m - 1)*TOTAL;

    for (let i = 0; i < TOTAL; i++) {
      let tv = t_raw[i];
      if (tv > -1e20 && Number.isFinite(tv) && valid_elev[i]) {
        vt[i] = 1;
        t_sl[i] = tv + lapse*z_base[i];
      }
      let pv = p_raw[i];
      let denom = Math.max(p_ccsm_5m[m_off + i], p_floor);
      if (pv > -30000.0 && Number.isFinite(pv)) {
        vp[i] = 1;
        ratio[i] = Math.min(r_max, Math.max(r_min, pv/denom));
      } else ratio[i] = 1.0;
    }

    let t_sl_filled = inpaintPeriodic2D(t_sl, vt, H, W, 8);
    let ratio_filled = inpaintPeriodic2D(ratio, vp, H, W, 8);

    for (let i = 0; i < TOTAL; i++) {
      t_base[m_off + i] = t_sl_filled[i] - lapse*z_base[i];
      p_base[m_off + i] = Math.max(0.0, vp[i] ? p_raw[i] : ratio_filled[i]*p_ccsm_5m[m_off + i]);
    }
  }

  hc.writeNpz(arg3_out_npz, {
    P_base_5m: { data: p_base, shape: [12, H, W] },
    T_base_5m: { data: t_base, shape: [12, H, W] },
    Z_base_5m: { data: z_base, shape: [H, W] }
  });
}


/**
 * Extracts 30-yr centred monthly CRU TS 4.10 + observed 2026 NOAA CPC/GHCN-CAMS climatologies (`1900..2026`).
 * @alias climate_B.extractCruClimatologies
 */
async function extractCruClimatologies (arg0_cfg, arg1_years, arg2_raw_cru_dir, arg3_out_npz) {
  let ds_cfg = arg0_cfg.downscaling;
  let hw = Number(ds_cfg.modern_window_half_yrs);
  let wc_s = Number(ds_cfg.worldclim_ref_start), wc_e = Number(ds_cfg.worldclim_ref_end);
  let cc_s = Number(ds_cfg.ccsm3_ref_start), cc_e = Number(ds_cfg.ccsm3_ref_end);
  let cru_years = arg1_years.filter((y) => y >= Number(ds_cfg.cru_splice_start));
  let n_targets = cru_years.length;

  let files_in_dir = fs.readdirSync(arg2_raw_cru_dir).sort();
  let tmp_nc = path.join(arg2_raw_cru_dir, files_in_dir.find((f) => f.includes("tmp") && f.endsWith(".nc")));
  let pre_nc = path.join(arg2_raw_cru_dir, files_in_dir.find((f) => f.includes("pre") && f.endsWith(".nc")));

  let ds_t = await hc.NetCDF4Writer.openRead(tmp_nc);
  let ds_p = await hc.NetCDF4Writer.openRead(pre_nc);
  let raw_lat, lon, flip_lat, lat, nlat, nlon, n_cru_yrs, cru_all_yrs, t_yrs, p_yrs;

  try {
    raw_lat = Array.from(ds_t.getValue("lat")).map(Number);
    lon = Float32Array.from(Array.from(ds_t.getValue("lon")).map(Number));
    flip_lat = raw_lat[0] < raw_lat[raw_lat.length - 1];
    lat = Float32Array.from(flip_lat ? raw_lat.slice().reverse() : raw_lat);
    nlat = lat.length;
    nlon = lon.length;

    let shape = ds_t.getShape("tmp");
    n_cru_yrs = Math.trunc(shape[0]/12);
    cru_all_yrs = Array.from({ length: n_cru_yrs }, (_, i) => 1901 + i);

    let grid_sz = nlat*nlon;
    t_yrs = new Array(n_cru_yrs);
    p_yrs = new Array(n_cru_yrs);

    for (let yi = 0; yi < n_cru_yrs; yi++) {
      let m0 = yi*12;
      let t_sl = readUnpackedVar(ds_t, "tmp", [[m0, m0 + 12], [0, nlat], [0, nlon]]);
      let p_sl = readUnpackedVar(ds_p, "pre", [[m0, m0 + 12], [0, nlat], [0, nlon]]);
      let ta = new Float32Array(12*grid_sz);
      let pa = new Float32Array(12*grid_sz);
      for (let m = 0; m < 12; m++) {
        let m_off = m*grid_sz;
        for (let dr = 0; dr < nlat; dr++) {
          let sr = flip_lat ? (nlat - 1 - dr) : dr;
          let s_row = m_off + sr*nlon;
          let d_row = m_off + dr*nlon;
          for (let dc = 0; dc < nlon; dc++) {
            ta[d_row + dc] = t_sl[s_row + dc];
            pa[d_row + dc] = p_sl[s_row + dc];
          }
        }
      }
      t_yrs[yi] = ta;
      p_yrs[yi] = pa;
    }
  } finally {
    ds_t.close();
    ds_p.close();
  }

  let grid_sz = nlat*nlon;
  let valid_land = new Uint8Array(grid_sz);
  for (let px = 0; px < grid_sz; px++)
    if (Number.isFinite(t_yrs[0][px]) && Number.isFinite(p_yrs[0][px])) valid_land[px] = 1;

  if (Math.max(...cru_years) >= 2026 && cru_all_yrs[cru_all_yrs.length - 1] === 2025) {
    let t_91_20 = new Float32Array(12*grid_sz);
    let p_91_20 = new Float32Array(12*grid_sz);
    for (let m_px = 0; m_px < 12*grid_sz; m_px++) {
      let ts = 0, tc = 0, ps = 0, pc = 0;
      for (let yi = 0; yi < n_cru_yrs; yi++) {
        if (cru_all_yrs[yi] < 1991 || cru_all_yrs[yi] > 2020) continue;
        let tv = t_yrs[yi][m_px], pv = p_yrs[yi][m_px];
        if (Number.isFinite(tv)) { ts += tv; tc++; }
        if (Number.isFinite(pv)) { ps += pv; pc++; }
      }
      t_91_20[m_px] = tc > 0 ? ts/tc : NaN;
      p_91_20[m_px] = pc > 0 ? Math.max(0.0, ps/pc) : NaN;
    }
    let { p_2026, t_2026 } = await buildObserved2026CruSlice(
      arg0_cfg,
      path.join(path.dirname(arg2_raw_cru_dir), "cpc_2026"),
      lat,
      lon,
      valid_land,
      t_91_20,
      p_91_20
    );
    t_yrs.push(t_2026);
    p_yrs.push(p_2026);
    cru_all_yrs.push(2026);
  }

  let windowMeanAndFill = (arg0_arrs, arg1_y_min, arg2_y_max) => {
    let out = new Float32Array(12*grid_sz);
    for (let m = 0; m < 12; m++) {
      let m_off = m*grid_sz;
      let raw = new Float32Array(grid_sz);
      let v = new Uint8Array(grid_sz);
      for (let px = 0; px < grid_sz; px++) {
        if (!valid_land[px]) continue;
        let sum = 0, cnt = 0;
        for (let yi = 0; yi < cru_all_yrs.length; yi++) {
          if (cru_all_yrs[yi] < arg1_y_min || cru_all_yrs[yi] > arg2_y_max) continue;
          let val = arg0_arrs[yi][m_off + px];
          if (Number.isFinite(val)) { sum += val; cnt++; }
        }
        if (cnt > 0) { raw[px] = sum/cnt; v[px] = 1; }
      }
      let filled = inpaintPeriodic2D(raw, v, nlat, nlon, 6);
      out.set(filled, m_off);
    }
    return out;
  };

  let t_clim = new Float32Array(n_targets*12*grid_sz);
  let p_clim = new Float32Array(n_targets*12*grid_sz);
  for (let ti = 0; ti < n_targets; ti++) {
    let y = cru_years[ti];
    let tc = windowMeanAndFill(t_yrs, y - hw, y + hw);
    let pc = windowMeanAndFill(p_yrs, y - hw, y + hw);
    for (let i = 0; i < pc.length; i++) if (pc[i] < 0) pc[i] = 0;
    t_clim.set(tc, ti*12*grid_sz);
    p_clim.set(pc, ti*12*grid_sz);
  }

  let t_ref_70_00 = windowMeanAndFill(t_yrs, wc_s, wc_e);
  let p_ref_70_00 = windowMeanAndFill(p_yrs, wc_s, wc_e);
  let t_ref_60_90 = windowMeanAndFill(t_yrs, cc_s, cc_e);
  let p_ref_60_90 = windowMeanAndFill(p_yrs, cc_s, cc_e);
  for (let i = 0; i < 12*grid_sz; i++) {
    if (p_ref_70_00[i] < 0) p_ref_70_00[i] = 0;
    if (p_ref_60_90[i] < 0) p_ref_60_90[i] = 0;
  }

  hc.writeNpz(arg3_out_npz, {
    P_clim: { data: p_clim, shape: [n_targets, 12, nlat, nlon] },
    P_ref_60_90: { data: p_ref_60_90, shape: [12, nlat, nlon] },
    P_ref_70_00: { data: p_ref_70_00, shape: [12, nlat, nlon] },
    T_clim: { data: t_clim, shape: [n_targets, 12, nlat, nlon] },
    T_ref_60_90: { data: t_ref_60_90, shape: [12, nlat, nlon] },
    T_ref_70_00: { data: t_ref_70_00, shape: [12, nlat, nlon] },
    lat: { data: lat, shape: [nlat] },
    lon: { data: lon, shape: [nlon] },
    years: { data: Int32Array.from(cru_years), shape: [n_targets] }
  });

  //Return statement
  return {
    P_clim: p_clim, P_ref_60_90: p_ref_60_90, P_ref_70_00: p_ref_70_00,
    T_clim: t_clim, T_ref_60_90: t_ref_60_90, T_ref_70_00: t_ref_70_00,
    lat: lat, lon: lon, years: cru_years
  };
}


/**
 * Downloads Beyer2020 monthly NetCDF if missing and extracts gap-free Holocene climatologies.
 * @alias climate_B.extractBeyer2020Holocene
 */
async function extractBeyer2020Holocene (arg0_cfg, arg1_raw_dir, arg2_out_npz) {
  let url = String(arg0_cfg.sources.beyer2020_monthly_url);
  let nc_path = path.join(arg1_raw_dir, "Beyer2020_monthly_vars_v1.2.2.nc");
  fs.mkdirSync(arg1_raw_dir, { recursive: true });
  await downloadFileResumable(url, nc_path, 120000);
  if (!fs.existsSync(nc_path) || fs.statSync(nc_path).size < 900_000_000)
    throw new Error(`Beyer2020 NetCDF missing or too small: ${nc_path}`);

  let ds = await hc.NetCDF4Writer.openRead(nc_path);
  let years_cal, lat, lon, nlat, nlon, nt, t_clim, p_clim;
  try {
    let vnames = ds.keys();
    let lat_name = vnames.includes("latitude") ? "latitude" : "lat";
    let lon_name = vnames.includes("longitude") ? "longitude" : "lon";
    let time_name = vnames.includes("time") ? "time" : vnames.find((v) => v.toLowerCase().includes("time"));

    let raw_lat = Array.from(ds.getValue(lat_name)).map(Number);
    let raw_lon = Array.from(ds.getValue(lon_name)).map(Number);
    let raw_time = Array.from(ds.getValue(time_name)).map(Number);
    let t_min = Math.min(...raw_time);
    let cal_all = raw_time.map((v) => Math.round(1950.0 + ((t_min < -20000) ? v : -v)));

    let order = cal_all.map((yr, i) => [yr, i]).filter(([yr]) => yr >= -11000 && yr <= 2000)
      .sort((a, b) => a[0] - b[0]).map((p) => p[1]);
    years_cal = Int32Array.from(order.map((i) => cal_all[i]));
    nt = order.length;

    let flip_lat = raw_lat[0] < raw_lat[raw_lat.length - 1];
    lat = Float32Array.from(flip_lat ? raw_lat.slice().reverse() : raw_lat);
    let lon_w = raw_lon.map((v) => (v >= 180.0 ? v - 360.0 : v));
    let lon_order = lon_w.map((v, i) => [v, i]).sort((a, b) => a[0] - b[0]).map((p) => p[1]);
    lon = Float32Array.from(lon_order.map((i) => lon_w[i]));
    nlat = lat.length;
    nlon = lon.length;
    let grid_sz = nlat*nlon;

    let t_prefix = vnames.includes("temperature_01") ? "temperature_" : "temp_";
    let p_prefix = vnames.includes("precipitation_01") ? "precipitation_" : "prec_";
    let t0_sample = readUnpackedVar(ds, `${t_prefix}01`, [[order[nt - 1], order[nt - 1] + 1], [0, nlat], [0, nlon]]);
    let finite_t0 = [];
    for (let i = 0; i < t0_sample.length; i++) if (Number.isFinite(t0_sample[i])) finite_t0.push(t0_sample[i]);
    finite_t0.sort((a, b) => a - b);
    let t_kelvin = (finite_t0[Math.trunc(finite_t0.length/2)] > 150.0);

    t_clim = new Float32Array(nt*12*grid_sz);
    p_clim = new Float32Array(nt*12*grid_sz);

    for (let m = 1; m <= 12; m++) {
      let pad = String(m).padStart(2, "0");
      let vt_all = readUnpackedVar(ds, `${t_prefix}${pad}`);
      let vp_all = readUnpackedVar(ds, `${p_prefix}${pad}`);

      for (let ti = 0; ti < nt; ti++) {
        let src_ti = order[ti];
        let s_off = src_ti*grid_sz;
        let tm = new Float32Array(grid_sz);
        let pm = new Float32Array(grid_sz);
        let vt = new Uint8Array(grid_sz);
        let vp = new Uint8Array(grid_sz);

        for (let dr = 0; dr < nlat; dr++) {
          let sr = flip_lat ? (nlat - 1 - dr) : dr;
          for (let dc = 0; dc < nlon; dc++) {
            let idx_s = s_off + sr*nlon + lon_order[dc];
            let idx_d = dr*nlon + dc;
            let tv = vt_all[idx_s];
            if (Number.isFinite(tv)) {
              tm[idx_d] = t_kelvin ? (tv - 273.15) : tv;
              vt[idx_d] = 1;
            }
            let pv = vp_all[idx_s];
            if (Number.isFinite(pv)) {
              pm[idx_d] = Math.max(0.0, pv);
              vp[idx_d] = 1;
            }
          }
        }
        let tm_fill = inpaintPeriodic2D(tm, vt, nlat, nlon, 6);
        let pm_fill = inpaintPeriodic2D(pm, vp, nlat, nlon, 6);
        let d_off = (ti*12 + (m - 1))*grid_sz;
        for (let px = 0; px < grid_sz; px++) {
          t_clim[d_off + px] = tm_fill[px];
          p_clim[d_off + px] = Math.max(0.0, pm_fill[px]);
        }
      }
    }
  } finally {
    ds.close();
  }

  let ref_idx = 0;
  let best_diff = Infinity;
  for (let i = 0; i < nt; i++) {
    let d = Math.abs(years_cal[i] - 1950);
    if (d < best_diff) { best_diff = d; ref_idx = i; }
  }
  let grid_sz = nlat*nlon;
  let t_ref = t_clim.slice(ref_idx*12*grid_sz, (ref_idx + 1)*12*grid_sz);
  let p_ref = p_clim.slice(ref_idx*12*grid_sz, (ref_idx + 1)*12*grid_sz);

  hc.writeNpz(arg2_out_npz, {
    P_clim: { data: p_clim, shape: [nt, 12, nlat, nlon] },
    P_ref: { data: p_ref, shape: [12, nlat, nlon] },
    T_clim: { data: t_clim, shape: [nt, 12, nlat, nlon] },
    T_ref: { data: t_ref, shape: [12, nlat, nlon] },
    lat: { data: lat, shape: [nlat] },
    lon: { data: lon, shape: [nlon] },
    years_cal: { data: years_cal, shape: [nt] }
  });

  //Return statement
  return { P_clim: p_clim, P_ref: p_ref, T_clim: t_clim, T_ref: t_ref, lat: lat, lon: lon, years_cal: years_cal };
}


/**
 * Orchestrates climate climatology extraction (Step B1–B4).
 * @alias climate_B.main
 */
async function main (arg0_options) {
  let options = arg0_options || {};
  let paths = hc.resolvePaths("climate");
  let cfg = hc.loadJson5("climate_config.json5");
  let years = hc.getTimestepYears();
  let raw_dir = paths.raw_dir;
  let inter_dir = paths.intermediate_dir;
  let cru_npz = path.join(inter_dir, "cru_climatologies.npz");
  let beyer_npz = path.join(inter_dir, "beyer2020_holocene_climatologies.npz");

  if (options.beyer_only) {
    if (!fs.existsSync(beyer_npz) || options.force)
      await extractBeyer2020Holocene(cfg, raw_dir, beyer_npz);
    return;
  }
  if (options.cru_only) {
    if (!fs.existsSync(cru_npz) || options.force)
      await extractCruClimatologies(cfg, years, path.join(raw_dir, "cru"), cru_npz);
    return;
  }

  let ccsm_npz = path.join(inter_dir, "ccsm3_climatologies.npz");
  if (!fs.existsSync(ccsm_npz) || options.force)
    await extractCcsm3Climatologies(cfg, years, path.join(raw_dir, "trace21k"), ccsm_npz);

  if (!fs.existsSync(cru_npz) || options.force)
    await extractCruClimatologies(cfg, years, path.join(raw_dir, "cru"), cru_npz);

  let ccsm_raw = hc.readNpz(ccsm_npz);
  let wc_npz = path.join(inter_dir, "worldclim_base_5m.npz");
  if (!fs.existsSync(wc_npz) || options.force)
    await buildWorldclimReference(cfg, path.join(raw_dir, "worldclim"), {
      P_ref: ccsm_raw.P_ref.data,
      lat: ccsm_raw.lat.data,
      lon: ccsm_raw.lon.data
    }, wc_npz);

  if (!fs.existsSync(beyer_npz) || options.force)
    await extractBeyer2020Holocene(cfg, raw_dir, beyer_npz);
}

module.exports = {
  alignHalfdegToCru: alignHalfdegToCru,
  bilinearUpsamplePeriodic: bilinearUpsamplePeriodic,
  buildObserved2026CruSlice: buildObserved2026CruSlice,
  buildWorldclimReference: buildWorldclimReference,
  decodeCfDates: decodeCfDates,
  ensureNoaa2026Sources: ensureNoaa2026Sources,
  extractBeyer2020Holocene: extractBeyer2020Holocene,
  extractCcsm3Climatologies: extractCcsm3Climatologies,
  extractCruClimatologies: extractCruClimatologies,
  getVarAttrs: getVarAttrs,
  inpaintPeriodic2D: inpaintPeriodic2D,
  main: main,
  parseTraceSegmentYears: parseTraceSegmentYears,
  readUnpackedVar: readUnpackedVar
};

if (require.main === module) {
  main({
    beyer_only: process.argv.includes("--beyer-only"),
    cru_only: process.argv.includes("--cru-only"),
    force: process.argv.includes("--force")
  }).catch((e) => {
    console.error("[climate/B_extract_climatologies] Failed:", e);
    process.exit(1);
  });
}
