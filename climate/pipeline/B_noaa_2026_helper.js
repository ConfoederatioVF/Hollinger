//Import libraries
let fs = require("node:fs");
let path = require("node:path");
let hc = require("../../core/hollinger_core.js");
let { downloadFileResumable } = require("../../anthromes/pipeline/A_acquire_sources.js");


/**
 * Inpaints invalid cells using lon-periodic Felzenszwalb-Huttenlocher EDT nearest-neighbour
 * plus `n_smooth` Jacobi Laplace relaxation iterations.
 * @alias climate_B.inpaintPeriodic2D
 *
 * @param {Float32Array} arg0_arr
 * @param {Uint8Array} arg1_valid_mask
 * @param {number} arg2_h
 * @param {number} arg3_w
 * @param {number} [arg4_n_smooth=8]
 *
 * @returns {Float32Array}
 */
function inpaintPeriodic2D (arg0_arr, arg1_valid_mask, arg2_h, arg3_w, arg4_n_smooth) {
  let arr = arg0_arr;
  let valid_mask = arg1_valid_mask;
  let H = arg2_h;
  let W = arg3_w;
  let n_smooth = (arg4_n_smooth !== undefined) ? arg4_n_smooth : 8;

  let all_valid = true;
  for (let i = 0; i < H*W; i++) if (!valid_mask[i]) { all_valid = false; break; }
  if (all_valid) return Float32Array.from(arr);

  let pad_w = Math.trunc(W/4);
  let ext_w = W + 2*pad_w;
  let ext_arr = new Float32Array(H*ext_w);
  let ext_non_src = new Uint8Array(H*ext_w);

  for (let r = 0; r < H; r++) {
    let s_off = r*W;
    let d_off = r*ext_w;
    for (let c = 0; c < pad_w; c++) {
      let sc = W - pad_w + c;
      ext_arr[d_off + c] = arr[s_off + sc];
      ext_non_src[d_off + c] = valid_mask[s_off + sc] ? 0 : 1;
    }
    for (let c = 0; c < W; c++) {
      ext_arr[d_off + pad_w + c] = arr[s_off + c];
      ext_non_src[d_off + pad_w + c] = valid_mask[s_off + c] ? 0 : 1;
    }
    for (let c = 0; c < pad_w; c++) {
      ext_arr[d_off + pad_w + W + c] = arr[s_off + c];
      ext_non_src[d_off + pad_w + W + c] = valid_mask[s_off + c] ? 0 : 1;
    }
  }

  let { nn_col, nn_row } = hc.distanceTransformEDT(ext_non_src, H, ext_w);
  let out = new Float32Array(H*W);
  for (let r = 0; r < H; r++) {
    for (let c = 0; c < W; c++) {
      let e_idx = r*ext_w + pad_w + c;
      out[r*W + c] = ext_arr[nn_row[e_idx]*ext_w + nn_col[e_idx]];
    }
  }

  let tmp = new Float32Array(H*W);
  for (let it = 0; it < n_smooth; it++) {
    for (let r = 0; r < H; r++) {
      let ru = (r > 0) ? r - 1 : r;
      let rd = (r < H - 1) ? r + 1 : r;
      let row_off = r*W;
      for (let c = 0; c < W; c++) {
        let idx = row_off + c;
        if (valid_mask[idx]) {
          tmp[idx] = out[idx];
          continue;
        }
        let cl = (c > 0) ? c - 1 : W - 1;
        let cr = (c < W - 1) ? c + 1 : 0;
        tmp[idx] = 0.25*(out[row_off + cl] + out[row_off + cr] + out[ru*W + c] + out[rd*W + c]);
      }
    }
    out.set(tmp);
  }

  //Return statement
  return out;
}


/**
 * Reads NetCDF variable attributes uniformly across HDF5 (`h5wasm`) and NetCDF-3 (`netcdfjs`).
 * @alias climate_B.getVarAttrs
 */
function getVarAttrs (arg0_reader, arg1_var_name) {
  let h = arg0_reader;
  let name = arg1_var_name;
  let attrs = {};

  if (h.format === "hdf5") {
    let ds = h.raw.get(name);
    if (ds && ds.attrs) {
      for (let k of Object.keys(ds.attrs)) {
        let av = ds.attrs[k].value;
        attrs[k] = (ArrayBuffer.isView(av) && av.length === 1) ? av[0] : av;
      }
    }
  } else if (h.format === "netcdf3") {
    let v = h.raw.variables.find((item) => item.name === name);
    if (v && Array.isArray(v.attributes)) {
      for (let a of v.attributes) attrs[a.name] = a.value;
    }
  }

  //Return statement
  return attrs;
}


/**
 * Reads a NetCDF slice/full variable unpacked to Float32 with `_FillValue`/`missing_value` mapped to `NaN`
 * and `scale_factor`/`add_offset` applied.
 * @alias climate_B.readUnpackedVar
 */
function readUnpackedVar (arg0_reader, arg1_var_name, arg2_ranges) {
  let h = arg0_reader;
  let name = arg1_var_name;
  let attrs = getVarAttrs(h, name);
  let raw = arg2_ranges ? h.getSlice(name, arg2_ranges) : h.getValue(name);
  let n = raw.length;
  let out = new Float32Array(n);

  let fill_val = (attrs._FillValue !== undefined) ? Number(attrs._FillValue) : null;
  let miss_val = (attrs.missing_value !== undefined) ? Number(attrs.missing_value) : null;
  let scale = (attrs.scale_factor !== undefined) ? Number(attrs.scale_factor) : 1.0;
  let offset = (attrs.add_offset !== undefined) ? Number(attrs.add_offset) : 0.0;
  let has_pack = (scale !== 1.0 || offset !== 0.0);

  for (let i = 0; i < n; i++) {
    let v = Number(raw[i]);
    if (!Number.isFinite(v) || (fill_val !== null && v === fill_val) || (miss_val !== null && v === miss_val)) {
      out[i] = NaN;
      continue;
    }
    out[i] = has_pack ? (v*scale + offset) : v;
  }

  //Return statement
  return out;
}


/**
 * Decodes CF numeric time values (`days|hours|seconds since YYYY-MM-DD...`) into UTC `{ year, month, day }` objects.
 * @alias climate_B.decodeCfDates
 */
function decodeCfDates (arg0_vals, arg1_units) {
  let vals = arg0_vals;
  let units = String(arg1_units || "").trim();
  let m = units.match(/^(days|hours|minutes|seconds)\s+since\s+(\d{4})-(\d{1,2})-(\d{1,2})(?:[T\s](\d{1,2}):(\d{1,2})(?::(\d{1,2}(?:\.\d+)?))?)?/i);
  if (!m) throw new Error(`Unsupported CF time units: ${units}`);

  let unit_mul = 86400000.0;
  let u_low = m[1].toLowerCase();
  if (u_low === "hours") unit_mul = 3600000.0;
  else if (u_low === "minutes") unit_mul = 60000.0;
  else if (u_low === "seconds") unit_mul = 1000.0;

  let base_ms = Date.UTC(
    Number(m[2]),
    Number(m[3]) - 1,
    Number(m[4]),
    Number(m[5] || 0),
    Number(m[6] || 0),
    Math.floor(Number(m[7] || 0))
  );
  let out = new Array(vals.length);
  for (let i = 0; i < vals.length; i++) {
    let d = new Date(base_ms + Number(vals[i])*unit_mul);
    out[i] = { day: d.getUTCDate(), month: d.getUTCMonth() + 1, year: d.getUTCFullYear() };
  }

  //Return statement
  return out;
}


/**
 * Aligns a 0.5-deg `(n_slices, nlat, nlon)` array to CRU N->S `89.75..-89.75`, lon `-179.75..179.75`.
 * @alias climate_B.alignHalfdegToCru
 */
function alignHalfdegToCru (arg0_arr, arg1_n_slices, arg2_src_lat, arg3_src_lon, arg4_cru_lat, arg5_cru_lon) {
  let arr = arg0_arr;
  let n_slices = arg1_n_slices;
  let src_lat = Array.from(arg2_src_lat).map(Number);
  let src_lon = Array.from(arg3_src_lon).map(Number);
  let cru_lat = arg4_cru_lat;
  let cru_lon = arg5_cru_lon;

  let nlat = src_lat.length;
  let nlon = src_lon.length;
  let flip_lat = src_lat[0] < src_lat[nlat - 1];
  let lat_aligned = flip_lat ? src_lat.slice().reverse() : src_lat;
  let lon_w = src_lon.map((v) => (v >= 180.0 ? v - 360.0 : v));
  let lon_order = lon_w.map((v, i) => [v, i]).sort((a, b) => a[0] - b[0]).map((p) => p[1]);

  for (let r = 0; r < nlat; r++)
    if (Math.abs(lat_aligned[r] - cru_lat[r]) > 1e-3) throw new Error("0.5-deg source lat does not align with CRU grid");
  for (let c = 0; c < nlon; c++)
    if (Math.abs(lon_w[lon_order[c]] - cru_lon[c]) > 1e-3) throw new Error("0.5-deg source lon does not align with CRU grid");

  let sz = nlat*nlon;
  let out = new Float32Array(n_slices*sz);
  for (let s = 0; s < n_slices; s++) {
    let s_off = s*sz;
    for (let dr = 0; dr < nlat; dr++) {
      let sr = flip_lat ? (nlat - 1 - dr) : dr;
      let s_row = s_off + sr*nlon;
      let d_row = s_off + dr*nlon;
      for (let dc = 0; dc < nlon; dc++) out[d_row + dc] = arr[s_row + lon_order[dc]];
    }
  }

  //Return statement
  return out;
}


/**
 * Ensures all 7 NOAA PSL 2026 & 1991-2020 reference NetCDF files are cached locally.
 * @alias climate_B.ensureNoaa2026Sources
 */
async function ensureNoaa2026Sources (arg0_cfg, arg1_cpc_dir) {
  let src = arg0_cfg.sources;
  let cpc_dir = arg1_cpc_dir;
  let specs = [
    ["tmax_2026", "cpc_tmax_2026_url", "tmax.2026.nc", 20_000_000],
    ["tmin_2026", "cpc_tmin_2026_url", "tmin.2026.nc", 20_000_000],
    ["precip_2026", "cpc_precip_2026_url", "precip.2026.nc", 20_000_000],
    ["tmax_ltm", "cpc_tmax_ltm_url", "tmax.day.ltm.1991-2020.nc", 100_000_000],
    ["tmin_ltm", "cpc_tmin_ltm_url", "tmin.day.ltm.1991-2020.nc", 100_000_000],
    ["precip_ltm", "cpc_precip_ltm_url", "precip.day.1991-2020.ltm.nc", 100_000_000],
    ["ghcncams", "ghcncams_air_url", "ghcncams_air.mon.mean.nc", 50_000_000]
  ];
  let out = {};
  fs.mkdirSync(cpc_dir, { recursive: true });
  for (let [k, cfg_key, fname, min_bytes] of specs) {
    let dst = path.join(cpc_dir, fname);
    await downloadFileResumable(String(src[cfg_key]), dst, 180000);
    if (!fs.existsSync(dst) || fs.statSync(dst).size < min_bytes)
      throw new Error(`NOAA 2026 file ${fname} missing or below ${min_bytes} bytes`);
    out[k] = dst;
  }

  //Return statement
  return out;
}


/**
 * Builds 2026 observed monthly T/P on CRU 0.5-deg grid from NOAA CPC daily + GHCN-CAMS monthly.
 * @alias climate_B.buildObserved2026CruSlice
 */
async function buildObserved2026CruSlice (arg0_cfg, arg1_cpc_dir, arg2_cru_lat, arg3_cru_lon, arg4_valid_land, arg5_t_91_20, arg6_p_91_20) {
  let cru_lat = arg2_cru_lat;
  let cru_lon = arg3_cru_lon;
  let valid_land = arg4_valid_land;
  let t_cru_91_20 = arg5_t_91_20;
  let p_cru_91_20 = arg6_p_91_20;
  let nlat = cru_lat.length;
  let nlon = cru_lon.length;
  let grid_sz = nlat*nlon;

  let files = await ensureNoaa2026Sources(arg0_cfg, arg1_cpc_dir);
  let t_2026 = new Float32Array(12*grid_sz).fill(NaN);
  let p_2026 = new Float32Array(12*grid_sz).fill(NaN);

  //1. GHCN-CAMS monthly anomalies (2026 vs 1991-2020)
  let dt_ghcn = {};
  let ds_g = await hc.NetCDF4Writer.openRead(files.ghcncams);
  try {
    let g_lat = ds_g.getValue("lat");
    let g_lon = ds_g.getValue("lon");
    let g_dates = decodeCfDates(ds_g.getValue("time"), getVarAttrs(ds_g, "time").units);
    let air_raw = readUnpackedVar(ds_g, "air");
    for (let i = 0; i < air_raw.length; i++)
      if (!(Number.isFinite(air_raw[i]) && air_raw[i] > 100.0 && air_raw[i] < 400.0)) air_raw[i] = NaN;
    let air_aligned = alignHalfdegToCru(air_raw, g_dates.length, g_lat, g_lon, cru_lat, cru_lon);

    for (let m = 1; m <= 12; m++) {
      let idx_2026 = [];
      let idx_base = [];
      for (let t = 0; t < g_dates.length; t++) {
        if (g_dates[t].month !== m) continue;
        if (g_dates[t].year >= 1991 && g_dates[t].year <= 2020) idx_base.push(t);
        else if (g_dates[t].year === 2026) idx_2026.push(t);
      }
      if (idx_2026.length === 1 && idx_base.length > 0) {
        let obs_off = idx_2026[0]*grid_sz;
        let dt_m = new Float32Array(grid_sz);
        for (let px = 0; px < grid_sz; px++) {
          let sum = 0;
          let cnt = 0;
          for (let bi = 0; bi < idx_base.length; bi++) {
            let v = air_aligned[idx_base[bi]*grid_sz + px];
            if (Number.isFinite(v)) { sum += v; cnt++; }
          }
          let obs = air_aligned[obs_off + px];
          dt_m[px] = (cnt > 0 && Number.isFinite(obs)) ? Math.max(-15.0, Math.min(15.0, obs - (sum/cnt))) : NaN;
        }
        dt_ghcn[m] = dt_m;
      }
    }
  } finally {
    ds_g.close();
  }

  //2. NOAA CPC daily Tmax/Tmin/Precip vs DOY LTM
  let ds_tx = await hc.NetCDF4Writer.openRead(files.tmax_2026);
  let ds_tn = await hc.NetCDF4Writer.openRead(files.tmin_2026);
  let ds_pr = await hc.NetCDF4Writer.openRead(files.precip_2026);
  let ds_txl = await hc.NetCDF4Writer.openRead(files.tmax_ltm);
  let ds_tnl = await hc.NetCDF4Writer.openRead(files.tmin_ltm);
  let ds_prl = await hc.NetCDF4Writer.openRead(files.precip_ltm);

  try {
    let t_lat = ds_tx.getValue("lat"), t_lon = ds_tx.getValue("lon");
    let p_lat = ds_pr.getValue("lat"), p_lon = ds_pr.getValue("lon");
    let md_t26 = decodeCfDates(ds_tx.getValue("time"), getVarAttrs(ds_tx, "time").units);
    let md_tl = decodeCfDates(ds_txl.getValue("time"), getVarAttrs(ds_txl, "time").units);
    let md_p26 = decodeCfDates(ds_pr.getValue("time"), getVarAttrs(ds_pr, "time").units);
    let md_pl = decodeCfDates(ds_prl.getValue("time"), getVarAttrs(ds_prl, "time").units);
    let tl_lookup = new Map(md_tl.map((d, i) => [`${d.month}-${d.day}`, i]));
    let pl_lookup = new Map(md_pl.map((d, i) => [`${d.month}-${d.day}`, i]));
    let months_covered = [];

    for (let m = 1; m <= 12; m++) {
      let obs_idx_t = [], ltm_idx_t = [];
      for (let i = 0; i < md_t26.length; i++) {
        let key = `${md_t26[i].month}-${md_t26[i].day}`;
        if (md_t26[i].month === m && tl_lookup.has(key)) { obs_idx_t.push(i); ltm_idx_t.push(tl_lookup.get(key)); }
      }
      let obs_idx_p = [], ltm_idx_p = [];
      for (let i = 0; i < md_p26.length; i++) {
        let key = `${md_p26[i].month}-${md_p26[i].day}`;
        if (md_p26[i].month === m && pl_lookup.has(key)) { obs_idx_p.push(i); ltm_idx_p.push(pl_lookup.get(key)); }
      }
      if (obs_idx_t.length === 0 || obs_idx_p.length === 0) continue;
      months_covered.push(m);

      let min_days_t = Math.max(1, Math.trunc((obs_idx_t.length + 1)/2));
      let min_days_p = Math.max(1, Math.trunc((obs_idx_p.length + 1)/2));
      let tx_sum = new Float64Array(grid_sz), tx_cnt = new Int32Array(grid_sz);
      let tn_sum = new Float64Array(grid_sz), tn_cnt = new Int32Array(grid_sz);
      let txl_sum = new Float64Array(grid_sz), txl_cnt = new Int32Array(grid_sz);
      let tnl_sum = new Float64Array(grid_sz), tnl_cnt = new Int32Array(grid_sz);

      for (let k = 0; k < obs_idx_t.length; k++) {
        let oi = obs_idx_t[k], li = ltm_idx_t[k];
        let a_tx = alignHalfdegToCru(readUnpackedVar(ds_tx, "tmax", [[oi, oi + 1], [0, nlat], [0, nlon]]), 1, t_lat, t_lon, cru_lat, cru_lon);
        let a_tn = alignHalfdegToCru(readUnpackedVar(ds_tn, "tmin", [[oi, oi + 1], [0, nlat], [0, nlon]]), 1, t_lat, t_lon, cru_lat, cru_lon);
        let a_txl = alignHalfdegToCru(readUnpackedVar(ds_txl, "tmax", [[li, li + 1], [0, nlat], [0, nlon]]), 1, t_lat, t_lon, cru_lat, cru_lon);
        let a_tnl = alignHalfdegToCru(readUnpackedVar(ds_tnl, "tmin", [[li, li + 1], [0, nlat], [0, nlon]]), 1, t_lat, t_lon, cru_lat, cru_lon);
        for (let px = 0; px < grid_sz; px++) {
          if (Number.isFinite(a_tx[px]) && Math.abs(a_tx[px]) < 100.0) { tx_sum[px] += a_tx[px]; tx_cnt[px]++; }
          if (Number.isFinite(a_tn[px]) && Math.abs(a_tn[px]) < 100.0) { tn_sum[px] += a_tn[px]; tn_cnt[px]++; }
          if (Number.isFinite(a_txl[px]) && Math.abs(a_txl[px]) < 100.0) { txl_sum[px] += a_txl[px]; txl_cnt[px]++; }
          if (Number.isFinite(a_tnl[px]) && Math.abs(a_tnl[px]) < 100.0) { tnl_sum[px] += a_tnl[px]; tnl_cnt[px]++; }
        }
      }

      let dt_raw = new Float32Array(grid_sz), v_dt = new Uint8Array(grid_sz), gm = dt_ghcn[m];
      for (let px = 0; px < grid_sz; px++) {
        let n_vt = Math.min(tx_cnt[px], tn_cnt[px]);
        if (n_vt >= min_days_t && txl_cnt[px] > 0 && tnl_cnt[px] > 0) {
          let t_obs = 0.5*((tx_sum[px]/tx_cnt[px]) + (tn_sum[px]/tn_cnt[px]));
          let t_ltm = 0.5*((txl_sum[px]/txl_cnt[px]) + (tnl_sum[px]/tnl_cnt[px]));
          dt_raw[px] = Math.max(-15.0, Math.min(15.0, t_obs - t_ltm));
          v_dt[px] = 1;
        } else if (gm && Number.isFinite(gm[px])) {
          dt_raw[px] = gm[px]; v_dt[px] = 1;
        }
      }
      let dt_filled = inpaintPeriodic2D(dt_raw, v_dt, nlat, nlon, 6);
      let m_off = (m - 1)*grid_sz;
      for (let px = 0; px < grid_sz; px++)
        if (valid_land[px]) t_2026[m_off + px] = t_cru_91_20[m_off + px] + dt_filled[px];

      let p_sum = new Float64Array(grid_sz), p_cnt = new Int32Array(grid_sz), pl_sum = new Float64Array(grid_sz);
      for (let k = 0; k < obs_idx_p.length; k++) {
        let oi = obs_idx_p[k], li = ltm_idx_p[k];
        let a_p = alignHalfdegToCru(readUnpackedVar(ds_pr, "precip", [[oi, oi + 1], [0, nlat], [0, nlon]]), 1, p_lat, p_lon, cru_lat, cru_lon);
        let a_pl = alignHalfdegToCru(readUnpackedVar(ds_prl, "precip", [[li, li + 1], [0, nlat], [0, nlon]]), 1, p_lat, p_lon, cru_lat, cru_lon);
        for (let px = 0; px < grid_sz; px++) {
          if (Number.isFinite(a_p[px]) && a_p[px] >= 0.0 && a_p[px] < 2000.0) { p_sum[px] += a_p[px]; p_cnt[px]++; }
          if (Number.isFinite(a_pl[px]) && a_pl[px] >= 0.0 && a_pl[px] < 2000.0) pl_sum[px] += a_pl[px];
        }
      }
      let rp_raw = new Float32Array(grid_sz).fill(1.0), v_rp = new Uint8Array(grid_sz);
      for (let px = 0; px < grid_sz; px++) {
        if (p_cnt[px] >= min_days_p) {
          rp_raw[px] = Math.max(0.05, Math.min(5.0, (p_sum[px] + 1.0)/(pl_sum[px] + 1.0)));
          v_rp[px] = 1;
        }
      }
      let rp_filled = inpaintPeriodic2D(rp_raw, v_rp, nlat, nlon, 6);
      for (let px = 0; px < grid_sz; px++)
        if (valid_land[px]) p_2026[m_off + px] = Math.max(0.0, p_cru_91_20[m_off + px]*rp_filled[px]);
    }
    console.log(`  [NOAA 2026] Ingested months=${JSON.stringify(months_covered)}`);
  } finally {
    ds_tx.close(); ds_tn.close(); ds_pr.close(); ds_txl.close(); ds_tnl.close(); ds_prl.close();
  }

  //Return statement
  return { p_2026: p_2026, t_2026: t_2026 };
}

module.exports = {
  alignHalfdegToCru: alignHalfdegToCru,
  buildObserved2026CruSlice: buildObserved2026CruSlice,
  decodeCfDates: decodeCfDates,
  ensureNoaa2026Sources: ensureNoaa2026Sources,
  getVarAttrs: getVarAttrs,
  inpaintPeriodic2D: inpaintPeriodic2D,
  readUnpackedVar: readUnpackedVar
};
