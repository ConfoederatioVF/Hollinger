"""Step B: Extract CCSM3 TraCE-21ka, CRU TS 4.10, and gap-free WorldClim 2.1 5' climatologies."""

from __future__ import annotations

import argparse
import re
import shutil
import sys
import time
import urllib.request
from pathlib import Path

import netCDF4 as nc
import numpy as np
from PIL import Image
from scipy.ndimage import distance_transform_edt

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "core"))
import hollinger_core as hc

Image.MAX_IMAGE_PIXELS = None

DAYS_IN_MONTH = np.array([31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31], dtype=np.float32)


def parse_trace_segment_years(fname: str) -> tuple[int, int, int]:
  """Parses segment number and signed calendar start/end years (CE, 0 = 1 AD) from TraCE filename."""
  m = re.match(r"trace\.(\d+)\.(\d+)-(\d+)BP\.cam2\.h0\.", fname)
  if m:
    seg = int(m.group(1))
    bp_start = int(m.group(2))
    bp_end = int(m.group(3))
    return seg, 1950 - bp_start, 1950 - bp_end

  m_ce = re.match(r"trace\.(\d+)\.(\d+)BP-(\d+)CE\.cam2\.h0\.", fname)
  if m_ce:
    seg = int(m_ce.group(1))
    bp_start = int(m_ce.group(2))
    ce_end = int(m_ce.group(3))
    return seg, 1950 - bp_start, ce_end - 1

  raise ValueError(f"Unrecognised TraCE-21ka filename format: {fname}")


def inpaint_periodic_2d(arr: np.ndarray, valid_mask: np.ndarray, n_smooth: int = 8) -> np.ndarray:
  """Inpaints invalid cells using lon-periodic nearest-neighbour + Laplace relaxation."""
  h, w = arr.shape
  if np.all(valid_mask):
    return arr.astype(np.float32, copy=True)

  # Tile 3x in longitude for periodic distance transform
  pad_w = w // 4
  ext_arr = np.concatenate([arr[:, -pad_w:], arr, arr[:, :pad_w]], axis=1)
  ext_mask = np.concatenate([valid_mask[:, -pad_w:], valid_mask, valid_mask[:, :pad_w]], axis=1)

  _, indices = distance_transform_edt(~ext_mask, return_indices=True)
  filled_ext = ext_arr[indices[0], indices[1]]
  out = filled_ext[:, pad_w : pad_w + w].astype(np.float32, copy=True)

  miss = ~valid_mask
  for _ in range(n_smooth):
    left = np.roll(out, 1, axis=1)
    right = np.roll(out, -1, axis=1)
    up = np.empty_like(out)
    up[0, :] = out[0, :]
    up[1:, :] = out[:-1, :]
    down = np.empty_like(out)
    down[-1, :] = out[-1, :]
    down[:-1, :] = out[1:, :]
    avg = 0.25 * (left + right + up + down)
    out[miss] = avg[miss]

  return out


def bilinear_upsample_periodic(
  src: np.ndarray,
  src_lat: np.ndarray,
  src_lon: np.ndarray,
  dst_lat: np.ndarray,
  dst_lon: np.ndarray,
) -> np.ndarray:
  """Lon-periodic bilinear interpolation from (..., nlat, nlon) N->S grid to (..., H, W) N->S grid."""
  # src_lat is descending (N->S); flip for np.interp / searchsorted ascending
  if src_lat[0] > src_lat[-1]:
    lat_asc = src_lat[::-1]
    src_use = src[..., ::-1, :]
  else:
    lat_asc = src_lat
    src_use = src

  nlat = len(lat_asc)
  nlon = len(src_lon)

  # Latitude indices & weights (clamped at poles)
  y_pos = np.interp(dst_lat, lat_asc, np.arange(nlat, dtype=np.float64))
  y0 = np.clip(np.floor(y_pos).astype(np.int32), 0, nlat - 1)
  y1 = np.clip(y0 + 1, 0, nlat - 1)
  wy = (y_pos - y0).astype(np.float32)

  # Longitude indices & weights (periodic wrap around -180/+180)
  lon_ext = np.concatenate([src_lon[-1:] - 360.0, src_lon, src_lon[:1] + 360.0])
  x_pos = np.interp(dst_lon, lon_ext, np.arange(nlon + 2, dtype=np.float64)) - 1.0
  x0 = np.floor(x_pos).astype(np.int32)
  wx = (x_pos - x0).astype(np.float32)
  x0_mod = np.mod(x0, nlon)
  x1_mod = np.mod(x0 + 1, nlon)

  # Separable 1D lon-then-lat bilinear (avoids 2D fancy indexing; ~10x faster)
  wy_b = wy[:, None]
  wx_b = wx[None, :]
  if src_use.ndim == 3:
    lon_interp = src_use[:, :, x0_mod] * (1.0 - wx_b[None, :, :]) + src_use[:, :, x1_mod] * wx_b[None, :, :]
    return (lon_interp[:, y0, :] * (1.0 - wy_b[None, :, :]) + lon_interp[:, y1, :] * wy_b[None, :, :]).astype(
      np.float32
    )

  lon_interp = src_use[..., x0_mod] * (1.0 - wx_b) + src_use[..., x1_mod] * wx_b
  return (lon_interp[..., y0, :] * (1.0 - wy_b) + lon_interp[..., y1, :] * wy_b).astype(np.float32)


def extract_ccsm3_climatologies(cfg: dict, years: list[int], raw_trace_dir: Path, out_npz: Path) -> dict:
  """Extracts centred monthly T, P, Z climatologies and 1960-1990 normal from TraCE-21ka segments 16..36."""
  ds_cfg = cfg["downscaling"]
  min_seg = int(cfg["sources"]["trace21k_min_segment"])
  max_seg = int(cfg["sources"]["trace21k_max_segment"])
  ancient_cutoff = int(ds_cfg["ancient_cutoff_year"])
  ancient_half = int(ds_cfg["ancient_window_half_yrs"])
  modern_half = int(ds_cfg["modern_window_half_yrs"])
  ref_start = int(ds_cfg["ccsm3_ref_start"])
  ref_end = int(ds_cfg["ccsm3_ref_end"])

  ccsm_years = [y for y in years if y <= 1990]
  n_targets = len(ccsm_years)
  windows = []
  for y in ccsm_years:
    hw = ancient_half if y <= ancient_cutoff else modern_half
    windows.append((y - hw, y + hw))

  # Collect segment file paths
  seg_files = {}
  for seg in range(min_seg, max_seg + 1):
    seg_files[seg] = {}
    for var in ("TREFHT", "PRECC", "PRECL", "PHIS"):
      matches = sorted((raw_trace_dir / var).glob(f"trace.{seg:02d}.*.nc"))
      if len(matches) != 1:
        raise FileNotFoundError(f"Expected 1 file for seg {seg} {var}, found {len(matches)}")
      seg_files[seg][var] = matches[0]

  # Inspect grid from first file
  with nc.Dataset(str(seg_files[min_seg]["TREFHT"]), "r") as ds0:
    raw_lat = np.asarray(ds0.variables["lat"][:], dtype=np.float64)
    raw_lon = np.asarray(ds0.variables["lon"][:], dtype=np.float64)

  flip_lat = bool(raw_lat[0] < raw_lat[-1])
  lat = raw_lat[::-1].copy() if flip_lat else raw_lat.copy()
  lon_wrapped = np.where(raw_lon >= 180.0, raw_lon - 360.0, raw_lon)
  lon_order = np.argsort(lon_wrapped)
  lon = lon_wrapped[lon_order].copy()
  nlat, nlon = len(lat), len(lon)

  t_sum = np.zeros((n_targets, 12, nlat, nlon), dtype=np.float64)
  p_sum = np.zeros((n_targets, 12, nlat, nlon), dtype=np.float64)
  z_sum = np.zeros((n_targets, nlat, nlon), dtype=np.float64)
  counts = np.zeros(n_targets, dtype=np.int32)

  t_ref_sum = np.zeros((12, nlat, nlon), dtype=np.float64)
  p_ref_sum = np.zeros((12, nlat, nlon), dtype=np.float64)
  z_ref_sum = np.zeros((nlat, nlon), dtype=np.float64)
  ref_count = 0

  prev_end_ce = None
  p_scale = (DAYS_IN_MONTH * 86400.0 * 1000.0)[None, :, None, None]

  for seg in range(min_seg, max_seg + 1):
    fname = seg_files[seg]["TREFHT"].name
    _, start_ce, end_ce = parse_trace_segment_years(fname)
    if prev_end_ce is not None and start_ce != prev_end_ce + 1:
      raise ValueError(f"Non-contiguous TraCE segment {seg}: {start_ce} != {prev_end_ce + 1}")
    prev_end_ce = end_ce
    n_seg_years = end_ce - start_ce + 1

    with (
      nc.Dataset(str(seg_files[seg]["TREFHT"]), "r") as ds_t,
      nc.Dataset(str(seg_files[seg]["PRECC"]), "r") as ds_pc,
      nc.Dataset(str(seg_files[seg]["PRECL"]), "r") as ds_pl,
      nc.Dataset(str(seg_files[seg]["PHIS"]), "r") as ds_z,
    ):
      n_months = ds_t.variables["TREFHT"].shape[0]
      if n_months != n_seg_years * 12:
        raise ValueError(f"Segment {seg} month count {n_months} != {n_seg_years * 12}")

      t_arr = np.asarray(ds_t.variables["TREFHT"][:], dtype=np.float32) - 273.15
      p_rate = np.asarray(ds_pc.variables["PRECC"][:], dtype=np.float32) + np.asarray(
        ds_pl.variables["PRECL"][:], dtype=np.float32
      )
      z_arr = np.asarray(ds_z.variables["PHIS"][:], dtype=np.float32) / 9.80665

    if flip_lat:
      t_arr = t_arr[:, ::-1, :]
      p_rate = p_rate[:, ::-1, :]
      z_arr = z_arr[:, ::-1, :]
    t_arr = t_arr[:, :, lon_order].reshape(n_seg_years, 12, nlat, nlon)
    p_arr = (p_rate[:, :, lon_order].reshape(n_seg_years, 12, nlat, nlon)) * p_scale
    z_ann = z_arr[:, :, lon_order].reshape(n_seg_years, 12, nlat, nlon).mean(axis=1)

    seg_years = np.arange(start_ce, end_ce + 1, dtype=np.int32)
    for ti, (w0, w1) in enumerate(windows):
      mask = (seg_years >= w0) & (seg_years <= w1)
      if np.any(mask):
        t_sum[ti] += t_arr[mask].sum(axis=0, dtype=np.float64)
        p_sum[ti] += p_arr[mask].sum(axis=0, dtype=np.float64)
        z_sum[ti] += z_ann[mask].sum(axis=0, dtype=np.float64)
        counts[ti] += int(mask.sum())

    ref_mask = (seg_years >= ref_start) & (seg_years <= ref_end)
    if np.any(ref_mask):
      t_ref_sum += t_arr[ref_mask].sum(axis=0, dtype=np.float64)
      p_ref_sum += p_arr[ref_mask].sum(axis=0, dtype=np.float64)
      z_ref_sum += z_ann[ref_mask].sum(axis=0, dtype=np.float64)
      ref_count += int(ref_mask.sum())

    print(f"  [CCSM3] seg {seg:02d}: {start_ce}..{end_ce} CE ({n_seg_years} yrs)")

  if np.any(counts == 0):
    missing = [ccsm_years[i] for i in range(n_targets) if counts[i] == 0]
    raise RuntimeError(f"Zero-count CCSM3 windows for years: {missing}")

  t_clim = (t_sum / counts[:, None, None, None]).astype(np.float32)
  p_clim = (p_sum / counts[:, None, None, None]).astype(np.float32)
  z_clim = (z_sum / counts[:, None, None]).astype(np.float32)
  t_ref = (t_ref_sum / ref_count).astype(np.float32)
  p_ref = (p_ref_sum / ref_count).astype(np.float32)
  z_ref = (z_ref_sum / ref_count).astype(np.float32)

  out_npz.parent.mkdir(parents=True, exist_ok=True)
  np.savez_compressed(
    out_npz,
    years=np.asarray(ccsm_years, dtype=np.int32),
    lat=lat.astype(np.float32),
    lon=lon.astype(np.float32),
    T_clim=t_clim,
    P_clim=p_clim,
    Z_clim=z_clim,
    T_ref=t_ref,
    P_ref=p_ref,
    Z_ref=z_ref,
  )
  print(f"[CCSM3] Saved {out_npz} ({n_targets} timesteps, {nlat}x{nlon})")
  return {
    "years": np.asarray(ccsm_years, dtype=np.int32),
    "lat": lat.astype(np.float32),
    "lon": lon.astype(np.float32),
    "T_clim": t_clim,
    "P_clim": p_clim,
    "Z_clim": z_clim,
    "T_ref": t_ref,
    "P_ref": p_ref,
    "Z_ref": z_ref,
  }


def _download_cached(url: str, dst: Path, min_bytes: int = 10_000_000) -> Path:
  """Downloads a file atomically via .part -> move when missing or below min_bytes."""
  dst.parent.mkdir(parents=True, exist_ok=True)
  if dst.exists() and dst.stat().st_size >= min_bytes:
    print(f"  [Cache] Using {dst.name} ({dst.stat().st_size / 1e6:.1f} MB)", flush=True)
    return dst
  tmp = dst.with_name(f"{dst.name}.part")
  print(f"  [Download] {url} -> {dst.name} ...", flush=True)
  t0 = time.time()
  req = urllib.request.Request(url, headers={"User-Agent": "curl/8.4.0"})
  with urllib.request.urlopen(req, timeout=180) as resp, open(tmp, "wb") as fout:
    while True:
      chunk = resp.read(4 * 1024 * 1024)
      if not chunk:
        break
      fout.write(chunk)
  if tmp.stat().st_size < min_bytes:
    raise RuntimeError(f"Downloaded file {dst.name} too small ({tmp.stat().st_size} bytes)")
  shutil.move(str(tmp), str(dst))
  print(f"  [Download] Saved {dst.name} ({dst.stat().st_size / 1e6:.1f} MB) in {time.time() - t0:.1f}s", flush=True)
  return dst


def ensure_noaa_2026_sources(cfg: dict, cpc_dir: Path) -> dict[str, Path]:
  """Ensures all 7 NOAA PSL 2026 & 1991-2020 reference NetCDF files are cached locally."""
  src = cfg["sources"]
  specs = [
    ("tmax_2026", "cpc_tmax_2026_url", "tmax.2026.nc", 20_000_000),
    ("tmin_2026", "cpc_tmin_2026_url", "tmin.2026.nc", 20_000_000),
    ("precip_2026", "cpc_precip_2026_url", "precip.2026.nc", 20_000_000),
    ("tmax_ltm", "cpc_tmax_ltm_url", "tmax.day.ltm.1991-2020.nc", 100_000_000),
    ("tmin_ltm", "cpc_tmin_ltm_url", "tmin.day.ltm.1991-2020.nc", 100_000_000),
    ("precip_ltm", "cpc_precip_ltm_url", "precip.day.1991-2020.ltm.nc", 100_000_000),
    ("ghcncams", "ghcncams_air_url", "ghcncams_air.mon.mean.nc", 50_000_000),
  ]
  return {k: _download_cached(str(src[cfg_key]), cpc_dir / fname, min_bytes=mb) for k, cfg_key, fname, mb in specs}


def _align_halfdeg_to_cru(arr: np.ndarray, src_lat: np.ndarray, src_lon: np.ndarray, cru_lat: np.ndarray, cru_lon: np.ndarray) -> np.ndarray:
  """Aligns a 0.5-deg (..., lat, lon) grid to CRU (N->S 89.75..-89.75, lon -179.75..179.75)."""
  flip_lat = bool(src_lat[0] < src_lat[-1])
  lat_aligned = src_lat[::-1] if flip_lat else src_lat
  lon_w = np.where(src_lon >= 180.0, src_lon - 360.0, src_lon)
  lon_order = np.argsort(lon_w)
  lon_aligned = lon_w[lon_order]
  if not np.allclose(lat_aligned, cru_lat, atol=1e-3) or not np.allclose(lon_aligned, cru_lon, atol=1e-3):
    raise ValueError("0.5-deg source grid does not align with CRU grid")
  out = arr[..., ::-1, :] if flip_lat else arr
  return out[..., lon_order]


def build_observed_2026_cru_slice(
  cfg: dict,
  cpc_dir: Path,
  cru_lat: np.ndarray,
  cru_lon: np.ndarray,
  valid_land: np.ndarray,
  t_cru_91_20: np.ndarray,
  p_cru_91_20: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
  """Constructs 2026 Jan-Nov observed monthly T/P on the CRU 0.5-deg grid (Dec left NaN)."""
  files = ensure_noaa_2026_sources(cfg, cpc_dir)
  t_2026 = np.full((12, len(cru_lat), len(cru_lon)), np.nan, dtype=np.float32)
  p_2026 = np.full((12, len(cru_lat), len(cru_lon)), np.nan, dtype=np.float32)

  # 1. GHCN-CAMS monthly anomalies (Jan..Oct 2026 vs 1991-2020) for Arctic/island temperature gap-filling
  dt_ghcn: dict[int, np.ndarray] = {}
  with nc.Dataset(str(files["ghcncams"]), "r") as ds_g:
    g_lat = np.asarray(ds_g.variables["lat"][:], dtype=np.float64)
    g_lon = np.asarray(ds_g.variables["lon"][:], dtype=np.float64)
    gt = ds_g.variables["time"]
    g_dates = nc.num2date(gt[:], gt.units, calendar=getattr(gt, "calendar", "standard"))
    g_yrs = np.asarray([int(d.year) for d in g_dates], dtype=np.int32)
    g_mos = np.asarray([int(d.month) for d in g_dates], dtype=np.int32)
    air_raw = np.ma.filled(ds_g.variables["air"][:], np.nan).astype(np.float32)
    air_raw = np.where(np.isfinite(air_raw) & (air_raw > 100.0) & (air_raw < 400.0), air_raw, np.nan)
    air_aligned = _align_halfdeg_to_cru(air_raw, g_lat, g_lon, cru_lat, cru_lon)
    for m in range(1, 13):
      m_base = (g_yrs >= 1991) & (g_yrs <= 2020) & (g_mos == m)
      m_2026 = np.where((g_yrs == 2026) & (g_mos == m))[0]
      if len(m_2026) == 1 and np.any(m_base):
        with np.errstate(all="ignore"):
          base_m = np.nanmean(air_aligned[m_base], axis=0)
        obs_m = air_aligned[int(m_2026[0])]
        dt_m = np.clip(obs_m - base_m, -15.0, 15.0)
        dt_ghcn[m] = np.where(np.isfinite(dt_m), dt_m, np.nan).astype(np.float32)

  # 2. NOAA CPC Global Unified daily Tmax/Tmin/Precip (1 Jan - latest Nov 2026 vs matched DOY 1991-2020 LTM)
  with (
    nc.Dataset(str(files["tmax_2026"]), "r") as ds_tx,
    nc.Dataset(str(files["tmin_2026"]), "r") as ds_tn,
    nc.Dataset(str(files["precip_2026"]), "r") as ds_pr,
    nc.Dataset(str(files["tmax_ltm"]), "r") as ds_txl,
    nc.Dataset(str(files["tmin_ltm"]), "r") as ds_tnl,
    nc.Dataset(str(files["precip_ltm"]), "r") as ds_prl,
  ):
    t_lat = np.asarray(ds_tx.variables["lat"][:], dtype=np.float64)
    t_lon = np.asarray(ds_tx.variables["lon"][:], dtype=np.float64)
    p_lat = np.asarray(ds_pr.variables["lat"][:], dtype=np.float64)
    p_lon = np.asarray(ds_pr.variables["lon"][:], dtype=np.float64)

    def _md_list(v_time) -> list[tuple[int, int]]:
      ds_dt = nc.num2date(v_time[:], v_time.units, calendar=getattr(v_time, "calendar", "standard"))
      return [(int(d.month), int(d.day)) for d in ds_dt]

    md_t26 = _md_list(ds_tx.variables["time"])
    md_tl = _md_list(ds_txl.variables["time"])
    md_p26 = _md_list(ds_pr.variables["time"])
    md_pl = _md_list(ds_prl.variables["time"])
    tl_lookup = {md: i for i, md in enumerate(md_tl)}
    pl_lookup = {md: i for i, md in enumerate(md_pl)}

    mean_dt_list = []
    med_rp_list = []
    months_covered = []

    for m in range(1, 13):
      obs_idx_t = [i for i, (mo, dy) in enumerate(md_t26) if mo == m and (mo, dy) in tl_lookup]
      obs_idx_p = [i for i, (mo, dy) in enumerate(md_p26) if mo == m and (mo, dy) in pl_lookup]
      if not obs_idx_t or not obs_idx_p:
        continue
      ltm_idx_t = [tl_lookup[md_t26[i]] for i in obs_idx_t]
      ltm_idx_p = [pl_lookup[md_p26[i]] for i in obs_idx_p]
      months_covered.append(m)

      min_days_t = max(1, (len(obs_idx_t) + 1) // 2)
      min_days_p = max(1, (len(obs_idx_p) + 1) // 2)

      tx26 = np.ma.filled(ds_tx.variables["tmax"][obs_idx_t], np.nan).astype(np.float32)
      tn26 = np.ma.filled(ds_tn.variables["tmin"][obs_idx_t], np.nan).astype(np.float32)
      txl = np.ma.filled(ds_txl.variables["tmax"][ltm_idx_t], np.nan).astype(np.float32)
      tnl = np.ma.filled(ds_tnl.variables["tmin"][ltm_idx_t], np.nan).astype(np.float32)

      tx26 = _align_halfdeg_to_cru(np.where(np.isfinite(tx26) & (np.abs(tx26) < 100.0), tx26, np.nan), t_lat, t_lon, cru_lat, cru_lon)
      tn26 = _align_halfdeg_to_cru(np.where(np.isfinite(tn26) & (np.abs(tn26) < 100.0), tn26, np.nan), t_lat, t_lon, cru_lat, cru_lon)
      txl = _align_halfdeg_to_cru(np.where(np.isfinite(txl) & (np.abs(txl) < 100.0), txl, np.nan), t_lat, t_lon, cru_lat, cru_lon)
      tnl = _align_halfdeg_to_cru(np.where(np.isfinite(tnl) & (np.abs(tnl) < 100.0), tnl, np.nan), t_lat, t_lon, cru_lat, cru_lon)

      n_vt = np.minimum(np.isfinite(tx26).sum(axis=0), np.isfinite(tn26).sum(axis=0))
      with np.errstate(all="ignore"):
        t_obs = 0.5 * (np.nanmean(tx26, axis=0) + np.nanmean(tn26, axis=0))
        t_ltm = 0.5 * (np.nanmean(txl, axis=0) + np.nanmean(tnl, axis=0))
      dt_cpc = np.where((n_vt >= min_days_t) & np.isfinite(t_obs) & np.isfinite(t_ltm), np.clip(t_obs - t_ltm, -15.0, 15.0), np.nan)
      if m in dt_ghcn:
        dt_cpc = np.where(np.isfinite(dt_cpc), dt_cpc, dt_ghcn[m])
      v_dt = np.isfinite(dt_cpc)
      dt_filled = inpaint_periodic_2d(np.where(v_dt, dt_cpc, 0.0).astype(np.float32), v_dt, n_smooth=6)
      t_2026[m - 1] = np.where(valid_land, t_cru_91_20[m - 1] + dt_filled, np.nan)
      mean_dt_list.append(float(np.mean(dt_filled[valid_land])))

      p26 = np.ma.filled(ds_pr.variables["precip"][obs_idx_p], np.nan).astype(np.float32)
      pltm = np.ma.filled(ds_prl.variables["precip"][ltm_idx_p], np.nan).astype(np.float32)
      p26 = _align_halfdeg_to_cru(np.where(np.isfinite(p26) & (p26 >= 0.0) & (p26 < 2000.0), p26, np.nan), p_lat, p_lon, cru_lat, cru_lon)
      pltm = _align_halfdeg_to_cru(np.where(np.isfinite(pltm) & (pltm >= 0.0) & (pltm < 2000.0), pltm, np.nan), p_lat, p_lon, cru_lat, cru_lon)
      n_vp = np.isfinite(p26).sum(axis=0)
      with np.errstate(all="ignore"):
        p_obs = np.nansum(p26, axis=0)
        p_ltm = np.nansum(pltm, axis=0)
      rp_cpc = np.where(n_vp >= min_days_p, np.clip((p_obs + 1.0) / (p_ltm + 1.0), 0.05, 5.0), np.nan)
      v_rp = np.isfinite(rp_cpc)
      rp_filled = inpaint_periodic_2d(np.where(v_rp, rp_cpc, 1.0).astype(np.float32), v_rp, n_smooth=6)
      p_2026[m - 1] = np.where(valid_land, np.maximum(0.0, p_cru_91_20[m - 1] * rp_filled), np.nan)
      med_rp_list.append(float(np.median(rp_filled[valid_land])))

  print(
    f"  [NOAA 2026] Ingested months={months_covered} ({len(md_t26)} daily T / {len(md_p26)} daily P days); "
    f"global CRU-land mean dT vs 1991-2020 = {np.mean(mean_dt_list):+.3f} C, median rP = {np.median(med_rp_list):.3f}",
    flush=True,
  )
  return t_2026, p_2026


def extract_cru_climatologies(cfg: dict, years: list[int], raw_cru_dir: Path, out_npz: Path) -> dict:
  """Extracts 30-yr centred monthly CRU TS 4.10 + observed 2026 NOAA CPC/GHCN-CAMS climatologies (1900..2026)."""
  ds_cfg = cfg["downscaling"]
  hw = int(ds_cfg["modern_window_half_yrs"])
  wc_s, wc_e = int(ds_cfg["worldclim_ref_start"]), int(ds_cfg["worldclim_ref_end"])
  cc_s, cc_e = int(ds_cfg["ccsm3_ref_start"]), int(ds_cfg["ccsm3_ref_end"])

  cru_years = [y for y in years if y >= int(ds_cfg["cru_splice_start"])]
  n_targets = len(cru_years)

  tmp_nc = sorted(raw_cru_dir.glob("*tmp*.nc"))[0]
  pre_nc = sorted(raw_cru_dir.glob("*pre*.nc"))[0]

  with nc.Dataset(str(tmp_nc), "r") as ds_t, nc.Dataset(str(pre_nc), "r") as ds_p:
    raw_lat = np.asarray(ds_t.variables["lat"][:], dtype=np.float64)
    lon = np.asarray(ds_t.variables["lon"][:], dtype=np.float64)
    flip_lat = bool(raw_lat[0] < raw_lat[-1])
    lat = raw_lat[::-1].copy() if flip_lat else raw_lat.copy()
    nlat, nlon = len(lat), len(lon)

    n_months = ds_t.variables["tmp"].shape[0]
    n_cru_yrs = n_months // 12
    cru_all_yrs = np.arange(1901, 1901 + n_cru_yrs, dtype=np.int32)

    t_raw = np.ma.filled(ds_t.variables["tmp"][:], np.nan).astype(np.float32)
    p_raw = np.ma.filled(ds_p.variables["pre"][:], np.nan).astype(np.float32)

  if flip_lat:
    t_raw = t_raw[:, ::-1, :]
    p_raw = p_raw[:, ::-1, :]

  t_raw = t_raw.reshape(n_cru_yrs, 12, nlat, nlon)
  p_raw = p_raw.reshape(n_cru_yrs, 12, nlat, nlon)
  valid_land = np.isfinite(t_raw[0, 0]) & np.isfinite(p_raw[0, 0])

  if max(cru_years) >= 2026 and int(cru_all_yrs[-1]) == 2025:
    m_91_20 = (cru_all_yrs >= 1991) & (cru_all_yrs <= 2020)
    with np.errstate(all="ignore"):
      t_cru_91_20 = np.nanmean(t_raw[m_91_20], axis=0).astype(np.float32)
      p_cru_91_20 = np.maximum(0.0, np.nanmean(p_raw[m_91_20], axis=0)).astype(np.float32)
    t_2026, p_2026 = build_observed_2026_cru_slice(
      cfg,
      raw_cru_dir.parent / "cpc_2026",
      lat,
      lon,
      valid_land,
      t_cru_91_20,
      p_cru_91_20,
    )
    t_raw = np.concatenate([t_raw, t_2026[None, ...]], axis=0)
    p_raw = np.concatenate([p_raw, p_2026[None, ...]], axis=0)
    cru_all_yrs = np.append(cru_all_yrs, np.int32(2026))

  def window_mean_and_fill(arr: np.ndarray, mask_yrs: np.ndarray) -> np.ndarray:
    with np.errstate(all="ignore"):
      sub = np.nanmean(arr[mask_yrs], axis=0).astype(np.float32)
    out = np.empty_like(sub)
    for m in range(12):
      v = valid_land & np.isfinite(sub[m])
      out[m] = inpaint_periodic_2d(np.where(v, sub[m], 0.0), v, n_smooth=6)
    return out

  t_clim = np.empty((n_targets, 12, nlat, nlon), dtype=np.float32)
  p_clim = np.empty((n_targets, 12, nlat, nlon), dtype=np.float32)
  for ti, y in enumerate(cru_years):
    ymask = (cru_all_yrs >= y - hw) & (cru_all_yrs <= y + hw)
    t_clim[ti] = window_mean_and_fill(t_raw, ymask)
    p_clim[ti] = np.maximum(0.0, window_mean_and_fill(p_raw, ymask))

  m_70_00 = (cru_all_yrs >= wc_s) & (cru_all_yrs <= wc_e)
  m_60_90 = (cru_all_yrs >= cc_s) & (cru_all_yrs <= cc_e)
  t_ref_70_00 = window_mean_and_fill(t_raw, m_70_00)
  p_ref_70_00 = np.maximum(0.0, window_mean_and_fill(p_raw, m_70_00))
  t_ref_60_90 = window_mean_and_fill(t_raw, m_60_90)
  p_ref_60_90 = np.maximum(0.0, window_mean_and_fill(p_raw, m_60_90))

  out_npz.parent.mkdir(parents=True, exist_ok=True)
  np.savez_compressed(
    out_npz,
    years=np.asarray(cru_years, dtype=np.int32),
    lat=lat.astype(np.float32),
    lon=lon.astype(np.float32),
    T_clim=t_clim,
    P_clim=p_clim,
    T_ref_70_00=t_ref_70_00,
    P_ref_70_00=p_ref_70_00,
    T_ref_60_90=t_ref_60_90,
    P_ref_60_90=p_ref_60_90,
  )
  print(f"[CRU] Saved {out_npz} ({n_targets} timesteps, {nlat}x{nlon})")
  return {
    "years": np.asarray(cru_years, dtype=np.int32),
    "lat": lat.astype(np.float32),
    "lon": lon.astype(np.float32),
    "T_clim": t_clim,
    "P_clim": p_clim,
    "T_ref_70_00": t_ref_70_00,
    "P_ref_70_00": p_ref_70_00,
    "T_ref_60_90": t_ref_60_90,
    "P_ref_60_90": p_ref_60_90,
  }


def build_worldclim_reference(
  cfg: dict,
  wc_dir: Path,
  ccsm_data: dict,
  out_npz: Path,
) -> None:
  """Builds gap-free 4320x2160x12 WorldClim 2.1 modern reference over land and emergent paleoshelves."""
  ds_cfg = cfg["downscaling"]
  lapse = float(ds_cfg["lapse_rate_c_per_m"])
  p_floor = float(ds_cfg["precip_floor_mm_month"])
  r_min = float(ds_cfg["precip_ratio_min"])
  r_max = float(ds_cfg["precip_ratio_max"])

  lat_5m, lon_5m = hc.get_grid_coords(4320, 2160)
  h, w = 2160, 4320

  elev_raw = np.array(Image.open(wc_dir / "wc2.1_5m_elev.tif"), dtype=np.float32)
  valid_elev = elev_raw > -30000.0
  z_base = np.where(valid_elev, elev_raw, 0.0).astype(np.float32)

  # Coarse CCSM3 1960-1990 precipitation upsampled to 5' for precipitation ratio inpainting
  p_ccsm_5m = bilinear_upsample_periodic(
    ccsm_data["P_ref"],
    ccsm_data["lat"],
    ccsm_data["lon"],
    lat_5m,
    lon_5m,
  )

  t_base = np.empty((12, h, w), dtype=np.float32)
  p_base = np.empty((12, h, w), dtype=np.float32)

  for m in range(1, 13):
    t_raw = np.array(Image.open(wc_dir / f"wc2.1_5m_tavg_{m:02d}.tif"), dtype=np.float32)
    p_raw = np.array(Image.open(wc_dir / f"wc2.1_5m_prec_{m:02d}.tif"), dtype=np.float32)

    vt = (t_raw > -1e20) & np.isfinite(t_raw) & valid_elev
    t_sl = np.where(vt, t_raw + lapse * z_base, 0.0).astype(np.float32)
    t_sl_filled = inpaint_periodic_2d(t_sl, vt, n_smooth=8)
    t_base[m - 1] = t_sl_filled - lapse * z_base

    vp = (p_raw > -30000.0) & np.isfinite(p_raw)
    denom = np.maximum(p_ccsm_5m[m - 1], p_floor)
    ratio = np.where(vp, np.clip(p_raw / denom, r_min, r_max), 1.0).astype(np.float32)
    ratio_filled = inpaint_periodic_2d(ratio, vp, n_smooth=8)
    p_base[m - 1] = np.maximum(0.0, np.where(vp, p_raw, ratio_filled * p_ccsm_5m[m - 1]))
    print(f"  [WorldClim] month {m:02d}: T=[{t_base[m-1].min():.1f}, {t_base[m-1].max():.1f}] C, P_max={p_base[m-1].max():.0f} mm")

  if np.isnan(t_base).any() or np.isnan(p_base).any() or np.isnan(z_base).any():
    raise RuntimeError("NaN detected in gap-free WorldClim 2.1 reference!")

  out_npz.parent.mkdir(parents=True, exist_ok=True)
  np.savez(
    out_npz,
    T_base_5m=t_base,
    P_base_5m=p_base,
    Z_base_5m=z_base,
  )
  print(f"[WorldClim] Saved gap-free 5' reference {out_npz} (ZERO NaNs)")


def extract_beyer2020_holocene(cfg: dict, raw_dir: Path, out_npz: Path) -> dict:
  """Downloads Beyer2020 monthly NetCDF if missing and extracts gap-free Holocene climatologies."""
  url = str(cfg["sources"]["beyer2020_monthly_url"])
  nc_path = raw_dir / "Beyer2020_monthly_vars_v1.2.2.nc"
  nc_path.parent.mkdir(parents=True, exist_ok=True)

  if not nc_path.exists() or nc_path.stat().st_size < 900_000_000:
    tmp_path = raw_dir / "Beyer2020_monthly_vars_v1.2.2.nc.part"
    print(f"  [Beyer2020] Downloading {url} -> {nc_path} ...", flush=True)
    t0 = time.time()
    req = urllib.request.Request(url, headers={"User-Agent": "curl/8.4.0"})
    with urllib.request.urlopen(req, timeout=120) as resp, open(tmp_path, "wb") as fout:
      total = int(resp.headers.get("Content-Length") or 0)
      downloaded = 0
      last_pct = -1
      while True:
        chunk = resp.read(4 * 1024 * 1024)
        if not chunk:
          break
        fout.write(chunk)
        downloaded += len(chunk)
        if total > 0:
          pct = int((downloaded * 100) // total)
          if pct >= last_pct + 10:
            last_pct = pct
            print(f"    [Beyer2020] {pct:3d}% ({downloaded / 1e6:.1f} / {total / 1e6:.1f} MB)", flush=True)
    if tmp_path.stat().st_size < 900_000_000:
      raise RuntimeError(f"Downloaded Beyer2020 file unexpectedly small: {tmp_path.stat().st_size} bytes")
    shutil.move(str(tmp_path), str(nc_path))
    print(f"  [Beyer2020] Download complete in {time.time() - t0:.1f}s", flush=True)
  else:
    print(f"  [Beyer2020] Using cached {nc_path} ({nc_path.stat().st_size / 1e6:.1f} MB)", flush=True)

  with nc.Dataset(str(nc_path), "r") as ds:
    vnames = list(ds.variables.keys())
    lat_name = next(k for k in ("latitude", "lat") if k in vnames)
    lon_name = next(k for k in ("longitude", "lon") if k in vnames)
    time_name = "time" if "time" in vnames else next(k for k in vnames if "time" in k.lower())

    raw_lat = np.asarray(ds.variables[lat_name][:], dtype=np.float64)
    raw_lon = np.asarray(ds.variables[lon_name][:], dtype=np.float64)
    raw_time = np.asarray(ds.variables[time_name][:], dtype=np.float64)
    time_units = str(getattr(ds.variables[time_name], "units", ""))
    print(f"  [Beyer2020] time min={raw_time.min()}, max={raw_time.max()}, len={len(raw_time)}, units={time_units!r}")
    print(f"  [Beyer2020] sample vars: {[v for v in vnames if '01' in v or v in (lat_name, lon_name, time_name)]}")

    # Normalize time to signed calendar years CE (0 BP = 1950 AD)
    if raw_time.min() < -20000:
      bp_signed = raw_time.copy()
    else:
      bp_signed = -raw_time.copy()
    cal_years_all = np.rint(1950.0 + bp_signed).astype(np.int32)

    sel_idx = np.where((cal_years_all >= -11000) & (cal_years_all <= 2000))[0]
    order = sel_idx[np.argsort(cal_years_all[sel_idx])]
    years_cal = cal_years_all[order]
    print(f"  [Beyer2020] Selected {len(years_cal)} Holocene slices: {years_cal.tolist()}")

    flip_lat = bool(raw_lat[0] < raw_lat[-1])
    lat = raw_lat[::-1].copy() if flip_lat else raw_lat.copy()
    lon_wrapped = np.where(raw_lon >= 180.0, raw_lon - 360.0, raw_lon)
    lon_order = np.argsort(lon_wrapped)
    lon = lon_wrapped[lon_order].copy()
    nlat, nlon = len(lat), len(lon)

    t_prefix = "temperature_" if "temperature_01" in vnames else "temp_"
    p_prefix = "precipitation_" if "precipitation_01" in vnames else "prec_"
    nt = len(order)
    t_clim = np.empty((nt, 12, nlat, nlon), dtype=np.float32)
    p_clim = np.empty((nt, 12, nlat, nlon), dtype=np.float32)

    t0_v = np.ma.filled(ds.variables[f"{t_prefix}01"][order[-1], :, :], np.nan).astype(np.float32)
    t_kelvin = float(np.nanmedian(t0_v)) > 150.0
    p0_v = np.ma.filled(ds.variables[f"{p_prefix}01"][order[-1], :, :], np.nan).astype(np.float32)
    print(
      f"  [Beyer2020] Modern check m01: T median={float(np.nanmedian(t0_v)):.2f} "
      f"(kelvin={t_kelvin}), P median={float(np.nanmedian(p0_v)):.2f}, P p95={float(np.nanpercentile(p0_v[np.isfinite(p0_v)], 95)):.2f}"
    )

    for m in range(1, 13):
      vt = ds.variables[f"{t_prefix}{m:02d}"]
      vp = ds.variables[f"{p_prefix}{m:02d}"]
      t_slice = np.ma.filled(vt[order, :, :], np.nan).astype(np.float32)
      p_slice = np.ma.filled(vp[order, :, :], np.nan).astype(np.float32)
      if t_kelvin:
        t_slice = t_slice - 273.15
      if flip_lat:
        t_slice = t_slice[:, ::-1, :]
        p_slice = p_slice[:, ::-1, :]
      t_slice = t_slice[:, :, lon_order]
      p_slice = p_slice[:, :, lon_order]

      for ti in range(nt):
        tm = t_slice[ti]
        pm = np.maximum(0.0, p_slice[ti])
        valid_t = np.isfinite(tm)
        valid_p = np.isfinite(pm)
        t_clim[ti, m - 1] = inpaint_periodic_2d(np.where(valid_t, tm, 0.0), valid_t, n_smooth=6)
        p_clim[ti, m - 1] = np.maximum(
          0.0,
          inpaint_periodic_2d(np.where(valid_p, pm, 0.0), valid_p, n_smooth=6),
        )

  ref_idx = int(np.argmin(np.abs(years_cal - 1950)))
  t_ref = t_clim[ref_idx].copy()
  p_ref = p_clim[ref_idx].copy()
  print(f"  [Beyer2020] Reference slice year={int(years_cal[ref_idx])}, lat={lat[0]:.2f}..{lat[-1]:.2f}, lon={lon[0]:.2f}..{lon[-1]:.2f}")

  out_npz.parent.mkdir(parents=True, exist_ok=True)
  np.savez_compressed(
    out_npz,
    years_cal=years_cal,
    lat=lat.astype(np.float32),
    lon=lon.astype(np.float32),
    T_clim=t_clim,
    P_clim=p_clim,
    T_ref=t_ref,
    P_ref=p_ref,
  )
  print(f"[Beyer2020] Saved {out_npz} ({nt} timesteps, {nlat}x{nlon}, ZERO NaNs)")
  return {
    "years_cal": years_cal,
    "lat": lat.astype(np.float32),
    "lon": lon.astype(np.float32),
    "T_clim": t_clim,
    "P_clim": p_clim,
    "T_ref": t_ref,
    "P_ref": p_ref,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description="Extract climate pipeline climatologies.")
  parser.add_argument("--beyer-only", action="store_true", help="Only extract Beyer2020 Holocene climatologies")
  parser.add_argument("--cru-only", action="store_true", help="Only extract CRU TS 4.10 climatologies")
  args = parser.parse_args()

  paths = hc.resolve_paths("climate")
  cfg = hc.load_json5("climate_config.json5")
  years = hc.get_timestep_years()

  raw_dir = paths["raw_dir"]
  inter_dir = paths["intermediate_dir"]

  if args.beyer_only:
    print("=== Step B4: Extracting Beyer2020 Holocene climatologies ===")
    extract_beyer2020_holocene(cfg, raw_dir, inter_dir / "beyer2020_holocene_climatologies.npz")
    return

  if args.cru_only:
    print("=== Step B2: Extracting CRU TS 4.10 climatologies ===")
    extract_cru_climatologies(cfg, years, raw_dir / "cru", inter_dir / "cru_climatologies.npz")
    return

  print("=== Step B1: Extracting CCSM3 TraCE-21ka climatologies ===")
  ccsm_npz = inter_dir / "ccsm3_climatologies.npz"
  ccsm_data = extract_ccsm3_climatologies(cfg, years, raw_dir / "trace21k", ccsm_npz)

  print("=== Step B2: Extracting CRU TS 4.10 climatologies ===")
  cru_npz = inter_dir / "cru_climatologies.npz"
  extract_cru_climatologies(cfg, years, raw_dir / "cru", cru_npz)

  print("=== Step B3: Building gap-free WorldClim 2.1 5' modern reference ===")
  wc_npz = inter_dir / "worldclim_base_5m.npz"
  build_worldclim_reference(cfg, raw_dir / "worldclim", ccsm_data, wc_npz)

  print("=== Step B4: Extracting Beyer2020 Holocene climatologies ===")
  extract_beyer2020_holocene(cfg, raw_dir, inter_dir / "beyer2020_holocene_climatologies.npz")

  print("=== Step B complete ===")


if __name__ == "__main__":
  main()
