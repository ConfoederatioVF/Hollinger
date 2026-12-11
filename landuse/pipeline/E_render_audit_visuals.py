"""Visual Spot-Check Renderer (Pass-4) for Hollinger Land-Use Indicators.

Strictly restricted to PNG visualisation via matplotlib/PIL (no quantitative auditing).
Generates:
  1. <id>_global_comparison.png
  2. <id>_islands_coasts_paleo.png
under tests/diagnostics/landuse/<id>/spot_checks/.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import subprocess

import matplotlib
matplotlib.use("Agg")
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import netCDF4 as nc
import numpy as np

BASE_DIR = Path(__file__).resolve().parents[2]


def _load_json5(name: str) -> dict:
  raw = subprocess.check_output(
    ["node", "-e", "const j=require('json5'),f=require('fs');console.log(JSON.stringify(j.parse(f.readFileSync(process.argv[1],'utf8'))))", str(BASE_DIR / "common" / name)],
    text=True,
  )
  return json.loads(raw)

GRID_H = 2160
GRID_W = 4320


def format_hyde_year(year: int) -> str:
  return f"{year}AD" if year >= 0 else f"{abs(year)}BC"


def load_hyde35_years() -> list[int]:
  years = list(range(-10000, -999, 1000))
  years.extend(range(0, 1701, 100))
  years.extend(range(1710, 1951, 10))
  years.extend(range(1951, 2026, 1))
  return years


def load_esri_asc(path: Path) -> np.ndarray:
  with path.open("r", encoding="utf-8") as fh:
    header = {}
    for _ in range(6):
      parts = fh.readline().strip().split()
      if len(parts) >= 2:
        header[parts[0].lower()] = float(parts[1])
    nodata = header.get("nodata_value", -9999.0)
    arr = np.loadtxt(fh, dtype=np.float32)
  arr = arr.reshape((GRID_H, GRID_W))
  arr = np.where(np.isfinite(arr) & (arr != nodata) & (arr > 0.0), arr, 0.0)
  return arr


def load_hyde_slice(ind_cfg: dict, year: int, cfg: dict, hyde_years: list[int]) -> np.ndarray | None:
  ind_id = ind_cfg["id"]
  if ind_id == "shifting":
    tok = format_hyde_year(year)
    asc_path = (BASE_DIR / cfg["sources"]["hyde33_dir_rel"] / f"{tok}_lu" / f"shifting{tok}.asc").resolve()
    if not asc_path.exists():
      return None
    return load_esri_asc(asc_path)

  if year not in hyde_years:
    return None
  hy_idx = hyde_years.index(year)
  hyde_dir = (BASE_DIR / cfg["sources"]["hyde35_dir_rel"]).resolve()

  if ind_id == "conv_rangeland":
    with nc.Dataset(str(hyde_dir / "grazing_land.nc"), "r") as ds_g, \
         nc.Dataset(str(hyde_dir / "pasture.nc"), "r") as ds_p, \
         nc.Dataset(str(hyde_dir / "rangeland.nc"), "r") as ds_r:
      g = np.asarray(ds_g.variables["grazing_land"][hy_idx, :, :], dtype=np.float32)
      p = np.asarray(ds_p.variables["pasture"][hy_idx, :, :], dtype=np.float32)
      r = np.asarray(ds_r.variables["rangeland"][hy_idx, :, :], dtype=np.float32)
    g = np.where(np.isfinite(g) & (g > 0.0), g, 0.0)
    p = np.where(np.isfinite(p) & (p > 0.0), p, 0.0)
    r = np.where(np.isfinite(r) & (r > 0.0), r, 0.0)
    return np.maximum(0.0, g - p - r)

  hyde_nc = ind_cfg.get("hyde35_nc")
  hyde_var = ind_cfg.get("hyde35_var")
  if not hyde_nc or not hyde_var:
    return None
  with nc.Dataset(str(hyde_dir / hyde_nc), "r") as ds_h:
    arr = np.asarray(ds_h.variables[hyde_var][hy_idx, :, :], dtype=np.float32)
  return np.where(np.isfinite(arr) & (arr > 0.0), arr, 0.0)


def downsample_mean(arr: np.ndarray, factor: int = 3) -> np.ndarray:
  h = GRID_H // factor
  w = GRID_W // factor
  return arr[:h * factor, :w * factor].reshape(h, factor, w, factor).mean(axis=(1, 3))


def get_land_slice(la_var, la_years: list[int], year: int) -> np.ndarray:
  idx = la_years.index(2025) if year >= 2025 else la_years.index(year)
  raw = np.asarray(la_var[idx, :, :], dtype=np.float32)
  return np.where(np.isfinite(raw) & (raw > 0.0), raw, 0.0)


def bbox_to_slices(lat_min: float, lat_max: float, lon_min: float, lon_max: float):
  r0 = max(0, int(np.floor(((90.0 - lat_max) / 180.0) * GRID_H)))
  r1 = min(GRID_H, int(np.ceil(((90.0 - lat_min) / 180.0) * GRID_H)))
  c0 = max(0, int(np.floor(((lon_min + 180.0) / 360.0) * GRID_W)))
  c1 = min(GRID_W, int(np.ceil(((lon_max + 180.0) / 360.0) * GRID_W)))
  extent = [
    -180.0 + c0 * (360.0 / GRID_W),
    -180.0 + c1 * (360.0 / GRID_W),
    90.0 - r1 * (180.0 / GRID_H),
    90.0 - r0 * (180.0 / GRID_H),
  ]
  return slice(r0, r1), slice(c0, c1), extent


def render_global_comparison(ind_cfg: dict, cfg: dict, ds_hol, ds_la, hol_years: list[int], la_years: list[int], hyde_years: list[int], out_dir: Path) -> Path:
  ind_id = ind_cfg["id"]
  var_name = ind_cfg["var_name"]
  hol_var = ds_hol.variables[var_name]
  la_var = ds_la.variables["land_area"]

  comp_years = [1700, 1950, 2000, 2023 if ind_id == "shifting" else 2025]
  rows = len(comp_years) + 1

  fig, axes = plt.subplots(rows, 3, figsize=(18, 3.3 * rows), dpi=150, constrained_layout=True)
  fig.suptitle(f"Hollinger '{ind_id}' Global Comparison vs HYDE & 2026 Continuity (km2/cell)", fontsize=14, fontweight="bold")

  cmap_val = plt.get_cmap("YlOrRd").copy()
  cmap_val.set_bad(color="#d9e3ec")
  cmap_val.set_under(color="#f0f0ed")

  cmap_res = plt.get_cmap("RdBu_r").copy()
  cmap_res.set_bad(color="#d9e3ec")

  # Estimate shared vmax from last comparison year
  ref_idx = hol_years.index(comp_years[-1])
  ref_arr = np.asarray(hol_var[ref_idx, :, :], dtype=np.float32)
  vmax_val = max(1.0, float(np.percentile(ref_arr[ref_arr > 0.0], 99.5)) if np.any(ref_arr > 0.0) else 10.0)
  norm_val = mcolors.SymLogNorm(linthresh=0.05, linscale=0.6, vmin=0.0, vmax=vmax_val, base=10)
  norm_res = mcolors.SymLogNorm(linthresh=0.05, linscale=0.6, vmin=-vmax_val, vmax=vmax_val, base=10)

  for r_idx, yr in enumerate(comp_years):
    t_idx = hol_years.index(yr)
    hol = np.asarray(hol_var[t_idx, :, :], dtype=np.float32)
    la = get_land_slice(la_var, la_years, yr)
    hyde = load_hyde_slice(ind_cfg, yr, cfg, hyde_years)
    if hyde is None:
      hyde = np.zeros_like(hol)

    hol_ds = downsample_mean(hol, 3)
    hyde_ds = downsample_mean(hyde, 3)
    la_ds = downsample_mean(la, 3)
    res_ds = hol_ds - hyde_ds

    land_mask = (la_ds > 0.0)
    hol_m = np.ma.masked_where(~land_mask, hol_ds)
    hyde_m = np.ma.masked_where(~land_mask, hyde_ds)
    res_m = np.ma.masked_where(~land_mask & (np.abs(res_ds) < 1e-6), res_ds)

    sum_hol = float(np.sum(hol)) / 1e4
    sum_hyde = float(np.sum(hyde)) / 1e4

    im0 = axes[r_idx, 0].imshow(hol_m, cmap=cmap_val, norm=norm_val, extent=[-180, 180, -90, 90], interpolation="nearest")
    axes[r_idx, 0].set_title(f"Hollinger {ind_id} ({yr}) | {sum_hol:.2f} Mha", fontsize=10)

    axes[r_idx, 1].imshow(hyde_m, cmap=cmap_val, norm=norm_val, extent=[-180, 180, -90, 90], interpolation="nearest")
    axes[r_idx, 1].set_title(f"HYDE Reference ({yr}) | {sum_hyde:.2f} Mha", fontsize=10)

    im2 = axes[r_idx, 2].imshow(res_m, cmap=cmap_res, norm=norm_res, extent=[-180, 180, -90, 90], interpolation="nearest")
    axes[r_idx, 2].set_title(f"Signed Residual (Hol - HYDE, {yr})", fontsize=10)

    for c_idx in range(3):
      axes[r_idx, c_idx].set_ylim(-60, 84)
      axes[r_idx, c_idx].set_xticks([])
      axes[r_idx, c_idx].set_yticks([])

  # Bottom row: 2026 vs 2025 continuity
  idx_25 = hol_years.index(2025)
  idx_26 = hol_years.index(2026)
  h25 = np.asarray(hol_var[idx_25, :, :], dtype=np.float32)
  h26 = np.asarray(hol_var[idx_26, :, :], dtype=np.float32)
  la25 = get_land_slice(la_var, la_years, 2025)

  h25_ds = downsample_mean(h25, 3)
  h26_ds = downsample_mean(h26, 3)
  la25_ds = downsample_mean(la25, 3)
  d26_ds = h26_ds - h25_ds
  mask25 = (la25_ds > 0.0)

  delta_vmax = max(0.2, float(np.percentile(np.abs(d26_ds[mask25]), 99.5)) if np.any(mask25) else 1.0)
  norm_delta = mcolors.SymLogNorm(linthresh=0.01, linscale=0.6, vmin=-delta_vmax, vmax=delta_vmax, base=10)

  axes[rows - 1, 0].imshow(np.ma.masked_where(~mask25, h26_ds), cmap=cmap_val, norm=norm_val, extent=[-180, 180, -90, 90], interpolation="nearest")
  axes[rows - 1, 0].set_title(f"Hollinger {ind_id} (2026) | {float(np.sum(h26))/1e4:.2f} Mha", fontsize=10)

  axes[rows - 1, 1].imshow(np.ma.masked_where(~mask25, h25_ds), cmap=cmap_val, norm=norm_val, extent=[-180, 180, -90, 90], interpolation="nearest")
  axes[rows - 1, 1].set_title(f"Hollinger {ind_id} (2025) | {float(np.sum(h25))/1e4:.2f} Mha", fontsize=10)

  im_d = axes[rows - 1, 2].imshow(np.ma.masked_where(~mask25, d26_ds), cmap=cmap_res, norm=norm_delta, extent=[-180, 180, -90, 90], interpolation="nearest")
  axes[rows - 1, 2].set_title("2026 - 2025 Delta (km2/cell)", fontsize=10)

  for c_idx in range(3):
    axes[rows - 1, c_idx].set_ylim(-60, 84)
    axes[rows - 1, c_idx].set_xticks([])
    axes[rows - 1, c_idx].set_yticks([])

  cb0 = fig.colorbar(im0, ax=axes[:, :2], orientation="horizontal", fraction=0.025, pad=0.02, label="Area (km2 per 5-arcmin cell)")
  cb0.set_ticks([0, 0.1, 1, 10])
  cb1 = fig.colorbar(im2, ax=axes[:, 2], orientation="horizontal", fraction=0.025, pad=0.02, label="Residual / Delta (km2 per cell)")
  cb1.set_ticks([-10, -1, 0, 1, 10])

  out_path = out_dir / f"{ind_id}_global_comparison.png"
  fig.savefig(out_path, dpi=150)
  plt.close(fig)
  return out_path


def render_islands_coasts_paleo(ind_cfg: dict, cfg: dict, ds_hol, ds_la, hol_years: list[int], la_years: list[int], hyde_years: list[int], hyde_maxln: np.ndarray, out_dir: Path) -> Path:
  ind_id = ind_cfg["id"]
  var_name = ind_cfg["var_name"]
  hol_var = ds_hol.variables[var_name]
  la_var = ds_la.variables["land_area"]

  # Native 5-arcminute zoom panels: (title, year, bbox, mode)
  # mode = "area" (km2/cell) or "intensity" (val / land_area with hyde_maxln contour)
  panels = [
    ("Maldives (2025)", 2025, (-0.3, 7.6, 72.1, 74.3), "intensity"),
    ("Micronesia (2025)", 2025, (1.0, 10.5, 137.0, 163.5), "area"),
    ("Netherlands / Flevoland (2025)", 2025, (51.3, 53.6, 3.3, 7.3), "intensity"),
    ("Singapore (2025)", 2025, (1.05, 1.55, 103.5, 104.2), "intensity"),
    ("Pearl River Delta (2025)", 2025, (21.8, 23.5, 112.8, 114.6), "intensity"),
    ("Mesopotamia (-5000)", -5000, (29.0, 35.0, 42.5, 49.5), "area"),
    ("Mesopotamia (0 AD)", 0, (29.0, 35.0, 42.5, 49.5), "area"),
    ("Mesopotamia (2025)", 2025, (29.0, 35.0, 42.5, 49.5), "intensity"),
    ("Doggerland (-8000)", -8000, (51.0, 58.0, -1.0, 9.0), "area"),
    ("Sundaland (-10000)", -10000, (-8.0, 8.0, 95.0, 119.0), "area"),
    ("Sundaland (-6000)", -6000, (-8.0, 8.0, 95.0, 119.0), "area"),
    ("Louisiana Coast (2000) d=val/la", 2000, (28.6, 30.3, -91.4, -88.8), "intensity"),
    ("NYC / Long Island (2000) d=val/la", 2000, (40.3, 41.1, -74.3, -72.7), "intensity"),
    ("Helsinki Coast (2000) d=val/la", 2000, (59.8, 60.5, 24.3, 25.7), "intensity"),
    ("Prudhoe Bay AK (2025) d=val/la", 2025, (69.8, 70.7, -149.5, -147.0), "intensity"),
    ("Gulf Coast / Houston (2025) d=val/la", 2025, (28.8, 30.1, -95.6, -93.7), "intensity"),
  ]

  slice_cache = {}
  la_cache = {}
  needed_years = sorted({p[1] for p in panels})
  for yr in needed_years:
    t_idx = hol_years.index(yr)
    slice_cache[yr] = np.asarray(hol_var[t_idx, :, :], dtype=np.float32)
    la_cache[yr] = get_land_slice(la_var, la_years, yr)

  extra_rows = 4 if ind_id == "shifting" else 0
  base_rows = 4
  total_rows = base_rows + extra_rows

  fig, axes = plt.subplots(total_rows, 4, figsize=(18, 4.0 * total_rows), dpi=150, constrained_layout=True)
  fig.suptitle(f"Hollinger '{ind_id}' Native 5-arcmin Islands, Paleo-Shelves & Coastal Sliver Spot Checks", fontsize=14, fontweight="bold")

  cmap_int = plt.get_cmap("inferno_r").copy()
  cmap_int.set_bad(color="#c7d5e2")
  cmap_int.set_under(color="#eef0ec")

  cmap_area = plt.get_cmap("YlOrRd").copy()
  cmap_area.set_bad(color="#c7d5e2")
  cmap_area.set_under(color="#eef0ec")

  for idx, (title, yr, bbox, mode) in enumerate(panels):
    r_ax = idx // 4
    c_ax = idx % 4
    ax = axes[r_ax, c_ax]

    rs, cs, ext = bbox_to_slices(*bbox)
    sub_val = slice_cache[yr][rs, cs]
    sub_la = la_cache[yr][rs, cs]
    sub_maxln = hyde_maxln[rs, cs]
    land_mask = sub_la > 0.0

    if mode == "intensity":
      with np.errstate(divide="ignore", invalid="ignore"):
        dens = np.where(land_mask, sub_val / np.maximum(sub_la, 1e-6), np.nan)
      disp = np.ma.masked_where(~land_mask, dens)
      ax.imshow(disp, cmap=cmap_int, vmin=0.001, vmax=1.0, extent=ext, interpolation="nearest", aspect="auto")
      # Outline HYDE core vs marginal coastal cells (maxln > 0 boundary)
      if np.any(sub_maxln > 0.0) and np.any((sub_maxln == 0.0) & land_mask):
        ax.contour((sub_maxln > 0.0).astype(float), levels=[0.5], colors="#00b4d8", linewidths=0.8, extent=ext, origin="upper")
      max_d = float(np.nanmax(dens)) if np.any(land_mask) else 0.0
      ax.set_title(f"{title}\nmax d={max_d:.3f} | sum={float(np.sum(sub_val)):.1f} km2", fontsize=9.5)
    else:
      vmax_p = max(0.05, float(np.max(sub_val)) if np.any(sub_val > 0.0) else 0.1)
      disp = np.ma.masked_where(~land_mask, sub_val)
      ax.imshow(disp, cmap=cmap_area, vmin=1e-5, vmax=vmax_p, extent=ext, interpolation="nearest", aspect="auto")
      ax.set_title(f"{title}\nsum={float(np.sum(sub_val)):.2f} km2 | la={float(np.sum(sub_la)):.0f} km2", fontsize=9.5)

    ax.set_xticks([])
    ax.set_yticks([])

  # For shifting, append 4 rows (pairs of HYDE 3.3 1-deg vs Hollinger 5-arcmin) across Amazon, Congo, Borneo, PNG
  if ind_id == "shifting":
    sh_yr = 2000
    t_sh = hol_years.index(sh_yr)
    hol_sh = np.asarray(hol_var[t_sh, :, :], dtype=np.float32)
    la_sh = get_land_slice(la_var, la_years, sh_yr)
    hyde_sh = load_hyde_slice(ind_cfg, sh_yr, cfg, hyde_years)
    if hyde_sh is None:
      hyde_sh = np.zeros_like(hol_sh)

    sh_regions = [
      ("Amazon Basin (2000)", (-15.0, 5.0, -76.0, -48.0)),
      ("Congo Basin (2000)", (-10.0, 6.0, 10.0, 32.0)),
      ("Borneo (2000)", (-4.5, 7.5, 108.5, 119.5)),
      ("PNG / Melanesia (2000)", (-11.0, 0.0, 132.0, 154.0)),
    ]
    for s_idx, (rname, s_bbox) in enumerate(sh_regions):
      row_i = base_rows + s_idx
      rs, cs, ext = bbox_to_slices(*s_bbox)
      sub_hol = hol_sh[rs, cs]
      sub_hyde = hyde_sh[rs, cs]
      sub_la = la_sh[rs, cs]
      mask_l = sub_la > 0.0
      vmax_s = max(1.0, float(np.percentile(sub_hol[sub_hol > 0.0], 99.0)) if np.any(sub_hol > 0.0) else 5.0)

      axes[row_i, 0].imshow(np.ma.masked_where(~mask_l, sub_hyde), cmap=cmap_area, vmin=0.01, vmax=vmax_s, extent=ext, interpolation="nearest", aspect="auto")
      axes[row_i, 0].set_title(f"{rname}: HYDE 3.3 (1-deg blocks)", fontsize=9.5)

      axes[row_i, 1].imshow(np.ma.masked_where(~mask_l, sub_hol), cmap=cmap_area, vmin=0.01, vmax=vmax_s, extent=ext, interpolation="nearest", aspect="auto")
      axes[row_i, 1].set_title(f"{rname}: Hollinger (5-arcmin)", fontsize=9.5)

      with np.errstate(divide="ignore", invalid="ignore"):
        d_hol = np.where(mask_l, sub_hol / np.maximum(sub_la, 1e-6), np.nan)
        diff_sh = sub_hol - sub_hyde
      axes[row_i, 2].imshow(np.ma.masked_where(~mask_l, d_hol), cmap=cmap_int, vmin=0.001, vmax=0.6, extent=ext, interpolation="nearest", aspect="auto")
      axes[row_i, 2].set_title(f"{rname}: Intensity (val/la)", fontsize=9.5)

      axes[row_i, 3].imshow(np.ma.masked_where(~mask_l, diff_sh), cmap="RdBu_r", vmin=-vmax_s * 0.5, vmax=vmax_s * 0.5, extent=ext, interpolation="nearest", aspect="auto")
      axes[row_i, 3].set_title(f"{rname}: Hollinger - HYDE 3.3", fontsize=9.5)

      for c_ax in range(4):
        axes[row_i, c_ax].set_xticks([])
        axes[row_i, c_ax].set_yticks([])

  out_path = out_dir / f"{ind_id}_islands_coasts_paleo.png"
  fig.savefig(out_path, dpi=150)
  plt.close(fig)
  return out_path


def render_artefact_remediation_sheet(
  ind_cfg: dict,
  cfg: dict,
  ds_hol,
  ds_la,
  hol_years: list[int],
  la_years: list[int],
  hyde_years: list[int],
  out_dir: Path,
) -> Path:
  ind_id = ind_cfg["id"]
  var_name = ind_cfg["var_name"]
  hol_var = ds_hol.variables[var_name]
  la_var = ds_la.variables["land_area"]

  if ind_id == "shifting":
    panels = [
      ("Amazon 900 AD", 900, (-15.0, 5.0, -76.0, -48.0)),
      ("Congo 900 AD", 900, (-10.0, 6.0, 10.0, 32.0)),
      ("Borneo 2000 AD", 2000, (-4.5, 7.5, 108.5, 119.5)),
      ("SE Asia / Mainland 2000 AD", 2000, (8.0, 26.0, 92.0, 110.0)),
    ]
  else:
    panels = [
      ("Mongolia & Inner Mongolia (900 AD)", 900, (41.0, 53.0, 87.0, 120.0)),
      ("W. Mongolia Checkerboard Zoom (900 AD)", 900, (46.0, 49.5, 95.0, 101.0)),
      ("Eurasian Steppe / Sahel / Andes (900 AD)", 900, (-30.0, 62.0, -82.0, 125.0)),
      ("India & Deccan (900 AD)", 900, (6.0, 32.0, 68.0, 96.0)),
      ("India & Deccan (2025 AD)", 2025, (6.0, 32.0, 68.0, 96.0)),
      ("Xinjiang & Tarim / Gansu (2025 AD)", 2025, (34.0, 48.0, 74.0, 102.0)),
    ]

  rows = len(panels)
  fig, axes = plt.subplots(rows, 2, figsize=(13, 3.5 * rows), dpi=140, constrained_layout=True)
  fig.suptitle(f"Hollinger '{ind_id}' Border, Block & Checkerboard Remediation: Raw HYDE vs Hollinger (log1p(v*2))", fontsize=13, fontweight="bold")

  cmap_p = plt.get_cmap("inferno").copy()
  cmap_p.set_bad(color="#20242a")
  cmap_p.set_under(color="#30343a")

  needed_years = sorted({p[1] for p in panels})
  cache_hol = {}
  cache_hyde = {}
  cache_la = {}
  for yr in needed_years:
    ti = hol_years.index(yr)
    cache_hol[yr] = np.asarray(hol_var[ti, :, :], dtype=np.float32)
    cache_la[yr] = get_land_slice(la_var, la_years, yr)
    h_sl = load_hyde_slice(ind_cfg, yr, cfg, hyde_years)
    cache_hyde[yr] = h_sl if h_sl is not None else np.zeros_like(cache_hol[yr])

  for r_idx, (title, yr, bbox) in enumerate(panels):
    rs, cs, ext = bbox_to_slices(*bbox)
    sub_la = cache_la[yr][rs, cs]
    sub_hyde = np.where(sub_la > 0.0, cache_hyde[yr][rs, cs], 0.0)
    sub_hol = np.where(sub_la > 0.0, cache_hol[yr][rs, cs], 0.0)

    p_hyde = np.log1p(np.maximum(0.0, sub_hyde) * 2.0)
    p_hol = np.log1p(np.maximum(0.0, sub_hol) * 2.0)
    vmax_p = max(1.0, float(np.max(p_hyde)), float(np.max(p_hol)))
    mask_l = sub_la > 0.0

    for c_idx, (arr, tag) in enumerate([(p_hyde, "Raw HYDE"), (p_hol, "Hollinger Harmonised")]):
      ax = axes[r_idx, c_idx]
      disp = np.ma.masked_where(~mask_l, arr)
      ax.imshow(disp, cmap=cmap_p, vmin=0.005, vmax=vmax_p, extent=ext, interpolation="nearest", aspect="auto")
      ax.set_title(f"{title} — {tag}", fontsize=9.5)
      ax.set_xticks([])
      ax.set_yticks([])

  out_path = out_dir / f"{ind_id}_artefact_remediation.png"
  fig.savefig(out_path, dpi=140)
  plt.close(fig)
  return out_path


def render_indicator_worker(task: tuple) -> str:
  ind_cfg, cfg, hyde_years, hyde_maxln = task
  ind_id = ind_cfg["id"]
  nc_path = BASE_DIR / "exports" / ind_cfg["nc_filename"]
  if not nc_path.exists():
    return f"[E_visuals] Skipping '{ind_id}': missing {nc_path}"

  out_dir = BASE_DIR / "tests" / "diagnostics" / "landuse" / ind_id / "spot_checks"
  out_dir.mkdir(parents=True, exist_ok=True)

  with nc.Dataset(str(BASE_DIR / cfg["sources"]["landarea_nc_rel"]), "r") as ds_la, \
       nc.Dataset(str(nc_path), "r") as ds_hol:
    la_years = [int(x) for x in ds_la.variables["time"][:]]
    hol_years = [int(x) for x in ds_hol.variables["time"][:]]
    p1 = render_global_comparison(ind_cfg, cfg, ds_hol, ds_la, hol_years, la_years, hyde_years, out_dir)
    p2 = render_islands_coasts_paleo(ind_cfg, cfg, ds_hol, ds_la, hol_years, la_years, hyde_years, hyde_maxln, out_dir)
    p3 = render_artefact_remediation_sheet(ind_cfg, cfg, ds_hol, ds_la, hol_years, la_years, hyde_years, out_dir)
  return f"[E_visuals] Rendered {p1.name}, {p2.name} & {p3.name} for '{ind_id}'"


def main() -> int:
  parser = argparse.ArgumentParser(description="Pass-4 Visual Spot-Check Renderer for landuse_Hollinger.")
  parser.add_argument("--indicator", type=str, default=None, help="Single indicator ID (or comma-separated)")
  parser.add_argument("--all", action="store_true", help="Render all 14 indicators")
  parser.add_argument("--workers", type=int, default=8, help="Parallel worker processes")
  args = parser.parse_args()

  cfg = _load_json5("landuse_config.json5")
  if args.indicator and args.indicator.lower() != "all":
    req = {x.strip() for x in args.indicator.split(",") if x.strip()}
    targets = [ind for ind in cfg["indicators"] if ind["id"] in req]
  else:
    targets = list(cfg["indicators"])

  if not targets:
    print("[E_visuals] No matching indicators found.")
    return 1

  hyde_years = load_hyde35_years()
  hyde_maxln = np.fromfile(str(BASE_DIR / "landuse" / "2.intermediates" / "hyde_maxln.f32"), dtype=np.float32).reshape((GRID_H, GRID_W))
  tasks = [(ind_cfg, cfg, hyde_years, hyde_maxln) for ind_cfg in targets]
  n_workers = max(1, min(args.workers, len(tasks)))

  if n_workers == 1:
    for t in tasks:
      print(render_indicator_worker(t))
  else:
    with ProcessPoolExecutor(max_workers=n_workers) as pool:
      for msg in pool.map(render_indicator_worker, tasks):
        print(msg)

  return 0


if __name__ == "__main__":
  raise SystemExit(main())
