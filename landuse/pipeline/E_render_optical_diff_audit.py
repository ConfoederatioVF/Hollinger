"""PyTorch CUDA Optical Diff Audit Renderer & Quantitative Sharpness/Spillover Analyser.

Computes GPU-accelerated (RTX 4080 SUPER via torch.cuda, with automatic NumPy fallback)
optical similarity, coverage IoU, spillover/erasure, Sobel gradient sharpness, and habitation
integrity metrics across canonical epochs, writing:
  tests/diagnostics/landuse/<id>/optical_diff/optical_metrics.json
  tests/diagnostics/landuse/<id>/optical_diff/optical_diff_<yr>.png
for each indicator across ProcessPoolExecutor(max_workers=8).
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

try:
  import torch
  import torch.nn.functional as F
  HAS_TORCH = True
except Exception:
  HAS_TORCH = False

BASE_DIR = Path(__file__).resolve().parents[2]


def _load_json5(name: str) -> dict:
  raw = subprocess.check_output(
    ["node", "-e", "const j=require('json5'),f=require('fs');console.log(JSON.stringify(j.parse(f.readFileSync(process.argv[1],'utf8'))))", str(BASE_DIR / "common" / name)],
    text=True,
  )
  return json.loads(raw)

GRID_H = 2160
GRID_W = 4320

REGIONS = [
  ("Global (-60..84, -180..180)", (-60.0, 84.0, -180.0, 180.0)),
  ("Central Africa (-15..15, 5..42)", (-15.0, 15.0, 5.0, 42.0)),
  ("Balkans, Levant, Iran & Yemen (11..48, 12..62)", (11.0, 48.0, 12.0, 62.0)),
  ("Mongolia, Xinjiang & Steppe (36..56, 74..122)", (36.0, 56.0, 74.0, 122.0)),
  ("South Asia & India (6..34, 66..96)", (6.0, 34.0, 66.0, 96.0)),
  ("Western Europe & Coasts (42..62, -12..20)", (42.0, 62.0, -12.0, 20.0)),
  ("SE Asia, Borneo & Pacific SIDS (-18..22, 94..165)", (-18.0, 22.0, 94.0, 165.0)),
  ("Habitation Check: High Arctic (68..84, -85..40)", (68.0, 84.0, -85.0, 40.0)),
]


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
  return np.where(np.isfinite(arr) & (arr != nodata) & (arr > 0.0), arr, 0.0)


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


def bbox_to_slices(lat_min: float, lat_max: float, lon_min: float, lon_max: float):
  r0 = max(0, min(GRID_H - 1, int(np.floor((90.0 - lat_max) * 12.0))))
  r1 = max(r0 + 1, min(GRID_H, int(np.ceil((90.0 - lat_min) * 12.0))))
  c0 = max(0, min(GRID_W - 1, int(np.floor((lon_min + 180.0) * 12.0))))
  c1 = max(c0 + 1, min(GRID_W, int(np.ceil((lon_max + 180.0) * 12.0))))
  ext = (-180.0 + c0 / 12.0, -180.0 + c1 / 12.0, 90.0 - r1 / 12.0, 90.0 - r0 / 12.0)
  return slice(r0, r1), slice(c0, c1), ext


def build_sids_allowed_mask(cfg: dict, la2025: np.ndarray, ghsl25: np.ndarray, ext_iso: np.ndarray) -> np.ndarray:
  sids_fallback = np.zeros((GRID_H, GRID_W), dtype=bool)
  for reg in cfg.get("small_island_regions", []):
    iso_num = int(reg["iso_num"])
    reg_mask = np.zeros((GRID_H, GRID_W), dtype=bool)
    for lat0, lat1, lon0, lon1 in reg.get("boxes", []):
      rs, cs, _ = bbox_to_slices(lat0, lat1, lon0, lon1)
      reg_mask[rs, cs] = True
    reg_mask &= (ext_iso == iso_num) & (la2025 > 0.0)
    if np.any(reg_mask) and not np.any(reg_mask & (ghsl25 >= 1.0)):
      sids_fallback |= reg_mask
  return sids_fallback


def sobel_grad_mag_torch(arr: np.ndarray, device: torch.device) -> np.ndarray:
  t = torch.from_numpy(arr.astype(np.float32, copy=False)).to(device=device).unsqueeze(0).unsqueeze(0)
  kx = torch.tensor([[-1.0, 0.0, 1.0], [-2.0, 0.0, 2.0], [-1.0, 0.0, 1.0]], device=device, dtype=torch.float32).view(1, 1, 3, 3) / 8.0
  ky = torch.tensor([[-1.0, -2.0, -1.0], [0.0, 0.0, 0.0], [1.0, 2.0, 1.0]], device=device, dtype=torch.float32).view(1, 1, 3, 3) / 8.0
  gx = F.conv2d(t, kx, padding=1)
  gy = F.conv2d(t, ky, padding=1)
  g = torch.sqrt(gx * gx + gy * gy).squeeze(0).squeeze(0)
  return g.detach().cpu().numpy()


def compute_epoch_metrics(
  ind_id: str,
  yr: int,
  hol: np.ndarray,
  hyde: np.ndarray,
  la: np.ndarray,
  hyde_maxln: np.ndarray,
  core_dist: np.ndarray,
  la2025: np.ndarray,
  ghsl25: np.ndarray,
  sids_fallback: np.ndarray,
  lat2d: np.ndarray,
  use_cuda: bool,
) -> dict:
  is_shift = (ind_id == "shifting")
  ant_px = int(np.count_nonzero((lat2d <= -60.0) & (hol > 0.0)))
  pre1900_arc = int(np.count_nonzero((yr < 1900) & (hyde_maxln <= 0.0) & (core_dist > 3.0) & (lat2d >= 70.0) & (hol > 0.0)))
  uninh_mask = (hyde_maxln <= 0.0) & (core_dist > 3.0) & (la2025 > 0.0) & (ghsl25 < 1.0) & (~sids_fallback) & (hol > 0.0)
  uninh_px = int(np.count_nonzero(uninh_mask))

  if is_shift:
    bh = hol.reshape(180, 12, 360, 12).sum(axis=(1, 3))
    by = hyde.reshape(180, 12, 360, 12).sum(axis=(1, 3))
    bla = la.reshape(180, 12, 360, 12).sum(axis=(1, 3))
    bml = hyde_maxln.reshape(180, 12, 360, 12).sum(axis=(1, 3))
    ov = (bla > 0.0) & (bml > 0.0) & ((bh > 0.0) | (by > 0.0))
    sum_y = float(by[ov].sum()) if np.any(ov) else 0.0
    if sum_y < 50.0:
      return {
        "antarctica_px": ant_px, "coverage_iou_005_pct": 100.0, "erasure_pct": 0.0,
        "grad_sharpness_ratio": 1.0, "pre1900_high_arctic_noncore_px": pre1900_arc,
        "similarity_pct": 100.0, "skipped": True, "spillover_pct": 0.0,
        "uninhabited_remote_px": uninh_px,
      }
    sum_abs = float(np.abs(bh[ov] - by[ov]).sum())
    sum_hy = float((bh[ov] + by[ov]).sum())
    sim_pct = 100.0 * (1.0 - sum_abs / sum_hy) if sum_hy > 0.0 else 100.0
    h1 = (bla > 0.0) & (bml > 0.0) & (bh > 0.01)
    y1 = (bla > 0.0) & (bml > 0.0) & (by > 0.01)
    uni = int(np.count_nonzero(h1 | y1))
    inter = int(np.count_nonzero(h1 & y1))
    spill = int(np.count_nonzero(h1 & (~y1)))
    erase = int(np.count_nonzero(y1 & (~h1)))
    iou_pct = (100.0 * inter / uni) if uni > 0 else 100.0
    spill_pct = (100.0 * spill / uni) if uni > 0 else 0.0
    erase_pct = (100.0 * erase / uni) if uni > 0 else 0.0
    grad_ratio = 1.0
    return {
      "antarctica_px": ant_px,
      "coverage_iou_005_pct": round(iou_pct, 3),
      "erasure_pct": round(erase_pct, 3),
      "grad_sharpness_ratio": round(grad_ratio, 4),
      "pre1900_high_arctic_noncore_px": pre1900_arc,
      "similarity_pct": round(sim_pct, 3),
      "skipped": False,
      "spillover_pct": round(spill_pct, 3),
      "uninhabited_remote_px": uninh_px,
    }

  core = (la > 0.0) & (hyde_maxln > 0.0)
  ov = core & ((hol > 0.0) | (hyde > 0.0))
  sum_y = float(hyde[ov].sum()) if np.any(ov) else 0.0
  if sum_y < 50.0:
    return {
      "antarctica_px": ant_px, "coverage_iou_005_pct": 100.0, "erasure_pct": 0.0,
      "grad_sharpness_ratio": 1.0, "pre1900_high_arctic_noncore_px": pre1900_arc,
      "similarity_pct": 100.0, "skipped": True, "spillover_pct": 0.0,
      "uninhabited_remote_px": uninh_px,
    }

  if use_cuda and HAS_TORCH:
    dev = torch.device("cuda")
    t_hol = torch.from_numpy(hol).to(dev)
    t_hyde = torch.from_numpy(hyde).to(dev)
    t_ov = torch.from_numpy(ov).to(dev)
    t_core = torch.from_numpy(core).to(dev)
    sum_abs = float(torch.abs(t_hol[t_ov] - t_hyde[t_ov]).sum().item())
    sum_hy = float((t_hol[t_ov] + t_hyde[t_ov]).sum().item())
    h5 = t_core & (t_hol > 0.05)
    y5 = t_core & (t_hyde > 0.05)
    uni = int((h5 | y5).sum().item())
    inter = int((h5 & y5).sum().item())
    spill = int((h5 & (~y5)).sum().item())
    erase = int((y5 & (~h5)).sum().item())
    g_hol = sobel_grad_mag_torch(hol, dev)
    g_hyde = sobel_grad_mag_torch(hyde, dev)
    act = core & (hyde > 0.05)
    mean_gh = float(g_hol[act].mean()) if np.any(act) else 1.0
    mean_gy = float(g_hyde[act].mean()) if np.any(act) else 1.0
  else:
    sum_abs = float(np.abs(hol[ov] - hyde[ov]).sum())
    sum_hy = float((hol[ov] + hyde[ov]).sum())
    h5 = core & (hol > 0.05)
    y5 = core & (hyde > 0.05)
    uni = int(np.count_nonzero(h5 | y5))
    inter = int(np.count_nonzero(h5 & y5))
    spill = int(np.count_nonzero(h5 & (~y5)))
    erase = int(np.count_nonzero(y5 & (~h5)))
    gx_h = np.gradient(hol, axis=1); gy_h = np.gradient(hol, axis=0)
    gx_y = np.gradient(hyde, axis=1); gy_y = np.gradient(hyde, axis=0)
    act = core & (hyde > 0.05)
    mean_gh = float(np.sqrt(gx_h[act] ** 2 + gy_h[act] ** 2).mean()) if np.any(act) else 1.0
    mean_gy = float(np.sqrt(gx_y[act] ** 2 + gy_y[act] ** 2).mean()) if np.any(act) else 1.0

  sim_pct = 100.0 * (1.0 - sum_abs / sum_hy) if sum_hy > 0.0 else 100.0
  iou_pct = (100.0 * inter / uni) if uni > 0 else 100.0
  spill_pct = (100.0 * spill / uni) if uni > 0 else 0.0
  erase_pct = (100.0 * erase / uni) if uni > 0 else 0.0
  grad_ratio = (mean_gh / mean_gy) if mean_gy > 1e-6 else 1.0

  return {
    "antarctica_px": ant_px,
    "coverage_iou_005_pct": round(iou_pct, 3),
    "erasure_pct": round(erase_pct, 3),
    "grad_sharpness_ratio": round(grad_ratio, 4),
    "pre1900_high_arctic_noncore_px": pre1900_arc,
    "similarity_pct": round(sim_pct, 3),
    "skipped": False,
    "spillover_pct": round(spill_pct, 3),
    "uninhabited_remote_px": uninh_px,
  }


def compute_metrics_all_targets(targets: list[dict], cfg: dict, hyde_years: list[int], use_cuda: bool) -> dict[str, dict]:
  inter_dir = BASE_DIR / "landuse" / "2.intermediates"
  hyde_maxln = np.fromfile(str(inter_dir / "hyde_maxln.f32"), dtype=np.float32).reshape((GRID_H, GRID_W))
  core_dist = np.fromfile(str(inter_dir / "core_dist_px.f32"), dtype=np.float32).reshape((GRID_H, GRID_W))
  la2025 = np.fromfile(str(inter_dir / "hollinger_land_2025.f32"), dtype=np.float32).reshape((GRID_H, GRID_W))
  ghsl25 = np.fromfile(str(inter_dir / "ghsl_pop_2025.f32"), dtype=np.float32).reshape((GRID_H, GRID_W))
  ext_iso = np.fromfile(str(inter_dir / "extended_iso.u16"), dtype=np.uint16).reshape((GRID_H, GRID_W))
  sids_fallback = build_sids_allowed_mask(cfg, la2025, ghsl25, ext_iso)
  lats = 90.0 - (np.arange(GRID_H, dtype=np.float32) + 0.5) * (180.0 / GRID_H)
  lat2d = np.broadcast_to(lats[:, None], (GRID_H, GRID_W))

  ds_la = nc.Dataset(str(BASE_DIR / cfg["sources"]["landarea_nc_rel"]), "r")
  la_years = [int(x) for x in ds_la.variables["time"][:]]
  la_cache = {}
  hyde_cache: dict[tuple[str, int], np.ndarray] = {}

  def get_la(yr: int) -> np.ndarray:
    idx = la_years.index(2025) if yr >= 2025 else la_years.index(yr)
    if idx not in la_cache:
      raw = np.asarray(ds_la.variables["land_area"][idx, :, :], dtype=np.float32)
      la_cache[idx] = np.where(np.isfinite(raw) & (raw > 0.0), raw, 0.0)
    return la_cache[idx]

  all_metrics: dict[str, dict] = {}
  for ind_cfg in targets:
    ind_id = ind_cfg["id"]
    nc_path = BASE_DIR / "exports" / ind_cfg["nc_filename"]
    if not nc_path.exists():
      continue
    opt_dir = BASE_DIR / "tests" / "diagnostics" / "landuse" / ind_id / "optical_diff"
    opt_dir.mkdir(parents=True, exist_ok=True)

    epochs = [900, 1700, 1950, 2023 if ind_id == "shifting" else 2025]
    by_yr = {}
    with nc.Dataset(str(nc_path), "r") as ds_hol:
      hol_years = [int(x) for x in ds_hol.variables["time"][:]]
      for yr in epochs:
        ti = hol_years.index(yr)
        hol = np.asarray(ds_hol.variables[ind_cfg["var_name"]][ti, :, :], dtype=np.float32)
        hol = np.where(np.isfinite(hol) & (hol > 0.0), hol, 0.0)
        key = (ind_id, yr)
        if key not in hyde_cache:
          hsl = load_hyde_slice(ind_cfg, yr, cfg, hyde_years)
          hyde_cache[key] = hsl if hsl is not None else np.zeros_like(hol)
        hyde = hyde_cache[key]
        la = get_la(yr)
        em = compute_epoch_metrics(
          ind_id, yr, hol, hyde, la, hyde_maxln, core_dist, la2025, ghsl25, sids_fallback, lat2d, use_cuda
        )
        by_yr[str(yr)] = em

    non_skip = [v for v in by_yr.values() if not v.get("skipped")]
    summary = {
      "max_antarctica_px": max(v["antarctica_px"] for v in by_yr.values()),
      "max_erasure_pct": max((v["erasure_pct"] for v in non_skip), default=0.0),
      "max_pre1900_high_arctic_noncore_px": max(v["pre1900_high_arctic_noncore_px"] for v in by_yr.values()),
      "max_spillover_pct": max((v["spillover_pct"] for v in non_skip), default=0.0),
      "max_uninhabited_remote_px": max(v["uninhabited_remote_px"] for v in by_yr.values()),
      "min_grad_sharpness_ratio": min((v["grad_sharpness_ratio"] for v in non_skip), default=1.0),
      "min_similarity_pct": min((v["similarity_pct"] for v in non_skip), default=100.0),
    }
    payload = {"backend": "cuda" if (use_cuda and HAS_TORCH) else "numpy", "epochs": by_yr, "indicator": ind_id, "summary": summary}
    (opt_dir / "optical_metrics.json").write_text(json.dumps(payload, indent=2), encoding="utf-8")
    all_metrics[ind_id] = payload
    print(
      f"[E_optical] {ind_id:15s}: sim_min={summary['min_similarity_pct']:.2f}% | spill_max={summary['max_spillover_pct']:.2f}% | "
      f"erase_max={summary['max_erasure_pct']:.2f}% | grad_min={summary['min_grad_sharpness_ratio']:.3f} | "
      f"ant={summary['max_antarctica_px']} uninh={summary['max_uninhabited_remote_px']}"
    )

  ds_la.close()
  return all_metrics


def render_sheet_worker(task: tuple) -> str:
  ind_cfg, yr, metrics_yr, hyde_years = task
  ind_id = ind_cfg["id"]
  cfg = _load_json5("landuse_config.json5")
  inter_dir = BASE_DIR / "landuse" / "2.intermediates"

  hyde_maxln = np.fromfile(str(inter_dir / "hyde_maxln.f32"), dtype=np.float32).reshape((GRID_H, GRID_W))
  core_dist = np.fromfile(str(inter_dir / "core_dist_px.f32"), dtype=np.float32).reshape((GRID_H, GRID_W))
  la2025 = np.fromfile(str(inter_dir / "hollinger_land_2025.f32"), dtype=np.float32).reshape((GRID_H, GRID_W))
  ghsl25 = np.fromfile(str(inter_dir / "ghsl_pop_2025.f32"), dtype=np.float32).reshape((GRID_H, GRID_W))
  ext_iso = np.fromfile(str(inter_dir / "extended_iso.u16"), dtype=np.uint16).reshape((GRID_H, GRID_W))
  sids_fallback = build_sids_allowed_mask(cfg, la2025, ghsl25, ext_iso)

  with nc.Dataset(str(BASE_DIR / "exports" / ind_cfg["nc_filename"]), "r") as ds_hol, \
       nc.Dataset(str(BASE_DIR / cfg["sources"]["landarea_nc_rel"]), "r") as ds_la:
    hol_years = [int(x) for x in ds_hol.variables["time"][:]]
    la_years = [int(x) for x in ds_la.variables["time"][:]]
    ti = hol_years.index(yr)
    li = la_years.index(2025) if yr >= 2025 else la_years.index(yr)
    hol = np.asarray(ds_hol.variables[ind_cfg["var_name"]][ti, :, :], dtype=np.float32)
    la = np.asarray(ds_la.variables["land_area"][li, :, :], dtype=np.float32)

  hol = np.where(np.isfinite(hol) & (hol > 0.0), hol, 0.0)
  la = np.where(np.isfinite(la) & (la > 0.0), la, 0.0)
  hsl = load_hyde_slice(ind_cfg, yr, cfg, hyde_years)
  hyde = hsl if hsl is not None else np.zeros_like(hol)

  fig, axes = plt.subplots(len(REGIONS), 4, figsize=(20, 26), dpi=135, constrained_layout=True)
  yr_tok = format_hyde_year(yr)
  fig.suptitle(
    f"Optical Diff Audit: '{ind_id}' @ {yr_tok}  |  L1={metrics_yr['similarity_pct']:.2f}%  "
    f"IoU(0.05)={metrics_yr['coverage_iou_005_pct']:.2f}%  Spill={metrics_yr['spillover_pct']:.2f}%  "
    f"Erase={metrics_yr['erasure_pct']:.2f}%  GradRatio={metrics_yr['grad_sharpness_ratio']:.3f}  "
    f"[Ant={metrics_yr['antarctica_px']}, Uninh={metrics_yr['uninhabited_remote_px']}, Pre1900Arc={metrics_yr['pre1900_high_arctic_noncore_px']}]",
    fontsize=12.5,
    fontweight="bold",
  )

  cmap_p = plt.get_cmap("plasma").copy()
  cmap_p.set_bad(color="#1a1d22")
  cmap_p.set_under(color="#2c3038")

  # Class palette: 0=ocean/dark, 1=core zero land (grey), 2=core match (green), 3=valid non-core (cyan), 4=spillover/leak (red), 5=erasure (blue)
  cls_cmap = mcolors.ListedColormap(["#1a1d22", "#343942", "#22c55e", "#06b6d4", "#ef4444", "#3b82f6"])
  cls_norm = mcolors.BoundaryNorm([-0.5, 0.5, 1.5, 2.5, 3.5, 4.5, 5.5], cls_cmap.N)

  thr = 0.01 if ind_id == "shifting" else 0.05

  for r_idx, (r_name, bbox) in enumerate(REGIONS):
    rs, cs, ext = bbox_to_slices(*bbox)
    step = 2 if r_idx == 0 else 1
    s_la = la[rs, cs][::step, ::step]
    s_hol = np.where(s_la > 0.0, hol[rs, cs][::step, ::step], 0.0)
    s_hyde = np.where(s_la > 0.0, hyde[rs, cs][::step, ::step], 0.0)
    s_maxln = hyde_maxln[rs, cs][::step, ::step]
    s_cd = core_dist[rs, cs][::step, ::step]
    s_la25 = la2025[rs, cs][::step, ::step]
    s_ghsl25 = ghsl25[rs, cs][::step, ::step]
    s_sfb = sids_fallback[rs, cs][::step, ::step]
    mask_l = s_la > 0.0

    p_hyde = np.log1p(s_hyde * 2.0)
    p_hol = np.log1p(s_hol * 2.0)
    vmax_p = max(0.5, float(np.max(p_hyde)), float(np.max(p_hol)))

    axes[r_idx, 0].imshow(np.ma.masked_where(~mask_l, p_hyde), cmap=cmap_p, vmin=0.005, vmax=vmax_p, extent=ext, interpolation="nearest", aspect="auto")
    axes[r_idx, 1].imshow(np.ma.masked_where(~mask_l, p_hol), cmap=cmap_p, vmin=0.005, vmax=vmax_p, extent=ext, interpolation="nearest", aspect="auto")

    diff = s_hol - s_hyde
    dmax = max(0.25, float(np.percentile(np.abs(diff[mask_l]), 99.5)) if np.any(mask_l) else 1.0)
    axes[r_idx, 2].imshow(np.ma.masked_where(~mask_l, diff), cmap="RdBu_r", vmin=-dmax, vmax=dmax, extent=ext, interpolation="nearest", aspect="auto")

    cls_arr = np.zeros_like(s_hol, dtype=np.int32)
    cls_arr[mask_l] = 1
    core_m = mask_l & (s_maxln > 0.0)
    noncore_m = mask_l & (s_maxln <= 0.0)
    cls_arr[core_m & (s_hol > thr) & (s_hyde > thr)] = 2
    valid_nc = noncore_m & (s_hol > 0.0) & ((s_cd <= 3.0) | (s_la25 <= 0.0) | (s_ghsl25 >= 1.0) | s_sfb)
    cls_arr[valid_nc] = 3
    if ind_id != "shifting":
      cls_arr[core_m & (s_hol > thr) & (s_hyde <= thr)] = 4
      cls_arr[core_m & (s_hyde > thr) & (s_hol <= thr)] = 5
    bad_nc = noncore_m & (s_cd > 3.0) & (s_la25 > 0.0) & (s_ghsl25 < 1.0) & (~s_sfb) & (s_hol > 0.0)
    cls_arr[bad_nc] = 4

    axes[r_idx, 3].imshow(cls_arr, cmap=cls_cmap, norm=cls_norm, extent=ext, interpolation="nearest", aspect="auto")

    if r_idx == 0:
      axes[r_idx, 0].set_title(f"{r_name}\nHYDE (plasma log1p)", fontsize=9.5)
      axes[r_idx, 1].set_title(f"{r_name}\nHollinger (plasma log1p)", fontsize=9.5)
      axes[r_idx, 2].set_title(f"{r_name}\nDiff (Hol - HYDE, white=0)", fontsize=9.5)
      axes[r_idx, 3].set_title(f"{r_name}\nCoverage (G=Core C=ValidNC R=Spill/Leak B=Erase)", fontsize=9.0)
    else:
      axes[r_idx, 0].set_title(r_name, fontsize=9.0)
      axes[r_idx, 1].set_title("Hollinger", fontsize=9.0)
      axes[r_idx, 2].set_title(f"Diff (max={dmax:.2f})", fontsize=9.0)
      axes[r_idx, 3].set_title("Mask Overlay", fontsize=9.0)

    for c_i in range(4):
      axes[r_idx, c_i].set_xticks([])
      axes[r_idx, c_i].set_yticks([])

  out_path = BASE_DIR / "tests" / "diagnostics" / "landuse" / ind_id / "optical_diff" / f"optical_diff_{yr_tok}.png"
  fig.savefig(out_path, dpi=135)
  plt.close(fig)
  return f"{ind_id}/{out_path.name}"


def main() -> int:
  parser = argparse.ArgumentParser(description="CUDA Optical Diff Audit Renderer for landuse_Hollinger.")
  parser.add_argument("--indicator", type=str, default=None, help="Single indicator ID, comma list, or 'all'")
  parser.add_argument("--all", action="store_true", help="Render all 14 indicators")
  parser.add_argument("--workers", type=int, default=8, help="Parallel PNG render worker processes")
  args = parser.parse_args()

  cfg = _load_json5("landuse_config.json5")
  if args.indicator and args.indicator.lower() != "all":
    req = {x.strip() for x in args.indicator.split(",") if x.strip()}
    targets = [ind for ind in cfg["indicators"] if ind["id"] in req]
  else:
    targets = list(cfg["indicators"])

  if not targets:
    print("[E_optical] No matching indicators found.")
    return 1

  use_cuda = bool(HAS_TORCH and torch.cuda.is_available())
  dev_name = torch.cuda.get_device_name(0) if use_cuda else "NumPy CPU"
  print(f"[E_optical] Computing optical metrics for {len(targets)} indicator(s) on backend: {dev_name}")

  hyde_years = load_hyde35_years()
  metrics_map = compute_metrics_all_targets(targets, cfg, hyde_years, use_cuda)

  render_tasks = []
  for ind_cfg in targets:
    ind_id = ind_cfg["id"]
    if ind_id not in metrics_map:
      continue
    epochs = [900, 1700, 1950, 2023 if ind_id == "shifting" else 2025]
    for yr in epochs:
      render_tasks.append((ind_cfg, yr, metrics_map[ind_id]["epochs"][str(yr)], hyde_years))

  n_workers = max(1, min(args.workers, len(render_tasks)))
  print(f"[E_optical] Rendering {len(render_tasks)} optical diff sheets across {n_workers} worker processes ...")
  with ProcessPoolExecutor(max_workers=n_workers) as pool:
    for done_label in pool.map(render_sheet_worker, render_tasks):
      pass
  print(f"[E_optical] Completed {len(render_tasks)} optical diff PNG sheets cleanly.")
  return 0


if __name__ == "__main__":
  raise SystemExit(main())
