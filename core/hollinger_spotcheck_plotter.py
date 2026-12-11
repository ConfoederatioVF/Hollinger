"""Pure Matplotlib categorical spot-check sheet renderer for landuse_Hollinger."""

import json
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np


def render_categorical_spotcheck_sheet (arg0_out_png, arg1_panels, arg2_palette_rgb, arg3_legend_items, arg4_sheet_title, arg5_ncols=3):
  """Renders a crisp multi-panel categorical spot-check sheet with graticule and legend."""
  p = Path(arg0_out_png)
  p.parent.mkdir(parents=True, exist_ok=True)
  n = len(arg1_panels)
  nrows = math.ceil(n / arg5_ncols)
  fig = plt.figure(figsize=(arg5_ncols * 5.6, nrows * 3.8 + 1.4), dpi=140, facecolor="#14181D")
  fig.suptitle(arg4_sheet_title, color="#F0F4F8", fontsize=14, fontweight="bold", y=0.98)

  lut = np.zeros((256, 3), dtype=np.uint8)
  lut[:] = (162, 210, 238)
  for code, rgb in arg2_palette_rgb.items():
    c_int = int(code)
    if 0 <= c_int < 256:
      lut[c_int] = tuple(int(v) for v in rgb)

  for idx, pan in enumerate(arg1_panels):
    ax = fig.add_subplot(nrows, arg5_ncols, idx + 1)
    lat_min, lat_max = pan["lat_min"], pan["lat_max"]
    lon_min, lon_max = pan["lon_min"], pan["lon_max"]
    r0 = max(0, int(math.floor(((90.0 - lat_max) / 180.0) * 2160)))
    r1 = min(2160, int(math.ceil(((90.0 - lat_min) / 180.0) * 2160)))
    c0 = max(0, int(math.floor(((lon_min + 180.0) / 360.0) * 4320)))
    c1 = min(4320, int(math.ceil(((lon_max + 180.0) / 360.0) * 4320)))
    sub = pan["data"][r0:r1, c0:c1].astype(np.uint8)
    rgb = lut[sub]
    ax.imshow(
      rgb,
      extent=[lon_min, lon_max, lat_min, lat_max],
      interpolation="nearest",
      aspect="auto",
    )
    ax.set_title(pan["title"], color="#E2E8F0", fontsize=9.5, pad=4)
    ax.tick_params(colors="#94A3B8", labelsize=7)
    ax.grid(color="#000000", alpha=0.22, linewidth=0.5)
    for spine in ax.spines.values():
      spine.set_edgecolor("#475569")

  if arg3_legend_items:
    handles = [
      mpatches.Patch(
        facecolor=tuple(int(c) / 255.0 for c in arg2_palette_rgb.get(str(code), arg2_palette_rgb.get(int(code), (128, 128, 128)))),
        edgecolor="#334155",
        label=f"{code}: {label}",
      )
      for code, label in arg3_legend_items
    ]
    fig.legend(
      handles=handles,
      loc="lower center",
      ncol=min(6, max(3, len(arg3_legend_items) // 3 + 1)),
      fontsize=7.2,
      frameon=False,
      labelcolor="#E2E8F0",
      bbox_to_anchor=(0.5, 0.01),
    )

  plt.tight_layout(rect=[0.01, 0.08 if arg3_legend_items else 0.02, 0.99, 0.95])
  fig.savefig(str(p), facecolor=fig.get_facecolor())
  plt.close(fig)


if __name__ == "__main__":
  manifest_p = Path(sys.argv[1])
  spec = json.loads(manifest_p.read_text(encoding="utf-8"))
  panels = []
  for pan in spec["panels"]:
    arr = np.fromfile(pan["bin_path"], dtype=np.uint8).reshape((2160, 4320))
    panels.append({
      "data": arr,
      "lat_max": pan["lat_max"],
      "lat_min": pan["lat_min"],
      "lon_max": pan["lon_max"],
      "lon_min": pan["lon_min"],
      "title": pan["title"],
    })
  render_categorical_spotcheck_sheet(
    spec["out_png"],
    panels,
    spec["palette_rgb"],
    spec["legend_items"],
    spec["sheet_title"],
    int(spec.get("ncols", 3)),
  )
