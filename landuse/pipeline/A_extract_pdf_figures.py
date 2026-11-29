"""Extract page text and high-DPI figure/table crops from HYDE 3.1 and 3.2 PDFs for Pass-1 computer vision analysis."""

from __future__ import annotations

from pathlib import Path
import fitz


def extract_pdf(pdf_path: Path, text_out: Path, crops_dir: Path, prefix: str, target_pages: list[int]) -> None:
  doc = fitz.open(str(pdf_path))
  text_out.parent.mkdir(parents=True, exist_ok=True)
  crops_dir.mkdir(parents=True, exist_ok=True)

  all_text = []
  for idx, page in enumerate(doc):
    pno = idx + 1
    all_text.append(f"=== {pdf_path.name} PAGE {pno} ===\n{page.get_text('text')}\n")
    if pno in target_pages:
      pix = page.get_pixmap(dpi=220, alpha=False)
      out_full = crops_dir / f"{prefix}_p{pno:02d}_full.png"
      pix.save(str(out_full))

      # Also crop embedded raster/vector figure regions above figure captions if present
      blocks = page.get_text("dict").get("blocks", [])
      img_idx = 0
      for b in blocks:
        if b.get("type") == 1:
          bbox = fitz.Rect(b["bbox"])
          if bbox.width > 120 and bbox.height > 80:
            clip = fitz.Rect(
              max(0, bbox.x0 - 15),
              max(0, bbox.y0 - 15),
              min(page.rect.width, bbox.x1 + 15),
              min(page.rect.height, bbox.y1 + 55),
            )
            cpix = page.get_pixmap(dpi=260, clip=clip, alpha=False)
            img_idx += 1
            cpix.save(str(crops_dir / f"{prefix}_p{pno:02d}_fig{img_idx}.png"))

  text_out.write_text("\n".join(all_text), encoding="utf-8")
  doc.close()


def main() -> None:
  base = Path(__file__).resolve().parents[2]
  refs = base / "references"
  steering = base / "landuse" / "steering"
  crops_dir = steering / "_pdf_crops"
  text_dir = steering / "_pdf_text"

  extract_pdf(
    refs / "hyde3.1.pdf",
    text_dir / "hyde3.1.txt",
    crops_dir,
    "hyde31",
    [3, 4, 5, 6, 7, 8, 9, 10],
  )
  extract_pdf(
    refs / "hyde3.2.pdf",
    text_dir / "hyde3.2.txt",
    crops_dir,
    "hyde32",
    [4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22],
  )
  crops = sorted(crops_dir.glob("*.png"))
  print(f"[A_extract_pdf_figures] Extracted {len(crops)} figure/page PNGs to {crops_dir}")


if __name__ == "__main__":
  main()
