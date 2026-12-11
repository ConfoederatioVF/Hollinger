//Import libraries
let fs = require("node:fs");
let path = require("node:path");

/**
 * Extracts page text and cropped PNG regions from HYDE 3.1/3.2 PDFs via `mupdf` WASM.
 * @alias A_extract_pdf_figures.extractPdf
 *
 * @param {string} arg0_pdf_path
 * @param {string} arg1_text_out
 * @param {string} arg2_crops_dir
 * @param {string} arg3_prefix
 * @param {Array<number>} arg4_target_pages
 *
 * @returns {Promise<number>} Count of extracted PNG files
 */
async function extractPdf (arg0_pdf_path, arg1_text_out, arg2_crops_dir, arg3_prefix, arg4_target_pages) {
  //Convert from parameters
  let pdf_path = arg0_pdf_path;
  let text_out = arg1_text_out;
  let crops_dir = arg2_crops_dir;
  let prefix = arg3_prefix;
  let target_pages = new Set(arg4_target_pages || []);

  //Declare local instance variables.
  let mupdf = await import("mupdf");
  let all_text = [];
  let doc = mupdf.Document.openDocument(fs.readFileSync(pdf_path), "application/pdf");
  let extracted_pngs = 0;

  fs.mkdirSync(path.dirname(text_out), { recursive: true });
  fs.mkdirSync(crops_dir, { recursive: true });

  //Function body
  try {
    let page_count = doc.countPages();
    for (let idx = 0; idx < page_count; idx++) {
      let pno = idx + 1;
      let page = doc.loadPage(idx);
      let st = page.toStructuredText("preserve-whitespace");
      let txt = st.asText();
      if (typeof st.destroy === "function") st.destroy();
      all_text.push(`=== ${path.basename(pdf_path)} PAGE ${pno} ===\n${txt}\n`);

      if (target_pages.has(pno)) {
        let p_pad = String(pno).padStart(2, "0");
        let scale_full = 220/72;
        let pix = page.toPixmap([scale_full, 0, 0, scale_full, 0, 0], mupdf.ColorSpace.DeviceRGB, false, true);
        fs.writeFileSync(path.join(crops_dir, `${prefix}_p${p_pad}_full.png`), pix.asPNG());
        if (typeof pix.destroy === "function") pix.destroy();
        extracted_pngs++;

        let img_boxes = [];
        let dev = new mupdf.Device({
          fillImage (arg0_img, arg1_ctm) {
            let xs = [arg1_ctm[4], arg1_ctm[0] + arg1_ctm[4], arg1_ctm[2] + arg1_ctm[4], arg1_ctm[0] + arg1_ctm[2] + arg1_ctm[4]];
            let ys = [arg1_ctm[5], arg1_ctm[1] + arg1_ctm[5], arg1_ctm[3] + arg1_ctm[5], arg1_ctm[1] + arg1_ctm[3] + arg1_ctm[5]];
            let x0 = Math.min(...xs);
            let y0 = Math.min(...ys);
            let x1 = Math.max(...xs);
            let y1 = Math.max(...ys);
            if ((x1 - x0) > 120 && (y1 - y0) > 80) img_boxes.push([x0, y0, x1, y1]);
          }
        });
        try {
          page.run(dev, mupdf.Matrix.identity);
        } finally {
          if (typeof dev.close === "function") dev.close();
        }

        let bounds = page.getBounds();
        let page_w = Number(bounds[2]);
        let page_h = Number(bounds[3]);
        let scale_crop = 260/72;

        for (let b_idx = 0; b_idx < img_boxes.length; b_idx++) {
          let [bx0, by0, bx1, by1] = img_boxes[b_idx];
          let cx0 = Math.max(0, bx0 - 15);
          let cy0 = Math.max(0, by0 - 15);
          let cx1 = Math.min(page_w, bx1 + 15);
          let cy1 = Math.min(page_h, by1 + 55);
          let full_pix = page.toPixmap([scale_crop, 0, 0, scale_crop, 0, 0], mupdf.ColorSpace.DeviceRGB, false, true);
          let full_png = full_pix.asPNG();
          if (typeof full_pix.destroy === "function") full_pix.destroy();
          let sharp = require("sharp");
          await sharp(Buffer.from(full_png))
            .extract({
              height: Math.max(1, Math.round((cy1 - cy0)*scale_crop)),
              left: Math.max(0, Math.round(cx0*scale_crop)),
              top: Math.max(0, Math.round(cy0*scale_crop)),
              width: Math.max(1, Math.round((cx1 - cx0)*scale_crop))
            })
            .toFile(path.join(crops_dir, `${prefix}_p${p_pad}_fig${b_idx + 1}.png`));
          extracted_pngs++;
        }
      }
    }

    fs.writeFileSync(text_out, `${all_text.join("\n")}`, "utf8");
  } finally {
    if (typeof doc.destroy === "function") doc.destroy();
  }

  //Return statement
  return extracted_pngs;
}

module.exports = { extractPdf: extractPdf };

if (require.main === module) {
  (async () => {
    let base = path.resolve(__dirname, "../..");
    let refs = path.join(base, "references");
    let steering = path.join(base, "landuse", "steering");
    let crops_dir = path.join(steering, "_pdf_crops");
    let text_dir = path.join(steering, "_pdf_text");

    let n1 = await extractPdf(
      path.join(refs, "hyde3.1.pdf"),
      path.join(text_dir, "hyde3.1.txt"),
      crops_dir,
      "hyde31",
      [3, 4, 5, 6, 7, 8, 9, 10]
    );
    let n2 = await extractPdf(
      path.join(refs, "hyde3.2.pdf"),
      path.join(text_dir, "hyde3.2.txt"),
      crops_dir,
      "hyde32",
      [4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22]
    );
    console.log(`[A_extract_pdf_figures] Extracted ${n1 + n2} figure/page PNGs to ${crops_dir}`);
  })();
}
