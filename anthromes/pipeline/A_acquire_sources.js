//Import libraries
let child_process = require("node:child_process");
let fs = require("node:fs");
let path = require("node:path");
let zlib = require("node:zlib");
let AdmZip = require("adm-zip");
let hc = require("../../core/hollinger_core.js");

let BROWSER_UA =
  "Mozilla/5.0 (Windows NT 10.0; Win64; x64) " +
  "AppleWebKit/537.36 (KHTML, like Gecko) " +
  "Chrome/120.0.0.0 Safari/537.36";

/**
 * Downloads a file with resumable curl / fetch fallback and atomic rename.
 * @alias anthromes_A.downloadFileResumable
 *
 * @param {string} arg0_url
 * @param {string} arg1_dest_path
 * @param {number} [arg2_retries=5]
 *
 * @returns {Promise<string>}
 */
async function downloadFileResumable (arg0_url, arg1_dest_path, arg2_retries) {
  //Convert from parameters
  let url = arg0_url;
  let dest_path = arg1_dest_path;
  let retries = (arg2_retries !== undefined) ? arg2_retries : 5;

  //Guard clause
  if (fs.existsSync(dest_path) && fs.statSync(dest_path).size > 0) return dest_path;

  //Declare local instance variables.
  let part_path = `${dest_path}.part`;

  fs.mkdirSync(path.dirname(dest_path), { recursive: true });

  //Function body
  let res = child_process.spawnSync("curl.exe", [
    "-f", "-L", "-s", "-S", "-C", "-", "--retry", String(retries),
    "--connect-timeout", "30", "-A", BROWSER_UA, "-o", part_path, url
  ], { encoding: "utf8" });

  if (res.status === 0 && fs.existsSync(part_path) && fs.statSync(part_path).size > 0) {
    fs.renameSync(part_path, dest_path);
    return dest_path;
  }

  for (let attempt = 1; attempt <= retries; attempt++) {
    try {
      let resp = await fetch(url, { headers: { "User-Agent": BROWSER_UA }, redirect: "follow" });
      if (!resp.ok) throw new Error(`HTTP ${resp.status}`);
      let ab = await resp.arrayBuffer();
      fs.writeFileSync(part_path, Buffer.from(ab));
      fs.renameSync(part_path, dest_path);
      return dest_path;
    } catch (e) {
      if (attempt === retries) throw e;
      await new Promise((r) => setTimeout(r, Math.min(30000, (2**attempt)*1000)));
    }
  }

  //Return statement
  return dest_path;
}

/**
 * Verifies that a NetCDF-4 file exists, contains `expected_var`, and has shape `(T, 2160, 4320)`.
 * @alias anthromes_A.verifyNetcdfFile
 *
 * @param {string} arg0_nc_path
 * @param {string} arg1_expected_var
 *
 * @returns {Promise<void>}
 */
async function verifyNetcdfFile (arg0_nc_path, arg1_expected_var) {
  //Convert from parameters
  let nc_path = arg0_nc_path;
  let expected_var = arg1_expected_var;

  //Guard clause
  if (!fs.existsSync(nc_path)) throw new Error(`Missing required NetCDF: ${nc_path}`);

  //Function body
  let handle = await hc.NetCDF4Writer.openRead(nc_path);
  try {
    let keys = handle.keys();
    if (!keys.includes(expected_var))
      throw new Error(`Variable '${expected_var}' not found in ${nc_path}`);
    let shape = handle.getShape(expected_var);
    if (shape.length !== 3 || shape[1] !== 2160 || shape[2] !== 4320)
      throw new Error(`Unexpected shape [${shape}] for '${expected_var}' in ${nc_path}`);
  } finally {
    handle.close();
  }
}

/**
 * Extracts `supporting_5m_grids.zip` from `raw-data.zip` and unpacks target GeoTIFFs.
 * @alias anthromes_A.extractSupportingGrids
 *
 * @param {string} arg0_raw_zip_path
 * @param {string} arg1_out_dir
 */
function extractSupportingGrids (arg0_raw_zip_path, arg1_out_dir) {
  //Convert from parameters
  let raw_zip_path = arg0_raw_zip_path;
  let out_dir = arg1_out_dir;

  //Declare local instance variables.
  let target_files = ["potveg15.tif", "potvill20.tif", "maxln_cr.tif", "simple_regions.tif", "iso_cr.tif"];

  fs.mkdirSync(out_dir, { recursive: true });
  if (target_files.every((f) => {
    let p = path.join(out_dir, f);
    return fs.existsSync(p) && fs.statSync(p).size > 0;
  })) {
    console.log(`  [OK] Supporting 5m grids already extracted in ${out_dir}`);
    return;
  }

  let inner_zip_path = path.join(path.dirname(raw_zip_path), "supporting_5m_grids.zip");
  if (!fs.existsSync(inner_zip_path) || fs.statSync(inner_zip_path).size === 0) {
    let outer_zip = new AdmZip(raw_zip_path);
    let entry = outer_zip.getEntries().find((e) => e.entryName.endsWith("supporting_5m_grids.zip"));
    if (!entry) throw new Error(`supporting_5m_grids.zip not found inside ${raw_zip_path}`);
    fs.writeFileSync(inner_zip_path, entry.getData());
  }

  let inner_zip = new AdmZip(inner_zip_path);
  let entries = inner_zip.getEntries();

  for (let i = 0; i < target_files.length; i++) {
    let fname = target_files[i];
    let dest = path.join(out_dir, fname);
    if (fs.existsSync(dest) && fs.statSync(dest).size > 0) continue;

    let entry = entries.find((e) => e.entryName.endsWith(`/${fname}`) || e.entryName === fname);
    if (!entry) throw new Error(`${fname} not found inside ${inner_zip_path}`);
    fs.writeFileSync(dest, entry.getData());
  }
}

/**
 * Acquires Anthromes 12K DGG v1 sources and verifies HYDE/landarea/Holdridge NetCDFs.
 * @alias anthromes_A.main
 *
 * @returns {Promise<void>}
 */
async function main () {
  let cfg = hc.loadJson5("anthromes_config.json5");
  let paths = hc.resolvePaths("anthromes");
  let raw_dir = paths.raw_dir;
  let base_dir = paths.base_dir;
  let src_cfg = cfg.sources;

  fs.mkdirSync(raw_dir, { recursive: true });

  let downloads = [
    [src_cfg.anthromes12k_raw_data_url, path.join(raw_dir, "raw-data.zip")],
    [src_cfg.anthromes12k_flowchart_url, path.join(raw_dir, "anthromes_12K_DGG_v1_flowchart.pdf")],
    [src_cfg.anthromes12k_readme_url, path.join(raw_dir, "README.txt")]
  ];

  for (let i = 0; i < downloads.length; i++) {
    let [url, dest] = downloads[i];
    await downloadFileResumable(url, dest);
    console.log(`  [OK] ${path.basename(dest)} (${fs.statSync(dest).size} bytes)`);
  }

  extractSupportingGrids(path.join(raw_dir, "raw-data.zip"), path.join(raw_dir, "supporting_5m_grids"));

  let hyde_dir = path.resolve(base_dir, src_cfg.hyde35_rel_dir);
  let hyde_vars = [
    ["cropland.nc", "cropland"],
    ["grazing_land.nc", "grazing_land"],
    ["urban_area.nc", "urban_area"],
    ["total_rice.nc", "total_rice"],
    ["total_irrigated.nc", "total_irrigated"],
    ["population.nc", "population"]
  ];

  for (let i = 0; i < hyde_vars.length; i++)
    await verifyNetcdfFile(path.join(hyde_dir, hyde_vars[i][0]), hyde_vars[i][1]);

  console.log(`  [OK] Verified ${hyde_vars.length} HYDE 3.5 NetCDFs in ${hyde_dir}`);

  await verifyNetcdfFile(path.join(paths.exports_dir, "landarea.nc"), "land_area");
  await verifyNetcdfFile(path.join(paths.exports_dir, "holdridge_lifezones.nc"), "holdridge_lifezones");
  console.log("  [OK] Verified exports/landarea.nc and exports/holdridge_lifezones.nc");
}

module.exports = {
  downloadFileResumable: downloadFileResumable,
  extractSupportingGrids: extractSupportingGrids,
  main: main,
  verifyNetcdfFile: verifyNetcdfFile
};

if (require.main === module) {
  main().catch((e) => {
    console.error("[anthromes/A_acquire_sources] Failed:", e);
    process.exit(1);
  });
}
