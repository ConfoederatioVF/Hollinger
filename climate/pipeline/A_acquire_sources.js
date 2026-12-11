//Import libraries
let AdmZip = require("adm-zip");
let fs = require("node:fs");
let path = require("node:path");
let zlib = require("node:zlib");
let hc = require("../../core/hollinger_core.js");
let { downloadFileResumable } = require("../../anthromes/pipeline/A_acquire_sources.js");

/**
 * Verifies that a NetCDF file can be opened and has non-empty slices for `expected_var`.
 * @alias climate_A.verifyNetcdfFile
 *
 * @param {string} arg0_nc_path
 * @param {string} arg1_expected_var
 *
 * @returns {Promise<boolean>}
 */
async function verifyNetcdfFile (arg0_nc_path, arg1_expected_var) {
  //Convert from parameters
  let nc_path = arg0_nc_path;
  let expected_var = arg1_expected_var;

  //Guard clause
  if (!fs.existsSync(nc_path) || fs.statSync(nc_path).size < 1024) return false;

  //Function body
  try {
    let h = await hc.NetCDF4Writer.openRead(nc_path);
    try {
      if (!h.keys().includes(expected_var)) return false;
      let shape = h.getShape(expected_var);
      return shape.length >= 2 && shape[0] > 0;
    } finally {
      h.close();
    }
  } catch (e) {
    return false;
  }
}

/**
 * Fetches TraCE-21ka file manifest from GDEX API and builds download tasks.
 * @alias climate_A.fetchTrace21kManifest
 *
 * @param {Object} arg0_cfg
 *
 * @returns {Promise<Array<Object>>}
 */
async function fetchTrace21kManifest (arg0_cfg) {
  //Convert from parameters
  let src = arg0_cfg.sources;
  let api_url = src.gdex_filelist_api;
  let base_url = src.trace21k_base_url.replace(/\/+$/, "");
  let min_seg = Number(src.trace21k_min_segment);
  let max_seg = Number(src.trace21k_max_segment);
  let vars_needed = Array.from(src.trace21k_vars);

  //Function body
  let resp = await fetch(api_url);
  if (!resp.ok) throw new Error(`GDEX manifest fetch failed (${resp.status})`);
  let payload = await resp.json();
  let rows = payload.data.groups[0].rows;
  let phis_by_seg = {};

  for (let i = 0; i < rows.length; i++) {
    let finfo = rows[i][0];
    let fname = finfo.value;
    let m = fname.match(/^trace\.(\d+)\.(.+?)\.cam2\.h0\.([A-Z0-9_]+)\.(\d+-\d+)\.nc$/);
    if (!m) continue;
    let seg = Number(m[1]);
    if (seg >= min_seg && seg <= max_seg && m[3] === "PHIS") {
      phis_by_seg[seg] = { dates: m[4], period: m[2], seg: seg };
    }
  }

  let tasks = [];
  for (let seg = min_seg; seg <= max_seg; seg++) {
    let meta = phis_by_seg[seg];
    if (!meta) throw new Error(`Missing segment ${seg} in GDEX filelist`);
    for (let x = 0; x < vars_needed.length; x++) {
      let var_name = vars_needed[x];
      let fname = `trace.${String(seg).padStart(2, "0")}.${meta.period}.cam2.h0.${var_name}.${meta.dates}.nc`;
      let rel_path = `TraCE/TraCE-Main/atm/proc/tseries/monthly/${var_name}/${fname}`;
      tasks.push({
        fallback_url: `https://osdf-director.osg-htc.org/ncar/gdex/d651050/${rel_path}`,
        fname: fname,
        primary_url: `${base_url}/${rel_path}`,
        seg: seg,
        var_name: var_name
      });
    }
  }

  //Return statement
  return tasks;
}

/**
 * Downloads and verifies one TraCE-21ka NetCDF task.
 * @alias climate_A.downloadTraceTask
 *
 * @param {Object} arg0_task
 * @param {string} arg1_out_dir
 *
 * @returns {Promise<string>}
 */
async function downloadTraceTask (arg0_task, arg1_out_dir) {
  //Convert from parameters
  let task = arg0_task;
  let dest = path.join(arg1_out_dir, task.var_name, task.fname);

  if (await verifyNetcdfFile(dest, task.var_name)) return `SKIP ${task.fname}`;
  if (fs.existsSync(dest)) fs.unlinkSync(dest);

  try {
    await downloadFileResumable(task.primary_url, dest);
  } catch (e) {
    await downloadFileResumable(task.fallback_url, dest);
  }

  if (!(await verifyNetcdfFile(dest, task.var_name))) {
    if (fs.existsSync(dest)) fs.unlinkSync(dest);
    throw new Error(`NetCDF integrity check failed for ${dest}`);
  }

  //Return statement
  return `OK   ${task.fname}`;
}

/**
 * Acquires and extracts WorldClim 2.1 5-arcminute GeoTIFFs.
 * @alias climate_A.acquireWorldclim
 *
 * @param {Object} arg0_cfg
 * @param {string} arg1_wc_dir
 *
 * @returns {Promise<void>}
 */
async function acquireWorldclim (arg0_cfg, arg1_wc_dir) {
  let wc_dir = arg1_wc_dir;
  let src = arg0_cfg.sources;
  let items = [
    ["tavg", src.worldclim_tavg_url, Array.from({ length: 12 }, (_, i) => `wc2.1_5m_tavg_${String(i + 1).padStart(2, "0")}.tif`)],
    ["prec", src.worldclim_prec_url, Array.from({ length: 12 }, (_, i) => `wc2.1_5m_prec_${String(i + 1).padStart(2, "0")}.tif`)],
    ["elev", src.worldclim_elev_url, ["wc2.1_5m_elev.tif"]]
  ];

  fs.mkdirSync(wc_dir, { recursive: true });
  for (let i = 0; i < items.length; i++) {
    let [key, url, expected_files] = items[i];
    if (expected_files.every((f) => {
      let p = path.join(wc_dir, f);
      return fs.existsSync(p) && fs.statSync(p).size > 1000;
    })) {
      console.log(`[WorldClim] ${key}: already extracted (${expected_files.length} files)`);
      continue;
    }

    let zip_path = path.join(wc_dir, path.basename(url));
    await downloadFileResumable(url, zip_path);
    let zip = new AdmZip(zip_path);
    zip.extractAllTo(wc_dir, true);
  }
}

/**
 * Downloads and gunzips a single CRU TS 4.10 variable NetCDF file.
 * @alias climate_A.acquireCruOne
 *
 * @param {string} arg0_var
 * @param {string} arg1_url
 * @param {string} arg2_cru_dir
 *
 * @returns {Promise<string>}
 */
async function acquireCruOne (arg0_var, arg1_url, arg2_cru_dir) {
  let var_name = arg0_var;
  let url = arg1_url;
  let cru_dir = arg2_cru_dir;
  let gz_name = path.basename(url);
  let nc_name = gz_name.endsWith(".gz") ? gz_name.slice(0, -3) : gz_name;
  let gz_path = path.join(cru_dir, gz_name);
  let nc_path = path.join(cru_dir, nc_name);

  fs.mkdirSync(cru_dir, { recursive: true });
  if (await verifyNetcdfFile(nc_path, var_name)) return `SKIP ${nc_name}`;
  if (fs.existsSync(nc_path)) fs.unlinkSync(nc_path);

  await downloadFileResumable(url, gz_path);
  let part_nc = `${nc_path}.part`;
  await new Promise((resolve, reject) => {
    let inp = fs.createReadStream(gz_path);
    let out = fs.createWriteStream(part_nc);
    let gunzip = zlib.createGunzip();
    inp.pipe(gunzip).pipe(out);
    out.on("finish", resolve);
    out.on("error", reject);
    inp.on("error", reject);
    gunzip.on("error", reject);
  });
  fs.renameSync(part_nc, nc_path);
  return `OK   ${nc_name}`;
}

/**
 * Acquires WorldClim 2.1, CRU TS 4.10, and TraCE-21ka climate inputs.
 * @alias climate_A.main
 *
 * @returns {Promise<void>}
 */
async function main () {
  let paths = hc.resolvePaths("climate");
  let cfg = hc.loadJson5("climate_config.json5");
  let raw_dir = paths.raw_dir;

  await acquireWorldclim(cfg, path.join(raw_dir, "worldclim"));
  let tasks = await fetchTrace21kManifest(cfg);
  await acquireCruOne("tmp", cfg.sources.cru_tmp_url, path.join(raw_dir, "cru"));
  await acquireCruOne("pre", cfg.sources.cru_pre_url, path.join(raw_dir, "cru"));

  for (let i = 0; i < tasks.length; i++) {
    let msg = await downloadTraceTask(tasks[i], path.join(raw_dir, "trace21k"));
    if (msg.startsWith("OK") || (i + 1) % 10 === 0 || i === tasks.length - 1)
      console.log(`  [${i + 1}/${tasks.length}] ${msg}`);
  }
}

module.exports = {
  acquireCruOne: acquireCruOne,
  acquireWorldclim: acquireWorldclim,
  downloadTraceTask: downloadTraceTask,
  fetchTrace21kManifest: fetchTrace21kManifest,
  main: main,
  verifyNetcdfFile: verifyNetcdfFile
};

if (require.main === module) {
  main().catch((e) => {
    console.error("[climate/A_acquire_sources] Failed:", e);
    process.exit(1);
  });
}
