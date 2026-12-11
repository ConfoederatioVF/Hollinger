//Import libraries
let AdmZip = require("adm-zip");
let GeoGridUtils = require("./GeoGridUtils.js");
let NetCDF4Writer = require("./NetCDF4Writer.js");
let child_process = require("node:child_process");
let fs = require("node:fs");
let path = require("node:path");

/**
 * Parses a NumPy `.npy` (v1.0 / v2.0 / v3.0) Buffer into `{ data, descr, fortran_order, shape }`.
 * Supports `|b1`, `|u1`, `<u1`, `<u2`, `<i2`, `<i4`, `<f4`, `<f8`.
 * @alias hollinger_core.decodeNpyBuffer
 *
 * @param {Buffer} arg0_buffer
 *
 * @returns {{ data: TypedArray, descr: string, fortran_order: boolean, shape: Array<number> }}
 */
function decodeNpyBuffer (arg0_buffer) {
  //Convert from parameters
  let buf = arg0_buffer;

  //Guard clause
  if (!buf || buf.length < 10 || buf[0] !== 0x93 || buf.toString("ascii", 1, 6) !== "NUMPY")
    throw new Error("Invalid .npy magic header");

  //Declare local instance variables.
  let major = buf[6];
  let hdr_len = (major === 1) ? buf.readUInt16LE(8) : buf.readUInt32LE(8);
  let hdr_start = (major === 1) ? 10 : 12;
  let hdr_str = buf.toString("utf8", hdr_start, hdr_start + hdr_len).trim();
  let data_offset = hdr_start + hdr_len;

  let descr_m = hdr_str.match(/'descr':\s*'([^']+)'/);
  let fortran_m = hdr_str.match(/'fortran_order':\s*(True|False)/);
  let shape_m = hdr_str.match(/'shape':\s*\(([^)]*)\)/);

  let descr = descr_m ? descr_m[1] : "<f4";
  let fortran_order = Boolean(fortran_m && fortran_m[1] === "True");
  let shape = shape_m ?
    shape_m[1].split(",").map((s) => s.trim()).filter(Boolean).map(Number) : [];
  let count = 1;

  for (let i = 0; i < shape.length; i++) count *= shape[i];

  let out = null;
  let raw_view = new DataView(buf.buffer, buf.byteOffset + data_offset, buf.byteLength - data_offset);

  //Function body
  if (descr === "|b1" || descr === "|u1" || descr === "<u1") {
    out = new Uint8Array(count);
    out.set(buf.subarray(data_offset, data_offset + count));
  } else if (descr === "<i2") {
    out = new Int16Array(count);
    for (let i = 0; i < count; i++) out[i] = raw_view.getInt16(i*2, true);
  } else if (descr === "<u2") {
    out = new Uint16Array(count);
    for (let i = 0; i < count; i++) out[i] = raw_view.getUint16(i*2, true);
  } else if (descr === "<i4") {
    out = new Int32Array(count);
    for (let i = 0; i < count; i++) out[i] = raw_view.getInt32(i*4, true);
  } else if (descr === "<f4") {
    out = new Float32Array(count);
    for (let i = 0; i < count; i++) out[i] = raw_view.getFloat32(i*4, true);
  } else if (descr === "<f8") {
    out = new Float64Array(count);
    for (let i = 0; i < count; i++) out[i] = raw_view.getFloat64(i*8, true);
  } else {
    throw new Error(`Unsupported .npy dtype: ${descr}`);
  }

  //Return statement
  return { data: out, descr: descr, fortran_order: fortran_order, shape: shape };
}

/**
 * Serialises a TypedArray + shape into a NumPy v1.0 `.npy` Buffer.
 * @alias hollinger_core.encodeNpyBuffer
 *
 * @param {TypedArray} arg0_data
 * @param {Array<number>} arg1_shape
 * @param {string} [arg2_descr]
 *
 * @returns {Buffer}
 */
function encodeNpyBuffer (arg0_data, arg1_shape, arg2_descr) {
  //Convert from parameters
  let data = arg0_data;
  let shape = arg1_shape;
  let descr = arg2_descr;

  if (!descr) {
    if (data instanceof Uint8Array) descr = "|u1";
    else if (data instanceof Int16Array) descr = "<i2";
    else if (data instanceof Uint16Array) descr = "<u2";
    else if (data instanceof Int32Array) descr = "<i4";
    else if (data instanceof Float64Array) descr = "<f8";
    else descr = "<f4";
  }

  //Declare local instance variables.
  let shape_str = (shape.length === 1) ? `(${shape[0]},)` : `(${shape.join(", ")})`;
  let dict_base = `{'descr': '${descr}', 'fortran_order': False, 'shape': ${shape_str}, }`;
  let total_hdr_unpadded = 10 + dict_base.length + 1;
  let pad_len = (16 - (total_hdr_unpadded % 16)) % 16;
  let hdr_text = `${dict_base}${" ".repeat(pad_len)}\n`;
  let hdr_buf = Buffer.from(hdr_text, "ascii");
  let pre_buf = Buffer.alloc(10);

  pre_buf[0] = 0x93;
  pre_buf.write("NUMPY", 1, "ascii");
  pre_buf[6] = 1;
  pre_buf[7] = 0;
  pre_buf.writeUInt16LE(hdr_buf.length, 8);

  let payload = Buffer.from(data.buffer, data.byteOffset, data.byteLength);

  //Return statement
  return Buffer.concat([pre_buf, hdr_buf, payload]);
}

/**
 * Reads a `.npy` file from disk.
 * @alias hollinger_core.readNpy
 *
 * @param {string} arg0_file_path
 *
 * @returns {{ data: TypedArray, descr: string, fortran_order: boolean, shape: Array<number> }}
 */
function readNpy (arg0_file_path) {
  //Return statement
  return decodeNpyBuffer(fs.readFileSync(arg0_file_path));
}

/**
 * Writes a TypedArray + shape as a `.npy` file on disk.
 * @alias hollinger_core.writeNpy
 *
 * @param {string} arg0_file_path
 * @param {TypedArray} arg1_data
 * @param {Array<number>} arg2_shape
 * @param {string} [arg3_descr]
 */
function writeNpy (arg0_file_path, arg1_data, arg2_shape, arg3_descr) {
  //Convert from parameters
  let file_path = arg0_file_path;

  //Function body
  fs.mkdirSync(path.dirname(file_path), { recursive: true });
  fs.writeFileSync(file_path, encodeNpyBuffer(arg1_data, arg2_shape, arg3_descr));
}

/**
 * Reads all arrays inside a NumPy `.npz` archive into a plain object `{ [key]: { data, shape, descr } }`.
 * @alias hollinger_core.readNpz
 *
 * @param {string} arg0_file_path
 *
 * @returns {Object}
 */
function readNpz (arg0_file_path) {
  //Convert from parameters
  let zip = new AdmZip(arg0_file_path);
  let entries = zip.getEntries();
  let result = {};

  //Function body
  for (let i = 0; i < entries.length; i++) {
    let entry = entries[i];
    if (entry.isDirectory || !entry.entryName.endsWith(".npy")) continue;
    let key = entry.entryName.slice(0, -4);
    result[key] = decodeNpyBuffer(entry.getData());
  }

  //Return statement
  return result;
}

/**
 * Writes a dictionary of `{ data, shape, descr? }` arrays into a `.npz` archive.
 * @alias hollinger_core.writeNpz
 *
 * @param {string} arg0_file_path
 * @param {Object} arg1_arrays
 */
function writeNpz (arg0_file_path, arg1_arrays) {
  //Convert from parameters
  let file_path = arg0_file_path;
  let arrays = arg1_arrays || {};

  //Declare local instance variables.
  let zip = new AdmZip();
  let keys = Object.keys(arrays);

  //Function body
  for (let i = 0; i < keys.length; i++) {
    let k = keys[i];
    let item = arrays[k];
    zip.addFile(`${k}.npy`, encodeNpyBuffer(item.data, item.shape, item.descr));
  }

  fs.mkdirSync(path.dirname(file_path), { recursive: true });
  zip.writeZip(file_path);
}

/**
 * Reads a 2D single-band GeoTIFF using `geotiff` and returns `{ data, height, width }`.
 * @alias hollinger_core.readGeoTiff2D
 *
 * @param {string} arg0_file_path
 *
 * @returns {Promise<{ data: TypedArray, height: number, width: number }>}
 */
async function readGeoTiff2D (arg0_file_path) {
  //Convert from parameters
  let { fromArrayBuffer } = require("geotiff");
  let buf = fs.readFileSync(arg0_file_path);
  let ab = buf.buffer.slice(buf.byteOffset, buf.byteOffset + buf.byteLength);
  let tiff = await fromArrayBuffer(ab);
  let img = await tiff.getImage();
  let rasters = await img.readRasters({ interleave: false });

  //Return statement
  return {
    data: rasters[0],
    height: img.getHeight(),
    width: img.getWidth()
  };
}

/**
 * Computes exact 2D Euclidean distance transform (`Felzenszwalb & Huttenlocher 2012`)
 * returning `{ dist: Float32Array, nn_row: Int32Array, nn_col: Int32Array }` over zero-distance
 * foreground cells (`mask[idx] === 0` is source! Set `mask[idx] > 0` for non-source pixels,
 * matching `scipy.ndimage.distance_transform_edt(non_source_mask)`).
 * @alias hollinger_core.distanceTransformEDT
 *
 * @param {Uint8Array|Array} arg0_non_source_mask - `> 0` where distance is computed, `0` on seed pixels.
 * @param {number} arg1_height
 * @param {number} arg2_width
 *
 * @returns {{ dist: Float32Array, nn_col: Int32Array, nn_row: Int32Array }}
 */
function distanceTransformEDT (arg0_non_source_mask, arg1_height, arg2_width) {
  //Convert from parameters
  let mask = arg0_non_source_mask;
  let H = arg1_height;
  let W = arg2_width;

  //Declare local instance variables.
  let INF = 1e20;
  let d1 = new Float64Array(H*W);
  let src_r = new Int32Array(H*W);
  let max_dim = Math.max(H, W);
  let v = new Int32Array(max_dim);
  let z = new Float64Array(max_dim + 1);
  let f = new Float64Array(max_dim);
  let g_sr = new Int32Array(max_dim);

  //Pass 1: 1D vertical EDT per column keeping nearest seed row
  for (let c = 0; c < W; c++) {
    let last_seed = -1;
    for (let r = 0; r < H; r++) {
      let idx = r*W + c;
      if (!mask[idx]) last_seed = r;
      if (last_seed >= 0) {
        let dr = r - last_seed;
        d1[idx] = dr*dr;
        src_r[idx] = last_seed;
      } else {
        d1[idx] = INF;
        src_r[idx] = -1;
      }
    }

    last_seed = -1;
    for (let r = H - 1; r >= 0; r--) {
      let idx = r*W + c;
      if (!mask[idx]) last_seed = r;
      if (last_seed >= 0) {
        let dr = last_seed - r;
        let d2 = dr*dr;
        if (d2 < d1[idx]) {
          d1[idx] = d2;
          src_r[idx] = last_seed;
        }
      }
    }
  }

  //Pass 2: 1D parabolic lower-envelope across columns per row
  let dist = new Float32Array(H*W);
  let nn_row = new Int32Array(H*W);
  let nn_col = new Int32Array(H*W);

  for (let r = 0; r < H; r++) {
    let row_off = r*W;
    for (let c = 0; c < W; c++) {
      f[c] = d1[row_off + c];
      g_sr[c] = src_r[row_off + c];
    }

    let k = 0;
    v[0] = 0;
    z[0] = -INF;
    z[1] = INF;

    for (let q = 1; q < W; q++) {
      let s = ((f[q] + q*q) - (f[v[k]] + v[k]*v[k]))/(2*q - 2*v[k]);
      while (k > 0 && s <= z[k]) {
        k--;
        s = ((f[q] + q*q) - (f[v[k]] + v[k]*v[k]))/(2*q - 2*v[k]);
      }
      if (s <= z[0] && f[q] < INF) {
        v[0] = q;
        z[0] = -INF;
        z[1] = INF;
      } else {
        k++;
        v[k] = q;
        z[k] = s;
        z[k + 1] = INF;
      }
    }

    let kk = 0;
    for (let c = 0; c < W; c++) {
      while (z[kk + 1] < c) kk++;
      let dc = c - v[kk];
      let d2 = dc*dc + f[v[kk]];
      let out_idx = row_off + c;

      dist[out_idx] = (d2 < INF*0.5) ? Math.sqrt(d2) : 0;
      nn_col[out_idx] = v[kk];
      nn_row[out_idx] = (g_sr[v[kk]] >= 0) ? g_sr[v[kk]] : r;
    }
  }

  //Return statement
  return { dist: dist, nn_col: nn_col, nn_row: nn_row };
}

/**
 * 8-connected component labeling matching `scipy.ndimage.label(mask, structure=ones((3,3)))`.
 * @alias hollinger_core.connectedComponents8
 *
 * @param {Uint8Array} arg0_mask
 * @param {number} arg1_height
 * @param {number} arg2_width
 *
 * @returns {{ labels: Int32Array, num_features: number }}
 */
function connectedComponents8 (arg0_mask, arg1_height, arg2_width) {
  //Convert from parameters
  let mask = arg0_mask;
  let H = arg1_height;
  let W = arg2_width;

  //Declare local instance variables.
  let labels = new Int32Array(H*W);
  let num_features = 0;
  let queue = new Int32Array(H*W);

  //Function body
  for (let i = 0; i < H*W; i++) {
    if (!mask[i] || labels[i] !== 0) continue;
    num_features++;
    let cur = num_features;
    labels[i] = cur;
    let q_head = 0;
    let q_tail = 0;
    queue[q_tail++] = i;

    while (q_head < q_tail) {
      let idx = queue[q_head++];
      let r = Math.trunc(idx/W);
      let c = idx - r*W;

      for (let dr = -1; dr <= 1; dr++) {
        let nr = r + dr;
        if (nr < 0 || nr >= H) continue;
        for (let dc = -1; dc <= 1; dc++) {
          if (dr === 0 && dc === 0) continue;
          let nc = c + dc;
          if (nc < 0 || nc >= W) continue;
          let nidx = nr*W + nc;
          if (mask[nidx] && labels[nidx] === 0) {
            labels[nidx] = cur;
            queue[q_tail++] = nidx;
          }
        }
      }
    }
  }

  //Return statement
  return { labels: labels, num_features: num_features };
}

/**
 * Returns the `(lat, lon)` coordinate Float32Arrays for `width x height`.
 * @alias hollinger_core.getGridCoords
 *
 * @param {number} [arg0_width=4320]
 * @param {number} [arg1_height=2160]
 *
 * @returns {{ lat: Float32Array, lon: Float32Array }}
 */
function getGridCoords (arg0_width, arg1_height) {
  //Return statement
  return GeoGridUtils.getGridCoordinates({
    height: (arg1_height !== undefined) ? arg1_height : 2160,
    width: (arg0_width !== undefined) ? arg0_width : 4320
  });
}

/**
 * Writes a compressed CF-1.8 uint8 categorical NetCDF-4 dataset via `h5wasm/node`.
 * @alias hollinger_core.writeCategoricalNetCDF4
 *
 * @param {string} arg0_nc_path
 * @param {Object} arg1_spec
 * @param {Function} arg2_get_slice_fn
 *
 * @returns {Promise<void>}
 */
async function writeCategoricalNetCDF4 (arg0_nc_path, arg1_spec, arg2_get_slice_fn) {
  //Convert from parameters
  let nc_path = path.resolve(arg0_nc_path);
  let spec = arg1_spec;
  let get_slice_fn = arg2_get_slice_fn;

  //Declare local instance variables.
  let cell_area_f32 = Float32Array.from(spec.cell_area_km2);
  let chunk_shape = spec.chunk_shape ? spec.chunk_shape : [1, 216, 432];
  let comp_level = (spec.compression_level !== undefined) ? spec.compression_level : 4;
  let h5 = await NetCDF4Writer.getH5();
  let height = spec.lat.length;
  let num_times = spec.years.length;
  let width = spec.lon.length;
  let years_i32 = Int32Array.from(spec.years);

  fs.mkdirSync(path.dirname(nc_path), { recursive: true });
  if (fs.existsSync(nc_path)) fs.unlinkSync(nc_path);

  let file = new h5.File(nc_path, "w");
  try {
    file.create_attribute("Conventions", "CF-1.8");
    let g_keys = Object.keys(spec.global_attrs || {});
    for (let i = 0; i < g_keys.length; i++)
      file.create_attribute(g_keys[i], spec.global_attrs[g_keys[i]]);

    let time_ds = file.create_dataset({ data: years_i32, dtype: "<i4", name: "time", shape: [num_times] });
    time_ds.create_attribute("standard_name", "time");
    time_ds.create_attribute("long_name", "Signed calendar year (negative = BC, 0 = 1 AD matching HYDE, positive = AD)");
    time_ds.create_attribute("units", "years");
    time_ds.create_attribute("axis", "T");

    let lat_ds = file.create_dataset({ data: spec.lat, dtype: "<f4", name: "lat", shape: [height] });
    lat_ds.create_attribute("standard_name", "latitude");
    lat_ds.create_attribute("long_name", "Latitude of gridcell centre");
    lat_ds.create_attribute("units", "degrees_north");
    lat_ds.create_attribute("axis", "Y");

    let lon_ds = file.create_dataset({ data: spec.lon, dtype: "<f4", name: "lon", shape: [width] });
    lon_ds.create_attribute("standard_name", "longitude");
    lon_ds.create_attribute("long_name", "Longitude of gridcell centre");
    lon_ds.create_attribute("units", "degrees_east");
    lon_ds.create_attribute("axis", "X");

    let area_ds = file.create_dataset({ data: cell_area_f32, dtype: "<f4", name: "cell_area_km2", shape: [height] });
    area_ds.create_attribute("long_name", "Exact WGS84 ellipsoidal area of each 5-arcminute gridcell by latitude row");
    area_ds.create_attribute("units", "km2");

    let first_slice = await get_slice_fn(spec.years[0], 0);
    let data_ds = file.create_dataset({
      chunks: chunk_shape,
      compression: comp_level,
      data: first_slice,
      dtype: "B",
      maxshape: [num_times, height, width],
      name: spec.var_name,
      shape: [1, height, width]
    });
    if (num_times > 1) data_ds.resize([num_times, height, width]);
    data_ds.create_attribute("long_name", spec.var_long_name || spec.var_name);
    data_ds.create_attribute("coordinates", "time lat lon");
    data_ds.create_attribute("flag_values", Uint8Array.from(spec.flag_values || []));
    data_ds.create_attribute("flag_meanings", spec.flag_meanings || "");

    try {
      h5.Module.set_scale(file.file_id, "time", "time");
      h5.Module.set_scale(file.file_id, "lat", "lat");
      h5.Module.set_scale(file.file_id, "lon", "lon");
      h5.Module.attach_scale(file.file_id, "cell_area_km2", "lat", 0);
      h5.Module.attach_scale(file.file_id, spec.var_name, "time", 0);
      h5.Module.attach_scale(file.file_id, spec.var_name, "lat", 1);
      h5.Module.attach_scale(file.file_id, spec.var_name, "lon", 2);
    } catch (e) {}

    for (let i = 1; i < num_times; i++) {
      let slice = await get_slice_fn(spec.years[i], i);
      data_ds.write_slice([[i, i + 1], [0, height], [0, width]], slice);
    }
  } finally {
    file.close();
  }
}

/**
 * Invokes `core/hollinger_spotcheck_plotter.py` to render Matplotlib categorical spot-check sheets.
 * @alias hollinger_core.renderCategoricalSpotcheckSheet
 *
 * @param {string} arg0_out_png
 * @param {Array<{ data: Uint8Array, lat_max: number, lat_min: number, lon_max: number, lon_min: number, title: string }>} arg1_panels
 * @param {Object} arg2_palette_rgb
 * @param {Array<Array>} arg3_legend_items
 * @param {string} arg4_sheet_title
 * @param {number} [arg5_ncols=3]
 */
function renderCategoricalSpotcheckSheet (arg0_out_png, arg1_panels, arg2_palette_rgb, arg3_legend_items, arg4_sheet_title, arg5_ncols) {
  //Convert from parameters
  let out_png = path.resolve(arg0_out_png);
  let panels = arg1_panels || [];
  let palette_rgb = arg2_palette_rgb || {};
  let legend_items = arg3_legend_items || [];
  let sheet_title = String(arg4_sheet_title || "");
  let ncols = (arg5_ncols !== undefined) ? arg5_ncols : 3;

  //Declare local instance variables.
  let tmp_dir = fs.mkdtempSync(path.join(path.dirname(out_png), "_spot_tmp_"));
  let spec_panels = [];

  //Function body
  try {
    for (let i = 0; i < panels.length; i++) {
      let p = panels[i];
      let bin_path = path.join(tmp_dir, `panel_${i}.bin`);
      fs.writeFileSync(bin_path, Buffer.from(p.data.buffer, p.data.byteOffset, p.data.byteLength));
      spec_panels.push({
        bin_path: bin_path,
        lat_max: p.lat_max,
        lat_min: p.lat_min,
        lon_max: p.lon_max,
        lon_min: p.lon_min,
        title: p.title
      });
    }

    let manifest_path = path.join(tmp_dir, "manifest.json");
    fs.writeFileSync(manifest_path, JSON.stringify({
      legend_items: legend_items,
      ncols: ncols,
      out_png: out_png,
      palette_rgb: palette_rgb,
      panels: spec_panels,
      sheet_title: sheet_title
    }), "utf8");

    let plotter_py = path.join(__dirname, "hollinger_spotcheck_plotter.py");
    let res = child_process.spawnSync("python", [plotter_py, manifest_path], { encoding: "utf8" });
    if (res.status !== 0)
      throw new Error(`hollinger_spotcheck_plotter.py failed (${res.status}): ${res.stderr || res.stdout}`);
  } finally {
    fs.rmSync(tmp_dir, { force: true, recursive: true });
  }
}

module.exports = {
  GeoGridUtils: GeoGridUtils,
  NetCDF4Writer: NetCDF4Writer,
  computeCellAreaByRow: (arg0_w, arg1_h) => GeoGridUtils.computeCellAreaByRow({ width: arg0_w || 4320, height: arg1_h || 2160 }),
  connectedComponents8: connectedComponents8,
  decodeFloat32GeoPNG: (arg0_p) => GeoGridUtils.decodeFloat32GeoPNG(arg0_p),
  decodeNpyBuffer: decodeNpyBuffer,
  decodeUint32GeoPNG: (arg0_p) => GeoGridUtils.decodeUint32GeoPNG(arg0_p),
  distanceTransformEDT: distanceTransformEDT,
  encodeFloat32GeoPNG: (arg0_p, arg1_arr, arg2_opts) => GeoGridUtils.encodeFloat32GeoPNG(arg0_p, arg1_arr, arg2_opts),
  encodeNpyBuffer: encodeNpyBuffer,
  encodeUint32GeoPNG: (arg0_p, arg1_arr, arg2_opts) => GeoGridUtils.encodeUint32GeoPNG(arg0_p, arg1_arr, arg2_opts),
  getBaseDir: () => path.resolve(__dirname, ".."),
  getGridCoords: getGridCoords,
  getTimestepYears: () => GeoGridUtils.getTimestepYears(GeoGridUtils.loadConfig("model_config.json5")),
  loadJson5: (arg0_name) => GeoGridUtils.loadConfig(arg0_name),
  readGeoTiff2D: readGeoTiff2D,
  readNpy: readNpy,
  readNpz: readNpz,
  renderCategoricalSpotcheckSheet: renderCategoricalSpotcheckSheet,
  resolvePaths: (arg0_ind) => GeoGridUtils.resolvePaths(arg0_ind || "landarea"),
  writeCategoricalNetCDF4: writeCategoricalNetCDF4,
  writeNpy: writeNpy,
  writeNpz: writeNpz
};
