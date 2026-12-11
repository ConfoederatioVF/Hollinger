"use strict";

let fs = require("node:fs");
let path = require("node:path");

let netcdfjs = require("netcdfjs");

/**
 * Pure Node.js NetCDF-3 / NetCDF-4 (HDF5) reader and CF-1.8 compressed NetCDF-4 writer powered by h5wasm and netcdfjs.
 */
class NetCDF4Writer {
  static _h5_module = null;
  static _mounted_dirs = new Set();

  /**
   * Lazily initialises the h5wasm/node WebAssembly module.
   *
   * @returns {Promise<Object>}
   */
  static async getH5 () {
    //Guard clause
    if (this._h5_module)
      return this._h5_module;

    //Declare local instance variables
    let h5wasm = await import("h5wasm/node");
    await h5wasm.ready;
    this._h5_module = h5wasm;

    //Return statement
    return h5wasm;
  }

  /**
   * Checks whether a file begins with the HDF5 magic signature (NetCDF-4) or classic CDF signature (NetCDF-3).
   *
   * @param {string} arg0_file_path
   *
   * @returns {string} "hdf5" | "netcdf3" | "unknown"
   */
  static detectFormat (arg0_file_path) {
    //Convert from parameters
    let file_path = arg0_file_path;

    //Declare local instance variables
    let buf = Buffer.alloc(8);
    let fd = fs.openSync(file_path, "r");
    fs.readSync(fd, buf, 0, 8, 0);
    fs.closeSync(fd);

    if (buf[0] === 0x89 && buf[1] === 0x48 && buf[2] === 0x44 && buf[3] === 0x46)
      return "hdf5";
    if (buf[0] === 0x43 && buf[1] === 0x44 && buf[2] === 0x46)
      return "netcdf3";

    //Return statement
    return "unknown";
  }

  /**
   * Opens a NetCDF-3 or NetCDF-4/HDF5 file and returns a uniform handle for reading variables and slices.
   *
   * @param {string} arg0_file_path
   *
   * @returns {Promise<Object>}
   */
  static async openRead (arg0_file_path) {
    //Convert from parameters
    let file_path = path.resolve(arg0_file_path);

    //Declare local instance variables
    let format = this.detectFormat(file_path);

    if (format === "hdf5") {
      let h5 = await this.getH5();
      let h5_file = new h5.File(file_path, "r");

      //Return statement
      return {
        close: () => h5_file.close(),
        format: "hdf5",
        getShape: (arg0_name) => h5_file.get(arg0_name).shape,
        getSlice: (arg0_name, arg1_ranges) => h5_file.get(arg0_name).slice(arg1_ranges),
        getValue: (arg0_name) => h5_file.get(arg0_name).value,
        keys: () => h5_file.keys(),
        raw: h5_file,
      };
    }

    if (format === "netcdf3") {
      let file_size = fs.statSync(file_path).size;
      let fd = fs.openSync(file_path, "r");
      let reader = null;
      let head_sizes = [262144, 1048576, 4194304];

      for (let i = 0; i < head_sizes.length; i++) {
        let h_len = Math.min(file_size, head_sizes[i]);
        let head_buf = Buffer.allocUnsafe(h_len);
        let bytes_read = fs.readSync(fd, head_buf, 0, h_len, 0);
        try {
          reader = new netcdfjs.NetCDFReader(head_buf.subarray(0, bytes_read));
          break;
        } catch (err) {
          if (i === head_sizes.length - 1 || h_len >= file_size) {
            fs.closeSync(fd);
            throw err;
          }
        }
      }

      let record_step = reader.header.recordDimension ? reader.header.recordDimension.recordStep : 0;
      let getVarShape = (arg0_name) => {
        let v = reader.variables.find((item) => item.name === arg0_name);
        if (!v) return [];
        return v.dimensions.map((dim_idx) => {
          let sz = reader.dimensions[dim_idx].size;
          return (sz === 0) ? reader.header.recordDimension.length : sz;
        });
      };
      let typeByteSize = (arg0_type) => {
        if (arg0_type === "byte" || arg0_type === "char") return 1;
        if (arg0_type === "short") return 2;
        if (arg0_type === "int" || arg0_type === "float") return 4;
        if (arg0_type === "double") return 8;
        return 4;
      };
      let decodeTypedRange = (arg0_buf, arg1_type, arg2_out, arg3_out_offset, arg4_elem_count) => {
        let t = arg1_type;
        let step = typeByteSize(t);
        for (let i = 0; i < arg4_elem_count; i++) {
          let b_off = i*step;
          if (t === "float") arg2_out[arg3_out_offset + i] = arg0_buf.readFloatBE(b_off);
          else if (t === "double") arg2_out[arg3_out_offset + i] = arg0_buf.readDoubleBE(b_off);
          else if (t === "short") arg2_out[arg3_out_offset + i] = arg0_buf.readInt16BE(b_off);
          else if (t === "int") arg2_out[arg3_out_offset + i] = arg0_buf.readInt32BE(b_off);
          else if (t === "byte") arg2_out[arg3_out_offset + i] = arg0_buf.readInt8(b_off);
          else arg2_out[arg3_out_offset + i] = arg0_buf.readUInt8(b_off);
        }
      };
      let readChunked = (arg0_v, arg1_file_offset, arg2_elem_count, arg3_out, arg4_out_offset) => {
        let elem_sz = typeByteSize(arg0_v.type);
        let byte_len = arg2_elem_count*elem_sz;
        let tmp_buf = Buffer.allocUnsafe(byte_len);
        let total_read = 0;
        while (total_read < byte_len) {
          let n = fs.readSync(fd, tmp_buf, total_read, byte_len - total_read, arg1_file_offset + total_read);
          if (n <= 0) break;
          total_read += n;
        }
        decodeTypedRange(tmp_buf, arg0_v.type, arg3_out, arg4_out_offset, arg2_elem_count);
      };
      let allocOut = (arg0_type, arg1_len) => {
        if (arg0_type === "double") return new Float64Array(arg1_len);
        if (arg0_type === "int") return new Int32Array(arg1_len);
        if (arg0_type === "short") return new Int16Array(arg1_len);
        if (arg0_type === "byte") return new Int8Array(arg1_len);
        return new Float32Array(arg1_len);
      };

      //Return statement
      return {
        close: () => { fs.closeSync(fd); },
        format: "netcdf3",
        getShape: getVarShape,
        getSlice: (arg0_name, arg1_ranges) => {
          let v = reader.variables.find((item) => item.name === arg0_name);
          let shape = getVarShape(arg0_name);
          let ranges = arg1_ranges || shape.map((s) => [0, s]);
          let elem_sz = typeByteSize(v.type);
          if (shape.length === 1) {
            let i0 = ranges[0][0], i1 = ranges[0][1];
            let cnt = i1 - i0;
            let out = allocOut(v.type, cnt);
            if (!v.record) {
              readChunked(v, v.offset + i0*elem_sz, cnt, out, 0);
            } else {
              for (let i = 0; i < cnt; i++) readChunked(v, v.offset + (i0 + i)*record_step, 1, out, i);
            }
            return out;
          }
          let t0 = ranges[0][0];
          let t1 = ranges[0][1];
          let n_t = t1 - t0;
          let full_row_slice = (shape.length === 3 && ranges[1][0] === 0 && ranges[1][1] === shape[1] && ranges[2][0] === 0 && ranges[2][1] === shape[2]);
          if (shape.length === 3 && full_row_slice) {
            let slice_elems = shape[1]*shape[2];
            let out = allocOut(v.type, n_t*slice_elems);
            for (let dt = 0; dt < n_t; dt++) {
              let rec = t0 + dt;
              let rec_off = v.record ? (v.offset + rec*record_step) : (v.offset + rec*slice_elems*elem_sz);
              readChunked(v, rec_off, slice_elems, out, dt*slice_elems);
            }
            return out;
          }
          if (shape.length === 3) {
            let r0 = ranges[1][0], r1 = ranges[1][1], c0 = ranges[2][0], c1 = ranges[2][1];
            let nr = r1 - r0, nc = c1 - c0;
            let out = allocOut(v.type, n_t*nr*nc);
            let slice_elems = shape[1]*shape[2];
            for (let dt = 0; dt < n_t; dt++) {
              let rec = t0 + dt;
              let base_off = v.record ? (v.offset + rec*record_step) : (v.offset + rec*slice_elems*elem_sz);
              for (let dr = 0; dr < nr; dr++) {
                let row_off = base_off + ((r0 + dr)*shape[2] + c0)*elem_sz;
                readChunked(v, row_off, nc, out, (dt*nr + dr)*nc);
              }
            }
            return out;
          }
          throw new Error(`[NetCDF4Writer] Unsupported netcdf3 slice rank ${shape.length} for ${arg0_name}`);
        },
        getValue: (arg0_name) => {
          let v = reader.variables.find((item) => item.name === arg0_name);
          let shape = getVarShape(arg0_name);
          let total_elems = shape.reduce((a, b) => a*b, 1);
          let out = allocOut(v.type, total_elems);
          if (!v.record) {
            readChunked(v, v.offset, total_elems, out, 0);
            return out;
          }
          let n_recs = shape[0];
          let per_rec = Math.trunc(total_elems/n_recs);
          for (let r = 0; r < n_recs; r++) readChunked(v, v.offset + r*record_step, per_rec, out, r*per_rec);
          return out;
        },
        keys: () => reader.variables.map((v) => v.name),
        raw: reader
      };
    }

    console.error(`[NetCDF4Writer] Unsupported file format for: ${file_path}`);

    //Return statement
    return null;
  }

  /**
   * Writes the CF-1.8 compliant compressed NetCDF-4 file landarea_Hollinger.nc directly on disk via h5wasm/node.
   *
   * @param {string} arg0_output_path
   * @param {Object} arg1_spec
   *  @param {Float64Array|Float32Array} arg1_spec.cell_area_km2
   *  @param {Array<number>} arg1_spec.chunk_shape
   *  @param {number} arg1_spec.compression_level
   *  @param {Float32Array} arg1_spec.lat
   *  @param {Float32Array} arg1_spec.lon
   *  @param {Array<number>} arg1_spec.years
   * @param {Function} arg2_get_slice_fn - Async or sync callback(year, t_idx) -> Float32Array(2160*4320)
   *
   * @returns {Promise<void>}
   */
  static async writeHollingerNetCDF4 (arg0_output_path, arg1_spec, arg2_get_slice_fn) {
    //Convert from parameters
    let output_path = path.resolve(arg0_output_path);
    let spec = arg1_spec;
    let get_slice_fn = arg2_get_slice_fn;

    //Declare local instance variables
    let cell_area_f32 = Float32Array.from(spec.cell_area_km2);
    let chunk_shape = spec.chunk_shape ? spec.chunk_shape : [1, 216, 432];
    let comp_level = (spec.compression_level !== undefined) ? spec.compression_level : 4;
    let dir_path = path.dirname(output_path);
    let h5 = await this.getH5();
    let height = spec.lat.length;
    let num_times = spec.years.length;
    let width = spec.lon.length;
    let years_i32 = Int32Array.from(spec.years);

    if (!fs.existsSync(dir_path))
      fs.mkdirSync(dir_path, { recursive: true });
    if (fs.existsSync(output_path))
      fs.unlinkSync(output_path);

    let file = new h5.File(output_path, "w");

    //1. Global CF-1.8 metadata attributes
    file.create_attribute("Conventions", "CF-1.8");
    file.create_attribute("title", "landarea: Dynamic Global Ice-Free Land Area and Glaciation (10000 BC - 2026 AD)");
    file.create_attribute("institution", "Project 1509 - SVEA / landuse_Hollinger Geomorphology Pipeline");
    file.create_attribute("source", "OSM Land Polygons, ETOPO 2022 (Bedrock & Surface), PMIP4 GLAC-1D, HydroLAKES v1.0, Global Dam Watch v1.0, Natural Earth Glaciers & Antarctic Ice Shelves, Curated Historical Reclamation & Paleolake Registries");
    file.create_attribute("comment", "Signed float32 km2 per 5-arcminute WGS84 cell. Positive (>0) = ice-free terrestrial land; Negative (<0) = glaciated area (grounded ice sheets, mountain glaciers, and permanent year-round floating ice shelves); Zero (0) = sea, seasonal sea ice, lakes, and impounded reservoirs. Precedence: Land > Glaciated > Sea. Year 0 corresponds to 1 AD (matching HYDE).");
    file.create_attribute("history", `Created ${new Date().toISOString()} by landuse_Hollinger/landarea Node.js pipeline`);

    //2. Coordinate variables
    let time_ds = file.create_dataset({
      data: years_i32,
      dtype: "<i4",
      name: "time",
      shape: [num_times],
    });
    time_ds.create_attribute("standard_name", "time");
    time_ds.create_attribute("long_name", "Signed calendar year (negative = BC, 0 = 1 AD matching HYDE, positive = AD)");
    time_ds.create_attribute("units", "years");
    time_ds.create_attribute("axis", "T");

    let lat_ds = file.create_dataset({
      data: spec.lat,
      dtype: "<f4",
      name: "lat",
      shape: [height],
    });
    lat_ds.create_attribute("standard_name", "latitude");
    lat_ds.create_attribute("long_name", "Latitude of gridcell centre");
    lat_ds.create_attribute("units", "degrees_north");
    lat_ds.create_attribute("axis", "Y");

    let lon_ds = file.create_dataset({
      data: spec.lon,
      dtype: "<f4",
      name: "lon",
      shape: [width],
    });
    lon_ds.create_attribute("standard_name", "longitude");
    lon_ds.create_attribute("long_name", "Longitude of gridcell centre");
    lon_ds.create_attribute("units", "degrees_east");
    lon_ds.create_attribute("axis", "X");

    let area_ds = file.create_dataset({
      data: cell_area_f32,
      dtype: "<f4",
      name: "cell_area_km2",
      shape: [height],
    });
    area_ds.create_attribute("long_name", "Exact WGS84 ellipsoidal area of each 5-arcminute gridcell by latitude row");
    area_ds.create_attribute("units", "km2");

    //3. Primary 3D compressed float32 land_area dataset (chunked per timestep for streaming writes)
    let first_slice = await get_slice_fn(spec.years[0], 0);
    let land_ds = file.create_dataset({
      chunks: chunk_shape,
      compression: comp_level,
      data: first_slice,
      dtype: "<f4",
      maxshape: [num_times, height, width],
      name: "land_area",
      shape: [1, height, width],
    });
    if (num_times > 1)
      land_ds.resize([num_times, height, width]);
    land_ds.create_attribute("long_name", "Signed terrestrial land (>0) and glaciated (<0) area per gridcell; sea/water = 0");
    land_ds.create_attribute("units", "km2");
    land_ds.create_attribute("coordinates", "time lat lon");
    land_ds.create_attribute("precedence", "land > glaciated > sea");

    //4. Attach HDF5 / NetCDF-4 Dimension Scales so netCDF4-python, xarray, Panoply, and QGIS recognise named dimensions
    try {
      h5.Module.set_scale(file.file_id, "time", "time");
      h5.Module.set_scale(file.file_id, "lat", "lat");
      h5.Module.set_scale(file.file_id, "lon", "lon");
      h5.Module.attach_scale(file.file_id, "cell_area_km2", "lat", 0);
      h5.Module.attach_scale(file.file_id, "land_area", "time", 0);
      h5.Module.attach_scale(file.file_id, "land_area", "lat", 1);
      h5.Module.attach_scale(file.file_id, "land_area", "lon", 2);
    } catch (err) {
      console.error("[NetCDF4Writer] Warning: could not attach HDF5 dimension scales:", err.message);
    }

    //5. Stream remaining timestep slices directly into compressed HDF5 chunks
    for (let i = 1; i < num_times; i++) {
      let year = spec.years[i];
      let slice = await get_slice_fn(year, i);
      land_ds.write_slice([[i, i + 1], [0, height], [0, width]], slice);
    }

    file.close();
  }

  /**
   * Writes a generic CF-1.8 compressed NetCDF-4 dataset for any Hollinger float32 indicator directly via h5wasm/node.
   *
   * @param {string} arg0_output_path
   * @param {Object} arg1_spec
   *  @param {Float64Array|Float32Array} arg1_spec.cell_area_km2
   *  @param {Array<number>} [arg1_spec.chunk_shape=[1, 216, 432]]
   *  @param {string} [arg1_spec.comment]
   *  @param {number} [arg1_spec.compression_level=4]
   *  @param {string} [arg1_spec.history]
   *  @param {string} [arg1_spec.institution]
   *  @param {Float32Array} arg1_spec.lat
   *  @param {Float32Array} arg1_spec.lon
   *  @param {string} [arg1_spec.long_name]
   *  @param {string} [arg1_spec.source]
   *  @param {string} [arg1_spec.title]
   *  @param {string} [arg1_spec.units="km2"]
   *  @param {string} arg1_spec.var_name
   *  @param {Array<number>} arg1_spec.years
   * @param {Function} arg2_get_slice_fn - Async or sync callback(year, t_idx) -> Float32Array(2160*4320)
   *
   * @returns {Promise<void>}
   */
  static async writeIndicatorNetCDF4 (arg0_output_path, arg1_spec, arg2_get_slice_fn) {
    //Convert from parameters
    let output_path = path.resolve(arg0_output_path);
    let spec = arg1_spec;
    let get_slice_fn = arg2_get_slice_fn;

    //Declare local instance variables
    let cell_area_f32 = Float32Array.from(spec.cell_area_km2);
    let chunk_shape = spec.chunk_shape ? spec.chunk_shape : [1, 216, 432];
    let comp_level = (spec.compression_level !== undefined) ? spec.compression_level : 4;
    let dir_path = path.dirname(output_path);
    let h5 = await this.getH5();
    let height = spec.lat.length;
    let num_times = spec.years.length;
    let units = spec.units ? spec.units : "km2";
    let var_name = spec.var_name;
    let width = spec.lon.length;
    let years_i32 = Int32Array.from(spec.years);

    if (!fs.existsSync(dir_path))
      fs.mkdirSync(dir_path, { recursive: true });
    if (fs.existsSync(output_path))
      fs.unlinkSync(output_path);

    let file = new h5.File(output_path, "w");

    file.create_attribute("Conventions", "CF-1.8");
    file.create_attribute("title", spec.title || `${var_name}: Hollinger Global Land-Use Reconstruction (10000 BC - 2026 AD)`);
    file.create_attribute("institution", spec.institution || "Project 1509 - SVEA / landuse_Hollinger");
    file.create_attribute("source", spec.source || "HYDE 3.5 + Hollinger landarea.nc + Holdridge/Koppen-Geiger + FAOSTAT/WDI/GHSL/ArchaeoGLOBE");
    file.create_attribute("comment", spec.comment || "Float32 km2 per 5-arcminute WGS84 gridcell. Sea/water/glaciated = 0.0. Year 0 = 1 AD matching HYDE. 2026 AD anchored to 2025 landarea.nc.");
    file.create_attribute("history", spec.history || `Created ${new Date().toISOString()} by landuse_Hollinger Node.js pipeline`);

    let time_ds = file.create_dataset({
      data: years_i32,
      dtype: "<i4",
      name: "time",
      shape: [num_times],
    });
    time_ds.create_attribute("standard_name", "time");
    time_ds.create_attribute("long_name", "Signed calendar year (negative = BC, 0 = 1 AD matching HYDE, positive = AD)");
    time_ds.create_attribute("units", "years");
    time_ds.create_attribute("axis", "T");

    let lat_ds = file.create_dataset({
      data: spec.lat,
      dtype: "<f4",
      name: "lat",
      shape: [height],
    });
    lat_ds.create_attribute("standard_name", "latitude");
    lat_ds.create_attribute("long_name", "Latitude of gridcell centre");
    lat_ds.create_attribute("units", "degrees_north");
    lat_ds.create_attribute("axis", "Y");

    let lon_ds = file.create_dataset({
      data: spec.lon,
      dtype: "<f4",
      name: "lon",
      shape: [width],
    });
    lon_ds.create_attribute("standard_name", "longitude");
    lon_ds.create_attribute("long_name", "Longitude of gridcell centre");
    lon_ds.create_attribute("units", "degrees_east");
    lon_ds.create_attribute("axis", "X");

    let area_ds = file.create_dataset({
      data: cell_area_f32,
      dtype: "<f4",
      name: "cell_area_km2",
      shape: [height],
    });
    area_ds.create_attribute("long_name", "Exact WGS84 ellipsoidal area of each 5-arcminute gridcell by latitude row");
    area_ds.create_attribute("units", "km2");

    let first_slice = await get_slice_fn(spec.years[0], 0);
    let data_ds = file.create_dataset({
      chunks: chunk_shape,
      compression: comp_level,
      data: first_slice,
      dtype: "<f4",
      maxshape: [num_times, height, width],
      name: var_name,
      shape: [1, height, width],
    });
    if (num_times > 1)
      data_ds.resize([num_times, height, width]);
    data_ds.create_attribute("long_name", spec.long_name || var_name);
    data_ds.create_attribute("units", units);
    data_ds.create_attribute("coordinates", "time lat lon");

    try {
      h5.Module.set_scale(file.file_id, "time", "time");
      h5.Module.set_scale(file.file_id, "lat", "lat");
      h5.Module.set_scale(file.file_id, "lon", "lon");
      h5.Module.attach_scale(file.file_id, "cell_area_km2", "lat", 0);
      h5.Module.attach_scale(file.file_id, var_name, "time", 0);
      h5.Module.attach_scale(file.file_id, var_name, "lat", 1);
      h5.Module.attach_scale(file.file_id, var_name, "lon", 2);
    } catch (err) {
      console.error(`[NetCDF4Writer] Warning: could not attach HDF5 dimension scales for ${var_name}:`, err.message);
    }

    for (let i = 1; i < num_times; i++) {
      let year = spec.years[i];
      let slice = await get_slice_fn(year, i);
      data_ds.write_slice([[i, i + 1], [0, height], [0, width]], slice);
    }

    file.close();
  }
}

module.exports = NetCDF4Writer;
