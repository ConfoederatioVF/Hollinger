"use strict";

let fs = require("node:fs");
let os = require("node:os");
let path = require("node:path");
let { isMainThread, parentPort, Worker, workerData } = require("node:worker_threads");

let C2_CroplandHelpers = require("./C2_cropland_helpers");
let GeoGridUtils = require("../../core/GeoGridUtils");
let HollingerLanduseGPU = require("../../core/HollingerLanduseGPU");
let LanduseHarmoniser = require("../../core/LanduseHarmoniser");
let NetCDF4Writer = require("../../core/NetCDF4Writer");

/**
 * Pass-3 Harmonisation & Transformation Pipeline for the 8 Cropland-family indicators:
 * ir_rice, rf_rice, ir_norice, rf_norice, tot_rice, tot_irri, tot_rainfed, cropland.
 */
class C2_TransformCroplandSuite {
  /**
   * Assembles all 8 CF-1.8 compressed NetCDF-4 files in exports/ in parallel (8 worker threads)
   * from temporary float32 shards (or GeoPNG fallback) and cleans up the shard directory.
   *
   * @param {Object} arg0_context
   *
   * @returns {Promise<Array<Object>>}
   */
  static async assembleNetcdfOutputs (arg0_context) {
    //Convert from parameters
    let ctx = arg0_context;

    //Declare local instance variables
    let base_dir = ctx.base_dir;
    let cell_area_by_row = ctx.cell_area_by_row;
    let cfg = ctx.cfg;
    let cfg_by_id = ctx.cfg_by_id;
    let coords = ctx.coords;
    let indicator_meta = ctx.indicator_meta;
    let indicator_order = ctx.indicator_order;
    let shard_dir = ctx.shard_dir;
    let specs_by_id = ctx.specs_by_id;
    let years = ctx.years;

    console.log(`[C2_cropland] Assembling all ${indicator_order.length} CF-1.8 NetCDF-4 files in parallel ...`);

    let results = await Promise.all(indicator_order.map((arg0_id) => new Promise((arg0_resolve, arg1_reject) => {
      let id = arg0_id;
      let ind_cfg = cfg_by_id[id];
      let meta = indicator_meta[id];
      let nc_path = path.join(base_dir, "exports", ind_cfg.nc_filename);
      let spec = specs_by_id[id] || {};
      let w = new Worker(__filename, {
        workerData: {
          cell_area_by_row: cell_area_by_row,
          chunk_shape: cfg.encoding.netcdf_chunk_shape,
          compression_level: cfg.encoding.netcdf_compression_level,
          geopng_prefix: meta.geopng_prefix,
          id: id,
          lat: coords.lat,
          lon: coords.lon,
          long_name: ind_cfg.long_name,
          nc_filename: ind_cfg.nc_filename,
          nc_path: nc_path,
          rasters_dir: meta.rasters_dir,
          role: "nc_writer",
          shard_dir: shard_dir,
          title: `${id}: ${spec.title || ind_cfg.long_name} (10000 BC - 2026 AD)`,
          units: ind_cfg.units || "km2",
          var_name: ind_cfg.var_name || id,
          years: years,
        },
      });

      w.on("message", (arg0_msg) => {
        if (arg0_msg.type === "nc_done") {
          console.log(`[C2_cropland]   -> Wrote ${ind_cfg.nc_filename} (${(arg0_msg.bytes/1e6).toFixed(1)} MB) in ${arg0_msg.elapsed_s}s.`);
          arg0_resolve({ bytes: arg0_msg.bytes, id: id, nc_path: nc_path });
        } else if (arg0_msg.type === "error") {
          arg1_reject(new Error(arg0_msg.err));
        }
      });
      w.on("error", arg1_reject);
    })));

    this.cleanupShardDir(shard_dir);

    //Return statement
    return results;
  }

  /**
   * Loads shared static grids and lookup tables into SharedArrayBuffers for zero-copy worker access.
   *
   * @param {string} arg0_base_dir
   * @param {Object} arg1_cfg
   * @param {Object} arg2_mult_tables
   * @param {Object} arg3_sids_map
   *
   * @returns {Object}
   */
  static buildSharedStaticBuffers (arg0_base_dir, arg1_cfg, arg2_mult_tables, arg3_sids_map) {
    //Convert from parameters
    let base_dir = arg0_base_dir;
    let cfg = arg1_cfg;
    let mult_tables = arg2_mult_tables;
    let sids_map = arg3_sids_map;

    //Declare local instance variables
    let inter_dir = path.join(base_dir, "landuse", "2.intermediates");
    let toSab = (arg0_typed_arr) => {
      let arr = arg0_typed_arr;
      let sab = new SharedArrayBuffer(arr.byteLength);
      new Uint8Array(sab).set(new Uint8Array(arr.buffer, arr.byteOffset, arr.byteLength));
      return sab;
    };

    let core_dist = GeoGridUtils.readFloat32Bin(path.join(inter_dir, "core_dist_px.f32"));
    let core_nn = LanduseHarmoniser.readUint32Bin(path.join(inter_dir, "core_nn_idx.u32"));
    let elev = GeoGridUtils.readFloat32Bin(path.join(inter_dir, "elev_5m.f32"));
    let ext_iso = LanduseHarmoniser.readUint16Bin(path.join(inter_dir, "extended_iso.u16"));
    let ghsl25 = GeoGridUtils.readFloat32Bin(path.join(inter_dir, "ghsl_pop_2025.f32"));
    let ghsl75 = GeoGridUtils.readFloat32Bin(path.join(inter_dir, "ghsl_pop_1975.f32"));
    let hyde_maxln = GeoGridUtils.readFloat32Bin(path.join(inter_dir, "hyde_maxln.f32"));
    let la_2025 = GeoGridUtils.readFloat32Bin(path.join(inter_dir, "hollinger_land_2025.f32"));
    let slope = GeoGridUtils.readFloat32Bin(path.join(inter_dir, "slope_5m.f32"));

    //Return statement
    return {
      core_dist_sab: toSab(core_dist),
      core_nn_sab: toSab(core_nn),
      elev_sab: toSab(elev),
      ext_iso_sab: toSab(ext_iso),
      ghsl25_sab: toSab(ghsl25),
      ghsl75_sab: toSab(ghsl75),
      hyde_maxln_sab: toSab(hyde_maxln),
      la_2025_sab: toSab(la_2025),
      mult_crop_sab: toSab(mult_tables.mult_crop),
      mult_irri_sab: toSab(mult_tables.mult_irri),
      mult_rice_sab: toSab(mult_tables.mult_rice),
      pixel_sids_idx_sab: toSab(sids_map.pixel_sids_idx),
      slope_sab: toSab(slope),
    };
  }

  /**
   * Removes the temporary float32 shard directory if present.
   *
   * @param {string} arg0_shard_dir
   */
  static cleanupShardDir (arg0_shard_dir) {
    //Convert from parameters
    let shard_dir = arg0_shard_dir;

    //Guard clause
    if (!shard_dir || !fs.existsSync(shard_dir)) return;

    fs.rmSync(shard_dir, { force: true, recursive: true });
    console.log(`[C2_cropland] Cleaned up temporary shard directory: ${shard_dir}`);
  }

  /**
   * Resolves worker thread count clamped to [8, 12] from CLI args or CPU cores.
   *
   * @param {Array<string>} arg0_argv
   * @param {number} [arg1_explicit]
   *
   * @returns {number}
   */
  static computeWorkerCount (arg0_argv, arg1_explicit) {
    //Convert from parameters
    let argv = arg0_argv ? arg0_argv : [];
    let explicit = arg1_explicit;

    //Declare local instance variables
    let default_n = Math.min(16, Math.max(8, os.cpus().length - 2));
    let requested = (explicit !== undefined && Number.isFinite(Number(explicit))) ? Math.trunc(Number(explicit)) : default_n;

    for (let i = 0; i < argv.length; i++) {
      let m = String(argv[i]).match(/^--workers=(\d+)$/);
      if (m)
        requested = parseInt(m[1], 10);
    }

    //Return statement
    return Math.min(16, Math.max(8, requested));
  }

  /**
   * Executes the Pass-3 Cropland-family harmonisation pipeline or dry-run verification.
   *
   * @param {Object} [arg0_options]
   *  @param {boolean} [arg0_options.dry_run]
   *  @param {boolean} [arg0_options.force]
   *  @param {number} [arg0_options.workers]
   *
   * @returns {Promise<Object|null>}
   */
  static async run (arg0_options) {
    //Convert from parameters
    let options = arg0_options ? arg0_options : {};

    //Declare local instance variables
    let argv = process.argv.slice(2);
    let base_dir = path.resolve(__dirname, "..", "..");
    let cfg = GeoGridUtils.loadConfig("landuse_config.json5");
    let dry_run = Boolean(options.dry_run || argv.includes("--dry-run"));
    let force = Boolean(options.force || argv.includes("--force"));
    let t0 = Date.now();
    let worker_count = this.computeWorkerCount(argv, options.workers);

    let cell_area_by_row = GeoGridUtils.computeCellAreaByRow(cfg.grid);
    let coords = GeoGridUtils.getGridCoordinates(cfg.grid);
    let hyde_years = LanduseHarmoniser.getHyde35Years();
    let readiness = this.verifyInputReadiness(base_dir, cfg);
    let spec_bundle = C2_CroplandHelpers.loadCroplandSpecs(base_dir, cfg);
    let years = GeoGridUtils.getLanduseTimestepYears(cfg);
    let years_218 = years.slice(0, 218);

    if (readiness.missing_required.length > 0) {
      console.error("[C2_cropland] Missing required input files:");
      for (let i = 0; i < readiness.missing_required.length; i++)
        console.error(`  - ${readiness.missing_required[i]}`);
      return null;
    }

    let priors = LanduseHarmoniser.loadCountryPriors(base_dir);
    let mult_tables = C2_CroplandHelpers.buildCountryMultipliers2026(priors);
    let sids_map = LanduseHarmoniser.buildSidsPixelMap(cfg, cfg.grid.width, cfg.grid.height);
    let sids_series = C2_CroplandHelpers.buildSidsCroplandSeries(cfg, priors, years);

    let indicator_meta = {};
    for (let i = 0; i < spec_bundle.indicator_order.length; i++) {
      let id = spec_bundle.indicator_order[i];
      let ind_cfg = spec_bundle.cfg_by_id[id];
      let rasters_dir = path.join(base_dir, "landuse", "3.rasters", id);
      if (!dry_run && !fs.existsSync(rasters_dir))
        fs.mkdirSync(rasters_dir, { recursive: true });
      indicator_meta[id] = {
        geopng_prefix: ind_cfg.geopng_prefix,
        nc_filename: ind_cfg.nc_filename,
        rasters_dir: rasters_dir,
      };
    }

    if (dry_run) {
      let uopp_status = readiness.missing_uopp ? "PENDING (exports/uopp.nc not yet built)" : "READY";
      console.log("[C2_cropland] Dry-run readiness check complete:");
      console.log(`  - Indicators (8): ${spec_bundle.indicator_order.join(", ")}`);
      console.log(`  - Specs loaded: ${Object.keys(spec_bundle.specs_by_id).length}/8`);
      console.log(`  - Timesteps: ${years.length} (${years[0]}..${years[years.length - 1]})`);
      console.log(`  - SIDS dossier regions: ${sids_series.region_meta.length}`);
      console.log(`  - 2026 country multipliers mapped: ${mult_tables.mapped_countries}`);
      console.log(`  - Worker pool configured: ${worker_count} threads`);
      console.log(`  - Prerequisite exports/uopp.nc: ${uopp_status}`);
      console.log("  - Required Pass-1/Pass-2 spatial & statistical inputs: ALL PRESENT");

      //Return statement
      return {
        dry_run: true,
        indicators: spec_bundle.indicator_order,
        mapped_countries: mult_tables.mapped_countries,
        missing_uopp: readiness.missing_uopp,
        sids_regions: sids_series.region_meta.length,
        timesteps: years.length,
        worker_count: worker_count,
      };
    }

    if (readiness.missing_uopp) {
      console.error("[C2_cropland] Cannot execute Pass-3 Cropland transform: exports/uopp.nc is missing. Run C1_transform_uopp.js first.");
      return null;
    }

    let shard_dir = path.join(base_dir, "landuse", "2.intermediates", "_tmp_cropland_shards");
    if (fs.existsSync(shard_dir))
      fs.rmSync(shard_dir, { force: true, recursive: true });
    fs.mkdirSync(shard_dir, { recursive: true });

    console.log(`[C2_cropland] Starting Pass-3 Cropland suite (${years.length} timesteps, ${worker_count} workers, force=${force}) ...`);

    let shared_sabs = this.buildSharedStaticBuffers(base_dir, cfg, mult_tables, sids_map);
    let summaries = HollingerLanduseGPU.isAvailable()
      ? await this.runGpuAndIoPool({
        base_dir: base_dir, bce_weights: priors.bce_weights, cfg: cfg, force: force,
        hyde_years: hyde_years, indicator_meta: indicator_meta, mult_tables: mult_tables,
        shard_dir: shard_dir, shared_sabs: shared_sabs, sids_meta: sids_series.region_meta,
        sids_targets_by_idx: sids_series.targets_by_year_idx, years: years, years_218: years_218,
      })
      : await this.runWorkerPool({
        base_dir: base_dir, bce_weights: priors.bce_weights, cfg: cfg, force: force,
        hyde_years: hyde_years, indicator_meta: indicator_meta, shard_dir: shard_dir,
        shared_sabs: shared_sabs, sids_meta: sids_series.region_meta,
        sids_targets_by_idx: sids_series.targets_by_year_idx, worker_count: worker_count,
        years: years, years_218: years_218,
      });

    let netcdfs = await this.assembleNetcdfOutputs({
      base_dir: base_dir,
      cell_area_by_row: cell_area_by_row,
      cfg: cfg,
      cfg_by_id: spec_bundle.cfg_by_id,
      coords: coords,
      indicator_meta: indicator_meta,
      indicator_order: spec_bundle.indicator_order,
      shard_dir: shard_dir,
      specs_by_id: spec_bundle.specs_by_id,
      years: years,
    });

    let max_err = 0.0;
    for (let i = 0; i < summaries.length; i++) {
      if (summaries[i] && summaries[i].max_identity_err_km2 > max_err)
        max_err = summaries[i].max_identity_err_km2;
    }

    let elapsed_s = ((Date.now() - t0)/1000).toFixed(1);
    console.log(`[C2_cropland] Completed 8 indicators x ${years.length} GeoPNGs & 8 NetCDF-4 files in ${elapsed_s}s (max identity err=${max_err.toExponential(2)} km2).`);

    //Return statement
    return {
      elapsed_seconds: Number(elapsed_s),
      max_identity_err_km2: max_err,
      netcdfs: netcdfs,
      summaries: summaries,
    };
  }

  /**
   * Verifies presence of all Pass-1/Pass-2 prerequisites for the Cropland suite without throwing.
   *
   * @param {string} arg0_base_dir
   * @param {Object} arg1_cfg
   *
   * @returns {{ missing_required: Array<string>, missing_uopp: boolean, status_list: Array<Object> }}
   */
  static verifyInputReadiness (arg0_base_dir, arg1_cfg) {
    //Convert from parameters
    let base_dir = arg0_base_dir;
    let cfg = arg1_cfg;

    //Declare local instance variables
    let checks = [
      { key: "hyde_maxln", path: path.join(base_dir, "landuse", "2.intermediates", "hyde_maxln.f32"), req: true },
      { key: "core_dist_px", path: path.join(base_dir, "landuse", "2.intermediates", "core_dist_px.f32"), req: true },
      { key: "core_nn_idx", path: path.join(base_dir, "landuse", "2.intermediates", "core_nn_idx.u32"), req: true },
      { key: "elev_5m", path: path.join(base_dir, "landuse", "2.intermediates", "elev_5m.f32"), req: true },
      { key: "extended_iso", path: path.join(base_dir, "landuse", "2.intermediates", "extended_iso.u16"), req: true },
      { key: "hollinger_land_2025", path: path.join(base_dir, "landuse", "2.intermediates", "hollinger_land_2025.f32"), req: true },
      { key: "slope_5m", path: path.join(base_dir, "landuse", "2.intermediates", "slope_5m.f32"), req: true },
      { key: "faostat_wdi_growth_multipliers", path: path.join(base_dir, "landuse", "2.intermediates", "faostat_wdi_growth_multipliers.json"), req: true },
      { key: "faostat_wdi_country_panel", path: path.join(base_dir, "landuse", "1.raw_data", "faostat_wdi_country_panel.json"), req: true },
      { key: "subnational_irrigation_rice_sids", path: path.join(base_dir, "landuse", "1.raw_data", "subnational_irrigation_rice_sids.json"), req: true },
      { key: "archaeo_historical_priors", path: path.join(base_dir, "landuse", "1.raw_data", "archaeo_historical_priors.json"), req: true },
      { key: "landarea_nc", path: path.resolve(base_dir, cfg.sources.landarea_nc_rel), req: true },
      { key: "holdridge_nc", path: path.resolve(base_dir, cfg.sources.holdridge_nc_rel), req: true },
      { key: "koeppen_nc", path: path.resolve(base_dir, cfg.sources.koeppen_nc_rel), req: true },
      { key: "hyde_ir_rice", path: path.resolve(base_dir, cfg.sources.hyde35_dir_rel, "irrigated_rice.nc"), req: true },
      { key: "hyde_rf_rice", path: path.resolve(base_dir, cfg.sources.hyde35_dir_rel, "rainfed_rice.nc"), req: true },
      { key: "hyde_ir_norice", path: path.resolve(base_dir, cfg.sources.hyde35_dir_rel, "irrigated_not_rice.nc"), req: true },
      { key: "hyde_rf_norice", path: path.resolve(base_dir, cfg.sources.hyde35_dir_rel, "rainfed_not_rice.nc"), req: true },
      { key: "uopp_nc", path: path.join(base_dir, "exports", "uopp.nc"), req: false },
    ];
    let missing_required = [];
    let missing_uopp = false;
    let status_list = [];

    for (let i = 0; i < checks.length; i++) {
      let item = checks[i];
      let exists = fs.existsSync(item.path);
      status_list.push({ exists: exists, key: item.key, path: item.path });
      if (!exists) {
        if (item.key === "uopp_nc") missing_uopp = true;
        else if (item.req) missing_required.push(item.path);
      }
    }

    //Return statement
    return {
      missing_required: missing_required,
      missing_uopp: missing_uopp,
      status_list: status_list,
    };
  }

  /**
   * Executes single-context GPU compute on main thread chronologically (reusing NetCDF slice caches)
   * and streams 8 output slices per timestep to 12 parallel io_writer worker_threads (max 24 in-flight transfers).
   *
   * @param {Object} arg0_context
   *
   * @returns {Promise<Array<Object>>}
   */
  static async runGpuAndIoPool (arg0_context) {
    //Convert from parameters
    let ctx = arg0_context;

    //Declare local instance variables
    let base_dir = ctx.base_dir;
    let cfg = ctx.cfg;
    let height = cfg.grid.height;
    let hyde_base = path.resolve(base_dir, cfg.sources.hyde35_dir_rel);
    let io_workers = [];
    let max_in_flight = 24;
    let num_io = 12;
    let summaries = new Array(ctx.years.length);
    let t0 = Date.now();
    let total_px = cfg.grid.width*height;
    let width = cfg.grid.width;

    console.log(`[C2_cropland] GPU OpenCL backend ACTIVE (RTX 4080 SUPER) + ${num_io} parallel GeoPNG writer workers.`);

    let core_dist = new Float32Array(ctx.shared_sabs.core_dist_sab);
    let core_nn = new Uint32Array(ctx.shared_sabs.core_nn_sab);
    let ext_iso = new Uint16Array(ctx.shared_sabs.ext_iso_sab);
    let ghsl25 = new Float32Array(ctx.shared_sabs.ghsl25_sab);
    let ghsl75 = new Float32Array(ctx.shared_sabs.ghsl75_sab);
    let hyde_maxln = new Float32Array(ctx.shared_sabs.hyde_maxln_sab);
    let la_2025 = new Float32Array(ctx.shared_sabs.la_2025_sab);
    let pixel_sids_idx = new Int16Array(ctx.shared_sabs.pixel_sids_idx_sab);
    let slope = new Float32Array(ctx.shared_sabs.slope_sab);

    let sids_iso_num = Int32Array.from(ctx.sids_meta, (arg0_m) => arg0_m.iso_num);
    let sids_px = C2_CroplandHelpers.buildSidsPixelIndexList(pixel_sids_idx, ext_iso, ctx.sids_meta, la_2025, ghsl25);
    let sids_settle_yr = Int32Array.from(ctx.sids_meta, (arg0_m) => arg0_m.settlement_year);

    let lc_cache = new Map();
    let hyde_caches = { ir_norice: new Map(), ir_rice: new Map(), rf_norice: new Map(), rf_rice: new Map() };
    let nc_hlz = await NetCDF4Writer.openRead(path.resolve(base_dir, cfg.sources.holdridge_nc_rel));
    let nc_ir_norice = await NetCDF4Writer.openRead(path.join(hyde_base, "irrigated_not_rice.nc"));
    let nc_ir_rice = await NetCDF4Writer.openRead(path.join(hyde_base, "irrigated_rice.nc"));
    let nc_kg = await NetCDF4Writer.openRead(path.resolve(base_dir, cfg.sources.koeppen_nc_rel));
    let nc_la = await NetCDF4Writer.openRead(path.resolve(base_dir, cfg.sources.landarea_nc_rel));
    let nc_rf_norice = await NetCDF4Writer.openRead(path.join(hyde_base, "rainfed_not_rice.nc"));
    let nc_rf_rice = await NetCDF4Writer.openRead(path.join(hyde_base, "rainfed_rice.nc"));
    let nc_uopp = await NetCDF4Writer.openRead(path.join(base_dir, "exports", "uopp.nc"));

    let getCachedLc = (arg0_lc_idx) => {
      if (lc_cache.has(arg0_lc_idx)) return lc_cache.get(arg0_lc_idx);
      lc_cache.clear();
      let obj = {
        hlz: nc_hlz.getSlice("holdridge_lifezones", [[arg0_lc_idx, arg0_lc_idx + 1], [0, height], [0, width]]),
        kg: nc_kg.getSlice("koeppen_geiger", [[arg0_lc_idx, arg0_lc_idx + 1], [0, height], [0, width]]),
        raw_la: nc_la.getSlice("land_area", [[arg0_lc_idx, arg0_lc_idx + 1], [0, height], [0, width]]),
      };
      lc_cache.set(arg0_lc_idx, obj);
      return obj;
    };

    let getCachedHyde = (arg0_key, arg1_nc, arg2_var, arg3_entry, arg4_buf) => {
      let c_map = hyde_caches[arg0_key];
      let getRaw = (arg0_idx) => {
        if (c_map.has(arg0_idx)) return c_map.get(arg0_idx);
        let raw = arg1_nc.getSlice(arg2_var, [[arg0_idx, arg0_idx + 1], [0, height], [0, width]]);
        let clean = new Float32Array(total_px);
        for (let p = 0; p < total_px; p++) clean[p] = (Number.isFinite(raw[p]) && raw[p] > 0.0) ? raw[p] : 0.0;
        if (c_map.size >= 2) c_map.delete(c_map.keys().next().value);
        c_map.set(arg0_idx, clean);
        return clean;
      };
      let s0 = getRaw(arg3_entry.idx0);
      if (arg3_entry.idx0 === arg3_entry.idx1 || arg3_entry.weight <= 0.0) {
        arg4_buf.set(s0);
        return arg4_buf;
      }
      let s1 = getRaw(arg3_entry.idx1);
      let w1 = arg3_entry.weight;
      let w0 = 1.0 - w1;
      for (let p = 0; p < total_px; p++) arg4_buf[p] = w0*s0[p] + w1*s1[p];
      return arg4_buf;
    };

    let in_flight = 0;
    let io_err = null;
    let io_waiters = [];
    let next_io = 0;

    for (let w = 0; w < num_io; w++) {
      let worker = new Worker(__filename, {
        workerData: {
          force: ctx.force, height: height, indicator_meta: ctx.indicator_meta,
          role: "io_writer", shard_dir: ctx.shard_dir, width: width,
        },
      });
      worker.on("message", (arg0_msg) => {
        if (arg0_msg.type === "written") {
          in_flight--;
          if (io_waiters.length > 0) io_waiters.shift()();
        } else if (arg0_msg.type === "error") {
          io_err = new Error(arg0_msg.err);
          while (io_waiters.length > 0) io_waiters.shift()();
        }
      });
      worker.on("error", (arg0_err) => {
        io_err = arg0_err;
        while (io_waiters.length > 0) io_waiters.shift()();
      });
      io_workers.push(worker);
    }

    let waitSlot = () => new Promise((resolve, reject) => {
      if (io_err) { reject(io_err); return; }
      if (in_flight < max_in_flight) { resolve(); return; }
      io_waiters.push(() => io_err ? reject(io_err) : resolve());
    });

    let gpu_ctx = {
      core_dist: core_dist, core_nn: core_nn, ext_iso: ext_iso,
      ghsl_pop_1975: ghsl75, ghsl_pop_2025: ghsl25, height: height,
      hyde_ir_norice: new Float32Array(total_px), hyde_ir_rice: new Float32Array(total_px),
      hyde_maxln: hyde_maxln, hyde_rf_norice: new Float32Array(total_px),
      hyde_rf_rice: new Float32Array(total_px), la_2025: la_2025, la_clean: new Float32Array(total_px),
      mult_crop: ctx.mult_tables.mult_crop, mult_irri: ctx.mult_tables.mult_irri,
      mult_rice: ctx.mult_tables.mult_rice, out_cropland: new Float32Array(total_px),
      out_ir_norice: new Float32Array(total_px), out_ir_rice: new Float32Array(total_px),
      out_rf_norice: new Float32Array(total_px), out_rf_rice: new Float32Array(total_px),
      out_tot_irri: new Float32Array(total_px), out_tot_rainfed: new Float32Array(total_px),
      out_tot_rice: new Float32Array(total_px), pixel_sids_idx: pixel_sids_idx,
      sids_iso_num: sids_iso_num, sids_meta: ctx.sids_meta, sids_px: sids_px,
      sids_settle_yr: sids_settle_yr, slope: slope, width: width,
    };

    try {
      for (let t_idx = 0; t_idx < ctx.years.length; t_idx++) {
        let year = ctx.years[t_idx];
        let te = LanduseHarmoniser.buildHydeTimeMapEntry(year, ctx.hyde_years, ctx.bce_weights);
        let lc = getCachedLc(LanduseHarmoniser.getLandClimateIndex(year, ctx.years_218));
        gpu_ctx.hlz = lc.hlz;
        gpu_ctx.kg = lc.kg;
        gpu_ctx.raw_la = lc.raw_la;
        gpu_ctx.raw_uopp = nc_uopp.getSlice("uopp", [[t_idx, t_idx + 1], [0, height], [0, width]]);
        gpu_ctx.is_2026 = te.is_2026;
        gpu_ctx.sids_targets = ctx.sids_targets_by_idx[t_idx];
        gpu_ctx.year = year;

        getCachedHyde("ir_rice", nc_ir_rice, "irrigated_rice", te, gpu_ctx.hyde_ir_rice);
        getCachedHyde("rf_rice", nc_rf_rice, "rainfed_rice", te, gpu_ctx.hyde_rf_rice);
        getCachedHyde("ir_norice", nc_ir_norice, "irrigated_not_rice", te, gpu_ctx.hyde_ir_norice);
        getCachedHyde("rf_norice", nc_rf_norice, "rainfed_not_rice", te, gpu_ctx.hyde_rf_norice);

        let res = C2_CroplandHelpers.computeTimestepSliceGPU(gpu_ctx);
        if (!res) throw new Error(`GPU Cropland compute failed at year=${year}`);
        summaries[t_idx] = res.sums;

        let keys = Object.keys(res.arrays);
        for (let k = 0; k < keys.length; k++) {
          let id = keys[k];
          await waitSlot();
          let copy = new Float32Array(res.arrays[id]);
          in_flight++;
          let target_w = io_workers[next_io % num_io];
          next_io++;
          target_w.postMessage({ buf: copy.buffer, id: id, t_idx: t_idx, type: "write_slice", year: year }, [copy.buffer]);
        }

        if ((t_idx + 1) % 25 === 0 || t_idx === 0 || t_idx === ctx.years.length - 1) {
          let s = res.sums;
          console.log(`[C2_cropland]   [${t_idx + 1}/${ctx.years.length}] year=${s.year}: crop=${(s.cropland/1e6).toFixed(3)}M, irri=${(s.tot_irri/1e6).toFixed(3)}M, rice=${(s.tot_rice/1e6).toFixed(3)}M km2 (${((Date.now() - t0)/1000).toFixed(1)}s)`);
        }
      }

      while (in_flight > 0) {
        if (io_err) throw io_err;
        await new Promise((resolve) => { io_waiters.push(resolve); });
      }
    } finally {
      nc_hlz.close(); nc_ir_norice.close(); nc_ir_rice.close(); nc_kg.close();
      nc_la.close(); nc_rf_norice.close(); nc_rf_rice.close(); nc_uopp.close();
      await Promise.all(io_workers.map((arg0_w) => new Promise((resolve) => {
        arg0_w.once("exit", resolve);
        arg0_w.postMessage({ type: "stop" });
      })));
    }

    //Return statement
    return summaries;
  }

  /**
   * Dispatches all 219 timesteps across a pool of 8-12 worker_threads workers (CPU fallback).
   *
   * @param {Object} arg0_context
   *
   * @returns {Promise<Array<Object>>}
   */
  static runWorkerPool (arg0_context) {
    //Convert from parameters
    let ctx = arg0_context;

    //Declare local instance variables
    let completed = 0;
    let next_idx = 0;
    let sids_targets_serialised = ctx.sids_targets_by_idx.map((arg0_arr) => Array.from(arg0_arr));
    let summaries = new Array(ctx.years.length);
    let t0 = Date.now();
    let total_tasks = ctx.years.length;
    let worker_count = Math.min(ctx.worker_count, total_tasks);

    //Return statement
    return new Promise((arg0_resolve, arg1_reject) => {
      let failed = false;
      let workers = [];

      let dispatchNext = (arg0_worker) => {
        if (failed) return;
        if (next_idx < total_tasks) {
          let t_idx = next_idx++;
          arg0_worker.postMessage({
            sids_targets: sids_targets_serialised[t_idx],
            t_idx: t_idx,
            type: "task",
            year: ctx.years[t_idx],
          });
        } else {
          arg0_worker.postMessage({ type: "stop" });
        }
      };

      for (let w = 0; w < worker_count; w++) {
        let worker = new Worker(__filename, {
          workerData: {
            base_dir: ctx.base_dir,
            bce_weights: ctx.bce_weights,
            force: ctx.force,
            height: ctx.cfg.grid.height,
            hyde_rel: ctx.cfg.sources.hyde35_dir_rel,
            hyde_years: ctx.hyde_years,
            indicator_meta: ctx.indicator_meta,
            nc_hlz_rel: ctx.cfg.sources.holdridge_nc_rel,
            nc_kg_rel: ctx.cfg.sources.koeppen_nc_rel,
            nc_la_rel: ctx.cfg.sources.landarea_nc_rel,
            shard_dir: ctx.shard_dir,
            shared_sabs: ctx.shared_sabs,
            sids_meta: ctx.sids_meta,
            width: ctx.cfg.grid.width,
            years_218: ctx.years_218,
          },
        });

        worker.on("message", (arg0_msg) => {
          let msg = arg0_msg;
          if (msg.type === "done") {
            summaries[msg.t_idx] = msg.summary;
            completed++;

            if (completed % 20 === 0 || completed === 1 || completed === total_tasks) {
              let s = msg.summary;
              let elapsed = ((Date.now() - t0)/1000).toFixed(1);
              console.log(
                `[C2_cropland]   [${completed}/${total_tasks}] year=${s.year}: crop=${(s.cropland/1e6).toFixed(3)}M, irri=${(s.tot_irri/1e6).toFixed(3)}M, rice=${(s.tot_rice/1e6).toFixed(3)}M km2 (${elapsed}s)`
              );
            }

            if (completed === total_tasks) {
              dispatchNext(worker);
              arg0_resolve(summaries);
            } else {
              dispatchNext(worker);
            }
          } else if (msg.type === "error") {
            failed = true;
            console.error(`[C2_cropland] Worker error on t_idx=${msg.t_idx}: ${msg.err}`);
            for (let k = 0; k < workers.length; k++)
              workers[k].terminate();
            arg1_reject(new Error(msg.err));
          }
        });

        worker.on("error", (arg0_err) => {
          if (failed) return;
          failed = true;
          console.error("[C2_cropland] Worker crashed:", arg0_err);
          for (let k = 0; k < workers.length; k++)
            workers[k].terminate();
          arg1_reject(arg0_err);
        });

        workers.push(worker);
        dispatchNext(worker);
      }
    });
  }

  /**
   * Worker-thread entrypoint: opens NetCDF-4 handles once, reuses typed pixel buffers,
   * and executes C2_CroplandHelpers.processTimestepSlice for assigned timesteps.
   */
  static async workerMain () {
    //Declare local instance variables
    let d = workerData;
    if (d.role === "io_writer") {
      parentPort.on("message", async (arg0_msg) => {
        if (arg0_msg.type === "stop") { process.exit(0); return; }
        if (arg0_msg.type === "write_slice") {
          try {
            let arr = new Float32Array(arg0_msg.buf);
            await C2_CroplandHelpers.writeIndicatorSliceOutput(
              arg0_msg.id, d.indicator_meta[arg0_msg.id], arg0_msg.year, arg0_msg.t_idx,
              arr, d.shard_dir, d.force, d.width, d.height
            );
            parentPort.postMessage({ t_idx: arg0_msg.t_idx, type: "written" });
          } catch (err) {
            parentPort.postMessage({ err: err.stack || err.message, type: "error" });
          }
        }
      });
      return;
    }

    if (d.role === "nc_writer") {
      let t0 = Date.now();
      await NetCDF4Writer.writeIndicatorNetCDF4(
        d.nc_path,
        {
          cell_area_km2: d.cell_area_by_row, chunk_shape: d.chunk_shape,
          compression_level: d.compression_level, lat: d.lat, lon: d.lon,
          long_name: d.long_name, title: d.title, units: d.units,
          var_name: d.var_name, years: d.years,
        },
        async (arg0_year, arg1_t_idx) => {
          let shard_path = path.join(d.shard_dir, d.id, `t_${arg1_t_idx}.f32`);
          if (fs.existsSync(shard_path)) return GeoGridUtils.readFloat32Bin(shard_path);
          return GeoGridUtils.decodeFloat32GeoPNG(path.join(d.rasters_dir, `${d.geopng_prefix}${GeoGridUtils.formatHydeYear(arg0_year)}.png`)).data;
        }
      );
      let ind_shard_dir = path.join(d.shard_dir, d.id);
      if (fs.existsSync(ind_shard_dir)) fs.rmSync(ind_shard_dir, { force: true, recursive: true });
      parentPort.postMessage({ bytes: fs.statSync(d.nc_path).size, elapsed_s: ((Date.now() - t0)/1000).toFixed(1), type: "nc_done" });
      return;
    }

    let hyde_base = path.resolve(d.base_dir, d.hyde_rel);
    let total_px = d.width*d.height;

    let buf_ir_norice = new Float32Array(total_px);
    let buf_ir_rice = new Float32Array(total_px);
    let buf_rf_norice = new Float32Array(total_px);
    let buf_rf_rice = new Float32Array(total_px);
    let buf_scratch = new Float32Array(total_px);

    let core_dist = new Float32Array(d.shared_sabs.core_dist_sab);
    let core_nn = new Uint32Array(d.shared_sabs.core_nn_sab);
    let elev = new Float32Array(d.shared_sabs.elev_sab);
    let ext_iso = new Uint16Array(d.shared_sabs.ext_iso_sab);
    let ghsl25 = new Float32Array(d.shared_sabs.ghsl25_sab);
    let ghsl75 = new Float32Array(d.shared_sabs.ghsl75_sab);
    let hyde_maxln = new Float32Array(d.shared_sabs.hyde_maxln_sab);
    let la_2025 = new Float32Array(d.shared_sabs.la_2025_sab);
    let mult_crop = new Float32Array(d.shared_sabs.mult_crop_sab);
    let mult_irri = new Float32Array(d.shared_sabs.mult_irri_sab);
    let mult_rice = new Float32Array(d.shared_sabs.mult_rice_sab);
    let pixel_sids_idx = new Int16Array(d.shared_sabs.pixel_sids_idx_sab);
    let sids_px = C2_CroplandHelpers.buildSidsPixelIndexList(pixel_sids_idx, ext_iso, d.sids_meta, la_2025, ghsl25);
    let slope = new Float32Array(d.shared_sabs.slope_sab);

    let nc_hlz = await NetCDF4Writer.openRead(path.resolve(d.base_dir, d.nc_hlz_rel));
    let nc_ir_norice = await NetCDF4Writer.openRead(path.join(hyde_base, "irrigated_not_rice.nc"));
    let nc_ir_rice = await NetCDF4Writer.openRead(path.join(hyde_base, "irrigated_rice.nc"));
    let nc_kg = await NetCDF4Writer.openRead(path.resolve(d.base_dir, d.nc_kg_rel));
    let nc_landarea = await NetCDF4Writer.openRead(path.resolve(d.base_dir, d.nc_la_rel));
    let nc_rf_norice = await NetCDF4Writer.openRead(path.join(hyde_base, "rainfed_not_rice.nc"));
    let nc_rf_rice = await NetCDF4Writer.openRead(path.join(hyde_base, "rainfed_rice.nc"));
    let nc_uopp = await NetCDF4Writer.openRead(path.join(d.base_dir, "exports", "uopp.nc"));

    parentPort.on("message", async (arg0_msg) => {
      let msg = arg0_msg;
      if (msg.type === "stop") {
        nc_hlz.close();
        nc_ir_norice.close();
        nc_ir_rice.close();
        nc_kg.close();
        nc_landarea.close();
        nc_rf_norice.close();
        nc_rf_rice.close();
        nc_uopp.close();
        process.exit(0);
      } else if (msg.type === "task") {
        try {
          let summary = await C2_CroplandHelpers.processTimestepSlice({
            bce_weights: d.bce_weights, buf_ir_norice: buf_ir_norice, buf_ir_rice: buf_ir_rice,
            buf_rf_norice: buf_rf_norice, buf_rf_rice: buf_rf_rice, buf_scratch: buf_scratch,
            core_dist: core_dist, core_nn: core_nn, elev: elev, ext_iso: ext_iso, force: d.force,
            ghsl_pop_1975: ghsl75, ghsl_pop_2025: ghsl25, height: d.height, hyde_maxln: hyde_maxln,
            hyde_years: d.hyde_years, indicator_meta: d.indicator_meta, la_2025: la_2025,
            mult_crop: mult_crop, mult_irri: mult_irri, mult_rice: mult_rice, nc_hlz: nc_hlz,
            nc_ir_norice: nc_ir_norice, nc_ir_rice: nc_ir_rice, nc_kg: nc_kg, nc_landarea: nc_landarea,
            nc_rf_norice: nc_rf_norice, nc_rf_rice: nc_rf_rice, nc_uopp: nc_uopp,
            pixel_sids_idx: pixel_sids_idx, shard_dir: d.shard_dir, sids_meta: d.sids_meta,
            sids_px: sids_px, sids_targets: msg.sids_targets, slope: slope, t_idx: msg.t_idx,
            width: d.width, year: msg.year, years_218: d.years_218,
          });
          parentPort.postMessage({ summary: summary, t_idx: msg.t_idx, type: "done" });
        } catch (err) {
          parentPort.postMessage({ err: err.stack || err.message, t_idx: msg.t_idx, type: "error" });
        }
      }
    });
  }
}

if (!isMainThread) {
  C2_TransformCroplandSuite.workerMain().catch((arg0_err) => {
    console.error("[C2_cropland] Worker init error:", arg0_err);
    process.exit(1);
  });
} else if (require.main === module) {
  C2_TransformCroplandSuite.run().then((arg0_res) => {
    if (!arg0_res) process.exit(1);
  }).catch((arg0_err) => {
    console.error("[C2_cropland] Fatal error:", arg0_err);
    process.exit(1);
  });
}

module.exports = C2_TransformCroplandSuite;
