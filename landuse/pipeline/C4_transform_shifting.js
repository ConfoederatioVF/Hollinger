"use strict";

let fs = require("node:fs");
let os = require("node:os");
let path = require("node:path");
let { Worker, isMainThread, parentPort, workerData } = require("node:worker_threads");

let GeoGridUtils = require("../../core/GeoGridUtils");
let HollingerLanduseGPU = require("../../core/HollingerLanduseGPU");
let LanduseHarmoniser = require("../../core/LanduseHarmoniser");
let NetCDF4Writer = require("../../core/NetCDF4Writer");
let ShiftingDownscaler = require("./ShiftingDownscaler");

let GRID_H = 2160;
let GRID_W = 4320;
let BLOCK_PX = 12;
let BLOCK_W = 360;
let TOTAL_BLOCKS = 64800;
let TOTAL_PX = 9331200;

/**
 * Pass-3 Harmonisation & Transformation Pipeline (Step C4) for shifting cultivation (`shifting`).
 * Coordinates 8-12 worker_threads with SharedArrayBuffer priors and slice slots to downscale
 * HYDE 3.3 1-degree shifting cultivation across all 219 timesteps (-10000..2026) into
 * 219 float32 GeoPNGs and CF-1.8 compressed exports/shifting.nc.
 */
class C4_TransformShifting {
  /**
   * Executes one full timestep inside a worker thread: computes W_shift, 1-degree Tobler smoothing,
   * 5-arcminute intensity feathering + IPF capping, SIDS reconstruction, paleo-shelf decay,
   * and writes GeoPNG + temporary .f32 shard.
   *
   * @param {Object} arg0_task
   * @param {Object} arg1_ctx
   *
   * @returns {Promise<Object>}
   */
  static async processTimestepTask (arg0_task, arg1_ctx) {
    //Convert from parameters
    let task = arg0_task;
    let ctx = arg1_ctx;

    //Declare local instance variables
    let avail = ctx.avail;
    let b_avail = ctx.b_avail;
    let b_out = ctx.b_out;
    let b_w = ctx.b_w;
    let hlz_fallback = ctx.hlz_info.fallback;
    let hlz_lut = ctx.hlz_info.lut;
    let out_grid = ctx.out_grid;
    let slot = ctx.slots[task.slot_idx];
    let stat = ctx.stat;
    let t_idx = task.t_idx;
    let w_shift = ctx.w_shift;
    let year = task.year;

    let cropland = slot.cropland;
    let grazing = slot.grazing;
    let hlz = slot.hlz;
    let kg = slot.kg;
    let la = slot.la;
    let uopp = slot.uopp;
    let w_topo = stat.w_topo_static;

    b_avail.fill(0.0);
    b_w.fill(0.0);
    out_grid.fill(0.0);

    for (let y = 0; y < GRID_H; y++) {
      let lat = 90.0 - (y + 0.5)*(180.0/GRID_H);
      let by = (y/BLOCK_PX) | 0;
      let b_row = by*BLOCK_W;
      let row_off = y*GRID_W;

      for (let x = 0; x < GRID_W; x++) {
        let i = row_off + x;
        let la_v = la[i];

        if (la_v <= 0.0 || lat <= -60.0) {
          avail[i] = 0.0;
          w_shift[i] = 0.0;
          continue;
        }

        let av = Math.max(0.0, la_v - uopp[i] - cropland[i] - grazing[i]);
        avail[i] = av;
        if (av <= 0.0) {
          w_shift[i] = 0.0;
          continue;
        }

        let b_idx = b_row + ((x/BLOCK_PX) | 0);
        b_avail[b_idx] += av;

        if (stat.hyde_maxln[i] <= 0.0 && stat.core_dist_px[i] > 3.0) {
          if (year < 1900 && lat >= 70.0) { w_shift[i] = 0.0; continue; }
          if (stat.la2025 && stat.la2025[i] > 0.0 && stat.ghsl_pop_2025 && stat.ghsl_pop_2025[i] < 1.0) {
            let sid = stat.pixel_sids_idx[i];
            let sids_regs = ctx.sids_meta;
            let is_fb = (sid >= 0 && stat.ext_iso && stat.ext_iso[i] === sids_regs[sid].iso_num && stat.sids_has_inhabited && stat.sids_has_inhabited[sid] === 0);
            if (!is_fb) { w_shift[i] = 0.0; continue; }
          }
        }

        let hlz_c = hlz[i];
        let kg_c = kg[i];
        if (hlz_c === 0 || hlz_c === 1 || kg_c === 29 || kg_c === 30) {
          w_shift[i] = 0.0;
          continue;
        }

        let w_hlz = (hlz_c < 64) ? hlz_lut[hlz_c] : hlz_fallback;
        let wt = w_topo[i];
        if (w_hlz <= 0.0 || wt <= 0.0) {
          w_shift[i] = 0.0;
          continue;
        }

        let w_crop_avoid = Math.max(0.05, Math.min(1.0, 1.0 - (uopp[i] + cropland[i])/Math.max(1e-3, la_v)));
        let w = av*w_hlz*wt*w_crop_avoid;
        w_shift[i] = w;
        b_w[b_idx] += w;
      }
    }

    let entry = ShiftingDownscaler.buildShiftingTimeEntry(year, ctx.hyde33_years, ctx.pop_map);
    let blk = ShiftingDownscaler.computeBlockTargetAndRedistribute(
      ctx.hyde_blocks_flat,
      entry,
      ctx.region_map,
      ctx.region_rates_pct,
      b_avail,
      b_w
    );
    stat.year = year;
    ShiftingDownscaler.downscalePycnophylactic5m(blk.b_target, b_w, avail, w_shift, out_grid, 8);
    ShiftingDownscaler.applySidsSwiddenReconstruction(
      out_grid, avail, w_shift, stat.pixel_sids_idx, ctx.sids_meta, year,
      { ext_iso: stat.ext_iso, ghsl_pop_2025: stat.ghsl_pop_2025 }
    );
    ShiftingDownscaler.applyPaleoShelfDecay(out_grid, avail, w_shift, blk.b_target, b_avail, stat);
    ShiftingDownscaler.capMarginalCoastDensity(out_grid, la, stat);

    let global_km2 = 0.0;
    let hyde_km2 = 0.0;
    let max_budget_excess = 0.0;
    let overlap_max = 0.0;
    let overlap_min = 0.0;
    let water_glacier_nonzero = 0;

    b_out.fill(0.0);

    for (let y = 0; y < GRID_H; y++) {
      let by = (y/BLOCK_PX) | 0;
      let b_row = by*BLOCK_W;
      let row_off = y*GRID_W;

      for (let x = 0; x < GRID_W; x++) {
        let i = row_off + x;
        if (la[i] <= 0.0) {
          if (out_grid[i] > 0.0) water_glacier_nonzero++;
          out_grid[i] = 0.0;
          continue;
        }

        let v = Math.min(avail[i], Math.max(0.0, out_grid[i]));
        let excess = v - avail[i];
        if (excess > max_budget_excess) max_budget_excess = excess;
        out_grid[i] = v;
        global_km2 += v;
        b_out[b_row + ((x/BLOCK_PX) | 0)] += v;
      }
    }

    for (let b = 0; b < TOTAL_BLOCKS; b++) {
      let h = blk.b_hyde[b];
      let o = b_out[b];
      hyde_km2 += h;
      overlap_min += Math.min(h, o);
      overlap_max += Math.max(h, o);
    }

    let overlap_pct = (overlap_max > 0.0) ? (100.0*overlap_min/overlap_max) : 100.0;
    let png_name = `${ctx.geopng_prefix}${GeoGridUtils.formatHydeYear(year)}.png`;
    let png_path = path.join(ctx.rasters_dir, png_name);
    let shard_path = path.join(ctx.tmp_dir, `shifting_${String(t_idx).padStart(3, "0")}.f32`);

    await GeoGridUtils.encodeFloat32GeoPNG(png_path, out_grid, { compression_level: 1, height: GRID_H, width: GRID_W });
    GeoGridUtils.writeFloat32Bin(shard_path, out_grid);

    //Return statement
    return {
      global_mha: global_km2/10000.0,
      hyde_mha: hyde_km2/10000.0,
      max_budget_excess: max_budget_excess,
      overlap_pct: overlap_pct,
      slot_idx: task.slot_idx,
      t_idx: t_idx,
      water_glacier_nonzero: water_glacier_nonzero,
      year: year,
    };
  }

  /**
   * Executes the full C4 shifting cultivation harmonisation & downscaling pipeline.
   *
   * @param {Object} [arg0_options]
   *  @param {number} [arg0_options.workers]
   *
   * @returns {Promise<Object>}
   */
  static async run (arg0_options) {
    //Convert from parameters
    let options = arg0_options ? arg0_options : {};

    //Declare local instance variables
    let lcfg = GeoGridUtils.loadConfig("landuse_config.json5");
    let paths = GeoGridUtils.resolveLandusePaths("shifting");
    let archaeo = JSON.parse(fs.readFileSync(path.join(paths.raw_dir, "archaeo_historical_priors.json"), "utf8"));
    let sids_dossier = JSON.parse(fs.readFileSync(path.join(paths.raw_dir, "subnational_irrigation_rice_sids.json"), "utf8"));
    let spec = JSON.parse(fs.readFileSync(path.join(paths.steering_dir, "spec.json"), "utf8"));
    let t0 = Date.now();
    let tmp_dir = path.join(paths.intermediate_dir, "_tmp_shifting");
    let years = GeoGridUtils.getLanduseTimestepYears(lcfg);

    if (!fs.existsSync(paths.rasters_dir))
      fs.mkdirSync(paths.rasters_dir, { recursive: true });
    if (!fs.existsSync(tmp_dir))
      fs.mkdirSync(tmp_dir, { recursive: true });

    console.log(`[C4_shifting] Starting Pass-3 shifting cultivation downscaling (${years.length} timesteps) ...`);

    let core_dist_px = GeoGridUtils.readFloat32Bin(path.join(paths.intermediate_dir, "core_dist_px.f32"));
    let core_nn_idx = LanduseHarmoniser.readUint32Bin(path.join(paths.intermediate_dir, "core_nn_idx.u32"));
    let elev_5m = GeoGridUtils.readFloat32Bin(path.join(paths.intermediate_dir, "elev_5m.f32"));
    let ext_iso = LanduseHarmoniser.readUint16Bin(path.join(paths.intermediate_dir, "extended_iso.u16"));
    let ghsl25 = GeoGridUtils.readFloat32Bin(path.join(paths.intermediate_dir, "ghsl_pop_2025.f32"));
    let ghsl75 = GeoGridUtils.readFloat32Bin(path.join(paths.intermediate_dir, "ghsl_pop_1975.f32"));
    let hyde_maxln = GeoGridUtils.readFloat32Bin(path.join(paths.intermediate_dir, "hyde_maxln.f32"));
    let la2025 = GeoGridUtils.readFloat32Bin(path.join(paths.intermediate_dir, "hollinger_land_2025.f32"));
    let sids_map = LanduseHarmoniser.buildSidsPixelMap(lcfg, GRID_W, GRID_H);
    let slope_5m = GeoGridUtils.readFloat32Bin(path.join(paths.intermediate_dir, "slope_5m.f32"));
    let w_topo_static = ShiftingDownscaler.buildStaticTopoWeights(elev_5m, slope_5m);
    let b_maxln = new Float32Array(TOTAL_BLOCKS);
    for (let y = 0; y < GRID_H; y++) {
      let b_row = ((y/BLOCK_PX) | 0)*BLOCK_W;
      let row_off = y*GRID_W;
      for (let x = 0; x < GRID_W; x++) {
        if (hyde_maxln[row_off + x] > 0.0) b_maxln[b_row + ((x/BLOCK_PX) | 0)] += hyde_maxln[row_off + x];
      }
    }
    let sids_has_inhabited = new Uint8Array(sids_map.regions.length);
    for (let i = 0; i < TOTAL_PX; i++) {
      let sid = sids_map.pixel_sids_idx[i];
      if (sid >= 0 && ext_iso[i] === sids_map.regions[sid].iso_num && la2025[i] > 0.0 && ghsl25[i] >= 1.0)
        sids_has_inhabited[sid] = 1;
    }

    let use_gpu = HollingerLanduseGPU.isAvailable();
    let core_dist_sab = use_gpu ? null : new SharedArrayBuffer(TOTAL_PX*4);
    let core_nn_sab = use_gpu ? null : new SharedArrayBuffer(TOTAL_PX*4);
    let ext_iso_sab = use_gpu ? null : new SharedArrayBuffer(TOTAL_PX*2);
    let ghsl25_sab = use_gpu ? null : new SharedArrayBuffer(TOTAL_PX*4);
    let ghsl75_sab = use_gpu ? null : new SharedArrayBuffer(TOTAL_PX*4);
    let hyde_maxln_sab = new SharedArrayBuffer(TOTAL_PX*4);
    let la2025_sab = use_gpu ? null : new SharedArrayBuffer(TOTAL_PX*4);
    let sids_sab = use_gpu ? null : new SharedArrayBuffer(TOTAL_PX*2);
    let w_topo_sab = use_gpu ? null : new SharedArrayBuffer(TOTAL_PX*4);

    new Float32Array(hyde_maxln_sab).set(hyde_maxln);
    if (!use_gpu) {
      new Float32Array(core_dist_sab).set(core_dist_px);
      new Uint32Array(core_nn_sab).set(core_nn_idx);
      new Uint16Array(ext_iso_sab).set(ext_iso);
      new Float32Array(ghsl25_sab).set(ghsl25);
      new Float32Array(ghsl75_sab).set(ghsl75);
      new Float32Array(la2025_sab).set(la2025);
      new Int16Array(sids_sab).set(sids_map.pixel_sids_idx);
      new Float32Array(w_topo_sab).set(w_topo_static);
    }

    let hyde33_files = this.scanHyde33Files(paths, lcfg);
    let hyde33_years = hyde33_files.map((arg0_f) => arg0_f.year);
    let hyde_blocks_sab = new SharedArrayBuffer(hyde33_files.length*TOTAL_BLOCKS*4);

    let num_workers = Math.min(12, Math.max(8, Math.floor(os.cpus().length*0.5)));
    if (options.workers)
      num_workers = Math.min(12, Math.max(1, Number(options.workers)));

    let num_slots = num_workers + 2;
    let slot_bytes = TOTAL_PX*4*4 + TOTAL_PX*2;
    let slots_meta = [];
    let slots_sab = use_gpu ? null : new SharedArrayBuffer(num_slots*slot_bytes);

    if (!use_gpu) {
      for (let s = 0; s < num_slots; s++) {
        let base_off = s*slot_bytes;
        slots_meta.push({
          cropland_off: base_off + TOTAL_PX*4*2,
          grazing_off: base_off + TOTAL_PX*4*3,
          hlz_off: base_off + TOTAL_PX*4*4,
          kg_off: base_off + TOTAL_PX*4*4 + TOTAL_PX,
          la_off: base_off,
          uopp_off: base_off + TOTAL_PX*4,
        });
      }
    }

    let slot_views = slots_sab ? slots_meta.map((arg0_m) => ({
      cropland: new Float32Array(slots_sab, arg0_m.cropland_off, TOTAL_PX),
      grazing: new Float32Array(slots_sab, arg0_m.grazing_off, TOTAL_PX),
      hlz: new Uint8Array(slots_sab, arg0_m.hlz_off, TOTAL_PX),
      kg: new Uint8Array(slots_sab, arg0_m.kg_off, TOTAL_PX),
      la: new Float32Array(slots_sab, arg0_m.la_off, TOTAL_PX),
      uopp: new Float32Array(slots_sab, arg0_m.uopp_off, TOTAL_PX),
    })) : [];

    let decay_rates = (archaeo.shifting_cultivation_priors && archaeo.shifting_cultivation_priors.post_2023_annual_decay_rates_pct)
      ? archaeo.shifting_cultivation_priors.post_2023_annual_decay_rates_pct : {};
    let hlz_weights = (archaeo.shifting_cultivation_priors && archaeo.shifting_cultivation_priors.holdridge_lifezone_weights)
      ? archaeo.shifting_cultivation_priors.holdridge_lifezone_weights : spec.empirical_parameters.holdridge_lifezone_weights;
    let region_rates_pct = [
      (decay_rates.rest && decay_rates.rest.steering_projection_pct_yr !== undefined) ? decay_rates.rest.steering_projection_pct_yr : -1.0,
      (decay_rates.americas && decay_rates.americas.steering_projection_pct_yr !== undefined) ? decay_rates.americas.steering_projection_pct_yr : -1.5,
      (decay_rates.africa && decay_rates.africa.steering_projection_pct_yr !== undefined) ? decay_rates.africa.steering_projection_pct_yr : 0.66,
      (decay_rates.asia_pacific && decay_rates.asia_pacific.steering_projection_pct_yr !== undefined) ? decay_rates.asia_pacific.steering_projection_pct_yr : -3.0,
    ];

    let worker_payload = {
      base_dir: paths.base_dir,
      core_dist_sab: core_dist_sab,
      core_nn_sab: core_nn_sab,
      ext_iso_sab: ext_iso_sab,
      geopng_prefix: spec.geopng_prefix || "shifting",
      ghsl25_sab: ghsl25_sab,
      ghsl75_sab: ghsl75_sab,
      hlz_weights: hlz_weights,
      hyde33_years: hyde33_years,
      hyde_blocks_sab: hyde_blocks_sab,
      hyde_maxln_sab: hyde_maxln_sab,
      la2025_sab: la2025_sab,
      pop_map: ShiftingDownscaler.buildPopInterpMap(archaeo),
      rasters_dir: paths.rasters_dir,
      region_rates_pct: region_rates_pct,
      sids_meta: ShiftingDownscaler.buildSidsSwiddenMeta(lcfg, sids_dossier),
      sids_sab: sids_sab,
      slots_meta: slots_meta,
      slots_sab: slots_sab,
      tmp_dir: tmp_dir,
      w_topo_sab: w_topo_sab,
    };

    console.log(`[C4_shifting] Spawning ${num_workers} worker threads ...`);
    let workers = [];
    for (let w = 0; w < num_workers; w++)
      workers.push(new Worker(__filename, { workerData: worker_payload }));

    let summary_rows = [];

    try {
      console.log(`[C4_shifting] Stage 1: Parsing ${hyde33_files.length} HYDE 3.3 shifting<yr>.asc grids ...`);
      await this.runStageOneHydeParse(workers, hyde33_files, paths.base_dir);
      console.log(`[C4_shifting] Stage 1 complete (${((Date.now() - t0)/1000).toFixed(1)}s).`);

      console.log("[C4_shifting] Stage 2: Streaming dependency NetCDFs and downscaling 219 timesteps ...");
      let nc_la = await NetCDF4Writer.openRead(path.resolve(paths.base_dir, lcfg.sources.landarea_nc_rel));
      let nc_hlz = await NetCDF4Writer.openRead(path.resolve(paths.base_dir, lcfg.sources.holdridge_nc_rel));
      let nc_kg = await NetCDF4Writer.openRead(path.resolve(paths.base_dir, lcfg.sources.koeppen_nc_rel));
      let nc_uopp = await NetCDF4Writer.openRead(path.join(paths.exports_dir, "uopp.nc"));
      let nc_crop = await NetCDF4Writer.openRead(path.join(paths.exports_dir, "cropland.nc"));
      let nc_graz = await NetCDF4Writer.openRead(path.join(paths.exports_dir, "grazing.nc"));
      let years_218 = Array.from(nc_la.getValue("time"));

      try {
        let ncs_obj = { nc_crop: nc_crop, nc_graz: nc_graz, nc_hlz: nc_hlz, nc_kg: nc_kg, nc_la: nc_la, nc_uopp: nc_uopp };
        if (HollingerLanduseGPU.isAvailable()) {
          summary_rows = await this.runStageTwoGpuAndIo(workers, years, years_218, ncs_obj, {
            b_maxln: b_maxln, core_dist_px: core_dist_px, core_nn_idx: core_nn_idx, ext_iso: ext_iso,
            geopng_prefix: worker_payload.geopng_prefix, ghsl25: ghsl25, ghsl75: ghsl75,
            hlz_weights: hlz_weights, hyde33_years: hyde33_years,
            hyde_blocks_flat: new Float32Array(hyde_blocks_sab), hyde_maxln: hyde_maxln,
            la2025: la2025, pixel_sids_idx: sids_map.pixel_sids_idx, pop_map: worker_payload.pop_map,
            rasters_dir: paths.rasters_dir, region_rates_pct: new Float32Array(region_rates_pct),
            sids_has_inhabited: sids_has_inhabited, sids_meta: worker_payload.sids_meta,
            tmp_dir: tmp_dir, w_topo_static: w_topo_static,
          });
        } else {
          summary_rows = await this.runStageTwoTimesteps(workers, years, years_218, slot_views, ncs_obj);
        }
      } finally {
        nc_la.close();
        nc_hlz.close();
        nc_kg.close();
        nc_uopp.close();
        nc_crop.close();
        nc_graz.close();
      }
    } finally {
      await Promise.all(workers.map((arg0_w) => new Promise((resolve) => {
        arg0_w.once("exit", resolve);
        arg0_w.postMessage({ type: "shutdown" });
      })));
    }

    console.log(`[C4_shifting] Stage 3: Writing CF-1.8 NetCDF-4 -> ${paths.nc_path} ...`);
    let cell_area = GeoGridUtils.computeCellAreaByRow(lcfg.grid);
    let coords = GeoGridUtils.getGridCoordinates(lcfg.grid);

    await NetCDF4Writer.writeIndicatorNetCDF4(
      paths.nc_path,
      {
        cell_area_km2: cell_area,
        chunk_shape: lcfg.encoding.netcdf_chunk_shape,
        comment: "Float32 km2 per 5-arcminute WGS84 gridcell. Sea/water/glaciated = 0.0. Strictly bounded by avail = max(0, la - uopp - cropland - grazing). Year 0 = 1 AD matching HYDE.",
        compression_level: lcfg.encoding.netcdf_compression_level,
        institution: "Project 1509 - SVEA / landuse_Hollinger",
        lat: coords.lat,
        lon: coords.lon,
        long_name: spec.long_name,
        source: "HYDE 3.3 shifting<yr>.asc + Hollinger landarea.nc, uopp.nc, cropland.nc, grazing.nc, holdridge_lifezones.nc, koeppen_geiger.nc + ETOPO slope/elevation + archaeo_historical_priors.json + subnational_irrigation_rice_sids.json",
        title: "shifting: Hollinger Downscaled Shifting Cultivation Landscape Area (10000 BC - 2026 AD)",
        units: spec.units || "km2",
        var_name: "shifting",
        years: years,
      },
      (arg0_year, arg1_t_idx) => GeoGridUtils.readFloat32Bin(path.join(tmp_dir, `shifting_${String(arg1_t_idx).padStart(3, "0")}.f32`))
    );

    fs.rmSync(tmp_dir, { force: true, recursive: true });

    let max_excess = 0.0;
    let max_mass_err_pct = 0.0;
    let max_water_err = 0;
    let min_overlap = 100.0;

    for (let i = 0; i < summary_rows.length; i++) {
      let row = summary_rows[i];
      if (row.overlap_pct < min_overlap) min_overlap = row.overlap_pct;
      if (row.max_budget_excess > max_excess) max_excess = row.max_budget_excess;
      if (row.water_glacier_nonzero > max_water_err) max_water_err = row.water_glacier_nonzero;
      if (row.hyde_mha > 0.01) {
        let err_pct = 100.0*Math.abs(row.global_mha - row.hyde_mha)/row.hyde_mha;
        if (err_pct > max_mass_err_pct) max_mass_err_pct = err_pct;
      }
    }

    console.log(`[C4_shifting] Completed ${years.length} GeoPNGs + ${paths.nc_path} in ${((Date.now() - t0)/1000).toFixed(1)}s.`);
    console.log(`[C4_shifting] Diagnostics -> min 1-deg overlap: ${min_overlap.toFixed(2)}% | max global mass drift: ${max_mass_err_pct.toFixed(3)}% | max budget excess: ${max_excess.toFixed(6)} km2 | water/glacier leaks: ${max_water_err}`);

    //Return statement
    return {
      max_budget_excess_km2: max_excess,
      max_mass_error_pct: max_mass_err_pct,
      min_overlap_pct: min_overlap,
      nc_path: paths.nc_path,
      timesteps: years.length,
      water_glacier_nonzero: max_water_err,
    };
  }

  /**
   * Dispatches all 125 HYDE 3.3 ASCII parsing jobs across the persistent worker pool.
   *
   * @param {Array<Worker>} arg0_workers
   * @param {Array<Object>} arg1_hyde33_files
   * @param {string} arg2_base_dir
   *
   * @returns {Promise<void>}
   */
  static runStageOneHydeParse (arg0_workers, arg1_hyde33_files, arg2_base_dir) {
    //Convert from parameters
    let workers = arg0_workers;
    let hyde33_files = arg1_hyde33_files;
    let base_dir = arg2_base_dir;

    //Return statement
    return new Promise((resolve, reject) => {
      let completed = 0;
      let failed = false;
      let next_idx = 0;
      let total = hyde33_files.length;

      let dispatchNext = (arg0_w) => {
        if (failed || next_idx >= total) return;
        let idx = next_idx++;
        arg0_w.postMessage({
          asc_path: path.resolve(base_dir, hyde33_files[idx].rel_path),
          hyde_idx: idx,
          type: "parse_hyde",
        });
      };

      for (let i = 0; i < workers.length; i++) {
        let w = workers[i];
        w.on("message", (arg0_msg) => {
          if (failed) return;
          if (arg0_msg.type === "error") {
            failed = true;
            reject(new Error(arg0_msg.error));
            return;
          }
          if (arg0_msg.type !== "done_hyde") return;
          completed++;
          if (completed === total) {
            for (let k = 0; k < workers.length; k++)
              workers[k].removeAllListeners("message");
            resolve();
          } else {
            dispatchNext(w);
          }
        });
        w.once("error", (arg0_err) => {
          if (!failed) {
            failed = true;
            reject(arg0_err);
          }
        });
        dispatchNext(w);
      }
    });
  }

  /**
   * Stage 2 GPU path: computes W_shift + Tobler 5-arcminute pycnophylactic solver on RTX 4080 SUPER,
   * applies habitation-gated SIDS/paleo/coast rules, and streams GeoPNG/shard writes to io_workers.
   *
   * @param {Array<Worker>} arg0_workers
   * @param {Array<number>} arg1_years
   * @param {Array<number>} arg2_years_218
   * @param {Object} arg3_ncs
   * @param {Object} arg4_ctx
   *
   * @returns {Promise<Array<Object>>}
   */
  static async runStageTwoGpuAndIo (arg0_workers, arg1_years, arg2_years_218, arg3_ncs, arg4_ctx) {
    //Convert from parameters
    let workers = arg0_workers;
    let years = arg1_years;
    let years_218 = arg2_years_218;
    let ncs = arg3_ncs;
    let c = arg4_ctx;

    //Declare local instance variables
    let avail = new Float32Array(TOTAL_PX);
    let b_avail = new Float32Array(TOTAL_BLOCKS);
    let b_out = new Float32Array(TOTAL_BLOCKS);
    let b_w = new Float32Array(TOTAL_BLOCKS);
    let hlz_info = ShiftingDownscaler.buildHoldridgeWeightLut(c.hlz_weights);
    let in_flight = 0;
    let io_err = null;
    let io_waiters = [];
    let lc_cache = new Map();
    let max_in_flight = 24;
    let next_w = 0;
    let out_grid = new Float32Array(TOTAL_PX);
    let region_map = ShiftingDownscaler.buildBlockRegionMap();
    let results = new Array(years.length);
    let stat = {
      b_maxln: c.b_maxln, core_dist_px: c.core_dist_px, core_nn_idx: c.core_nn_idx, ext_iso: c.ext_iso,
      ghsl_pop_1975: c.ghsl75, ghsl_pop_2025: c.ghsl25, hyde_maxln: c.hyde_maxln,
      la2025: c.la2025, pixel_sids_idx: c.pixel_sids_idx, sids_has_inhabited: c.sids_has_inhabited,
      w_topo_static: c.w_topo_static, year: 0,
    };
    let w_shift = new Float32Array(TOTAL_PX);

    console.log(`[C4_shifting] GPU OpenCL backend ACTIVE (RTX 4080 SUPER) + ${workers.length} GeoPNG writer workers.`);

    for (let i = 0; i < workers.length; i++) {
      let w = workers[i];
      w.on("message", (arg0_msg) => {
        if (arg0_msg.type === "done_write") {
          in_flight--;
          if (io_waiters.length > 0) io_waiters.shift()();
        } else if (arg0_msg.type === "error") {
          io_err = new Error(arg0_msg.error);
          while (io_waiters.length > 0) io_waiters.shift()();
        }
      });
      w.once("error", (arg0_err) => {
        io_err = arg0_err;
        while (io_waiters.length > 0) io_waiters.shift()();
      });
    }

    let getCachedLc = (arg0_lc_idx) => {
      if (lc_cache.has(arg0_lc_idx)) return lc_cache.get(arg0_lc_idx);
      lc_cache.clear();
      let obj = {
        hlz: ncs.nc_hlz.getSlice("holdridge_lifezones", [[arg0_lc_idx, arg0_lc_idx + 1], [0, GRID_H], [0, GRID_W]]),
        kg: ncs.nc_kg.getSlice("koeppen_geiger", [[arg0_lc_idx, arg0_lc_idx + 1], [0, GRID_H], [0, GRID_W]]),
        la: ncs.nc_la.getSlice("land_area", [[arg0_lc_idx, arg0_lc_idx + 1], [0, GRID_H], [0, GRID_W]]),
      };
      lc_cache.set(arg0_lc_idx, obj);
      return obj;
    };

    let waitSlot = () => new Promise((resolve, reject) => {
      if (io_err) { reject(io_err); return; }
      if (in_flight < max_in_flight) { resolve(); return; }
      io_waiters.push(() => io_err ? reject(io_err) : resolve());
    });

    try {
      for (let t_idx = 0; t_idx < years.length; t_idx++) {
        let year = years[t_idx];
        let lc = getCachedLc(LanduseHarmoniser.getLandClimateIndex(year, years_218));
        let cropland = ncs.nc_crop.getSlice("cropland", [[t_idx, t_idx + 1], [0, GRID_H], [0, GRID_W]]);
        let grazing = ncs.nc_graz.getSlice("grazing", [[t_idx, t_idx + 1], [0, GRID_H], [0, GRID_W]]);
        let hlz = lc.hlz;
        let kg = lc.kg;
        let la = lc.la;
        let uopp = ncs.nc_uopp.getSlice("uopp", [[t_idx, t_idx + 1], [0, GRID_H], [0, GRID_W]]);

        b_avail.fill(0.0); b_w.fill(0.0); out_grid.fill(0.0);
        for (let y = 0; y < GRID_H; y++) {
          let lat = 90.0 - (y + 0.5)*(180.0/GRID_H);
          let b_row = ((y/BLOCK_PX) | 0)*BLOCK_W;
          let row_off = y*GRID_W;
          for (let x = 0; x < GRID_W; x++) {
            let i = row_off + x;
            let la_v = la[i];
            if (la_v <= 0.0 || lat <= -60.0) { avail[i] = 0.0; w_shift[i] = 0.0; continue; }
            let av = Math.max(0.0, la_v - uopp[i] - cropland[i] - grazing[i]);
            avail[i] = av;
            if (av <= 0.0) { w_shift[i] = 0.0; continue; }
            let b_idx = b_row + ((x/BLOCK_PX) | 0);
            b_avail[b_idx] += av;
            if (c.hyde_maxln[i] <= 0.0 && c.core_dist_px[i] > 3.0) {
              if (year < 1900 && lat >= 70.0) { w_shift[i] = 0.0; continue; }
              if (c.la2025[i] > 0.0 && c.ghsl25[i] < 1.0) {
                let sid = c.pixel_sids_idx[i];
                let is_fb = (sid >= 0 && c.ext_iso[i] === c.sids_meta[sid].iso_num && c.sids_has_inhabited[sid] === 0);
                if (!is_fb) { w_shift[i] = 0.0; continue; }
              }
            }
            let hlz_c = hlz[i];
            let kg_c = kg[i];
            if (hlz_c === 0 || hlz_c === 1 || kg_c === 29 || kg_c === 30) { w_shift[i] = 0.0; continue; }
            let w_hlz = (hlz_c < 64) ? hlz_info.lut[hlz_c] : hlz_info.fallback;
            let wt = c.w_topo_static[i];
            if (w_hlz <= 0.0 || wt <= 0.0) { w_shift[i] = 0.0; continue; }
            let w_crop_avoid = Math.max(0.05, Math.min(1.0, 1.0 - (uopp[i] + cropland[i])/Math.max(1e-3, la_v)));
            let w = av*w_hlz*wt*w_crop_avoid;
            w_shift[i] = w;
            b_w[b_idx] += w;
          }
        }

        let entry = ShiftingDownscaler.buildShiftingTimeEntry(year, c.hyde33_years, c.pop_map);
        let blk = ShiftingDownscaler.computeBlockTargetAndRedistribute(
          c.hyde_blocks_flat, entry, region_map, c.region_rates_pct, b_avail, b_w
        );
        stat.year = year;

        if (!HollingerLanduseGPU.runShiftingPycnophylactic5m(blk.b_target, b_w, avail, w_shift, out_grid, 8))
          ShiftingDownscaler.downscalePycnophylactic5m(blk.b_target, b_w, avail, w_shift, out_grid, 8);

        ShiftingDownscaler.applySidsSwiddenReconstruction(
          out_grid, avail, w_shift, c.pixel_sids_idx, c.sids_meta, year,
          { ext_iso: c.ext_iso, ghsl_pop_2025: c.ghsl25 }
        );
        ShiftingDownscaler.applyPaleoShelfDecay(out_grid, avail, w_shift, blk.b_target, b_avail, stat);
        ShiftingDownscaler.capMarginalCoastDensity(out_grid, la, stat);

        let global_km2 = 0.0, hyde_km2 = 0.0, max_budget_excess = 0.0;
        let overlap_max = 0.0, overlap_min = 0.0, water_glacier_nonzero = 0;
        b_out.fill(0.0);

        for (let y = 0; y < GRID_H; y++) {
          let b_row = ((y/BLOCK_PX) | 0)*BLOCK_W;
          let row_off = y*GRID_W;
          for (let x = 0; x < GRID_W; x++) {
            let i = row_off + x;
            if (la[i] <= 0.0) { if (out_grid[i] > 0.0) water_glacier_nonzero++; out_grid[i] = 0.0; continue; }
            let v = Math.min(avail[i], Math.max(0.0, out_grid[i]));
            if (v - avail[i] > max_budget_excess) max_budget_excess = v - avail[i];
            out_grid[i] = v;
            global_km2 += v;
            b_out[b_row + ((x/BLOCK_PX) | 0)] += v;
          }
        }
        for (let b = 0; b < TOTAL_BLOCKS; b++) {
          hyde_km2 += blk.b_hyde[b];
          overlap_min += Math.min(blk.b_hyde[b], b_out[b]);
          overlap_max += Math.max(blk.b_hyde[b], b_out[b]);
        }
        let res = {
          global_mha: global_km2/10000.0, hyde_mha: hyde_km2/10000.0,
          max_budget_excess: max_budget_excess,
          overlap_pct: (overlap_max > 0.0) ? (100.0*overlap_min/overlap_max) : 100.0,
          slot_idx: 0, t_idx: t_idx, water_glacier_nonzero: water_glacier_nonzero, year: year,
        };
        results[t_idx] = res;

        await waitSlot();
        let copy = new Float32Array(out_grid);
        in_flight++;
        let tw = workers[next_w % workers.length];
        next_w++;
        tw.postMessage({ buf: copy.buffer, t_idx: t_idx, type: "write_slice", year: year }, [copy.buffer]);

        if ((t_idx + 1) % 25 === 0 || t_idx === years.length - 1)
          console.log(`[C4_shifting] Processed ${t_idx + 1}/${years.length} timesteps (latest: ${year}, ${res.global_mha.toFixed(2)} Mha, overlap ${res.overlap_pct.toFixed(1)}%)`);
      }

      while (in_flight > 0) {
        if (io_err) throw io_err;
        await new Promise((resolve) => { io_waiters.push(resolve); });
      }
    } finally {
      for (let k = 0; k < workers.length; k++) workers[k].removeAllListeners("message");
    }

    //Return statement
    return results;
  }

  /**
   * Streams NetCDF-4 slices into free SharedArrayBuffer slots on the main thread (CPU fallback)
   * and dispatches all 219 timesteps across the worker pool.
   *
   * @param {Array<Worker>} arg0_workers
   * @param {Array<number>} arg1_years
   * @param {Array<number>} arg2_years_218
   * @param {Array<Object>} arg3_slot_views
   * @param {Object} arg4_ncs
   *
   * @returns {Promise<Array<Object>>}
   */
  static runStageTwoTimesteps (arg0_workers, arg1_years, arg2_years_218, arg3_slot_views, arg4_ncs) {
    //Convert from parameters
    let workers = arg0_workers;
    let years = arg1_years;
    let years_218 = arg2_years_218;
    let slot_views = arg3_slot_views;
    let ncs = arg4_ncs;

    //Return statement
    return new Promise((resolve, reject) => {
      let completed = 0;
      let failed = false;
      let free_slots = slot_views.map((arg0_v, arg1_idx) => arg1_idx);
      let next_t = 0;
      let results = new Array(years.length);
      let total = years.length;

      let feedSlotAndDispatch = (arg0_w) => {
        if (failed || next_t >= total || free_slots.length === 0) return;
        let t_idx = next_t++;
        let year = years[t_idx];
        let slot_idx = free_slots.pop();
        let sv = slot_views[slot_idx];
        let lc_idx = LanduseHarmoniser.getLandClimateIndex(year, years_218);

        sv.la.set(ncs.nc_la.getSlice("land_area", [[lc_idx, lc_idx + 1], [0, GRID_H], [0, GRID_W]]));
        sv.hlz.set(ncs.nc_hlz.getSlice("holdridge_lifezones", [[lc_idx, lc_idx + 1], [0, GRID_H], [0, GRID_W]]));
        sv.kg.set(ncs.nc_kg.getSlice("koeppen_geiger", [[lc_idx, lc_idx + 1], [0, GRID_H], [0, GRID_W]]));
        sv.uopp.set(ncs.nc_uopp.getSlice("uopp", [[t_idx, t_idx + 1], [0, GRID_H], [0, GRID_W]]));
        sv.cropland.set(ncs.nc_crop.getSlice("cropland", [[t_idx, t_idx + 1], [0, GRID_H], [0, GRID_W]]));
        sv.grazing.set(ncs.nc_graz.getSlice("grazing", [[t_idx, t_idx + 1], [0, GRID_H], [0, GRID_W]]));

        arg0_w.postMessage({
          slot_idx: slot_idx,
          t_idx: t_idx,
          type: "process_timestep",
          year: year,
        });
      };

      for (let i = 0; i < workers.length; i++) {
        let w = workers[i];
        w.on("message", (arg0_msg) => {
          if (failed) return;
          if (arg0_msg.type === "error") {
            failed = true;
            reject(new Error(arg0_msg.error));
            return;
          }
          if (arg0_msg.type !== "done_timestep") return;

          free_slots.push(arg0_msg.slot_idx);
          results[arg0_msg.t_idx] = arg0_msg.result;
          completed++;

          if (completed % 25 === 0 || completed === total)
            console.log(`[C4_shifting] Processed ${completed}/${total} timesteps (latest: ${arg0_msg.result.year}, ${arg0_msg.result.global_mha.toFixed(2)} Mha, overlap ${arg0_msg.result.overlap_pct.toFixed(1)}%)`);

          if (completed === total) {
            for (let k = 0; k < workers.length; k++)
              workers[k].removeAllListeners("message");
            resolve(results);
          } else {
            feedSlotAndDispatch(w);
          }
        });

        feedSlotAndDispatch(w);
      }
    });
  }

  /**
   * Worker thread entry point: attaches shared buffers, allocates per-worker scratch arrays,
   * and executes Stage 1 HYDE ASCII parsing and Stage 2 timestep downscaling tasks.
   *
   * @param {Object} arg0_worker_data
   */
  static runWorker (arg0_worker_data) {
    //Convert from parameters
    let wd = arg0_worker_data;

    //Declare local instance variables
    let slots = wd.slots_sab ? wd.slots_meta.map((arg0_m) => ({
      cropland: new Float32Array(wd.slots_sab, arg0_m.cropland_off, TOTAL_PX),
      grazing: new Float32Array(wd.slots_sab, arg0_m.grazing_off, TOTAL_PX),
      hlz: new Uint8Array(wd.slots_sab, arg0_m.hlz_off, TOTAL_PX),
      kg: new Uint8Array(wd.slots_sab, arg0_m.kg_off, TOTAL_PX),
      la: new Float32Array(wd.slots_sab, arg0_m.la_off, TOTAL_PX),
      uopp: new Float32Array(wd.slots_sab, arg0_m.uopp_off, TOTAL_PX),
    })) : [];
    let stat = {
      core_dist_px: wd.core_dist_sab ? new Float32Array(wd.core_dist_sab) : null,
      core_nn_idx: wd.core_nn_sab ? new Uint32Array(wd.core_nn_sab) : null,
      ext_iso: wd.ext_iso_sab ? new Uint16Array(wd.ext_iso_sab) : null,
      ghsl_pop_1975: wd.ghsl75_sab ? new Float32Array(wd.ghsl75_sab) : null,
      ghsl_pop_2025: wd.ghsl25_sab ? new Float32Array(wd.ghsl25_sab) : null,
      hyde_maxln: new Float32Array(wd.hyde_maxln_sab),
      la2025: wd.la2025_sab ? new Float32Array(wd.la2025_sab) : null,
      pixel_sids_idx: wd.sids_sab ? new Int16Array(wd.sids_sab) : null,
      w_topo_static: wd.w_topo_sab ? new Float32Array(wd.w_topo_sab) : null,
      year: 0,
    };
    let ctx = {
      avail: wd.slots_sab ? new Float32Array(TOTAL_PX) : null,
      b_avail: wd.slots_sab ? new Float32Array(TOTAL_BLOCKS) : null,
      b_out: wd.slots_sab ? new Float32Array(TOTAL_BLOCKS) : null,
      b_w: wd.slots_sab ? new Float32Array(TOTAL_BLOCKS) : null,
      geopng_prefix: wd.geopng_prefix,
      hlz_info: wd.slots_sab ? ShiftingDownscaler.buildHoldridgeWeightLut(wd.hlz_weights) : null,
      hyde33_years: wd.hyde33_years,
      hyde_blocks_flat: new Float32Array(wd.hyde_blocks_sab),
      out_grid: wd.slots_sab ? new Float32Array(TOTAL_PX) : null,
      pop_map: wd.pop_map,
      rasters_dir: wd.rasters_dir,
      region_map: wd.slots_sab ? ShiftingDownscaler.buildBlockRegionMap() : null,
      region_rates_pct: new Float32Array(wd.region_rates_pct),
      scratch: wd.slots_sab ? new Float32Array(TOTAL_PX) : null,
      sids_meta: wd.sids_meta,
      slots: slots,
      stat: stat,
      tmp_dir: wd.tmp_dir,
      w_shift: wd.slots_sab ? new Float32Array(TOTAL_PX) : null,
    };

    parentPort.on("message", async (arg0_msg) => {
      try {
        if (arg0_msg.type === "shutdown") {
          process.exit(0);
          return;
        }

        if (arg0_msg.type === "parse_hyde") {
          let raw = GeoGridUtils.readEsriAsciiFloat32(arg0_msg.asc_path);
          let b_off = arg0_msg.hyde_idx*TOTAL_BLOCKS;
          let hyde_maxln = stat.hyde_maxln;
          let hyde_flat = ctx.hyde_blocks_flat;

          for (let b = 0; b < TOTAL_BLOCKS; b++)
            hyde_flat[b_off + b] = 0.0;

          for (let y = 0; y < GRID_H; y++) {
            let by = (y/BLOCK_PX) | 0;
            let b_row = b_off + by*BLOCK_W;
            let row_off = y*GRID_W;

            for (let x = 0; x < GRID_W; x++) {
              let idx = row_off + x;
              if (hyde_maxln[idx] > 0.0) {
                let v = raw[idx];
                if (v > 0.0)
                  hyde_flat[b_row + ((x/BLOCK_PX) | 0)] += v;
              }
            }
          }

          parentPort.postMessage({ hyde_idx: arg0_msg.hyde_idx, type: "done_hyde" });
          return;
        }

        if (arg0_msg.type === "process_timestep") {
          let res = await this.processTimestepTask(arg0_msg, ctx);
          parentPort.postMessage({
            result: res,
            slot_idx: res.slot_idx,
            t_idx: res.t_idx,
            type: "done_timestep",
          });
        }

        if (arg0_msg.type === "write_slice") {
          let arr = new Float32Array(arg0_msg.buf);
          let png_name = `${ctx.geopng_prefix}${GeoGridUtils.formatHydeYear(arg0_msg.year)}.png`;
          let png_path = path.join(ctx.rasters_dir, png_name);
          let shard_path = path.join(ctx.tmp_dir, `shifting_${String(arg0_msg.t_idx).padStart(3, "0")}.f32`);
          await GeoGridUtils.encodeFloat32GeoPNG(png_path, arr, { compression_level: 1, height: GRID_H, width: GRID_W });
          GeoGridUtils.writeFloat32Bin(shard_path, arr);
          parentPort.postMessage({ t_idx: arg0_msg.t_idx, type: "done_write" });
        }
      } catch (err) {
        parentPort.postMessage({
          error: (err && err.stack) ? err.stack : String(err),
          type: "error",
        });
      }
    });
  }

  /**
   * Loads the sorted list of 125 HYDE 3.3 shifting<yr>.asc files from manifest or filesystem scan.
   *
   * @param {Object} arg0_paths
   * @param {Object} arg1_lcfg
   *
   * @returns {Array<{ rel_path: string, token: string, year: number }>}
   */
  static scanHyde33Files (arg0_paths, arg1_lcfg) {
    //Convert from parameters
    let paths = arg0_paths;
    let lcfg = arg1_lcfg;

    //Declare local instance variables
    let spatial_manifest_path = path.join(paths.raw_dir, "_manifest_part_spatial.json");

    if (fs.existsSync(spatial_manifest_path)) {
      let sm = JSON.parse(fs.readFileSync(spatial_manifest_path, "utf8"));
      if (sm.hyde33_shifting && Array.isArray(sm.hyde33_shifting.files) && sm.hyde33_shifting.files.length > 0) {
        //Return statement
        return sm.hyde33_shifting.files;
      }
    }

    let entries = fs.readdirSync(path.resolve(paths.base_dir, lcfg.sources.hyde33_dir_rel), { withFileTypes: true });
    let files = [];
    let hyde_dir = path.resolve(paths.base_dir, lcfg.sources.hyde33_dir_rel);

    for (let i = 0; i < entries.length; i++) {
      let entry = entries[i];
      if (!entry.isDirectory() || !entry.name.endsWith("_lu")) continue;
      let token = entry.name.slice(0, -3);
      let m = token.match(/^(\d+)(BC|AD)$/i);
      if (!m) continue;
      let yr = parseInt(m[1], 10);
      if (m[2].toUpperCase() === "BC") yr = -yr;
      let full = path.join(hyde_dir, entry.name, `shifting${token}.asc`);
      if (fs.existsSync(full))
        files.push({ rel_path: path.relative(paths.base_dir, full), token: token, year: yr });
    }

    files.sort((arg0_a, arg1_b) => arg0_a.year - arg1_b.year);

    //Return statement
    return files;
  }
}

if (!isMainThread) {
  C4_TransformShifting.runWorker(workerData);
} else if (require.main === module) {
  C4_TransformShifting.run().catch((arg0_err) => {
    console.error("[C4_shifting] Fatal error:", arg0_err);
    process.exit(1);
  });
}

module.exports = C4_TransformShifting;
