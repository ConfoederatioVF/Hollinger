"use strict";

let fs = require("node:fs");
let os = require("node:os");
let path = require("node:path");
let { Worker, isMainThread, parentPort, workerData } = require("node:worker_threads");

let C3_GrazingHelpers = require("./C3_grazing_helpers");
let GeoGridUtils = require("../../core/GeoGridUtils");
let HollingerLanduseGPU = require("../../core/HollingerLanduseGPU");
let LanduseHarmoniser = require("../../core/LanduseHarmoniser");
let NetCDF4Writer = require("../../core/NetCDF4Writer");

/**
 * Pass-3 Step C3: Harmonises and transforms the 4 Grazing-family indicators
 * (pasture, rangeland, conv_rangeland, grazing) simultaneously across all
 * 219 timesteps (-10000..2026) using worker_threads, dynamic landarea.nc
 * budgets, 5x5 local coastline continuity, dynamic Holdridge/Koppen climate
 * suitability and potential forest partitioning, paleo-shelf decay, and
 * settlement-gated SIDS reconstructions.
 */
class C3_TransformGrazingSuite {
  /**
   * Assembles all 4 CF-1.8 compressed NetCDF-4 files in exports/ in parallel (4 worker threads)
   * from temporary .f32 shards.
   *
   * @param {Object} arg0_cfg
   * @param {Object} arg1_specs
   * @param {Array<number>} arg2_years
   * @param {Object} arg3_paths
   * @param {string} arg4_shard_dir
   *
   * @returns {Promise<void>}
   */
  static async assembleNetCDF4Outputs (arg0_cfg, arg1_specs, arg2_years, arg3_paths, arg4_shard_dir) {
    //Convert from parameters
    let cfg = arg0_cfg;
    let specs = arg1_specs;
    let years = arg2_years;
    let paths = arg3_paths;
    let shard_dir = arg4_shard_dir;

    //Declare local instance variables
    let cell_area_km2 = GeoGridUtils.computeCellAreaByRow(cfg.grid);
    let coords = GeoGridUtils.getGridCoordinates(cfg.grid);
    let grazing_ids = ["pasture", "rangeland", "conv_rangeland", "grazing"];
    let indicator_map = {};

    for (let i = 0; i < cfg.indicators.length; i++)
      indicator_map[cfg.indicators[i].id] = cfg.indicators[i];

    console.log(`[C3_grazing] Assembling all 4 CF-1.8 NetCDF-4 files in parallel ...`);
    await Promise.all(grazing_ids.map((arg0_id) => new Promise((resolve, reject) => {
      let id = arg0_id;
      let ind_cfg = indicator_map[id];
      let out_nc_path = path.join(paths.exports_dir, ind_cfg.nc_filename);
      let st_spec = specs[id] || {};
      let w = new Worker(__filename, {
        workerData: {
          cell_area_km2: cell_area_km2,
          chunk_shape: cfg.encoding.netcdf_chunk_shape,
          compression_level: cfg.encoding.netcdf_compression_level,
          id: id,
          lat: coords.lat,
          lon: coords.lon,
          long_name: st_spec.long_name || ind_cfg.long_name,
          nc_filename: ind_cfg.nc_filename,
          out_nc_path: out_nc_path,
          role: "nc_writer",
          shard_dir: shard_dir,
          title: `${ind_cfg.var_name}: Hollinger Global Grazing Land Reconstruction (10000 BC - 2026 AD)`,
          units: ind_cfg.units || cfg.encoding.units,
          var_name: ind_cfg.var_name,
          years: years,
        },
      });
      w.on("message", (arg0_msg) => {
        if (arg0_msg.type === "nc_done") {
          console.log(`[C3_grazing] Completed ${ind_cfg.nc_filename} in ${arg0_msg.elapsed_s}s`);
          resolve();
        } else if (arg0_msg.type === "error") {
          reject(new Error(arg0_msg.err));
        }
      });
      w.on("error", reject);
    })));
  }

  /**
   * Executes fast ~3,000-pixel SIDS gap-fill & totals accumulation after GPU Pass 1A/1B.
   *
   * @param {Object} arg0_ctx
   * @param {number} arg1_year
   * @param {number} arg2_t_idx
   *
   * @returns {Object}
   */
  static computeSidsGpuPostPass (arg0_ctx, arg1_year, arg2_t_idx) {
    //Convert from parameters
    let ctx = arg0_ctx;
    let year = arg1_year;
    let t_idx = arg2_t_idx;

    //Declare local instance variables
    let all_px = ctx.sids_px.all_pixels;
    let core_dist = ctx.core_dist_px;
    let core_nn = ctx.core_nn_idx;
    let crop_slice = ctx.crop_slice;
    let ghsl25 = ctx.ghsl_pop_2025;
    let has_inhab = ctx.sids_px.has_inhabited;
    let hlz_slice = ctx.hlz_slice;
    let hyde_maxln = ctx.hyde_maxln;
    let kg_slice = ctx.kg_slice;
    let la_clean = ctx.la_clean;
    let n_pixels = ctx.n_pixels;
    let out_conv = ctx.out_conv;
    let out_graz = ctx.out_graz;
    let out_past = ctx.out_past;
    let out_range = ctx.out_range;
    let reg_idx = ctx.sids_px.region_indices;
    let sids_meta = ctx.sids_meta;
    let uopp_slice = ctx.uopp_slice;

    for (let k = 0; k < all_px.length; k++) {
      let i = all_px[k];
      if (hyde_maxln[i] > 0.0) continue;
      let sid = reg_idx[k];
      let sm = sids_meta[sid];
      let la = la_clean[i];
      if (la <= 0.0 || year < sm.settlement_year) continue;
      if (has_inhab[sid] === 1 && ghsl25 && ghsl25[i] < 1.0) continue;

      let u = (Number.isFinite(uopp_slice[i]) && uopp_slice[i] > 0.0) ? uopp_slice[i] : 0.0;
      let c = (Number.isFinite(crop_slice[i]) && crop_slice[i] > 0.0) ? crop_slice[i] : 0.0;
      let avail_graz = Math.max(0.0, la - u - c);
      if (avail_graz <= 0.0 || sm.noncore_target_2025 <= 0.0 || sm.denom_2025 <= 0.0) continue;

      let t_scale = sm.scales[t_idx];
      if (t_scale <= 0.0) continue;

      let suit = LanduseHarmoniser.computeClimateSuitability(Math.trunc(hlz_slice[i]), Math.trunc(kg_slice[i]), "grazing");
      let p_weight = sm.use_suit_weight ? (la*suit) : la;
      let g_tot = sm.noncore_target_2025*t_scale*(p_weight/sm.denom_2025);
      let past = g_tot*sm.pasture_frac;
      let range = Math.max(0.0, g_tot - past);

      if (core_dist[i] > 0.0 && core_dist[i] <= 3.0) {
        let nn = core_nn[i];
        let la_nn = la_clean[nn];
        if (la_nn > 0.0) {
          let p_cap = Math.max(0.18, Math.min(0.85, 3.5*(out_past[nn]/la_nn)))*la;
          let r_cap = Math.max(0.18, Math.min(0.85, 3.5*(out_range[nn]/la_nn)))*la;
          let g_cap = Math.max(0.18, Math.min(0.85, 3.5*(out_graz[nn]/la_nn)))*la;
          if (past > p_cap) past = p_cap;
          if (range > r_cap) range = r_cap;
          if ((past + range) > g_cap && (past + range) > 0.0) {
            let sc = g_cap/(past + range);
            past *= sc;
            range *= sc;
          }
        }
      }

      let s3 = past + range;
      if (s3 < 1e-4) {
        past = 0.0; range = 0.0;
      } else if (s3 > avail_graz) {
        let cap_ratio = avail_graz/s3;
        past *= cap_ratio;
        range *= cap_ratio;
      }
      out_past[i] = past;
      out_range[i] = range;
      out_conv[i] = 0.0;
      out_graz[i] = past + range;
    }

    let sum_conv = 0.0;
    let sum_graz = 0.0;
    let sum_past = 0.0;
    let sum_range = 0.0;
    for (let i = 0; i < n_pixels; i++) {
      sum_past += out_past[i];
      sum_range += out_range[i];
      sum_conv += out_conv[i];
      sum_graz += out_graz[i];
    }

    //Return statement
    return {
      conv_mha: Number((sum_conv/10000.0).toFixed(4)),
      graz_mha: Number((sum_graz/10000.0).toFixed(4)),
      past_mha: Number((sum_past/10000.0).toFixed(4)),
      range_mha: Number((sum_range/10000.0).toFixed(4)),
      t_idx: t_idx,
      year: year,
    };
  }

  /**
   * Opens all read-only NetCDF4 handles required by a worker thread.
   *
   * @param {string} arg0_base_dir
   * @param {Object} arg1_cfg
   *
   * @returns {Promise<Object>}
   */
  static async openWorkerHandles (arg0_base_dir, arg1_cfg) {
    //Convert from parameters
    let base_dir = arg0_base_dir;
    let cfg = arg1_cfg;

    //Declare local instance variables
    let hyde_dir = path.resolve(base_dir, cfg.sources.hyde35_dir_rel);

    let crop_nc = await NetCDF4Writer.openRead(path.join(base_dir, "exports", "cropland.nc"));
    let hlz_nc = await NetCDF4Writer.openRead(path.resolve(base_dir, cfg.sources.holdridge_nc_rel));
    let hyde_graz_nc = await NetCDF4Writer.openRead(path.join(hyde_dir, "grazing_land.nc"));
    let hyde_past_nc = await NetCDF4Writer.openRead(path.join(hyde_dir, "pasture.nc"));
    let hyde_popd_nc = await NetCDF4Writer.openRead(path.join(hyde_dir, "population_density.nc"));
    let hyde_range_nc = await NetCDF4Writer.openRead(path.join(hyde_dir, "rangeland.nc"));
    let kg_nc = await NetCDF4Writer.openRead(path.resolve(base_dir, cfg.sources.koeppen_nc_rel));
    let la_nc = await NetCDF4Writer.openRead(path.resolve(base_dir, cfg.sources.landarea_nc_rel));
    let uopp_nc = await NetCDF4Writer.openRead(path.join(base_dir, "exports", "uopp.nc"));

    //Return statement
    return {
      crop_nc: crop_nc,
      hlz_nc: hlz_nc,
      hyde_graz_nc: hyde_graz_nc,
      hyde_past_nc: hyde_past_nc,
      hyde_popd_nc: hyde_popd_nc,
      hyde_range_nc: hyde_range_nc,
      kg_nc: kg_nc,
      la_nc: la_nc,
      uopp_nc: uopp_nc,
    };
  }

  /**
   * Processes one timestep (year, t_idx), writing 4 float32 GeoPNGs and 4 .f32 shards.
   *
   * @param {Object} arg0_ctx
   * @param {number} arg1_year
   * @param {number} arg2_t_idx
   *
   * @returns {Promise<Object>}
   */
  static async processTimestepSlice (arg0_ctx, arg1_year, arg2_t_idx) {
    //Convert from parameters
    let ctx = arg0_ctx;
    let year = arg1_year;
    let t_idx = arg2_t_idx;

    //Declare local instance variables
    let cfg = ctx.cfg;
    let core_dist = ctx.core_dist_px;
    let core_nn = ctx.core_nn_idx;
    let ext_iso = ctx.extended_iso;
    let handles = ctx.handles;
    let height = cfg.grid.height;
    let hyde_maxln = ctx.hyde_maxln;
    let iso_mult_lut = ctx.iso_mult_lut;
    let lc_idx = LanduseHarmoniser.getLandClimateIndex(year, ctx.years_218);
    let n_pixels = ctx.n_pixels;
    let out_conv = ctx.out_conv;
    let out_graz = ctx.out_graz;
    let out_past = ctx.out_past;
    let out_range = ctx.out_range;
    let sids_idx = ctx.pixel_sids_idx;
    let sids_meta = ctx.sids_meta;
    let tree_lut = ctx.tree_lut;
    let width = cfg.grid.width;

    let entry = LanduseHarmoniser.buildHydeTimeMapEntry(year, ctx.hyde_years, ctx.bce_weights);

    let la_slice = handles.la_nc.getSlice("land_area", [[lc_idx, lc_idx + 1], [0, height], [0, width]]);
    let uopp_slice = handles.uopp_nc.getSlice("uopp", [[t_idx, t_idx + 1], [0, height], [0, width]]);
    let crop_slice = handles.crop_nc.getSlice("cropland", [[t_idx, t_idx + 1], [0, height], [0, width]]);
    let hlz_slice = handles.hlz_nc.getSlice("holdridge_lifezones", [[lc_idx, lc_idx + 1], [0, height], [0, width]]);
    let kg_slice = handles.kg_nc.getSlice("koeppen_geiger", [[lc_idx, lc_idx + 1], [0, height], [0, width]]);

    let hyde_graz = this.readCachedHydeSlice(ctx, "graz", handles.hyde_graz_nc, "grazing_land", entry);
    let hyde_past = this.readCachedHydeSlice(ctx, "past", handles.hyde_past_nc, "pasture", entry);
    let hyde_popd = this.readCachedHydeSlice(ctx, "popd", handles.hyde_popd_nc, "population_density", entry);
    let hyde_range = this.readCachedHydeSlice(ctx, "range", handles.hyde_range_nc, "rangeland", entry);
    let hyde_conv = ctx.buf.conv;

    for (let i = 0; i < n_pixels; i++) {
      let c_val = hyde_graz[i] - hyde_past[i] - hyde_range[i];
      hyde_conv[i] = (c_val > 0.0) ? c_val : 0.0;
    }

    if (entry.is_2026) {
      for (let i = 0; i < n_pixels; i++) {
        if (hyde_maxln[i] > 0.0) {
          let mult = iso_mult_lut[ext_iso[i]];
          hyde_graz[i] *= mult;
          hyde_past[i] *= mult;
          hyde_range[i] *= mult;
          hyde_conv[i] *= mult;
        }
      }
    }

    let la_clean = new Float32Array(n_pixels);
    for (let i = 0; i < n_pixels; i++)
      la_clean[i] = (Number.isFinite(la_slice[i]) && la_slice[i] > 0.0) ? la_slice[i] : 0.0;

    let sum_conv = 0.0;
    let sum_graz = 0.0;
    let sum_past = 0.0;
    let sum_range = 0.0;

    for (let i = 0; i < n_pixels; i++) {
      let la = la_slice[i];
      let uopp_val = (la > 0.0 && Number.isFinite(uopp_slice[i]) && uopp_slice[i] > 0.0) ? uopp_slice[i] : 0.0;
      let crop_val = (la > 0.0 && Number.isFinite(crop_slice[i]) && crop_slice[i] > 0.0) ? crop_slice[i] : 0.0;
      let avail_graz = (la > 0.0) ? Math.max(0.0, la - uopp_val - crop_val) : 0.0;
      let sid = sids_idx[i];
      let is_sids_match = (sid >= 0 && ext_iso[i] === sids_meta[sid].iso_num);

      if (avail_graz <= 0.0 || (is_sids_match && year < sids_meta[sid].settlement_year)) {
        out_past[i] = out_range[i] = out_conv[i] = out_graz[i] = 0.0;
        continue;
      }

      if (hyde_maxln[i] <= 0.0) continue;

      let past = (Number.isFinite(hyde_past[i]) && hyde_past[i] > 0.0) ? hyde_past[i] : 0.0;
      let range = (Number.isFinite(hyde_range[i]) && hyde_range[i] > 0.0) ? hyde_range[i] : 0.0;
      let conv = (Number.isFinite(hyde_conv[i]) && hyde_conv[i] > 0.0) ? hyde_conv[i] : 0.0;
      let sum3 = past + range + conv;

      if (sum3 > avail_graz) {
        let cap_ratio = avail_graz/sum3;
        past *= cap_ratio;
        range *= cap_ratio;
        conv *= cap_ratio;
      }

      out_past[i] = past;
      out_range[i] = range;
      out_conv[i] = conv;
      out_graz[i] = out_past[i] + out_range[i] + out_conv[i];
    }

    for (let y = 0; y < height; y++) {
      let row_off = y*width;

      for (let x = 0; x < width; x++) {
        let i = row_off + x;
        if (hyde_maxln[i] > 0.0) continue;

        let la = la_slice[i];
        let uopp_val = (la > 0.0 && Number.isFinite(uopp_slice[i]) && uopp_slice[i] > 0.0) ? uopp_slice[i] : 0.0;
        let crop_val = (la > 0.0 && Number.isFinite(crop_slice[i]) && crop_slice[i] > 0.0) ? crop_slice[i] : 0.0;
        let avail_graz = (la > 0.0) ? Math.max(0.0, la - uopp_val - crop_val) : 0.0;
        let sid = sids_idx[i];
        let is_sids_match = (sid >= 0 && ext_iso[i] === sids_meta[sid].iso_num);
        if (avail_graz <= 0.0 || (is_sids_match && year < sids_meta[sid].settlement_year)) continue;

        let conv = 0.0;
        let hlz = Math.trunc(hlz_slice[i]);
        let is_tree_hlz = (hlz >= 0 && hlz < 64 && tree_lut[hlz] === 1);
        let kg = Math.trunc(kg_slice[i]);
        let past = 0.0;
        let range = 0.0;

        if (is_sids_match) {
          let sm = sids_meta[sid];
          if ((!sm.has_inhabited || !ctx.ghsl_pop_2025 || ctx.ghsl_pop_2025[i] >= 1.0) && sm.noncore_target_2025 > 0.0 && sm.denom_2025 > 0.0) {
            let t_scale = sm.scales[t_idx];
            if (t_scale > 0.0) {
              let suit = LanduseHarmoniser.computeClimateSuitability(hlz, kg, "grazing");
              let p_weight = sm.use_suit_weight ? (la*suit) : la;
              let g_tot = sm.noncore_target_2025*t_scale*(p_weight/sm.denom_2025);
              past = g_tot*sm.pasture_frac;
              range = Math.max(0.0, g_tot - past);
              if (core_dist[i] > 0.0 && core_dist[i] <= 3.0) {
                let nn = core_nn[i];
                let la_nn = la_clean[nn];
                if (la_nn > 0.0) {
                  let p_cap = Math.max(0.18, Math.min(0.85, 3.5*(out_past[nn]/la_nn)))*la;
                  let r_cap = Math.max(0.18, Math.min(0.85, 3.5*(out_range[nn]/la_nn)))*la;
                  let g_cap = Math.max(0.18, Math.min(0.85, 3.5*(out_graz[nn]/la_nn)))*la;
                  if (past > p_cap) past = p_cap;
                  if (range > r_cap) range = r_cap;
                  if ((past + range) > g_cap && (past + range) > 0.0) {
                    let sc = g_cap/(past + range);
                    past *= sc;
                    range *= sc;
                  }
                }
              }
            }
          }
        } else {
          let lat = 90.0 - (y + 0.5)*(180.0/height);
          let d_px = core_dist[i];
          if (lat <= -60.0 || d_px >= 18.0) continue;

          if (d_px <= 3.0) {
            let nn = core_nn[i];
            let d_past = LanduseHarmoniser.computeLocalCoreIntensity(out_past, hyde_maxln, y, x, nn, width, height, la_clean, true);
            let d_range = LanduseHarmoniser.computeLocalCoreIntensity(out_range, hyde_maxln, y, x, nn, width, height, la_clean, true);
            let d_conv = LanduseHarmoniser.computeLocalCoreIntensity(out_conv, hyde_maxln, y, x, nn, width, height, la_clean, true);
            let suit = (hlz === 0 || hlz === 1 || kg === 0 || kg === 30) ? 0.0 : 1.0;
            let taper = (d_px <= 1.5) ? 1.0 : 0.88;
            let scale = la*taper*suit;

            past = d_past*scale;
            range = d_range*scale;
            conv = d_conv*scale;
          } else {
            let la25_arr = ctx.la2025;
            if (la25_arr && la25_arr[i] > 0.0) {
              let g25 = ctx.ghsl_pop_2025 ? ctx.ghsl_pop_2025[i] : 0.0;
              let g75 = ctx.ghsl_pop_1975 ? ctx.ghsl_pop_1975[i] : 0.0;
              if (!(lat > -50.0 && g25 >= 10.0 && (year >= 1950 || (g75 >= 5.0 && lat < 70.0)))) continue;
            } else if (lat >= 70.0) {
              continue;
            }

            let nn = core_nn[i];
            let m_nn = hyde_maxln[nn];
            let la_nn = la_clean[nn];
            if (m_nn > 0.0 && la_nn > 0.0) {
              let d_nn_graz = Math.min(1.0, Math.max(0.0, out_graz[nn]/la_nn));
              let d_nn_past = Math.min(1.0, Math.max(0.0, out_past[nn]/la_nn));
              let decay = Math.exp(-(d_px - 3.0)/6.0)*(1.0 - (d_px - 3.0)/15.0);
              let suit = LanduseHarmoniser.computeClimateSuitability(hlz, kg, "grazing");
              let scale = decay*suit*la;
              let g_tot = d_nn_graz*scale;

              past = Math.min(g_tot, d_nn_past*scale);
              let graz_ext = Math.max(0.0, g_tot - past);
              conv = is_tree_hlz ? graz_ext : 0.0;
              range = is_tree_hlz ? 0.0 : graz_ext;
            }
          }
        }

        if (!(Number.isFinite(past) && past > 0.0)) past = 0.0;
        if (!(Number.isFinite(range) && range > 0.0)) range = 0.0;
        if (!(Number.isFinite(conv) && conv > 0.0)) conv = 0.0;

        let sum3 = past + range + conv;
        if (sum3 < 1e-4) {
          past = 0.0; range = 0.0; conv = 0.0;
        } else if (sum3 > avail_graz) {
          let cap_ratio = avail_graz/sum3;
          past *= cap_ratio;
          range *= cap_ratio;
          conv *= cap_ratio;
        }

        out_past[i] = past;
        out_range[i] = range;
        out_conv[i] = conv;
        out_graz[i] = out_past[i] + out_range[i] + out_conv[i];
      }
    }

    for (let i = 0; i < n_pixels; i++) {
      sum_past += out_past[i];
      sum_range += out_range[i];
      sum_conv += out_conv[i];
      sum_graz += out_graz[i];
    }

    let enc_opts = { compression_level: 1, height: height, width: width };
    let enc_promises = [];
    let idx_pad = String(t_idx).padStart(3, "0");
    let out_items = [
      { arr: out_past, id: "pasture" }, { arr: out_range, id: "rangeland" },
      { arr: out_conv, id: "conv_rangeland" }, { arr: out_graz, id: "grazing" },
    ];
    let prefixes = ctx.geopng_prefixes;
    let yr_token = GeoGridUtils.formatHydeYear(year);

    for (let i = 0; i < out_items.length; i++) {
      let item = out_items[i];
      let png_file = path.join(ctx.raster_dirs[item.id], `${prefixes[item.id]}${yr_token}.png`);
      GeoGridUtils.writeFloat32Bin(path.join(ctx.shard_dir, `${item.id}_${idx_pad}.f32`), item.arr);
      enc_promises.push(GeoGridUtils.encodeFloat32GeoPNG(png_file, item.arr, enc_opts));
    }

    await Promise.all(enc_promises);

    //Return statement
    return {
      conv_mha: Number((sum_conv/10000.0).toFixed(4)),
      graz_mha: Number((sum_graz/10000.0).toFixed(4)),
      past_mha: Number((sum_past/10000.0).toFixed(4)),
      range_mha: Number((sum_range/10000.0).toFixed(4)),
      t_idx: t_idx,
      year: year,
    };
  }

  /**
   * Reads and caches a sanitised HYDE 3.5 slice in worker memory, interpolating between idx0 and idx1 if needed.
   *
   * @param {Object} arg0_ctx
   * @param {string} arg1_key
   * @param {Object} arg2_nc_handle
   * @param {string} arg3_var_name
   * @param {Object} arg4_entry
   *
   * @returns {Float32Array}
   */
  static readCachedHydeSlice (arg0_ctx, arg1_key, arg2_nc_handle, arg3_var_name, arg4_entry) {
    //Convert from parameters
    let ctx = arg0_ctx;
    let key = arg1_key;
    let nc_handle = arg2_nc_handle;
    let var_name = arg3_var_name;
    let entry = arg4_entry;

    //Declare local instance variables
    let cache = ctx.hyde_cache[key];
    let height = ctx.cfg.grid.height;
    let n = ctx.n_pixels;
    let out = ctx.buf[key];
    let width = ctx.cfg.grid.width;

    let getRawClean = (arg0_idx) => {
      if (cache.has(arg0_idx))
        return cache.get(arg0_idx);

      let raw = nc_handle.getSlice(var_name, [[arg0_idx, arg0_idx + 1], [0, height], [0, width]]);
      let clean = new Float32Array(n);

      for (let i = 0; i < n; i++) {
        let v = raw[i];
        clean[i] = (Number.isFinite(v) && v > 0.0) ? v : 0.0;
      }

      if (cache.size >= 2) {
        let oldest = cache.keys().next().value;
        cache.delete(oldest);
      }
      cache.set(arg0_idx, clean);
      return clean;
    };

    let s0 = getRawClean(entry.idx0);

    if (entry.idx0 === entry.idx1 || entry.weight <= 0.0) {
      out.set(s0);
      //Return statement
      return out;
    }

    let s1 = getRawClean(entry.idx1);
    let w1 = entry.weight;
    let w0 = 1.0 - w1;

    for (let i = 0; i < n; i++)
      out[i] = w0*s0[i] + w1*s1[i];

    //Return statement
    return out;
  }

  /**
   * Main coordinator entry point: loads shared priors, spawns worker_threads across all 219 timesteps,
   * assembles the 4 CF-1.8 NetCDF-4 exports, and cleans up temporary .f32 shards.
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
    let cfg = GeoGridUtils.loadConfig("landuse_config.json5");
    let paths = GeoGridUtils.resolveLandusePaths("grazing");
    let shard_dir = path.join(paths.intermediate_dir, "_shards_c3_grazing");
    let t_start = Date.now();
    let years = GeoGridUtils.getLanduseTimestepYears(cfg);

    let cli_workers = process.argv.find((arg0_a) => arg0_a.startsWith("--workers="));
    let req_workers = (options.workers !== undefined)
      ? Number(options.workers)
      : (cli_workers ? Number(cli_workers.split("=")[1]) : Math.min(12, Math.max(8, Math.floor(os.cpus().length/3))));
    let num_workers = Math.min(12, Math.max(8, Math.trunc(req_workers)));

    //Guard clause: verify upstream dependencies before spawning workers
    if (!C3_GrazingHelpers.validateDependencies(paths.base_dir, cfg))
      return { ok: false };

    let specs = C3_GrazingHelpers.loadSteeringSpecs(paths.base_dir);
    let priors = LanduseHarmoniser.loadCountryPriors(paths.base_dir);
    let sids_map = LanduseHarmoniser.buildSidsPixelMap(cfg, cfg.grid.width, cfg.grid.height);

    let toSharedBuffer = (arg0_arr) => {
      let sab = new SharedArrayBuffer(arg0_arr.byteLength);
      new Uint8Array(sab).set(new Uint8Array(arg0_arr.buffer, arg0_arr.byteOffset, arg0_arr.byteLength));
      return sab;
    };

    console.log(`[C3_grazing] Loading static spatial priors (${cfg.grid.width}x${cfg.grid.height}) ...`);
    let core_dist_px = GeoGridUtils.readFloat32Bin(path.join(paths.intermediate_dir, "core_dist_px.f32"));
    let core_nn_idx = LanduseHarmoniser.readUint32Bin(path.join(paths.intermediate_dir, "core_nn_idx.u32"));
    let extended_iso = LanduseHarmoniser.readUint16Bin(path.join(paths.intermediate_dir, "extended_iso.u16"));
    let ghsl25 = GeoGridUtils.readFloat32Bin(path.join(paths.intermediate_dir, "ghsl_pop_2025.f32"));
    let ghsl75 = GeoGridUtils.readFloat32Bin(path.join(paths.intermediate_dir, "ghsl_pop_1975.f32"));
    let hollinger_land_2025 = GeoGridUtils.readFloat32Bin(path.join(paths.intermediate_dir, "hollinger_land_2025.f32"));
    let hyde_maxln = GeoGridUtils.readFloat32Bin(path.join(paths.intermediate_dir, "hyde_maxln.f32"));

    let nc_la = await NetCDF4Writer.openRead(path.resolve(paths.base_dir, cfg.sources.landarea_nc_rel));
    let years_218 = Array.from(nc_la.getValue("time"), (arg0_v) => Math.trunc(Number(arg0_v)));
    nc_la.close();

    let sids_meta = await C3_GrazingHelpers.buildSidsPrecomp(
      cfg, priors, years,
      {
        extended_iso: extended_iso,
        ghsl_pop_2025: ghsl25,
        hollinger_land_2025: hollinger_land_2025,
        hyde_maxln: hyde_maxln,
        pixel_sids_idx: sids_map.pixel_sids_idx,
        sids_regions: sids_map.regions,
      },
      paths
    );

    let iso_mult_lut = C3_GrazingHelpers.buildIsoMultLut(priors);

    let shared_payload = {
      bce_weights: priors.bce_weights, core_dist_sab: toSharedBuffer(core_dist_px),
      core_nn_sab: toSharedBuffer(core_nn_idx), ext_iso_sab: toSharedBuffer(extended_iso),
      ghsl25_sab: toSharedBuffer(ghsl25), ghsl75_sab: toSharedBuffer(ghsl75),
      hyde_maxln_sab: toSharedBuffer(hyde_maxln), hyde_years: LanduseHarmoniser.getHyde35Years(),
      iso_mult_sab: toSharedBuffer(iso_mult_lut), la2025_sab: toSharedBuffer(hollinger_land_2025),
      sids_idx_sab: toSharedBuffer(sids_map.pixel_sids_idx), sids_meta: sids_meta,
      years: years, years_218: years_218,
    };

    if (fs.existsSync(shard_dir))
      fs.rmSync(shard_dir, { recursive: true, force: true });
    fs.mkdirSync(shard_dir, { recursive: true });

    let grazing_ids = ["pasture", "rangeland", "conv_rangeland", "grazing"];
    let raster_dirs = {};
    for (let i = 0; i < grazing_ids.length; i++) {
      let r_dir = GeoGridUtils.resolveLandusePaths(grazing_ids[i]).rasters_dir;
      raster_dirs[grazing_ids[i]] = r_dir;
      if (!fs.existsSync(r_dir))
        fs.mkdirSync(r_dir, { recursive: true });
    }

    let summaries = null;
    if (HollingerLanduseGPU.isAvailable()) {
      summaries = await this.runGpuAndIoPool(cfg, paths, shard_dir, shared_payload, raster_dirs, t_start);
    } else {
      console.log(`[C3_grazing] Dispatching ${years.length} timesteps across ${num_workers} worker threads ...`);
      let chunk_size = Math.ceil(years.length/num_workers);
      let completed = 0;
      summaries = new Array(years.length);
      let worker_promises = [];

      for (let w_idx = 0; w_idx < num_workers; w_idx++) {
        let t_start_idx = w_idx*chunk_size;
        let t_end_idx = Math.min(years.length, t_start_idx + chunk_size);
        if (t_start_idx >= t_end_idx) continue;

        let task_indices = [];
        for (let t = t_start_idx; t < t_end_idx; t++)
          task_indices.push(t);

        worker_promises.push(new Promise((resolve, reject) => {
          let worker = new Worker(__filename, {
            workerData: {
              base_dir: paths.base_dir, cfg: cfg, role: "cpu_worker", shard_dir: shard_dir,
              shared: shared_payload, task_indices: task_indices, worker_id: w_idx,
            },
          });

          worker.on("message", (arg0_msg) => {
            if (arg0_msg.type === "progress") {
              completed++;
              summaries[arg0_msg.stat.t_idx] = arg0_msg.stat;
              if (completed % 25 === 0 || completed === years.length) {
                let s = arg0_msg.stat;
                console.log(`[C3_grazing] [${completed}/${years.length}] yr=${s.year} | graz=${s.graz_mha} Mha (past=${s.past_mha}, range=${s.range_mha}, conv=${s.conv_mha})`);
              }
            } else if (arg0_msg.type === "done") {
              resolve();
            }
          });
          worker.on("error", reject);
          worker.on("exit", (arg0_code) => {
            if (arg0_code !== 0) reject(new Error(`Worker ${w_idx} exited with code ${arg0_code}`));
          });
        }));
      }
      await Promise.all(worker_promises);
    }

    await this.assembleNetCDF4Outputs(cfg, specs, years, paths, shard_dir);

    if (fs.existsSync(shard_dir))
      fs.rmSync(shard_dir, { recursive: true, force: true });

    let elapsed_s = ((Date.now() - t_start)/1000.0).toFixed(1);
    console.log(`[C3_grazing] Pass-3 Grazing Suite complete in ${elapsed_s}s.`);

    //Return statement
    return { ok: true, summaries: summaries };
  }

  /**
   * Runs single-context GPU compute on main thread with chronological slice caching and streams
   * output slices across 12 parallel io_writer worker_threads (bounded 24 in-flight transfers).
   *
   * @param {Object} arg0_cfg
   * @param {Object} arg1_paths
   * @param {string} arg2_shard_dir
   * @param {Object} arg3_shared_payload
   * @param {Object} arg4_raster_dirs
   * @param {number} arg5_t_start
   *
   * @returns {Promise<Array<Object>>}
   */
  static async runGpuAndIoPool (arg0_cfg, arg1_paths, arg2_shard_dir, arg3_shared_payload, arg4_raster_dirs, arg5_t_start) {
    //Convert from parameters
    let cfg = arg0_cfg;
    let paths = arg1_paths;
    let shard_dir = arg2_shard_dir;
    let sh = arg3_shared_payload;
    let raster_dirs = arg4_raster_dirs;
    let t_start = arg5_t_start;

    //Declare local instance variables
    let height = cfg.grid.height;
    let max_in_flight = 24;
    let n_pixels = cfg.grid.width*height;
    let num_io = 12;
    let prefixes = {};
    let summaries = new Array(sh.years.length);
    let width = cfg.grid.width;

    for (let i = 0; i < cfg.indicators.length; i++) {
      let ind = cfg.indicators[i];
      if (ind.family === "grazing") prefixes[ind.id] = ind.geopng_prefix;
    }

    console.log(`[C3_grazing] GPU OpenCL backend ACTIVE (RTX 4080 SUPER) + ${num_io} parallel GeoPNG writer workers.`);

    let handles = await this.openWorkerHandles(paths.base_dir, cfg);
    let lc_cache = new Map();
    let getCachedLc = (arg0_lc_idx) => {
      if (lc_cache.has(arg0_lc_idx)) return lc_cache.get(arg0_lc_idx);
      lc_cache.clear();
      let obj = {
        hlz_slice: handles.hlz_nc.getSlice("holdridge_lifezones", [[arg0_lc_idx, arg0_lc_idx + 1], [0, height], [0, width]]),
        kg_slice: handles.kg_nc.getSlice("koeppen_geiger", [[arg0_lc_idx, arg0_lc_idx + 1], [0, height], [0, width]]),
        la_slice: handles.la_nc.getSlice("land_area", [[arg0_lc_idx, arg0_lc_idx + 1], [0, height], [0, width]]),
      };
      lc_cache.set(arg0_lc_idx, obj);
      return obj;
    };
    let core_dist_px = new Float32Array(sh.core_dist_sab), core_nn_idx = new Uint32Array(sh.core_nn_sab);
    let extended_iso = new Uint16Array(sh.ext_iso_sab), hyde_maxln = new Float32Array(sh.hyde_maxln_sab);
    let ghsl25 = new Float32Array(sh.ghsl25_sab), ghsl75 = new Float32Array(sh.ghsl75_sab);
    let iso_mult_lut = new Float32Array(sh.iso_mult_sab), la2025 = new Float32Array(sh.la2025_sab);
    let pixel_sids_idx = new Int16Array(sh.sids_idx_sab), tree_lut = C3_GrazingHelpers.buildHoldridgeTreeLut();
    let sids_px = C3_GrazingHelpers.buildSidsPixelIndexList(pixel_sids_idx, extended_iso, sh.sids_meta, la2025, ghsl25);
    let sids_iso_num = Int32Array.from(sh.sids_meta, (arg0_m) => arg0_m.iso_num);
    let sids_settle_yr = Int32Array.from(sh.sids_meta, (arg0_m) => arg0_m.settlement_year);
    let ctx = {
      buf: { conv: new Float32Array(n_pixels), graz: new Float32Array(n_pixels), past: new Float32Array(n_pixels), range: new Float32Array(n_pixels) },
      cfg: cfg, core_dist_px: core_dist_px, core_nn_idx: core_nn_idx, crop_slice: null,
      extended_iso: extended_iso, ghsl_pop_1975: ghsl75, ghsl_pop_2025: ghsl25, hlz_slice: null,
      hyde_cache: { graz: new Map(), past: new Map(), range: new Map() }, hyde_maxln: hyde_maxln,
      kg_slice: null, la2025: la2025, la_clean: new Float32Array(n_pixels), n_pixels: n_pixels,
      out_conv: new Float32Array(n_pixels), out_graz: new Float32Array(n_pixels),
      out_past: new Float32Array(n_pixels), out_range: new Float32Array(n_pixels),
      sids_meta: sh.sids_meta, sids_px: sids_px, uopp_slice: null,
    };

    let in_flight = 0;
    let io_err = null;
    let io_waiters = [];
    let io_workers = [];
    let next_io = 0;

    for (let w = 0; w < num_io; w++) {
      let worker = new Worker(__filename, {
        workerData: { height: height, prefixes: prefixes, raster_dirs: raster_dirs, role: "io_writer", shard_dir: shard_dir, width: width },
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
      worker.on("error", (arg0_err) => { io_err = arg0_err; while (io_waiters.length > 0) io_waiters.shift()(); });
      io_workers.push(worker);
    }

    let waitSlot = () => new Promise((resolve, reject) => {
      if (io_err) { reject(io_err); return; }
      if (in_flight < max_in_flight) { resolve(); return; }
      io_waiters.push(() => io_err ? reject(io_err) : resolve());
    });

    try {
      for (let t_idx = 0; t_idx < sh.years.length; t_idx++) {
        let year = sh.years[t_idx];
        let lc_idx = LanduseHarmoniser.getLandClimateIndex(year, sh.years_218);
        let lc = getCachedLc(lc_idx);
        let entry = LanduseHarmoniser.buildHydeTimeMapEntry(year, sh.hyde_years, sh.bce_weights);

        ctx.hlz_slice = lc.hlz_slice;
        ctx.kg_slice = lc.kg_slice;
        ctx.uopp_slice = handles.uopp_nc.getSlice("uopp", [[t_idx, t_idx + 1], [0, height], [0, width]]);
        ctx.crop_slice = handles.crop_nc.getSlice("cropland", [[t_idx, t_idx + 1], [0, height], [0, width]]);

        let hyde_graz = this.readCachedHydeSlice(ctx, "graz", handles.hyde_graz_nc, "grazing_land", entry);
        let hyde_past = this.readCachedHydeSlice(ctx, "past", handles.hyde_past_nc, "pasture", entry);
        let hyde_range = this.readCachedHydeSlice(ctx, "range", handles.hyde_range_nc, "rangeland", entry);

        let ok = HollingerLanduseGPU.runGrazingPass1({
          core_dist: core_dist_px, core_nn: core_nn_idx, crop_slice: ctx.crop_slice,
          ext_iso: extended_iso, ghsl25: ghsl25, ghsl75: ghsl75, height: height,
          hlz_slice: lc.hlz_slice, hyde_graz: hyde_graz, hyde_maxln: hyde_maxln,
          hyde_past: hyde_past, hyde_range: hyde_range, is_2026: entry.is_2026,
          iso_mult_f32: iso_mult_lut, kg_slice: lc.kg_slice, la2025: la2025,
          la_clean: ctx.la_clean, la_slice: lc.la_slice, out_conv: ctx.out_conv,
          out_graz: ctx.out_graz, out_past: ctx.out_past, out_range: ctx.out_range,
          sids_idx: pixel_sids_idx, sids_iso_num: sids_iso_num, sids_settle_yr: sids_settle_yr,
          tree_lut: tree_lut, uopp_slice: ctx.uopp_slice, width: width, year: year,
        });
        if (!ok) throw new Error(`GPU Grazing Pass 1 failed at year=${year}`);

        let stat = this.computeSidsGpuPostPass(ctx, year, t_idx);
        summaries[t_idx] = stat;

        let out_items = [
          { arr: ctx.out_past, id: "pasture" }, { arr: ctx.out_range, id: "rangeland" },
          { arr: ctx.out_conv, id: "conv_rangeland" }, { arr: ctx.out_graz, id: "grazing" },
        ];
        for (let i = 0; i < out_items.length; i++) {
          await waitSlot();
          let copy = new Float32Array(out_items[i].arr);
          in_flight++;
          let tw = io_workers[next_io % num_io];
          next_io++;
          tw.postMessage({ buf: copy.buffer, id: out_items[i].id, t_idx: t_idx, type: "write_slice", year: year }, [copy.buffer]);
        }

        if ((t_idx + 1) % 25 === 0 || t_idx === 0 || t_idx === sh.years.length - 1)
          console.log(`[C3_grazing] [${t_idx + 1}/${sh.years.length}] yr=${stat.year} | graz=${stat.graz_mha} Mha (past=${stat.past_mha}, range=${stat.range_mha}, conv=${stat.conv_mha}) (${((Date.now() - t_start)/1000.0).toFixed(1)}s)`);
      }

      while (in_flight > 0) {
        if (io_err) throw io_err;
        await new Promise((resolve) => { io_waiters.push(resolve); });
      }
    } finally {
      let close_all = Object.values(handles);
      for (let i = 0; i < close_all.length; i++) close_all[i].close();
      await Promise.all(io_workers.map((arg0_w) => new Promise((resolve) => {
        arg0_w.once("exit", resolve);
        arg0_w.postMessage({ type: "stop" });
      })));
    }

    //Return statement
    return summaries;
  }

  /**
   * Worker-thread execution loop handling io_writer, nc_writer, and CPU fallback tasks.
   *
   * @returns {Promise<void>}
   */
  static async runWorker () {
    if (workerData.role === "io_writer") {
      let d = workerData;
      let enc_opts = { compression_level: 1, height: d.height, width: d.width };
      parentPort.on("message", async (arg0_msg) => {
        if (arg0_msg.type === "stop") { process.exit(0); return; }
        if (arg0_msg.type === "write_slice") {
          try {
            let arr = new Float32Array(arg0_msg.buf);
            let id = arg0_msg.id;
            let idx_pad = String(arg0_msg.t_idx).padStart(3, "0");
            let png_file = path.join(d.raster_dirs[id], `${d.prefixes[id]}${GeoGridUtils.formatHydeYear(arg0_msg.year)}.png`);
            GeoGridUtils.writeFloat32Bin(path.join(d.shard_dir, `${id}_${idx_pad}.f32`), arr);
            await GeoGridUtils.encodeFloat32GeoPNG(png_file, arr, enc_opts);
            parentPort.postMessage({ type: "written" });
          } catch (err) {
            parentPort.postMessage({ err: err.stack || err.message, type: "error" });
          }
        }
      });
      return;
    }

    if (workerData.role === "nc_writer") {
      let d = workerData;
      let t_start = Date.now();
      await NetCDF4Writer.writeIndicatorNetCDF4(
        d.out_nc_path,
        {
          cell_area_km2: d.cell_area_km2, chunk_shape: d.chunk_shape,
          comment: "Float32 km2 per 5-arcminute WGS84 gridcell. Enforces 0 <= pasture + rangeland + conv_rangeland = grazing <= max(0, land_area - uopp - cropland). Sea/water/glaciated = 0.0. Year 0 = 1 AD matching HYDE.",
          compression_level: d.compression_level, lat: d.lat, lon: d.lon, long_name: d.long_name,
          source: "HYDE 3.5 (grazing_land, pasture, rangeland) + Hollinger landarea.nc, uopp.nc, cropland.nc, holdridge_lifezones.nc, koeppen_geiger.nc + FAOSTAT/WDI/GHSL/SIDS dossier",
          title: d.title, units: d.units, var_name: d.var_name, years: d.years,
        },
        (arg0_year, arg1_t_idx) => GeoGridUtils.readFloat32Bin(path.join(d.shard_dir, `${d.id}_${String(arg1_t_idx).padStart(3, "0")}.f32`))
      );
      parentPort.postMessage({ elapsed_s: ((Date.now() - t_start)/1000.0).toFixed(1), type: "nc_done" });
      return;
    }

    //Declare local instance variables
    let base_dir = workerData.base_dir;
    let cfg = workerData.cfg;
    let geopng_prefixes = {};
    let n_pixels = cfg.grid.width*cfg.grid.height;
    let raster_dirs = {};
    let shard_dir = workerData.shard_dir;
    let sh = workerData.shared;
    let task_indices = workerData.task_indices;

    for (let i = 0; i < cfg.indicators.length; i++) {
      let ind = cfg.indicators[i];
      if (ind.family === "grazing") {
        geopng_prefixes[ind.id] = ind.geopng_prefix;
        raster_dirs[ind.id] = GeoGridUtils.resolveLandusePaths(ind.id).rasters_dir;
      }
    }

    let handles = await this.openWorkerHandles(base_dir, cfg);
    let ctx = {
      bce_weights: sh.bce_weights,
      buf: {
        conv: new Float32Array(n_pixels), graz: new Float32Array(n_pixels),
        past: new Float32Array(n_pixels), popd: new Float32Array(n_pixels), range: new Float32Array(n_pixels),
      },
      cfg: cfg,
      core_dist_px: new Float32Array(sh.core_dist_sab),
      core_nn_idx: new Uint32Array(sh.core_nn_sab),
      extended_iso: new Uint16Array(sh.ext_iso_sab),
      geopng_prefixes: geopng_prefixes,
      ghsl_pop_1975: new Float32Array(sh.ghsl75_sab),
      ghsl_pop_2025: new Float32Array(sh.ghsl25_sab),
      handles: handles,
      hyde_cache: { graz: new Map(), past: new Map(), popd: new Map(), range: new Map() },
      hyde_maxln: new Float32Array(sh.hyde_maxln_sab),
      hyde_years: sh.hyde_years,
      iso_mult_lut: new Float32Array(sh.iso_mult_sab),
      la2025: new Float32Array(sh.la2025_sab),
      n_pixels: n_pixels,
      out_conv: new Float32Array(n_pixels), out_graz: new Float32Array(n_pixels),
      out_past: new Float32Array(n_pixels), out_range: new Float32Array(n_pixels),
      pixel_sids_idx: new Int16Array(sh.sids_idx_sab),
      raster_dirs: raster_dirs, shard_dir: shard_dir, sids_meta: sh.sids_meta,
      tree_lut: C3_GrazingHelpers.buildHoldridgeTreeLut(), years_218: sh.years_218,
    };

    for (let i = 0; i < task_indices.length; i++) {
      let t_idx = task_indices[i];
      let year = sh.years[t_idx];
      let stat = await this.processTimestepSlice(ctx, year, t_idx);
      parentPort.postMessage({ stat: stat, type: "progress" });
    }

    let close_all = Object.values(handles);
    for (let i = 0; i < close_all.length; i++)
      close_all[i].close();
    parentPort.postMessage({ type: "done" });
  }
}

if (require.main === module) {
  let runner = isMainThread ? C3_TransformGrazingSuite.run() : C3_TransformGrazingSuite.runWorker();
  runner.catch((arg0_err) => {
    console.error("[C3_grazing] Fatal error:", arg0_err);
    process.exitCode = 1;
  });
}

module.exports = C3_TransformGrazingSuite;
