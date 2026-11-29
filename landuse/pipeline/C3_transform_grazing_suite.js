"use strict";

let fs = require("node:fs");
let os = require("node:os");
let path = require("node:path");
let { Worker, isMainThread, parentPort, workerData } = require("node:worker_threads");

let GeoGridUtils = require("../../core/GeoGridUtils");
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
   * Assembles all 4 CF-1.8 compressed NetCDF-4 files in exports/ from temporary .f32 shards.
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

    for (let i = 0; i < grazing_ids.length; i++) {
      let id = grazing_ids[i];
      let ind_cfg = indicator_map[id];
      let out_nc_path = path.join(paths.exports_dir, ind_cfg.nc_filename);
      let st_spec = specs[id] || {};
      let t_start = Date.now();

      console.log(`[C3_grazing] Writing CF-1.8 NetCDF-4: ${out_nc_path} ...`);
      await NetCDF4Writer.writeIndicatorNetCDF4(
        out_nc_path,
        {
          cell_area_km2: cell_area_km2,
          chunk_shape: cfg.encoding.netcdf_chunk_shape,
          comment: "Float32 km2 per 5-arcminute WGS84 gridcell. Enforces 0 <= pasture + rangeland + conv_rangeland = grazing <= max(0, land_area - uopp - cropland). Sea/water/glaciated = 0.0. Year 0 = 1 AD matching HYDE.",
          compression_level: cfg.encoding.netcdf_compression_level,
          lat: coords.lat,
          lon: coords.lon,
          long_name: st_spec.long_name || ind_cfg.long_name,
          source: "HYDE 3.5 (grazing_land, pasture, rangeland) + Hollinger landarea.nc, uopp.nc, cropland.nc, holdridge_lifezones.nc, koeppen_geiger.nc + FAOSTAT/WDI/GHSL/SIDS dossier",
          title: `${ind_cfg.var_name}: Hollinger Global Grazing Land Reconstruction (10000 BC - 2026 AD)`,
          units: ind_cfg.units || cfg.encoding.units,
          var_name: ind_cfg.var_name,
          years: years,
        },
        (arg0_year, arg1_t_idx) => {
          let shard_file = path.join(shard_dir, `${id}_${String(arg1_t_idx).padStart(3, "0")}.f32`);
          return GeoGridUtils.readFloat32Bin(shard_file);
        }
      );
      console.log(`[C3_grazing] Completed ${ind_cfg.nc_filename} in ${((Date.now() - t_start)/1000.0).toFixed(1)}s`);
    }
  }

  /**
   * Builds a 64-entry Uint8Array lookup table for Holdridge Life Zone potential forest/tree classes.
   *
   * @returns {Uint8Array}
   */
  static buildHoldridgeTreeLut () {
    //Declare local instance variables
    let lut = new Uint8Array(64);
    let tree_ids = [8, 9, 10, 14, 15, 16, 20, 21, 22, 23, 28, 29, 30, 35, 36, 37, 38];

    for (let i = 0; i < tree_ids.length; i++)
      lut[tree_ids[i]] = 1;

    //Return statement
    return lut;
  }

  /**
   * Builds a Float64Array lookup table of 2025->2026 grazing multipliers indexed by numeric ISO ID.
   *
   * @param {Object} arg0_priors
   *
   * @returns {Float64Array}
   */
  static buildIsoMultLut (arg0_priors) {
    //Convert from parameters
    let priors = arg0_priors;

    //Declare local instance variables
    let keys = Object.keys(priors.mult_by_iso_num || {});
    let lut = new Float64Array(2048);

    lut.fill(1.0);

    for (let i = 0; i < keys.length; i++) {
      let iso_id = Math.trunc(Number(keys[i]));
      let entry = priors.mult_by_iso_num[keys[i]];
      let mult = (entry && entry.grazing && Number.isFinite(entry.grazing.mult_2025_2026))
        ? entry.grazing.mult_2025_2026
        : 1.0;

      if (iso_id > 0 && iso_id < lut.length && mult >= 0.0)
        lut[iso_id] = mult;
    }

    //Return statement
    return lut;
  }

  /**
   * Precomputes per-SIDS 2025 non-core targets, weighted 2025 denominators, grazing leaf fractions,
   * settlement gates, and 219-timestep temporal scaling matrices.
   *
   * @param {Object} arg0_cfg
   * @param {Object} arg1_priors
   * @param {Array<number>} arg2_years
   * @param {Object} arg3_static
   * @param {Object} arg4_paths
   *
   * @returns {Promise<Array<Object>>}
   */
  static async buildSidsPrecomp (arg0_cfg, arg1_priors, arg2_years, arg3_static, arg4_paths) {
    //Convert from parameters
    let cfg = arg0_cfg;
    let priors = arg1_priors;
    let years = arg2_years;
    let st = arg3_static;
    let paths = arg4_paths;

    //Declare local instance variables
    let height = cfg.grid.height;
    let hyde_graz_2025 = null;
    let hyde_nc_path = path.resolve(paths.base_dir, cfg.sources.hyde35_dir_rel, "grazing_land.nc");
    let hlz_2025 = null;
    let hlz_nc_path = path.resolve(paths.base_dir, cfg.sources.holdridge_nc_rel);
    let kg_2025 = null;
    let kg_nc_path = path.resolve(paths.base_dir, cfg.sources.koeppen_nc_rel);
    let n_pixels = cfg.grid.width*height;
    let regions = st.sids_regions;
    let sids_meta = [];
    let width = cfg.grid.width;

    let nc_hlz = await NetCDF4Writer.openRead(hlz_nc_path);
    let hlz_times = nc_hlz.getValue("time");
    let ti_hlz_2025 = (hlz_times[217] === 2025) ? 217 : Array.from(hlz_times).indexOf(2025);
    hlz_2025 = nc_hlz.getSlice("holdridge_lifezones", [[ti_hlz_2025, ti_hlz_2025 + 1], [0, height], [0, width]]);
    nc_hlz.close();

    let nc_kg = await NetCDF4Writer.openRead(kg_nc_path);
    let kg_times = nc_kg.getValue("time");
    let ti_kg_2025 = (kg_times[217] === 2025) ? 217 : Array.from(kg_times).indexOf(2025);
    kg_2025 = nc_kg.getSlice("koeppen_geiger", [[ti_kg_2025, ti_kg_2025 + 1], [0, height], [0, width]]);
    nc_kg.close();

    let nc_hyde = await NetCDF4Writer.openRead(hyde_nc_path);
    hyde_graz_2025 = nc_hyde.getSlice("grazing_land", [[127, 128], [0, height], [0, width]]);
    nc_hyde.close();

    let core_la_sum = new Float64Array(regions.length);
    let hyde_core_sum = new Float64Array(regions.length);
    let noncore_la_sum = new Float64Array(regions.length);
    let noncore_w_sum = new Float64Array(regions.length);

    for (let i = 0; i < n_pixels; i++) {
      let sid = st.pixel_sids_idx[i];
      if (sid < 0 || st.extended_iso[i] !== regions[sid].iso_num) continue;

      if (st.hyde_maxln[i] > 0.0) {
        let hg = hyde_graz_2025[i];
        if (Number.isFinite(hg) && hg > 0.0)
          hyde_core_sum[sid] += hg;
        if (st.hollinger_land_2025[i] > 0.0)
          core_la_sum[sid] += st.hollinger_land_2025[i];
      } else {
        let la25 = st.hollinger_land_2025[i];
        if (la25 > 0.0) {
          let suit = LanduseHarmoniser.computeClimateSuitability(Math.trunc(hlz_2025[i]), Math.trunc(kg_2025[i]), "grazing");
          noncore_la_sum[sid] += la25;
          noncore_w_sum[sid] += la25*suit;
        }
      }
    }

    for (let i = 0; i < regions.length; i++) {
      let reg = regions[i];
      let dossier = priors.sids_by_name[reg.name] || {};
      let est_2025 = Number(dossier.estimated_2025_grazing_km2);
      let p_frac = Number(dossier.pasture_frac_of_grazing);
      let r_frac = Number(dossier.rangeland_frac_of_grazing);
      let scales = new Array(years.length);
      let set_yr = Number(dossier.settlement_year !== undefined ? dossier.settlement_year : reg.settlement_year);

      if (!Number.isFinite(est_2025) || est_2025 < 0.0) est_2025 = 0.0;
      if (!Number.isFinite(p_frac) || p_frac < 0.0) p_frac = 0.0;
      if (!Number.isFinite(r_frac) || r_frac < 0.0) r_frac = 1.0 - p_frac;

      let frac_sum = p_frac + r_frac;
      if (frac_sum > 0.0) {
        p_frac = p_frac/frac_sum;
        r_frac = r_frac/frac_sum;
      } else {
        p_frac = 0.0;
        r_frac = 1.0;
      }

      let noncore_target_2025 = Math.max(0.0, est_2025 - hyde_core_sum[i]);
      if (hyde_core_sum[i] > 0.0 && core_la_sum[i] > 0.0 && (core_la_sum[i] + noncore_la_sum[i]) > 0.0) {
        let nc_share = noncore_la_sum[i]/(core_la_sum[i] + noncore_la_sum[i]);
        noncore_target_2025 = Math.min(noncore_target_2025, est_2025*nc_share);
      }
      let denom_2025 = (noncore_w_sum[i] > 0.0) ? noncore_w_sum[i] : noncore_la_sum[i];

      for (let t = 0; t < years.length; t++)
        scales[t] = this.computeSidsTemporalScale(reg, dossier, priors, years[t]);

      sids_meta.push({
        denom_2025: denom_2025, iso_num: Number(reg.iso_num), name: reg.name,
        noncore_target_2025: noncore_target_2025, pasture_frac: p_frac,
        rangeland_frac: r_frac, scales: scales, settlement_year: set_yr,
        use_suit_weight: noncore_w_sum[i] > 0.0,
      });
    }

    //Return statement
    return sids_meta;
  }

  /**
   * Computes a post-settlement temporal scalar [0..~1.5] anchored to 1.0 in 2025 for a SIDS region.
   *
   * @param {Object} arg0_reg
   * @param {Object} arg1_dossier
   * @param {Object} arg2_priors
   * @param {number} arg3_year
   *
   * @returns {number}
   */
  static computeSidsTemporalScale (arg0_reg, arg1_dossier, arg2_priors, arg3_year) {
    //Convert from parameters
    let reg = arg0_reg;
    let dossier = arg1_dossier;
    let priors = arg2_priors;
    let year = Math.trunc(Number(arg3_year));

    //Declare local instance variables
    let fao_sids = (priors.fao_panel && priors.fao_panel.small_island_regions) ? priors.fao_panel.small_island_regions[reg.name] : null;
    let gm_rec = priors.gapminder_by_iso3 ? priors.gapminder_by_iso3[reg.iso3] : null;
    let is_subnational = (reg.name === "Azores" || reg.name === "Madeira" || reg.name === "Galapagos" || reg.name === "Reunion");
    let mult_2025 = 1.0;
    let mult_2026 = 1.0;
    let panel_rec = (!is_subnational && priors.panel_by_iso3) ? priors.panel_by_iso3[reg.iso3] : null;
    let set_yr = Number(dossier.settlement_year !== undefined ? dossier.settlement_year : reg.settlement_year);

    //Guard clause
    if (year < set_yr)
      return 0.0;

    if (fao_sids && fao_sids.multipliers_2024_2026 && fao_sids.multipliers_2024_2026.grazing) {
      let mg = fao_sids.multipliers_2024_2026.grazing;
      if (Number.isFinite(mg.mult_2024_2025) && mg.mult_2024_2025 > 0.0) mult_2025 = mg.mult_2024_2025;
      if (Number.isFinite(mg.mult_2025_2026) && mg.mult_2025_2026 > 0.0) mult_2026 = mg.mult_2025_2026;
    } else if (panel_rec && panel_rec.multipliers_2024_2026 && panel_rec.multipliers_2024_2026.grazing) {
      let pg = panel_rec.multipliers_2024_2026.grazing;
      if (Number.isFinite(pg.mult_2024_2025) && pg.mult_2024_2025 > 0.0) mult_2025 = pg.mult_2024_2025;
      if (Number.isFinite(pg.mult_2025_2026) && pg.mult_2025_2026 > 0.0) mult_2026 = pg.mult_2025_2026;
    }

    if (year === 2025) return 1.0;
    if (year >= 2026) return mult_2026;

    let graz_series = (panel_rec && panel_rec.series_1961_2026 && panel_rec.series_1961_2026.grazing_km2)
      ? panel_rec.series_1961_2026.grazing_km2
      : null;
    let latest_val = null;
    let latest_yr = null;

    if (graz_series) {
      for (let y = 2024; y >= 2015; y--) {
        let v = graz_series[String(y)];
        if (Number.isFinite(v) && v > 0.0) {
          latest_val = v;
          latest_yr = y;
          break;
        }
      }
    }

    let anchor_2025 = (latest_val !== null) ? (latest_val*mult_2025) : null;
    let scale_1961 = null;

    if (anchor_2025 !== null && anchor_2025 > 0.0 && graz_series["1961"] !== undefined && graz_series["1961"] >= 0.0) {
      scale_1961 = Math.min(2.5, Math.max(0.0, graz_series["1961"]/anchor_2025));

      if (year >= 1961) {
        let val_y = graz_series[String(year)];
        if (Number.isFinite(val_y) && val_y >= 0.0) {
          //Return statement
          return Math.min(2.5, Math.max(0.0, val_y/anchor_2025));
        }
        if (year > latest_yr) {
          let t = (year - latest_yr)/(2025 - latest_yr);
          let v_latest = latest_val/anchor_2025;
          //Return statement
          return Math.min(2.5, Math.max(0.0, (1.0 - t)*v_latest + t*1.0));
        }
      }
    }

    let span_end = (scale_1961 !== null && year < 1961) ? 1961 : 2025;
    let target_end_scale = (scale_1961 !== null && year < 1961) ? scale_1961 : 1.0;
    let span = Math.max(1.0, span_end - set_yr);
    let frac = Math.min(1.0, Math.max(0.0, (year - set_yr)/span));
    let ramp = Math.pow(frac, 1.8);

    if (!is_subnational && year >= 1800 && gm_rec && gm_rec.annual_1800_2026) {
      let pop_y = Number(gm_rec.annual_1800_2026[String(year)]);
      let pop_end = Number(gm_rec.annual_1800_2026[String(span_end)]);

      if (Number.isFinite(pop_y) && Number.isFinite(pop_end) && pop_end > 0.0 && pop_y >= 0.0) {
        let pop_ratio = Math.min(2.0, Math.max(0.0, pop_y/pop_end));
        ramp = 0.6*pop_ratio + 0.4*ramp;
      }
    }

    //Return statement
    return Math.min(2.5, Math.max(0.0, target_end_scale*ramp));
  }

  /**
   * Loads the 4 Pass-1 steering spec.json files for grazing, pasture, rangeland, and conv_rangeland.
   *
   * @param {string} arg0_base_dir
   *
   * @returns {Object}
   */
  static loadSteeringSpecs (arg0_base_dir) {
    //Convert from parameters
    let base_dir = arg0_base_dir;

    //Declare local instance variables
    let ids = ["grazing", "pasture", "rangeland", "conv_rangeland"];
    let specs = {};

    for (let i = 0; i < ids.length; i++) {
      let id = ids[i];
      let spec_path = path.join(base_dir, "landuse", "steering", id, "spec.json");
      specs[id] = JSON.parse(fs.readFileSync(spec_path, "utf8"));
    }

    //Return statement
    return specs;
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

      sum_past += out_past[i];
      sum_range += out_range[i];
      sum_conv += out_conv[i];
      sum_graz += out_graz[i];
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
          if (sm.noncore_target_2025 > 0.0 && sm.denom_2025 > 0.0) {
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
        } else if (core_dist[i] <= 3.0) {
          let nn = core_nn[i];
          let d_past = LanduseHarmoniser.computeLocalCoreIntensity(out_past, hyde_maxln, y, x, nn, width, height, la_clean, true);
          let d_range = LanduseHarmoniser.computeLocalCoreIntensity(out_range, hyde_maxln, y, x, nn, width, height, la_clean, true);
          let d_conv = LanduseHarmoniser.computeLocalCoreIntensity(out_conv, hyde_maxln, y, x, nn, width, height, la_clean, true);
          let suit = (hlz === 0 || hlz === 1 || kg === 0 || kg === 30) ? 0.0 : 1.0;
          let taper = (core_dist[i] <= 1.5) ? 1.0 : 0.88;
          let scale = la*taper*suit;

          past = d_past*scale;
          range = d_range*scale;
          conv = d_conv*scale;
        } else {
          let nn = core_nn[i];
          let m_nn = hyde_maxln[nn];
          let la_nn = la_clean[nn];
          if (m_nn > 0.0 && la_nn > 0.0) {
            let d_nn_graz = Math.min(1.0, Math.max(0.0, out_graz[nn]/la_nn));
            let d_nn_past = Math.min(1.0, Math.max(0.0, out_past[nn]/la_nn));
            let decay = Math.exp(-(core_dist[i] - 3.0)/8.0);
            let suit = LanduseHarmoniser.computeClimateSuitability(hlz, kg, "grazing");
            let scale = decay*suit*la;
            let g_tot = d_nn_graz*scale;

            past = Math.min(g_tot, d_nn_past*scale);
            let graz_ext = Math.max(0.0, g_tot - past);
            conv = is_tree_hlz ? graz_ext : 0.0;
            range = is_tree_hlz ? 0.0 : graz_ext;
          }
        }

        if (!(Number.isFinite(past) && past > 0.0)) past = 0.0;
        if (!(Number.isFinite(range) && range > 0.0)) range = 0.0;
        if (!(Number.isFinite(conv) && conv > 0.0)) conv = 0.0;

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

        sum_past += out_past[i];
        sum_range += out_range[i];
        sum_conv += out_conv[i];
        sum_graz += out_graz[i];
      }
    }

    let enc_opts = { compression_level: 4, height: height, width: width };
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
    if (!this.validateDependencies(paths.base_dir, cfg))
      return { ok: false };

    let specs = this.loadSteeringSpecs(paths.base_dir);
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
    let hollinger_land_2025 = GeoGridUtils.readFloat32Bin(path.join(paths.intermediate_dir, "hollinger_land_2025.f32"));
    let hyde_maxln = GeoGridUtils.readFloat32Bin(path.join(paths.intermediate_dir, "hyde_maxln.f32"));

    let nc_la = await NetCDF4Writer.openRead(path.resolve(paths.base_dir, cfg.sources.landarea_nc_rel));
    let years_218 = Array.from(nc_la.getValue("time"), (arg0_v) => Math.trunc(Number(arg0_v)));
    nc_la.close();

    let sids_meta = await this.buildSidsPrecomp(
      cfg, priors, years,
      {
        extended_iso: extended_iso,
        hollinger_land_2025: hollinger_land_2025,
        hyde_maxln: hyde_maxln,
        pixel_sids_idx: sids_map.pixel_sids_idx,
        sids_regions: sids_map.regions,
      },
      paths
    );

    let iso_mult_lut = this.buildIsoMultLut(priors);

    let shared_payload = {
      bce_weights: priors.bce_weights,
      core_dist_sab: toSharedBuffer(core_dist_px),
      core_nn_sab: toSharedBuffer(core_nn_idx),
      ext_iso_sab: toSharedBuffer(extended_iso),
      hyde_maxln_sab: toSharedBuffer(hyde_maxln),
      hyde_years: LanduseHarmoniser.getHyde35Years(),
      iso_mult_sab: toSharedBuffer(iso_mult_lut),
      sids_idx_sab: toSharedBuffer(sids_map.pixel_sids_idx),
      sids_meta: sids_meta,
      years: years,
      years_218: years_218,
    };

    if (fs.existsSync(shard_dir))
      fs.rmSync(shard_dir, { recursive: true, force: true });
    fs.mkdirSync(shard_dir, { recursive: true });

    let grazing_ids = ["pasture", "rangeland", "conv_rangeland", "grazing"];
    for (let i = 0; i < grazing_ids.length; i++) {
      let r_dir = GeoGridUtils.resolveLandusePaths(grazing_ids[i]).rasters_dir;
      if (!fs.existsSync(r_dir))
        fs.mkdirSync(r_dir, { recursive: true });
    }

    console.log(`[C3_grazing] Dispatching ${years.length} timesteps across ${num_workers} worker threads ...`);
    let chunk_size = Math.ceil(years.length/num_workers);
    let completed = 0;
    let summaries = new Array(years.length);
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
            base_dir: paths.base_dir,
            cfg: cfg,
            shard_dir: shard_dir,
            shared: shared_payload,
            task_indices: task_indices,
            worker_id: w_idx,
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
          if (arg0_code !== 0)
            reject(new Error(`Worker ${w_idx} exited with code ${arg0_code}`));
        });
      }));
    }

    await Promise.all(worker_promises);
    await this.assembleNetCDF4Outputs(cfg, specs, years, paths, shard_dir);

    if (fs.existsSync(shard_dir))
      fs.rmSync(shard_dir, { recursive: true, force: true });

    let elapsed_s = ((Date.now() - t_start)/1000.0).toFixed(1);
    console.log(`[C3_grazing] Pass-3 Grazing Suite complete in ${elapsed_s}s.`);

    //Return statement
    return { ok: true, summaries: summaries };
  }

  /**
   * Worker-thread execution loop processing assigned contiguous timesteps.
   *
   * @returns {Promise<void>}
   */
  static async runWorker () {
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
        conv: new Float32Array(n_pixels),
        graz: new Float32Array(n_pixels),
        past: new Float32Array(n_pixels),
        range: new Float32Array(n_pixels),
      },
      cfg: cfg,
      core_dist_px: new Float32Array(sh.core_dist_sab),
      core_nn_idx: new Uint32Array(sh.core_nn_sab),
      extended_iso: new Uint16Array(sh.ext_iso_sab),
      geopng_prefixes: geopng_prefixes,
      handles: handles,
      hyde_cache: { graz: new Map(), past: new Map(), range: new Map() },
      hyde_maxln: new Float32Array(sh.hyde_maxln_sab),
      hyde_years: sh.hyde_years,
      iso_mult_lut: new Float64Array(sh.iso_mult_sab),
      n_pixels: n_pixels,
      out_conv: new Float32Array(n_pixels),
      out_graz: new Float32Array(n_pixels),
      out_past: new Float32Array(n_pixels),
      out_range: new Float32Array(n_pixels),
      pixel_sids_idx: new Int16Array(sh.sids_idx_sab),
      raster_dirs: raster_dirs,
      shard_dir: shard_dir,
      sids_meta: sh.sids_meta,
      tree_lut: this.buildHoldridgeTreeLut(),
      years_218: sh.years_218,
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

  /**
   * Validates that all required Pass-2 spatial priors, steering specs, and upstream Pass-3 NetCDFs exist.
   *
   * @param {string} arg0_base_dir
   * @param {Object} arg1_cfg
   *
   * @returns {boolean}
   */
  static validateDependencies (arg0_base_dir, arg1_cfg) {
    //Convert from parameters
    let base_dir = arg0_base_dir;
    let cfg = arg1_cfg;

    //Declare local instance variables
    let hyde_dir = path.resolve(base_dir, cfg.sources.hyde35_dir_rel);
    let required = [
      path.join(base_dir, "exports", "landarea.nc"),
      path.join(base_dir, "exports", "uopp.nc"),
      path.join(base_dir, "exports", "cropland.nc"),
      path.resolve(base_dir, cfg.sources.holdridge_nc_rel),
      path.resolve(base_dir, cfg.sources.koeppen_nc_rel),
      path.join(hyde_dir, "grazing_land.nc"),
      path.join(hyde_dir, "pasture.nc"),
      path.join(hyde_dir, "rangeland.nc"),
      path.join(base_dir, "landuse", "2.intermediates", "core_dist_px.f32"),
      path.join(base_dir, "landuse", "2.intermediates", "core_nn_idx.u32"),
      path.join(base_dir, "landuse", "2.intermediates", "extended_iso.u16"),
      path.join(base_dir, "landuse", "2.intermediates", "hollinger_land_2025.f32"),
      path.join(base_dir, "landuse", "2.intermediates", "hyde_maxln.f32"),
    ];
    let ok = true;

    for (let i = 0; i < required.length; i++) {
      if (!fs.existsSync(required[i])) {
        console.error(`[C3_grazing] Missing required upstream dependency: ${required[i]}`);
        ok = false;
      }
    }

    //Return statement
    return ok;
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
