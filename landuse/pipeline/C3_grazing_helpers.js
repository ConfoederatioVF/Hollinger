"use strict";

let fs = require("node:fs");
let path = require("node:path");

let LanduseHarmoniser = require("../../core/LanduseHarmoniser");
let NetCDF4Writer = require("../../core/NetCDF4Writer");

/**
 * Helper utilities for the Pass-3 Grazing suite
 * (grazing, pasture, rangeland, conv_rangeland).
 */
class C3_GrazingHelpers {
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
   * Builds a 65536-entry Float32Array lookup table of 2025->2026 grazing multipliers indexed by numeric ISO ID,
   * clamped to [0.95, 1.05] to prevent artificial border discontinuities in 2026.
   *
   * @param {Object} arg0_priors
   *
   * @returns {Float32Array}
   */
  static buildIsoMultLut (arg0_priors) {
    //Convert from parameters
    let priors = arg0_priors;

    //Declare local instance variables
    let keys = Object.keys(priors.mult_by_iso_num || {});
    let lut = new Float32Array(65536);

    lut.fill(1.0);

    for (let i = 0; i < keys.length; i++) {
      let iso_id = Math.trunc(Number(keys[i]));
      let entry = priors.mult_by_iso_num[keys[i]];
      let mult = (entry && entry.grazing && Number.isFinite(entry.grazing.mult_2025_2026))
        ? entry.grazing.mult_2025_2026
        : 1.0;

      if (iso_id > 0 && iso_id < lut.length && mult >= 0.0)
        lut[iso_id] = Math.min(1.05, Math.max(0.95, mult));
    }

    //Return statement
    return lut;
  }

  /**
   * Builds a flat list of pixel indices belonging to each SIDS region along with a boolean
   * flag indicating whether that region has any modern GHSL inhabited pixels (pop >= 1.0).
   *
   * @param {Int16Array} arg0_pixel_sids_idx
   * @param {Uint16Array} arg1_ext_iso
   * @param {Array<Object>} arg2_sids_meta
   * @param {Float32Array} arg3_la_2025
   * @param {Float32Array} arg4_ghsl_pop_2025
   *
   * @returns {{ all_pixels: Int32Array, has_inhabited: Uint8Array, region_indices: Int16Array }}
   */
  static buildSidsPixelIndexList (arg0_pixel_sids_idx, arg1_ext_iso, arg2_sids_meta, arg3_la_2025, arg4_ghsl_pop_2025) {
    //Convert from parameters
    let pixel_sids_idx = arg0_pixel_sids_idx;
    let ext_iso = arg1_ext_iso;
    let sids_meta = arg2_sids_meta;
    let la_2025 = arg3_la_2025;
    let ghsl25 = arg4_ghsl_pop_2025;

    //Declare local instance variables
    let has_inhabited = new Uint8Array(sids_meta.length);
    let px_arr = [];
    let reg_arr = [];

    for (let i = 0; i < pixel_sids_idx.length; i++) {
      let s_idx = pixel_sids_idx[i];
      if (s_idx < 0 || ext_iso[i] !== sids_meta[s_idx].iso_num) continue;
      px_arr.push(i);
      reg_arr.push(s_idx);
      if (la_2025[i] > 0.0 && ghsl25 && ghsl25[i] >= 1.0)
        has_inhabited[s_idx] = 1;
    }

    //Return statement
    return {
      all_pixels: Int32Array.from(px_arr),
      has_inhabited: has_inhabited,
      region_indices: Int16Array.from(reg_arr),
    };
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
    let ghsl25 = st.ghsl_pop_2025 || null;
    let has_inhabited = new Uint8Array(regions.length);
    let hyde_core_sum = new Float64Array(regions.length);
    let noncore_la_sum = new Float64Array(regions.length);
    let noncore_w_sum = new Float64Array(regions.length);

    if (ghsl25) {
      for (let i = 0; i < n_pixels; i++) {
        let sid = st.pixel_sids_idx[i];
        if (sid >= 0 && st.extended_iso[i] === regions[sid].iso_num && st.hollinger_land_2025[i] > 0.0 && ghsl25[i] >= 1.0)
          has_inhabited[sid] = 1;
      }
    }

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
        if (la25 > 0.0 && (has_inhabited[sid] === 0 || !ghsl25 || ghsl25[i] >= 1.0)) {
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
        denom_2025: denom_2025, has_inhabited: has_inhabited[i] === 1, iso_num: Number(reg.iso_num), name: reg.name,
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
    if (year < set_yr) return 0.0;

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
      path.join(hyde_dir, "population_density.nc"),
      path.join(base_dir, "landuse", "2.intermediates", "core_dist_px.f32"),
      path.join(base_dir, "landuse", "2.intermediates", "core_nn_idx.u32"),
      path.join(base_dir, "landuse", "2.intermediates", "elev_5m.f32"),
      path.join(base_dir, "landuse", "2.intermediates", "extended_iso.u16"),
      path.join(base_dir, "landuse", "2.intermediates", "hollinger_land_2025.f32"),
      path.join(base_dir, "landuse", "2.intermediates", "hyde_maxln.f32"),
      path.join(base_dir, "landuse", "2.intermediates", "slope_5m.f32"),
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

module.exports = C3_GrazingHelpers;
