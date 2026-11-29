"use strict";

let fs = require("node:fs");
let path = require("node:path");

let GeoGridUtils = require("../../core/GeoGridUtils");
let LanduseHarmoniser = require("../../core/LanduseHarmoniser");

/**
 * Helper utilities and pixel-level harmonisation kernel for the Pass-3 Cropland suite
 * (ir_rice, rf_rice, ir_norice, rf_norice, tot_rice, tot_irri, tot_rainfed, cropland).
 */
class C2_CroplandHelpers {
  /**
   * Builds 65536-entry Float32Array country multiplier lookup tables for 2026 AD projection.
   * Combines faostat_wdi_growth_multipliers.json and subnational_irrigation_rice_sids.json.
   *
   * @param {Object} arg0_priors
   *
   * @returns {{ mapped_countries: number, mult_crop: Float32Array, mult_irri: Float32Array, mult_rice: Float32Array }}
   */
  static buildCountryMultipliers2026 (arg0_priors) {
    //Convert from parameters
    let priors = arg0_priors;

    //Declare local instance variables
    let all_cal = (priors.subnat && priors.subnat.all_countries_calibration) ? priors.subnat.all_countries_calibration : {};
    let mapped_countries = 0;
    let mult_by_iso = priors.mult_by_iso_num ? priors.mult_by_iso_num : {};
    let mult_crop = new Float32Array(65536);
    let mult_irri = new Float32Array(65536);
    let mult_rice = new Float32Array(65536);
    let seen_ids = new Set();

    mult_crop.fill(1.0);
    mult_irri.fill(1.0);
    mult_rice.fill(1.0);

    let iso_keys = Object.keys(mult_by_iso);
    for (let i = 0; i < iso_keys.length; i++)
      seen_ids.add(Number(iso_keys[i]));
    let cal_keys = Object.keys(all_cal);
    for (let i = 0; i < cal_keys.length; i++)
      seen_ids.add(Number(cal_keys[i]));

    let id_list = Array.from(seen_ids);
    for (let i = 0; i < id_list.length; i++) {
      let iso_num = id_list[i];
      if (!Number.isInteger(iso_num) || iso_num <= 0 || iso_num >= 65536) continue;

      let cal_rec = all_cal[String(iso_num)] || null;
      let g_rec = mult_by_iso[iso_num] || {};
      let c_crop = (cal_rec && Number.isFinite(cal_rec.trend_2026_cropland_factor) && cal_rec.trend_2026_cropland_factor > 0.0)
        ? cal_rec.trend_2026_cropland_factor : null;
      let c_irri = (cal_rec && Number.isFinite(cal_rec.trend_2026_irri_factor) && cal_rec.trend_2026_irri_factor > 0.0)
        ? cal_rec.trend_2026_irri_factor : null;
      let g_crop = (g_rec.cropland && Number.isFinite(g_rec.cropland.mult_2025_2026) && g_rec.cropland.mult_2025_2026 > 0.0)
        ? g_rec.cropland.mult_2025_2026 : null;
      let g_irri = (g_rec.tot_irri && Number.isFinite(g_rec.tot_irri.mult_2025_2026) && g_rec.tot_irri.mult_2025_2026 > 0.0)
        ? g_rec.tot_irri.mult_2025_2026 : null;
      let g_irri_sig = Boolean(g_rec.tot_irri && g_rec.tot_irri.has_signal);
      let g_rice = (g_rec.tot_rice && Number.isFinite(g_rec.tot_rice.mult_2025_2026) && g_rec.tot_rice.mult_2025_2026 > 0.0)
        ? g_rec.tot_rice.mult_2025_2026 : null;
      let g_rice_sig = Boolean(g_rec.tot_rice && g_rec.tot_rice.has_signal);

      let m_crop = 1.0;
      if (g_crop !== null && c_crop !== null)
        m_crop = 0.5*g_crop + 0.5*c_crop;
      else if (g_crop !== null)
        m_crop = g_crop;
      else if (c_crop !== null)
        m_crop = c_crop;

      let m_irri = m_crop;
      if (g_irri_sig && g_irri !== null && c_irri !== null)
        m_irri = 0.5*g_irri + 0.5*c_irri;
      else if (c_irri !== null)
        m_irri = c_irri;
      else if (g_irri !== null)
        m_irri = g_irri;

      let m_rice = m_crop;
      if (g_rice_sig && g_rice !== null)
        m_rice = g_rice;
      else if (g_rice !== null && Math.abs(g_rice - 1.0) > 1e-6)
        m_rice = g_rice;

      mult_crop[iso_num] = Math.min(1.05, Math.max(0.95, m_crop));
      mult_irri[iso_num] = Math.min(1.05, Math.max(0.95, m_irri));
      mult_rice[iso_num] = Math.min(1.05, Math.max(0.95, m_rice));
      mapped_countries++;
    }

    //Return statement
    return {
      mapped_countries: mapped_countries,
      mult_crop: mult_crop,
      mult_irri: mult_irri,
      mult_rice: mult_rice,
    };
  }

  /**
   * Precomputes cropland trajectories and 4-leaf partitions across all 219 timesteps for all 25 SIDS regions.
   *
   * @param {Object} arg0_cfg
   * @param {Object} arg1_priors
   * @param {Array<number>} arg2_years
   *
   * @returns {{ region_meta: Array<Object>, targets_by_year_idx: Array<Float64Array> }}
   */
  static buildSidsCroplandSeries (arg0_cfg, arg1_priors, arg2_years) {
    //Convert from parameters
    let cfg = arg0_cfg;
    let priors = arg1_priors;
    let years = arg2_years;

    //Declare local instance variables
    let gapminder_map = priors.gapminder_by_iso3 || {};
    let panel_countries = (priors.fao_panel && priors.fao_panel.countries) ? priors.fao_panel.countries : {};
    let panel_sids = (priors.fao_panel && priors.fao_panel.small_island_regions) ? priors.fao_panel.small_island_regions : {};
    let region_meta = [];
    let regions = cfg.small_island_regions || [];
    let sids_by_name = priors.sids_by_name || {};
    let subnat_shared_iso3 = new Set(["ECU", "PRT"]);
    let targets_by_year_idx = [];

    for (let t = 0; t < years.length; t++)
      targets_by_year_idx.push(new Float64Array(regions.length));

    for (let r = 0; r < regions.length; r++) {
      let reg = regions[r];
      let dossier = sids_by_name[reg.name] || {};
      let base_2025 = Number.isFinite(dossier.estimated_2025_cropland_km2) ? Math.max(0.0, dossier.estimated_2025_cropland_km2) : 0.0;
      let country_rec = panel_countries[reg.iso3] || null;
      let fao_crop = (country_rec && country_rec.series_1961_2026 && country_rec.series_1961_2026.cropland_km2)
        ? country_rec.series_1961_2026.cropland_km2 : null;
      let gap_rec = (gapminder_map[reg.iso3] && gapminder_map[reg.iso3].annual_1800_2026)
        ? gapminder_map[reg.iso3].annual_1800_2026 : null;
      let ir_rice_of_rice = Number.isFinite(dossier.ir_rice_share_of_rice) ? Math.min(1.0, Math.max(0.0, dossier.ir_rice_share_of_rice)) : 0.0;
      let ir_rice_share = 0.0;
      let ir_norice_share = 0.0;
      let irri_share = Number.isFinite(dossier.irrigated_share_of_cropland) ? Math.min(1.0, Math.max(0.0, dossier.irrigated_share_of_cropland)) : 0.0;
      let rf_norice_share = 0.0;
      let rf_rice_share = 0.0;
      let rice_share = Number.isFinite(dossier.rice_share_of_cropland) ? Math.min(1.0, Math.max(0.0, dossier.rice_share_of_cropland)) : 0.0;
      let settlement_year = (dossier.settlement_year !== undefined) ? dossier.settlement_year : reg.settlement_year;

      ir_rice_share = Math.min(irri_share, rice_share*ir_rice_of_rice);
      ir_norice_share = Math.max(0.0, irri_share - ir_rice_share);
      rf_rice_share = Math.max(0.0, rice_share - ir_rice_share);
      rf_norice_share = Math.max(0.0, 1.0 - ir_rice_share - rf_rice_share - ir_norice_share);

      let sids_panel_rec = panel_sids[reg.name] || null;
      let mult_2026 = 1.0;
      if (
        sids_panel_rec &&
        sids_panel_rec.multipliers_2024_2026 &&
        sids_panel_rec.multipliers_2024_2026.cropland &&
        Number.isFinite(sids_panel_rec.multipliers_2024_2026.cropland.mult_2025_2026)
      ) {
        mult_2026 = Math.min(1.05, Math.max(0.95, sids_panel_rec.multipliers_2024_2026.cropland.mult_2025_2026));
      }

      let use_fao_series = Boolean(fao_crop && !subnat_shared_iso3.has(reg.iso3));
      let fao_2025 = use_fao_series ? this.lookupSeriesValue(fao_crop, 2025) : null;
      if (use_fao_series && (fao_2025 === null || fao_2025 <= 0.0))
        fao_2025 = this.lookupSeriesValue(fao_crop, 2024);

      let pop_1961 = gap_rec ? this.lookupSeriesValue(gap_rec, 1961) : null;
      let pop_1800 = gap_rec ? this.lookupSeriesValue(gap_rec, 1800) : null;
      let pop_2025 = gap_rec ? this.lookupSeriesValue(gap_rec, 2025) : null;

      let scale_1961 = 0.55;
      if (use_fao_series && fao_2025 !== null && fao_2025 > 0.0) {
        let fao_1961 = this.lookupSeriesValue(fao_crop, 1961);
        if (fao_1961 !== null && fao_1961 > 0.0)
          scale_1961 = Math.min(3.5, Math.max(0.05, fao_1961/fao_2025));
      } else if (pop_1961 !== null && pop_2025 !== null && pop_2025 > 0.0) {
        scale_1961 = Math.min(2.0, Math.max(0.05, pop_1961/pop_2025));
      }

      let scale_1800 = 0.15*scale_1961;
      if (pop_1800 !== null && pop_1961 !== null && pop_1961 > 0.0)
        scale_1800 = Math.min(scale_1961*1.5, Math.max(0.01, scale_1961*(pop_1800/pop_1961)));

      region_meta.push({
        base_2025: base_2025,
        ir_norice_share: ir_norice_share,
        ir_rice_share: ir_rice_share,
        iso3: reg.iso3,
        iso_num: Number(reg.iso_num),
        name: reg.name,
        rf_norice_share: rf_norice_share,
        rf_rice_share: rf_rice_share,
        settlement_year: settlement_year,
      });

      for (let t = 0; t < years.length; t++) {
        let yr = years[t];
        let val = 0.0;

        if (yr >= settlement_year && base_2025 > 0.0) {
          if (yr >= 2026) {
            val = base_2025*mult_2026;
          } else if (yr === 2025) {
            val = base_2025;
          } else if (yr >= 1961) {
            if (use_fao_series && fao_2025 !== null && fao_2025 > 0.0) {
              let fv = this.lookupSeriesValue(fao_crop, yr);
              let ratio = (fv !== null && fv >= 0.0) ? (fv/fao_2025) : 1.0;
              val = base_2025*Math.min(4.0, Math.max(0.0, ratio));
            } else if (pop_2025 !== null && pop_2025 > 0.0) {
              let pv = this.lookupSeriesValue(gap_rec, yr);
              let ratio = (pv !== null && pv > 0.0) ? (pv/pop_2025) : 1.0;
              val = base_2025*Math.min(2.5, Math.max(0.02, ratio));
            } else {
              let frac = (yr - 1961)/(2025 - 1961);
              val = base_2025*(scale_1961 + frac*(1.0 - scale_1961));
            }
          } else if (yr >= 1800) {
            if (pop_1961 !== null && pop_1961 > 0.0) {
              let pv = this.lookupSeriesValue(gap_rec, yr);
              let ratio = (pv !== null && pv > 0.0) ? (pv/pop_1961) : 0.25;
              val = base_2025*scale_1961*Math.min(2.0, Math.max(0.01, ratio));
            } else {
              let frac = (yr - 1800)/(1961 - 1800);
              val = base_2025*(scale_1800 + frac*(scale_1961 - scale_1800));
            }
            if (settlement_year > 1800) {
              let ramp_span = Math.min(30.0, Math.max(1.0, 1961 - settlement_year));
              let ramp = Math.min(1.0, Math.max(0.0, (yr - settlement_year + 1.0)/ramp_span));
              val *= ramp;
            }
          } else {
            let span = Math.max(1.0, 1800 - settlement_year);
            let frac = Math.min(1.0, Math.max(0.0, (yr - settlement_year)/span));
            let anchor_1800 = base_2025*scale_1800;
            val = anchor_1800*Math.pow(frac, 1.35);
            if (yr === settlement_year) val = Math.max(val, anchor_1800*0.02);
          }
        }

        targets_by_year_idx[t][r] = Math.max(0.0, val);
      }
    }

    //Return statement
    return {
      region_meta: region_meta,
      targets_by_year_idx: targets_by_year_idx,
    };
  }

  /**
   * Loads the 8 formalised Cropland-family steering spec.json files and matches them with landuse_config.json5.
   *
   * @param {string} arg0_base_dir
   * @param {Object} arg1_cfg
   *
   * @returns {{ cfg_by_id: Object, indicator_order: Array<string>, specs_by_id: Object }}
   */
  static loadCroplandSpecs (arg0_base_dir, arg1_cfg) {
    //Convert from parameters
    let base_dir = arg0_base_dir;
    let cfg = arg1_cfg;

    //Declare local instance variables
    let cfg_by_id = {};
    let indicator_order = ["ir_rice", "rf_rice", "ir_norice", "rf_norice", "tot_rice", "tot_irri", "tot_rainfed", "cropland"];
    let specs_by_id = {};

    for (let i = 0; i < cfg.indicators.length; i++) {
      let item = cfg.indicators[i];
      cfg_by_id[item.id] = item;
    }

    for (let i = 0; i < indicator_order.length; i++) {
      let id = indicator_order[i];
      let spec_path = path.join(base_dir, "landuse", "steering", id, "spec.json");
      if (!fs.existsSync(spec_path)) {
        console.error(`[C2_cropland] Missing steering spec: ${spec_path}`);
      } else {
        specs_by_id[id] = JSON.parse(fs.readFileSync(spec_path, "utf8"));
      }
    }

    //Return statement
    return {
      cfg_by_id: cfg_by_id,
      indicator_order: indicator_order,
      specs_by_id: specs_by_id,
    };
  }

  /**
   * Looks up a numeric year key from a sparse or annual object series, interpolating linearly if needed.
   *
   * @param {Object|null} arg0_series
   * @param {number} arg1_year
   *
   * @returns {number|null}
   */
  static lookupSeriesValue (arg0_series, arg1_year) {
    //Convert from parameters
    let series = arg0_series;
    let year = Math.trunc(Number(arg1_year));

    //Guard clause
    if (!series) return null;

    //Declare local instance variables
    let direct = series[String(year)];
    if (direct !== undefined && direct !== null && Number.isFinite(Number(direct)))
      return Number(direct);

    let keys = Object.keys(series)
      .map((arg0_k) => Number(arg0_k))
      .filter((arg0_y) => Number.isFinite(arg0_y) && series[String(arg0_y)] !== null && Number.isFinite(Number(series[String(arg0_y)])))
      .sort((arg0_a, arg1_b) => arg0_a - arg1_b);

    if (keys.length === 0) return null;
    if (year <= keys[0]) return Number(series[String(keys[0])]);
    if (year >= keys[keys.length - 1]) return Number(series[String(keys[keys.length - 1])]);

    for (let i = 0; i < keys.length - 1; i++) {
      let y0 = keys[i];
      let y1 = keys[i + 1];
      if (year >= y0 && year <= y1) {
        let t = (y1 > y0) ? (year - y0)/(y1 - y0) : 0.0;
        let v0 = Number(series[String(y0)]);
        let v1 = Number(series[String(y1)]);
        //Return statement
        return v0 + t*(v1 - v0);
      }
    }

    //Return statement
    return null;
  }

  /**
   * Processes a single Hollinger timestep across all 8 Cropland indicators (4 atomic leaves + 4 derived aggregates),
   * enforcing dynamic land_area - uopp budget caps, SIDS reconstruction, marginal coastline continuity, paleo-shelf
   * exponential decay, and exact float32 accounting identities.
   *
   * @param {Object} arg0_ctx
   *
   * @returns {Promise<Object>}
   */
  static async processTimestepSlice (arg0_ctx) {
    //Convert from parameters
    let ctx = arg0_ctx;

    //Declare local instance variables
    let bce_weights = ctx.bce_weights;
    let core_dist = ctx.core_dist;
    let core_nn = ctx.core_nn;
    let ext_iso = ctx.ext_iso;
    let height = ctx.height;
    let hyde_maxln = ctx.hyde_maxln;
    let hyde_years = ctx.hyde_years;
    let indicator_meta = ctx.indicator_meta;
    let la_2025 = ctx.la_2025;
    let mult_crop = ctx.mult_crop;
    let mult_irri = ctx.mult_irri;
    let mult_rice = ctx.mult_rice;
    let num_sids = ctx.sids_meta.length;
    let out_ir_norice = ctx.buf_ir_norice;
    let out_ir_rice = ctx.buf_ir_rice;
    let out_rf_norice = ctx.buf_rf_norice;
    let out_rf_rice = ctx.buf_rf_rice;
    let pixel_sids_idx = ctx.pixel_sids_idx;
    let scratch = ctx.buf_scratch;
    let shard_dir = ctx.shard_dir;
    let sids_meta = ctx.sids_meta;
    let slope = ctx.slope;
    let t_idx = ctx.t_idx;
    let total_px = ctx.width*height;
    let width = ctx.width;
    let year = ctx.year;
    let years_218 = ctx.years_218;

    let time_entry = LanduseHarmoniser.buildHydeTimeMapEntry(year, hyde_years, bce_weights);
    let lc_idx = LanduseHarmoniser.getLandClimateIndex(year, years_218);

    let hyde_ir_rice = LanduseHarmoniser.readHydeSliceClean(ctx.nc_ir_rice, "irrigated_rice", time_entry);
    let hyde_rf_rice = LanduseHarmoniser.readHydeSliceClean(ctx.nc_rf_rice, "rainfed_rice", time_entry);
    let hyde_ir_norice = LanduseHarmoniser.readHydeSliceClean(ctx.nc_ir_norice, "irrigated_not_rice", time_entry);
    let hyde_rf_norice = LanduseHarmoniser.readHydeSliceClean(ctx.nc_rf_norice, "rainfed_not_rice", time_entry);

    let raw_la = ctx.nc_landarea.getSlice("land_area", [[lc_idx, lc_idx + 1], [0, height], [0, width]]);
    let raw_uopp = ctx.nc_uopp.getSlice("uopp", [[t_idx, t_idx + 1], [0, height], [0, width]]);
    let hlz = ctx.nc_hlz.getSlice("holdridge_lifezones", [[lc_idx, lc_idx + 1], [0, height], [0, width]]);
    let kg = ctx.nc_kg.getSlice("koeppen_geiger", [[lc_idx, lc_idx + 1], [0, height], [0, width]]);
    let la_clean = new Float32Array(total_px);

    for (let i = 0; i < total_px; i++)
      la_clean[i] = (Number.isFinite(raw_la[i]) && raw_la[i] > 0.0) ? raw_la[i] : 0.0;

    //For 2026 AD, scale HYDE 2025 core leaves by country multipliers so core and 5x5 marginal neighbours align seamlessly
    if (time_entry.is_2026) {
      for (let i = 0; i < total_px; i++) {
        if (hyde_maxln[i] <= 0.0) continue;
        let iso = ext_iso[i];
        let mc = mult_crop[iso];
        let mi = mult_irri[iso];
        let mr = mult_rice[iso];
        let mir = 0.5*(mi + mr);

        if (hyde_ir_rice[i] > 0.0) hyde_ir_rice[i] *= mir;
        if (hyde_rf_rice[i] > 0.0) hyde_rf_rice[i] *= mr;
        if (hyde_ir_norice[i] > 0.0) hyde_ir_norice[i] *= mi;
        if (hyde_rf_norice[i] > 0.0) hyde_rf_norice[i] *= mc;
      }
    }

    let sids_core_crop_sum = new Float64Array(num_sids);
    let sids_core_la_sum = new Float64Array(num_sids);
    let sids_gap_avail = [];
    let sids_gap_la_sum = new Float64Array(num_sids);
    let sids_gap_pixels = [];
    let sids_gap_weights = [];
    for (let r = 0; r < num_sids; r++) {
      sids_gap_avail.push([]);
      sids_gap_pixels.push([]);
      sids_gap_weights.push([]);
    }

    //Pass 1A: Core HYDE pixels (clamped to avail) and zeroing invalid/pre-settlement cells
    for (let i = 0; i < la_clean.length; i++) {
      let la = la_clean[i];
      if (la <= 0.0) {
        out_ir_rice[i] = 0.0;
        out_rf_rice[i] = 0.0;
        out_ir_norice[i] = 0.0;
        out_rf_norice[i] = 0.0;
        continue;
      }

      let u = (Number.isFinite(raw_uopp[i]) && raw_uopp[i] > 0.0) ? raw_uopp[i] : 0.0;
      let avail = Math.max(0.0, la - u);
      if (avail <= 0.0) {
        out_ir_rice[i] = 0.0;
        out_rf_rice[i] = 0.0;
        out_ir_norice[i] = 0.0;
        out_rf_norice[i] = 0.0;
        continue;
      }

      let s_idx = pixel_sids_idx[i];
      let is_sids_match = (s_idx >= 0 && ext_iso[i] === sids_meta[s_idx].iso_num);
      if (is_sids_match && year < sids_meta[s_idx].settlement_year) {
        out_ir_rice[i] = 0.0;
        out_rf_rice[i] = 0.0;
        out_ir_norice[i] = 0.0;
        out_rf_norice[i] = 0.0;
        continue;
      }

      if (hyde_maxln[i] <= 0.0) continue;

      let v0 = hyde_ir_rice[i];
      let v1 = hyde_rf_rice[i];
      let v2 = hyde_ir_norice[i];
      let v3 = hyde_rf_norice[i];
      let s4 = v0 + v1 + v2 + v3;

      if (s4 > avail) {
        let cap_ratio = avail/s4;
        v0 *= cap_ratio;
        v1 *= cap_ratio;
        v2 *= cap_ratio;
        v3 *= cap_ratio;
      }

      out_ir_rice[i] = v0;
      out_rf_rice[i] = v1;
      out_ir_norice[i] = v2;
      out_rf_norice[i] = v3;

      if (is_sids_match) {
        let s4_clamped = v0 + v1 + v2 + v3;
        sids_core_crop_sum[s_idx] += s4_clamped;
        sids_core_la_sum[s_idx] += la;
        if (s4_clamped <= 0.0) {
          let cs = LanduseHarmoniser.computeClimateSuitability(Math.trunc(hlz[i]), Math.trunc(kg[i]), "crop");
          if (cs > 0.0) {
            let slp = Number.isFinite(slope[i]) ? Math.max(0.0, slope[i]) : 0.0;
            let flatness = 1.0/(1.0 + slp/5.0);
            let w = flatness*cs*avail;
            if (w > 0.0) {
              sids_gap_pixels[s_idx].push(i);
              sids_gap_weights[s_idx].push(w);
              sids_gap_avail[s_idx].push(avail);
            }
          }
        }
      }
    }

    //Pass 1B: Marginal coastline (from capped Pass-1A core outputs), paleo shelf, remote island, and SIDS gap pixels
    for (let r = 0; r < height; r++) {
      let row_off = r*width;

      for (let c = 0; c < width; c++) {
        let i = row_off + c;
        let la = la_clean[i];
        if (la <= 0.0 || hyde_maxln[i] > 0.0) continue;

        let u = (Number.isFinite(raw_uopp[i]) && raw_uopp[i] > 0.0) ? raw_uopp[i] : 0.0;
        let avail = Math.max(0.0, la - u);
        if (avail <= 0.0) continue;

        let s_idx = pixel_sids_idx[i];
        let is_sids_match = (s_idx >= 0 && ext_iso[i] === sids_meta[s_idx].iso_num);
        if (is_sids_match && year < sids_meta[s_idx].settlement_year) continue;

        if (is_sids_match) {
          out_ir_rice[i] = 0.0;
          out_rf_rice[i] = 0.0;
          out_ir_norice[i] = 0.0;
          out_rf_norice[i] = 0.0;
          sids_gap_la_sum[s_idx] += la;

          let cs = LanduseHarmoniser.computeClimateSuitability(Math.trunc(hlz[i]), Math.trunc(kg[i]), "crop");
          if (cs > 0.0) {
            let eff_avail = avail;
            if (core_dist[i] > 0.0 && core_dist[i] <= 3.0) {
              let nn = core_nn[i];
              let la_nn = la_clean[nn];
              if (la_nn > 0.0) {
                let meta_s = sids_meta[s_idx];
                let dc0 = out_ir_rice[nn]/la_nn;
                let dc1 = out_rf_rice[nn]/la_nn;
                let dc2 = out_ir_norice[nn]/la_nn;
                let dc3 = out_rf_norice[nn]/la_nn;
                let max_d = Math.max(0.18, Math.min(0.85, 3.5*(dc0 + dc1 + dc2 + dc3)));
                if (meta_s.ir_rice_share > 0.0) max_d = Math.min(max_d, Math.max(0.18, 3.5*dc0)/meta_s.ir_rice_share);
                if (meta_s.rf_rice_share > 0.0) max_d = Math.min(max_d, Math.max(0.18, 3.5*dc1)/meta_s.rf_rice_share);
                if (meta_s.ir_norice_share > 0.0) max_d = Math.min(max_d, Math.max(0.18, 3.5*dc2)/meta_s.ir_norice_share);
                if (meta_s.rf_norice_share > 0.0) max_d = Math.min(max_d, Math.max(0.18, 3.5*dc3)/meta_s.rf_norice_share);
                eff_avail = Math.min(avail, max_d*la);
              }
            }
            let slp = Number.isFinite(slope[i]) ? Math.max(0.0, slope[i]) : 0.0;
            let flatness = 1.0/(1.0 + slp/5.0);
            let w = flatness*cs*eff_avail;
            if (w > 0.0) {
              sids_gap_pixels[s_idx].push(i);
              sids_gap_weights[s_idx].push(w);
              sids_gap_avail[s_idx].push(eff_avail);
            }
          }
        } else {
          let d_px = core_dist[i];
          let hlz_c = Math.trunc(hlz[i]);
          let kg_c = Math.trunc(kg[i]);
          let ice_free = (hlz_c === 0 || hlz_c === 1 || kg_c === 0 || kg_c === 30) ? 0.0 : 1.0;
          let cs = (d_px <= 3.0)
            ? ice_free
            : LanduseHarmoniser.computeClimateSuitability(hlz_c, kg_c, "crop");

          if (cs <= 0.0) {
            out_ir_rice[i] = 0.0;
            out_rf_rice[i] = 0.0;
            out_ir_norice[i] = 0.0;
            out_rf_norice[i] = 0.0;
            continue;
          }

          let nn = core_nn[i];
          let v0 = 0.0;
          let v1 = 0.0;
          let v2 = 0.0;
          let v3 = 0.0;

          if (d_px <= 3.0) {
            let taper = (d_px <= 1.5) ? 1.0 : 0.88;
            let scale_m = la*taper*cs;

            v0 = LanduseHarmoniser.computeLocalCoreIntensity(out_ir_rice, hyde_maxln, r, c, nn, width, height, la_clean, true)*scale_m;
            v1 = LanduseHarmoniser.computeLocalCoreIntensity(out_rf_rice, hyde_maxln, r, c, nn, width, height, la_clean, true)*scale_m;
            v2 = LanduseHarmoniser.computeLocalCoreIntensity(out_ir_norice, hyde_maxln, r, c, nn, width, height, la_clean, true)*scale_m;
            v3 = LanduseHarmoniser.computeLocalCoreIntensity(out_rf_norice, hyde_maxln, r, c, nn, width, height, la_clean, true)*scale_m;
          } else {
            let nn_m = hyde_maxln[nn];
            let la_nn = la_clean[nn];
            if (nn_m > 0.0 && la_nn > 0.0) {
              let decay = Math.exp(-(d_px - 3.0)/8.0);
              let factor = decay*cs*la;
              v0 = Math.min(1.0, Math.max(0.0, out_ir_rice[nn]/la_nn))*factor;
              v1 = Math.min(1.0, Math.max(0.0, out_rf_rice[nn]/la_nn))*factor;
              v2 = Math.min(1.0, Math.max(0.0, out_ir_norice[nn]/la_nn))*factor;
              v3 = Math.min(1.0, Math.max(0.0, out_rf_norice[nn]/la_nn))*factor;
            }
          }

          let s4 = v0 + v1 + v2 + v3;
          if (s4 > avail) {
            let cap_ratio = avail/s4;
            v0 *= cap_ratio;
            v1 *= cap_ratio;
            v2 *= cap_ratio;
            v3 *= cap_ratio;
          }

          out_ir_rice[i] = v0;
          out_rf_rice[i] = v1;
          out_ir_norice[i] = v2;
          out_rf_norice[i] = v3;
        }
      }
    }

    //Pass 2: Water-filling SIDS gap-fill allocation across valid non-HYDE island pixels
    for (let r = 0; r < num_sids; r++) {
      let meta = sids_meta[r];
      if (year < meta.settlement_year) continue;

      let px_list = sids_gap_pixels[r];
      if (px_list.length === 0) continue;

      let target_total = ctx.sids_targets[r];
      let residual = Math.max(0.0, target_total - sids_core_crop_sum[r]);
      if (sids_core_crop_sum[r] > 0.0 && sids_core_la_sum[r] > 0.0 && (sids_core_la_sum[r] + sids_gap_la_sum[r]) > 0.0) {
        let nc_share = sids_gap_la_sum[r]/(sids_core_la_sum[r] + sids_gap_la_sum[r]);
        residual = Math.min(residual, target_total*nc_share);
      }
      if (residual <= 0.0) continue;

      let avail_list = sids_gap_avail[r];
      let w_list = sids_gap_weights[r];
      let alloc = new Float64Array(px_list.length);
      let remaining = residual;

      for (let pass = 0; pass < 5 && remaining > 1e-6; pass++) {
        let active_w = 0.0;
        for (let k = 0; k < px_list.length; k++) {
          if (alloc[k] < avail_list[k] - 1e-7)
            active_w += w_list[k];
        }
        if (active_w <= 0.0) break;

        let overflow = 0.0;
        for (let k = 0; k < px_list.length; k++) {
          let headroom = avail_list[k] - alloc[k];
          if (headroom <= 1e-7) continue;
          let add = remaining*(w_list[k]/active_w);
          if (add > headroom) {
            alloc[k] = avail_list[k];
            overflow += add - headroom;
          } else {
            alloc[k] += add;
          }
        }
        remaining = overflow;
      }

      for (let k = 0; k < px_list.length; k++) {
        let idx = px_list[k];
        let c_val = Math.min(avail_list[k], alloc[k]);
        out_ir_rice[idx] = c_val*meta.ir_rice_share;
        out_rf_rice[idx] = c_val*meta.rf_rice_share;
        out_ir_norice[idx] = c_val*meta.ir_norice_share;
        out_rf_norice[idx] = c_val*meta.rf_norice_share;
      }
    }

    //Pass 3: Export all 8 indicators (GeoPNG + temporary .f32 shard) with bit-for-bit accounting identities
    let sums = {
      cropland: 0.0,
      ir_norice: 0.0,
      ir_rice: 0.0,
      max_identity_err_km2: 0.0,
      rf_norice: 0.0,
      rf_rice: 0.0,
      tot_irri: 0.0,
      tot_rainfed: 0.0,
      tot_rice: 0.0,
      year: year,
    };

    let leaf_arrays = {
      ir_norice: out_ir_norice,
      ir_rice: out_ir_rice,
      rf_norice: out_rf_norice,
      rf_rice: out_rf_rice,
    };

    let leaf_ids = ["ir_rice", "rf_rice", "ir_norice", "rf_norice"];
    for (let li = 0; li < leaf_ids.length; li++) {
      let id = leaf_ids[li];
      let arr = leaf_arrays[id];
      let total = 0.0;
      for (let i = 0; i < total_px; i++)
        total += arr[i];
      sums[id] = total;

      await this.writeIndicatorSliceOutput(id, indicator_meta[id], year, t_idx, arr, shard_dir, ctx.force, width, height);
    }

    //Derived 1: tot_rice = ir_rice + rf_rice
    let sum_tot_rice = 0.0;
    for (let i = 0; i < total_px; i++) {
      let v = out_ir_rice[i] + out_rf_rice[i];
      scratch[i] = v;
      sum_tot_rice += scratch[i];
    }
    sums.tot_rice = sum_tot_rice;
    await this.writeIndicatorSliceOutput("tot_rice", indicator_meta.tot_rice, year, t_idx, scratch, shard_dir, ctx.force, width, height);

    //Derived 2: tot_irri = ir_rice + ir_norice
    let sum_tot_irri = 0.0;
    for (let i = 0; i < total_px; i++) {
      let v = out_ir_rice[i] + out_ir_norice[i];
      scratch[i] = v;
      sum_tot_irri += scratch[i];
    }
    sums.tot_irri = sum_tot_irri;
    await this.writeIndicatorSliceOutput("tot_irri", indicator_meta.tot_irri, year, t_idx, scratch, shard_dir, ctx.force, width, height);

    //Derived 3: tot_rainfed = rf_rice + rf_norice
    let sum_tot_rainfed = 0.0;
    for (let i = 0; i < total_px; i++) {
      let v = out_rf_rice[i] + out_rf_norice[i];
      scratch[i] = v;
      sum_tot_rainfed += scratch[i];
    }
    sums.tot_rainfed = sum_tot_rainfed;
    await this.writeIndicatorSliceOutput("tot_rainfed", indicator_meta.tot_rainfed, year, t_idx, scratch, shard_dir, ctx.force, width, height);

    //Derived 4: cropland = tot_irri + tot_rainfed (exact float32 sum matching tot_irri + tot_rainfed)
    let sum_cropland = 0.0;
    for (let i = 0; i < total_px; i++) {
      let t_irri = Math.fround(out_ir_rice[i] + out_ir_norice[i]);
      let t_rf = Math.fround(out_rf_rice[i] + out_rf_norice[i]);
      let t_crop = Math.fround(t_irri + t_rf);
      let s4 = out_ir_rice[i] + out_rf_rice[i] + out_ir_norice[i] + out_rf_norice[i];
      let err = Math.abs(t_crop - s4);
      if (err > sums.max_identity_err_km2)
        sums.max_identity_err_km2 = err;
      scratch[i] = t_crop;
      sum_cropland += scratch[i];
    }
    sums.cropland = sum_cropland;
    await this.writeIndicatorSliceOutput("cropland", indicator_meta.cropland, year, t_idx, scratch, shard_dir, ctx.force, width, height);

    //Return statement
    return sums;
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
   * Writes one timestep GeoPNG and temporary float32 shard for a single indicator.
   *
   * @param {string} arg0_id
   * @param {Object} arg1_meta
   * @param {number} arg2_year
   * @param {number} arg3_t_idx
   * @param {Float32Array} arg4_data
   * @param {string} arg5_shard_dir
   * @param {boolean} arg6_force
   * @param {number} arg7_width
   * @param {number} arg8_height
   *
   * @returns {Promise<void>}
   */
  static async writeIndicatorSliceOutput (
    arg0_id,
    arg1_meta,
    arg2_year,
    arg3_t_idx,
    arg4_data,
    arg5_shard_dir,
    arg6_force,
    arg7_width,
    arg8_height
  ) {
    //Convert from parameters
    let id = arg0_id;
    let meta = arg1_meta;
    let year = arg2_year;
    let t_idx = arg3_t_idx;
    let data = arg4_data;
    let shard_dir = arg5_shard_dir;
    let force = arg6_force;
    let width = arg7_width;
    let height = arg8_height;

    //Declare local instance variables
    let png_name = `${meta.geopng_prefix}${GeoGridUtils.formatHydeYear(year)}.png`;
    let png_path = path.join(meta.rasters_dir, png_name);
    let shard_path = path.join(shard_dir, id, `t_${t_idx}.f32`);

    GeoGridUtils.writeFloat32Bin(shard_path, data);

    if (force || !fs.existsSync(png_path)) {
      await GeoGridUtils.encodeFloat32GeoPNG(png_path, data, {
        compression_level: 4,
        height: height,
        width: width,
      });
    }
  }
}

module.exports = C2_CroplandHelpers;
