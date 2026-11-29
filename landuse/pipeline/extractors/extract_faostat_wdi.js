"use strict";

let fs = require("node:fs");
let path = require("node:path");

let FaostatWdiParsers = require("./FaostatWdiParsers");
let GeoGridUtils = require("../../../core/GeoGridUtils");

/**
 * Pass-2 international & SIDS statistical extractor (World Bank WDI REST API v2,
 * FAOSTAT bulk land-use / crops / population archives, and OWID CSV fallback).
 * Reconciles ISO3 <-> ISO2 <-> ISO numeric (M49) <-> HYDE iso_cr.asc IDs and
 * computes damped 2024->2025->2026 annual growth multipliers ([0.95, 1.05]).
 */
class ExtractFaostatWdi {
  /**
   * Clamps a growth multiplier to [min_val, max_val], defaulting to 1.0 when invalid.
   *
   * @param {number} arg0_value
   * @param {number} [arg1_min=0.95]
   * @param {number} [arg2_max=1.05]
   *
   * @returns {number}
   */
  static clampMultiplier (arg0_value, arg1_min, arg2_max) {
    //Convert from parameters
    let value = arg0_value;
    let min_val = (arg1_min !== undefined) ? arg1_min : 0.95;
    let max_val = (arg2_max !== undefined) ? arg2_max : 1.05;

    if (typeof value !== "number" || !Number.isFinite(value) || value <= 0)
      return 1.0;

    //Return statement
    return Math.min(max_val, Math.max(min_val, Number(value.toFixed(6))));
  }

  /**
   * Builds country-level 1961-2025/2026 series, regional fallbacks, and damped
   * 2024->2025->2026 growth multipliers across all countries and 25 SIDS.
   *
   * @param {Object} arg0_crosswalk
   * @param {Object} arg1_wdi_series
   * @param {Object} arg2_fao_landuse
   * @param {Object} arg3_fao_crops
   * @param {Object} arg4_fao_pop
   * @param {Object} arg5_owid_data
   * @param {Object} arg6_config
   *
   * @returns {Object}
   */
  static computeCountryPanel (arg0_crosswalk, arg1_wdi_series, arg2_fao_landuse, arg3_fao_crops, arg4_fao_pop, arg5_owid_data, arg6_config) {
    //Convert from parameters
    let crosswalk = arg0_crosswalk;
    let wdi_series = arg1_wdi_series;
    let fao_landuse = arg2_fao_landuse;
    let fao_crops = arg3_fao_crops;
    let fao_pop = arg4_fao_pop;
    let owid_data = arg5_owid_data;
    let config = arg6_config;

    //Declare local instance variables
    let countries_out = {};
    let country_keys = Object.keys(crosswalk.countries_by_iso3).sort();
    let indicators_list = ["cropland", "grazing", "tot_irri", "tot_rice", "uopp", "population"];
    let region_buckets = {};
    let sids_list = Array.isArray(config.small_island_regions) ? config.small_island_regions : [];
    let sids_out = {};

    //Pass A: assemble raw harmonised annual series and primary country multipliers
    for (let i = 0; i < country_keys.length; i++) {
      let iso3 = country_keys[i];
      let meta = crosswalk.countries_by_iso3[iso3];
      let m49_key = meta.iso_num ? String(meta.iso_num) : null;
      let fao_lu = m49_key ? (fao_landuse.by_m49[m49_key] || {}) : {};
      let fao_pp = m49_key ? (fao_pop.by_m49[m49_key] || {}) : {};
      let fao_rc = m49_key ? (fao_crops.by_m49[m49_key] || {}) : {};
      let owid_c = owid_data.by_iso3[iso3] || {};

      let getWdi = (arg0_code) => (wdi_series[arg0_code] && wdi_series[arg0_code][iso3]) ? wdi_series[arg0_code][iso3] : {};

      let wdi_agri_k2 = getWdi("AG.LND.AGRI.K2");
      let wdi_arbl_ha = getWdi("AG.LND.ARBL.HA");
      let wdi_crop_zs = getWdi("AG.LND.CROP.ZS");
      let wdi_irig_zs = getWdi("AG.LND.IRIG.AG.ZS");
      let wdi_land = getWdi("AG.LND.TOTL.K2");
      let wdi_pop = getWdi("SP.POP.TOTL");
      let wdi_urb_pct = getWdi("SP.URB.TOTL.IN.ZS");
      let wdi_urb_pop = getWdi("SP.URB.TOTL");

      //Select single consistent FAOSTAT irrigation definition per country to avoid cross-item jumps
      let irri_fao_item = null;
      if (fao_lu["6690"] && Object.keys(fao_lu["6690"]).length >= 3)
        irri_fao_item = "6690";
      else if (fao_lu["6611"] && Object.keys(fao_lu["6611"]).length >= 3)
        irri_fao_item = "6611";
      else if (fao_lu["6694"] && Object.keys(fao_lu["6694"]).length >= 3)
        irri_fao_item = "6694";

      let series = {
        cropland_km2: {},
        grazing_km2: {},
        land_area_km2: {},
        population: {},
        tot_irri_km2: {},
        tot_rice_km2: {},
        urban_pct: {},
        urban_pop: {},
      };

      for (let yr = 1961; yr <= 2026; yr++) {
        let y_str = String(yr);

        let land_val = (fao_lu["6601"] && fao_lu["6601"][y_str] !== undefined)
          ? fao_lu["6601"][y_str]*10.0
          : ((wdi_land[y_str] !== undefined) ? wdi_land[y_str] : null);
        if (land_val !== null && Number.isFinite(land_val))
          series.land_area_km2[y_str] = Number(land_val.toFixed(4));

        let crop_val = null;
        if (fao_lu["6620"] && fao_lu["6620"][y_str] !== undefined) {
          crop_val = fao_lu["6620"][y_str]*10.0;
        } else if (wdi_arbl_ha[y_str] !== undefined) {
          let perm_km2 = (wdi_crop_zs[y_str] !== undefined && land_val !== null) ? (wdi_crop_zs[y_str]/100.0)*land_val : 0.0;
          crop_val = (wdi_arbl_ha[y_str]/100.0) + perm_km2;
        } else if (owid_c.cropland_km2 && owid_c.cropland_km2[y_str] !== undefined) {
          crop_val = owid_c.cropland_km2[y_str];
        }
        if (crop_val !== null && Number.isFinite(crop_val))
          series.cropland_km2[y_str] = Number(crop_val.toFixed(4));

        let graz_val = null;
        if (fao_lu["6655"] && fao_lu["6655"][y_str] !== undefined) {
          graz_val = fao_lu["6655"][y_str]*10.0;
        } else if (wdi_agri_k2[y_str] !== undefined && crop_val !== null) {
          graz_val = Math.max(0.0, wdi_agri_k2[y_str] - crop_val);
        } else if (owid_c.grazing_km2 && owid_c.grazing_km2[y_str] !== undefined) {
          graz_val = owid_c.grazing_km2[y_str];
        }
        if (graz_val !== null && Number.isFinite(graz_val))
          series.grazing_km2[y_str] = Number(graz_val.toFixed(4));

        let irri_val = null;
        if (irri_fao_item && fao_lu[irri_fao_item][y_str] !== undefined)
          irri_val = fao_lu[irri_fao_item][y_str]*10.0;
        else if (!irri_fao_item && wdi_irig_zs[y_str] !== undefined && wdi_agri_k2[y_str] !== undefined)
          irri_val = (wdi_irig_zs[y_str]/100.0)*wdi_agri_k2[y_str];
        if (irri_val !== null && Number.isFinite(irri_val))
          series.tot_irri_km2[y_str] = Number(irri_val.toFixed(4));

        if (fao_rc[y_str] !== undefined && Number.isFinite(fao_rc[y_str]))
          series.tot_rice_km2[y_str] = Number((fao_rc[y_str]/100.0).toFixed(4));

        let pop_val = null;
        if (wdi_pop[y_str] !== undefined)
          pop_val = wdi_pop[y_str];
        else if (fao_pp["511"] && fao_pp["511"][y_str] !== undefined)
          pop_val = fao_pp["511"][y_str]*1000.0;
        if (pop_val !== null && Number.isFinite(pop_val))
          series.population[y_str] = Math.round(pop_val);

        let urb_val = null;
        if (wdi_urb_pop[y_str] !== undefined)
          urb_val = wdi_urb_pop[y_str];
        else if (fao_pp["561"] && fao_pp["561"][y_str] !== undefined)
          urb_val = fao_pp["561"][y_str]*1000.0;
        if (urb_val !== null && Number.isFinite(urb_val))
          series.urban_pop[y_str] = Math.round(urb_val);

        if (wdi_urb_pct[y_str] !== undefined)
          series.urban_pct[y_str] = Number(wdi_urb_pct[y_str].toFixed(3));
        else if (pop_val && pop_val > 0 && urb_val !== null)
          series.urban_pct[y_str] = Number(Math.min(100.0, (100.0*urb_val)/pop_val).toFixed(3));
      }

      let crop_trend = this.computeDampedTrendMultipliers(series.cropland_km2, { max_obs_year: 2024 });
      let graz_trend = this.computeDampedTrendMultipliers(series.grazing_km2, { max_obs_year: 2024 });
      let irri_trend = this.computeDampedTrendMultipliers(series.tot_irri_km2, { max_obs_year: 2024 });
      let pop_trend = this.computePopulationMultipliers(series.population, fao_pp["511"]);
      let rice_trend = this.computeDampedTrendMultipliers(series.tot_rice_km2, { max_obs_year: 2024 });
      let uopp_trend = this.computeUrbanMultipliers(series.urban_pop, fao_pp["561"], pop_trend);

      let mult_obj = {
        cropland: crop_trend,
        grazing: graz_trend,
        population: pop_trend,
        tot_irri: irri_trend,
        tot_rice: rice_trend,
        uopp: uopp_trend,
      };

      countries_out[iso3] = {
        meta: meta,
        multipliers_2024_2026: mult_obj,
        series_1961_2026: series,
      };

      let reg_key = meta.region_id || "UNK";
      if (!region_buckets[reg_key]) region_buckets[reg_key] = {};
      for (let x = 0; x < indicators_list.length; x++) {
        let ind = indicators_list[x];
        let tr = mult_obj[ind];
        if (!region_buckets[reg_key][ind])
          region_buckets[reg_key][ind] = { count: 0, sum_25: 0, sum_26: 0 };
        if (tr.has_signal) {
          region_buckets[reg_key][ind].sum_25 += tr.mult_2024_2025;
          region_buckets[reg_key][ind].sum_26 += tr.mult_2025_2026;
          region_buckets[reg_key][ind].count += 1;
        }
      }
    }

    let global_fallback = {};
    let regional_fallbacks = {};
    for (let x = 0; x < indicators_list.length; x++)
      global_fallback[indicators_list[x]] = { count: 0, sum_25: 0, sum_26: 0 };

    let region_keys = Object.keys(region_buckets);
    for (let i = 0; i < region_keys.length; i++) {
      let rk = region_keys[i];
      regional_fallbacks[rk] = {};
      for (let x = 0; x < indicators_list.length; x++) {
        let ind = indicators_list[x];
        let b = region_buckets[rk][ind];
        if (b && b.count > 0) {
          regional_fallbacks[rk][ind] = {
            count: b.count,
            mult_2024_2025: this.clampMultiplier(b.sum_25/b.count),
            mult_2025_2026: this.clampMultiplier(b.sum_26/b.count),
          };
          global_fallback[ind].sum_25 += b.sum_25;
          global_fallback[ind].sum_26 += b.sum_26;
          global_fallback[ind].count += b.count;
        }
      }
    }

    let global_means = {};
    for (let x = 0; x < indicators_list.length; x++) {
      let ind = indicators_list[x];
      let g = global_fallback[ind];
      global_means[ind] = {
        count: g.count,
        mult_2024_2025: (g.count > 0) ? this.clampMultiplier(g.sum_25/g.count) : 1.0,
        mult_2025_2026: (g.count > 0) ? this.clampMultiplier(g.sum_26/g.count) : 1.0,
      };
    }

    //Pass B: gap-fill missing series via cropland/pop proxy -> sovereign parent -> regional -> global
    for (let i = 0; i < country_keys.length; i++) {
      let iso3 = country_keys[i];
      let rec = countries_out[iso3];
      let meta = rec.meta;
      let mults = rec.multipliers_2024_2026;
      let parent_iso3 = meta.sovereign_parent || meta.geocodes_fallback || null;
      let reg_fb = regional_fallbacks[meta.region_id] || {};

      for (let x = 0; x < indicators_list.length; x++) {
        let ind = indicators_list[x];
        let entry = mults[ind];
        if (entry.has_signal || entry.source_tier === "confirmed_zero") continue;

        if (ind === "tot_irri" && mults.cropland && mults.cropland.has_signal) {
          entry.mult_2024_2025 = mults.cropland.mult_2024_2025;
          entry.mult_2025_2026 = mults.cropland.mult_2025_2026;
          entry.source_tier = "cropland_proxy_fallback";
        } else if (ind === "uopp" && mults.population && mults.population.has_signal) {
          entry.mult_2024_2025 = mults.population.mult_2024_2025;
          entry.mult_2025_2026 = mults.population.mult_2025_2026;
          entry.source_tier = "population_proxy_fallback";
        } else if (parent_iso3 && countries_out[parent_iso3] && countries_out[parent_iso3].multipliers_2024_2026[ind].has_signal) {
          let p_entry = countries_out[parent_iso3].multipliers_2024_2026[ind];
          entry.mult_2024_2025 = p_entry.mult_2024_2025;
          entry.mult_2025_2026 = p_entry.mult_2025_2026;
          entry.source_tier = `sovereign_parent_proxy:${parent_iso3}`;
        } else if (reg_fb[ind]) {
          entry.mult_2024_2025 = reg_fb[ind].mult_2024_2025;
          entry.mult_2025_2026 = reg_fb[ind].mult_2025_2026;
          entry.source_tier = `regional_fallback:${meta.region_id}`;
        } else {
          entry.mult_2024_2025 = global_means[ind].mult_2024_2025;
          entry.mult_2025_2026 = global_means[ind].mult_2025_2026;
          entry.source_tier = "global_fallback";
        }
      }
    }

    //Pass C: construct small_island_regions dictionary covering all 25 SIDS
    for (let i = 0; i < sids_list.length; i++) {
      let sids = sids_list[i];
      let c_rec = countries_out[sids.iso3] || null;
      sids_out[sids.name] = {
        boxes: sids.boxes,
        iso3: sids.iso3,
        iso_num: sids.iso_num,
        multipliers_2024_2026: c_rec ? c_rec.multipliers_2024_2026 : null,
        name: sids.name,
        parent_country_name: c_rec ? c_rec.meta.name : sids.name,
        settlement_year: sids.settlement_year,
      };
    }

    //Return statement
    return {
      countries: countries_out,
      global_fallback_means: global_means,
      hyde_iso_cr_lookup: crosswalk.hyde_iso_cr_lookup,
      regional_fallbacks: regional_fallbacks,
      small_island_regions: sids_out,
    };
  }

  /**
   * Computes damped 2024->2025 and 2025->2026 annual multipliers from an annual series map.
   *
   * @param {Object} arg0_series_map
   * @param {Object} [arg1_options]
   *
   * @returns {Object}
   */
  static computeDampedTrendMultipliers (arg0_series_map, arg1_options) {
    //Convert from parameters
    let series_map = arg0_series_map || {};
    let options = arg1_options ? arg1_options : {};

    //Initialise options
    if (options.damp_year1 === undefined) options.damp_year1 = 0.85;
    if (options.damp_year2 === undefined) options.damp_year2 = 0.72;
    if (options.max_obs_year === undefined) options.max_obs_year = 2024;
    if (options.window_years === undefined) options.window_years = 5;

    //Declare local instance variables
    let points = [];
    let years = Object.keys(series_map).map((y) => Number(y)).filter((y) => Number.isFinite(y) && y <= options.max_obs_year).sort((a, b) => a - b);

    for (let i = 0; i < years.length; i++) {
      let val = series_map[String(years[i])];
      if (typeof val === "number" && Number.isFinite(val))
        points.push({ value: val, year: years[i] });
    }

    if (points.length === 0) {
      return {
        has_signal: false,
        latest_value: null,
        latest_year: null,
        mult_2024_2025: 1.0,
        mult_2025_2026: 1.0,
        raw_cagr: 1.0,
        source_tier: "missing_series",
      };
    }

    let latest = points[points.length - 1];
    let nonzero_points = points.filter((p) => p.value > 0);
    if (nonzero_points.length === 0 || latest.value <= 0) {
      return {
        has_signal: false,
        latest_value: latest.value,
        latest_year: latest.year,
        mult_2024_2025: 1.0,
        mult_2025_2026: 1.0,
        raw_cagr: 1.0,
        source_tier: "confirmed_zero",
      };
    }

    let anchor_idx = Math.max(0, nonzero_points.length - 1 - options.window_years);
    let anchor = nonzero_points[anchor_idx];
    let span = latest.year - anchor.year;
    let raw_cagr = (span > 0 && anchor.value > 0) ? Math.pow(latest.value/anchor.value, 1.0/span) : 1.0;

    let m25 = this.clampMultiplier(1.0 + options.damp_year1*(raw_cagr - 1.0));
    let m26 = this.clampMultiplier(1.0 + options.damp_year2*(raw_cagr - 1.0));

    //Return statement
    return {
      has_signal: true,
      latest_value: latest.value,
      latest_year: latest.year,
      mult_2024_2025: m25,
      mult_2025_2026: m26,
      raw_cagr: Number(raw_cagr.toFixed(6)),
      source_tier: "country_observed",
    };
  }

  /**
   * Computes population 2024->2025->2026 multipliers combining WDI (to 2025) and UN WPP/FAOSTAT (to 2026).
   *
   * @param {Object} arg0_pop_series
   * @param {Object} arg1_fao_pop_511
   *
   * @returns {Object}
   */
  static computePopulationMultipliers (arg0_pop_series, arg1_fao_pop_511) {
    //Convert from parameters
    let pop_series = arg0_pop_series || {};
    let fao_511 = arg1_fao_pop_511 || {};

    //Declare local instance variables
    let base_trend = this.computeDampedTrendMultipliers(pop_series, { max_obs_year: 2025 });
    let f25 = (fao_511["2025"] !== undefined) ? fao_511["2025"]*1000.0 : undefined;
    let f26 = (fao_511["2026"] !== undefined) ? fao_511["2026"]*1000.0 : undefined;
    let m25 = base_trend.mult_2024_2025;
    let m26 = base_trend.mult_2025_2026;
    let p24 = pop_series["2024"];
    let p25 = pop_series["2025"];
    let p26 = (pop_series["2026"] !== undefined) ? pop_series["2026"] : f26;
    let tier = base_trend.source_tier;

    if (p24 > 0 && p25 > 0) {
      m25 = this.clampMultiplier(p25/p24);
      tier = "country_observed_2025";
    }
    if (f25 > 0 && f26 > 0) {
      m26 = this.clampMultiplier(f26/f25);
      tier = (tier === "country_observed_2025") ? "country_wdi_2025_un_2026" : "country_un_wpp_2026";
    } else if (p25 > 0 && p26 > 0) {
      m26 = this.clampMultiplier(p26/p25);
    }

    //Return statement
    return {
      has_signal: base_trend.has_signal || (m25 !== 1.0) || (m26 !== 1.0) || (p25 > 0),
      latest_value: (p25 !== undefined) ? p25 : base_trend.latest_value,
      latest_year: (p25 !== undefined) ? 2025 : base_trend.latest_year,
      mult_2024_2025: m25,
      mult_2025_2026: m26,
      raw_cagr: base_trend.raw_cagr,
      source_tier: tier,
    };
  }

  /**
   * Computes urban built-up (uopp) 2024->2025->2026 multipliers from urban population and area elasticity.
   *
   * @param {Object} arg0_urb_series
   * @param {Object} arg1_fao_urb_561
   * @param {Object} arg2_pop_trend
   *
   * @returns {Object}
   */
  static computeUrbanMultipliers (arg0_urb_series, arg1_fao_urb_561, arg2_pop_trend) {
    //Convert from parameters
    let urb_series = arg0_urb_series || {};
    let fao_561 = arg1_fao_urb_561 || {};
    let pop_trend = arg2_pop_trend || {};

    //Declare local instance variables
    let base_trend = this.computeDampedTrendMultipliers(urb_series, { max_obs_year: 2025 });
    let f25 = (fao_561["2025"] !== undefined) ? fao_561["2025"]*1000.0 : undefined;
    let f26 = (fao_561["2026"] !== undefined) ? fao_561["2026"]*1000.0 : undefined;
    let m25 = base_trend.mult_2024_2025;
    let m26 = base_trend.mult_2025_2026;
    let tier = base_trend.source_tier;
    let u24 = urb_series["2024"];
    let u25 = urb_series["2025"];

    if (u24 > 0 && u25 > 0) {
      m25 = this.clampMultiplier(u25/u24);
      tier = "country_wdi_urb_2025";
    }
    if (f25 > 0 && f26 > 0) {
      m26 = this.clampMultiplier(f26/f25);
      tier = (tier === "country_wdi_urb_2025") ? "country_wdi_2025_un_wup_2026" : "country_un_wup_2026";
    }

    let has_sig = base_trend.has_signal || (u25 > 0) || (f26 > 0);
    if (!has_sig && pop_trend.has_signal) {
      m25 = pop_trend.mult_2024_2025;
      m26 = pop_trend.mult_2025_2026;
      has_sig = true;
      tier = "population_proxy_fallback";
    }

    //Return statement
    return {
      has_signal: has_sig,
      latest_value: (u25 !== undefined) ? u25 : base_trend.latest_value,
      latest_year: (u25 !== undefined) ? 2025 : base_trend.latest_year,
      mult_2024_2025: m25,
      mult_2025_2026: m26,
      raw_cagr: base_trend.raw_cagr,
      source_tier: tier,
    };
  }

  /**
   * Acquires and caches all external WDI, FAOSTAT, and OWID sources into landuse/1.raw_data/cache/.
   *
   * @param {Object} arg0_paths
   * @param {Object} arg1_config
   * @param {Object} [arg2_options]
   *
   * @returns {Promise<Object>}
   */
  static async fetchAllSources (arg0_paths, arg1_config, arg2_options) {
    //Convert from parameters
    let paths = arg0_paths;
    let config = arg1_config;
    let options = arg2_options ? arg2_options : {};

    //Declare local instance variables
    let cache_dir = path.join(paths.raw_dir, "cache");
    let ext = config.external_apis || {};
    let force_refresh = Boolean(options.refresh);
    let source_status = {};

    if (!fs.existsSync(cache_dir))
      fs.mkdirSync(cache_dir, { recursive: true });

    let wdi_countries_path = path.join(cache_dir, "wdi_countries.json");
    let wdi_countries_raw = await this.fetchWithRetry("https://api.worldbank.org/v2/country?format=json&per_page=500", {
      cache_path: wdi_countries_path,
      force_refresh: force_refresh,
      response_type: "json",
      timeout_ms: 45000,
    });
    let wdi_countries = (Array.isArray(wdi_countries_raw) && Array.isArray(wdi_countries_raw[1])) ? wdi_countries_raw[1] : [];
    source_status.wdi_countries = { count: wdi_countries.length, ok: wdi_countries.length > 0 };

    let wdi_base = ext.wdi_api_base || "https://api.worldbank.org/v2/country/all/indicator";
    let wdi_indicators = Array.isArray(ext.wdi_indicators) ? ext.wdi_indicators : [];
    let wdi_pages_by_ind = {};

    for (let i = 0; i < wdi_indicators.length; i++) {
      let collected_pages = [];
      let ind = wdi_indicators[i];
      let total_pages = 1;

      for (let page = 1; page <= total_pages; page++) {
        let ind_cache = path.join(cache_dir, `wdi_${ind}_p${page}.json`);
        let url = `${wdi_base}/${ind}?format=json&per_page=20000&date=1961:2025&page=${page}`;
        let payload = await this.fetchWithRetry(url, {
          cache_path: ind_cache,
          force_refresh: force_refresh,
          response_type: "json",
          timeout_ms: 60000,
        });
        if (!Array.isArray(payload) || !payload[0]) break;
        total_pages = Number(payload[0].pages || 1);
        if (Array.isArray(payload[1]))
          collected_pages.push(payload[1]);
        await this.sleep(250);
      }

      wdi_pages_by_ind[ind] = collected_pages;
      let row_sum = collected_pages.reduce((acc, arr) => acc + arr.length, 0);
      console.log(`[extract_faostat_wdi] WDI ${ind}: ${row_sum} rows across ${collected_pages.length} page(s).`);
    }
    source_status.wdi_indicators = { count: wdi_indicators.length, ok: true };

    let fao_lu_url = ext.faostat_landuse_zip || "https://fenixservices.fao.org/faostat/static/bulkdownloads/Inputs_LandUse_E_All_Data_(Normalized).zip";
    let fao_lu_zip = path.join(cache_dir, "Inputs_LandUse_E_All_Data_(Normalized).zip");
    let fao_lu_ok = await this.fetchWithRetry(fao_lu_url, {
      cache_path: fao_lu_zip,
      force_refresh: force_refresh,
      min_bytes: 100000,
      response_type: "binary",
      timeout_ms: 120000,
    });
    source_status.faostat_landuse = { ok: Boolean(fao_lu_ok), zip_path: fao_lu_zip };

    let fao_crops_url = ext.faostat_crops_zip || "https://fenixservices.fao.org/faostat/static/bulkdownloads/Production_Crops_Livestock_E_All_Data_(Normalized).zip";
    let fao_crops_zip = path.join(cache_dir, "Production_Crops_Livestock_E_All_Data_(Normalized).zip");
    let fao_crops_ok = await this.fetchWithRetry(fao_crops_url, {
      cache_path: fao_crops_zip,
      force_refresh: force_refresh,
      min_bytes: 1000000,
      response_type: "binary",
      timeout_ms: 180000,
    });
    source_status.faostat_crops = { ok: Boolean(fao_crops_ok), zip_path: fao_crops_zip };

    let fao_pop_url = "https://fenixservices.fao.org/faostat/static/bulkdownloads/Population_E_All_Data_(Normalized).zip";
    let fao_pop_zip = path.join(cache_dir, "Population_E_All_Data_(Normalized).zip");
    let fao_pop_ok = await this.fetchWithRetry(fao_pop_url, {
      cache_path: fao_pop_zip,
      force_refresh: force_refresh,
      min_bytes: 100000,
      response_type: "binary",
      timeout_ms: 120000,
    });
    source_status.faostat_population = { ok: Boolean(fao_pop_ok), zip_path: fao_pop_zip };

    let owid_csv_path = path.join(cache_dir, "owid_agricultural_land_use.csv");
    let owid_text = null;
    let owid_url = ext.owid_land_use_csv;
    if (owid_url) {
      owid_text = await this.fetchWithRetry(owid_url, {
        cache_path: owid_csv_path,
        force_refresh: force_refresh,
        max_attempts: 2,
        response_type: "text",
        timeout_ms: 30000,
      });
    }
    source_status.owid_land_use = { fallback_note: owid_text ? "fetched" : "unavailable_graceful_skip", ok: Boolean(owid_text) };

    //Return statement
    return {
      cache_dir: cache_dir,
      fao_crops_zip: fao_crops_ok ? fao_crops_zip : null,
      fao_lu_zip: fao_lu_ok ? fao_lu_zip : null,
      fao_pop_zip: fao_pop_ok ? fao_pop_zip : null,
      owid_text: owid_text,
      source_status: source_status,
      wdi_countries: wdi_countries,
      wdi_pages_by_ind: wdi_pages_by_ind,
    };
  }

  /**
   * Fetches a URL with AbortController timeout, retry backoff, polite delay, and local caching.
   *
   * @param {string} arg0_url
   * @param {Object} [arg1_options]
   *
   * @returns {Promise<*>}
   */
  static async fetchWithRetry (arg0_url, arg1_options) {
    //Convert from parameters
    let url = arg0_url;
    let options = arg1_options ? arg1_options : {};

    //Initialise options
    if (options.force_refresh === undefined) options.force_refresh = false;
    if (options.max_attempts === undefined) options.max_attempts = 4;
    if (options.min_bytes === undefined) options.min_bytes = 16;
    if (options.response_type === undefined) options.response_type = "text";
    if (options.timeout_ms === undefined) options.timeout_ms = 45000;

    //Declare local instance variables
    let cache_path = options.cache_path || null;

    if (cache_path && !options.force_refresh && fs.existsSync(cache_path)) {
      let stat = fs.statSync(cache_path);
      if (stat.size >= options.min_bytes) {
        if (options.response_type === "binary") return true;
        let cached_txt = fs.readFileSync(cache_path, "utf8");
        if (options.response_type === "json") {
          try {
            return JSON.parse(cached_txt);
          } catch (err) {
            console.warn(`[extract_faostat_wdi] Corrupt JSON cache ${cache_path}, re-fetching...`);
          }
        } else {
          return cached_txt;
        }
      }
    }

    for (let attempt = 1; attempt <= options.max_attempts; attempt++) {
      let controller = new AbortController();
      let timer = setTimeout(() => controller.abort(), options.timeout_ms);

      try {
        let response = await fetch(url, {
          headers: { "User-Agent": "SVEA-Hollinger-Pass2-Extractor/1.0" },
          redirect: "follow",
          signal: controller.signal,
        });
        clearTimeout(timer);

        if (!response.ok) {
          console.warn(`[extract_faostat_wdi] HTTP ${response.status} on attempt ${attempt}/${options.max_attempts}: ${url}`);
          if (response.status === 404 || response.status === 401 || response.status === 403)
            return null;
          await this.sleep(750*attempt);
          continue;
        }

        if (options.response_type === "binary") {
          let buf = Buffer.from(await response.arrayBuffer());
          if (buf.length < options.min_bytes) {
            await this.sleep(750*attempt);
            continue;
          }
          if (cache_path) fs.writeFileSync(cache_path, buf);
          return true;
        }

        let txt = await response.text();
        if (options.response_type === "json") {
          let parsed = JSON.parse(txt);
          if (cache_path) fs.writeFileSync(cache_path, txt);
          return parsed;
        }

        if (cache_path) fs.writeFileSync(cache_path, txt);
        return txt;
      } catch (err) {
        clearTimeout(timer);
        console.warn(`[extract_faostat_wdi] Fetch error (${err.message}) on attempt ${attempt}/${options.max_attempts}: ${url}`);
        await this.sleep(800*attempt);
      }
    }

    //Return statement
    return null;
  }

  /**
   * Executes the Pass-2 FAOSTAT/WDI/SIDS extraction pipeline and writes JSON artefacts.
   *
   * @param {Object} [arg0_options]
   *
   * @returns {Promise<Object>}
   */
  static async run (arg0_options) {
    //Convert from parameters
    let options = arg0_options ? arg0_options : {};

    //Declare local instance variables
    let config = GeoGridUtils.loadConfig("landuse_config.json5");
    let paths = GeoGridUtils.resolveLandusePaths("cropland");
    let started_at = new Date().toISOString();

    if (!fs.existsSync(paths.raw_dir))
      fs.mkdirSync(paths.raw_dir, { recursive: true });
    if (!fs.existsSync(paths.intermediate_dir))
      fs.mkdirSync(paths.intermediate_dir, { recursive: true });

    console.log("[extract_faostat_wdi] Acquiring WDI, FAOSTAT, and OWID sources...");
    let raw_sources = await this.fetchAllSources(paths, config, options);

    console.log("[extract_faostat_wdi] Parsing FAOSTAT LandUse, Crops, Population, and WDI series...");
    let fao_crops = await FaostatWdiParsers.parseFaoCropsZip(raw_sources.fao_crops_zip);
    let fao_landuse = await FaostatWdiParsers.parseFaoLanduseZip(raw_sources.fao_lu_zip);
    let fao_pop = await FaostatWdiParsers.parseFaoPopulationZip(raw_sources.fao_pop_zip);
    let owid_data = FaostatWdiParsers.parseOwidCsv(raw_sources.owid_text);
    let wdi_series = FaostatWdiParsers.parseWdiSeries(raw_sources.wdi_pages_by_ind);

    console.log("[extract_faostat_wdi] Reconciling ISO3 <-> M49 <-> HYDE iso_cr.asc IDs & 25 SIDS...");
    let crosswalk = FaostatWdiParsers.buildGeoCrosswalk(paths, config, raw_sources.wdi_countries, fao_landuse.area_map);
    let panel = this.computeCountryPanel(crosswalk, wdi_series, fao_landuse, fao_crops, fao_pop, owid_data, config);

    let country_count = Object.keys(panel.countries).length;
    let hyde_count = Object.keys(panel.hyde_iso_cr_lookup).length;
    let hyde_reconciled = Object.values(panel.hyde_iso_cr_lookup).filter((item) => Boolean(item.iso3)).length;
    let sids_count = Object.keys(panel.small_island_regions).length;

    let panel_payload = {
      countries: panel.countries,
      generated_at: new Date().toISOString(),
      global_fallback_means: panel.global_fallback_means,
      hyde_iso_cr_lookup: panel.hyde_iso_cr_lookup,
      regional_fallbacks: panel.regional_fallbacks,
      small_island_regions: panel.small_island_regions,
      summary: {
        countries_count: country_count,
        fao_crops_rice_rows: fao_crops.row_count,
        fao_landuse_rows: fao_landuse.row_count,
        fao_pop_rows: fao_pop.row_count,
        hyde_iso_cr_ids: hyde_count,
        hyde_iso_cr_reconciled: hyde_reconciled,
        sids_count: sids_count,
        source_status: raw_sources.source_status,
      },
    };

    let multipliers_payload = {
      countries: {},
      generated_at: panel_payload.generated_at,
      hyde_iso_cr_lookup: panel.hyde_iso_cr_lookup,
      small_island_regions: panel.small_island_regions,
    };
    let all_iso3 = Object.keys(panel.countries).sort();
    for (let i = 0; i < all_iso3.length; i++) {
      let code = all_iso3[i];
      multipliers_payload.countries[code] = {
        hyde_iso_cr_id: panel.countries[code].meta.hyde_iso_cr_id,
        iso_num: panel.countries[code].meta.iso_num,
        multipliers_2024_2026: panel.countries[code].multipliers_2024_2026,
        name: panel.countries[code].meta.name,
      };
    }

    let manifest_out_path = path.join(paths.raw_dir, "_manifest_part_faostat_wdi.json");
    let mult_out_path = path.join(paths.intermediate_dir, "faostat_wdi_growth_multipliers.json");
    let panel_out_path = path.join(paths.raw_dir, "faostat_wdi_country_panel.json");

    fs.writeFileSync(panel_out_path, JSON.stringify(panel_payload, null, 2));
    fs.writeFileSync(mult_out_path, JSON.stringify(multipliers_payload, null, 2));

    let manifest_part = {
      completed_at: panel_payload.generated_at,
      coverage: {
        countries_count: country_count,
        hyde_iso_cr_ids: hyde_count,
        hyde_iso_cr_reconciled: hyde_reconciled,
        indicators_with_multipliers: ["cropland", "grazing", "tot_irri", "tot_rice", "uopp", "population"],
        small_island_regions_covered: sids_count,
        small_island_regions_expected: 25,
      },
      datasets: [
        {
          id: "wdi_rest_v2",
          indicators: config.external_apis.wdi_indicators,
          record_count: country_count,
          source: config.external_apis.wdi_api_base,
          status: raw_sources.source_status.wdi_countries.ok ? "ok" : "partial",
          year_range: [1961, 2025],
        },
        {
          id: "faostat_inputs_landuse",
          record_count: fao_landuse.row_count,
          source: config.external_apis.faostat_landuse_zip,
          status: raw_sources.source_status.faostat_landuse.ok ? "ok" : "unavailable",
          year_range: [1961, 2024],
        },
        {
          id: "faostat_crops_rice",
          record_count: fao_crops.row_count,
          source: config.external_apis.faostat_crops_zip,
          status: raw_sources.source_status.faostat_crops.ok ? "ok" : "unavailable",
          year_range: [1961, 2024],
        },
        {
          id: "faostat_population_wpp",
          record_count: fao_pop.row_count,
          source: "https://fenixservices.fao.org/faostat/static/bulkdownloads/Population_E_All_Data_(Normalized).zip",
          status: raw_sources.source_status.faostat_population.ok ? "ok" : "unavailable",
          year_range: [1961, 2026],
        },
        {
          id: "owid_agricultural_land_use",
          record_count: owid_data.row_count,
          source: config.external_apis.owid_land_use_csv,
          status: raw_sources.source_status.owid_land_use.ok ? "ok" : "skipped_unavailable",
          year_range: [1961, 2023],
        },
      ],
      extractor: "landuse/pipeline/extractors/extract_faostat_wdi.js",
      outputs: {
        intermediate_multipliers_json: mult_out_path,
        manifest_part_json: manifest_out_path,
        panel_json: panel_out_path,
      },
      part: "faostat_wdi",
      started_at: started_at,
    };

    fs.writeFileSync(manifest_out_path, JSON.stringify(manifest_part, null, 2));
    console.log(`[extract_faostat_wdi] Completed: ${country_count} countries, ${sids_count}/25 SIDS, ${hyde_reconciled}/${hyde_count} HYDE iso_cr IDs.`);

    //Return statement
    return panel_payload;
  }

  /**
   * Sleeps asynchronously for arg0_ms milliseconds.
   *
   * @param {number} arg0_ms
   *
   * @returns {Promise<void>}
   */
  static sleep (arg0_ms) {
    //Convert from parameters
    let ms = arg0_ms;

    //Return statement
    return new Promise((resolve) => setTimeout(() => resolve(), ms));
  }
}

if (require.main === module) {
  let cli_options = {
    refresh: process.argv.includes("--refresh"),
  };
  ExtractFaostatWdi.run(cli_options).catch((err) => {
    console.error("[extract_faostat_wdi] Fatal error:", err);
    process.exit(1);
  });
}

module.exports = ExtractFaostatWdi;
