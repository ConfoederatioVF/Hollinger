"use strict";

let crypto = require("node:crypto");
let fs = require("node:fs");
let path = require("node:path");

let JSON5 = require("json5");

let GeoGridUtils = require("../../../core/GeoGridUtils");

/**
 * Pass-2 extractor for archaeological onset trajectories (ArchaeoGLOBE, IMSET),
 * historical country/global population anchors (Gapminder, Global Population Estimates),
 * modern urban centre area-vs-population scaling priors (GHSL UCDB R2024A),
 * pre-1960 per-capita & urban density curves (Klein Goldewijk et al. 2010/2017),
 * and shifting cultivation priors (Heinimann et al. 2017, Butler 1980, LUH2, HYDE 3.3).
 */
class ArchaeoHistoricalExtractor {
  /**
   * Builds BCE centennial interpolation weights (-10000 to 0 CE) from global pre-1800 population series.
   *
   * @param {Object} arg0_series_map
   *
   * @returns {{ anchors_millennial: Array<Object>, centennial_weights: Array<Object> }}
   */
  static buildBceCentennialWeights (arg0_series_map) {
    //Convert from parameters
    let series_map = arg0_series_map;

    //Declare local instance variables
    let anchors_millennial = [];
    let bce_sources = ["hyde_2010_2007", "mcevedy_jones_1978", "gapminder", "prb_1973_2016", "kremer_1993", "kapitsa_1997"];
    let centennial_weights = [];
    let hyde_series = series_map.hyde_2010_2007 ? series_map.hyde_2010_2007 : {};
    let millennial_years = [-10000, -9000, -8000, -7000, -6000, -5000, -4000, -3000, -2000, -1000, 0];

    if (!series_map || typeof series_map !== "object") {
      console.error("[ArchaeoHistorical] Invalid series_map in buildBceCentennialWeights");
      return { anchors_millennial: [], centennial_weights: [] };
    }

    let getConsensusAtYear = (arg0_year) => {
      //Convert from parameters
      let target_year = arg0_year;

      //Declare local instance variables
      let vals = [];

      for (let i = 0; i < bce_sources.length; i++) {
        let src = series_map[bce_sources[i]];
        if (!src) continue;
        let direct_val = src[String(target_year)];
        if (direct_val !== undefined && Number.isFinite(Number(direct_val))) {
          vals.push(Number(direct_val));
        } else if (target_year === 0 && src["1"] !== undefined && Number.isFinite(Number(src["1"]))) {
          vals.push(Number(src["1"]));
        }
      }

      if (vals.length === 0) return null;

      vals.sort((arg0_a, arg1_b) => arg0_a - arg1_b);
      let mid = Math.floor(vals.length/2);
      let median = (vals.length%2 === 1) ? vals[mid] : 0.5*(vals[mid - 1] + vals[mid]);
      let sum = 0.0;
      for (let i = 0; i < vals.length; i++)
        sum += vals[i];

      //Return statement
      return {
        mean_millions: Number((sum/vals.length).toFixed(4)),
        median_millions: Number(median.toFixed(4)),
        n_sources: vals.length,
      };
    };

    for (let i = 0; i < millennial_years.length; i++) {
      let yr = millennial_years[i];
      let hyde_val = (yr === 0) ? 231.852 : Number(hyde_series[String(yr)]);
      let stats = getConsensusAtYear(yr);
      let anchor_pop = Number.isFinite(hyde_val) ? hyde_val : (stats ? stats.median_millions : 4.0);

      anchors_millennial.push({
        consensus_mean_millions: stats ? stats.mean_millions : anchor_pop,
        consensus_median_millions: stats ? stats.median_millions : anchor_pop,
        hyde_anchor_millions: Number(anchor_pop.toFixed(4)),
        n_sources: stats ? stats.n_sources : 0,
        year: yr,
      });
    }

    for (let i = 0; i < millennial_years.length - 1; i++) {
      let y0 = millennial_years[i];
      let y1 = millennial_years[i + 1];
      let safe_p0 = Math.max(0.1, anchors_millennial[i].hyde_anchor_millions);
      let safe_p1 = Math.max(0.1, anchors_millennial[i + 1].hyde_anchor_millions);
      let span = y1 - y0;

      for (let yr = y0; yr < y1; yr += 100) {
        let lin_frac = (yr - y0)/span;
        let log_pop = Math.exp(Math.log(safe_p0)*(1.0 - lin_frac) + Math.log(safe_p1)*lin_frac);
        let pop_frac = (Math.abs(safe_p1 - safe_p0) > 1e-9) ? (log_pop - safe_p0)/(safe_p1 - safe_p0) : lin_frac;

        centennial_weights.push({
          bracketing_millennia: [y0, y1],
          global_pop_log_interp_millions: Number(log_pop.toFixed(4)),
          linear_fraction: Number(lin_frac.toFixed(6)),
          pop_weighted_fraction: Number(Math.min(1.0, Math.max(0.0, pop_frac)).toFixed(6)),
          year: yr,
        });
      }
    }

    let last_anchor = anchors_millennial[anchors_millennial.length - 1];
    centennial_weights.push({
      bracketing_millennia: [-1000, 0],
      global_pop_log_interp_millions: last_anchor.hyde_anchor_millions,
      linear_fraction: 1.0,
      pop_weighted_fraction: 1.0,
      year: 0,
    });

    //Return statement
    return { anchors_millennial: anchors_millennial, centennial_weights: centennial_weights };
  }

  /**
   * Compiles structured scholarly literature tables for Klein Goldewijk et al. (2010/2017)
   * pre-1960 per-capita cropland & grazing curves and historical bell-shaped urban density curves.
   *
   * @returns {Object}
   */
  static buildHydeHistoricalCurvesTable () {
    //Declare local instance variables
    let global_benchmarks_table6 = [
      { year: -5000, pop_M: 19.0, cropland_Mha: 5.8, grazing_Mha: 30.1, cropland_ha_per_cap: 0.305, grazing_ha_per_cap: 1.584, agric_pct_land: 0.3 },
      { year: 1, pop_M: 232.0, cropland_Mha: 145.0, grazing_Mha: 199.0, cropland_ha_per_cap: 0.625, grazing_ha_per_cap: 0.858, agric_pct_land: 2.6 },
      { year: 500, pop_M: 253.0, cropland_Mha: 133.0, grazing_Mha: 249.0, cropland_ha_per_cap: 0.526, grazing_ha_per_cap: 0.984, agric_pct_land: 2.9 },
      { year: 1000, pop_M: 323.0, cropland_Mha: 162.0, grazing_Mha: 366.0, cropland_ha_per_cap: 0.502, grazing_ha_per_cap: 1.133, agric_pct_land: 4.0 },
      { year: 1500, pop_M: 503.0, cropland_Mha: 256.0, grazing_Mha: 515.0, cropland_ha_per_cap: 0.509, grazing_ha_per_cap: 1.024, agric_pct_land: 5.9 },
      { year: 1700, pop_M: 592.0, cropland_Mha: 293.0, grazing_Mha: 664.0, cropland_ha_per_cap: 0.495, grazing_ha_per_cap: 1.122, agric_pct_land: 7.3 },
      { year: 1850, pop_M: 1271.0, cropland_Mha: 578.0, grazing_Mha: 1192.0, cropland_ha_per_cap: 0.455, grazing_ha_per_cap: 0.938, agric_pct_land: 13.6 },
      { year: 2015, pop_M: 7301.0, cropland_Mha: 1591.0, grazing_Mha: 3241.0, cropland_ha_per_cap: 0.218, grazing_ha_per_cap: 0.444, agric_pct_land: 37.1 },
    ];
    let per_capita_curve_shapes = {
      bell: { description: "Rises in early frontier expansion, peaks pre-industrially, and declines under intensification.", formula_form: "y(t) = y_min + (y_peak - y_min)*exp(-((t - t_peak)/sigma)^2)", typical_regions: ["North America", "Latin America", "Former USSR", "Pacific Developed", "Oceania"] },
      concave: { description: "Rises steeply at low density and plateaus/tapers toward 1960 CE under yield and subsistence limits.", formula_form: "y(t) = y_1960 + (y_hist_max - y_1960)*(1 - ((t - t_onset)/(1960 - t_onset))^p), p > 1", typical_regions: ["Western Europe", "Eastern Europe", "MENAT", "South Asia (India)"] },
      convex: { description: "Declines rapidly from high early-fallow demand toward dense multi-cropped 1960 CE agriculture.", formula_form: "y(t) = y_1960 + (y_hist_max - y_1960)*(1 - (t - t_onset)/(1960 - t_onset))^p, p > 1", typical_regions: ["China", "East Asia", "Southeast Asia", "Sub-Saharan Africa"] },
    };
    let regional_per_capita_priors = [
      { region: "Western & Central Europe", cropland_shape: "concave", cropland_ha_cap_range: [0.35, 0.95], grazing_shape: "bell", grazing_ha_cap_range: [0.25, 0.90] },
      { region: "Former USSR / Eastern Europe", cropland_shape: "bell", cropland_ha_cap_range: [0.55, 1.40], grazing_shape: "bell", grazing_ha_cap_range: [0.80, 2.20] },
      { region: "North America (Post-Columbian)", cropland_shape: "bell", cropland_ha_cap_range: [0.40, 1.65], grazing_shape: "bell", grazing_ha_cap_range: [0.60, 2.80] },
      { region: "Latin America & Caribbean", cropland_shape: "bell", cropland_ha_cap_range: [0.25, 0.70], grazing_shape: "concave", grazing_ha_cap_range: [0.40, 1.80] },
      { region: "MENAT (Middle East & N. Africa)", cropland_shape: "concave", cropland_ha_cap_range: [0.40, 1.10], grazing_shape: "concave", grazing_ha_cap_range: [1.00, 3.20] },
      { region: "Sub-Saharan Africa", cropland_shape: "convex", cropland_ha_cap_range: [0.25, 0.85], grazing_shape: "concave", grazing_ha_cap_range: [0.90, 2.60] },
      { region: "South Asia (India)", cropland_shape: "concave", cropland_ha_cap_range: [0.30, 0.75], grazing_shape: "concave", grazing_ha_cap_range: [0.05, 0.35] },
      { region: "China & East Asia", cropland_shape: "convex", cropland_ha_cap_range: [0.15, 0.65], grazing_shape: "bell", grazing_ha_cap_range: [0.20, 1.10] },
      { region: "Southeast Asia", cropland_shape: "convex", cropland_ha_cap_range: [0.18, 0.60], grazing_shape: "convex", grazing_ha_cap_range: [0.05, 0.25] },
      { region: "Pacific Developed (Australia / NZ)", cropland_shape: "bell", cropland_ha_cap_range: [0.80, 2.40], grazing_shape: "bell", grazing_ha_cap_range: [8.00, 26.00] },
    ];
    let uncertainty_bands_pct = [
      { year: -10000, band_a_pct: 95, band_b_pct: 190 }, { year: 0, band_a_pct: 75, band_b_pct: 150 },
      { year: 850, band_a_pct: 50, band_b_pct: 100 }, { year: 1700, band_a_pct: 25, band_b_pct: 50 },
      { year: 1800, band_a_pct: 10, band_b_pct: 20 }, { year: 1900, band_a_pct: 5, band_b_pct: 10 },
      { year: 2000, band_a_pct: 1, band_b_pct: 2 },
    ];
    let urban_density_bell_curve = {
      citations: [
        "Klein Goldewijk, K., Beusen, A., & Janssen, P. (2010). The Holocene, 20(4), 565-573.",
        "Klein Goldewijk, K., Beusen, A., Doelman, J., & Stehfest, E. (2017). Earth Syst. Sci. Data, 9, 927-953 (Sect. 3.1 & Supplement B).",
      ],
      empirical_hyde35_global_benchmarks_cap_km2: [
        { year: -5000, mean_density_cap_km2: 3866.0, p10: 1093, p50: 2589, p90: 4486 }, { year: -2000, mean_density_cap_km2: 4149.9, p10: 1122, p50: 2685, p90: 4996 },
        { year: 0, mean_density_cap_km2: 4245.8, p10: 1227, p50: 3370, p90: 5111 }, { year: 1000, mean_density_cap_km2: 4017.5, p10: 1227, p50: 3470, p90: 5111 },
        { year: 1500, mean_density_cap_km2: 3152.9, p10: 1227, p50: 3470, p90: 5111 }, { year: 1700, mean_density_cap_km2: 3181.3, p10: 1227, p50: 2775, p90: 5111 },
        { year: 1850, mean_density_cap_km2: 2741.2, p10: 852, p50: 3407, p90: 5723 }, { year: 1900, mean_density_cap_km2: 2171.3, p10: 562, p50: 3384, p90: 5345 },
        { year: 1950, mean_density_cap_km2: 3591.2, p10: 1534, p50: 4154, p90: 7949 }, { year: 2000, mean_density_cap_km2: 5415.0, p10: 1435, p50: 5794, p90: 12021 },
        { year: 2015, mean_density_cap_km2: 5402.4, p10: 1549, p50: 5505, p90: 10740 }, { year: 2025, mean_density_cap_km2: 5330.9, p10: null, p50: null, p90: null },
      ],
      equation_summary: "rho_urb(c,t) = rho_urb(c,2000)*f_bell(t; t_peak, sigma_pre, sigma_post), capturing compact ancient/medieval cities, early-industrial suburbanisation troughs (~1850-1920 CE), and late-20th-century densification.",
      regional_bell_modifiers: {
        africa: { anchor_2000_cap_km2: 5800, pre_industrial_ratio: 0.72, trough_1900_ratio: 0.48 }, asia_east_south: { anchor_2000_cap_km2: 7200, pre_industrial_ratio: 0.85, trough_1900_ratio: 0.52 },
        europe: { anchor_2000_cap_km2: 4200, pre_industrial_ratio: 0.90, trough_1900_ratio: 0.60 }, latin_america: { anchor_2000_cap_km2: 5600, pre_industrial_ratio: 0.65, trough_1900_ratio: 0.45 },
        north_america: { anchor_2000_cap_km2: 2600, pre_industrial_ratio: 0.80, trough_1900_ratio: 0.55 }, oceania_sids: { anchor_2000_cap_km2: 2400, pre_industrial_ratio: 0.60, trough_1900_ratio: 0.42 },
      },
    };

    //Return statement
    return {
      citation: "Klein Goldewijk, K., Beusen, A., Doelman, J., & Stehfest, E. (2017). Anthropogenic land use estimates for the Holocene - HYDE 3.2. Earth Syst. Sci. Data, 9, 927-953.",
      global_benchmarks_table6: global_benchmarks_table6,
      per_capita_curve_shapes: per_capita_curve_shapes,
      regional_per_capita_priors: regional_per_capita_priors,
      uncertainty_bands_pct: uncertainty_bands_pct,
      urban_density_bell_curve: urban_density_bell_curve,
    };
  }

  /**
   * Compiles structured scholarly literature table for IMSET Eurasian radiocarbon agricultural onset.
   *
   * @returns {Object}
   */
  static buildImsetEurasianOnsetTable () {
    //Declare local instance variables
    let citations = [
      "Vander Linden, M., & Silva, F. (2021). Dispersals as demographic processes: Testing and explaining the spread of the Neolithic in Europe and North Africa. Documenta Praehistorica, 48.",
      "Klein Goldewijk, K. (2022/2023). README release HYDE version 3.3: Radiocarbon data from the IMSET project (Marc Vander Linden, pers. comm.) for Eurasian onset of agriculture.",
      "Shennan, S., Downey, S. S., Timpson, A., et al. (2013). Regional population collapse followed initial agriculture booms in mid-Holocene Europe. Nature Communications, 4, 2486.",
      "Fuller, D. Q., Denham, T., Arroyo-Kalin, M., et al. (2014). Convergent evolution and parallelism in plant domestication revealed by an expanding archaeological record. PNAS, 111(17), 6147-6152.",
      "Liu, X., Jones, P. J., Motuzaite Matuzeviciute, G., et al. (2019). From ecological opportunism to multi-cropping: Mapping food globalisation in prehistory. Quaternary Science Reviews, 206, 21-28.",
    ];
    let regions = [
      { region_id: "levant_fertile_crescent", macro_region: "Southwest Asia", bbox_lat_lon: [29.0, 38.5, 34.0, 48.0], agriculture_onset_bce_range: [-9500, -8500], median_onset_year: -9000, pastoralism_onset_year: -8500, diffusion_rate_km_per_yr: 0.8, primary_domesticates: ["einkorn", "emmer", "barley", "lentil", "pea", "sheep", "goat"] },
      { region_id: "anatolia", macro_region: "Anatolia", bbox_lat_lon: [36.0, 42.0, 26.0, 42.0], agriculture_onset_bce_range: [-8500, -7800], median_onset_year: -8000, pastoralism_onset_year: -7800, diffusion_rate_km_per_yr: 1.0, primary_domesticates: ["emmer", "einkorn", "barley", "sheep", "goat", "cattle"] },
      { region_id: "balkans_and_greece", macro_region: "Southeastern Europe", bbox_lat_lon: [36.5, 46.5, 19.0, 30.0], agriculture_onset_bce_range: [-6600, -6000], median_onset_year: -6500, pastoralism_onset_year: -6300, diffusion_rate_km_per_yr: 1.3, primary_domesticates: ["wheat", "barley", "pulses", "sheep", "goat", "cattle", "pig"] },
      { region_id: "central_and_western_europe", macro_region: "Central & Western Europe", bbox_lat_lon: [42.0, 60.0, -10.0, 24.0], agriculture_onset_bce_range: [-5500, -4000], median_onset_year: -5200, pastoralism_onset_year: -5000, diffusion_rate_km_per_yr: 1.8, primary_domesticates: ["emmer", "einkorn", "barley", "flax", "cattle", "pig", "sheep"] },
      { region_id: "indus_and_south_asia", macro_region: "South Asia", bbox_lat_lon: [8.0, 35.0, 61.0, 92.0], agriculture_onset_bce_range: [-7000, -3500], median_onset_year: -5500, pastoralism_onset_year: -5500, diffusion_rate_km_per_yr: 0.9, primary_domesticates: ["barley", "wheat", "zebu_cattle", "rice", "millets", "pulses"] },
      { region_id: "yangtze_and_yellow_river", macro_region: "East Asia", bbox_lat_lon: [24.0, 42.0, 102.0, 123.0], agriculture_onset_bce_range: [-7000, -5000], median_onset_year: -6200, pastoralism_onset_year: -4000, diffusion_rate_km_per_yr: 1.1, primary_domesticates: ["japonica_rice", "foxtail_millet", "broomcorn_millet", "pig", "soybean"] },
      { region_id: "eurasian_steppe_pastoralism", macro_region: "Eurasian Steppe", bbox_lat_lon: [42.0, 56.0, 28.0, 110.0], agriculture_onset_bce_range: [-4500, -3000], median_onset_year: -3800, pastoralism_onset_year: -4500, diffusion_rate_km_per_yr: 2.5, primary_domesticates: ["horse", "sheep", "goat", "cattle", "broomcorn_millet"] },
      { region_id: "east_asian_periphery_and_se_asia", macro_region: "East Asian Periphery & SE Asia", bbox_lat_lon: [-10.0, 38.0, 95.0, 145.0], agriculture_onset_bce_range: [-3500, -1500], median_onset_year: -2200, pastoralism_onset_year: -2000, diffusion_rate_km_per_yr: 1.2, primary_domesticates: ["rice", "millet", "taro", "yam", "pig", "chicken"] },
    ];

    //Return statement
    return { citations: citations, regions: regions };
  }

  /**
   * Compiles structured literature and empirical priors for shifting cultivation
   * (Heinimann et al. 2017, Butler 1980, Hurtt et al. 2020 LUH2, HYDE 3.3).
   *
   * @returns {Object}
   */
  static buildShiftingCultivationTable () {
    //Declare local instance variables
    let citations = [
      "Heinimann, A., Mertz, O., Frolking, S., Egelund Christensen, A., Hurni, K., Sedano, F., ... & Hurtt, G. (2017). A global view of shifting cultivation: Recent, current, and future extent. PLOS ONE, 12(9), e0184479.",
      "Butler, J. H. (1980). Economic Geography: Spatial and Environmental Aspects of Economic Activity. John Wiley & Sons (primitive subsistence agriculture global mask).",
      "Hurtt, G. C., Chini, L., Sahajpal, R., et al. (2020). Harmonization of global land use change and management for the period 850-2100 (LUH2). Geosci. Model Dev., 13, 5425-5464.",
    ];
    let holdridge_lifezone_weights = {
      "0_Water_or_polar_ice": 0.0, "14_CoolTemp_Moist_Forest": 0.3, "15_CoolTemp_Wet_Forest": 0.25, "16_CoolTemp_Rain_Forest": 0.2,
      "20_WarmTemp_Dry_Forest": 0.35, "21_WarmTemp_Moist_Forest": 0.45, "22_WarmTemp_Wet_Forest": 0.4, "23_WarmTemp_Rain_Forest": 0.3,
      "25_Subtrop_Desert_Scrub": 0.06, "26_Subtrop_Thorn_Woodland": 0.15, "27_Subtrop_Dry_Forest": 0.75, "28_Subtrop_Moist_Forest": 0.85,
      "29_Subtrop_Wet_Forest": 0.8, "30_Subtrop_Rain_Forest": 0.7, "32_Trop_Desert_Scrub": 0.08, "33_Trop_Thorn_Woodland": 0.2,
      "34_Trop_Very_Dry_Forest": 0.8, "35_Trop_Dry_Forest": 0.95, "36_Trop_Moist_Forest": 1.0, "37_Trop_Wet_Forest": 0.9,
      "38_Trop_Rain_Forest": 0.85, other_terrestrial_fallback: 0.02,
    };
    let hyde33_global_benchmarks_mha = {
      "-10000": 0.0, "-8000": 0.0, "-7000": 62.429, "-6000": 75.015, "-5000": 89.052, "-4000": 245.659, "-3000": 309.471,
      "-1000": 589.519, "0": 766.31, "1000": 1067.77, "1500": 1345.61, "1700": 975.98, "1850": 1316.54, "1900": 982.67,
      "1950": 648.8, "1980": 448.36, "2000": 314.94, "2010": 248.2, "2015": 241.126, "2020": 233.845, "2023": 229.224,
    };
    let post_2023_annual_decay_rates_pct = {
      africa: { hyde33_2015_2023_pct_yr: 0.77, steering_projection_pct_yr: 0.66 },
      americas: { hyde33_2015_2023_pct_yr: -1.5, steering_projection_pct_yr: -1.5 },
      asia_pacific: { hyde33_2015_2023_pct_yr: -2.45, steering_projection_pct_yr: -3.0 },
      global: { hyde33_2015_2023_pct_yr: -0.63, steering_projection_pct_yr: -0.63 },
      rest: { hyde33_2015_2023_pct_yr: -1.0, steering_projection_pct_yr: -1.0 },
    };
    let regional_shares_heinimann_2017 = {
      africa: 0.37, americas: 0.41, asia_pacific: 0.22,
      butler_1980_legacy_global_mha: 1000.0, heinimann_2017_global_mha: 280.0,
      hyde33_2023_mha: { africa: 111.428, americas: 80.218, asia_pacific: 37.578, global: 229.224 },
      tropical_1deg_cells_active_share: 0.62,
    };
    let rotation_and_fallow = {
      active_cultivation_years: 1.0, active_cultivation_years_range: [1.0, 2.0],
      active_field_fraction_of_landscape: 0.0909, fallow_cycle_years_luh2: 10.0,
      fallow_cycle_years_range: [5.0, 20.0], fallow_fraction_of_landscape: 0.9091,
      fallow_to_cultivation_ratio: 10.0,
    };
    let terrain_and_climate_weights = {
      elevation_taper_equation: "1 / (1 + exp((elev_m - 2200) / 350))",
      elevation_taper_lower_m: 1800.0, elevation_taper_midpoint_m: 2200.0,
      elevation_taper_scale_m: 350.0, elevation_taper_upper_m: 3200.0,
      pycnophylactic_block_drift_cap: 0.04, pycnophylactic_sigma_cells: 2.5,
      rural_density_floor: 0.2, rural_density_half_saturation_cap_km2: 5.0,
      slope_sigma_deg: 3.5, slope_taper_equation: "exp(-0.5 * (slope_deg / 3.5)^2)",
    };
    let tropical_island_swidden_presence = [
      { island_or_region: "Melanesia", countries_included: ["PNG", "SLB", "VUT", "NCL"], swidden_present: true, onset_year: -3000, fallow_cycle_years: 12.0, primary_system: "taro_yam_agroforestry", status: "persistent" },
      { island_or_region: "Fiji", countries_included: ["FJI"], swidden_present: true, onset_year: -1000, fallow_cycle_years: 10.0, primary_system: "taro_cassava_yam_bush_fallow", status: "declining" },
      { island_or_region: "Samoa", countries_included: ["WSM", "ASM"], swidden_present: true, onset_year: -1000, fallow_cycle_years: 8.0, primary_system: "taro_breadfruit_bush_fallow", status: "declining" },
      { island_or_region: "Tonga", countries_included: ["TON"], swidden_present: true, onset_year: -1000, fallow_cycle_years: 7.0, primary_system: "yam_taro_coconut_fallow", status: "declining_semi_permanent" },
      { island_or_region: "Micronesia", countries_included: ["FSM", "PLW"], swidden_present: true, onset_year: -1500, fallow_cycle_years: 9.0, primary_system: "agroforestry_yam_taro", status: "localised" },
      { island_or_region: "Madagascar", countries_included: ["MDG"], swidden_present: true, onset_year: 500, fallow_cycle_years: 8.0, primary_system: "tavy_upland_rice_maize", status: "persistent_expanding" },
      { island_or_region: "Borneo", countries_included: ["IDN", "MYS", "BRN"], swidden_present: true, onset_year: -2000, fallow_cycle_years: 12.0, primary_system: "ladang_upland_rice", status: "rapidly_declining_oil_palm_transition" },
      { island_or_region: "Sumatra", countries_included: ["IDN"], swidden_present: true, onset_year: -2000, fallow_cycle_years: 10.0, primary_system: "ladang_rubber_agroforestry", status: "rapidly_declining" },
      { island_or_region: "Philippines", countries_included: ["PHL"], swidden_present: true, onset_year: -2000, fallow_cycle_years: 9.0, primary_system: "kaingin_upland_rice_maize", status: "declining_upland_remnants" },
    ];

    //Return statement
    return {
      citations: citations,
      holdridge_lifezone_weights: holdridge_lifezone_weights,
      hyde33_global_benchmarks_mha: hyde33_global_benchmarks_mha,
      post_2023_annual_decay_rates_pct: post_2023_annual_decay_rates_pct,
      regional_shares_heinimann_2017: regional_shares_heinimann_2017,
      rotation_and_fallow: rotation_and_fallow,
      terrain_and_climate_weights: terrain_and_climate_weights,
      tropical_island_swidden_presence: tropical_island_swidden_presence,
    };
  }

  /**
   * Computes a hex SHA-256 checksum for an existing file on disk.
   *
   * @param {string} arg0_file_path
   *
   * @returns {string}
   */
  static computeSha256 (arg0_file_path) {
    //Convert from parameters
    let file_path = arg0_file_path;

    //Declare local instance variables
    let hash = crypto.createHash("sha256");

    if (!fs.existsSync(file_path)) {
      console.error(`[ArchaeoHistorical] Missing file for SHA-256: ${file_path}`);
      return "";
    }

    hash.update(fs.readFileSync(file_path));

    //Return statement
    return hash.digest("hex");
  }

  /**
   * Parses ArchaeoGLOBE consensus assessment CSV into regional onset years and intensity trajectories.
   *
   * @param {string} arg0_csv_path
   *
   * @returns {Object}
   */
  static parseArchaeoGlobe (arg0_csv_path) {
    //Convert from parameters
    let csv_path = arg0_csv_path;

    //Declare local instance variables
    let categories = [
      { id: "foraging", col_key: "fhg_col", default_val: "None", is_urban: false },
      { id: "extensive_agriculture", col_key: "exag_col", default_val: "None", is_urban: false },
      { id: "intensive_agriculture", col_key: "inag_col", default_val: "None", is_urban: false },
      { id: "pastoralism", col_key: "pas_col", default_val: "None", is_urban: false },
      { id: "urban", col_key: "urb_col", default_val: "Absent", is_urban: true },
    ];
    let landuse_score_map = { Common: 0.5, Minimal: 0.1, None: 0.0, Widespread: 1.0 };
    let midpoint_fraction_map = { Common: 0.105, Minimal: 0.005, None: 0.0, Widespread: 0.35 };
    let regions = [];
    let slice_defs = [
      { key: "10KBP", year: -8000, exag_col: "EXAGR_10KBP", fhg_col: "FHG_10KBP", inag_col: "INAG_10KBP", pas_col: "PAS_10KBP", urb_col: "URBAN_10kbp" },
      { key: "8KBP", year: -6000, exag_col: "EXAGR_8KBP", fhg_col: "FHG_8KBP", inag_col: "INAG_8KBP", pas_col: "PAS_8KBP", urb_col: "URBAN_8kbp" },
      { key: "6KBP", year: -4000, exag_col: "EXAGR_6KBP", fhg_col: "FHG_6KBP", inag_col: "INAG_6KBP", pas_col: "PAS_6KBP", urb_col: "URBAN_6kbp" },
      { key: "4KBP", year: -2000, exag_col: "EXAGR_4KBP", fhg_col: "FHG_4KBP", inag_col: "INAG_4KBP", pas_col: "PAS_4KBP", urb_col: "URBAN_4kbp" },
      { key: "3KBP", year: -1000, exag_col: "EXAGR_3KBP", fhg_col: "FHG_3KBP", inag_col: "INAG_3KBP", pas_col: "PAS_3KBP", urb_col: "URBAN_3kbp" },
      { key: "2KBP", year: 0, exag_col: "EXAG_2KBP", fhg_col: "FHG_2KBP", inag_col: "INAG_2KBP", pas_col: "PAS_2KBP", urb_col: "URBAN_2kbp" },
      { key: "1KBP", year: 1000, exag_col: "EXAG_1KBP", fhg_col: "FHG_1KBP", inag_col: "INAG_1KBP", pas_col: "PAS_1KBP", urb_col: "URBAN_1kbp" },
      { key: "1500CE", year: 1500, exag_col: "EXAG_1500CE", fhg_col: "FHG_1500CE", inag_col: "INAG_1500CE", pas_col: "PAS_1500CE", urb_col: "URBAN_1500CE" },
      { key: "1750CE", year: 1750, exag_col: "EXAG_1750CE", fhg_col: "FHG_1750CE", inag_col: "INAG_1750CE", pas_col: "PAS_1750CE", urb_col: "URBAN_1750CE" },
      { key: "1850CE", year: 1850, exag_col: "EXAG_1850CE", fhg_col: "FHG_1850CE", inag_col: "INAG_1850CE", pas_col: "PAS_1850CE", urb_col: "URBAN_1850CE" },
    ];
    let urban_score_map = { Absent: 0.0, Present: 1.0, Split: 0.5 };

    if (!fs.existsSync(csv_path)) {
      console.error(`[ArchaeoHistorical] ArchaeoGLOBE CSV not found: ${csv_path}`);
      return { region_count: 0, regions: [] };
    }

    let col_idx = {};
    let global_slice_counts = {};
    let lines = fs.readFileSync(csv_path, "utf8").trim().split(/\r?\n/);
    let header = this.parseCsvLine(lines[0], ",");

    for (let i = 0; i < header.length; i++)
      col_idx[header[i].trim()] = i;

    for (let i = 0; i < slice_defs.length; i++) {
      global_slice_counts[slice_defs[i].key] = {
        extensive_agriculture: { None: 0, Minimal: 0, Common: 0, Widespread: 0 },
        foraging: { None: 0, Minimal: 0, Common: 0, Widespread: 0 },
        intensive_agriculture: { None: 0, Minimal: 0, Common: 0, Widespread: 0 },
        pastoralism: { None: 0, Minimal: 0, Common: 0, Widespread: 0 },
        urban: { Absent: 0, Split: 0, Present: 0 },
        year: slice_defs[i].year,
      };
    }

    for (let i = 1; i < lines.length; i++) {
      let row = this.parseCsvLine(lines[i], ",");
      if (row.length < 10) continue;

      let label = row[col_idx.Label] ? row[col_idx.Label].trim() : "";
      let onset_years = {};
      let region_id = Number(row[col_idx.Region]);
      let trajectories = {};

      for (let x = 0; x < categories.length; x++) {
        onset_years[categories[x].id] = null;
        trajectories[categories[x].id] = [];
      }

      for (let x = 0; x < slice_defs.length; x++) {
        let sdef = slice_defs[x];
        let sc = global_slice_counts[sdef.key];

        for (let y = 0; y < categories.length; y++) {
          let cat = categories[y];
          let raw_val = row[col_idx[sdef[cat.col_key]]] ? row[col_idx[sdef[cat.col_key]]].trim() : cat.default_val;
          let score_map = cat.is_urban ? urban_score_map : landuse_score_map;
          let score = (score_map[raw_val] !== undefined) ? score_map[raw_val] : 0.0;
          let entry = { intensity: score, label: raw_val, slice: sdef.key, year: sdef.year };

          if (!cat.is_urban)
            entry.fraction_midpoint = (midpoint_fraction_map[raw_val] !== undefined) ? midpoint_fraction_map[raw_val] : 0.0;

          trajectories[cat.id].push(entry);

          if (onset_years[cat.id] === null && score > 0.0)
            onset_years[cat.id] = (cat.id === "foraging" && sdef.year === -8000) ? -10000 : sdef.year;
          if (sc[cat.id][raw_val] !== undefined)
            sc[cat.id][raw_val]++;
        }
      }

      regions.push({ label: label, onset_years: onset_years, region_id: region_id, trajectories: trajectories });
    }

    //Return statement
    return {
      citation: "Stephens, L., Fuller, D., Boivin, N., et al. (2019). Archaeological assessment reveals Earth's early transformation through land use. Science, 365(6456), 897-902.",
      global_slice_counts: global_slice_counts,
      intensity_scale: { land_use_scores: landuse_score_map, midpoint_area_fractions: midpoint_fraction_map, urban_scores: urban_score_map },
      region_count: regions.length, regions: regions, time_slices: slice_defs.map((arg0_s) => ({ key: arg0_s.key, year: arg0_s.year })),
    };
  }

  /**
   * Parses a single delimited CSV line respecting RFC-4180 double-quoted fields.
   *
   * @param {string} arg0_line
   * @param {string} [arg1_delimiter=","]
   *
   * @returns {Array<string>}
   */
  static parseCsvLine (arg0_line, arg1_delimiter) {
    //Convert from parameters
    let line = arg0_line ? String(arg0_line) : "";
    let delimiter = arg1_delimiter ? arg1_delimiter : ",";

    //Declare local instance variables
    let current = "";
    let in_quotes = false;
    let out = [];

    for (let i = 0; i < line.length; i++) {
      let ch = line[i];
      if (ch === "\"") {
        if (in_quotes && line[i + 1] === "\"") {
          current += "\"";
          i++;
        } else {
          in_quotes = !in_quotes;
        }
      } else if (ch === delimiter && !in_quotes) {
        out.push(current);
        current = "";
      } else {
        current += ch;
      }
    }
    out.push(current);

    //Return statement
    return out;
  }

  /**
   * Parses European-formatted numbers used in GHSL UCDB R2024A (dot thousands, comma decimals).
   *
   * @param {string} arg0_raw_text
   *
   * @returns {number|null}
   */
  static parseEuropeanNumber (arg0_raw_text) {
    //Convert from parameters
    let raw_text = arg0_raw_text;

    if (raw_text === undefined || raw_text === null) return null;

    //Declare local instance variables
    let trimmed = String(raw_text).trim();

    if (!trimmed || trimmed === "-" || trimmed === "#N/A") return null;

    let normalised = trimmed.replace(/\./g, "").replace(",", ".");
    let parsed = Number(normalised);

    //Return statement
    return Number.isFinite(parsed) ? parsed : null;
  }

  /**
   * Parses Gapminder country population CSV (1086-2100) including all 25 small island nations.
   *
   * @param {string} arg0_csv_path
   * @param {Array<Object>} arg1_sids_list
   *
   * @returns {Object}
   */
  static parseGapminderPopulation (arg0_csv_path, arg1_sids_list) {
    //Convert from parameters
    let csv_path = arg0_csv_path;
    let sids_list = Array.isArray(arg1_sids_list) ? arg1_sids_list : [];

    //Declare local instance variables
    let composite_isos = new Set(["CHESLO", "DEU_EAST", "DEU_WEST", "ERI_A_ETH", "KOREA_UNION", "SCG_EX_KOS", "USSR", "YEM_NORTH", "YEM_SOUTH"]);
    let countries = {};
    let global_totals_check = { "1800": 0, "1900": 0, "1950": 0, "2000": 0, "2025": 0, "2026": 0 };
    let max_year = -99999;
    let min_year = 99999;
    let pre_1800_milestones = [1100, 1200, 1300, 1400, 1500, 1600, 1700, 1710, 1720, 1730, 1740, 1750, 1760, 1770, 1780, 1790];
    let row_count = 0;

    if (!fs.existsSync(csv_path)) {
      console.error(`[ArchaeoHistorical] Gapminder CSV not found: ${csv_path}`);
      return { countries: {}, country_count: 0, small_island_coverage: [] };
    }

    let lines = fs.readFileSync(csv_path, "utf8").trim().split(/\r?\n/);

    for (let i = 1; i < lines.length; i++) {
      let parts = this.parseCsvLine(lines[i], ",");
      if (parts.length < 4) continue;

      let iso3 = parts[0].trim().toUpperCase();
      let name = parts[1].trim();
      let pop = Number(parts[3]);
      let year = Math.trunc(Number(parts[2]));

      if (!iso3 || !Number.isFinite(year) || !Number.isFinite(pop)) continue;

      row_count++;
      if (year < min_year) min_year = year;
      if (year > max_year) max_year = year;

      if (!countries[iso3]) {
        countries[iso3] = { annual_1800_2026: {}, earliest_population: pop, earliest_year: year, is_composite_aggregate: composite_isos.has(iso3), iso3: iso3, latest_year: year, name: name, pre_1800_series: {} };
      }

      let entry = countries[iso3];
      if (year < entry.earliest_year) {
        entry.earliest_year = year;
        entry.earliest_population = pop;
      }
      if (year > entry.latest_year) entry.latest_year = year;

      if (year < 1800) {
        if (pre_1800_milestones.includes(year) || year === entry.earliest_year)
          entry.pre_1800_series[String(year)] = pop;
      } else if (year >= 1800 && year <= 2026) {
        entry.annual_1800_2026[String(year)] = pop;
      }

      let yr_key = String(year);
      if (!entry.is_composite_aggregate && global_totals_check[yr_key] !== undefined)
        global_totals_check[yr_key] += pop;
    }

    let iso_keys = Object.keys(countries).sort();
    let small_island_coverage = [];
    let sorted_countries = {};

    for (let i = 0; i < iso_keys.length; i++)
      sorted_countries[iso_keys[i]] = countries[iso_keys[i]];

    for (let i = 0; i < sids_list.length; i++) {
      let sids = sids_list[i];
      let iso3 = String(sids.iso3 || "").toUpperCase();
      let rec = sorted_countries[iso3];
      let p2020 = rec ? rec.annual_1800_2026["2020"] : null;
      let p2025 = rec ? rec.annual_1800_2026["2025"] : null;
      let p2026 = rec ? rec.annual_1800_2026["2026"] : null;
      let growth_2020_2025 = (p2020 && p2025 && p2020 > 0) ? Number(((Math.pow(p2025/p2020, 0.2) - 1.0)*100.0).toFixed(4)) : null;
      let growth_2025_2026 = (p2025 && p2026 && p2025 > 0) ? Number((((p2026/p2025) - 1.0)*100.0).toFixed(4)) : null;

      small_island_coverage.push({
        earliest_year: rec ? rec.earliest_year : null, gapminder_name: rec ? rec.name : null,
        growth_2020_2025_pct_yr: growth_2020_2025, growth_2025_2026_pct: growth_2025_2026, iso3: iso3,
        pop_1800: rec ? (rec.annual_1800_2026["1800"] ?? null) : null, pop_1900: rec ? (rec.annual_1800_2026["1900"] ?? null) : null,
        pop_1950: rec ? (rec.annual_1800_2026["1950"] ?? null) : null, pop_2000: rec ? (rec.annual_1800_2026["2000"] ?? null) : null,
        pop_2025: p2025, pop_2026: p2026, present: Boolean(rec), region_name: sids.name, settlement_year: sids.settlement_year,
      });
    }

    //Return statement
    return {
      citation: "Gapminder Population v6 (2022-10-20) with pre-1800 historical series.",
      countries: sorted_countries, country_count: iso_keys.length, global_totals_check: global_totals_check,
      rows_parsed: row_count, small_island_coverage: small_island_coverage, year_range: [min_year, max_year],
    };
  }

  /**
   * Parses GHSL UCDB R2024A CSV into country- and macro-region urban area vs population scaling priors.
   *
   * @param {string} arg0_csv_path
   * @param {Object} arg1_name_to_iso3
   * @param {Array<Object>} arg2_sids_list
   *
   * @returns {Object}
   */
  static parseGhslUcdbScaling (arg0_csv_path, arg1_name_to_iso3, arg2_sids_list) {
    //Convert from parameters
    let csv_path = arg0_csv_path;
    let name_to_iso3 = arg1_name_to_iso3 ? arg1_name_to_iso3 : {};
    let sids_list = Array.isArray(arg2_sids_list) ? arg2_sids_list : [];

    //Declare local instance variables
    let country_accum = {};
    let epochs = [1975, 1980, 1985, 1990, 1995, 2000, 2005, 2010, 2015, 2020, 2025, 2030];
    let global_accum = {};
    let region_accum = {};
    let total_centres = 0;
    let unassigned_centres = 0;

    if (!fs.existsSync(csv_path)) {
      console.error(`[ArchaeoHistorical] GHSL UCDB CSV not found: ${csv_path}`);
      return { by_country: {}, by_region: {}, country_count: 0, total_centres_parsed: 0 };
    }

    let createEpochBucket = () => {
      let bucket = {};
      for (let i = 0; i < epochs.length; i++)
        bucket[String(epochs[i])] = { bus_km2: 0.0, buv_km3: 0.0, centres: 0, pop: 0.0, uca_km2: 0.0 };
      //Return statement
      return bucket;
    };

    let fitPowerLaw = (arg0_pairs) => {
      //Convert from parameters
      let pairs = arg0_pairs;
      if (!pairs || pairs.length < 3) return null;

      //Declare local instance variables
      let n = pairs.length;
      let sx = 0.0;
      let sxx = 0.0;
      let sxy = 0.0;
      let sy = 0.0;

      for (let i = 0; i < n; i++) {
        sx += pairs[i][0];
        sy += pairs[i][1];
        sxx += pairs[i][0]*pairs[i][0];
        sxy += pairs[i][0]*pairs[i][1];
      }

      let denom = n*sxx - sx*sx;
      if (Math.abs(denom) < 1e-12) return null;

      let slope = (n*sxy - sx*sy)/denom;
      let intercept = (sy - slope*sx)/n;

      //Return statement
      return { allometric_exponent_b: Number(slope.toFixed(4)), coefficient_k: Number(Math.exp(intercept).toFixed(6)), n_centres_2025: n };
    };

    let summariseEpochs = (arg0_bucket) => {
      //Convert from parameters
      let bucket = arg0_bucket;
      let out = {};

      for (let i = 0; i < epochs.length; i++) {
        let ep_str = String(epochs[i]);
        let b = bucket[ep_str];
        let bpc_m2 = (b.pop > 0.0) ? (b.bus_km2*1e6)/b.pop : null;
        let built_density = (b.bus_km2 > 0.0) ? b.pop/b.bus_km2 : null;
        let pop_density = (b.uca_km2 > 0.0) ? b.pop/b.uca_km2 : null;

        out[ep_str] = {
          built_per_cap_m2: (bpc_m2 !== null) ? Number(bpc_m2.toFixed(2)) : null, built_surface_density_cap_km2: (built_density !== null) ? Number(built_density.toFixed(2)) : null,
          built_up_surface_km2: Number(b.bus_km2.toFixed(3)), built_up_volume_km3: Number(b.buv_km3.toFixed(4)),
          centres_active: b.centres, mean_pop_density_cap_km2: (pop_density !== null) ? Number(pop_density.toFixed(2)) : null,
          total_pop: Math.round(b.pop), total_uca_km2: Number(b.uca_km2.toFixed(2)),
        };
      }
      //Return statement
      return out;
    };

    let col_idx = {};
    let lines = fs.readFileSync(csv_path, "utf8").trim().split(/\r?\n/);
    let header = this.parseCsvLine(lines[0], ";");

    for (let i = 0; i < header.length; i++)
      col_idx[header[i].trim()] = i;
    global_accum = createEpochBucket();

    for (let i = 1; i < lines.length; i++) {
      let row = this.parseCsvLine(lines[i], ";");
      if (row.length < 20) continue;
      total_centres++;

      let country_raw = row[col_idx.GC_CNT_GAD_2025] ? row[col_idx.GC_CNT_GAD_2025].trim() : "#N/A";
      let region_raw = row[col_idx.GC_DEV_USR_2025] ? row[col_idx.GC_DEV_USR_2025].trim() : "#N/A";

      if (!country_raw || country_raw === "#N/A") {
        unassigned_centres++;
        continue;
      }

      if (!country_accum[country_raw]) {
        country_accum[country_raw] = { country: country_raw, epochs: createEpochBucket(), iso3: name_to_iso3[country_raw.toLowerCase()] || null, region: region_raw, samples_2025_log_xy: [], total_centres: 0 };
      }
      country_accum[country_raw].total_centres++;

      if (region_raw && region_raw !== "#N/A") {
        if (!region_accum[region_raw])
          region_accum[region_raw] = { epochs: createEpochBucket(), region: region_raw, samples_2025_log_xy: [], total_centres: 0 };
        region_accum[region_raw].total_centres++;
      }

      for (let x = 0; x < epochs.length; x++) {
        let ep_str = String(epochs[x]);
        let bus_m2 = this.parseEuropeanNumber(row[col_idx[`MT_BUS_TOT_${ep_str}`]]);
        let buv_m3 = this.parseEuropeanNumber(row[col_idx[`MT_BUV_TOT_${ep_str}`]]);
        let pop = this.parseEuropeanNumber(row[col_idx[`MT_POP_TOT_${ep_str}`]]);
        let uca = this.parseEuropeanNumber(row[col_idx[`MT_UCA_KM2_${ep_str}`]]);

        if (uca === null && pop === null) continue;

        let targets = [global_accum[ep_str], country_accum[country_raw].epochs[ep_str]];
        if (region_raw && region_raw !== "#N/A")
          targets.push(region_accum[region_raw].epochs[ep_str]);

        for (let y = 0; y < targets.length; y++) {
          targets[y].bus_km2 += (bus_m2 !== null) ? bus_m2/1e6 : 0.0;
          targets[y].buv_km3 += (buv_m3 !== null) ? buv_m3/1e9 : 0.0;
          targets[y].centres++;
          targets[y].pop += (pop !== null) ? pop : 0.0;
          targets[y].uca_km2 += (uca !== null) ? uca : 0.0;
        }

        if (ep_str === "2025" && uca !== null && pop !== null && uca > 0.0 && pop > 0.0) {
          let pair = [Math.log(pop), Math.log(uca)];
          country_accum[country_raw].samples_2025_log_xy.push(pair);
          if (region_raw && region_raw !== "#N/A")
            region_accum[region_raw].samples_2025_log_xy.push(pair);
        }
      }
    }

    let by_country = {};
    let by_iso3 = {};
    let by_region = {};
    let country_names = Object.keys(country_accum).sort();
    let region_names = Object.keys(region_accum).sort();
    let sids_ghsl_status = [];

    for (let i = 0; i < country_names.length; i++) {
      let cname = country_names[i];
      let cobj = country_accum[cname];
      let ep_summary = summariseEpochs(cobj.epochs);
      let p25 = ep_summary["2025"] ? ep_summary["2025"].total_pop : 0;
      let p30 = ep_summary["2030"] ? ep_summary["2030"].total_pop : 0;
      let u25 = ep_summary["2025"] ? ep_summary["2025"].built_up_surface_km2 : 0;
      let u30 = ep_summary["2030"] ? ep_summary["2030"].built_up_surface_km2 : 0;

      let rec = {
        area_pop_power_law_2025: fitPowerLaw(cobj.samples_2025_log_xy), country: cname, epochs: ep_summary,
        growth_2025_2030_pct_yr: {
          built_up_surface: (u25 > 0 && u30 > 0) ? Number(((Math.pow(u30/u25, 0.2) - 1.0)*100.0).toFixed(4)) : null,
          urban_pop: (p25 > 0 && p30 > 0) ? Number(((Math.pow(p30/p25, 0.2) - 1.0)*100.0).toFixed(4)) : null,
        },
        iso3: cobj.iso3, region: cobj.region, total_centres: cobj.total_centres,
      };
      by_country[cname] = rec;
      if (cobj.iso3) by_iso3[cobj.iso3] = rec;
    }

    for (let i = 0; i < region_names.length; i++) {
      let rname = region_names[i];
      let robj = region_accum[rname];
      by_region[rname] = { area_pop_power_law_2025: fitPowerLaw(robj.samples_2025_log_xy), epochs: summariseEpochs(robj.epochs), region: rname, total_centres: robj.total_centres };
    }

    for (let i = 0; i < sids_list.length; i++) {
      let sids = sids_list[i];
      let iso3 = String(sids.iso3 || "").toUpperCase();
      let direct = by_iso3[iso3] || null;
      sids_ghsl_status.push({
        direct_ucdb_match: Boolean(direct), fallback_macro_region: direct ? direct.region : "Oceania", iso3: iso3, region_name: sids.name,
        ucdb_centres_2025: direct ? direct.epochs["2025"].centres_active : 0, ucdb_pop_2025: direct ? direct.epochs["2025"].total_pop : 0,
        ucdb_uca_2025_km2: direct ? direct.epochs["2025"].total_uca_km2 : 0,
      });
    }

    //Return statement
    return {
      by_country: by_country, by_iso3_index: Object.keys(by_iso3).sort(), by_region: by_region,
      citation: "Joint Research Centre (JRC) European Commission: GHS Urban Centre Database R2024A (GHS_UCDB_MTUC_GLOBE_R2024A).",
      country_count: country_names.length, epochs: epochs, global_totals_by_epoch: summariseEpochs(global_accum),
      iso3_matched_countries: Object.keys(by_iso3).length, region_count: region_names.length,
      small_island_ucdb_status: sids_ghsl_status, total_centres_parsed: total_centres, unassigned_centres_skipped: unassigned_centres,
    };
  }

  /**
   * Parses global_population_estimates.json5 and derives pre-1800 consensus anchors + BCE centennial weights.
   *
   * @param {string} arg0_json5_path
   *
   * @returns {Object}
   */
  static parseGlobalPopulationAnchors (arg0_json5_path) {
    //Convert from parameters
    let json5_path = arg0_json5_path;

    //Declare local instance variables
    let bce_interp = null;
    let parsed = null;
    let series_summaries = {};

    if (!fs.existsSync(json5_path)) {
      console.error(`[ArchaeoHistorical] Global population JSON5 not found: ${json5_path}`);
      return { bce_centennial_weights: [], series_count: 0 };
    }

    parsed = JSON5.parse(fs.readFileSync(json5_path, "utf8"));
    let series_keys = Object.keys(parsed).sort();

    for (let i = 0; i < series_keys.length; i++) {
      let key = series_keys[i];
      let yrs = Object.keys(parsed[key]).map((arg0_y) => Number(arg0_y)).sort((arg0_a, arg1_b) => arg0_a - arg1_b);
      series_summaries[key] = { max_year: yrs[yrs.length - 1], min_year: yrs[0], point_count: yrs.length };
    }

    bce_interp = this.buildBceCentennialWeights(parsed);

    //Return statement
    return {
      anchors_millennial: bce_interp.anchors_millennial,
      bce_centennial_weights: bce_interp.centennial_weights,
      citation: "Compiled pre-1800 & modern global population estimates (McEvedy & Jones 1978, Biraben 1980, HYDE 2010, Durand 1974/1977, Clark 1967, Kremer 1993, Kapitsa 1997, Maddison, PRB, UN, US Census Bureau, Gapminder, Macrotrends 2025).",
      series: parsed,
      series_count: series_keys.length,
      series_summaries: series_summaries,
      units: "millions",
    };
  }

  /**
   * Builds a lowercase country-name to ISO3 lookup from iso2_geocodes.csv, Gapminder names, and GHSL aliases.
   *
   * @param {string} arg0_iso_csv_path
   * @param {Object} arg1_gapminder_countries
   *
   * @returns {Object}
   */
  static parseIsoCountryLookup (arg0_iso_csv_path, arg1_gapminder_countries) {
    //Convert from parameters
    let iso_csv_path = arg0_iso_csv_path;
    let gapminder_countries = arg1_gapminder_countries ? arg1_gapminder_countries : {};

    //Declare local instance variables
    let aliases = {
      "curaçao": "CUW", "czechia": "CZE", "democratic republic of the congo": "COD", "méxico": "MEX",
      "north korea": "PRK", "north macedonia": "MKD", "northern cyprus": "XNC", "palestine": "PSE",
      "republic of the congo": "COG", "réunion": "REU", "south korea": "KOR", "são tomé and príncipe": "STP",
    };
    let lookup = {};

    if (fs.existsSync(iso_csv_path)) {
      let lines = fs.readFileSync(iso_csv_path, "utf8").trim().split(/\r?\n/);
      for (let i = 1; i < lines.length; i++) {
        let p = lines[i].split(";");
        if (p.length >= 3 && p[1] && p[2])
          lookup[p[2].trim().toLowerCase()] = p[1].trim().toUpperCase();
      }
    }

    let gm_keys = Object.keys(gapminder_countries);
    for (let i = 0; i < gm_keys.length; i++) {
      let g = gapminder_countries[gm_keys[i]];
      if (g && g.name && g.iso3)
        lookup[g.name.trim().toLowerCase()] = g.iso3.trim().toUpperCase();
    }

    let alias_keys = Object.keys(aliases);
    for (let i = 0; i < alias_keys.length; i++)
      lookup[alias_keys[i]] = aliases[alias_keys[i]];

    //Return statement
    return lookup;
  }

  /**
   * Executes Pass-2 extraction and writes archaeo_historical_priors.json and _manifest_part_archaeo.json.
   *
   * @param {Object} [arg0_options]
   *  @param {boolean} [arg0_options.quiet=false]
   *
   * @returns {Object}
   */
  static run (arg0_options) {
    //Convert from parameters
    let options = arg0_options ? arg0_options : {};

    //Initialise options
    if (options.quiet === undefined) options.quiet = false;

    //Declare local instance variables
    let cfg = GeoGridUtils.loadConfig("landuse_config.json5");
    let paths = GeoGridUtils.resolveLandusePaths("cropland");
    let archaeoglobe_path = path.resolve(paths.base_dir, cfg.sources.archaeoglobe_csv_rel);
    let gapminder_path = path.resolve(paths.base_dir, cfg.sources.gapminder_pop_csv_rel);
    let ghsl_ucdb_path = path.resolve(paths.base_dir, cfg.sources.ghsl_ucdb_csv_rel);
    let global_pop_path = path.resolve(paths.base_dir, cfg.sources.global_pop_json5_rel);
    let iso_geocodes_path = path.resolve(paths.base_dir, cfg.sources.iso2_geocodes_csv_rel);
    let manifest_out_path = path.join(paths.raw_dir, "_manifest_part_archaeo.json");
    let priors_out_path = path.join(paths.raw_dir, "archaeo_historical_priors.json");

    if (!fs.existsSync(paths.raw_dir))
      fs.mkdirSync(paths.raw_dir, { recursive: true });

    let archaeoglobe = this.parseArchaeoGlobe(archaeoglobe_path);
    let gapminder_population = this.parseGapminderPopulation(gapminder_path, cfg.small_island_regions);
    let global_population_anchors = this.parseGlobalPopulationAnchors(global_pop_path);
    let iso_lookup = this.parseIsoCountryLookup(iso_geocodes_path, gapminder_population.countries);
    let ghsl_urban_scaling = this.parseGhslUcdbScaling(ghsl_ucdb_path, iso_lookup, cfg.small_island_regions);
    let hyde_historical_curves = this.buildHydeHistoricalCurvesTable();
    let imset_eurasian_onset = this.buildImsetEurasianOnsetTable();
    let shifting_cultivation_priors = this.buildShiftingCultivationTable();

    let payload = {
      archaeoglobe: archaeoglobe, gapminder_population: gapminder_population, ghsl_urban_scaling: ghsl_urban_scaling,
      global_population_anchors: global_population_anchors, hyde_historical_curves: hyde_historical_curves, imset_eurasian_onset: imset_eurasian_onset,
      metadata: { generated_at: new Date().toISOString(), schema_version: "1.0.0", small_island_regions_configured: cfg.small_island_regions.length, source_script: "landuse/pipeline/extractors/extract_archaeo_historical.js" },
      shifting_cultivation_priors: shifting_cultivation_priors,
    };

    fs.writeFileSync(priors_out_path, JSON.stringify(payload, null, 2), "utf8");

    let priors_stat = fs.statSync(priors_out_path);
    let sids_gapminder_present = gapminder_population.small_island_coverage.filter((arg0_s) => arg0_s.present).length;

    let manifest = {
      datasets: [
        { id: "archaeoglobe_consensus", kind: "local_csv", records: archaeoglobe.region_count, sha256: this.computeSha256(archaeoglobe_path), source_rel: cfg.sources.archaeoglobe_csv_rel, status: "extracted", time_slices: archaeoglobe.time_slices.length },
        { id: "gapminder_country_population", kind: "local_csv", records: gapminder_population.country_count, rows_parsed: gapminder_population.rows_parsed, sha256: this.computeSha256(gapminder_path), small_island_regions_matched: sids_gapminder_present, source_rel: cfg.sources.gapminder_pop_csv_rel, status: "extracted", year_range: gapminder_population.year_range },
        { id: "global_population_anchors", kind: "local_json5", records: global_population_anchors.series_count, bce_centennial_steps: global_population_anchors.bce_centennial_weights.length, sha256: this.computeSha256(global_pop_path), source_rel: cfg.sources.global_pop_json5_rel, status: "extracted" },
        { id: "ghsl_ucdb_mtuc_2024a", kind: "local_csv", centres_parsed: ghsl_urban_scaling.total_centres_parsed, countries: ghsl_urban_scaling.country_count, iso3_matched_countries: ghsl_urban_scaling.iso3_matched_countries, macro_regions: ghsl_urban_scaling.region_count, sha256: this.computeSha256(ghsl_ucdb_path), source_rel: cfg.sources.ghsl_ucdb_csv_rel, status: "extracted" },
        { id: "imset_eurasian_onset_literature", kind: "scholarly_table", records: imset_eurasian_onset.regions.length, status: "compiled" },
        { id: "hyde_per_capita_and_urban_density_curves", kind: "scholarly_table", records: hyde_historical_curves.regional_per_capita_priors.length, status: "compiled" },
        { id: "shifting_cultivation_literature_priors", kind: "scholarly_table", records: shifting_cultivation_priors.tropical_island_swidden_presence.length, status: "compiled" },
      ],
      extractor: "landuse/pipeline/extractors/extract_archaeo_historical.js",
      generated_at: payload.metadata.generated_at,
      output_bytes: priors_stat.size,
      output_file: "landuse/1.raw_data/archaeo_historical_priors.json",
      output_sha256: this.computeSha256(priors_out_path),
      part: "archaeo_historical",
      verification: {
        archaeoglobe_regions: archaeoglobe.region_count, bce_centennial_weights_count: global_population_anchors.bce_centennial_weights.length,
        gapminder_countries: gapminder_population.country_count, gapminder_sids_matched: `${sids_gapminder_present}/${cfg.small_island_regions.length}`,
        ghsl_centres: ghsl_urban_scaling.total_centres_parsed, ghsl_countries: ghsl_urban_scaling.country_count,
        ghsl_iso3_matched: ghsl_urban_scaling.iso3_matched_countries, imset_regions: imset_eurasian_onset.regions.length,
        shifting_island_profiles: shifting_cultivation_priors.tropical_island_swidden_presence.length,
      },
    };

    fs.writeFileSync(manifest_out_path, JSON.stringify(manifest, null, 2), "utf8");

    if (!options.quiet) {
      console.log(`[ArchaeoHistorical] Wrote ${priors_out_path} (${(priors_stat.size/1e6).toFixed(2)} MB)`);
      console.log(`[ArchaeoHistorical] Wrote ${manifest_out_path}`);
      console.log("[ArchaeoHistorical] Verification:", JSON.stringify(manifest.verification, null, 2));
    }

    //Return statement
    return { manifest: manifest, manifest_path: manifest_out_path, priors_path: priors_out_path };
  }
}

if (require.main === module)
  ArchaeoHistoricalExtractor.run();

module.exports = ArchaeoHistoricalExtractor;
