"use strict";

/**
 * Empirical, archaeological, and scholarly reference tables for Pass-2 extraction
 * covering irrigation utilisation ratios, pre-1960 regional hydraulic curves, rice
 * multi-cropping indices and Holocene diffusion, Yu et al. China cropland series,
 * and all 25 small-island/marginal territory priors from landuse_config.json5.
 */
class SubnationalReferenceTables {
  /**
   * Returns Holocene rice domestication and regional diffusion onset curves plus
   * HYDE 3.2 / Fuller et al. (2011) physical rice area benchmarks (Mha).
   *
   * @returns {Object}
   */
  static getHoloceneRiceDiffusionCurves () {
    //Declare local instance variables
    let payload = {
      sources: [
        "Fuller et al. (2007), Antiquity 81(312):316-331",
        "Fuller et al. (2011), The Holocene 21(5):743-759",
        "Fuller and Qin (2011), World Archaeology 41(1):88-111",
        "Klein Goldewijk et al. (2017), Earth Syst. Sci. Data 9:927-953 (Table 4 & Fig. 6)",
        "Widgren (2015), Historical Geography 1000 CE Rice Distribution",
        "Zhang and Wang (1998), Antiquity 72(278):897-901"
      ],
      global_physical_benchmarks_mha: {
        "-8000": 0.004,
        "-6000": 0.02,
        "-4000": 0.11,
        "-3000": 0.22,
        "-2000": 0.49,
        "-1000": 0.93,
        "0": 2.62,
        "1000": 4.80,
        "1500": 8.70,
        "1850": 28.38,
        "1900": 40.50,
        "1930": 55.94,
        "1960": 93.83,
        "2000": 109.89,
        "2015": 118.29
      },
      fuller_2011_benchmarks_mha: {
        "-4000": 0.10,
        "-3000": 0.20,
        "-2000": 0.50,
        "-1000": 0.80,
        "0": 2.50
      },
      regional_onset_diffusion: [
        {
          region: "Lower_Yangtze",
          species: "Oryza sativa subsp. japonica",
          initial_cultivation_year: -6000,
          systematic_domestication_year: -4000,
          dominant_system: "wetland_paddy",
          trajectory_mha: { "-6000": 0.004, "-4000": 0.02, "-2000": 0.11, "0": 1.00, "1000": 1.18, "1500": 3.19 }
        },
        {
          region: "Middle_Yangtze_and_Huai",
          species: "Oryza sativa subsp. japonica",
          initial_cultivation_year: -5500,
          systematic_domestication_year: -3500,
          dominant_system: "wetland_paddy",
          trajectory_mha: { "-5000": 0.002, "-3000": 0.03, "-1000": 0.09, "0": 0.35, "1000": 0.55, "1500": 1.40 }
        },
        {
          region: "South_Asia_Ganges_Indus",
          species: "Oryza sativa subsp. indica",
          initial_cultivation_year: -4500,
          systematic_domestication_year: -2000,
          dominant_system: "rainfed_and_floodplain",
          trajectory_mha: { "-4000": 0.08, "-3000": 0.16, "-2000": 0.31, "-1000": 0.60, "0": 1.18, "1000": 1.95, "1500": 2.35 }
        },
        {
          region: "Mainland_Southeast_Asia",
          species: "Oryza sativa (japonica -> indica admixture)",
          initial_cultivation_year: -2500,
          systematic_domestication_year: -1500,
          dominant_system: "rainfed_upland_and_delta",
          trajectory_mha: { "-4000": 0.01, "-2000": 0.06, "-1000": 0.15, "0": 0.36, "1000": 1.40, "1500": 2.49 }
        },
        {
          region: "Island_Southeast_Asia",
          species: "Oryza sativa (Austronesian dispersal)",
          initial_cultivation_year: -2000,
          systematic_domestication_year: -500,
          dominant_system: "swidden_and_terraced_sawah",
          trajectory_mha: { "-2000": 0.01, "-1000": 0.03, "0": 0.09, "1000": 0.45, "1500": 0.95 }
        },
        {
          region: "Korea_and_Japan",
          species: "Oryza sativa subsp. japonica (Mumun/Yayoi)",
          initial_cultivation_year: -1200,
          systematic_domestication_year: -400,
          dominant_system: "irrigated_paddy",
          trajectory_mha: { "-1000": 0.01, "0": 0.15, "1000": 0.55, "1500": 1.15 }
        },
        {
          region: "Near_East_Egypt_Mediterranean",
          species: "Oryza sativa (Persian/Roman/Islamic diffusion)",
          initial_cultivation_year: -500,
          systematic_domestication_year: 700,
          dominant_system: "irrigated_oasis_and_delta",
          trajectory_mha: { "-500": 0.002, "0": 0.07, "1000": 0.16, "1500": 0.20, "1850": 0.47 }
        },
        {
          region: "West_Africa_and_Madagascar",
          species: "Oryza glaberrima (Inner Niger Delta) + O. sativa (Madagascar/coastal)",
          initial_cultivation_year: -1500,
          systematic_domestication_year: -300,
          dominant_system: "rainfed_flood_recession_and_paddy",
          trajectory_mha: { "-1000": 0.002, "0": 0.01, "1000": 0.09, "1500": 0.42, "1850": 1.14 }
        },
        {
          region: "Americas",
          species: "Oryza sativa (colonial introduction)",
          initial_cultivation_year: 1650,
          systematic_domestication_year: 1700,
          dominant_system: "tidal_and_rainfed_upland",
          trajectory_mha: { "1500": 0.0, "1700": 0.02, "1850": 0.10, "1900": 0.55, "1960": 7.05 }
        }
      ]
    };

    //Return statement
    return payload;
  }


  /**
   * Returns canonical national AAI/AEI (actually irrigated to area equipped for irrigation)
   * utilisation ratios from Siebert et al. (2015) GMIA v5 / HID and HYDE 3.2 Supplement.
   *
   * @returns {Object}
   */
  static getNationalIrrigationRatios () {
    //Declare local instance variables
    let payload = {
      sources: [
        "Siebert et al. (2015), Hydrology and Earth System Sciences 19:1521-1545 (HID / GMIA v5)",
        "Siebert et al. (2013), Global Map of Irrigation Areas v5.0, FAO / Univ. Bonn",
        "Klein Goldewijk et al. (2017), Earth Syst. Sci. Data 9:927-953 (Sect. 2.3.3)"
      ],
      global_aei_vs_aai_benchmarks_mha: {
        "1900": { siebert_2015_aei: 63.0, siebert_2008_aai: 53.2, hyde32_aai: 47.5 },
        "1960": { siebert_2015_aei: 144.5, fao_2015_aei: 163.5, hyde32_aai: 133.2 },
        "2000": { siebert_2015_aei: 262.9, siebert_2008_aei: 278.9, hyde32_aai: 233.0, hyde35_aai: 237.858 },
        "2015": { fao_2015_aei: 288.9, hyde32_aai: 275.6 },
        "2025": { hyde35_aai: 302.644 }
      },
      default_regional_aai_aei_ratios: {
        "North_America": 0.83,
        "Latin_America": 0.85,
        "Europe": 0.72,
        "Former_USSR": 0.79,
        "North_Africa_Middle_East": 0.88,
        "Sub_Saharan_Africa": 0.76,
        "China": 0.84,
        "South_Asia": 0.92,
        "Southeast_Asia": 0.90,
        "Oceania_Pacific": 0.81,
        "Global_Weighted_Default": 0.85
      },
      gmia_v5_country_aai_aei_ratios: {
        "AFG": 0.56,
        "ARG": 0.82,
        "AUS": 0.81,
        "AZE": 0.92,
        "BGD": 0.93,
        "BRA": 0.88,
        "CAN": 0.80,
        "CHL": 0.86,
        "CHN": 0.84,
        "COL": 0.78,
        "CUB": 0.77,
        "DEU": 0.65,
        "DZA": 0.82,
        "ECU": 0.84,
        "EGY": 1.00,
        "ESP": 0.83,
        "ETH": 0.85,
        "FRA": 0.68,
        "GBR": 0.55,
        "GRC": 0.81,
        "IDN": 0.92,
        "IND": 0.91,
        "IRN": 0.85,
        "IRQ": 0.72,
        "ITA": 0.74,
        "JPN": 0.95,
        "KAZ": 0.76,
        "KGZ": 0.88,
        "KHM": 0.89,
        "KOR": 0.94,
        "LAO": 0.90,
        "LKA": 0.92,
        "MAR": 0.87,
        "MDG": 0.89,
        "MEX": 0.84,
        "MMR": 0.93,
        "MYS": 0.91,
        "NGA": 0.79,
        "NLD": 0.50,
        "NPL": 0.91,
        "NZL": 0.82,
        "PAK": 0.95,
        "PER": 0.82,
        "PHL": 0.91,
        "PRT": 0.75,
        "ROU": 0.45,
        "RUS": 0.62,
        "SAU": 0.91,
        "SDN": 0.74,
        "SYR": 0.88,
        "THA": 0.90,
        "TJK": 0.89,
        "TKM": 0.93,
        "TUN": 0.86,
        "TUR": 0.82,
        "UKR": 0.52,
        "USA": 0.83,
        "UZB": 0.90,
        "VEN": 0.76,
        "VNM": 0.94,
        "YEM": 0.85,
        "ZAF": 0.86
      }
    };

    //Return statement
    return payload;
  }


  /**
   * Returns regional pre-1960 irrigation expansion curves (Mha) across the 8 major
   * hydraulic civilisations and regions anchored to Siebert (2008), Freydank & Siebert (2008),
   * Siebert et al. (2015), Sojka et al. (2002), and HYDE 3.2 Table 3.
   *
   * @returns {Object}
   */
  static getRegionalIrrigationCurves () {
    //Declare local instance variables
    let payload = {
      sources: [
        "Freydank and Siebert (2008), Frankfurt Hydrology Paper 02",
        "Klein Goldewijk et al. (2017), Earth Syst. Sci. Data 9:927-953 (Table 3 & Sect. 4.3)",
        "Siebert (2008), Univ. Bonn Historical Irrigation Inventory",
        "Siebert et al. (2015), Hydrology and Earth System Sciences 19:1521-1545",
        "Sojka et al. (2002), Encyclopedia of Soil Science"
      ],
      regions: {
        "Mesopotamia": {
          onset_year: -6000,
          iso3_members: ["IRQ", "SYR", "IRN", "KWT"],
          mha_by_year: { "-6000": 0.02, "-4000": 0.25, "-3000": 0.42, "-2000": 0.52, "-1000": 0.60, "0": 0.72, "1000": 0.78, "1500": 0.45, "1700": 0.42, "1800": 0.55, "1900": 1.50, "1960": 5.20 }
        },
        "Nile": {
          onset_year: -5000,
          iso3_members: ["EGY", "SDN"],
          mha_by_year: { "-5000": 0.04, "-4000": 0.18, "-3000": 0.35, "-2000": 0.55, "-1000": 0.70, "0": 0.90, "1000": 0.95, "1500": 0.85, "1700": 0.90, "1800": 1.15, "1900": 2.35, "1960": 3.55 }
        },
        "Indus": {
          onset_year: -3300,
          iso3_members: ["PAK", "AFG"],
          mha_by_year: { "-3000": 0.08, "-2000": 0.22, "-1000": 0.35, "0": 0.50, "1000": 0.65, "1500": 0.85, "1700": 1.05, "1800": 1.65, "1900": 5.80, "1960": 12.10 }
        },
        "China": {
          onset_year: -2200,
          iso3_members: ["CHN", "TWN"],
          mha_by_year: { "-4000": 0.02, "-3000": 0.05, "-2000": 0.12, "-1000": 0.30, "0": 0.91, "1000": 1.20, "1500": 1.70, "1700": 1.80, "1800": 4.10, "1900": 11.30, "1960": 39.70 }
        },
        "India": {
          onset_year: -2000,
          iso3_members: ["IND", "BGD", "LKA", "NPL"],
          mha_by_year: { "-2000": 0.06, "-1000": 0.18, "0": 0.45, "1000": 0.70, "1500": 0.95, "1700": 1.25, "1800": 2.40, "1900": 10.60, "1960": 23.00 }
        },
        "Mediterranean": {
          onset_year: -6000,
          iso3_members: ["ITA", "ESP", "GRC", "TUR", "PRT", "MAR", "TUN", "DZA", "JOR", "ISR", "LBN"],
          mha_by_year: { "-6000": 0.01, "-4000": 0.04, "-2000": 0.08, "-1000": 0.14, "0": 0.30, "1000": 0.55, "1500": 0.65, "1700": 0.75, "1800": 1.15, "1900": 3.40, "1960": 8.90 }
        },
        "Americas": {
          onset_year: -3000,
          iso3_members: ["USA", "MEX", "PER", "BRA", "ARG", "CHL", "COL", "ECU"],
          mha_by_year: { "-3000": 0.01, "-1000": 0.04, "0": 0.10, "1000": 0.22, "1500": 0.28, "1700": 0.20, "1800": 0.35, "1900": 4.00, "1960": 18.10 }
        },
        "Central_Asia": {
          onset_year: -2000,
          iso3_members: ["UZB", "TKM", "KAZ", "KGZ", "TJK", "AZE"],
          mha_by_year: { "-2000": 0.02, "-1000": 0.05, "0": 0.12, "1000": 0.28, "1500": 0.32, "1700": 0.38, "1800": 0.65, "1900": 2.85, "1960": 7.00 }
        }
      }
    };

    //Return statement
    return payload;
  }


  /**
   * Returns multi-cropping indices (MCI) and physical-to-harvested rice ratios
   * plus Ricepedia / IFPRI MAP SPAM irrigated share priors by country and zone.
   *
   * @returns {Object}
   */
  static getRiceMultiCroppingPriors () {
    //Declare local instance variables
    let payload = {
      sources: [
        "Klein Goldewijk et al. (2017), Earth Syst. Sci. Data 9:927-953 (Sect. 2.3.2)",
        "Frolking et al. (2002), Global Biogeochem. Cycles 16(4):1070",
        "Ara et al. (2016), Bangladesh rice cropping intensity",
        "Wiens (1998), Vietnam agricultural land use",
        "Global Yield Gap Atlas (GYGA, 2017) & Kalaiselvi and Sundar (2011)",
        "IRRI Ricepedia (2015) & IFPRI MAP SPAM (You et al., 2014)"
      ],
      country_priors: {
        "CHN": { r_phys_to_harv: 0.60, mci: 1.67, modern_ir_share: 0.95, historical_ir_share: 0.65, agro_zone: "East_Asia_Subtropical_Temperate" },
        "IND": { r_phys_to_harv: 0.72, mci: 1.39, modern_ir_share: 0.60, historical_ir_share: 0.25, agro_zone: "South_Asia_Monsoon" },
        "BGD": { r_phys_to_harv: 0.55, r_phys_to_harv_1980: 0.67, mci: 1.82, modern_ir_share: 0.77, historical_ir_share: 0.15, agro_zone: "South_Asia_Delta" },
        "IDN": { r_phys_to_harv: 0.60, mci: 1.67, modern_ir_share: 0.84, historical_ir_share: 0.45, agro_zone: "Island_SE_Asia_Humid" },
        "VNM": { r_phys_to_harv: 0.63, mci: 1.59, modern_ir_share: 0.85, historical_ir_share: 0.40, agro_zone: "Mainland_SE_Asia_Delta" },
        "THA": { r_phys_to_harv: 0.78, mci: 1.28, modern_ir_share: 0.35, historical_ir_share: 0.18, agro_zone: "Mainland_SE_Asia_Monsoon" },
        "MMR": { r_phys_to_harv: 0.75, mci: 1.33, modern_ir_share: 0.42, historical_ir_share: 0.18, agro_zone: "Mainland_SE_Asia_Monsoon" },
        "PHL": { r_phys_to_harv: 0.60, mci: 1.67, modern_ir_share: 0.70, historical_ir_share: 0.38, agro_zone: "Island_SE_Asia_Humid" },
        "KHM": { r_phys_to_harv: 0.85, mci: 1.18, modern_ir_share: 0.26, historical_ir_share: 0.10, agro_zone: "Mainland_SE_Asia_Monsoon" },
        "PAK": { r_phys_to_harv: 0.90, mci: 1.11, modern_ir_share: 1.00, historical_ir_share: 0.95, agro_zone: "Indus_Arid_Irrigated" },
        "JPN": { r_phys_to_harv: 0.98, mci: 1.02, modern_ir_share: 0.99, historical_ir_share: 0.95, agro_zone: "East_Asia_Temperate" },
        "KOR": { r_phys_to_harv: 0.96, mci: 1.04, modern_ir_share: 0.98, historical_ir_share: 0.90, agro_zone: "East_Asia_Temperate" },
        "PRK": { r_phys_to_harv: 0.92, mci: 1.09, modern_ir_share: 0.92, historical_ir_share: 0.80, agro_zone: "East_Asia_Temperate" },
        "NPL": { r_phys_to_harv: 0.82, mci: 1.22, modern_ir_share: 0.52, historical_ir_share: 0.20, agro_zone: "South_Asia_Himalayan_Terai" },
        "LKA": { r_phys_to_harv: 0.60, mci: 1.67, modern_ir_share: 0.75, historical_ir_share: 0.45, agro_zone: "South_Asia_Tropical" },
        "MYS": { r_phys_to_harv: 0.60, mci: 1.67, modern_ir_share: 0.78, historical_ir_share: 0.40, agro_zone: "Island_SE_Asia_Humid" },
        "LAO": { r_phys_to_harv: 0.88, mci: 1.14, modern_ir_share: 0.24, historical_ir_share: 0.08, agro_zone: "Mainland_SE_Asia_Upland" },
        "TWN": { r_phys_to_harv: 0.55, mci: 1.82, modern_ir_share: 0.98, historical_ir_share: 0.85, agro_zone: "East_Asia_Subtropical" },
        "EGY": { r_phys_to_harv: 0.95, mci: 1.05, modern_ir_share: 1.00, historical_ir_share: 1.00, agro_zone: "Nile_Arid_Irrigated" },
        "NGA": { r_phys_to_harv: 0.90, mci: 1.11, modern_ir_share: 0.20, historical_ir_share: 0.05, agro_zone: "West_Africa_Sudano_Guinean" },
        "MDG": { r_phys_to_harv: 0.85, mci: 1.18, modern_ir_share: 0.65, historical_ir_share: 0.35, agro_zone: "East_Africa_Island" },
        "BRA": { r_phys_to_harv: 1.00, mci: 1.00, modern_ir_share: 0.68, historical_ir_share: 0.25, agro_zone: "South_America_Subtropical_Cerrado" },
        "USA": { r_phys_to_harv: 1.00, mci: 1.00, modern_ir_share: 1.00, historical_ir_share: 0.90, agro_zone: "North_America_Alluvial" },
        "ITA": { r_phys_to_harv: 1.00, mci: 1.00, modern_ir_share: 1.00, historical_ir_share: 1.00, agro_zone: "Mediterranean_Alluvial" },
        "ESP": { r_phys_to_harv: 1.00, mci: 1.00, modern_ir_share: 1.00, historical_ir_share: 1.00, agro_zone: "Mediterranean_Alluvial" },
        "AUS": { r_phys_to_harv: 1.00, mci: 1.00, modern_ir_share: 1.00, historical_ir_share: 1.00, agro_zone: "Murray_Darling_Irrigated" }
      },
      regional_defaults: {
        "Asian_Other_Producers": { r_phys_to_harv: 0.60, mci: 1.67 },
        "Rest_of_World": { r_phys_to_harv: 1.00, mci: 1.00 }
      },
      agro_climatic_zone_ir_shares: {
        "East_Asia_Irrigated_Paddy": { modern_ir_share: 0.95, pre_1850_ir_share: 0.70 },
        "South_Asia_Monsoon_Delta": { modern_ir_share: 0.65, pre_1850_ir_share: 0.25 },
        "Mainland_SE_Asia": { modern_ir_share: 0.45, pre_1850_ir_share: 0.15 },
        "Island_SE_Asia": { modern_ir_share: 0.78, pre_1850_ir_share: 0.40 },
        "Sub_Saharan_Africa": { modern_ir_share: 0.22, pre_1850_ir_share: 0.05 },
        "Arid_Mediterranean_Nile_Indus": { modern_ir_share: 0.99, pre_1850_ir_share: 0.95 },
        "Americas_Europe_Oceania": { modern_ir_share: 0.85, pre_1850_ir_share: 0.45 }
      }
    };

    //Return statement
    return payload;
  }


  /**
   * Returns explicit historical, ecological, and modern land-use priors for all 25
   * small_island_regions defined in common/landuse_config.json5.
   *
   * @returns {Object}
   */
  static getSmallIslandPriors () {
    //Declare local instance variables
    let priors = {
      "Maldives": {
        island_type: "coral_atoll",
        cropland_frac_of_land: 0.23,
        irrigated_share_of_cropland: 0.0,
        rice_share_of_cropland: 0.0,
        ir_rice_share_of_rice: 0.0,
        grazing_frac_of_land: 0.03,
        pasture_frac_of_grazing: 0.30,
        uopp_frac_of_land: 0.18,
        shifting_cultivation_present: false,
        historical_trajectory_type: "atoll_coconut_taro_urbanisation",
        notes: "FAOSTAT reports ~70 km2 cropland (predominantly permanent coconut/breadfruit/taro pits) on ~300 km2 land; Male/Hulhumale dense urban footprint.",
        sources: ["FAOSTAT Inputs Land Use", "WDI SP.URB.TOTL.IN.ZS", "Bellwood (2007)"]
      },
      "Seychelles": {
        island_type: "granitic_and_coral_archipelago",
        cropland_frac_of_land: 0.055,
        irrigated_share_of_cropland: 0.12,
        rice_share_of_cropland: 0.0,
        ir_rice_share_of_rice: 0.0,
        grazing_frac_of_land: 0.01,
        pasture_frac_of_grazing: 0.50,
        uopp_frac_of_land: 0.09,
        shifting_cultivation_present: false,
        historical_trajectory_type: "colonial_plantation_1770_onwards",
        notes: "Uninhabited until French settlement 1770; steep granitic Mahe/Praslin topography limits permanent cropland to ~25 km2 (coconut, cinnamon, vegetables).",
        sources: ["FAOSTAT Inputs Land Use", "WDI AG.LND.TOTL.K2", "Cheke and Hume (2008)"]
      },
      "Azores": {
        island_type: "volcanic_macaronesian_archipelago",
        cropland_frac_of_land: 0.14,
        irrigated_share_of_cropland: 0.04,
        rice_share_of_cropland: 0.0,
        ir_rice_share_of_rice: 0.0,
        grazing_frac_of_land: 0.42,
        pasture_frac_of_grazing: 0.92,
        uopp_frac_of_land: 0.045,
        shifting_cultivation_present: false,
        historical_trajectory_type: "portuguese_settlement_1439_dairy_pasture",
        notes: "Subnational Portuguese autonomous region (2,317 km2 Hollinger land); dominated by intensive humid Atlantic dairy pastures (~42%) plus maize/pineapple/tea/vineyards (~14%).",
        sources: ["INE Portugal Agricultural Census (RA 2019)", "CORINE Land Cover 2018", "Dias (1996)"]
      },
      "Madeira": {
        island_type: "volcanic_macaronesian_steep",
        cropland_frac_of_land: 0.08,
        irrigated_share_of_cropland: 0.65,
        rice_share_of_cropland: 0.0,
        ir_rice_share_of_rice: 0.0,
        grazing_frac_of_land: 0.05,
        pasture_frac_of_grazing: 0.70,
        uopp_frac_of_land: 0.11,
        shifting_cultivation_present: false,
        historical_trajectory_type: "portuguese_settlement_1419_levada_terraces",
        notes: "Levada terrace irrigation supports subtropical banana, sugarcane, and vineyards across steep volcanic relief; Funchal coastal urban corridor.",
        sources: ["INE Portugal Agricultural Census", "CORINE Land Cover 2018", "HYDE 3.5 Madeira truncation audit"]
      },
      "Cape_Verde": {
        island_type: "arid_volcanic_archipelago",
        cropland_frac_of_land: 0.135,
        irrigated_share_of_cropland: 0.07,
        rice_share_of_cropland: 0.0,
        ir_rice_share_of_rice: 0.0,
        grazing_frac_of_land: 0.062,
        pasture_frac_of_grazing: 0.25,
        uopp_frac_of_land: 0.035,
        shifting_cultivation_present: false,
        historical_trajectory_type: "portuguese_settlement_1462_sahelian_dryland",
        notes: "Uninhabited until 1462; rainfed maize/beans on Santiago/Santo Antao terraces plus small drip-irrigated valleys (~35 km2 irrigated).",
        sources: ["FAOSTAT Inputs Land Use", "WDI AG.LND.ARBL.HA", "INDP Cabo Verde"]
      },
      "Mauritius": {
        island_type: "volcanic_mascarene",
        cropland_frac_of_land: 0.36,
        irrigated_share_of_cropland: 0.24,
        rice_share_of_cropland: 0.005,
        ir_rice_share_of_rice: 0.80,
        grazing_frac_of_land: 0.035,
        pasture_frac_of_grazing: 0.60,
        uopp_frac_of_land: 0.16,
        shifting_cultivation_present: false,
        historical_trajectory_type: "dutch_french_british_sugarcane_1638",
        notes: "Uninhabited until 1638; sugarcane monoculture occupies ~85% of arable land with ~180 km2 irrigated; dense central plateau urbanisation.",
        sources: ["FAOSTAT Inputs Land Use", "WDI AG.LND.CROP.ZS", "Statistics Mauritius"]
      },
      "Reunion": {
        island_type: "volcanic_mascarene_steep",
        cropland_frac_of_land: 0.18,
        irrigated_share_of_cropland: 0.25,
        rice_share_of_cropland: 0.0,
        ir_rice_share_of_rice: 0.0,
        grazing_frac_of_land: 0.048,
        pasture_frac_of_grazing: 0.70,
        uopp_frac_of_land: 0.11,
        shifting_cultivation_present: false,
        historical_trajectory_type: "french_settlement_1638_coastal_sugarcane",
        notes: "French overseas department (~2,512 km2); coastal belt sugarcane (~250 km2) and upland market gardening/pastures around Piton des Neiges.",
        sources: ["FAOSTAT Inputs Land Use (Reunion M49 638)", "AGRESTE France", "CORINE DOM"]
      },
      "Bermuda": {
        island_type: "limestone_oceanic_island",
        cropland_frac_of_land: 0.06,
        irrigated_share_of_cropland: 0.10,
        rice_share_of_cropland: 0.0,
        ir_rice_share_of_rice: 0.0,
        grazing_frac_of_land: 0.0,
        pasture_frac_of_grazing: 0.0,
        uopp_frac_of_land: 0.42,
        shifting_cultivation_present: false,
        historical_trajectory_type: "english_settlement_1609_suburban_island",
        notes: "Settled 1609; historical arrowroot/onion/lily exports displaced by dense suburban residential/tourism built-up footprint (~42% of 53 km2).",
        sources: ["FAOSTAT Inputs Land Use", "WDI AG.LND.TOTL.K2", "Government of Bermuda Land Valuation"]
      },
      "Marshall_Islands": {
        island_type: "coral_atoll_chain",
        cropland_frac_of_land: 0.44,
        irrigated_share_of_cropland: 0.0,
        rice_share_of_cropland: 0.0,
        ir_rice_share_of_rice: 0.0,
        grazing_frac_of_land: 0.11,
        pasture_frac_of_grazing: 0.20,
        uopp_frac_of_land: 0.12,
        shifting_cultivation_present: false,
        historical_trajectory_type: "micronesian_atoll_agroforestry_1500bce",
        notes: "Lapita/Micronesian settlement ~1500 BCE; copra coconut agroforestry, pandanus, breadfruit, and Cyrtosperma taro pits; dense Majuro/Ebeye urban nodes.",
        sources: ["FAOSTAT Inputs Land Use", "Kirch (2000)", "Pacific Data Hub SPC"]
      },
      "Kiribati": {
        island_type: "dispersed_coral_atolls",
        cropland_frac_of_land: 0.42,
        irrigated_share_of_cropland: 0.0,
        rice_share_of_cropland: 0.0,
        ir_rice_share_of_rice: 0.0,
        grazing_frac_of_land: 0.0,
        pasture_frac_of_grazing: 0.0,
        uopp_frac_of_land: 0.05,
        shifting_cultivation_present: false,
        historical_trajectory_type: "micronesian_atoll_copra_1500bce",
        notes: "33 coral atolls spanning Gilbert, Phoenix, and Line groups; permanent coconut agroforestry (~340 km2) and South Tarawa high-density urban strip.",
        sources: ["FAOSTAT Inputs Land Use", "WDI AG.LND.CROP.ZS", "Kirch (2000)"]
      },
      "French_Polynesia": {
        island_type: "volcanic_high_islands_and_atolls",
        cropland_frac_of_land: 0.075,
        irrigated_share_of_cropland: 0.04,
        rice_share_of_cropland: 0.0,
        ir_rice_share_of_rice: 0.0,
        grazing_frac_of_land: 0.055,
        pasture_frac_of_grazing: 0.40,
        uopp_frac_of_land: 0.045,
        shifting_cultivation_present: true,
        historical_trajectory_type: "polynesian_horticulture_500ce_tahiti_hub",
        notes: "Society, Marquesas, Austral, Gambier, and Tuamotu archipelagos (~3,778 km2 Hollinger land); copra, noni, vanilla, taro, yam swiddens on high volcanic slopes.",
        sources: ["FAOSTAT Inputs Land Use", "Kirch (2000)", "ISPF Polynesie Francaise"]
      },
      "Fiji": {
        island_type: "large_volcanic_melanesian_archipelago",
        cropland_frac_of_land: 0.137,
        irrigated_share_of_cropland: 0.016,
        rice_share_of_cropland: 0.025,
        ir_rice_share_of_rice: 0.35,
        grazing_frac_of_land: 0.096,
        pasture_frac_of_grazing: 0.55,
        uopp_frac_of_land: 0.022,
        shifting_cultivation_present: true,
        historical_trajectory_type: "lapita_1000bce_colonial_sugar_rice",
        notes: "Viti Levu & Vanua Levu (~18,270 km2); Lapita settlement ~1000 BCE with irrigated/rainfed Colocasia taro; modern sugarcane belt, paddy rice, and interior swidden.",
        sources: ["FAOSTAT Inputs Land Use", "FAOSTAT Production Crops (Rice)", "Kirch (2000)"]
      },
      "Tonga": {
        island_type: "raised_limestone_and_volcanic_arc",
        cropland_frac_of_land: 0.48,
        irrigated_share_of_cropland: 0.0,
        rice_share_of_cropland: 0.0,
        ir_rice_share_of_rice: 0.0,
        grazing_frac_of_land: 0.055,
        pasture_frac_of_grazing: 0.50,
        uopp_frac_of_land: 0.06,
        shifting_cultivation_present: true,
        historical_trajectory_type: "lapita_1000bce_bush_fallow_squash_coconut",
        notes: "Fertile volcanic-ash soils on Tongatapu, Haapai, Vavau; traditional yam/cassava/taro bush-fallow rotational cultivation and coconut/squash agroforestry.",
        sources: ["FAOSTAT Inputs Land Use", "Tonga Agricultural Census", "Kirch (2000)"]
      },
      "Samoa": {
        island_type: "volcanic_polynesian_high_islands",
        cropland_frac_of_land: 0.21,
        irrigated_share_of_cropland: 0.0,
        rice_share_of_cropland: 0.0,
        ir_rice_share_of_rice: 0.0,
        grazing_frac_of_land: 0.115,
        pasture_frac_of_grazing: 0.45,
        uopp_frac_of_land: 0.035,
        shifting_cultivation_present: true,
        historical_trajectory_type: "lapita_1000bce_taro_coconut_cattle",
        notes: "Upolu and Savaii (~2,830 km2); long-standing rotational taro/taamu/banana swidden mixed with permanent coconut/cocoa plantations and pasture.",
        sources: ["FAOSTAT Inputs Land Use", "Samoa Bureau of Statistics", "Kirch (2000)"]
      },
      "Tuvalu": {
        island_type: "low_coral_atolls",
        cropland_frac_of_land: 0.60,
        irrigated_share_of_cropland: 0.0,
        rice_share_of_cropland: 0.0,
        ir_rice_share_of_rice: 0.0,
        grazing_frac_of_land: 0.0,
        pasture_frac_of_grazing: 0.0,
        uopp_frac_of_land: 0.15,
        shifting_cultivation_present: false,
        historical_trajectory_type: "polynesian_outlier_atoll_500ce",
        notes: "9 atolls totalling ~26-27 km2; coconut palms and pulaka (Cyrtosperma) pit cultivation alongside Funafuti settlement strip.",
        sources: ["FAOSTAT Inputs Land Use", "WDI AG.LND.TOTL.K2"]
      },
      "Micronesia": {
        island_type: "volcanic_high_islands_and_atolls",
        cropland_frac_of_land: 0.29,
        irrigated_share_of_cropland: 0.0,
        rice_share_of_cropland: 0.0,
        ir_rice_share_of_rice: 0.0,
        grazing_frac_of_land: 0.04,
        pasture_frac_of_grazing: 0.30,
        uopp_frac_of_land: 0.045,
        shifting_cultivation_present: true,
        historical_trajectory_type: "micronesian_agroforestry_1500bce",
        notes: "Pohnpei, Chuuk, Yap, Kosrae (~700-720 km2); dense breadfruit/coconut/sakau agroforestry and taro/yam swidden plots on high volcanic slopes.",
        sources: ["FAOSTAT Inputs Land Use", "Kirch (2000)", "FSM Division of Statistics"]
      },
      "Palau": {
        island_type: "volcanic_and_karst_archipelago",
        cropland_frac_of_land: 0.045,
        irrigated_share_of_cropland: 0.0,
        rice_share_of_cropland: 0.0,
        ir_rice_share_of_rice: 0.0,
        grazing_frac_of_land: 0.043,
        pasture_frac_of_grazing: 0.30,
        uopp_frac_of_land: 0.04,
        shifting_cultivation_present: true,
        historical_trajectory_type: "micronesian_terraced_taro_1500bce",
        notes: "Babeldaob & Koror (~464 km2); prehistoric hillside earthwork terraces for taro/cassava alongside dense forest and Koror urban core.",
        sources: ["FAOSTAT Inputs Land Use", "Masse et al. (2006)", "Kirch (2000)"]
      },
      "Nauru": {
        island_type: "raised_phosphatic_limestone_island",
        cropland_frac_of_land: 0.19,
        irrigated_share_of_cropland: 0.0,
        rice_share_of_cropland: 0.0,
        ir_rice_share_of_rice: 0.0,
        grazing_frac_of_land: 0.0,
        pasture_frac_of_grazing: 0.0,
        uopp_frac_of_land: 0.25,
        shifting_cultivation_present: false,
        historical_trajectory_type: "micronesian_1500bce_phosphate_mining_disruption",
        notes: "21.6 km2 raised atoll; coastal coconut/pandanus fringe (~4 km2), mined central Topside plateau, continuous coastal ring settlement.",
        sources: ["FAOSTAT Inputs Land Use", "WDI AG.LND.TOTL.K2"]
      },
      "Cook_Islands": {
        island_type: "volcanic_southern_and_atoll_northern",
        cropland_frac_of_land: 0.083,
        irrigated_share_of_cropland: 0.0,
        rice_share_of_cropland: 0.0,
        ir_rice_share_of_rice: 0.0,
        grazing_frac_of_land: 0.0,
        pasture_frac_of_grazing: 0.0,
        uopp_frac_of_land: 0.065,
        shifting_cultivation_present: true,
        historical_trajectory_type: "polynesian_horticulture_500ce",
        notes: "Rarotonga and Mangaia (~249 km2 Hollinger land); coastal wetland taro beds, citrus/papaya orchards, and interior volcanic ridge forest.",
        sources: ["FAOSTAT Inputs Land Use (Cook Islands M49 184)", "Kirch (2000)"]
      },
      "Pitcairn": {
        island_type: "volcanic_and_raised_coral_remote",
        cropland_frac_of_land: 0.03,
        irrigated_share_of_cropland: 0.0,
        rice_share_of_cropland: 0.0,
        ir_rice_share_of_rice: 0.0,
        grazing_frac_of_land: 0.01,
        pasture_frac_of_grazing: 0.0,
        uopp_frac_of_land: 0.015,
        shifting_cultivation_present: false,
        historical_trajectory_type: "bounty_settlement_1790_micro_subsistence",
        notes: "Prehistoric Polynesian habitation abandoned prior to 1790 Bounty settlement; tiny Adamstown subsistence gardens on Pitcairn Island (~4.6 km2 main island; Henderson/Ducie uninhabited).",
        sources: ["FAOSTAT AreaCodes (M49 612)", "Weisler (1995)"]
      },
      "Galapagos": {
        island_type: "oceanic_volcanic_archipelago",
        cropland_frac_of_land: 0.018,
        irrigated_share_of_cropland: 0.08,
        rice_share_of_cropland: 0.0,
        ir_rice_share_of_rice: 0.0,
        grazing_frac_of_land: 0.025,
        pasture_frac_of_grazing: 0.70,
        uopp_frac_of_land: 0.008,
        shifting_cultivation_present: false,
        historical_trajectory_type: "ecuadorian_annexation_1832_protected_park",
        notes: "Uninhabited pre-1832; 97% National Park since 1959; agricultural zones confined to humid highlands of Santa Cruz, San Cristobal, Isabela, Floreana.",
        sources: ["INEC Ecuador ESPAC", "Parque Nacional Galapagos zonation", "HYDE 3.5 Galapagos audit"]
      },
      "Falkland_Islands": {
        island_type: "subantarctic_tussock_heath_archipelago",
        cropland_frac_of_land: 0.001,
        irrigated_share_of_cropland: 0.0,
        rice_share_of_cropland: 0.0,
        ir_rice_share_of_rice: 0.0,
        grazing_frac_of_land: 0.92,
        pasture_frac_of_grazing: 0.05,
        uopp_frac_of_land: 0.002,
        shifting_cultivation_present: false,
        historical_trajectory_type: "colonial_sheep_rangeland_1764",
        notes: "Uninhabited before 1764; ~11,889 km2 Hollinger land dominated by extensive sheep grazing rangelands (~11,200 km2 in FAOSTAT), negligible arable land (~10 km2).",
        sources: ["FAOSTAT Inputs Land Use (M49 238)", "Falkland Islands Dept. of Agriculture"]
      },
      "Malta": {
        island_type: "mediterranean_karst_archipelago",
        cropland_frac_of_land: 0.31,
        irrigated_share_of_cropland: 0.35,
        rice_share_of_cropland: 0.0,
        ir_rice_share_of_rice: 0.0,
        grazing_frac_of_land: 0.0,
        pasture_frac_of_grazing: 0.0,
        uopp_frac_of_land: 0.34,
        shifting_cultivation_present: false,
        historical_trajectory_type: "neolithic_5200bce_dense_mediterranean_urban",
        notes: "Settled ~5200 BCE (Ghar Dalam); terraced dryland & drip-irrigated vegetable fields (~98 km2) competing with ~108 km2 dense limestone urban fabric.",
        sources: ["FAOSTAT Inputs Land Use", "WDI AG.LND.ARBL.HA", "NSO Malta / CORINE"]
      },
      "Bahrain": {
        island_type: "arid_persian_gulf_archipelago",
        cropland_frac_of_land: 0.06,
        irrigated_share_of_cropland: 0.95,
        rice_share_of_cropland: 0.0,
        ir_rice_share_of_rice: 0.0,
        grazing_frac_of_land: 0.05,
        pasture_frac_of_grazing: 0.20,
        uopp_frac_of_land: 0.38,
        shifting_cultivation_present: false,
        historical_trajectory_type: "dilmun_3000bce_qanat_oasis_to_oil_urban",
        notes: "Ancient Dilmun (~3000 BCE) artesian spring date-palm gardens; 20th-century oil urbanisation and coastal reclamation reduced cropland to ~45 km2 (95% irrigated).",
        sources: ["FAOSTAT Inputs Land Use", "WDI AG.LND.TOTL.K2", "HYDE 3.5 Bahrain audit"]
      },
      "Singapore": {
        island_type: "equatorial_coastal_city_state",
        cropland_frac_of_land: 0.009,
        irrigated_share_of_cropland: 0.40,
        rice_share_of_cropland: 0.0,
        ir_rice_share_of_rice: 0.0,
        grazing_frac_of_land: 0.0,
        pasture_frac_of_grazing: 0.0,
        uopp_frac_of_land: 0.72,
        shifting_cultivation_present: false,
        historical_trajectory_type: "temasek_1200ce_rubber_gambling_to_city_state",
        notes: "19th-century gambier/pepper/rubber plantations displaced by rapid urban reclamation after 1965; modern cropland <7 km2 (Kranji/Lim Chu Kang high-tech farms), uopp ~72%.",
        sources: ["FAOSTAT Inputs Land Use", "WDI SP.URB.TOTL.IN.ZS", "URA Singapore Master Plan"]
      }
    };

    //Return statement
    return priors;
  }


  /**
   * Returns Yu et al. (2021 ESSD / 2022 Nature Comm.) & He et al. (2013) China cropland
   * historical reconciliation series (1900-2025, Mha) used to correct 1960-1980 FAOSTAT bias.
   *
   * @returns {Object}
   */
  static getYuEtAlChinaSeries () {
    //Declare local instance variables
    let payload = {
      sources: [
        "Yu et al. (2021), Earth Syst. Sci. Data 13:3203-3218 (doi:10.5194/essd-13-3203-2021)",
        "Yu et al. (2022), Nature Communications 13:5374",
        "He et al. (2013), Journal of Geographical Sciences 23:259-270",
        "Klein Goldewijk et al. (2024/2025), HYDE 3.4 & 3.5 China cropland calibration"
      ],
      cropland_mha_series: {
        "1900": 103.2,
        "1910": 105.6,
        "1920": 107.8,
        "1930": 110.5,
        "1940": 112.4,
        "1950": 114.8,
        "1960": 122.6,
        "1970": 127.4,
        "1980": 133.5,
        "1990": 134.8,
        "2000": 132.4,
        "2010": 130.6,
        "2016": 128.9,
        "2019": 127.8
      },
      faostat_unadjusted_1961_1980_mha: {
        "1961": 104.7,
        "1970": 102.3,
        "1980": 99.6
      },
      distortion_note: "Chinese Agricultural Yearbooks and legacy FAOSTAT reported ~100 Mha in 1961-1980 due to tax/quota under-reporting of cultivated area; Yu et al. (2021) harmonised census, land survey, and satellite benchmarks to ~123-134 Mha."
    };

    //Return statement
    return payload;
  }
}

module.exports = SubnationalReferenceTables;
