"use strict";

let fs = require("node:fs");
let path = require("node:path");

let GeoGridUtils = require("../../../core/GeoGridUtils");
let NetCDF4Writer = require("../../../core/NetCDF4Writer");
let SubnationalHttpParsers = require("./subnational_http_parsers");
let SubnationalReferenceTables = require("./subnational_reference_tables");

/**
 * Pass-2 Data Extraction Engineer orchestrator for subnational updates (MapBiomas
 * Brazil & Indonesia, Yu et al. China, USA/India/Australia checks), irrigation AAI/AEI
 * & pre-1960 curves, rice MCI & Holocene diffusion, ~195+ country calibration tables,
 * and the full 25-territory small-island/marginal SIDS dossier.
 */
class SubnationalRegionalExtractor {
  /**
   * Aggregates local HYDE 3.5 NetCDF4 slices by iso_cr.asc, sub_iso_cr.asc, and SIDS boxes.
   *
   * @param {Object} arg0_paths
   * @param {Object} arg1_config
   * @param {Object} arg2_local_meta
   *
   * @returns {Promise<Object>}
   */
  static async aggregateHyde35Grids (arg0_paths, arg1_config, arg2_local_meta) {
    //Convert from parameters
    let paths = arg0_paths;
    let config = arg1_config;
    let local_meta = arg2_local_meta;

    //Declare local instance variables
    let base_dir = paths.base_dir;
    let country_sums = {};
    let hyde35_dir = path.resolve(base_dir, config.sources.hyde35_dir_rel);
    let iso_grid = local_meta.iso_grid;
    let landarea_2025 = local_meta.landarea_2025;
    let maxln_grid = local_meta.maxln_grid;
    let sids_boxes_meta = [];
    let sids_grid_stats = {};
    let slice_map = [
      { idx: 10, year: 0 },
      { idx: 27, year: 1700 },
      { idx: 52, year: 1950 },
      { idx: 102, year: 2000 },
      { idx: 117, year: 2015 },
      { idx: 122, year: 2020 },
      { idx: 127, year: 2025 }
    ];
    let sub_iso_grid = local_meta.sub_iso_grid;
    let subnational_focus_prefixes = [76, 156, 360, 840, 356, 36];
    let subnational_sums = {};
    let total_cells = 4320*2160;
    let vars_to_read = [
      { id: "cropland", file: "cropland.nc", vname: "cropland" },
      { id: "tot_irri", file: "total_irrigated.nc", vname: "total_irrigated" },
      { id: "ir_norice", file: "irrigated_not_rice.nc", vname: "irrigated_not_rice" },
      { id: "ir_rice", file: "irrigated_rice.nc", vname: "irrigated_rice" },
      { id: "tot_rainfed", file: "total_rainfed.nc", vname: "total_rainfed" },
      { id: "rf_norice", file: "rainfed_not_rice.nc", vname: "rainfed_not_rice" },
      { id: "rf_rice", file: "rainfed_rice.nc", vname: "rainfed_rice" },
      { id: "tot_rice", file: "total_rice.nc", vname: "total_rice" },
      { id: "grazing", file: "grazing_land.nc", vname: "grazing_land" },
      { id: "pasture", file: "pasture.nc", vname: "pasture" },
      { id: "rangeland", file: "rangeland.nc", vname: "rangeland" },
      { id: "uopp", file: "urban_area.nc", vname: "urban_area" }
    ];

    for (let i = 0; i < config.small_island_regions.length; i++) {
      let reg = config.small_island_regions[i];
      let pixel_boxes = [];

      for (let x = 0; x < reg.boxes.length; x++) {
        let b = reg.boxes[x];
        let y_min = Math.max(0, Math.floor((90.0 - b[1])*12.0));
        let y_max = Math.min(2159, Math.ceil((90.0 - b[0])*12.0));
        let x_min = Math.max(0, Math.floor((b[2] + 180.0)*12.0));
        let x_max = Math.min(4319, Math.ceil((b[3] + 180.0)*12.0));
        pixel_boxes.push({ x_max: x_max, x_min: x_min, y_max: y_max, y_min: y_min });
      }
      sids_boxes_meta.push({ boxes: pixel_boxes, name: reg.name });
      sids_grid_stats[reg.name] = {
        hollinger_la_2025_km2: 0.0,
        hollinger_positive_cells: 0,
        hyde35_2025_km2: {},
        iso_cr_cells_matched: 0,
        maxln_km2: 0.0,
        maxln_positive_cells: 0
      };

      for (let x = 0; x < pixel_boxes.length; x++) {
        let pb = pixel_boxes[x];
        for (let y = pb.y_min; y <= pb.y_max; y++) {
          let row_off = y*4320;
          for (let z = pb.x_min; z <= pb.x_max; z++) {
            let idx = row_off + z;
            let la = landarea_2025[idx];
            let mx = maxln_grid[idx];
            if (la > 0.0) {
              sids_grid_stats[reg.name].hollinger_la_2025_km2 += la;
              sids_grid_stats[reg.name].hollinger_positive_cells += 1;
            }
            if (mx > 0.0) {
              sids_grid_stats[reg.name].maxln_km2 += mx;
              sids_grid_stats[reg.name].maxln_positive_cells += 1;
            }
            if (Math.trunc(iso_grid[idx]) === reg.iso_num)
              sids_grid_stats[reg.name].iso_cr_cells_matched += 1;
          }
        }
      }
    }

    for (let i = 0; i < total_cells; i++) {
      let iso_num = Math.trunc(iso_grid[i]);
      if (iso_num > 0) {
        if (!country_sums[iso_num])
          country_sums[iso_num] = { hollinger_la_2025_km2: 0.0, maxln_km2: 0.0, years: {} };
        country_sums[iso_num].maxln_km2 += maxln_grid[i];
        country_sums[iso_num].hollinger_la_2025_km2 += landarea_2025[i];
      }
      let sub_num = Math.trunc(sub_iso_grid[i]);
      if (sub_num > 0) {
        let prefix = Math.floor(sub_num/1000);
        if (subnational_focus_prefixes.includes(prefix)) {
          if (!subnational_sums[sub_num])
            subnational_sums[sub_num] = { iso_num: prefix, maxln_km2: 0.0, years: {} };
          subnational_sums[sub_num].maxln_km2 += maxln_grid[i];
        }
      }
    }

    for (let i = 0; i < vars_to_read.length; i++) {
      let spec = vars_to_read[i];
      let nc_path = path.join(hyde35_dir, spec.file);
      if (!fs.existsSync(nc_path)) {
        console.error(`[Pass-2] Missing HYDE 3.5 NetCDF: ${nc_path}`);
        continue;
      }
      console.log(`[Pass-2] Aggregating HYDE 3.5 ${spec.id} across calibration years ...`);
      let handle = await NetCDF4Writer.openRead(nc_path);

      for (let x = 0; x < slice_map.length; x++) {
        let sl = slice_map[x];
        let yr_key = String(sl.year);
        let data = handle.getSlice(spec.vname, [[sl.idx, sl.idx + 1], [0, 2160], [0, 4320]]);

        for (let y = 0; y < total_cells; y++) {
          let val = data[y];
          if (!(val > 0.0 && val < 1e20)) continue;

          let iso_num = Math.trunc(iso_grid[y]);
          if (iso_num > 0) {
            if (!country_sums[iso_num].years[yr_key])
              country_sums[iso_num].years[yr_key] = {};
            let prev = country_sums[iso_num].years[yr_key][spec.id] || 0.0;
            country_sums[iso_num].years[yr_key][spec.id] = prev + val;
          }

          if (sl.year === 2000 || sl.year === 2025) {
            let sub_num = Math.trunc(sub_iso_grid[y]);
            if (sub_num > 0 && subnational_sums[sub_num]) {
              if (!subnational_sums[sub_num].years[yr_key])
                subnational_sums[sub_num].years[yr_key] = {};
              let sprev = subnational_sums[sub_num].years[yr_key][spec.id] || 0.0;
              subnational_sums[sub_num].years[yr_key][spec.id] = sprev + val;
            }
          }
        }

        if (sl.year === 2025) {
          for (let y = 0; y < sids_boxes_meta.length; y++) {
            let sm = sids_boxes_meta[y];
            let box_sum = 0.0;
            for (let z = 0; z < sm.boxes.length; z++) {
              let pb = sm.boxes[z];
              for (let a = pb.y_min; a <= pb.y_max; a++) {
                let row_off = a*4320;
                for (let b = pb.x_min; b <= pb.x_max; b++) {
                  let v = data[row_off + b];
                  if (v > 0.0 && v < 1e20) box_sum += v;
                }
              }
            }
            sids_grid_stats[sm.name].hyde35_2025_km2[spec.id] = Number(box_sum.toFixed(4));
          }
        }
      }
      handle.close();
    }

    for (let iso_key of Object.keys(country_sums)) {
      country_sums[iso_key].hollinger_la_2025_km2 = Number(country_sums[iso_key].hollinger_la_2025_km2.toFixed(3));
      country_sums[iso_key].maxln_km2 = Number(country_sums[iso_key].maxln_km2.toFixed(3));
      for (let yr of Object.keys(country_sums[iso_key].years)) {
        for (let ind of Object.keys(country_sums[iso_key].years[yr]))
          country_sums[iso_key].years[yr][ind] = Number(country_sums[iso_key].years[yr][ind].toFixed(4));
      }
    }

    for (let s_key of Object.keys(sids_grid_stats)) {
      sids_grid_stats[s_key].hollinger_la_2025_km2 = Number(sids_grid_stats[s_key].hollinger_la_2025_km2.toFixed(3));
      sids_grid_stats[s_key].maxln_km2 = Number(sids_grid_stats[s_key].maxln_km2.toFixed(3));
    }

    //Return statement
    return {
      country_sums: country_sums,
      sids_grid_stats: sids_grid_stats,
      subnational_sums: subnational_sums
    };
  }


  /**
   * Builds the unified ~220+ country calibration table merging iso_cr, HYDE 3.5,
   * FAOSTAT LandUse, FAOSTAT Rice, WDI, GMIA v5 AAI/AEI ratios, and rice MCI priors.
   *
   * @param {Object} arg0_inputs
   *
   * @returns {Object}
   */
  static buildAllCountriesTable (arg0_inputs) {
    //Convert from parameters
    let inputs = arg0_inputs;

    //Declare local instance variables
    let countries = {};
    let fao_lu = inputs.faostat_landuse.by_m49;
    let fao_rice = inputs.faostat_rice.by_m49;
    let geocode_by_iso3 = inputs.local_meta.geocode_by_iso3;
    let gmia_ratios = inputs.ref_irrigation.gmia_v5_country_aai_aei_ratios;
    let hyde_by_iso = inputs.hyde_agg.country_sums;
    let iso3_by_m49 = inputs.iso_m49.iso3_by_m49 || {};
    let m49_exclude = new Set([1, 2, 5, 9, 11, 13, 14, 15, 17, 18, 19, 21, 29, 30, 34, 35, 39, 53, 54, 57, 61, 97, 142, 143, 145, 150, 151, 154, 155, 159, 198, 199, 202, 419, 432, 722]);
    let owid = inputs.owid;
    let rice_priors = inputs.ref_rice.country_priors;
    let wdi = inputs.wdi.by_iso3;

    let all_m49 = new Set([
      ...Object.keys(hyde_by_iso).map(Number),
      ...Object.keys(fao_lu).map(Number)
    ]);

    for (let m49 of all_m49) {
      if (!(m49 > 0 && m49 < 900) || m49_exclude.has(m49)) continue;

      let fl = fao_lu[m49] || null;
      let fr = fao_rice[m49] || null;
      let hy = hyde_by_iso[m49] || null;
      let iso3 = iso3_by_m49[m49] || "";
      let wd = iso3 ? (wdi[iso3] || null) : null;
      let geo = iso3 ? (geocode_by_iso3[iso3] || null) : null;
      let name = (fl && fl.area_name) || (wd && wd.name) || (geo && geo.name) || `ISO_${m49}`;

      let aei_latest = (fl && fl.latest && fl.latest["6690"]) ? fl.latest["6690"].value_km2 : null;
      let aai_crop_latest = (fl && fl.latest && fl.latest["6694"]) ? fl.latest["6694"].value_km2 : null;
      let aai_land_latest = (fl && fl.latest && fl.latest["6616"]) ? fl.latest["6616"].value_km2 : null;
      let emp_aai = (aai_crop_latest !== null) ? aai_crop_latest : aai_land_latest;
      let emp_ratio = (aei_latest && emp_aai && aei_latest > 0) ? Math.min(1.0, Number((emp_aai/aei_latest).toFixed(4))) : null;
      let gmia_ratio = (iso3 && gmia_ratios[iso3] !== undefined) ? gmia_ratios[iso3] : null;
      let aai_aei_ratio = (emp_ratio !== null) ? emp_ratio : ((gmia_ratio !== null) ? gmia_ratio : 0.85);

      let hy_2025 = (hy && hy.years && hy.years["2025"]) ? hy.years["2025"] : {};
      let hy_2020 = (hy && hy.years && hy.years["2020"]) ? hy.years["2020"] : {};
      let hy_irri_cagr = SubnationalHttpParsers.computeCagr(hy_2020.tot_irri, hy_2025.tot_irri, 5);
      let fao_irri_cagr = (fl && fl.cagr_2015_latest && fl.cagr_2015_latest["6690"] !== undefined) ? fl.cagr_2015_latest["6690"] : null;
      let raw_irri_trend = (fao_irri_cagr !== null) ? 0.5*fao_irri_cagr + 0.5*(hy_irri_cagr || 0.0) : (hy_irri_cagr || 0.0);
      let clamped_2026_irri_factor = Number((1.0 + Math.max(-0.02, Math.min(0.02, raw_irri_trend))).toFixed(5));

      let hy_crop_cagr = SubnationalHttpParsers.computeCagr(hy_2020.cropland, hy_2025.cropland, 5);
      let fao_crop_cagr = (fl && fl.cagr_2015_latest && fl.cagr_2015_latest["6620"] !== undefined) ? fl.cagr_2015_latest["6620"] : null;
      let raw_crop_trend = (fao_crop_cagr !== null) ? 0.5*fao_crop_cagr + 0.5*(hy_crop_cagr || 0.0) : (hy_crop_cagr || 0.0);
      let clamped_2026_crop_factor = Number((1.0 + Math.max(-0.02, Math.min(0.02, raw_crop_trend))).toFixed(5));

      let fao_rice_harv_km2 = (fr && fr.latest)
        ? fr.latest.value_km2
        : ((iso3 && owid.rice_by_iso3[iso3]) ? owid.rice_by_iso3[iso3].area_km2_latest : 0.0);
      let hy_rice_phys_km2 = hy_2025.tot_rice || 0.0;
      let emp_r_phys_harv = (fao_rice_harv_km2 > 1.0 && hy_rice_phys_km2 > 0.0)
        ? Math.max(0.45, Math.min(1.0, Number((hy_rice_phys_km2/fao_rice_harv_km2).toFixed(3))))
        : null;
      let rp = (iso3 && rice_priors[iso3]) ? rice_priors[iso3] : null;
      let r_phys_to_harv = rp ? rp.r_phys_to_harv : (emp_r_phys_harv !== null ? emp_r_phys_harv : 1.0);
      let hy_rice_ir_share = (hy_rice_phys_km2 > 0.0 && hy_2025.ir_rice !== undefined)
        ? Number((hy_2025.ir_rice/hy_rice_phys_km2).toFixed(4))
        : (rp ? rp.modern_ir_share : 0.0);

      countries[String(m49)] = {
        aai_aei_ratio: aai_aei_ratio,
        aai_aei_source: (emp_ratio !== null) ? "FAOSTAT_empirical" : ((gmia_ratio !== null) ? "GMIA_v5_Siebert2015" : "Regional_default"),
        faostat_latest: fl ? fl.latest : null,
        faostat_rice_latest: fr ? fr.latest : null,
        hyde35_2000_km2: (hy && hy.years && hy.years["2000"]) ? hy.years["2000"] : null,
        hyde35_2025_km2: hy ? hy_2025 : null,
        hyde35_hollinger_la_2025_km2: hy ? hy.hollinger_la_2025_km2 : null,
        hyde35_maxln_km2: hy ? hy.maxln_km2 : null,
        iso3: iso3,
        m49: m49,
        name: name,
        owid_2020_cropland_km2: (iso3 && owid.landuse_by_iso3[iso3]) ? owid.landuse_by_iso3[iso3].cropland_km2_latest : null,
        rice_empirical_phys_to_harv: emp_r_phys_harv,
        rice_ir_share_2025: hy_rice_ir_share,
        rice_mci: Number((1.0/r_phys_to_harv).toFixed(3)),
        rice_r_phys_to_harv: r_phys_to_harv,
        trend_2026_cropland_factor: clamped_2026_crop_factor,
        trend_2026_irri_factor: clamped_2026_irri_factor,
        wdi_latest: wd ? wd.latest : null
      };
    }

    //Return statement
    return countries;
  }


  /**
   * Builds the complete 25-territory Small Island & Marginal Territory Dossier
   * fusing landuse_config.json5, Hollinger landarea.nc, HYDE 3.5 diagnostics,
   * FAOSTAT, WDI, and scholarly priors.
   *
   * @param {Object} arg0_inputs
   *
   * @returns {Array<Object>}
   */
  static buildSmallIslandDossier (arg0_inputs) {
    //Convert from parameters
    let inputs = arg0_inputs;

    //Declare local instance variables
    let config = inputs.config;
    let fao_lu = inputs.faostat_landuse.by_m49;
    let fao_rice = inputs.faostat_rice.by_m49;
    let priors = inputs.ref_sids;
    let regions = [];
    let sids_grid = inputs.hyde_agg.sids_grid_stats;
    let wdi = inputs.wdi.by_iso3;

    for (let i = 0; i < config.small_island_regions.length; i++) {
      let reg = config.small_island_regions[i];
      let grid_stat = sids_grid[reg.name] || {};
      let prior = priors[reg.name] || {};
      let is_subnational_parent = (reg.name === "Azores" || reg.name === "Madeira" || reg.name === "Galapagos");
      let fl = (!is_subnational_parent && fao_lu[reg.iso_num]) ? fao_lu[reg.iso_num] : null;
      let fr = (!is_subnational_parent && fao_rice[reg.iso_num]) ? fao_rice[reg.iso_num] : null;
      let wd = (!is_subnational_parent && wdi[reg.iso3]) ? wdi[reg.iso3] : null;

      let la_km2 = grid_stat.hollinger_la_2025_km2 || 0.0;
      let fao_crop = (fl && fl.latest && fl.latest["6620"]) ? fl.latest["6620"].value_km2 : null;
      let fao_land = (fl && fl.latest && fl.latest["6601"]) ? fl.latest["6601"].value_km2 : null;
      let fao_graz = (fl && fl.latest && fl.latest["6655"]) ? fl.latest["6655"].value_km2 : null;
      let fao_aei = (fl && fl.latest && fl.latest["6690"]) ? fl.latest["6690"].value_km2 : null;
      let fao_crop_frac = (fao_crop !== null && fao_land && fao_land > 0) ? Math.min(0.90, Number((fao_crop/fao_land).toFixed(4))) : null;
      let fao_graz_frac = (fao_graz !== null && fao_land && fao_land > 0) ? Math.min(0.95, Number((fao_graz/fao_land).toFixed(4))) : null;
      let fao_irri_share = (fao_aei !== null && fao_crop && fao_crop > 0) ? Math.min(1.0, Number(((fao_aei*0.85)/fao_crop).toFixed(4))) : null;

      let crop_frac = (fao_crop_frac !== null) ? fao_crop_frac : prior.cropland_frac_of_land;
      let graz_frac = (fao_graz_frac !== null) ? fao_graz_frac : prior.grazing_frac_of_land;
      let irri_share = (fao_irri_share !== null) ? fao_irri_share : prior.irrigated_share_of_cropland;
      let rice_share = (fr && fr.latest && fao_crop && fao_crop > 0)
        ? Math.min(1.0, Number((fr.latest.value_km2/fao_crop).toFixed(4)))
        : prior.rice_share_of_cropland;

      let hyde_crop_2025 = (grid_stat.hyde35_2025_km2 && grid_stat.hyde35_2025_km2.cropland !== undefined)
        ? grid_stat.hyde35_2025_km2.cropland
        : 0.0;
      let hyde_graz_2025 = (grid_stat.hyde35_2025_km2 && grid_stat.hyde35_2025_km2.grazing !== undefined)
        ? grid_stat.hyde35_2025_km2.grazing
        : 0.0;
      let hyde_uopp_2025 = (grid_stat.hyde35_2025_km2 && grid_stat.hyde35_2025_km2.uopp !== undefined)
        ? grid_stat.hyde35_2025_km2.uopp
        : 0.0;
      let status_in_hyde35 = (hyde_crop_2025 === 0.0 && hyde_graz_2025 === 0.0 && hyde_uopp_2025 === 0.0)
        ? "completely_missing_in_hyde35"
        : "present_but_truncated_or_unharmonised";

      regions.push({
        boxes: reg.boxes,
        cropland_frac_of_land: crop_frac,
        estimated_2025_cropland_km2: Number((la_km2*crop_frac).toFixed(3)),
        estimated_2025_grazing_km2: Number((la_km2*graz_frac).toFixed(3)),
        estimated_2025_tot_irri_km2: Number((la_km2*crop_frac*irri_share).toFixed(3)),
        estimated_2025_tot_rice_km2: Number((la_km2*crop_frac*rice_share).toFixed(3)),
        estimated_2025_uopp_km2: Number((la_km2*prior.uopp_frac_of_land).toFixed(3)),
        faostat_observed: fl ? {
          cropland_km2: fao_crop,
          equipped_irri_km2: fao_aei,
          grazing_km2: fao_graz,
          land_area_km2: fao_land,
          rice_harvested_km2: (fr && fr.latest) ? fr.latest.value_km2 : 0.0
        } : null,
        grazing_frac_of_land: graz_frac,
        historical_trajectory_type: prior.historical_trajectory_type,
        hollinger_landarea_2025_km2: la_km2,
        hollinger_positive_cells: grid_stat.hollinger_positive_cells || 0,
        hyde35_2025_grid_km2: grid_stat.hyde35_2025_km2 || {},
        hyde35_maxln_km2: grid_stat.maxln_km2 || 0.0,
        hyde35_status: status_in_hyde35,
        ir_rice_share_of_rice: prior.ir_rice_share_of_rice,
        irrigated_share_of_cropland: irri_share,
        island_type: prior.island_type,
        iso3: reg.iso3,
        iso_num: reg.iso_num,
        name: reg.name,
        notes: prior.notes,
        pasture_frac_of_grazing: prior.pasture_frac_of_grazing,
        rangeland_frac_of_grazing: Number((1.0 - prior.pasture_frac_of_grazing).toFixed(3)),
        rice_share_of_cropland: rice_share,
        settlement_year: reg.settlement_year,
        shifting_cultivation_present: prior.shifting_cultivation_present,
        sources: prior.sources,
        uopp_frac_of_land: prior.uopp_frac_of_land,
        wdi_observed: wd ? wd.latest : null
      });
    }

    //Return statement
    return regions;
  }


  /**
   * Loads local reference grids and tabular metadata (iso_cr, sub_iso_cr, maxln_cr,
   * landarea.nc 2025, iso2_geocodes.csv, and ArchaeoGLOBE consensus assessment).
   *
   * @param {Object} arg0_paths
   * @param {Object} arg1_config
   *
   * @returns {Promise<Object>}
   */
  static async loadLocalMetadata (arg0_paths, arg1_config) {
    //Convert from parameters
    let paths = arg0_paths;
    let config = arg1_config;

    //Declare local instance variables
    let arch_path = path.resolve(paths.base_dir, config.sources.archaeoglobe_csv_rel);
    let arch_regions = [];
    let base_dir = paths.base_dir;
    let geo_path = path.resolve(base_dir, config.sources.iso2_geocodes_csv_rel);
    let geocode_by_iso3 = {};
    let iso_grid = GeoGridUtils.readEsriAsciiFloat32(path.resolve(base_dir, config.sources.iso_cr_asc_rel), { allow_negative: true });
    let landarea_handle = await NetCDF4Writer.openRead(path.resolve(base_dir, config.sources.landarea_nc_rel));
    let landarea_2025 = landarea_handle.getSlice("land_area", [[217, 218], [0, 2160], [0, 4320]]);
    let maxln_grid = GeoGridUtils.readEsriAsciiFloat32(path.resolve(base_dir, config.sources.maxln_cr_asc_rel));
    let sub_iso_grid = GeoGridUtils.readEsriAsciiFloat32(path.resolve(base_dir, config.sources.sub_iso_cr_asc_rel), { allow_negative: true });

    landarea_handle.close();

    let geo_lines = fs.readFileSync(geo_path, "utf8").trim().split(/\r?\n/);
    for (let i = 1; i < geo_lines.length; i++) {
      let cols = geo_lines[i].split(";");
      if (cols.length >= 3 && cols[1]) {
        geocode_by_iso3[cols[1].trim()] = {
          iso2: cols[0].trim(),
          iso3: cols[1].trim(),
          name: cols[2].trim()
        };
      }
    }

    if (fs.existsSync(arch_path)) {
      let arch_lines = fs.readFileSync(arch_path, "utf8").trim().split(/\r?\n/);
      let bp_years = [-8000, -6000, -4000, -2000, -1000, 0, 1000, 1500, 1750, 1850];

      for (let i = 1; i < arch_lines.length; i++) {
        let row = SubnationalHttpParsers.parseCsvLine(arch_lines[i]);
        let ex_onset = null;
        let in_onset = null;
        let pas_onset = null;

        for (let x = 0; x < 10; x++) {
          let ex_val = row[12 + x];
          let in_val = row[22 + x];
          let pas_val = row[32 + x];
          if (ex_onset === null && ex_val && ex_val !== "None") ex_onset = bp_years[x];
          if (in_onset === null && in_val && in_val !== "None") in_onset = bp_years[x];
          if (pas_onset === null && pas_val && pas_val !== "None") pas_onset = bp_years[x];
        }
        arch_regions.push({
          exagr_onset_year: ex_onset,
          inag_onset_year: in_onset,
          label: row[1],
          pastoral_onset_year: pas_onset,
          region_id: Number(row[0])
        });
      }
    }

    //Return statement
    return {
      archaeoglobe_regions: arch_regions,
      geocode_by_iso3: geocode_by_iso3,
      iso_grid: iso_grid,
      landarea_2025: landarea_2025,
      maxln_grid: maxln_grid,
      sub_iso_grid: sub_iso_grid
    };
  }


  /**
   * Reads all 14 Pass-1 steering spec.json files under landuse/steering/.
   *
   * @param {string} arg0_steering_root
   *
   * @returns {Object}
   */
  static loadSteeringSpecs (arg0_steering_root) {
    //Convert from parameters
    let steering_root = arg0_steering_root;

    //Declare local instance variables
    let entries = fs.readdirSync(steering_root, { withFileTypes: true });
    let specs = {};

    for (let i = 0; i < entries.length; i++) {
      let ent = entries[i];
      if (!ent.isDirectory() || ent.name.startsWith("_")) continue;
      let spec_path = path.join(steering_root, ent.name, "spec.json");
      if (fs.existsSync(spec_path)) {
        let parsed = JSON.parse(fs.readFileSync(spec_path, "utf8"));
        specs[ent.name] = {
          dependencies: parsed.dependencies || [],
          empirical_parameters: parsed.empirical_parameters || {},
          hollinger_adaptations: parsed.hollinger_adaptations || {},
          indicator: parsed.indicator,
          is_derived: Boolean(parsed.is_derived)
        };
      }
    }

    //Return statement
    return specs;
  }


  /**
   * Executes the full Pass-2 subnational, irrigation, rice, MapBiomas, and SIDS extraction pipeline.
   *
   * @returns {Promise<void>}
   */
  static async run () {
    //Declare local instance variables
    let config = GeoGridUtils.loadConfig("landuse_config.json5");
    let paths = GeoGridUtils.resolveLandusePaths("cropland");
    let downloads_dir = path.join(paths.raw_dir, "downloads");
    let manifest_path = path.join(paths.raw_dir, "_manifest_part_subnational.json");
    let out_path = path.join(paths.raw_dir, "subnational_irrigation_rice_sids.json");
    let start_ts = Date.now();

    SubnationalHttpParsers.ensureDir(paths.raw_dir);
    SubnationalHttpParsers.ensureDir(paths.intermediate_dir);
    SubnationalHttpParsers.ensureDir(downloads_dir);

    console.log("[Pass-2] Loading Pass-1 steering specs and local reference grids ...");
    let steering_specs = this.loadSteeringSpecs(paths.steering_root);
    let local_meta = await this.loadLocalMetadata(paths, config);

    console.log("[Pass-2] Fetching live open statistical & scholarly sources ...");
    let iso_m49_buf = await SubnationalHttpParsers.downloadToCache(
      "https://raw.githubusercontent.com/lukes/ISO-3166-Countries-with-Regional-Codes/master/all/all.json",
      path.join(downloads_dir, "iso3166_m49.json"),
      "ISO3166_M49_Lookup"
    );
    let iso_m49 = { iso3_by_m49: {}, m49_by_iso3: {} };
    if (iso_m49_buf.length > 0) {
      let rows = JSON.parse(iso_m49_buf.toString("utf8"));
      for (let i = 0; i < rows.length; i++) {
        let row = rows[i];
        let m49 = Number(row["country-code"]);
        let iso3 = row["alpha-3"];
        if (m49 > 0 && iso3) {
          iso_m49.iso3_by_m49[m49] = iso3;
          iso_m49.m49_by_iso3[iso3] = m49;
        }
      }
      iso_m49.iso3_by_m49[736] = "SDN";
      iso_m49.iso3_by_m49[891] = "SRB";
    }

    let faostat_landuse = await SubnationalHttpParsers.parseFaostatInputs(
      config.external_apis.faostat_landuse_zip,
      path.join(downloads_dir, "faostat_inputs_landuse.zip")
    );
    let faostat_rice = await SubnationalHttpParsers.parseFaostatRice(
      config.external_apis.faostat_crops_zip,
      path.join(downloads_dir, "faostat_production_crops_livestock.zip")
    );
    let wdi = await SubnationalHttpParsers.fetchWdiDatasets(config, iso_m49);
    let owid = await SubnationalHttpParsers.parseOwidCsvs(downloads_dir);
    let mapbiomas_brazil = await SubnationalHttpParsers.parseMapBiomasBrazil(
      path.join(downloads_dir, "mapbiomas_brazil_col11_biome_state.xlsx")
    );
    let mapbiomas_indonesia = await SubnationalHttpParsers.parseMapBiomasIndonesia(
      path.join(downloads_dir, "mapbiomas_indonesia_col3_coverage.xlsx")
    );
    let crossref_refs = await SubnationalHttpParsers.fetchCrossRefMetadata();
    let hyde_agg = await this.aggregateHyde35Grids(paths, config, local_meta);

    let ref_irrigation = SubnationalReferenceTables.getNationalIrrigationRatios();
    let ref_irrigation_curves = SubnationalReferenceTables.getRegionalIrrigationCurves();
    let ref_rice_mci = SubnationalReferenceTables.getRiceMultiCroppingPriors();
    let ref_rice_holocene = SubnationalReferenceTables.getHoloceneRiceDiffusionCurves();
    let ref_china = SubnationalReferenceTables.getYuEtAlChinaSeries();
    let ref_sids = SubnationalReferenceTables.getSmallIslandPriors();

    let all_countries = this.buildAllCountriesTable({
      faostat_landuse: faostat_landuse,
      faostat_rice: faostat_rice,
      hyde_agg: hyde_agg,
      iso_m49: iso_m49,
      local_meta: local_meta,
      owid: owid,
      ref_irrigation: ref_irrigation,
      ref_rice: ref_rice_mci,
      wdi: wdi
    });
    let sids_dossier = this.buildSmallIslandDossier({
      config: config,
      faostat_landuse: faostat_landuse,
      faostat_rice: faostat_rice,
      hyde_agg: hyde_agg,
      ref_sids: ref_sids,
      wdi: wdi
    });

    let filterSubnational = (arg0_iso) => Object.entries(hyde_agg.subnational_sums)
      .filter((kv) => kv[1].iso_num === arg0_iso)
      .map((kv) => ({ sub_iso: Number(kv[0]), maxln_km2: Number(kv[1].maxln_km2.toFixed(2)), years: kv[1].years }));

    let aus_sub = filterSubnational(36);
    let china_sub = filterSubnational(156);
    let india_sub = filterSubnational(356);
    let usa_sub = filterSubnational(840);

    fs.writeFileSync(path.join(paths.intermediate_dir, "wdi_country_series.json"), JSON.stringify(wdi));
    fs.writeFileSync(path.join(paths.intermediate_dir, "faostat_landuse_rice_series.json"), JSON.stringify({
      faostat_landuse: faostat_landuse,
      faostat_rice: faostat_rice
    }));
    fs.writeFileSync(path.join(paths.intermediate_dir, "mapbiomas_brazil_indonesia_series.json"), JSON.stringify({
      brazil_col11: mapbiomas_brazil,
      indonesia_col3: mapbiomas_indonesia
    }));
    fs.writeFileSync(path.join(paths.intermediate_dir, "hyde35_country_subnational_sums.json"), JSON.stringify(hyde_agg));

    let dossier_output = {
      metadata: {
        crossref_verified_citations: crossref_refs,
        generated_at_utc: new Date().toISOString(),
        pass: 2,
        pipeline: "landuse_Hollinger",
        steering_indicators_loaded: Object.keys(steering_specs).sort()
      },
      irrigation: {
        national_aai_aei_ratios: ref_irrigation,
        regional_pre_1960_curves: ref_irrigation_curves,
        trend_2020_2026_summary: {
          method: "Blended FAOSTAT AEI/AAI 2015-latest CAGR + HYDE 3.5 2020-2025 national tot_irri CAGR, clamped to [-2.0%, +2.0%]/yr",
          sample_major_irrigators: ["CHN", "IND", "USA", "PAK", "BRA", "EGY", "IDN", "IRN"].map((iso3) => {
            let hit = Object.values(all_countries).find((c) => c.iso3 === iso3);
            return hit ? {
              aai_aei_ratio: hit.aai_aei_ratio,
              hyde35_2025_tot_irri_km2: hit.hyde35_2025_km2 ? hit.hyde35_2025_km2.tot_irri : null,
              iso3: iso3,
              trend_2026_irri_factor: hit.trend_2026_irri_factor
            } : null;
          }).filter(Boolean)
        }
      },
      rice: {
        holocene_domestication_and_diffusion: ref_rice_holocene,
        multi_cropping_and_irrigated_shares: ref_rice_mci,
        owid_rice_latest_count: Object.keys(owid.rice_by_iso3).length
      },
      subnational_national_updates: {
        australia_subnational_hyde35: {
          nlwra_exclusion_note: "Central Australia NLWRA non-used land mask excludes arid interior cropland while retaining Murray-Darling irrigation and WA/SE rainfed wheatbelt.",
          subnational_unit_count: aus_sub.length,
          units: aus_sub
        },
        brazil_mapbiomas_col11: {
          biomes_count: Object.keys(mapbiomas_brazil.by_biome).length,
          by_biome: mapbiomas_brazil.by_biome,
          national_km2: mapbiomas_brazil.national_km2,
          source: mapbiomas_brazil.source,
          states_count: Object.keys(mapbiomas_brazil.by_state).length
        },
        china_yu_et_al_and_subnational: {
          provinces_count: china_sub.length,
          provinces: china_sub,
          yu_et_al_series: ref_china
        },
        india_subnational_hyde35: {
          subnational_unit_count: india_sub.length,
          units: india_sub
        },
        indonesia_mapbiomas_col3: {
          by_island_group: mapbiomas_indonesia.by_island_group,
          island_groups_count: Object.keys(mapbiomas_indonesia.by_island_group).length,
          national_km2: mapbiomas_indonesia.national_km2,
          source: mapbiomas_indonesia.source
        },
        usa_subnational_hyde35: {
          subnational_unit_count: usa_sub.length,
          units: usa_sub
        }
      },
      all_countries_calibration: all_countries,
      small_island_regions_dossier: sids_dossier,
      archaeoglobe_onset_summary: {
        region_count: local_meta.archaeoglobe_regions.length,
        regions: local_meta.archaeoglobe_regions
      }
    };

    fs.writeFileSync(out_path, JSON.stringify(dossier_output, null, 2));

    let manifest = {
      component: "subnational_irrigation_rice_sids",
      duration_seconds: Number(((Date.now() - start_ts)/1000.0).toFixed(2)),
      generated_at_utc: new Date().toISOString(),
      output_files: [
        "landuse/1.raw_data/subnational_irrigation_rice_sids.json",
        "landuse/1.raw_data/_manifest_part_subnational.json",
        "landuse/2.intermediates/wdi_country_series.json",
        "landuse/2.intermediates/faostat_landuse_rice_series.json",
        "landuse/2.intermediates/mapbiomas_brazil_indonesia_series.json",
        "landuse/2.intermediates/hyde35_country_subnational_sums.json"
      ],
      verification_counts: {
        all_countries_count: Object.keys(all_countries).length,
        faostat_landuse_areas: faostat_landuse.area_count,
        faostat_rice_producers: faostat_rice.country_count,
        hyde35_iso_countries: Object.keys(hyde_agg.country_sums).length,
        mapbiomas_brazil_states: Object.keys(mapbiomas_brazil.by_state).length,
        mapbiomas_indonesia_island_groups: Object.keys(mapbiomas_indonesia.by_island_group).length,
        small_island_regions_count: sids_dossier.length,
        steering_specs_read: Object.keys(steering_specs).length,
        wdi_economies: wdi.country_count
      }
    };

    fs.writeFileSync(manifest_path, JSON.stringify(manifest, null, 2));
    console.log(`[Pass-2] Extraction complete in ${manifest.duration_seconds}s.`);
    console.log("[Pass-2] Verification counts:", JSON.stringify(manifest.verification_counts));
  }
}

if (require.main === module) {
  SubnationalRegionalExtractor.run().catch((err) => {
    console.error("[Pass-2] Fatal error:", err);
    process.exitCode = 1;
  });
}

module.exports = SubnationalRegionalExtractor;
