"use strict";

let fs = require("node:fs");
let path = require("node:path");

let GeoGridUtils = require("./GeoGridUtils");
let NetCDF4Writer = require("./NetCDF4Writer");

/**
 * Shared Pass-3 harmonisation engine for all 14 Hollinger land-use indicators.
 * Handles 219-timestep mapping, dynamic landarea.nc masking, 5x5 marginal coastline
 * continuity, paleo-shelf decay, SIDS statistical/GHSL allocation, and 2026 projection.
 */
class LanduseHarmoniser {
  /**
   * Maps a signed Hollinger year (-10000..2026) to HYDE 3.5 NetCDF indices and population-weighted interpolation factor.
   *
   * @param {number} arg0_year
   * @param {Array<number>} arg1_hyde_years
   * @param {Object|null} [arg2_bce_weights]
   *
   * @returns {{ idx0: number, idx1: number, is_2026: boolean, weight: number, y0: number, y1: number }}
   */
  static buildHydeTimeMapEntry (arg0_year, arg1_hyde_years, arg2_bce_weights) {
    //Convert from parameters
    let year = Math.trunc(Number(arg0_year));
    let hyde_years = arg1_hyde_years;
    let bce_weights = arg2_bce_weights ? arg2_bce_weights : null;

    //Declare local instance variables
    let last_idx = hyde_years.length - 1;

    if (year > hyde_years[last_idx]) {
      //Return statement
      return {
        idx0: last_idx,
        idx1: last_idx,
        is_2026: true,
        weight: 0.0,
        y0: hyde_years[last_idx],
        y1: hyde_years[last_idx],
      };
    }

    let exact_idx = hyde_years.indexOf(year);
    if (exact_idx !== -1) {
      //Return statement
      return {
        idx0: exact_idx,
        idx1: exact_idx,
        is_2026: false,
        weight: 0.0,
        y0: year,
        y1: year,
      };
    }

    let i0 = 0;
    let i1 = 1;
    for (let i = 0; i < last_idx; i++) {
      if (year >= hyde_years[i] && year <= hyde_years[i + 1]) {
        i0 = i;
        i1 = i + 1;
        break;
      }
    }

    let y0 = hyde_years[i0];
    let y1 = hyde_years[i1];
    let w = (y1 > y0) ? (year - y0)/(y1 - y0) : 0.0;

    if (bce_weights && year < 0 && bce_weights[String(year)] !== undefined) {
      let pop_w = Number(bce_weights[String(year)]);
      if (Number.isFinite(pop_w) && pop_w >= 0.0 && pop_w <= 1.0)
        w = 0.65*pop_w + 0.35*w;
    }

    //Return statement
    return {
      idx0: i0,
      idx1: i1,
      is_2026: false,
      weight: Math.min(1.0, Math.max(0.0, w)),
      y0: y0,
      y1: y1,
    };
  }

  /**
   * Computes climate suitability [0.05..1.0] for agriculture/grazing from Holdridge lifezones (1..38) and Koppen-Geiger (1..30).
   *
   * @param {number} arg0_hlz_code
   * @param {number} arg1_kg_code
   * @param {string} [arg2_mode="crop"] - "crop" | "grazing" | "shifting"
   *
   * @returns {number}
   */
  static computeClimateSuitability (arg0_hlz_code, arg1_kg_code, arg2_mode) {
    //Convert from parameters
    let hlz = arg0_hlz_code;
    let kg = arg1_kg_code;
    let mode = arg2_mode ? arg2_mode : "crop";

    if (hlz === 0 || kg === 0) return 0.0;

    if (mode === "shifting") {
      if (hlz >= 35 && hlz <= 38) return 1.0;
      if (hlz >= 27 && hlz <= 30) return 0.90;
      if (hlz === 34 || hlz === 26 || hlz === 33) return 0.55;
      if (hlz >= 20 && hlz <= 23) return 0.40;
      if (hlz >= 14 && hlz <= 16) return 0.15;
      if (hlz === 1 || kg === 29 || kg === 30) return 0.0;
      return 0.05;
    }

    if (mode === "grazing") {
      if (hlz === 1 || kg === 30) return 0.0;
      if (kg === 29) return 0.12;
      if (kg === 4 || kg === 5) return 0.30;
      if (kg === 6 || kg === 7) return 0.85;
      return 1.0;
    }

    if (hlz === 1 || kg === 30) return 0.0;
    if (kg === 29) return 0.02;
    if (hlz >= 2 && hlz <= 5) return 0.08;
    if (kg === 4 || kg === 5) return 0.15;
    if (kg === 6 || kg === 7) return 0.55;
    if (hlz >= 6 && hlz <= 10) return 0.35;

    //Return statement
    return 1.0;
  }

  /**
   * Computes a 5x5 local core intensity around pixel (row, col),
   * anchored to the nearest core cell so empty coastal headlands do not bleed inland activity.
   * When arg8_use_la_denom is true (for capped Pass-1A core outputs), divides directly by Hollinger la
   * so lagoon pixels (maxln < la) and narrow peninsulas (la < maxln) both yield exact physical dc = out/la.
   *
   * @param {Float32Array} arg0_hyde_slice
   * @param {Float32Array} arg1_hyde_maxln
   * @param {number} arg2_row
   * @param {number} arg3_col
   * @param {number} arg4_nn_idx
   * @param {number} [arg5_width=4320]
   * @param {number} [arg6_height=2160]
   * @param {Float32Array|null} [arg7_la_slice=null]
   * @param {boolean} [arg8_use_la_denom=false]
   *
   * @returns {number}
   */
  static computeLocalCoreIntensity (arg0_hyde_slice, arg1_hyde_maxln, arg2_row, arg3_col, arg4_nn_idx, arg5_width, arg6_height, arg7_la_slice, arg8_use_la_denom) {
    //Convert from parameters
    let hyde_slice = arg0_hyde_slice;
    let hyde_maxln = arg1_hyde_maxln;
    let row = arg2_row;
    let col = arg3_col;
    let nn_idx = arg4_nn_idx;
    let width = (arg5_width !== undefined) ? arg5_width : 4320;
    let height = (arg6_height !== undefined) ? arg6_height : 2160;
    let la_slice = arg7_la_slice ? arg7_la_slice : null;
    let use_la_denom = Boolean(arg8_use_la_denom);

    //Declare local instance variables
    let d_nn = 0.0;
    let nn_la = la_slice ? la_slice[nn_idx] : 1.0;
    let nn_m = hyde_maxln[nn_idx];
    let r_min = Math.max(0, row - 2);
    let r_max = Math.min(height - 1, row + 2);
    let sum_area = 0.0;
    let sum_area_all = 0.0;
    let sum_val = 0.0;
    let sum_val_all = 0.0;

    if (use_la_denom && la_slice) {
      d_nn = (nn_la > 0.0) ? Math.min(1.0, Math.max(0.0, hyde_slice[nn_idx]/nn_la)) : 0.0;
      if (d_nn <= 0.0) {
        //Return statement
        return 0.0;
      }

      for (let r = r_min; r <= r_max; r++) {
        let row_off = r*width;
        let dr = r - row;
        for (let dc = -2; dc <= 2; dc++) {
          let c = col + dc;
          if (c < 0) c += width;
          else if (c >= width) c -= width;
          let idx = row_off + c;
          if (hyde_maxln[idx] <= 0.0) continue;
          let la_p = la_slice[idx];
          if (la_p <= 0.0) continue;
          let d_p = Math.min(1.0, Math.max(0.0, hyde_slice[idx]/la_p));
          let w = 1.0/(1.0 + dr*dr + dc*dc);
          sum_val += d_p*w;
          sum_area += w;
        }
      }

      let d_idw = (sum_area > 0.0) ? Math.min(1.0, Math.max(0.0, sum_val/sum_area)) : d_nn;
      let d_blend = 0.25*d_idw + 0.75*d_nn;
      let d_cap = Math.min(0.98, 1.8*d_nn);

      //Return statement
      return Math.min(1.0, Math.max(0.0, Math.min(d_blend, d_cap)));
    }

    if (nn_la > 0.0 && nn_m >= 0.25) {
      let nn_denom = la_slice ? Math.max(nn_m, nn_la) : nn_m;
      if (nn_m >= 0.25*nn_denom)
        d_nn = Math.min(1.0, Math.max(0.0, hyde_slice[nn_idx]/nn_denom));
    }

    if (d_nn <= 0.0) {
      //Return statement
      return 0.0;
    }

    for (let r = r_min; r <= r_max; r++) {
      let row_off = r*width;
      let dr = r - row;
      for (let dc = -2; dc <= 2; dc++) {
        let c = col + dc;
        if (c < 0) c += width;
        else if (c >= width) c -= width;
        let idx = row_off + c;
        let m = hyde_maxln[idx];
        if (m > 0.0) {
          let la_p = la_slice ? la_slice[idx] : 0.0;
          let denom = Math.max(m, la_p);
          let w = 1.0/(1.0 + dr*dr + dc*dc);
          let v = Math.min(denom, Math.max(0.0, hyde_slice[idx]));
          sum_val_all += v*w;
          sum_area_all += denom*w;
          if (m >= 0.25 && m >= 0.25*denom) {
            sum_val += v*w;
            sum_area += denom*w;
          }
        }
      }
    }

    let d_idw = 0.0;
    if (sum_area > 0.0)
      d_idw = Math.min(1.0, Math.max(0.0, sum_val/sum_area));
    else if (sum_area_all > 0.0)
      d_idw = Math.min(1.0, Math.max(0.0, sum_val_all/sum_area_all));
    else
      d_idw = d_nn;

    let d_blend = 0.40*d_idw + 0.60*d_nn;
    let d_cap = Math.min(0.85, 1.8*d_nn);

    //Return statement
    return Math.min(1.0, Math.max(0.0, Math.min(d_blend, d_cap)));
  }

  /**
   * Returns the canonical 128 HYDE 3.5 years (-10000..2025).
   *
   * @returns {Array<number>}
   */
  static getHyde35Years () {
    //Declare local instance variables
    let years = [];

    for (let y = -10000; y <= -1000; y += 1000) years.push(y);
    for (let y = 0; y <= 1700; y += 100) years.push(y);
    for (let y = 1710; y <= 1950; y += 10) years.push(y);
    for (let y = 1951; y <= 2025; y += 1) years.push(y);

    //Return statement
    return years;
  }

  /**
   * Returns the 2-year interpolated GHSL population and urban mask factor for any year <= 2026.
   *
   * @param {number} arg0_year
   *
   * @returns {{ e0: number, e1: number, w: number }}
   */
  static getGhslBracket (arg0_year) {
    //Convert from parameters
    let year = Math.trunc(Number(arg0_year));

    //Declare local instance variables
    let epochs = [1975, 1980, 1985, 1990, 1995, 2000, 2005, 2010, 2015, 2020, 2025];

    if (year <= epochs[0])
      return { e0: epochs[0], e1: epochs[0], w: 0.0 };
    if (year >= epochs[epochs.length - 1])
      return { e0: epochs[epochs.length - 1], e1: epochs[epochs.length - 1], w: 0.0 };

    for (let i = 0; i < epochs.length - 1; i++) {
      if (year >= epochs[i] && year <= epochs[i + 1]) {
        let e0 = epochs[i];
        let e1 = epochs[i + 1];
        return { e0: e0, e1: e1, w: (year - e0)/(e1 - e0) };
      }
    }

    //Return statement
    return { e0: 2025, e1: 2025, w: 0.0 };
  }

  /**
   * Maps a signed Hollinger year (-10000..2026) to the canonical 219-timestep landarea/climate NetCDF index.
   *
   * @param {number} arg0_year
   * @param {Array<number>} arg1_hollinger_years
   *
   * @returns {number}
   */
  static getLandClimateIndex (arg0_year, arg1_hollinger_years) {
    //Convert from parameters
    let year = Math.trunc(Number(arg0_year));
    let years_arr = arg1_hollinger_years;

    //Declare local instance variables
    let idx = years_arr.indexOf(year);

    if (idx !== -1) return idx;
    if (year <= years_arr[0]) return 0;

    //Return statement
    return years_arr.length - 1;
  }

  /**
   * Builds a lookup from HYDE numeric ISO ID -> country multiplier / panel record.
   *
   * @param {string} arg0_base_dir
   *
   * @returns {Object}
   */
  static loadCountryPriors (arg0_base_dir) {
    //Convert from parameters
    let base_dir = arg0_base_dir;

    //Declare local instance variables
    let raw_dir = path.join(base_dir, "landuse", "1.raw_data");
    let inter_dir = path.join(base_dir, "landuse", "2.intermediates");
    let fao_panel = JSON.parse(fs.readFileSync(path.join(raw_dir, "faostat_wdi_country_panel.json"), "utf8"));
    let growth = JSON.parse(fs.readFileSync(path.join(inter_dir, "faostat_wdi_growth_multipliers.json"), "utf8"));
    let subnat = JSON.parse(fs.readFileSync(path.join(raw_dir, "subnational_irrigation_rice_sids.json"), "utf8"));
    let archaeo = JSON.parse(fs.readFileSync(path.join(raw_dir, "archaeo_historical_priors.json"), "utf8"));

    let mult_by_iso_num = {};
    let panel_by_iso3 = {};
    let panel_by_iso_num = {};
    let sids_by_name = {};

    let countries = fao_panel.countries || {};
    let c_keys = Object.keys(countries);
    for (let i = 0; i < c_keys.length; i++) {
      let iso3 = c_keys[i];
      let rec = countries[iso3];
      let meta = rec.meta || {};
      panel_by_iso3[iso3] = rec;
      if (meta.iso_num !== undefined && meta.iso_num !== null) {
        panel_by_iso_num[Number(meta.iso_num)] = rec;
        mult_by_iso_num[Number(meta.iso_num)] = rec.multipliers_2024_2026 || {};
      }
      if (meta.hyde_iso_cr_id !== undefined && meta.hyde_iso_cr_id !== null) {
        panel_by_iso_num[Number(meta.hyde_iso_cr_id)] = rec;
        mult_by_iso_num[Number(meta.hyde_iso_cr_id)] = rec.multipliers_2024_2026 || {};
      }
    }

    let iso_lookup = fao_panel.hyde_iso_cr_lookup || growth.hyde_iso_cr_lookup || {};
    let l_keys = Object.keys(iso_lookup);
    for (let i = 0; i < l_keys.length; i++) {
      let hid = Number(l_keys[i]);
      let info = iso_lookup[l_keys[i]];
      let rec = (info && info.iso3) ? panel_by_iso3[info.iso3] : null;
      if (rec) {
        panel_by_iso_num[hid] = rec;
        mult_by_iso_num[hid] = rec.multipliers_2024_2026 || {};
      }
    }

    let bce_weights = {};
    let bce_arr = (archaeo.global_population_anchors && Array.isArray(archaeo.global_population_anchors.bce_centennial_weights))
      ? archaeo.global_population_anchors.bce_centennial_weights : [];
    for (let i = 0; i < bce_arr.length; i++)
      bce_weights[String(bce_arr[i].year)] = bce_arr[i].pop_weighted_fraction;

    let sids_arr = Array.isArray(subnat.small_island_regions_dossier) ? subnat.small_island_regions_dossier : [];
    for (let i = 0; i < sids_arr.length; i++)
      sids_by_name[sids_arr[i].name] = sids_arr[i];

    //Return statement
    return {
      archaeo: archaeo,
      bce_weights: bce_weights,
      fao_panel: fao_panel,
      gapminder_by_iso3: (archaeo.gapminder_population && archaeo.gapminder_population.countries) ? archaeo.gapminder_population.countries : {},
      growth: growth,
      mult_by_iso_num: mult_by_iso_num,
      panel_by_iso3: panel_by_iso3,
      panel_by_iso_num: panel_by_iso_num,
      sids_by_name: sids_by_name,
      subnat: subnat,
    };
  }

  /**
   * Builds per-pixel SIDS metadata array (region index -1 if not in a SIDS bounding box) for fast worker lookup.
   *
   * @param {Object} arg0_landuse_cfg
   * @param {number} [arg1_width=4320]
   * @param {number} [arg2_height=2160]
   *
   * @returns {{ pixel_sids_idx: Int16Array, regions: Array<Object> }}
   */
  static buildSidsPixelMap (arg0_landuse_cfg, arg1_width, arg2_height) {
    //Convert from parameters
    let cfg = arg0_landuse_cfg;
    let width = (arg1_width !== undefined) ? arg1_width : 4320;
    let height = (arg2_height !== undefined) ? arg2_height : 2160;

    //Declare local instance variables
    let pixel_sids_idx = new Int16Array(width*height);
    let regions = cfg.small_island_regions || [];

    pixel_sids_idx.fill(-1);
    for (let i = 0; i < regions.length; i++) {
      let reg = regions[i];
      let boxes = reg.boxes || [];
      for (let x = 0; x < boxes.length; x++) {
        let [lat_min, lat_max, lon_min, lon_max] = boxes[x];
        let r0 = Math.max(0, Math.floor(((90.0 - lat_max)/180.0)*height));
        let r1 = Math.min(height - 1, Math.ceil(((90.0 - lat_min)/180.0)*height));
        let c0 = Math.max(0, Math.floor(((lon_min + 180.0)/360.0)*width));
        let c1 = Math.min(width - 1, Math.ceil(((lon_max + 180.0)/360.0)*width));
        for (let r = r0; r <= r1; r++) {
          let row_off = r*width;
          for (let c = c0; c <= c1; c++)
            pixel_sids_idx[row_off + c] = i;
        }
      }
    }

    //Return statement
    return { pixel_sids_idx: pixel_sids_idx, regions: regions };
  }

  /**
   * Reads and sanitises a HYDE 3.5 NetCDF variable slice (replacing -9999/NaN/negatives with 0.0), interpolating if needed.
   *
   * @param {Object} arg0_nc_handle
   * @param {string} arg1_var_name
   * @param {Object} arg2_time_entry
   *
   * @returns {Float32Array}
   */
  static readHydeSliceClean (arg0_nc_handle, arg1_var_name, arg2_time_entry) {
    //Convert from parameters
    let nc_handle = arg0_nc_handle;
    let var_name = arg1_var_name;
    let entry = arg2_time_entry;

    //Declare local instance variables
    let raw0 = nc_handle.getSlice(var_name, [[entry.idx0, entry.idx0 + 1], [0, 2160], [0, 4320]]);
    let n = raw0.length;
    let out = new Float32Array(n);

    if (entry.idx0 === entry.idx1 || entry.weight <= 0.0) {
      for (let i = 0; i < n; i++) {
        let v = raw0[i];
        out[i] = (Number.isFinite(v) && v > 0.0) ? v : 0.0;
      }
      //Return statement
      return out;
    }

    let raw1 = nc_handle.getSlice(var_name, [[entry.idx1, entry.idx1 + 1], [0, 2160], [0, 4320]]);
    let w1 = entry.weight;
    let w0 = 1.0 - w1;

    for (let i = 0; i < n; i++) {
      let v0 = (Number.isFinite(raw0[i]) && raw0[i] > 0.0) ? raw0[i] : 0.0;
      let v1 = (Number.isFinite(raw1[i]) && raw1[i] > 0.0) ? raw1[i] : 0.0;
      out[i] = w0*v0 + w1*v1;
    }

    //Return statement
    return out;
  }

  /**
   * Reads a raw binary Uint8Array file from disk.
   *
   * @param {string} arg0_file_path
   *
   * @returns {Uint8Array}
   */
  static readUint8Bin (arg0_file_path) {
    //Convert from parameters
    let file_path = arg0_file_path;

    //Return statement
    return new Uint8Array(fs.readFileSync(file_path));
  }

  /**
   * Reads a raw binary Uint16Array file from disk.
   *
   * @param {string} arg0_file_path
   *
   * @returns {Uint16Array}
   */
  static readUint16Bin (arg0_file_path) {
    //Convert from parameters
    let file_path = arg0_file_path;

    //Declare local instance variables
    let buf = fs.readFileSync(file_path);
    let out = new Uint16Array(buf.byteLength/2);
    new Uint8Array(out.buffer).set(buf);

    //Return statement
    return out;
  }

  /**
   * Reads a raw binary Uint32Array file from disk.
   *
   * @param {string} arg0_file_path
   *
   * @returns {Uint32Array}
   */
  static readUint32Bin (arg0_file_path) {
    //Convert from parameters
    let file_path = arg0_file_path;

    //Declare local instance variables
    let buf = fs.readFileSync(file_path);
    let out = new Uint32Array(buf.byteLength/4);
    new Uint8Array(out.buffer).set(buf);

    //Return statement
    return out;
  }
}

module.exports = LanduseHarmoniser;
