"use strict";

let GRID_H = 2160;
let GRID_W = 4320;
let BLOCK_PX = 12;
let BLOCK_H = 180;
let BLOCK_W = 360;
let TOTAL_BLOCKS = 64800;
let TOTAL_PX = 9331200;

/**
 * Pure computational kernels for Pass-3 shifting cultivation downscaling:
 * suitability weighting, HYDE 3.3 BCE/post-2023 interpolation, strict 1-degree conservative
 * Tobler (1979) pycnophylactic 5-arcminute downscaling, SIDS reconstruction, and paleo-shelf decay.
 */
class ShiftingDownscaler {

  /**
   * Extends shifting cultivation onto exposed Holocene paleo-shelves (Sundaland, Sahul)
   * and immediate coastal margins outside HYDE maxln > 0 where the host 1-degree block has zero
   * HYDE target, using periodic core_dist_px decay modulated by Holdridge/Koppen/terrain suitability.
   *
   * @param {Float32Array} arg0_out_grid
   * @param {Float32Array} arg1_avail
   * @param {Float32Array} arg2_w_shift
   * @param {Float32Array} arg3_b_target
   * @param {Float32Array} arg4_b_avail
   * @param {Object} arg5_static
   */
  static applyPaleoShelfDecay (arg0_out_grid, arg1_avail, arg2_w_shift, arg3_b_target, arg4_b_avail, arg5_static) {
    //Convert from parameters
    let out_grid = arg0_out_grid;
    let avail = arg1_avail;
    let w_shift = arg2_w_shift;
    let b_target = arg3_b_target;
    let b_avail = arg4_b_avail;
    let stat = arg5_static;

    //Declare local instance variables
    let b_maxln = stat.b_maxln || null;
    let core_dist = stat.core_dist_px;
    let core_nn = stat.core_nn_idx;
    let ghsl25 = stat.ghsl_pop_2025;
    let ghsl75 = stat.ghsl_pop_1975;
    let hyde_maxln = stat.hyde_maxln;
    let la2025 = stat.la2025;
    let max_dist_px = 18.0;
    let pixel_sids_idx = stat.pixel_sids_idx;
    let scale_len = 4.5;
    let year = stat.year || 0;

    for (let y = 0; y < GRID_H; y++) {
      let lat = 90.0 - (y + 0.5)*(180.0/GRID_H);
      if (lat <= -60.0) continue;

      let by = (y/BLOCK_PX) | 0;
      let b_row = by*BLOCK_W;
      let row_off = y*GRID_W;

      for (let x = 0; x < GRID_W; x++) {
        let idx = row_off + x;
        if (avail[idx] <= 0.0 || w_shift[idx] <= 0.0 || hyde_maxln[idx] > 0.0) continue;
        if (pixel_sids_idx[idx] >= 0) continue;
        let blk_id = b_row + ((x/BLOCK_PX) | 0);
        if (b_target[blk_id] > 0.0 || (b_maxln && b_maxln[blk_id] > 0.0)) continue;

        let dist = core_dist[idx];
        if (dist <= 0.0 || dist >= max_dist_px) continue;

        if (dist > 3.0) {
          if (la2025 && la2025[idx] > 0.0) {
            let g25 = ghsl25 ? ghsl25[idx] : 0.0;
            let g75 = ghsl75 ? ghsl75[idx] : 0.0;
            if (!(lat > -50.0 && g25 >= 10.0 && (year >= 1950 || (g75 >= 5.0 && lat < 70.0)))) continue;
          } else {
            if (lat >= 70.0) continue;
          }
        }

        let nn_idx = core_nn[idx];
        let nn_y = (nn_idx/GRID_W) | 0;
        let nn_x = nn_idx - nn_y*GRID_W;
        let nn_b = ((nn_y/BLOCK_PX) | 0)*BLOCK_W + ((nn_x/BLOCK_PX) | 0);
        let nn_b_avail = b_avail[nn_b];
        if (nn_b_avail <= 0.0 || b_target[nn_b] <= 0.0) continue;

        let r_core = Math.min(1.0, b_target[nn_b]/nn_b_avail);
        let suit_frac = Math.min(1.0, w_shift[idx]/avail[idx]);
        let decay_w = (dist <= 3.0) ? Math.exp(-dist/scale_len) : Math.exp(-dist/scale_len)*(1.0 - dist/max_dist_px);
        let shelf_val = Math.min(avail[idx], avail[idx]*r_core*decay_w*suit_frac);

        if (shelf_val >= 1e-4 && shelf_val > out_grid[idx])
          out_grid[idx] = shelf_val;
      }
    }
  }

  /**
   * Reconstructs shifting cultivation on tropical SIDS islands with shifting_cultivation_present == true
   * in sids_dossier (e.g. Fiji, Samoa, Tonga, Micronesia, Palau, Cook Islands, French Polynesia),
   * strictly gated by settlement_year and capped by residual available land.
   *
   * @param {Float32Array} arg0_out_grid
   * @param {Float32Array} arg1_avail
   * @param {Float32Array} arg2_w_shift
   * @param {Int16Array} arg3_pixel_sids_idx
   * @param {Array<Object>} arg4_sids_meta
   * @param {number} arg5_year
   */
  static applySidsSwiddenReconstruction (arg0_out_grid, arg1_avail, arg2_w_shift, arg3_pixel_sids_idx, arg4_sids_meta, arg5_year, arg6_options) {
    //Convert from parameters
    let out_grid = arg0_out_grid;
    let avail = arg1_avail;
    let w_shift = arg2_w_shift;
    let pixel_sids_idx = arg3_pixel_sids_idx;
    let sids_meta = arg4_sids_meta;
    let year = arg5_year;
    let options = arg6_options ? arg6_options : {};

    //Declare local instance variables
    let ext_iso = options.ext_iso || null;
    let ghsl25 = options.ghsl_pop_2025 || null;
    let has_inhab = new Uint8Array(sids_meta.length);
    let n_reg = sids_meta.length;
    let reg_avail = new Float64Array(n_reg);
    let reg_cur = new Float64Array(n_reg);
    let reg_w = new Float64Array(n_reg);

    for (let i = 0; i < TOTAL_PX; i++) {
      let s_idx = pixel_sids_idx[i];
      if (s_idx < 0) continue;
      let meta = sids_meta[s_idx];
      if (!meta) continue;

      if (year < meta.settlement_year) {
        out_grid[i] = 0.0;
        continue;
      }
      if (ext_iso && ext_iso[i] !== meta.iso_num) continue;
      if (!meta.shifting_cultivation_present) continue;

      if (ghsl25 && ghsl25[i] >= 1.0 && avail[i] > 0.0) has_inhab[s_idx] = 1;
    }

    for (let i = 0; i < TOTAL_PX; i++) {
      let s_idx = pixel_sids_idx[i];
      if (s_idx < 0) continue;
      let meta = sids_meta[s_idx];
      if (!meta || !meta.shifting_cultivation_present || year < meta.settlement_year) continue;
      if (ext_iso && ext_iso[i] !== meta.iso_num) continue;
      if (has_inhab[s_idx] === 1 && ghsl25 && ghsl25[i] < 1.0) continue;

      reg_avail[s_idx] += avail[i];
      reg_cur[s_idx] += out_grid[i];
      reg_w[s_idx] += w_shift[i];
    }

    for (let r = 0; r < n_reg; r++) {
      let meta = sids_meta[r];
      if (!meta || !meta.shifting_cultivation_present || year < meta.settlement_year) continue;
      if (reg_avail[r] <= 0.0 || reg_w[r] <= 0.0) continue;

      let years_since = year - meta.settlement_year;
      let ramp = 1.0/(1.0 + Math.exp(-(years_since - 300.0)/150.0));
      let modern_factor = (year > 1950)
        ? Math.max(0.30, 1.0 - 0.55*((Math.min(2026, year) - 1950)/76.0))
        : 1.0;
      let base_peak = Math.min(reg_avail[r]*0.35, Math.max(meta.est_2025_crop_km2*0.35, reg_avail[r]*0.04));
      let target_sids = Math.min(reg_avail[r]*0.45, base_peak*ramp*modern_factor);

      if (reg_cur[r] >= target_sids*0.85) continue;

      let scale = (target_sids - reg_cur[r])/reg_w[r];

      for (let i = 0; i < TOTAL_PX; i++) {
        if (pixel_sids_idx[i] !== r || w_shift[i] <= 0.0) continue;
        if (ext_iso && ext_iso[i] !== meta.iso_num) continue;
        if (has_inhab[r] === 1 && ghsl25 && ghsl25[i] < 1.0) continue;
        let room = avail[i] - out_grid[i];
        if (room > 0.0)
          out_grid[i] += Math.min(room, w_shift[i]*scale);
      }
    }
  }

  /**
   * Precomputes macro-region code per 1-degree block for post-2023 regional drift projection:
   * 0 = rest, 1 = americas, 2 = africa, 3 = asia_pacific.
   *
   * @returns {Uint8Array}
   */
  static buildBlockRegionMap () {
    //Declare local instance variables
    let region_map = new Uint8Array(TOTAL_BLOCKS);

    for (let by = 0; by < BLOCK_H; by++) {
      let b_row = by*BLOCK_W;
      let lat = 90.0 - (by + 0.5);

      for (let bx = 0; bx < BLOCK_W; bx++) {
        let lon = -180.0 + (bx + 0.5);
        region_map[b_row + bx] = this.classifyRegionCode(lat, lon);
      }
    }

    //Return statement
    return region_map;
  }

  /**
   * Builds a 64-entry Float32Array lookup table + fallback from shifting_cultivation_priors.holdridge_lifezone_weights.
   *
   * @param {Object} arg0_hlz_weights
   *
   * @returns {{ fallback: number, lut: Float32Array }}
   */
  static buildHoldridgeWeightLut (arg0_hlz_weights) {
    //Convert from parameters
    let hlz_weights = arg0_hlz_weights ? arg0_hlz_weights : {};

    //Declare local instance variables
    let fallback = (hlz_weights.other_terrestrial_fallback !== undefined) ? Number(hlz_weights.other_terrestrial_fallback) : 0.02;
    let keys = Object.keys(hlz_weights);
    let lut = new Float32Array(64);

    lut.fill(fallback);
    lut[0] = 0.0;
    lut[1] = 0.0;

    for (let i = 0; i < keys.length; i++) {
      let m = keys[i].match(/^(\d+)_/);
      if (!m) continue;
      let code = parseInt(m[1], 10);
      if (code >= 0 && code < 64)
        lut[code] = Number(hlz_weights[keys[i]]);
    }

    //Return statement
    return { fallback: fallback, lut: lut };
  }

  /**
   * Builds year -> interpolated global population (millions) map from archaeo_historical_priors.json
   * so BCE centennial interpolation across missing -2000 BC stays strictly monotone.
   *
   * @param {Object} arg0_archaeo
   *
   * @returns {Object}
   */
  static buildPopInterpMap (arg0_archaeo) {
    //Convert from parameters
    let archaeo = arg0_archaeo ? arg0_archaeo : {};

    //Declare local instance variables
    let anchors = archaeo.global_population_anchors || {};
    let arr = Array.isArray(anchors.bce_centennial_weights) ? anchors.bce_centennial_weights : [];
    let pop_map = {};

    for (let i = 0; i < arr.length; i++) {
      let item = arr[i];
      if (item && item.year !== undefined && item.global_pop_log_interp_millions !== undefined)
        pop_map[String(item.year)] = Number(item.global_pop_log_interp_millions);
    }

    if (pop_map["0"] === undefined)
      pop_map["0"] = 230.0;

    //Return statement
    return pop_map;
  }

  /**
   * Maps any of the 219 Hollinger years (-10000..2026) to the 125 HYDE 3.3 shifting indices,
   * interpolating -2000 BC between -3000 BC and -1000 BC, BCE centuries between bounding millennia,
   * and projecting 2024-2026 AD from 2023 AD.
   *
   * @param {number} arg0_year
   * @param {Array<number>} arg1_hyde33_years
   * @param {Object} arg2_pop_map
   *
   * @returns {{ dt: number, idx0: number, idx1: number, mode: string, weight: number }}
   */
  static buildShiftingTimeEntry (arg0_year, arg1_hyde33_years, arg2_pop_map) {
    //Convert from parameters
    let year = Math.trunc(Number(arg0_year));
    let hyde33_years = arg1_hyde33_years;
    let pop_map = arg2_pop_map ? arg2_pop_map : {};

    //Declare local instance variables
    let last_idx = hyde33_years.length - 1;

    if (year > hyde33_years[last_idx]) {
      //Return statement
      return {
        dt: year - hyde33_years[last_idx],
        idx0: last_idx,
        idx1: last_idx,
        mode: "project_post_2023",
        weight: 0.0,
      };
    }

    let exact_idx = hyde33_years.indexOf(year);
    if (exact_idx !== -1) {
      //Return statement
      return {
        dt: 0,
        idx0: exact_idx,
        idx1: exact_idx,
        mode: "exact",
        weight: 0.0,
      };
    }

    let i0 = 0;
    let i1 = 1;
    for (let i = 0; i < last_idx; i++) {
      if (year >= hyde33_years[i] && year <= hyde33_years[i + 1]) {
        i0 = i;
        i1 = i + 1;
        break;
      }
    }

    let y0 = hyde33_years[i0];
    let y1 = hyde33_years[i1];
    let w_lin = (y1 > y0) ? (year - y0)/(y1 - y0) : 0.0;
    let w = w_lin;

    if (year < 0) {
      let p0 = pop_map[String(y0)];
      let p1 = pop_map[String(y1)];
      let py = pop_map[String(year)];
      if (p0 !== undefined && p1 !== undefined && py !== undefined && p1 > p0) {
        let w_pop = Math.min(1.0, Math.max(0.0, (py - p0)/(p1 - p0)));
        w = 0.65*w_pop + 0.35*w_lin;
      }
    }

    //Return statement
    return {
      dt: 0,
      idx0: i0,
      idx1: i1,
      mode: "interp",
      weight: Math.min(1.0, Math.max(0.0, w)),
    };
  }

  /**
   * Extracts compact SIDS swidden metadata aligned with pixel_sids_idx indices.
   *
   * @param {Object} arg0_landuse_cfg
   * @param {Object} arg1_sids_dossier
   *
   * @returns {Array<Object>}
   */
  static buildSidsSwiddenMeta (arg0_landuse_cfg, arg1_sids_dossier) {
    //Convert from parameters
    let cfg = arg0_landuse_cfg;
    let dossier = arg1_sids_dossier;

    //Declare local instance variables
    let by_name = {};
    let dossier_arr = (dossier && Array.isArray(dossier.small_island_regions_dossier))
      ? dossier.small_island_regions_dossier : [];
    let regions = cfg.small_island_regions || [];

    for (let i = 0; i < dossier_arr.length; i++)
      by_name[dossier_arr[i].name] = dossier_arr[i];

    //Return statement
    return regions.map((arg0_reg) => {
      let rec = by_name[arg0_reg.name] || {};
      return {
        est_2025_crop_km2: Number(rec.estimated_2025_cropland_km2 || 0.0),
        iso_num: Number(arg0_reg.iso_num),
        name: arg0_reg.name,
        settlement_year: Number((rec.settlement_year !== undefined) ? rec.settlement_year : arg0_reg.settlement_year),
        shifting_cultivation_present: Boolean(rec.shifting_cultivation_present),
      };
    });
  }

  /**
   * Precomputes static per-pixel terrain suitability w_topo = w_elev * w_slope:
   * - w_elev: 1.0 below 1800 m, smooth linear taper to 0.0 at 3200 m
   * - w_slope: 1.0 below 15 deg, smooth linear taper to 0.3 at 25 deg (floor 0.05)
   *
   * @param {Float32Array} arg0_elev_5m
   * @param {Float32Array} arg1_slope_5m
   *
   * @returns {Float32Array}
   */
  static buildStaticTopoWeights (arg0_elev_5m, arg1_slope_5m) {
    //Convert from parameters
    let elev_5m = arg0_elev_5m;
    let slope_5m = arg1_slope_5m;

    //Declare local instance variables
    let out = new Float32Array(TOTAL_PX);

    for (let i = 0; i < TOTAL_PX; i++) {
      let s = slope_5m[i];
      let z = elev_5m[i];
      if (!Number.isFinite(z) || !Number.isFinite(s)) {
        out[i] = 0.0;
        continue;
      }

      let w_elev = 1.0;
      if (z >= 3200.0)
        w_elev = 0.0;
      else if (z > 1800.0)
        w_elev = (3200.0 - z)/1400.0;

      let w_slope = (s > 15.0)
        ? Math.max(0.05, Math.min(1.0, 1.0 - 0.7*((s - 15.0)/10.0)))
        : 1.0;

      out[i] = w_elev*w_slope;
    }

    //Return statement
    return out;
  }

  /**
   * Caps marginal coastline shifting density relative to its nearest core cell to prevent
   * small coastal islets inside populated 1-degree blocks from absorbing concentrated mass when core avail is exhausted.
   *
   * @param {Float32Array} arg0_out_grid
   * @param {Float32Array} arg1_la
   * @param {Object} arg2_static
   */
  static capMarginalCoastDensity (arg0_out_grid, arg1_la, arg2_static) {
    //Convert from parameters
    let out_grid = arg0_out_grid;
    let la = arg1_la;
    let stat = arg2_static;

    //Declare local instance variables
    let core_dist = stat.core_dist_px;
    let core_nn = stat.core_nn_idx;
    let hyde_maxln = stat.hyde_maxln;

    for (let i = 0; i < TOTAL_PX; i++) {
      let la_i = la[i];
      if (la_i <= 0.0 || hyde_maxln[i] > 0.0 || out_grid[i] <= 0.0) continue;
      let dist = core_dist[i];
      if (dist <= 0.0 || dist > 3.0) continue;

      let nn = core_nn[i];
      let la_nn = la[nn];
      if (la_nn <= 0.0) continue;

      let dc = out_grid[nn]/la_nn;
      let cap_km2 = Math.max(0.18, Math.min(0.85, 3.5*dc))*la_i;
      if (out_grid[i] > cap_km2)
        out_grid[i] = cap_km2;
    }
  }

  /**
   * Classifies a (lat, lon) block centre into macro-region code (1=americas, 2=africa, 3=asia_pacific, 0=rest).
   *
   * @param {number} arg0_lat
   * @param {number} arg1_lon
   *
   * @returns {number}
   */
  static classifyRegionCode (arg0_lat, arg1_lon) {
    //Convert from parameters
    let lat = arg0_lat;
    let lon = arg1_lon;

    if (lon >= -170.0 && lon <= -25.0 && lat >= -60.0 && lat <= 75.0)
      return 1;
    if (lon > -25.0 && lon <= 52.0 && lat >= -36.0 && lat <= 37.5 && !(lon > 34.5 && lat > 12.5))
      return 2;
    if ((lon > 52.0 && lon <= 180.0 && lat >= -50.0 && lat <= 60.0) || (lon >= -180.0 && lon < -125.0 && lat >= -30.0 && lat <= 25.0))
      return 3;

    //Return statement
    return 0;
  }

  /**
   * Builds raw 1-degree block shifting target B_hyde, caps by B_avail, and redistributes any
   * budget deficit or zero-suitability block excess across immediate 3x3 Moore neighbour blocks.
   *
   * @param {Float32Array} arg0_hyde_blocks_flat
   * @param {Object} arg1_time_entry
   * @param {Uint8Array} arg2_region_map
   * @param {Float32Array} arg3_region_rates_pct
   * @param {Float32Array} arg4_b_avail
   * @param {Float32Array} arg5_b_w
   *
   * @returns {{ b_hyde: Float32Array, b_target: Float32Array }}
   */
  static computeBlockTargetAndRedistribute (arg0_hyde_blocks_flat, arg1_time_entry, arg2_region_map, arg3_region_rates_pct, arg4_b_avail, arg5_b_w) {
    //Convert from parameters
    let hyde_flat = arg0_hyde_blocks_flat;
    let entry = arg1_time_entry;
    let region_map = arg2_region_map;
    let rates_pct = arg3_region_rates_pct;
    let b_avail = arg4_b_avail;
    let b_w = arg5_b_w;

    //Declare local instance variables
    let b_hyde = new Float32Array(TOTAL_BLOCKS);
    let b_target = new Float32Array(TOTAL_BLOCKS);
    let excess_list = [];
    let off0 = entry.idx0*TOTAL_BLOCKS;

    if (entry.mode === "project_post_2023") {
      let dt = entry.dt;
      let mults = [
        Math.pow(1.0 + rates_pct[0]/100.0, dt),
        Math.pow(1.0 + rates_pct[1]/100.0, dt),
        Math.pow(1.0 + rates_pct[2]/100.0, dt),
        Math.pow(1.0 + rates_pct[3]/100.0, dt),
      ];
      for (let b = 0; b < TOTAL_BLOCKS; b++)
        b_hyde[b] = hyde_flat[off0 + b]*mults[region_map[b]];
    } else if (entry.mode === "exact" || entry.weight <= 0.0) {
      for (let b = 0; b < TOTAL_BLOCKS; b++)
        b_hyde[b] = hyde_flat[off0 + b];
    } else {
      let off1 = entry.idx1*TOTAL_BLOCKS;
      let w1 = entry.weight;
      let w0 = 1.0 - w1;
      for (let b = 0; b < TOTAL_BLOCKS; b++)
        b_hyde[b] = w0*hyde_flat[off0 + b] + w1*hyde_flat[off1 + b];
    }

    for (let b = 0; b < TOTAL_BLOCKS; b++) {
      let h = b_hyde[b];
      if (h <= 0.0) continue;

      if (b_w[b] <= 0.0 || b_avail[b] <= 0.0) {
        excess_list.push([b, h]);
      } else if (h > b_avail[b]) {
        b_target[b] = b_avail[b];
        excess_list.push([b, h - b_avail[b]]);
      } else {
        b_target[b] = h;
      }
    }

    for (let i = 0; i < excess_list.length; i++) {
      let [b, exc] = excess_list[i];
      let by = (b/BLOCK_W) | 0;
      let bx = b - by*BLOCK_W;
      let nbrs = [];
      let spare_sum = 0.0;

      for (let dy = -1; dy <= 1; dy++) {
        let ny = by + dy;
        if (ny < 0 || ny >= BLOCK_H) continue;
        let nrow = ny*BLOCK_W;

        for (let dx = -1; dx <= 1; dx++) {
          if (dy === 0 && dx === 0) continue;
          let nx = bx + dx;
          if (nx < 0) nx += BLOCK_W;
          else if (nx >= BLOCK_W) nx -= BLOCK_W;

          let nb = nrow + nx;
          if (b_hyde[nb] <= 0.0 || b_w[nb] <= 0.0) continue;
          let sp = Math.max(0.0, b_avail[nb] - b_target[nb]);
          if (sp > 0.0) {
            spare_sum += sp;
            nbrs.push([nb, sp]);
          }
        }
      }

      if (spare_sum > 0.0) {
        let frac = Math.min(exc, spare_sum)/spare_sum;
        for (let k = 0; k < nbrs.length; k++)
          b_target[nbrs[k][0]] += nbrs[k][1]*frac;
      }
    }

    //Return statement
    return { b_hyde: b_hyde, b_target: b_target };
  }

  /**
   * Performs true Tobler (1979) 1-degree-conservative 5-arcminute pycnophylactic downscaling:
   * initialises pixel allocations proportional to local suitability w_shift inside active blocks,
   * iterates 4-neighbour Laplacian smoothing strictly within active (b_target > 0) blocks with
   * Neumann zero-flux walls against empty 1-deg blocks, and enforces exact per-block budgets.
   *
   * @param {Float32Array} arg0_b_target
   * @param {Float32Array} arg1_b_w
   * @param {Float32Array} arg2_avail
   * @param {Float32Array} arg3_w_shift
   * @param {Float32Array} arg4_out_grid
   * @param {number} [arg5_iters=8]
   */
  static downscalePycnophylactic5m (arg0_b_target, arg1_b_w, arg2_avail, arg3_w_shift, arg4_out_grid, arg5_iters) {
    //Convert from parameters
    let b_target = arg0_b_target;
    let b_w = arg1_b_w;
    let avail = arg2_avail;
    let w_shift = arg3_w_shift;
    let out_grid = arg4_out_grid;
    let iters = (arg5_iters !== undefined) ? arg5_iters : 8;

    //Declare local instance variables
    let active_mask = new Uint8Array(TOTAL_PX);
    let b_cur = new Float64Array(TOTAL_BLOCKS);
    let b_head = new Float64Array(TOTAL_BLOCKS);
    let has_any = false;
    let rate = new Float32Array(TOTAL_PX);
    let rate_next = new Float32Array(TOTAL_PX);

    for (let y = 0; y < GRID_H; y++) {
      let b_row = ((y/BLOCK_PX) | 0)*BLOCK_W;
      let row_off = y*GRID_W;

      for (let x = 0; x < GRID_W; x++) {
        let i = row_off + x;
        let b = b_row + ((x/BLOCK_PX) | 0);
        let bt = b_target[b];
        let bw = b_w[b];

        if (bt > 0.0 && bw > 0.0 && avail[i] > 0.0 && w_shift[i] > 0.0) {
          active_mask[i] = 1;
          out_grid[i] = Math.min(avail[i], bt*(w_shift[i]/bw));
          has_any = true;
        } else {
          out_grid[i] = 0.0;
        }
      }
    }

    if (!has_any) return;

    for (let it = 0; it < iters; it++) {
      for (let i = 0; i < TOTAL_PX; i++)
        rate[i] = (active_mask[i] === 1 && out_grid[i] > 0.0) ? (out_grid[i]/w_shift[i]) : 0.0;

      for (let y = 0; y < GRID_H; y++) {
        let row_off = y*GRID_W;
        for (let x = 0; x < GRID_W; x++) {
          let i = row_off + x;
          if (active_mask[i] === 0) continue;

          let acc_n = 4.0*rate[i];
          let acc_d = 4.0;
          let xl = (x === 0) ? (GRID_W - 1) : (x - 1);
          let xr = (x === GRID_W - 1) ? 0 : (x + 1);
          let jl = row_off + xl;
          let jr = row_off + xr;

          if (active_mask[jl] === 1) { acc_n += rate[jl]; acc_d += 1.0; }
          if (active_mask[jr] === 1) { acc_n += rate[jr]; acc_d += 1.0; }
          if (y > 0 && active_mask[i - GRID_W] === 1) { acc_n += rate[i - GRID_W]; acc_d += 1.0; }
          if (y + 1 < GRID_H && active_mask[i + GRID_W] === 1) { acc_n += rate[i + GRID_W]; acc_d += 1.0; }

          rate_next[i] = acc_n/acc_d;
        }
      }

      for (let i = 0; i < TOTAL_PX; i++) {
        if (active_mask[i] === 1)
          out_grid[i] = Math.min(avail[i], Math.max(0.0, rate_next[i]*w_shift[i]));
      }

      for (let c_pass = 0; c_pass < 2; c_pass++) {
        b_cur.fill(0.0);
        b_head.fill(0.0);

        for (let y = 0; y < GRID_H; y++) {
          let b_row = ((y/BLOCK_PX) | 0)*BLOCK_W;
          let row_off = y*GRID_W;

          for (let x = 0; x < GRID_W; x++) {
            let i = row_off + x;
            if (active_mask[i] === 0 || out_grid[i] <= 0.0) continue;
            let b = b_row + ((x/BLOCK_PX) | 0);
            b_cur[b] += out_grid[i];
            if (c_pass === 0 || out_grid[i] < avail[i] - 1e-7) b_head[b] += out_grid[i];
          }
        }

        for (let y = 0; y < GRID_H; y++) {
          let b_row = ((y/BLOCK_PX) | 0)*BLOCK_W;
          let row_off = y*GRID_W;

          for (let x = 0; x < GRID_W; x++) {
            let i = row_off + x;
            if (active_mask[i] === 0 || out_grid[i] <= 0.0) continue;
            if (c_pass > 0 && out_grid[i] >= avail[i] - 1e-7) continue;
            let b = b_row + ((x/BLOCK_PX) | 0);
            if (b_head[b] <= 1e-9) continue;
            let diff = b_target[b] - b_cur[b];
            if (Math.abs(diff) <= 1e-6) continue;
            let mult = Math.max(0.0, 1.0 + diff/b_head[b]);
            out_grid[i] = Math.min(avail[i], Math.max(0.0, out_grid[i]*mult));
          }
        }
      }
    }
  }
}

module.exports = ShiftingDownscaler;
