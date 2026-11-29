"use strict";

let fs = require("node:fs");
let path = require("node:path");

let GeoGridUtils = require("../../core/GeoGridUtils");
let NetCDF4Writer = require("../../core/NetCDF4Writer");

/**
 * Pass-2 Step B: Builds and caches shared 4320x2160 WGS84 spatial priors, SIDS-extended ISO/forest masks,
 * periodic-longitude exact Euclidean core-distance / nearest-core indices, GHSL 1975-2025 population & urban masks,
 * and the HYDE 3.3 shifting cultivation file index in landuse/2.intermediates/ and landuse/1.raw_data/.
 */
class B_BuildSpatialPriors {
  /**
   * Computes exact periodic-longitude 2D Euclidean pixel distance (5-arcminute cells) and nearest-core pixel index
   * from hyde_maxln > 0 across the entire 4320x2160 grid using a 2-pass lower-envelope distance transform.
   *
   * @param {Float32Array} arg0_hyde_maxln
   * @param {number} arg1_width
   * @param {number} arg2_height
   *
   * @returns {{ core_dist_px: Float32Array, core_nn_idx: Uint32Array }}
   */
  static buildCoreDistanceAndNearestIndex (arg0_hyde_maxln, arg1_width, arg2_height) {
    //Convert from parameters
    let hyde_maxln = arg0_hyde_maxln;
    let width = arg1_width;
    let height = arg2_height;

    //Declare local instance variables
    let col_d2 = new Int32Array(width*height);
    let col_sy = new Int32Array(width*height);
    let core_dist_px = new Float32Array(width*height);
    let core_nn_idx = new Uint32Array(width*height);
    let half_w = Math.trunc(width/2);
    let width2 = width*2;
    let v = new Int32Array(width2);
    let z = new Float64Array(width2 + 1);

    //Pass 1: Vertical 1D squared distance transform per column
    for (let x = 0; x < width; x++) {
      let last_sy = -1;

      for (let y = 0; y < height; y++) {
        let idx = y*width + x;

        if (hyde_maxln[idx] > 0.0) {
          last_sy = y;
          col_d2[idx] = 0;
          col_sy[idx] = y;
        } else if (last_sy !== -1) {
          let dy = y - last_sy;
          col_d2[idx] = dy*dy;
          col_sy[idx] = last_sy;
        } else {
          col_d2[idx] = -1;
          col_sy[idx] = -1;
        }
      }

      last_sy = -1;

      for (let y = height - 1; y >= 0; y--) {
        let idx = y*width + x;

        if (hyde_maxln[idx] > 0.0) {
          last_sy = y;
        } else if (last_sy !== -1) {
          let dy = last_sy - y;
          let d2 = dy*dy;

          if (col_sy[idx] === -1 || d2 < col_d2[idx]) {
            col_d2[idx] = d2;
            col_sy[idx] = last_sy;
          }
        }
      }
    }

    //Pass 2: Horizontal periodic-longitude parabola lower-envelope EDT per row
    for (let y = 0; y < height; y++) {
      let count = 0;
      let k = 0;
      let row_off = y*width;

      for (let q = 0; q < width2; q++) {
        let q_mod = (q >= width) ? (q - width) : q;
        let q_idx = row_off + q_mod;

        if (col_sy[q_idx] < 0) continue;

        let fq = col_d2[q_idx];

        if (count === 0) {
          v[0] = q;
          z[0] = -Infinity;
          z[1] = Infinity;
          count = 1;
          continue;
        }

        let s = 0.0;

        for (let done = false; !done && count > 0; ) {
          let r = v[count - 1];
          let r_mod = (r >= width) ? (r - width) : r;
          let fr = col_d2[row_off + r_mod];

          s = ((fq + q*q) - (fr + r*r))/(2.0*(q - r));
          if (s <= z[count - 1])
            count--;
          else
            done = true;
        }

        v[count] = q;
        z[count] = s;
        z[count + 1] = Infinity;
        count++;
      }

      for (let x = half_w; x < half_w + width; x++) {
        for (; z[k + 1] < x; ) k++;

        let r = v[k];
        let r_mod = (r >= width) ? (r - width) : r;
        let dx = x - r;
        let r_idx = row_off + r_mod;
        let d2 = dx*dx + col_d2[r_idx];
        let x_orig = (x >= width) ? (x - width) : x;
        let out_idx = row_off + x_orig;

        core_dist_px[out_idx] = Math.sqrt(d2);
        core_nn_idx[out_idx] = col_sy[r_idx]*width + r_mod;
      }
    }

    //Return statement
    return {
      core_dist_px: core_dist_px,
      core_nn_idx: core_nn_idx,
    };
  }

  /**
   * Builds extended_forest_modern.u8 from hyde_forest_wwf where hyde_maxln > 0, extended onto marginal
   * and island cells using the 2025 Holdridge life zones tree classes.
   *
   * @param {Float32Array} arg0_hyde_maxln
   * @param {Uint8Array} arg1_hyde_forest_wwf
   * @param {Uint8Array|Float32Array} arg2_holdridge_2025
   *
   * @returns {Uint8Array}
   */
  static buildExtendedForestModern (arg0_hyde_maxln, arg1_hyde_forest_wwf, arg2_holdridge_2025) {
    //Convert from parameters
    let hyde_maxln = arg0_hyde_maxln;
    let hyde_forest_wwf = arg1_hyde_forest_wwf;
    let holdridge_2025 = arg2_holdridge_2025;

    //Declare local instance variables
    let out = new Uint8Array(hyde_maxln.length);
    let total_px = hyde_maxln.length;
    let tree_classes = new Set([8, 9, 10, 14, 15, 16, 20, 21, 22, 23, 28, 29, 30, 35, 36, 37, 38]);

    for (let i = 0; i < total_px; i++) {
      if (hyde_maxln[i] > 0.0) {
        out[i] = hyde_forest_wwf[i];
      } else {
        let hz_class = Math.trunc(holdridge_2025[i]);
        out[i] = tree_classes.has(hz_class) ? 1 : 0;
      }
    }

    //Return statement
    return out;
  }

  /**
   * Builds extended_iso.u16 starting from hyde_iso.u16, applying all 25 SIDS bounding-box overrides
   * where hyde_iso == 0, propagating via nearest-core index onto remaining non-Antarctic cells, and
   * enforcing extended_iso = 0 for Antarctica (lat <= -60).
   *
   * @param {Uint16Array} arg0_hyde_iso
   * @param {Uint32Array} arg1_core_nn_idx
   * @param {Float32Array} arg2_landarea_2025
   * @param {Object} arg3_cfg
   *
   * @returns {{ extended_iso: Uint16Array, sids_stats: Object }}
   */
  static buildExtendedIso (arg0_hyde_iso, arg1_core_nn_idx, arg2_landarea_2025, arg3_cfg) {
    //Convert from parameters
    let hyde_iso = arg0_hyde_iso;
    let core_nn_idx = arg1_core_nn_idx;
    let landarea_2025 = arg2_landarea_2025;
    let cfg = arg3_cfg;

    //Declare local instance variables
    let cell_deg = 180.0/cfg.grid.height;
    let extended_iso = new Uint16Array(hyde_iso);
    let height = cfg.grid.height;
    let per_region_counts = [];
    let sids_box_pixels_assigned = 0;
    let sids_land2025_pixels_assigned = 0;
    let sids_regions = cfg.small_island_regions ? cfg.small_island_regions : [];
    let width = cfg.grid.width;

    //Step 1: Override pixels inside each of the 25 small_island_regions bounding boxes where hyde_iso == 0
    for (let i = 0; i < sids_regions.length; i++) {
      let region = sids_regions[i];
      let reg_box_assigned = 0;
      let reg_land_assigned = 0;

      for (let x = 0; x < region.boxes.length; x++) {
        let box = region.boxes[x];
        let lat_min = box[0];
        let lat_max = box[1];
        let lon_min = box[2];
        let lon_max = box[3];

        let y_start = Math.max(0, Math.floor((90.0 - lat_max)/cell_deg));
        let y_end = Math.min(height - 1, Math.ceil((90.0 - lat_min)/cell_deg));
        let x_start = Math.max(0, Math.floor((lon_min + 180.0)/cell_deg));
        let x_end = Math.min(width - 1, Math.ceil((lon_max + 180.0)/cell_deg));

        for (let y = y_start; y <= y_end; y++) {
          let lat = 90.0 - (y + 0.5)*cell_deg;
          if (lat < lat_min || lat > lat_max) continue;

          let row_off = y*width;

          for (let a = x_start; a <= x_end; a++) {
            let lon = -180.0 + (a + 0.5)*cell_deg;
            if (lon < lon_min || lon > lon_max) continue;

            let idx = row_off + a;
            if (hyde_iso[idx] === 0) {
              if (extended_iso[idx] === 0) {
                reg_box_assigned++;
                if (landarea_2025[idx] > 0.0) reg_land_assigned++;
              }
              extended_iso[idx] = region.iso_num;
            }
          }
        }
      }

      sids_box_pixels_assigned += reg_box_assigned;
      sids_land2025_pixels_assigned += reg_land_assigned;
      per_region_counts.push({
        box_pixels_assigned: reg_box_assigned,
        iso_num: region.iso_num,
        iso3: region.iso3,
        land2025_pixels_assigned: reg_land_assigned,
        name: region.name,
      });
    }

    //Step 2: Propagate extended_iso via nearest-core core_nn_idx onto remaining non-Antarctic cells (lat > -60),
    //and enforce Antarctica (lat <= -60) extended_iso = 0
    let nn_propagated_total = 0;

    for (let y = 0; y < height; y++) {
      let lat = 90.0 - (y + 0.5)*cell_deg;
      let row_off = y*width;

      if (lat <= -60.0) {
        for (let x = 0; x < width; x++)
          extended_iso[row_off + x] = 0;
      } else {
        for (let x = 0; x < width; x++) {
          let idx = row_off + x;
          if (extended_iso[idx] === 0) {
            extended_iso[idx] = extended_iso[core_nn_idx[idx]];
            nn_propagated_total++;
          }
        }
      }
    }

    //Return statement
    return {
      extended_iso: extended_iso,
      sids_stats: {
        nn_propagated_non_antarctic_pixels: nn_propagated_total,
        per_region: per_region_counts,
        sids_box_pixels_assigned: sids_box_pixels_assigned,
        sids_land2025_pixels_assigned: sids_land2025_pixels_assigned,
        total_sids_regions: sids_regions.length,
      },
    };
  }

  /**
   * Decodes all 11 GHSL 1975-2025 population and urban-cluster PNG rasters into flat binary intermediates.
   *
   * @param {Object} arg0_cfg
   * @param {Object} arg1_paths
   * @param {boolean} [arg2_force=false]
   *
   * @returns {Object} Per-year GHSL intermediate paths and summary stats.
   */
  static buildGhslIntermediates (arg0_cfg, arg1_paths, arg2_force) {
    //Convert from parameters
    let cfg = arg0_cfg;
    let paths = arg1_paths;
    let force = Boolean(arg2_force);

    //Declare local instance variables
    let epochs = [1975, 1980, 1985, 1990, 1995, 2000, 2005, 2010, 2015, 2020, 2025];
    let expected_px = cfg.grid.width*cfg.grid.height;
    let ghsl_pop_dir = path.resolve(paths.base_dir, cfg.sources.ghsl_pop_dir_rel);
    let ghsl_urb_dir = path.resolve(paths.base_dir, cfg.sources.ghsl_urban_dir_rel);
    let summary = {};

    for (let i = 0; i < epochs.length; i++) {
      let yr = epochs[i];
      let pop_bin_path = path.join(paths.intermediate_dir, `ghsl_pop_${yr}.f32`);
      let pop_png_path = path.join(ghsl_pop_dir, `GHS_POP_${yr}.png`);
      let urb_bin_path = path.join(paths.intermediate_dir, `ghsl_urb_mask_${yr}.u8`);
      let urb_png_path = path.join(ghsl_urb_dir, `GHS_urban_${yr}.png`);

      let pop_arr = null;
      let urb_mask = null;

      if (force || !fs.existsSync(pop_bin_path) || fs.statSync(pop_bin_path).size !== expected_px*4) {
        let decoded_pop = GeoGridUtils.decodeFloat32GeoPNG(pop_png_path);
        if (decoded_pop.width !== cfg.grid.width || decoded_pop.height !== cfg.grid.height)
          console.error(`[B_spatial] Unexpected dimensions for ${pop_png_path}: ${decoded_pop.width}x${decoded_pop.height}`);

        pop_arr = decoded_pop.data;
        this.writeTypedBin(pop_bin_path, pop_arr);
      } else {
        pop_arr = this.readTypedBin(pop_bin_path, "f32");
      }

      if (force || !fs.existsSync(urb_bin_path) || fs.statSync(urb_bin_path).size !== expected_px) {
        let decoded_urb = GeoGridUtils.decodeUint32GeoPNG(urb_png_path);
        if (decoded_urb.width !== cfg.grid.width || decoded_urb.height !== cfg.grid.height)
          console.error(`[B_spatial] Unexpected dimensions for ${urb_png_path}: ${decoded_urb.width}x${decoded_urb.height}`);

        let raw_urb = decoded_urb.data;
        urb_mask = new Uint8Array(expected_px);
        for (let x = 0; x < expected_px; x++)
          urb_mask[x] = (raw_urb[x] > 0) ? 1 : 0;

        this.writeTypedBin(urb_bin_path, urb_mask);
      } else {
        urb_mask = this.readTypedBin(urb_bin_path, "u8");
      }

      let pop_sum = 0.0;
      let urb_px = 0;
      for (let x = 0; x < expected_px; x++) {
        if (pop_arr[x] > 0.0) pop_sum += pop_arr[x];
        if (urb_mask[x] > 0) urb_px++;
      }

      summary[String(yr)] = {
        pop_file: `ghsl_pop_${yr}.f32`,
        total_population: Math.round(pop_sum),
        urb_file: `ghsl_urb_mask_${yr}.u8`,
        urban_pixels: urb_px,
      };
      console.log(`[B_spatial] GHSL ${yr}: pop=${(pop_sum/1e9).toFixed(3)} B | urban_px=${urb_px}`);
    }

    //Return statement
    return summary;
  }

  /**
   * Parses and caches HYDE static ASCII grids (maxln_cr, iso_cr, sub_iso_cr, forest_wwf_cr).
   *
   * @param {Object} arg0_cfg
   * @param {Object} arg1_paths
   * @param {boolean} [arg2_force=false]
   *
   * @returns {{ forest_wwf: Uint8Array, iso: Uint16Array, maxln: Float32Array, sub_iso: Uint32Array }}
   */
  static buildHydeStaticGrids (arg0_cfg, arg1_paths, arg2_force) {
    //Convert from parameters
    let cfg = arg0_cfg;
    let paths = arg1_paths;
    let force = Boolean(arg2_force);

    //Declare local instance variables
    let expected_px = cfg.grid.width*cfg.grid.height;
    let forest_path = path.join(paths.intermediate_dir, "hyde_forest_wwf.u8");
    let iso_path = path.join(paths.intermediate_dir, "hyde_iso.u16");
    let maxln_path = path.join(paths.intermediate_dir, "hyde_maxln.f32");
    let sub_iso_path = path.join(paths.intermediate_dir, "hyde_sub_iso.u32");

    let forest_wwf = null;
    let iso = null;
    let maxln = null;
    let sub_iso = null;

    if (force || !fs.existsSync(maxln_path) || fs.statSync(maxln_path).size !== expected_px*4) {
      console.log("[B_spatial] Parsing maxln_cr.asc ...");
      maxln = GeoGridUtils.readEsriAsciiFloat32(path.resolve(paths.base_dir, cfg.sources.maxln_cr_asc_rel));
      this.writeTypedBin(maxln_path, maxln);
    } else {
      console.log("[B_spatial] Cached: hyde_maxln.f32");
      maxln = this.readTypedBin(maxln_path, "f32");
    }

    if (force || !fs.existsSync(iso_path) || fs.statSync(iso_path).size !== expected_px*2) {
      console.log("[B_spatial] Parsing iso_cr.asc ...");
      let raw_iso = GeoGridUtils.readEsriAsciiFloat32(path.resolve(paths.base_dir, cfg.sources.iso_cr_asc_rel));
      iso = new Uint16Array(expected_px);
      for (let i = 0; i < expected_px; i++)
        iso[i] = Math.max(0, Math.round(raw_iso[i]));
      this.writeTypedBin(iso_path, iso);
    } else {
      console.log("[B_spatial] Cached: hyde_iso.u16");
      iso = this.readTypedBin(iso_path, "u16");
    }

    if (force || !fs.existsSync(sub_iso_path) || fs.statSync(sub_iso_path).size !== expected_px*4) {
      console.log("[B_spatial] Parsing sub_iso_cr.asc ...");
      let raw_sub = GeoGridUtils.readEsriAsciiFloat32(path.resolve(paths.base_dir, cfg.sources.sub_iso_cr_asc_rel));
      sub_iso = new Uint32Array(expected_px);
      for (let i = 0; i < expected_px; i++)
        sub_iso[i] = Math.max(0, Math.round(raw_sub[i]));
      this.writeTypedBin(sub_iso_path, sub_iso);
    } else {
      console.log("[B_spatial] Cached: hyde_sub_iso.u32");
      sub_iso = this.readTypedBin(sub_iso_path, "u32");
    }

    if (force || !fs.existsSync(forest_path) || fs.statSync(forest_path).size !== expected_px) {
      console.log("[B_spatial] Parsing forest_wwf_cr.asc ...");
      let raw_forest = GeoGridUtils.readEsriAsciiFloat32(path.resolve(paths.base_dir, cfg.sources.forest_wwf_asc_rel));
      forest_wwf = new Uint8Array(expected_px);
      for (let i = 0; i < expected_px; i++)
        forest_wwf[i] = (raw_forest[i] > 0.0) ? 1 : 0;
      this.writeTypedBin(forest_path, forest_wwf);
    } else {
      console.log("[B_spatial] Cached: hyde_forest_wwf.u8");
      forest_wwf = this.readTypedBin(forest_path, "u8");
    }

    //Return statement
    return {
      forest_wwf: forest_wwf,
      iso: iso,
      maxln: maxln,
      sub_iso: sub_iso,
    };
  }

  /**
   * Decodes and caches 5-arcminute elevation, slope, and terrain ruggedness index (TRI) float32 GeoPNGs.
   *
   * @param {Object} arg0_cfg
   * @param {Object} arg1_paths
   * @param {boolean} [arg2_force=false]
   *
   * @returns {{ elev: Float32Array, slope: Float32Array, tri: Float32Array }}
   */
  static buildTopographyGrids (arg0_cfg, arg1_paths, arg2_force) {
    //Convert from parameters
    let cfg = arg0_cfg;
    let paths = arg1_paths;
    let force = Boolean(arg2_force);

    //Declare local instance variables
    let elev_path = path.join(paths.intermediate_dir, "elev_5m.f32");
    let expected_px = cfg.grid.width*cfg.grid.height;
    let slope_path = path.join(paths.intermediate_dir, "slope_5m.f32");
    let tri_path = path.join(paths.intermediate_dir, "tri_5m.f32");

    let specs = [
      { key: "elev", out_path: elev_path, src_rel: cfg.sources.elev_png_rel },
      { key: "slope", out_path: slope_path, src_rel: cfg.sources.slope_png_rel },
      { key: "tri", out_path: tri_path, src_rel: cfg.sources.tri_png_rel },
    ];
    let result = {};

    for (let i = 0; i < specs.length; i++) {
      let spec = specs[i];
      if (force || !fs.existsSync(spec.out_path) || fs.statSync(spec.out_path).size !== expected_px*4) {
        let src_full = path.resolve(paths.base_dir, spec.src_rel);
        console.log(`[B_spatial] Decoding ${path.basename(src_full)} ...`);
        let decoded = GeoGridUtils.decodeFloat32GeoPNG(src_full);
        if (decoded.width !== cfg.grid.width || decoded.height !== cfg.grid.height)
          console.error(`[B_spatial] Unexpected dimensions for ${src_full}: ${decoded.width}x${decoded.height}`);

        this.writeTypedBin(spec.out_path, decoded.data);
        result[spec.key] = decoded.data;
      } else {
        console.log(`[B_spatial] Cached: ${path.basename(spec.out_path)}`);
        result[spec.key] = this.readTypedBin(spec.out_path, "f32");
      }
    }

    //Return statement
    return result;
  }

  /**
   * Computes verification statistics across the cached spatial priors and modern Hollinger land masks.
   *
   * @param {Object} arg0_data
   *  @param {Float32Array} arg0_data.core_dist_px
   *  @param {Uint8Array} arg0_data.extended_forest_modern
   *  @param {Uint16Array} arg0_data.extended_iso
   *  @param {Uint8Array} arg0_data.hyde_forest_wwf
   *  @param {Uint16Array} arg0_data.hyde_iso
   *  @param {Float32Array} arg0_data.hyde_maxln
   *  @param {Float32Array} arg0_data.landarea_1950
   *  @param {Float32Array} arg0_data.landarea_2025
   * @param {Object} arg1_cfg
   *
   * @returns {Object}
   */
  static computeStats (arg0_data, arg1_cfg) {
    //Convert from parameters
    let data = arg0_data;
    let cfg = arg1_cfg;

    //Declare local instance variables
    let cell_deg = 180.0/cfg.grid.height;
    let ext_forest_land25_px = 0;
    let ext_iso_antarctica_nonzero_px = 0;
    let ext_iso_land1950_covered_px = 0;
    let ext_iso_land2025_covered_px = 0;
    let height = cfg.grid.height;
    let hyde_forest_px = 0;
    let hyde_iso_land2025_covered_px = 0;
    let hyde_maxln_area_km2 = 0.0;
    let hyde_maxln_px = 0;
    let land1950_nonant_px = 0;
    let land2025_nonant_area_km2 = 0.0;
    let land2025_nonant_px = 0;
    let max_core_dist_px = 0.0;
    let unique_ext_isos = new Set();
    let width = cfg.grid.width;

    for (let y = 0; y < height; y++) {
      let lat = 90.0 - (y + 0.5)*cell_deg;
      let row_off = y*width;

      for (let x = 0; x < width; x++) {
        let idx = row_off + x;
        let la25 = data.landarea_2025[idx];
        let la50 = data.landarea_1950[idx];

        if (data.hyde_maxln[idx] > 0.0) {
          hyde_maxln_px++;
          hyde_maxln_area_km2 += data.hyde_maxln[idx];
        }
        if (data.hyde_forest_wwf[idx] > 0) hyde_forest_px++;
        if (data.core_dist_px[idx] > max_core_dist_px) max_core_dist_px = data.core_dist_px[idx];
        if (data.extended_iso[idx] > 0) unique_ext_isos.add(data.extended_iso[idx]);

        if (lat <= -60.0) {
          if (data.extended_iso[idx] !== 0) ext_iso_antarctica_nonzero_px++;
        } else {
          if (la25 > 0.0) {
            land2025_nonant_px++;
            land2025_nonant_area_km2 += la25;
            if (data.hyde_iso[idx] > 0) hyde_iso_land2025_covered_px++;
            if (data.extended_iso[idx] > 0) ext_iso_land2025_covered_px++;
            if (data.extended_forest_modern[idx] > 0) ext_forest_land25_px++;
          }
          if (la50 > 0.0) {
            land1950_nonant_px++;
            if (data.extended_iso[idx] > 0) ext_iso_land1950_covered_px++;
          }
        }
      }
    }

    let ext_iso_cov_2025_pct = (land2025_nonant_px > 0) ? (100.0*ext_iso_land2025_covered_px/land2025_nonant_px) : 0.0;
    let ext_iso_cov_1950_pct = (land1950_nonant_px > 0) ? (100.0*ext_iso_land1950_covered_px/land1950_nonant_px) : 0.0;
    let hyde_iso_cov_2025_pct = (land2025_nonant_px > 0) ? (100.0*hyde_iso_land2025_covered_px/land2025_nonant_px) : 0.0;

    //Return statement
    return {
      antarctica_extended_iso_nonzero_px: ext_iso_antarctica_nonzero_px,
      extended_forest_land2025_nonant_px: ext_forest_land25_px,
      extended_iso_coverage_1950_pct: Number(ext_iso_cov_1950_pct.toFixed(4)),
      extended_iso_coverage_2025_pct: Number(ext_iso_cov_2025_pct.toFixed(4)),
      extended_iso_land1950_covered_px: ext_iso_land1950_covered_px,
      extended_iso_land2025_covered_px: ext_iso_land2025_covered_px,
      extended_iso_unique_codes: unique_ext_isos.size,
      hyde_forest_wwf_px: hyde_forest_px,
      hyde_iso_coverage_2025_pct: Number(hyde_iso_cov_2025_pct.toFixed(4)),
      hyde_maxln_area_km2: Number(hyde_maxln_area_km2.toFixed(2)),
      hyde_maxln_px: hyde_maxln_px,
      land1950_nonant_px: land1950_nonant_px,
      land2025_nonant_area_km2: Number(land2025_nonant_area_km2.toFixed(2)),
      land2025_nonant_px: land2025_nonant_px,
      max_core_dist_px: Number(max_core_dist_px.toFixed(3)),
    };
  }

  /**
   * Reads a flat little-endian binary typed-array file from disk.
   *
   * @param {string} arg0_file_path
   * @param {string} arg1_dtype - "f32" | "u32" | "u16" | "u8"
   *
   * @returns {Float32Array|Uint32Array|Uint16Array|Uint8Array}
   */
  static readTypedBin (arg0_file_path, arg1_dtype) {
    //Convert from parameters
    let file_path = arg0_file_path;
    let dtype = arg1_dtype;

    //Declare local instance variables
    let buf = fs.readFileSync(file_path);
    let out = null;

    if (dtype === "f32")
      out = new Float32Array(buf.byteLength/4);
    else if (dtype === "u32")
      out = new Uint32Array(buf.byteLength/4);
    else if (dtype === "u16")
      out = new Uint16Array(buf.byteLength/2);
    else
      out = new Uint8Array(buf.byteLength);

    new Uint8Array(out.buffer).set(buf);

    //Return statement
    return out;
  }

  /**
   * Main execution entry point for Step B spatial priors generation.
   *
   * @param {Object} [arg0_options]
   *  @param {boolean} [arg0_options.force=false]
   *
   * @returns {Promise<Object>}
   */
  static async run (arg0_options) {
    //Convert from parameters
    let options = arg0_options ? arg0_options : {};

    //Initialise options
    if (options.force === undefined) options.force = process.argv.includes("--force");

    //Declare local instance variables
    let cfg = GeoGridUtils.loadConfig("landuse_config.json5");
    let core_dist_path = "";
    let core_nn_path = "";
    let expected_px = cfg.grid.width*cfg.grid.height;
    let ext_forest_path = "";
    let ext_iso_path = "";
    let force = Boolean(options.force);
    let paths = GeoGridUtils.resolveLandusePaths("cropland");
    let t0 = Date.now();

    if (!fs.existsSync(paths.raw_dir))
      fs.mkdirSync(paths.raw_dir, { recursive: true });
    if (!fs.existsSync(paths.intermediate_dir))
      fs.mkdirSync(paths.intermediate_dir, { recursive: true });

    core_dist_path = path.join(paths.intermediate_dir, "core_dist_px.f32");
    core_nn_path = path.join(paths.intermediate_dir, "core_nn_idx.u32");
    ext_forest_path = path.join(paths.intermediate_dir, "extended_forest_modern.u8");
    ext_iso_path = path.join(paths.intermediate_dir, "extended_iso.u16");

    console.log("[B_spatial] Starting Pass-2 spatial priors builder (4320x2160) ...");

    //1. HYDE static ASCII grids
    let hyde_grids = this.buildHydeStaticGrids(cfg, paths, force);

    //2. 5-arcminute topography GeoPNGs
    this.buildTopographyGrids(cfg, paths, force);

    //3. Hollinger modern land area (2025 ti=217 and 1950 ti=142)
    let la_1950_path = path.join(paths.intermediate_dir, "hollinger_land_1950.f32");
    let la_2025_path = path.join(paths.intermediate_dir, "hollinger_land_2025.f32");
    let landarea_1950 = null;
    let landarea_2025 = null;

    if (
      force ||
      !fs.existsSync(la_2025_path) ||
      !fs.existsSync(la_1950_path) ||
      fs.statSync(la_2025_path).size !== expected_px*4 ||
      fs.statSync(la_1950_path).size !== expected_px*4
    ) {
      let nc_la_path = path.resolve(paths.base_dir, cfg.sources.landarea_nc_rel);
      console.log(`[B_spatial] Reading land_area 1950 (ti=142) & 2025 (ti=217) from ${nc_la_path} ...`);
      let nc_la = await NetCDF4Writer.openRead(nc_la_path);
      let times = nc_la.getValue("time");
      let ti_1950 = (times[142] === 1950) ? 142 : Array.from(times).indexOf(1950);
      let ti_2025 = (times[217] === 2025) ? 217 : Array.from(times).indexOf(2025);

      landarea_1950 = Float32Array.from(nc_la.getSlice("land_area", [[ti_1950, ti_1950 + 1], [0, cfg.grid.height], [0, cfg.grid.width]]));
      landarea_2025 = Float32Array.from(nc_la.getSlice("land_area", [[ti_2025, ti_2025 + 1], [0, cfg.grid.height], [0, cfg.grid.width]]));
      nc_la.close();

      this.writeTypedBin(la_1950_path, landarea_1950);
      this.writeTypedBin(la_2025_path, landarea_2025);
    } else {
      console.log("[B_spatial] Cached: hollinger_land_1950.f32 & hollinger_land_2025.f32");
      landarea_1950 = this.readTypedBin(la_1950_path, "f32");
      landarea_2025 = this.readTypedBin(la_2025_path, "f32");
    }

    //4. Periodic-longitude Euclidean core distance & nearest-core pixel index
    let core_dist_px = null;
    let core_nn_idx = null;

    if (
      force ||
      !fs.existsSync(core_dist_path) ||
      !fs.existsSync(core_nn_path) ||
      fs.statSync(core_dist_path).size !== expected_px*4 ||
      fs.statSync(core_nn_path).size !== expected_px*4
    ) {
      console.log("[B_spatial] Computing periodic-longitude 2-pass EDT (core_dist_px & core_nn_idx) ...");
      let edt = this.buildCoreDistanceAndNearestIndex(hyde_grids.maxln, cfg.grid.width, cfg.grid.height);
      core_dist_px = edt.core_dist_px;
      core_nn_idx = edt.core_nn_idx;
      this.writeTypedBin(core_dist_path, core_dist_px);
      this.writeTypedBin(core_nn_path, core_nn_idx);
    } else {
      console.log("[B_spatial] Cached: core_dist_px.f32 & core_nn_idx.u32");
      core_dist_px = this.readTypedBin(core_dist_path, "f32");
      core_nn_idx = this.readTypedBin(core_nn_path, "u32");
    }

    //5. Extended ISO grid (HYDE + 25 SIDS bounding boxes + nearest-core propagation + Antarctica=0)
    console.log("[B_spatial] Building extended_iso.u16 (HYDE + 25 SIDS + nearest-core propagation) ...");
    let iso_result = this.buildExtendedIso(hyde_grids.iso, core_nn_idx, landarea_2025, cfg);
    let extended_iso = iso_result.extended_iso;
    this.writeTypedBin(ext_iso_path, extended_iso);

    //6. Extended modern forest grid (HYDE forest_wwf_cr + Holdridge 2025 tree classes)
    let extended_forest_modern = null;
    if (force || !fs.existsSync(ext_forest_path) || fs.statSync(ext_forest_path).size !== expected_px) {
      let nc_hr_path = path.resolve(paths.base_dir, cfg.sources.holdridge_nc_rel);
      console.log(`[B_spatial] Reading Holdridge 2025 from ${nc_hr_path} ...`);
      let nc_hr = await NetCDF4Writer.openRead(nc_hr_path);
      let hr_times = nc_hr.getValue("time");
      let ti_hr_2025 = (hr_times[217] === 2025) ? 217 : Array.from(hr_times).indexOf(2025);
      let hr_2025 = nc_hr.getSlice("holdridge_lifezones", [[ti_hr_2025, ti_hr_2025 + 1], [0, cfg.grid.height], [0, cfg.grid.width]]);
      nc_hr.close();

      extended_forest_modern = this.buildExtendedForestModern(hyde_grids.maxln, hyde_grids.forest_wwf, hr_2025);
      this.writeTypedBin(ext_forest_path, extended_forest_modern);
    } else {
      console.log("[B_spatial] Cached: extended_forest_modern.u8");
      extended_forest_modern = this.readTypedBin(ext_forest_path, "u8");
    }

    //7. GHSL 1975-2025 population & urban masks
    let ghsl_summary = this.buildGhslIntermediates(cfg, paths, force);

    //8. HYDE 3.3 shifting cultivation file index
    let shifting_index = this.scanHydeShiftingIndex(cfg, paths);

    //9. Verification stats and manifest output
    let stats = this.computeStats({
      core_dist_px: core_dist_px,
      extended_forest_modern: extended_forest_modern,
      extended_iso: extended_iso,
      hyde_forest_wwf: hyde_grids.forest_wwf,
      hyde_iso: hyde_grids.iso,
      hyde_maxln: hyde_grids.maxln,
      landarea_1950: landarea_1950,
      landarea_2025: landarea_2025,
    }, cfg);

    let cached_files = fs.readdirSync(paths.intermediate_dir)
      .filter((arg0_name) => /\.(f32|u32|u16|u8)$/i.test(arg0_name))
      .sort()
      .map((arg0_name) => {
        let full = path.join(paths.intermediate_dir, arg0_name);
        return {
          bytes: fs.statSync(full).size,
          file: arg0_name,
        };
      });

    let manifest = {
      cached_intermediates: cached_files,
      created_at: new Date().toISOString(),
      ghsl_epochs: ghsl_summary,
      grid: {
        height: cfg.grid.height,
        total_pixels: expected_px,
        width: cfg.grid.width,
      },
      hyde33_shifting: {
        count: shifting_index.length,
        files: shifting_index,
        max_year: (shifting_index.length > 0) ? shifting_index[shifting_index.length - 1].year : null,
        min_year: (shifting_index.length > 0) ? shifting_index[0].year : null,
        years: shifting_index.map((arg0_item) => arg0_item.year),
      },
      sids_assignment: iso_result.sids_stats,
      verification: stats,
    };

    let manifest_path = path.join(paths.raw_dir, "_manifest_part_spatial.json");
    fs.writeFileSync(manifest_path, JSON.stringify(manifest, null, 2), "utf8");

    console.log(`[B_spatial] Summary -> extended_iso 2025 non-Antarctic coverage: ${stats.extended_iso_coverage_2025_pct}% (HYDE raw: ${stats.hyde_iso_coverage_2025_pct}%)`);
    console.log(`[B_spatial] Summary -> SIDS pixels assigned: ${iso_result.sids_stats.sids_box_pixels_assigned} box (${iso_result.sids_stats.sids_land2025_pixels_assigned} land2025) across ${iso_result.sids_stats.total_sids_regions} regions`);
    console.log(`[B_spatial] Summary -> Antarctica extended_iso nonzero: ${stats.antarctica_extended_iso_nonzero_px} | HYDE 3.3 shifting files: ${shifting_index.length}`);
    console.log(`[B_spatial] Wrote ${manifest_path} (${cached_files.length} binary grids cached) in ${((Date.now() - t0)/1000).toFixed(1)}s.`);

    //Return statement
    return manifest;
  }

  /**
   * Scans ../landuse_HYDE/ for all available HYDE 3.3 shifting cultivation ASCII grids.
   *
   * @param {Object} arg0_cfg
   * @param {Object} arg1_paths
   *
   * @returns {Array<{ rel_path: string, token: string, year: number }>}
   */
  static scanHydeShiftingIndex (arg0_cfg, arg1_paths) {
    //Convert from parameters
    let cfg = arg0_cfg;
    let paths = arg1_paths;

    //Declare local instance variables
    let hyde_dir = path.resolve(paths.base_dir, cfg.sources.hyde33_dir_rel);
    let results = [];

    if (!fs.existsSync(hyde_dir)) {
      console.error(`[B_spatial] HYDE 3.3 directory not found: ${hyde_dir}`);
      return results;
    }

    let entries = fs.readdirSync(hyde_dir, { withFileTypes: true });

    for (let i = 0; i < entries.length; i++) {
      let entry = entries[i];
      if (!entry.isDirectory() || !entry.name.endsWith("_lu")) continue;

      let token = entry.name.slice(0, -3);
      let match = token.match(/^(\d+)(BC|AD)$/i);
      if (!match) continue;

      let year = parseInt(match[1], 10);
      if (match[2].toUpperCase() === "BC") year = -year;

      let asc_name = `shifting${token}.asc`;
      let full_path = path.join(hyde_dir, entry.name, asc_name);

      if (fs.existsSync(full_path)) {
        results.push({
          rel_path: path.relative(paths.base_dir, full_path).replace(/\\/g, "/"),
          token: token,
          year: year,
        });
      }
    }

    results.sort((arg0_a, arg1_b) => arg0_a.year - arg1_b.year);

    //Return statement
    return results;
  }

  /**
   * Writes a flat little-endian binary typed-array file to disk.
   *
   * @param {string} arg0_file_path
   * @param {Float32Array|Uint32Array|Uint16Array|Uint8Array} arg1_data
   */
  static writeTypedBin (arg0_file_path, arg1_data) {
    //Convert from parameters
    let file_path = arg0_file_path;
    let data = arg1_data;

    //Declare local instance variables
    let dir_path = path.dirname(file_path);

    if (!fs.existsSync(dir_path))
      fs.mkdirSync(dir_path, { recursive: true });

    fs.writeFileSync(file_path, Buffer.from(data.buffer, data.byteOffset, data.byteLength));
  }
}

if (require.main === module) {
  B_BuildSpatialPriors.run().catch((arg0_err) => {
    console.error("[B_spatial] Fatal error:", arg0_err);
    process.exit(1);
  });
}

module.exports = B_BuildSpatialPriors;
