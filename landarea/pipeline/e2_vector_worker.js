"use strict";

let fs = require("node:fs");
let path = require("node:path");
let { parentPort } = require("node:worker_threads");
let zlib = require("node:zlib");

let GeoGridUtils = require("../../core/GeoGridUtils");
let VectorGeoEngine = require("../../core/VectorGeoEngine");

let WIDTH_5M = 4320;
let HEIGHT_5M = 2160;
let TOTAL_5M = WIDTH_5M*HEIGHT_5M;
let GLOBAL_BBOX = { lat_max: 90.0, lat_min: -90.0, lon_max: 180.0, lon_min: -180.0 };

let worker_state = null;

/**
 * Evaluates a piecewise-linear `[year, value]` curve at `arg1_year`.
 *
 * @param {Array<Array<number>>} arg0_curve
 * @param {number} arg1_year
 *
 * @returns {number}
 */
function evalCurve (arg0_curve, arg1_year) {
  //Convert from parameters
  let curve = arg0_curve;
  let year = arg1_year;

  //Guard clauses
  if (!curve || curve.length === 0) return 0.0;
  if (year <= curve[0][0]) return curve[0][1];
  if (year >= curve[curve.length - 1][0]) return curve[curve.length - 1][1];

  //Function body
  for (let i = 0; i < curve.length - 1; i++) {
    let y0 = curve[i][0];
    let y1 = curve[i + 1][0];
    if (year >= y0 && year <= y1) {
      if (y1 === y0) return curve[i + 1][1];
      let t = (year - y0)/(y1 - y0);
      return curve[i][1] + t*(curve[i + 1][1] - curve[i][1]);
    }
  }

  //Return statement
  return curve[curve.length - 1][1];
}


/**
 * Reads a gzipped JSON file from disk.
 *
 * @param {string} arg0_path
 *
 * @returns {any}
 */
function readJsonGz (arg0_path) {
  //Convert from parameters
  let file_path = arg0_path;

  //Return statement
  return JSON.parse(zlib.gunzipSync(fs.readFileSync(file_path)).toString("utf8"));
}


/**
 * Builds indexed `{ bbox, coords }` polygon entries from a GeoJSON FeatureCollection or coordinate list.
 *
 * @param {Array<Array<Array<[number, number]>>>} arg0_multi_coords
 *
 * @returns {Array<{ bbox: [number, number, number, number], coords: Array }>}
 */
function indexPolys (arg0_multi_coords) {
  //Convert from parameters
  let multi_coords = arg0_multi_coords || [];

  //Declare local instance variables
  let out = [];

  //Function body
  for (let i = 0; i < multi_coords.length; i++) {
    let poly = multi_coords[i];
    if (!poly || poly.length === 0) continue;
    out.push({
      bbox: VectorGeoEngine.bboxOfCoords(poly, false),
      coords: poly,
    });
  }

  //Return statement
  return out;
}


/**
 * Densifies long vertical antimeridian edges (`|lon| > 179.9`, `|dlat| > 2.0`) for EqualEarth curvature.
 *
 * @param {Array<Array<[number, number]>>} arg0_poly_coords
 *
 * @returns {Array<Array<[number, number]>>}
 */
function densifyAntimeridianEdges (arg0_poly_coords) {
  //Convert from parameters
  let poly_coords = arg0_poly_coords;

  //Declare local instance variables
  let changed = false;
  let out = [];

  //Function body
  for (let r = 0; r < poly_coords.length; r++) {
    let ring = poly_coords[r];
    let n_ring = [];
    for (let i = 0; i < ring.length - 1; i++) {
      let a = ring[i];
      let b = ring[i + 1];
      n_ring.push(a);
      if (Math.abs(a[0]) > 179.9 && Math.abs(b[0]) > 179.9 && Math.abs(a[0] - b[0]) < 0.05) {
        let dlat = b[1] - a[1];
        if (Math.abs(dlat) > 2.0) {
          changed = true;
          let steps = Math.ceil(Math.abs(dlat)/2.0);
          for (let s = 1; s < steps; s++) {
            let t = s/steps;
            n_ring.push([a[0], Number((a[1] + t*dlat).toFixed(4))]);
          }
        }
      }
    }
    n_ring.push(ring[ring.length - 1]);
    out.push(n_ring);
  }

  //Return statement
  return changed ? out : poly_coords;
}


/**
 * Subtracts a list of cut polygons `{ bbox, coords }` from a list of target polygons `{ bbox, coords }`
 * using bbox pre-filtering so unaffected polygons pass straight through untouched.
 *
 * @param {Object} arg0_geos
 * @param {Array<{ bbox: Array<number>, coords: Array }>} arg1_targets
 * @param {Array<{ bbox: Array<number>, coords: Array }>} arg2_cuts
 * @param {Object} [arg3_options]
 *  @param {number} [arg3_options.min_area_km2=2.0]
 *  @param {number} [arg3_options.min_hole_area_km2=2.0]
 *
 * @returns {Array<{ bbox: Array<number>, coords: Array }>}
 */
function subtractPolysByBbox (arg0_geos, arg1_targets, arg2_cuts, arg3_options) {
  //Convert from parameters
  let geos = arg0_geos;
  let targets = arg1_targets || [];
  let cuts = arg2_cuts || [];
  let options = arg3_options ? arg3_options : {};

  //Guard clauses
  if (targets.length === 0 || cuts.length === 0)
    return targets.slice();

  //Declare local instance variables
  let cut_prep_cache = new Array(cuts.length).fill(0);
  let cut_ptrs_cache = new Array(cuts.length).fill(0);
  let min_area_km2 = (options.min_area_km2 !== undefined) ? options.min_area_km2 : 2.0;
  let min_hole_area_km2 = (options.min_hole_area_km2 !== undefined) ? options.min_hole_area_km2 : 2.0;
  let out = [];

  let getCut = (arg0_ci) => {
    let ci = arg0_ci;
    if (cut_ptrs_cache[ci] === 0) {
      let cp = VectorGeoEngine.polyCoordsToGeos(geos, cuts[ci].coords);
      if (!cp) {
        cut_ptrs_cache[ci] = -1;
        cut_prep_cache[ci] = -1;
      } else {
        cut_ptrs_cache[ci] = cp;
        cut_prep_cache[ci] = geos.GEOSPrepare(cp) || -1;
      }
    }
    return {
      prep: (cut_prep_cache[ci] > 0) ? cut_prep_cache[ci] : 0,
      ptr: (cut_ptrs_cache[ci] > 0) ? cut_ptrs_cache[ci] : 0,
    };
  };

  //Function body
  try {
    for (let ti = 0; ti < targets.length; ti++) {
      let tgt = targets[ti];
      let hit_idx = [];

      for (let ci = 0; ci < cuts.length; ci++) {
        if (VectorGeoEngine.bboxesIntersect(tgt.bbox, cuts[ci].bbox, 0.001))
          hit_idx.push(ci);
      }

      if (hit_idx.length === 0) {
        out.push(tgt);
        continue;
      }

      let tgt_ptr = 0;
      let tgt_prep = 0;
      let cut_union = 0;
      let diff_ptr = 0;

      try {
        tgt_ptr = VectorGeoEngine.polyCoordsToGeos(geos, tgt.coords);
        if (!tgt_ptr) continue;

        if (hit_idx.length > 4)
          tgt_prep = geos.GEOSPrepare(tgt_ptr) || 0;

        let actual_hits = [];
        let fully_covered = false;

        for (let hi = 0; hi < hit_idx.length; hi++) {
          let c_entry = getCut(hit_idx[hi]);
          let cp = c_entry.ptr;
          let cprep = c_entry.prep;
          if (!cp) continue;

          if (cprep && geos.GEOSPreparedCovers(cprep, tgt_ptr) === 1) {
            fully_covered = true;
            break;
          }

          let does_hit = false;
          if (tgt_prep) {
            does_hit = (geos.GEOSPreparedIntersects(tgt_prep, cp) === 1);
          } else if (cprep) {
            does_hit = (geos.GEOSPreparedIntersects(cprep, tgt_ptr) === 1);
          } else {
            does_hit = (geos.GEOSIntersects(tgt_ptr, cp) === 1);
          }
          if (does_hit)
            actual_hits.push(cp);
        }

        if (fully_covered) continue;

        if (actual_hits.length === 0) {
          out.push(tgt);
          continue;
        }

        if (actual_hits.length === 1) {
          diff_ptr = VectorGeoEngine.binaryDifference(geos, tgt_ptr, actual_hits[0]);
        } else {
          cut_union = VectorGeoEngine.treeUnionPtrs(geos, actual_hits, 24);
          if (!cut_union) {
            out.push(tgt);
            continue;
          }
          diff_ptr = VectorGeoEngine.binaryDifference(geos, tgt_ptr, cut_union);
        }

        if (!diff_ptr) continue;

        let res_polys = VectorGeoEngine.geosToMultiPolyCoords(geos, diff_ptr, {
          decimals: 4,
          min_area_km2: min_area_km2,
          min_hole_area_km2: min_hole_area_km2,
        });

        for (let ri = 0; ri < res_polys.length; ri++) {
          out.push({
            bbox: VectorGeoEngine.bboxOfCoords(res_polys[ri], false),
            coords: res_polys[ri],
          });
        }
      } finally {
        if (tgt_prep) geos.GEOSPreparedGeom_destroy(tgt_prep);
        if (tgt_ptr) geos.GEOSGeom_destroy(tgt_ptr);
        if (cut_union) geos.GEOSGeom_destroy(cut_union);
        if (diff_ptr) geos.GEOSGeom_destroy(diff_ptr);
      }
    }
  } finally {
    //Destroy prepared geometries BEFORE their underlying GEOS geometries
    for (let ci = 0; ci < cut_prep_cache.length; ci++)
      if (cut_prep_cache[ci] > 0) geos.GEOSPreparedGeom_destroy(cut_prep_cache[ci]);
    for (let ci = 0; ci < cut_ptrs_cache.length; ci++)
      if (cut_ptrs_cache[ci] > 0) geos.GEOSGeom_destroy(cut_ptrs_cache[ci]);
  }

  //Return statement
  return out;
}


/**
 * Unions addition polygons `{ bbox, coords }` onto existing polygons `{ bbox, coords }`, grouping
 * connected/overlapping components cleanly while leaving untouched polygons unparsed.
 *
 * @param {Object} arg0_geos
 * @param {Array<{ bbox: Array<number>, coords: Array }>} arg1_base
 * @param {Array<{ bbox: Array<number>, coords: Array }>} arg2_adds
 * @param {Object} [arg3_options]
 *  @param {number} [arg3_options.min_area_km2=2.0]
 *  @param {number} [arg3_options.min_hole_area_km2=2.0]
 *
 * @returns {Array<{ bbox: Array<number>, coords: Array }>}
 */
function unionPolysByBbox (arg0_geos, arg1_base, arg2_adds, arg3_options) {
  //Convert from parameters
  let geos = arg0_geos;
  let base = arg1_base || [];
  let adds = arg2_adds || [];
  let options = arg3_options ? arg3_options : {};

  //Guard clauses
  if (adds.length === 0) return base.slice();
  if (base.length === 0) return adds.slice();

  //Declare local instance variables
  let min_area_km2 = (options.min_area_km2 !== undefined) ? options.min_area_km2 : 2.0;
  let min_hole_area_km2 = (options.min_hole_area_km2 !== undefined) ? options.min_hole_area_km2 : 2.0;

  //Compute union bbox of adds, then iteratively expand affected base polygons until fixed point
  let active_base = new Uint8Array(base.length);
  let active_adds = new Uint8Array(adds.length);
  let group_boxes = adds.map((arg0_a) => arg0_a.bbox.slice());

  for (let bi = 0; bi < base.length; bi++) {
    let bb = base[bi].bbox;
    for (let ai = 0; ai < group_boxes.length; ai++) {
      if (VectorGeoEngine.bboxesIntersect(bb, group_boxes[ai], 0.002)) {
        active_base[bi] = 1;
        break;
      }
    }
  }

  let untouched = [];
  let to_union = [];

  for (let bi = 0; bi < base.length; bi++) {
    if (active_base[bi]) to_union.push(base[bi]);
    else untouched.push(base[bi]);
  }
  for (let ai = 0; ai < adds.length; ai++) {
    active_adds[ai] = 1;
    to_union.push(adds[ai]);
  }

  if (to_union.length === 0)
    return untouched;

  //Convert affected polygons and union hierarchically
  let ptrs = [];
  let uni_ptr = 0;

  try {
    for (let i = 0; i < to_union.length; i++) {
      let p = VectorGeoEngine.polyCoordsToGeos(geos, to_union[i].coords);
      if (p) ptrs.push(p);
    }

    if (ptrs.length > 0) {
      uni_ptr = VectorGeoEngine.treeUnionPtrs(geos, ptrs, 24);
      if (uni_ptr) {
        let merged = VectorGeoEngine.geosToMultiPolyCoords(geos, uni_ptr, {
          decimals: 4,
          min_area_km2: min_area_km2,
          min_hole_area_km2: min_hole_area_km2,
        });
        for (let i = 0; i < merged.length; i++) {
          untouched.push({
            bbox: VectorGeoEngine.bboxOfCoords(merged[i], false),
            coords: merged[i],
          });
        }
      }
    }
  } finally {
    for (let i = 0; i < ptrs.length; i++)
      if (ptrs[i]) geos.GEOSGeom_destroy(ptrs[i]);
    if (uni_ptr) geos.GEOSGeom_destroy(uni_ptr);
  }

  //Return statement
  return untouched;
}


/**
 * Extracts contours over only the minimal active bounding sub-grid of a 4320x2160 field (for speed).
 *
 * @param {Object} arg0_geos
 * @param {Float32Array|Uint8Array} arg1_field
 * @param {number} arg2_level
 * @param {Object} [arg3_options]
 *
 * @returns {Array<{ bbox: Array<number>, coords: Array }>}
 */
function extractGlobalFieldPolys (arg0_geos, arg1_field, arg2_level, arg3_options) {
  //Convert from parameters
  let geos = arg0_geos;
  let field = arg1_field;
  let level = arg2_level;
  let options = arg3_options ? arg3_options : {};

  //Declare local instance variables
  let ptr = VectorGeoEngine.extractContoursToGeos(geos, field, WIDTH_5M, HEIGHT_5M, GLOBAL_BBOX, level, options);

  //Guard clauses
  if (!ptr)
    return [];

  //Function body
  try {
    let mp = VectorGeoEngine.geosToMultiPolyCoords(geos, ptr, {
      decimals: 4,
      min_area_km2: (options.min_area_km2 !== undefined) ? options.min_area_km2 : 2.0,
      min_hole_area_km2: (options.min_hole_area_km2 !== undefined) ? options.min_hole_area_km2 : 2.0,
    });
    return indexPolys(mp);
  } finally {
    geos.GEOSGeom_destroy(ptr);
  }
}


/**
 * Dissolves a 10°×10° macro-tile of OSM land polygons inside a worker thread.
 *
 * @param {Object} arg0_msg
 *
 * @returns {Promise<Object>}
 */
async function handleDissolveOsmMacroTile (arg0_msg) {
  //Convert from parameters
  let msg = arg0_msg;

  //Declare local instance variables
  let geos = await VectorGeoEngine.getGeos();
  let raw_polys = msg.polys || [];
  let ptrs = [];
  let uni_ptr = 0;

  //Function body
  try {
    for (let i = 0; i < raw_polys.length; i++) {
      let mp = raw_polys[i];
      let p = VectorGeoEngine.multiPolyCoordsToGeos(geos, mp);
      if (!p) continue;

      let v_cnt = 0;
      for (let pi = 0; pi < mp.length; pi++)
        for (let ri = 0; ri < mp[pi].length; ri++)
          v_cnt += mp[pi][ri].length;

      if (v_cnt > 1000) {
        let simp = VectorGeoEngine.simplifyPreserveTopology(geos, p, 0.0002);
        geos.GEOSGeom_destroy(p);
        if (simp) ptrs.push(simp);
      } else {
        ptrs.push(p);
      }
    }

    if (ptrs.length === 0)
      return { ok: true, polys: [] };

    uni_ptr = VectorGeoEngine.treeUnionPtrs(geos, ptrs, 24);
    if (!uni_ptr)
      return { ok: true, polys: [] };

    let simp_tile = VectorGeoEngine.simplifyPreserveTopology(geos, uni_ptr, 0.0003);
    geos.GEOSGeom_destroy(uni_ptr);
    uni_ptr = simp_tile;
    if (!uni_ptr)
      return { ok: true, polys: [] };

    let out = VectorGeoEngine.geosToMultiPolyCoords(geos, uni_ptr, {
      decimals: 5,
      min_area_km2: 0.0,
      min_hole_area_km2: 2.0,
    });

    //Return statement
    return { ok: true, polys: out };
  } finally {
    for (let i = 0; i < ptrs.length; i++)
      if (ptrs[i]) geos.GEOSGeom_destroy(ptrs[i]);
    if (uni_ptr) geos.GEOSGeom_destroy(uni_ptr);
  }
}


/**
 * Subtracts intersecting HydroLAKES polygons from a chunk of OSM land polygons.
 *
 * @param {Object} arg0_msg
 *
 * @returns {Promise<Object>}
 */
async function handleSubtractLakesChunk (arg0_msg) {
  //Convert from parameters
  let msg = arg0_msg;

  //Declare local instance variables
  let geos = await VectorGeoEngine.getGeos();
  let items = msg.items || [];
  let results = [];

  //Function body
  for (let i = 0; i < items.length; i++) {
    let it = items[i];
    let res = subtractPolysByBbox(
      geos,
      [{ bbox: it.bbox, coords: it.coords }],
      it.lakes.map((arg0_c) => ({ bbox: VectorGeoEngine.bboxOfCoords(arg0_c, false), coords: arg0_c })),
      { min_area_km2: 2.0, min_hole_area_km2: 2.0 }
    );
    results.push({ idx: it.idx, polys: res.map((arg0_r) => arg0_r.coords) });
  }

  //Return statement
  return { ok: true, results: results };
}


/**
 * Initialises persistent worker-side caches from Stage A intermediate vector archives.
 *
 * @param {Object} arg0_msg
 *
 * @returns {Promise<Object>}
 */
async function handleInitCompose (arg0_msg) {
  //Convert from parameters
  let msg = arg0_msg;

  //Declare local instance variables
  let geos = await VectorGeoEngine.getGeos();
  let vec_dir = msg.vec_cache_dir;
  let inter_dir = msg.intermediate_dir;

  //Function body
  let land_gj = readJsonGz(path.join(vec_dir, "osm_land_minus_static_lakes.geojson.gz"));
  let ice_gj = readJsonGz(path.join(vec_dir, "modern_ice_2025.geojson.gz"));
  let lakes_static_gj = readJsonGz(path.join(vec_dir, "hydrolakes_static_cleaned.geojson.gz"));
  let lakes_vos_nl_gj = readJsonGz(path.join(vec_dir, "hydrolakes_vos_nl.geojson.gz"));
  let extra_lakes_gj = readJsonGz(path.join(vec_dir, "extra_timed_lakes.geojson.gz"));
  let garabogaz_gj = readJsonGz(path.join(vec_dir, "garabogazkol.geojson.gz"));
  let gdw_gj = readJsonGz(path.join(vec_dir, "gdw_reservoirs_dated.geojson.gz"));
  let vos_data = readJsonGz(path.join(vec_dir, "vos_netherlands_epochs.geojson.gz"));
  let dyn_data = readJsonGz(path.join(vec_dir, "dynamic_30s_basins_vectors.geojson.gz"));
  let rec_data = readJsonGz(path.join(vec_dir, "curated_reclamation.geojson.gz"));

  let indexFeatures = (arg0_fc) => {
    let arr = [];
    let feats = arg0_fc.features || [];
    for (let i = 0; i < feats.length; i++) {
      let f = feats[i];
      let g = f.geometry;
      if (!g || !g.coordinates) continue;
      let mp = (g.type === "Polygon") ? [g.coordinates] : g.coordinates;
      for (let pi = 0; pi < mp.length; pi++) {
        arr.push({
          bbox: VectorGeoEngine.bboxOfCoords(mp[pi], false),
          coords: mp[pi],
          props: f.properties || {},
        });
      }
    }
    return arr;
  };

  worker_state = {
    cfg: msg.cfg,
    dyn_data: dyn_data,
    extra_lakes: indexFeatures(extra_lakes_gj),
    f_etopo_2025: GeoGridUtils.readFloat32Bin(path.join(inter_dir, "f_etopo_land_2025.f32")),
    f_ice_2025: GeoGridUtils.readFloat32Bin(path.join(inter_dir, "f_ice_2025.f32")),
    garabogaz_polys: indexFeatures(garabogaz_gj),
    gdw_reservoirs: indexFeatures(gdw_gj),
    geos: geos,
    hcfg: msg.hcfg,
    lakes_static: indexFeatures(lakes_static_gj),
    lakes_vos_nl: indexFeatures(lakes_vos_nl_gj),
    land_base: indexFeatures(land_gj),
    modern_ice: indexFeatures(ice_gj),
    paleo_dir: path.join(inter_dir, "paleo_slices"),
    rec_events: rec_data.events || [],
    vectors_dir: msg.vectors_dir,
    vos_data: vos_data,
  };

  //Return statement
  return { ok: true };
}


/**
 * Composes and writes `land_surface_${year}.geojson.gz` for a single year from original vectors + 30" DEM contours.
 *
 * @param {number} arg0_year
 *
 * @returns {{ glacier_polys: number, gz_kb: number, land_polys: number, year: number }}
 */
function composeYearVector (arg0_year) {
  //Convert from parameters
  let y = arg0_year;

  //Declare local instance variables
  let st = worker_state;
  let geos = st.geos;
  let land_polys = st.land_base.slice();
  let early_cuts = [];
  let land_adds = [];
  let water_cuts = [];
  let delta_coast = null;
  let is_paleo = (y < st.cfg.paleo.gia_cutoff_year);

  //1. Palaeo GIA coastline emergence & submergence (from 30" ETOPO + GLAC-1D)
  if (is_paleo) {
    let coast_path = path.join(st.paleo_dir, `delta_coast_${y}.f32`);
    if (fs.existsSync(coast_path)) {
      delta_coast = GeoGridUtils.readFloat32Bin(coast_path);
      let f_et = st.f_etopo_2025;
      let em_field = new Float32Array(TOTAL_5M);
      let sub_field = new Float32Array(TOTAL_5M);
      let has_em = false;
      let has_sub = false;

      for (let r = 0; r < HEIGHT_5M; r++) {
        let row_off = r*WIDTH_5M;
        for (let c = 0; c < WIDTH_5M; c++) {
          let i = row_off + c;
          let dc = delta_coast[i];
          if (dc > 0.02) {
            em_field[i] = Math.min(1.0, f_et[i] + dc);
            has_em = true;
          } else if (dc < -0.02) {
            sub_field[i] = Math.min(1.0, (1.0 - f_et[i]) + (-dc));
            has_sub = true;
          }
        }
      }

      if (has_em) {
        //1-cell inland overlap collar so emergent continental shelves fuse cleanly with OSM coastlines
        for (let r = 1; r < HEIGHT_5M - 1; r++) {
          let row_off = r*WIDTH_5M;
          for (let c = 1; c < WIDTH_5M - 1; c++) {
            let i = row_off + c;
            if (em_field[i] > 0.0 || f_et[i] < 0.45) continue;
            if (
              delta_coast[i - 1] > 0.02 ||
              delta_coast[i + 1] > 0.02 ||
              delta_coast[i - WIDTH_5M] > 0.02 ||
              delta_coast[i + WIDTH_5M] > 0.02
            )
              em_field[i] = f_et[i];
          }
        }

        let em_polys = extractGlobalFieldPolys(geos, em_field, 0.5, {
          chaikin_passes: 1,
          min_area_km2: 2.0,
          min_hole_area_km2: 2.0,
          simplify_deg: 0.012,
        });
        if (em_polys.length > 0) {
          land_polys = unionPolysByBbox(geos, land_polys, em_polys, { min_area_km2: 2.0, min_hole_area_km2: 2.0 });
          //Preserve inland coastal HydroLAKES inside emergent overlap collars
          for (let li = 0; li < st.lakes_static.length; li++) {
            let lk = st.lakes_static[li];
            for (let ei = 0; ei < em_polys.length; ei++) {
              if (VectorGeoEngine.bboxesIntersect(lk.bbox, em_polys[ei].bbox, 0.01)) {
                water_cuts.push(lk);
                break;
              }
            }
          }
        }
      }

      if (has_sub) {
        //1-cell seaward overlap collar so submerged zones meet open ocean cleanly
        for (let r = 1; r < HEIGHT_5M - 1; r++) {
          let row_off = r*WIDTH_5M;
          for (let c = 1; c < WIDTH_5M - 1; c++) {
            let i = row_off + c;
            if (sub_field[i] > 0.0 || f_et[i] > 0.15) continue;
            if (
              delta_coast[i - 1] < -0.02 ||
              delta_coast[i + 1] < -0.02 ||
              delta_coast[i - WIDTH_5M] < -0.02 ||
              delta_coast[i + WIDTH_5M] < -0.02
            )
              sub_field[i] = 1.0;
          }
        }

        let sub_polys = extractGlobalFieldPolys(geos, sub_field, 0.5, {
          chaikin_passes: 1,
          min_area_km2: 2.0,
          min_hole_area_km2: 2.0,
          simplify_deg: 0.012,
        });
        for (let si = 0; si < sub_polys.length; si++)
          early_cuts.push(sub_polys[si]);
      }
    }
  }

  //2. Black Sea Neoeuxinian isolated phase (-10000..-5000): dry Sea of Azov & NW shelf, then carve 30" lake
  let bs_spec = st.dyn_data.seeded.black_sea_neoeuxinian;
  if (bs_spec && bs_spec.year_to_level_id && bs_spec.year_to_level_id[y] !== undefined) {
    let full_bs = indexPolys(st.dyn_data.black_sea_full_basin_coords || []);
    for (let i = 0; i < full_bs.length; i++)
      land_adds.push(full_bs[i]);
    let lid = bs_spec.year_to_level_id[y];
    let bs_water = indexPolys(bs_spec.level_table[lid].coords || []);
    for (let i = 0; i < bs_water.length; i++)
      water_cuts.push(bs_water[i]);
  }

  //3. Caspian Sea (OSM treats Caspian as outside land_polygons, so fill modern Caspian basin and carve exact 30" level)
  let casp_spec = st.dyn_data.seeded.caspian_sea;
  if (casp_spec && casp_spec.year_to_level_id && casp_spec.year_to_level_id[y] !== undefined) {
    let full_casp = indexPolys(st.dyn_data.caspian_full_basin_coords || []);
    for (let i = 0; i < full_casp.length; i++)
      land_adds.push(full_casp[i]);
    let lid = casp_spec.year_to_level_id[y];
    let casp_water = indexPolys(casp_spec.level_table[lid].coords || []);
    for (let i = 0; i < casp_water.length; i++)
      water_cuts.push(casp_water[i]);
  }

  //4. Official RCE / Vos et al. (2021) Holocene Netherlands (-9000..1850) + Modern Dutch Polders (1851..2026)
  if (y >= -9000 && y <= 1850 && st.vos_data && st.vos_data.epochs) {
    let vos = st.vos_data;
    let chosen_ep = vos.epochs[0];
    if (y > 1500 && y <= 1620) {
      chosen_ep = vos.epochs.find((arg0_e) => arg0_e.year === 1500) || chosen_ep;
    } else if (y > 1620) {
      chosen_ep = vos.epochs.find((arg0_e) => arg0_e.year === 1850) || chosen_ep;
    } else {
      let best_d = Infinity;
      for (let ei = 0; ei < vos.epochs.length; ei++) {
        if (vos.epochs[ei].year > 1500) continue;
        let d = Math.abs(vos.epochs[ei].year - y);
        if (d < best_d) {
          best_d = d;
          chosen_ep = vos.epochs[ei];
        }
      }
    }

    let dom_polys = indexPolys(vos.domain_coords || []);
    let ep_land = indexPolys(chosen_ep.land_coords || []);

    if (y < -5800) {
      //Early Holocene: replace only inside modern land footprint FIRST so Doggerland shelf stays dry
      let mod_nl_polys = indexPolys(vos.modern_nl_land_coords || []);
      for (let di = 0; di < mod_nl_polys.length; di++)
        early_cuts.push(mod_nl_polys[di]);
      if (ep_land.length > 0 && mod_nl_polys.length > 0) {
        let ep_ptr = VectorGeoEngine.multiPolyCoordsToGeos(geos, ep_land.map((arg0_p) => arg0_p.coords));
        let mod_ptr = VectorGeoEngine.multiPolyCoordsToGeos(geos, mod_nl_polys.map((arg0_p) => arg0_p.coords));
        if (ep_ptr && mod_ptr) {
          let clipped = VectorGeoEngine.binaryIntersection(geos, ep_ptr, mod_ptr);
          if (clipped) {
            let c_polys = indexPolys(VectorGeoEngine.geosToMultiPolyCoords(geos, clipped, { min_area_km2: 2.0, min_hole_area_km2: 2.0 }));
            for (let ci = 0; ci < c_polys.length; ci++)
              land_adds.push(c_polys[ci]);
            geos.GEOSGeom_destroy(clipped);
          }
        }
        if (ep_ptr) geos.GEOSGeom_destroy(ep_ptr);
        if (mod_ptr) geos.GEOSGeom_destroy(mod_ptr);
      }
    } else {
      for (let di = 0; di < dom_polys.length; di++)
        early_cuts.push(dom_polys[di]);
      for (let ei = 0; ei < ep_land.length; ei++)
        land_adds.push(ep_land[ei]);
      if (y < 1850 && chosen_ep.year === 1850 && vos.haarlemmermeer_coords && vos.haarlemmermeer_coords.length > 0) {
        let hm_polys = indexPolys(vos.haarlemmermeer_coords);
        for (let hi = 0; hi < hm_polys.length; hi++)
          water_cuts.push(hm_polys[hi]);
      }
    }
  } else if (y > 1850 && st.vos_data) {
    //Modern OSM Netherlands: subtract IJsselmeer/Markermeer (HydroLAKES) + un-reclaimed polders
    for (let li = 0; li < st.lakes_vos_nl.length; li++)
      water_cuts.push(st.lakes_vos_nl[li]);
    let polders = st.vos_data.modern_polders || [];
    for (let pi = 0; pi < polders.length; pi++) {
      let pol = polders[pi];
      let mid_y = 0.5*(pol.start_year + pol.end_year);
      if (y < mid_y) {
        let p_polys = indexPolys(pol.coords || []);
        for (let k = 0; k < p_polys.length; k++)
          water_cuts.push(p_polys[k]);
      }
    }
  }

  //5. Curated Global Reclamation & Excavated Canals (Suez, Panama, Tokyo, Singapore, Dubai, etc.)
  for (let ri = 0; ri < st.rec_events.length; ri++) {
    let ev = st.rec_events[ri];
    let mid_y = 0.5*(ev.start_year + ev.end_year);
    if (ev.action === "reclaimed_from_water" && y < mid_y) {
      let skip_gia = false;
      if (delta_coast && ev.centroid) {
        let gy = Math.min(HEIGHT_5M - 1, Math.max(0, Math.floor(((90.0 - ev.centroid[1])/180.0)*HEIGHT_5M)));
        let gx = Math.min(WIDTH_5M - 1, Math.max(0, Math.floor(((ev.centroid[0] + 180.0)/360.0)*WIDTH_5M)));
        if (delta_coast[gy*WIDTH_5M + gx] > 0.35)
          skip_gia = true;
      }
      if (!skip_gia) {
        let ev_polys = indexPolys(ev.coords || []);
        for (let k = 0; k < ev_polys.length; k++)
          water_cuts.push(ev_polys[k]);
      }
    } else if ((ev.action === "submerged_from_land" || ev.action === "canal_excavated") && y < mid_y) {
      let ev_polys = indexPolys(ev.coords || []);
      for (let k = 0; k < ev_polys.length; k++)
        land_adds.push(ev_polys[k]);
    }
  }

  //Apply early domain/submergence cuts BEFORE regional fills, then batch-union fills + canals
  if (early_cuts.length > 0)
    land_polys = subtractPolysByBbox(geos, land_polys, early_cuts, { min_area_km2: 2.0, min_hole_area_km2: 2.0 });
  if (land_adds.length > 0)
    land_polys = unionPolysByBbox(geos, land_polys, land_adds, { min_area_km2: 2.0, min_hole_area_km2: 2.0 });

  //6. Dynamic 30" Seeded Basins (excluding Caspian & Black Sea already handled above)
  let seeded_keys = Object.keys(st.dyn_data.seeded || {});
  for (let si = 0; si < seeded_keys.length; si++) {
    let sk = seeded_keys[si];
    if (sk === "caspian_sea" || sk === "black_sea_neoeuxinian") continue;
    let b = st.dyn_data.seeded[sk];
    if (b.is_marine_override) continue;
    let lid = b.year_to_level_id[y];
    if (lid === undefined) continue;
    let b_polys = indexPolys(b.level_table[lid].coords || []);
    for (let k = 0; k < b_polys.length; k++)
      water_cuts.push(b_polys[k]);
  }

  //7. Dynamic 30" Deltas (ETOPO back-stripped + SDF-migrating)
  let delta_keys = Object.keys(st.dyn_data.deltas || {});
  for (let di = 0; di < delta_keys.length; di++) {
    let d = st.dyn_data.deltas[delta_keys[di]];
    let lid = d.year_to_level_id[y];
    if (lid === undefined) continue;
    let d_polys = indexPolys(d.level_table[lid].coords || []);
    for (let k = 0; k < d_polys.length; k++)
      water_cuts.push(d_polys[k]);
  }

  //8. Proglacial Lakes (Lake Agassiz-Ojibway)
  let pg_keys = Object.keys(st.dyn_data.proglacial || {});
  for (let pi = 0; pi < pg_keys.length; pi++) {
    let pg = st.dyn_data.proglacial[pg_keys[pi]];
    let lid = pg.year_to_level_id ? pg.year_to_level_id[y] : undefined;
    if (lid === undefined) continue;
    let p_polys = indexPolys(pg.level_table[lid].coords || []);
    for (let k = 0; k < p_polys.length; k++)
      water_cuts.push(p_polys[k]);
  }

  //9. Dynamic Lagoons (Garabogazköl)
  let lag_specs = st.hcfg.lagoon_basins || [];
  if (lag_specs.length > 0 && st.garabogaz_polys.length > 0) {
    let mult = evalCurve(lag_specs[0].level_curve, y);
    if (mult >= 0.35) {
      for (let k = 0; k < st.garabogaz_polys.length; k++)
        water_cuts.push(st.garabogaz_polys[k]);
    }
  }

  //10. Dated GDW v1.0 Reservoirs (zero pre-dam ghosts!)
  let suppressed_boxes = [];
  for (let ei = 0; ei < st.extra_lakes.length; ei++) {
    let ex_start = st.extra_lakes[ei].props.start_year;
    if (y < ex_start && st.extra_lakes[ei].props.bbox)
      suppressed_boxes.push(st.extra_lakes[ei].props.bbox);
  }
  for (let ri = 0; ri < st.gdw_reservoirs.length; ri++) {
    let res = st.gdw_reservoirs[ri];
    if (y < Number(res.props.impound_year)) continue;
    if (suppressed_boxes.length > 0 && res.props.centroid) {
      let cx = res.props.centroid[0];
      let cy = res.props.centroid[1];
      let skip = false;
      for (let bi = 0; bi < suppressed_boxes.length; bi++) {
        let sb = suppressed_boxes[bi];
        if (cy >= sb.lat_min && cy <= sb.lat_max && cx >= sb.lon_min && cx <= sb.lon_max) {
          skip = true;
          break;
        }
      }
      if (skip) continue;
    }
    water_cuts.push(res);
  }

  //11. Extra Timed Lakes (Toshka 1998, Nasser residuals 1964, Aydar 1969, Salton Sea 1905)
  for (let ei = 0; ei < st.extra_lakes.length; ei++) {
    let ex = st.extra_lakes[ei];
    if (y >= Number(ex.props.start_year))
      water_cuts.push(ex);
  }

  //12. Glaciation (2025 Natural Earth + Antarctic Shelves, plus paleo GLAC-1D / topographic caps for y < 1950)
  let glacier_polys = st.modern_ice.slice();
  if (is_paleo) {
    let ice_path = path.join(st.paleo_dir, `f_ice_${y}.f32`);
    if (fs.existsSync(ice_path)) {
      let f_ice_t = GeoGridUtils.readFloat32Bin(ice_path);
      let f_ice_25 = st.f_ice_2025;
      let add_field = new Float32Array(TOTAL_5M);
      let raw_add_mask = new Uint8Array(TOTAL_5M);
      let ret_field = new Float32Array(TOTAL_5M);
      let has_add = false;
      let has_ret = false;

      for (let i = 0; i < TOTAL_5M; i++) {
        let vt = f_ice_t[i];
        let v25 = f_ice_25[i];
        if (vt > 0.05 && vt > v25 + 0.05) {
          add_field[i] = vt;
          raw_add_mask[i] = 1;
          has_add = true;
        } else if (v25 - vt > 0.05 && v25 > 0.05) {
          ret_field[i] = v25 - vt;
          has_ret = true;
        }
      }

      if (has_add) {
        //1-cell overlap collar into existing modern ice so paleo advance merges cleanly
        for (let r = 1; r < HEIGHT_5M - 1; r++) {
          let row_off = r*WIDTH_5M;
          for (let c = 1; c < WIDTH_5M - 1; c++) {
            let i = row_off + c;
            if (add_field[i] > 0.0 || f_ice_t[i] < 0.45) continue;
            if (
              raw_add_mask[i - 1] ||
              raw_add_mask[i + 1] ||
              raw_add_mask[i - WIDTH_5M] ||
              raw_add_mask[i + WIDTH_5M]
            )
              add_field[i] = f_ice_t[i];
          }
        }

        let add_polys = extractGlobalFieldPolys(geos, add_field, 0.5, {
          chaikin_passes: 1,
          min_area_km2: 2.0,
          min_hole_area_km2: 2.0,
          simplify_deg: 0.014,
        });
        if (add_polys.length > 0)
          glacier_polys = unionPolysByBbox(geos, glacier_polys, add_polys, { min_area_km2: 2.0, min_hole_area_km2: 2.0 });
      }

      if (has_ret) {
        let ret_polys = extractGlobalFieldPolys(geos, ret_field, 0.5, {
          chaikin_passes: 1,
          min_area_km2: 2.0,
          min_hole_area_km2: 2.0,
          simplify_deg: 0.014,
        });
        if (ret_polys.length > 0)
          glacier_polys = subtractPolysByBbox(geos, glacier_polys, ret_polys, { min_area_km2: 2.0, min_hole_area_km2: 2.0 });
      }
    }
  }

  //13. Apply batched water cuts and glaciers in one pass so (Land \ WaterCuts) \ Glaciers stays strictly disjoint
  let final_cuts = water_cuts.concat(glacier_polys);
  if (final_cuts.length > 0)
    land_polys = subtractPolysByBbox(geos, land_polys, final_cuts, { min_area_km2: 2.0, min_hole_area_km2: 2.0 });

  let final_land = land_polys.map((arg0_p) => densifyAntimeridianEdges(arg0_p.coords));
  let final_glacier = glacier_polys.map((arg0_p) => densifyAntimeridianEdges(arg0_p.coords));

  let fc = {
    features: [
      {
        geometry: { coordinates: final_land, type: "MultiPolygon" },
        id: `land_${y}`,
        properties: { name: "Land (Ice-free)", phase: "land", year: y },
        type: "Feature",
      },
      {
        geometry: { coordinates: final_glacier, type: "MultiPolygon" },
        id: `glacier_${y}`,
        properties: { name: "Glaciated / Ice Shelf", phase: "glacier", year: y },
        type: "Feature",
      },
    ],
    type: "FeatureCollection",
  };

  let out_path = path.join(st.vectors_dir, `land_surface_${y}.geojson.gz`);
  let gz_buf = zlib.gzipSync(Buffer.from(JSON.stringify(fc), "utf8"), { level: 6 });
  fs.writeFileSync(out_path, gz_buf);

  //Return statement
  return {
    glacier_polys: final_glacier.length,
    gz_kb: Math.round(gz_buf.length/1024),
    land_polys: final_land.length,
    year: y,
  };
}


parentPort.on("message", async (arg0_msg) => {
  let msg = arg0_msg;
  try {
    if (msg.type === "dissolve_osm_macro_tile") {
      let res = await handleDissolveOsmMacroTile(msg);
      parentPort.postMessage({ id: msg.id, ...res });
    } else if (msg.type === "subtract_lakes_chunk") {
      let res = await handleSubtractLakesChunk(msg);
      parentPort.postMessage({ id: msg.id, ...res });
    } else if (msg.type === "init_compose") {
      let res = await handleInitCompose(msg);
      parentPort.postMessage({ id: msg.id, ...res });
    } else if (msg.type === "compose_year") {
      let res = composeYearVector(msg.year);
      parentPort.postMessage({ id: msg.id, ok: true, ...res });
    } else {
      parentPort.postMessage({ error: `Unknown message type: ${msg.type}`, id: msg.id, ok: false });
    }
  } catch (arg0_err) {
    parentPort.postMessage({
      error: arg0_err && arg0_err.stack ? arg0_err.stack : String(arg0_err),
      id: msg.id,
      ok: false,
    });
  }
});
