"use strict";

let fs = require("node:fs");
let os = require("node:os");
let path = require("node:path");
let { Worker } = require("node:worker_threads");
let zlib = require("node:zlib");

let shapefile = require("shapefile");

let BasinContourEngine = require("../../core/BasinContourEngine");
let GeoGridUtils = require("../../core/GeoGridUtils");
let VectorGeoEngine = require("../../core/VectorGeoEngine");
let hc = require("../../core/hollinger_core.js");
let D_BuildDynamicOverlays = require("./D_build_dynamic_overlays");

let WIDTH_5M = 4320;
let HEIGHT_5M = 2160;
let TOTAL_5M = WIDTH_5M*HEIGHT_5M;

/**
 * Writes a JSON object gzipped to disk.
 *
 * @param {string} arg0_path
 * @param {any} arg1_obj
 */
function writeJsonGz (arg0_path, arg1_obj) {
  //Convert from parameters
  let file_path = arg0_path;
  let obj = arg1_obj;

  //Function body
  fs.mkdirSync(path.dirname(file_path), { recursive: true });
  let gz = zlib.gzipSync(Buffer.from(JSON.stringify(obj), "utf8"), { level: 6 });
  fs.writeFileSync(file_path, gz);
}


/**
 * Reads a gzipped JSON file from disk.
 *
 * @param {string} arg0_path
 *
 * @returns {any}
 */
function readJsonGz (arg0_path) {
  //Return statement
  return JSON.parse(zlib.gunzipSync(fs.readFileSync(arg0_path)).toString("utf8"));
}


/**
 * Runs a batch of tasks on a pool of worker_threads running `e2_vector_worker.js`.
 *
 * @param {string} arg0_worker_path
 * @param {number} arg1_num_workers
 * @param {Array<Object>} arg2_tasks
 * @param {Function} [arg3_on_done]
 *
 * @returns {Promise<Array<Object>>}
 */
async function runWorkerPool (arg0_worker_path, arg1_num_workers, arg2_tasks, arg3_on_done) {
  //Convert from parameters
  let worker_path = arg0_worker_path;
  let num_workers = Math.max(1, Math.min(arg1_num_workers, arg2_tasks.length || 1));
  let tasks = arg2_tasks;
  let on_done = arg3_on_done;

  //Guard clauses
  if (tasks.length === 0)
    return [];

  //Declare local instance variables
  let next_idx = 0;
  let results = new Array(tasks.length);

  //Function body
  let runOne = () => {
    return new Promise((resolve, reject) => {
      let w = new Worker(worker_path);
      let active_idx = -1;

      let dispatchNext = () => {
        if (next_idx >= tasks.length) {
          w.terminate().then(resolve, resolve);
          return;
        }
        active_idx = next_idx++;
        let t = tasks[active_idx];
        w.postMessage({ ...t, id: active_idx });
      };

      w.on("message", (arg0_msg) => {
        if (!arg0_msg.ok) {
          w.terminate().finally(() => reject(new Error(arg0_msg.error || "Worker error")));
          return;
        }
        results[arg0_msg.id] = arg0_msg;
        if (on_done) on_done(arg0_msg, active_idx);
        dispatchNext();
      });

      w.on("error", (arg0_err) => {
        w.terminate().finally(() => reject(arg0_err));
      });

      dispatchNext();
    });
  };

  let workers = [];
  for (let i = 0; i < num_workers; i++)
    workers.push(runOne());

  await Promise.all(workers);

  //Return statement
  return results;
}


/**
 * Converts a raw GeoJSON Polygon/MultiPolygon into an array of Polygon coordinate rings.
 *
 * @param {Object} arg0_geom
 *
 * @returns {Array<Array<Array<[number, number]>>>}
 */
function geomToPolyArray (arg0_geom) {
  //Convert from parameters
  let geom = arg0_geom;

  //Guard clauses
  if (!geom || !geom.coordinates)
    return [];
  if (geom.type === "Polygon")
    return [geom.coordinates];
  if (geom.type === "MultiPolygon")
    return geom.coordinates;

  //Return statement
  return [];
}


/**
 * Wraps an array of Polygon coordinate arrays (`Array<PolyCoords>`) into a FeatureCollection
 * where each Polygon is its own Feature for fast spatial-bbox indexing.
 *
 * @param {Array<Array<Array<[number, number]>>>} arg0_polys
 * @param {string} arg1_prefix
 * @param {Object} [arg2_props]
 *
 * @returns {Object}
 */
function polysToFeatureCollection (arg0_polys, arg1_prefix, arg2_props) {
  //Convert from parameters
  let polys = arg0_polys || [];
  let prefix = arg1_prefix || "poly";
  let extra_props = arg2_props ? arg2_props : {};

  //Return statement
  return {
    features: polys.map((arg0_p, arg1_i) => ({
      geometry: { coordinates: arg0_p, type: "Polygon" },
      id: `${prefix}_${arg1_i}`,
      properties: { ...extra_props },
      type: "Feature",
    })),
    type: "FeatureCollection",
  };
}


/**
 * Stage A.1: Builds dissolved, seam-free `osm_land_base.geojson.gz` from OSM `land_polygons.shp`.
 *
 * @param {Object} arg0_geos
 * @param {Object} arg1_paths
 * @param {string} arg2_vec_cache_dir
 * @param {number} arg3_num_workers
 * @param {boolean} arg4_force
 *
 * @returns {Promise<Array<Array<Array<[number, number]>>>>}
 */
async function buildOsmLandBase (arg0_geos, arg1_paths, arg2_vec_cache_dir, arg3_num_workers, arg4_force) {
  //Convert from parameters
  let geos = arg0_geos;
  let paths = arg1_paths;
  let vec_cache_dir = arg2_vec_cache_dir;
  let num_workers = arg3_num_workers;
  let force = arg4_force;

  //Declare local instance variables
  let out_path = path.join(vec_cache_dir, "osm_land_base.geojson.gz");
  if (!force && fs.existsSync(out_path)) {
    console.log("[E2_base] Cached: osm_land_base.geojson.gz");
    let gj = readJsonGz(out_path);
    return gj.features.map((arg0_f) => arg0_f.geometry.coordinates);
  }

  let shp_path = path.join(paths.raw_dir, "osm_land_polygons", "land-polygons-split-4326", "land_polygons.shp");
  let worker_path = path.join(__dirname, "e2_vector_worker.js");
  let t0 = Date.now();
  let interior_islands = [];
  let macro_tiles = new Map();
  let eps = 0.002;
  let total_read = 0;

  console.log("[E2_base] Streaming OSM land_polygons.shp ...");
  let source = await shapefile.open(shp_path);

  for (;;) {
    let r = await source.read();
    if (r.done) break;
    total_read++;

    let geom = r.value && r.value.geometry;
    let mp = geomToPolyArray(geom);
    if (mp.length === 0) continue;

    let ext = mp[0][0];
    if (!ext || ext.length < 4) continue;
    let b = VectorGeoEngine.bboxOfCoords(mp, true);

    let touches_1deg = (
      Math.abs(b[0] - Math.round(b[0])) < eps ||
      Math.abs(b[2] - Math.round(b[2])) < eps ||
      Math.abs(b[1] - Math.round(b[1])) < eps ||
      Math.abs(b[3] - Math.round(b[3])) < eps
    );

    if (!touches_1deg) {
      let area = VectorGeoEngine.approxRingAreaKm2(ext);
      if (area < 3.0) continue;
      let ptr = VectorGeoEngine.multiPolyCoordsToGeos(geos, mp);
      if (!ptr) continue;
      let simp = VectorGeoEngine.simplifyPreserveTopology(geos, ptr, 0.008);
      geos.GEOSGeom_destroy(ptr);
      if (!simp) continue;
      let out = VectorGeoEngine.geosToMultiPolyCoords(geos, simp, {
        decimals: 4,
        min_area_km2: 3.0,
        min_hole_area_km2: 2.0,
      });
      geos.GEOSGeom_destroy(simp);
      for (let i = 0; i < out.length; i++)
        interior_islands.push(out[i]);
    } else {
      let mx = 0.5*(b[0] + b[2]);
      let my = 0.5*(b[1] + b[3]);
      let tx = Math.floor(mx/10.0)*10;
      let ty = Math.floor(my/10.0)*10;
      let key = `${tx}_${ty}`;
      let arr = macro_tiles.get(key);
      if (!arr) {
        arr = [];
        macro_tiles.set(key, arr);
      }
      arr.push(mp);
    }
  }

  console.log(`[E2_base] Read ${total_read} OSM polygons in ${((Date.now() - t0)/1000).toFixed(1)}s (${interior_islands.length} interior islands >=3 km2, ${macro_tiles.size} 10x10 macro-tiles).`);

  //Dissolve each 10x10 macro-tile in parallel
  let tasks = [];
  for (let [key, polys] of macro_tiles.entries())
    tasks.push({ key: key, polys: polys, type: "dissolve_osm_macro_tile" });

  //Sort largest tiles first so worker pool balances cleanly
  tasks.sort((arg0_a, arg1_b) => arg1_b.polys.length - arg0_a.polys.length);

  let completed = 0;
  let tile_results = await runWorkerPool(worker_path, num_workers, tasks, () => {
    completed++;
    if (completed % 40 === 0 || completed === tasks.length)
      console.log(`[E2_base]   Dissolved ${completed}/${tasks.length} 10x10 OSM macro-tiles (${((Date.now() - t0)/1000).toFixed(1)}s)`);
  });

  //Separate interior tile polygons from 10-degree boundary-touching polygons
  let boundary_ptrs = [];
  let final_polys = interior_islands.slice();
  let eps10 = 0.005;

  for (let ti = 0; ti < tile_results.length; ti++) {
    let polys = tile_results[ti].polys || [];
    for (let pi = 0; pi < polys.length; pi++) {
      let poly = polys[pi];
      let b = VectorGeoEngine.bboxOfCoords(poly, false);
      let touches_10deg = (
        Math.abs(b[0] - Math.round(b[0]/10.0)*10.0) < eps10 ||
        Math.abs(b[2] - Math.round(b[2]/10.0)*10.0) < eps10 ||
        Math.abs(b[1] - Math.round(b[1]/10.0)*10.0) < eps10 ||
        Math.abs(b[3] - Math.round(b[3]/10.0)*10.0) < eps10
      );

      if (touches_10deg) {
        let p_ptr = VectorGeoEngine.polyCoordsToGeos(geos, poly);
        if (p_ptr) boundary_ptrs.push(p_ptr);
      } else {
        if (VectorGeoEngine.approxRingAreaKm2(poly[0]) < 3.0) continue;
        let p_ptr = VectorGeoEngine.polyCoordsToGeos(geos, poly);
        if (!p_ptr) continue;
        let simp_i = VectorGeoEngine.simplifyPreserveTopology(geos, p_ptr, 0.008);
        geos.GEOSGeom_destroy(p_ptr);
        if (!simp_i) continue;
        let cleaned = VectorGeoEngine.geosToMultiPolyCoords(geos, simp_i, {
          decimals: 4,
          min_area_km2: 3.0,
          min_hole_area_km2: 2.0,
        });
        geos.GEOSGeom_destroy(simp_i);
        for (let ci = 0; ci < cleaned.length; ci++)
          final_polys.push(cleaned[ci]);
      }
    }
  }

  console.log(`[E2_base] Global merge of ${boundary_ptrs.length} 10-degree boundary polygons ...`);
  if (boundary_ptrs.length > 0) {
    let global_u = VectorGeoEngine.treeUnionPtrs(geos, boundary_ptrs, 16);
    for (let i = 0; i < boundary_ptrs.length; i++)
      geos.GEOSGeom_destroy(boundary_ptrs[i]);

    if (global_u) {
      let simp_g = VectorGeoEngine.simplifyPreserveTopology(geos, global_u, 0.008);
      geos.GEOSGeom_destroy(global_u);
      if (simp_g) {
        let merged = VectorGeoEngine.geosToMultiPolyCoords(geos, simp_g, {
          decimals: 4,
          min_area_km2: 3.0,
          min_hole_area_km2: 2.0,
        });
        geos.GEOSGeom_destroy(simp_g);
        for (let i = 0; i < merged.length; i++)
          final_polys.push(merged[i]);
      }
    }
  }

  //Sort largest polygons first for efficient downstream bbox scheduling
  final_polys.sort((arg0_a, arg1_b) => VectorGeoEngine.approxRingAreaKm2(arg1_b[0]) - VectorGeoEngine.approxRingAreaKm2(arg0_a[0]));
  writeJsonGz(out_path, polysToFeatureCollection(final_polys, "osm_land", { source: "OSM" }));
  console.log(`[E2_base] Saved osm_land_base.geojson.gz (${final_polys.length} polygons) in ${((Date.now() - t0)/1000).toFixed(1)}s.`);

  //Return statement
  return final_polys;
}


/**
 * Stage A.2: Builds `gdw_reservoirs_dated.geojson.gz` from GDW v1.0 shapefile.
 *
 * @param {Object} arg0_geos
 * @param {Object} arg1_cfg
 * @param {Object} arg2_paths
 * @param {string} arg3_vec_cache_dir
 * @param {boolean} arg4_force
 *
 * @returns {Promise<Array<Object>>}
 */
async function buildGdwReservoirs (arg0_geos, arg1_cfg, arg2_paths, arg3_vec_cache_dir, arg4_force) {
  //Convert from parameters
  let geos = arg0_geos;
  let cfg = arg1_cfg;
  let paths = arg2_paths;
  let vec_cache_dir = arg3_vec_cache_dir;
  let force = arg4_force;

  //Declare local instance variables
  let out_path = path.join(vec_cache_dir, "gdw_reservoirs_dated.geojson.gz");
  if (!force && fs.existsSync(out_path)) {
    console.log("[E2_base] Cached: gdw_reservoirs_dated.geojson.gz");
    return readJsonGz(out_path).features;
  }

  let shp_path = D_BuildDynamicOverlays.findReservoirShapefile(path.join(paths.raw_dir, "gdw_v10"));
  let dbf_path = shp_path.replace(/\.shp$/i, ".dbf");
  let fallback_year = cfg.hydrography.undated_reservoir_fallback_year;
  let source = await shapefile.open(shp_path, fs.existsSync(dbf_path) ? dbf_path : undefined);
  let features = [];
  let t0 = Date.now();

  console.log("[E2_base] Streaming GDW v1.0 reservoirs ...");

  for (;;) {
    let r = await source.read();
    if (r.done) break;

    let feat = r.value;
    let props = feat.properties ? feat.properties : {};
    let res_name = String(props.RES_NAME || props.DAM_NAME || "");
    let force_keep = /manicouagan|notigi/i.test(res_name);
    let res_type = String(props.RES_TYPE || props.DAM_TYPE || props.TYPE || "").toLowerCase();
    let ctrl_str = String(props.LAKE_CTRL || "").trim().toLowerCase();

    if (!force_keep && (ctrl_str === "yes" || ctrl_str === "maybe" || ctrl_str === "1" || res_type.includes("lake control") || res_type.includes("natural")))
      continue;

    let area_km2 = Number(props.AREA_SKM || props.AREA_POLY || props.AREA_REP || 0);
    if (area_km2 < 10.0 || area_km2 > 10000.0) continue;

    let raw_year = Number(props.YEAR_DAM || props.YEAR || props.YEAR_SRC || -99);
    let impound_year = (raw_year >= 1800 && raw_year <= 2026) ? Math.round(raw_year) : fallback_year;
    let mp = geomToPolyArray(feat.geometry);
    if (mp.length === 0) continue;

    let ptr = VectorGeoEngine.multiPolyCoordsToGeos(geos, mp);
    if (!ptr) continue;
    let simp = VectorGeoEngine.simplifyPreserveTopology(geos, ptr, 0.006);
    geos.GEOSGeom_destroy(ptr);
    if (!simp) continue;

    let out = VectorGeoEngine.geosToMultiPolyCoords(geos, simp, {
      decimals: 4,
      min_area_km2: 5.0,
      min_hole_area_km2: (area_km2 >= 500.0) ? 25.0 : 2.0,
    });
    geos.GEOSGeom_destroy(simp);
    if (out.length === 0) continue;

    let b = VectorGeoEngine.bboxOfCoords(out, true);
    features.push({
      geometry: { coordinates: out, type: "MultiPolygon" },
      id: `gdw_${props.GDW_ID || features.length}`,
      properties: {
        area_km2: area_km2,
        centroid: [0.5*(b[0] + b[2]), 0.5*(b[1] + b[3])],
        impound_year: impound_year,
        name: res_name,
      },
      type: "Feature",
    });
  }

  writeJsonGz(out_path, { features: features, type: "FeatureCollection" });
  console.log(`[E2_base] Saved gdw_reservoirs_dated.geojson.gz (${features.length} reservoirs) in ${((Date.now() - t0)/1000).toFixed(1)}s.`);

  //Return statement
  return features;
}


/**
 * Stage A.3: Builds scrubbed `hydrolakes_static_cleaned.geojson.gz`, `hydrolakes_vos_nl.geojson.gz`,
 * `extra_timed_lakes.geojson.gz`, and `garabogazkol.geojson.gz`.
 *
 * @param {Object} arg0_geos
 * @param {Object} arg1_hcfg
 * @param {Object} arg2_paths
 * @param {Array<Object>} arg3_gdw_features
 * @param {string} arg4_vec_cache_dir
 * @param {boolean} arg5_force
 *
 * @returns {Promise<{ static_lakes: Array<Object> }>}
 */
async function buildHydroLakesCleaned (arg0_geos, arg1_hcfg, arg2_paths, arg3_gdw_features, arg4_vec_cache_dir, arg5_force) {
  //Convert from parameters
  let geos = arg0_geos;
  let hcfg = arg1_hcfg;
  let paths = arg2_paths;
  let gdw_features = arg3_gdw_features;
  let vec_cache_dir = arg4_vec_cache_dir;
  let force = arg5_force;

  //Declare local instance variables
  let static_path = path.join(vec_cache_dir, "hydrolakes_static_cleaned.geojson.gz");
  let vos_nl_path = path.join(vec_cache_dir, "hydrolakes_vos_nl.geojson.gz");
  let extra_path = path.join(vec_cache_dir, "extra_timed_lakes.geojson.gz");
  let garabogaz_path = path.join(vec_cache_dir, "garabogazkol.geojson.gz");

  if (!force && fs.existsSync(static_path) && fs.existsSync(vos_nl_path) && fs.existsSync(extra_path) && fs.existsSync(garabogaz_path)) {
    console.log("[E2_base] Cached: HydroLAKES cleaned archives");
    return { static_lakes: readJsonGz(static_path).features };
  }

  let shp_path = path.join(paths.raw_dir, "hydrolakes_v10", "HydroLAKES_polys_v10_shp", "HydroLAKES_polys_v10.shp");
  let dbf_path = shp_path.replace(/\.shp$/i, ".dbf");
  let source = await shapefile.open(shp_path, fs.existsSync(dbf_path) ? dbf_path : undefined);
  let t0 = Date.now();

  let exclude_boxes = (hcfg.seeded_basins || [])
    .filter((arg0_b) => arg0_b.exclude_from_static_natlakes)
    .map((arg0_b) => arg0_b.exclude_bbox || arg0_b.bbox);
  let extra_specs = hcfg.extra_artificial_water_excludes || [];
  let lagoon_specs = hcfg.lagoon_basins || [];

  let gdw_indexed = gdw_features.map((arg0_f) => ({
    bbox: VectorGeoEngine.bboxOfCoords(arg0_f.geometry.coordinates, true),
    coords: arg0_f.geometry.coordinates,
  }));

  let static_lakes = [];
  let vos_nl_lakes = [];
  let extra_lakes = [];
  let garabogaz_lakes = [];

  let inBox = (arg0_lon, arg1_lat, arg2_box) => (
    arg1_lat >= arg2_box.lat_min && arg1_lat <= arg2_box.lat_max &&
    arg0_lon >= arg2_box.lon_min && arg0_lon <= arg2_box.lon_max
  );

  console.log("[E2_base] Streaming HydroLAKES_polys_v10.shp (Lake_area >= 20 km2, Lake_type != 2) ...");

  for (;;) {
    let r = await source.read();
    if (r.done) break;

    let feat = r.value;
    let props = feat.properties ? feat.properties : {};
    if (Number(props.Lake_type) === 2) continue;
    let area_km2 = Number(props.Lake_area || 0);
    if (area_km2 < 20.0) continue;

    let mp = geomToPolyArray(feat.geometry);
    if (mp.length === 0) continue;

    let b = VectorGeoEngine.bboxOfCoords(mp, true);
    let cx = 0.5*(b[0] + b[2]);
    let cy = 0.5*(b[1] + b[3]);

    //Check seeded dynamic basin exclusions (Caspian, Aral, Chad, Urmia, Great Salt Lake, Poopo, Dead Sea, etc.)
    let is_excluded = false;
    for (let i = 0; i < exclude_boxes.length; i++) {
      if (inBox(cx, cy, exclude_boxes[i])) {
        is_excluded = true;
        break;
      }
    }
    if (is_excluded) continue;

    let ptr = VectorGeoEngine.multiPolyCoordsToGeos(geos, mp);
    if (!ptr) continue;
    let simp = VectorGeoEngine.simplifyPreserveTopology(geos, ptr, 0.006);
    geos.GEOSGeom_destroy(ptr);
    if (!simp) continue;

    //Check GDW reservoir scrub overlap for static lakes
    let matched_extra = null;
    for (let i = 0; i < extra_specs.length; i++) {
      if (inBox(cx, cy, extra_specs[i].bbox)) {
        matched_extra = extra_specs[i];
        break;
      }
    }

    let is_garabogaz = false;
    for (let i = 0; i < lagoon_specs.length; i++) {
      let lb = lagoon_specs[i].bbox;
      if (inBox(cx, cy, lb) && !(cy < 41.25 && cx < 52.90)) {
        is_garabogaz = true;
        break;
      }
    }

    let is_vos_nl = (cy >= 50.6 && cy <= 53.8 && cx >= 3.1 && cx <= 7.4);

    if (!matched_extra && !is_garabogaz && !is_vos_nl) {
      let overlap_gdw = [];
      for (let gi = 0; gi < gdw_indexed.length; gi++) {
        if (VectorGeoEngine.bboxesIntersect(b, gdw_indexed[gi].bbox, 0.001))
          overlap_gdw.push(gdw_indexed[gi]);
      }
      if (overlap_gdw.length > 0) {
        let cut_ptrs = [];
        for (let oi = 0; oi < overlap_gdw.length; oi++) {
          let gp = VectorGeoEngine.multiPolyCoordsToGeos(geos, overlap_gdw[oi].coords);
          if (gp) cut_ptrs.push(gp);
        }
        if (cut_ptrs.length > 0) {
          let cut_u = VectorGeoEngine.treeUnionPtrs(geos, cut_ptrs, 16);
          for (let oi = 0; oi < cut_ptrs.length; oi++)
            geos.GEOSGeom_destroy(cut_ptrs[oi]);
          if (cut_u) {
            let diff = VectorGeoEngine.binaryDifference(geos, simp, cut_u);
            geos.GEOSGeom_destroy(cut_u);
            geos.GEOSGeom_destroy(simp);
            simp = diff;
          }
        }
      }
    }

    if (!simp) continue;
    let out = VectorGeoEngine.geosToMultiPolyCoords(geos, simp, {
      decimals: 4,
      min_area_km2: 5.0,
      min_hole_area_km2: (area_km2 >= 500.0) ? 25.0 : 2.0,
    });
    geos.GEOSGeom_destroy(simp);
    if (out.length === 0) continue;

    let feat_out = {
      geometry: { coordinates: out, type: "MultiPolygon" },
      id: `lake_${props.Hylak_id || static_lakes.length}`,
      properties: {
        area_km2: area_km2,
        name: String(props.Lake_name || ""),
      },
      type: "Feature",
    };

    if (matched_extra) {
      feat_out.properties.bbox = matched_extra.bbox;
      feat_out.properties.extra_id = matched_extra.id;
      feat_out.properties.start_year = matched_extra.start_year;
      extra_lakes.push(feat_out);
    } else if (is_garabogaz) {
      garabogaz_lakes.push(feat_out);
    } else if (is_vos_nl) {
      vos_nl_lakes.push(feat_out);
    } else {
      static_lakes.push(feat_out);
    }
  }

  writeJsonGz(static_path, { features: static_lakes, type: "FeatureCollection" });
  writeJsonGz(vos_nl_path, { features: vos_nl_lakes, type: "FeatureCollection" });
  writeJsonGz(extra_path, { features: extra_lakes, type: "FeatureCollection" });
  writeJsonGz(garabogaz_path, { features: garabogaz_lakes, type: "FeatureCollection" });

  console.log(`[E2_base] Saved HydroLAKES cleaned (${static_lakes.length} static, ${vos_nl_lakes.length} Vos NL, ${extra_lakes.length} extra timed, ${garabogaz_lakes.length} Garabogazkol) in ${((Date.now() - t0)/1000).toFixed(1)}s.`);

  //Return statement
  return { static_lakes: static_lakes };
}


/**
 * Stage A.4: Pre-subtracts `hydrolakes_static_cleaned` from `osm_land_base` once in parallel.
 *
 * @param {Array<Array<Array<[number, number]>>>} arg0_land_polys
 * @param {Array<Object>} arg1_static_lakes
 * @param {string} arg2_vec_cache_dir
 * @param {number} arg3_num_workers
 * @param {boolean} arg4_force
 *
 * @returns {Promise<Array<Array<Array<[number, number]>>>>}
 */
async function buildOsmMinusStaticLakes (arg0_land_polys, arg1_static_lakes, arg2_vec_cache_dir, arg3_num_workers, arg4_force) {
  //Convert from parameters
  let land_polys = arg0_land_polys;
  let static_lakes = arg1_static_lakes;
  let vec_cache_dir = arg2_vec_cache_dir;
  let num_workers = arg3_num_workers;
  let force = arg4_force;

  //Declare local instance variables
  let out_path = path.join(vec_cache_dir, "osm_land_minus_static_lakes.geojson.gz");
  if (!force && fs.existsSync(out_path)) {
    console.log("[E2_base] Cached: osm_land_minus_static_lakes.geojson.gz");
    return readJsonGz(out_path).features.map((arg0_f) => arg0_f.geometry.coordinates);
  }

  let t0 = Date.now();
  let worker_path = path.join(__dirname, "e2_vector_worker.js");
  let lake_entries = [];
  for (let i = 0; i < static_lakes.length; i++) {
    let mp = static_lakes[i].geometry.coordinates;
    for (let pi = 0; pi < mp.length; pi++) {
      lake_entries.push({
        bbox: VectorGeoEngine.bboxOfCoords(mp[pi], false),
        coords: mp[pi],
      });
    }
  }

  let untouched = [];
  let affected = [];

  for (let i = 0; i < land_polys.length; i++) {
    let poly = land_polys[i];
    let bb = VectorGeoEngine.bboxOfCoords(poly, false);
    let hits = [];
    for (let li = 0; li < lake_entries.length; li++) {
      if (VectorGeoEngine.bboxesIntersect(bb, lake_entries[li].bbox, 0.001))
        hits.push(lake_entries[li].coords);
    }
    if (hits.length === 0) {
      untouched.push(poly);
    } else {
      affected.push({ bbox: bb, coords: poly, idx: i, lakes: hits });
    }
  }

  console.log(`[E2_base] Subtracting static lakes from ${affected.length}/${land_polys.length} land polygons across ${num_workers} workers ...`);

  //One task per large/affected polygon or small chunks
  let tasks = [];
  for (let i = 0; i < affected.length; i++) {
    tasks.push({ items: [affected[i]], type: "subtract_lakes_chunk" });
  }
  tasks.sort((arg0_a, arg1_b) => arg1_b.items[0].lakes.length - arg0_a.items[0].lakes.length);

  let results = await runWorkerPool(worker_path, num_workers, tasks);
  let out_polys = untouched.slice();
  for (let i = 0; i < results.length; i++) {
    let res_list = results[i].results || [];
    for (let ri = 0; ri < res_list.length; ri++) {
      let ps = res_list[ri].polys || [];
      for (let pi = 0; pi < ps.length; pi++)
        out_polys.push(ps[pi]);
    }
  }

  out_polys.sort((arg0_a, arg1_b) => VectorGeoEngine.approxRingAreaKm2(arg1_b[0]) - VectorGeoEngine.approxRingAreaKm2(arg0_a[0]));
  writeJsonGz(out_path, polysToFeatureCollection(out_polys, "land_clean", { source: "OSM-HydroLAKES" }));
  console.log(`[E2_base] Saved osm_land_minus_static_lakes.geojson.gz (${out_polys.length} polygons) in ${((Date.now() - t0)/1000).toFixed(1)}s.`);

  //Return statement
  return out_polys;
}


/**
 * Stage A.5: Builds `modern_ice_2025.geojson.gz` from Natural Earth 10m glaciated areas,
 * Antarctic permanent ice shelves, and OSM shelf-front sliver absorption.
 *
 * @param {Object} arg0_geos
 * @param {Object} arg1_paths
 * @param {Array<Array<Array<[number, number]>>>} arg2_osm_land_polys
 * @param {string} arg3_vec_cache_dir
 * @param {boolean} arg4_force
 *
 * @returns {Promise<void>}
 */
async function buildModernIce2025 (arg0_geos, arg1_paths, arg2_osm_land_polys, arg3_vec_cache_dir, arg4_force) {
  //Convert from parameters
  let geos = arg0_geos;
  let paths = arg1_paths;
  let osm_land_polys = arg2_osm_land_polys;
  let vec_cache_dir = arg3_vec_cache_dir;
  let force = arg4_force;

  //Declare local instance variables
  let out_path = path.join(vec_cache_dir, "modern_ice_2025.geojson.gz");
  if (!force && fs.existsSync(out_path)) {
    console.log("[E2_base] Cached: modern_ice_2025.geojson.gz");
    return;
  }

  let t0 = Date.now();
  let gl_shp = path.join(paths.raw_dir, "ne_10m_glaciated_areas", "ne_10m_glaciated_areas.shp");
  let sh_shp = path.join(paths.raw_dir, "ne_10m_antarctic_ice_shelves", "ne_10m_antarctic_ice_shelves_polys.shp");
  let north_ice_ptrs = [];
  let south_ice_ptrs = [];

  let readShpPtrs = async (arg0_shp, arg1_is_shelf) => {
    let s = await shapefile.open(arg0_shp);
    for (;;) {
      let r = await s.read();
      if (r.done) break;
      let mp = geomToPolyArray(r.value && r.value.geometry);
      if (mp.length === 0) continue;
      let b = VectorGeoEngine.bboxOfCoords(mp, true);
      let ptr = VectorGeoEngine.multiPolyCoordsToGeos(geos, mp);
      if (!ptr) continue;
      if (arg1_is_shelf || b[3] <= -60.0) south_ice_ptrs.push(ptr);
      else north_ice_ptrs.push(ptr);
    }
  };

  console.log("[E2_base] Building modern_ice_2025.geojson.gz from Natural Earth 10m + OSM coastlines ...");
  await readShpPtrs(gl_shp, false);
  await readShpPtrs(sh_shp, true);

  let osm_indexed = osm_land_polys.map((arg0_p) => ({
    bbox: VectorGeoEngine.bboxOfCoords(arg0_p, false),
    coords: arg0_p,
  }));
  let osm_ptr_cache = new Array(osm_indexed.length).fill(0);
  let osm_prep_cache = new Array(osm_indexed.length).fill(0);

  let getOsmEntry = (arg0_oi) => {
    let oi = arg0_oi;
    if (osm_ptr_cache[oi] === 0) {
      let op = VectorGeoEngine.polyCoordsToGeos(geos, osm_indexed[oi].coords);
      if (!op) {
        osm_ptr_cache[oi] = -1;
        osm_prep_cache[oi] = -1;
      } else {
        osm_ptr_cache[oi] = op;
        osm_prep_cache[oi] = geos.GEOSPrepare(op) || -1;
      }
    }
    return {
      prep: (osm_prep_cache[oi] > 0) ? osm_prep_cache[oi] : 0,
      ptr: (osm_ptr_cache[oi] > 0) ? osm_ptr_cache[oi] : 0,
    };
  };

  let clipped_north = [];
  let all_ice_ptrs = [];

  try {
    //Clip Northern/Alpine glaciers to crisp OSM land coastlines so Greenland fjords match perfectly
    for (let ni = 0; ni < north_ice_ptrs.length; ni++) {
      let g_ptr = north_ice_ptrs[ni];
      let g_coords = VectorGeoEngine.geosToMultiPolyCoords(geos, g_ptr, { decimals: 5 });
      if (g_coords.length === 0) continue;
      let gb = VectorGeoEngine.bboxOfCoords(g_coords, true);

      let inside_continent = false;
      let hits = [];
      for (let oi = 0; oi < osm_indexed.length; oi++) {
        if (!VectorGeoEngine.bboxesIntersect(gb, osm_indexed[oi].bbox, 0.001))
          continue;
        let ent = getOsmEntry(oi);
        if (!ent.ptr) continue;
        if (ent.prep && geos.GEOSPreparedContains(ent.prep, g_ptr) === 1) {
          inside_continent = true;
          break;
        }
        if (ent.prep && geos.GEOSPreparedIntersects(ent.prep, g_ptr) !== 1)
          continue;
        let clipped_osm = VectorGeoEngine.clipByRect(
          geos,
          ent.ptr,
          gb[0] - 0.05,
          gb[1] - 0.05,
          gb[2] + 0.05,
          gb[3] + 0.05
        );
        if (clipped_osm) hits.push(clipped_osm);
      }

      if (inside_continent) {
        for (let oi = 0; oi < hits.length; oi++) geos.GEOSGeom_destroy(hits[oi]);
        clipped_north.push(geos.GEOSGeom_clone(g_ptr));
      } else if (hits.length > 0) {
        let ou = VectorGeoEngine.treeUnionPtrs(geos, hits, 16);
        for (let oi = 0; oi < hits.length; oi++) geos.GEOSGeom_destroy(hits[oi]);
        if (ou) {
          let inter = VectorGeoEngine.binaryIntersection(geos, g_ptr, ou);
          geos.GEOSGeom_destroy(ou);
          if (inter) clipped_north.push(inter);
        }
      }
    }
    for (let i = 0; i < north_ice_ptrs.length; i++)
      geos.GEOSGeom_destroy(north_ice_ptrs[i]);
    north_ice_ptrs = [];

    //Absorb Antarctic floating ice-shelf slivers in OSM (south of -62S where ETOPO bed < 0 / f_etopo < 0.50 & f_ice > 0.01)
    let f_etopo = GeoGridUtils.readFloat32Bin(path.join(paths.intermediate_dir, "f_etopo_land_2025.f32"));
    let f_ice_25 = GeoGridUtils.readFloat32Bin(path.join(paths.intermediate_dir, "f_ice_2025.f32"));
    let ant_shelf_field = new Float32Array(TOTAL_5M);
    for (let y = 0; y < HEIGHT_5M; y++) {
      let lat = 90.0 - (y + 0.5)*(180.0/HEIGHT_5M);
      if (lat > -62.0) continue;
      let row_off = y*WIDTH_5M;
      for (let x = 0; x < WIDTH_5M; x++) {
        let idx = row_off + x;
        if (f_etopo[idx] < 0.50 && f_ice_25[idx] > 0.01)
          ant_shelf_field[idx] = 1.0;
      }
    }
    let ant_shelf_mask_ptr = VectorGeoEngine.extractContoursToGeos(
      geos,
      ant_shelf_field,
      WIDTH_5M,
      HEIGHT_5M,
      { lat_max: 90.0, lat_min: -90.0, lon_max: 180.0, lon_min: -180.0 },
      0.5,
      { chaikin_passes: 0, min_area_km2: 0.0, min_hole_area_km2: 0.0, simplify_deg: 0.0 }
    );
    if (ant_shelf_mask_ptr) {
      for (let oi = 0; oi < osm_indexed.length; oi++) {
        if (osm_indexed[oi].bbox[1] > -62.0) continue;
        let ent = getOsmEntry(oi);
        if (!ent.ptr) continue;
        let sliver = VectorGeoEngine.binaryIntersection(geos, ent.ptr, ant_shelf_mask_ptr);
        if (sliver) south_ice_ptrs.push(sliver);
      }
      geos.GEOSGeom_destroy(ant_shelf_mask_ptr);
    }

    all_ice_ptrs = clipped_north.concat(south_ice_ptrs);
  } finally {
    for (let oi = 0; oi < osm_prep_cache.length; oi++)
      if (osm_prep_cache[oi] > 0) geos.GEOSPreparedGeom_destroy(osm_prep_cache[oi]);
    for (let oi = 0; oi < osm_ptr_cache.length; oi++)
      if (osm_ptr_cache[oi] > 0) geos.GEOSGeom_destroy(osm_ptr_cache[oi]);
  }
  let merged_ice = VectorGeoEngine.treeUnionPtrs(geos, all_ice_ptrs, 24);
  for (let i = 0; i < all_ice_ptrs.length; i++)
    geos.GEOSGeom_destroy(all_ice_ptrs[i]);

  let final_polys = [];
  if (merged_ice) {
    let simp = VectorGeoEngine.simplifyPreserveTopology(geos, merged_ice, 0.007);
    geos.GEOSGeom_destroy(merged_ice);
    if (simp) {
      final_polys = VectorGeoEngine.geosToMultiPolyCoords(geos, simp, {
        decimals: 4,
        min_area_km2: 2.0,
        min_hole_area_km2: 2.0,
      });
      geos.GEOSGeom_destroy(simp);
    }
  }

  writeJsonGz(out_path, polysToFeatureCollection(final_polys, "ice_2025", { phase: "glacier" }));
  console.log(`[E2_base] Saved modern_ice_2025.geojson.gz (${final_polys.length} polygons) in ${((Date.now() - t0)/1000).toFixed(1)}s.`);
}


/**
 * Stage A.6: Builds `vos_netherlands_epochs.geojson.gz` & `curated_reclamation.geojson.gz`.
 *
 * @param {Object} arg0_geos
 * @param {Object} arg1_hcfg
 * @param {Object} arg2_paths
 * @param {Array<Array<Array<[number, number]>>>} arg3_osm_land_polys
 * @param {string} arg4_vec_cache_dir
 * @param {boolean} arg5_force
 */
function buildVosAndReclamation (arg0_geos, arg1_hcfg, arg2_paths, arg3_osm_land_polys, arg4_vec_cache_dir, arg5_force) {
  //Convert from parameters
  let geos = arg0_geos;
  let hcfg = arg1_hcfg;
  let paths = arg2_paths;
  let osm_land_polys = arg3_osm_land_polys;
  let vec_cache_dir = arg4_vec_cache_dir;
  let force = arg5_force;

  //Declare local instance variables
  let vos_out = path.join(vec_cache_dir, "vos_netherlands_epochs.geojson.gz");
  let rec_out = path.join(vec_cache_dir, "curated_reclamation.geojson.gz");

  if (!force && fs.existsSync(vos_out) && fs.existsSync(rec_out)) {
    console.log("[E2_base] Cached: vos_netherlands_epochs.geojson.gz & curated_reclamation.geojson.gz");
    return;
  }

  let t0 = Date.now();
  let rce_dir = path.join(paths.raw_dir, "rce_netherlands");
  let vos = hcfg.rce_netherlands_vos;
  let water_set = new Set(vos.water_classes.map((arg0_s) => arg0_s.toLowerCase()));
  let early_water_set = new Set((vos.early_holocene_water_classes || vos.water_classes).map((arg0_s) => arg0_s.toLowerCase()));
  let early_max_year = (vos.early_holocene_max_year !== undefined) ? vos.early_holocene_max_year : -2500;
  let outside_set = new Set(vos.outside_classes.map((arg0_s) => arg0_s.toLowerCase()));

  let dissolveFeatureList = (arg0_feats, arg1_tol) => {
    let ptrs = [];
    for (let i = 0; i < arg0_feats.length; i++) {
      let mp = geomToPolyArray(arg0_feats[i].geometry);
      if (mp.length === 0) continue;
      let ptr = VectorGeoEngine.multiPolyCoordsToGeos(geos, mp);
      if (!ptr) continue;
      let simp = VectorGeoEngine.simplifyPreserveTopology(geos, ptr, arg1_tol*0.5);
      geos.GEOSGeom_destroy(ptr);
      if (simp) ptrs.push(simp);
    }
    if (ptrs.length === 0) return [];
    let uni = VectorGeoEngine.treeUnionPtrs(geos, ptrs, 24);
    for (let i = 0; i < ptrs.length; i++) geos.GEOSGeom_destroy(ptrs[i]);
    if (!uni) return [];
    let simp_u = VectorGeoEngine.simplifyPreserveTopology(geos, uni, arg1_tol);
    geos.GEOSGeom_destroy(uni);
    if (!simp_u) return [];
    let coords = VectorGeoEngine.geosToMultiPolyCoords(geos, simp_u, {
      decimals: 4,
      min_area_km2: 0.5,
      min_hole_area_km2: 0.5,
    });
    geos.GEOSGeom_destroy(simp_u);
    return coords;
  };

  let epoch_list = [];
  let domain_coords = [];
  let haarlemmermeer_coords = [];

  console.log("[E2_base] Dissolving 13 RCE Vos Netherlands GeoJSON epochs ...");
  for (let i = 0; i < vos.epochs.length; i++) {
    let ep = vos.epochs[i];
    let fp = path.join(rce_dir, `vos_${ep.year}.geojson`);
    let gj = JSON.parse(fs.readFileSync(fp, "utf8"));
    let active_water = (ep.year <= early_max_year) ? early_water_set : water_set;
    let land_feats = [];
    let dom_feats = [];

    for (let fi = 0; fi < gj.features.length; fi++) {
      let f = gj.features[fi];
      let leg = String(f.properties?.legenda || "").trim().toLowerCase();
      if (outside_set.has(leg)) continue;
      if (ep.year === 2000) dom_feats.push(f);
      if (!active_water.has(leg)) land_feats.push(f);

      if (ep.year === 1850 && leg === "droogmakerij") {
        let area_m2 = Number(f.properties?.shape_area || 0);
        let mp = geomToPolyArray(f.geometry);
        if (area_m2 >= 150e6 && mp.length > 0) {
          let b = VectorGeoEngine.bboxOfCoords(mp, true);
          let cx = 0.5*(b[0] + b[2]);
          let cy = 0.5*(b[1] + b[3]);
          if (cy >= 52.18 && cy <= 52.42 && cx >= 4.50 && cx <= 4.90)
            haarlemmermeer_coords = dissolveFeatureList([f], 0.003);
        }
      }
    }

    if (ep.year === 2000)
      domain_coords = dissolveFeatureList(dom_feats, 0.004);
    let land_coords = dissolveFeatureList(land_feats, 0.004);
    epoch_list.push({ land_coords: land_coords, year: ep.year });
    console.log(`[E2_base]   Vos ${ep.year}: ${land_coords.length} land polygons`);
  }

  //Clip domain_coords against osm_land_base for early Holocene (< -5800) protection
  let modern_nl_land_coords = [];
  if (domain_coords.length > 0) {
    let dom_ptr = VectorGeoEngine.multiPolyCoordsToGeos(geos, domain_coords);
    let dom_bbox = VectorGeoEngine.bboxOfCoords(domain_coords, true);
    let hits = [];
    for (let i = 0; i < osm_land_polys.length; i++) {
      if (VectorGeoEngine.bboxesIntersect(dom_bbox, VectorGeoEngine.bboxOfCoords(osm_land_polys[i], false), 0.01)) {
        let p = VectorGeoEngine.polyCoordsToGeos(geos, osm_land_polys[i]);
        if (p) hits.push(p);
      }
    }
    if (dom_ptr && hits.length > 0) {
      let ou = VectorGeoEngine.treeUnionPtrs(geos, hits, 16);
      for (let i = 0; i < hits.length; i++) geos.GEOSGeom_destroy(hits[i]);
      if (ou) {
        let inter = VectorGeoEngine.binaryIntersection(geos, dom_ptr, ou);
        geos.GEOSGeom_destroy(ou);
        if (inter) {
          modern_nl_land_coords = VectorGeoEngine.geosToMultiPolyCoords(geos, inter, { decimals: 4, min_area_km2: 0.5 });
          geos.GEOSGeom_destroy(inter);
        }
      }
    } else {
      for (let i = 0; i < hits.length; i++) geos.GEOSGeom_destroy(hits[i]);
    }
    if (dom_ptr) geos.GEOSGeom_destroy(dom_ptr);
  }

  //Extract Dutch modern polders + non-NL curated reclamation
  let rec_reg = GeoGridUtils.loadConfig("reclamation_registry.json5");
  let rec_gj = JSON.parse(fs.readFileSync(path.join(paths.curated_dir, "reclamation_polygons.geojson"), "utf8"));
  let rec_map = {};
  for (let i = 0; i < rec_gj.features.length; i++)
    rec_map[rec_gj.features[i].properties.id] = rec_gj.features[i].geometry;

  let modern_polders = [];
  let non_nl_events = [];
  let modern_nl_ids = new Set(["nl_wieringermeer", "nl_noordoostpolder", "nl_flevoland_east", "nl_flevoland_south", "nl_maasvlakte_1_2"]);

  for (let i = 0; i < rec_reg.events.length; i++) {
    let ev = rec_reg.events[i];
    let geom = rec_map[ev.id];
    if (!geom) continue;
    let mp = geomToPolyArray(geom);
    if (mp.length === 0) continue;
    let b = VectorGeoEngine.bboxOfCoords(mp, true);

    if (ev.id.startsWith("nl_")) {
      if (modern_nl_ids.has(ev.id)) {
        modern_polders.push({
          coords: mp,
          end_year: ev.end_year,
          id: ev.id,
          start_year: ev.start_year,
        });
      }
      continue;
    }

    non_nl_events.push({
      action: ev.action,
      centroid: [0.5*(b[0] + b[2]), 0.5*(b[1] + b[3])],
      coords: mp,
      end_year: ev.end_year,
      id: ev.id,
      name: ev.name,
      start_year: ev.start_year,
    });
  }

  writeJsonGz(vos_out, {
    domain_coords: domain_coords,
    epochs: epoch_list,
    haarlemmermeer_coords: haarlemmermeer_coords,
    modern_nl_land_coords: modern_nl_land_coords,
    modern_polders: modern_polders,
  });
  writeJsonGz(rec_out, { events: non_nl_events });

  console.log(`[E2_base] Saved vos_netherlands_epochs.geojson.gz & curated_reclamation.geojson.gz (${non_nl_events.length} global events) in ${((Date.now() - t0)/1000).toFixed(1)}s.`);
}


/**
 * Stage A.7: Builds `dynamic_30s_basins_vectors.geojson.gz` from native 30" DEM contours.
 *
 * @param {Object} arg0_geos
 * @param {Object} arg1_cfg
 * @param {Object} arg2_hcfg
 * @param {Object} arg3_paths
 * @param {Array<number>} arg4_years
 * @param {string} arg5_vec_cache_dir
 * @param {boolean} arg6_force
 */
function buildDynamic30sBasinVectors (arg0_geos, arg1_cfg, arg2_hcfg, arg3_paths, arg4_years, arg5_vec_cache_dir, arg6_force) {
  //Convert from parameters
  let geos = arg0_geos;
  let cfg = arg1_cfg;
  let hcfg = arg2_hcfg;
  let paths = arg3_paths;
  let all_years = arg4_years;
  let vec_cache_dir = arg5_vec_cache_dir;
  let force = arg6_force;

  //Declare local instance variables
  let out_path = path.join(vec_cache_dir, "dynamic_30s_basins_vectors.geojson.gz");
  if (!force && fs.existsSync(out_path)) {
    console.log("[E2_base] Cached: dynamic_30s_basins_vectors.geojson.gz");
    return;
  }

  let t0 = Date.now();
  console.log("[E2_base] Extracting native 30\" DEM vector contours for dynamic basins, deltas & Lake Agassiz ...");
  let engine = new BasinContourEngine(paths.intermediate_dir);

  let maskToCoords = (arg0_mask, arg1_w, arg2_h, arg3_bbox, arg4_simplify) => {
    let ptr = VectorGeoEngine.extractContoursToGeos(geos, arg0_mask, arg1_w, arg2_h, arg3_bbox, 0.5, {
      chaikin_passes: 1,
      min_area_km2: 2.0,
      min_hole_area_km2: 2.0,
      simplify_deg: (arg4_simplify !== undefined) ? arg4_simplify : 0.006,
    });
    if (!ptr) return [];
    let coords = VectorGeoEngine.geosToMultiPolyCoords(geos, ptr, {
      decimals: 4,
      min_area_km2: 2.0,
      min_hole_area_km2: 2.0,
    });
    geos.GEOSGeom_destroy(ptr);
    return coords;
  };

  let out = {
    black_sea_full_basin_coords: [],
    caspian_full_basin_coords: [],
    deltas: {},
    proglacial: {},
    seeded: {},
  };

  //1. Full modern basin covers for Black Sea (Neoeuxinian) & Caspian Sea
  let bs_cfg = hcfg.seeded_basins.find((arg0_b) => arg0_b.id === "black_sea_neoeuxinian");
  if (bs_cfg) {
    let res = engine.floodSeededContourMask30s(bs_cfg.bbox, bs_cfg.seed, 0.0, { clean_stipples: true });
    out.black_sea_full_basin_coords = maskToCoords(res.mask, res.w, res.h, res.bbox, 0.006);
  }
  let casp_cfg = hcfg.seeded_basins.find((arg0_b) => arg0_b.id === "caspian_sea");
  if (casp_cfg) {
    let res = engine.floodSeededContourMask30s(casp_cfg.bbox, casp_cfg.seed, -15.0, { clean_stipples: true });
    out.caspian_full_basin_coords = maskToCoords(res.mask, res.w, res.h, res.bbox, 0.006);
  }

  //2. Seeded basins
  for (let i = 0; i < hcfg.seeded_basins.length; i++) {
    let b = hcfg.seeded_basins[i];
    let level_cache = new Map();
    let level_table = [];
    let use_substep = Boolean(b.smooth_substep);
    let year_to_level_id = {};

    for (let yi = 0; yi < all_years.length; yi++) {
      let y = all_years[yi];
      if (b.active_max_year !== undefined && y > b.active_max_year) continue;
      if (b.active_min_year !== undefined && y < b.active_min_year) continue;

      let z_raw = BasinContourEngine.evalCurve(b.level_curve_m, y);
      let z_q = use_substep ? (Math.round(z_raw*10.0)/10.0) : (Math.round(z_raw*2.0)/2.0);
      let key = z_q.toFixed(1);

      if (!level_cache.has(key)) {
        let res = engine.floodSeededContourMask30s(b.bbox, b.seed, z_q, {
          clean_stipples: Boolean(b.clean_stipples),
          seed_search_radius: b.seed_search_radius,
          smooth_substep: use_substep,
        });
        let coords = maskToCoords(res.mask, res.w, res.h, res.bbox, 0.006);
        level_cache.set(key, level_table.length);
        level_table.push({ coords: coords, z_m: z_q });
      }
      year_to_level_id[y] = level_cache.get(key);
    }

    out.seeded[b.id] = {
      is_marine_override: Boolean(b.is_marine_override),
      level_table: level_table,
      year_to_level_id: year_to_level_id,
    };
    console.log(`[E2_base]   Seeded ${b.id}: ${level_table.length} contour levels`);
  }

  //3. ETOPO back-stripped deltas (Mesopotamia/Persian Gulf, Nile, Po)
  for (let i = 0; i < hcfg.delta_progradation_basins.length; i++) {
    let d = hcfg.delta_progradation_basins[i];
    let base_res = engine.floodSeededContourMask30s(d.bbox, d.sea_seed, 0.0, { seed_edge_sea: true });
    let base_mask = base_res.mask;
    let w = base_res.w;
    let h = base_res.h;
    let level_cache = new Map();
    let level_table = [];
    let year_to_level_id = {};

    for (let yi = 0; yi < all_years.length; yi++) {
      let y = all_years[yi];
      if (d.min_year !== undefined && y < d.min_year) continue;
      let bs_raw = BasinContourEngine.evalCurve(d.backstrip_curve_m, y);
      if (bs_raw < 0.05) continue;

      let bs_q = Math.round(bs_raw*10.0)/10.0;
      let key = bs_q.toFixed(1);

      if (!level_cache.has(key)) {
        let fl_res = engine.floodSeededContourMask30s(d.bbox, d.sea_seed, bs_q, {
          clean_stipples: Boolean(d.clean_stipples),
          seed_edge_sea: true,
          smooth_substep: true,
        });
        let fl_mask = fl_res.mask;
        let new_mask = new Uint8Array(w*h);
        for (let k = 0; k < w*h; k++)
          if (fl_mask[k] === 1 && base_mask[k] === 0) new_mask[k] = 1;

        //Dilate 1 sub-cell into base_mask (modern sea) so vector cut meets modern coast without hairline seams
        let cut_mask = new Uint8Array(new_mask);
        for (let cy = 1; cy < h - 1; cy++) {
          let row = cy*w;
          for (let cx = 1; cx < w - 1; cx++) {
            let k = row + cx;
            if (cut_mask[k] === 1 || base_mask[k] === 0) continue;
            if (new_mask[k - 1] || new_mask[k + 1] || new_mask[k - w] || new_mask[k + w])
              cut_mask[k] = 1;
          }
        }
        let coords = maskToCoords(cut_mask, w, h, fl_res.bbox, 0.006);
        level_cache.set(key, level_table.length);
        level_table.push({ backstrip_m: bs_q, coords: coords });
      }
      year_to_level_id[y] = level_cache.get(key);
    }

    out.deltas[d.id] = {
      level_table: level_table,
      year_to_level_id: year_to_level_id,
    };
    console.log(`[E2_base]   Delta ${d.id}: ${level_table.length} shoreline steps`);
  }

  //4. SDF-migrating deltas (8 deltas)
  let sdf_specs = hcfg.sdf_delta_progradation_basins || [];
  let sdf_gj_path = path.join(paths.curated_dir, "delta_paleoshorelines.geojson");
  if (sdf_specs.length > 0 && fs.existsSync(sdf_gj_path)) {
    let sdf_gj = JSON.parse(fs.readFileSync(sdf_gj_path, "utf8"));
    let by_delta = {};
    for (let i = 0; i < sdf_gj.features.length; i++) {
      let feat = sdf_gj.features[i];
      let did = feat.properties?.delta_id;
      if (!did) continue;
      if (!by_delta[did]) by_delta[did] = [];
      by_delta[did].push({ geometry: feat.geometry, year: Number(feat.properties.year) });
    }

    for (let i = 0; i < sdf_specs.length; i++) {
      let sd = sdf_specs[i];
      let kfs = by_delta[sd.id] ? by_delta[sd.id].slice() : [];
      if (kfs.length === 0) continue;
      if (sd.modern_anchor_year !== undefined)
        kfs.push({ use_modern_sea: true, year: sd.modern_anchor_year });

      let sdf_res = engine.buildSdfDeltaMasks30s({
        bbox: sd.bbox,
        keyframes: kfs,
        max_alluvial_elev_m: sd.max_alluvial_elev_m,
        max_year: sd.max_year,
        min_year: sd.min_year,
        preserve_hills: sd.preserve_hills,
      }, all_years);

      let v_table = sdf_res.level_table.map((arg0_entry) => ({
        coords: maskToCoords(arg0_entry.mask, sdf_res.w, sdf_res.h, sdf_res.bbox, 0.006),
        key: arg0_entry.key,
      }));
      out.deltas[sd.id] = {
        level_table: v_table,
        year_to_level_id: sdf_res.year_to_level_id,
      };
      console.log(`[E2_base]   SDF Delta ${sd.id}: ${v_table.length} shoreline steps`);
    }
  }

  //5. Proglacial Lake Agassiz-Ojibway (30" tilted DEM)
  let pg_specs = hcfg.proglacial_lakes || [];
  let paleo_dir = path.join(paths.intermediate_dir, "paleo_slices");
  for (let i = 0; i < pg_specs.length; i++) {
    let sp = pg_specs[i];
    let exclude_idx = sp.exclude_ring ? D_BuildDynamicOverlays.listCellsInRing(sp.exclude_ring, sp.bbox) : [];
    let ws_excl = sp.watershed_exclude ? engine.computeWatershedExcludeMask(sp) : null;
    let level_table = [];
    let year_to_level_id = {};

    for (let yi = 0; yi < all_years.length; yi++) {
      let y = all_years[yi];
      if (y < sp.active_min_year || y > sp.active_max_year) continue;
      let ice_path = path.join(paleo_dir, `f_ice_${y}.f32`);
      if (!fs.existsSync(ice_path)) continue;

      let level = BasinContourEngine.evalCurve(sp.level_ref_curve_m, y);
      let gradient = BasinContourEngine.evalCurve(sp.gradient_curve_m_per_km, y);
      let block = GeoGridUtils.readFloat32Bin(ice_path);
      for (let k = 0; k < exclude_idx.length; k++)
        block[exclude_idx[k]] = 1.0;

      let pg_res = engine.floodTiltedProglacialMask30s(sp, level, gradient, block, ws_excl);
      let coords = maskToCoords(pg_res.mask, pg_res.w, pg_res.h, pg_res.bbox, 0.008);
      year_to_level_id[y] = level_table.length;
      level_table.push({ coords: coords, year: y });
    }

    out.proglacial[sp.id] = {
      level_table: level_table,
      year_to_level_id: year_to_level_id,
    };
    console.log(`[E2_base]   Proglacial ${sp.id}: ${level_table.length} keyframes`);
  }

  //Release 1.86 GB DEM buffer before launching compose worker pool
  engine = null;
  writeJsonGz(out_path, out);
  console.log(`[E2_base] Saved dynamic_30s_basins_vectors.geojson.gz in ${((Date.now() - t0)/1000).toFixed(1)}s.`);
}


/**
 * Exports original-vector-derived Land Surface (`land` + `glacier` MultiPolygon GeoJSON.gz slices)
 * across requested or all 219 Hollinger timesteps into `landarea/4.vectors/`.
 *
 * @param {Object} [arg0_options]
 *  @param {boolean} [arg0_options.force=false]
 *  @param {boolean} [arg0_options.rebuild_base=false]
 *  @param {number} [arg0_options.workers]
 *  @param {Array<number>|null} [arg0_options.years=null]
 *
 * @returns {Promise<void>}
 */
async function main (arg0_options) {
  //Convert from parameters
  let options = arg0_options ? arg0_options : {};

  //Declare local instance variables
  let cfg = GeoGridUtils.loadConfig("model_config.json5");
  let hcfg = GeoGridUtils.loadConfig("hydro_geomorph_basins.json5");
  let force = Boolean(options.force);
  let num_workers = options.workers || Math.min(16, os.cpus().length);
  let paths = GeoGridUtils.resolvePaths("landarea");
  let rebuild_base = Boolean(options.rebuild_base);
  let t_start = Date.now();
  let vec_cache_dir = path.join(paths.intermediate_dir, "vectors");
  let vectors_dir = path.join(paths.indicator_dir, "4.vectors");
  let all_years = hc.getTimestepYears();
  let target_years = (options.years && options.years.length > 0) ? options.years : all_years;

  //Function body
  fs.mkdirSync(vec_cache_dir, { recursive: true });
  fs.mkdirSync(vectors_dir, { recursive: true });

  //Stage A: Build & cache base original-vector assets
  let geos = await VectorGeoEngine.getGeos();
  let osm_polys = await buildOsmLandBase(geos, paths, vec_cache_dir, num_workers, rebuild_base);
  let gdw_features = await buildGdwReservoirs(geos, cfg, paths, vec_cache_dir, rebuild_base);
  let { static_lakes } = await buildHydroLakesCleaned(geos, hcfg, paths, gdw_features, vec_cache_dir, rebuild_base);
  await buildOsmMinusStaticLakes(osm_polys, static_lakes, vec_cache_dir, num_workers, rebuild_base);
  await buildModernIce2025(geos, paths, osm_polys, vec_cache_dir, rebuild_base);
  buildVosAndReclamation(geos, hcfg, paths, osm_polys, vec_cache_dir, rebuild_base);
  buildDynamic30sBasinVectors(geos, cfg, hcfg, paths, all_years, vec_cache_dir, rebuild_base);

  //Stage B: Determine years to generate and dispatch across persistent compose worker pool
  let todo_years = [];
  for (let i = 0; i < target_years.length; i++) {
    let y = target_years[i];
    let out_path = path.join(vectors_dir, `land_surface_${y}.geojson.gz`);
    if (force || !fs.existsSync(out_path))
      todo_years.push(y);
  }

  if (todo_years.length > 0) {
    console.log(`[E2_vectors] Composing ${todo_years.length} vector keyframes across ${Math.min(num_workers, todo_years.length)} persistent workers ...`);
    let worker_path = path.join(__dirname, "e2_vector_worker.js");
    let pool_size = Math.min(num_workers, todo_years.length);
    let next_idx = 0;
    let done_count = 0;

    let spawnComposeWorker = () => {
      return new Promise((resolve, reject) => {
        let w = new Worker(worker_path);
        let req_id = 0;

        let dispatchYear = () => {
          if (next_idx >= todo_years.length) {
            w.terminate().then(resolve, resolve);
            return;
          }
          let yr = todo_years[next_idx++];
          w.postMessage({ id: ++req_id, type: "compose_year", year: yr });
        };

        w.on("message", (arg0_msg) => {
          if (!arg0_msg.ok) {
            w.terminate().finally(() => reject(new Error(arg0_msg.error || "Compose worker failed")));
            return;
          }
          if (arg0_msg.id === 0) {
            dispatchYear();
            return;
          }
          done_count++;
          if (done_count % 10 === 0 || done_count === todo_years.length || todo_years.length <= 10) {
            console.log(`[E2_vectors]   [${done_count}/${todo_years.length}] year ${arg0_msg.year}: ${arg0_msg.land_polys} land / ${arg0_msg.glacier_polys} glacier polys, ${arg0_msg.gz_kb} KB (${((Date.now() - t_start)/1000).toFixed(1)}s)`);
          }
          dispatchYear();
        });

        w.on("error", (arg0_err) => {
          w.terminate().finally(() => reject(arg0_err));
        });

        w.postMessage({
          cfg: cfg,
          hcfg: hcfg,
          id: 0,
          intermediate_dir: paths.intermediate_dir,
          type: "init_compose",
          vec_cache_dir: vec_cache_dir,
          vectors_dir: vectors_dir,
        });
      });
    };

    let workers = [];
    for (let i = 0; i < pool_size; i++)
      workers.push(spawnComposeWorker());
    await Promise.all(workers);
  } else {
    console.log("[E2_vectors] All requested vector keyframes already exist (--force to regenerate).");
  }

  //Update manifest.json with all present exported years on disk
  let manifest_years = [];
  for (let i = 0; i < all_years.length; i++) {
    let y = all_years[i];
    if (fs.existsSync(path.join(vectors_dir, `land_surface_${y}.geojson.gz`)))
      manifest_years.push(y);
  }
  fs.writeFileSync(path.join(vectors_dir, "manifest.json"), JSON.stringify({
    updated_at: new Date().toISOString(),
    years: manifest_years,
  }, null, 2));

  console.log(`[E2_vectors] Done in ${((Date.now() - t_start)/1000).toFixed(1)}s (${manifest_years.length} total years in manifest).`);
}

module.exports = {
  main: main,
};

if (require.main === module) {
  let force = process.argv.includes("--force");
  let rebuild_base = process.argv.includes("--rebuild-base");
  let years_arg = process.argv.find((arg0_a) => arg0_a.startsWith("--years="));
  let workers_arg = process.argv.find((arg0_a) => arg0_a.startsWith("--workers="));
  let years = years_arg
    ? years_arg.slice(8).split(",").map((arg0_s) => parseInt(arg0_s.trim(), 10)).filter((arg0_n) => Number.isFinite(arg0_n))
    : null;
  let workers = workers_arg ? parseInt(workers_arg.slice(10), 10) : undefined;

  main({
    force: force,
    rebuild_base: rebuild_base,
    workers: workers,
    years: years,
  }).catch((arg0_err) => {
    console.error("[E2_vectors] Failed:", arg0_err);
    process.exit(1);
  });
}
