"use strict";

let fs = require("node:fs");
let path = require("node:path");
let url = require("node:url");

let _geos_promise = null;

/**
 * Memory-safe GEOS-WASM vector geometry engine, RFC 7946 ring winding enforcer,
 * and sub-pixel Marching Squares contour vectoriser for Hollinger Land Surface.
 */
class VectorGeoEngine {
  /**
   * Computes approximate spherical area of a 2D lon/lat ring in km^2.
   *
   * @param {Array<Array<number>>} arg0_ring
   *
   * @returns {number}
   */
  static approxRingAreaKm2 (arg0_ring) {
    //Convert from parameters
    let ring = arg0_ring;

    //Guard clauses
    if (!ring || ring.length < 4)
      return 0.0;

    //Declare local instance variables
    let max_lat = -90.0;
    let min_lat = 90.0;
    let raw_area = Math.abs(VectorGeoEngine.signedRingArea(ring));

    //Function body
    for (let i = 0; i < ring.length; i++) {
      let lat = ring[i][1];
      if (lat < min_lat) min_lat = lat;
      if (lat > max_lat) max_lat = lat;
    }

    let mid_lat = 0.5*(min_lat + max_lat);
    let cos_lat = Math.max(0.01, Math.cos((mid_lat*Math.PI)/180.0));

    //Return statement
    return raw_area*12321.0*cos_lat;
  }


  /**
   * Computes the bounding box `[min_lon, min_lat, max_lon, max_lat]` of a Polygon coordinate array
   * (or MultiPolygon array when `arg1_is_multi = true`).
   *
   * @param {Array} arg0_coords
   * @param {boolean} [arg1_is_multi=false]
   *
   * @returns {[number, number, number, number]}
   */
  static bboxOfCoords (arg0_coords, arg1_is_multi) {
    //Convert from parameters
    let coords = arg0_coords;
    let is_multi = Boolean(arg1_is_multi);

    //Declare local instance variables
    let max_x = -Infinity;
    let max_y = -Infinity;
    let min_x = Infinity;
    let min_y = Infinity;
    let polys = is_multi ? coords : [coords];

    //Function body
    for (let i = 0; i < polys.length; i++) {
      let rings = polys[i];
      if (!rings || rings.length === 0)
        continue;
      let ext = rings[0];
      for (let x = 0; x < ext.length; x++) {
        let px = ext[x][0];
        let py = ext[x][1];
        if (px < min_x) min_x = px;
        if (px > max_x) max_x = px;
        if (py < min_y) min_y = py;
        if (py > max_y) max_y = py;
      }
    }

    //Return statement
    return [min_x, min_y, max_x, max_y];
  }


  /**
   * Tests whether two `[min_x, min_y, max_x, max_y]` bounding boxes intersect (with optional margin).
   *
   * @param {[number, number, number, number]} arg0_a
   * @param {[number, number, number, number]} arg1_b
   * @param {number} [arg2_pad=0]
   *
   * @returns {boolean}
   */
  static bboxesIntersect (arg0_a, arg1_b, arg2_pad) {
    //Convert from parameters
    let a = arg0_a;
    let b = arg1_b;
    let pad = (arg2_pad !== undefined) ? arg2_pad : 0.0;

    //Return statement
    return (
      a[0] <= b[2] + pad &&
      a[2] >= b[0] - pad &&
      a[1] <= b[3] + pad &&
      a[3] >= b[1] - pad
    );
  }


  /**
   * Computes `A \ B` in GEOS, returning a valid polygonal GEOS geometry pointer (or `0` if empty).
   *
   * @param {Object} arg0_geos
   * @param {number} arg1_ptr_a
   * @param {number} arg2_ptr_b
   *
   * @returns {number}
   */
  static binaryDifference (arg0_geos, arg1_ptr_a, arg2_ptr_b) {
    //Convert from parameters
    let geos = arg0_geos;
    let ptr_a = arg1_ptr_a;
    let ptr_b = arg2_ptr_b;

    //Guard clauses
    if (!ptr_a) return 0;
    if (!ptr_b) return geos.GEOSGeom_clone(ptr_a);

    //Declare local instance variables
    let diff = 0;

    //Function body
    try {
      diff = geos.GEOSDifference(ptr_a, ptr_b);
      if (!diff)
        return geos.GEOSGeom_clone(ptr_a);
      let cleaned = VectorGeoEngine.extractPolygonalGeos(geos, diff);
      return cleaned;
    } finally {
      if (diff) geos.GEOSGeom_destroy(diff);
    }
  }


  /**
   * Computes `A ∩ B` in GEOS, returning a valid polygonal GEOS geometry pointer (or `0` if empty).
   *
   * @param {Object} arg0_geos
   * @param {number} arg1_ptr_a
   * @param {number} arg2_ptr_b
   *
   * @returns {number}
   */
  static binaryIntersection (arg0_geos, arg1_ptr_a, arg2_ptr_b) {
    //Convert from parameters
    let geos = arg0_geos;
    let ptr_a = arg1_ptr_a;
    let ptr_b = arg2_ptr_b;

    //Guard clauses
    if (!ptr_a || !ptr_b)
      return 0;

    //Declare local instance variables
    let inter = 0;

    //Function body
    try {
      inter = geos.GEOSIntersection(ptr_a, ptr_b);
      if (!inter)
        return 0;
      return VectorGeoEngine.extractPolygonalGeos(geos, inter);
    } finally {
      if (inter) geos.GEOSGeom_destroy(inter);
    }
  }


  /**
   * Computes `A ∪ B` in GEOS, returning a valid polygonal GEOS geometry pointer.
   *
   * @param {Object} arg0_geos
   * @param {number} arg1_ptr_a
   * @param {number} arg2_ptr_b
   *
   * @returns {number}
   */
  static binaryUnion (arg0_geos, arg1_ptr_a, arg2_ptr_b) {
    //Convert from parameters
    let geos = arg0_geos;
    let ptr_a = arg1_ptr_a;
    let ptr_b = arg2_ptr_b;

    //Guard clauses
    if (!ptr_a && !ptr_b) return 0;
    if (!ptr_a) return geos.GEOSGeom_clone(ptr_b);
    if (!ptr_b) return geos.GEOSGeom_clone(ptr_a);

    //Declare local instance variables
    let uni = 0;

    //Function body
    try {
      uni = geos.GEOSUnion(ptr_a, ptr_b);
      if (!uni)
        return geos.GEOSGeom_clone(ptr_a);
      return VectorGeoEngine.extractPolygonalGeos(geos, uni);
    } finally {
      if (uni) geos.GEOSGeom_destroy(uni);
    }
  }


  /**
   * Applies Chaikin corner-cutting smoothing to a closed ring while keeping coordinates clamped inside bounds.
   *
   * @param {Array<Array<number>>} arg0_ring
   * @param {number} [arg1_passes=1]
   *
   * @returns {Array<Array<number>>}
   */
  static chaikinClosedRing (arg0_ring, arg1_passes) {
    //Convert from parameters
    let ring = arg0_ring;
    let passes = (arg1_passes !== undefined) ? arg1_passes : 1;

    //Guard clauses
    if (!ring || ring.length < 4 || passes <= 0)
      return ring;

    //Declare local instance variables
    let cur = ring;

    //Function body
    for (let p = 0; p < passes; p++) {
      let n = cur.length - 1;
      if (n < 3) break;
      let next = [];
      for (let i = 0; i < n; i++) {
        let a = cur[i];
        let b = cur[(i + 1) % n];
        next.push([0.75*a[0] + 0.25*b[0], 0.75*a[1] + 0.25*b[1]]);
        next.push([0.25*a[0] + 0.75*b[0], 0.25*a[1] + 0.75*b[1]]);
      }
      next.push([next[0][0], next[0][1]]);
      cur = next;
    }

    //Return statement
    return cur;
  }


  /**
   * Clips a GEOS geometry to a rectangle `[xmin, ymin, xmax, ymax]`, returning a polygonal pointer (or `0`).
   *
   * @param {Object} arg0_geos
   * @param {number} arg1_ptr
   * @param {number} arg2_xmin
   * @param {number} arg3_ymin
   * @param {number} arg4_xmax
   * @param {number} arg5_ymax
   *
   * @returns {number}
   */
  static clipByRect (arg0_geos, arg1_ptr, arg2_xmin, arg3_ymin, arg4_xmax, arg5_ymax) {
    //Convert from parameters
    let geos = arg0_geos;
    let ptr = arg1_ptr;
    let xmin = arg2_xmin;
    let ymin = arg3_ymin;
    let xmax = arg4_xmax;
    let ymax = arg5_ymax;

    //Guard clauses
    if (!ptr) return 0;

    //Declare local instance variables
    let clipped = 0;

    //Function body
    try {
      clipped = geos.GEOSClipByRect(ptr, xmin, ymin, xmax, ymax);
      if (!clipped)
        return 0;
      return VectorGeoEngine.extractPolygonalGeos(geos, clipped);
    } finally {
      if (clipped) geos.GEOSGeom_destroy(clipped);
    }
  }


  /**
   * Attempts `GEOSCoverageUnion` on an array of polygon pointers, falling back to `treeUnionPtrs`
   * if any inputs overlap or contain non-noded intersections. Does NOT destroy input pointers.
   *
   * @param {Object} arg0_geos
   * @param {Array<number>} arg1_ptrs
   *
   * @returns {number}
   */
  static coverageUnionSafe (arg0_geos, arg1_ptrs) {
    //Convert from parameters
    let geos = arg0_geos;
    let ptrs = arg1_ptrs;

    //Guard clauses
    if (!ptrs || ptrs.length === 0) return 0;
    if (ptrs.length === 1) return geos.GEOSGeom_clone(ptrs[0]);

    //Declare local instance variables
    let clones = [];
    let coll = 0;
    let arr_ptr = 0;
    let res = 0;

    //Function body
    try {
      for (let i = 0; i < ptrs.length; i++)
        clones.push(geos.GEOSGeom_clone(ptrs[i]));

      arr_ptr = geos.Module._malloc(clones.length*4);
      geos.Module.HEAPU32.set(new Uint32Array(clones), arr_ptr >> 2);
      coll = geos.GEOSGeom_createCollection(7, arr_ptr, clones.length);
      geos.Module._free(arr_ptr);
      arr_ptr = 0;
      clones = []; //Owned by coll now

      res = geos.GEOSCoverageUnion(coll);
      if (res && !geos.GEOSisEmpty(res)) {
        let out = VectorGeoEngine.extractPolygonalGeos(geos, res);
        if (out)
          return out;
      }
    } catch (e) {
      //Fallback to unary union
    } finally {
      if (arr_ptr) geos.Module._free(arr_ptr);
      for (let i = 0; i < clones.length; i++)
        if (clones[i]) geos.GEOSGeom_destroy(clones[i]);
      if (coll) geos.GEOSGeom_destroy(coll);
      if (res) geos.GEOSGeom_destroy(res);
    }

    //Return statement
    return VectorGeoEngine.treeUnionPtrs(geos, ptrs, 32);
  }


  /**
   * Normalises a closed ring: rounds coordinates, removes consecutive duplicates, ensures >= 4 points,
   * and closes first === last.
   *
   * @param {Array<Array<number>>} arg0_ring
   * @param {number} [arg1_decimals=4]
   *
   * @returns {Array<Array<number>>|null}
   */
  static ensureRingClosed (arg0_ring, arg1_decimals) {
    //Convert from parameters
    let ring = arg0_ring;
    let decimals = (arg1_decimals !== undefined) ? arg1_decimals : 4;

    //Guard clauses
    if (!ring || ring.length < 3)
      return null;

    //Declare local instance variables
    let out = [];
    let pow10 = Math.pow(10, decimals);

    //Function body
    for (let i = 0; i < ring.length; i++) {
      let x = Math.round(ring[i][0]*pow10)/pow10;
      let y = Math.round(ring[i][1]*pow10)/pow10;
      if (!Number.isFinite(x) || !Number.isFinite(y))
        continue;
      if (out.length === 0 || x !== out[out.length - 1][0] || y !== out[out.length - 1][1])
        out.push([x, y]);
    }

    if (out.length < 3)
      return null;

    let last = out[out.length - 1];
    if (last[0] !== out[0][0] || last[1] !== out[0][1])
      out.push([out[0][0], out[0][1]]);

    if (out.length < 4)
      return null;

    //Return statement
    return out;
  }


  /**
   * Extracts smooth, RFC 7946 valid polygonal GEOS geometry from a 2D scalar grid using Marching Squares
   * with asymptotic decider on saddle cells, 1-cell zero padding, optional Chaikin smoothing, and topology simplification.
   *
   * @param {Object} arg0_geos
   * @param {Float32Array|Uint8Array} arg1_field
   * @param {number} arg2_width
   * @param {number} arg3_height
   * @param {Object} arg4_bbox - { lon_min, lon_max, lat_min, lat_max }
   * @param {number} [arg5_level=0.5]
   * @param {Object} [arg6_options]
   *  @param {number} [arg6_options.chaikin_passes=1]
   *  @param {number} [arg6_options.min_area_km2=2.0]
   *  @param {number} [arg6_options.min_hole_area_km2=2.0]
   *  @param {number} [arg6_options.simplify_deg=0.01]
   *
   * @returns {number} GEOS polygonal geometry pointer (caller owns), or `0` if empty.
   */
  static extractContoursToGeos (arg0_geos, arg1_field, arg2_width, arg3_height, arg4_bbox, arg5_level, arg6_options) {
    //Convert from parameters
    let geos = arg0_geos;
    let field = arg1_field;
    let width = arg2_width;
    let height = arg3_height;
    let bbox = arg4_bbox;
    let level = (arg5_level !== undefined) ? arg5_level : 0.5;
    let options = arg6_options ? arg6_options : {};

    //Declare local instance variables
    let chaikin_passes = (options.chaikin_passes !== undefined) ? options.chaikin_passes : 1;
    let dlat = (bbox.lat_max - bbox.lat_min)/height;
    let dlon = (bbox.lon_max - bbox.lon_min)/width;
    let min_area_km2 = (options.min_area_km2 !== undefined) ? options.min_area_km2 : 2.0;
    let min_hole_area_km2 = (options.min_hole_area_km2 !== undefined) ? options.min_hole_area_km2 : 2.0;
    let ph = height + 2;
    let pw = width + 2;
    let simplify_deg = (options.simplify_deg !== undefined) ? options.simplify_deg : 0.01;

    //Function body
    //1. Build 1-cell zero-padded scalar grid so all border contours close cleanly
    let grid = new Float32Array(pw*ph);
    for (let r = 0; r < height; r++) {
      let src_off = r*width;
      let dst_off = (r + 1)*pw + 1;
      for (let c = 0; c < width; c++)
        grid[dst_off + c] = field[src_off + c];
    }

    let edgeX = (arg0_eid) => {
      let is_v = arg0_eid & 1;
      let cell = (arg0_eid - is_v)/2;
      let pr = (cell/pw) | 0;
      let pc = cell - pr*pw;
      if (is_v === 0) {
        let v0 = grid[pr*pw + pc];
        let v1 = grid[pr*pw + pc + 1];
        let denom = v1 - v0;
        let t = (Math.abs(denom) > 1e-12) ? ((level - v0)/denom) : 0.5;
        if (t < 0.0) t = 0.0; else if (t > 1.0) t = 1.0;
        let lon = bbox.lon_min + (pc - 0.5 + t)*dlon;
        let lat = bbox.lat_max - (pr - 0.5)*dlat;
        return [
          Math.max(bbox.lon_min, Math.min(bbox.lon_max, lon)),
          Math.max(bbox.lat_min, Math.min(bbox.lat_max, lat)),
        ];
      } else {
        let v0 = grid[pr*pw + pc];
        let v1 = grid[(pr + 1)*pw + pc];
        let denom = v1 - v0;
        let t = (Math.abs(denom) > 1e-12) ? ((level - v0)/denom) : 0.5;
        if (t < 0.0) t = 0.0; else if (t > 1.0) t = 1.0;
        let lon = bbox.lon_min + (pc - 0.5)*dlon;
        let lat = bbox.lat_max - (pr - 0.5 + t)*dlat;
        return [
          Math.max(bbox.lon_min, Math.min(bbox.lon_max, lon)),
          Math.max(bbox.lat_min, Math.min(bbox.lat_max, lat)),
        ];
      }
    };

    //2. Emit directed edge-to-edge segments with >= level on the LEFT in (lon, lat)
    let next_edge = new Map();
    for (let pr = 0; pr < ph - 1; pr++) {
      let row0 = pr*pw;
      let row1 = (pr + 1)*pw;
      for (let pc = 0; pc < pw - 1; pc++) {
        let v_tl = grid[row0 + pc];
        let v_tr = grid[row0 + pc + 1];
        let v_br = grid[row1 + pc + 1];
        let v_bl = grid[row1 + pc];

        let code =
          (v_tl >= level ? 8 : 0) |
          (v_tr >= level ? 4 : 0) |
          (v_br >= level ? 2 : 0) |
          (v_bl >= level ? 1 : 0);

        if (code === 0 || code === 15) continue;

        let e_t = (row0 + pc)*2;
        let e_r = (row0 + pc + 1)*2 + 1;
        let e_b = (row1 + pc)*2;
        let e_l = (row0 + pc)*2 + 1;

        if (code === 1) next_edge.set(e_b, e_l);
        else if (code === 2) next_edge.set(e_r, e_b);
        else if (code === 3) next_edge.set(e_r, e_l);
        else if (code === 4) next_edge.set(e_t, e_r);
        else if (code === 5) {
          let avg = 0.25*(v_tl + v_tr + v_br + v_bl);
          if (avg >= level) {
            next_edge.set(e_t, e_l);
            next_edge.set(e_b, e_r);
          } else {
            next_edge.set(e_t, e_r);
            next_edge.set(e_b, e_l);
          }
        } else if (code === 6) next_edge.set(e_t, e_b);
        else if (code === 7) next_edge.set(e_t, e_l);
        else if (code === 8) next_edge.set(e_l, e_t);
        else if (code === 9) next_edge.set(e_b, e_t);
        else if (code === 10) {
          let avg = 0.25*(v_tl + v_tr + v_br + v_bl);
          if (avg >= level) {
            next_edge.set(e_l, e_b);
            next_edge.set(e_r, e_t);
          } else {
            next_edge.set(e_l, e_t);
            next_edge.set(e_r, e_b);
          }
        } else if (code === 11) next_edge.set(e_r, e_t);
        else if (code === 12) next_edge.set(e_l, e_r);
        else if (code === 13) next_edge.set(e_b, e_r);
        else if (code === 14) next_edge.set(e_l, e_b);
      }
    }

    if (next_edge.size === 0)
      return 0;

    //3. Trace closed edge loops, smooth & classify exteriors (CCW) vs holes (CW)
    let exteriors = [];
    let holes = [];

    for (; next_edge.size > 0; ) {
      let start_e = next_edge.keys().next().value;
      let cur_e = start_e;
      let raw_pts = [];

      for (;;) {
        let nxt = next_edge.get(cur_e);
        next_edge.delete(cur_e);
        raw_pts.push(edgeX(cur_e));
        if (nxt === undefined || nxt === start_e)
          break;
        cur_e = nxt;
      }

      if (raw_pts.length < 3) continue;
      raw_pts.push([raw_pts[0][0], raw_pts[0][1]]);

      if (chaikin_passes > 0)
        raw_pts = VectorGeoEngine.chaikinClosedRing(raw_pts, chaikin_passes);

      let ring = VectorGeoEngine.ensureRingClosed(raw_pts, 4);
      if (!ring) continue;

      let s_area = VectorGeoEngine.signedRingArea(ring);
      let area_km2 = VectorGeoEngine.approxRingAreaKm2(ring);

      if (s_area > 0.0) {
        if (area_km2 < min_area_km2) continue;
        let rb = VectorGeoEngine.bboxOfCoords([ring], false);
        exteriors.push({ abs_area: Math.abs(s_area), bbox: rb, ring: ring });
      } else if (s_area < 0.0) {
        if (area_km2 < min_hole_area_km2) continue;
        holes.push({ abs_area: Math.abs(s_area), ring: ring });
      }
    }

    if (exteriors.length === 0)
      return 0;

    //4. Assign holes to smallest enclosing exterior ring
    exteriors.sort((arg0_a, arg1_b) => arg0_a.abs_area - arg1_b.abs_area);
    let polys = exteriors.map((arg0_e) => [arg0_e.ring]);

    for (let hi = 0; hi < holes.length; hi++) {
      let h = holes[hi];
      let pt = h.ring[0];
      for (let ei = 0; ei < exteriors.length; ei++) {
        let ex = exteriors[ei];
        if (ex.abs_area <= h.abs_area) continue;
        if (pt[0] < ex.bbox[0] || pt[0] > ex.bbox[2] || pt[1] < ex.bbox[1] || pt[1] > ex.bbox[3]) continue;
        if (VectorGeoEngine.pointInRing(pt, ex.ring)) {
          polys[ei].push(h.ring);
          break;
        }
      }
    }

    //5. Convert to GEOS, repair & topology-preserving simplify
    let raw_ptr = VectorGeoEngine.multiPolyCoordsToGeos(geos, polys);
    if (!raw_ptr)
      return 0;

    if (simplify_deg > 0.0) {
      let simp_ptr = VectorGeoEngine.simplifyPreserveTopology(geos, raw_ptr, simplify_deg);
      geos.GEOSGeom_destroy(raw_ptr);
      return simp_ptr;
    }

    //Return statement
    return raw_ptr;
  }


  /**
   * Flattens any GEOS geometry (Polygon, MultiPolygon, or GeometryCollection) into a valid
   * `GEOS_POLYGON` or `GEOS_MULTIPOLYGON` pointer, stripping lower-dimensional line/point slivers.
   * Does NOT destroy `arg1_ptr`.
   *
   * @param {Object} arg0_geos
   * @param {number} arg1_ptr
   *
   * @returns {number} New owned GEOS polygonal pointer, or `0` if empty.
   */
  static extractPolygonalGeos (arg0_geos, arg1_ptr) {
    //Convert from parameters
    let geos = arg0_geos;
    let ptr = arg1_ptr;

    //Guard clauses
    if (!ptr || geos.GEOSisEmpty(ptr))
      return 0;

    //Declare local instance variables
    let poly_clones = [];

    let collect = (arg0_g) => {
      if (!arg0_g || geos.GEOSisEmpty(arg0_g)) return;
      let tid = geos.GEOSGeomTypeId(arg0_g);
      if (tid === 3) {
        poly_clones.push(geos.GEOSGeom_clone(arg0_g));
      } else if (tid === 6 || tid === 7) {
        let n = geos.GEOSGetNumGeometries(arg0_g);
        for (let i = 0; i < n; i++)
          collect(geos.GEOSGetGeometryN(arg0_g, i));
      }
    };

    //Function body
    collect(ptr);
    if (poly_clones.length === 0)
      return 0;
    if (poly_clones.length === 1)
      return poly_clones[0];

    let arr_ptr = geos.Module._malloc(poly_clones.length*4);
    geos.Module.HEAPU32.set(new Uint32Array(poly_clones), arr_ptr >> 2);
    let mp = geos.GEOSGeom_createCollection(6, arr_ptr, poly_clones.length);
    geos.Module._free(arr_ptr);

    //Return statement
    return mp;
  }


  /**
   * Converts a GEOS geometry pointer into RFC 7946 MultiPolygon coordinate arrays
   * (`Array<Array<Array<[number, number]>>>`), filtering tiny sliver polygons/holes and enforcing
   * CCW exterior / CW hole winding. Does NOT destroy `arg1_ptr`.
   *
   * @param {Object} arg0_geos
   * @param {number} arg1_ptr
   * @param {Object} [arg2_options]
   *  @param {number} [arg2_options.decimals=4]
   *  @param {number} [arg2_options.min_area_km2=0]
   *  @param {number} [arg2_options.min_hole_area_km2=0]
   *
   * @returns {Array<Array<Array<[number, number]>>>}
   */
  static geosToMultiPolyCoords (arg0_geos, arg1_ptr, arg2_options) {
    //Convert from parameters
    let geos = arg0_geos;
    let ptr = arg1_ptr;
    let options = arg2_options ? arg2_options : {};

    //Guard clauses
    if (!ptr || geos.GEOSisEmpty(ptr))
      return [];

    //Declare local instance variables
    let decimals = (options.decimals !== undefined) ? options.decimals : 4;
    let min_area_km2 = (options.min_area_km2 !== undefined) ? options.min_area_km2 : 0.0;
    let min_hole_area_km2 = (options.min_hole_area_km2 !== undefined) ? options.min_hole_area_km2 : 0.0;
    let polys_out = [];

    let readSeq = (arg0_seq) => {
      if (!arg0_seq) return null;
      let sz_ptr = geos.Module._malloc(4);
      geos.GEOSCoordSeq_getSize(arg0_seq, sz_ptr);
      let n = geos.Module.getValue(sz_ptr, "i32");
      geos.Module._free(sz_ptr);
      if (n < 4) return null;

      let buf_ptr = geos.Module._malloc(n*2*8);
      geos.GEOSCoordSeq_copyToBuffer(arg0_seq, buf_ptr, 0, 0);
      let view = new Float64Array(geos.Module.HEAPF64.buffer, buf_ptr, n*2);
      let raw = new Array(n);
      for (let i = 0; i < n; i++)
        raw[i] = [view[i*2], view[i*2 + 1]];
      geos.Module._free(buf_ptr);
      return raw;
    };

    let visit = (arg0_g) => {
      if (!arg0_g || geos.GEOSisEmpty(arg0_g)) return;
      let tid = geos.GEOSGeomTypeId(arg0_g);
      if (tid === 3) {
        let shell = geos.GEOSGetExteriorRing(arg0_g);
        if (!shell) return;
        let raw_ext = readSeq(geos.GEOSGeom_getCoordSeq(shell));
        let ext = VectorGeoEngine.ensureRingClosed(raw_ext, decimals);
        if (!ext) return;
        if (min_area_km2 > 0.0 && VectorGeoEngine.approxRingAreaKm2(ext) < min_area_km2) return;
        if (VectorGeoEngine.signedRingArea(ext) < 0.0)
          ext.reverse();
        if (Math.abs(VectorGeoEngine.signedRingArea(ext)) < 1e-10) return;

        let poly_rings = [ext];
        let n_holes = geos.GEOSGetNumInteriorRings(arg0_g);
        for (let hi = 0; hi < n_holes; hi++) {
          let h_ring = geos.GEOSGetInteriorRingN(arg0_g, hi);
          let raw_h = readSeq(geos.GEOSGeom_getCoordSeq(h_ring));
          let h_closed = VectorGeoEngine.ensureRingClosed(raw_h, decimals);
          if (!h_closed) continue;
          if (min_hole_area_km2 > 0.0 && VectorGeoEngine.approxRingAreaKm2(h_closed) < min_hole_area_km2) continue;
          if (VectorGeoEngine.signedRingArea(h_closed) > 0.0)
            h_closed.reverse();
          if (Math.abs(VectorGeoEngine.signedRingArea(h_closed)) < 1e-10) continue;
          poly_rings.push(h_closed);
        }
        polys_out.push(poly_rings);
      } else if (tid === 6 || tid === 7) {
        let n = geos.GEOSGetNumGeometries(arg0_g);
        for (let i = 0; i < n; i++)
          visit(geos.GEOSGetGeometryN(arg0_g, i));
      }
    };

    //Function body
    visit(ptr);

    //Return statement
    return polys_out;
  }


  /**
   * Loads and caches the GEOS-WASM runtime instance.
   *
   * @returns {Promise<Object>}
   */
  static async getGeos () {
    //Guard clause
    if (_geos_promise)
      return _geos_promise;

    //Declare local instance variables
    let candidates = [
      path.resolve(__dirname, "../../../../../node_modules/geos-wasm/build/package/geos.esm.js"),
      path.resolve("F:/Active Projects/Project 1509 - SVEA/node_modules/geos-wasm/build/package/geos.esm.js"),
    ];
    let target_path = candidates.find((arg0_p) => fs.existsSync(arg0_p));
    if (!target_path)
      throw new Error("Could not locate geos-wasm/build/package/geos.esm.js");

    //Function body
    _geos_promise = import(url.pathToFileURL(target_path).href).then(async (arg0_mod) => {
      let init_fn = arg0_mod.default || arg0_mod;
      return await init_fn();
    });

    //Return statement
    return _geos_promise;
  }


  /**
   * Repairs a GEOS geometry pointer if invalid and filters to valid polygonal components.
   * Consumes (destroys) `arg1_ptr` ONLY if `arg2_consume` is true!
   *
   * @param {Object} arg0_geos
   * @param {number} arg1_ptr
   * @param {boolean} [arg2_consume=false]
   *
   * @returns {number} New valid polygonal pointer, or `0` if empty.
   */
  static makeValidPolygonal (arg0_geos, arg1_ptr, arg2_consume) {
    //Convert from parameters
    let geos = arg0_geos;
    let ptr = arg1_ptr;
    let consume = Boolean(arg2_consume);

    //Guard clauses
    if (!ptr) return 0;

    //Declare local instance variables
    let valid_flag = geos.GEOSisValid(ptr);
    let repaired = 0;

    //Function body
    try {
      if (valid_flag === 1)
        return VectorGeoEngine.extractPolygonalGeos(geos, ptr);

      repaired = geos.GEOSMakeValid(ptr);
      if (!repaired)
        return 0;
      return VectorGeoEngine.extractPolygonalGeos(geos, repaired);
    } finally {
      if (repaired) geos.GEOSGeom_destroy(repaired);
      if (consume && ptr) geos.GEOSGeom_destroy(ptr);
    }
  }


  /**
   * Converts a GeoJSON MultiPolygon coordinate array (`Array<PolygonCoords>`) into a valid GEOS
   * polygonal geometry pointer.
   *
   * @param {Object} arg0_geos
   * @param {Array<Array<Array<[number, number]>>>} arg1_multi_poly_coords
   *
   * @returns {number} New GEOS geometry pointer, or `0` if empty.
   */
  static multiPolyCoordsToGeos (arg0_geos, arg1_multi_poly_coords) {
    //Convert from parameters
    let geos = arg0_geos;
    let multi_coords = arg1_multi_poly_coords;

    //Guard clauses
    if (!multi_coords || multi_coords.length === 0)
      return 0;

    //Declare local instance variables
    let poly_ptrs = [];

    let collectSinglePolys = (arg0_g) => {
      if (!arg0_g || geos.GEOSisEmpty(arg0_g)) return;
      let tid = geos.GEOSGeomTypeId(arg0_g);
      if (tid === 3) {
        poly_ptrs.push(geos.GEOSGeom_clone(arg0_g));
      } else if (tid === 6 || tid === 7) {
        let n = geos.GEOSGetNumGeometries(arg0_g);
        for (let i = 0; i < n; i++)
          collectSinglePolys(geos.GEOSGetGeometryN(arg0_g, i));
      }
    };

    //Function body
    try {
      for (let i = 0; i < multi_coords.length; i++) {
        let p_ptr = VectorGeoEngine.polyCoordsToGeos(geos, multi_coords[i]);
        if (!p_ptr) continue;
        if (geos.GEOSGeomTypeId(p_ptr) === 3) {
          poly_ptrs.push(p_ptr);
        } else {
          collectSinglePolys(p_ptr);
          geos.GEOSGeom_destroy(p_ptr);
        }
      }

      if (poly_ptrs.length === 0)
        return 0;
      if (poly_ptrs.length === 1) {
        let single = poly_ptrs[0];
        poly_ptrs = [];
        return single;
      }

      let arr_ptr = geos.Module._malloc(poly_ptrs.length*4);
      geos.Module.HEAPU32.set(new Uint32Array(poly_ptrs), arr_ptr >> 2);
      let coll = geos.GEOSGeom_createCollection(6, arr_ptr, poly_ptrs.length);
      geos.Module._free(arr_ptr);
      poly_ptrs = [];

      if (geos.GEOSisValid(coll) === 1)
        return coll;
      return VectorGeoEngine.makeValidPolygonal(geos, coll, true);
    } finally {
      for (let i = 0; i < poly_ptrs.length; i++)
        if (poly_ptrs[i]) geos.GEOSGeom_destroy(poly_ptrs[i]);
    }
  }


  /**
   * Ray-casting point-in-ring test for 2D `(lon, lat)` coordinates.
   *
   * @param {[number, number]} arg0_pt
   * @param {Array<[number, number]>} arg1_ring
   *
   * @returns {boolean}
   */
  static pointInRing (arg0_pt, arg1_ring) {
    //Convert from parameters
    let px = arg0_pt[0];
    let py = arg0_pt[1];
    let ring = arg1_ring;

    //Declare local instance variables
    let inside = false;

    //Function body
    for (let i = 0, j = ring.length - 1; i < ring.length; j = i++) {
      let xi = ring[i][0];
      let yi = ring[i][1];
      let xj = ring[j][0];
      let yj = ring[j][1];
      let intersect = ((yi > py) !== (yj > py)) && (px < ((xj - xi)*(py - yi))/((yj - yi) || 1e-12) + xi);
      if (intersect) inside = !inside;
    }

    //Return statement
    return inside;
  }


  /**
   * Converts a single GeoJSON Polygon coordinate array (`[exteriorRing, ...holeRings]`) into a valid
   * GEOS geometry pointer.
   *
   * @param {Object} arg0_geos
   * @param {Array<Array<[number, number]>>} arg1_poly_coords
   *
   * @returns {number} New GEOS geometry pointer, or `0` if invalid/empty.
   */
  static polyCoordsToGeos (arg0_geos, arg1_poly_coords) {
    //Convert from parameters
    let geos = arg0_geos;
    let poly_coords = arg1_poly_coords;

    //Guard clauses
    if (!poly_coords || poly_coords.length === 0)
      return 0;

    //Declare local instance variables
    let makeRing = (arg0_pts) => {
      let ring = VectorGeoEngine.ensureRingClosed(arg0_pts, 6);
      if (!ring) return 0;
      let n = ring.length;
      let buf = new Float64Array(n*2);
      for (let i = 0; i < n; i++) {
        buf[i*2] = ring[i][0];
        buf[i*2 + 1] = ring[i][1];
      }
      let mem = geos.Module._malloc(n*2*8);
      geos.Module.HEAPF64.set(buf, mem >> 3);
      let seq = geos.GEOSCoordSeq_copyFromBuffer(mem, n, 0, 0);
      geos.Module._free(mem);
      if (!seq) return 0;
      let lr = geos.GEOSGeom_createLinearRing(seq);
      if (!lr) {
        geos.GEOSCoordSeq_destroy(seq);
        return 0;
      }
      return lr;
    };

    //Function body
    let shell = makeRing(poly_coords[0]);
    if (!shell)
      return 0;

    let holes = [];
    for (let i = 1; i < poly_coords.length; i++) {
      let h = makeRing(poly_coords[i]);
      if (h) holes.push(h);
    }

    let holes_ptr = 0;
    if (holes.length > 0) {
      holes_ptr = geos.Module._malloc(holes.length*4);
      geos.Module.HEAPU32.set(new Uint32Array(holes), holes_ptr >> 2);
    }

    let poly = geos.GEOSGeom_createPolygon(shell, holes_ptr, holes.length);
    if (holes_ptr) geos.Module._free(holes_ptr);

    if (!poly) {
      geos.GEOSGeom_destroy(shell);
      for (let i = 0; i < holes.length; i++)
        geos.GEOSGeom_destroy(holes[i]);
      return 0;
    }

    if (geos.GEOSisValid(poly) === 1)
      return poly;

    //Return statement
    return VectorGeoEngine.makeValidPolygonal(geos, poly, true);
  }


  /**
   * Computes signed 2D shoelace area of a closed ring (`> 0` => CCW exterior in lon/lat).
   *
   * @param {Array<[number, number]>} arg0_ring
   *
   * @returns {number}
   */
  static signedRingArea (arg0_ring) {
    //Convert from parameters
    let ring = arg0_ring;

    //Guard clauses
    if (!ring || ring.length < 4)
      return 0.0;

    //Declare local instance variables
    let area = 0.0;
    let n = ring.length;

    //Function body
    for (let i = 0; i < n - 1; i++)
      area += (ring[i][0]*ring[i + 1][1]) - (ring[i + 1][0]*ring[i][1]);

    //Return statement
    return 0.5*area;
  }


  /**
   * Runs `GEOSTopologyPreserveSimplify` and ensures valid polygonal output. Does NOT destroy `arg1_ptr`.
   *
   * @param {Object} arg0_geos
   * @param {number} arg1_ptr
   * @param {number} arg2_tolerance_deg
   *
   * @returns {number}
   */
  static simplifyPreserveTopology (arg0_geos, arg1_ptr, arg2_tolerance_deg) {
    //Convert from parameters
    let geos = arg0_geos;
    let ptr = arg1_ptr;
    let tol = arg2_tolerance_deg;

    //Guard clauses
    if (!ptr) return 0;
    if (!tol || tol <= 0.0) return geos.GEOSGeom_clone(ptr);

    //Declare local instance variables
    let simp = 0;

    //Function body
    try {
      simp = geos.GEOSTopologyPreserveSimplify(ptr, tol);
      if (!simp || geos.GEOSisEmpty(simp))
        return 0;
      return VectorGeoEngine.makeValidPolygonal(geos, simp, false);
    } finally {
      if (simp) geos.GEOSGeom_destroy(simp);
    }
  }


  /**
   * Hierarchically unions an array of GEOS geometry pointers using balanced batching so GEOS stays O(n log n)
   * without blowing WASM memory. Does NOT destroy the caller's `arg1_ptrs`.
   *
   * @param {Object} arg0_geos
   * @param {Array<number>} arg1_ptrs
   * @param {number} [arg2_batch_size=32]
   *
   * @returns {number} New owned GEOS polygonal pointer, or `0` if empty.
   */
  static treeUnionPtrs (arg0_geos, arg1_ptrs, arg2_batch_size) {
    //Convert from parameters
    let geos = arg0_geos;
    let ptrs = arg1_ptrs;
    let batch_size = (arg2_batch_size !== undefined) ? arg2_batch_size : 32;

    //Guard clauses
    if (!ptrs || ptrs.length === 0) return 0;
    if (ptrs.length === 1) return geos.GEOSGeom_clone(ptrs[0]);

    //Declare local instance variables
    let owned_cur = false;
    let cur = ptrs.slice();

    //Function body
    try {
      for (; cur.length > 1; ) {
        let next = [];
        for (let i = 0; i < cur.length; i += batch_size) {
          let slice = cur.slice(i, i + batch_size);
          if (slice.length === 1) {
            next.push(geos.GEOSGeom_clone(slice[0]));
          } else {
            let u = VectorGeoEngine.unaryUnion(geos, slice);
            if (u) next.push(u);
          }
        }
        if (owned_cur) {
          for (let i = 0; i < cur.length; i++)
            if (cur[i]) geos.GEOSGeom_destroy(cur[i]);
        }
        cur = next;
        owned_cur = true;
      }

      if (cur.length === 0) return 0;
      if (!owned_cur) return geos.GEOSGeom_clone(cur[0]);
      let final_ptr = cur[0];
      cur = [];
      return final_ptr;
    } finally {
      if (owned_cur) {
        for (let i = 0; i < cur.length; i++)
          if (cur[i]) geos.GEOSGeom_destroy(cur[i]);
      }
    }
  }


  /**
   * Computes `GEOSUnaryUnion` on an array of GEOS geometry pointers. Does NOT destroy `arg1_ptrs`.
   *
   * @param {Object} arg0_geos
   * @param {Array<number>} arg1_ptrs
   *
   * @returns {number} New owned GEOS polygonal pointer, or `0` if empty.
   */
  static unaryUnion (arg0_geos, arg1_ptrs) {
    //Convert from parameters
    let geos = arg0_geos;
    let ptrs = arg1_ptrs;

    //Guard clauses
    if (!ptrs || ptrs.length === 0) return 0;
    if (ptrs.length === 1) return geos.GEOSGeom_clone(ptrs[0]);

    //Declare local instance variables
    let arr_ptr = 0;
    let clones = [];
    let coll = 0;
    let res = 0;

    //Function body
    try {
      for (let i = 0; i < ptrs.length; i++) {
        if (ptrs[i] && !geos.GEOSisEmpty(ptrs[i]))
          clones.push(geos.GEOSGeom_clone(ptrs[i]));
      }
      if (clones.length === 0) return 0;
      if (clones.length === 1) {
        let single = clones[0];
        clones = [];
        return single;
      }

      arr_ptr = geos.Module._malloc(clones.length*4);
      geos.Module.HEAPU32.set(new Uint32Array(clones), arr_ptr >> 2);
      coll = geos.GEOSGeom_createCollection(7, arr_ptr, clones.length);
      geos.Module._free(arr_ptr);
      arr_ptr = 0;
      clones = [];

      res = geos.GEOSUnaryUnion(coll);
      if (!res)
        return 0;
      return VectorGeoEngine.extractPolygonalGeos(geos, res);
    } finally {
      if (arr_ptr) geos.Module._free(arr_ptr);
      for (let i = 0; i < clones.length; i++)
        if (clones[i]) geos.GEOSGeom_destroy(clones[i]);
      if (coll) geos.GEOSGeom_destroy(coll);
      if (res) geos.GEOSGeom_destroy(res);
    }
  }
}

module.exports = VectorGeoEngine;
