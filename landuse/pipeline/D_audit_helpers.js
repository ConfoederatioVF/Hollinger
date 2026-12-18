"use strict";

let fs = require("node:fs");
let path = require("node:path");

let GeoGridUtils = require("../../core/GeoGridUtils");
let LanduseHarmoniser = require("../../core/LanduseHarmoniser");
let NetCDF4Writer = require("../../core/NetCDF4Writer");

/**
 * Shared Pure-Node.js helper utilities for Pass-4 Adversarial Land-Use Auditing:
 * static mask loading, CF-1.8 metadata & GeoPNG round-trip verification, HYDE 3.5 / derived /
 * HYDE 3.3 reference loading, border cliff & block-artefact diagnostics, shifting 5-arcminute
 * downscaling diagnostics, SIDS & 2026 continuity checks.
 */
class D_AuditHelpers {
  /**
   * Gate 7: Verifies zero uninhabited/Antarctica/pre-1900-Arctic leakage across all 14 indicators
   * and verifies border cliff and 0.5-deg block ratios do not exceed raw HYDE 3.5 by > 8%.
   *
   * @param {Object} arg0_ind_cfg
   * @param {Object} arg1_nc_handle
   * @param {Object} arg2_ctx
   *
   * @returns {Promise<{ by_year: Object, findings: Array<string>, ok: boolean }>}
   */
  static async checkHabitationAndFidelityVsHyde (arg0_ind_cfg, arg1_nc_handle, arg2_ctx) {
    //Convert from parameters
    let ind_cfg = arg0_ind_cfg;
    let nc = arg1_nc_handle;
    let ctx = arg2_ctx;

    //Declare local instance variables
    let by_year = {};
    let ext_iso = ctx.ext_iso;
    let findings = [];
    let ghsl25 = ctx.ghsl_pop_2025;
    let handles = await this.openHydeHandles(ind_cfg, ctx);
    let hyde_iso = ctx.hyde_iso;
    let is_shift = (ind_cfg.id === "shifting");
    let la2025 = ctx.la2025;
    let max_bc_vs_hyde = ctx.cfg.audit.max_border_cliff_ratio_vs_hyde || 1.08;
    let max_hd_vs_hyde = ctx.cfg.audit.max_half_deg_ratio_vs_hyde || 1.08;
    let maxln = ctx.hyde_maxln;
    let px_sids = ctx.sids_map.pixel_sids_idx;
    let sids_has_inhab = ctx.sids_has_inhabited;
    let sids_regs = ctx.sids_map.regions;
    let test_years = is_shift ? [-5000, 900, 1700, 1950, 2023] : [-5000, 900, 1700, 1950, 2025];

    let measureCoreFidelity = (arg0_arr, arg1_la) => {
      let arr = arg0_arr;
      let la = arg1_la;
      let b_c = 0, b_s = 0.0, i_c = 0, i_s = 0.0;
      let h_bd = 0.0, h_bc = 0, h_bz = 0, h_id = 0.0, h_ic = 0, h_iz = 0;

      for (let y = 180; y < 1980; y++) {
        let row = y*4320;
        let is_by = (y % 6 === 0);
        for (let x = 1; x < 4319; x++) {
          let i = row + x;
          if (la[i] <= 1.0 || maxln[i] <= 1.0) continue;
          let v = Number.isFinite(arr[i]) && arr[i] > 0.0 ? arr[i] : 0.0;
          let d0 = Math.min(1.0, Math.max(0.0, v/la[i]));

          if (la[i - 1] > 1.0 && maxln[i - 1] > 1.0) {
            let vl = Number.isFinite(arr[i - 1]) && arr[i - 1] > 0.0 ? arr[i - 1] : 0.0;
            let d = Math.abs(v - vl);
            let zt = ((v > 0.005) !== (vl > 0.005)) ? 1 : 0;
            if (x % 6 === 0) { h_bd += d; h_bz += zt; h_bc++; } else { h_id += d; h_ic++; h_iz += zt; }
            if (hyde_iso[i] !== 0 && hyde_iso[i - 1] !== 0 && (v > 0.0 || vl > 0.0)) {
              let dd = Math.abs(d0 - Math.min(1.0, Math.max(0.0, vl/la[i - 1])));
              if (hyde_iso[i] !== hyde_iso[i - 1]) { b_s += dd; b_c++; } else { i_s += dd; i_c++; }
            }
          }
          if (la[i - 4320] > 1.0 && maxln[i - 4320] > 1.0) {
            let vu = Number.isFinite(arr[i - 4320]) && arr[i - 4320] > 0.0 ? arr[i - 4320] : 0.0;
            let d = Math.abs(v - vu);
            let zt = ((v > 0.005) !== (vu > 0.005)) ? 1 : 0;
            if (is_by) { h_bd += d; h_bz += zt; h_bc++; } else { h_id += d; h_ic++; h_iz += zt; }
            if (hyde_iso[i] !== 0 && hyde_iso[i - 4320] !== 0 && (v > 0.0 || vu > 0.0)) {
              let dd = Math.abs(d0 - Math.min(1.0, Math.max(0.0, vu/la[i - 4320])));
              if (hyde_iso[i] !== hyde_iso[i - 4320]) { b_s += dd; b_c++; } else { i_s += dd; i_c++; }
            }
          }
        }
      }

      return {
        bc: (b_c >= 50 && i_c >= 100 && i_s > 1e-9) ? (b_s/b_c)/(i_s/i_c) : null,
        b_c: b_c,
        h_dr: (h_bc >= 100 && h_ic >= 100 && h_id > 1e-9) ? (h_bd/h_bc)/(h_id/h_ic) : null,
        h_zr: (h_bc >= 100 && h_ic >= 100 && h_iz > 20) ? (h_bz/h_bc)/(h_iz/h_ic) : null,
      };
    };

    for (let e = 0; e < test_years.length; e++) {
      let yr = test_years[e];
      let t_idx = ctx.hol_years.indexOf(yr);
      if (t_idx === -1) continue;

      let slice = nc.getSlice(ind_cfg.var_name, [[t_idx, t_idx + 1], [0, 2160], [0, 4320]]);
      let la = ctx.getLandAreaSlice(yr);
      let ant_px = 0, pre1900_arc_px = 0, uninh_px = 0;

      for (let y = 0; y < 2160; y++) {
        let lat = 90.0 - (y + 0.5)*(180.0/2160);
        let row = y*4320;
        for (let x = 0; x < 4320; x++) {
          let i = row + x;
          let v = slice[i];
          if (v <= 0.0) continue;
          if (lat <= -60.0) ant_px++;
          if (maxln[i] <= 0.0 && ctx.core_dist_px[i] > 3.0) {
            if (yr < 1900 && lat >= 70.0) pre1900_arc_px++;
            if (la2025[i] > 0.0 && ghsl25[i] < 1.0) {
              let sid = px_sids[i];
              let is_fallback_sids = (sid >= 0 && ext_iso[i] === sids_regs[sid].iso_num && sids_has_inhab[sid] === 0);
              if (!is_fallback_sids) uninh_px++;
            }
          }
        }
      }

      if (ant_px > (ctx.cfg.audit.max_antarctica_nonzero_px || 0))
        findings.push(`Habitation leak at ${yr}: ${ant_px} non-zero pixel(s) in Antarctica (lat <= -60)`);
      if (uninh_px > (ctx.cfg.audit.max_uninhabited_remote_px || 0))
        findings.push(`Habitation leak at ${yr}: ${uninh_px} non-zero pixel(s) on uninhabited remote islands/seabeds`);
      if (pre1900_arc_px > (ctx.cfg.audit.max_pre1900_high_arctic_noncore_px || 0))
        findings.push(`Habitation leak at ${yr}: ${pre1900_arc_px} pre-1900 non-core pixel(s) in High Arctic (lat >= 70)`);

      let rec = { antarctica_px: ant_px, pre1900_high_arctic_noncore_px: pre1900_arc_px, uninhabited_remote_px: uninh_px };

      if (!is_shift && yr >= 900) {
        let hyde_sl = this.loadHydeReferenceSlice(ind_cfg, yr, ctx, handles);
        if (hyde_sl) {
          let hm = measureCoreFidelity(slice, la);
          let ym = measureCoreFidelity(hyde_sl, la);
          if (hm.bc !== null && ym.bc !== null && ym.bc >= 0.05) {
            let ratio_bc = hm.bc/ym.bc;
            rec.border_cliff_hol = Number(hm.bc.toFixed(4));
            rec.border_cliff_hyde = Number(ym.bc.toFixed(4));
            rec.border_cliff_ratio_vs_hyde = Number(ratio_bc.toFixed(4));
            if (ratio_bc > max_bc_vs_hyde)
              findings.push(`Border discontinuity exceeds HYDE at ${yr}: hol/hyde=${ratio_bc.toFixed(3)}x > ${max_bc_vs_hyde}`);
          }
          if (hm.h_dr !== null && ym.h_dr !== null && ym.h_dr > 0.05) {
            let r_dr = hm.h_dr/ym.h_dr;
            rec.half_deg_diff_ratio_vs_hyde = Number(r_dr.toFixed(4));
            if (r_dr > max_hd_vs_hyde)
              findings.push(`0.5-deg block diff exceeds HYDE at ${yr}: hol/hyde=${r_dr.toFixed(3)}x > ${max_hd_vs_hyde}`);
          }
          if (hm.h_zr !== null && ym.h_zr !== null && ym.h_zr > 0.05) {
            let r_zr = hm.h_zr/ym.h_zr;
            rec.half_deg_zero_ratio_vs_hyde = Number(r_zr.toFixed(4));
            if (r_zr > max_hd_vs_hyde)
              findings.push(`0.5-deg block zero-edge exceeds HYDE at ${yr}: hol/hyde=${r_zr.toFixed(3)}x > ${max_hd_vs_hyde}`);
          }
        }
      }

      by_year[String(yr)] = rec;
    }

    let handle_keys = Object.keys(handles);
    for (let i = 0; i < handle_keys.length; i++) {
      if (handles[handle_keys[i]]) handles[handle_keys[i]].close();
    }

    //Return statement
    return {
      by_year: by_year,
      findings: findings,
      ok: findings.length === 0,
    };
  }

  /**
   * Gate 8: Validates CUDA optical diff sheets (4 PNGs) and optical_metrics.json thresholds
   * (spillover <= 3.0%, erasure <= 3.0%, gradient sharpness >= 0.80, core similarity >= 95.0%).
   *
   * @param {Object} arg0_ind_cfg
   * @param {Object} arg1_ctx
   *
   * @returns {{ findings: Array<string>, metrics: Object|null, ok: boolean }}
   */
  static checkOpticalDiffMetrics (arg0_ind_cfg, arg1_ctx) {
    //Convert from parameters
    let ind_cfg = arg0_ind_cfg;
    let ctx = arg1_ctx;

    //Declare local instance variables
    let findings = [];
    let is_shift = (ind_cfg.id === "shifting");
    let max_erase = ctx.cfg.audit.max_optical_erasure_pct || 3.0;
    let max_spill = ctx.cfg.audit.max_optical_spillover_pct || 3.0;
    let min_grad = ctx.cfg.audit.min_optical_grad_ratio || 0.80;
    let min_sim = ctx.cfg.audit.min_overlap_similarity_pct || 95.0;
    let opt_dir = path.join(ctx.base_dir, "tests", "diagnostics", "landuse", ind_cfg.id, "optical_diff");
    let metrics_path = path.join(opt_dir, "optical_metrics.json");
    let req_sheets = [
      "optical_diff_900AD.png",
      "optical_diff_1700AD.png",
      "optical_diff_1950AD.png",
      is_shift ? "optical_diff_2023AD.png" : "optical_diff_2025AD.png",
    ];

    for (let i = 0; i < req_sheets.length; i++) {
      let sp = path.join(opt_dir, req_sheets[i]);
      if (!fs.existsSync(sp))
        findings.push(`Missing optical diff PNG sheet: ${sp}`);
    }

    if (!fs.existsSync(metrics_path)) {
      findings.push(`Missing optical_metrics.json (run E_render_optical_diff_audit.py --indicator=${ind_cfg.id})`);
      //Return statement
      return { findings: findings, metrics: null, ok: false };
    }

    let metrics = JSON.parse(fs.readFileSync(metrics_path, "utf8"));
    let by_yr = metrics.epochs || {};
    let yrs = Object.keys(by_yr);

    for (let i = 0; i < yrs.length; i++) {
      let yr = yrs[i];
      let em = by_yr[yr];
      if (!em || em.skipped) continue;
      if (Number.isFinite(em.spillover_pct) && em.spillover_pct > max_spill)
        findings.push(`Optical core spillover at ${yr}: ${em.spillover_pct.toFixed(2)}% > ${max_spill}%`);
      if (Number.isFinite(em.erasure_pct) && em.erasure_pct > max_erase)
        findings.push(`Optical core erasure at ${yr}: ${em.erasure_pct.toFixed(2)}% > ${max_erase}%`);
      if (Number.isFinite(em.grad_sharpness_ratio) && em.grad_sharpness_ratio < min_grad)
        findings.push(`Optical gradient blur detected at ${yr}: sharpness_ratio=${em.grad_sharpness_ratio.toFixed(3)} < ${min_grad}`);
      if (Number.isFinite(em.similarity_pct) && em.similarity_pct < min_sim)
        findings.push(`Optical L1 similarity at ${yr}: ${em.similarity_pct.toFixed(2)}% < ${min_sim}%`);
    }

    //Return statement
    return {
      findings: findings,
      metrics: metrics,
      ok: findings.length === 0,
    };
  }

  /**
   * Computes L1 Bray-Curtis overlap similarity aggregated onto block_px x block_px blocks
   * (e.g. 18 = 1.5-deg for de-blocked leaf layers, 36 = 3.0-deg for 5' downscaled shifting).
   *
   * @param {Float32Array} arg0_hol_slice
   * @param {Float32Array} arg1_hyde_slice
   * @param {Float32Array} arg2_la_slice
   * @param {Float32Array} arg3_hyde_maxln
   * @param {number} [arg4_block_px=18]
   *
   * @returns {{ l1_similarity_pct: number, sum_hol_km2: number, sum_hyde_km2: number }}
   */
  static computeBlockOverlapMetrics (arg0_hol_slice, arg1_hyde_slice, arg2_la_slice, arg3_hyde_maxln, arg4_block_px) {
    //Convert from parameters
    let hol = arg0_hol_slice;
    let hyde = arg1_hyde_slice;
    let la = arg2_la_slice;
    let maxln = arg3_hyde_maxln;
    let bp = (arg4_block_px !== undefined) ? arg4_block_px : 18;

    //Declare local instance variables
    let sum_abs = 0.0;
    let sum_h = 0.0;
    let sum_hy = 0.0;
    let sum_y = 0.0;

    for (let by = 0; by < 2160; by += bp) {
      let y1 = Math.min(2160, by + bp);
      for (let bx = 0; bx < 4320; bx += bp) {
        let x1 = Math.min(4320, bx + bp);
        let bh = 0.0;
        let bla = 0.0;
        let bml = 0.0;
        let by_v = 0.0;

        for (let y = by; y < y1; y++) {
          let row = y*4320;
          for (let x = bx; x < x1; x++) {
            let i = row + x;
            bla += la[i];
            bml += maxln[i];
            bh += hol[i];
            if (Number.isFinite(hyde[i]) && hyde[i] > 0.0) by_v += hyde[i];
          }
        }

        if (bla > 0.0 && bml > 0.0 && (bh > 0.0 || by_v > 0.0)) {
          sum_abs += Math.abs(bh - by_v);
          sum_hy += bh + by_v;
          sum_h += bh;
          sum_y += by_v;
        }
      }
    }

    //Return statement
    return {
      l1_similarity_pct: (sum_hy > 0.0) ? (100.0*(1.0 - sum_abs/sum_hy)) : 100.0,
      sum_hol_km2: sum_h,
      sum_hyde_km2: sum_y,
    };
  }

  /**
   * Maps (lat, lon) to canonical landmass ID (0=North America, 1=South America, 2=Eurasia, 3=Africa, 4=Oceania).
   *
   * @param {number} arg0_lat
   * @param {number} arg1_lon
   *
   * @returns {number}
   */
  static computeLandmassId (arg0_lat, arg1_lon) {
    //Convert from parameters
    let lat = arg0_lat;
    let lon = arg1_lon;

    if (lon < -25.0) return (lat >= 12.0) ? 0 : 1;
    if (lat < 36.0 && lon < 52.0 && !(lat > 12.0 && lon > 34.0)) return 3;
    if (lat < -10.0 && lon > 110.0) return 4;

    //Return statement
    return 2;
  }

  /**
   * Computes 5-landmass and 203-country national-total L1 Bray-Curtis similarity over HYDE core cells.
   *
   * @param {Float32Array} arg0_hol_slice
   * @param {Float32Array} arg1_hyde_slice
   * @param {Float32Array} arg2_la_slice
   * @param {Float32Array} arg3_hyde_maxln
   * @param {Uint16Array} arg4_hyde_iso
   *
   * @returns {{ country_l1_similarity_pct: number, landmass_l1_similarity_pct: number }}
   */
  static computeLandmassAndCountrySimilarity (arg0_hol_slice, arg1_hyde_slice, arg2_la_slice, arg3_hyde_maxln, arg4_hyde_iso) {
    //Convert from parameters
    let hol = arg0_hol_slice;
    let hyde = arg1_hyde_slice;
    let la = arg2_la_slice;
    let maxln = arg3_hyde_maxln;
    let iso = arg4_hyde_iso;

    //Declare local instance variables
    let c_hol = new Float64Array(2048);
    let c_hyde = new Float64Array(2048);
    let lm_hol = new Float64Array(5);
    let lm_hyde = new Float64Array(5);

    for (let y = 0; y < 2160; y++) {
      let lat = 90.0 - (y + 0.5)/12.0;
      let row = y*4320;
      for (let x = 0; x < 4320; x++) {
        let i = row + x;
        if (la[i] <= 0.0 || maxln[i] <= 0.0) continue;
        let hv = hol[i];
        let yv = (Number.isFinite(hyde[i]) && hyde[i] > 0.0) ? hyde[i] : 0.0;
        let m = this.computeLandmassId(lat, -180.0 + (x + 0.5)/12.0);
        lm_hol[m] += hv;
        lm_hyde[m] += yv;
        let id = iso[i];
        if (id > 0 && id < 2048) {
          c_hol[id] += hv;
          c_hyde[id] += yv;
        }
      }
    }

    let lm_abs = 0.0;
    let lm_hy = 0.0;
    for (let m = 0; m < 5; m++) {
      lm_abs += Math.abs(lm_hol[m] - lm_hyde[m]);
      lm_hy += lm_hol[m] + lm_hyde[m];
    }

    let c_abs = 0.0;
    let c_hy = 0.0;
    for (let id = 1; id < 2048; id++) {
      if (c_hol[id] > 0.0 || c_hyde[id] > 0.0) {
        c_abs += Math.abs(c_hol[id] - c_hyde[id]);
        c_hy += c_hol[id] + c_hyde[id];
      }
    }

    //Return statement
    return {
      country_l1_similarity_pct: (c_hy > 0.0) ? (100.0*(1.0 - c_abs/c_hy)) : 100.0,
      landmass_l1_similarity_pct: (lm_hy > 0.0) ? (100.0*(1.0 - lm_abs/lm_hy)) : 100.0,
    };
  }

  /**
   * Computes pixel-level L1 Bray-Curtis overlap similarity, coverage IoU, spillover/erasure,
   * cosine similarity, and Pearson r over M_overlap = (la > 0 && hyde_maxln > 0 && (H > 0 || Y > 0)).
   *
   * @param {Float32Array} arg0_hol_slice
   * @param {Float32Array} arg1_hyde_slice
   * @param {Float32Array} arg2_la_slice
   * @param {Float32Array} arg3_hyde_maxln
   *
   * @returns {Object}
   */
  static computeOverlapMetrics (arg0_hol_slice, arg1_hyde_slice, arg2_la_slice, arg3_hyde_maxln) {
    //Convert from parameters
    let hol = arg0_hol_slice;
    let hyde = arg1_hyde_slice;
    let la = arg2_la_slice;
    let maxln = arg3_hyde_maxln;

    //Declare local instance variables
    let erase_005 = 0, inter_001 = 0, inter_005 = 0;
    let n = hol.length, n_gt005 = 0, n_ov = 0;
    let spill_005 = 0, union_001 = 0, union_005 = 0;
    let sum_abs = 0.0, sum_h = 0.0, sum_h2 = 0.0, sum_hy = 0.0, sum_prod = 0.0, sum_y = 0.0, sum_y2 = 0.0;

    for (let i = 0; i < n; i++) {
      let hv = hol[i];
      let yv = (Number.isFinite(hyde[i]) && hyde[i] > 0.0) ? hyde[i] : 0.0;
      if (la[i] > 0.0 && maxln[i] > 0.0 && (hv > 0.0 || yv > 0.0)) {
        sum_abs += Math.abs(hv - yv);
        sum_hy += hv + yv;
        sum_h += hv;
        sum_y += yv;
        sum_h2 += hv*hv;
        sum_y2 += yv*yv;
        sum_prod += hv*yv;
        n_ov++;
        let h1 = hv > 0.01, y1 = yv > 0.01;
        if (h1 && y1) inter_001++;
        if (h1 || y1) union_001++;
        let h5 = hv > 0.05, y5 = yv > 0.05;
        if (y5) n_gt005++;
        if (h5 && y5) inter_005++;
        if (h5 || y5) union_005++;
        if (h5 && !y5) spill_005++;
        if (y5 && !h5) erase_005++;
      }
    }

    if (n_ov === 0 || sum_hy <= 0.0) {
      //Return statement
      return {
        cosine_sim: 1.0, coverage_iou_001_pct: 100.0, coverage_iou_005_pct: 100.0,
        erasure_005_pct: 0.0, global_ratio: 1.0, l1_similarity_pct: 100.0, n_gt005: 0,
        n_overlap: n_ov, pearson_r: 1.0, spillover_005_pct: 0.0, sum_hol_overlap_km2: sum_h, sum_hyde_overlap_km2: sum_y,
      };
    }

    let l1_sim = 100.0*(1.0 - sum_abs/sum_hy);
    let denom_cos = Math.sqrt(sum_h2*sum_y2);
    let cos_sim = (denom_cos > 0.0) ? (sum_prod/denom_cos) : 1.0;
    let mean_h = sum_h/n_ov;
    let mean_y = sum_y/n_ov;
    let cov = sum_prod - n_ov*mean_h*mean_y;
    let var_h = Math.max(0.0, sum_h2 - n_ov*mean_h*mean_h);
    let var_y = Math.max(0.0, sum_y2 - n_ov*mean_y*mean_y);
    let denom_r = Math.sqrt(var_h*var_y);
    let pearson_r = (denom_r > 0.0) ? (cov/denom_r) : 1.0;

    //Return statement
    return {
      cosine_sim: cos_sim,
      coverage_iou_001_pct: (union_001 > 0) ? (100.0*inter_001/union_001) : 100.0,
      coverage_iou_005_pct: (union_005 > 0) ? (100.0*inter_005/union_005) : 100.0,
      erasure_005_pct: (union_005 > 0) ? (100.0*erase_005/union_005) : 0.0,
      global_ratio: (sum_y > 0.0) ? (sum_h/sum_y) : 1.0,
      l1_similarity_pct: l1_sim,
      n_gt005: n_gt005,
      n_overlap: n_ov,
      pearson_r: pearson_r,
      spillover_005_pct: (union_005 > 0) ? (100.0*spill_005/union_005) : 0.0,
      sum_hol_overlap_km2: sum_h,
      sum_hyde_overlap_km2: sum_y,
    };
  }

  /**
   * Computes 1-degree block L1 Bray-Curtis similarity and 5-arcminute downscaling metrics
   * (within-block std and block-edge seam reduction) between Hollinger shifting and HYDE 3.3.
   *
   * @param {Float32Array} arg0_hol_slice
   * @param {Float32Array} arg1_hyde33_slice
   * @param {Float32Array} arg2_la_slice
   * @param {Float32Array} arg3_hyde_maxln
   *
   * @returns {{ block_l1_similarity_pct: number, block_sum_hol_km2: number, block_sum_hyde_km2: number, hol_mean_edge_seam: number, hyde_mean_edge_seam: number, mean_within_block_std: number, populated_blocks: number, seam_reduction_pct: number }}
   */
  static computeShiftingBlockAndDownscaleMetrics (arg0_hol_slice, arg1_hyde33_slice, arg2_la_slice, arg3_hyde_maxln) {
    //Convert from parameters
    let hol = arg0_hol_slice;
    let hyde = arg1_hyde33_slice;
    let la = arg2_la_slice;
    let maxln = arg3_hyde_maxln;

    //Declare local instance variables
    let b_hol = new Float64Array(64800), b_hyde = new Float64Array(64800);
    let b_la = new Float64Array(64800), b_maxln = new Float64Array(64800);
    let blk_inter = 0, blk_spill = 0, blk_union = 0;
    let block_h = 180, block_px = 12, block_w = 360, grid_w = 4320;
    let hol_edge_cnt = 0;
    let hol_edge_sum = 0.0;
    let hyde_edge_cnt = 0;
    let hyde_edge_sum = 0.0;
    let pop_blocks = 0;
    let std_cnt = 0;
    let std_sum = 0.0;
    let sum_abs = 0.0;
    let sum_h = 0.0;
    let sum_hy = 0.0;
    let sum_y = 0.0;

    for (let by = 0; by < block_h; by++) {
      let b_row = by*block_w;
      let y0 = by*block_px;

      for (let bx = 0; bx < block_w; bx++) {
        let b_idx = b_row + bx;
        let x0 = bx*block_px;
        let bh = 0.0;
        let bla = 0.0;
        let bml = 0.0;
        let by_val = 0.0;
        let land_n = 0;
        let mean_h = 0.0;

        for (let dy = 0; dy < block_px; dy++) {
          let row_off = (y0 + dy)*grid_w + x0;
          for (let dx = 0; dx < block_px; dx++) {
            let idx = row_off + dx;
            let hv = hol[idx];
            let lav = la[idx];
            let yv = hyde[idx];
            bh += hv;
            by_val += yv;
            bla += lav;
            bml += maxln[idx];
            if (lav > 0.0) land_n++;
          }
        }

        b_hol[b_idx] = bh;
        b_hyde[b_idx] = by_val;
        b_la[b_idx] = bla;
        b_maxln[b_idx] = bml;

        if (bh > 0.0 && land_n > 1) {
          mean_h = bh/land_n;
          let var_sum = 0.0;
          for (let dy = 0; dy < block_px; dy++) {
            let row_off = (y0 + dy)*grid_w + x0;
            for (let dx = 0; dx < block_px; dx++) {
              let idx = row_off + dx;
              if (la[idx] > 0.0) {
                let d = hol[idx] - mean_h;
                var_sum += d*d;
              }
            }
          }
          std_sum += Math.sqrt(var_sum/land_n);
          std_cnt++;
        }

        if (bla > 0.0 && bml > 0.0 && (bh > 0.0 || by_val > 0.0)) {
          sum_abs += Math.abs(bh - by_val);
          sum_hy += bh + by_val;
          sum_h += bh;
          sum_y += by_val;
          pop_blocks++;
          let bh1 = bh > 0.01, by1 = by_val > 0.01;
          if (bh1 && by1) blk_inter++;
          if (bh1 || by1) blk_union++;
          if (bh1 && !by1) blk_spill++;
        }
      }
    }

    //Measure 1-degree block-boundary edge seam (mean |val_left - val_right| across 1-deg seams where > 0)
    for (let y = 0; y < 2160; y++) {
      let row_off = y*grid_w;
      for (let bx = 1; bx < block_w; bx++) {
        let x = bx*block_px;
        let i0 = row_off + x - 1;
        let i1 = row_off + x;
        if (la[i0] > 0.0 && la[i1] > 0.0) {
          if (hol[i0] > 0.0 || hol[i1] > 0.0) {
            hol_edge_sum += Math.abs(hol[i1] - hol[i0]);
            hol_edge_cnt++;
          }
          if (hyde[i0] > 0.0 || hyde[i1] > 0.0) {
            hyde_edge_sum += Math.abs(hyde[i1] - hyde[i0]);
            hyde_edge_cnt++;
          }
        }
      }
    }

    let sim_pct = (sum_hy > 0.0) ? 100.0*(1.0 - sum_abs/sum_hy) : 100.0;
    let hol_seam = (hol_edge_cnt > 0) ? (hol_edge_sum/hol_edge_cnt) : 0.0;
    let hyde_seam = (hyde_edge_cnt > 0) ? (hyde_edge_sum/hyde_edge_cnt) : 0.0;
    let seam_red = (hyde_seam > 0.0) ? 100.0*(hyde_seam - hol_seam)/hyde_seam : 0.0;

    //Return statement
    return {
      block_coverage_iou_pct: (blk_union > 0) ? (100.0*blk_inter/blk_union) : 100.0,
      block_l1_similarity_pct: sim_pct,
      block_spillover_pct: (blk_union > 0) ? (100.0*blk_spill/blk_union) : 0.0,
      block_sum_hol_km2: sum_h,
      block_sum_hyde_km2: sum_y,
      hol_mean_edge_seam: hol_seam,
      hyde_mean_edge_seam: hyde_seam,
      mean_within_block_std: (std_cnt > 0) ? (std_sum/std_cnt) : 0.0,
      populated_blocks: pop_blocks,
      seam_reduction_pct: seam_red,
    };
  }

  /**
   * Reads a string attribute safely from an h5wasm dataset or file object.
   *
   * @param {Object} arg0_h5_obj
   * @param {string} arg1_attr_name
   *
   * @returns {string|null}
   */
  static getH5AttrString (arg0_h5_obj, arg1_attr_name) {
    //Convert from parameters
    let h5_obj = arg0_h5_obj;
    let attr_name = arg1_attr_name;

    //Declare local instance variables
    let attrs = (h5_obj && h5_obj.attrs) ? h5_obj.attrs : null;

    //Guard clause
    if (!attrs || attrs[attr_name] === undefined) return null;

    let raw_val = attrs[attr_name].value;
    if (Array.isArray(raw_val)) {
      //Return statement
      return String(raw_val[0]);
    }

    //Return statement
    return (raw_val !== undefined && raw_val !== null) ? String(raw_val) : null;
  }

  /**
   * Determines whether a SIDS region is expected to have non-zero values for a given indicator in 2025.
   *
   * @param {string} arg0_indicator_id
   * @param {Object} arg1_sids_dossier_entry
   *
   * @returns {boolean}
   */
  static isSidsIndicatorApplicable (arg0_indicator_id, arg1_sids_dossier_entry) {
    //Convert from parameters
    let id = arg0_indicator_id;
    let d = arg1_sids_dossier_entry;

    //Guard clause
    if (!d) return false;

    if (id === "uopp") return Number(d.estimated_2025_uopp_km2) > 0.0;
    if (id === "cropland") return Number(d.estimated_2025_cropland_km2) > 0.0;
    if (id === "tot_irri") return Number(d.estimated_2025_tot_irri_km2) > 0.0;
    if (id === "tot_rainfed") return (Number(d.estimated_2025_cropland_km2) - Number(d.estimated_2025_tot_irri_km2 || 0.0)) > 0.0;
    if (id === "tot_rice") return Number(d.estimated_2025_tot_rice_km2) > 0.0;
    if (id === "ir_rice") return (Number(d.estimated_2025_tot_rice_km2) > 0.0 && Number(d.ir_rice_share_of_rice) > 0.0);
    if (id === "rf_rice") return (Number(d.estimated_2025_tot_rice_km2) > 0.0 && Number(d.ir_rice_share_of_rice || 0.0) < 1.0);
    if (id === "ir_norice") return (Number(d.estimated_2025_tot_irri_km2) > 0.0 && Number(d.rice_share_of_cropland || 0.0) < 1.0);
    if (id === "rf_norice") return (Number(d.estimated_2025_cropland_km2) > 0.0 && Number(d.irrigated_share_of_cropland || 0.0) < 1.0);
    if (id === "grazing") return Number(d.estimated_2025_grazing_km2) > 0.0;
    if (id === "pasture") return (Number(d.estimated_2025_grazing_km2) > 0.0 && Number(d.pasture_frac_of_grazing) > 0.0);
    if (id === "rangeland") return (Number(d.estimated_2025_grazing_km2) > 0.0 && Number(d.rangeland_frac_of_grazing) > 0.0);
    if (id === "conv_rangeland") return false;
    if (id === "shifting") return Boolean(d.shifting_cultivation_present);

    //Return statement
    return false;
  }

  /**
   * Loads shared static grids, NetCDF-4 landarea handle, SIDS dossier, and configuration for Pass-4 auditing.
   *
   * @param {string} arg0_base_dir
   *
   * @returns {Promise<Object>}
   */
  static async loadAuditContext (arg0_base_dir) {
    //Convert from parameters
    let base_dir = arg0_base_dir;

    //Declare local instance variables
    let cfg = GeoGridUtils.loadConfig("landuse_config.json5");
    let core_dist_px = GeoGridUtils.readFloat32Bin(path.join(base_dir, "landuse", "2.intermediates", "core_dist_px.f32"));
    let core_nn_idx = LanduseHarmoniser.readUint32Bin(path.join(base_dir, "landuse", "2.intermediates", "core_nn_idx.u32"));
    let ext_forest = LanduseHarmoniser.readUint8Bin(path.join(base_dir, "landuse", "2.intermediates", "extended_forest_modern.u8"));
    let ext_iso = LanduseHarmoniser.readUint16Bin(path.join(base_dir, "landuse", "2.intermediates", "extended_iso.u16"));
    let ghsl_pop_2025 = GeoGridUtils.readFloat32Bin(path.join(base_dir, "landuse", "2.intermediates", "ghsl_pop_2025.f32"));
    let hol_years = GeoGridUtils.getLanduseTimestepYears(cfg);
    let hyde35_years = LanduseHarmoniser.getHyde35Years();
    let hyde_iso = LanduseHarmoniser.readUint16Bin(path.join(base_dir, "landuse", "2.intermediates", "hyde_iso.u16"));
    let hyde_maxln = GeoGridUtils.readFloat32Bin(path.join(base_dir, "landuse", "2.intermediates", "hyde_maxln.f32"));
    let la2025 = GeoGridUtils.readFloat32Bin(path.join(base_dir, "landuse", "2.intermediates", "hollinger_land_2025.f32"));
    let nc_la = await NetCDF4Writer.openRead(path.resolve(base_dir, cfg.sources.landarea_nc_rel));
    let la_years = Array.from(nc_la.getValue("time")).map(Number);
    let sids_dossier = {};
    let sids_map = LanduseHarmoniser.buildSidsPixelMap(cfg);
    let sids_has_inhabited = new Uint8Array(sids_map.regions.length);
    for (let i = 0; i < sids_map.pixel_sids_idx.length; i++) {
      let sid = sids_map.pixel_sids_idx[i];
      if (sid >= 0 && ext_iso[i] === sids_map.regions[sid].iso_num && la2025[i] > 0.0 && ghsl_pop_2025[i] >= 1.0)
        sids_has_inhabited[sid] = 1;
    }
    let subnat_path = path.join(base_dir, "landuse", "1.raw_data", "subnational_irrigation_rice_sids.json");

    if (fs.existsSync(subnat_path)) {
      let subnat = JSON.parse(fs.readFileSync(subnat_path, "utf8"));
      let arr = Array.isArray(subnat.small_island_regions_dossier) ? subnat.small_island_regions_dossier : [];
      for (let i = 0; i < arr.length; i++)
        sids_dossier[arr[i].name] = arr[i];
    }

    let la_cache = new Map();
    let getLandAreaSlice = (arg0_year) => {
      let idx = LanduseHarmoniser.getLandClimateIndex(arg0_year, la_years);
      if (!la_cache.has(idx)) {
        let raw = nc_la.getSlice("land_area", [[idx, idx + 1], [0, 2160], [0, 4320]]);
        let clean = new Float32Array(raw.length);
        for (let i = 0; i < raw.length; i++)
          clean[i] = (Number.isFinite(raw[i]) && raw[i] > 0.0) ? raw[i] : 0.0;
        la_cache.set(idx, clean);
      }
      return la_cache.get(idx);
    };

    //Return statement
    return {
      base_dir: base_dir,
      cfg: cfg,
      core_dist_px: core_dist_px,
      core_nn_idx: core_nn_idx,
      ext_forest: ext_forest,
      ext_iso: ext_iso,
      getLandAreaSlice: getLandAreaSlice,
      ghsl_pop_2025: ghsl_pop_2025,
      hol_years: hol_years,
      hyde35_years: hyde35_years,
      hyde_iso: hyde_iso,
      hyde_maxln: hyde_maxln,
      la2025: la2025,
      la_cache: la_cache,
      la_years: la_years,
      nc_la: nc_la,
      sids_dossier: sids_dossier,
      sids_has_inhabited: sids_has_inhabited,
      sids_map: sids_map,
    };
  }

  /**
   * Loads the HYDE reference slice for a given indicator and year (HYDE 3.5 NetCDF, derived conv_rangeland, or HYDE 3.3 shifting ASC).
   *
   * @param {Object} arg0_ind_cfg
   * @param {number} arg1_year
   * @param {Object} arg2_ctx
   * @param {Object} arg3_hyde_handles
   *
   * @returns {Float32Array|null}
   */
  static loadHydeReferenceSlice (arg0_ind_cfg, arg1_year, arg2_ctx, arg3_hyde_handles) {
    //Convert from parameters
    let ind_cfg = arg0_ind_cfg;
    let year = arg1_year;
    let ctx = arg2_ctx;
    let handles = arg3_hyde_handles;

    if (ind_cfg.id === "shifting") {
      let token = GeoGridUtils.formatHydeYear(year);
      let asc_path = path.resolve(ctx.base_dir, ctx.cfg.sources.hyde33_dir_rel, `${token}_lu`, `shifting${token}.asc`);
      if (!fs.existsSync(asc_path)) return null;
      //Return statement
      return GeoGridUtils.readEsriAsciiFloat32(asc_path);
    }

    let hyi = ctx.hyde35_years.indexOf(year);
    if (hyi === -1) return null;

    if (ind_cfg.id === "conv_rangeland") {
      if (!handles.graz || !handles.past || !handles.rang) return null;
      let g = handles.graz.getSlice("grazing_land", [[hyi, hyi + 1], [0, 2160], [0, 4320]]);
      let p = handles.past.getSlice("pasture", [[hyi, hyi + 1], [0, 2160], [0, 4320]]);
      let r = handles.rang.getSlice("rangeland", [[hyi, hyi + 1], [0, 2160], [0, 4320]]);
      let out = new Float32Array(g.length);
      for (let i = 0; i < g.length; i++) {
        let gv = (Number.isFinite(g[i]) && g[i] > 0.0) ? g[i] : 0.0;
        let pv = (Number.isFinite(p[i]) && p[i] > 0.0) ? p[i] : 0.0;
        let rv = (Number.isFinite(r[i]) && r[i] > 0.0) ? r[i] : 0.0;
        out[i] = Math.max(0.0, gv - pv - rv);
      }
      //Return statement
      return out;
    }

    if (!handles.primary) return null;

    //Return statement
    return handles.primary.getSlice(ind_cfg.hyde35_var, [[hyi, hyi + 1], [0, 2160], [0, 4320]]);
  }

  /**
   * Opens HYDE reference NetCDF handles needed for an indicator.
   *
   * @param {Object} arg0_ind_cfg
   * @param {Object} arg1_ctx
   *
   * @returns {Promise<Object>}
   */
  static async openHydeHandles (arg0_ind_cfg, arg1_ctx) {
    //Convert from parameters
    let ind_cfg = arg0_ind_cfg;
    let ctx = arg1_ctx;

    //Declare local instance variables
    let handles = {};
    let hyde_dir = path.resolve(ctx.base_dir, ctx.cfg.sources.hyde35_dir_rel);

    if (ind_cfg.id === "conv_rangeland") {
      handles.graz = await NetCDF4Writer.openRead(path.join(hyde_dir, "grazing_land.nc"));
      handles.past = await NetCDF4Writer.openRead(path.join(hyde_dir, "pasture.nc"));
      handles.rang = await NetCDF4Writer.openRead(path.join(hyde_dir, "rangeland.nc"));
    } else if (ind_cfg.hyde35_nc) {
      let p = path.join(hyde_dir, ind_cfg.hyde35_nc);
      if (fs.existsSync(p))
        handles.primary = await NetCDF4Writer.openRead(p);
    }

    //Return statement
    return handles;
  }

  /**
   * Verifies NetCDF-4 schema, CF-1.8 attributes, 219 GeoPNG file presence, and float32 round-trip accuracy.
   *
   * @param {Object} arg0_ind_cfg
   * @param {Object} arg1_nc_handle
   * @param {Object} arg2_ctx
   *
   * @returns {{ findings: Array<string>, geopng_count: number, max_roundtrip_err: number, ok: boolean, roundtrip_by_year: Object }}
   */
  static verifyStructureAndRoundTrip (arg0_ind_cfg, arg1_nc_handle, arg2_ctx) {
    //Convert from parameters
    let ind_cfg = arg0_ind_cfg;
    let nc = arg1_nc_handle;
    let ctx = arg2_ctx;

    //Declare local instance variables
    let findings = [];
    let hol_years = ctx.hol_years;
    let max_rt_err = 0.0;
    let missing_pngs = 0;
    let paths = GeoGridUtils.resolveLandusePaths(ind_cfg.id);
    let rt_by_year = {};
    let rt_years = [-10000, 0, 1700, 1950, 2000, 2025, 2026];

    let keys = nc.keys();
    if (!keys.includes(ind_cfg.var_name))
      findings.push(`Missing variable '${ind_cfg.var_name}' in exports/${ind_cfg.nc_filename}`);

    let shape = keys.includes(ind_cfg.var_name) ? nc.getShape(ind_cfg.var_name) : [];
    if (shape.length !== 3 || shape[0] !== 219 || shape[1] !== 2160 || shape[2] !== 4320)
      findings.push(`Invalid shape [${shape.join(",")}] for '${ind_cfg.var_name}', expected [219,2160,4320]`);

    let time_vals = keys.includes("time") ? Array.from(nc.getValue("time")).map(Number) : [];
    if (time_vals.length !== 219) {
      findings.push(`Invalid time length ${time_vals.length}, expected 219`);
    } else {
      for (let i = 0; i < hol_years.length; i++) {
        if (time_vals[i] !== hol_years[i]) {
          findings.push(`Time mismatch at index ${i}: got ${time_vals[i]}, expected ${hol_years[i]}`);
          break;
        }
      }
    }

    let conv = this.getH5AttrString(nc.raw, "Conventions");
    if (conv !== "CF-1.8")
      findings.push(`Missing or non-CF-1.8 Conventions attribute: '${conv}'`);

    let req_coords = ["time", "lat", "lon", "cell_area_km2"];
    for (let i = 0; i < req_coords.length; i++) {
      if (!keys.includes(req_coords[i]))
        findings.push(`Missing CF coordinate/auxiliary variable '${req_coords[i]}'`);
    }

    if (keys.includes(ind_cfg.var_name)) {
      let var_ds = nc.raw.get(ind_cfg.var_name);
      let units = this.getH5AttrString(var_ds, "units");
      let lname = this.getH5AttrString(var_ds, "long_name");
      let coords_attr = this.getH5AttrString(var_ds, "coordinates");
      if (units !== ind_cfg.units)
        findings.push(`Variable '${ind_cfg.var_name}' units='${units}', expected '${ind_cfg.units}'`);
      if (!lname || !coords_attr)
        findings.push(`Variable '${ind_cfg.var_name}' missing long_name or coordinates attribute`);
    }

    let present_pngs = 0;
    for (let i = 0; i < hol_years.length; i++) {
      let yr_tok = GeoGridUtils.formatHydeYear(hol_years[i]);
      let png_path = path.join(paths.rasters_dir, `${ind_cfg.geopng_prefix}${yr_tok}.png`);
      if (fs.existsSync(png_path))
        present_pngs++;
      else
        missing_pngs++;
    }
    if (missing_pngs > 0)
      findings.push(`Missing ${missing_pngs} GeoPNG(s) in landuse/3.rasters/ (${ind_cfg.geopng_prefix}*, found ${present_pngs}/219)`);

    for (let i = 0; i < rt_years.length; i++) {
      let yr = rt_years[i];
      let t_idx = hol_years.indexOf(yr);
      let yr_tok = GeoGridUtils.formatHydeYear(yr);
      let png_path = path.join(paths.rasters_dir, `${ind_cfg.geopng_prefix}${yr_tok}.png`);
      if (t_idx === -1 || !fs.existsSync(png_path) || !keys.includes(ind_cfg.var_name)) continue;

      let nc_slice = nc.getSlice(ind_cfg.var_name, [[t_idx, t_idx + 1], [0, 2160], [0, 4320]]);
      let png_dec = GeoGridUtils.decodeFloat32GeoPNG(png_path);
      if (png_dec.width !== 4320 || png_dec.height !== 2160) {
        findings.push(`GeoPNG ${path.basename(png_path)} dimensions ${png_dec.width}x${png_dec.height} != 4320x2160`);
        continue;
      }

      let yr_max_err = 0.0;
      for (let p = 0; p < nc_slice.length; p++) {
        let diff = Math.abs(nc_slice[p] - png_dec.data[p]);
        if (!Number.isFinite(diff)) {
          yr_max_err = Infinity;
          break;
        }
        if (diff > yr_max_err) yr_max_err = diff;
      }
      rt_by_year[String(yr)] = yr_max_err;
      if (yr_max_err > max_rt_err) max_rt_err = yr_max_err;
      if (yr_max_err > 1e-5)
        findings.push(`GeoPNG/NetCDF round-trip error at ${yr}: max_abs_err=${yr_max_err} > 1e-5`);
    }

    //Return statement
    return {
      findings: findings,
      geopng_count: present_pngs,
      max_roundtrip_err: max_rt_err,
      ok: findings.length === 0,
      roundtrip_by_year: rt_by_year,
    };
  }
}

module.exports = D_AuditHelpers;
