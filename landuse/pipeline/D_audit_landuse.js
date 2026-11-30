"use strict";

let fs = require("node:fs");
let path = require("node:path");
let { isMainThread, parentPort, Worker, workerData } = require("node:worker_threads");

let D_AuditHelpers = require("./D_audit_helpers");
let GeoGridUtils = require("../../core/GeoGridUtils");
let NetCDF4Writer = require("../../core/NetCDF4Writer");

/**
 * Independent Pass-4 Quantitative & Continuity Auditor for all 14 Hollinger Land-Use Indicators.
 * Enforces structural/CF-1.8 integrity, GeoPNG round-trip parity, physical bounds, cross-indicator
 * accounting identities, >= 95.0% HYDE overlap similarity, marginal coastline continuity,
 * SIDS settlement gating, and 2025->2026 continuity.
 */
class D_AuditLanduse {
  /**
   * Executes the full Pass-4 audit for a single land-use indicator and writes audit_report.json.
   *
   * @param {Object} arg0_ind_cfg
   * @param {Object} arg1_ctx
   * @param {Object} [arg2_options]
   *  @param {boolean} [arg2_options.mark_visual_verified=false]
   *
   * @returns {Promise<Object>}
   */
  static async auditIndicator (arg0_ind_cfg, arg1_ctx, arg2_options) {
    //Convert from parameters
    let ind_cfg = arg0_ind_cfg;
    let ctx = arg1_ctx;
    let options = arg2_options ? arg2_options : {};

    //Initialise options
    if (options.mark_visual_verified === undefined) options.mark_visual_verified = false;

    //Declare local instance variables
    let checks_passed = [];
    let findings = [];
    let nc_path = path.join(ctx.base_dir, "exports", ind_cfg.nc_filename);
    let paths = GeoGridUtils.resolveLandusePaths(ind_cfg.id);
    let report_path = path.join(paths.diagnostics_dir, "audit_report.json");
    let t0 = Date.now();

    if (!fs.existsSync(nc_path)) {
      findings.push(`Missing export NetCDF-4 file: ${nc_path}`);
      let missing_report = {
        checks_passed: [],
        findings: findings,
        indicator: ind_cfg.id,
        marginal_coast_ratio: null,
        max_boundary_jump: null,
        min_overlap_similarity_pct: null,
        passed: false,
        summary: { error: "missing_export_nc" },
        timestamp: new Date().toISOString(),
        visual_spots_verified: false,
      };
      if (!fs.existsSync(paths.diagnostics_dir))
        fs.mkdirSync(paths.diagnostics_dir, { recursive: true });
      fs.writeFileSync(report_path, JSON.stringify(missing_report, null, 2));
      //Return statement
      return missing_report;
    }

    let nc = await NetCDF4Writer.openRead(nc_path);
    let struct_res = D_AuditHelpers.verifyStructureAndRoundTrip(ind_cfg, nc, ctx);
    if (struct_res.ok)
      checks_passed.push("structural_and_geopng_roundtrip");
    else
      findings.push(...struct_res.findings);

    let phys_res = this.checkPhysicalInvariants(ind_cfg, nc, ctx);
    if (phys_res.ok)
      checks_passed.push("physical_invariants");
    else
      findings.push(...phys_res.findings);

    let ident_res = await this.checkCrossIndicatorIdentities(ind_cfg, ctx);
    if (ident_res.ok)
      checks_passed.push(ident_res.skipped ? "cross_indicator_identities_partial_or_skipped" : "cross_indicator_identities");
    else
      findings.push(...ident_res.findings);

    let ov_res = await this.checkOverlapSimilarity(ind_cfg, nc, ctx);
    if (ov_res.ok)
      checks_passed.push("overlap_similarity_ge_95pct");
    else
      findings.push(...ov_res.findings);

    let coast_res = this.checkMarginalCoastContinuity(ind_cfg, nc, ctx);
    if (coast_res.ok)
      checks_passed.push("marginal_coastline_continuity");
    else
      findings.push(...coast_res.findings);

    let sids_res = this.checkSidsAnd2026Continuity(ind_cfg, nc, ctx);
    if (sids_res.ok)
      checks_passed.push("sids_and_2026_continuity");
    else
      findings.push(...sids_res.findings);

    let hab_res = await D_AuditHelpers.checkHabitationAndFidelityVsHyde(ind_cfg, nc, ctx);
    if (hab_res.ok)
      checks_passed.push("habitation_and_fidelity_vs_hyde");
    else
      findings.push(...hab_res.findings);

    let opt_res = D_AuditHelpers.checkOpticalDiffMetrics(ind_cfg, ctx);
    if (opt_res.ok)
      checks_passed.push("optical_diff_audit");
    else
      findings.push(...opt_res.findings);

    nc.close();

    let passed = (findings.length === 0);
    let report = {
      checks_passed: checks_passed,
      elapsed_s: Number(((Date.now() - t0)/1000.0).toFixed(2)),
      findings: findings,
      indicator: ind_cfg.id,
      marginal_coast_ratio: coast_res.marginal_coast_ratio,
      max_boundary_jump: coast_res.max_boundary_jump,
      min_overlap_similarity_pct: ov_res.min_overlap_similarity_pct,
      passed: passed,
      summary: {
        cross_indicator_identities: ident_res.results,
        habitation_and_fidelity: hab_res.by_year,
        marginal_coast: coast_res.summary,
        optical_diff: opt_res.metrics ? opt_res.metrics.summary : null,
        overlap_similarity: ov_res.summary,
        physical_invariants: phys_res.summary,
        sids_and_2026: sids_res.summary,
        structural_roundtrip: {
          geopng_count: struct_res.geopng_count,
          max_roundtrip_err: struct_res.max_roundtrip_err,
          roundtrip_by_year: struct_res.roundtrip_by_year,
        },
      },
      timestamp: new Date().toISOString(),
      visual_spots_verified: Boolean(options.mark_visual_verified),
    };

    if (!fs.existsSync(paths.diagnostics_dir))
      fs.mkdirSync(paths.diagnostics_dir, { recursive: true });
    fs.writeFileSync(report_path, JSON.stringify(report, null, 2));

    //Return statement
    return report;
  }

  /**
   * Verifies cross-indicator accounting identities (<= 1e-3 km2) across breakpoints + 2026
   * whenever all required NetCDF-4 exports exist on disk.
   *
   * @param {Object} arg0_ind_cfg
   * @param {Object} arg1_ctx
   *
   * @returns {Promise<{ findings: Array<string>, ok: boolean, results: Object, skipped: boolean }>}
   */
  static async checkCrossIndicatorIdentities (arg0_ind_cfg, arg1_ctx) {
    //Convert from parameters
    let ind_cfg = arg0_ind_cfg;
    let ctx = arg1_ctx;

    //Declare local instance variables
    let bp_set = new Set(ctx.cfg.audit.common_breakpoints.concat([2026]));
    let bp_years = Array.from(bp_set).sort((arg0_a, arg1_b) => arg0_a - arg1_b);
    let exports_dir = path.join(ctx.base_dir, "exports");
    let findings = [];
    let id = ind_cfg.id;
    let max_err_limit = ctx.cfg.audit.max_identity_error_km2;
    let results = {};
    let skipped = false;
    let specs = [
      { key: "tot_irri_eq", lhs: "tot_irri", rhs: ["ir_rice", "ir_norice"], type: "sum" },
      { key: "tot_rainfed_eq", lhs: "tot_rainfed", rhs: ["rf_rice", "rf_norice"], type: "sum" },
      { key: "tot_rice_eq", lhs: "tot_rice", rhs: ["ir_rice", "rf_rice"], type: "sum" },
      { key: "cropland_eq", lhs: "cropland", rhs: ["tot_irri", "tot_rainfed"], type: "sum" },
      { key: "grazing_eq", lhs: "grazing", rhs: ["pasture", "rangeland", "conv_rangeland"], type: "sum" },
      { key: "land_budget_le", lhs: null, rhs: ["uopp", "cropland", "grazing", "shifting"], type: "budget" },
    ];

    for (let s = 0; s < specs.length; s++) {
      let sp = specs[s];
      let involved = (sp.lhs === id || sp.rhs.includes(id));
      if (!involved) continue;

      let req_ids = sp.lhs ? [sp.lhs].concat(sp.rhs) : sp.rhs.slice();
      let missing = [];
      for (let k = 0; k < req_ids.length; k++) {
        let p = path.join(exports_dir, `${req_ids[k]}.nc`);
        if (!fs.existsSync(p)) missing.push(req_ids[k]);
      }

      if (missing.length > 0) {
        results[sp.key] = { missing_exports: missing, status: "skipped_missing_exports" };
        skipped = true;
        continue;
      }

      let handles = {};
      for (let k = 0; k < req_ids.length; k++)
        handles[req_ids[k]] = await NetCDF4Writer.openRead(path.join(exports_dir, `${req_ids[k]}.nc`));

      let max_err = 0.0;
      let worst_year = null;

      for (let b = 0; b < bp_years.length; b++) {
        let yr = bp_years[b];
        let t_idx = ctx.hol_years.indexOf(yr);
        if (t_idx === -1) continue;

        let slices = {};
        for (let k = 0; k < req_ids.length; k++) {
          let rid = req_ids[k];
          slices[rid] = handles[rid].getSlice(rid, [[t_idx, t_idx + 1], [0, 2160], [0, 4320]]);
        }

        if (sp.type === "sum") {
          let lhs_arr = slices[sp.lhs];
          let rhs_arrs = sp.rhs.map((arg0_r) => slices[arg0_r]);
          for (let i = 0; i < lhs_arr.length; i++) {
            let rhs_sum = 0.0;
            for (let r = 0; r < rhs_arrs.length; r++) rhs_sum += rhs_arrs[r][i];
            let err = Math.abs(lhs_arr[i] - rhs_sum);
            if (err > max_err) {
              max_err = err;
              worst_year = yr;
            }
          }
        } else {
          let la = ctx.getLandAreaSlice(yr);
          let u = slices.uopp;
          let c = slices.cropland;
          let g = slices.grazing;
          let sh = slices.shifting;
          for (let i = 0; i < la.length; i++) {
            let exc = (u[i] + c[i] + g[i] + sh[i]) - la[i];
            if (exc > max_err) {
              max_err = exc;
              worst_year = yr;
            }
          }
        }
      }

      for (let k = 0; k < req_ids.length; k++)
        handles[req_ids[k]].close();

      let ok_sp = (max_err <= max_err_limit);
      results[sp.key] = { max_error_km2: max_err, status: ok_sp ? "pass" : "fail", worst_year: worst_year };
      if (!ok_sp)
        findings.push(`Accounting identity '${sp.key}' failed: max_error=${max_err.toFixed(6)} km2 > ${max_err_limit} at year ${worst_year}`);
    }

    //Return statement
    return {
      findings: findings,
      ok: findings.length === 0,
      results: results,
      skipped: skipped,
    };
  }

  /**
   * Evaluates marginal coastline land-normalised intensity continuity at [1700, 1950, 2000, 2025]
   * using core_nn_idx.u32 on populated marginal coastal pixels (la > 0 && maxln == 0 && core_dist_px <= 3.0).
   *
   * @param {Object} arg0_ind_cfg
   * @param {Object} arg1_nc_handle
   * @param {Object} arg2_ctx
   *
   * @returns {{ findings: Array<string>, marginal_coast_ratio: number, max_boundary_jump: number, ok: boolean, summary: Object }}
   */
  static checkMarginalCoastContinuity (arg0_ind_cfg, arg1_nc_handle, arg2_ctx) {
    //Convert from parameters
    let ind_cfg = arg0_ind_cfg;
    let nc = arg1_nc_handle;
    let ctx = arg2_ctx;

    //Declare local instance variables
    let by_year = {};
    let cdist = ctx.core_dist_px;
    let cnn = ctx.core_nn_idx;
    let epochs = [1700, 1950, 2000, 2025];
    let findings = [];
    let max_jump = 0.0;
    let max_jump_limit = ctx.cfg.audit.max_boundary_intensity_jump;
    let maxln = ctx.hyde_maxln;
    let pooled_cnt = 0;
    let pooled_dc_sum = 0.0;
    let pooled_dm_sum = 0.0;
    let pooled_jump_sum = 0.0;
    let ratio_max = ctx.cfg.audit.marginal_coast_ratio_max;
    let ratio_min = ctx.cfg.audit.marginal_coast_ratio_min;
    let worst_dev = -1.0;
    let worst_ratio = 1.0;

    for (let e = 0; e < epochs.length; e++) {
      let yr = epochs[e];
      let t_idx = ctx.hol_years.indexOf(yr);
      if (t_idx === -1) continue;

      let h_slice = nc.getSlice(ind_cfg.var_name, [[t_idx, t_idx + 1], [0, 2160], [0, 4320]]);
      let la = ctx.getLandAreaSlice(yr);
      let cnt = 0;
      let sliver_cnt = 0;
      let sliver_examples = [];
      let sum_abs_diff = 0.0;
      let sum_dc = 0.0;
      let sum_dm = 0.0;

      for (let i = 0; i < h_slice.length; i++) {
        if (la[i] > 0.0 && maxln[i] === 0.0 && cdist[i] > 0.0 && cdist[i] <= 3.0) {
          let nn = cnn[i];
          if (la[nn] <= 0.0) continue;

          if (h_slice[i] > 0.0 || h_slice[nn] > 0.0) {
            let dm = h_slice[i]/la[i];
            let dc = h_slice[nn]/la[nn];
            sum_dm += dm;
            sum_dc += dc;
            sum_abs_diff += Math.abs(dm - dc);
            cnt++;

            if (dm > 0.20 && dm > 5.0*Math.max(0.001, dc)) {
              sliver_cnt++;
              if (sliver_examples.length < 3) {
                let row = Math.trunc(i/4320);
                let col = i - row*4320;
                sliver_examples.push({
                  dc: Number(dc.toFixed(4)),
                  dm: Number(dm.toFixed(4)),
                  lat: Number((90.0 - (row + 0.5)*(180.0/2160)).toFixed(2)),
                  lon: Number((-180.0 + (col + 0.5)*(360.0/4320)).toFixed(2)),
                });
              }
            }
          }
        }
      }

      if (cnt === 0 || sum_dc <= 0.0) {
        by_year[String(yr)] = { count: cnt, jump: 0.0, mean_dc: 0.0, mean_dm: 0.0, ratio: 1.0, severe_sliver_blowups: 0 };
        continue;
      }

      let mean_dm = sum_dm/cnt;
      let mean_dc = sum_dc/cnt;
      let ratio = sum_dm/sum_dc;
      let jump = sum_abs_diff/cnt;

      pooled_cnt += cnt;
      pooled_dm_sum += sum_dm;
      pooled_dc_sum += sum_dc;
      pooled_jump_sum += sum_abs_diff;

      if (jump > max_jump) max_jump = jump;
      let dev = Math.abs(ratio - 1.0);
      if (dev > worst_dev) {
        worst_dev = dev;
        worst_ratio = ratio;
      }

      by_year[String(yr)] = {
        count: cnt,
        jump: Number(jump.toFixed(5)),
        mean_dc: Number(mean_dc.toFixed(5)),
        mean_dm: Number(mean_dm.toFixed(5)),
        ratio: Number(ratio.toFixed(4)),
        severe_sliver_blowups: sliver_cnt,
        sliver_examples: sliver_examples,
      };

      if (ratio < ratio_min || ratio > ratio_max)
        findings.push(`Marginal coastline ratio out of bounds at ${yr}: ratio=${ratio.toFixed(4)} (allowed [${ratio_min}, ${ratio_max}]; mean_dm=${mean_dm.toFixed(5)}, mean_dc=${mean_dc.toFixed(5)}, count=${cnt}, severe_sliver_blowups=${sliver_cnt})`);
      if (jump > max_jump_limit)
        findings.push(`Marginal coastline boundary jump exceeded at ${yr}: jump=${jump.toFixed(5)} > ${max_jump_limit}`);
      if (sliver_cnt > 0)
        findings.push(`Detected ${sliver_cnt} severe coastal-sliver blowup(s) at ${yr} (d_marginal > 0.20 and > 5x d_core_adj; e.g. ${JSON.stringify(sliver_examples[0])})`);
    }

    let pooled_ratio = (pooled_dc_sum > 0.0) ? (pooled_dm_sum/pooled_dc_sum) : 1.0;
    let pooled_jump = (pooled_cnt > 0) ? (pooled_jump_sum/pooled_cnt) : 0.0;

    //Return statement
    return {
      findings: findings,
      marginal_coast_ratio: Number(worst_ratio.toFixed(4)),
      max_boundary_jump: Number(max_jump.toFixed(5)),
      ok: findings.length === 0,
      summary: {
        by_year: by_year,
        pooled_jump: Number(pooled_jump.toFixed(5)),
        pooled_ratio: Number(pooled_ratio.toFixed(4)),
        worst_epoch_ratio: Number(worst_ratio.toFixed(4)),
      },
    };
  }

  /**
   * Computes HYDE overlap similarity across canonical breakpoints and verifies >= 95.0% L1 Bray-Curtis mass similarity.
   * For `shifting`, computes 1-degree block L1 similarity plus 5-arcminute downscaling std and edge-seam reduction.
   *
   * @param {Object} arg0_ind_cfg
   * @param {Object} arg1_nc_handle
   * @param {Object} arg2_ctx
   *
   * @returns {Promise<{ findings: Array<string>, min_overlap_similarity_pct: number, ok: boolean, summary: Object }>}
   */
  static async checkOverlapSimilarity (arg0_ind_cfg, arg1_nc_handle, arg2_ctx) {
    //Convert from parameters
    let ind_cfg = arg0_ind_cfg;
    let nc = arg1_nc_handle;
    let ctx = arg2_ctx;

    //Declare local instance variables
    let breakpoints = (ind_cfg.id === "shifting") ? ctx.cfg.audit.shifting_breakpoints : ctx.cfg.audit.common_breakpoints;
    let by_year = {};
    let findings = [];
    let handles = await D_AuditHelpers.openHydeHandles(ind_cfg, ctx);
    let min_req = ctx.cfg.audit.min_overlap_similarity_pct;
    let min_sim = 100.0;
    let worst_year = null;

    for (let i = 0; i < breakpoints.length; i++) {
      let yr = breakpoints[i];
      let t_idx = ctx.hol_years.indexOf(yr);
      if (t_idx === -1) continue;

      let hol_slice = nc.getSlice(ind_cfg.var_name, [[t_idx, t_idx + 1], [0, 2160], [0, 4320]]);
      let hyde_slice = D_AuditHelpers.loadHydeReferenceSlice(ind_cfg, yr, ctx, handles);
      let la_slice = ctx.getLandAreaSlice(yr);

      if (!hyde_slice) {
        findings.push(`Missing HYDE reference slice for '${ind_cfg.id}' at breakpoint ${yr}`);
        continue;
      }

      if (ind_cfg.id === "shifting") {
        let m = D_AuditHelpers.computeShiftingBlockAndDownscaleMetrics(hol_slice, hyde_slice, la_slice, ctx.hyde_maxln);
        let m3 = D_AuditHelpers.computeBlockOverlapMetrics(hol_slice, hyde_slice, la_slice, ctx.hyde_maxln, 36);
        let lm = D_AuditHelpers.computeLandmassAndCountrySimilarity(hol_slice, hyde_slice, la_slice, ctx.hyde_maxln, ctx.hyde_iso);
        m.macro3_l1_similarity_pct = Number(m3.l1_similarity_pct.toFixed(3));
        m.landmass_l1_similarity_pct = Number(lm.landmass_l1_similarity_pct.toFixed(3));
        by_year[String(yr)] = m;
        if (m.populated_blocks > 0 && m.block_sum_hyde_km2 >= 50.0) {
          let sim_eff = m.block_l1_similarity_pct;
          if (sim_eff < min_sim) {
            min_sim = sim_eff;
            worst_year = yr;
          }
          let min_iou_005 = ctx.cfg.audit.min_coverage_iou_005_pct || 95.0;
          if (m.block_coverage_iou_pct < min_iou_005)
            findings.push(`Shifting 1-deg block IoU at ${yr}: ${m.block_coverage_iou_pct.toFixed(2)}% < ${min_iou_005}%`);
          if (m.block_spillover_pct > 2.0)
            findings.push(`Shifting 1-deg block spillover at ${yr}: ${m.block_spillover_pct.toFixed(2)}% > 2.0%`);
          if (yr >= 1950 && m.mean_within_block_std <= 0.0)
            findings.push(`Shifting 5-arcminute downscaling failure at ${yr}: mean_within_block_std=${m.mean_within_block_std}`);
          if (yr >= 1950 && m.seam_reduction_pct < 20.0)
            findings.push(`Shifting 1-degree seam reduction failure at ${yr}: seam_reduction_pct=${m.seam_reduction_pct.toFixed(2)}% < 20.0%`);
        }
      } else {
        let m = D_AuditHelpers.computeOverlapMetrics(hol_slice, hyde_slice, la_slice, ctx.hyde_maxln);
        let lm = D_AuditHelpers.computeLandmassAndCountrySimilarity(hol_slice, hyde_slice, la_slice, ctx.hyde_maxln, ctx.hyde_iso);
        let min_iou_001 = ctx.cfg.audit.min_coverage_iou_001_pct || 90.0;
        let min_iou_005 = ctx.cfg.audit.min_coverage_iou_005_pct || 95.0;
        let min_r = ctx.cfg.audit.min_pearson_r || 0.97;
        m.landmass_l1_similarity_pct = Number(lm.landmass_l1_similarity_pct.toFixed(3));
        m.country_l1_similarity_pct = Number(lm.country_l1_similarity_pct.toFixed(3));
        by_year[String(yr)] = m;

        if (m.n_overlap > 0 && m.sum_hyde_overlap_km2 >= 50.0) {
          let sim_eff = m.l1_similarity_pct;
          if (sim_eff < min_sim) {
            min_sim = sim_eff;
            worst_year = yr;
          }
          if (m.n_gt005 >= 100) {
            if (m.coverage_iou_005_pct < min_iou_005)
              findings.push(`Core coverage IoU(0.05 km2) at ${yr}: ${m.coverage_iou_005_pct.toFixed(2)}% < ${min_iou_005}%`);
          } else if (m.coverage_iou_001_pct < min_iou_001) {
            findings.push(`Core coverage IoU(0.01 km2) at ${yr}: ${m.coverage_iou_001_pct.toFixed(2)}% < ${min_iou_001}%`);
          }
          if (m.pearson_r < min_r)
            findings.push(`Core Pearson r at ${yr}: ${m.pearson_r.toFixed(4)} < ${min_r}`);
        }
      }
    }

    let handle_keys = Object.keys(handles);
    for (let i = 0; i < handle_keys.length; i++) {
      if (handles[handle_keys[i]]) handles[handle_keys[i]].close();
    }

    if (min_sim < min_req)
      findings.push(`Overlap L1 similarity ${min_sim.toFixed(3)}% < ${min_req.toFixed(1)}% at year ${worst_year}`);

    //Return statement
    return {
      findings: findings,
      min_overlap_similarity_pct: Number(min_sim.toFixed(3)),
      ok: findings.length === 0,
      summary: {
        by_year: by_year,
        min_overlap_similarity_pct: Number(min_sim.toFixed(3)),
        worst_year: worst_year,
      },
    };
  }

  /**
   * Checks physical invariants (0 NaN, 0 Inf, 0 negative, val == 0 on la <= 0, val <= la + 1e-4)
   * across all canonical breakpoints + 2026.
   *
   * @param {Object} arg0_ind_cfg
   * @param {Object} arg1_nc_handle
   * @param {Object} arg2_ctx
   *
   * @returns {{ findings: Array<string>, ok: boolean, summary: Object }}
   */
  static checkPhysicalInvariants (arg0_ind_cfg, arg1_nc_handle, arg2_ctx) {
    //Convert from parameters
    let ind_cfg = arg0_ind_cfg;
    let nc = arg1_nc_handle;
    let ctx = arg2_ctx;

    //Declare local instance variables
    let bp_set = new Set(ctx.cfg.audit.common_breakpoints.concat(ctx.cfg.audit.shifting_breakpoints, [2026]));
    let bp_years = Array.from(bp_set).sort((arg0_a, arg1_b) => arg0_a - arg1_b);
    let findings = [];
    let inf_total = 0;
    let max_over_la_km2 = 0.0;
    let nan_total = 0;
    let neg_total = 0;
    let over_la_total = 0;
    let sea_ice_nonzero_total = 0;

    for (let i = 0; i < bp_years.length; i++) {
      let yr = bp_years[i];
      let t_idx = ctx.hol_years.indexOf(yr);
      if (t_idx === -1) continue;

      let la = ctx.getLandAreaSlice(yr);
      let slice = nc.getSlice(ind_cfg.var_name, [[t_idx, t_idx + 1], [0, 2160], [0, 4320]]);

      for (let p = 0; p < slice.length; p++) {
        let v = slice[p];
        if (Number.isNaN(v)) {
          nan_total++;
          continue;
        }
        if (!Number.isFinite(v)) {
          inf_total++;
          continue;
        }
        if (v < 0.0) neg_total++;

        let la_p = la[p];
        if (la_p <= 0.0) {
          if (v !== 0.0) sea_ice_nonzero_total++;
        } else if (v > la_p + 1e-4) {
          over_la_total++;
          let exc = v - la_p;
          if (exc > max_over_la_km2) max_over_la_km2 = exc;
        }
      }
    }

    if (nan_total > 0) findings.push(`Physical invariant failed: ${nan_total} NaN pixel(s) across breakpoints`);
    if (inf_total > 0) findings.push(`Physical invariant failed: ${inf_total} Inf pixel(s) across breakpoints`);
    if (neg_total > 0) findings.push(`Physical invariant failed: ${neg_total} negative pixel(s) across breakpoints`);
    if (sea_ice_nonzero_total > 0) findings.push(`Physical invariant failed: ${sea_ice_nonzero_total} non-zero pixel(s) on sea/glacier (land_area <= 0)`);
    if (over_la_total > 0) findings.push(`Physical invariant failed: ${over_la_total} pixel(s) exceed land_area + 1e-4 (max excess=${max_over_la_km2.toFixed(6)} km2)`);

    //Return statement
    return {
      findings: findings,
      ok: findings.length === 0,
      summary: {
        checked_years: bp_years,
        inf_count: inf_total,
        max_over_la_km2: max_over_la_km2,
        nan_count: nan_total,
        negative_count: neg_total,
        over_la_count: over_la_total,
        sea_ice_nonzero_count: sea_ice_nonzero_total,
      },
    };
  }

  /**
   * Verifies pre-settlement zeroing and post-settlement presence for the 11 canonical SIDS regions,
   * plus 2025->2026 global continuity.
   *
   * @param {Object} arg0_ind_cfg
   * @param {Object} arg1_nc_handle
   * @param {Object} arg2_ctx
   *
   * @returns {{ findings: Array<string>, ok: boolean, summary: Object }}
   */
  static checkSidsAnd2026Continuity (arg0_ind_cfg, arg1_nc_handle, arg2_ctx) {
    //Convert from parameters
    let ind_cfg = arg0_ind_cfg;
    let nc = arg1_nc_handle;
    let ctx = arg2_ctx;

    //Declare local instance variables
    let ext_iso = ctx.ext_iso;
    let findings = [];
    let hol_years = ctx.hol_years;
    let idx_2025 = hol_years.indexOf(2025);
    let idx_2026 = hol_years.indexOf(2026);
    let pixel_sids_idx = ctx.sids_map.pixel_sids_idx;
    let regions = ctx.sids_map.regions;
    let sids_names = ["Maldives", "Micronesia", "Seychelles", "Mauritius", "Marshall_Islands", "Kiribati", "Fiji", "Bermuda", "Singapore", "Malta", "Bahrain"];
    let sids_report = {};
    let slice_2025 = nc.getSlice(ind_cfg.var_name, [[idx_2025, idx_2025 + 1], [0, 2160], [0, 4320]]);
    let slice_2026 = nc.getSlice(ind_cfg.var_name, [[idx_2026, idx_2026 + 1], [0, 2160], [0, 4320]]);
    let sum_2025 = 0.0;
    let sum_2026 = 0.0;

    for (let i = 0; i < slice_2025.length; i++) {
      sum_2025 += slice_2025[i];
      sum_2026 += slice_2026[i];
    }

    let ratio_2026 = (sum_2025 > 0.0) ? (sum_2026/sum_2025) : 1.0;
    if (sum_2025 >= 10.0) {
      if (ratio_2026 < 0.95 || ratio_2026 > 1.05)
        findings.push(`2025->2026 global continuity out of bounds: sum_2026/sum_2025=${ratio_2026.toFixed(4)} (expected [0.95, 1.05])`);
    } else if (Math.abs(sum_2026 - sum_2025) > 1.0) {
      findings.push(`2025->2026 global continuity out of bounds: |sum_2026 - sum_2025|=${Math.abs(sum_2026 - sum_2025).toFixed(4)} > 1.0 km2`);
    }

    let pre_cache = new Map();
    for (let s = 0; s < sids_names.length; s++) {
      let name = sids_names[s];
      let r_idx = regions.findIndex((arg0_r) => arg0_r.name === name);
      if (r_idx === -1) {
        findings.push(`Missing SIDS definition '${name}' in landuse_config.json5`);
        continue;
      }

      let reg = regions[r_idx];
      let pre_years = hol_years.filter((arg0_y) => arg0_y < reg.settlement_year);
      let pre_yr = (pre_years.length > 0) ? pre_years[pre_years.length - 1] : null;
      let pre_idx = (pre_yr !== null) ? hol_years.indexOf(pre_yr) : -1;

      if (pre_idx !== -1 && !pre_cache.has(pre_idx))
        pre_cache.set(pre_idx, nc.getSlice(ind_cfg.var_name, [[pre_idx, pre_idx + 1], [0, 2160], [0, 4320]]));
      let pre_slice = (pre_idx !== -1) ? pre_cache.get(pre_idx) : null;

      let px_iso = [];
      let px_box = [];
      for (let i = 0; i < pixel_sids_idx.length; i++) {
        if (pixel_sids_idx[i] === r_idx) {
          px_box.push(i);
          if (ext_iso[i] === reg.iso_num) px_iso.push(i);
        }
      }
      let px_use = (px_iso.length > 0) ? px_iso : px_box;
      let pre_sum = 0.0;
      let sum25 = 0.0;
      for (let k = 0; k < px_use.length; k++) {
        let p = px_use[k];
        if (pre_slice) pre_sum += pre_slice[p];
        sum25 += slice_2025[p];
      }

      let dossier_entry = ctx.sids_dossier[name] || null;
      let applicable = D_AuditHelpers.isSidsIndicatorApplicable(ind_cfg.id, dossier_entry);
      if (pre_slice && pre_sum > 1e-6)
        findings.push(`SIDS '${name}' non-zero pre-settlement at ${pre_yr} (< ${reg.settlement_year}): ${pre_sum.toFixed(4)} km2`);
      if (applicable && sum25 <= 0.0)
        findings.push(`SIDS '${name}' missing post-settlement 2025 area for applicable indicator '${ind_cfg.id}'`);

      sids_report[name] = {
        applicable_2025: applicable,
        pre_settlement_km2: Number(pre_sum.toFixed(6)),
        pre_settlement_year: pre_yr,
        settlement_year: reg.settlement_year,
        sum_2025_km2: Number(sum25.toFixed(4)),
      };
    }

    //Return statement
    return {
      findings: findings,
      ok: findings.length === 0,
      summary: {
        continuity_2025_2026_ratio: Number(ratio_2026.toFixed(5)),
        sids: sids_report,
        sum_2025_km2: Number(sum_2025.toFixed(2)),
        sum_2026_km2: Number(sum_2026.toFixed(2)),
      },
    };
  }

  /**
   * Parses CLI flags (--indicator=<id>, --all, --mark-visual-verified).
   *
   * @param {Array<string>} arg0_argv
   * @param {Object} arg1_cfg
   *
   * @returns {{ mark_visual_verified: boolean, targets: Array<Object> }}
   */
  static parseCliArgs (arg0_argv, arg1_cfg) {
    //Convert from parameters
    let argv = arg0_argv;
    let cfg = arg1_cfg;

    //Declare local instance variables
    let ind_arg = argv.find((arg0_s) => arg0_s.startsWith("--indicator="));
    let mark_visual_verified = argv.includes("--mark-visual-verified");
    let target_ids = null;

    if (ind_arg) {
      let token = ind_arg.slice("--indicator=".length).trim();
      if (token && token !== "all")
        target_ids = token.split(",").map((arg0_s) => arg0_s.trim()).filter(Boolean);
    }

    let targets = target_ids
      ? cfg.indicators.filter((arg0_item) => target_ids.includes(arg0_item.id))
      : cfg.indicators.slice();

    //Return statement
    return {
      mark_visual_verified: mark_visual_verified,
      targets: targets,
    };
  }

  /**
   * CLI entrypoint: loads shared audit context and evaluates all requested indicators.
   *
   * @returns {Promise<void>}
   */
  static async run () {
    //Declare local instance variables
    let base_dir = path.resolve(__dirname, "..", "..");
    let ctx = await D_AuditHelpers.loadAuditContext(base_dir);
    let parsed = this.parseCliArgs(process.argv.slice(2), ctx.cfg);
    let any_failed = false;

    if (parsed.targets.length === 0) {
      console.error("[D_audit] No matching indicators found for CLI arguments.");
      process.exitCode = 1;
      return;
    }

    if (parsed.targets.length > 1) {
      ctx.nc_la.close();
      let n_workers = Math.min(6, parsed.targets.length);
      let buckets = Array.from({ length: n_workers }, () => []);
      for (let i = 0; i < parsed.targets.length; i++)
        buckets[i % n_workers].push(parsed.targets[i].id);

      let results = [];
      await Promise.all(buckets.map((arg0_ids) => new Promise((resolve, reject) => {
        let w = new Worker(__filename, {
          workerData: { mark_visual_verified: parsed.mark_visual_verified, target_ids: arg0_ids },
        });
        w.on("message", (arg0_msg) => {
          if (arg0_msg.type === "done") results.push(...arg0_msg.reports);
          else if (arg0_msg.type === "error") reject(new Error(arg0_msg.err));
        });
        w.on("error", reject);
        w.on("exit", (arg0_c) => { if (arg0_c === 0) resolve(); else reject(new Error(`Audit worker exited ${arg0_c}`)); });
      })));

      let order_map = new Map(parsed.targets.map((arg0_t, arg1_idx) => [arg0_t.id, arg1_idx]));
      results.sort((arg0_a, arg1_b) => order_map.get(arg0_a.indicator) - order_map.get(arg1_b.indicator));

      for (let i = 0; i < results.length; i++) {
        let res = results[i];
        console.log(
          `[D_audit]   ${res.indicator}: passed=${res.passed} | min_overlap=${res.min_overlap_similarity_pct}% | coast_ratio=${res.marginal_coast_ratio} | max_jump=${res.max_boundary_jump} | findings=${res.findings.length}`
        );
        if (!res.passed) {
          any_failed = true;
          for (let k = 0; k < res.findings.length; k++)
            console.log(`[D_audit]     FINDING: ${res.findings[k]}`);
        }
      }
      if (any_failed) process.exitCode = 1;
      return;
    }

    for (let i = 0; i < parsed.targets.length; i++) {
      let ind = parsed.targets[i];
      console.log(`[D_audit] Auditing '${ind.id}' ...`);
      let res = await this.auditIndicator(ind, ctx, { mark_visual_verified: parsed.mark_visual_verified });
      console.log(
        `[D_audit]   ${ind.id}: passed=${res.passed} | min_overlap=${res.min_overlap_similarity_pct}% | coast_ratio=${res.marginal_coast_ratio} | max_jump=${res.max_boundary_jump} | findings=${res.findings.length}`
      );
      if (!res.passed) {
        any_failed = true;
        for (let k = 0; k < res.findings.length; k++)
          console.log(`[D_audit]     FINDING: ${res.findings[k]}`);
      }
    }

    ctx.nc_la.close();
    if (any_failed) process.exitCode = 1;
  }

  /**
   * Worker thread entrypoint for parallel `--all` auditing across 6 threads.
   *
   * @returns {Promise<void>}
   */
  static async runWorker () {
    //Declare local instance variables
    let base_dir = path.resolve(__dirname, "..", "..");
    let ctx = await D_AuditHelpers.loadAuditContext(base_dir);
    let ids = workerData.target_ids || [];
    let mark_vis = Boolean(workerData.mark_visual_verified);
    let reports = [];

    try {
      for (let i = 0; i < ids.length; i++) {
        let ind = ctx.cfg.indicators.find((arg0_x) => arg0_x.id === ids[i]);
        if (!ind) continue;
        let res = await this.auditIndicator(ind, ctx, { mark_visual_verified: mark_vis });
        reports.push(res);
      }
      parentPort.postMessage({ reports: reports, type: "done" });
    } finally {
      ctx.nc_la.close();
    }
  }
}

if (!isMainThread) {
  D_AuditLanduse.runWorker().catch((arg0_err) => {
    parentPort.postMessage({ err: (arg0_err && arg0_err.stack) ? arg0_err.stack : String(arg0_err), type: "error" });
    process.exit(1);
  });
} else if (require.main === module) {
  D_AuditLanduse.run().catch((arg0_err) => {
    console.error("[D_audit] Fatal error:", arg0_err);
    process.exit(1);
  });
}

module.exports = D_AuditLanduse;
