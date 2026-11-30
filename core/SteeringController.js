"use strict";

let fs = require("node:fs");
let path = require("node:path");

let GeoGridUtils = require("./GeoGridUtils");

/**
 * 4-Pass Steering Controller managing stop-hook locks, formalised specs,
 * extraction manifests, transform completion, and audit/rollback gates
 * for all 14 Hollinger land-use indicators.
 */
class SteeringController {
  /**
   * Advances an indicator from PASS_1_FORMALISE to PASS_2_EXTRACT after verifying spec.json and methodology.md.
   *
   * @param {string} arg0_indicator
   *
   * @returns {Object}
   */
  static advancePass1 (arg0_indicator) {
    //Convert from parameters
    let indicator = arg0_indicator;

    //Declare local instance variables
    let lock = this.readLock(indicator);
    let paths = GeoGridUtils.resolveLandusePaths(indicator);
    let spec_path = path.join(paths.steering_dir, "spec.json");
    let meth_path = path.join(paths.steering_dir, "methodology.md");

    if (!fs.existsSync(spec_path) || !fs.existsSync(meth_path)) {
      console.error(`[Steering] Cannot advance Pass 1 for '${indicator}': missing spec.json or methodology.md`);
      return { ok: false, reason: "missing_pass1_artefacts" };
    }

    let spec_obj = JSON.parse(fs.readFileSync(spec_path, "utf8"));
    if (!spec_obj.vision_notes || !spec_obj.hyde_chronology || !spec_obj.equation_summary) {
      console.error(`[Steering] Cannot advance Pass 1 for '${indicator}': spec.json missing vision_notes, hyde_chronology, or equation_summary`);
      return { ok: false, reason: "incomplete_spec_json" };
    }

    lock.state = "PASS_2_EXTRACT";
    lock.pass1_completed_at = new Date().toISOString();
    this.writeLock(indicator, lock);

    //Return statement
    return { ok: true, state: lock.state };
  }

  /**
   * Advances an indicator from PASS_2_EXTRACT to PASS_3_TRANSFORM after verifying extract_manifest.json.
   *
   * @param {string} arg0_indicator
   *
   * @returns {Object}
   */
  static advancePass2 (arg0_indicator) {
    //Convert from parameters
    let indicator = arg0_indicator;

    //Declare local instance variables
    let lock = this.readLock(indicator);
    let paths = GeoGridUtils.resolveLandusePaths(indicator);
    let manifest_path = path.join(paths.raw_dir, "extract_manifest.json");

    if (!fs.existsSync(manifest_path)) {
      console.error(`[Steering] Cannot advance Pass 2 for '${indicator}': missing ${manifest_path}`);
      return { ok: false, reason: "missing_extract_manifest" };
    }

    let manifest = JSON.parse(fs.readFileSync(manifest_path, "utf8"));
    if (!Array.isArray(manifest.datasets) || manifest.datasets.length === 0) {
      console.error(`[Steering] Cannot advance Pass 2 for '${indicator}': empty datasets in extract_manifest.json`);
      return { ok: false, reason: "empty_extract_manifest" };
    }

    lock.state = "PASS_3_TRANSFORM";
    lock.pass2_completed_at = new Date().toISOString();
    this.writeLock(indicator, lock);

    //Return statement
    return { ok: true, state: lock.state };
  }

  /**
   * Advances an indicator from PASS_3_TRANSFORM to PASS_4_AUDIT after verifying NetCDF-4 and 219 GeoPNGs.
   *
   * @param {string} arg0_indicator
   *
   * @returns {Object}
   */
  static advancePass3 (arg0_indicator) {
    //Convert from parameters
    let indicator = arg0_indicator;

    //Declare local instance variables
    let cfg = GeoGridUtils.loadConfig("landuse_config.json5");
    let ind_cfg = cfg.indicators.find((item) => item.id === indicator);
    let lock = this.readLock(indicator);
    let paths = GeoGridUtils.resolveLandusePaths(indicator);

    if (!ind_cfg) {
      console.error(`[Steering] Unknown indicator '${indicator}'`);
      return { ok: false, reason: "unknown_indicator" };
    }

    let nc_path = path.join(paths.exports_dir, ind_cfg.nc_filename);
    if (!fs.existsSync(nc_path)) {
      console.error(`[Steering] Cannot advance Pass 3 for '${indicator}': missing ${nc_path}`);
      return { ok: false, reason: "missing_export_nc" };
    }

    let png_count = 0;
    if (fs.existsSync(paths.rasters_dir))
      png_count = fs.readdirSync(paths.rasters_dir).filter((f) => f.endsWith(".png")).length;

    if (png_count !== 219) {
      console.error(`[Steering] Cannot advance Pass 3 for '${indicator}': found ${png_count} GeoPNGs, expected 219`);
      return { ok: false, reason: "incomplete_geopngs" };
    }

    lock.state = "PASS_4_AUDIT";
    lock.pass3_completed_at = new Date().toISOString();
    this.writeLock(indicator, lock);

    //Return statement
    return { ok: true, state: lock.state, png_count: png_count };
  }

  /**
   * Evaluates Pass-4 audit report for an indicator; either approves & lifts stop hook or rolls back to PASS_1_FORMALISE.
   *
   * @param {string} arg0_indicator
   * @param {Object} [arg1_audit_report]
   *
   * @returns {Object}
   */
  static evaluatePass4Audit (arg0_indicator, arg1_audit_report) {
    //Convert from parameters
    let indicator = arg0_indicator;
    let audit_report = arg1_audit_report ? arg1_audit_report : null;

    //Declare local instance variables
    let lock = this.readLock(indicator);
    let paths = GeoGridUtils.resolveLandusePaths(indicator);
    let report_path = path.join(paths.diagnostics_dir, "audit_report.json");
    let rollback_path = path.join(paths.steering_dir, "rollback_log.json");

    if (!audit_report) {
      if (!fs.existsSync(report_path)) {
        console.error(`[Steering] Missing audit_report.json for '${indicator}' at ${report_path}`);
        return { ok: false, reason: "missing_audit_report" };
      }
      audit_report = JSON.parse(fs.readFileSync(report_path, "utf8"));
    }

    if (audit_report.passed === true) {
      let cert_path = path.join(paths.diagnostics_dir, "audit_certificate.json");
      let cert = {
        approved_round: lock.round,
        checks_passed: audit_report.checks_passed || [],
        indicator: indicator,
        min_overlap_similarity_pct: audit_report.min_overlap_similarity_pct,
        marginal_coast_ratio: audit_report.marginal_coast_ratio,
        timestamp: new Date().toISOString(),
        visual_spots_verified: Boolean(audit_report.visual_spots_verified),
      };
      if (!fs.existsSync(paths.diagnostics_dir))
        fs.mkdirSync(paths.diagnostics_dir, { recursive: true });
      fs.writeFileSync(cert_path, JSON.stringify(cert, null, 2));

      lock.active = false;
      lock.state = "APPROVED";
      lock.findings = [];
      lock.approved_at = cert.timestamp;
      this.writeLock(indicator, lock);

      //Return statement
      return { ok: true, state: "APPROVED", round: lock.round };
    }

    let findings = Array.isArray(audit_report.findings) ? audit_report.findings : ["Failed Pass-4 quantitative or continuity audit"];
    let history = fs.existsSync(rollback_path) ? JSON.parse(fs.readFileSync(rollback_path, "utf8")) : [];
    history.push({
      failed_round: lock.round,
      findings: findings,
      metrics: audit_report.summary || {},
      rolled_back_at: new Date().toISOString(),
    });
    if (!fs.existsSync(paths.steering_dir))
      fs.mkdirSync(paths.steering_dir, { recursive: true });
    fs.writeFileSync(rollback_path, JSON.stringify(history, null, 2));

    lock.round = (lock.round || 1) + 1;
    lock.state = "PASS_1_FORMALISE";
    lock.active = true;
    lock.findings = findings;
    this.writeLock(indicator, lock);

    //Return statement
    return { ok: false, state: "PASS_1_FORMALISE", round: lock.round, findings: findings };
  }

  /**
   * Initialises 4-pass steering lock files and directories for all 14 land-use indicators.
   *
   * @param {Object} [arg0_options]
   *  @param {boolean} [arg0_options.force=false]
   *
   * @returns {Array<Object>}
   */
  static initAllLocks (arg0_options) {
    //Convert from parameters
    let options = arg0_options ? arg0_options : {};

    //Initialise options
    if (options.force === undefined) options.force = false;

    //Declare local instance variables
    let cfg = GeoGridUtils.loadConfig("landuse_config.json5");
    let created = [];

    for (let i = 0; i < cfg.indicators.length; i++) {
      let ind = cfg.indicators[i];
      let paths = GeoGridUtils.resolveLandusePaths(ind.id);
      let lock_path = path.join(paths.stop_hooks_dir, `${ind.id}.lock.json`);

      if (!fs.existsSync(paths.stop_hooks_dir))
        fs.mkdirSync(paths.stop_hooks_dir, { recursive: true });
      if (!fs.existsSync(paths.steering_dir))
        fs.mkdirSync(paths.steering_dir, { recursive: true });
      if (!fs.existsSync(paths.diagnostics_dir))
        fs.mkdirSync(paths.diagnostics_dir, { recursive: true });

      if (fs.existsSync(lock_path) && !options.force) {
        created.push(JSON.parse(fs.readFileSync(lock_path, "utf8")));
        continue;
      }

      let lock_obj = {
        active: true,
        auditor_id: "",
        extractor_id: "",
        family: ind.family,
        findings: [],
        formaliser_id: "",
        indicator: ind.id,
        nc_filename: ind.nc_filename,
        round: 1,
        state: "PASS_1_FORMALISE",
        updated_at: new Date().toISOString(),
        worker_id: "",
        workflow: "four_pass",
      };
      fs.writeFileSync(lock_path, JSON.stringify(lock_obj, null, 2));
      created.push(lock_obj);
    }

    //Return statement
    return created;
  }

  /**
   * Prints a tabular steering status dashboard across all 14 indicators.
   */
  static printDashboard () {
    //Declare local instance variables
    let cfg = GeoGridUtils.loadConfig("landuse_config.json5");

    console.log("=== Hollinger Land-Use 4-Pass Steering Dashboard ===");
    for (let i = 0; i < cfg.indicators.length; i++) {
      let ind = cfg.indicators[i];
      let lock = this.readLock(ind.id);
      if (!lock) {
        console.log(`  ${ind.id.padEnd(16)} | UNINITIALISED`);
        continue;
      }
      let f_count = Array.isArray(lock.findings) ? lock.findings.length : 0;
      console.log(`  ${ind.id.padEnd(16)} | state=${String(lock.state).padEnd(17)} | round=${lock.round} | active=${lock.active} | findings=${f_count}`);
    }
  }

  /**
   * Reads an indicator's steering lock file.
   *
   * @param {string} arg0_indicator
   *
   * @returns {Object|null}
   */
  static readLock (arg0_indicator) {
    //Convert from parameters
    let indicator = arg0_indicator;

    //Declare local instance variables
    let paths = GeoGridUtils.resolveLandusePaths(indicator);
    let lock_path = path.join(paths.stop_hooks_dir, `${indicator}.lock.json`);

    if (!fs.existsSync(lock_path)) return null;

    //Return statement
    return JSON.parse(fs.readFileSync(lock_path, "utf8"));
  }

  /**
   * Records Pass-1 formalised spec.json and methodology.md for an indicator.
   *
   * @param {string} arg0_indicator
   * @param {Object} arg1_spec_obj
   * @param {string} arg2_methodology_md
   */
  static recordPass1Spec (arg0_indicator, arg1_spec_obj, arg2_methodology_md) {
    //Convert from parameters
    let indicator = arg0_indicator;
    let spec_obj = arg1_spec_obj;
    let methodology_md = arg2_methodology_md;

    //Declare local instance variables
    let paths = GeoGridUtils.resolveLandusePaths(indicator);

    if (!fs.existsSync(paths.steering_dir))
      fs.mkdirSync(paths.steering_dir, { recursive: true });
    fs.writeFileSync(path.join(paths.steering_dir, "spec.json"), JSON.stringify(spec_obj, null, 2));
    fs.writeFileSync(path.join(paths.steering_dir, "methodology.md"), methodology_md);
  }

  /**
   * Records Pass-2 extraction manifest in landuse/1.raw_data/extract_manifest.json.
   *
   * @param {Object} arg0_manifest_obj
   */
  static recordPass2Extract (arg0_manifest_obj) {
    //Convert from parameters
    let manifest_obj = arg0_manifest_obj;

    //Declare local instance variables
    let paths = GeoGridUtils.resolveLandusePaths("cropland");

    if (!fs.existsSync(paths.raw_dir))
      fs.mkdirSync(paths.raw_dir, { recursive: true });
    fs.writeFileSync(path.join(paths.raw_dir, "extract_manifest.json"), JSON.stringify(manifest_obj, null, 2));
  }

  /**
   * Reopens an APPROVED (or active) indicator lock to PASS_1_FORMALISE (round + 1)
   * for targeted methodology remediation, logging the reason in rollback_log.json.
   *
   * @param {string} arg0_indicator
   * @param {string} [arg1_reason]
   *
   * @returns {Object}
   */
  static reopenForRemediation (arg0_indicator, arg1_reason) {
    //Convert from parameters
    let indicator = arg0_indicator;
    let reason = arg1_reason ? arg1_reason : "Targeted spatial artefact remediation requested";

    //Declare local instance variables
    let lock = this.readLock(indicator);
    if (!lock) {
      console.error(`[Steering] No lock found for '${indicator}'. Run --init first.`);
      return { ok: false, reason: "missing_lock" };
    }

    let paths = GeoGridUtils.resolveLandusePaths(indicator);
    let rollback_path = path.join(paths.steering_dir, "rollback_log.json");
    let history = fs.existsSync(rollback_path) ? JSON.parse(fs.readFileSync(rollback_path, "utf8")) : [];

    history.push({
      failed_round: lock.round,
      findings: [reason],
      metrics: { reopened_manually: true },
      rolled_back_at: new Date().toISOString(),
    });
    if (!fs.existsSync(paths.steering_dir))
      fs.mkdirSync(paths.steering_dir, { recursive: true });
    fs.writeFileSync(rollback_path, JSON.stringify(history, null, 2));

    lock.round = (lock.round || 1) + 1;
    lock.state = "PASS_1_FORMALISE";
    lock.active = true;
    lock.findings = [reason];
    this.writeLock(indicator, lock);

    //Return statement
    return { ok: true, round: lock.round, state: lock.state };
  }

  /**
   * CLI entrypoint for SteeringController.
   */
  static runCli () {
    //Declare local instance variables
    let args = process.argv.slice(2);
    let cfg = GeoGridUtils.loadConfig("landuse_config.json5");
    let resolveTargets = (arg0_token) => {
      if (!arg0_token || arg0_token === "all" || arg0_token === "--all")
        return cfg.indicators.map((item) => item.id);
      return arg0_token.split(",").map((s) => s.trim()).filter(Boolean);
    };

    if (args.includes("--init")) {
      let force = args.includes("--force");
      let created = this.initAllLocks({ force: force });
      console.log(`[Steering] Initialised ${created.length} landuse steering lock(s).`);
      this.printDashboard();
      return;
    }

    if (args.includes("--status")) {
      this.printDashboard();
      return;
    }

    let reopen_idx = args.indexOf("--reopen");
    if (reopen_idx !== -1) {
      let targets = resolveTargets(args[reopen_idx + 1]);
      for (let i = 0; i < targets.length; i++) {
        let res = this.reopenForRemediation(targets[i], "Historical border discontinuity & coarse block artefact remediation");
        console.log(`[Steering] Reopen (${targets[i]}):`, JSON.stringify(res));
        if (!res.ok) process.exitCode = 1;
      }
      return;
    }

    let adv1_idx = args.indexOf("--advance-pass1");
    if (adv1_idx !== -1) {
      let targets = resolveTargets(args[adv1_idx + 1]);
      for (let i = 0; i < targets.length; i++) {
        let res = this.advancePass1(targets[i]);
        console.log(`[Steering] Pass1 -> Pass2 (${targets[i]}):`, JSON.stringify(res));
        if (!res.ok) process.exitCode = 1;
      }
      return;
    }

    let adv2_idx = args.indexOf("--advance-pass2");
    if (adv2_idx !== -1) {
      let targets = resolveTargets(args[adv2_idx + 1]);
      for (let i = 0; i < targets.length; i++) {
        let res = this.advancePass2(targets[i]);
        console.log(`[Steering] Pass2 -> Pass3 (${targets[i]}):`, JSON.stringify(res));
        if (!res.ok) process.exitCode = 1;
      }
      return;
    }

    let adv3_idx = args.indexOf("--advance-pass3");
    if (adv3_idx !== -1) {
      let targets = resolveTargets(args[adv3_idx + 1]);
      for (let i = 0; i < targets.length; i++) {
        let res = this.advancePass3(targets[i]);
        console.log(`[Steering] Pass3 -> Pass4 (${targets[i]}):`, JSON.stringify(res));
        if (!res.ok) process.exitCode = 1;
      }
      return;
    }

    let eval_idx = args.indexOf("--evaluate-audit");
    if (eval_idx !== -1) {
      let targets = resolveTargets(args[eval_idx + 1]);
      for (let i = 0; i < targets.length; i++) {
        let res = this.evaluatePass4Audit(targets[i]);
        console.log(`[Steering] Pass4 Audit (${targets[i]}):`, JSON.stringify(res));
        if (!res.ok) process.exitCode = 1;
      }
      return;
    }

    this.printDashboard();
  }

  /**
   * Writes an updated lock file to disk.
   *
   * @param {string} arg0_indicator
   * @param {Object} arg1_lock_obj
   */
  static writeLock (arg0_indicator, arg1_lock_obj) {
    //Convert from parameters
    let indicator = arg0_indicator;
    let lock_obj = arg1_lock_obj;

    //Declare local instance variables
    let paths = GeoGridUtils.resolveLandusePaths(indicator);
    let lock_path = path.join(paths.stop_hooks_dir, `${indicator}.lock.json`);

    lock_obj.updated_at = new Date().toISOString();
    fs.writeFileSync(lock_path, JSON.stringify(lock_obj, null, 2));
  }
}

if (require.main === module) {
  SteeringController.runCli();
}

module.exports = SteeringController;
