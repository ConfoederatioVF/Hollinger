"use strict";

let fs = require("node:fs");
let path = require("node:path");

/**
 * End-to-end Pass-2/3/4 orchestrator for the landuse_Hollinger reconstruction pipeline.
 * Runs B (spatial priors), C1 (uopp), C2 (cropland suite), C3 (grazing suite), C4 (shifting),
 * and D (quantitative & continuity audit, if present), supporting --only=... and --skip=... flags.
 */
class LandusePipeline {
  /**
   * Parses --only=... and --skip=... CLI arguments into normalised uppercase Sets.
   *
   * @param {Array<string>} arg0_argv
   *
   * @returns {{ only_set: Set<string>|null, skip_set: Set<string> }}
   */
  static parseCliFlags (arg0_argv) {
    //Convert from parameters
    let argv = Array.isArray(arg0_argv) ? arg0_argv : [];

    //Declare local instance variables
    let only_arg = argv.find((arg0_a) => arg0_a.startsWith("--only="));
    let only_set = only_arg ? new Set(only_arg.slice(7).toUpperCase().split(",").filter(Boolean)) : null;
    let skip_arg = argv.find((arg0_a) => arg0_a.startsWith("--skip="));
    let skip_set = skip_arg ? new Set(skip_arg.slice(7).toUpperCase().split(",").filter(Boolean)) : new Set();

    //Return statement
    return {
      only_set: only_set,
      skip_set: skip_set,
    };
  }

  /**
   * Executes pipeline steps B, C1, C2, C3, C4, and D in strict dependency order.
   *
   * @param {Object} [arg0_options]
   *  @param {Array<string>} [arg0_options.argv]
   *
   * @returns {Promise<void>}
   */
  static async run (arg0_options) {
    //Convert from parameters
    let options = arg0_options ? arg0_options : {};

    //Declare local instance variables
    let argv = options.argv ? options.argv : process.argv;
    let flags = this.parseCliFlags(argv);
    let steps = [
      { code: "B", file: "B_build_spatial_priors.js", name: "Build Spatial Priors & Cached Masks", optional: false },
      { code: "C1", file: "C1_transform_uopp.js", name: "Transform Urban Built-Up Area (uopp)", optional: false },
      { code: "C2", file: "C2_transform_cropland_suite.js", name: "Transform Cropland Suite (ir/rf rice/norice + totals)", optional: false },
      { code: "C3", file: "C3_transform_grazing_suite.js", name: "Transform Grazing Suite (pasture, rangeland, conv_rangeland, grazing)", optional: false },
      { code: "C4", file: "C4_transform_shifting.js", name: "Transform Shifting Cultivation (5-arcmin pycnophylactic)", optional: false },
      { code: "D", file: "D_audit_landuse.js", name: "Audit Land-Use Suite & Accounting Identities", optional: true },
    ];
    let t0 = Date.now();

    for (let i = 0; i < steps.length; i++) {
      let step = steps[i];
      if (flags.only_set && !flags.only_set.has(step.code)) continue;
      if (flags.skip_set.has(step.code)) continue;

      await this.runStep(step);
    }

    console.log(`[LandusePipeline] All requested steps completed in ${((Date.now() - t0)/1000).toFixed(1)}s.`);
  }

  /**
   * Resolves and executes a single pipeline step module.
   *
   * @param {Object} arg0_step
   *
   * @returns {Promise<void>}
   */
  static async runStep (arg0_step) {
    //Convert from parameters
    let step = arg0_step;

    //Declare local instance variables
    let step_path = path.join(__dirname, step.file);

    if (!fs.existsSync(step_path)) {
      if (step.optional) {
        console.log(`[LandusePipeline] Skipping optional step ${step.code} (${step.file} not present).`);
        return;
      }
      console.error(`[LandusePipeline] Required step ${step.code} missing: ${step_path}`);
      process.exitCode = 1;
      return;
    }

    let step_mod = require(step_path);
    let ts = Date.now();

    console.log(`\n========== STEP ${step.code}: ${step.name} ==========`);
    await step_mod.run();
    console.log(`========== STEP ${step.code} COMPLETE (${((Date.now() - ts)/1000).toFixed(1)}s) ==========\n`);
  }
}

if (require.main === module) {
  LandusePipeline.run().catch((arg0_err) => {
    console.error("[LandusePipeline] Fatal error:", arg0_err);
    process.exit(1);
  });
}

module.exports = LandusePipeline;
