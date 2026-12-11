//Import libraries
let step_a = require("./A_acquire_sources.js");
let step_b = require("./B_build_dynamic_biomes_and_masks.js");
let step_c = require("./C_classify_anthromes.js");

/**
 * End-to-end orchestrator for the Anthromes indicator pipeline (`--only=` / `--skip=`).
 * @alias anthromes_run_pipeline.main
 *
 * @returns {Promise<void>}
 */
async function main () {
  let args = process.argv.slice(2);
  let only_arg = "";
  let skip_arg = "";

  for (let i = 0; i < args.length; i++) {
    if (args[i].startsWith("--only=")) only_arg = args[i].slice(7);
    else if (args[i] === "--only" && i + 1 < args.length) only_arg = args[++i];
    else if (args[i].startsWith("--skip=")) skip_arg = args[i].slice(7);
    else if (args[i] === "--skip" && i + 1 < args.length) skip_arg = args[++i];
  }

  let only_set = new Set(only_arg.split(",").map((s) => s.trim().toUpperCase()).filter(Boolean));
  let skip_set = new Set(skip_arg.split(",").map((s) => s.trim().toUpperCase()).filter(Boolean));
  let steps = [
    ["A", "Acquire sources", step_a.main],
    ["B", "Build dynamic biomes and masks", step_b.main],
    ["C", "Classify anthromes & write outputs", step_c.main]
  ];
  let t0 = Date.now();

  for (let i = 0; i < steps.length; i++) {
    let [code, label, fn] = steps[i];
    if (only_set.size > 0 && !only_set.has(code)) continue;
    if (skip_set.has(code)) {
      console.log(`[SKIP] Step ${code}: ${label}`);
      continue;
    }
    console.log(`\n>>> Running Step ${code}: ${label}`);
    await fn();
  }

  console.log(`\nAnthromes pipeline finished in ${((Date.now() - t0)/1000).toFixed(1)}s`);
}

module.exports = { main: main };

if (require.main === module) {
  main().catch((e) => {
    console.error("[anthromes/run_pipeline] Failed:", e);
    process.exit(1);
  });
}
