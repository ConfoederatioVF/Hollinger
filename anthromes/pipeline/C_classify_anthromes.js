//Import libraries
let fs = require("node:fs");
let path = require("node:path");
let hc = require("../../core/hollinger_core.js");

let WIDTH_5M = 4320;
let HEIGHT_5M = 2160;
let TOTAL_5M = WIDTH_5M*HEIGHT_5M;

/**
 * Reads and linearly interpolates a HYDE 3.5 or Hollinger 2D float32 NetCDF slice.
 * @alias anthromes_C.readInterpolatedSlice
 *
 * @param {Object} arg0_nc_handle
 * @param {string} arg1_var_name
 * @param {number} arg2_idx0
 * @param {number} arg3_idx1
 * @param {number} arg4_weight
 *
 * @returns {Float32Array}
 */
function readInterpolatedSlice (arg0_nc_handle, arg1_var_name, arg2_idx0, arg3_idx1, arg4_weight) {
  //Convert from parameters
  let handle = arg0_nc_handle;
  let var_name = arg1_var_name;
  let idx0 = arg2_idx0;
  let idx1 = arg3_idx1;
  let weight = arg4_weight;

  //Declare local instance variables.
  let raw0 = handle.getSlice(var_name, [[idx0, idx0 + 1], [0, HEIGHT_5M], [0, WIDTH_5M]]);
  let out = new Float32Array(TOTAL_5M);

  //Function body
  if (idx0 === idx1 || weight <= 0.0) {
    for (let i = 0; i < TOTAL_5M; i++) {
      let v = raw0[i];
      out[i] = (Number.isFinite(v) && v > 0) ? v : 0;
    }
    return out;
  }

  let raw1 = handle.getSlice(var_name, [[idx1, idx1 + 1], [0, HEIGHT_5M], [0, WIDTH_5M]]);
  let w0 = 1.0 - weight;

  for (let i = 0; i < TOTAL_5M; i++) {
    let a = (Number.isFinite(raw0[i]) && raw0[i] > 0) ? raw0[i] : 0;
    let b = (Number.isFinite(raw1[i]) && raw1[i] > 0) ? raw1[i] : 0;
    out[i] = w0*a + weight*b;
  }

  //Return statement
  return out;
}

/**
 * Classifies one timestep index `ti` into a `Uint8Array(2160*4320)` Anthromes 12K grid.
 * @alias anthromes_C.classifyTimestep
 *
 * @param {number} arg0_ti
 * @param {Object} arg1_ctx
 *
 * @returns {Promise<Uint8Array>}
 */
async function classifyTimestep (arg0_ti, arg1_ctx) {
  //Convert from parameters
  let ti = arg0_ti;
  let ctx = arg1_ctx;

  //Declare local instance variables.
  let cfg = ctx.cfg;
  let cls_cfg = cfg.classification;
  let fusion_cfg = cfg.coastal_and_island_fusion;
  let m = ctx.mapping[ti];
  let y = Number(m.year);
  let idx0 = Number(m.idx0);
  let idx1 = Number(m.idx1);
  let weight = Number(m.weight);

  let la = ctx.ds_la.getSlice("land_area", [[ti, ti + 1], [0, HEIGHT_5M], [0, WIDTH_5M]]);
  let hlz = ctx.ds_hlz.getSlice("holdridge_lifezones", [[ti, ti + 1], [0, HEIGHT_5M], [0, WIDTH_5M]]);
  let out = new Uint8Array(TOTAL_5M);

  //Function body
  let crops_2d, grazing_2d, urban_2d, rice_2d, irri_2d, pop_2d;
  if (y > 2025) {
    crops_2d = readInterpolatedSlice(ctx.hol_ds.cropland, "cropland", ti, ti, 0.0);
    grazing_2d = readInterpolatedSlice(ctx.hol_ds.grazing, "grazing", ti, ti, 0.0);
    urban_2d = readInterpolatedSlice(ctx.hol_ds.uopp, "uopp", ti, ti, 0.0);
    rice_2d = readInterpolatedSlice(ctx.hol_ds.tot_rice, "tot_rice", ti, ti, 0.0);
    irri_2d = readInterpolatedSlice(ctx.hol_ds.tot_irri, "tot_irri", ti, ti, 0.0);
    let pop25 = readInterpolatedSlice(ctx.hyde_ds.population, "population", idx0, idx0, 0.0);
    pop_2d = new Float32Array(TOTAL_5M);
    for (let i = 0; i < TOTAL_5M; i++) pop_2d[i] = pop25[i]*ctx.pop_mult_2025_2026[i];
  } else {
    crops_2d = readInterpolatedSlice(ctx.hyde_ds.cropland, "cropland", idx0, idx1, weight);
    grazing_2d = readInterpolatedSlice(ctx.hyde_ds.grazing_land, "grazing_land", idx0, idx1, weight);
    urban_2d = readInterpolatedSlice(ctx.hyde_ds.urban_area, "urban_area", idx0, idx1, weight);
    rice_2d = readInterpolatedSlice(ctx.hyde_ds.total_rice, "total_rice", idx0, idx1, weight);
    irri_2d = readInterpolatedSlice(ctx.hyde_ds.total_irrigated, "total_irrigated", idx0, idx1, weight);
    pop_2d = readInterpolatedSlice(ctx.hyde_ds.population, "population", idx0, idx1, weight);
  }

  //GHSL / Gapminder supplement vector for la_hyde == 0 cells
  let ghsl_pop_2d = new Float32Array(TOTAL_5M);
  let ghsl_urb_2d = new Uint8Array(TOTAL_5M);
  let supp_r = ctx.supp_rows;
  let supp_c = ctx.supp_cols;
  let n_supp = supp_r.length;
  let ep = ctx.ghsl_epochs;
  let n_ep = ep.length;

  for (let s = 0; s < n_supp; s++) {
    let idx = supp_r[s]*WIDTH_5M + supp_c[s];
    let sp = 0;
    let su = 0;

    if (y > ep[n_ep - 1]) {
      let dt_yr = y - ep[n_ep - 1];
      let span_yr = ep[n_ep - 1] - ep[n_ep - 2];
      let gp_prev = ctx.supp_pop[(n_ep - 2)*n_supp + s];
      let gp_last = ctx.supp_pop[(n_ep - 1)*n_supp + s];
      let rg = (gp_prev > 1e-6) ? Math.min(1.05, Math.max(0.95, Math.pow(gp_last/Math.max(gp_prev, 1e-6), dt_yr/span_yr))) : 1.0;
      sp = gp_last*rg;
      su = ctx.supp_urban[(n_ep - 1)*n_supp + s];
    } else if (y >= ep[0]) {
      let pos = 0;
      while (pos < n_ep && ep[pos] < y) pos++;
      if (pos <= 0) {
        sp = ctx.supp_pop[s];
        su = ctx.supp_urban[s];
      } else if (pos >= n_ep) {
        sp = ctx.supp_pop[(n_ep - 1)*n_supp + s];
        su = ctx.supp_urban[(n_ep - 1)*n_supp + s];
      } else if (ep[pos] === y) {
        sp = ctx.supp_pop[pos*n_supp + s];
        su = ctx.supp_urban[pos*n_supp + s];
      } else {
        let e0 = ep[pos - 1];
        let e1 = ep[pos];
        let wt = (y - e0)/(e1 - e0);
        sp = (1.0 - wt)*ctx.supp_pop[(pos - 1)*n_supp + s] + wt*ctx.supp_pop[pos*n_supp + s];
        su = (ctx.supp_urban[(pos - 1)*n_supp + s] || ctx.supp_urban[pos*n_supp + s]) ? 1 : 0;
      }
    } else {
      sp = ctx.supp_pop[s]*ctx.supp_backcast_ratio[ti*n_supp + s];
      su = 0;
    }

    ghsl_pop_2d[idx] = sp;
    ghsl_urb_2d[idx] = su;
  }

  let land_mask_u8 = new Uint8Array(TOTAL_5M);
  let has_nc = false;
  for (let i = 0; i < TOTAL_5M; i++) {
    if (la[i] < 0) out[i] = 63;
    else if (la[i] > 0) {
      land_mask_u8[i] = 1;
      if (ctx.la_hyde[i] <= 0) has_nc = true;
    }
  }

  let hyde_comp_set = null;
  let comp_labels = null;
  if (has_nc && y < 1975) {
    let cc = hc.connectedComponents8(land_mask_u8, HEIGHT_5M, WIDTH_5M);
    comp_labels = cc.labels;
    hyde_comp_set = new Set();
    for (let i = 0; i < TOTAL_5M; i++)
      if (ctx.la_hyde[i] > 0 && comp_labels[i] > 0) hyde_comp_set.add(comp_labels[i]);
  }

  let urban_min = Number(cls_cfg.urban_frac_min);
  let urban_popd_min = Number(cls_cfg.urban_popd_min);
  let dense_popd_min = Number(cls_cfg.dense_popd_min);
  let res_popd_min = Number(cls_cfg.residential_popd_min);
  let pop_popd_min = Number(cls_cfg.populated_popd_min);
  let used_min = Number(cls_cfg.used_frac_min);
  let rice_min = Number(cls_cfg.rice_frac_min);
  let irri_min = Number(cls_cfg.irrigation_frac_min);
  let crops_min = Number(cls_cfg.crops_frac_min);
  let grazing_min = Number(cls_cfg.grazing_frac_min);
  let imm_px = Number(fusion_cfg.coastal_immediate_px);
  let fringe_px = Number(fusion_cfg.coastal_fringe_px);
  let paleo_max = Number(fusion_cfg.paleoshelf_max_px);
  let paleo_decay = Number(fusion_cfg.paleoshelf_decay_px);
  let min_island_la = Number(fusion_cfg.island_min_land_area_km2);
  let hlz_ice_id = ctx.hlz_ice_id;

  for (let i = 0; i < TOTAL_5M; i++) {
    if (!land_mask_u8[i]) continue;

    let la_v = la[i];
    let la_h = ctx.la_hyde[i];
    let crops, grazing, urban, rice, irrigation, popd;

    if (la_h <= 0.0) {
      let nn_idx = ctx.hyde_nn_row[i]*WIDTH_5M + ctx.hyde_nn_col[i];
      let nn_la = ctx.la_hyde[nn_idx];
      let inv_nn = (nn_la > 0) ? 1.0/Math.max(nn_la, 1e-6) : 0.0;
      let d_px = ctx.hyde_dist_px[i];
      let nc_ghsl_pop = ghsl_pop_2d[i];
      let decay = 0.0;

      if (d_px <= imm_px) decay = 1.0;
      else if (d_px <= fringe_px) {
        if (y >= 1975) decay = (nc_ghsl_pop > 0) ? 0.65 : 0.0;
        else decay = 0.65;
      } else if (y < 1975 && d_px <= paleo_max && hyde_comp_set && hyde_comp_set.has(comp_labels[i])) {
        decay = Math.exp(-(d_px - imm_px)/paleo_decay);
      }

      crops = Math.min(1.0, Math.max(0.0, crops_2d[nn_idx]*inv_nn))*decay;
      grazing = Math.min(1.0, Math.max(0.0, grazing_2d[nn_idx]*inv_nn))*decay;
      urban = Math.min(1.0, Math.max(0.0, urban_2d[nn_idx]*inv_nn))*decay;
      rice = Math.min(1.0, Math.max(0.0, rice_2d[nn_idx]*inv_nn))*decay;
      irrigation = Math.min(1.0, Math.max(0.0, irri_2d[nn_idx]*inv_nn))*decay;
      popd = pop_2d[nn_idx]*inv_nn*decay;

      if (nc_ghsl_pop > 0.0) popd = Math.max(popd, nc_ghsl_pop/Math.max(la_v, min_island_la));
      if (ghsl_urb_2d[i]) urban = Math.max(urban, 0.25);
    } else {
      let denom = Math.max(la_v, la_h);
      crops = Math.min(1.0, Math.max(0.0, crops_2d[i]/denom));
      grazing = Math.min(1.0, Math.max(0.0, grazing_2d[i]/denom));
      urban = Math.min(1.0, Math.max(0.0, urban_2d[i]/denom));
      rice = Math.min(1.0, Math.max(0.0, rice_2d[i]/denom));
      irrigation = Math.min(1.0, Math.max(0.0, irri_2d[i]/denom));
      popd = pop_2d[i]/denom;
    }

    let total_use = crops + grazing + urban;
    if (total_use > 1.0) {
      let sc = 1.0/total_use;
      crops *= sc;
      grazing *= sc;
      urban *= sc;
    }
    rice = Math.min(rice, crops);
    irrigation = Math.min(irrigation, crops);
    let used = Math.min(1.0, crops + grazing + urban);

    let hlz_v = hlz[i];
    let pv_valid = Boolean(ctx.potveg15_valid[i]);
    let ice_mod = Boolean(ctx.ice_barren_modern[i]);
    let trees = (pv_valid && !ice_mod) ? Boolean(ctx.trees_base_modern[i]) : ctx.hlz_tree_set.has(hlz_v);
    let ice_barren = ((ice_mod && hlz_v === hlz_ice_id) || (!pv_valid && hlz_v === hlz_ice_id));
    let pv = Boolean(ctx.pot_vill[i]);
    let code = 0;

    if (urban >= urban_min || popd >= urban_popd_min) code = 11;
    else if (popd >= dense_popd_min) {
      if (!pv) code = 12;
      else if (rice >= rice_min) code = 21;
      else if (irrigation >= irri_min) code = 22;
      else if (crops >= crops_min) code = 23;
      else if (grazing >= grazing_min) code = 24;
      else code = 12;
    } else if (crops >= crops_min) {
      if (popd >= res_popd_min) code = (irrigation >= irri_min) ? 31 : 32;
      else if (popd >= pop_popd_min) code = 33;
      else code = 34;
    } else if (grazing >= grazing_min) {
      if (popd >= res_popd_min) code = 41;
      else if (popd >= pop_popd_min) code = 42;
      else code = 43;
    } else if (used >= used_min) {
      code = (crops > grazing) ? 34 : 43;
    } else if (popd > 0.0) {
      if (trees) {
        if (popd >= res_popd_min) code = 51;
        else if (popd >= pop_popd_min) code = 52;
        else code = 53;
      } else code = 54;
    } else if (ice_barren) code = 63;
    else code = trees ? 61 : 62;

    out[i] = code;
  }

  let prefix = cfg.encoding.geopng_prefix;
  let png_path = path.join(ctx.paths.rasters_dir, `${prefix}${y}.png`);
  let out_u32 = new Uint32Array(TOTAL_5M);
  for (let i = 0; i < TOTAL_5M; i++) out_u32[i] = out[i];
  await hc.encodeUint32GeoPNG(png_path, out_u32);

  //Return statement
  return out;
}

/**
 * Classifies Anthromes 12K across all 219 timesteps and assembles `exports/anthromes.nc`.
 * @alias anthromes_C.main
 *
 * @param {Object} [arg0_options]
 *  @param {boolean} [arg0_options.force=false]
 *  @param {number|null} [arg0_options.from_year=null]
 *
 * @returns {Promise<void>}
 */
async function main (arg0_options) {
  let options = arg0_options || {};
  let force = Boolean(options.force);
  let from_year = (options.from_year !== undefined && options.from_year !== null) ? Number(options.from_year) : null;

  let t_start = Date.now();
  let paths = hc.resolvePaths("anthromes");
  let cfg = hc.loadJson5("anthromes_config.json5");
  let years = hc.getTimestepYears();
  let { lat: lat_5m, lon: lon_5m } = hc.getGridCoords(WIDTH_5M, HEIGHT_5M);
  let cell_area = hc.computeCellAreaByRow(WIDTH_5M, HEIGHT_5M);
  let rasters_dir = paths.rasters_dir;
  let enc = cfg.encoding;
  let prefix = enc.geopng_prefix;

  fs.mkdirSync(rasters_dir, { recursive: true });

  let todo = [];
  for (let ti = 0; ti < years.length; ti++) {
    let y = years[ti];
    if (force || (from_year !== null && y >= from_year) || !fs.existsSync(path.join(rasters_dir, `${prefix}${y}.png`)))
      todo.push(ti);
  }

  let shard_slices = new Map();
  if (todo.length > 0) {
    let base_dir = paths.base_dir;
    let inter_dir = paths.intermediate_dir;
    let hyde_dir = path.resolve(base_dir, cfg.sources.hyde35_rel_dir);
    let npz = hc.readNpz(path.join(inter_dir, "static_masks.npz"));
    let supp = hc.readNpz(path.join(inter_dir, "ghsl_supplement.npz"));
    let mapping = JSON.parse(fs.readFileSync(path.join(inter_dir, "hyde_time_mapping.json"), "utf8"));
    let pop_mult = hc.readNpy(path.join(inter_dir, "pop_mult_2025_2026.npy")).data;

    let ctx = {
      cfg: cfg,
      ds_hlz: await hc.NetCDF4Writer.openRead(path.join(paths.exports_dir, "holdridge_lifezones.nc")),
      ds_la: await hc.NetCDF4Writer.openRead(path.join(paths.exports_dir, "landarea.nc")),
      ghsl_epochs: Array.from(supp.ghsl_epochs.data).map(Number),
      hlz_ice_id: Number(cfg.classification.holdridge_ice_id),
      hlz_tree_set: new Set(cfg.classification.holdridge_tree_ids.map(Number)),
      hol_ds: {
        cropland: await hc.NetCDF4Writer.openRead(path.join(paths.exports_dir, "cropland.nc")),
        grazing: await hc.NetCDF4Writer.openRead(path.join(paths.exports_dir, "grazing.nc")),
        tot_irri: await hc.NetCDF4Writer.openRead(path.join(paths.exports_dir, "tot_irri.nc")),
        tot_rice: await hc.NetCDF4Writer.openRead(path.join(paths.exports_dir, "tot_rice.nc")),
        uopp: await hc.NetCDF4Writer.openRead(path.join(paths.exports_dir, "uopp.nc"))
      },
      hyde_dist_px: npz.hyde_dist_px.data,
      hyde_ds: {
        cropland: await hc.NetCDF4Writer.openRead(path.join(hyde_dir, "cropland.nc")),
        grazing_land: await hc.NetCDF4Writer.openRead(path.join(hyde_dir, "grazing_land.nc")),
        population: await hc.NetCDF4Writer.openRead(path.join(hyde_dir, "population.nc")),
        total_irrigated: await hc.NetCDF4Writer.openRead(path.join(hyde_dir, "total_irrigated.nc")),
        total_rice: await hc.NetCDF4Writer.openRead(path.join(hyde_dir, "total_rice.nc")),
        urban_area: await hc.NetCDF4Writer.openRead(path.join(hyde_dir, "urban_area.nc"))
      },
      hyde_nn_col: npz.hyde_nn_col.data,
      hyde_nn_row: npz.hyde_nn_row.data,
      ice_barren_modern: npz.ice_barren_modern.data,
      la_hyde: npz.la_hyde.data,
      mapping: mapping,
      paths: paths,
      pop_mult_2025_2026: pop_mult,
      pot_vill: npz.pot_vill.data,
      potveg15_valid: npz.potveg15_valid.data,
      supp_backcast_ratio: supp.supp_backcast_ratio.data,
      supp_cols: supp.supp_cols.data,
      supp_pop: supp.supp_pop.data,
      supp_rows: supp.supp_rows.data,
      supp_urban: supp.supp_urban.data,
      trees_base_modern: npz.trees_base_modern.data
    };

    try {
      for (let i = 0; i < todo.length; i++) {
        let ti = todo[i];
        shard_slices.set(ti, await classifyTimestep(ti, ctx));
      }
    } finally {
      ctx.ds_la.close();
      ctx.ds_hlz.close();
      for (let h of Object.values(ctx.hyde_ds)) h.close();
      for (let h of Object.values(ctx.hol_ds)) h.close();
    }
  } else {
    console.log(`=== Step C: All ${years.length} Anthromes GeoPNGs present (--force to recompute) ===`);
  }

  let flag_values = enc && cfg.classes ? cfg.classes.map((c) => Number(c.id)) : [];
  let flag_meanings = cfg.classes.map((c) => c.code).join(" ");
  let nc_path = path.join(paths.exports_dir, enc.nc_filename);
  let nc_tmp = `${nc_path}.tmp`;

  await hc.writeCategoricalNetCDF4(nc_tmp, {
    cell_area_km2: cell_area,
    chunk_shape: enc.netcdf_chunk_shape.map(Number),
    compression_level: Number(enc.netcdf_compression_level),
    flag_meanings: flag_meanings,
    flag_values: flag_values,
    global_attrs: {
      history: "Generated by anthromes/pipeline/C_classify_anthromes.js",
      institution: "SVEA / landuse_Hollinger",
      source: "Anthromes 12K DGG v1 (Ellis et al. 2020, 2021) + Hollinger LU (2026) + JRC GHS-POP R2023A + landarea.nc + holdridge_lifezones.nc",
      title: "Anthromes 12K classification coupled with dynamic landarea, Hollinger LU 2026, and Holdridge biomes"
    },
    lat: lat_5m,
    lon: lon_5m,
    var_long_name: "Anthromes 12K anthropogenic biome classification",
    var_name: enc.var_name,
    years: years
  }, async (arg0_y, arg1_ti) => {
    if (shard_slices.has(arg1_ti)) return shard_slices.get(arg1_ti);
    let u32 = hc.decodeUint32GeoPNG(path.join(rasters_dir, `${prefix}${arg0_y}.png`)).data;
    return Uint8Array.from(u32);
  });

  fs.renameSync(nc_tmp, nc_path);
  console.log(`=== Step C complete in ${((Date.now() - t_start)/1000).toFixed(1)}s ===`);
}

module.exports = { classifyTimestep: classifyTimestep, main: main };

if (require.main === module) {
  let force = process.argv.includes("--force");
  let fy_idx = process.argv.indexOf("--from-year");
  let from_year = (fy_idx >= 0 && fy_idx + 1 < process.argv.length) ? Number(process.argv[fy_idx + 1]) : null;
  main({ force: force, from_year: from_year }).catch((e) => {
    console.error("[anthromes/C_classify_anthromes] Failed:", e);
    process.exit(1);
  });
}
