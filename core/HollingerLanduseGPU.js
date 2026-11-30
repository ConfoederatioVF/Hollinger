"use strict";

let fs = require("node:fs");
let path = require("node:path");

let { HOLLINGER_OPENCL_KERNELS } = require("./HollingerLanduseGPUKernels");

let TOTAL_BLOCKS = 64800;
let TOTAL_PX = 9331200;

/**
 * Pure Node.js OpenCL 3.0 GPU compute backend for Hollinger land-use pipelines (C2, C3, C4).
 * Uses the shared GeoPNG NVIDIA CUDA/OpenCL context (RTX 4080 SUPER) with WDDM frame-budget
 * wave slicing and pinned VRAM static buffers. Falls back gracefully when OpenCL is unavailable.
 */
class HollingerLanduseGPU {
  static _init_attempted = false;
  static _kernels = null;
  static _last_refs = {};
  static _program = null;
  static _ready = false;

  /**
   * Acquires a VRAM buffer of byte_length if not already pooled and uploads typed_arr when its reference changes.
   *
   * @param {string} arg0_tag
   * @param {Object} arg1_typed_arr
   * @param {BigInt} [arg2_flags=4n]
   * @param {boolean} [arg3_pin=false]
   *
   * @returns {Object|null}
   */
  static acquireAndUpload (arg0_tag, arg1_typed_arr, arg2_flags, arg3_pin) {
    //Convert from parameters
    let tag = arg0_tag;
    let arr = arg1_typed_arr;
    let flags = (arg2_flags !== undefined) ? arg2_flags : 4n;
    let pin = Boolean(arg3_pin);

    //Declare local instance variables
    let cl = global.GeoPNG.gpu._cl;
    let dev_buf = global.GeoPNG.gpu.acquireBuffer(tag, arr.byteLength, flags);
    let queue = global.GeoPNG.gpu._queue;

    //Guard clause
    if (!dev_buf) return null;

    if (pin) dev_buf.pinned = true;
    if (this._last_refs[tag] !== arr || !pin) {
      let view = new Uint8Array(arr.buffer, arr.byteOffset, arr.byteLength);
      cl.clEnqueueWriteBuffer(queue, dev_buf.mem, 1, 0, arr.byteLength, view, 0, null, null);
      if (pin) this._last_refs[tag] = arr;
    }

    //Return statement
    return dev_buf;
  }

  /**
   * Executes a 1D kernel synchronously across bounded GPU waves obeying WDDM pacing limits.
   *
   * @param {number} arg0_total_items
   * @param {number} arg1_wave_cap
   * @param {Function} arg2_enqueue_fn
   */
  static dispatchWavesSync (arg0_total_items, arg1_wave_cap, arg2_enqueue_fn) {
    //Convert from parameters
    let total_items = Math.max(0, Math.floor(Number(arg0_total_items) || 0));
    let wave_cap = Math.max(0, Math.floor(Number(arg1_wave_cap) || 0));
    let enqueue_fn = arg2_enqueue_fn;

    //Guard clause
    if (total_items === 0 || typeof enqueue_fn !== "function") return;

    //Declare local instance variables
    let cfg_wave = Math.max(256, Number(global.GeoPNG.compute_limits.gpu.max_dispatch_pixels) || 4665600);
    let cl = global.GeoPNG.gpu._cl;
    let local_size = Math.max(32, Number(global.GeoPNG.compute_limits.gpu.workgroup_size) || 256);
    let max_wave = Math.max(local_size, (wave_cap > 0) ? Math.min(cfg_wave, wave_cap) : cfg_wave);

    for (let offset = 0; offset < total_items; offset += max_wave) {
      let count = Math.min(max_wave, total_items - offset);
      let global_size = Math.ceil(count/local_size)*local_size;
      enqueue_fn(offset, count, global_size, local_size);
      cl.clFinish(global.GeoPNG.gpu._queue);
    }
  }

  /**
   * Ensures UF GeoPNG OpenCL 3.0 framework is loaded and compiles all Hollinger land-use kernels.
   *
   * @param {Object} [arg0_options]
   *
   * @returns {boolean}
   */
  static init (arg0_options) {
    //Convert from parameters
    let options = arg0_options ? arg0_options : {};

    //Guard clauses
    if (this._ready && global.GeoPNG && global.GeoPNG.gpu && global.GeoPNG.gpu._ready) return true;
    if (this._init_attempted && !options.force) return false;
    this._init_attempted = true;

    //Declare local instance variables
    let fw_path = path.resolve(__dirname, "../../../../UF/js/geospatiale/files/png/png_gpu_framework.js");
    if (!global.GeoPNG || !global.GeoPNG.gpu) {
      if (fs.existsSync(fw_path)) {
        try { require(fw_path); } catch (e) {}
      }
    }
    if (!global.GeoPNG || !global.GeoPNG.gpu || !global.GeoPNG.gpu.isAvailable()) return false;

    let cl = global.GeoPNG.gpu._cl;
    let ctx = global.GeoPNG.gpu._ctx;
    let dev = global.GeoPNG.gpu._device;
    let err = [0];
    let kernel_names = [
      "hollinger_cropland_derived",
      "hollinger_cropland_pass1a",
      "hollinger_cropland_pass1b",
      "hollinger_grazing_pass1a",
      "hollinger_grazing_pass1b",
      "hollinger_shifting_apply_rate",
      "hollinger_shifting_block_rescale",
      "hollinger_shifting_init",
      "hollinger_shifting_laplacian",
    ];

    try {
      let prog = cl.clCreateProgramWithSource(ctx, 1, [HOLLINGER_OPENCL_KERNELS], null, err);
      let brc = cl.clBuildProgram(prog, 1, [dev], "-cl-mad-enable -cl-no-signed-zeros", null, null);
      if (brc !== 0) {
        let log_buf = Buffer.alloc(16384);
        let sz = [0];
        cl.clGetProgramBuildInfo(prog, dev, 0x1183, 16384, log_buf, sz);
        console.error(`[HollingerLanduseGPU] OpenCL build failed (${brc}): ${log_buf.toString("utf8", 0, sz[0])}`);
        cl.clReleaseProgram(prog);
        return false;
      }

      let kernels = {};
      for (let i = 0; i < kernel_names.length; i++) {
        let kname = kernel_names[i];
        let k = cl.clCreateKernel(prog, kname, err);
        if (!k || err[0] !== 0) {
          console.error(`[HollingerLanduseGPU] clCreateKernel(${kname}) failed (${err[0]}).`);
          return false;
        }
        kernels[kname] = k;
      }

      this._kernels = kernels;
      this._program = prog;
      this._ready = true;
      if (Array.isArray(global.GeoPNG.gpu._shutdown_hooks))
        global.GeoPNG.gpu._shutdown_hooks.push(() => HollingerLanduseGPU.shutdown());

      //Return statement
      return true;
    } catch (e) {
      console.error("[HollingerLanduseGPU] Init error:", e.message || e);
      return false;
    }
  }

  /**
   * Returns true if Hollinger OpenCL kernels are compiled and ready on the GPU.
   *
   * @returns {boolean}
   */
  static isAvailable () {
    if (!this._ready && !this._init_attempted)
      this.init();

    //Return statement
    return Boolean(this._ready && global.GeoPNG && global.GeoPNG.gpu && global.GeoPNG.gpu._ready);
  }

  /**
   * Computes derived Cropland aggregates (tot_rice, tot_irri, tot_rainfed, cropland) in float32 on GPU.
   *
   * @param {Object} arg0_params
   *
   * @returns {boolean}
   */
  static runCroplandDerived (arg0_params) {
    //Convert from parameters
    let p = arg0_params;

    //Guard clause
    if (!this.isAvailable()) return false;

    //Declare local instance variables
    let cl = global.GeoPNG.gpu._cl;
    let d_crop = global.GeoPNG.gpu.acquireBuffer("hl_crop_d_crop", TOTAL_PX*4, 1n);
    let d_irri = global.GeoPNG.gpu.acquireBuffer("hl_crop_d_irri", TOTAL_PX*4, 1n);
    let d_out0 = this.acquireAndUpload("hl_crop_out0", p.out_ir_rice, 1n, false);
    let d_out1 = this.acquireAndUpload("hl_crop_out1", p.out_rf_rice, 1n, false);
    let d_out2 = this.acquireAndUpload("hl_crop_out2", p.out_ir_norice, 1n, false);
    let d_out3 = this.acquireAndUpload("hl_crop_out3", p.out_rf_norice, 1n, false);
    let d_rain = global.GeoPNG.gpu.acquireBuffer("hl_crop_d_rain", TOTAL_PX*4, 1n);
    let d_rice = global.GeoPNG.gpu.acquireBuffer("hl_crop_d_rice", TOTAL_PX*4, 1n);
    let kd = this._kernels.hollinger_cropland_derived;
    let queue = global.GeoPNG.gpu._queue;

    if (!d_out0 || !d_out1 || !d_out2 || !d_out3 || !d_rice || !d_irri || !d_rain || !d_crop || !kd)
      return false;

    this.dispatchWavesSync(TOTAL_PX, 0, (arg0_off, arg1_cnt, arg2_glob, arg3_loc) => {
      cl.clSetKernelArgMem(kd, 0, 8, [d_out0.mem]);
      cl.clSetKernelArgMem(kd, 1, 8, [d_out1.mem]);
      cl.clSetKernelArgMem(kd, 2, 8, [d_out2.mem]);
      cl.clSetKernelArgMem(kd, 3, 8, [d_out3.mem]);
      cl.clSetKernelArgMem(kd, 4, 8, [d_rice.mem]);
      cl.clSetKernelArgMem(kd, 5, 8, [d_irri.mem]);
      cl.clSetKernelArgMem(kd, 6, 8, [d_rain.mem]);
      cl.clSetKernelArgMem(kd, 7, 8, [d_crop.mem]);
      cl.clSetKernelArgU32(kd, 8, 4, [arg0_off]);
      cl.clSetKernelArgU32(kd, 9, 4, [arg1_cnt]);
      cl.clEnqueueNDRangeKernel(queue, kd, 1, null, [arg2_glob], [arg3_loc], 0, null, null);
    });

    let pairs = [
      [d_rice.mem, p.out_tot_rice],
      [d_irri.mem, p.out_tot_irri],
      [d_rain.mem, p.out_tot_rainfed],
      [d_crop.mem, p.out_cropland],
    ];
    for (let i = 0; i < pairs.length; i++) {
      let arr = pairs[i][1];
      cl.clEnqueueReadBuffer(queue, pairs[i][0], 1, 0, arr.byteLength, new Uint8Array(arr.buffer, arr.byteOffset, arr.byteLength), 0, null, null);
    }

    //Return statement
    return true;
  }

  /**
   * Executes Cropland Pass 1A (core capping + 2026 multipliers + SIDS settlement gate) and Pass 1B (marginal + paleo) on RTX 4080 SUPER.
   *
   * @param {Object} arg0_params
   *
   * @returns {boolean}
   */
  static runCroplandPass1 (arg0_params) {
    //Convert from parameters
    let p = arg0_params;

    //Guard clause
    if (!this.isAvailable()) return false;

    //Declare local instance variables
    let cl = global.GeoPNG.gpu._cl;
    let d_cd = this.acquireAndUpload("hl_st_core_dist", p.core_dist, 4n, true);
    let d_cnn = this.acquireAndUpload("hl_st_core_nn", p.core_nn, 4n, true);
    let d_g25 = this.acquireAndUpload("hl_st_ghsl25", p.ghsl25, 4n, true);
    let d_g75 = this.acquireAndUpload("hl_st_ghsl75", p.ghsl75, 4n, true);
    let d_hlz = this.acquireAndUpload("hl_dyn_hlz", p.hlz, 4n, false);
    let d_hn = this.acquireAndUpload("hl_crop_hn", p.hyde_ir_norice, 4n, false);
    let d_hr = this.acquireAndUpload("hl_crop_hr", p.hyde_ir_rice, 4n, false);
    let d_iso = this.acquireAndUpload("hl_st_ext_iso", p.ext_iso, 4n, true);
    let d_kg = this.acquireAndUpload("hl_dyn_kg", p.kg, 4n, false);
    let d_la = this.acquireAndUpload("hl_dyn_la", p.raw_la, 4n, false);
    let d_la25 = this.acquireAndUpload("hl_st_la2025", p.la2025, 4n, true);
    let d_la_clean = global.GeoPNG.gpu.acquireBuffer("hl_crop_la_clean", TOTAL_PX*4, 1n);
    let d_maxln = this.acquireAndUpload("hl_st_maxln", p.hyde_maxln, 4n, true);
    let d_mc = this.acquireAndUpload("hl_st_mult_crop", p.mult_crop, 4n, true);
    let d_mi = this.acquireAndUpload("hl_st_mult_irri", p.mult_irri, 4n, true);
    let d_mr = this.acquireAndUpload("hl_st_mult_rice", p.mult_rice, 4n, true);
    let d_out0 = global.GeoPNG.gpu.acquireBuffer("hl_crop_out0", TOTAL_PX*4, 1n);
    let d_out1 = global.GeoPNG.gpu.acquireBuffer("hl_crop_out1", TOTAL_PX*4, 1n);
    let d_out2 = global.GeoPNG.gpu.acquireBuffer("hl_crop_out2", TOTAL_PX*4, 1n);
    let d_out3 = global.GeoPNG.gpu.acquireBuffer("hl_crop_out3", TOTAL_PX*4, 1n);
    let d_psids = this.acquireAndUpload("hl_st_psids", p.pixel_sids_idx, 4n, true);
    let d_rn = this.acquireAndUpload("hl_crop_rn", p.hyde_rf_norice, 4n, false);
    let d_rr = this.acquireAndUpload("hl_crop_rr", p.hyde_rf_rice, 4n, false);
    let d_siso = this.acquireAndUpload("hl_st_sids_iso", p.sids_iso_num, 4n, true);
    let d_sset = this.acquireAndUpload("hl_st_sids_set", p.sids_settle_yr, 4n, true);
    let d_uopp = this.acquireAndUpload("hl_dyn_uopp", p.raw_uopp, 4n, false);
    let k1a = this._kernels.hollinger_cropland_pass1a;
    let k1b = this._kernels.hollinger_cropland_pass1b;
    let queue = global.GeoPNG.gpu._queue;

    if (
      !d_cd || !d_cnn || !d_g25 || !d_g75 || !d_hlz || !d_hn || !d_hr || !d_iso || !d_kg ||
      !d_la || !d_la25 || !d_la_clean || !d_maxln || !d_mc || !d_mi || !d_mr || !d_out0 ||
      !d_out1 || !d_out2 || !d_out3 || !d_psids || !d_rn || !d_rr || !d_siso || !d_sset ||
      !d_uopp || !k1a || !k1b
    ) {
      return false;
    }

    let is_2026 = p.is_2026 ? 1 : 0;
    this.dispatchWavesSync(TOTAL_PX, 0, (arg0_off, arg1_cnt, arg2_glob, arg3_loc) => {
      cl.clSetKernelArgMem(k1a, 0, 8, [d_hr.mem]);
      cl.clSetKernelArgMem(k1a, 1, 8, [d_rr.mem]);
      cl.clSetKernelArgMem(k1a, 2, 8, [d_hn.mem]);
      cl.clSetKernelArgMem(k1a, 3, 8, [d_rn.mem]);
      cl.clSetKernelArgMem(k1a, 4, 8, [d_la.mem]);
      cl.clSetKernelArgMem(k1a, 5, 8, [d_uopp.mem]);
      cl.clSetKernelArgMem(k1a, 6, 8, [d_maxln.mem]);
      cl.clSetKernelArgMem(k1a, 7, 8, [d_iso.mem]);
      cl.clSetKernelArgMem(k1a, 8, 8, [d_psids.mem]);
      cl.clSetKernelArgMem(k1a, 9, 8, [d_siso.mem]);
      cl.clSetKernelArgMem(k1a, 10, 8, [d_sset.mem]);
      cl.clSetKernelArgMem(k1a, 11, 8, [d_mc.mem]);
      cl.clSetKernelArgMem(k1a, 12, 8, [d_mi.mem]);
      cl.clSetKernelArgMem(k1a, 13, 8, [d_mr.mem]);
      cl.clSetKernelArgMem(k1a, 14, 8, [d_out0.mem]);
      cl.clSetKernelArgMem(k1a, 15, 8, [d_out1.mem]);
      cl.clSetKernelArgMem(k1a, 16, 8, [d_out2.mem]);
      cl.clSetKernelArgMem(k1a, 17, 8, [d_out3.mem]);
      cl.clSetKernelArgMem(k1a, 18, 8, [d_la_clean.mem]);
      cl.clSetKernelArgU32(k1a, 19, 4, [arg0_off]);
      cl.clSetKernelArgU32(k1a, 20, 4, [arg1_cnt]);
      cl.clSetKernelArgI32(k1a, 21, 4, [p.year]);
      cl.clSetKernelArgI32(k1a, 22, 4, [is_2026]);
      cl.clEnqueueNDRangeKernel(queue, k1a, 1, null, [arg2_glob], [arg3_loc], 0, null, null);
    });

    this.dispatchWavesSync(TOTAL_PX, 0, (arg0_off, arg1_cnt, arg2_glob, arg3_loc) => {
      cl.clSetKernelArgMem(k1b, 0, 8, [d_out0.mem]);
      cl.clSetKernelArgMem(k1b, 1, 8, [d_out1.mem]);
      cl.clSetKernelArgMem(k1b, 2, 8, [d_out2.mem]);
      cl.clSetKernelArgMem(k1b, 3, 8, [d_out3.mem]);
      cl.clSetKernelArgMem(k1b, 4, 8, [d_la_clean.mem]);
      cl.clSetKernelArgMem(k1b, 5, 8, [d_uopp.mem]);
      cl.clSetKernelArgMem(k1b, 6, 8, [d_maxln.mem]);
      cl.clSetKernelArgMem(k1b, 7, 8, [d_cd.mem]);
      cl.clSetKernelArgMem(k1b, 8, 8, [d_cnn.mem]);
      cl.clSetKernelArgMem(k1b, 9, 8, [d_hlz.mem]);
      cl.clSetKernelArgMem(k1b, 10, 8, [d_kg.mem]);
      cl.clSetKernelArgMem(k1b, 11, 8, [d_iso.mem]);
      cl.clSetKernelArgMem(k1b, 12, 8, [d_psids.mem]);
      cl.clSetKernelArgMem(k1b, 13, 8, [d_siso.mem]);
      cl.clSetKernelArgMem(k1b, 14, 8, [d_la25.mem]);
      cl.clSetKernelArgMem(k1b, 15, 8, [d_g25.mem]);
      cl.clSetKernelArgMem(k1b, 16, 8, [d_g75.mem]);
      cl.clSetKernelArgU32(k1b, 17, 4, [arg0_off]);
      cl.clSetKernelArgU32(k1b, 18, 4, [arg1_cnt]);
      cl.clSetKernelArgI32(k1b, 19, 4, [p.width]);
      cl.clSetKernelArgI32(k1b, 20, 4, [p.height]);
      cl.clSetKernelArgI32(k1b, 21, 4, [p.year]);
      cl.clEnqueueNDRangeKernel(queue, k1b, 1, null, [arg2_glob], [arg3_loc], 0, null, null);
    });

    let reads = [
      [d_out0.mem, p.out_ir_rice],
      [d_out1.mem, p.out_rf_rice],
      [d_out2.mem, p.out_ir_norice],
      [d_out3.mem, p.out_rf_norice],
      [d_la_clean.mem, p.la_clean],
    ];
    for (let i = 0; i < reads.length; i++) {
      let arr = reads[i][1];
      cl.clEnqueueReadBuffer(queue, reads[i][0], 1, 0, arr.byteLength, new Uint8Array(arr.buffer, arr.byteOffset, arr.byteLength), 0, null, null);
    }

    //Return statement
    return true;
  }

  /**
   * Executes Grazing Pass 1A + Pass 1B (pasture, rangeland, conv_rangeland, grazing) on RTX 4080 SUPER.
   *
   * @param {Object} arg0_params
   *
   * @returns {boolean}
   */
  static runGrazingPass1 (arg0_params) {
    //Convert from parameters
    let p = arg0_params;

    //Guard clause
    if (!this.isAvailable()) return false;

    //Declare local instance variables
    let cl = global.GeoPNG.gpu._cl;
    let d_cd = this.acquireAndUpload("hl_st_core_dist", p.core_dist, 4n, true);
    let d_cnn = this.acquireAndUpload("hl_st_core_nn", p.core_nn, 4n, true);
    let d_crop = this.acquireAndUpload("hl_dyn_crop", p.crop_slice, 4n, false);
    let d_g25 = this.acquireAndUpload("hl_st_ghsl25", p.ghsl25, 4n, true);
    let d_g75 = this.acquireAndUpload("hl_st_ghsl75", p.ghsl75, 4n, true);
    let d_hg = this.acquireAndUpload("hl_graz_hg", p.hyde_graz, 4n, false);
    let d_hlz = this.acquireAndUpload("hl_dyn_hlz", p.hlz_slice, 4n, false);
    let d_hp = this.acquireAndUpload("hl_graz_hp", p.hyde_past, 4n, false);
    let d_hr = this.acquireAndUpload("hl_graz_hr", p.hyde_range, 4n, false);
    let d_imult = this.acquireAndUpload("hl_st_graz_mult", p.iso_mult_f32, 4n, true);
    let d_iso = this.acquireAndUpload("hl_st_ext_iso", p.ext_iso, 4n, true);
    let d_kg = this.acquireAndUpload("hl_dyn_kg", p.kg_slice, 4n, false);
    let d_la = this.acquireAndUpload("hl_dyn_la", p.la_slice, 4n, false);
    let d_la25 = this.acquireAndUpload("hl_st_la2025", p.la2025, 4n, true);
    let d_la_clean = global.GeoPNG.gpu.acquireBuffer("hl_graz_la_clean", TOTAL_PX*4, 1n);
    let d_maxln = this.acquireAndUpload("hl_st_maxln", p.hyde_maxln, 4n, true);
    let d_oc = global.GeoPNG.gpu.acquireBuffer("hl_graz_oc", TOTAL_PX*4, 1n);
    let d_og = global.GeoPNG.gpu.acquireBuffer("hl_graz_og", TOTAL_PX*4, 1n);
    let d_op = global.GeoPNG.gpu.acquireBuffer("hl_graz_op", TOTAL_PX*4, 1n);
    let d_or = global.GeoPNG.gpu.acquireBuffer("hl_graz_or", TOTAL_PX*4, 1n);
    let d_psids = this.acquireAndUpload("hl_st_psids", p.sids_idx, 4n, true);
    let d_siso = this.acquireAndUpload("hl_st_sids_iso", p.sids_iso_num, 4n, true);
    let d_sset = this.acquireAndUpload("hl_st_sids_set", p.sids_settle_yr, 4n, true);
    let d_tlut = this.acquireAndUpload("hl_st_tree_lut", p.tree_lut, 4n, true);
    let d_uopp = this.acquireAndUpload("hl_dyn_uopp", p.uopp_slice, 4n, false);
    let k1a = this._kernels.hollinger_grazing_pass1a;
    let k1b = this._kernels.hollinger_grazing_pass1b;
    let queue = global.GeoPNG.gpu._queue;

    if (
      !d_cd || !d_cnn || !d_crop || !d_g25 || !d_g75 || !d_hg || !d_hlz || !d_hp || !d_hr ||
      !d_imult || !d_iso || !d_kg || !d_la || !d_la25 || !d_la_clean || !d_maxln || !d_oc ||
      !d_og || !d_op || !d_or || !d_psids || !d_siso || !d_sset || !d_tlut || !d_uopp || !k1a || !k1b
    ) {
      return false;
    }

    let is_2026 = p.is_2026 ? 1 : 0;
    this.dispatchWavesSync(TOTAL_PX, 0, (arg0_off, arg1_cnt, arg2_glob, arg3_loc) => {
      cl.clSetKernelArgMem(k1a, 0, 8, [d_hg.mem]);
      cl.clSetKernelArgMem(k1a, 1, 8, [d_hp.mem]);
      cl.clSetKernelArgMem(k1a, 2, 8, [d_hr.mem]);
      cl.clSetKernelArgMem(k1a, 3, 8, [d_la.mem]);
      cl.clSetKernelArgMem(k1a, 4, 8, [d_uopp.mem]);
      cl.clSetKernelArgMem(k1a, 5, 8, [d_crop.mem]);
      cl.clSetKernelArgMem(k1a, 6, 8, [d_maxln.mem]);
      cl.clSetKernelArgMem(k1a, 7, 8, [d_iso.mem]);
      cl.clSetKernelArgMem(k1a, 8, 8, [d_psids.mem]);
      cl.clSetKernelArgMem(k1a, 9, 8, [d_siso.mem]);
      cl.clSetKernelArgMem(k1a, 10, 8, [d_sset.mem]);
      cl.clSetKernelArgMem(k1a, 11, 8, [d_imult.mem]);
      cl.clSetKernelArgMem(k1a, 12, 8, [d_op.mem]);
      cl.clSetKernelArgMem(k1a, 13, 8, [d_or.mem]);
      cl.clSetKernelArgMem(k1a, 14, 8, [d_oc.mem]);
      cl.clSetKernelArgMem(k1a, 15, 8, [d_og.mem]);
      cl.clSetKernelArgMem(k1a, 16, 8, [d_la_clean.mem]);
      cl.clSetKernelArgU32(k1a, 17, 4, [arg0_off]);
      cl.clSetKernelArgU32(k1a, 18, 4, [arg1_cnt]);
      cl.clSetKernelArgI32(k1a, 19, 4, [p.year]);
      cl.clSetKernelArgI32(k1a, 20, 4, [is_2026]);
      cl.clEnqueueNDRangeKernel(queue, k1a, 1, null, [arg2_glob], [arg3_loc], 0, null, null);
    });

    this.dispatchWavesSync(TOTAL_PX, 0, (arg0_off, arg1_cnt, arg2_glob, arg3_loc) => {
      cl.clSetKernelArgMem(k1b, 0, 8, [d_op.mem]);
      cl.clSetKernelArgMem(k1b, 1, 8, [d_or.mem]);
      cl.clSetKernelArgMem(k1b, 2, 8, [d_oc.mem]);
      cl.clSetKernelArgMem(k1b, 3, 8, [d_og.mem]);
      cl.clSetKernelArgMem(k1b, 4, 8, [d_la_clean.mem]);
      cl.clSetKernelArgMem(k1b, 5, 8, [d_uopp.mem]);
      cl.clSetKernelArgMem(k1b, 6, 8, [d_crop.mem]);
      cl.clSetKernelArgMem(k1b, 7, 8, [d_maxln.mem]);
      cl.clSetKernelArgMem(k1b, 8, 8, [d_cd.mem]);
      cl.clSetKernelArgMem(k1b, 9, 8, [d_cnn.mem]);
      cl.clSetKernelArgMem(k1b, 10, 8, [d_hlz.mem]);
      cl.clSetKernelArgMem(k1b, 11, 8, [d_kg.mem]);
      cl.clSetKernelArgMem(k1b, 12, 8, [d_tlut.mem]);
      cl.clSetKernelArgMem(k1b, 13, 8, [d_iso.mem]);
      cl.clSetKernelArgMem(k1b, 14, 8, [d_psids.mem]);
      cl.clSetKernelArgMem(k1b, 15, 8, [d_siso.mem]);
      cl.clSetKernelArgMem(k1b, 16, 8, [d_la25.mem]);
      cl.clSetKernelArgMem(k1b, 17, 8, [d_g25.mem]);
      cl.clSetKernelArgMem(k1b, 18, 8, [d_g75.mem]);
      cl.clSetKernelArgU32(k1b, 19, 4, [arg0_off]);
      cl.clSetKernelArgU32(k1b, 20, 4, [arg1_cnt]);
      cl.clSetKernelArgI32(k1b, 21, 4, [p.width]);
      cl.clSetKernelArgI32(k1b, 22, 4, [p.height]);
      cl.clSetKernelArgI32(k1b, 23, 4, [p.year]);
      cl.clEnqueueNDRangeKernel(queue, k1b, 1, null, [arg2_glob], [arg3_loc], 0, null, null);
    });

    let reads = [
      [d_op.mem, p.out_past],
      [d_or.mem, p.out_range],
      [d_oc.mem, p.out_conv],
      [d_og.mem, p.out_graz],
      [d_la_clean.mem, p.la_clean],
    ];
    for (let i = 0; i < reads.length; i++) {
      let arr = reads[i][1];
      cl.clEnqueueReadBuffer(queue, reads[i][0], 1, 0, arr.byteLength, new Uint8Array(arr.buffer, arr.byteOffset, arr.byteLength), 0, null, null);
    }

    //Return statement
    return true;
  }

  /**
   * Executes 8 iterations of 1-degree-conservative Tobler (1979) 5-arcminute pycnophylactic downscaling resident in VRAM.
   *
   * @param {Float32Array} arg0_b_target
   * @param {Float32Array} arg1_b_w
   * @param {Float32Array} arg2_avail
   * @param {Float32Array} arg3_w_shift
   * @param {Float32Array} arg4_out_grid
   * @param {number} [arg5_iters=8]
   *
   * @returns {boolean}
   */
  static runShiftingPycnophylactic5m (arg0_b_target, arg1_b_w, arg2_avail, arg3_w_shift, arg4_out_grid, arg5_iters) {
    //Convert from parameters
    let b_target = arg0_b_target;
    let b_w = arg1_b_w;
    let avail = arg2_avail;
    let w_shift = arg3_w_shift;
    let out_grid = arg4_out_grid;
    let iters = (arg5_iters !== undefined) ? arg5_iters : 8;

    //Guard clause
    if (!this.isAvailable()) return false;

    //Declare local instance variables
    let cl = global.GeoPNG.gpu._cl;
    let d_act = global.GeoPNG.gpu.acquireBuffer("hl_sh_act", TOTAL_PX, 1n);
    let d_av = this.acquireAndUpload("hl_sh_av", avail, 4n, false);
    let d_bt = this.acquireAndUpload("hl_sh_bt", b_target, 4n, false);
    let d_bw = this.acquireAndUpload("hl_sh_bw", b_w, 4n, false);
    let d_out = global.GeoPNG.gpu.acquireBuffer("hl_sh_out", TOTAL_PX*4, 1n);
    let d_rate = global.GeoPNG.gpu.acquireBuffer("hl_sh_rate", TOTAL_PX*4, 1n);
    let d_ws = this.acquireAndUpload("hl_sh_ws", w_shift, 4n, false);
    let k_app = this._kernels.hollinger_shifting_apply_rate;
    let k_blk = this._kernels.hollinger_shifting_block_rescale;
    let k_init = this._kernels.hollinger_shifting_init;
    let k_lap = this._kernels.hollinger_shifting_laplacian;
    let queue = global.GeoPNG.gpu._queue;

    if (!d_act || !d_av || !d_bt || !d_bw || !d_out || !d_rate || !d_ws || !k_init || !k_lap || !k_app || !k_blk)
      return false;

    this.dispatchWavesSync(TOTAL_PX, 0, (arg0_off, arg1_cnt, arg2_glob, arg3_loc) => {
      cl.clSetKernelArgMem(k_init, 0, 8, [d_bt.mem]);
      cl.clSetKernelArgMem(k_init, 1, 8, [d_bw.mem]);
      cl.clSetKernelArgMem(k_init, 2, 8, [d_av.mem]);
      cl.clSetKernelArgMem(k_init, 3, 8, [d_ws.mem]);
      cl.clSetKernelArgMem(k_init, 4, 8, [d_out.mem]);
      cl.clSetKernelArgMem(k_init, 5, 8, [d_act.mem]);
      cl.clSetKernelArgU32(k_init, 6, 4, [arg0_off]);
      cl.clSetKernelArgU32(k_init, 7, 4, [arg1_cnt]);
      cl.clSetKernelArgI32(k_init, 8, 4, [4320]);
      cl.clSetKernelArgI32(k_init, 9, 4, [12]);
      cl.clSetKernelArgI32(k_init, 10, 4, [360]);
      cl.clEnqueueNDRangeKernel(queue, k_init, 1, null, [arg2_glob], [arg3_loc], 0, null, null);
    });

    let b_glob = Math.ceil(TOTAL_BLOCKS/256)*256;
    for (let it = 0; it < iters; it++) {
      this.dispatchWavesSync(TOTAL_PX, 0, (arg0_off, arg1_cnt, arg2_glob, arg3_loc) => {
        cl.clSetKernelArgMem(k_lap, 0, 8, [d_out.mem]);
        cl.clSetKernelArgMem(k_lap, 1, 8, [d_ws.mem]);
        cl.clSetKernelArgMem(k_lap, 2, 8, [d_act.mem]);
        cl.clSetKernelArgMem(k_lap, 3, 8, [d_rate.mem]);
        cl.clSetKernelArgU32(k_lap, 4, 4, [arg0_off]);
        cl.clSetKernelArgU32(k_lap, 5, 4, [arg1_cnt]);
        cl.clSetKernelArgI32(k_lap, 6, 4, [4320]);
        cl.clSetKernelArgI32(k_lap, 7, 4, [2160]);
        cl.clEnqueueNDRangeKernel(queue, k_lap, 1, null, [arg2_glob], [arg3_loc], 0, null, null);
      });

      this.dispatchWavesSync(TOTAL_PX, 0, (arg0_off, arg1_cnt, arg2_glob, arg3_loc) => {
        cl.clSetKernelArgMem(k_app, 0, 8, [d_rate.mem]);
        cl.clSetKernelArgMem(k_app, 1, 8, [d_ws.mem]);
        cl.clSetKernelArgMem(k_app, 2, 8, [d_av.mem]);
        cl.clSetKernelArgMem(k_app, 3, 8, [d_act.mem]);
        cl.clSetKernelArgMem(k_app, 4, 8, [d_out.mem]);
        cl.clSetKernelArgU32(k_app, 5, 4, [arg0_off]);
        cl.clSetKernelArgU32(k_app, 6, 4, [arg1_cnt]);
        cl.clEnqueueNDRangeKernel(queue, k_app, 1, null, [arg2_glob], [arg3_loc], 0, null, null);
      });

      cl.clSetKernelArgMem(k_blk, 0, 8, [d_bt.mem]);
      cl.clSetKernelArgMem(k_blk, 1, 8, [d_av.mem]);
      cl.clSetKernelArgMem(k_blk, 2, 8, [d_act.mem]);
      cl.clSetKernelArgMem(k_blk, 3, 8, [d_out.mem]);
      cl.clSetKernelArgU32(k_blk, 4, 4, [TOTAL_BLOCKS]);
      cl.clSetKernelArgI32(k_blk, 5, 4, [4320]);
      cl.clSetKernelArgI32(k_blk, 6, 4, [12]);
      cl.clSetKernelArgI32(k_blk, 7, 4, [360]);
      cl.clEnqueueNDRangeKernel(queue, k_blk, 1, null, [b_glob], [256], 0, null, null);
      cl.clFinish(queue);
    }

    cl.clEnqueueReadBuffer(queue, d_out.mem, 1, 0, out_grid.byteLength, new Uint8Array(out_grid.buffer, out_grid.byteOffset, out_grid.byteLength), 0, null, null);

    //Return statement
    return true;
  }

  /**
   * Releases compiled OpenCL kernels, program, and cached static buffer references.
   */
  static shutdown () {
    let cl = (global.GeoPNG && global.GeoPNG.gpu) ? global.GeoPNG.gpu._cl : null;
    if (cl && this._kernels) {
      let keys = Object.keys(this._kernels);
      for (let i = 0; i < keys.length; i++) {
        try { cl.clReleaseKernel(this._kernels[keys[i]]); } catch (e) {}
      }
    }
    if (cl && this._program) {
      try { cl.clReleaseProgram(this._program); } catch (e) {}
    }
    this._kernels = null;
    this._last_refs = {};
    this._program = null;
    this._ready = false;
  }
}

module.exports = HollingerLanduseGPU;
