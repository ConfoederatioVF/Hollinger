"use strict";

/**
 * OpenCL 3.0 GPU kernels for Hollinger Land-Use Transformation (Steps C2, C3, C4):
 * - C2 Cropland Pass 1A (core capping, 2026 multipliers, SIDS settlement gating) & Pass 1B (5x5 marginal coast + paleo shelf) + Derived sums
 * - C3 Grazing Pass 1A & Pass 1B (pasture, rangeland, conv_rangeland, grazing)
 * - C4 Shifting Cultivation 1-deg-conservative Tobler (1979) 5-arcminute pycnophylactic solver resident in VRAM
 */
let HOLLINGER_OPENCL_KERNELS = `
inline float compute_crop_suit(uchar hlz_c, uchar kg_c) {
  if (hlz_c == 0 || kg_c == 0 || hlz_c == 1 || kg_c == 30) return 0.0f;
  if (kg_c == 29) return 0.02f;
  if (hlz_c >= 2 && hlz_c <= 5) return 0.08f;
  if (kg_c == 4 || kg_c == 5) return 0.15f;
  if (kg_c == 6 || kg_c == 7) return 0.55f;
  if (hlz_c >= 6 && hlz_c <= 10) return 0.35f;
  return 1.0f;
}

inline float compute_graz_suit(uchar hlz_c, uchar kg_c) {
  if (hlz_c == 0 || kg_c == 0 || hlz_c == 1 || kg_c == 30) return 0.0f;
  if (kg_c == 29) return 0.12f;
  if (kg_c == 4 || kg_c == 5) return 0.30f;
  if (kg_c == 6 || kg_c == 7) return 0.85f;
  return 1.0f;
}

inline float local_core_intensity(
  __global const float* core_slice,
  __global const float* hyde_maxln,
  __global const float* la_clean,
  int row,
  int col,
  uint nn_idx,
  int width,
  int height
) {
  float nn_la = la_clean[nn_idx];
  float d_nn = (nn_la > 0.0f) ? fmin(1.0f, fmax(0.0f, core_slice[nn_idx]/nn_la)) : 0.0f;
  if (d_nn <= 0.0f) return 0.0f;

  int r_min = (row - 2 > 0) ? (row - 2) : 0;
  int r_max = (row + 2 < height - 1) ? (row + 2) : (height - 1);
  float sum_val = 0.0f;
  float sum_area = 0.0f;

  for (int r = r_min; r <= r_max; r++) {
    int row_off = r*width;
    int dr = r - row;
    for (int dc = -2; dc <= 2; dc++) {
      int c = col + dc;
      if (c < 0) c += width;
      else if (c >= width) c -= width;
      int idx = row_off + c;
      if (hyde_maxln[idx] <= 0.0f) continue;
      float la_p = la_clean[idx];
      if (la_p <= 0.0f) continue;
      float d_p = fmin(1.0f, fmax(0.0f, core_slice[idx]/la_p));
      float w = 1.0f/(float)(1 + dr*dr + dc*dc);
      sum_val += d_p*w;
      sum_area += w;
    }
  }

  float d_idw = (sum_area > 0.0f) ? fmin(1.0f, fmax(0.0f, sum_val/sum_area)) : d_nn;
  float d_blend = 0.25f*d_idw + 0.75f*d_nn;
  float d_cap = fmin(0.98f, 1.8f*d_nn);
  return fmin(1.0f, fmax(0.0f, fmin(d_blend, d_cap)));
}

__kernel void hollinger_cropland_pass1a(
  __global const float* h_ir_rice,
  __global const float* h_rf_rice,
  __global const float* h_ir_norice,
  __global const float* h_rf_norice,
  __global const float* raw_la,
  __global const float* raw_uopp,
  __global const float* hyde_maxln,
  __global const ushort* ext_iso,
  __global const short* pixel_sids_idx,
  __global const int* sids_iso_num,
  __global const int* sids_settle_yr,
  __global const float* mult_crop,
  __global const float* mult_irri,
  __global const float* mult_rice,
  __global float* out0,
  __global float* out1,
  __global float* out2,
  __global float* out3,
  __global float* la_clean,
  const uint off,
  const uint cnt,
  const int year,
  const int is_2026
) {
  uint gid = get_global_id(0);
  if (gid >= cnt) return;
  uint i = off + gid;

  float rl = raw_la[i];
  float la = (isfinite(rl) && rl > 0.0f) ? rl : 0.0f;
  la_clean[i] = la;
  if (la <= 0.0f) {
    out0[i] = 0.0f; out1[i] = 0.0f; out2[i] = 0.0f; out3[i] = 0.0f;
    return;
  }

  float ru = raw_uopp[i];
  float u = (isfinite(ru) && ru > 0.0f) ? ru : 0.0f;
  float avail = fmax(0.0f, la - u);
  if (avail <= 0.0f) {
    out0[i] = 0.0f; out1[i] = 0.0f; out2[i] = 0.0f; out3[i] = 0.0f;
    return;
  }

  short s_idx = pixel_sids_idx[i];
  ushort iso = ext_iso[i];
  if (s_idx >= 0 && (int)iso == sids_iso_num[s_idx] && year < sids_settle_yr[s_idx]) {
    out0[i] = 0.0f; out1[i] = 0.0f; out2[i] = 0.0f; out3[i] = 0.0f;
    return;
  }

  if (hyde_maxln[i] <= 0.0f) {
    out0[i] = 0.0f; out1[i] = 0.0f; out2[i] = 0.0f; out3[i] = 0.0f;
    return;
  }

  float v0 = h_ir_rice[i];
  float v1 = h_rf_rice[i];
  float v2 = h_ir_norice[i];
  float v3 = h_rf_norice[i];
  v0 = (isfinite(v0) && v0 > 0.0f) ? v0 : 0.0f;
  v1 = (isfinite(v1) && v1 > 0.0f) ? v1 : 0.0f;
  v2 = (isfinite(v2) && v2 > 0.0f) ? v2 : 0.0f;
  v3 = (isfinite(v3) && v3 > 0.0f) ? v3 : 0.0f;

  if (is_2026 != 0) {
    float mc = mult_crop[iso];
    float mi = mult_irri[iso];
    float mr = mult_rice[iso];
    float mir = 0.5f*(mi + mr);
    if (v0 > 0.0f) v0 *= mir;
    if (v1 > 0.0f) v1 *= mr;
    if (v2 > 0.0f) v2 *= mi;
    if (v3 > 0.0f) v3 *= mc;
  }

  float s4 = v0 + v1 + v2 + v3;
  if (s4 > avail) {
    float cap_ratio = avail/s4;
    v0 *= cap_ratio;
    v1 *= cap_ratio;
    v2 *= cap_ratio;
    v3 *= cap_ratio;
  }

  out0[i] = v0;
  out1[i] = v1;
  out2[i] = v2;
  out3[i] = v3;
}

__kernel void hollinger_cropland_pass1b(
  __global float* out0,
  __global float* out1,
  __global float* out2,
  __global float* out3,
  __global const float* la_clean,
  __global const float* raw_uopp,
  __global const float* hyde_maxln,
  __global const float* core_dist,
  __global const uint* core_nn,
  __global const uchar* hlz,
  __global const uchar* kg,
  __global const ushort* ext_iso,
  __global const short* pixel_sids_idx,
  __global const int* sids_iso_num,
  __global const float* la2025,
  __global const float* ghsl25,
  __global const float* ghsl75,
  const uint off,
  const uint cnt,
  const int width,
  const int height,
  const int year
) {
  uint gid = get_global_id(0);
  if (gid >= cnt) return;
  uint i = off + gid;

  float la = la_clean[i];
  if (la <= 0.0f || hyde_maxln[i] > 0.0f) return;

  float ru = raw_uopp[i];
  float u = (isfinite(ru) && ru > 0.0f) ? ru : 0.0f;
  float avail = fmax(0.0f, la - u);
  if (avail <= 0.0f) return;

  short s_idx = pixel_sids_idx[i];
  if (s_idx >= 0 && (int)ext_iso[i] == sids_iso_num[s_idx]) return;

  int row = (int)(i/(uint)width);
  float lat = 90.0f - ((float)row + 0.5f)*(180.0f/(float)height);
  if (lat <= -60.0f) return;

  float d_px = core_dist[i];
  if (d_px >= 18.0f) return;

  if (d_px > 3.0f) {
    if (la2025[i] > 0.0f) {
      if (!(lat > -50.0f && ghsl25[i] >= 10.0f && (year >= 1950 || (ghsl75[i] >= 5.0f && lat < 70.0f)))) return;
    } else {
      if (!(lat > -60.0f && lat < 70.0f)) return;
    }
  }

  uchar hlz_c = hlz[i];
  uchar kg_c = kg[i];
  float ice_free = (hlz_c == 0 || hlz_c == 1 || kg_c == 0 || kg_c == 30) ? 0.0f : 1.0f;
  float cs = (d_px <= 3.0f) ? ice_free : compute_crop_suit(hlz_c, kg_c);
  if (cs <= 0.0f) return;

  uint nn = core_nn[i];
  float v0 = 0.0f, v1 = 0.0f, v2 = 0.0f, v3 = 0.0f;

  if (d_px <= 3.0f) {
    int col = (int)(i - (uint)row*(uint)width);
    float taper = (d_px <= 1.5f) ? 1.0f : 0.88f;
    float scale_m = la*taper*cs;
    v0 = local_core_intensity(out0, hyde_maxln, la_clean, row, col, nn, width, height)*scale_m;
    v1 = local_core_intensity(out1, hyde_maxln, la_clean, row, col, nn, width, height)*scale_m;
    v2 = local_core_intensity(out2, hyde_maxln, la_clean, row, col, nn, width, height)*scale_m;
    v3 = local_core_intensity(out3, hyde_maxln, la_clean, row, col, nn, width, height)*scale_m;
  } else {
    float nn_m = hyde_maxln[nn];
    float la_nn = la_clean[nn];
    if (nn_m > 0.0f && la_nn > 0.0f) {
      float decay = exp(-(d_px - 3.0f)/6.0f)*(1.0f - (d_px - 3.0f)/15.0f);
      float factor = decay*cs*la;
      v0 = fmin(1.0f, fmax(0.0f, out0[nn]/la_nn))*factor;
      v1 = fmin(1.0f, fmax(0.0f, out1[nn]/la_nn))*factor;
      v2 = fmin(1.0f, fmax(0.0f, out2[nn]/la_nn))*factor;
      v3 = fmin(1.0f, fmax(0.0f, out3[nn]/la_nn))*factor;
    }
  }

  float s4 = v0 + v1 + v2 + v3;
  if (s4 < 1e-4f) {
    v0 = 0.0f; v1 = 0.0f; v2 = 0.0f; v3 = 0.0f;
  } else if (s4 > avail) {
    float cap_ratio = avail/s4;
    v0 *= cap_ratio;
    v1 *= cap_ratio;
    v2 *= cap_ratio;
    v3 *= cap_ratio;
  }

  out0[i] = v0;
  out1[i] = v1;
  out2[i] = v2;
  out3[i] = v3;
}

__kernel void hollinger_cropland_derived(
  __global const float* out0,
  __global const float* out1,
  __global const float* out2,
  __global const float* out3,
  __global float* tot_rice,
  __global float* tot_irri,
  __global float* tot_rainfed,
  __global float* cropland,
  const uint off,
  const uint cnt
) {
  uint gid = get_global_id(0);
  if (gid >= cnt) return;
  uint i = off + gid;

  float v0 = out0[i];
  float v1 = out1[i];
  float v2 = out2[i];
  float v3 = out3[i];
  float ti = v0 + v2;
  float tr = v1 + v3;
  tot_rice[i] = v0 + v1;
  tot_irri[i] = ti;
  tot_rainfed[i] = tr;
  cropland[i] = ti + tr;
}

__kernel void hollinger_grazing_pass1a(
  __global const float* h_graz,
  __global const float* h_past,
  __global const float* h_range,
  __global const float* raw_la,
  __global const float* raw_uopp,
  __global const float* raw_crop,
  __global const float* hyde_maxln,
  __global const ushort* ext_iso,
  __global const short* pixel_sids_idx,
  __global const int* sids_iso_num,
  __global const int* sids_settle_yr,
  __global const float* iso_mult,
  __global float* out_past,
  __global float* out_range,
  __global float* out_conv,
  __global float* out_graz,
  __global float* la_clean,
  const uint off,
  const uint cnt,
  const int year,
  const int is_2026
) {
  uint gid = get_global_id(0);
  if (gid >= cnt) return;
  uint i = off + gid;

  float rl = raw_la[i];
  float la = (isfinite(rl) && rl > 0.0f) ? rl : 0.0f;
  la_clean[i] = la;
  if (la <= 0.0f) {
    out_past[i] = 0.0f; out_range[i] = 0.0f; out_conv[i] = 0.0f; out_graz[i] = 0.0f;
    return;
  }

  float ru = raw_uopp[i];
  float rc = raw_crop[i];
  float u = (isfinite(ru) && ru > 0.0f) ? ru : 0.0f;
  float c = (isfinite(rc) && rc > 0.0f) ? rc : 0.0f;
  float avail_graz = fmax(0.0f, la - u - c);
  short s_idx = pixel_sids_idx[i];
  ushort iso = ext_iso[i];

  if (avail_graz <= 0.0f || (s_idx >= 0 && (int)iso == sids_iso_num[s_idx] && year < sids_settle_yr[s_idx])) {
    out_past[i] = 0.0f; out_range[i] = 0.0f; out_conv[i] = 0.0f; out_graz[i] = 0.0f;
    return;
  }

  if (hyde_maxln[i] <= 0.0f) {
    out_past[i] = 0.0f; out_range[i] = 0.0f; out_conv[i] = 0.0f; out_graz[i] = 0.0f;
    return;
  }

  float gp = h_past[i];
  float gr = h_range[i];
  float gg = h_graz[i];
  float past = (isfinite(gp) && gp > 0.0f) ? gp : 0.0f;
  float range = (isfinite(gr) && gr > 0.0f) ? gr : 0.0f;
  float graz = (isfinite(gg) && gg > 0.0f) ? gg : 0.0f;
  float conv = fmax(0.0f, graz - past - range);

  if (is_2026 != 0) {
    float mult = iso_mult[iso];
    past *= mult;
    range *= mult;
    conv *= mult;
  }

  float sum3 = past + range + conv;
  if (sum3 > avail_graz) {
    float cap_ratio = avail_graz/sum3;
    past *= cap_ratio;
    range *= cap_ratio;
    conv *= cap_ratio;
  }

  out_past[i] = past;
  out_range[i] = range;
  out_conv[i] = conv;
  out_graz[i] = past + range + conv;
}

__kernel void hollinger_grazing_pass1b(
  __global float* out_past,
  __global float* out_range,
  __global float* out_conv,
  __global float* out_graz,
  __global const float* la_clean,
  __global const float* raw_uopp,
  __global const float* raw_crop,
  __global const float* hyde_maxln,
  __global const float* core_dist,
  __global const uint* core_nn,
  __global const uchar* hlz,
  __global const uchar* kg,
  __global const uchar* tree_lut,
  __global const ushort* ext_iso,
  __global const short* pixel_sids_idx,
  __global const int* sids_iso_num,
  __global const float* la2025,
  __global const float* ghsl25,
  __global const float* ghsl75,
  const uint off,
  const uint cnt,
  const int width,
  const int height,
  const int year
) {
  uint gid = get_global_id(0);
  if (gid >= cnt) return;
  uint i = off + gid;

  float la = la_clean[i];
  if (la <= 0.0f || hyde_maxln[i] > 0.0f) return;

  float ru = raw_uopp[i];
  float rc = raw_crop[i];
  float u = (isfinite(ru) && ru > 0.0f) ? ru : 0.0f;
  float c = (isfinite(rc) && rc > 0.0f) ? rc : 0.0f;
  float avail_graz = fmax(0.0f, la - u - c);
  if (avail_graz <= 0.0f) return;

  short s_idx = pixel_sids_idx[i];
  if (s_idx >= 0 && (int)ext_iso[i] == sids_iso_num[s_idx]) return;

  int row = (int)(i/(uint)width);
  float lat = 90.0f - ((float)row + 0.5f)*(180.0f/(float)height);
  if (lat <= -60.0f) return;

  float d_px = core_dist[i];
  if (d_px >= 18.0f) return;

  if (d_px > 3.0f) {
    if (la2025[i] > 0.0f) {
      if (!(lat > -50.0f && ghsl25[i] >= 10.0f && (year >= 1950 || (ghsl75[i] >= 5.0f && lat < 70.0f)))) return;
    } else {
      if (!(lat > -60.0f && lat < 70.0f)) return;
    }
  }

  uchar hlz_c = hlz[i];
  uchar kg_c = kg[i];
  uint nn = core_nn[i];
  float past = 0.0f, range = 0.0f, conv = 0.0f;

  if (d_px <= 3.0f) {
    float suit = (hlz_c == 0 || hlz_c == 1 || kg_c == 0 || kg_c == 30) ? 0.0f : 1.0f;
    if (suit <= 0.0f) return;
    int col = (int)(i - (uint)row*(uint)width);
    float taper = (d_px <= 1.5f) ? 1.0f : 0.88f;
    float scale = la*taper*suit;
    past = local_core_intensity(out_past, hyde_maxln, la_clean, row, col, nn, width, height)*scale;
    range = local_core_intensity(out_range, hyde_maxln, la_clean, row, col, nn, width, height)*scale;
    conv = local_core_intensity(out_conv, hyde_maxln, la_clean, row, col, nn, width, height)*scale;
  } else {
    float m_nn = hyde_maxln[nn];
    float la_nn = la_clean[nn];
    if (m_nn > 0.0f && la_nn > 0.0f) {
      float d_nn_graz = fmin(1.0f, fmax(0.0f, out_graz[nn]/la_nn));
      float d_nn_past = fmin(1.0f, fmax(0.0f, out_past[nn]/la_nn));
      float decay = exp(-(d_px - 3.0f)/6.0f)*(1.0f - (d_px - 3.0f)/15.0f);
      float suit = compute_graz_suit(hlz_c, kg_c);
      float scale = decay*suit*la;
      float g_tot = d_nn_graz*scale;
      int is_tree = (hlz_c < 64 && tree_lut[hlz_c] == 1) ? 1 : 0;
      past = fmin(g_tot, d_nn_past*scale);
      float graz_ext = fmax(0.0f, g_tot - past);
      conv = (is_tree != 0) ? graz_ext : 0.0f;
      range = (is_tree != 0) ? 0.0f : graz_ext;
    }
  }

  float sum3 = past + range + conv;
  if (sum3 < 1e-4f) {
    past = 0.0f; range = 0.0f; conv = 0.0f;
  } else if (sum3 > avail_graz) {
    float cap_ratio = avail_graz/sum3;
    past *= cap_ratio;
    range *= cap_ratio;
    conv *= cap_ratio;
  }

  out_past[i] = past;
  out_range[i] = range;
  out_conv[i] = conv;
  out_graz[i] = past + range + conv;
}

__kernel void hollinger_shifting_init(
  __global const float* b_target,
  __global const float* b_w,
  __global const float* avail,
  __global const float* w_shift,
  __global float* out_grid,
  __global uchar* active_mask,
  const uint off,
  const uint cnt,
  const int width,
  const int block_px,
  const int block_w
) {
  uint gid = get_global_id(0);
  if (gid >= cnt) return;
  uint i = off + gid;

  int y = (int)(i/(uint)width);
  int x = (int)(i - (uint)y*(uint)width);
  int b = (y/block_px)*block_w + (x/block_px);
  float bt = b_target[b];
  float bw = b_w[b];
  float av = avail[i];
  float ws = w_shift[i];

  if (bt > 0.0f && bw > 0.0f && av > 0.0f && ws > 0.0f) {
    active_mask[i] = 1;
    out_grid[i] = fmin(av, bt*(ws/bw));
  } else {
    active_mask[i] = 0;
    out_grid[i] = 0.0f;
  }
}

__kernel void hollinger_shifting_laplacian(
  __global const float* out_grid,
  __global const float* w_shift,
  __global const uchar* active_mask,
  __global float* rate_next,
  const uint off,
  const uint cnt,
  const int width,
  const int height
) {
  uint gid = get_global_id(0);
  if (gid >= cnt) return;
  uint i = off + gid;
  if (active_mask[i] == 0) {
    rate_next[i] = 0.0f;
    return;
  }

  int y = (int)(i/(uint)width);
  int x = (int)(i - (uint)y*(uint)width);
  uint row_off = (uint)y*(uint)width;
  float r0 = (out_grid[i] > 0.0f) ? (out_grid[i]/w_shift[i]) : 0.0f;
  float acc_n = 4.0f*r0;
  float acc_d = 4.0f;

  uint xl = (x == 0) ? (uint)(width - 1) : (uint)(x - 1);
  uint xr = (x == width - 1) ? 0u : (uint)(x + 1);
  uint jl = row_off + xl;
  uint jr = row_off + xr;

  if (active_mask[jl] != 0) { acc_n += (out_grid[jl] > 0.0f) ? (out_grid[jl]/w_shift[jl]) : 0.0f; acc_d += 1.0f; }
  if (active_mask[jr] != 0) { acc_n += (out_grid[jr] > 0.0f) ? (out_grid[jr]/w_shift[jr]) : 0.0f; acc_d += 1.0f; }
  if (y > 0) {
    uint ju = i - (uint)width;
    if (active_mask[ju] != 0) { acc_n += (out_grid[ju] > 0.0f) ? (out_grid[ju]/w_shift[ju]) : 0.0f; acc_d += 1.0f; }
  }
  if (y + 1 < height) {
    uint jd = i + (uint)width;
    if (active_mask[jd] != 0) { acc_n += (out_grid[jd] > 0.0f) ? (out_grid[jd]/w_shift[jd]) : 0.0f; acc_d += 1.0f; }
  }

  rate_next[i] = acc_n/acc_d;
}

__kernel void hollinger_shifting_apply_rate(
  __global const float* rate_next,
  __global const float* w_shift,
  __global const float* avail,
  __global const uchar* active_mask,
  __global float* out_grid,
  const uint off,
  const uint cnt
) {
  uint gid = get_global_id(0);
  if (gid >= cnt) return;
  uint i = off + gid;
  if (active_mask[i] != 0)
    out_grid[i] = fmin(avail[i], fmax(0.0f, rate_next[i]*w_shift[i]));
}

__kernel void hollinger_shifting_block_rescale(
  __global const float* b_target,
  __global const float* avail,
  __global const uchar* active_mask,
  __global float* out_grid,
  const uint total_blocks,
  const int width,
  const int block_px,
  const int block_w
) {
  uint b = get_global_id(0);
  if (b >= total_blocks) return;

  float tgt = b_target[b];
  if (tgt <= 0.0f) return;

  int by = (int)(b/(uint)block_w);
  int bx = (int)(b - (uint)by*(uint)block_w);
  int y0 = by*block_px;
  int x0 = bx*block_px;

  for (int c_pass = 0; c_pass < 2; c_pass++) {
    double cur = 0.0;
    double head = 0.0;
    for (int dy = 0; dy < block_px; dy++) {
      int row = (y0 + dy)*width + x0;
      for (int dx = 0; dx < block_px; dx++) {
        int i = row + dx;
        if (active_mask[i] == 0) continue;
        float v = out_grid[i];
        if (v <= 0.0f) continue;
        cur += (double)v;
        if (c_pass == 0 || v < avail[i] - 1e-7f) head += (double)v;
      }
    }
    if (head <= 1e-9) break;
    double diff = (double)tgt - cur;
    if (fabs(diff) <= 1e-6) break;
    float mult = (float)fmax(0.0, 1.0 + diff/head);
    for (int dy = 0; dy < block_px; dy++) {
      int row = (y0 + dy)*width + x0;
      for (int dx = 0; dx < block_px; dx++) {
        int i = row + dx;
        if (active_mask[i] == 0) continue;
        float v = out_grid[i];
        if (v <= 0.0f) continue;
        if (c_pass > 0 && v >= avail[i] - 1e-7f) continue;
        out_grid[i] = fmin(avail[i], fmax(0.0f, v*mult));
      }
    }
  }
}
`;

module.exports = { HOLLINGER_OPENCL_KERNELS: HOLLINGER_OPENCL_KERNELS };
