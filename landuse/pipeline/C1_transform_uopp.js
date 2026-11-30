"use strict";

let fs = require("node:fs");
let os = require("node:os");
let path = require("node:path");
let { Worker, isMainThread, parentPort, workerData } = require("node:worker_threads");

let GeoGridUtils = require("../../core/GeoGridUtils");
let LanduseHarmoniser = require("../../core/LanduseHarmoniser");
let NetCDF4Writer = require("../../core/NetCDF4Writer");

/**
 * Pass-3 Harmonisation & Transformation Pipeline for `uopp` (Urban built-up area, km2/cell).
 * Processes all 219 timesteps (-10000..2026) across worker_threads with dynamic landarea.nc masking,
 * 5x5 IDW + GHSL marginal coastline continuity, coastal/reclamation redistribution, paleo-shelf
 * climate-modulated decay, and SIDS / isolated-island Gapminder+WDI+GHSL reconstruction.
 */
class C1_TransformUopp {
  static _hyde_pop_m = [[-10000, 4.487], [-5000, 19.082], [-2000, 72.477], [0, 231.852], [1000, 321.831], [1500, 502.202], [1700, 591.084], [1800, 950.0], [1850, 1286.803], [1900, 1657.57], [1950, 2529.636], [2000, 6116.674], [2025, 7982.045]];
  static _hyde_uopp_km2 = [[-10000, 0.0], [-5000, 6.71], [-2000, 82.04], [0, 1321.22], [1000, 4003.25], [1500, 9528.26], [1700, 13275.47], [1850, 47179.76], [1900, 123827.88], [1950, 204720.21], [2000, 528723.39], [2025, 860255.97]];
  static _hyde_urb_pct = [[-10000, 0.0], [-5000, 0.14], [-2000, 0.47], [0, 2.42], [1000, 5.0], [1500, 5.98], [1700, 7.15], [1850, 10.05], [1900, 16.22], [1950, 29.06], [1961, 34.0], [2000, 46.81], [2025, 57.45]];
  static _rho_curve = [[-5000, 0.72], [0, 0.78], [1000, 0.74], [1500, 0.58], [1700, 0.59], [1850, 0.51], [1900, 0.42], [1950, 0.66], [2000, 1.0], [2025, 1.0], [2026, 1.0]];

  /**
   * Redistributes displaced coastal/reclamation HYDE urban area onto valid adjacent land_area > 0 cells
   * within a 2-pixel Moore neighbourhood weighted by remaining capacity and inverse squared distance.
   *
   * @param {Object} arg0_ctx
   *  @param {Array<Array<number>>} arg0_ctx.displaced
   *  @param {Uint16Array} arg0_ctx.ext_iso
   *  @param {number} arg0_ctx.height
   *  @param {Float32Array} arg0_ctx.la
   *  @param {Float32Array} arg0_ctx.out
   *  @param {Int16Array} arg0_ctx.pixel_sids_idx
   *  @param {Array<Object>} arg0_ctx.sids_regions
   *  @param {number} arg0_ctx.width
   *  @param {number} arg0_ctx.year
   */
  static applyCoastalRedistribution (arg0_ctx) {
    //Convert from parameters
    let ctx = arg0_ctx;

    //Declare local instance variables
    let displaced = ctx.displaced;
    let ext_iso = ctx.ext_iso;
    let height = ctx.height;
    let la = ctx.la;
    let out = ctx.out;
    let pixel_sids_idx = ctx.pixel_sids_idx;
    let sids_regions = ctx.sids_regions;
    let width = ctx.width;
    let year = ctx.year;

    //Guard clause
    if (!displaced || displaced.length === 0) return;

    for (let i = 0; i < displaced.length; i++) {
      let idx = displaced[i][0];
      let exc = displaced[i][1];
      let row = Math.trunc(idx/width);
      let col = idx - row*width;
      let cands = [];
      let w_sum = 0.0;

      for (let dr = -2; dr <= 2; dr++) {
        let rr = row + dr;
        if (rr < 0 || rr >= height) continue;
        let lat = 90.0 - (rr + 0.5)*(180.0/height);
        if (lat <= -60.0) continue;

        let row_off = rr*width;
        for (let dc = -2; dc <= 2; dc++) {
          if (dr === 0 && dc === 0) continue;
          let cc = col + dc;
          if (cc < 0) cc += width;
          else if (cc >= width) cc -= width;

          let j = row_off + cc;
          let cap_raw = la[j] - out[j];
          let cap = (ctx.hyde_maxln && ctx.hyde_maxln[j] <= 0.0) ? Math.min(cap_raw, Math.max(0.0, 0.15*la[j] - out[j])) : cap_raw;
          if (cap <= 1e-6) continue;

          let s_idx = pixel_sids_idx[j];
          if (s_idx >= 0) {
            let s_reg = sids_regions[s_idx];
            if (ext_iso[j] === s_reg.iso_num && year < s_reg.settlement_year) continue;
          }

          let core_pref = (ctx.hyde_maxln && ctx.hyde_maxln[j] > 0.0) ? 1.0 : 0.25;
          let w = core_pref*cap/(1.0 + dr*dr + dc*dc);
          w_sum += w;
          cands.push([j, w, cap]);
        }
      }

      if (w_sum > 0.0) {
        for (let x = 0; x < cands.length; x++) {
          let j = cands[x][0];
          if (ctx.hyde_maxln && ctx.hyde_maxln[j] > 0.0 && out[j] <= 0.05) continue;
          let add = Math.min(cands[x][2], exc*(cands[x][1]/w_sum));
          out[j] += add;
        }
      }
    }
  }

  /**
   * Computes 2025 country-level urban density (cap/km2) from HYDE 3.5 urban_population.nc and urban_area.nc.
   *
   * @param {string} arg0_base_dir
   * @param {Uint16Array} arg1_ext_iso
   *
   * @returns {Promise<Object>}
   */
  static async computeCountryUrbanDensities (arg0_base_dir, arg1_ext_iso) {
    //Convert from parameters
    let base_dir = arg0_base_dir;
    let ext_iso = arg1_ext_iso;

    //Declare local instance variables
    let dens_by_iso = {};
    let nc_area = await NetCDF4Writer.openRead(path.resolve(base_dir, "../landuse_HYDE3.5/urban_area.nc"));
    let nc_upop = await NetCDF4Writer.openRead(path.resolve(base_dir, "../landuse_HYDE3.5/urban_population.nc"));
    let sum_uarea = {};
    let sum_upop = {};

    let uarea_2025 = nc_area.getSlice("urban_area", [[127, 128], [0, 2160], [0, 4320]]);
    let upop_2025 = nc_upop.getSlice("urban_population", [[127, 128], [0, 2160], [0, 4320]]);
    nc_area.close();
    nc_upop.close();

    for (let i = 0; i < uarea_2025.length; i++) {
      let ua = uarea_2025[i];
      let up = upop_2025[i];
      if (ua > 0.0 && up > 0.0) {
        let iso = ext_iso[i];
        sum_uarea[iso] = (sum_uarea[iso] || 0.0) + ua;
        sum_upop[iso] = (sum_upop[iso] || 0.0) + up;
      }
    }

    let iso_keys = Object.keys(sum_uarea);
    for (let i = 0; i < iso_keys.length; i++) {
      let k = iso_keys[i];
      if (sum_uarea[k] > 0.0)
        dens_by_iso[k] = Math.min(20000.0, Math.max(1000.0, sum_upop[k]/sum_uarea[k]));
    }

    //Return statement
    return dens_by_iso;
  }

  /**
   * Computes country historical urban population for any year (-5000..2025) from WDI, Gapminder, and HYDE curves.
   *
   * @param {string} arg0_iso3
   * @param {number} arg1_year
   * @param {Object} arg2_priors
   * @param {boolean} [arg3_allow_default_pct=true]
   *
   * @returns {number|null}
   */
  static computeHistoricalUrbanPop (arg0_iso3, arg1_year, arg2_priors, arg3_allow_default_pct) {
    //Convert from parameters
    let iso3 = arg0_iso3;
    let year = Math.trunc(Number(arg1_year));
    let priors = arg2_priors;
    let allow_default_pct = (arg3_allow_default_pct !== undefined) ? Boolean(arg3_allow_default_pct) : true;

    //Declare local instance variables
    let gm_rec = priors.gapminder_by_iso3[iso3] || {};
    let gm = gm_rec.annual_1800_2026 || {};
    let rec = priors.panel_by_iso3[iso3] || null;
    let series = (rec && rec.series_1961_2026) ? rec.series_1961_2026 : {};
    let pop_ser = series.population || {};
    let upop_ser = series.urban_pop || {};

    if (year >= 1961 && Number(upop_ser[String(year)]) > 0.0) {
      //Return statement
      return Number(upop_ser[String(year)]);
    }

    let gm_61 = Number(gm["1961"]);
    let p_61 = Number(pop_ser["1961"]);
    let u_61 = Number(upop_ser["1961"]);

    if (!Number.isFinite(p_61) || p_61 <= 0.0) p_61 = Number.isFinite(gm_61) ? gm_61 : 1.0;
    if (!Number.isFinite(gm_61) || gm_61 <= 0.0) gm_61 = p_61;
    if (!allow_default_pct && (!Number.isFinite(u_61) || u_61 <= 0.0)) return null;

    let gm_1800 = (Number(gm["1800"]) > 0.0) ? Number(gm["1800"]) : gm_61*0.25;
    let has_u61 = (Number.isFinite(u_61) && u_61 > 0.0 && p_61 > 0.0);
    let pop_t = 0.0;
    let u_pct_61 = has_u61 ? (u_61/p_61) : 0.34;

    if (year >= 1800) {
      pop_t = (Number(gm[String(year)]) > 0.0) ? Number(gm[String(year)]) : gm_1800;
      if (has_u61 && gm_61 > 0.0) pop_t = pop_t*(p_61/gm_61);
    } else {
      let pop_1800 = (has_u61 && gm_61 > 0.0) ? gm_1800*(p_61/gm_61) : gm_1800;
      pop_t = pop_1800*(this.evalCurve(this._hyde_pop_m, year)/this.evalCurve(this._hyde_pop_m, 1800));
    }

    let upct_t = u_pct_61*(this.evalCurve(this._hyde_urb_pct, year)/this.evalCurve(this._hyde_urb_pct, 1961));

    //Return statement
    return pop_t*upct_t;
  }

  /**
   * Computes the normalised SIDS built-up trajectory multiplier (0 before settlement_year, 1.0 at 2025).
   *
   * @param {Object} arg0_reg
   * @param {number} arg1_year
   * @param {Object} arg2_priors
   *
   * @returns {number}
   */
  static computeSidsScale (arg0_reg, arg1_year, arg2_priors) {
    //Convert from parameters
    let reg = arg0_reg;
    let year = Math.trunc(Number(arg1_year));
    let priors = arg2_priors;

    //Guard clause
    if (year < reg.settlement_year) return 0.0;

    //Declare local instance variables
    let gm = (priors.gapminder_by_iso3[reg.iso3] && priors.gapminder_by_iso3[reg.iso3].annual_1800_2026) || {};
    let rec = priors.panel_by_iso3[reg.iso3] || null;
    let mult_obj = (rec && rec.multipliers_2024_2026 && rec.multipliers_2024_2026.uopp) ? rec.multipliers_2024_2026.uopp : null;
    let mult_26 = (mult_obj && Number.isFinite(mult_obj.mult_2025_2026)) ? mult_obj.mult_2025_2026 : 1.0;

    if (year === 2026) return mult_26;
    if (year === 2025) return 1.0;

    let upop_ser = (rec && rec.series_1961_2026 && rec.series_1961_2026.urban_pop) ? rec.series_1961_2026.urban_pop : {};
    let u25 = Number(upop_ser["2025"]);
    if (!Number.isFinite(u25) || u25 <= 0.0)
      u25 = (Number(gm["2025"]) > 0.0) ? Number(gm["2025"])*0.5 : 100.0;

    let raw_25 = u25/this.evalCurve(this._rho_curve, 2025);
    let upop_t = this.computeHistoricalUrbanPop(reg.iso3, year, priors, true);
    let raw_t = upop_t/this.evalCurve(this._rho_curve, year);
    let scale = (raw_25 > 0.0) ? (raw_t/raw_25) : 0.0;

    if (year < reg.settlement_year + 100 && year < 1961) {
      let onset = Math.max(0.05, (year - reg.settlement_year + 10.0)/110.0);
      scale *= Math.min(1.0, onset);
    }

    //Return statement
    return Math.max(0.0, scale);
  }

  /**
   * Computes a single 4320x2160 float32 uopp slice (km2/cell) and its clamped land_area array for a signed Hollinger year.
   *
   * @param {number} arg0_year
   * @param {Object} arg1_state
   *
   * @returns {{ la: Float32Array, slice: Float32Array }}
   */
  static computeYearSlice (arg0_year, arg1_state) {
    //Convert from parameters
    let year = Math.trunc(Number(arg0_year));
    let st = arg1_state;

    //Declare local instance variables
    let bce_weights = st.priors.bce_weights;
    let core_dist = st.core_dist_px;
    let core_nn = st.core_nn_idx;
    let dens_by_iso = st.dens_by_iso;
    let displaced = [];
    let ext_iso = st.ext_iso;
    let ghsl_epochs = st.ghsl_epochs;
    let height = st.height;
    let hyde_maxln = st.hyde_maxln;
    let hyde_years = st.hyde_years;
    let la2025 = st.la2025;
    let lc_idx = LanduseHarmoniser.getLandClimateIndex(year, st.la_years);
    let mult_by_iso = st.priors.mult_by_iso_num;
    let pixel_sids_idx = st.pixel_sids_idx;
    let priors = st.priors;
    let sids_pixels_by_reg = st.sids_pixels_by_reg;
    let sids_regions = st.sids_regions;
    let sids_targets_2025 = st.sids_targets_2025;
    let total_px = st.width*height;
    let width = st.width;

    let hlz = st.nc_hlz.getSlice("holdridge_lifezones", [[lc_idx, lc_idx + 1], [0, height], [0, width]]);
    let kg = st.nc_kg.getSlice("koeppen_geiger", [[lc_idx, lc_idx + 1], [0, height], [0, width]]);
    let la_raw = st.nc_la.getSlice("land_area", [[lc_idx, lc_idx + 1], [0, height], [0, width]]);

    let la = new Float32Array(total_px);
    for (let i = 0; i < total_px; i++)
      la[i] = (Number.isFinite(la_raw[i]) && la_raw[i] > 0.0) ? la_raw[i] : 0.0;

    let entry = LanduseHarmoniser.buildHydeTimeMapEntry(year, hyde_years, bce_weights);
    let hyde_slice = LanduseHarmoniser.readHydeSliceClean(st.nc_urban, "urban_area", entry);

    if (entry.is_2026) {
      for (let i = 0; i < total_px; i++) {
        if (hyde_slice[i] > 0.0) {
          let m_rec = mult_by_iso[ext_iso[i]];
          let mult = (m_rec && m_rec.uopp && Number.isFinite(m_rec.uopp.mult_2025_2026)) ? m_rec.uopp.mult_2025_2026 : 1.0;
          hyde_slice[i] *= mult;
        }
      }
    }

    let ghsl_b = LanduseHarmoniser.getGhslBracket(year);
    let ghsl_pop0 = ghsl_epochs[ghsl_b.e0].pop;
    let ghsl_pop1 = ghsl_epochs[ghsl_b.e1].pop;
    let ghsl_urb0 = ghsl_epochs[ghsl_b.e0].urb;
    let ghsl_urb1 = ghsl_epochs[ghsl_b.e1].urb;
    let ghsl_pop_1975 = ghsl_epochs[1975].pop;
    let ghsl_urb_1975 = ghsl_epochs[1975].urb;
    let ghsl_w1 = ghsl_b.w;
    let ghsl_w0 = 1.0 - ghsl_w1;
    let out = new Float32Array(total_px);
    let rho_ratio = this.evalCurve(this._rho_curve, year);
    let rho_75 = this.evalCurve(this._rho_curve, 1975);
    let w_ghsl_marg = (year >= 1975) ? 0.15*Math.min(1.0, (year - 1974.0)/51.0) : 0.0;

    //Pass 1: Core pixels, marginal coastlines, paleo shelves, and isolated modern non-SIDS islands
    for (let r = 0; r < height; r++) {
      let lat = 90.0 - (r + 0.5)*(180.0/height);
      let row_off = r*width;

      for (let c = 0; c < width; c++) {
        let i = row_off + c;
        let la_i = la[i];
        let maxln_i = hyde_maxln[i];
        let iso = ext_iso[i];
        let s_idx = pixel_sids_idx[i];

        if (s_idx >= 0 && iso === sids_regions[s_idx].iso_num && year < sids_regions[s_idx].settlement_year) {
          out[i] = 0.0;
          continue;
        }

        if (maxln_i > 0.0) {
          let h_val = hyde_slice[i];
          if (la_i > 0.0) {
            if (h_val <= la_i) {
              out[i] = h_val;
            } else {
              out[i] = la_i;
              displaced.push([i, h_val - la_i]);
            }
          } else if (h_val > 0.0) {
            displaced.push([i, h_val]);
          }
          continue;
        }

        if (la_i <= 0.0) continue;

        let dist = core_dist[i];

        if (dist <= 3.0) {
          if (lat <= -60.0) continue;
          let d_core = LanduseHarmoniser.computeLocalCoreIntensity(hyde_slice, hyde_maxln, r, c, core_nn[i], width, height, la);
          let taper = (dist <= 1.5) ? 1.0 : 0.72;
          let uopp_idw = d_core*la_i*taper;

          if (year >= 1975) {
            let gp = ghsl_w0*ghsl_pop0[i] + ghsl_w1*ghsl_pop1[i];
            let gu = ghsl_w0*ghsl_urb0[i] + ghsl_w1*ghsl_urb1[i];
            let uopp_ghsl = 0.0;
            if (gp >= 25.0 || gu > 0) {
              if (year === 2026) {
                let m_rec = mult_by_iso[iso];
                let mult = (m_rec && m_rec.uopp && Number.isFinite(m_rec.uopp.mult_2025_2026)) ? m_rec.uopp.mult_2025_2026 : 1.0;
                gp *= mult;
              }
              let dens = Math.max(800.0, (dens_by_iso[iso] || 5330.9)*rho_ratio);
              let pop_dens_loc = gp/la_i;
              let urb_bonus = (pop_dens_loc >= 250.0) ? 0.15*la_i*gu : 0.0;
              uopp_ghsl = (pop_dens_loc >= 50.0) ? Math.min(0.60*la_i, gp/dens + urb_bonus) : Math.min(0.15*la_i, gp/dens);
            }
            out[i] = Math.min(la_i, (1.0 - w_ghsl_marg)*uopp_idw + w_ghsl_marg*uopp_ghsl);
          } else {
            out[i] = Math.min(la_i, uopp_idw);
          }
          continue;
        }

        if (s_idx >= 0 && iso === sids_regions[s_idx].iso_num) continue;

        if (la2025[i] <= 0.0) {
          if (lat > -60.0 && lat < 70.0 && dist < 18.0) {
            let nn_i = core_nn[i];
            let nn_m = hyde_maxln[nn_i];
            let d_nn = (nn_m > 0.0) ? Math.min(1.0, Math.max(0.0, hyde_slice[nn_i]/nn_m)) : 0.0;
            if (d_nn > 0.0) {
              let suit = LanduseHarmoniser.computeClimateSuitability(Math.trunc(hlz[i]), Math.trunc(kg[i]), "crop");
              let taper_p = Math.exp(-(dist - 3.0)/6.0)*(1.0 - (dist - 3.0)/15.0);
              out[i] = Math.min(la_i, d_nn*taper_p*suit*la_i);
            }
          }
        } else if (lat > -60.0 && iso !== 0) {
          let base_dens = dens_by_iso[iso] || 5330.9;
          let dens = Math.max(800.0, base_dens*rho_ratio);

          if (year >= 1975) {
            let gp = ghsl_w0*ghsl_pop0[i] + ghsl_w1*ghsl_pop1[i];
            let gu = ghsl_w0*ghsl_urb0[i] + ghsl_w1*ghsl_urb1[i];
            if ((gp >= 25.0 || gu > 0) && (gp/la_i >= 5.0 || gu > 0)) {
              let pop_dens_loc = gp/la_i;
              let urb_bonus = (pop_dens_loc >= 250.0) ? 0.15*la_i*gu : 0.0;
              let val = (pop_dens_loc >= 50.0) ? Math.min(0.60*la_i, gp/dens + urb_bonus) : Math.min(0.15*la_i, gp/dens);
              if (year === 2026) {
                let m_rec = mult_by_iso[iso];
                let mult = (m_rec && m_rec.uopp && Number.isFinite(m_rec.uopp.mult_2025_2026)) ? m_rec.uopp.mult_2025_2026 : 1.0;
                val *= mult;
              }
              out[i] = Math.min(la_i, val);
            }
          } else if (year >= -5000 && lat < 70.0 && (ghsl_epochs[2025].pop[i] >= 10.0 || ghsl_epochs[2025].urb[i] > 0) && (ghsl_pop_1975[i] >= 25.0 || ghsl_urb_1975[i] > 0) && (ghsl_pop_1975[i]/la_i >= 5.0 || ghsl_urb_1975[i] > 0)) {
            let dens_75 = Math.max(800.0, base_dens*rho_75);
            let pop_dens_75 = ghsl_pop_1975[i]/la_i;
            let urb_bonus_75 = (pop_dens_75 >= 250.0) ? 0.15*la_i*ghsl_urb_1975[i] : 0.0;
            let val_75 = (pop_dens_75 >= 50.0) ? Math.min(0.60*la_i, ghsl_pop_1975[i]/dens_75 + urb_bonus_75) : Math.min(0.15*la_i, ghsl_pop_1975[i]/dens_75);
            let s_yr = this.getIsoHistoricalScale(iso, year, priors);
            let s_75 = this.getIsoHistoricalScale(iso, 1975, priors);
            out[i] = Math.min(la_i, val_75*((s_75 > 0.0) ? (s_yr/s_75) : 0.0));
          }
        }
      }
    }

    //Pass 2: Coastal / reclamation redistribution of displaced HYDE urban area
    this.applyCoastalRedistribution({
      displaced: displaced,
      ext_iso: ext_iso,
      height: height,
      hyde_maxln: hyde_maxln,
      la: la,
      out: out,
      pixel_sids_idx: pixel_sids_idx,
      sids_regions: sids_regions,
      width: width,
      year: year,
    });

    //Pass 3: SIDS dist > 3.0 water-filled allocation (gated by settlement_year)
    for (let s = 0; s < sids_regions.length; s++) {
      let reg = sids_regions[s];
      let px_list = sids_pixels_by_reg[s];
      if (!px_list || px_list.length === 0) continue;

      if (year < reg.settlement_year) {
        for (let k = 0; k < px_list.length; k++) out[px_list[k]] = 0.0;
        continue;
      }

      let base_2025 = sids_targets_2025[s];
      if (base_2025 <= 0.0) continue;

      let target = base_2025*this.computeSidsScale(reg, year, priors);
      if (target <= 0.0) continue;

      this.distributeSidsWaterfill({
        allow_uniform_fallback: !(st.sids_has_inhabited && st.sids_has_inhabited[s] === 1),
        ghsl_pop0: ghsl_pop0, ghsl_pop1: ghsl_pop1, ghsl_pop_2025: ghsl_epochs[2025].pop,
        ghsl_urb0: ghsl_urb0, ghsl_urb1: ghsl_urb1, ghsl_urb_2025: ghsl_epochs[2025].urb,
        ghsl_w0: ghsl_w0, ghsl_w1: ghsl_w1, la: la, out: out, px_list: px_list,
        target: target, year: year,
      });
    }

    //Pass 4: Strict physical invariant clamp 0 <= uopp <= max(0, land_area) and strip non-core float dust
    for (let i = 0; i < total_px; i++) {
      let la_i = la[i];
      let v = out[i];
      if (la_i <= 0.0 || !Number.isFinite(v) || v <= 0.0 || (hyde_maxln[i] <= 0.0 && v < 1e-5)) out[i] = 0.0;
      else if (v > la_i) out[i] = la_i;
    }

    //Return statement
    return { la: la, slice: out };
  }

  /**
   * Allocates target SIDS urban area across region pixels using capacity-constrained iterative water-filling.
   *
   * @param {Object} arg0_ctx
   *  @param {Float32Array} arg0_ctx.ghsl_pop0
   *  @param {Float32Array} arg0_ctx.ghsl_pop1
   *  @param {Uint8Array} arg0_ctx.ghsl_urb0
   *  @param {Uint8Array} arg0_ctx.ghsl_urb1
   *  @param {number} arg0_ctx.ghsl_w0
   *  @param {number} arg0_ctx.ghsl_w1
   *  @param {Float32Array} arg0_ctx.la
   *  @param {Float32Array} arg0_ctx.out
   *  @param {Uint32Array} arg0_ctx.px_list
   *  @param {number} arg0_ctx.target
   *  @param {number} arg0_ctx.year
   */
  static distributeSidsWaterfill (arg0_ctx) {
    //Convert from parameters
    let ctx = arg0_ctx;

    //Declare local instance variables
    let gp0 = ctx.ghsl_pop0;
    let gp1 = ctx.ghsl_pop1;
    let gp25_arr = ctx.ghsl_pop_2025;
    let gu0 = ctx.ghsl_urb0;
    let gu1 = ctx.ghsl_urb1;
    let gu25_arr = ctx.ghsl_urb_2025;
    let la = ctx.la;
    let n = ctx.px_list.length;
    let out = ctx.out;
    let px_list = ctx.px_list;
    let rem = ctx.target;
    let w0 = ctx.ghsl_w0;
    let w1 = ctx.ghsl_w1;
    let weights = new Float64Array(n);
    let w_sum = 0.0;
    let year = ctx.year;

    if (year >= 1975) {
      for (let k = 0; k < n; k++) {
        let p = px_list[k];
        if (la[p] <= 0.0) continue;
        let gp = Math.max(0.0, w0*gp0[p] + w1*gp1[p]);
        let gu = w0*gu0[p] + w1*gu1[p];
        let w = (gu > 0.0 ? 50000.0*gu : 0.0) + (gp >= 1.0 ? gp : 0.0);
        weights[k] = w;
        w_sum += w;
      }
    } else if (gp25_arr && gu25_arr) {
      for (let k = 0; k < n; k++) {
        let p = px_list[k];
        if (la[p] <= 0.0) continue;
        let gp25 = gp25_arr[p];
        let gu25 = gu25_arr[p];
        let w = (gu25 > 0.0 ? 50000.0*gu25 : 0.0) + (gp25 >= 1.0 ? gp25 : 0.0);
        weights[k] = w;
        w_sum += w;
      }
    }

    if (w_sum <= 0.0 && ctx.allow_uniform_fallback) {
      for (let k = 0; k < n; k++) {
        let p = px_list[k];
        if (la[p] > 0.0) weights[k] = la[p];
      }
    }

    for (let iter = 0; iter < 6; iter++) {
      if (rem <= 1e-6) break;
      let active_w = 0.0;
      for (let k = 0; k < n; k++) {
        let p = px_list[k];
        if (la[p] - out[p] > 1e-7) active_w += weights[k];
      }
      if (active_w <= 0.0) break;

      let used = 0.0;
      for (let k = 0; k < n; k++) {
        let p = px_list[k];
        let cap = la[p] - out[p];
        if (cap <= 1e-7 || weights[k] <= 0.0) continue;
        let add = Math.min(cap, rem*(weights[k]/active_w));
        out[p] += add;
        used += add;
      }
      rem -= used;
    }
  }

  /**
   * Evaluates a piecewise-linear [year, value] curve at a target year.
   *
   * @param {Array<Array<number>>} arg0_pts
   * @param {number} arg1_year
   *
   * @returns {number}
   */
  static evalCurve (arg0_pts, arg1_year) {
    //Convert from parameters
    let pts = arg0_pts;
    let year = arg1_year;

    //Guard clauses
    if (!pts || pts.length === 0) return 0.0;
    if (year <= pts[0][0]) return pts[0][1];
    if (year >= pts[pts.length - 1][0]) return pts[pts.length - 1][1];

    for (let i = 0; i < pts.length - 1; i++) {
      let y0 = pts[i][0];
      let y1 = pts[i + 1][0];
      if (year >= y0 && year <= y1) {
        if (y1 === y0) return pts[i + 1][1];
        let t = (year - y0)/(y1 - y0);
        //Return statement
        return pts[i][1] + t*(pts[i + 1][1] - pts[i][1]);
      }
    }

    //Return statement
    return pts[pts.length - 1][1];
  }

  /**
   * Computes a normalised historical urban area trajectory for any ISO numeric country code (used for non-SIDS isolated islands).
   *
   * @param {number} arg0_iso_num
   * @param {number} arg1_year
   * @param {Object} arg2_priors
   *
   * @returns {number}
   */
  static getIsoHistoricalScale (arg0_iso_num, arg1_year, arg2_priors) {
    //Convert from parameters
    let iso_num = arg0_iso_num;
    let year = Math.trunc(Number(arg1_year));
    let priors = arg2_priors;

    //Guard clause
    if (year < -5000) return 0.0;

    //Declare local instance variables
    let rec = priors.panel_by_iso_num[iso_num] || null;
    if (!rec || !rec.meta) {
      //Return statement
      return this.evalCurve(this._hyde_uopp_km2, year);
    }

    let upop_t = this.computeHistoricalUrbanPop(rec.meta.iso3, year, priors, false);
    if (upop_t === null) {
      //Return statement
      return this.evalCurve(this._hyde_uopp_km2, year);
    }

    //Return statement
    return Math.max(0.0, upop_t/this.evalCurve(this._rho_curve, year));
  }

  /**
   * Computes global and selected SIDS region totals for a completed timestep slice.
   *
   * @param {Float32Array} arg0_slice
   * @param {Object} arg1_ctx
   *  @param {Uint16Array} arg1_ctx.ext_iso
   *  @param {Float32Array} arg1_ctx.la
   *  @param {Int16Array} arg1_ctx.pixel_sids_idx
   *  @param {number} arg1_ctx.sids_fsm_idx
   *  @param {number} arg1_ctx.sids_mdv_idx
   *  @param {number} arg1_ctx.sids_sgp_idx
   *
   * @returns {Object}
   */
  static getRegionTotals (arg0_slice, arg1_ctx) {
    //Convert from parameters
    let slice = arg0_slice;
    let ctx = arg1_ctx;

    //Declare local instance variables
    let ext_iso = ctx.ext_iso;
    let fsm_idx = ctx.sids_fsm_idx;
    let fsm_sum = 0.0;
    let global_sum = 0.0;
    let la = ctx.la;
    let mdv_idx = ctx.sids_mdv_idx;
    let mdv_sum = 0.0;
    let over_la = 0;
    let sgp_idx = ctx.sids_sgp_idx;
    let sgp_sum = 0.0;
    let sids_idx = ctx.pixel_sids_idx;

    for (let i = 0; i < slice.length; i++) {
      let v = slice[i];
      if (v > la[i] + 1e-5) over_la++;
      if (v <= 0.0) continue;
      global_sum += v;
      let si = sids_idx[i];
      if (si === mdv_idx && ext_iso[i] === 462) mdv_sum += v;
      else if (si === fsm_idx && ext_iso[i] === 583) fsm_sum += v;
      else if (si === sgp_idx && ext_iso[i] === 702) sgp_sum += v;
    }

    //Return statement
    return {
      fsm_sum: fsm_sum,
      global_sum: global_sum,
      mdv_sum: mdv_sum,
      over_la: over_la,
      sgp_sum: sgp_sum,
    };
  }

  /**
   * Loads static spatial priors and GHSL 1975-2025 rasters into SharedArrayBuffers for zero-copy worker access.
   *
   * @param {Object} arg0_cfg
   * @param {Object} arg1_paths
   *
   * @returns {Object}
   */
  static loadSharedBuffers (arg0_cfg, arg1_paths) {
    //Convert from parameters
    let cfg = arg0_cfg;
    let paths = arg1_paths;

    //Declare local instance variables
    let epochs = [1975, 1980, 1985, 1990, 1995, 2000, 2005, 2010, 2015, 2020, 2025];
    let ghsl_sabs = {};
    let height = cfg.grid.height;
    let inter_dir = paths.intermediate_dir;
    let toShared = (arg0_typed_arr) => {
      let sab = new SharedArrayBuffer(arg0_typed_arr.byteLength);
      new Uint8Array(sab).set(new Uint8Array(arg0_typed_arr.buffer, arg0_typed_arr.byteOffset, arg0_typed_arr.byteLength));
      return sab;
    };
    let width = cfg.grid.width;

    let core_dist_raw = GeoGridUtils.readFloat32Bin(path.join(inter_dir, "core_dist_px.f32"));
    let core_nn_raw = LanduseHarmoniser.readUint32Bin(path.join(inter_dir, "core_nn_idx.u32"));
    let ext_iso_raw = LanduseHarmoniser.readUint16Bin(path.join(inter_dir, "extended_iso.u16"));
    let hyde_maxln_raw = GeoGridUtils.readFloat32Bin(path.join(inter_dir, "hyde_maxln.f32"));
    let la2025_raw = GeoGridUtils.readFloat32Bin(path.join(inter_dir, "hollinger_land_2025.f32"));
    let sids_map = LanduseHarmoniser.buildSidsPixelMap(cfg, width, height);

    for (let i = 0; i < epochs.length; i++) {
      let yr = epochs[i];
      let pop_arr = GeoGridUtils.readFloat32Bin(path.join(inter_dir, `ghsl_pop_${yr}.f32`));
      let urb_arr = LanduseHarmoniser.readUint8Bin(path.join(inter_dir, `ghsl_urb_mask_${yr}.u8`));
      ghsl_sabs[yr] = { pop_sab: toShared(pop_arr), urb_sab: toShared(urb_arr) };
    }

    //Return statement
    return {
      core_dist_sab: toShared(core_dist_raw), core_nn_sab: toShared(core_nn_raw), ext_iso_raw: ext_iso_raw,
      ext_iso_sab: toShared(ext_iso_raw), ghsl_sabs: ghsl_sabs, hyde_maxln_raw: hyde_maxln_raw,
      hyde_maxln_sab: toShared(hyde_maxln_raw), la2025_raw: la2025_raw, la2025_sab: toShared(la2025_raw),
      pixel_sids_raw: sids_map.pixel_sids_idx, pixel_sids_sab: toShared(sids_map.pixel_sids_idx), sids_regions: sids_map.regions,
    };
  }

  /**
   * Main Pass-3 entrypoint: orchestrates shared buffers, worker threads, NetCDF-4 assembly, shard cleanup, and reporting.
   *
   * @returns {Promise<void>}
   */
  static async run () {
    //Declare local instance variables
    let cfg = GeoGridUtils.loadConfig("landuse_config.json5");
    let paths = GeoGridUtils.resolveLandusePaths("uopp");
    let spec = JSON.parse(fs.readFileSync(path.join(paths.steering_dir, "spec.json"), "utf8"));
    let t0 = Date.now();

    let base_dir = paths.base_dir;
    let cell_area_by_row = GeoGridUtils.computeCellAreaByRow(cfg.grid);
    let coords = GeoGridUtils.getGridCoordinates(cfg.grid);
    let height = spec.grid.height;
    let hyde_years = LanduseHarmoniser.getHyde35Years();
    let nc_path = path.join(paths.exports_dir, spec.nc_filename);
    let priors = LanduseHarmoniser.loadCountryPriors(base_dir);
    let shard_dir = path.join(paths.intermediate_dir, "_uopp_shards");
    let width = spec.grid.width;
    let years = GeoGridUtils.getLanduseTimestepYears(cfg);

    if (!fs.existsSync(paths.rasters_dir)) fs.mkdirSync(paths.rasters_dir, { recursive: true });
    if (fs.existsSync(shard_dir)) fs.rmSync(shard_dir, { recursive: true, force: true });
    fs.mkdirSync(shard_dir, { recursive: true });

    let nc_la_hdr = await NetCDF4Writer.openRead(path.resolve(base_dir, cfg.sources.landarea_nc_rel));
    let la_years = Array.from(nc_la_hdr.getValue("time"));
    nc_la_hdr.close();

    console.log(`[C1_uopp] Loading shared spatial & GHSL buffers (${years.length} timesteps, ${width}x${height}) ...`);
    let shared = this.loadSharedBuffers(cfg, paths);
    let dens_by_iso = await this.computeCountryUrbanDensities(base_dir, shared.ext_iso_raw);

    let core_dist_raw = new Float32Array(shared.core_dist_sab);
    let core_nn_raw = new Uint32Array(shared.core_nn_sab);
    let ghsl_pop_2025 = new Float32Array(shared.ghsl_sabs[2025].pop_sab);
    let ghsl_urb_2025 = new Uint8Array(shared.ghsl_sabs[2025].urb_sab);

    let nc_urb_hdr = await NetCDF4Writer.openRead(path.resolve(base_dir, cfg.sources.hyde35_dir_rel, "urban_area.nc"));
    let hyde_2025_raw = nc_urb_hdr.getSlice("urban_area", [[127, 128], [0, height], [0, width]]);
    nc_urb_hdr.close();
    let hyde_2025 = new Float32Array(width*height);
    for (let i = 0; i < hyde_2025.length; i++)
      hyde_2025[i] = (Number.isFinite(hyde_2025_raw[i]) && hyde_2025_raw[i] > 0.0) ? hyde_2025_raw[i] : 0.0;

    let sids_core_marg_2025 = new Float64Array(shared.sids_regions.length);
    let sids_has_inhabited = new Uint8Array(shared.sids_regions.length);
    let sids_pixels_by_reg = shared.sids_regions.map(() => []);

    for (let r = 0; r < height; r++) {
      let row_off = r*width;
      for (let c = 0; c < width; c++) {
        let i = row_off + c;
        let s_idx = shared.pixel_sids_raw[i];
        if (s_idx < 0) continue;
        let reg = shared.sids_regions[s_idx];
        if (shared.ext_iso_raw[i] !== reg.iso_num || shared.la2025_raw[i] <= 0.0) continue;

        if (ghsl_pop_2025[i] >= 1.0) sids_has_inhabited[s_idx] = 1;
        if (shared.hyde_maxln_raw[i] > 0.0) {
          sids_core_marg_2025[s_idx] += Math.min(shared.la2025_raw[i], hyde_2025[i]);
        } else if (core_dist_raw[i] <= 3.0) {
          let d_c = LanduseHarmoniser.computeLocalCoreIntensity(hyde_2025, shared.hyde_maxln_raw, r, c, core_nn_raw[i], width, height);
          let tap = (core_dist_raw[i] <= 1.5) ? 1.0 : 0.72;
          let dens = Math.max(800.0, dens_by_iso[reg.iso_num] || 5330.9);
          let ug = Math.min(0.85*shared.la2025_raw[i], 0.35*shared.la2025_raw[i]*ghsl_urb_2025[i] + ghsl_pop_2025[i]/dens);
          sids_core_marg_2025[s_idx] += Math.min(shared.la2025_raw[i], 0.75*d_c*shared.la2025_raw[i]*tap + 0.25*ug);
        } else {
          sids_pixels_by_reg[s_idx].push(i);
        }
      }
    }

    let sids_targets_2025 = shared.sids_regions.map((arg0_reg, arg1_s) => {
      let d_rec = priors.sids_by_name[arg0_reg.name];
      let est_25 = (d_rec && Number.isFinite(d_rec.estimated_2025_uopp_km2)) ? d_rec.estimated_2025_uopp_km2 : 0.0;
      return Math.max(0.0, est_25 - sids_core_marg_2025[arg1_s]);
    });

    let n_workers = Math.min(10, Math.max(8, os.cpus().length - 2));
    let sids_px_typed = sids_pixels_by_reg.map((arg0_arr) => Uint32Array.from(arg0_arr));
    let worker_queues = Array.from({ length: n_workers }, () => []);
    for (let t = 0; t < years.length; t++) worker_queues[t % n_workers].push(t);

    console.log(`[C1_uopp] Spawning ${n_workers} worker threads for ${years.length} timesteps ...`);
    let completed = 0;
    let stats_by_year = {};

    await Promise.all(worker_queues.map((arg0_queue, arg1_wid) => new Promise((resolve, reject) => {
      let w = new Worker(__filename, {
        workerData: {
          base_dir: base_dir, core_dist_sab: shared.core_dist_sab, core_nn_sab: shared.core_nn_sab,
          dens_by_iso: dens_by_iso, ext_iso_sab: shared.ext_iso_sab, geopng_prefix: spec.geopng_prefix,
          ghsl_sabs: shared.ghsl_sabs, height: height, hyde_maxln_sab: shared.hyde_maxln_sab,
          hyde_years: hyde_years, la2025_sab: shared.la2025_sab, la_years: la_years,
          pixel_sids_sab: shared.pixel_sids_sab, priors: priors, rasters_dir: paths.rasters_dir,
          shard_dir: shard_dir, sids_has_inhabited: sids_has_inhabited, sids_pixels_by_reg: sids_px_typed,
          sids_regions: shared.sids_regions, sids_targets_2025: sids_targets_2025,
          t_indices: arg0_queue, width: width, years: years,
        },
      });

      w.on("message", (arg0_msg) => {
        if (arg0_msg && arg0_msg.type === "progress") {
          stats_by_year[arg0_msg.year] = arg0_msg.stats;
          completed++;
          if (completed % 25 === 0 || completed === years.length)
            console.log(`[C1_uopp]   [${completed}/${years.length}] year=${arg0_msg.year} global=${arg0_msg.stats.global_sum.toFixed(1)} km2 (${((Date.now() - t0)/1000).toFixed(1)}s)`);
        } else if (arg0_msg && arg0_msg.type === "done") {
          resolve();
        }
      });
      w.on("error", reject);
      w.on("exit", (arg0_code) => {
        if (arg0_code !== 0) reject(new Error(`Worker ${arg1_wid} exited with code ${arg0_code}`));
      });
    })));

    console.log(`[C1_uopp] Assembling CF-1.8 compressed NetCDF-4 at ${nc_path} ...`);
    await NetCDF4Writer.writeIndicatorNetCDF4(
      nc_path,
      {
        cell_area_km2: cell_area_by_row,
        chunk_shape: cfg.encoding.netcdf_chunk_shape,
        compression_level: cfg.encoding.netcdf_compression_level,
        lat: coords.lat,
        lon: coords.lon,
        long_name: spec.long_name,
        title: `${spec.indicator}: ${spec.long_name} (10000 BC - 2026 AD)`,
        units: spec.units,
        var_name: spec.indicator,
        years: years,
      },
      async (arg0_year, arg1_t_idx) => GeoGridUtils.readFloat32Bin(path.join(shard_dir, `${arg1_t_idx}.f32`))
    );

    fs.rmSync(shard_dir, { recursive: true, force: true });

    let elapsed_s = ((Date.now() - t0)/1000).toFixed(1);
    let nc_mb = (fs.statSync(nc_path).size/1e6).toFixed(2);
    let report_years = [-10000, 0, 1700, 1950, 2000, 2025, 2026];

    console.log(`[C1_uopp] Completed ${nc_path} (${nc_mb} MB) + 219 GeoPNGs in ${elapsed_s}s.`);
    console.log("[C1_uopp] Benchmark Totals (km2):");
    for (let i = 0; i < report_years.length; i++) {
      let y = report_years[i];
      let s = stats_by_year[y];
      console.log(`  year=${String(y).padStart(6)} | global=${s.global_sum.toFixed(2).padStart(11)} | Maldives=${s.mdv_sum.toFixed(3).padStart(7)} | Micronesia=${s.fsm_sum.toFixed(3).padStart(7)} | Singapore=${s.sgp_sum.toFixed(3).padStart(7)} | over_la=${s.over_la}`);
    }
  }

  /**
   * Worker thread execution loop: opens NetCDF-4 read handles, transforms assigned timesteps,
   * writes .f32 shards and float32 GeoPNGs, and reports per-timestep totals back to main thread.
   *
   * @returns {Promise<void>}
   */
  static async runWorker () {
    //Declare local instance variables
    let wd = workerData;
    let cfg = GeoGridUtils.loadConfig("landuse_config.json5");
    let ghsl_epochs = {};
    let ghsl_keys = Object.keys(wd.ghsl_sabs);

    for (let i = 0; i < ghsl_keys.length; i++) {
      let k = Number(ghsl_keys[i]);
      ghsl_epochs[k] = { pop: new Float32Array(wd.ghsl_sabs[k].pop_sab), urb: new Uint8Array(wd.ghsl_sabs[k].urb_sab) };
    }

    let nc_hlz = await NetCDF4Writer.openRead(path.resolve(wd.base_dir, cfg.sources.holdridge_nc_rel));
    let nc_kg = await NetCDF4Writer.openRead(path.resolve(wd.base_dir, cfg.sources.koeppen_nc_rel));
    let nc_la = await NetCDF4Writer.openRead(path.resolve(wd.base_dir, cfg.sources.landarea_nc_rel));
    let nc_urban = await NetCDF4Writer.openRead(path.resolve(wd.base_dir, cfg.sources.hyde35_dir_rel, "urban_area.nc"));

    let state = {
      core_dist_px: new Float32Array(wd.core_dist_sab),
      core_nn_idx: new Uint32Array(wd.core_nn_sab),
      dens_by_iso: wd.dens_by_iso,
      ext_iso: new Uint16Array(wd.ext_iso_sab),
      ghsl_epochs: ghsl_epochs,
      height: wd.height,
      hyde_maxln: new Float32Array(wd.hyde_maxln_sab),
      hyde_years: wd.hyde_years,
      la2025: new Float32Array(wd.la2025_sab),
      la_years: wd.la_years,
      nc_hlz: nc_hlz,
      nc_kg: nc_kg,
      nc_la: nc_la,
      nc_urban: nc_urban,
      pixel_sids_idx: new Int16Array(wd.pixel_sids_sab),
      priors: wd.priors,
      sids_has_inhabited: wd.sids_has_inhabited,
      sids_pixels_by_reg: wd.sids_pixels_by_reg,
      sids_regions: wd.sids_regions,
      sids_targets_2025: wd.sids_targets_2025,
      width: wd.width,
    };

    let sids_fsm_idx = wd.sids_regions.findIndex((item) => item.name === "Micronesia");
    let sids_mdv_idx = wd.sids_regions.findIndex((item) => item.name === "Maldives");
    let sids_sgp_idx = wd.sids_regions.findIndex((item) => item.name === "Singapore");

    for (let i = 0; i < wd.t_indices.length; i++) {
      let t_idx = wd.t_indices[i];
      let year = wd.years[t_idx];
      let res = this.computeYearSlice(year, state);
      let png_name = `${wd.geopng_prefix}${GeoGridUtils.formatHydeYear(year)}.png`;

      GeoGridUtils.writeFloat32Bin(path.join(wd.shard_dir, `${t_idx}.f32`), res.slice);
      await GeoGridUtils.encodeFloat32GeoPNG(path.join(wd.rasters_dir, png_name), res.slice, { compression_level: 1, height: wd.height, width: wd.width });

      let stats = this.getRegionTotals(res.slice, {
        ext_iso: state.ext_iso,
        la: res.la,
        pixel_sids_idx: state.pixel_sids_idx,
        sids_fsm_idx: sids_fsm_idx,
        sids_mdv_idx: sids_mdv_idx,
        sids_sgp_idx: sids_sgp_idx,
      });
      parentPort.postMessage({ stats: stats, t_idx: t_idx, type: "progress", year: year });
    }

    nc_hlz.close();
    nc_kg.close();
    nc_la.close();
    nc_urban.close();
    parentPort.postMessage({ type: "done" });
  }
}

if (require.main === module) {
  if (isMainThread) {
    C1_TransformUopp.run().catch((arg0_err) => {
      console.error("[C1_uopp] Fatal error:", arg0_err);
      process.exit(1);
    });
  } else {
    C1_TransformUopp.runWorker().catch((arg0_err) => {
      console.error("[C1_uopp] Worker error:", arg0_err);
      process.exit(1);
    });
  }
}

module.exports = C1_TransformUopp;
