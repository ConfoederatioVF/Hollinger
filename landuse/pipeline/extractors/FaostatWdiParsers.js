"use strict";

let fs = require("node:fs");
let path = require("node:path");
let readline = require("node:readline");
let { execFileSync } = require("node:child_process");
let unzipper = require("unzipper");

/**
 * Geographic crosswalk and bulk CSV/ZIP/ASC parsers for Pass-2 FAOSTAT/WDI extraction.
 */
class FaostatWdiParsers {
  /**
   * Reconciles ISO3, ISO2, ISO numeric (M49), FAOSTAT area codes, geocodes.csv,
   * iso_cr.asc numeric IDs, and all 25 small_island_regions.
   *
   * @param {Object} arg0_paths
   * @param {Object} arg1_config
   * @param {Array<Object>} arg2_wdi_countries
   * @param {Map<number, Object>} arg3_fao_areas
   *
   * @returns {Object}
   */
  static buildGeoCrosswalk (arg0_paths, arg1_config, arg2_wdi_countries, arg3_fao_areas) {
    //Convert from parameters
    let paths = arg0_paths;
    let config = arg1_config;
    let wdi_countries = arg2_wdi_countries;
    let fao_areas = arg3_fao_areas;

    //Declare local instance variables
    let asc_path = path.resolve(paths.base_dir, config.sources.iso_cr_asc_rel);
    let countries_by_iso3 = {};
    let explicit_iso3_to_m49 = {
      ABW: 533, AIA: 660, ANT: 530, ASM: 16, BES: 535, BHS: 44, BLM: 652,
      BMU: 60, BOL: 68, CHI: 830, CHN: 156, CIV: 384, COD: 180, COG: 178,
      COK: 184, CUW: 531, CYM: 136, EGY: 818, ESH: 732, FLK: 238, FRO: 234,
      FSM: 583, GBR: 826, GIB: 292, GLP: 312, GMB: 270, GRL: 304, GUF: 254,
      GUM: 316, HKG: 344, IMN: 833, IRN: 364, KGZ: 417, KNA: 659, KOR: 410,
      LAO: 418, LCA: 662, MAC: 446, MAF: 663, MDA: 498, MNP: 580, MSR: 500,
      MTQ: 474, MYT: 175, NCL: 540, NIU: 570, NLD: 528, PCN: 612, PRI: 630,
      PRK: 408, PSE: 275, PYF: 258, REU: 638, SCG: 891, SHN: 654, SJM: 744,
      SOM: 706, SPM: 666, SVK: 703, SXM: 534, TCA: 796, TKL: 772, TUR: 792,
      TWN: 158, TZA: 834, USA: 840, VAT: 336, VCT: 670, VEN: 862, VGB: 92,
      VIR: 850, WLF: 876, XKX: 926, YEM: 887,
    };
    let fao_name_to_m49 = new Map();
    let geocodes_csv_path = path.resolve(paths.base_dir, "../admin_modern/geocodes.csv");
    let hyde_iso_cr_cells = this.parseHydeIsoCrGrid(asc_path);
    let iso_csv_path = path.resolve(paths.base_dir, config.sources.iso2_geocodes_csv_rel);
    let iso_maps = this.parseIsoCrosswalkCsvs(iso_csv_path, geocodes_csv_path);
    let iso3_by_m49 = {};
    let sids_list = Array.isArray(config.small_island_regions) ? config.small_island_regions : [];

    for (let entry of fao_areas.values())
      fao_name_to_m49.set(entry.area_name.toLowerCase().trim(), entry.m49);

    for (let i = 0; i < wdi_countries.length; i++) {
      let row = wdi_countries[i];
      if (!row || !row.id || !row.region || row.region.id === "NA") continue;
      let iso3 = String(row.id).trim().toUpperCase();
      let m49 = explicit_iso3_to_m49[iso3] || null;

      if (!m49 && row.name) {
        let lower = String(row.name).toLowerCase().trim();
        if (fao_name_to_m49.has(lower))
          m49 = fao_name_to_m49.get(lower);
      }

      let fao_meta = m49 ? (fao_areas.get(m49) || null) : null;
      let hyde_id = (m49 && hyde_iso_cr_cells.has(m49)) ? m49 : null;
      let iso_meta = iso_maps.by_iso3[iso3] || {};
      if (iso3 === "XKX") hyde_id = 891;

      countries_by_iso3[iso3] = {
        fao_area_code: fao_meta ? fao_meta.fao_area_code : null,
        geocodes_fallback: iso_meta.geocode_fallback || null,
        hyde_iso_cr_cells: hyde_id ? (hyde_iso_cr_cells.get(hyde_id) || 0) : 0,
        hyde_iso_cr_id: hyde_id,
        income_level: row.incomeLevel ? row.incomeLevel.value : null,
        in_fao: Boolean(fao_meta),
        in_wdi: true,
        iso2: row.iso2Code || iso_meta.iso2 || null,
        iso3: iso3,
        iso_num: m49,
        latitude: row.latitude ? Number(row.latitude) : null,
        longitude: row.longitude ? Number(row.longitude) : null,
        name: row.name || iso_meta.name || iso3,
        region: row.region ? row.region.value.trim() : "Unclassified",
        region_id: row.region ? row.region.id : "UNK",
        sids_regions: [],
      };
      if (m49 && !iso3_by_m49[m49]) iso3_by_m49[m49] = iso3;
    }

    let extra_entries = [
      { iso3: "TWN", iso2: "TW", m49: 158, name: "Taiwan, Province of China", region: "East Asia & Pacific", region_id: "EAS" },
      { iso3: "REU", iso2: "RE", m49: 638, name: "Reunion", region: "Sub-Saharan Africa", region_id: "SSF", parent: "FRA" },
      { iso3: "COK", iso2: "CK", m49: 184, name: "Cook Islands", region: "East Asia & Pacific", region_id: "EAS", parent: "NZL" },
      { iso3: "PCN", iso2: "PN", m49: 612, name: "Pitcairn", region: "East Asia & Pacific", region_id: "EAS", parent: "GBR" },
      { iso3: "FLK", iso2: "FK", m49: 238, name: "Falkland Islands (Malvinas)", region: "Latin America & Caribbean", region_id: "LCN", parent: "GBR" },
      { iso3: "GLP", iso2: "GP", m49: 312, name: "Guadeloupe", region: "Latin America & Caribbean", region_id: "LCN", parent: "FRA" },
      { iso3: "MTQ", iso2: "MQ", m49: 474, name: "Martinique", region: "Latin America & Caribbean", region_id: "LCN", parent: "FRA" },
      { iso3: "GUF", iso2: "GF", m49: 254, name: "French Guiana", region: "Latin America & Caribbean", region_id: "LCN", parent: "FRA" },
      { iso3: "MYT", iso2: "YT", m49: 175, name: "Mayotte", region: "Sub-Saharan Africa", region_id: "SSF", parent: "FRA" },
      { iso3: "ESH", iso2: "EH", m49: 732, name: "Western Sahara", region: "Middle East & North Africa", region_id: "MEA", parent: "MAR" },
      { iso3: "AIA", iso2: "AI", m49: 660, name: "Anguilla", region: "Latin America & Caribbean", region_id: "LCN", parent: "GBR" },
      { iso3: "MSR", iso2: "MS", m49: 500, name: "Montserrat", region: "Latin America & Caribbean", region_id: "LCN", parent: "GBR" },
      { iso3: "SHN", iso2: "SH", m49: 654, name: "Saint Helena, Ascension and Tristan da Cunha", region: "Sub-Saharan Africa", region_id: "SSF", parent: "GBR" },
      { iso3: "SPM", iso2: "PM", m49: 666, name: "Saint Pierre and Miquelon", region: "North America", region_id: "NAC", parent: "FRA" },
      { iso3: "WLF", iso2: "WF", m49: 876, name: "Wallis and Futuna Islands", region: "East Asia & Pacific", region_id: "EAS", parent: "FRA" },
      { iso3: "NIU", iso2: "NU", m49: 570, name: "Niue", region: "East Asia & Pacific", region_id: "EAS", parent: "NZL" },
      { iso3: "TKL", iso2: "TK", m49: 772, name: "Tokelau", region: "East Asia & Pacific", region_id: "EAS", parent: "NZL" },
      { iso3: "VAT", iso2: "VA", m49: 336, name: "Holy See", region: "Europe & Central Asia", region_id: "ECS", parent: "ITA" },
      { iso3: "BES", iso2: "BQ", m49: 535, name: "Bonaire, Sint Eustatius and Saba", region: "Latin America & Caribbean", region_id: "LCN", parent: "NLD" },
      { iso3: "SJM", iso2: "SJ", m49: 744, name: "Svalbard and Jan Mayen", region: "Europe & Central Asia", region_id: "ECS", parent: "NOR" },
    ];

    for (let i = 0; i < extra_entries.length; i++) {
      let ext = extra_entries[i];
      if (countries_by_iso3[ext.iso3]) continue;
      let fao_meta = fao_areas.get(ext.m49) || null;
      let hyde_id = hyde_iso_cr_cells.has(ext.m49) ? ext.m49 : null;
      let iso_meta = iso_maps.by_iso3[ext.iso3] || {};

      countries_by_iso3[ext.iso3] = {
        fao_area_code: fao_meta ? fao_meta.fao_area_code : null,
        geocodes_fallback: iso_meta.geocode_fallback || ext.parent || null,
        hyde_iso_cr_cells: hyde_id ? (hyde_iso_cr_cells.get(hyde_id) || 0) : 0,
        hyde_iso_cr_id: hyde_id,
        income_level: "Territorial/Non-WDI",
        in_fao: Boolean(fao_meta),
        in_wdi: false,
        iso2: ext.iso2,
        iso3: ext.iso3,
        iso_num: ext.m49,
        latitude: null,
        longitude: null,
        name: fao_meta ? fao_meta.area_name : ext.name,
        region: ext.region,
        region_id: ext.region_id,
        sids_regions: [],
        sovereign_parent: ext.parent || null,
      };
      if (!iso3_by_m49[ext.m49]) iso3_by_m49[ext.m49] = ext.iso3;
    }

    for (let i = 0; i < sids_list.length; i++) {
      let sids = sids_list[i];
      let target = countries_by_iso3[sids.iso3];
      if (target) {
        target.sids_regions.push(sids.name);
        if (!target.iso_num && sids.iso_num) target.iso_num = sids.iso_num;
        if (sids.iso_num && !iso3_by_m49[sids.iso_num]) iso3_by_m49[sids.iso_num] = sids.iso3;
      }
    }

    let hyde_iso_cr_lookup = {};
    let legacy_hyde_map = { 530: "CUW", 736: "SDN", 891: "SRB" };
    for (let [hyde_id, cell_count] of hyde_iso_cr_cells.entries()) {
      let mapped_iso3 = iso3_by_m49[hyde_id] || legacy_hyde_map[hyde_id] || null;
      hyde_iso_cr_lookup[String(hyde_id)] = {
        cell_count: cell_count,
        hyde_iso_cr_id: hyde_id,
        is_legacy_code: Boolean(legacy_hyde_map[hyde_id]),
        iso3: mapped_iso3,
        name: (mapped_iso3 && countries_by_iso3[mapped_iso3]) ? countries_by_iso3[mapped_iso3].name : `HYDE_${hyde_id}`,
      };
    }

    //Return statement
    return {
      countries_by_iso3: countries_by_iso3,
      hyde_iso_cr_lookup: hyde_iso_cr_lookup,
      iso3_by_m49: iso3_by_m49,
      iso_maps: iso_maps,
    };
  }

  /**
   * Parses a single CSV/DSV line respecting RFC-4180 double-quoted fields.
   *
   * @param {string} arg0_line
   * @param {string} [arg1_delimiter=","]
   *
   * @returns {Array<string>}
   */
  static parseCsvLine (arg0_line, arg1_delimiter) {
    //Convert from parameters
    let line = arg0_line;
    let delimiter = arg1_delimiter ? arg1_delimiter : ",";

    //Declare local instance variables
    let current = "";
    let fields = [];
    let in_quotes = false;

    for (let i = 0; i < line.length; i++) {
      let ch = line[i];
      if (ch === "\"") {
        if (in_quotes && line[i + 1] === "\"") {
          current += "\"";
          i += 1;
        } else {
          in_quotes = !in_quotes;
        }
      } else if (ch === delimiter && !in_quotes) {
        fields.push(current);
        current = "";
      } else {
        current += ch;
      }
    }
    fields.push(current);

    //Return statement
    return fields;
  }

  /**
   * Streams FAOSTAT Production_Crops_Livestock ZIP for Item 27 (Rice), Element 5312 (Area harvested, ha).
   *
   * @param {string} arg0_zip_path
   *
   * @returns {Promise<Object>}
   */
  static async parseFaoCropsZip (arg0_zip_path) {
    //Convert from parameters
    let zip_path = arg0_zip_path;

    //Declare local instance variables
    let by_m49 = {};
    let row_count = 0;

    if (!zip_path || !fs.existsSync(zip_path))
      return { by_m49: by_m49, row_count: 0 };

    let dir = await unzipper.Open.file(zip_path);
    let main = dir.files.find((f) => f.path.endsWith("_All_Data_(Normalized).csv"));
    if (!main) return { by_m49: by_m49, row_count: 0 };

    let col_idx = null;
    let rl = readline.createInterface({ crlfDelay: Infinity, input: main.stream() });

    for await (let line of rl) {
      if (!col_idx) {
        let hdr = this.parseCsvLine(line, ",");
        col_idx = {
          elem: hdr.indexOf("Element Code"),
          item: hdr.indexOf("Item Code"),
          m49: hdr.indexOf("Area Code (M49)"),
          val: hdr.indexOf("Value"),
          year: hdr.indexOf("Year"),
        };
        continue;
      }
      if (!line.includes(",27,") && !line.includes("\"27\"")) continue;

      let cols = this.parseCsvLine(line, ",");
      if (cols.length <= col_idx.val) continue;
      let elem = cols[col_idx.elem].trim();
      let item = cols[col_idx.item].trim();
      if (item !== "27" || elem !== "5312") continue;

      let m49_num = Number(cols[col_idx.m49].replace(/'/g, "").trim());
      let val_num = Number(cols[col_idx.val].trim());
      let yr_num = Number(cols[col_idx.year].trim());
      if (!Number.isFinite(m49_num) || m49_num <= 0 || yr_num < 1961 || !Number.isFinite(val_num)) continue;

      let m49_key = String(m49_num);
      if (!by_m49[m49_key]) by_m49[m49_key] = {};
      by_m49[m49_key][String(yr_num)] = val_num;
      row_count += 1;
    }

    //Return statement
    return { by_m49: by_m49, row_count: row_count };
  }

  /**
   * Streams FAOSTAT Inputs_LandUse ZIP (with PowerShell fallback if needed) to extract
   * area codes and land-use indicators (6601, 6610, 6611, 6620, 6655, 6656, 6659, 6690, 6694).
   *
   * @param {string} arg0_zip_path
   *
   * @returns {Promise<Object>}
   */
  static async parseFaoLanduseZip (arg0_zip_path) {
    //Convert from parameters
    let zip_path = arg0_zip_path;

    //Declare local instance variables
    let area_map = new Map();
    let by_m49 = {};
    let row_count = 0;
    let target_items = new Set(["6601", "6610", "6611", "6620", "6655", "6656", "6659", "6690", "6694"]);

    if (!zip_path || !fs.existsSync(zip_path))
      return { area_map: area_map, by_m49: by_m49, row_count: 0 };

    let dir = null;
    try {
      dir = await unzipper.Open.file(zip_path);
    } catch (err) {
      let extract_dir = `${zip_path}_extracted`;
      if (!fs.existsSync(extract_dir))
        execFileSync("powershell", ["-NoProfile", "-Command", `Expand-Archive -LiteralPath '${zip_path}' -DestinationPath '${extract_dir}' -Force`]);
      dir = {
        area_txt: fs.readFileSync(path.join(extract_dir, "Inputs_LandUse_E_AreaCodes.csv"), "utf8"),
        main_stream: fs.createReadStream(path.join(extract_dir, "Inputs_LandUse_E_All_Data_(Normalized).csv")),
      };
    }

    let area_txt = dir.area_txt ? dir.area_txt : (await dir.files.find((f) => f.path.endsWith("_AreaCodes.csv")).buffer()).toString("utf8");
    let area_lines = area_txt.split(/\r?\n/);

    for (let i = 1; i < area_lines.length; i++) {
      let line = area_lines[i].trim();
      if (!line) continue;
      let cols = this.parseCsvLine(line, ",");
      if (cols.length < 3) continue;
      let fao_code = Number(cols[0].trim());
      let m49_num = Number(cols[1].replace(/'/g, "").trim());
      if (Number.isFinite(m49_num) && m49_num > 0) {
        area_map.set(m49_num, {
          area_name: cols[2].trim(),
          fao_area_code: fao_code,
          m49: m49_num,
        });
      }
    }

    let col_idx = null;
    let main_stream = dir.main_stream ? dir.main_stream : dir.files.find((f) => f.path.endsWith("_All_Data_(Normalized).csv")).stream();
    let rl = readline.createInterface({ crlfDelay: Infinity, input: main_stream });

    for await (let line of rl) {
      if (!col_idx) {
        let hdr = this.parseCsvLine(line, ",");
        col_idx = {
          elem: hdr.indexOf("Element Code"),
          item: hdr.indexOf("Item Code"),
          m49: hdr.indexOf("Area Code (M49)"),
          val: hdr.indexOf("Value"),
          year: hdr.indexOf("Year"),
        };
        continue;
      }

      let cols = this.parseCsvLine(line, ",");
      if (cols.length <= col_idx.val) continue;
      let elem = cols[col_idx.elem].trim();
      let item = cols[col_idx.item].trim();
      if (elem !== "5110" || !target_items.has(item)) continue;

      let m49_num = Number(cols[col_idx.m49].replace(/'/g, "").trim());
      let val_num = Number(cols[col_idx.val].trim());
      let yr_num = Number(cols[col_idx.year].trim());
      if (!Number.isFinite(m49_num) || m49_num <= 0 || yr_num < 1961 || !Number.isFinite(val_num)) continue;

      let m49_key = String(m49_num);
      if (!by_m49[m49_key]) by_m49[m49_key] = {};
      if (!by_m49[m49_key][item]) by_m49[m49_key][item] = {};
      by_m49[m49_key][item][String(yr_num)] = val_num;
      row_count += 1;
    }

    //Return statement
    return { area_map: area_map, by_m49: by_m49, row_count: row_count };
  }

  /**
   * Streams FAOSTAT Population ZIP (1961-2026) for Element 511 (Total) and 561 (Urban).
   *
   * @param {string} arg0_zip_path
   *
   * @returns {Promise<Object>}
   */
  static async parseFaoPopulationZip (arg0_zip_path) {
    //Convert from parameters
    let zip_path = arg0_zip_path;

    //Declare local instance variables
    let by_m49 = {};
    let row_count = 0;

    if (!zip_path || !fs.existsSync(zip_path))
      return { by_m49: by_m49, row_count: 0 };

    let dir = await unzipper.Open.file(zip_path);
    let main = dir.files.find((f) => f.path.endsWith("_All_Data_(Normalized).csv"));
    if (!main) return { by_m49: by_m49, row_count: 0 };

    let col_idx = null;
    let rl = readline.createInterface({ crlfDelay: Infinity, input: main.stream() });

    for await (let line of rl) {
      if (!col_idx) {
        let hdr = this.parseCsvLine(line, ",");
        col_idx = {
          elem: hdr.indexOf("Element Code"),
          m49: hdr.indexOf("Area Code (M49)"),
          val: hdr.indexOf("Value"),
          year: hdr.indexOf("Year"),
        };
        continue;
      }

      let cols = this.parseCsvLine(line, ",");
      if (cols.length <= col_idx.val) continue;
      let elem = cols[col_idx.elem].trim();
      if (elem !== "511" && elem !== "561") continue;

      let yr_num = Number(cols[col_idx.year].trim());
      if (yr_num < 1961 || yr_num > 2026) continue;

      let m49_num = Number(cols[col_idx.m49].replace(/'/g, "").trim());
      let val_num = Number(cols[col_idx.val].trim());
      if (!Number.isFinite(m49_num) || m49_num <= 0 || !Number.isFinite(val_num)) continue;

      let m49_key = String(m49_num);
      if (!by_m49[m49_key]) by_m49[m49_key] = {};
      if (!by_m49[m49_key][elem]) by_m49[m49_key][elem] = {};
      by_m49[m49_key][elem][String(yr_num)] = val_num;
      row_count += 1;
    }

    //Return statement
    return { by_m49: by_m49, row_count: row_count };
  }

  /**
   * Scans HYDE iso_cr.asc to collect all unique country numeric IDs and cell counts.
   *
   * @param {string} arg0_asc_path
   *
   * @returns {Map<number, number>}
   */
  static parseHydeIsoCrGrid (arg0_asc_path) {
    //Convert from parameters
    let asc_path = arg0_asc_path;

    //Declare local instance variables
    let counts = new Map();

    if (!fs.existsSync(asc_path)) {
      console.warn(`[extract_faostat_wdi] Missing iso_cr.asc at ${asc_path}`);
      return counts;
    }

    let lines = fs.readFileSync(asc_path, "utf8").split(/\r?\n/);
    for (let i = 6; i < lines.length; i++) {
      let line = lines[i].trim();
      if (!line) continue;
      let tokens = line.split(/\s+/);
      for (let x = 0; x < tokens.length; x++) {
        let num = Number(tokens[x]);
        if (num > 0)
          counts.set(num, (counts.get(num) || 0) + 1);
      }
    }

    //Return statement
    return counts;
  }

  /**
   * Parses ../admin_modern/iso2_geocodes.csv and geocodes.csv into ISO lookup tables.
   *
   * @param {string} arg0_iso2_csv_path
   * @param {string} arg1_geocodes_csv_path
   *
   * @returns {Object}
   */
  static parseIsoCrosswalkCsvs (arg0_iso2_csv_path, arg1_geocodes_csv_path) {
    //Convert from parameters
    let iso2_csv_path = arg0_iso2_csv_path;
    let geocodes_csv_path = arg1_geocodes_csv_path;

    //Declare local instance variables
    let by_iso2 = {};
    let by_iso3 = {};

    if (fs.existsSync(iso2_csv_path)) {
      let lines = fs.readFileSync(iso2_csv_path, "utf8").split(/\r?\n/);
      for (let i = 1; i < lines.length; i++) {
        let line = lines[i].trim();
        if (!line) continue;
        let parts = line.split(";");
        let iso2 = (parts[0] || "").trim();
        let iso3 = (parts[1] || "").trim().toUpperCase();
        let name = (parts[2] || "").trim();
        if (iso3 && !by_iso3[iso3])
          by_iso3[iso3] = { iso2: iso2, iso3: iso3, name: name };
        if (iso2 && !by_iso2[iso2])
          by_iso2[iso2] = iso3;
      }
    }

    if (fs.existsSync(geocodes_csv_path)) {
      let lines = fs.readFileSync(geocodes_csv_path, "utf8").split(/\r?\n/);
      for (let i = 1; i < lines.length; i++) {
        let line = lines[i].trim();
        if (!line) continue;
        let parts = line.split(";");
        let current_codes = (parts[2] || "").trim();
        let fallback = (parts[3] || "").trim().toUpperCase();
        let iso3 = (parts[0] || "").trim().toUpperCase();
        let name = (parts[1] || "").trim();
        if (!iso3) continue;
        if (!by_iso3[iso3])
          by_iso3[iso3] = { iso2: null, iso3: iso3, name: name };
        by_iso3[iso3].current_codes = current_codes || null;
        by_iso3[iso3].geocode_fallback = fallback || null;
      }
    }

    //Return statement
    return { by_iso2: by_iso2, by_iso3: by_iso3 };
  }

  /**
   * Parses optional OWID agricultural land use CSV text into per-ISO3 maps.
   *
   * @param {string|null} arg0_csv_text
   *
   * @returns {Object}
   */
  static parseOwidCsv (arg0_csv_text) {
    //Convert from parameters
    let csv_text = arg0_csv_text;

    //Declare local instance variables
    let by_iso3 = {};
    let row_count = 0;

    if (!csv_text)
      return { by_iso3: by_iso3, row_count: 0 };

    let lines = csv_text.split(/\r?\n/);
    for (let i = 1; i < lines.length; i++) {
      let line = lines[i].trim();
      if (!line) continue;
      let cols = this.parseCsvLine(line, ",");
      if (cols.length < 4) continue;
      let iso3 = (cols[1] || "").trim().toUpperCase();
      let yr = cols[2].trim();
      if (!iso3 || !yr) continue;
      if (!by_iso3[iso3]) by_iso3[iso3] = { cropland_km2: {}, grazing_km2: {} };
      let crop = Number(cols[3]);
      let graz = Number(cols[4]);
      if (Number.isFinite(crop)) by_iso3[iso3].cropland_km2[yr] = crop/100.0;
      if (Number.isFinite(graz)) by_iso3[iso3].grazing_km2[yr] = graz/100.0;
      row_count += 1;
    }

    //Return statement
    return { by_iso3: by_iso3, row_count: row_count };
  }

  /**
   * Indexes paginated WDI indicator JSON arrays by indicator -> iso3 -> year -> value.
   *
   * @param {Object} arg0_wdi_pages_by_ind
   *
   * @returns {Object}
   */
  static parseWdiSeries (arg0_wdi_pages_by_ind) {
    //Convert from parameters
    let pages_by_ind = arg0_wdi_pages_by_ind || {};

    //Declare local instance variables
    let ind_keys = Object.keys(pages_by_ind);
    let indexed = {};

    for (let i = 0; i < ind_keys.length; i++) {
      let by_iso3 = {};
      let ind = ind_keys[i];
      let pages = pages_by_ind[ind] || [];

      for (let x = 0; x < pages.length; x++) {
        let rows = pages[x];
        for (let y = 0; y < rows.length; y++) {
          let row = rows[y];
          if (!row || row.value === null || row.value === undefined) continue;
          let iso3 = row.countryiso3code ? String(row.countryiso3code).trim().toUpperCase() : "";
          let val = Number(row.value);
          let yr = row.date ? String(row.date).trim() : "";
          if (!iso3 || !yr || !Number.isFinite(val)) continue;
          if (!by_iso3[iso3]) by_iso3[iso3] = {};
          by_iso3[iso3][yr] = val;
        }
      }
      indexed[ind] = by_iso3;
    }

    //Return statement
    return indexed;
  }
}

module.exports = FaostatWdiParsers;
