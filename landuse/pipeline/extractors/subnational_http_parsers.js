"use strict";

let fs = require("node:fs");
let path = require("node:path");
let readline = require("node:readline");
let unzipper = require("unzipper");

/**
 * HTTP fetchers (with caching, retries, and polite throttling) and CSV/ZIP/XLSX
 * parsers for WDI, FAOSTAT, OWID, CrossRef, and MapBiomas Brazil & Indonesia.
 */
class SubnationalHttpParsers {
  /**
   * Computes compound annual growth rate (CAGR) between two positive values over arg2_years.
   *
   * @param {number} arg0_start_val
   * @param {number} arg1_end_val
   * @param {number} arg2_years
   *
   * @returns {number|null}
   */
  static computeCagr (arg0_start_val, arg1_end_val, arg2_years) {
    //Convert from parameters
    let start_val = arg0_start_val;
    let end_val = arg1_end_val;
    let years = arg2_years;

    //Guard clause
    if (!(start_val > 0.0 && end_val >= 0.0 && years > 0))
      return null;

    //Return statement
    return Number((Math.pow(end_val/start_val, 1.0/years) - 1.0).toFixed(6));
  }


  /**
   * Downloads a URL to a local cache path with HTTP Range resume, retries, and polite throttling.
   *
   * @param {string} arg0_url
   * @param {string} arg1_dest_path
   * @param {string} arg2_label
   * @param {Object} [arg3_options]
   *  @param {number} [arg3_options.max_retries=8]
   *  @param {number} [arg3_options.timeout_ms=120000]
   *
   * @returns {Promise<Buffer>}
   */
  static async downloadToCache (arg0_url, arg1_dest_path, arg2_label, arg3_options) {
    //Convert from parameters
    let url = arg0_url;
    let dest_path = arg1_dest_path;
    let label = arg2_label;
    let options = arg3_options ? arg3_options : {};

    //Initialise options
    if (options.max_retries === undefined) options.max_retries = 8;
    if (options.timeout_ms === undefined) options.timeout_ms = 120000;

    //Guard clause
    if (fs.existsSync(dest_path) && fs.statSync(dest_path).size > 256) {
      let cached_mb = (fs.statSync(dest_path).size/1e6).toFixed(2);
      console.log(`[Pass-2] Cached ${label}: ${cached_mb} MB`);
      return fs.readFileSync(dest_path);
    }

    //Declare local instance variables
    let last_err = null;
    let part_path = `${dest_path}.part`;

    this.ensureDir(path.dirname(dest_path));

    for (let i = 1; i <= options.max_retries; i++) {
      try {
        let existing_bytes = fs.existsSync(part_path) ? fs.statSync(part_path).size : 0;
        let headers = { "User-Agent": "SVEA-Hollinger-Pass2-Extractor/1.0" };
        if (existing_bytes > 0) headers.Range = `bytes=${existing_bytes}-`;

        console.log(`[Pass-2] Fetching ${label} (attempt ${i}, offset ${(existing_bytes/1e6).toFixed(2)} MB) ...`);
        let response = await fetch(url, {
          headers: headers,
          redirect: "follow",
          signal: AbortSignal.timeout(options.timeout_ms)
        });

        if (response.status === 416 && existing_bytes > 256) {
          fs.renameSync(part_path, dest_path);
          return fs.readFileSync(dest_path);
        }

        if (!response.ok || !response.body) {
          last_err = new Error(`HTTP ${response.status} for ${label}`);
          await this.sleep(1000*i);
          continue;
        }

        let is_partial = (response.status === 206);
        let write_stream = fs.createWriteStream(part_path, { flags: (is_partial && existing_bytes > 0) ? "a" : "w" });
        let reader = response.body.getReader();

        while (true) {
          let chunk_res = await reader.read();
          if (chunk_res.done) break;
          write_stream.write(Buffer.from(chunk_res.value));
        }

        await new Promise((resolve, reject) => {
          write_stream.on("finish", resolve);
          write_stream.on("error", reject);
          write_stream.end();
        });

        fs.renameSync(part_path, dest_path);
        let final_buf = fs.readFileSync(dest_path);
        console.log(`[Pass-2] Saved ${label}: ${(final_buf.length/1e6).toFixed(2)} MB`);

        //Return statement
        return final_buf;
      } catch (err) {
        last_err = err;
        await this.sleep(1000*i);
      }
    }

    console.error(`[Pass-2] Failed fetching ${label}: ${last_err ? last_err.message : "unknown error"}`);

    //Return statement
    return Buffer.alloc(0);
  }


  /**
   * Creates a directory recursively if it does not already exist.
   *
   * @param {string} arg0_dir_path
   */
  static ensureDir (arg0_dir_path) {
    //Convert from parameters
    let dir_path = arg0_dir_path;

    if (!fs.existsSync(dir_path))
      fs.mkdirSync(dir_path, { recursive: true });
  }


  /**
   * Fetches CrossRef DOI bibliographic verification for core Pass-2 empirical references.
   *
   * @returns {Promise<Array<Object>>}
   */
  static async fetchCrossRefMetadata () {
    //Declare local instance variables
    let dois = [
      "10.5194/essd-9-927-2017",
      "10.5194/hess-19-1521-2015",
      "10.5194/essd-13-3203-2021",
      "10.1177/0959683610386983",
      "10.1371/journal.pone.0184479"
    ];
    let verified = [];

    for (let i = 0; i < dois.length; i++) {
      let doi = dois[i];
      let url = `https://api.crossref.org/works/${encodeURIComponent(doi)}`;
      let payload = await this.fetchJsonWithRetry(url, `CrossRef:${doi}`);
      if (payload && payload.message) {
        let msg = payload.message;
        verified.push({
          container: (msg["container-title"] && msg["container-title"][0]) || "",
          doi: doi,
          published_year: (msg.issued && msg.issued["date-parts"] && msg.issued["date-parts"][0]) ? msg.issued["date-parts"][0][0] : null,
          title: (msg.title && msg.title[0]) || ""
        });
      }
      await this.sleep(200);
    }

    //Return statement
    return verified;
  }


  /**
   * Fetches and parses JSON from a URL with retries and polite backoff.
   *
   * @param {string} arg0_url
   * @param {string} arg1_label
   * @param {number} [arg2_max_retries=4]
   *
   * @returns {Promise<Object|Array|null>}
   */
  static async fetchJsonWithRetry (arg0_url, arg1_label, arg2_max_retries) {
    //Convert from parameters
    let url = arg0_url;
    let label = arg1_label;
    let max_retries = (arg2_max_retries !== undefined) ? arg2_max_retries : 4;

    for (let i = 1; i <= max_retries; i++) {
      try {
        let response = await fetch(url, {
          headers: { "User-Agent": "SVEA-Hollinger-Pass2-Extractor/1.0" },
          signal: AbortSignal.timeout(25000)
        });
        if (!response.ok) {
          await this.sleep(750*i);
          continue;
        }
        let json = await response.json();

        //Return statement
        return json;
      } catch (err) {
        if (i === max_retries)
          console.error(`[Pass-2] JSON fetch error for ${label}: ${err.message}`);
        await this.sleep(750*i);
      }
    }

    //Return statement
    return null;
  }


  /**
   * Fetches World Bank WDI country metadata and all configured land/urban/irrigation indicators.
   *
   * @param {Object} arg0_config
   * @param {Object} arg1_iso_m49
   *
   * @returns {Promise<Object>}
   */
  static async fetchWdiDatasets (arg0_config, arg1_iso_m49) {
    //Convert from parameters
    let config = arg0_config;
    let iso_m49 = arg1_iso_m49;

    //Declare local instance variables
    let api_base = config.external_apis.wdi_api_base;
    let by_iso3 = {};
    let countries_url = "https://api.worldbank.org/v2/country?format=json&per_page=400";
    let indicators = config.external_apis.wdi_indicators;
    let m49_by_iso3 = iso_m49.m49_by_iso3 || {};
    let meta_json = await this.fetchJsonWithRetry(countries_url, "WDI:countries");

    if (Array.isArray(meta_json) && Array.isArray(meta_json[1])) {
      for (let i = 0; i < meta_json[1].length; i++) {
        let c = meta_json[1][i];
        if (!c.region || c.region.id === "NA") continue;
        by_iso3[c.id] = {
          iso2: c.iso2Code,
          iso3: c.id,
          iso_num: m49_by_iso3[c.id] || null,
          latest: {},
          name: c.name,
          region: c.region.value,
          series: {}
        };
      }
    }

    for (let i = 0; i < indicators.length; i++) {
      let ind = indicators[i];
      let page = 1;
      let total_pages = 1;

      while (page <= total_pages) {
        let url = `${api_base}/${ind}?format=json&per_page=15000&date=1960:2025&page=${page}`;
        let payload = await this.fetchJsonWithRetry(url, `WDI:${ind}:p${page}`);
        if (!Array.isArray(payload) || !Array.isArray(payload[1])) break;
        total_pages = (payload[0] && payload[0].pages) ? Number(payload[0].pages) : 1;

        for (let x = 0; x < payload[1].length; x++) {
          let row = payload[1][x];
          let iso3 = row.countryiso3code;
          if (!iso3 || !by_iso3[iso3] || row.value === null) continue;
          let yr = Number(row.date);
          let val = Number(row.value);
          if (!Number.isFinite(val)) continue;

          if (!by_iso3[iso3].series[ind]) by_iso3[iso3].series[ind] = {};
          by_iso3[iso3].series[ind][yr] = val;

          let cur_latest = by_iso3[iso3].latest[ind];
          if (!cur_latest || yr > cur_latest.year)
            by_iso3[iso3].latest[ind] = { value: val, year: yr };
        }
        page++;
        await this.sleep(180);
      }
      console.log(`[Pass-2] WDI ${ind}: loaded across ${Object.keys(by_iso3).length} economies`);
    }

    //Return statement
    return {
      by_iso3: by_iso3,
      country_count: Object.keys(by_iso3).length,
      indicators: indicators
    };
  }


  /**
   * Parses a single RFC-4180 CSV line supporting quoted fields and embedded commas.
   *
   * @param {string} arg0_line
   *
   * @returns {Array<string>}
   */
  static parseCsvLine (arg0_line) {
    //Convert from parameters
    let line = arg0_line;

    //Declare local instance variables
    let cur = "";
    let fields = [];
    let in_quotes = false;

    for (let i = 0; i < line.length; i++) {
      let ch = line[i];
      if (ch === "\"") {
        if (in_quotes && line[i + 1] === "\"") {
          cur += "\"";
          i++;
        } else {
          in_quotes = !in_quotes;
        }
      } else if (ch === "," && !in_quotes) {
        fields.push(cur);
        cur = "";
      } else {
        cur += ch;
      }
    }
    fields.push(cur);

    //Return statement
    return fields;
  }


  /**
   * Downloads (with cache) and parses FAOSTAT Inputs_LandUse_E_All_Data_(Normalized).zip.
   *
   * @param {string} arg0_url
   * @param {string} arg1_cache_path
   *
   * @returns {Promise<Object>}
   */
  static async parseFaostatInputs (arg0_url, arg1_cache_path) {
    //Convert from parameters
    let url = arg0_url;
    let cache_path = arg1_cache_path;

    //Declare local instance variables
    let buf = await this.downloadToCache(url, cache_path, "FAOSTAT_Inputs_LandUse");
    let by_m49 = {};
    let target_items = new Set(["6601", "6611", "6616", "6620", "6621", "6650", "6655", "6656", "6659", "6690", "6694"]);

    //Guard clause
    if (buf.length === 0)
      return { area_count: 0, by_m49: {} };

    let dir = await unzipper.Open.buffer(buf);
    let data_file = dir.files.find((f) => f.path.endsWith("Normalized).csv"));
    if (data_file) {
      let rl = readline.createInterface({ crlfDelay: Infinity, input: data_file.stream() });
      let is_header = true;

      for await (let line of rl) {
        if (is_header) {
          is_header = false;
          continue;
        }
        if (!line.includes(",\"5110\",")) continue;
        let cols = this.parseCsvLine(line);
        let item_code = cols[3];
        if (!target_items.has(item_code)) continue;

        let m49 = Number(String(cols[1] || "").replace(/'/g, ""));
        let yr = Number(cols[8]);
        let val_kha = Number(cols[10]);
        if (!(m49 > 0 && yr > 0 && Number.isFinite(val_kha))) continue;
        let val_km2 = Number((val_kha*10.0).toFixed(4));

        if (!by_m49[m49]) {
          by_m49[m49] = {
            area_name: cols[2],
            cagr_2015_latest: {},
            latest: {},
            m49: m49,
            series: {}
          };
        }
        if (!by_m49[m49].series[item_code]) by_m49[m49].series[item_code] = {};
        by_m49[m49].series[item_code][yr] = val_km2;

        let cur = by_m49[m49].latest[item_code];
        if (!cur || yr > cur.year)
          by_m49[m49].latest[item_code] = { value_km2: val_km2, year: yr };
      }
    }

    for (let key of Object.keys(by_m49)) {
      let rec = by_m49[key];
      for (let item_code of Object.keys(rec.latest)) {
        let lt = rec.latest[item_code];
        let v2015 = rec.series[item_code][2015];
        if (v2015 !== undefined && lt.year > 2015) {
          let cagr = this.computeCagr(v2015, lt.value_km2, lt.year - 2015);
          if (cagr !== null) rec.cagr_2015_latest[item_code] = cagr;
        }
      }
    }

    //Return statement
    return {
      area_count: Object.keys(by_m49).length,
      by_m49: by_m49
    };
  }


  /**
   * Downloads (with cache) and stream-parses FAOSTAT Production_Crops_Livestock for Rice (item 27).
   *
   * @param {string} arg0_url
   * @param {string} arg1_cache_path
   *
   * @returns {Promise<Object>}
   */
  static async parseFaostatRice (arg0_url, arg1_cache_path) {
    //Convert from parameters
    let url = arg0_url;
    let cache_path = arg1_cache_path;

    //Declare local instance variables
    let buf = await this.downloadToCache(url, cache_path, "FAOSTAT_Production_Crops_Livestock", { timeout_ms: 120000 });
    let by_m49 = {};

    //Guard clause
    if (buf.length === 0)
      return { by_m49: {}, country_count: 0 };

    let dir = await unzipper.Open.buffer(buf);
    let data_file = dir.files.find((f) => f.path.endsWith("Normalized).csv"));
    if (data_file) {
      let rl = readline.createInterface({ crlfDelay: Infinity, input: data_file.stream() });
      let is_header = true;

      for await (let line of rl) {
        if (is_header) {
          is_header = false;
          continue;
        }
        if (!line.includes(",\"27\",") || !line.includes(",\"5312\",")) continue;
        let cols = this.parseCsvLine(line);
        if (cols[3] !== "27" || cols[6] !== "5312") continue;

        let m49 = Number(String(cols[1] || "").replace(/'/g, ""));
        let yr = Number(cols[9]);
        let val_ha = Number(cols[11]);
        if (!(m49 > 0 && yr > 0 && Number.isFinite(val_ha))) continue;
        let val_km2 = Number((val_ha*0.01).toFixed(4));

        if (!by_m49[m49]) {
          by_m49[m49] = {
            area_name: cols[2],
            latest: null,
            m49: m49,
            series: {}
          };
        }
        by_m49[m49].series[yr] = val_km2;
        if (!by_m49[m49].latest || yr > by_m49[m49].latest.year)
          by_m49[m49].latest = { value_km2: val_km2, year: yr };
      }
    }

    //Return statement
    return {
      by_m49: by_m49,
      country_count: Object.keys(by_m49).length
    };
  }


  /**
   * Fetches and parses MapBiomas Brazil Collection 11 (COVERAGE_11 sheet, 1985-2025)
   * into national, biome, and state cropland/pasture/rice time series.
   *
   * @param {string} arg0_cache_path
   *
   * @returns {Promise<Object>}
   */
  static async parseMapBiomasBrazil (arg0_cache_path) {
    //Convert from parameters
    let cache_path = arg0_cache_path;

    //Declare local instance variables
    let buf = await this.downloadToCache(
      "https://brasil.mapbiomas.org/wp-content/uploads/sites/3/2026/08/MAPBIOMAS_BRAZIL-COL.11-BIOME_STATE.xlsx",
      cache_path,
      "MapBiomas_Brazil_Col11",
      { timeout_ms: 120000 }
    );
    let by_biome = {};
    let by_state = {};
    let headers = [];
    let national_km2 = {};
    let year_cols = [];

    //Guard clause
    if (buf.length === 0)
      return { by_biome: {}, by_state: {}, national_km2: {} };

    let dir = await unzipper.Open.buffer(buf);
    let ss_xml = (await dir.files.find((f) => f.path === "xl/sharedStrings.xml").buffer()).toString("utf8");
    let strings = Array.from(ss_xml.matchAll(/<t[^>]*>([\s\S]*?)<\/t>/g)).map((m) => m[1]);
    let s2_xml = (await dir.files.find((f) => f.path === "xl/worksheets/sheet2.xml").buffer()).toString("utf8");
    let row_matches = s2_xml.matchAll(/<row[^>]*>([\s\S]*?)<\/row>/g);

    let colIndexFromRef = (arg0_ref) => {
      let letters = arg0_ref.replace(/\d+/g, "");
      let idx = 0;
      for (let i = 0; i < letters.length; i++)
        idx = idx*26 + (letters.charCodeAt(i) - 64);
      return idx - 1;
    };

    for (let rm of row_matches) {
      let cell_matches = rm[1].matchAll(/<c r="([A-Z]+\d+)"([^>]*)>(?:<f>[^<]*<\/f>)?(?:<v>([^<]*)<\/v>)?/g);
      let row_vals = [];

      for (let cm of cell_matches) {
        let cidx = colIndexFromRef(cm[1]);
        let attrs = cm[2];
        let raw_v = cm[3];
        if (raw_v === undefined) continue;
        row_vals[cidx] = attrs.includes("t=\"s\"") ? strings[Number(raw_v)] : raw_v;
      }

      if (headers.length === 0) {
        headers = row_vals;
        for (let i = 0; i < headers.length; i++) {
          if (headers[i] && /^y\d{4}$/.test(headers[i]))
            year_cols.push({ col: i, year: Number(headers[i].slice(1)) });
        }
        continue;
      }

      let biome = row_vals[2] || "Unknown";
      let state = row_vals[4] || "Unknown";
      let lvl2 = row_vals[8] || "";
      let lvl3 = row_vals[9] || "";
      let lvl4 = row_vals[10] || "";
      let cat = null;

      if (lvl2 === "3.1. Pasture") cat = "pasture";
      else if (lvl2 === "3.2. Agriculture") cat = "cropland_agriculture";
      else if (lvl2 === "3.4. Mosaic of Uses") cat = "mosaic_of_uses";
      else if (lvl2 === "4.2. Urban Area") cat = "urban_area";
      else if (lvl2 === "1.1. Forest Formation" || lvl2 === "1.2. Savanna Formation") cat = "natural_forest_savanna";

      if (!cat && lvl4 !== "3.2.1.3. Rice") continue;

      let targets = [];
      if (cat) targets.push(cat);
      if (lvl4 === "3.2.1.3. Rice" || lvl3 === "3.2.1.3. Rice") targets.push("rice");
      if (lvl4 === "3.2.1.1. Soybean" || lvl3 === "3.2.1.1. Soybean") targets.push("soybean");
      if (lvl4 === "3.2.1.2. Sugar cane" || lvl3 === "3.2.1.2. Sugar cane") targets.push("sugarcane");

      for (let i = 0; i < targets.length; i++) {
        let tcat = targets[i];
        if (!national_km2[tcat]) national_km2[tcat] = {};
        if (!by_biome[biome]) by_biome[biome] = {};
        if (!by_biome[biome][tcat]) by_biome[biome][tcat] = {};
        if (!by_state[state]) by_state[state] = {};
        if (!by_state[state][tcat]) by_state[state][tcat] = {};

        for (let x = 0; x < year_cols.length; x++) {
          let yc = year_cols[x];
          let ha = Number(row_vals[yc.col]);
          if (!(ha > 0)) continue;
          let km2 = ha*0.01;
          national_km2[tcat][yc.year] = (national_km2[tcat][yc.year] || 0.0) + km2;
          by_biome[biome][tcat][yc.year] = (by_biome[biome][tcat][yc.year] || 0.0) + km2;
          by_state[state][tcat][yc.year] = (by_state[state][tcat][yc.year] || 0.0) + km2;
        }
      }
    }

    //Return statement
    return {
      by_biome: by_biome,
      by_state: by_state,
      national_km2: national_km2,
      source: "MapBiomas Brazil Collection 11 (COVERAGE_11, 1985-2025)"
    };
  }


  /**
   * Fetches and stream-parses MapBiomas Indonesia Collection 3.0 (dbase sheet, 2000-2023)
   * into national and island-group land-cover series (rice paddy, oil palm, agriculture, forest).
   *
   * @param {string} arg0_cache_path
   *
   * @returns {Promise<Object>}
   */
  static async parseMapBiomasIndonesia (arg0_cache_path) {
    //Convert from parameters
    let cache_path = arg0_cache_path;

    //Declare local instance variables
    let buf = await this.downloadToCache(
      "https://landy.mapbiomas.id/storage/files/statistic_indonesia_coverage_col_3.xlsx",
      cache_path,
      "MapBiomas_Indonesia_Col3",
      { timeout_ms: 120000 }
    );
    let by_island_group = {};
    let national_km2 = {};

    //Guard clause
    if (buf.length === 0)
      return { by_island_group: {}, national_km2: {} };

    let dir = await unzipper.Open.buffer(buf);
    let f4 = dir.files.find((f) => f.path === "xl/worksheets/sheet4.xml");
    if (f4) {
      let carry = "";
      let stream = f4.stream();

      let processRow = (arg0_row_xml) => {
        let b_m = arg0_row_xml.match(/<c r="B\d+"[^>]*><v>([^<]+)<\/v>/);
        let e_m = arg0_row_xml.match(/<c r="E\d+"[^>]*><v>([^<]+)<\/v>/);
        let g_m = arg0_row_xml.match(/<c r="G\d+"[^>]*>(?:<f>[^<]*<\/f>)?<v>([^<]+)<\/v>/);
        let i_m = arg0_row_xml.match(/<c r="I\d+"[^>]*>(?:<f>[^<]*<\/f>)?<v>([^<]+)<\/v>/);
        let l_m = arg0_row_xml.match(/<c r="L\d+"[^>]*>(?:<f>[^<]*<\/f>)?<v>([^<]+)<\/v>/);
        if (!b_m || !e_m || !g_m || !i_m) return;

        let ha = Number(b_m[1]);
        let yr = Math.round(Number(e_m[1]));
        let lvl1 = g_m[1].trim();
        let lvl2 = i_m[1].trim();
        let island = l_m ? l_m[1].trim() : "Unknown";
        if (!(ha > 0 && yr >= 2000)) return;

        let km2 = ha*0.01;
        let cats = [];
        if (lvl1 === "3. Agriculture") cats.push("total_agriculture");
        if (lvl2 === "3.1. Rice Paddy") cats.push("rice_paddy");
        else if (lvl2 === "3.2. Oil Palm") cats.push("oil_palm");
        else if (lvl2 === "3.3. Pulpwood Plantation") cats.push("pulpwood_plantation");
        else if (lvl2 === "3.4. Other Agriculture") cats.push("other_agriculture");
        else if (lvl2 === "4.2. Urban Area") cats.push("urban_area");
        else if (lvl1 === "1. Forest") cats.push("forest");

        for (let i = 0; i < cats.length; i++) {
          let c = cats[i];
          if (!national_km2[c]) national_km2[c] = {};
          national_km2[c][yr] = (national_km2[c][yr] || 0.0) + km2;

          if (!by_island_group[island]) by_island_group[island] = {};
          if (!by_island_group[island][c]) by_island_group[island][c] = {};
          by_island_group[island][c][yr] = (by_island_group[island][c][yr] || 0.0) + km2;
        }
      };

      for await (let chunk of stream) {
        carry += chunk.toString("utf8");
        let end_idx = carry.indexOf("</row>");
        while (end_idx !== -1) {
          let start_idx = carry.lastIndexOf("<row ", end_idx);
          if (start_idx !== -1) processRow(carry.slice(start_idx, end_idx));
          carry = carry.slice(end_idx + 6);
          end_idx = carry.indexOf("</row>");
        }
      }
    }

    //Return statement
    return {
      by_island_group: by_island_group,
      national_km2: national_km2,
      source: "MapBiomas Indonesia Collection 3.0 (dbase, 2000-2023)"
    };
  }


  /**
   * Fetches and parses OWID long-term land-use and rice CSVs for cross-validation.
   *
   * @param {string} arg0_downloads_dir
   *
   * @returns {Promise<Object>}
   */
  static async parseOwidCsvs (arg0_downloads_dir) {
    //Convert from parameters
    let downloads_dir = arg0_downloads_dir;

    //Declare local instance variables
    let landuse_buf = await this.downloadToCache(
      "https://ourworldindata.org/grapher/land-use-over-the-long-term.csv?v=1&csvType=full&useColumnShortNames=true",
      path.join(downloads_dir, "owid_land_use_longterm.csv"),
      "OWID_land_use_longterm"
    );
    let landuse_by_iso3 = {};
    let rice_by_iso3 = {};
    let rice_prod_buf = await this.downloadToCache(
      "https://ourworldindata.org/grapher/rice-production.csv?v=1&csvType=full&useColumnShortNames=true",
      path.join(downloads_dir, "owid_rice_production.csv"),
      "OWID_rice_production"
    );
    let rice_yield_buf = await this.downloadToCache(
      "https://ourworldindata.org/grapher/rice-yields.csv?v=1&csvType=full&useColumnShortNames=true",
      path.join(downloads_dir, "owid_rice_yields.csv"),
      "OWID_rice_yields"
    );

    if (landuse_buf.length > 0) {
      let lines = landuse_buf.toString("utf8").trim().split(/\r?\n/);
      for (let i = 1; i < lines.length; i++) {
        let cols = this.parseCsvLine(lines[i]);
        let iso3 = cols[1];
        let yr = Number(cols[2]);
        let crop_ha = Number(cols[4]);
        if (!iso3 || iso3.length !== 3 || !Number.isFinite(crop_ha)) continue;
        let crop_km2 = Number((crop_ha*0.01).toFixed(4));
        if (!landuse_by_iso3[iso3] || yr > landuse_by_iso3[iso3].latest_year) {
          landuse_by_iso3[iso3] = {
            cropland_km2_latest: crop_km2,
            latest_year: yr
          };
        }
      }
    }

    if (rice_prod_buf.length > 0 && rice_yield_buf.length > 0) {
      let prod_map = {};
      let p_lines = rice_prod_buf.toString("utf8").trim().split(/\r?\n/);
      for (let i = 1; i < p_lines.length; i++) {
        let cols = this.parseCsvLine(p_lines[i]);
        let iso3 = cols[1];
        let yr = Number(cols[2]);
        let tonnes = Number(cols[3]);
        if (iso3 && iso3.length === 3 && Number.isFinite(tonnes)) {
          if (!prod_map[iso3]) prod_map[iso3] = {};
          prod_map[iso3][yr] = tonnes;
        }
      }
      let y_lines = rice_yield_buf.toString("utf8").trim().split(/\r?\n/);
      for (let i = 1; i < y_lines.length; i++) {
        let cols = this.parseCsvLine(y_lines[i]);
        let iso3 = cols[1];
        let yr = Number(cols[2]);
        let t_per_ha = Number(cols[3]);
        if (iso3 && prod_map[iso3] && prod_map[iso3][yr] !== undefined && t_per_ha > 0) {
          let area_km2 = Number(((prod_map[iso3][yr]/t_per_ha)*0.01).toFixed(4));
          if (!rice_by_iso3[iso3] || yr > rice_by_iso3[iso3].latest_year)
            rice_by_iso3[iso3] = { area_km2_latest: area_km2, latest_year: yr };
        }
      }
    }

    //Return statement
    return {
      landuse_by_iso3: landuse_by_iso3,
      rice_by_iso3: rice_by_iso3
    };
  }


  /**
   * Async sleep helper for polite API rate limiting.
   *
   * @param {number} arg0_ms
   *
   * @returns {Promise<void>}
   */
  static sleep (arg0_ms) {
    //Convert from parameters
    let ms = arg0_ms;

    //Return statement
    return new Promise((resolve) => setTimeout(resolve, ms));
  }
}

module.exports = SubnationalHttpParsers;
