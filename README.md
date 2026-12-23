# Hollinger

<div align = "center">
<img src = "https://i.postimg.cc/3ND2B1zL/crd-coat-of-arms-logo.png" height = "64">
<br><br>

https://github.com/user-attachments/assets/9a571209-1e1f-4ce8-a58c-b1dc5a552737

<div align = "center">
  Figure 1. Global land surface change and deglaciation from 10000BC-2025AD at annual resolution.
</div>
<br>

[![Join our community (Element Matrix)!](https://img.shields.io/badge/chat-on%20matrix-51bb9c?style=for-the-badge)](https://matrix.to/#/#confoederatio:matrix.confoederatio.org) [![Join our community!](https://img.shields.io/discord/548994743925997570?label=Discord&style=for-the-badge)](https://discord.gg/89kQY2KFQz) ![](https://img.shields.io/github/languages/code-size/ConfoederatioVF/Velkscala?style=for-the-badge)

</div>

## Abstract.

> [!NOTE]
> **Hollinger** (Velkscala) is part of the **Naissance World Model**, a digital model of human society from 10000BC to Now.
> - E-mail: [vf@confoederatio.org](mailto:vf@confoederatio.org)
> - Collation: [Github](https://github.com/ConfoederatioVF/Collation) | [Projects](https://projects.confoederatio.org/c/Collation)
> - Dataview: https://dataview.confoederatio.org/
> - <ins>Download:</ins>
>   - Stadestér (Cities, part of Velkscala) | [Github](https://github.com/ConfoederatioVF/Stadester) | [Projects (1.1)](https://projects.confoederatio.org/c/Stadester)
>   - Velkscala (Demographics) | [Github](https://github.com/ConfoederatioVF/Velkscala) | [Datavault (1.0)](https://datavault.confoederatio.org/s/44Pfgt7ya8wE77b)
>     - **Hollinger (Ecology)** | [GitHub](https://github.com/ConfoederatioVF/Hollinger) | [Datavault (1.0)](https://datavault.confoederatio.org/s/L6qFywbosK3Fy5E)
>   - Eoscala (Economics) | [Github](https://github.com/ConfoederatioVF/Eoscala) | [Datavault (1.5)](https://datavault.confoederatio.org/s/2Kytdej7ABpw4rr)
>   - Atlas (Polities) | [Github](https://github.com/ConfoederatioVF/Atlas) | [Datavault (0.7)](https://datavault.confoederatio.org/s/rPntqXwCxzXg4Bk)

**Hollinger** is a land cover and land use change dataset from 10000BC-2026AD, meant as a drop-in replacement for HYDE3.5. Because HYDE does not factor in coastline change and small island nations or marginal coastlines, the commissioning of a separate land use estimate dataset was necessary for priors to be as accurate as possible.

As a sub-dataset of [Velkscala](https://github.com/ConfoederatioVF/Velkscala), Hollinger is a part of the **Naissance World Model**, a digital model of human society from 10000BC-2026AD.

## File Structure.

All rasters are rendered at 4320x2160 (WGS84 Equirectangular), with 100-year timesteps from 10000BC-1700AD (where 0 is 1AD), 10-year timesteps from 1700AD-1950AD, and annual timesteps to 2026AD.

**Metadata (float32):**
- `landarea.nc`: Land/Glacier/Sea surface area (km^2). Land is positive, glaciers are negative (abs. value), and sea is zero.
- `landarea/land_surface_<year>.geojson.gz`: Vector coastline and surface phase geometries derived from the same pipeline.
- `landarea/elevation_<year>.png`: Mean elevation in metres relative to contemporaneous sea level.

**Biomes & Climate (int16):**

All biome and climate NetCDF files are encoded as integer classification schemes.

- `anthromes.nc`: Replacement Anthromes12k classifications.
  - 0: Water
  - 11: Urban; 12: Mixed settlements
  - 21: Rice villages; 22: Irrigated villages, 23: Rainfed villages, 24: Pastoral villages
  - 31: Residential irrigated croplands, 32: Residential rainfed croplands, 33: Populated croplands, 34: Remote croplands
  - 41: Residential rangelands, 42: Populated rangelands, 43: Remote rangelands
  - 51: Residential woodlands, 52: Populated woodlands, 53: Remote woodlands, 54: Inhabited drylands
  - 61: Wild woodlands, 62: Wild drylands, 63: Ice
- `holdridge_lifezones.nc`: Holdridge lifezones (Biomes).
  - 0: Water
  - 1: Polar desert
  - 2: Subpolar dry tundra, 3: Subpolar moist tundra, 4: Subpolar wet tundra, 5: Subpolar rain tundra
  - 6: Boreal desert, 7: Boreal dry scrub, 8: Boreal moist forest, 9: Boreal wet forest, 10: Boreal rain forest
  - 11: Cool temperate desert, 12: Cool temperate desert scrub, 13: Cool temperate steppe, 14: Cool temperate moist forest, 15: Cool temperate wet forest, 16: Cool temperate rain forest
  - 17: Warm temperate desert, 18: Warm temperate desert scrub, 19: Warm temperate thorn steppe, 20: Warm temperate dry forest, 21: Warm temperate moist forest, 22: Warm temperate wet forest, 23: Warm temperate rain forest
  - 24: Subtropical desert, 25: Subtropical desert scrub, 26: Subtropical thorn woodland, 27: Subtropical dry forest, 28: Subtropical moist forest, 29: Subtropical wet forest, 30: Subtropical rain forest
  - 31: Tropical desert, 32: Tropical desert scrub, 33: Tropical thorn woodland, 34: Tropical very dry forest, 35: Tropical dry forest, 36: Tropical moist forest, 37: Tropical wet forest, 38: Tropical rain forest
- `koeppen_geiger.nc`: Köppen-Geiger (Climate).
  - 0: Water
  - 1: Af (Tropical, rainforest), 2: Am (Tropical, monsoon), 3: Aw (Tropical, savannah)
  - 4: BWh (Arid, desert, hot), 5: BWk (Arid, desert, cold), 6: BSh (Arid, steppe, hot), 7: BSk (Arid, steppe, cold)
  - 8: Csa (Temperate, dry summer, hot summer), 9: Csb (Temperate, dry summer, warm summer), 10: Csc (Temperate, dry summer, cold summer)
  - 11: Cwa (Temperate, dry winter, hot summer), 12: Cwb (Temperate, dry winter, warm summer), 13: Cwc (Temperate, dry winter, cold summer)
  - 14: Cfa (Temperate, no dry season, hot summer), 15: Cfb (Temperate, no dry season, warm summer), 16: Cfc (Temperate, no dry season, cold summer)
  - 17: Dsa (Cold, dry summer, hot summer), 18: Dsb (Cold, dry summer, warm summer), 19: Dsc (Cold, dry summer, cold summer), 20: Dsd (Cold, dry summer, very cold winter)
  - 21: Dwa (Cold, dry winter, hot summer), 22: Dwb (Cold, dry winter, warm summer), 23: Dwc (Cold, dry winter, cold summer), 24: Dwd (Cold, dry winter, very cold winter)
  - 25: Dfa (Cold, no dry season, hot summer), 26: Dfb (Cold, no dry season, warm summer), 27: Dfc (Cold, no dry season, cold summer), 28: Dfd (Cold, no dry season, very cold winter)
  - 29: ET (Polar, tundra), 30: EF (Polar, frost)
- `trewartha.nc`: Trewartha (Climate).
  - 0: Water
  - 1: Ar (Tropical wet), 2: Am (Tropical monsoon), 3: Aw (Tropical wet-dry, dry winter), 4: As (Tropical wet-dry, dry summer)
  - 5: BWh (Subtropical/tropical desert), 6: BWk (Temperate/boreal desert), 7: BSh (Subtropical/tropical steppe), 8: BSk (Temperate/boreal steppe)
  - 9: Cs (Subtropical dry summer), 10: Cw (Subtropical dry winter), 11: Cr (Subtropical humid)
  - 12: Do (Temperate oceanic), 13: Dc (Temperate continental)
  - 14: Eo (Boreal oceanic), 15: Ec (Boreal continental)
  - 16: Ft (Polar tundra), 17: Fi (Polar ice cap)

**Climate/Hydrology (float32):**

- `evapotranspiration/evapotranspiration_<metric>_<month>_<year>.png`: Potential Evapotranspiration (**PET**) or Actual Evapotranspiration (**AET**), mm/yr (`aet`/`pet`; monthly `01`-`12` and `annual`).
- `precipitation/precipitation_<month>_<year>.png`: Global precipitation (in millimetres), monthly (`01`-`12`, annualised) and `annual`, mm/yr.
- `temperature/temperature_<month>_<year>.png`: 2m surface air temperature at mean monthly (`01`-`12`) and `annual` resolution, °C.

**Ecology (float32):**

- `carrying_capacity/k_eff_<year>.png`: Estimated Carrying Capacity, ihb/km^2 (Substrata Viscount; 17 canonical epochs, 10000BC-2000AD).
- `water_availability/w_eff_<year>.png`: Water Availability, Effective Moisture Index (0-1, AET/PET) (Substrata Viscount; 17 canonical epochs, 10000BC-2000AD).

**Land Use (float32):**

> [!TIP]
> Hollinger is different from HYDE datasets in that it accounts for changing and marginal coastlines, as well as island nations. In addition, the temporal resolution is different: every 100 years up to 1700AD, every 10 years from 1700-1950AD, and every year up to 2026AD. Shifting cultivation rasters have also been disaggregated into 5-arcmin. resolution buckets rather than the coarser 1-deg. gridcell HYDE uses.

- `conv_rangeland.nc`: Converted Rangeland, km^2/cell
- `cropland.nc`: Cropland, km^2/cell
- `grazing.nc`: Grazing, km^2/cell
- `ir_norice.nc`: Irrigated non-rice cropland, km^2/cell
- `ir_rice.nc`: Irrigated rice cropland, km^2/cell
- `pasture.nc`: Pasture, km^2/cell
- `rangeland.nc`: Rangeland, km^2/cell
- `rf_norice.nc`: Rainfed non-rice cropland, km^2/cell
- `rf_rice.nc`: Rice cropland, km^2/cell
- `shifting.nc`: Shifting cultivation, km^2/cell
- `tot_irri.nc`: Total irrigated cropland, km^2/cell
- `tot_rainfed.nc`: Total rainfed cropland, km^2/cell
- `tot_rice.nc`: Total rice cropland, km^2/cell
- `uopp.nc`: Urban built-up area, km^2/cell

## Methodology.

### Anthromes

Anthropogenic biomes as defined by [Anthromes 12K DGG v1](https://doi.org/10.1073/pnas.2023483118), accounting for changes in coastlines via kNN-binning. Modern island countries were modelled separately.

<details>
  <summary>Methodology</summary>

For 10000BC-2025AD, we linearly interpolate [HYDE3.5](https://public.yoda.uu.nl/geo/UU01/F45D44.html) onto Hollinger's temporal domain. For 2026AD, the data is derived from Hollinger itself.

Population growth series out to 2026AD were derived from [FAOSTAT](https://www.fao.org/faostat/en/#data/OA) and [World Bank (WDI)](https://data.worldbank.org/), as bounded from 0,95-1,05. Gapminder populations were used for smaller nations not covered by HYDE.

Deglaciated terrain uses **Holdridge Lifezones** (tree classes 1, 8-10, 14-16, 20-23, 28-30, 35-38) for vegetation assessment. Village masks are dependent on [Ellis et al. (2020)](https://doi.org/10.3390/land9050129).

</details>
<details>
  <summary>Methodology (Classification)</summary>

- **Dense Settlements**: Urban >=0,2 or pop.dens. >=2,5k ihb/km^2. Mixed settlements have a pop.dens. >=100 ihb/km^2, but do not have assorted agriculture.
- **Villages**: pop.dens. >=100 ihb/km^2, assorted into >=20% rice (Rice villages), >=20% irrigated cropland (Irrigated villages), >=20% rainfed cropland (Rainfed villages), >=20% grazing (Pastoral villages).
- **Croplands**: Cells with >=20% cropland specifically and pop.dens. >=10 ihb/km^2 are residential irrigated croplands. At <10 ihb/km^2, they become residential rainfed croplands. Remaining cells with combined intensive use >=20% are remote croplands.
- **Rangelands**: Follows the same schema as **Croplands**, but for grazing >=20%. Remote rangelands are assessed similarly.
- **Seminatural**: Inhabited cells become woodlands, tiered by density (10-100ihb/km^2 = residential, 1-10ihb/km^2 = populated, 0-1ihb/km^2 = remote).
  - Inhabited drylands occur if they fail the potential biome mask (see **Methodology**).
- **Wildlands**: Apply only to uninhabited cells. Woodlands if they pass the potential biome mask. Ice is self-defined, all other cells become wild drylands.

</details>

### Estimated Carrying Capacity

Used as a substrata input for regression-kriging by [Viscount](https://github.com/CAD-Preserves/Operation-VISCOUNT) substratas for [Velkscala 1.0](https://github.com/ConfoederatioVF/Velkscala). Carrying capacity has no bearing on human settlement layers, such as [Stadestér](https://github.com/ConfoederatioVF/Stadester).

See **Water availability** for more information on assessed effective precipitation.

<details>
  <summary>Methodology</summary>

Carrying capacity is zero unless the cell is ice-free land, the epoch is on or after archaeological human arrival for remote oceanic islands, the climate is not `EF`, elevation lies below the latitude-dependent permanent snowline (LDPS), and arctic warmth exceeds thermal viability (AWTV). Cells <0,003ihb/km^2 are effectively uninhabitable.

- AWTV: $`f_{\mathrm{arc}} = \mathrm{smoothstep}(T_{\mathrm{hot}},\, 2{,}0,\, 5{,}5) \cdot \mathrm{smoothstep}(\mathrm{GDD}_0,\, 100,\, 280) \gt 0{,}02`$, where $`T_{\mathrm{hot}}`$ is the warmest-month temperature and $`\mathrm{GDD}_0`$ is annual growing degree-days >0 deg C.
- LDPS: $`z_{\mathrm{mean}} \lt \mathrm{clamp}(4900 - 70\max(0,\, \lvert\mathrm{lat}\rvert - 28),\, 1400,\, 4900)`$, where $`z_{\mathrm{mean}}`$ is mean elevation in metres.

Net Primary Productivity (NPP) takes lower moisture and temperature-limited Miami equations from [Lieth and Whittaker (1975)](https://doi.org/10.1007/978-3-642-80913-2), applying a rainforest canopy-access penalty >1360g/m^2/yr to yield NPP.

</details>
<details>
  <summary>Methodology (Formulation)</summary>

Carrying capacity uses three food-production pathways ($`K_{\mathrm{eff}} = K_{\mathrm{fp}} + K_{\mathrm{aq}} + K_{\mathrm{ag}}`$). High-altitude hypoxia tapers terrestrial terms at >3950m via $`f_{\mathrm{hyp}} = 1 - \mathrm{smoothstep}(z_{\mathrm{mean}},\, 3950,\, \mathrm{LDPS})`$.

1. **Foraging and Pastoralism ($`K_{\mathrm{fp}}`$):** Hunter-gatherer baseline $`K_{\mathrm{hg}}`$ scales $`0{,}00038\mathrm{NPP}_s`$ by growing-season months (T >=5C and $`P_m + q_{\mathrm{gw}}/12 \ge 8`$mm), $`f_{\mathrm{hyp}}`$ and drinking-water reachability (<=45 km).
   - Where pastoralism applies, a steppe uplift adds $`0{,}45\phi_{\mathrm{past,reg}} \cdot f_{\mathrm{st}} \cdot f_{\mathrm{wr}} \cdot K_{\mathrm{hg}} \cdot f_{\mathrm{hyp}}`$.
2. **Coastal and Freshwater Resources ($`K_{\mathrm{aq}}`$):** Marine harvest subsidy (0,35ihb/km^2, decaying exponentially >9km inland with a 15km scale). River discharge or natural lake productivity (0,10ihb/km^2) gated by $`f_{\mathrm{arc}}`$ and $`f_{\mathrm{hyp}}`$ may be added.
3. **Agriculture ($`K_{\mathrm{ag}}`$):** Combines rainfed crop suitability, alluvial floodplain suitability $`f_{\mathrm{al}}`$ (discharge >=5km^3/yr, gentle slope, low elevation, drainage height at 8-32m and river proximity 18-75km), taken from structural HYDE rules.
   - Irrigated crop productivity, an irrigation/floodplain term ($`180\sqrt{\mathrm{irr}_{\mathrm{eff}} \cdot f_{\mathrm{al}}}`$) and a rice-paddy uplift ($`75f_{\mathrm{rice}} \cdot s_{\mathrm{ag}}`$) are included as additive terms.

</details>

### Köppen-Geiger Climate

Climate classification across 10000BC-2026AD following [Peel et al. (2007)](https://doi.org/10.5194/hess-11-1633-2007), downscaled onto Hollinger's land surface indicators.

<details>
  <summary>Methodology</summary>

Derived directly from Hollinger's downscaled monthly **Temperature** and **Precipitation** fields, coupled with **Land Surface** water/glacier masks. Modern classifications use the scheme developed by [Beck et al. (2018)](https://doi.org/10.1038/sdata.2018.214) and [Beck et al. (2023)](https://doi.org/10.1038/s41597-023-02549-6).

</details>
<details>
  <summary>Methodology (Classification)</summary>

Follows [Peel et al. (2007)](https://doi.org/10.5194/hess-11-1633-2007) across hemispheric summer and winter halves (April to September vs. October to March):

- **Tropical (A)**: Coldest-month temperature >=18 deg C (`Af` rainforest, `Am` monsoon, `Aw` savannah).
- **Arid (B)**: Annual rainfall < $`10P_{\mathrm{thresh}}`$, where $`P_{\mathrm{thresh}} = 2\mathrm{MAT} + \{0,\, 14,\, 28\}`$ depending on seasonality (`BW` desert < $`5P_{\mathrm{thresh}}`$, `BS` steppe < $`10P_{\mathrm{thresh}}`$).
- **Temperate (C) and Continental (D)**: Split at coldest-month temperature >0C (`C`) vs <=0C (`D`), subdivided by dry-season timing (s/w/f) and summer warmth (a/b/c/d).
- **Polar (E)**: Warmest-month temperature <10 deg C (`ET` tundra if >=0 deg C, `EF` frost otherwise).
- **Land/Ice**: Glaciated cells and permanent ice shelves from **Land Surface** are classed as `EF`.

</details>

### Trewartha Climate

Climate classification taken from [Trewartha and Horn (1980)](https://search.worldcat.org/search?q=An+Introduction+to+Climate+Trewartha+Horn+1980), using indicators from Hollinger. Mid-latitude zones are separated by warm-season length (number of months >=10C) rather than coldest-month temperature.

<details>
  <summary>Methodology</summary>

Derived from Hollinger's downscaled monthly **Temperature** and **Precipitation** fields, using [Patton (1962)](https://hdl.handle.net/10211.2/2248) for dry-climate thresholds and validated against [Belda et al. (2014)](https://doi.org/10.3354/cr01204).

</details>
<details>
  <summary>Methodology (Classification)</summary>

- **Tropical (A)**: Coldest month >=18C. Wet `Ar` has <=2mo <60mm.
  - Monsoon `Am` satisfies $`P_{\mathrm{dry}} \ge 100 - \mathrm{MAP}/25`$.
  - Dry-summer `As` has drier summers than winters, otherwise `Aw`.
- **Dry (B)**: Uses the aridity threshold $`P_{\mathrm{thresh}} = 10(2{,}3\mathrm{MAT} - 0{,}64P_{\mathrm{winter}\%} + 41)`$mm. Desert `BW` if < $`0{,}5P_{\mathrm{thresh}}`$, steppe `BS` if < $`P_{\mathrm{thresh}}`$. Split into hot (h) vs. cold (k) at >=8mo >=10C.
- **Warm-Season Zones (C, D, E)**: Grouped by months averaging >=10C:
  - **Subtropical (C)** (8-12mo): Mediterranean `Cs` (driest summer month <30 mm and <1/3 of wettest winter month, drier summer than winter, MAP <890 mm), dry-winter `Cw` or humid `Cr`.
  - **Temperate (D)** (4-7mo): Oceanic `Do` (coldest month >0C) vs. continental `Dc` (<=0C).
  - **Boreal (E)** (1-3mo): Oceanic `Eo` (coldest month >0C) vs. continental `Ec` (<=0C).
- **Polar (F)**: Warmest month <10C (`Ft` tundra if >=0C, `Fi` ice cap if <0C).
- **Land/Ice**: Glaciated cells and permanent ice shelves from **Land Surface** are classed as `Fi`.

</details>

### Elevation

Mean elevation in metres relative to contemporaneous sea level. Used as an input for assessing land/sea surface.

<details>
  <summary>Methodology</summary>

For 1950AD-2026AD, elevation uses mean surface relief $`z_{\mathrm{5m}}`$ from NOAA's [ETOPO 2022](https://doi.org/10.25921/fd45-gt74) DEM.

Prior to 1950AD, elevation at year $`t`$ is computed as $`z(t) = z_{\mathrm{5m}} + \Delta Z_{\mathrm{GLAC1D}}(t) + \Delta z_{\mathrm{eust}}(t)`$.

Glacial-isostatic shift $`\Delta Z_{\mathrm{GLAC1D}}(t) = \mathrm{HDC}(t) - \mathrm{HDC}(0\ \mathrm{ka\ BP})`$ is linearly interpolated from [GLAC-1D](https://doi.org/10.1016/j.epsl.2011.09.010) at $`t_{\mathrm{ka}} = (\mathrm{year} - 1950)/1000`$ without zero-clamping to capture retreating ice domes and exposed continental shelves.

Piecewise-linear eustatic calibration $`\Delta z_{\mathrm{eust}}(t)`$ (+27,0 m at 10000BC, +16,0 m at 9000BC, +7,5 m at 8000BC, +2,0 m at 7000BC, 0,0 m from 6000BC onward) is used to align early Holocene lowstands with [Lambeck et al. (2014)](https://doi.org/10.1073/pnas.1411762111) and [Grant et al. (2012)](https://doi.org/10.1038/nature11593).

</details>

### Evapotranspiration

Potential Evapotranspiration (**PET**, atmospheric water demand) or Actual Evapotranspiration (**AET**, moisture returned to the atmosphere) in mm/year, derived from monthly **Temperature** and **Precipitation** fields.

<details>
  <summary>Methodology</summary>

Computed over land using **Temperature** and **Precipitation** fields. Monthly mean daylight hours per latitude row are taken from mid-month solar declination $`\delta = 0{,}4093\sin(2\pi(284 + \mathrm{DOY})/365)`$, where $`\mathrm{DOY}`$ is day of year.

- Actual Evapotranspiration runs a two-year seasonal spin-up to eliminate initial snowpack bias. Precipitation falls as snow at T <=0C and melts at $`\mathrm{clamp}((T + 1)/5,\, 0,\, 1)`$, supplying liquid moisture $`W_m = P_{\mathrm{rain}} + M_{\mathrm{snow}}`$.
  - Monthly AET uses [Zhang et al. (2004)](https://doi.org/10.1029/2003WR002710)'s Budyko-Fu formulation with a shape parameter of 2,6.
  - $`\mathrm{AET}_m = W_m \cdot (1 + \phi - (1 + \phi^{2{,}6})^{1/2{,}6})`$, where $`\phi = \mathrm{PET}_m/\max(1,\, W_m)`$, bounded between 0 and $`\mathrm{PET}_m`$.
- Potential Evapotranspiration follows [Thornthwaite (1948)](https://doi.org/10.2307/210739) using an annual heat index of $`I = \sum_{m=1}^{12} \max(0,\, T_m/5)^{1{,}514}`$, with a cubic exponent of $`a(I)`$. Monthly unadjusted PET equals $`16(10T/I)^a`$ for 0 < T < 26,5C, using the saturation curve $`-415{,}85 + 32{,}24T - 0{,}43T^2`$ from [Willmott et al. (1985)](https://doi.org/10.1002/joc.3370050602) for T >=26,5C (0 if T <=0C), scaled by $`(\mathrm{daylength}/12) \cdot (N_{\mathrm{days}}/30)`$.

</details>

### Holdridge Lifezones

[Holdridge (1947)](https://doi.org/10.1126/science.105.2727.367) lifezones computed by year. Also supplies dynamic forest-cover priors for **Anthromes** and **Hollinger Land Use**.

<details>
  <summary>Methodology</summary>

Derived directly from Hollinger's downscaled monthly **Temperature** and **Precipitation** fields following [Holdridge (1967)](https://search.worldcat.org/search?q=Life+Zone+Ecology+Holdridge+1967), and checked against [Leemans (1990)](https://pure.iiasa.ac.at/id/eprint/3443/) and [Lugo et al. (1999)](https://doi.org/10.1046/j.1365-2699.1999.00329.x).

</details>
<details>
  <summary>Methodology (Formulation)</summary>

For every land cell, mean annual biotemperature is $`T_{\mathrm{bio}} = \frac{1}{12}\sum_{m=1}^{12}\mathrm{clamp}(T_m,\, 0,\, 30)`$C and total annual rainfall is $`P_{\mathrm{ann}} = \sum_{m=1}^{12} P_m`$ mm.

Cells with $`T_{\mathrm{bio}} \lt 1{,}5`$C (or glaciated in **Land Surface**) map directly to Polar desert (1). Warmer cells match their nearest hexagonal lifezone centroid (2-23, 31-38) in $`\log_2 T_{\mathrm{bio}},\, \log_2 P_{\mathrm{ann}}`$-space via Euclidean distance.

Following [Lugo et al. (1999)](https://doi.org/10.1046/j.1365-2699.1999.00329.x), Warm Temperate cells (17-23) whose coldest monthly mean stays frost-free (>=6C) shift by +7 into the matching Subtropical lifezones (24-30).

</details>

### Land Surface

Foundational three-state Earth surface reconstruction across 10000BC-2026AD (ice-free land, glaciers/permanent floating ice shelves and ocean/inland water), serving as the authoritative coastline, cryosphere and land-budget mask for all downstream Hollinger indicators.

<details>
  <summary>Methodology</summary>

Land polygons taken from [OSM](https://osmdata.openstreetmap.de/data/land-polygons.html) and natural lakes from [HydroLAKES](https://doi.org/10.1038/ncomms13603), excluding artificial reservoirs, >=0,1km^2. Cells are rasterised at 20x supersampling (15arcsec., to preserve islands >=0,001km^2). Modern ice combines [ETOPO 2022](https://doi.org/10.25921/fd45-gt74) 30-arcsec ice thickness (>5m, keeping permanent Antarctic ice shelves and excluding seasonal sea ice) with [Natural Earth](https://www.naturalearthdata.com/downloads/10m-physical-vectors/) alpine glaciers.

Prior to 1950AD, [GLAC-1D](https://doi.org/10.1016/j.epsl.2011.09.010) relative sea-level anomalies plus [Lambeck et al. (2014)](https://doi.org/10.1073/pnas.1411762111) and [Grant et al. (2012)](https://doi.org/10.1038/nature11593) global eustatic calibration (+27 m at 10000BC tapering to 0 m by 6000BC) are attached to ocean flood-fills on the 30-arcsec bedrock DEM.

Mixed cells are resolved with a Land > Glaciated > Water order of precedence. Vector data is derived from the same pipeline.

</details>
<details>
  <summary>Methodology (Region-specific)</summary>

Regional Younger Dryas snowlines are used to refine Iceland, Patagonia, Cordilleran and New Zealand ice caps. Norwegian fjord calving margins widen up to 8500BC. Holocene sediment is back-stripped across major Siberian Arctic river mouths.

The following is a list of other regional considerations made in assessing land surface.

- **Artificial Lakes**: [Global Dam Watch v1.0](https://doi.org/10.6084/m9.figshare.25988293) scrubbed from static HydroLAKES beforehand, with undated reservoirs >1km^2 defaulting to 1965, plus manually dated spillway/diversion lakes (Salton Sea 1905, Razzaza 1955, Tharthar 1956, Sarygamysh 1961, Nasser 1964, Aydar 1969, Toshka 1998, Suez Bitter Lakes 1869).
- **Closed Inland Basins (29)**: Seeded 30-arcsec. flood-fills using historical water-level curves over base DEMs. Applied to the Caspian, isolated Neoeuxinian Black Sea up to 5000BC, Aral Sea incl. 2005 Kokaral Dam, Lake Chad/Mega-Chad, Urmia, Great Salt Lake, Dead Sea, Texcoco, Tulare, Owens, Winnemucca, Klamath/Tule, Poopo, Fucino, Copais, Karla, Amik, Moeris, Lop Nur, Juyan, Manas and Ebinur.
- **Holocene River Deltas (11)**: Modelled progradation across Mesopotamia/Persian Gulf, Nile, Po/Venice, Yellow River/Bohai, Yangtze/Jiangsu, Pearl River, Rann of Kutch, Chao Phraya/Bangkok Sea, Mekong, Ganges-Brahmaputra and Mississippi Birdfoot.
- **Land Reclamation**: Dutch RCE Holocene palaeogeography from [Vos et al. (2020)](https://doi.org/10.5117/9789463724432) (9000BC-1500AD) coupled with historical polder/Delta Works dates (1501-2025), plus 29 manually modelled reclamation projects (Tokyo/Osaka bays, Singapore, Hong Kong, Macau, China's Bohai/PRD/Shanghai coasts, Saemangeum, Dubai, Bahrain, Mumbai, San Francisco, Boston, Suez and Panama canals).
- **Proglacial, Lagoon and Arctic Hydrology**: Glacial Lake Agassiz-Ojibway, Garabogazkol lagoon (incl. 1980-1992 Soviet dam), 1-arcmin. Arctic channel/floodplain hydrology and Adam's Bridge (breached 1480AD).

</details>

### Precipitation

Global precipitation (in millimetres) at both monthly and annual resolution. Taken from [WorldClim 2.1](https://www.worldclim.org/data/worldclim21.html) mountain rainfall patterns with [TraCE-21ka](https://doi.org/10.5065/CXB5-TV56), [Beyer et al. (2020)](https://doi.org/10.1038/s41597-020-0552-1), [CRU TS v4.10](https://crudata.uea.ac.uk/cru/data/hrg/cru_ts_4.10/) and 2026 [NOAA CPC](https://psl.noaa.gov/data/gridded/data.cpc.globalprecip.html) rain-gauge observations.

<details>
  <summary>Methodology</summary>

Coastal and emergent-shelf gaps in WorldClim 2.1 (1970-2000) are filled via distance-transform inpainting. Multiplicative rainfall ratios (clamped to 0,05-10 with a 1mm/month denominator floor) are derived from TraCE-21ka (recentred to 1970-2000 via CRU offsets to repair 6000BC-5700BC Hudson Bay anomalies), spliced linearly into 30-year CRU TS v4.10 windows across 1900-1950.

Ratios were run on CRU through 2025 and ingest NOAA CPC daily gauge ratios (0,05-5) for 2026.

For Africa and Arabia (fading out 1AD-1850AD), [Beyer et al. (2020)](https://zenodo.org/records/7388091) monthly rainfall, an aridity-adaptive additive/multiplicative scheme (15-50mm/month transition, ratio cap. 25) was considered. Open oceans use TraCE-21ka through 1990, with post-1990 scaling by +/-5deg. CRU zonal anomalies (0,85-1,15).

Merges for coastline changes used a 55km cosine transition with coastal mountain relief (380m scale, 0,65 barrier weight) and ocean-only Gaussian smoothing. Monthly totals were scaled by $`365/N_{\mathrm{days}}`$ into annualised totals.

</details>

### Temperature (Centigrade)

2m surface air temperature at mean monthly and annual resolution, taken from [WorldClim 2.1](https://www.worldclim.org/data/worldclim21.html) topography combined with [TraCE-21ka](https://doi.org/10.5065/CXB5-TV56), [GLAC-1D](https://doi.org/10.1016/j.epsl.2011.09.010) ice-sheet lapse cooling, [Beyer et al. (2020)](https://doi.org/10.1038/s41597-020-0552-1), [CRU TS v4.10](https://crudata.uea.ac.uk/cru/data/hrg/cru_ts_4.10/) and 2026 NOAA observations.

<details>
  <summary>Methodology</summary>

Gaps in WorldClim 2.1 (1970-2000) are reduced to sea level (0,0065C/m lapse rate), and distance-inpainted with readjustment to local elevation. Pre-1900 anomalies are taken from TraCE-21ka (recentred to 1970-2000 via CRU offsets to repair 6000BC-5700BC Hudson Bay anomalies), with linear splicing into 30-year CRU TS v4.10 windows across 1900-1950. The model is run on CRU through 2025 and ingests 2026 [NOAA CPC](https://psl.noaa.gov/data/gridded/) daily midpoint $`0{,}5(T_{\max} + T_{\min})`$ and [GHCN-CAMS](https://psl.noaa.gov/data/gridded/data.ghcncams.html) anomalies (+/-15C clamp). Antarctica >60S uses TraCE-21ka.

Before 1950, residual GLAC-1D elevation changes apply -0,0065C/m cooling for newly deglaciated land area. [Beyer et al. (2020)](https://zenodo.org/records/7388091) monthly temperatures are factored over Africa and Arabia up to 1850AD.

Open oceans adjust TraCE-21ka by a 5deg-band coastal sea-level bias correction (0,5-3,5C), adding 72% CRU zonal warming (1991-2026). Results are merged across coastlines via a 55km relief-attenuated (1100m-scale) and tanh-damped island blend (1,8C-scale). Annual temperature is the unweighted 12-month mean.

</details>

### Water Availability

Effective Moisture Index (0-1), combining infiltrated annual precipitation, multi-flow-direction routed river runoff, alluvial/valley groundwater, shallow/artesian watertables and oases, as well as irrigation.

The effective mm/yr rate is used to calculate effective AET/PET, bounding it from 0-1. Used alongside **Carrying Capacity** inside [Viscount](https://github.com/CAD-Preserves/Operation-VISCOUNT).

<details>
  <summary>Methodology</summary>

Monthly palaeoclimate uses [TraCE-21ka](https://doi.org/10.5065/CXB5-TV56) and [Beyer et al. (2020)](https://doi.org/10.1038/s41597-020-0552-1) (mainly for African Humid Period considerations). Precipitation is calibrated with [GLAC-1D](https://doi.org/10.1016/j.epsl.2011.09.010) (also used for PET with a 50mm/yr floor). Two-year snowpack windows with Budyko-Fu runoff are also considered, with a shape parameter of 2,6. Channel-floor relief from 10th-percentile [ETOPO 2022](https://doi.org/10.25921/fd45-gt74) are conditioned on cleaned [HydroRIVERS](https://www.hydrosheds.org/products/hydrorivers) networks. Depression breaching and flat resolution is taken from [Barnes et al. (2014)](https://doi.org/10.1016/j.cageo.2013.01.009).

For modelling rivers, runoff flows are routed using height above nearest drainage, following [Nobre et al. (2011)](https://doi.org/10.1016/j.jhydrol.2011.03.051).

Water table depth from [Reinecke et al. (2023)](https://doi.org/10.5281/zenodo.7538160) and [Reinecke et al. (2024)](https://doi.org/10.1088/1748-9326/ad8587) supplies the shallow-aquifer and oasis moisture ($`q_{\mathrm{wtd}}`$) term, scaled across temporal epochs by $`(P_{\mathrm{ep}}/P_{\mathrm{mod}})^{0{,}30}`$, with a clamping envelope of 0,7-1,65.

- Total effective moisture ($`P_{\mathrm{eff}}`$): $`P_{\mathrm{ann}} \cdot f_{\mathrm{infilt}} + q_{\mathrm{surf}} + q_{\mathrm{gw}} + q_{\mathrm{wtd}} + 750f_{\mathrm{irr}}`$, where $`P_{\mathrm{ann}} \cdot f_{\mathrm{infilt}}`$ is infiltrated rainfall and $`f_{\mathrm{irr}}`$ is the irrigated cropland fraction.
- Passing $`P_{\mathrm{eff}}`$ and annual $`\mathrm{PET}_{\mathrm{ann}}`$ through the Budyko-Fu curve of [Zhang et al. (2004)](https://doi.org/10.1029/2003WR002710) yields $`w_{\mathrm{eff}} = \mathrm{clamp}(\mathrm{AET}_{\mathrm{eff}}/\max(50,\, \mathrm{PET}_{\mathrm{ann}}),\, 0,\, 1)`$, which is the final result.

Glaciers and ice caps are not assessed for water availability.

</details>

## Sources/Attribution.

<details>
  <summary>Anthromes (Expand to view sources).</summary>

1. Ellis, Erle C., et al. “Anthropogenic Biomes: 10,000 BCE to 2015 CE.” *Land*, vol. 9, no. 5, 2020, 129, <https://doi.org/10.3390/land9050129>.
2. Ellis, Erle C., et al. “People Have Shaped Most of Terrestrial Nature for at Least 12,000 Years.” *Proceedings of the National Academy of Sciences*, vol. 118, no. 17, 2021, e2023483118, <https://doi.org/10.1073/pnas.2023483118>.
3. Gauthier, Nicolas, et al. *Anthromes 12K DGG (V1) Full Dataset*. Harvard Dataverse, 2021, <https://doi.org/10.7910/DVN/E3H3AK>.
4. Ramankutty, Navin, and Jonathan A. Foley. “Estimating Historical Changes in Global Land Cover: Croplands from 1700 to 1992.” *Global Biogeochemical Cycles*, vol. 13, no. 4, 1999, pp. 997-1027, <https://doi.org/10.1029/1999GB900046>.
5. Klein Goldewijk, Kees. *HYDE Data for the Global Carbon Budget (2025)*. Utrecht University - Yoda, 2025, <https://doi.org/10.24416/UU01-F45D44>.
6. Klein Goldewijk, Kees, et al. “Anthropogenic Land Use Estimates for the Holocene - HYDE 3.2.” *Earth System Science Data*, vol. 9, no. 2, 2017, pp. 927-953, <https://doi.org/10.5194/essd-9-927-2017>.
7. Schiavina, Marcello, et al. *GHS-POP R2023A - GHS Population Grid Multitemporal (1975-2030)*. European Commission, Joint Research Centre, 2023, <https://doi.org/10.2905/2FF68A52-5B5B-4A22-8F40-C41DA8332CFE>.
8. Melchiorri, Michele, et al. “The Multi-Temporal and Multi-Dimensional Global Urban Centre Database to Delineate and Analyse World Cities.” *Scientific Data*, vol. 11, no. 1, 2024, 82, <https://doi.org/10.1038/s41597-023-02691-1>.
9. Marí Rivero, Inés, et al. *GHS-UCDB R2024A - GHS Urban Centre Database 2025*. European Commission, Joint Research Centre, 2024, <https://doi.org/10.2905/1A338BE6-7EAF-480C-9664-3A8ADE88CBCD>.
10. Gapminder Foundation. *Gapminder Population Dataset (Version 6)*. Gapminder, 2022, <https://www.gapminder.org/data/documentation/gd003/>.
11. Food and Agriculture Organization of the United Nations. *FAOSTAT: Annual Population*. FAO, 2025, <https://www.fao.org/faostat/en/#data/OA>.
12. World Bank. *World Development Indicators*. World Bank Group, 2025, <https://data.worldbank.org/>.
  
</details>

<details>
  <summary>Carrying Capacity (Expand to view sources).</summary>

1. Barnes, Richard, et al. “An Efficient Assignment of Drainage Direction over Flat Surfaces in Raster Digital Elevation Models.” *Computers & Geosciences*, vol. 62, 2014, pp. 128-135, <https://doi.org/10.1016/j.cageo.2013.01.009>.
2. Beyer, Robert M., et al. “High-Resolution Terrestrial Climate, Bioclimate and Vegetation for the Last 120,000 Years.” *Scientific Data*, vol. 7, no. 1, 2020, 236, <https://doi.org/10.1038/s41597-020-0552-1>.
3. Beyer, Robert M., et al. *High-Resolution Terrestrial Climate, Bioclimate and Vegetation for the Last 120,000 Years (Monthly Variables v1.2.2)*. Zenodo, 2022, <https://zenodo.org/records/7388091>.
4. Briggs, Robert D., et al. “A Data-Constrained Large Ensemble Analysis of Antarctic Evolution since the Eemian.” *Quaternary Science Reviews*, vol. 103, 2014, pp. 91-115, <https://doi.org/10.1016/j.quascirev.2014.09.003>.
5. Fick, Stephen E., and Robert J. Hijmans. “WorldClim 2: New 1-km Spatial Resolution Climate Surfaces for Global Land Areas.” *International Journal of Climatology*, vol. 37, no. 12, 2017, pp. 4302-4315, <https://doi.org/10.1002/joc.5086>.
6. Global Runoff Data Centre. *WMO Basins and Sub-Basins (WMOBB)*. 3rd rev. ed., Federal Institute of Hydrology (BfG), 2020, <https://grdc.bafg.de/products/basin_layers/wmo_basins/>.
7. Ivanovic, Ruza F., et al. “Transient Climate Simulations of the Deglaciation 21-9 Thousand Years before Present (Version 1) - PMIP4 Core Experiment Design and Boundary Conditions.” *Geoscientific Model Development*, vol. 9, no. 7, 2016, pp. 2563-2587, <https://doi.org/10.5194/gmd-9-2563-2016>.
8. Klein Goldewijk, Kees. *HYDE Data for the Global Carbon Budget (2025)*. Utrecht University - Yoda, 2025, <https://doi.org/10.24416/UU01-F45D44>.
9. Lehner, Bernhard, and Günther Grill. “Global River Hydrography and Network Routing: Baseline Data and New Approaches to Study the World's Large River Systems.” *Hydrological Processes*, vol. 27, no. 15, 2013, pp. 2171-2186, <https://doi.org/10.1002/hyp.9740>.
10. Lehner, Bernhard, and Günther Grill. *HydroRIVERS v1.0*. HydroSHEDS, World Wildlife Fund, 2019, <https://www.hydrosheds.org/products/hydrorivers>.
11. Lieth, Helmut, and Robert H. Whittaker, editors. *Primary Productivity of the Biosphere*. Ecological Studies, vol. 14, Springer, 1975, <https://doi.org/10.1007/978-3-642-80913-2>.
12. Liu, Zhengyu, et al. “Transient Simulation of Last Deglaciation with a New Mechanism for Bølling-Allerød Warming.” *Science*, vol. 325, no. 5938, 2009, pp. 310-314, <https://doi.org/10.1126/science.1171041>.
13. Messager, Mathis Loïc, et al. “Estimating the Volume and Age of Water Stored in Global Lakes Using a Geo-Statistical Approach.” *Nature Communications*, vol. 7, 2016, 13603, <https://doi.org/10.1038/ncomms13603>.
14. NOAA National Centers for Environmental Information. *ETOPO 2022 30 Arc-Second Global Relief Model*. NOAA NCEI, 2022, <https://doi.org/10.25921/fd45-gt74>.
15. Nobre, A. D., et al. “Height Above the Nearest Drainage – a Hydrologically Relevant New Terrain Model.” *Journal of Hydrology*, vol. 404, no. 1-2, 2011, pp. 13-29, <https://doi.org/10.1016/j.jhydrol.2011.03.051>.
16. Otto-Bliesner, Bette, and Nan Rosenbloom. *Simulation of the Transient Climate of the Last 21,000 Years (TraCE-21ka)*. NSF National Center for Atmospheric Research, 2021, <https://doi.org/10.5065/CXB5-TV56>.
17. Reinecke, Robert, et al. *Considerable Gaps in Our Global Knowledge of Potential Groundwater Accessibility (Global Pre-Pumping Water Table Depth Dataset)*. Zenodo, 2023, <https://doi.org/10.5281/zenodo.7538160>.
18. Reinecke, Robert, et al. “Uncertainty in Model Estimates of Global Groundwater Depth.” *Environmental Research Letters*, vol. 19, no. 11, 2024, 114066, <https://doi.org/10.1088/1748-9326/ad8587>.
19. Tarasov, Lev, et al. “A Data-Calibrated Distribution of Deglacial Chronologies for the North American Ice Complex from Glaciological Modeling.” *Earth and Planetary Science Letters*, vol. 315-316, 2012, pp. 30-40, <https://doi.org/10.1016/j.epsl.2011.09.010>.
20. Thornthwaite, C. W. “An Approach toward a Rational Classification of Climate.” *Geographical Review*, vol. 38, no. 1, 1948, pp. 55-94, <https://doi.org/10.2307/210739>.
21. Willmott, Cort J., et al. “Climatology of the Terrestrial Seasonal Water Cycle.” *Journal of Climatology*, vol. 5, no. 6, 1985, pp. 589-606, <https://doi.org/10.1002/joc.3370050602>.
22. WorldClim. *WorldClim Version 2.1 Historical Climate Data (1970-2000, 5 Arc-Minute)*. University of California, Davis, 2020, <https://www.worldclim.org/data/worldclim21.html>.
23. Zhang, L., et al. “A Rational Function Approach for Estimating Mean Annual Evapotranspiration.” *Water Resources Research*, vol. 40, no. 2, 2004, W02502, <https://doi.org/10.1029/2003WR002710>.

</details>

<details>
  <summary>Elevation (Expand to view sources).</summary>

1. Briggs, Robert D., et al. “A Data-Constrained Large Ensemble Analysis of Antarctic Evolution since the Eemian.” *Quaternary Science Reviews*, vol. 103, 2014, pp. 91-115, <https://doi.org/10.1016/j.quascirev.2014.09.003>.
2. Grant, K. M., et al. “Rapid Coupling between Ice Volume and Polar Temperature over the Past 150,000 Years.” *Nature*, vol. 491, no. 7426, 2012, pp. 744-747, <https://doi.org/10.1038/nature11593>.
3. Ivanovic, Ruza F., et al. “Transient Climate Simulations of the Deglaciation 21-9 Thousand Years before Present (Version 1) - PMIP4 Core Experiment Design and Boundary Conditions.” *Geoscientific Model Development*, vol. 9, no. 7, 2016, pp. 2563-2587, <https://doi.org/10.5194/gmd-9-2563-2016>.
4. Lambeck, Kurt, et al. “Sea Level and Global Ice Volumes from the Last Glacial Maximum to the Holocene.” *Proceedings of the National Academy of Sciences*, vol. 111, no. 43, 2014, pp. 15296-15303, <https://doi.org/10.1073/pnas.1411762111>.
5. NOAA National Centers for Environmental Information. *ETOPO 2022 30 Arc-Second Global Relief Model*. NOAA NCEI, 2022, <https://doi.org/10.25921/fd45-gt74>.
6. Tarasov, Lev, et al. “A Data-Calibrated Distribution of Deglacial Chronologies for the North American Ice Complex from Glaciological Modeling.” *Earth and Planetary Science Letters*, vol. 315-316, 2012, pp. 30-40, <https://doi.org/10.1016/j.epsl.2011.09.010>.

</details>

<details>
  <summary>Evapotranspiration (Expand to view sources).</summary>

1. Beyer, Robert M., et al. “High-Resolution Terrestrial Climate, Bioclimate and Vegetation for the Last 120,000 Years.” *Scientific Data*, vol. 7, no. 1, 2020, 236, <https://doi.org/10.1038/s41597-020-0552-1>.
2. Beyer, Robert M., et al. *High-Resolution Terrestrial Climate, Bioclimate and Vegetation for the Last 120,000 Years (Monthly Variables v1.2.2)*. Zenodo, 2022, <https://zenodo.org/records/7388091>.
3. Briggs, Robert D., et al. “A Data-Constrained Large Ensemble Analysis of Antarctic Evolution since the Eemian.” *Quaternary Science Reviews*, vol. 103, 2014, pp. 91-115, <https://doi.org/10.1016/j.quascirev.2014.09.003>.
4. Chen, Mingyue, et al. “Assessing Objective Techniques for Gauge-Based Analyses of Global Daily Precipitation.” *Journal of Geophysical Research: Atmospheres*, vol. 113, no. D4, 2008, D04110, <https://doi.org/10.1029/2007JD009132>.
5. Climatic Research Unit, University of East Anglia. *CRU TS v4.10 Gridded Time-Series Dataset (1901-2025)*. University of East Anglia, 2026, <https://crudata.uea.ac.uk/cru/data/hrg/cru_ts_4.10/>.
6. Fan, Yun, and Huug van den Dool. “A Global Monthly Land Surface Air Temperature Analysis for 1948-Present.” *Journal of Geophysical Research: Atmospheres*, vol. 113, no. D1, 2008, D01103, <https://doi.org/10.1029/2007JD008470>.
7. Fick, Stephen E., and Robert J. Hijmans. “WorldClim 2: New 1-km Spatial Resolution Climate Surfaces for Global Land Areas.” *International Journal of Climatology*, vol. 37, no. 12, 2017, pp. 4302-4315, <https://doi.org/10.1002/joc.5086>.
8. Harris, Ian, et al. “Version 4 of the CRU TS Monthly High-Resolution Gridded Multivariate Climate Dataset.” *Scientific Data*, vol. 7, no. 1, 2020, 109, <https://doi.org/10.1038/s41597-020-0453-3>.
9. Ivanovic, Ruza F., et al. “Transient Climate Simulations of the Deglaciation 21-9 Thousand Years before Present (Version 1) - PMIP4 Core Experiment Design and Boundary Conditions.” *Geoscientific Model Development*, vol. 9, no. 7, 2016, pp. 2563-2587, <https://doi.org/10.5194/gmd-9-2563-2016>.
10. Liu, Zhengyu, et al. “Transient Simulation of Last Deglaciation with a New Mechanism for Bølling-Allerød Warming.” *Science*, vol. 325, no. 5938, 2009, pp. 310-314, <https://doi.org/10.1126/science.1171041>.
11. NOAA Physical Sciences Laboratory. *CPC Global Unified Daily Temperature and Precipitation Datasets*. NOAA PSL, 2026, <https://psl.noaa.gov/data/gridded/>.
12. NOAA Physical Sciences Laboratory. *GHCN_CAMS Gridded 2m Temperature (Land)*. NOAA PSL, 2026, <https://psl.noaa.gov/data/gridded/data.ghcncams.html>.
13. Otto-Bliesner, Bette, and Nan Rosenbloom. *Simulation of the Transient Climate of the Last 21,000 Years (TraCE-21ka)*. NSF National Center for Atmospheric Research, 2021, <https://doi.org/10.5065/CXB5-TV56>.
14. Tarasov, Lev, et al. “A Data-Calibrated Distribution of Deglacial Chronologies for the North American Ice Complex from Glaciological Modeling.” *Earth and Planetary Science Letters*, vol. 315-316, 2012, pp. 30-40, <https://doi.org/10.1016/j.epsl.2011.09.010>.
15. Thornthwaite, C. W. “An Approach toward a Rational Classification of Climate.” *Geographical Review*, vol. 38, no. 1, 1948, pp. 55-94, <https://doi.org/10.2307/210739>.
16. Willmott, Cort J., et al. “Climatology of the Terrestrial Seasonal Water Cycle.” *Journal of Climatology*, vol. 5, no. 6, 1985, pp. 589-606, <https://doi.org/10.1002/joc.3370050602>.
17. WorldClim. *WorldClim Version 2.1 Historical Climate Data (1970-2000, 5 Arc-Minute)*. University of California, Davis, 2020, <https://www.worldclim.org/data/worldclim21.html>.
18. Zhang, L., et al. “A Rational Function Approach for Estimating Mean Annual Evapotranspiration.” *Water Resources Research*, vol. 40, no. 2, 2004, W02502, <https://doi.org/10.1029/2003WR002710>.

</details>

<details>
  <summary>Holdridge Lifezones (Expand to view sources).</summary>

1. Holdridge, Leslie R. “Determination of World Plant Formations from Simple Climatic Data.” *Science*, vol. 105, no. 2727, 1947, pp. 367-368, <https://doi.org/10.1126/science.105.2727.367>.
2. Holdridge, Leslie R. *Life Zone Ecology*. Rev. ed., Tropical Science Center, 1967, <https://search.worldcat.org/search?q=Life+Zone+Ecology+Holdridge+1967>.
3. Leemans, Rik. *Possible Changes in Natural Vegetation Patterns Due to Global Warming*. IIASA Working Paper WP-90-08, International Institute for Applied Systems Analysis, 1990, <https://pure.iiasa.ac.at/id/eprint/3443/>.
4. Lugo, Ariel E., et al. “The Holdridge Life Zones of the Conterminous United States in Relation to Ecosystem Mapping.” *Journal of Biogeography*, vol. 26, no. 5, 1999, pp. 1025-1038, <https://doi.org/10.1046/j.1365-2699.1999.00329.x>.
5. Liu, Zhengyu, et al. “Transient Simulation of Last Deglaciation with a New Mechanism for Bølling-Allerød Warming.” *Science*, vol. 325, no. 5938, 2009, pp. 310-314, <https://doi.org/10.1126/science.1171041>.
6. Otto-Bliesner, Bette, and Nan Rosenbloom. *Simulation of the Transient Climate of the Last 21,000 Years (TraCE-21ka)*. NSF National Center for Atmospheric Research, 2021, <https://doi.org/10.5065/CXB5-TV56>.
7. Fick, Stephen E., and Robert J. Hijmans. “WorldClim 2: New 1-km Spatial Resolution Climate Surfaces for Global Land Areas.” *International Journal of Climatology*, vol. 37, no. 12, 2017, pp. 4302-4315, <https://doi.org/10.1002/joc.5086>.
8. WorldClim. *WorldClim Version 2.1 Historical Climate Data (1970-2000, 5 Arc-Minute)*. University of California, Davis, 2020, <https://www.worldclim.org/data/worldclim21.html>.
9. Harris, Ian, et al. “Version 4 of the CRU TS Monthly High-Resolution Gridded Multivariate Climate Dataset.” *Scientific Data*, vol. 7, no. 1, 2020, 109, <https://doi.org/10.1038/s41597-020-0453-3>.
10. Climatic Research Unit, University of East Anglia. *CRU TS v4.10 Gridded Time-Series Dataset (1901-2025)*. University of East Anglia, 2026, <https://crudata.uea.ac.uk/cru/data/hrg/cru_ts_4.10/>.
11. Tarasov, Lev, et al. “A Data-Calibrated Distribution of Deglacial Chronologies for the North American Ice Complex from Glaciological Modeling.” *Earth and Planetary Science Letters*, vol. 315-316, 2012, pp. 30-40, <https://doi.org/10.1016/j.epsl.2011.09.010>.
12. Briggs, Robert D., et al. “A Data-Constrained Large Ensemble Analysis of Antarctic Evolution since the Eemian.” *Quaternary Science Reviews*, vol. 103, 2014, pp. 91-115, <https://doi.org/10.1016/j.quascirev.2014.09.003>.
13. Ivanovic, Ruza F., et al. “Transient Climate Simulations of the Deglaciation 21-9 Thousand Years before Present (Version 1) - PMIP4 Core Experiment Design and Boundary Conditions.” *Geoscientific Model Development*, vol. 9, no. 7, 2016, pp. 2563-2587, <https://doi.org/10.5194/gmd-9-2563-2016>.
14. Beyer, Robert M., et al. “High-Resolution Terrestrial Climate, Bioclimate and Vegetation for the Last 120,000 Years.” *Scientific Data*, vol. 7, no. 1, 2020, 236, <https://doi.org/10.1038/s41597-020-0552-1>.
15. Beyer, Robert M., et al. *High-Resolution Terrestrial Climate, Bioclimate and Vegetation for the Last 120,000 Years (Monthly Variables v1.2.2)*. Zenodo, 2022, <https://zenodo.org/records/7388091>.
16. Chen, Mingyue, et al. “Assessing Objective Techniques for Gauge-Based Analyses of Global Daily Precipitation.” *Journal of Geophysical Research: Atmospheres*, vol. 113, no. D4, 2008, D04110, <https://doi.org/10.1029/2007JD009132>.
17. Fan, Yun, and Huug van den Dool. “A Global Monthly Land Surface Air Temperature Analysis for 1948-Present.” *Journal of Geophysical Research: Atmospheres*, vol. 113, no. D1, 2008, D01103, <https://doi.org/10.1029/2007JD008470>.
18. NOAA Physical Sciences Laboratory. *CPC Global Unified Daily Temperature and Precipitation Datasets*. NOAA PSL, 2026, <https://psl.noaa.gov/data/gridded/>.
19. NOAA Physical Sciences Laboratory. *GHCN_CAMS Gridded 2m Temperature (Land)*. NOAA PSL, 2026, <https://psl.noaa.gov/data/gridded/data.ghcncams.html>.
  
</details>

<details>
  <summary>Köppen-Geiger (Expand to view sources).</summary>

1. Peel, Murray C., et al. “Updated World Map of the Köppen-Geiger Climate Classification.” *Hydrology and Earth System Sciences*, vol. 11, no. 5, 2007, pp. 1633-1644, <https://doi.org/10.5194/hess-11-1633-2007>.
2. Beck, Hylke E., et al. “Present and Future Köppen-Geiger Climate Classification Maps at 1-km Resolution.” *Scientific Data*, vol. 5, no. 1, 2018, 180214, <https://doi.org/10.1038/sdata.2018.214>.
3. Beck, Hylke E., et al. “High-Resolution (1 km) Köppen-Geiger Maps for 1901-2099 Based on Constrained CMIP6 Projections.” *Scientific Data*, vol. 10, no. 1, 2023, 724, <https://doi.org/10.1038/s41597-023-02549-6>.
4. Liu, Zhengyu, et al. “Transient Simulation of Last Deglaciation with a New Mechanism for Bølling-Allerød Warming.” *Science*, vol. 325, no. 5938, 2009, pp. 310-314, <https://doi.org/10.1126/science.1171041>.
5. Otto-Bliesner, Bette, and Nan Rosenbloom. *Simulation of the Transient Climate of the Last 21,000 Years (TraCE-21ka)*. NSF National Center for Atmospheric Research, 2021, <https://doi.org/10.5065/CXB5-TV56>.
6. Fick, Stephen E., and Robert J. Hijmans. “WorldClim 2: New 1-km Spatial Resolution Climate Surfaces for Global Land Areas.” *International Journal of Climatology*, vol. 37, no. 12, 2017, pp. 4302-4315, <https://doi.org/10.1002/joc.5086>.
7. WorldClim. *WorldClim Version 2.1 Historical Climate Data (1970-2000, 5 Arc-Minute)*. University of California, Davis, 2020, <https://www.worldclim.org/data/worldclim21.html>.
8. Harris, Ian, et al. “Version 4 of the CRU TS Monthly High-Resolution Gridded Multivariate Climate Dataset.” *Scientific Data*, vol. 7, no. 1, 2020, 109, <https://doi.org/10.1038/s41597-020-0453-3>.
9. Climatic Research Unit, University of East Anglia. *CRU TS v4.10 Gridded Time-Series Dataset (1901-2025)*. University of East Anglia, 2026, <https://crudata.uea.ac.uk/cru/data/hrg/cru_ts_4.10/>.
10. Tarasov, Lev, et al. “A Data-Calibrated Distribution of Deglacial Chronologies for the North American Ice Complex from Glaciological Modeling.” *Earth and Planetary Science Letters*, vol. 315-316, 2012, pp. 30-40, <https://doi.org/10.1016/j.epsl.2011.09.010>.
11. Briggs, Robert D., et al. “A Data-Constrained Large Ensemble Analysis of Antarctic Evolution since the Eemian.” *Quaternary Science Reviews*, vol. 103, 2014, pp. 91-115, <https://doi.org/10.1016/j.quascirev.2014.09.003>.
12. Ivanovic, Ruza F., et al. “Transient Climate Simulations of the Deglaciation 21-9 Thousand Years before Present (Version 1) - PMIP4 Core Experiment Design and Boundary Conditions.” *Geoscientific Model Development*, vol. 9, no. 7, 2016, pp. 2563-2587, <https://doi.org/10.5194/gmd-9-2563-2016>.
13. Beyer, Robert M., et al. “High-Resolution Terrestrial Climate, Bioclimate and Vegetation for the Last 120,000 Years.” *Scientific Data*, vol. 7, no. 1, 2020, 236, <https://doi.org/10.1038/s41597-020-0552-1>.
14. Beyer, Robert M., et al. *High-Resolution Terrestrial Climate, Bioclimate and Vegetation for the Last 120,000 Years (Monthly Variables v1.2.2)*. Zenodo, 2022, <https://zenodo.org/records/7388091>.
15. Chen, Mingyue, et al. “Assessing Objective Techniques for Gauge-Based Analyses of Global Daily Precipitation.” *Journal of Geophysical Research: Atmospheres*, vol. 113, no. D4, 2008, D04110, <https://doi.org/10.1029/2007JD009132>.
16. Fan, Yun, and Huug van den Dool. “A Global Monthly Land Surface Air Temperature Analysis for 1948-Present.” *Journal of Geophysical Research: Atmospheres*, vol. 113, no. D1, 2008, D01103, <https://doi.org/10.1029/2007JD008470>.
17. NOAA Physical Sciences Laboratory. *CPC Global Unified Daily Temperature and Precipitation Datasets*. NOAA PSL, 2026, <https://psl.noaa.gov/data/gridded/>.
18. NOAA Physical Sciences Laboratory. *GHCN_CAMS Gridded 2m Temperature (Land)*. NOAA PSL, 2026, <https://psl.noaa.gov/data/gridded/data.ghcncams.html>.
  
</details>

<details>
  <summary>Land area (Expand to view sources).</summary>

1. OpenStreetMap Contributors. *Land Polygons (Split, WGS84)*. FOSSGIS e.V., 2025, <https://osmdata.openstreetmap.de/data/land-polygons.html>.
2. NOAA National Centers for Environmental Information. *ETOPO 2022 15 Arc-Second Global Relief Model*. NOAA NCEI, 2022, <https://doi.org/10.25921/fd45-gt74>.
3. Tarasov, Lev, et al. “A Data-Calibrated Distribution of Deglacial Chronologies for the North American Ice Complex from Glaciological Modeling.” *Earth and Planetary Science Letters*, vol. 315-316, 2012, pp. 30-40, <https://doi.org/10.1016/j.epsl.2011.09.010>.
4. Briggs, Robert D., et al. “A Data-Constrained Large Ensemble Analysis of Antarctic Evolution since the Eemian.” *Quaternary Science Reviews*, vol. 103, 2014, pp. 91-115, <https://doi.org/10.1016/j.quascirev.2014.09.003>.
5. Ivanovic, Ruza F., et al. “Transient Climate Simulations of the Deglaciation 21-9 Thousand Years before Present (Version 1) - PMIP4 Core Experiment Design and Boundary Conditions.” *Geoscientific Model Development*, vol. 9, no. 7, 2016, pp. 2563-2587, <https://doi.org/10.5194/gmd-9-2563-2016>.
6. Messager, Mathis Loïc, et al. “Estimating the Volume and Age of Water Stored in Global Lakes Using a Geo-Statistical Approach.” *Nature Communications*, vol. 7, 2016, 13603, <https://doi.org/10.1038/ncomms13603>.
7. Lehner, Bernhard, et al. “The Global Dam Watch Database of River Barrier and Reservoir Information for Large-Scale Applications.” *Scientific Data*, vol. 11, 2024, 1069, <https://doi.org/10.1038/s41597-024-03752-9>.
8. Lehner, Bernhard, et al. *Global Dam Watch (GDW) Database v1.0*. Figshare, 2024, <https://doi.org/10.6084/m9.figshare.25988293>.
9. Natural Earth. *1:10m Physical Vectors: Glaciated Areas; Antarctic Ice Shelves*. North American Cartographic Information Society, <https://www.naturalearthdata.com/downloads/10m-physical-vectors/>.
10. Lambeck, Kurt, et al. “Sea Level and Global Ice Volumes from the Last Glacial Maximum to the Holocene.” *Proceedings of the National Academy of Sciences*, vol. 111, no. 43, 2014, pp. 15296-15303, <https://doi.org/10.1073/pnas.1411762111>.
11. Peltier, W. Richard, et al. “Space Geodesy Constrains Ice Age Terminal Deglaciation: The Global ICE-6G_C (VM5a) Model.” *Journal of Geophysical Research: Solid Earth*, vol. 120, no. 1, 2015, pp. 450-487, <https://doi.org/10.1002/2014JB011176>.
12. Norðdahl, Hreggviður, and Hlynur G. Pétursson. “Relative Sea-Level Changes in Iceland: New Aspects of the Weichselian Deglaciation of Iceland.” *Developments in Quaternary Sciences*, vol. 5, Elsevier, 2005, pp. 25-78, <https://doi.org/10.1016/S1571-0866(05)80005-3>.
13. Patton, Henry, et al. “The Configuration, Sensitivity and Rapid Retreat of the Late Weichselian Icelandic Ice Sheet.” *Earth-Science Reviews*, vol. 166, 2017, pp. 223-245, <https://doi.org/10.1016/j.earscirev.2017.02.001>.
14. Davies, Bethan J., et al. “The Evolution of the Patagonian Ice Sheet from 35 ka to the Present Day (PATICE).” *Earth-Science Reviews*, vol. 204, 2020, 103152, <https://doi.org/10.1016/j.earscirev.2020.103152>.
15. Menounos, Brian, et al. “Cordilleran Ice Sheet Mass Loss Preceded Climate Reversals near the Pleistocene Termination.” *Science*, vol. 358, no. 6364, 2017, pp. 781-784, <https://doi.org/10.1126/science.aan3001>.
16. Dalton, April S., et al. “An Updated Radiocarbon-Based Ice Margin Chronology for the Last Deglaciation of the North American Ice Sheet Complex.” *Quaternary Science Reviews*, vol. 234, 2020, 106223, <https://doi.org/10.1016/j.quascirev.2020.106223>.
17. Dyke, Arthur S. “An Outline of North American Deglaciation with Emphasis on Central and Northern Canada.” *Developments in Quaternary Sciences*, vol. 2, Elsevier, 2004, pp. 373-424, <https://doi.org/10.1016/S1571-0866(04)80209-4>.
18. Barrell, David J. A. “Quaternary Glaciers of New Zealand.” *Developments in Quaternary Sciences*, vol. 15, Elsevier, 2011, pp. 1047-1064, <https://doi.org/10.1016/B978-0-444-53447-7.00075-1>.
19. Bentley, Michael J., et al. “A Community-Based Geological Reconstruction of Antarctic Ice Sheet Deglaciation since the Last Glacial Maximum.” *Quaternary Science Reviews*, vol. 100, 2014, pp. 1-9, <https://doi.org/10.1016/j.quascirev.2014.06.025>.
20. Vos, Peter, et al. *Atlas of the Holocene Netherlands: Landscape and Habitation since the Last Ice Age*. Amsterdam University Press, 2020, <https://doi.org/10.5117/9789463724432>.
21. Rijksdienst voor het Cultureel Erfgoed. *Paleogeografische Kaarten (WFS)*. RCE, <https://services.rce.geovoorziening.nl/paleogeografischekaarten/wfs>.
22. Hijma, Marc P., and Kim M. Cohen. “Timing and Magnitude of the Sea-Level Jump Preluding the 8200 yr Event.” *Geology*, vol. 38, no. 3, 2010, pp. 275-278, <https://doi.org/10.1130/G30439.1>.
23. Teller, James T., and David W. Leverington. “Glacial Lake Agassiz: A 5000 yr History of Change and Its Relationship to the δ18O Record of Greenland.” *Geological Society of America Bulletin*, vol. 116, no. 5, 2004, pp. 729-742, <https://doi.org/10.1130/B25316.1>.
24. Leverington, David W., et al. “Changes in the Bathymetry and Volume of Glacial Lake Agassiz between 9200 and 7700 14C yr B.P.” *Quaternary Research*, vol. 57, no. 2, 2002, pp. 244-252, <https://doi.org/10.1006/qres.2001.2311>.
25. Barber, Donald C., et al. “Forcing of the Cold Event of 8,200 Years Ago by Catastrophic Drainage of Laurentide Lakes.” *Nature*, vol. 400, no. 6742, 1999, pp. 344-348, <https://doi.org/10.1038/22504>.
26. Krijgsman, Wout, et al. “Quaternary Time Scales for the Pontocaspian Domain: Interbasinal Connectivity and Faunal Evolution.” *Earth-Science Reviews*, vol. 188, 2019, pp. 1-40, <https://doi.org/10.1016/j.earscirev.2018.10.013>.
27. Kuzucuoğlu, Catherine, and Suzanne A. G. Leroy. “Geographic and Geomorphologic Context of Caspian Sea Level Fluctuations over the Late Pleistocene and Holocene.” *Quaternaire*, vol. 34, no. 2, 2023, pp. 71-92, <https://doi.org/10.4000/quaternaire.17991>.
28. Svitoch, Alexander. “Holocene Transgressions of the Caspian Sea.” *Quaternary International*, vol. 279-280, 2012, pp. 478-479, <https://doi.org/10.1016/j.quaint.2012.08.1616>.
29. Yanko-Hombach, Valentina, et al., editors. *The Black Sea Flood Question: Changes in Coastline, Climate, and Human Settlement*. Springer, 2007, <https://doi.org/10.1007/978-1-4020-5302-3>.
30. Soulet, Guillaume, et al. “Black Sea ‘Lake’ Reservoir Age Evolution since the Last Glacial - Hydrologic and Climatic Implications.” *Earth and Planetary Science Letters*, vol. 308, no. 1-2, 2011, pp. 245-258, <https://doi.org/10.1016/j.epsl.2011.06.002>.
31. Micklin, Philip. “The Aral Sea Disaster.” *Annual Review of Earth and Planetary Sciences*, vol. 35, 2007, pp. 47-72, <https://doi.org/10.1146/annurev.earth.35.031306.140120>.
32. Micklin, Philip. “The Future Aral Sea: Hope and Despair.” *Environmental Earth Sciences*, vol. 75, no. 9, 2016, 844, <https://doi.org/10.1007/s12665-016-5614-5>.
33. Leblanc, Marc J., et al. “Evidence for Megalake Chad, North-Central Africa, during the Late Quaternary from Satellite Data.” *Palaeogeography, Palaeoclimatology, Palaeoecology*, vol. 230, no. 3-4, 2006, pp. 230-242, <https://doi.org/10.1016/j.palaeo.2005.07.016>.
34. Armitage, Simon J., et al. “West African Monsoon Dynamics Inferred from Abrupt Fluctuations of Lake Mega-Chad.” *Proceedings of the National Academy of Sciences*, vol. 112, no. 28, 2015, pp. 8543-8548, <https://doi.org/10.1073/pnas.1417655112>.
35. Coe, Michael T., and Jonathan A. Foley. “Human and Natural Impacts on the Water Resources of the Lake Chad Basin.” *Journal of Geophysical Research: Atmospheres*, vol. 106, no. D4, 2001, pp. 3349-3356, <https://doi.org/10.1029/2000JD900587>.
36. Pham-Duc, Binh, et al. “The Lake Chad Hydrology under Current Climate Change.” *Scientific Reports*, vol. 10, 2020, 5498, <https://doi.org/10.1038/s41598-020-62417-w>.
37. AghaKouchak, Amir, et al. “Aral Sea Syndrome Desiccates Lake Urmia: Call for Action.” *Journal of Great Lakes Research*, vol. 41, no. 1, 2015, pp. 307-311, <https://doi.org/10.1016/j.jglr.2014.12.007>.
38. Pekel, Jean-François, et al. “High-Resolution Mapping of Global Surface Water and Its Long-Term Changes.” *Nature*, vol. 540, no. 7633, 2016, pp. 418-422, <https://doi.org/10.1038/nature20584>.
39. Candiani, Vera S. *Dreaming of Dry Land: Environmental Transformation in Colonial Mexico City*. Stanford University Press, 2014, <https://doi.org/10.1515/9780804791076>.
40. Dong, Zhibao, et al. “Research Progress in China's Lop Nur.” *Earth-Science Reviews*, vol. 111, no. 1-2, 2012, pp. 142-153, <https://doi.org/10.1016/j.earscirev.2011.11.003>.
41. United States Geological Survey. *TopoView: Historical Topographic Maps*. USGS, <https://ngmdb.usgs.gov/topoview/>.
42. United States Geological Survey. *National Water Information System*. USGS, <https://waterdata.usgs.gov/>.
43. Lambeck, Kurt. “Shoreline Reconstructions for the Persian Gulf since the Last Glacial Maximum.” *Earth and Planetary Science Letters*, vol. 142, no. 1-2, 1996, pp. 43-57, <https://doi.org/10.1016/0012-821X(96)00069-6>.
44. Heyvaert, Vanessa M. A., and Cecile Baeteman. “Holocene Sedimentary Evolution and Palaeocoastlines of the Lower Khuzestan Plain (Southwest Iran).” *Marine Geology*, vol. 242, no. 1-3, 2007, pp. 83-108, <https://doi.org/10.1016/j.margeo.2007.01.008>.
45. Pournelle, Jennifer R. *Marshland of Cities: Deltaic Landscapes and the Evolution of Early Mesopotamian Civilization*. University of California, San Diego, 2003, <https://search.worldcat.org/search?q=Marshland+of+Cities+Pournelle>.
46. Stanley, Daniel Jean, and Andrew G. Warne. “Worldwide Initiation of Holocene Marine Deltas by Deceleration of Sea-Level Rise.” *Science*, vol. 265, no. 5169, 1994, pp. 228-231, <https://doi.org/10.1126/science.265.5169.228>.
47. Amorosi, Alessandro, et al. “Global Sea-Level Control on Local Parasequence Architecture from the Holocene Record of the Po Plain, Italy.” *Marine and Petroleum Geology*, vol. 87, 2017, pp. 99-111, <https://doi.org/10.1016/j.marpetgeo.2017.01.020>.
48. Herrmann, Albert. *Historical and Commercial Atlas of China*. Harvard University Press, 1935, <https://search.worldcat.org/search?q=Historical+and+Commercial+Atlas+of+China+Herrmann>.
49. Tan, Qixiang, editor. *The Historical Atlas of China*. 8 vols., SinoMaps Press, 1982-1987, <https://search.worldcat.org/search?q=Zhongguo+lishi+ditu+ji+Tan+Qixiang>.
50. Zong, Yongqiang, et al. “An Evolutionary Model for the Holocene Formation of the Pearl River Delta, China.” *The Holocene*, vol. 19, no. 1, 2009, pp. 129-142, <https://doi.org/10.1177/0959683608098957>.
51. Sinsakul, Sin. “Late Quaternary Geology of the Lower Central Plain, Thailand.” *Journal of Asian Earth Sciences*, vol. 18, no. 4, 2000, pp. 415-426, <https://doi.org/10.1016/S1367-9120(99)00075-9>.
52. Tanabe, Susumu, et al. “Stratigraphy and Holocene Evolution of the Mud-Dominated Chao Phraya Delta, Thailand.” *Quaternary Science Reviews*, vol. 22, no. 8-9, 2003, pp. 789-807, <https://doi.org/10.1016/S0277-3791(02)00242-1>.
53. Nguyen, Van Lap, et al. “Late Holocene Depositional Environments and Coastal Evolution of the Mekong River Delta, Southern Vietnam.” *Journal of Asian Earth Sciences*, vol. 18, no. 4, 2000, pp. 427-439, <https://doi.org/10.1016/S1367-9120(99)00076-0>.
54. Tamura, Toru, et al. “Initiation of the Mekong River Delta at 8 ka: Evidence from the Sedimentary Succession in the Cambodian Lowland.” *Quaternary Science Reviews*, vol. 28, no. 3-4, 2009, pp. 327-344, <https://doi.org/10.1016/j.quascirev.2008.10.010>.
55. Sengupta, Dhritiraj, et al. “Mapping 21st Century Global Coastal Land Reclamation.” *Earth's Future*, vol. 11, no. 2, 2023, e2022EF002927, <https://doi.org/10.1029/2022EF002927>.
56. Seasholes, Nancy S. *Gaining Ground: A History of Landmaking in Boston*. MIT Press, 2003, <https://mitpress.mit.edu/9780262194945/gaining-ground/>.
57. Zainal, Khadija, et al. “The Cumulative Impacts of Reclamation and Dredging on the Marine Ecology and Land-Use in the Kingdom of Bahrain.” *Marine Pollution Bulletin*, vol. 64, no. 7, 2012, pp. 1452-1458, <https://doi.org/10.1016/j.marpolbul.2012.04.004>.
58. Riding, Tim. “‘Making Bombay Island’: Land Reclamation and Geographical Conceptions of Bombay, 1661-1728.” *Journal of Historical Geography*, vol. 59, 2018, pp. 27-39, <https://doi.org/10.1016/j.jhg.2017.08.005>.
59. Rijkswaterstaat. *Zuiderzeewerken and Deltawerken*. Rijkswaterstaat, <https://www.rijkswaterstaat.nl>.
60. Port of Rotterdam Authority. *Maasvlakte 2*. Port of Rotterdam, <https://www.portofrotterdam.com>.
61. Geospatial Information Authority of Japan. *Maps and Geospatial Information*. GSI, <https://www.gsi.go.jp>.
62. Urban Redevelopment Authority. *Land Use and Reclamation Records*. URA Singapore, <https://www.ura.gov.sg>.
63. Lands Department. *Hong Kong Land Reclamation Records*. Government of the Hong Kong SAR, <https://www.landsd.gov.hk>.
64. Direcção dos Serviços de Cartografia e Cadastro. *Macau Land Area Records*. DSCC, <https://www.dscc.gov.mo>.
65. Korea Rural Community Corporation. *Reclamation Projects*. KRC, <https://www.ekr.or.kr>.
66. United States Geological Survey. *San Francisco Bay Historical Shoreline*. USGS, <https://www.usgs.gov>.
67. Suez Canal Authority. *Canal History*. SCA, <https://www.suezcanal.gov.eg>.
68. Panama Canal Authority. *Canal History*. ACP, <https://pancanal.com>.
69. Klein Goldewijk, Kees, et al. “Anthropogenic Land Use Estimates for the Holocene - HYDE 3.2.” *Earth System Science Data*, vol. 9, no. 2, 2017, pp. 927-953, <https://doi.org/10.5194/essd-9-927-2017>.
70. Schiavina, Marcello, et al. *GHS-POP R2023A - GHS Population Grid Multitemporal (1975-2030)*. European Commission, Joint Research Centre, 2023, <https://doi.org/10.2905/2FF68A52-5B5B-4A22-8F40-C41DA8332CFE>.
71. Kosarev, Aleksey N., et al. “Kara-Bogaz-Gol Bay: Physical and Chemical Evolution.” *Aquatic Geochemistry*, vol. 15, no. 1-2, 2009, pp. 223-236, <https://doi.org/10.1007/s10498-008-9054-z>.
72. Dumont, Henri J. “The Caspian Lake: History, Biota, Structure, and Function.” *Limnology and Oceanography*, vol. 43, no. 1, 1998, pp. 44-52, <https://doi.org/10.4319/lo.1998.43.1.0044>.
73. Kleiber, Hans Peter, and Frank Niessen. “Variations of Continental Discharge Pattern in Space and Time: Implications from the Laptev Sea Continental Margin, Arctic Siberia.” *International Journal of Earth Sciences*, vol. 89, no. 3, 2000, pp. 605-616, <https://doi.org/10.1007/s005310000130>.
74. Bauch, Henning A., et al. “Chronology of the Holocene Transgression at the North Siberian Margin.” *Global and Planetary Change*, vol. 31, no. 1-4, 2001, pp. 125-139, <https://doi.org/10.1016/S0921-8181(01)00116-3>.
75. Stein, Rüdiger. *Arctic Ocean Sediments: Processes, Proxies, and Paleoenvironment*. Developments in Marine Geology, vol. 2, Elsevier, 2008, <https://doi.org/10.1016/S1572-5480(08)X0001-6>.
76. Jakobsson, Martin, et al. “The International Bathymetric Chart of the Arctic Ocean Version 4.0.” *Scientific Data*, vol. 7, 2020, 176, <https://doi.org/10.1038/s41597-020-0520-9>.
77. Bahuguna, Anjali, et al. “IRS Views the Adams Bridge (Bridging India and Sri Lanka).” *Journal of the Indian Society of Remote Sensing*, vol. 31, no. 4, 2003, pp. 237-239, <https://doi.org/10.1007/BF03007343>.
78. Dandabathula, Giribabu, et al. “A High-Resolution Digital Bathymetric Elevation Model Derived from ICESat-2 for Adam's Bridge.” *Scientific Data*, vol. 11, no. 1, 2024, 705, <https://doi.org/10.1038/s41597-024-03550-3>.
79. Barnes, Richard, et al. “Priority-Flood: An Optimal Depression-Filling and Watershed-Labeling Algorithm for Digital Elevation Models.” *Computers & Geosciences*, vol. 62, 2014, pp. 117-127, <https://doi.org/10.1016/j.cageo.2013.04.024>.
80. Grant, K. M., et al. “Rapid Coupling between Ice Volume and Polar Temperature over the Past 150,000 Years.” *Nature*, vol. 491, no. 7426, 2012, pp. 744-747, <https://doi.org/10.1038/nature11593>.
81. Moody, John A., and Brent M. Troutman. “Characterization of the Spatial Variability of Channel Morphology.” *Earth Surface Processes and Landforms*, vol. 27, no. 12, 2002, pp. 1251-1266, <https://doi.org/10.1002/esp.403>.
82. Stein, Ruediger, et al. “Arctic (Palaeo) River Discharge and Environmental Change: Evidence from the Holocene Kara Sea Sedimentary Record.” *Quaternary Science Reviews*, vol. 23, no. 11-13, 2004, pp. 1485-1511, <https://doi.org/10.1016/j.quascirev.2003.12.004>.
83. Schwamborn, Georg, et al. “Late Quaternary Sedimentation History of the Lena Delta.” *Quaternary International*, vol. 89, no. 1, 2002, pp. 119-134, <https://doi.org/10.1016/S1040-6182(01)00084-2>.
84. Nobre, A. D., et al. “Height Above the Nearest Drainage – a Hydrologically Relevant New Terrain Model.” *Journal of Hydrology*, vol. 404, no. 1-2, 2011, pp. 13-29, <https://doi.org/10.1016/j.jhydrol.2011.03.051>.
  
</details>

<details>
  <summary>Precipitation (Expand to view sources).</summary>

1. Beyer, Robert M., et al. “High-Resolution Terrestrial Climate, Bioclimate and Vegetation for the Last 120,000 Years.” *Scientific Data*, vol. 7, no. 1, 2020, 236, <https://doi.org/10.1038/s41597-020-0552-1>.
2. Beyer, Robert M., et al. *High-Resolution Terrestrial Climate, Bioclimate and Vegetation for the Last 120,000 Years (Monthly Variables v1.2.2)*. Zenodo, 2022, <https://zenodo.org/records/7388091>.
3. Chen, Mingyue, et al. “Assessing Objective Techniques for Gauge-Based Analyses of Global Daily Precipitation.” *Journal of Geophysical Research: Atmospheres*, vol. 113, no. D4, 2008, D04110, <https://doi.org/10.1029/2007JD009132>.
4. Climatic Research Unit, University of East Anglia. *CRU TS v4.10 Gridded Time-Series Dataset (1901-2025)*. University of East Anglia, 2026, <https://crudata.uea.ac.uk/cru/data/hrg/cru_ts_4.10/>.
5. Fick, Stephen E., and Robert J. Hijmans. “WorldClim 2: New 1-km Spatial Resolution Climate Surfaces for Global Land Areas.” *International Journal of Climatology*, vol. 37, no. 12, 2017, pp. 4302-4315, <https://doi.org/10.1002/joc.5086>.
6. Harris, Ian, et al. “Version 4 of the CRU TS Monthly High-Resolution Gridded Multivariate Climate Dataset.” *Scientific Data*, vol. 7, no. 1, 2020, 109, <https://doi.org/10.1038/s41597-020-0453-3>.
7. Liu, Zhengyu, et al. “Transient Simulation of Last Deglaciation with a New Mechanism for Bølling-Allerød Warming.” *Science*, vol. 325, no. 5938, 2009, pp. 310-314, <https://doi.org/10.1126/science.1171041>.
8. NOAA National Centers for Environmental Information. *ETOPO 2022 30 Arc-Second Global Relief Model*. NOAA NCEI, 2022, <https://doi.org/10.25921/fd45-gt74>.
9. NOAA Physical Sciences Laboratory. *CPC Global Unified Gauge-Based Analysis of Daily Precipitation*. NOAA PSL, 2026, <https://psl.noaa.gov/data/gridded/data.cpc.globalprecip.html>.
10. Otto-Bliesner, Bette, and Nan Rosenbloom. *Simulation of the Transient Climate of the Last 21,000 Years (TraCE-21ka)*. NSF National Center for Atmospheric Research, 2021, <https://doi.org/10.5065/CXB5-TV56>.
11. WorldClim. *WorldClim Version 2.1 Historical Climate Data (1970-2000, 5 Arc-Minute)*. University of California, Davis, 2020, <https://www.worldclim.org/data/worldclim21.html>.

</details>

<details>
  <summary>Temperature (Expand to view sources).</summary>

1. Beyer, Robert M., et al. “High-Resolution Terrestrial Climate, Bioclimate and Vegetation for the Last 120,000 Years.” *Scientific Data*, vol. 7, no. 1, 2020, 236, <https://doi.org/10.1038/s41597-020-0552-1>.
2. Beyer, Robert M., et al. *High-Resolution Terrestrial Climate, Bioclimate and Vegetation for the Last 120,000 Years (Monthly Variables v1.2.2)*. Zenodo, 2022, <https://zenodo.org/records/7388091>.
3. Briggs, Robert D., et al. “A Data-Constrained Large Ensemble Analysis of Antarctic Evolution since the Eemian.” *Quaternary Science Reviews*, vol. 103, 2014, pp. 91-115, <https://doi.org/10.1016/j.quascirev.2014.09.003>.
4. Climatic Research Unit, University of East Anglia. *CRU TS v4.10 Gridded Time-Series Dataset (1901-2025)*. University of East Anglia, 2026, <https://crudata.uea.ac.uk/cru/data/hrg/cru_ts_4.10/>.
5. Fan, Yun, and Huug van den Dool. “A Global Monthly Land Surface Air Temperature Analysis for 1948-Present.” *Journal of Geophysical Research: Atmospheres*, vol. 113, no. D1, 2008, D01103, <https://doi.org/10.1029/2007JD008470>.
6. Fick, Stephen E., and Robert J. Hijmans. “WorldClim 2: New 1-km Spatial Resolution Climate Surfaces for Global Land Areas.” *International Journal of Climatology*, vol. 37, no. 12, 2017, pp. 4302-4315, <https://doi.org/10.1002/joc.5086>.
7. Harris, Ian, et al. “Version 4 of the CRU TS Monthly High-Resolution Gridded Multivariate Climate Dataset.” *Scientific Data*, vol. 7, no. 1, 2020, 109, <https://doi.org/10.1038/s41597-020-0453-3>.
8. Ivanovic, Ruza F., et al. “Transient Climate Simulations of the Deglaciation 21-9 Thousand Years before Present (Version 1) - PMIP4 Core Experiment Design and Boundary Conditions.” *Geoscientific Model Development*, vol. 9, no. 7, 2016, pp. 2563-2587, <https://doi.org/10.5194/gmd-9-2563-2016>.
9. Liu, Zhengyu, et al. “Transient Simulation of Last Deglaciation with a New Mechanism for Bølling-Allerød Warming.” *Science*, vol. 325, no. 5938, 2009, pp. 310-314, <https://doi.org/10.1126/science.1171041>.
10. NOAA National Centers for Environmental Information. *ETOPO 2022 30 Arc-Second Global Relief Model*. NOAA NCEI, 2022, <https://doi.org/10.25921/fd45-gt74>.
11. NOAA Physical Sciences Laboratory. *CPC Global Unified Daily Temperature Dataset*. NOAA PSL, 2026, <https://psl.noaa.gov/data/gridded/>.
12. NOAA Physical Sciences Laboratory. *GHCN_CAMS Gridded 2m Temperature (Land)*. NOAA PSL, 2026, <https://psl.noaa.gov/data/gridded/data.ghcncams.html>.
13. Otto-Bliesner, Bette, and Nan Rosenbloom. *Simulation of the Transient Climate of the Last 21,000 Years (TraCE-21ka)*. NSF National Center for Atmospheric Research, 2021, <https://doi.org/10.5065/CXB5-TV56>.
14. Tarasov, Lev, et al. “A Data-Calibrated Distribution of Deglacial Chronologies for the North American Ice Complex from Glaciological Modeling.” *Earth and Planetary Science Letters*, vol. 315-316, 2012, pp. 30-40, <https://doi.org/10.1016/j.epsl.2011.09.010>.
15. WorldClim. *WorldClim Version 2.1 Historical Climate Data (1970-2000, 5 Arc-Minute)*. University of California, Davis, 2020, <https://www.worldclim.org/data/worldclim21.html>.

</details>

<details>
  <summary>Trewartha (Expand to view sources).</summary>

1. Trewartha, Glenn T., and Lyle H. Horn. *An Introduction to Climate*. 5th ed., McGraw-Hill, 1980, <https://search.worldcat.org/search?q=An+Introduction+to+Climate+Trewartha+Horn+1980>.
2. Patton, Clyde P. “A Note on the Classification of Dry Climates in the Köppen System.” *The California Geographer*, vol. 3, 1962, pp. 105-112, <https://hdl.handle.net/10211.2/2248>.
3. Belda, Michal, et al. “Climate Classification Revisited: From Köppen to Trewartha.” *Climate Research*, vol. 59, no. 1, 2014, pp. 1-13, <https://doi.org/10.3354/cr01204>.
4. Liu, Zhengyu, et al. “Transient Simulation of Last Deglaciation with a New Mechanism for Bølling-Allerød Warming.” *Science*, vol. 325, no. 5938, 2009, pp. 310-314, <https://doi.org/10.1126/science.1171041>.
5. Otto-Bliesner, Bette, and Nan Rosenbloom. *Simulation of the Transient Climate of the Last 21,000 Years (TraCE-21ka)*. NSF National Center for Atmospheric Research, 2021, <https://doi.org/10.5065/CXB5-TV56>.
6. Fick, Stephen E., and Robert J. Hijmans. “WorldClim 2: New 1-km Spatial Resolution Climate Surfaces for Global Land Areas.” *International Journal of Climatology*, vol. 37, no. 12, 2017, pp. 4302-4315, <https://doi.org/10.1002/joc.5086>.
7. WorldClim. *WorldClim Version 2.1 Historical Climate Data (1970-2000, 5 Arc-Minute)*. University of California, Davis, 2020, <https://www.worldclim.org/data/worldclim21.html>.
8. Harris, Ian, et al. “Version 4 of the CRU TS Monthly High-Resolution Gridded Multivariate Climate Dataset.” *Scientific Data*, vol. 7, no. 1, 2020, 109, <https://doi.org/10.1038/s41597-020-0453-3>.
9. Climatic Research Unit, University of East Anglia. *CRU TS v4.10 Gridded Time-Series Dataset (1901-2025)*. University of East Anglia, 2026, <https://crudata.uea.ac.uk/cru/data/hrg/cru_ts_4.10/>.
10. Tarasov, Lev, et al. “A Data-Calibrated Distribution of Deglacial Chronologies for the North American Ice Complex from Glaciological Modeling.” *Earth and Planetary Science Letters*, vol. 315-316, 2012, pp. 30-40, <https://doi.org/10.1016/j.epsl.2011.09.010>.
11. Briggs, Robert D., et al. “A Data-Constrained Large Ensemble Analysis of Antarctic Evolution since the Eemian.” *Quaternary Science Reviews*, vol. 103, 2014, pp. 91-115, <https://doi.org/10.1016/j.quascirev.2014.09.003>.
12. Ivanovic, Ruza F., et al. “Transient Climate Simulations of the Deglaciation 21-9 Thousand Years before Present (Version 1) - PMIP4 Core Experiment Design and Boundary Conditions.” *Geoscientific Model Development*, vol. 9, no. 7, 2016, pp. 2563-2587, <https://doi.org/10.5194/gmd-9-2563-2016>.
13. Beyer, Robert M., et al. “High-Resolution Terrestrial Climate, Bioclimate and Vegetation for the Last 120,000 Years.” *Scientific Data*, vol. 7, no. 1, 2020, 236, <https://doi.org/10.1038/s41597-020-0552-1>.
14. Beyer, Robert M., et al. *High-Resolution Terrestrial Climate, Bioclimate and Vegetation for the Last 120,000 Years (Monthly Variables v1.2.2)*. Zenodo, 2022, <https://zenodo.org/records/7388091>.
15. Chen, Mingyue, et al. “Assessing Objective Techniques for Gauge-Based Analyses of Global Daily Precipitation.” *Journal of Geophysical Research: Atmospheres*, vol. 113, no. D4, 2008, D04110, <https://doi.org/10.1029/2007JD009132>.
16. Fan, Yun, and Huug van den Dool. “A Global Monthly Land Surface Air Temperature Analysis for 1948-Present.” *Journal of Geophysical Research: Atmospheres*, vol. 113, no. D1, 2008, D01103, <https://doi.org/10.1029/2007JD008470>.
17. NOAA Physical Sciences Laboratory. *CPC Global Unified Daily Temperature and Precipitation Datasets*. NOAA PSL, 2026, <https://psl.noaa.gov/data/gridded/>.
18. NOAA Physical Sciences Laboratory. *GHCN_CAMS Gridded 2m Temperature (Land)*. NOAA PSL, 2026, <https://psl.noaa.gov/data/gridded/data.ghcncams.html>.
  
</details>

<details>
  <summary>Water Availability (Expand to view sources).</summary>

1. Barnes, Richard, et al. “An Efficient Assignment of Drainage Direction over Flat Surfaces in Raster Digital Elevation Models.” *Computers & Geosciences*, vol. 62, 2014, pp. 128-135, <https://doi.org/10.1016/j.cageo.2013.01.009>.
2. Beyer, Robert M., et al. “High-Resolution Terrestrial Climate, Bioclimate and Vegetation for the Last 120,000 Years.” *Scientific Data*, vol. 7, no. 1, 2020, 236, <https://doi.org/10.1038/s41597-020-0552-1>.
3. Beyer, Robert M., et al. *High-Resolution Terrestrial Climate, Bioclimate and Vegetation for the Last 120,000 Years (Monthly Variables v1.2.2)*. Zenodo, 2022, <https://zenodo.org/records/7388091>.
4. Briggs, Robert D., et al. “A Data-Constrained Large Ensemble Analysis of Antarctic Evolution since the Eemian.” *Quaternary Science Reviews*, vol. 103, 2014, pp. 91-115, <https://doi.org/10.1016/j.quascirev.2014.09.003>.
5. Fick, Stephen E., and Robert J. Hijmans. “WorldClim 2: New 1-km Spatial Resolution Climate Surfaces for Global Land Areas.” *International Journal of Climatology*, vol. 37, no. 12, 2017, pp. 4302-4315, <https://doi.org/10.1002/joc.5086>.
6. Global Runoff Data Centre. *WMO Basins and Sub-Basins (WMOBB)*. 3rd rev. ed., Federal Institute of Hydrology (BfG), 2020, <https://grdc.bafg.de/products/basin_layers/wmo_basins/>.
7. Ivanovic, Ruza F., et al. “Transient Climate Simulations of the Deglaciation 21-9 Thousand Years before Present (Version 1) - PMIP4 Core Experiment Design and Boundary Conditions.” *Geoscientific Model Development*, vol. 9, no. 7, 2016, pp. 2563-2587, <https://doi.org/10.5194/gmd-9-2563-2016>.
8. Klein Goldewijk, Kees. *HYDE Data for the Global Carbon Budget (2025)*. Utrecht University - Yoda, 2025, <https://doi.org/10.24416/UU01-F45D44>.
9. Lehner, Bernhard, and Günther Grill. “Global River Hydrography and Network Routing: Baseline Data and New Approaches to Study the World's Large River Systems.” *Hydrological Processes*, vol. 27, no. 15, 2013, pp. 2171-2186, <https://doi.org/10.1002/hyp.9740>.
10. Lehner, Bernhard, and Günther Grill. *HydroRIVERS v1.0*. HydroSHEDS, World Wildlife Fund, 2019, <https://www.hydrosheds.org/products/hydrorivers>.
11. Liu, Zhengyu, et al. “Transient Simulation of Last Deglaciation with a New Mechanism for Bølling-Allerød Warming.” *Science*, vol. 325, no. 5938, 2009, pp. 310-314, <https://doi.org/10.1126/science.1171041>.
12. Messager, Mathis Loïc, et al. “Estimating the Volume and Age of Water Stored in Global Lakes Using a Geo-Statistical Approach.” *Nature Communications*, vol. 7, 2016, 13603, <https://doi.org/10.1038/ncomms13603>.
13. NOAA National Centers for Environmental Information. *ETOPO 2022 30 Arc-Second Global Relief Model*. NOAA NCEI, 2022, <https://doi.org/10.25921/fd45-gt74>.
14. Nobre, A. D., et al. “Height Above the Nearest Drainage – a Hydrologically Relevant New Terrain Model.” *Journal of Hydrology*, vol. 404, no. 1-2, 2011, pp. 13-29, <https://doi.org/10.1016/j.jhydrol.2011.03.051>.
15. Otto-Bliesner, Bette, and Nan Rosenbloom. *Simulation of the Transient Climate of the Last 21,000 Years (TraCE-21ka)*. NSF National Center for Atmospheric Research, 2021, <https://doi.org/10.5065/CXB5-TV56>.
16. Reinecke, Robert, et al. *Considerable Gaps in Our Global Knowledge of Potential Groundwater Accessibility (Global Pre-Pumping Water Table Depth Dataset)*. Zenodo, 2023, <https://doi.org/10.5281/zenodo.7538160>.
17. Reinecke, Robert, et al. “Uncertainty in Model Estimates of Global Groundwater Depth.” *Environmental Research Letters*, vol. 19, no. 11, 2024, 114066, <https://doi.org/10.1088/1748-9326/ad8587>.
18. Tarasov, Lev, et al. “A Data-Calibrated Distribution of Deglacial Chronologies for the North American Ice Complex from Glaciological Modeling.” *Earth and Planetary Science Letters*, vol. 315-316, 2012, pp. 30-40, <https://doi.org/10.1016/j.epsl.2011.09.010>.
19. Thornthwaite, C. W. “An Approach toward a Rational Classification of Climate.” *Geographical Review*, vol. 38, no. 1, 1948, pp. 55-94, <https://doi.org/10.2307/210739>.
20. Willmott, Cort J., et al. “Climatology of the Terrestrial Seasonal Water Cycle.” *Journal of Climatology*, vol. 5, no. 6, 1985, pp. 589-606, <https://doi.org/10.1002/joc.3370050602>.
21. WorldClim. *WorldClim Version 2.1 Historical Climate Data (1970-2000, 5 Arc-Minute)*. University of California, Davis, 2020, <https://www.worldclim.org/data/worldclim21.html>.
22. Zhang, L., et al. “A Rational Function Approach for Estimating Mean Annual Evapotranspiration.” *Water Resources Research*, vol. 40, no. 2, 2004, W02502, <https://doi.org/10.1029/2003WR002710>.

</details>
