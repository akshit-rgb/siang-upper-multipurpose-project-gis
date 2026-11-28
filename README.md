<div align="center">

# Siang Upper Multipurpose Project (SUMP) GIS Analysis & Arunachal Pradesh Flood-Risk Audit

**Open-Data Geospatial, Multi-DEM, Hydrological, Seismic/GLOF, Agricultural, Building-Footprint & Power-Grid Analysis**

[![Python 3.13](https://img.shields.io/badge/Python-3.13-3776AB?logo=python&logoColor=white)](https://www.python.org/)
[![CRS EPSG:32646](https://img.shields.io/badge/CRS-EPSG%3A32646%20%7C%20EPSG%3A7757-0F766E)](#strict-crs--data-standards)
[![Data Sources 22](https://img.shields.io/badge/Data%20Sources-22%20Open%20Datasets-0369A1)](DATA_SOURCES.md)
[![Overture + Google Buildings](https://img.shields.io/badge/Buildings-319%2C707%20Corridor%20%7C%201.05M%20State-B45309)](outputs/tables/building_deduplication_summary.json)
[![GridSFM DC-OPF](https://img.shields.io/badge/Grid-NER%2016--Bus%20DC--OPF-7C3AED)](outputs/tables/gridsfm_sump_orders_of_effect.md)
[![Transboundary Audit](https://img.shields.io/badge/Transboundary-Medog%20vs%20SUMP-B91C1C)](outputs/tables/medog_sump_potential_hazards.md)
[![Publication Audit](https://img.shields.io/badge/Audit-Publication%20Ready-15803D)](outputs/tables/publication_model_audit.md)

[Executive Summary](#executive-summary) • [Data Sources & APIs](DATA_SOURCES.md) • [Visual Atlas](#visual-atlas) • [Analytical Figures](#analytical-figures) • [Pipeline](#pipeline-architecture) • [FAQ](#frequently-asked-questions) • [Reproduction](#reproducing-the-audit)

</div>

---

## Overview

This repository provides a transparent, reproducible geospatial and power-systems audit of the proposed **Siang Upper Multipurpose Project (SUMP)** (`11,000–11,200 MW`, `280–300 m` dam height at the Parong–Dite Dime–Ugeng pour point `28.496°N, 95.100°E`, riverbed elevation `Z₀ = 244.19 m a.s.l.`) in **Upper Siang, Arunachal Pradesh, India**, paired with a **state-wide 5-basin flood-risk screening** (`Lohit`, `Kameng`, `Subansiri`, `Siang`, `Dibang`).

In the late-November 2026 policy context, **China's upstream Medog / Yarlung Tsangpo hydropower complex** (`~60 GW` cascade & Great Bend tunnel concept ~40–50 km north of Arunachal Pradesh, broken ground July 2025, `~¥1–1.2T` / `~$137–168B` reported scale, `~5.5–7.0 BCM` regulating dam estimates vs. up to `~16 BCM` media figures; exact operating rules **`Unverified / Not Publicly Disclosed`**) exhibits active 2025–late-2026 satellite-observed site and diversion/preparatory works, whereas **India's SUMP** remains at the **pre-feasibility / preliminary survey stage** amid grassroots opposition from **Adi Baane Kebang / Adi Baane Kebang Uluk (ABKU)** and village *Kebang* councils demanding Free, Prior, and Informed Consent (FPIC) and non-destructive alternatives. Across **22 open geospatial, hydrological, hazard, agricultural, and power-grid datasets** (full endpoints and provenance in **[DATA_SOURCES.md](DATA_SOURCES.md)**), this repository benchmarks SUMP against a **Modular Run-of-the-River (RoR) Cascade (`15–30 m` head)**, a **Distributed Hybrid (`3.5 GW RoR + 1.5 GW Solar + 1 GW PHS`)**, **High Raised Embankments & Bank-Side Turbines**, **Non-Structural Flood Management & Border SAR/Radar (`Gelling, Bishing, Tuting`)**, and **Community Consent (`FPIC / ABKU–Kebang`)**.

---

## Executive Summary

| Dimension | Mega-Dam (`280 m` / `300 m` FRL) | Modular RoR (`22.5 m` mid) / Hybrid | Key Finding |
| --- | --- | --- | --- |
| **Submerged Area (`COP30`, `EPSG:32646`)** | `14,649.8 ha` / `16,218.2 ha` | `8,779.5 ha` (`-45.9%` vs. 300 m) | Top-20 m active storage is only `2.78–3.09 BCM` out of `15.16–18.26 BCM` total |
| **50-Yr Brune Storage Decay (`210–250 Mt/yr`)** | `54.9%` lost (`6.84 BCM` left) / `46.8%` lost (`9.71 BCM` left) | Low-head gates pass monsoon sediment | Nearly half of reservoir capacity silts within 50 years |
| **Exposed Population (`WorldPop 2026`, `EPSG:4326`)** | `14,099` / `14,931` (`1,282–1,357 / GW`) | `777` (`70.6 / GW`, **`-94.8%`**) | `14–19` SOI villages affected (`Yingkiong Nt`, `Simong`, `Pugging`, `Gette`, `Pekong`) |
| **Deduplicated Buildings (`Google v3 + Overture 2026`)** | `10,005` / `11,064` (`910–1,006 / GW`) | `543` (`49.4 / GW`, **`-95.1%`**) | `319,707` unique corridor footprints (`1,046,693` state-wide) with zero double-counting |
| **Roads Severed (`Overture 2026-11-18.0`)** | `192.29 km` / `216.99 km` | `24.52 km` (`-88.7%`) | `45–46` bridge/crossing nodes impacted under Mega-Dam vs. `25` under RoR |
| **Cropland Submerged (`ESA WorldCover v200`)** | `405.83 ha` / `416.90 ha` (`31.8%` of district) | `51.65 ha` (`-87.6%`) | Only `6` contiguous `>= 10 ha` arable blocks (`301.32 ha`) exist in Upper Siang (**`0.72x–0.74x` deficit**) |
| **Seismic & Upstream GLOF Hazard** | `72` M4.5+ quakes (`7` M6.0+) within `100 km` | Distributed nodes avoid single-point risk | Upstream glacial lakes grew **`+33.95%`** (`5,721` -> `7,694`; `+128.0 km²`); `94` historical GLOFs |
| **NER Grid Evacuation (Siliguri Neck)** | **`349.2%` max branch load** (`9` overloads, `N-1` fail) | **`100.0%` max load (`N-1` feasible)** | `11 GW` wet-season output is `2.68x` NER peak (`4.1 GW`) & `55x` AR peak (`0.2 GW`) |

> [!NOTE]
> **Conservative Lower-Bound Floor:** Remote biophysical totals (`WorldCover`, `Dynamic World`, `FTW`, and `Overture`/`Google` footprints) represent a conservative lower-bound floor and exclude unmapped customary *jhum* shifting cultivation, *Ayung* community fisheries, *Mithun* free-range grazing commons, and sacred *epum* groves.

---

## Primary Data Sources & Provenance

> Full API endpoints, Planetary Computer STAC collections, DuckDB S3 paths, OpenTopography COG URLs, NASA Hydrocron queries, temporal epochs, and citations are documented in **[DATA_SOURCES.md](DATA_SOURCES.md)**.

| Category | Datasets & Versions | Native Resolution / Coverage | Audit Script |
| --- | --- | --- | --- |
| **Elevation / Terrain** | `Copernicus GLO-30 (v2022)`, `ALOS AW3D30` (Planetary Computer), `GEDTM30` Bare-Earth DTM (`v1.2`, OpenTopography) | 30 m (`EPSG:32646` / `EPSG:7757`) | [`mod1_dem_volume_brune.py`](scripts/mod1_dem_volume_brune.py) |
| **Population & Census** | `WorldPop 2026 Constrained (R2025A)`, `Survey of India (SOI) 2011` Village Boundaries (`5,803` polygons) | 100 m (`EPSG:4326`) & Vector SHP | [`mod2_exposure_comparison.py`](scripts/mod2_exposure_comparison.py) |
| **Buildings & Roads** | `Google Open Buildings v3` (`conf >= 0.75`), `Overture Maps 2026-11-18.0` Buildings & Transportation (`DuckDB S3`) | `319,707` corridor / `1,046,693` Arunachal | [`deduplicate_buildings.py`](scripts/deduplicate_buildings.py), [`fetch_arunachal_buildings.py`](scripts/fetch_arunachal_buildings.py) |
| **Hydrology & Flood** | `HydroRIVERS v10`, `WhiteboxTools HAND`, `JRC Global Surface Water v1.4`, `NASA SWOT RiverSP (Hydrocron)`, `IMD Rainfall (2020–2025)` | 30 m / 90 m / 0.25° / `297` SWOT obs | [`mod3_flood_hydrology.py`](scripts/mod3_flood_hydrology.py) |
| **Protected Areas** | `PM GatiShakti / MoEFCC` Wildlife Sanctuaries (`D'Ering WLS = 20,231.8 ha`) + `Sentinel-2 Dry NDWI` | 30 m + Vector GPKG | [`fetch_missing_all.py`](scripts/fetch_missing_all.py), [`mod3_flood_hydrology.py`](scripts/mod3_flood_hydrology.py) |
| **Seismic & GLOF** | `GEM Global Active Faults`, `USGS ComCat M4.5+ (1900–2026)`, `HMA Glacial Lakes (2016–2024)`, `HMAGLOFDB v4.0` | `16,195` faults / `367` quakes / `94` GLOFs | [`mod4_seismic_glof_resettlement.py`](scripts/mod4_seismic_glof_resettlement.py) |
| **Agriculture & Nightlights** | `ESA WorldCover v200 (2021)`, `Dynamic World (2025–2026)`, `Fields of The World (FTW 2024 India)`, `VIIRS NTL (2025–2026)` | 10 m / 30 m / GeoParquet / 500 m | [`mod6_ftw_cultivation_loss.py`](scripts/mod6_ftw_cultivation_loss.py) |
| **Power Grid (`GridSFM`)** | `microsoft/GridSFM` `.pyg.json` schema + 16-bus NER `DC-OPF` anchored to `NER 4.1 GW`, `Assam 2.73 GW`, `AR 0.20 GW` | 16-bus EHV (`400 kV` / Siliguri neck) | [`gridsfm_ner_sump_analysis.py`](scripts/gridsfm_ner_sump_analysis.py) |

---

## Visual Atlas

All cartographic outputs are rendered at **300 DPI** with multi-directional hillshading, metric scalebars, north arrows, and Arunachal Pradesh / NE India locator insets. To prevent callout swaps from legacy duplicate filename prefixes (`chart4_*` and `map5_*`), all primary figures are indexed sequentially as **`Fig. 1`–`Fig. 14`** (plus **`Fig. S1`–`Fig. S8`** for individual solution and China tier maps):

<details>
<summary><strong>Manuscript Figure Registry (<code>Fig. 1</code>–<code>Fig. 14</code> &amp; <code>Fig. S1</code>–<code>Fig. S8</code> — Disambiguating <code>chart4_*</code> &amp; <code>map5_*</code>)</strong></summary>

| Manuscript ID | Output File | Scope & Notes |
| --- | --- | --- |
| **Fig. 1** | `outputs/maps/map1_mega_vs_modular.png` | Upper Siang Mega-Dam (`280/300 m`) vs. Modular RoR (`22.5 m`) submergence |
| **Fig. 2** | `outputs/maps/map2_arunachal_5basin_flood.png` | Arunachal Pradesh 5-basin `HAND <= 5 m / 10 m` flood screening |
| **Fig. 3** | `outputs/maps/map3_transboundary_hazards.png` | Seismic Zone V, `GEM` faults, `HMA` glacial lakes & `HMAGLOFDB` |
| **Fig. 4** | `outputs/maps/map4_resettlement_suitability.png` | Upper Siang `>= 10 ha` arable resettlement suitability (`0.72x–0.74x` deficit) |
| **Fig. 5** | `outputs/maps/map5_ftw_and_cultivation_loss.png` | *Legacy `map5_` #1:* `FTW 2024` + `WorldCover`/`Dynamic World` cultivation loss |
| **Fig. 6** | `outputs/maps/map5_transboundary_siang_impact.png` | *Legacy `map5_` #2:* Transboundary Medog–Gelling–Siang–D'Ering corridor |
| **Fig. 7** | `outputs/maps/map10_medog_sump_surge_drought_solutions.png` | Medog–SUMP surge/drought risk, gorge slope limits & border SAR nodes |
| **Fig. 8** | `outputs/charts/chart1_volume_and_brune.png` | `COP30` Elevation–Area–Volume curve & 50-yr Brune decay |
| **Fig. 9** | `outputs/charts/chart2_exposure_per_1000mw.png` | Normalized exposure per `1,000 MW` (Mega-Dam vs. Modular RoR) |
| **Fig. 10** | `outputs/charts/chart3_hydrology_rainfall_swot.png` | `IMD 2020–2025` monsoon peaks & `NASA SWOT` WSE observations |
| **Fig. 11** | `outputs/charts/chart4_cultivation_and_ftw_loss.png` | *Legacy `chart4_` #1:* District & 5-basin cropland loss (`WorldCover`/`DW`/`FTW`) |
| **Fig. 12** | `outputs/charts/chart4_gridsfm_sump_effects.png` | *Legacy `chart4_` #2:* `GridSFM` NER demand anchors & 16-bus DC-OPF loading |
| **Fig. 13** | `outputs/charts/chart6_china_medog_siang_impact.png` | Longitudinal profile, surge cushion days, district HAND & 3-option policy matrix |
| **Fig. 14** | `outputs/charts/chart10_potential_vs_hazards_solutions.png` | Water Bomb vs. Artificial Drought dilution, contested shield & 5-solution matrix |
| **Fig. S1–S5** | `outputs/maps/map_sol0_*.png` .. `map_sol4_*.png` | Individual 300-DPI maps for Solutions 0–4 (`mod10`) |
| **Fig. S6–S8** | `outputs/maps/map_china_tier1_*.png` .. `tier3_*.png` | Individual 300-DPI maps for China Medog Tiers 1–3 (`mod10`) |

</details>

### Fig. 1 — Upper Siang Submergence: Mega-Dam (`280 m / 300 m`) vs. Modular RoR (`15–30 m`)
![Fig. 1: Mega-Dam vs Modular RoR Submergence](outputs/maps/map1_mega_vs_modular.png)

### Fig. 2 — Arunachal Pradesh 5-Basin HAND (`<= 5 m` & `<= 10 m`) Flood-Risk Screening
![Fig. 2: Arunachal Pradesh 5-Basin Flood Risk](outputs/maps/map2_arunachal_5basin_flood.png)

<details>
<summary><strong>View Figs. 3–7 (Seismic/GLOF, Resettlement, Cultivation Loss, Transboundary Corridor &amp; Medog–SUMP Solutions)</strong></summary>

#### Fig. 3 — Transboundary Seismic Zone V, Active Faults & Upstream Glacial Lake / GLOF Hazards
![Fig. 3: Transboundary Hazards](outputs/maps/map3_transboundary_hazards.png)

#### Fig. 4 — Upper Siang Land-for-Land Arable Resettlement Suitability (`>= 10 ha` Contiguous Blocks)
![Fig. 4: Resettlement Suitability](outputs/maps/map4_resettlement_suitability.png)

#### Fig. 5 — FTW 2024 India & Multi-Epoch Cultivation Cover Loss (`map5_ftw_and_cultivation_loss.png`)
![Fig. 5: FTW & Cultivation Loss](outputs/maps/map5_ftw_and_cultivation_loss.png)

#### Fig. 6 — Transboundary Yarlung Tsangpo / Medog to Siang Corridor (`map5_transboundary_siang_impact.png`)
![Fig. 6: Transboundary Siang Impact](outputs/maps/map5_transboundary_siang_impact.png)

#### Fig. 7 — Medog–SUMP Surge/Drought Hazards, Gorge Limits & Border SAR Nodes (`map10_medog_sump_surge_drought_solutions.png`)
![Fig. 7: Medog-SUMP Hazards & Solutions](outputs/maps/map10_medog_sump_surge_drought_solutions.png)

</details>

<details>
<summary><strong>View Supplementary Maps <code>Fig. S1</code>–<code>Fig. S8</code> (<code>map_sol0</code>–<code>map_sol4</code> &amp; <code>map_china_tier1</code>–<code>tier3</code>)</strong></summary>

- **Fig. S1 (`map_sol0_sump_megadam.png`) — Solution 0: SUMP Mega-Dam (`280–300 m`, `11 GW`, `~9.2 BCM`):** ![Fig. S1](outputs/maps/map_sol0_sump_megadam.png)
- **Fig. S2 (`map_sol1_modular_ror_cascade.png`) — Solution 1: Smaller / Modular RoR Cascade (44-project cumulative, muck & `<25 MW` EIA gaps):** ![Fig. S2](outputs/maps/map_sol1_modular_ror_cascade.png)
- **Fig. S3 (`map_sol2_embankments_bank_turbines.png`) — Solution 2: High Raised Embankments & Bank-Side Turbines (`Pasighat–Geku–Tuting–Gelling` slope/fault limits):** ![Fig. S3](outputs/maps/map_sol2_embankments_bank_turbines.png)
- **Fig. S4 (`map_sol3_nonstructural_radar_diplomacy.png`) — Solution 3: Non-Structural Flood Mgmt, Border SAR/Radar (`Gelling, Bishing, Tuting`) & TEIA Diplomacy:** ![Fig. S4](outputs/maps/map_sol3_nonstructural_radar_diplomacy.png)
- **Fig. S5 (`map_sol4_fpic_kebang_resettlement.png`) — Solution 4: Community Consent (`FPIC / ABKU–Kebang`) & Land-for-Land Resettlement (`>= 10 ha` blocks):** ![Fig. S5](outputs/maps/map_sol4_fpic_kebang_resettlement.png)
- **Fig. S6 (`map_china_tier1_phased_cascade.png`) — China Tier 1: Phased / Partial Medog Cascade (`~20–30 GW`, `~3.0 BCM`):** ![Fig. S6](outputs/maps/map_china_tier1_phased_cascade.png)
- **Fig. S7 (`map_china_tier2_baseline_medog.png`) — China Tier 2: Baseline `~60 GW` Medog Complex (`Jul 2025`, `~5.5–7.0 BCM`):** ![Fig. S7](outputs/maps/map_china_tier2_baseline_medog.png)
- **Fig. S8 (`map_china_tier3_high_surge_stress.png`) — China Tier 3: High-Surge (`~16.0 BCM`) & Compound Syntaxis GLOF/Landslide Stress (`Yigong 2000`, `Sedongpu '17–'21`):** ![Fig. S8](outputs/maps/map_china_tier3_high_surge_stress.png)

</details>

---

## Analytical Figures

### Fig. 8 — Reservoir Elevation–Volume Curve & 50-Year Brune Sedimentation Decay
![Fig. 8: E-A-V Curve and Brune Sedimentation Decay](outputs/charts/chart1_volume_and_brune.png)

### Fig. 12 — NER Power Grid & SUMP Evacuation Stress Screening (`chart4_gridsfm_sump_effects.png`)
![Fig. 12: GridSFM NER Power Grid and SUMP Effects](outputs/charts/chart4_gridsfm_sump_effects.png)

<details>
<summary><strong>View Figs. 9–11, 13 &amp; 14 (Exposure per 1,000 MW, IMD/SWOT Hydrology, Cultivation Loss, Medog Impact &amp; 5 Solutions)</strong></summary>

#### Fig. 9 — Normalized Exposure per `1,000 MW` (Mega-Dam vs. Modular RoR)
![Fig. 9: Exposure per 1000 MW](outputs/charts/chart2_exposure_per_1000mw.png)

#### Fig. 10 — IMD Siang Monsoon Rainfall (`2020–2025`) & NASA SWOT Water Surface Elevation (`WSE`)
![Fig. 10: Hydrology, Rainfall & SWOT](outputs/charts/chart3_hydrology_rainfall_swot.png)

#### Fig. 11 — Cultivation Cover Loss & FTW 2024 Coverage Comparison (`chart4_cultivation_and_ftw_loss.png`)
![Fig. 11: Cultivation & FTW Loss](outputs/charts/chart4_cultivation_and_ftw_loss.png)

#### Fig. 13 — China Medog Complex & Potential Arunachal / Siang Impacts (`chart6_china_medog_siang_impact.png`)
![Fig. 13: China Medog Siang Impact](outputs/charts/chart6_china_medog_siang_impact.png)

#### Fig. 14 — Medog vs. SUMP: Water Bomb, Artificial Drought, Contested Shield & 5 Solutions (`chart10_potential_vs_hazards_solutions.png`)
![Fig. 14: Potential vs Hazards & Solutions](outputs/charts/chart10_potential_vs_hazards_solutions.png)

</details>

---

## Pipeline Architecture

```mermaid
flowchart LR
    A["Data Audit & Acquisition<br/>step0_audit.py · step0b_fetch_missing.py<br/>fetch_missing_all.py · fetch_arunachal_buildings.py"] --> B["Building Deduplication<br/>deduplicate_buildings.py<br/>Google v3 + Overture 2026"]
    B --> C1["Mod 1: DEM, E-A-V & Brune<br/>mod1_dem_volume_brune.py"]
    B --> C2["Mod 2: Exposure Comparison<br/>mod2_exposure_comparison.py"]
    B --> C3["Mod 3: 5-Basin HAND & SWOT<br/>mod3_flood_hydrology.py"]
    B --> C4["Mod 4: Seismic, GLOF & Land<br/>mod4_seismic_glof_resettlement.py"]
    C1 & C2 & C3 & C4 --> C5["Mod 5: 300-DPI Maps & Charts<br/>mod5_maps_charts_latex.py"]
    C1 & C2 & C3 --> C6["Mod 6: FTW 2024 & Cropland<br/>mod6_ftw_cultivation_loss.py"]
    C1 & C2 & C4 & C6 --> C7["Mod 7: GridSFM NER DC-OPF<br/>gridsfm_ner_sump_analysis.py"]
    C5 & C6 & C7 --> C9["Mod 9–11: Medog–SUMP Hazards, Tier Maps & Pub Audit<br/>mod_china_medog_siang_impact.py<br/>mod9_medog_sump_potential_hazards_gis.py<br/>mod10_separate_solution_and_china_size_maps.py<br/>mod11_publication_model_audit.py"]
    C9 --> D["Outputs<br/>outputs/maps · outputs/charts · outputs/tables<br/>export_latex_tables.py · render_latex_to_png.py"]
```

---

## Detailed Findings by Module

### 1. Multi-DEM Validation & Reservoir Sedimentation (`mod1_dem_volume_brune.py`)
- **Pour point:** `28.496°N, 95.100°E` (`Z₀ = 244.19 m a.s.l.`), mean annual inflow `I = 115.27 BCM/yr`.
- **Multi-DEM cross-check:** `COP30` vs. `AW3D30` RMSE = `106.99 m` (MAE `16.37 m`); valley canopy offset (`COP30` minus bare-earth `GEDTM30`) = `+12.15 m` mean (`+21.14 m` p90).
- **Storage (`COP30`, `±5 m` sensitivity):**
  - **280 m Dam (`FRL 524.2 m`):** `14,649.8 ha`, `15.16 BCM` total (`14.44–15.91 BCM`), `2.78 BCM` active top-20 m. By Year 50 (`210–250 Mt/yr` sediment), total storage decays **`54.9%`** to `6.84 BCM` (`1.25 BCM` active).
  - **300 m Dam (`FRL 544.2 m`):** `16,218.2 ha`, `18.26 BCM` total (`17.46–19.08 BCM`), `3.09 BCM` active top-20 m. By Year 50, total storage decays **`46.8%`** to `9.71 BCM` (`1.65 BCM` active).

### 2. Building-Footprint Deduplication & Scenario Exposure (`deduplicate_buildings.py`, `mod2_exposure_comparison.py`)
- **Corridor footprint merge:** `263,500` `Google Open Buildings v3` (`confidence >= 0.75`) + `178,420` `Overture Maps (2026-11-18.0)` -> `122,213` overlapping Overture structures removed, `56,207` non-overlapping added = **`319,707` unique corridor buildings** (`2,955.52 ha` footprint; `1,046,693` buildings state-wide across Arunachal Pradesh).
- **Normalized impact per `1,000 MW`:** Mega-Dam (`280–300 m`) impacts `1,281.7–1,357.4` WorldPop residents, `909.5–1,005.8` unique buildings, `36.89–37.90 ha` cropland, and `17.48–19.73 km` of roads per GW — roughly **18x–20x higher** per GW than the Modular RoR (`22.5 m` mid) cascade (`70.6` residents, `49.4` buildings, `4.70 ha` cropland, `2.23 km` roads per GW).

### 3. Arunachal Pradesh 5-Basin Flood Screening & D'Ering WLS (`mod3_flood_hydrology.py`)

| Basin | Area (`km²`) | `HAND <= 5 m` (`km²`) | `HAND <= 5 m` (`%`) | `HAND <= 10 m` (`km²`) | `WorldPop <= 5 m` | `SOI Pop <= 5 m` | `Buildings <= 5 m` | `JRC Water` (`km²`) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **Lohit** | 16,478.7 | 791.49 | 4.80% | 1,266.86 | 99,406 | 64,644 | 52,023 | 229.59 |
| **Kameng** | 15,680.9 | 279.04 | 1.78% | 328.25 | 49,799 | 46,842 | 23,438 | 45.83 |
| **Subansiri** | 20,864.7 | 473.56 | 2.27% | 540.66 | 70,154 | 34,149 | 45,963 | 54.61 |
| **Siang** | 16,558.5 | 556.55 | 3.36% | 807.79 | 39,802 | 28,374 | 24,497 | 250.25 |
| **Dibang** | 12,501.5 | 314.60 | 2.52% | 431.65 | 4,641 | 2,993 | 2,303 | 174.55 |

- **D'Ering Wildlife Sanctuary (`GatiShakti WLS`, `20,231.8 ha`):** Dry-season `Sentinel-2 NDWI` identifies `11,369.4 ha` of exposed *chapori* sandbars and `2,452.1 ha` of dry-season water channels directly downstream of the Siang gorge.
- **IMD Siang Monsoon Peaks (`2020–2025`, `n = 6 yr`):** Mean 1-day max = `70.0 mm` (`94.4 mm` basin max; `236.8 mm` grid-cell max); Mean 3-day max = `160.4 mm` (`238.6 mm` max).
- **NASA SWOT RiverSP:** `297` valid water-surface elevation observations ingested across `9` river reaches (`2023–2026`).

### 4. Seismic Zone V, Upstream GLOFs & Resettlement (`mod4_seismic_glof_resettlement.py`)
- **Seismicity (`USGS ComCat`):** `15` M4.5+ earthquakes within `50 km` (`13` shallow `< 35 km`, max `M6.14`) and `72` M4.5+ within `100 km` (`65` shallow, **`7` events >= M6.0**, max `M6.35`).
- **Upstream Glacial Lake Expansion (`HMA`):** Upstream of Gelling, glacial lakes grew from `5,721` lakes (`376.98 km²`) in `2016–2017` to `7,694` lakes (`504.98 km²`) in `2022–2024` — an expansion of **`+128.00 km²` (`+33.95%`)**, with `94` recorded historical GLOF events (`1931–2025`, `427` recorded lives) in `HMAGLOFDB v4.0`.
- **Resettlement Land Deficit:** Screening Upper Siang District (`670,219.2 ha`) yields only `6` contiguous arable blocks `>= 10 ha` totaling **`301.32 ha`** against `405.83–416.90 ha` of submerged cropland — a **`0.74x` (`280 m`) to `0.72x` (`300 m`)** land-for-land replacement deficit.

### 5. Cultivation Cover Loss (`mod6_ftw_cultivation_loss.py`)
- Upper Siang District baseline cropland: `1,310.51 ha` (`WorldCover 2021`) / `796.68 ha` (`Dynamic World 2025–2026`).
- Mega-Dam (`300 m FRL`) submerges **`416.90 ha`** (`31.81%` of district `WorldCover` cropland) and `12,801.29 ha` of forest vs. **`51.65 ha`** (`3.94%`) cropland and `5,326.43 ha` forest under Modular RoR (`22.5 m`).
- `FTW 2024 India` contains `10,013` national chips (`20` in Arunachal Pradesh; `0` chips inside the steep Siang gorge, motivating wall-to-wall `WorldCover` + `Dynamic World` coverage).

### 6. NER Power Grid & Evacuation Feasibility (`gridsfm_ner_sump_analysis.py`)
- **Transparency Note:** `GridSFM-Open` neural surrogates require `>= 500` buses and Himalayan topology fine-tuning; therefore, this audit uses a deterministic `scipy.optimize.linprog` **16-bus EHV DC-OPF fallback** (`outputs/tables/ner_sump_base.pyg.json`) anchored to public NER demand benchmarks (`~4.10 GW` NER peak, `~2.73 GW` Assam, `~0.20 GW` Arunachal, `<1 GW` NER solar).
- **1st-Order Overload:** `11,000 MW` wet-monsoon injection (`2.68x` NER peak) forces `12,400 MW` toward the Siliguri neck, producing **`349.2%` max corridor loading** across `9` overloaded branches and failing `N-1` contingency screening without dedicated multi-GW `±800 kV` HVDC links.
- **2nd/3rd-Order Advantage of Modular/Hybrid:** A `4.4 GW` Modular RoR Cascade or `3.5 GW RoR + 1.5 GW Solar + 1.0 GW PHS` hybrid maintains **`100.0%` thermal & `N-1` feasibility** with staged `400 kV` reinforcement, offsets dry-winter lean hydro (`~28% PLF`), and avoids single-point `11 GW` seismic/GLOF outage concentration.

### 7. Medog–SUMP Transboundary Hazards, Contested Shield & 5-Solution Matrix (`mod9_medog_sump_potential_hazards_gis.py`, `mod10_separate_solution_and_china_size_maps.py`, `mod11_publication_model_audit.py`)
- **Stage Asymmetry & Unknowns (Late-November 2026 Context):** China's Medog complex (`Jul 2025` groundbreaking; `~60 GW`; `~¥1–1.2T` / `~$137–168B`; regulating storage estimates `~5.5–7.0 BCM`, media up to `~16.0 BCM`) shows active 2025–late-2026 satellite-observed site and diversion/preparatory works, yet its DPR, reservoir volume, rule curves, sediment flushing schedule, and real-time telemetry remain **`Unverified / Not Publicly Disclosed`**. By contrast, India's proposed SUMP (`~11,000–11,200 MW`, `~280–300 m`, `~9.2 BCM` live) remains at the **pre-feasibility / survey stage** amid sustained protests and demands by **Adi Baane Kebang / Adi Baane Kebang Uluk (ABKU)** and village *Kebang* councils opposing unconsented drilling/surveys without FPIC.
- **Upper Siang / Arunachal vs. Assam Hydrological Dilution Gradient (`HydroRIVERS v10`):** Yarlung inflow at Gelling (`2,879.0 m³/s`, `90.85 BCM/yr`) accounts for **100%** at the border, dropping to **79.3%** at SUMP (`3,631.4 m³/s`), **57.9%** at Pasighat (`4,975.1 m³/s`), **34.2%** at Sadiya Confluence (`8,424.3 m³/s` after Dibang `1,282.1 m³/s` + Lohit `1,434.6 m³/s`), and **15.3%** at Guwahati/Pandu (`18,850.4 m³/s` after Subansiri `2,090.5 m³/s` & Kameng `621.3 m³/s`). This creates a sharp **Assam–Arunachal policy asymmetry**: Upper Siang/Arunachal bears 100% of direct reservoir displacement (`14,099–14,931` WorldPop, `0.72x–0.74x` arable deficit) and acute lean-season cuts (`-39.6%` to `-59.5%` at SUMP under `-50%` to `-75%` upstream withholding), while downstream Assam sees stronger tributary dilution during lean flows (`-7.6%` to `-11.5%` at Guwahati) yet remains vulnerable to flood-season spillway amplification if SUMP is held full (`0.0 days` cushion).
- **Contested "Water Bomb" Shield & 5 Solutions:** SUMP's `2.78–3.09 BCM` top-20 m active cushion drops to **`0.0 days`** if kept full for `11 GW` generation and decays `46.8%–54.9%` by Year 50; a `50%` release from a `7.0 BCM` tier (`3.50 BCM`) or `16.0 BCM` breach (`16.00 BCM`) exceeds the active cushion (`113.1%–517.1%`). Full matrices across all 5 solution pathways—`(a)` SUMP Mega-Dam, `(b)` Modular RoR / Distributed (`44`-project `513.8 km` river + `1,630 lakh m³` muck + `<25 MW` EIA gap), `(c)` Embankments & Bank-Side Turbines (`59.2%` slopes `>25°` & `40.96 km` `GEM` faults `<=10 km` in `Geku–Gelling`), `(d)` Non-Structural + Border SAR (`Gelling, Bishing, Tuting`) & TEIA Diplomacy, and `(e)` `FPIC / ABKU–Kebang` Consent—plus the publication sensitivity audit (`slope 10°/15°/20°` × `5/10 ha` resettlement sensitivity, SWOT reach-scatter filtering, and Brune `1.20` vs `1.25 t/m³` cross-check) are documented in **[outputs/tables/medog_sump_potential_hazards.md](outputs/tables/medog_sump_potential_hazards.md)**, **[outputs/tables/separate_solutions_and_china_tiers.md](outputs/tables/separate_solutions_and_china_tiers.md)**, and **[outputs/tables/publication_model_audit.md](outputs/tables/publication_model_audit.md)**.

---

## Strict CRS & Data Standards

- **`EPSG:7757`** (*WGS 84 / Arunachal Pradesh*): State-wide metric computations (`HAND` 5-basin delineation, flood area, `SOI` census overlays).
- **`EPSG:32646`** (*WGS 84 / UTM Zone 46N*): Upper Siang reservoir volume, multi-DEM validation, resettlement suitability, and cropland/forest area math.
- **Native `EPSG:4326`** (`float64`, `-99999` masked): Constrained `WorldPop 2026` population sums to avoid resampling distortion.

---

## Frequently Asked Questions

**What DEM and elevation data sources are used for the Upper Siang reservoir volume?**  
The primary Elevation–Area–Volume (`E-A-V`) curve uses **Copernicus GLO-30 (`COP30`, 30 m)** anchored at `28.496°N, 95.100°E` (`Z₀ = 244.19 m a.s.l.`), cross-validated against **JAXA ALOS `AW3D30` DSM** (`RMSE = 106.99 m`, Planetary Computer STAC) and **OpenTopography `GEDTM30` Bare-Earth DTM** (`+12.15 m` mean valley canopy offset). See [DATA_SOURCES.md](DATA_SOURCES.md#1-digital-elevation-models-dem--dsm--dtm).

**How are building footprints counted without double-counting Google and Overture Maps?**  
`deduplicate_buildings.py` and `fetch_arunachal_buildings.py` merge **Google Open Buildings v3** (`confidence >= 0.75`) with **Overture Maps (`2026-11-18.0`)** in metric `EPSG:32646`, removing Overture footprints that overlap Google footprints by `>= 10%` of `min(area)` or share centroid containment. This yields `319,707` unique structures in the Siang corridor and `1,046,693` across Arunachal Pradesh.

**Which datasets are used for Arunachal Pradesh flood, GLOF, and agricultural impact analysis?**  
Flood screening combines **HydroRIVERS v10**, **WhiteboxTools HAND**, **JRC Global Surface Water v1.4**, **NASA SWOT RiverSP (Hydrocron)**, **IMD 0.25° rainfall (`2020–2025`)**, and **PM GatiShakti / Sentinel-2 NDWI** (`D'Ering WLS`). Hazard and cropland audits use **GEM Active Faults**, **USGS ComCat (`M4.5+`)**, **HMA Glacial Lakes (`2016–2024`)**, **HMAGLOFDB v4.0**, **ESA WorldCover v200**, **Dynamic World (`2025–2026`)**, and **Fields of The World (`FTW 2024 India`)**.

---

## Repository Structure

```text
siang-upper-multipurpose-project-gis/
├── README.md                         # Overview, visual atlas, figure registry, findings & FAQ
├── DATA_SOURCES.md                   # Complete 22-dataset provenance, APIs & endpoints
├── CITATION.cff                      # Citation metadata (GitHub Cite widget)
├── codemeta.json                     # JSON-LD / Schema.org software & dataset metadata
├── requirements.txt                  # Tested Python 3.13 geospatial & optimization dependencies
├── .gitignore                        # Excludes ~5.7 GB raw rasters, GPKGs, ZIPs & external clones
├── scripts/
│   ├── sump_common.py                # Shared CRS, bboxes, pour point & dataset discovery
│   ├── step0_audit.py                # Workspace audit & VRT rebuild
│   ├── step0b_fetch_missing.py       # Corridor Google/Overture & SWOT Hydrocron fetchers
│   ├── fetch_missing_all.py          # Planetary Computer, OpenTopo, JRC GSW, GatiShakti & SWOT
│   ├── fetch_arunachal_buildings.py  # State-wide Overture + Google Open Buildings ingestion
│   ├── deduplicate_buildings.py      # Spatial IoU/containment deduplication (v3 + Overture)
│   ├── mod1_dem_volume_brune.py      # Multi-DEM E-A-V curves & 50-yr Brune decay
│   ├── mod2_exposure_comparison.py   # Mega-Dam vs. Modular RoR exposure accounting
│   ├── mod3_flood_hydrology.py       # 5-basin HAND, D'Ering WLS, IMD & SWOT WSE
│   ├── mod4_seismic_glof_resettlement.py # GEM faults, USGS quakes, HMA GLOFs & arable blocks
│   ├── mod5_maps_charts_latex.py     # 300-DPI Cartopy maps, charts & master tables
│   ├── mod6_ftw_cultivation_loss.py  # FTW 2024 + WorldCover/Dynamic World cropland loss
│   ├── gridsfm_ner_sump_analysis.py  # 16-bus NER DC-OPF & multi-order impact matrix
│   ├── mod_china_medog_siang_impact.py # Transboundary Medog -> Siang baseline impact
│   ├── mod9_medog_sump_potential_hazards_gis.py # Water Bomb / Drought, Contested Shield & 5 Solutions
│   ├── mod10_separate_solution_and_china_size_maps.py # 8 separate Solution & China Tier maps
│   ├── mod11_publication_model_audit.py # Model accuracy, sensitivity & instructor readiness audit
│   ├── export_latex_tables.py        # Publication LaTeX table exporter (tab1–tab8)
│   ├── render_latex_to_png.py        # LaTeX/table rendering to 300-DPI PNG
│   ├── run_all_modules.py            # Sequential runner for Modules 1–5
│   └── run_full_audit_pipeline.py    # End-to-end orchestrator
└── outputs/
    ├── maps/                         # Fig. 1–7 (map1–10) & Fig. S1–S8 (map_sol0–4, map_china_tier1–3)
    ├── charts/                       # Fig. 8–14 (chart1–10, 300-DPI PNGs)
    └── tables/                       # CSVs, JSON summaries, .tex/.png tables & .md reports
```

---

## Reproducing the Audit

> **Large Geospatial Files:** Raw/derived rasters and GeoPackages (`data_active/`, `_archive_zips/`, `_external_repos/`, `*.tif`, `*.nc`, `*.gpkg`, `*.shp`, `*.gdb`, `*.parquet`) are excluded via [.gitignore](.gitignore). All analytical outputs (`outputs/maps/`, `outputs/charts/`, `outputs/tables/`) are committed directly for inspection.

### 1. Environment Setup
```bash
pip install -r requirements.txt
```

### 2. Fetch Open Datasets & Deduplicate Buildings
Place local `Copernicus GLO-30`, `HydroRIVERS v10`, `SOI` village boundaries, and `IMD` NetCDF inputs inside `data_active/`, then run:
```bash
python scripts/step0_audit.py
python scripts/fetch_missing_all.py
python scripts/fetch_arunachal_buildings.py
python scripts/deduplicate_buildings.py
```

### 3. Run Analysis Modules
```bash
python scripts/run_all_modules.py
python scripts/mod6_ftw_cultivation_loss.py
python scripts/gridsfm_ner_sump_analysis.py
python scripts/mod_china_medog_siang_impact.py
python scripts/mod9_medog_sump_potential_hazards_gis.py
python scripts/mod10_separate_solution_and_china_size_maps.py
python scripts/mod11_publication_model_audit.py
python scripts/export_latex_tables.py
python scripts/render_latex_to_png.py
```

Or run the orchestrated end-to-end pipeline:
```bash
python scripts/run_full_audit_pipeline.py
```

---

## Output Reports & Tables

- **Data Sources & Endpoints:** [DATA_SOURCES.md](DATA_SOURCES.md)
- **Master Policy Audit Tables:** [outputs/tables/master_summary_tables.md](outputs/tables/master_summary_tables.md)
- **GridSFM NER Power-Grid Multi-Order Matrix:** [outputs/tables/gridsfm_sump_orders_of_effect.md](outputs/tables/gridsfm_sump_orders_of_effect.md)
- **Medog–SUMP Potential, Hazards & 5-Solution Report:** [outputs/tables/medog_sump_potential_hazards.md](outputs/tables/medog_sump_potential_hazards.md)
- **Separate Solutions & China Tier Maps Summary:** [outputs/tables/separate_solutions_and_china_tiers.md](outputs/tables/separate_solutions_and_china_tiers.md)
- **Publication Model Accuracy, Sensitivity & Reviewer Audit:** [outputs/tables/publication_model_audit.md](outputs/tables/publication_model_audit.md)
- **Combined LaTeX Tables:** [outputs/tables/all_tables_combined.tex](outputs/tables/all_tables_combined.tex)
- **Rendered 300-DPI Table PNGs:** `outputs/tables/tab1_dem_validation_brune.png` through `outputs/tables/tab8_gridsfm_sump_orders_of_effect.png`
