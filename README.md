<div align="center">

# Siang Upper Multipurpose Project (SUMP) & Arunachal Pradesh Flood-Risk GIS Audit

**Reproducible Multi-DEM, Hydrological, Seismic/GLOF, Agricultural, Building-Footprint & Power-Grid Policy Audit**

[![Python 3.13](https://img.shields.io/badge/Python-3.13-3776AB?logo=python&logoColor=white)](https://www.python.org/)
[![CRS EPSG:32646](https://img.shields.io/badge/CRS-EPSG%3A32646%20%7C%20EPSG%3A7757-0F766E)](#strict-crs--data-standards)
[![Copernicus GLO-30](https://img.shields.io/badge/DEM-COP30%20%7C%20AW3D30%20%7C%20GEDTM30-1D4ED8)](#dataset-inventory--temporal-epochs)
[![Overture + Google Buildings](https://img.shields.io/badge/Buildings-319%2C707%20Corridor%20%7C%201.05M%20State-B45309)](#building-footprint-deduplication)
[![GridSFM DC-OPF](https://img.shields.io/badge/Grid-NER%2016--Bus%20DC--OPF-7C3AED)](#6-ner-power-grid--evacuation-feasibility)

[Key Findings](#executive-summary) • [Cartography](#visual-atlas) • [Analytical Figures](#analytical-figures) • [Pipeline Architecture](#pipeline-architecture) • [Tables & Reports](outputs/tables/master_summary_tables.md) • [Reproduction](#reproducing-the-audit)

</div>

---

## Overview

This repository contains an independent, end-to-end geospatial and power-systems audit of the proposed **Siang Upper Multipurpose Project (SUMP)** (`11,000–11,200 MW`, `280–300 m` dam height at the Parong–Dite Dime–Ugeng pour point `28.496°N, 95.100°E`, riverbed elevation `Z₀ = 244.19 m a.s.l.`) alongside a **state-wide 5-basin flood-risk screening** across **Arunachal Pradesh** (`Lohit`, `Kameng`, `Subansiri`, `Siang`, and `Dibang`).

The audit evaluates a single **Mega-Dam (`280 m` / `300 m` FRL)** against a **Modular Run-of-the-River (RoR) Cascade (`15–30 m` head)** and **Distributed Hybrid (`3.5 GW RoR + 1.5 GW Solar + 1 GW PHS`)** alternative across seven analytical dimensions:

1. **Reservoir Storage & Sedimentation:** Multi-DEM cross-validation (`COP30`, `AW3D30`, `GEDTM30`), hydrologically connected Elevation–Area–Volume (`E-A-V`) curves, top-20 m active drawdown, and 50-year Brune sedimentation decay.
2. **Human & Infrastructure Exposure:** Submergence accounting across `WorldPop 2026`, Survey of India (`SOI`) census villages, deduplicated `Google Open Buildings v3` + `Overture Maps 2026-11-18.0` structures, `Overture` roads/bridges, and `VIIRS` nighttime lights, normalized per `1,000 MW`.
3. **5-Basin HAND Flood Risk & River Dynamics:** State-wide Height Above Nearest Drainage (`HAND <= 5 m` & `<= 10 m`), `JRC GSW v1.4`, `IMD` daily rainfall (`2020–2025`), `NASA SWOT RiverSP` (`297` valid observations across `9` reaches), and `D'Ering Wildlife Sanctuary` dry-season `Sentinel-2 NDWI` sandbar mapping.
4. **Seismic Zone V, Upstream GLOFs & Resettlement:** `GEM` active faults, `USGS ComCat M4.5+` seismicity, `HMA` glacial lake expansion (`2016–2024`), `HMAGLOFDB v4.0` historical GLOFs upstream of Gelling, and contiguous arable land-for-land resettlement suitability.
5. **Cultivation & Forest Loss:** Multi-epoch `ESA WorldCover v200 (10 m)`, `Dynamic World 2025–2026 (30 m)`, and `Fields of The World (FTW 2024 India)` boundary overlay.
6. **Power-Grid Evacuation (`GridSFM` NER Testbed):** Anchored to North East India (`NER`) demand benchmarks (`~4.10 GW` NER peak; `~0.20 GW` Arunachal peak) via a `GridSFM`-schema 16-bus DC-OPF thermal & `N-1` contingency sweep.

---

## Executive Summary

| Dimension | Mega-Dam (`280 m` / `300 m` FRL) | Modular RoR (`22.5 m` mid) / Hybrid | Key Takeaway |
| --- | --- | --- | --- |
| **Submerged Area** | `14,649.8 ha` / `16,218.2 ha` | `8,779.5 ha` (`-45.9%` vs. 300 m) | Top-20 m active storage is only `2.78–3.09 BCM` out of `15.16–18.26 BCM` total |
| **50-Yr Brune Storage Loss** | `54.9%` (`6.84 BCM` left) / `46.8%` (`9.71 BCM` left) | Low-head gates pass monsoon sediment | `210–250 Mt/yr` sediment load erodes nearly half the storage within 50 years |
| **Exposed Population (`WorldPop 2026`)** | `14,099` / `14,931` (`1,282–1,357 / GW`) | `777` (`70.6 / GW`, **`-94.8%`**) | `14–19` SOI villages affected (`Yingkiong Nt`, `Simong`, `Pugging`, `Gette`, `Pekong`, etc.) |
| **Deduplicated Buildings** | `10,005` / `11,064` (`910–1,006 / GW`) | `543` (`49.4 / GW`, **`-95.1%`**) | Merged `Google v3 (conf >= 0.75)` + non-overlapping `Overture 2026` footprints |
| **Roads Severed** | `192.29 km` / `216.99 km` | `24.52 km` (`-88.7%`) | `45–46` bridge/crossing nodes impacted under Mega-Dam vs. `25` under RoR |
| **Cropland Submerged (`WorldCover 2021`)** | `405.83 ha` / `416.90 ha` (`31.8%` of district) | `51.65 ha` (`-87.6%`) | Only `6` contiguous `>= 10 ha` arable blocks (`301.32 ha`) exist in Upper Siang (**`0.72x–0.74x` deficit**) |
| **Seismic & Upstream GLOF Hazard** | `72` M4.5+ quakes (`7` M6.0+) within `100 km` | Distributed nodes reduce single-point risk | Upstream lakes grew **`+33.95%`** (`5,721` -> `7,694` lakes; `+128.0 km²`); `94` historical GLOFs |
| **NER Grid Evacuation (Siliguri Neck)** | **`349.2%` max branch load** (`9` overloads, `N-1` fail) | **`100.0%` max load (`N-1` feasible)** | `11 GW` wet-season output is `2.68x` NER peak & `55x` AR peak; winter lean drops to `~3.1 GW` |

> [!NOTE]
> **Conservative Lower-Bound Floor:** Remote biophysical totals (`WorldCover`, `Dynamic World`, `FTW`, and `Overture`/`Google` footprints) represent a conservative lower-bound floor and exclude unmapped customary *jhum* shifting cultivation, *Ayung* community fisheries, *Mithun* free-range grazing commons, and sacred *epum* groves.

---

## Visual Atlas

All cartographic figures are rendered at **300 DPI** with multi-directional hillshading, metric scalebars, north arrows, and Arunachal/NE India locator insets.

### Map 1 — Upper Siang Submergence: Mega-Dam (`280 m / 300 m`) vs. Modular RoR (`15–30 m`)
![Map 1: Mega-Dam vs Modular RoR Submergence](outputs/maps/map1_mega_vs_modular.png)

### Map 2 — Arunachal Pradesh 5-Basin HAND (`<= 5 m` & `<= 10 m`) Flood-Risk Screening
![Map 2: Arunachal Pradesh 5-Basin Flood Risk](outputs/maps/map2_arunachal_5basin_flood.png)

<details>
<summary><strong>View Maps 3, 4 & 5 (Transboundary Seismic/GLOF Hazards, Resettlement Suitability, and Cultivation Loss)</strong></summary>

#### Map 3 — Transboundary Seismic Zone V, Active Faults & Upstream Glacial Lake / GLOF Hazards
![Map 3: Transboundary Hazards](outputs/maps/map3_transboundary_hazards.png)

#### Map 4 — Upper Siang Land-for-Land Arable Resettlement Suitability (`>= 10 ha` Contiguous Blocks)
![Map 4: Resettlement Suitability](outputs/maps/map4_resettlement_suitability.png)

#### Map 5 — FTW 2024 India & Multi-Epoch Cultivation Cover Loss (`WorldCover 2021` + `Dynamic World 2025–2026`)
![Map 5: FTW & Cultivation Loss](outputs/maps/map5_ftw_and_cultivation_loss.png)

</details>

---

## Analytical Figures

### Reservoir Elevation–Volume Curve & 50-Year Brune Sedimentation Decay
![Chart 1: E-A-V Curve and Brune Sedimentation Decay](outputs/charts/chart1_volume_and_brune.png)

### NER Power Grid & SUMP Evacuation Stress Screening (`GridSFM` Open-Data Testbed)
![Chart 4: GridSFM NER Power Grid and SUMP Effects](outputs/charts/chart4_gridsfm_sump_effects.png)

<details>
<summary><strong>View Charts 2, 3 & 4 (Exposure per 1,000 MW, IMD/SWOT Hydrology, and Cultivation Loss)</strong></summary>

#### Chart 2 — Normalized Exposure per `1,000 MW` (Mega-Dam vs. Modular RoR)
![Chart 2: Exposure per 1000 MW](outputs/charts/chart2_exposure_per_1000mw.png)

#### Chart 3 — IMD Siang Monsoon Rainfall (`2020–2025`) & NASA SWOT Water Surface Elevation (`WSE`)
![Chart 3: Hydrology, Rainfall & SWOT](outputs/charts/chart3_hydrology_rainfall_swot.png)

#### Chart 4 — Cultivation Cover Loss & FTW 2024 Coverage Comparison
![Chart 4: Cultivation & FTW Loss](outputs/charts/chart4_cultivation_and_ftw_loss.png)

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
    C5 & C6 & C7 --> D["Outputs<br/>outputs/maps · outputs/charts · outputs/tables<br/>export_latex_tables.py · render_latex_to_png.py"]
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

---

## Strict CRS & Data Standards

- **`EPSG:7757`** (*WGS 84 / Arunachal Pradesh*): State-wide metric computations (`HAND` 5-basin delineation, flood area, `SOI` census overlays).
- **`EPSG:32646`** (*WGS 84 / UTM Zone 46N*): Upper Siang reservoir volume, multi-DEM validation, resettlement suitability, and cropland/forest area math.
- **Native `EPSG:4326`** (`float64`, `-99999` masked): Constrained `WorldPop 2026` population sums to avoid resampling distortion.

<details>
<summary><strong>Dataset Inventory & Temporal Epochs (22 Sources)</strong></summary>

| Dataset | Epoch | Resolution / Type | Status |
| --- | --- | --- | --- |
| Copernicus GLO-30 DEM | 2011–2015 (v2022) | 30 m COG VRT | Active |
| AW3D30 DSM | 2006–2011 | 30 m GeoTIFF | Active (`RMSE 106.99 m`) |
| GEDTM30 DTM (Bare Earth) | 2006–2015 (v1.2) | 30 m DTM | Active (Canopy `+12.15 m`) |
| WorldPop 2026 Constrained | 2026 (R2025A) | 100 m `EPSG:4326` | Active |
| SOI Village Boundaries | 2011 Census / SOI | 5,803 polygons | Active |
| Overture Maps Buildings & Roads | 2026-11-18.0 | 178,420 bldgs + roads | Active |
| Google Open Buildings | v3 (`conf >= 0.75`) | 263,500 polygons | Active |
| Deduplicated Buildings (Corridor & State) | v3 + 2026-11-18.0 | 319,707 / 1,046,693 | Active |
| ESA WorldCover v200 | 2021 | 10 m GeoTIFF | Active |
| Dynamic World Dry Composite | 2025–2026 | 30 m GeoTIFF/VRT | Active |
| Fields of The World (FTW India) | 2024 Release | GeoParquet (`10,013` IN / `20` AP) | Active |
| VIIRS Nighttime Lights | 2025–2026 | 500 m GeoTIFF | Active |
| Sentinel-1 VV/RTC Monsoon vs Dry | 2024 (PC RTC) | 90 m dB Composite | Not Present (JRC GSW used) |
| JRC Global Surface Water v1.4 | 1984–2021 | 30 m Occurrence/Seasonality | Active |
| Sentinel-2 NDWI & D'Ering WLS | 2020–2026 + GatiShakti | 30 m + WLS GPKG | Active |
| GEM Global Active Faults | 2020+ | 16,195 LineStrings | Active |
| USGS ComCat M4.5+ Earthquakes | 1900–2026 | 367 events CSV | Active |
| HMA Glacial Lakes & HMAGLOFDB v4.0 | 2016–2024 / v4.0 | Shapefiles + CSV | Active |
| IMD Gridded Daily Rainfall | 2020–2025 (6 yr) | 0.25 deg NetCDF | Active |
| NASA SWOT RiverSP (Hydrocron) | 2023–2026 | Hydrocron CSV (`297` obs) | Active |

</details>

---

## Repository Structure

```text
siang-upper-multipurpose-project-gis/
├── README.md
├── .gitignore                        # Excludes >5 GB raw rasters, GPKGs, ZIPs & external clones
├── scripts/
│   ├── sump_common.py                # Shared CRS, bboxes, pour point & dataset discovery
│   ├── step0_audit.py                # Workspace audit & VRT rebuild
│   ├── step0b_fetch_missing.py       # Secondary raster/vector fetchers
│   ├── fetch_missing_all.py          # Planetary Computer, OpenTopo, GEE & Hydrocron downloads
│   ├── fetch_arunachal_buildings.py  # State-wide Overture + Google Open Buildings ingestion
│   ├── deduplicate_buildings.py      # Spatial IoU/containment deduplication (v3 + Overture)
│   ├── mod1_dem_volume_brune.py      # Multi-DEM E-A-V curves & 50-yr Brune decay
│   ├── mod2_exposure_comparison.py   # Mega-Dam vs. Modular RoR exposure accounting
│   ├── mod3_flood_hydrology.py       # 5-basin HAND, D'Ering WLS, IMD & SWOT WSE
│   ├── mod4_seismic_glof_resettlement.py # GEM faults, USGS quakes, HMA GLOFs & arable blocks
│   ├── mod5_maps_charts_latex.py     # 300-DPI Cartopy maps, charts & master tables
│   ├── mod6_ftw_cultivation_loss.py  # FTW 2024 + WorldCover/Dynamic World cropland loss
│   ├── gridsfm_ner_sump_analysis.py  # 16-bus NER DC-OPF & multi-order impact matrix
│   ├── export_latex_tables.py        # Publication LaTeX table exporter (tab1–tab8)
│   ├── render_latex_to_png.py        # LaTeX/table rendering to 300-DPI PNG
│   ├── run_all_modules.py            # Sequential runner for Modules 1–5
│   └── run_full_audit_pipeline.py    # End-to-end orchestrator
└── outputs/
    ├── maps/                         # map1–map5 (300-DPI PNGs)
    ├── charts/                       # chart1–chart4 (300-DPI PNGs)
    └── tables/                       # CSVs, JSON summaries, .tex/.png tables & .md reports
```

---

## Reproducing the Audit

> **Large Geospatial Files:** Raw/derived rasters and GeoPackages (`data_active/`, `_archive_zips/`, `_external_repos/`, `*.tif`, `*.nc`, `*.gpkg`, `*.shp`, `*.gdb`, `*.parquet`, totaling ~5.7 GB) are excluded via `.gitignore`. All analytical outputs (`outputs/maps/`, `outputs/charts/`, `outputs/tables/`) are committed directly for inspection.

### 1. Environment Setup
Install Python 3.11+ with the geospatial and optimization stack:
```bash
pip install geopandas rasterio shapely pyproj numpy pandas scipy matplotlib cartopy matplotlib-scalebar duckdb whitebox networkx
```

### 2. Fetch Open Datasets & Deduplicate Buildings
Place local `Copernicus GLO-30`, `HydroRIVERS v10`, `SOI` village boundaries, and `IMD` NetCDF inputs inside `data_active/`, then run the acquisition and deduplication scripts:
```bash
python scripts/step0_audit.py
python scripts/fetch_missing_all.py
python scripts/fetch_arunachal_buildings.py
python scripts/deduplicate_buildings.py
```

### 3. Run Analysis Modules
Run Modules 1–5 together or execute Modules 6 & 7 individually:
```bash
python scripts/run_all_modules.py
python scripts/mod6_ftw_cultivation_loss.py
python scripts/gridsfm_ner_sump_analysis.py
python scripts/export_latex_tables.py
python scripts/render_latex_to_png.py
```

---

## Output Reports & Tables

- **Master Policy Audit Tables:** [outputs/tables/master_summary_tables.md](outputs/tables/master_summary_tables.md)
- **GridSFM NER Power-Grid Multi-Order Matrix:** [outputs/tables/gridsfm_sump_orders_of_effect.md](outputs/tables/gridsfm_sump_orders_of_effect.md)
- **Combined LaTeX Tables:** [outputs/tables/all_tables_combined.tex](outputs/tables/all_tables_combined.tex)
- **Rendered 300-DPI Table PNGs:** `outputs/tables/tab1_dem_validation_brune.png` through `outputs/tables/tab8_gridsfm_sump_orders_of_effect.png`
