# Data Sources, Ingestion Endpoints & Provenance Guide

Complete catalog of the **22 primary geospatial, hydrological, seismic, glacial, demographic, agricultural, and power-grid datasets** used in the **Siang Upper Multipurpose Project (SUMP) & Arunachal Pradesh Flood-Risk Policy Audit**.

> **Reproducibility & Storage Note:** Raw rasters, GeoPackages, NetCDFs, and Parquet files (`~5.7 GB` in `data_active/` and `_archive_zips/`) are excluded from Git tracking via [.gitignore](.gitignore). Open-access datasets can be re-ingested directly using the scripts documented below.

---

## 1. Digital Elevation Models (DEM / DSM / DTM)

| Dataset | Provider / Source | Epoch / Version | Resolution & CRS | Ingestion Method / Endpoint | Local Script | Key Audit Role & Output |
| --- | --- | --- | --- | --- | --- | --- |
| **Copernicus GLO-30 DEM (`COP30`)** | European Space Agency (ESA) / Copernicus | 2011–2015 (`v2022`) | 30 m COG VRT (`EPSG:4326` -> `EPSG:32646` / `EPSG:7757`) | Local Copernicus GLO-30 COG VRT rebuilt by `step0_audit.py` | [`step0_audit.py`](scripts/step0_audit.py), [`mod1_dem_volume_brune.py`](scripts/mod1_dem_volume_brune.py) | Baseline canyon E-A-V curve (`15.16 BCM` at `280 m`; `18.26 BCM` at `300 m`) & state-wide `HAND` |
| **ALOS World 3D (`AW3D30 DSM`)** | JAXA / Microsoft Planetary Computer | 2006–2011 | 30 m GeoTIFF | Planetary Computer STAC `alos-dem` (`https://planetarycomputer.microsoft.com/api/stac/v1/search`) | [`fetch_missing_all.py`](scripts/fetch_missing_all.py) | Multi-DEM cross-check vs `COP30` (`RMSE = 106.99 m`, `MAE = 16.37 m`) |
| **GEDTM30 Bare-Earth DTM** | OpenTopography / OpenLandMap | 2006–2015 (`v1.2`) | 30 m Bare-Earth DTM | OpenTopography COG VRT (`https://opentopography.s3.sdsc.edu/raster/GEDTM30/GEDTM30_be.vrt`) | [`fetch_missing_all.py`](scripts/fetch_missing_all.py) | Quantifies valley forest canopy height bias (`COP30 - GEDTM30 = +12.15 m` mean; `+21.14 m` p90) |

---

## 2. Administrative Boundaries, Population & Building Footprints

| Dataset | Provider / Source | Epoch / Version | Coverage & Count | Ingestion Method / Endpoint | Local Script | Key Audit Role & Output |
| --- | --- | --- | --- | --- | --- | --- |
| **WorldPop Constrained Population** | WorldPop / Google Earth Engine | 2026 (`R2025A`) | 100 m GeoTIFF (Native `EPSG:4326`, `float64`, `-99999` masked) | GEE WorldPop 100 m Constrained export | [`mod2_exposure_comparison.py`](scripts/mod2_exposure_comparison.py), [`mod3_flood_hydrology.py`](scripts/mod3_flood_hydrology.py) | Exposed residents (`14,098.8` at `280 m`; `14,931.4` at `300 m`; `777.0` for `Modular RoR 22.5 m`) |
| **Survey of India (SOI) Village Boundaries** | Survey of India / Census of India | 2011 Census / SOI | `5,803` polygons (`vb_soi_ar.shp`) | Local SOI shapefile | [`mod2_exposure_comparison.py`](scripts/mod2_exposure_comparison.py) | Village-level area-weighted population & affected settlements (`14–19` villages; `Yingkiong Nt`, `Simong`, `Pugging`, `Gette`, `Pekong`) |
| **Google Open Buildings v3** | Google / `opengeos/open-buildings` (`source.coop`) | `v3` (`confidence >= 0.75`) | `263,500` corridor polygons (`country_iso=IN`) | `open_buildings` DuckDB S3 quadkey-pruned query | [`step0b_fetch_missing.py`](scripts/step0b_fetch_missing.py), [`fetch_arunachal_buildings.py`](scripts/fetch_arunachal_buildings.py) | Primary building footprint layer |
| **Overture Maps Buildings** | Overture Maps Foundation | `2026-11-18.0` | `178,420` corridor polygons | DuckDB S3 (`s3://overturemaps-us-west-2/release/2026-11-18.0/theme=buildings/type=building/*`) | [`step0b_fetch_missing.py`](scripts/step0b_fetch_missing.py), [`fetch_arunachal_buildings.py`](scripts/fetch_arunachal_buildings.py) | Complementary OSM/Microsoft/community footprints |
| **Deduplicated Building Footprints (Corridor & State)** | Merged `Google v3` + `Overture 2026-11-18.0` | `v3 + 2026-11-18.0` | `319,707` Siang corridor (`2,955.52 ha`); `1,046,693` state-wide | Removes Overture polygons intersecting Google footprints (`>= 10%` overlap of min area or centroid containment) | [`deduplicate_buildings.py`](scripts/deduplicate_buildings.py), [`fetch_arunachal_buildings.py`](scripts/fetch_arunachal_buildings.py) | Zero-double-count building exposure (`10,005` at `280 m`; `11,064` at `300 m`; `543` for `Modular RoR`) |
| **Overture Maps Transportation (Roads)** | Overture Maps Foundation | `2026-11-18.0` | Siang corridor segment GPKG | DuckDB S3 (`s3://overturemaps-us-west-2/release/2026-11-18.0/theme=transportation/type=segment/*`) | [`step0b_fetch_missing.py`](scripts/step0b_fetch_missing.py) | Severed roads (`192.29–216.99 km` Mega-Dam vs. `24.52 km` RoR) & bridge nodes (`45–46` vs. `25`) |

---

## 3. Hydrology, Flood Risk, Surface Water & Protected Areas

| Dataset | Provider / Source | Epoch / Version | Resolution / Format | Ingestion Method / Endpoint | Local Script | Key Audit Role & Output |
| --- | --- | --- | --- | --- | --- | --- |
| **HydroRIVERS v10** | HydroSHEDS / WWF | `v1.0` Asia | Vector GeoDatabase (`HydroRIVERS_v10_as.gdb`) | Local extracted GDB | [`mod3_flood_hydrology.py`](scripts/mod3_flood_hydrology.py) | Major trunk delineation (`>= 50 m³/s`) & 5-basin hydrological boundaries |
| **WhiteboxTools HAND (5-Basin)** | Derived from `COP30` via `WhiteboxTools` | Derived (`EPSG:7757`) | 90 m state-wide GeoTIFF (`hand_arunachal_90m_7757.tif`) | Computed locally in `EPSG:7757` | [`mod3_flood_hydrology.py`](scripts/mod3_flood_hydrology.py) | `HAND <= 5 m` & `<= 10 m` flood-risk screening across `Lohit`, `Kameng`, `Subansiri`, `Siang`, `Dibang` |
| **JRC Global Surface Water (`GSW`)** | European Commission JRC | `1984–2021` (`v1.4`) | 30 m GeoTIFF (`occurrence`, `seasonality`, `extent`) | GCS (`https://storage.googleapis.com/global-surface-water/downloads2021/.../90E_30Nv1_4_2021.tif`) | [`fetch_missing_all.py`](scripts/fetch_missing_all.py) | Permanent/seasonal water area (`45.83–250.25 km²` per basin) |
| **Sentinel-1 VV/RTC** | Copernicus / Microsoft Planetary Computer | 2024 (`sentinel-1-rtc`) | 90 m dB Composite | Planetary Computer STAC (`sentinel-1-rtc`) | [`fetch_missing_all.py`](scripts/fetch_missing_all.py) | Status: `N/A (Not Present)` due to non-overlapping GEE tiles; `JRC GSW 30 m` used as open alternative |
| **PM GatiShakti / MoEFCC Protected Areas (`D'Ering WLS`)** | MoEFCC / PM GatiShakti (`indian_admin_boundaries`) | Current | GeoPackage (`arunachal_wdpa_gatishakti.gpkg`) | DuckDB Parquet (`GatiShakti_Wildlife_Sanctuaries_and_National_Parks.parquet`) | [`fetch_missing_all.py`](scripts/fetch_missing_all.py) | Official `D'Ering Memorial WLS` polygon (`20,231.8 ha`) |
| **Sentinel-2 Dry-Season NDWI** | Copernicus / Google Earth Engine | `2020–2026` | 30 m GeoTIFF | GEE Sentinel-2 dry-season NDWI composite | [`mod3_flood_hydrology.py`](scripts/mod3_flood_hydrology.py) | Maps `11,369.4 ha` exposed *chapori* sandbars & `2,452.1 ha` dry-season channels in `D'Ering WLS` |
| **IMD Gridded Daily Rainfall** | India Meteorological Department (IMD) | `2020–2025` (`6 yr`) | `0.25° × 0.25°` NetCDF | Local IMD NetCDF | [`mod3_flood_hydrology.py`](scripts/mod3_flood_hydrology.py) | Empirical Siang monsoon peaks (`70.0 mm` mean 1-day max; `238.6 mm` 3-day max; GEV skipped `< 20 yr`) |
| **NASA SWOT RiverSP (Hydrocron)** | NASA / CNES (`PO.DAAC` + `SWORD`) | `2023–2026` (`Version D` / `2.0`) | Hydrocron CSV (`297` total rows across `6` non-empty of `9` CSVs; `152` obs across `3` phase-consistent reaches `< 50 m` span) | `https://soto.podaac.earthdatacloud.nasa.gov/hydrocron/v1/timeseries` | [`fetch_missing_all.py`](scripts/fetch_missing_all.py), [`mod3_flood_hydrology.py`](scripts/mod3_flood_hydrology.py), [`mod11_publication_model_audit.py`](scripts/mod11_publication_model_audit.py) | Phase-consistent `WSE` (`Gelling 671_D`, `Gelling 631_2.0`, `Pasighat 041_2.0`); excludes `3` `Version D` files (`D'Ering 1541_D`, `Gelling 651_D`, `Yingkiong 321_D`, `145` obs) with `216–871 m` scatter |

---

## 4. Seismic, Glacial Lake & GLOF Hazard Inventories

| Dataset | Provider / Source | Epoch / Version | Coverage & Records | Ingestion Method / Endpoint | Local Script | Key Audit Role & Output |
| --- | --- | --- | --- | --- | --- | --- |
| **GEM Global Active Faults** | Global Earthquake Model (GEM) | `2020+` | `16,195` LineStrings (`gem_active_faults.geojson`) | Local GeoJSON | [`mod4_seismic_glof_resettlement.py`](scripts/mod4_seismic_glof_resettlement.py) | Active fault intersection check inside FRL + `10 km` / `25 km` buffers (`0.00 km`) |
| **USGS ComCat Earthquakes (`M4.5+`)** | U.S. Geological Survey (USGS) | `1900–2026` | `367` events CSV | Local USGS ComCat CSV | [`mod4_seismic_glof_resettlement.py`](scripts/mod4_seismic_glof_resettlement.py) | `15` M4.5+ quakes within `50 km` (`13` shallow `<35 km`, max `M6.14`); `72` within `100 km` (`7` `>= M6.0`, max `M6.35`) |
| **HMA Glacial Lakes** | High Mountain Asia (HMA) Inventory | `2016–2017` & `2022–2024` | Shapefiles upstream of Gelling | Local HMA glacial lake shapefiles | [`mod4_seismic_glof_resettlement.py`](scripts/mod4_seismic_glof_resettlement.py) | Glacial lake expansion upstream of Gelling: `5,721` (`376.98 km²`) -> `7,694` (`504.98 km²`), **`+33.95%` (`+128.00 km²`)** |
| **HMAGLOFDB v4.0** | High Mountain Asia GLOF Database | `1931–2025` (`v4.0`) | Historical GLOF CSV | Local `HMAGLOFDB v4.0` CSV | [`mod4_seismic_glof_resettlement.py`](scripts/mod4_seismic_glof_resettlement.py) | `94` historical GLOF events across `32` unique lakes upstream of Gelling (`427` recorded lives) |

---

## 5. Land Cover, Cultivation & Resettlement Suitability

| Dataset | Provider / Source | Epoch / Version | Resolution / Format | Ingestion Method / Endpoint | Local Script | Key Audit Role & Output |
| --- | --- | --- | --- | --- | --- | --- |
| **ESA WorldCover v200** | European Space Agency | `2021` (`v200`) | 10 m GeoTIFF | Local GeoTIFF in `data_active/agricultural_data/` | [`mod2_exposure_comparison.py`](scripts/mod2_exposure_comparison.py), [`mod6_ftw_cultivation_loss.py`](scripts/mod6_ftw_cultivation_loss.py) | Cropland (`405.83–416.90 ha` submerged) & forest (`11,292.56–12,801.29 ha`) loss + resettlement arable screening |
| **Dynamic World Dry Composite** | Google / WRI | `2025–2026` | 30 m GeoTIFF/VRT | GEE Dynamic World dry-season composite | [`mod2_exposure_comparison.py`](scripts/mod2_exposure_comparison.py), [`mod6_ftw_cultivation_loss.py`](scripts/mod6_ftw_cultivation_loss.py) | Cross-epoch recent cropland (`162.54–169.02 ha` submerged vs. `29.43 ha` RoR) |
| **Fields of The World (`FTW India`)** | Fields of The World | `2024 Release` | GeoParquet (`10,013` India / `20` Arunachal) | Local FTW India GeoParquet | [`mod6_ftw_cultivation_loss.py`](scripts/mod6_ftw_cultivation_loss.py) | Verifies sparse FTW chip density in steep gorge (`0` gorge chips), motivating wall-to-wall `WorldCover` + `Dynamic World` |
| **VIIRS Nighttime Lights** | NOAA / NASA (GEE) | `2025–2026` | 500 m GeoTIFF | GEE VIIRS DNB composite | [`mod2_exposure_comparison.py`](scripts/mod2_exposure_comparison.py) | Corridor nighttime radiance share (`2.88%–3.10%` Mega-Dam vs. `1.34%` RoR) |

---

## 6. Power-Grid & Demand Benchmarks (`GridSFM` NER Testbed)

| Component | Source / Anchor | Values Used | Implementation | Output |
| --- | --- | --- | --- | --- |
| **NER & State Peak Demand Anchors** | Public NER grid demand benchmarks | NER peak `~4.10 GW`; Assam `~2.73 GW`; Arunachal Pradesh `~0.20 GW`; NER solar `<1 GW` (`~500 MW` modeled) | [`gridsfm_ner_sump_analysis.py`](scripts/gridsfm_ner_sump_analysis.py) | [`ner_sump_base.pyg.json`](outputs/tables/ner_sump_base.pyg.json) |
| **16-Bus EHV DC-OPF & N-1 Contingency Model** | `microsoft/GridSFM` `.pyg.json` schema + `scipy.optimize.linprog` | Stylized 16-bus `400 kV / 220 kV / Siliguri ER` corridor (`~4.2 GW` export limit); `GridSFM-Open` neural surrogate requires `>= 500` buses | [`gridsfm_ner_sump_analysis.py`](scripts/gridsfm_ner_sump_analysis.py) | [`gridsfm_ner_scenarios.csv`](outputs/tables/gridsfm_ner_scenarios.csv), [`gridsfm_sump_orders_of_effect.md`](outputs/tables/gridsfm_sump_orders_of_effect.md) |

---

## 7. Synthesis, Transboundary Cartography & Publication Audit Scripts

| Module / Script | Primary Role | CRS & Zero-Fabrication Standards | Key Outputs |
| --- | --- | --- | --- |
| [`mod5_maps_charts_latex.py`](scripts/mod5_maps_charts_latex.py) | Core 300-DPI Cartopy atlas (`map1`–`map4`), analytical charts (`chart1`–`chart3`), and master summary tables | `EPSG:32646`, `EPSG:7757`, native `EPSG:4326` (`-99999` masked) | [`master_summary_tables.md`](outputs/tables/master_summary_tables.md), `map1`–`map4`, `chart1`–`chart3` |
| [`mod_china_medog_siang_impact.py`](scripts/mod_china_medog_siang_impact.py) | Baseline Yarlung Tsangpo / Medog transboundary river-network trace (`638.5 km`), surge/withholding & hungry-water modeling | Logs missing north-of-border layers as `N/A (Not Present)` and undisclosed CN ops as `Unverified / Not Publicly Disclosed` | [`china_medog_arunachal_impact.md`](outputs/tables/china_medog_arunachal_impact.md), [`map5_transboundary_siang_impact.png`](outputs/maps/map5_transboundary_siang_impact.png), [`chart6_china_medog_siang_impact.png`](outputs/charts/chart6_china_medog_siang_impact.png) |
| [`mod9_medog_sump_potential_hazards_gis.py`](scripts/mod9_medog_sump_potential_hazards_gis.py) | "Water Bomb" vs. "Artificial Drought" dilution (`Gelling -> Pasighat -> Sadiya -> Guwahati`), contested SUMP shield & 5-solution matrix | Includes conservative lower-bound floor (*jhum*, *Ayung*, *Mithun*, *epum*) & `EPSG:32646` gorge slope/fault stats | [`medog_sump_potential_hazards.md`](outputs/tables/medog_sump_potential_hazards.md), [`map10_medog_sump_surge_drought_solutions.png`](outputs/maps/map10_medog_sump_surge_drought_solutions.png), [`chart10_potential_vs_hazards_solutions.png`](outputs/charts/chart10_potential_vs_hazards_solutions.png) |
| [`mod10_separate_solution_and_china_size_maps.py`](scripts/mod10_separate_solution_and_china_size_maps.py) | Generates 8 standalone 300-DPI maps (`map_sol0`–`map_sol4` & `map_china_tier1`–`tier3`) + consolidated matrix | `EPSG:7757`, `EPSG:32646`, `EPSG:4326`; zero-fabrication & lower-bound floor preserved | [`separate_solutions_and_china_tiers.md`](outputs/tables/separate_solutions_and_china_tiers.md), `map_sol0`–`map_sol4`, `map_china_tier1`–`tier3` |
| [`mod11_publication_model_audit.py`](scripts/mod11_publication_model_audit.py) | Model-by-model accuracy, resettlement threshold sensitivity (`10°/15°/20°` × `5/10 ha`), Brune/SWOT cross-checks & reviewer checklist | Tags every row `[Observed/Derived]`, `[Scenario/Sensitivity]`, or `[N/A (Not Present)]` | [`publication_model_audit.md`](outputs/tables/publication_model_audit.md), [`publication_model_audit.csv`](outputs/tables/publication_model_audit.csv) |
