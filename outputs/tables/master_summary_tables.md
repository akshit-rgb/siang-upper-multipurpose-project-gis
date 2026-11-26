# Siang Upper Multipurpose Project (SUMP) & Arunachal Pradesh Flood Risk — Master Audit Tables

> **Methodology & Scope:** Metric geometry in `EPSG:32646` (Upper Siang) and `EPSG:7757` (Arunachal Pradesh state-wide); WorldPop 2026 summed natively in `EPSG:4326` (`float64`, `-99999` masked). Pour point Z0 = `244.19` m a.s.l. (`28.496°N, 95.100°E`), mean inflow `I = 115.27` BCM/yr. Multi-DEM cross-check: COP30 vs. AW3D30 RMSE = `106.99 m` (MAE `16.37 m`). Valley canopy offset (COP30 minus GEDTM30) = `+12.15 m` (p90 `+21.14 m`).

## Table 1: COP30 Reservoir Storage (±5 m Sensitivity) & 50-Year Brune Sedimentation Decay (210–250 Mt/yr)
| Dam Height | Year | FRL (m asl) | Surface Area (ha) | Total Vol. (BCM) | Active Top-20m (BCM) | Trap Eff. (%) | Cumul. Loss (%) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 280 m | 0 | 524.2 | 14,649.8 | 15.16 (14.44-15.91) | 2.78 | 90.0 | 0.0 |
| 280 m | 10 | 524.2 | 14,649.8 | 13.45 (13.30-13.60) | 2.46 | 89.1 | 11.3 |
| 280 m | 25 | 524.2 | 14,649.8 | 10.91 (10.55-11.28) | 2.00 | 87.2 | 28.1 |
| 280 m | 50 | 524.2 | 14,649.8 | 6.84 (6.16-7.53) | 1.25 | 81.8 | 54.9 |
| 300 m | 0 | 544.2 | 16,218.2 | 18.26 (17.46-19.08) | 3.09 | 91.3 | 0.0 |
| 300 m | 10 | 544.2 | 16,218.2 | 16.52 (16.36-16.67) | 2.80 | 90.6 | 9.6 |
| 300 m | 25 | 544.2 | 16,218.2 | 13.93 (13.55-14.30) | 2.36 | 89.3 | 23.7 |
| 300 m | 50 | 544.2 | 16,218.2 | 9.71 (9.00-10.43) | 1.65 | 86.0 | 46.8 |

*Note: Remote biophysical totals represent a conservative lower-bound floor and exclude unmapped customary jhum shifting cultivation, Ayung community fisheries, Mithun free-range grazing commons, and sacred epum groves.*

## Table 2: Mega-Dam (280 m & 300 m FRL) vs. Modular RoR Cascade (22.5 m mid) Exposure
| Scenario | Area (ha) | WorldPop 2026 | SOI Pop | Villages | Google Bldgs | Overture/OSM | Dedup. Unique Bldgs | WorldCover Crop (ha) | DynWorld Crop (ha) | Roads (km) | Dedup. Bldg / 1000 MW |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Mega-Dam 280 m (COP30) | 14649.75 | 14098.8 | 8912.1 | 14 | 7411 | 5982 | 10005 | 405.83 | 162.54 | 192.29 | 909.5 |
| Mega-Dam 300 m (COP30) | 16218.18 | 14931.4 | 9409.0 | 19 | 8241 | 6578 | 11064 | 416.9 | 169.02 | 216.99 | 1005.8 |
| Modular RoR 22.5 m (mid) | 8779.5 | 777.0 | 889.9 | 9 | 375 | 350 | 543 | 51.65 | 29.43 | 24.52 | 49.4 |

*Note: Remote biophysical totals represent a conservative lower-bound floor and exclude unmapped customary jhum shifting cultivation, Ayung community fisheries, Mithun free-range grazing commons, and sacred epum groves.*

## Table 3: Arunachal Pradesh 5-Basin HAND (<= 5 m & <= 10 m) Flood-Risk Screening
| Basin | Area (km2) | HAND<=5m (km2) | HAND<=5m (%) | HAND<=10m (km2) | WorldPop<=5m | WorldPop<=10m | SOI Pop<=5m | Buildings<=5m | S1 Anomaly (km2) | JRC Water (km2) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Lohit | 16478.7 | 791.49 | 4.8 | 1266.86 | 99406.0 | 194623.0 | 64644.0 | 52023 | N/A (Not Present) | 229.59 |
| Kameng | 15680.9 | 279.04 | 1.78 | 328.25 | 49799.0 | 73818.0 | 46842.0 | 23438 | N/A (Not Present) | 45.83 |
| Subansiri | 20864.7 | 473.56 | 2.27 | 540.66 | 70154.0 | 97632.0 | 34149.0 | 45963 | N/A (Not Present) | 54.61 |
| Siang | 16558.5 | 556.55 | 3.36 | 807.79 | 39802.0 | 66310.0 | 28374.0 | 24497 | N/A (Not Present) | 250.25 |
| Dibang | 12501.5 | 314.6 | 2.52 | 431.65 | 4641.0 | 9225.0 | 2993.0 | 2303 | N/A (Not Present) | 174.55 |

*IMD 2020–2025 Siang Monsoon Peaks (n = 6 yr; GEV skipped < 20 yr): Mean 1-day max = 70.0 mm, Max 1-day = 94.4 mm, Mean 3-day max = 160.4 mm, Max 3-day = 238.6 mm.*

*D'Ering Wildlife Sanctuary S2 Dry-Season NDWI Audit (GatiShakti WLS Polygon = 20,231.8 ha): Exposed Chapori Sandbars = 11,369.4 ha, Dry-Season Water Channels = 2,452.1 ha.*

*Note: Remote biophysical totals represent a conservative lower-bound floor and exclude unmapped customary jhum shifting cultivation, Ayung community fisheries, Mithun free-range grazing commons, and sacred epum groves.*

## Table 4: Seismic Zone V Fault Loading, Upstream GLOF Hazard & Land-for-Land Resettlement
| Domain | Indicator | Value |
| --- | --- | --- |
| Seismic / Faults | Active Faults inside 280 m / 300 m FRL | 0.00 km / 0.00 km |
| Seismic / Faults | Active Faults within 10 km / 25 km of 300 m FRL | 0.00 km / 0.00 km |
| Seismic / Faults | USGS M4.5+ Quakes within 50 km / 100 km | 15 / 72 |
| Seismic / Faults | Shallow (<35 km) / M6.0+ Quakes within 100 km | 65 / 7 |
| Glacial / GLOF | Glacial Lakes Upstream of Gelling (2016-2017) | 5,721 lakes (376.98 km2) |
| Glacial / GLOF | Glacial Lakes Upstream of Gelling (2022-2024) | 7,694 lakes (504.98 km2) |
| Glacial / GLOF | Glacial Lake Expansion (2016-2024) | +128.00 km2 (+33.95%) |
| Glacial / GLOF | Historical GLOFs Upstream of Gelling (HMAGLOFDB v4.0) | 94 events (1931-2025) |
| Resettlement | Available Contiguous Arable Blocks (>= 10 ha) | 6 blocks (301.3 ha) |
| Resettlement | Submerged Cropland (280 m / 300 m FRL) | 405.83 ha / 416.90 ha |
| Resettlement | Land-for-Land Replacement Ratio (vs. 280 m / 300 m) | 0.74x / 0.72x |

## Table 5: Complete Dataset Inventory, Temporal Epochs & Ingestion Status
| Dataset | Epoch | Resolution / Type | Status |
| --- | --- | --- | --- |
| Copernicus GLO-30 DEM | 2011-2015 (v2022) | 30 m COG VRT | Active (Local VRT) |
| AW3D30 DSM | 2006-2011 | 30 m GeoTIFF | Active (PC ALOS DSM; RMSE 106.99 m) |
| GEDTM30 DTM (Bare Earth) | 2006-2015 (v1.2) | 30 m DTM | Active (OpenTopo 30m BE; Canopy +12.15 m) |
| WorldPop 2026 Constrained | 2026 (R2025A) | 100 m EPSG:4326 | Active (GEE WorldPop 100m EPSG:4326) |
| SOI Village Boundaries | 2011 Census / SOI | 5,803 polygons | Active (Local SHP) |
| Overture Maps Buildings (Siang Corridor) | 2026-11-18.0 | 178,420 polygons | Active (Siang Corridor GPKG) |
| Overture Maps Roads (Siang Corridor) | 2026-11-18.0 | Segment GPKG | Active (DuckDB S3 Siang Corridor) |
| opengeos / Google Open Buildings | v3 | 263,500 (Conf >= 0.75) | Active (Siang Corridor GPKG) |
| Deduplicated Buildings (Siang Corridor) | v3 + 2026-11-18.0 | Siang Corridor GPKG | Active (319,707 Unique Siang Corridor GPKG) |
| State-Wide Arunachal Buildings (5-Basin) | v3 + 2026-11-18.0 | Arunachal GPKG | Active (deduplicated_buildings_arunachal.gpkg) |
| ESA WorldCover v200 | 2021 | 10 m GeoTIFF | Active (agricultural_data) |
| Dynamic World Dry Composite | 2025-2026 | 30 m GeoTIFF/VRT | Active (GEE Dynamic World VRT) |
| Fields of The World (FTW India) | 2024 Release | GeoParquet (India) | Active (2024 Release; 10,013 India / 20 AP) |
| VIIRS Nighttime Lights | 2025-2026 | 500 m GeoTIFF | Active (GEE VIIRS 500m) |
| Sentinel-1 VV/RTC Monsoon vs Dry | 2024 (PC RTC) | 90 m dB Composite | N/A (Not Present - Non-overlapping GEE tiles; JRC GSW 30m used as open alternative) |
| JRC Global Surface Water v1.4 | 1984-2021 | 30 m Occurrence/Seasonality | Active (JRC GSW v1.4 30m Arunachal) |
| Sentinel-2 NDWI & D'Ering WLS (GatiShakti) | 2020-2026 + MoEFCC | 30 m + WLS GPKG | Active (GatiShakti WLS + S2 NDWI; 11,369 ha sandbar) |
| GEM Global Active Faults | 2020+ | 16,195 LineStrings | Active (Local GeoJSON) |
| USGS ComCat M4.5+ Earthquakes | 1900-2026 | 367 events CSV | Active (Local CSV) |
| HMA Glacial Lakes & HMAGLOFDB v4.0 | 2016-2024 / v4.0 | Shapefiles + CSV | Active (Local) |
| IMD Gridded Daily Rainfall | 2020-2025 (6 yr) | 0.25 deg NetCDF | Active (Empirical Peaks) |
| NASA SWOT RiverSP (Hydrocron) | 2023-2026 | Hydrocron CSV | Active (297 valid obs / 9 reaches) |
