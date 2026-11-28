# Medog (Yarlung Tsangpo) vs. Proposed SUMP: Potential, Compound Hazards, Contested Shield & 5-Solution Evaluation

> **Strict Standards & Zero-Fabrication Rule:** Spatial metrics computed strictly in `EPSG:7757` (state/5-basin HAND & D'Ering), `EPSG:32646` (Upper Siang reservoir, corridor slopes, faults & buffers), and native `EPSG:4326` (`float64`, `-99999` masked) for `WorldPop 2026`. Missing/non-overlapping local layers are logged as `N/A (Not Present)`; undisclosed Chinese reservoir volumes, tunnel splits, and rule curves are marked `Unverified / Not Publicly Disclosed`.

## 1. Zero-Fabrication Layer Audit & Transboundary Unknowns
| category | item | crs | status | detail |
| --- | --- | --- | --- | --- |
| Local Raster / DEM | Copernicus GLO-30 DEM (COP30) | EPSG:32646 / EPSG:7757 | Active <= 30.00°N; North of 30.0°N: N/A (Not Present) | Covers Upper Siang & Great Bend up to 30.0001°N; Yigong 2000 site (>30.0°N) is N/A (Not Present) in COP30 |
| Local Raster / DEM | ALOS World 3D (AW3D30 DSM) | EPSG:32646 | Active in Upper Siang; Upstream Tibet: N/A (Not Present) | RMSE vs COP30 = 106.988 m (MAE 16.372 m); aw3d30_upper_siang.tif |
| Local Raster / DEM | GEDTM30 Bare-Earth DTM | EPSG:32646 | Active in Upper Siang; Outside Corridor/Tibet: N/A (Not Present) | Canopy bias COP30-GEDTM30 = +12.15 m mean (+21.14 m p90) |
| Local Flood / SAR | Sentinel-1 VV/RTC Monsoon-Dry Anomaly | EPSG:7757 | N/A (Not Present) | Non-overlapping GEE Sentinel-1 tiles (0 overlapping px); JRC GSW 30 m used |
| Protected Area | WDPA / D'Ering Memorial WLS | EPSG:7757 | Active (PM GatiShakti proxy; international WDPA shapefile: N/A (Not Present)) | arunachal_wdpa_gatishakti.gpkg (D'Ering Memorial WLS = 20,231.8 ha) |
| Satellite Altimetry | NASA SWOT RiverSP (Version D / 2.0) | EPSG:4326 | Active (1/5 clean Version D reaches; 9 total CSVs) | 189 valid Version D WSE obs (Gelling/Yingkiong/Dam Axis/D'Ering); Tibet upstream reaches: N/A (Not Present) |
| Exposure & Terrain (Tibet) | WorldPop 2026 / SOI / Buildings / HAND / WorldCover North of Border | EPSG:4326 / EPSG:7757 | N/A (Not Present) | Local population, census, building, HAND, and landcover layers clipped to Arunachal Pradesh; WorldPop 2026 strictly native EPSG:4326 float64 (-99999 masked) |
| Glacier Polygon Inventory | Watershed Glacier Outlines (RGI Polygons) | EPSG:32646 | N/A (Not Present) locally; HMA Glacial Lakes Active | Local hazards folder holds HMA Glacial Lakes (2016-2017 & 2022-2024) + HMAGLOFDB v4.0; >2,000 watershed glaciers cited as literature context |
| Upstream Chinese Project | Medog / Yarlung Tsangpo Complex (July 2025 Groundbreaking) | Transboundary | Public Aggregate Reported (~60 GW; ~¥1-1.2T / ~$137-168B); Ops Unverified | Near Namcha Barwa (~40-50 km north of Arunachal); regulating dam estimates ~5.5-7.0 BCM (media up to ~16 BCM) |
| Upstream Operational Rules | Exact Reservoir Volume, Tunnel Split, Rule Curves & Sluicing | Transboundary | Unverified / Not Publicly Disclosed | No public DPR, live-storage split, dry-season withholding schedule, emergency drawdown protocol, or cross-border telemetry feed |
| Proposed Indian Project | SUMP Mega-Dam (Preliminary Assessment / Survey Stage) | EPSG:32646 | Proposed / Preliminary Survey Stage (~11,000-11,200 MW; 280-300 m; ~9.2 BCM live) | COP30 E-A-V at 28.496°N, 95.100°E (Z0=244.19 m): 15.16-18.26 BCM total; 2.78-3.09 BCM top-20 m active cushion |

## 2. Transboundary Flow Split & Tributary Dilution (`HydroRIVERS v10`)
- **Yarlung Tsangpo at Gelling:** `2,879.0 m³/s` (`90.85 BCM/yr`), dropping from **100%** at Gelling to **57.9%** at Pasighat (`4,975.1 m³/s`), **34.2%** at Sadiya Confluence (`8,424.3 m³/s` after Dibang `1,282.1 m³/s` + Lohit `1,434.6 m³/s`), and **15.3%** at Guwahati/Pandu (`18,850.4 m³/s` after Subansiri `2,090.5 m³/s` & Kameng `621.3 m³/s`).
| station | river_km_from_medog | dis_av_cms | annual_bcm | yarlung_gelling_share_pct | downstream_trib_rain_share_pct |
| --- | --- | --- | --- | --- | --- |
| Mainling (Tibet) | -292.2 | 1180.9 | 37.27 | 100.0 | 0.0 |
| Namcha Barwa / Great Bend | -148.0 | 1682.0 | 53.08 | 100.0 | 0.0 |
| Medog County Sector | 0.0 | 2784.1 | 87.86 | 100.0 | 0.0 |
| Gelling (Border Entry) | 48.0 | 2879.0 | 90.85 | 100.0 | 0.0 |
| Tuting | 84.2 | 3107.0 | 98.05 | 92.7 | 7.3 |
| Yingkiong | 169.3 | 3454.9 | 109.03 | 83.3 | 16.7 |
| SUMP Dam Axis (Parong) | 191.8 | 3631.4 | 114.6 | 79.3 | 20.7 |
| Pasighat (Foothill Exit) | 292.0 | 4975.1 | 157.0 | 57.9 | 42.1 |
| D'Ering WLS Confluence | 315.1 | 5014.6 | 158.25 | 57.4 | 42.6 |
| Sadiya Confluence (Siang+Dibang+Lohit) | 351.3 | 8424.3 | 265.85 | 34.2 | 65.8 |
| Dibrugarh | 405.5 | 8703.9 | 274.67 | 33.1 | 66.9 |
| Subansiri Join (Lower Assam) | 551.0 | 11046.5 | 348.6 | 26.1 | 73.9 |
| Guwahati / Pandu | 834.0 | 18850.4 | 594.87 | 15.3 | 84.7 |

## 3. 'Water Bomb' (Dam Failure / Release / Natural Outburst) & 'Artificial Drought' Scenarios
### 3A. Natural Landslide-Dam / GLOF Hazards & Medog Regulating-Dam Breach/Surge Tiers
- **Proven Syntaxis Geohazards:** `0.0 km` (`70.87 km`) of `GEM` active faults within `25 km` (`50 km`) of the Namcha Barwa–Medog–SUMP axis; `94` M4.5+ quakes (`5` >=M6.0, max `M6.4`) within `100 km` of Medog; `7,694` glacial lakes (`504.98 km²`, **`+33.95%`** since 2016–2017) and `94` historical GLOFs (`427` lives) upstream of Gelling (`1,737` lakes & `18` GLOFs in the immediate Syntaxis/Lower Yarlung sector), alongside historical events such as the **2000 Yigong landslide outburst** and **2017, 2018, 2021 Sedongpu collapses**.
| event | category | volume_bcm | indicative_peak_q_cms | pct_of_sump_300m_yr0_top20m | pct_of_sump_300m_yr50_top20m | pct_of_sump_9_2bcm_live | buffered_if_sump_full_pool_pct | note |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Severe HMA GLOF (Lower Yarlung) | Natural Hazard (Proven) | 0.05 | 2500.0 | 1.6 | 3.0 | 0.5 | 0.0 | Frequent; absorbs if empty, 0 d if full |
| Sedongpu-Class Landslide Breach (2017/2018) | Natural Hazard (Proven) | 0.3 | 8000.0 | 9.7 | 18.2 | 3.3 | 0.0 | Proven blockages (2017, 2018, 2021) at Gyala Peri |
| Yigong-Class Extreme Landslide Outburst (2000) | Natural Hazard (Proven) | 2.5 | 35000.0 | 80.8 | 151.9 | 27.2 | 0.0 | Consumes 80.9% of Yr0 top-20m cushion; >100% of Yr50 cushion (1.65 BCM) |
| Medog Regulating Dam 5.5 BCM (50% Breach / Release) | Upstream Dam Risk (Est. Low Tier) | 2.75 | 28000.0 | 88.9 | 167.1 | 29.9 | 0.0 | Fills 89.0% of Yr0 cushion (exceeds Yr50 cushion by 1.67x); 0% buffered if full |
| Medog Regulating Dam 7.0 BCM (50% Breach / Release) | Upstream Dam Risk (Est. Mid Tier) | 3.5 | 35000.0 | 113.1 | 212.6 | 38.0 | 0.0 | Exceeds SUMP top-20m active cushion even at Yr0 (113.3%); 2.12x Yr50 cushion |
| Medog Regulating Dam 7.0 BCM (100% Catastrophic Breach) | Upstream Dam Risk (Est. Mid Tier) | 7.0 | 60000.0 | 226.2 | 425.2 | 76.1 | 0.0 | 2.27x Yr0 top-20m cushion; 4.24x Yr50 cushion; requires 76% of full 9.2 BCM empty |
| Medog Upper Media Tier 16.0 BCM (50% Release / Failure) | Upstream Dam Risk (Media High Tier) | 8.0 | 65000.0 | 258.6 | 486.0 | 87.0 | 0.0 | 2.59x Yr0 top-20m cushion; 4.85x Yr50 cushion; catastrophic if SUMP near FRL |
| Medog Upper Media Tier 16.0 BCM (100% Full Failure) | Upstream Dam Risk (Media High Tier) | 16.0 | 110000.0 | 517.1 | 972.0 | 173.9 | 0.0 | Exceeds entire 9.2 BCM target live storage (1.74x) and 280m COP30 total (1.06x) |

### 3B. Sustained Operational/Emergency Releases vs. SUMP Top-20 m Active Cushion
| scenario | added_q_cms | added_bcm_day | days_300m_yr0_empty | days_300m_yr50_empty | days_280m_yr50_empty | days_if_full_pool |
| --- | --- | --- | --- | --- | --- | --- |
| +20% Peaking Surge | 575.8 | 0.05 | 62.2 | 33.1 | 25.2 | 0.0 |
| +40% Monsoon Spill | 1151.6 | 0.099 | 31.1 | 16.5 | 12.6 | 0.0 |
| +75% Emergency Drawdown | 2159.2 | 0.187 | 16.6 | 8.8 | 6.7 | 0.0 |

### 3C. 'Artificial Drought' (Lean-Season Withholding & First-Fill Stress)
| scenario | gelling_cut_pct | gelling_lean_cms | sump_lean_cms | sump_drop_pct | pasighat_lean_cms | pasighat_drop_pct | sadiya_drop_pct | guwahati_drop_pct |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Lean Withholding -0% at Gelling | 0 | 806.1 | 1016.8 | 0.0 | 1393.0 | 0.0 | 0.0 | 0.0 |
| Lean Withholding -15% at Gelling | 15 | 685.2 | 895.9 | 11.9 | 1272.1 | 8.7 | 5.1 | 2.3 |
| Lean Withholding -30% at Gelling | 30 | 564.3 | 775.0 | 23.8 | 1151.2 | 17.4 | 10.3 | 4.6 |
| Lean Withholding -50% at Gelling | 50 | 403.1 | 613.7 | 39.6 | 990.0 | 28.9 | 17.1 | 7.6 |
| Lean Withholding -75% at Gelling | 75 | 201.5 | 412.2 | 59.5 | 788.4 | 43.4 | 25.6 | 11.5 |

| upstream_tier | target_fill_bcm | gelling_180d_lean_bcm | pct_of_gelling_180d_lean_if_filled_in_dry_season | pct_of_pasighat_180d_lean_if_filled_in_dry_season |
| --- | --- | --- | --- | --- |
| 5.5 BCM Regulating Dam | 5.5 | 12.54 | 43.9 | 25.4 |
| 7.0 BCM Regulating Dam | 7.0 | 12.54 | 55.8 | 32.3 |
| 16.0 BCM Upper Media Tier | 16.0 | 12.54 | 127.6 | 73.9 |

## 4. Why Building SUMP as a 'Water Bomb' Shield Is Contested
| dimension | govt_rationale | empirical_counter_risk |
| --- | --- | --- |
| Flood Cushion vs. Hydropower Pool Conflict | 9.2 BCM live storage (~280-300 m dam, 11,000-11,200 MW; survey stage) acts as flood-defense buffer against Medog surge. | Top-20 m active zone = only 2.78-3.09 BCM out of 15.16-18.26 BCM total; if kept near FRL for 11 GW power, cushion = 0.0 days and sudden surges force emergency spillway amplification. |
| Coarse Sediment Accumulation (Brune Decay) | Large canyon reservoir provides multi-decade flood-attenuation capacity. | At 210-250 Mt/yr load (86-91% trap eff.), total storage decays 46.8%-54.9% by Yr 50 (6.84-9.71 BCM left); top-20 m cushion shrinks to 1.25-1.65 BCM while starving D'Ering (11,369 ha chapori). |
| Seismic Zone V & Compound GLOF Exposure | Single massive concrete/rockfill barrier intercepts upstream flood waves. | 15 M4.5+ quakes <=50 km & 72 (7 >=M6.0, max M6.35) <=100 km of SUMP; 7,694 lakes (+33.95%) & 94 GLOFs upstream create single-point dam-failure hazard. |
| Displacement & Land-for-Land Arable Deficit | Resettlement & compensation offset local submergence impacts. | Submerges 14,099-14,931 WorldPop, 10,005-11,064 bldgs, 405.8-416.9 ha crop (31.8% of district); only 6 >=10 ha arable blocks (301.3 ha = 0.72x-0.74x deficit). |
| Grid Demand & Evacuation Mismatch (GridSFM) | 11,000-11,200 MW supplies national renewable peak capacity. | 11 GW = 2.68x NER peak (~4.1-4.3 GW) & 55x Arunachal peak (0.20 GW); wet-monsoon injection causes 349.2% Siliguri neck overload (9 branches, N-1 fail without dedicated +/-800 kV HVDC). |

## 5. Five Solutions & Drawbacks Mapped Together
| ID | Solution Pathway | Potential & Verified Strengths | Drawbacks, Constraints & Systemic Gaps |
| --- | --- | --- | --- |
| (a) | SUMP Mega-Dam (11,000-11,200 MW; 280-300 m; ~9.2 BCM target) | Substantial peak generation & 2.78-3.09 BCM top-20 m active cushion (holds +40% surge ~2.6-3.1 d IF held empty). | 0.0 d cushion if held full (amplifies emergency spill); 46.8-54.9% Yr-50 siltation loss; 14,931 WorldPop / 11,064 bldgs submerged; 0.72x arable deficit; 349.2% Siliguri overload; Zone V single-point risk. |
| (b) | Smaller / Run-of-the-River / Distributed Hybrid (15-30 m RoR + Solar/PHS) | Cuts exposure -94.8% (777 WorldPop, 543 bldgs, 51.6 ha crop); passes monsoon sediment; 100% N-1 GridSFM feasible. | Negligible multi-day surge storage (<0.2 BCM pondage); cumulative 44-project basin fragmentation, long headrace tunnels & gorge muck instability; blocks tributary fish hatcheries/spawning; <25 MW EIA/public-hearing exemption loopholes. |
| (c) | High Raised Embankments & Bank-Side Turbines (Pasighat-Geku-Tuting-Gelling) | Zero full-valley submergence; protects alluvial towns along Siang HAND<=5m (556.5 km2; 39,802 WorldPop) while allowing modular hydrokinetic/bank-side generation. | Extreme canyon slope limits in Geku-Tuting-Gelling gorge (median 28.1°, p90 41.3°, 59.2% >25° vs Pasighat fan median 24.3°); 40.96 km GEM faults <=10 km; boulder/coarse sediment abrasion & overtopping risk during Medog breach waves. |
| (d) | Non-Structural Flood Mgmt, Border SAR/Radar (Gelling, Bishing, Tuting) & TEIA Diplomacy | 0 ha reservoir submergence; safeguards 66,310 WorldPop & 40,975 bldgs in HAND<=10m via border radar/SAR/SWOT/gauges at Gelling, Bishing & Tuting + HAND zoning + India-China telemetry/TEIA. | Zero physical flood peak attenuation against unannounced upstream dam/landslide breaches (~45-97 km Medog-Gelling travel gives only ~1-4 hr warning); depends on bilateral political will & real-time data sharing (currently Unverified / Not Publicly Disclosed). |
| (e) | Community Consent (FPIC / Kebang) & Customary Rehabilitation Packages | Anchors decisions in Adi/Galo Kebang village governance & FPIC; explicitly values unmapped customary jhum, Ayung fisheries, Mithun grazing commons & sacred epum groves (conservative lower-bound floor). | Cannot physically manufacture flat alluvial arable land in Upper Siang (301.3 ha >=10 ha vs 416.9 ha lost = 0.72x); cash compensation fails to replace multi-generational territorial commons & triggers conflict if bypassed. |

*Note: Remote biophysical totals represent a conservative lower-bound floor and exclude unmapped customary jhum shifting cultivation, Ayung community fisheries, Mithun free-range grazing commons, and sacred epum groves.*
