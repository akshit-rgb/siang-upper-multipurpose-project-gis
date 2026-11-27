# China's Yarlung Tsangpo / Medog Hydropower Complex: Transboundary Impact Audit for Arunachal Pradesh & the Siang Corridor

> **Methodology & Zero-Fabrication Standard:** Spatial metrics computed in `EPSG:7757` (state/Siang basin), `EPSG:32646` (corridor faults/buffers), and native `EPSG:4326` (`float64`, `-99999` masked) for `WorldPop 2026`. Missing local datasets north of the border are flagged `N/A (Not Present)`; non-public Chinese engineering/operational rules are explicitly flagged `Unverified / Not Publicly Disclosed`.

## 1. Provenance, Operational Unknowns & Local Dataset Coverage Audit
| category | item | value_or_status | evidence_status | source_or_gap |
| --- | --- | --- | --- | --- |
| Upstream Public/Observed | Yarlung Great Bend Hydro-Topography | Mainling->Namcha Barwa->Medog->Gelling = 48.0 km Medog-Gelling (~45 km border proximity); COP30 drop ~2,650+ m from bend entry to Gelling | Observed (Local HydroRIVERS v10 & COP30) | HydroRIVERS_v10_as.gdb + cop30_arunachal.vrt |
| Upstream Public/Observed | Medog Complex Concept & Scale | Multi-station cascade / Great Bend tunnel concept; ~1.2 trillion yuan (~$168B), ~60 GW / ~300 TWh/yr reported class | Publicly Reported (Aggregate Only) | Official Chinese announcement & public media disclosures |
| Upstream Public/Observed | Transboundary Inflow at Gelling | 2,879.0 m3/s (90.85 BCM/yr; 57.4% of Pasighat flow) | Observed / Modeled (HydroRIVERS v10) | HydroRIVERS_v10_as.gdb (HYRIV_ID 40721619) |
| Upstream Operational Unknown | Individual Dam Heights & Live Storage | Unverified / Not Publicly Disclosed | Unverified / Not Publicly Disclosed | No public DPR / engineering blueprint released; scenario ranges tested parametrically |
| Upstream Operational Unknown | Reservoir Rule Curves & Peaking Schedule | Unverified / Not Publicly Disclosed | Unverified / Not Publicly Disclosed | Seasonal withholding vs. hydropeaking dispatch not disclosed |
| Upstream Operational Unknown | Sediment Flushing / Sluicing Rules | Unverified / Not Publicly Disclosed | Unverified / Not Publicly Disclosed | Critical for downstream 'hungry water' vs. flushing pulse risk; tested parametrically |
| Upstream Operational Unknown | Real-Time Gauge Releases & Emergency Drawdown | Unverified / Not Publicly Disclosed | Unverified / Not Publicly Disclosed | No automated cross-border telemetry feed in public domain |
| Local Coverage Audit | COP30 DEM Coverage North of 30.00 deg N | N/A (Not Present) north of 30.0001 N (covers Great Bend up to 29.90 N) | Partial (Active <= 30 N; N/A > 30 N) | cop30_arunachal.vrt ends at 30.0001 N |
| Local Coverage Audit | HydroBASINS L6 Shapefile | N/A (Not Present) | N/A (Not Present) locally; HydroRIVERS upstream trace used | yarlung_upstream_gelling_32646.gpkg & arunachal_5basins_7757.gpkg used |
| Local Coverage Audit | Sentinel-1 VV/RTC Flood Anomaly | N/A (Not Present - Non-overlapping GEE tiles) | N/A (Not Present) | JRC GSW v1.4 & Sentinel-2 NDWI used as open optical/water alternatives |
| Local Coverage Audit | WorldPop / SOI / Buildings / HAND / WorldCover (Tibet Upstream) | N/A (Not Present) north of Arunachal border | Active in Arunachal Pradesh; N/A (Not Present) in Tibet | Local layers clipped to Arunachal Pradesh extent |
| Local Coverage Audit | Transboundary Faults, USGS Quakes, HMA Lakes & HMAGLOFDB | Active across full Namcha Barwa-Medog-Siang corridor | Active (Transboundary) | gem_active_faults.geojson, USGS ComCat, HMA 2016-2024, HMAGLOFDB v4.0 |

## 2. Transboundary River Network Link (Mainling -> Medog -> Gelling -> SUMP -> Pasighat -> Assam)
- **Continuous `HydroRIVERS v10` Trace:** `638.5 km` (`389` connected reaches); Medog-to-Gelling border reach = `48.0 km`; Gelling-to-SUMP Axis = `143.8 km`; SUMP-to-Pasighat = `100.8 km`.
- **Runoff Split:** Tibetan inflow at Gelling = `2,879.0 m3/s` (`90.85 BCM/yr`, **`57.4%`** of Pasighat discharge). Between Gelling and Pasighat (`+14,515 km2`, only `5.7%` of basin area), Arunachal monsoon catchments add **`+2,137.2 m3/s`** (`+67.45 BCM/yr`, **`42.6%`** of Pasighat flow), driven by intense orographic rainfall (`IMD 2020–2025`: 1-day basin max `94.4 mm`, 3-day max `238.6 mm`).
- **Observed `NASA SWOT RiverSP` Stage (`3/9` phase-consistent reaches):** Yarlung-Siang Entry (`504.09 m` median WSE, `13.96 m` range), Upper Siang (`427.08 m`, `11.69 m` range), Pasighat Outflow (`144.81 m`, `8.63 m` range, `1,598.8 m` median width).

| node | jurisdiction | chain_km_from_mainling | dis_av_cms | annual_bcm | upland_skm | cop30_channel_elev_m |
| --- | --- | --- | --- | --- | --- | --- |
| Mainling (Upper Reach) | Tibet (CN) | 0.0 | 1180.9 | 37.27 | 184956.0 | 2928.0 |
| Pe / Great Bend Entry | Tibet (CN) | 92.87 | 1654.8 | 52.22 | 204860.2 | 2915.0 |
| Namcha Barwa Apex | Tibet (CN) | 144.14 | 1682.0 | 53.08 | 205593.7 | 2480.2 |
| Medog County Seat | Tibet (CN) | 292.17 | 2784.1 | 87.86 | 239531.4 | 693.0 |
| Gelling (Border Entry) | Arunachal (IN) | 340.15 | 2879.0 | 90.85 | 241153.0 | 585.8 |
| Yingkiong | Arunachal (IN) | 465.97 | 3494.6 | 110.28 | 246401.1 | 273.2 |
| SUMP Dam Axis (Parong) | Arunachal (IN) | 483.99 | 3631.4 | 114.6 | 246616.4 | 244.4 |
| Pasighat (Foothill Exit) | Arunachal (IN) | 584.81 | 5016.2 | 158.3 | 255667.8 | 146.5 |
| D'Ering WLS Confluence | Arunachal (IN) | 607.28 | 5014.6 | 158.25 | 255823.9 | 124.5 |
| Assam Brahmaputra Join | Assam (IN) | 635.76 | 5018.5 | 158.37 | 256360.8 | 112.0 |

## 3. Flow, Surge & Sediment Sensitivity Scenarios (Parametric — Upstream Ops Unverified)
### 3A. Lean/Dry-Season Withholding Scenarios (Parametric 28% Winter Flow Proxy)
| scenario | gelling_cut_pct | gelling_flow_cms | sump_inflow_cms | sump_drop_pct | pasighat_flow_cms | pasighat_drop_pct |
| --- | --- | --- | --- | --- | --- | --- |
| Lean-Season Withholding -0% at Gelling (Parametric) | 0 | 806.1 | 1022.8 | 0.0 | 1404.5 | 0.0 |
| Lean-Season Withholding -15% at Gelling (Parametric) | 15 | 685.2 | 901.8 | 11.8 | 1283.6 | 8.6 |
| Lean-Season Withholding -30% at Gelling (Parametric) | 30 | 564.3 | 780.9 | 23.6 | 1162.7 | 17.2 |
| Lean-Season Withholding -50% at Gelling (Parametric) | 50 | 403.1 | 619.7 | 39.4 | 1001.5 | 28.7 |

### 3B. Monsoon / Sudden Release Surges vs. SUMP Top-20 m Active Cushion
| scenario | surge_above_gelling_mean_pct | added_discharge_cms | added_volume_bcm_per_day | days_absorbed_300m_yr0_empty | days_absorbed_300m_yr50_empty | days_absorbed_280m_yr0_empty | days_absorbed_280m_yr50_empty | days_absorbed_if_full_pool |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| +20% Peaking Surge | 20 | 575.8 | 0.05 | 62.2 | 33.1 | 55.8 | 25.2 | 0.0 |
| +40% Monsoon Release | 40 | 1151.6 | 0.099 | 31.1 | 16.5 | 27.9 | 12.6 | 0.0 |
| +75% Emergency Drawdown | 75 | 2159.2 | 0.187 | 16.6 | 8.8 | 14.9 | 6.7 | 0.0 |

### 3C. Sediment Alteration: 'Hungry Water' Trapping vs. Flushing Pulses (300 m FRL Brune Model)
| regime | sediment_load_mt_yr | yr0_total_bcm | yr50_remaining_bcm | yr50_storage_lost_pct | downstream_geomorph_note |
| --- | --- | --- | --- | --- | --- |
| Baseline (No Upstream Trap, 230 Mt/yr) | 230.0 | 18.26 | 9.62 | 47.3 | Existing SUMP audit baseline |
| Moderate Upstream Trap (-35% -> 149.5 Mt/yr, Hungry Water) | 149.5 | 18.26 | 12.61 | 31.0 | Slower SUMP siltation; channel incision & D'Ering sandbar starvation |
| High Upstream Trap (-60% -> 92.0 Mt/yr, Severe Hungry Water) | 92.0 | 18.26 | 14.77 | 19.1 | Severe downstream bed scouring below Gelling & Pasighat |
| Episodic Flushing / Landslide Pulse (+50% -> 345.0 Mt/yr) | 345.0 | 18.26 | 5.51 | 69.8 | Transient high turbidity, turbine abrasion, rapid reservoir siltation |

## 4. Compound Geohazards Along the Medog–Gelling–Siang Corridor
- **Seismic Zone V & Faults:** `0.0 km` of `GEM` active faults within `25 km` (`110.88 km` within `50 km`) of the Namcha Barwa–Medog–Gelling–SUMP axis; `94` USGS M4.5+ earthquakes (`5` `>= M6.0`, max `M6.4` — including the `2017-11-17 M6.40` Mainling/Nyingchi earthquake) within `100 km` of Medog, plus `72` M4.5+ (`7` `>= M6.0`) within `100 km` of SUMP.
- **Glacial Lakes & GLOFs:** `7,694` glacial lakes (`504.98 km2`, **`+33.95%`** expansion since 2016–2017) and `94` historical GLOFs upstream of Gelling, of which `2,260` lakes (`163.03 km2`) and `21` GLOFs sit directly in the Lower Yarlung (Nyingchi–Namcha Barwa–Medog) sector.
- **Breach Wave Screening:** A `50 MCM` severe GLOF equals `1.6%` of SUMP 300 m Year-0 active cushion (`3.09 BCM`), and a `300 MCM` Sedongpu-class landslide-dam breach wave equals `9.7%` — absorbable *only* if the top-20 m buffer is kept drawn down rather than full for peak power.

## 5. Downstream Arunachal Pradesh Siang Corridor Exposure (`EPSG:7757` & Native `EPSG:4326`)
| district | siang_basin_area_km2 | hand_le_5m_km2 | hand_le_10m_km2 | worldpop_2026_in_basin | worldpop_hand_le_5m | worldpop_hand_le_10m | soi_2011_pop_in_basin |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Upper Siang | 6695.9 | 125.49 | 138.14 | 39551.0 | 916.0 | 1098.0 | 35320.0 |
| Siang | 3390.9 | 81.25 | 96.65 | 59310.0 | 5994.0 | 9628.0 | 37934.0 |
| East Siang | 1567.8 | 217.04 | 399.82 | 154974.0 | 17328.0 | 33307.0 | 69881.0 |
| Lower Siang | 401.8 | 15.2 | 19.58 | 7316.0 | 652.0 | 1075.0 | 7153.0 |
| Shi Yomi | 2606.3 | 55.94 | 62.71 | 17066.0 | 4269.0 | 4783.0 | 13310.0 |

- **Basin-Wide Siang Totals:** `HAND <= 5 m` covers `556.55 km2` (`39,802` WorldPop, `24,497` unique buildings, `6,101.7 ha` cropland); `HAND <= 10 m` covers `807.79 km2` (`66,310` WorldPop, `40,975` unique buildings, `11,266.3 ha` cropland). Downstream `D'Ering Memorial WLS` (`20,231.8 ha`) contains `11,369.4 ha` of *chapori* sandbars and `2,452.1 ha` of dry-season channels.

*Note: Remote biophysical totals represent a conservative lower-bound floor and exclude unmapped customary jhum shifting cultivation, Ayung community fisheries, Mithun free-range grazing commons, and sacred epum groves.*

## 6. Arunachal Pradesh Policy Response Trade-Off Comparison
| Policy Option | Hydrological Buffer Potential | Displacement & Land Impact | Geohazard & Sediment Risk | Governance & Community Acceptance |
| --- | --- | --- | --- | --- |
| (a) SUMP Mega-Dam (11,000-11,200 MW; 9.2 BCM target / 15.2-18.3 BCM COP30) | Top-20 m active = 2.78-3.09 BCM (absorbs ~1.9-10.3 days of +40% to +75% upstream surge IF held empty; 0 days if held full). Decays 46.8%-54.9% in 50 yr under 210-250 Mt/yr sediment. | 14,099-14,931 WorldPop; 10,005-11,064 unique bldgs; 405.8-416.9 ha crop (0.72x-0.74x land deficit); 192.3-217.0 km roads. | High single-point concentration: 72 M4.5+ quakes (7 M6.0+) within 100 km; 7,694 lakes (+34.0%) & 94 GLOFs upstream; 86%-91% Brune sediment trapping starves D'Ering (11,369 ha chapori). | Low community acceptance (submerges Yingkiong Nt, Simong, Pugging, Gette, Pekong & unmapped jhum/epum/Ayung); 349.2% Siliguri grid overload (N-1 fail without dedicated +/-800 kV HVDC). |
| (b) Modular RoR Cascade / Phased Hybrid (15-30 m head; 3.5-4.4 GW + Solar/PHS) | Negligible multi-day flood storage (<0.2 BCM pondage); cannot absorb major Medog dam-breach waves alone; reduces dry-season hydro dependency via 1.5 GW NER solar + 1.0 GW PHS complementarity. | 777 WorldPop (-94.8% vs 300 m); 543 unique bldgs (-95.1%); 51.6 ha crop (-87.6%); 24.5 km roads (-88.7%). | Low-head barrage gates pass monsoon sediment (~0% long-term trap decay, preserves D'Ering chapori sandbars); distributed stations avoid single-point 11 GW Zone V/GLOF failure. | Moderate-High acceptance (avoids district HQ & major Adi village submergence); 100.0% thermal & N-1 feasible on staged 400 kV grid without Siliguri HVDC bottleneck. |
| (c) Non-Structural & Basin-Wide Measures (Telemetry, SWOT/SAR, HAND Zoning, Diplomacy) | No artificial storage volume; cuts residual flood loss via lead-time warning & floodplain zoning across 556.5 km2 (HAND<=5m) / 807.8 km2 (HAND<=10m). | Zero reservoir submergence (0 ha, 0 bldgs); directly protects 39,802 residents & 24,497 bldgs in Siang HAND<=5m (66,310 / 40,975 in <=10m). | Zero dam-induced 'hungry water' scouring or reservoir-triggered seismicity; continuous SWOT/Sentinel-2/seismic monitoring of Namcha Barwa-Medog landslide dams & HMA glacial lakes. | Highest local & ecological acceptance (full preservation of jhum, Ayung fisheries, Mithun commons, epum groves, D'Ering WLS); requires sustained India-China hydrological data transparency. |
