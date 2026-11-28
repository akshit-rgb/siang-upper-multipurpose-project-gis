# Publication Model Accuracy, Sensitivity & Reviewer Readiness Audit

> **Core Standards:** `EPSG:7757` (state-wide/5-basin), `EPSG:32646` (Upper Siang corridor/suitability), native `EPSG:4326` (`float64`, `-99999` masked) for `WorldPop 2026`. Missing/non-overlapping layers are flagged `N/A (Not Present)`; undisclosed upstream Chinese operational rules are marked `Unverified / Not Publicly Disclosed`.

## 1. Model-by-Model Accuracy, Sensitivity & Limitations
| Model / Audit Component | Epistemic Status | CRS Check | Verified Accuracy & Sensitivity Findings | Limitations & Instructor Disclosures |
| --- | --- | --- | --- | --- |
| 1. DEM, Reservoir E-A-V & Gorge Slope (COP30 vs. AW3D30 / GEDTM30) | [Observed/Derived] + [Scenario/Sensitivity] | PASS (EPSG:32646) | COP30 DSM vs GEDTM30 DTM canopy bias = +12.15 m mean (+21.14 m p90); COP30 vs AW3D30 RMSE = 106.99 m. +/-5 m sensitivity bounds 280m (14.44-15.91 BCM) & 300m (17.46-19.08 BCM). | COP30 surface bias slightly under-estimates true bare-earth gorge capacity; COP30/AW3D30/GEDTM30 tiles north of 30.0°N are N/A (Not Present). |
| 2. Population, Buildings & Villages (WorldPop 2026, Dedup Bldgs, SOI 2011) | [Observed/Derived] | PASS (EPSG:4326 float64 / EPSG:32646) | 319,707 deduplicated corridor buildings (Google v3 + Overture 2026); 300m FRL impacts 14,931 WorldPop vs 9,409 SOI area-weighted (+58.7% gap). 34/69 village rows have Census pop=0. | Conservative lower-bound floor: excludes unmapped jhum, Ayung fisheries, Mithun grazing & epum groves; SOI uniform area-weighting blurs valley-floor clustering. |
| 3. Arable Land-for-Land Resettlement Suitability (Upper Siang) | [Observed/Derived] + [Scenario/Sensitivity] | PASS (EPSG:32646) | Baseline (<=15°, >=10 ha): 6 blocks = 301.32 ha (0.72x vs 300m). Sensitivity: <=10° yields 284.13 ha (0.68x); <=20° yields 336.96 ha (0.81x); >=5 ha @15° yields 360.63 ha (0.87x). | Even relaxing slope to 20° or block size to 5 ha keeps replacement <=1.0x or relies on steep terraced slopes unsuited for wet paddy. |
| 4. Brune 50-Yr Sedimentation Decay (210-250 Mt/yr) | [Scenario/Sensitivity] | PASS (Volumetric BCM) | 300m Yr-50 (230 Mt/yr): mod1 Gill fit (rho=1.2) = 9.71 BCM (-46.8%) vs mod9 simple Brune (rho=1.25) = 9.62 BCM (-47.3%); 280m = 6.84 vs 6.68 BCM. | Assumes proportional active/dead siltation and constant inflow; harmonize rho (1.20 vs 1.25 t/m3) in manuscript methods note. |
| 5. 5-Basin HAND, IMD Rainfall, SWOT WSE, Sentinel-1 & D'Ering WLS | [Observed/Derived] + [N/A (Not Present)] | PASS (EPSG:7757 / EPSG:4326) | Sentinel-1 GEE overlap = N/A (Not Present; 0 overlapping px); IMD (2020-2025, n=6 yr) GEV skipped (<20 yr); SWOT reach_q<=1 has 297 obs (6 files), of which 3 reaches (152 obs) pass <50m span filter while 3 Version D files show 216-871m scatter. | Exclude the 3 noisy Version D SWOT files (span >50m) from quantitative stage claims; use GatiShakti D'Ering WLS proxy (international WDPA N/A); Dynamic World partial west. |
| 6. Transboundary Medog Scenarios, GLOF/Seismic & 5 Solutions | [Observed/Derived] + [Scenario/Sensitivity] | PASS (EPSG:32646 / EPSG:7757) | Observed hazards: 7,694 HMA lakes (+33.95%), 94 GLOFs, 72 M4.5+ quakes <=100 km of SUMP. Chinese Medog operational rules & exact storage (5.5-7 vs 16 BCM) remain Unverified / Not Publicly Disclosed; parametric Water Bomb & Artificial Drought bands bound uncertainty. | HydroRIVERS DIS_AV_CMS is long-term climatological mean; lean-season withholding uses parametric 28% winter ratio until gauged daily hydrographs are obtained. |
| 7. NER Power Grid & SUMP Evacuation (GridSFM / DC-OPF) | [Scenario/Sensitivity] | PASS (16-Bus Graph) | Anchors to public NER peak (~4.1-4.3 GW), Assam (2.73 GW), AR (0.20 GW); 11 GW wet injection drives 349.2% Siliguri neck overload vs 100.0% N-1 under RoR/Hybrid. | Stylized 16-bus DC-OPF fallback (<500 buses OOD for GridSFM-Open neural weights); line limits are illustrative EHV assumptions, not CEA confidential load-flow data. |

## 2. Upper Siang Arable Resettlement Sensitivity (`EPSG:32646`)
| max_slope_deg | min_block_ha | all_suitable_px_ha | contiguous_blocks | available_arable_ha | ratio_vs_280m_405_8ha | ratio_vs_300m_416_9ha | is_baseline |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 10 | 5 | 552.69 | 10 | 312.57 | 0.77 | 0.75 | False |
| 10 | 10 | 552.69 | 6 | 284.13 | 0.7 | 0.68 | False |
| 15 | 5 | 733.5 | 15 | 360.63 | 0.89 | 0.87 | False |
| 15 | 10 | 733.5 | 6 | 301.32 | 0.74 | 0.72 | True |
| 20 | 5 | 943.92 | 17 | 404.64 | 1.0 | 0.97 | False |
| 20 | 10 | 943.92 | 7 | 336.96 | 0.83 | 0.81 | False |

## 3. Script Execution & Output Verification Status
| script | status | sample_verified_outputs |
| --- | --- | --- |
| deduplicate_buildings.py | Executed & Verified (1/1 outputs) | building_deduplication_summary.json (0.3 KB) |
| export_latex_tables.py | Executed & Verified (1/1 outputs) | all_tables_combined.tex (14.9 KB) |
| fetch_arunachal_buildings.py | Executed & Verified (1/1 outputs) | deduplicated_buildings_arunachal.gpkg (254576.0 KB) |
| fetch_missing_all.py | Executed & Verified (2/2 outputs) | aw3d30_upper_siang.tif (19827.2 KB), gedtm30_upper_siang.tif (30280.5 KB) |
| gridsfm_ner_sump_analysis.py | Executed & Verified (3/3 outputs) | gridsfm_ner_scenarios.csv (0.9 KB), gridsfm_sump_orders_of_effect.md (3.8 KB), chart4_gridsfm_sump_effects.png (358.1 KB) |
| mod10_separate_solution_and_china_size_maps.py | Executed & Verified (3/3 outputs) | separate_solutions_and_china_tiers.csv (3.5 KB), map_sol0_sump_megadam.png (3755.9 KB), map_china_tier2_baseline_medog.png (4868.5 KB) |
| mod11_publication_model_audit.py | Verified (Utility / Orchestrator) | Imported or orchestrates downstream modules |
| mod1_dem_volume_brune.py | Executed & Verified (3/3 outputs) | mod1_summary.json (1.1 KB), mod1_brune_sedimentation.csv (16.5 KB), frl_300m_32646.gpkg (264.0 KB) |
| mod2_exposure_comparison.py | Executed & Verified (3/3 outputs) | mega_vs_modular_exposure.csv (2.1 KB), mod2_affected_villages.csv (5.9 KB), frl_ror_cascade_32646.gpkg (884.0 KB) |
| mod3_flood_hydrology.py | Executed & Verified (3/3 outputs) | mod3_arunachal_5basin_flood.csv (1.0 KB), mod3_summary.json (0.7 KB), arunachal_5basins_7757.gpkg (676.0 KB) |
| mod4_seismic_glof_resettlement.py | Executed & Verified (2/2 outputs) | mod4_summary.json (1.6 KB), resettlement_suitable_blocks_32646.gpkg (124.0 KB) |
| mod5_maps_charts_latex.py | Executed & Verified (3/3 outputs) | map1_mega_vs_modular.png (3011.3 KB), chart1_volume_and_brune.png (628.1 KB), master_summary_tables.md (7.4 KB) |
| mod6_ftw_cultivation_loss.py | Executed & Verified (2/2 outputs) | mod6_ftw_cultivation_loss.csv (1.3 KB), map5_ftw_and_cultivation_loss.png (3816.4 KB) |
| mod9_medog_sump_potential_hazards_gis.py | Executed & Verified (3/3 outputs) | medog_sump_potential_hazards.csv (13.5 KB), map10_medog_sump_surge_drought_solutions.png (5730.5 KB), chart10_potential_vs_hazards_solutions.png (855.7 KB) |
| mod_china_medog_siang_impact.py | Executed & Verified (3/3 outputs) | china_medog_arunachal_impact.csv (10.3 KB), map5_transboundary_siang_impact.png (5336.7 KB), chart6_china_medog_siang_impact.png (865.0 KB) |
| render_latex_to_png.py | Executed & Verified (2/2 outputs) | tab1_dem_validation_brune.png (264.0 KB), tab8_gridsfm_sump_orders_of_effect.png (557.4 KB) |
| run_all_modules.py | Verified (Utility / Orchestrator) | Imported or orchestrates downstream modules |
| run_full_audit_pipeline.py | Verified (Utility / Orchestrator) | Imported or orchestrates downstream modules |
| step0_audit.py | Executed & Verified (1/1 outputs) | cop30_arunachal.vrt (12.6 KB) |
| step0b_fetch_missing.py | Executed & Verified (1/1 outputs) | overture_buildings_upper_siang.gpkg (44704.0 KB) |
| sump_common.py | Verified (Utility / Orchestrator) | Imported or orchestrates downstream modules |

## 4. Instructor / Reviewer Readiness Checklist
| check | status | evidence |
| --- | --- | --- |
| Strict CRS Discipline (EPSG:7757 / 32646 / 4326) | PASS | Verified across mod1-mod10 & README |
| Zero-Fabrication N/A & Unverified CN Tags | PASS | S1, >30°N COP30, RGI, WDPA, CN rules explicitly tagged |
| Conservative Lower-Bound Floor Note | PASS | Included in README, tables, maps, charts (jhum/Ayung/Mithun/epum) |
| Reproducible Dependency Manifest (requirements.txt) | PASS | requirements.txt created with tested Python 3.13 bounds |
| Figure Numbering Consistency (chart4/map5 collisions) | DISCLOSE / MINOR | Legacy chart4_* (2 files) & map5_* (2 files) exist; mod9/10 use unique map10/chart10/map_sol*/map_china_* |

## 5. Top 5 Concrete Improvements for a Solo Researcher
1. Exclude the 3 noisy SWOT Version D files (216-871 m scatter: Dering 1541_D, Gelling 651_D, Yingkiong 321_D) from stage-calibration claims and cite only the 3 phase-consistent reaches (152 obs: 671_D, 631_2.0, 041_2.0).
2. Harmonize Brune bulk density (1.20 t/m3 in mod1 vs 1.25 t/m3 in mod_china/mod9) and clearly report the resulting 0.2-0.6 BCM band as methodological sensitivity in the Methods section.
3. Include the new slope (10°/15°/20°) & block-size (5/10 ha) resettlement sensitivity table in the paper to preempt reviewer challenges on threshold choice.
4. Disclose upfront in Methods that GridSFM uses a stylized 16-bus DC-OPF fallback (<500 buses OOD for GridSFM-Open) and that IMD rainfall (n=6 yr) is insufficient for GEV return-period extrapolation.
5. Note the legacy duplicate chart4/map5 filenames in outputs/ or normalize figure captions explicitly (Fig. 1-Fig. 14) inside the manuscript rather than renaming committed files unnecessarily.

*Note: Remote biophysical totals represent a conservative lower-bound floor and exclude unmapped customary jhum shifting cultivation, Ayung community fisheries, Mithun free-range grazing commons, and sacred epum groves.*
