# GridSFM & North East India (NER) — SUMP Grid, Demand & Multi-Order Impact Analysis

> **Modeling & Verification Transparency:** `GridSFM` runtime = `Fallback DC-OPF (torch/gridsfm/Julia/HF checkpoint absent; 16-bus <500-bus OOD)`. Public demand anchors (NER peak ~4.10 GW, Assam ~2.73 GW, Arunachal Pradesh ~0.20 GW, NER solar <1 GW) are separated from stylized 16-bus EHV network parameters solved via deterministic DC-OPF (`scipy.optimize.linprog`). Per `microsoft/GridSFM/model/README.md`, `GridSFM-Open` neural surrogate requires >=500 buses and fine-tuning for Himalayan topologies.

## 1. NER Grid & Evacuation Scenario Comparison (DC-OPF Testbed)
| Scenario | Proposed Upper Siang MW | Ratio to NER Peak (4.1 GW) | Ratio to AR Peak (0.2 GW) | Exported via Siliguri (MW) | Max Corridor Loading (%) | Overloaded Branches | DC-OPF Thermal Feasible | N-1 Corridor Feasible | Solver / Notes |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1. NER Baseline (Current ~4.1 GW Peak) | 0 | 0.00x | 0.0x | 1400.0 | 73.3 | 0 | Yes | Yes | Existing NER hydro/gas; zero SUMP |
| 2. SUMP Mega-Dam (Wet Monsoon 11 GW, Existing Grid) | 11000 | 2.68x | 55.0x | 12400.0 | 349.2 | 9 | No (Overload) | No (Contingency Fail) | Forced 11 GW must-run; existing Siliguri ~4.2 GW corridor |
| 3. SUMP Mega-Dam (Dry Winter ~3.1 GW Lean Inflow) | 3100 | 0.76x | 15.5x | 4200.0 | 100.0 | 0 | Yes | Yes | Winter lean discharge (~28% PLF); export line underutilized |
| 4. Modular RoR Cascade (4.4 GW Staged, 15-30 m Head) | 4400 | 1.07x | 22.0x | 4950.0 | 100.0 | 0 | Yes | Yes | Staged RoR + modest 400 kV reinforcement |
| 5. Distributed Hybrid (3.5 GW RoR + 1.5 GW Solar + 1 GW PHS) | 3500 | 0.85x | 17.5x | 4950.0 | 100.0 | 0 | Yes | Yes | Dry-season NER solar + pumped hydro complementarity |

## 2. 1st-, 2nd-, and 3rd-Order Effects Matrix (SUMP Mega-Dam vs. Modular / Hybrid)
| Order | Dimension | SUMP Mega-Dam (11,000 MW) | Modular RoR / Hybrid (3.5-5.5 GW) | Evidence / Source |
| --- | --- | --- | --- | --- |
| 1st-Order (Direct Power Flow) | Capacity vs. Regional Demand | 2.68x NER peak (4.1 GW); 55x Arunachal peak (0.20 GW); 6.9-8.9 GW must exit NER. | 0.85x-1.34x NER peak; staged absorption inside NER + moderate ER export. | Public NER/AR Peak Benchmarks + DC-OPF Testbed |
| 1st-Order (Direct Power Flow) | Corridor Thermal & N-1 Feasibility | Max branch load 349.2% (Infeasible on existing Siliguri neck; demands multi-GW +-800 kV HVDC). | Max branch load 100.0%-100.0% (N-1 feasible with staged 400 kV lines). | GridSFM .pyg.json Schema + DC-OPF N-1 Sweep |
| 2nd-Order (System & Market) | Seasonal Hydro Variability & Asset Utilization | Top-20 m active storage (3.09 BCM) vs. 115.3 BCM/yr inflow; winter lean flow leaves ~7-8 GW export lines underutilized. | NER solar (<1 GW today -> 1.5+ GW) + pumped hydro offsets dry-winter hydro deficit & cuts curtailment. | Module 1 E-A-V Curve + NER Solar Baseline |
| 2nd-Order (System & Market) | Sedimentation & Multi-Decade Firm Capacity | 50-yr Brune decay (210-250 Mt/yr) erodes 46.8%-54.9% total storage, compressing peaking & flood cushion. | Low-head RoR gates pass monsoon sediment; modular units allow phased refurbishment without single-dam lock-in. | Module 1 Brune Decay Simulation |
| 3rd-Order (Spatial & Policy) | Population, Buildings & Cultivation Loss | 14,931 WorldPop, 11064 unique buildings, 416.9 ha crop (31.8% of dist.), 0.72x resettlement ratio. | 777 WorldPop (-94.8%), 543 unique buildings, 51.6 ha crop (-87.6%). | Modules 2, 4 & 6 + Deduplicated Footprints |
| 3rd-Order (Spatial & Policy) | Seismic Zone V, GLOF & Single-Point Concentration | 72 M4.5+ quakes (7 M6.0+) in 100 km; 7,694 upstream lakes (+34.0% area) & 94 GLOFs; single 11 GW outage risk. | Distributed generation diversifies seismic/GLOF failure risk across multiple smaller barrages & solar/storage nodes. | Module 4 USGS/HMA/HMAGLOFDB + GridSFM Risk Audit |
