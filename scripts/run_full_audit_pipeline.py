from __future__ import annotations

import subprocess
import sys
from pathlib import Path

PY = sys.executable
SCRIPTS = Path(__file__).resolve().parent
SCRATCH_MERGE = Path(
    r"C:\Users\akshi\.gemini\antigravity-cli\brain\e9968cdf-32aa-4758-aa58-c28d898c337d\scratch\merge_local_ov2026_into_ar.py"
)

STEPS = [
    ("Enrich State-Wide Buildings", SCRATCH_MERGE),
    ("Step 0 Folder Audit & VRT Rebuild", SCRIPTS / "step0_audit.py"),
    ("Module 1: DEM Volume & Brune", SCRIPTS / "mod1_dem_volume_brune.py"),
    ("Module 2: Mega vs Modular Exposure", SCRIPTS / "mod2_exposure_comparison.py"),
    ("Module 3: 5-Basin HAND Flood, D'Ering & SWOT", SCRIPTS / "mod3_flood_hydrology.py"),
    ("Module 4: Seismic, GLOF & Resettlement", SCRIPTS / "mod4_seismic_glof_resettlement.py"),
    ("Module 5: Maps, Charts & Summary Tables", SCRIPTS / "mod5_maps_charts_latex.py"),
    ("Module 6: FTW 2024 & Cultivation Loss", SCRIPTS / "mod6_ftw_cultivation_loss.py"),
    ("Module 7: GridSFM NER & SUMP Analysis", SCRIPTS / "gridsfm_ner_sump_analysis.py"),
    ("Module 8: China Medog-Siang Transboundary Impact", SCRIPTS / "mod_china_medog_siang_impact.py"),
    ("Module 9: Medog-SUMP Potential & Hazards", SCRIPTS / "mod9_medog_sump_potential_hazards_gis.py"),
    ("Module 10: Separate Solution & China Tier Maps", SCRIPTS / "mod10_separate_solution_and_china_size_maps.py"),
    ("Module 11: Publication Model & Sensitivity Audit", SCRIPTS / "mod11_publication_model_audit.py"),
    ("Export Separate LaTeX Tables", SCRIPTS / "export_latex_tables.py"),
    ("Render Separate LaTeX Tables to 300-DPI PNG", SCRIPTS / "render_latex_to_png.py"),
]

for label, script in STEPS:
    if not script.exists():
        print(f"[SKIP] {label}: optional script not found ({script.name})", flush=True)
        continue
    print(f"\n==================== {label} ====================", flush=True)
    res = subprocess.run([PY, "-u", str(script)], check=False)
    if res.returncode != 0:
        print(f"[FAIL] {script.name} exited with code {res.returncode}", flush=True)
        sys.exit(res.returncode)

print("\n[ALL DONE] Full SUMP audit pipeline completed with exit code 0.", flush=True)
