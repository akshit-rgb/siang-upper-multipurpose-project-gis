"""
Export the 5 core SUMP audit summary CSV tables into clean booktabs + threeparttable
LaTeX (.tex) files in outputs/tables/ (plus all_tables_combined.tex).
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sump_common as sc


def esc_latex(val: object) -> str:
    if val is None or pd.isna(val):
        return "--"
    s = str(val)
    # 1. Escape raw LaTeX special characters first
    for old, new in (
        ("\\", "\\textbackslash{}"),
        ("&", "\\&"),
        ("%", "\\%"),
        ("$", "\\$"),
        ("#", "\\#"),
        ("_", "\\_"),
        ("{", "\\{"),
        ("}", "\\}"),
        ("~", "\\textasciitilde{}"),
        ("^", "\\textasciicircum{}"),
    ):
        s = s.replace(old, new)
    # 2. Convert math comparison symbols cleanly
    for old, new in (
        ("<=", "$\\le$"),
        (">=", "$\\ge$"),
        ("≤", "$\\le$"),
        ("≥", "$\\ge$"),
        ("<", "$<$"),
        (">", "$>$"),
        ("±", "$\\pm$"),
        ("°", "$^\\circ$"),
    ):
        s = s.replace(old, new)
    return s


def export_csv_to_tex(
    csv_name: str,
    tex_name: str,
    caption: str,
    label: str,
    note: str,
    col_spec: str,
) -> Path:
    df = pd.read_csv(sc.TABLES_DIR / csv_name, dtype=str, keep_default_na=False)
    headers = " & ".join(f"\\textbf{{{esc_latex(c)}}}" for c in df.columns) + " \\\\"
    body = "\n".join(
        " & ".join(esc_latex(row[c]) for c in df.columns) + " \\\\"
        for _, row in df.iterrows()
    )
    tex = (
        "\\begin{table}[htbp]\n"
        "\\centering\n"
        "\\small\n"
        "\\begin{threeparttable}\n"
        f"\\caption{{{esc_latex(caption)}}}\n"
        f"\\label{{{label}}}\n"
        f"\\begin{{tabular}}{{{col_spec}}}\n"
        "\\toprule\n"
        f"{headers}\n"
        "\\midrule\n"
        f"{body}\n"
        "\\bottomrule\n"
        "\\end{tabular}\n"
        "\\begin{tablenotes}\n"
        "\\footnotesize\n"
        f"\\item {esc_latex(note)}\n"
        "\\end{tablenotes}\n"
        "\\end{threeparttable}\n"
        "\\end{table}\n"
    )
    out = sc.TABLES_DIR / tex_name
    out.write_text(tex, encoding="utf-8")
    return out


def main() -> None:
    m1 = json.loads((sc.TABLES_DIR / "mod1_summary.json").read_text(encoding="utf-8"))
    m3 = json.loads((sc.TABLES_DIR / "mod3_summary.json").read_text(encoding="utf-8"))
    imd = m3.get("imd_rainfall", {})

    dedup_meta_p = sc.TABLES_DIR / "building_deduplication_summary.json"
    dedup_note = ""
    if dedup_meta_p.exists():
        dm = json.loads(dedup_meta_p.read_text(encoding="utf-8"))
        dedup_note = (
            f"Deduplicated building layer merges {dm['google_open_buildings_count']:,} Google Open Buildings (conf >= 0.75) "
            f"with {dm['non_overlapping_overture_osm_added']:,} non-overlapping Overture/OSM footprints "
            f"({dm['overlapping_overture_osm_removed']:,} overlapping duplicates removed). "
        )

    dv = m1.get("dem_validation", {})
    dem_extra = ""
    if dv.get("cop30_vs_aw3d30_rmse_m") is not None:
        dem_extra += f"COP30 vs. AW3D30 RMSE = {dv['cop30_vs_aw3d30_rmse_m']:.2f} m (MAE {dv['cop30_vs_aw3d30_mae_m']:.2f} m). "
    if dv.get("canopy_bias_cop30_minus_gedtm30_mean_m") is not None:
        dem_extra += f"Canopy offset (COP30-GEDTM30) = {dv['canopy_bias_cop30_minus_gedtm30_mean_m']:+.2f} m. "

    da = m3.get("dering_audit", {})
    dering_note = ""
    if da.get("present"):
        dering_note = (
            f"D'Ering WLS (GatiShakti {da.get('sanctuary_area_ha', 0):,.0f} ha) dry S2 NDWI audit: "
            f"{da.get('exposed_chapori_sandbar_ha', 0):,.0f} ha sandbar, {da.get('dry_water_channel_ha', 0):,.0f} ha water. "
        )
    t3_df = pd.read_csv(sc.TABLES_DIR / "tab3_arunachal_5basin_flood.csv", dtype=str)
    t3_spec = "l" + ("r" * (len(t3_df.columns) - 1))

    specs = [
        (
            "tab1_dem_validation_brune.csv",
            "tab1_dem_validation_brune.tex",
            "COP30 Reservoir Storage (±5 m Vertical Sensitivity at Yr 0) and 50-Year Brune Sedimentation Decay (210-250 Mt/yr)",
            "tab:dem_brune",
            f"Pour point Z0 = {m1['riverbed_z0_m']} m a.s.l. (28.496°N, 95.100°E); Siang mean inflow I = {m1['inflow_bcm_yr']} BCM/yr (HydroRIVERS). "
            + dem_extra + sc.LOWER_BOUND_NOTE,
            "lrrrrrrr",
        ),
        (
            "tab2_mega_vs_modular.csv",
            "tab2_mega_vs_modular.tex",
            "Mega-Dam (280 m and 300 m FRL) vs. Modular RoR Cascade (22.5 m Mid) Exposure Using Deduplicated Building Footprints",
            "tab:mega_vs_modular",
            "11,000 MW installed capacity baseline. " + dedup_note + sc.LOWER_BOUND_NOTE,
            "lrrrrrrrrrrr",
        ),
        (
            "tab3_arunachal_5basin_flood.csv",
            "tab3_arunachal_5basin_flood.tex",
            "Arunachal Pradesh 5-Basin HAND (<= 5 m and <= 10 m) Flood-Risk Screening (EPSG:7757 & Native EPSG:4326 WorldPop)",
            "tab:5basin_flood",
            f"IMD 2020-2025 Siang monsoon peaks (n = {imd.get('years_count', 0)} yr; GEV skipped < 20 yr): "
            f"mean 1-day max = {imd.get('empirical_1day_mean_mm')} mm, max 3-day = {imd.get('empirical_3day_max_mm')} mm. "
            + dering_note + sc.LOWER_BOUND_NOTE,
            t3_spec,
        ),
        (
            "tab4_seismic_glof_resettlement.csv",
            "tab4_seismic_glof_resettlement.tex",
            "Seismic Zone V Fault Loading, Upstream Glacial Lake / GLOF Hazard, and Land-for-Land Resettlement Audit",
            "tab:seismic_glof_resettle",
            "Resettlement suitability excludes 300 m FRL submergence, slope > 15 deg, elevation > 1,500 m, dense forest, existing cropland/built-up, and filters contiguous blocks >= 10 ha.",
            "lll",
        ),
        (
            "tab5_data_sources_epochs.csv",
            "tab5_data_sources_epochs.tex",
            "Complete Remote Dataset Provenance, Temporal Baselines, and Ingestion Status",
            "tab:data_sources",
            "Missing or non-overlapping layers are explicitly logged as N/A (Not Present) with zero fabricated values.",
            "llll",
        ),
    ]

    written = []
    for args in specs:
        p = export_csv_to_tex(*args)
        written.append(p)
        print(f"{p.as_posix()} | {p.stat().st_size / 1024:.2f} KB", flush=True)

    combined = "\n".join(p.read_text(encoding="utf-8") for p in written)
    for extra in ("tab6_ftw_cultivation_loss.tex", "tab7_gridsfm_ner_scenarios.tex", "tab8_gridsfm_sump_orders_of_effect.tex"):
        ep = sc.TABLES_DIR / extra
        if ep.exists():
            combined += "\n" + ep.read_text(encoding="utf-8")
    comb_path = sc.TABLES_DIR / "all_tables_combined.tex"
    comb_path.write_text(combined, encoding="utf-8")
    print(f"{comb_path.as_posix()} | {comb_path.stat().st_size / 1024:.2f} KB", flush=True)


if __name__ == "__main__":
    main()
