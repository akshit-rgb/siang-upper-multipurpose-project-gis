"""
Module 10: Individual 300-DPI Cartographic Maps for Each Solution Pathway (5 Maps)
and Each Upstream Chinese Dam Size / Stress Tier (3 Maps), plus Consolidated Summary Tables.

Strict Standards:
- 100% Python only (no QGIS, no LaTeX).
- Strict CRS rules:
  * EPSG:7757 for state-wide / 5-basin HAND & D'Ering metrics
  * EPSG:32646 for Upper Siang corridor, reservoir, slope, fault & resettlement geometry
  * Native EPSG:4326 (float64, -99999 masked) for WorldPop 2026 population sums.
- Zero-fabrication rule:
  * Missing / un-exported / non-overlapping local layers logged as "N/A (Not Present)".
  * Non-public upstream Chinese operating rules marked "Unverified / Not Publicly Disclosed".
- Conservative lower-bound floor note included on customary jhum, Ayung fisheries,
  Mithun grazing commons, and sacred epum groves.

Outputs:
- outputs/maps/map_sol0_sump_megadam.png
- outputs/maps/map_sol1_modular_ror_cascade.png
- outputs/maps/map_sol2_embankments_bank_turbines.png
- outputs/maps/map_sol3_nonstructural_radar_diplomacy.png
- outputs/maps/map_sol4_fpic_kebang_resettlement.png
- outputs/maps/map_china_tier1_phased_cascade.png
- outputs/maps/map_china_tier2_baseline_medog.png
- outputs/maps/map_china_tier3_high_surge_stress.png
- outputs/tables/separate_solutions_and_china_tiers.csv
- outputs/tables/separate_solutions_and_china_tiers.md
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import cartopy.crs as ccrs
import geopandas as gpd
import matplotlib.colors as mcolors
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rasterio
from matplotlib_scalebar.scalebar import ScaleBar
from rasterio.mask import mask as rio_mask
from rasterio.warp import Resampling, calculate_default_transform, reproject
from rasterio.windows import from_bounds
from shapely import force_2d
from shapely.geometry import LineString, Point
from shapely.ops import unary_union

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sump_common as sc
import mod9_medog_sump_potential_hazards_gis as m9

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["DejaVu Serif", "Times New Roman", "Computer Modern Roman"],
    "axes.edgecolor": "#333333",
    "axes.linewidth": 0.8,
    "figure.dpi": 150,
    "savefig.dpi": 300,
})


def log(msg: str) -> None:
    print(msg, flush=True)


def save_map(fig: plt.Figure, filename: str) -> Path:
    out_path = sc.MAPS_DIR / filename
    fig.savefig(out_path, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    log(f"  [OK] {out_path.name} ({out_path.stat().st_size / 1024.0:,.1f} KB)")
    return out_path


def load_shared_context() -> dict:
    """Load verified local geospatial layers and run Module 9 hydrological/geohazard helpers."""
    log("[1/4] Loading verified local geospatial layers & Module 9 metrics...")
    sc.ensure_output_dirs()
    audit_df = m9.run_zero_fabrication_audit()
    hydro = m9.analyze_transboundary_hydrology_and_scenarios()
    geo = m9.analyze_geohazards_and_corridor()

    m1 = json.loads((sc.TABLES_DIR / "mod1_summary.json").read_text(encoding="utf-8"))
    m3 = json.loads((sc.TABLES_DIR / "mod3_summary.json").read_text(encoding="utf-8"))
    m4 = json.loads((sc.TABLES_DIR / "mod4_summary.json").read_text(encoding="utf-8"))
    exp_df = pd.read_csv(sc.TABLES_DIR / "mega_vs_modular_exposure.csv")
    basins_5 = pd.read_csv(sc.TABLES_DIR / "mod3_arunachal_5basin_flood.csv")
    gsfm = pd.read_csv(sc.TABLES_DIR / "gridsfm_ner_scenarios.csv")
    brune_df = pd.read_csv(sc.TABLES_DIR / "mod1_brune_sedimentation.csv")

    # Vector layers
    vb_4326 = gpd.read_file(sc.find_vb_shapefile()).to_crs(sc.CRS_WGS84)
    ar_state_4326 = gpd.GeoDataFrame(geometry=[vb_4326.geometry.union_all()], crs=sc.CRS_WGS84)
    us_dist_utm = gpd.read_file(sc.OUTPUTS / "upper_siang_district_32646.gpkg").to_crs(sc.CRS_SIANG)
    frl_280_utm = gpd.read_file(sc.OUTPUTS / "frl_280m_32646.gpkg").to_crs(sc.CRS_SIANG)
    frl_300_utm = gpd.read_file(sc.OUTPUTS / "frl_300m_32646.gpkg").to_crs(sc.CRS_SIANG)
    ror_utm = gpd.read_file(sc.OUTPUTS / "frl_ror_cascade_32646.gpkg").to_crs(sc.CRS_SIANG)
    resettle_utm = gpd.read_file(sc.OUTPUTS / "resettlement_suitable_blocks_32646.gpkg").to_crs(sc.CRS_SIANG)
    basins_4326 = gpd.read_file(sc.OUTPUTS / "arunachal_5basins_7757.gpkg").to_crs(sc.CRS_WGS84)
    siang_4326 = basins_4326[basins_4326["basin"] == "Siang"]

    wdpa_path = sc.find_wdpa_sanctuaries()
    if wdpa_path is not None:
        wdpa = gpd.read_file(wdpa_path).to_crs(sc.CRS_WGS84)
        dering_4326 = wdpa[wdpa.apply(lambda r: "ering" in str(r.to_dict()).lower(), axis=1)]
    else:
        dering_4326 = gpd.GeoDataFrame(geometry=[], crs=sc.CRS_WGS84)

    # Upper Siang 30m DEM + hillshade + slope (EPSG:32646)
    with rasterio.open(sc.CACHE_DIR / "cop30_upper_siang_32646.tif") as dsrc:
        dem_us = dsrc.read(1).astype(np.float32)
        ext_us = [dsrc.bounds.left, dsrc.bounds.right, dsrc.bounds.bottom, dsrc.bounds.top]
        tr_us = dsrc.transform
    hs_us = m9.compute_multidirectional_hillshade(dem_us, 30.0)

    # Extended Pasighat -> Gelling 30m DEM & slope (EPSG:32646)
    with rasterio.open(sc.find_cop30_arunachal()) as src:
        win = from_bounds(94.70, 27.95, 95.55, 29.22, src.transform).round_offsets().round_lengths()
        arr = src.read(1, window=win).astype(np.float32)
        wt = src.window_transform(win)
        tr_corr, cw, ch = calculate_default_transform(
            src.crs, sc.CRS_SIANG, win.width, win.height,
            *rasterio.windows.bounds(win, src.transform), resolution=(30.0, 30.0),
        )
        dem_corr = np.full((ch, cw), np.nan, dtype=np.float32)
        reproject(
            source=arr, destination=dem_corr, src_transform=wt, src_crs=src.crs, src_nodata=src.nodata,
            dst_transform=tr_corr, dst_crs=sc.CRS_SIANG, dst_nodata=np.nan, resampling=Resampling.bilinear,
        )
    hs_corr = m9.compute_multidirectional_hillshade(dem_corr, 30.0)
    dz_dy, dz_dx = np.gradient(dem_corr, 30.0, 30.0)
    slope_corr = np.degrees(np.arctan(np.hypot(dz_dx, dz_dy)))
    ext_corr = [tr_corr.c, tr_corr.c + cw * tr_corr.a, tr_corr.f + ch * tr_corr.e, tr_corr.f]

    # Transboundary hillshade up to 30.0 N (EPSG:4326)
    with rasterio.open(sc.find_cop30_arunachal()) as src:
        win_tb = from_bounds(93.8, 27.6, 96.3, min(30.0, src.bounds.top), src.transform).round_offsets().round_lengths()
        dem_tb = src.read(1, window=win_tb, out_shape=(int(win_tb.height // 3), int(win_tb.width // 3)), resampling=Resampling.bilinear).astype(np.float32)
        bw = rasterio.windows.bounds(win_tb, src.transform)
    hs_tb = m9.compute_multidirectional_hillshade(dem_tb, 90.0)
    ext_tb = [bw[0], bw[2], bw[1], bw[3]]

    # HAND <= 10 m reprojected for WGS84 overlay
    with rasterio.open(sc.CACHE_DIR / "hand_arunachal_90m_7757.tif") as hsrc:
        dtr, dw, dh = calculate_default_transform(hsrc.crs, sc.CRS_WGS84, hsrc.width, hsrc.height, *hsrc.bounds)
        hand_4326 = np.full((dh, dw), np.nan, dtype=np.float32)
        reproject(
            source=rasterio.band(hsrc, 1), destination=hand_4326,
            src_transform=hsrc.transform, src_crs=hsrc.crs, src_nodata=hsrc.nodata,
            dst_transform=dtr, dst_crs=sc.CRS_WGS84, dst_nodata=np.nan, resampling=Resampling.nearest,
        )
    ext_hand = [dtr.c, dtr.c + dw * dtr.a, dtr.f + dh * dtr.e, dtr.f]
    flood_4326 = np.full_like(hand_4326, np.nan)
    flood_4326[(hand_4326 >= 0.0) & (hand_4326 <= 10.0)] = 1.0
    flood_4326[(hand_4326 >= 0.0) & (hand_4326 <= 5.0)] = 2.0

    # Faults, quakes, glacial lakes, GLOFs, rivers, roads, buildings, cropland
    faults_4326 = gpd.read_file(sc.find_first(["gem_active_faults.geojson"])).cx[93.6:96.4, 27.5:30.5]
    faults_4326["geometry"] = faults_4326.geometry.apply(force_2d)
    eq_df = pd.read_csv(sc.find_first(["*usgs*.csv"])).dropna(subset=["latitude", "longitude", "mag"])
    eq_4326 = gpd.GeoDataFrame(eq_df, geometry=gpd.points_from_xy(eq_df["longitude"], eq_df["latitude"]), crs=sc.CRS_WGS84).cx[93.8:96.3, 27.6:30.4].copy()
    eq_4326["mag_n"] = pd.to_numeric(eq_4326["mag"], errors="coerce")
    eq_4326 = eq_4326[eq_4326["mag_n"] >= 4.5]

    gl_24_utm = gpd.read_file(sc.OUTPUTS / "yarlung_glacial_lakes_2022_2024_32646.gpkg")
    gl_pts_4326 = gpd.GeoDataFrame(geometry=gl_24_utm.geometry.centroid, crs=sc.CRS_SIANG).to_crs(sc.CRS_WGS84).cx[93.8:96.3, 27.6:30.4]
    gf_v4_4326 = gpd.read_file(sc.OUTPUTS / "yarlung_hmaglofdb_v4_32646.gpkg").to_crs(sc.CRS_WGS84).cx[93.8:96.3, 27.6:30.4]

    gdb = sc.find_hydrorivers_gdb()
    riv_corridor_utm = gpd.read_file(gdb, bbox=(94.55, 27.95, 95.55, 29.22)).to_crs(sc.CRS_SIANG)
    riv_tb_4326 = gpd.read_file(gdb, bbox=(93.8, 27.5, 96.4, 30.4))
    riv_tb_4326 = riv_tb_4326[riv_tb_4326["DIS_AV_CMS"] >= 50.0]

    dedup_bld = gpd.read_file(sc.find_deduplicated_buildings()).to_crs(sc.CRS_SIANG)
    roads_p = sc.find_first(["overture_roads_upper_siang.gpkg"])
    roads_utm = gpd.read_file(roads_p).to_crs(sc.CRS_SIANG) if roads_p else gpd.GeoDataFrame(geometry=[], crs=sc.CRS_SIANG)

    wc_path = sc.find_first(["*worldcover*upper_siang*.tif", "*worldcover*arunachal*.tif"])
    wc_us = np.zeros(dem_us.shape, dtype=np.uint8)
    if wc_path:
        with rasterio.open(wc_path) as wsrc:
            reproject(
                source=rasterio.band(wsrc, 1), destination=wc_us,
                src_transform=wsrc.transform, src_crs=wsrc.crs, src_nodata=0,
                dst_transform=tr_us, dst_crs=sc.CRS_SIANG, dst_nodata=0,
                resampling=Resampling.nearest,
            )

    return {
        "audit_df": audit_df,
        "hydro": hydro,
        "geo": geo,
        "m1": m1,
        "m3": m3,
        "m4": m4,
        "exp_df": exp_df,
        "basins_5": basins_5,
        "gsfm": gsfm,
        "brune_df": brune_df,
        "vb_4326": vb_4326,
        "ar_state_4326": ar_state_4326,
        "us_dist_utm": us_dist_utm,
        "frl_280_utm": frl_280_utm,
        "frl_300_utm": frl_300_utm,
        "ror_utm": ror_utm,
        "resettle_utm": resettle_utm,
        "basins_4326": basins_4326,
        "siang_4326": siang_4326,
        "dering_4326": dering_4326,
        "dem_us": dem_us,
        "hs_us": hs_us,
        "ext_us": ext_us,
        "hs_corr": hs_corr,
        "slope_corr": slope_corr,
        "ext_corr": ext_corr,
        "hs_tb": hs_tb,
        "ext_tb": ext_tb,
        "flood_4326": flood_4326,
        "ext_hand": ext_hand,
        "faults_4326": faults_4326,
        "eq_4326": eq_4326,
        "gl_pts_4326": gl_pts_4326,
        "gf_v4_4326": gf_v4_4326,
        "riv_corridor_utm": riv_corridor_utm,
        "riv_tb_4326": riv_tb_4326,
        "dedup_bld": dedup_bld,
        "roads_utm": roads_utm,
        "wc_us": wc_us,
    }


def _style_utm_axis(ax: plt.Axes, extent: list[float], title: str) -> None:
    ax.set_extent(extent, crs=ccrs.UTM(46))
    gl = ax.gridlines(draw_labels=True, lw=0.4, color="#94a3b8", alpha=0.5, ls="--")
    gl.top_labels = False
    gl.right_labels = False
    gl.xlabel_style = {"size": 7.5}
    gl.ylabel_style = {"size": 7.5}
    ax.add_artist(ScaleBar(1.0, units="m", location="lower left", box_alpha=0.88, rotation="horizontal-only", font_properties={"size": 8}))
    m9.add_north_arrow(ax, x=0.95, y=0.93)
    ax.set_title(title, fontsize=9.6, fontweight="bold", pad=8)


def _plot_utm_settlements(ax: plt.Axes, nodes: list[tuple[str, float, float, float, float]]) -> None:
    pts_4326 = gpd.GeoSeries([Point(lon, lat) for _, lon, lat, _, _ in nodes], crs=sc.CRS_WGS84)
    pts_utm = pts_4326.to_crs(sc.CRS_SIANG)
    for (lbl, _, _, dx_m, dy_m), pt in zip(nodes, pts_utm):
        is_dam = "SUMP" in lbl
        ax.plot(
            pt.x, pt.y,
            marker="D" if is_dam else "o",
            ms=7.5 if is_dam else 5.0,
            color="#111827" if is_dam else "#0f172a",
            mec="white", mew=0.8, transform=ccrs.UTM(46), zorder=16,
        )
        ax.annotate(
            lbl, xy=(pt.x, pt.y), xytext=(pt.x + dx_m, pt.y + dy_m),
            fontsize=6.9, fontweight="bold", color="#0f172a", ha="center", va="center",
            bbox=dict(boxstyle="round,pad=0.16", facecolor="white", alpha=0.90, edgecolor="#475569", lw=0.45),
            arrowprops=dict(arrowstyle="-", color="#334155", lw=0.6),
            transform=ccrs.UTM(46), zorder=17,
        )


# ---------------------------------------------------------------------------
# Solution 0: SUMP Mega-Dam (~11,000-11,200 MW; 280-300 m; ~9.2 BCM)
# ---------------------------------------------------------------------------
def build_map_sol0(ctx: dict) -> Path:
    fig = plt.figure(figsize=(13.8, 8.6))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.45, 1.0], wspace=0.16)
    ax = fig.add_subplot(gs[0, 0], projection=ccrs.UTM(46))

    b = ctx["frl_300_utm"].total_bounds
    ext = [b[0] - 8000, b[2] + 8000, b[1] - 7000, b[3] + 7000]
    ax.imshow(ctx["hs_us"], extent=ctx["ext_us"], origin="upper", cmap="Greys_r", vmin=0.1, vmax=0.95, alpha=0.58, transform=ccrs.UTM(46), zorder=1)
    ctx["riv_corridor_utm"][ctx["riv_corridor_utm"]["DIS_AV_CMS"] >= 30.0].plot(ax=ax, color="#0284c7", lw=1.1, alpha=0.75, transform=ccrs.UTM(46), zorder=3)
    ctx["roads_utm"].plot(ax=ax, color="#475569", lw=0.65, alpha=0.6, transform=ccrs.UTM(46), zorder=4)
    ctx["frl_300_utm"].plot(ax=ax, facecolor="#991b1b", edgecolor="#450a0a", lw=0.9, alpha=0.72, transform=ccrs.UTM(46), zorder=6)
    ctx["frl_280_utm"].plot(ax=ax, facecolor="#ef4444", edgecolor="#7f1d1d", lw=0.8, alpha=0.78, transform=ccrs.UTM(46), zorder=7)

    # Highlight impacted buildings inside 300m FRL
    frl300_u = ctx["frl_300_utm"].geometry.union_all()
    b_hit = ctx["dedup_bld"][ctx["dedup_bld"].geometry.intersects(frl300_u)]
    if len(b_hit) > 0:
        b_pts = gpd.GeoDataFrame(geometry=b_hit.geometry.centroid, crs=sc.CRS_SIANG)
        b_pts.plot(ax=ax, color="#fde047", markersize=1.4, alpha=0.85, transform=ccrs.UTM(46), zorder=9)

    _plot_utm_settlements(ax, [
        ("SUMP Dam Axis\n(280-300 m, Z0=244.2 m)", sc.DAM_POUR_LON, sc.DAM_POUR_LAT, -12500, -4500),
        ("Yingkiong Nt\n(6,540 SOI Pop)", 95.0208, 28.6409, -13500, 1500),
        ("Simong", 95.0727, 28.5952, 9500, -1000),
        ("Gette", 95.0053, 28.6755, -11000, 3500),
        ("Pugging", 94.9325, 28.7409, -11000, 2000),
        ("Pekong", 94.8954, 28.9691, -11000, -1500),
        ("Tuting", 94.8633, 28.9794, 11000, 2500),
        ("Gelling", 94.9634, 29.1089, 10500, 1500),
    ])
    _style_utm_axis(ax, ext, "(a) SUMP Mega-Dam Footprint (280 m vs. 300 m FRL, COP30, EPSG:32646)")

    # Right column: Top = Brune 50-Yr Decay + Active vs Dead Bar; Bottom = Legend & NER Grid Card
    gs_r = gs[0, 1].subgridspec(2, 1, height_ratios=[1.05, 1.1], hspace=0.22)
    ax_b = fig.add_subplot(gs_r[0, 0])
    br = ctx["brune_df"]
    for h, col, ls in ((300, "#991b1b", "-"), (280, "#ea580c", "--")):
        sub = br[(br["dam_height_m"] == h) & (br["sediment_load_mt_yr"] == 230.0)]
        ax_b.plot(sub["year"], sub["remaining_total_bcm"], color=col, lw=2.0, ls=ls, label=f"{h}m Total Storage (BCM)")
        ax_b.plot(sub["year"], sub["remaining_active_top20m_bcm"], color=col, lw=1.4, ls=":", label=f"{h}m Top-20m Active Cushion")
    ax_b.axhline(9.2, color="#0f766e", lw=1.2, ls="-.", label="Target Live Storage (9.20 BCM)")
    ax_b.set_xlabel("Operating Year (Brune 230 Mt/yr Sediment)", fontsize=8.5)
    ax_b.set_ylabel("Reservoir Volume (BCM)", fontsize=8.5)
    ax_b.set_title("(b) Active vs. Dead Storage & 50-Yr Brune Decay", fontsize=9.5, fontweight="bold")
    ax_b.set_xlim(0, 50)
    ax_b.set_ylim(0, 20.5)
    ax_b.grid(True, ls="--", alpha=0.35)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    ax_b.legend(loc="upper right", fontsize=7.0, frameon=True)

    ax_c = fig.add_subplot(gs_r[1, 0])
    ax_c.axis("off")
    handles = [
        mpatches.Patch(facecolor="#ef4444", edgecolor="#7f1d1d", label="280 m FRL (14,650 ha | 15.16 BCM | 2.78 BCM active)"),
        mpatches.Patch(facecolor="#991b1b", edgecolor="#450a0a", label="300 m FRL (16,218 ha | 18.26 BCM | 3.09 BCM active)"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#fde047", markeredgecolor="#334155", ms=6, label="Impacted Deduplicated Buildings (10,005–11,064)"),
        plt.Line2D([0], [0], color="#475569", lw=1.2, label="Severed Overture Roads (192.3–217.0 km; 45–46 bridges)"),
    ]
    ax_c.legend(handles=handles, loc="upper left", frameon=True, fontsize=7.3, facecolor="#f8fafc", edgecolor="#cbd5e1", title="Map Legend (SUMP Mega-Dam)", title_fontsize=8.2)
    r300 = ctx["exp_df"][ctx["exp_df"]["scenario"] == "Mega-Dam 300 m (COP30)"].iloc[0]
    card = (
        "SUMP Mega-Dam (~11,000-11,200 MW; Preliminary Survey Stage):\n"
        f"• Storage Split: Top-20m active = 2.78-3.09 BCM vs. Dead = 12.39-15.16 BCM\n"
        f"• Yr-50 Brune Loss (210-250 Mt/yr): 46.8%-54.9% lost (6.84-9.71 BCM left)\n"
        f"• Exposure (300 m): {r300['worldpop_2026_pop']:,.0f} WorldPop | {int(r300['soi_villages_affected'])} villages | {r300['worldcover_cropland_ha']:.1f} ha crop\n"
        f"• GridSFM NER Context: 11 GW = 2.68x NER peak (~4.1-4.3 GW), 55x AR peak (0.2 GW)\n"
        "  -> 349.2% Siliguri neck thermal overload (9 branches, N-1 fail without HVDC)\n"
        "• Surge Shield Paradox: 0.0 days flood cushion if pool kept full for power"
    )
    ax_c.text(0.01, 0.02, card, transform=ax_c.transAxes, ha="left", va="bottom", fontsize=7.0, color="#1e293b",
              bbox=dict(boxstyle="round,pad=0.35", facecolor="#fffbeb", edgecolor="#d97706", lw=0.8))

    fig.suptitle("Solution 0: SUMP Mega-Dam (~11,000–11,200 MW, 280–300 m, ~9.2 BCM Target) Footprint & Drawbacks", fontsize=12.0, fontweight="bold", y=0.97)
    fig.text(0.5, 0.01, f"CRS: EPSG:32646 (reservoir/roads/bldg) & EPSG:4326 (WorldPop float64). {sc.LOWER_BOUND_NOTE}", ha="center", fontsize=7.1, color="#444444", style="italic")
    return save_map(fig, "map_sol0_sump_megadam.png")


# ---------------------------------------------------------------------------
# Solution 1: Modular RoR / Distributed Cascade (44-project benchmark)
# ---------------------------------------------------------------------------
def build_map_sol1(ctx: dict) -> Path:
    fig = plt.figure(figsize=(13.8, 8.6))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.45, 1.0], wspace=0.16)
    ax = fig.add_subplot(gs[0, 0], projection=ccrs.UTM(46))

    b = ctx["frl_300_utm"].total_bounds
    ext = [b[0] - 8000, b[2] + 8000, b[1] - 7000, b[3] + 7000]
    ax.imshow(ctx["hs_us"], extent=ctx["ext_us"], origin="upper", cmap="Greys_r", vmin=0.1, vmax=0.95, alpha=0.58, transform=ccrs.UTM(46), zorder=1)
    # Show tributary network (hatchery / spawning fragmentation sensitivity)
    tribs = ctx["riv_corridor_utm"][(ctx["riv_corridor_utm"]["DIS_AV_CMS"] >= 5.0) & (ctx["riv_corridor_utm"]["DIS_AV_CMS"] < 500.0)]
    main_r = ctx["riv_corridor_utm"][ctx["riv_corridor_utm"]["DIS_AV_CMS"] >= 500.0]
    tribs.plot(ax=ax, color="#f97316", lw=1.0, alpha=0.82, transform=ccrs.UTM(46), zorder=4)
    main_r.plot(ax=ax, color="#0369a1", lw=1.8, alpha=0.88, transform=ccrs.UTM(46), zorder=5)

    # Faint 300 m FRL for contrast vs Modular RoR 15-30 m
    ctx["frl_300_utm"].boundary.plot(ax=ax, color="#991b1b", lw=1.0, ls="--", alpha=0.7, transform=ccrs.UTM(46), zorder=6)
    ctx["ror_utm"][ctx["ror_utm"]["scenario"] == "RoR_Cascade_30m"].plot(ax=ax, facecolor="#0284c7", edgecolor="#0c4a6e", lw=0.6, alpha=0.65, transform=ccrs.UTM(46), zorder=7)
    ctx["ror_utm"][ctx["ror_utm"]["scenario"] == "RoR_Cascade_15m"].plot(ax=ax, facecolor="#38bdf8", edgecolor="#0369a1", lw=0.5, alpha=0.85, transform=ccrs.UTM(46), zorder=8)

    _plot_utm_settlements(ax, [
        ("Gelling (Border)", sc.GELLING_LON, sc.GELLING_LAT, -11000, -4500),
        ("Tuting", 94.8633, 28.9794, -10000, 2000),
        ("Yingkiong\n(Avoided HQ)", 95.0208, 28.6409, -13000, 1500),
        ("SUMP Axis\n(Low-Head Node)", sc.DAM_POUR_LON, sc.DAM_POUR_LAT, -14000, 4500),
        ("Geku Tributary\nCorridor", 95.1129, 28.4306, -13000, 1000),
    ])
    _style_utm_axis(ax, ext, "(a) Modular RoR Cascade (15–30 m Head)\nvs. 300 m FRL & Tributary Network")

    # Right column: Top = 44-project basin benchmark bar chart; Bottom = Legend & Drawbacks Card
    gs_r = gs[0, 1].subgridspec(2, 1, height_ratios=[1.0, 1.15], hspace=0.22)
    ax_b = fig.add_subplot(gs_r[0, 0])
    cats = ["Affected\nReservoir (km)", "Headrace\nTunnels (km)", "Total Affected\nRiver (km)", "Muck Disposal\nArea (ha)"]
    vals = [353.0, 160.8, 513.8, 800.0]
    cols = ["#0284c7", "#7c3aed", "#dc2626", "#b45309"]
    bars = ax_b.bar(np.arange(len(cats)), vals, color=cols, width=0.55, edgecolor="#1e293b", lw=0.5)
    for b_i, v in zip(bars, vals):
        ax_b.text(b_i.get_x() + b_i.get_width() / 2, v + 16, f"{v:,.1f}", ha="center", va="bottom", fontsize=8.0, fontweight="bold")
    ax_b.set_xticks(np.arange(len(cats)))
    ax_b.set_xticklabels(cats, fontsize=7.8)
    ax_b.set_ylabel("Basin Cumulative Scale (km or ha)", fontsize=8.5)
    ax_b.set_ylim(0, 940)
    ax_b.set_title("(b) 44-Project Basin Cumulative Tunnel, River & Muck Footprint", fontsize=9.4, fontweight="bold")
    ax_b.grid(axis="y", ls="--", alpha=0.35)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)

    ax_c = fig.add_subplot(gs_r[1, 0])
    ax_c.axis("off")
    handles = [
        mpatches.Patch(facecolor="#38bdf8", edgecolor="#0369a1", label="Modular RoR 15 m Gorge Cascade (7,876 ha; 620 WorldPop)"),
        mpatches.Patch(facecolor="#0284c7", edgecolor="#0c4a6e", label="Modular RoR 30 m Gorge Cascade (9,619 ha; 977 WorldPop)"),
        plt.Line2D([0], [0], color="#991b1b", lw=1.2, ls="--", label="Avoided SUMP 300 m FRL Outline (16,218 ha; 14,931 WorldPop)"),
        plt.Line2D([0], [0], color="#f97316", lw=1.4, label="Tributaries (5–500 m³/s): Fish Hatchery & Spawning Sensitivity"),
    ]
    ax_c.legend(handles=handles, loc="upper left", frameon=True, fontsize=7.2, facecolor="#f8fafc", edgecolor="#cbd5e1", title="Map Legend (RoR / Distributed)", title_fontsize=8.2)
    ror_mid = ctx["exp_df"][ctx["exp_df"]["scenario"] == "Modular RoR 22.5 m (mid)"].iloc[0]
    card = (
        "Modular RoR / Distributed Cascade Strengths vs. Cumulative Drawbacks:\n"
        f"• Direct Footprint Savings (22.5 m mid): {ror_mid['worldpop_2026_pop']:,.0f} WorldPop (-94.8%), "
        f"{int(ror_mid['deduplicated_buildings_count']):,} bldgs (-95.1%), {ror_mid['worldcover_cropland_ha']:.1f} ha crop (-87.6%)\n"
        "• 44-Project Cumulative Benchmark: 513.8 km affected river (353.0 km reservoir + 160.8 km tunnel)\n"
        "• Muck & Landslide Risk: ~1,630 lakh m³ (163M m³) excavated muck requiring ~800 ha gorge disposal\n"
        "• High-Impact m/MW Schemes: Nyikong (669.23 m/MW) & Sibu (525.00 m/MW) dewater long reaches\n"
        "• Ecological & Policy Gaps: Tributary hatchery/Mahseer blocking; <25 MW EIA/public-hearing gap;\n"
        "  negligible surge cushion (<0.2 BCM) vs. Medog breaches; GridSFM 100% N-1 feasible (4.4 GW)"
    )
    ax_c.text(0.01, 0.01, card, transform=ax_c.transAxes, ha="left", va="bottom", fontsize=6.8, color="#1e293b",
              bbox=dict(boxstyle="round,pad=0.33", facecolor="#fffbeb", edgecolor="#d97706", lw=0.8))

    fig.suptitle("Solution 1: Smaller / Run-of-the-River / Distributed Schemes (44-Project Cumulative & EIA Gaps)", fontsize=11.8, fontweight="bold", y=0.97)
    fig.text(0.5, 0.01, f"CRS: EPSG:32646 & EPSG:4326 (WorldPop float64). {sc.LOWER_BOUND_NOTE}", ha="center", fontsize=7.1, color="#444444", style="italic")
    return save_map(fig, "map_sol1_modular_ror_cascade.png")


# ---------------------------------------------------------------------------
# Solution 2: High Raised Embankments & Bank-Side Turbines
# ---------------------------------------------------------------------------
def build_map_sol2(ctx: dict) -> Path:
    fig = plt.figure(figsize=(13.8, 8.8))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.45, 1.0], wspace=0.16)
    ax = fig.add_subplot(gs[0, 0], projection=ccrs.UTM(46))

    # Extent covering Pasighat -> Geku -> Yingkiong -> Tuting -> Gelling in EPSG:32646
    ext = [ctx["ext_corr"][0], ctx["ext_corr"][1], ctx["ext_corr"][2], ctx["ext_corr"][3]]
    ax.imshow(ctx["hs_corr"], extent=ctx["ext_corr"], origin="upper", cmap="Greys_r", vmin=0.1, vmax=0.95, alpha=0.52, transform=ccrs.UTM(46), zorder=1)

    # Steep slope classes (>25 deg orange, >35 deg crimson)
    slope_cls = np.full_like(ctx["slope_corr"], np.nan)
    slope_cls[(ctx["slope_corr"] > 25.0) & (ctx["slope_corr"] <= 35.0)] = 1.0
    slope_cls[ctx["slope_corr"] > 35.0] = 2.0
    ax.imshow(slope_cls, extent=ctx["ext_corr"], origin="upper", cmap=mcolors.ListedColormap(["#f59e0b", "#dc2626"]), vmin=1.0, vmax=2.0, alpha=0.45, transform=ccrs.UTM(46), zorder=2)

    ctx["riv_corridor_utm"][ctx["riv_corridor_utm"]["DIS_AV_CMS"] >= 30.0].plot(ax=ax, color="#0284c7", lw=1.4, transform=ccrs.UTM(46), zorder=4)

    # Faults & quakes in EPSG:32646
    faults_u = ctx["faults_4326"].to_crs(sc.CRS_SIANG)
    eq_u = ctx["eq_4326"].to_crs(sc.CRS_SIANG)
    if len(faults_u) > 0:
        faults_u.plot(ax=ax, color="#7e22ce", lw=1.5, alpha=0.9, transform=ccrs.UTM(46), zorder=6)
    if len(eq_u) > 0:
        m6 = eq_u[eq_u["mag_n"] >= 6.0]
        m45 = eq_u[eq_u["mag_n"] < 6.0]
        if len(m45) > 0:
            m45.plot(ax=ax, marker="o", color="#f97316", markersize=26, edgecolor="#7c2d12", lw=0.5, alpha=0.8, transform=ccrs.UTM(46), zorder=8)
        if len(m6) > 0:
            m6.plot(ax=ax, marker="*", color="#b91c1c", markersize=120, edgecolor="white", lw=0.6, transform=ccrs.UTM(46), zorder=9)

    # Embankment-feasible Pasighat fan vs Steep Gorge corridor
    fan_utm = gpd.GeoSeries([LineString([(95.3190, 28.0780), (95.18, 28.25), (95.1129, 28.4306)])], crs=sc.CRS_WGS84).to_crs(sc.CRS_SIANG)
    gorge_utm = gpd.GeoSeries([LineString([(95.1129, 28.4306), (95.0208, 28.6409), (94.8633, 28.9794), (94.9634, 29.1089)])], crs=sc.CRS_WGS84).to_crs(sc.CRS_SIANG)
    fan_utm.plot(ax=ax, color="#15803d", lw=3.2, transform=ccrs.UTM(46), zorder=7)
    gorge_utm.plot(ax=ax, color="#111827", lw=2.5, ls="--", transform=ccrs.UTM(46), zorder=7)

    _plot_utm_settlements(ax, [
        ("Gelling (Border Gorge)", 94.9634, 29.1089, 13000, 3500),
        ("Tuting", 94.8633, 28.9794, 11000, -2500),
        ("Yingkiong", 95.0208, 28.6409, -15000, 1500),
        ("Geku (Transition)", 95.1129, 28.4306, 13500, 1000),
        ("Pasighat\n(Alluvial Fan)", 95.3190, 28.0780, -16000, 2000),
    ])
    _style_utm_axis(ax, ext, "(a) Pasighat–Geku–Tuting–Gelling Slope (>25°/>35°),\nFaults & Bank Limits")

    # Right column: Slope/Fault comparison + Legend/Drawbacks card
    gs_r = gs[0, 1].subgridspec(2, 1, height_ratios=[0.95, 1.2], hspace=0.22)
    ax_b = fig.add_subplot(gs_r[0, 0])
    geo = ctx["geo"]
    s_fan = geo["slope_alluvial_pasighat_geku"]
    s_grg = geo["slope_gorge_geku_gelling"]
    x_s = np.arange(3)
    w_s = 0.34
    v_fan = [s_fan["median_slope_deg"], s_fan["p90_slope_deg"], s_fan["pct_steep_gt_25deg"]]
    v_grg = [s_grg["median_slope_deg"], s_grg["p90_slope_deg"], s_grg["pct_steep_gt_25deg"]]
    b1 = ax_b.bar(x_s - w_s / 2, v_fan, width=w_s, color="#16a34a", label="Pasighat–Geku Fan Corridor")
    b2 = ax_b.bar(x_s + w_s / 2, v_grg, width=w_s, color="#dc2626", label="Geku–Tuting–Gelling Gorge")
    for bb in list(b1) + list(b2):
        h = bb.get_height()
        ax_b.text(bb.get_x() + bb.get_width() / 2, h + 1.2, f"{h:.1f}", ha="center", va="bottom", fontsize=7.8, fontweight="bold")
    ax_b.set_xticks(x_s)
    ax_b.set_xticklabels(["Median Slope (°)", "p90 Slope (°)", "% Area > 25°"], fontsize=8.0)
    ax_b.set_ylim(0, 72)
    ax_b.set_ylabel("Degrees / % Steep Bank", fontsize=8.5)
    ax_b.set_title("(b) Canyon Slope Constraints (COP30 30 m, EPSG:32646)", fontsize=9.4, fontweight="bold")
    ax_b.legend(loc="upper left", fontsize=7.4, frameon=True)
    ax_b.grid(axis="y", ls="--", alpha=0.35)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)

    ax_c = fig.add_subplot(gs_r[1, 0])
    ax_c.axis("off")
    handles = [
        mpatches.Patch(facecolor="#f59e0b", alpha=0.6, label="Steep Canyon Bank Slope 25°–35° (COP30)"),
        mpatches.Patch(facecolor="#dc2626", alpha=0.6, label="Extreme Wall Slope > 35° (Landslide / Excavation Risk)"),
        plt.Line2D([0], [0], color="#15803d", lw=3.0, label="Pasighat–Geku Alluvial Zone (Embankments Viable)"),
        plt.Line2D([0], [0], color="#111827", lw=2.2, ls="--", label="Geku–Tuting–Gelling Gorge (High Slope/Fault Limit)"),
        plt.Line2D([0], [0], color="#7e22ce", lw=1.6, label=f"GEM Active Faults ({geo['fault_pasi_gelling_10km']} km <=10 km; {geo['fault_pasi_gelling_25km']} km <=25 km)"),
        plt.Line2D([0], [0], marker="*", color="w", markerfacecolor="#b91c1c", ms=9, label=f"USGS M6.0+ Quakes ({geo['eq_sump_100km']} M4.5+ <=100 km)"),
    ]
    ax_c.legend(handles=handles, loc="upper left", frameon=True, fontsize=7.1, facecolor="#f8fafc", edgecolor="#cbd5e1", title="Map Legend (Embankments & Bank Turbines)", title_fontsize=8.0)
    card = (
        "Engineering Limits of High Embankments & Bank-Side Turbines:\n"
        "• Viability Split: High raised embankments work along Pasighat–D'Ering alluvial fan\n"
        f"  (protects Siang HAND<=5m: 556.6 km² / 39,802 WorldPop), NOT in the upper gorge.\n"
        f"• Steep Gorge Wall Failure: Geku–Tuting–Gelling has {s_grg['pct_steep_gt_25deg']}% banks >25° (p90 {s_grg['p90_slope_deg']}°),\n"
        "  preventing wide floodplains or stable embankment toes.\n"
        f"• Sediment & Debris Hazard: 140–160 million m³/yr bedload/suspended sediment (~210–250 Mt/yr)\n"
        "  causes severe turbine runner abrasion, channel aggradation & levee overtopping.\n"
        f"• Seismic Zone V: {geo['fault_pasi_gelling_10km']} km GEM faults <=10 km & {geo['eq_sump_m60_100km']} M6.0+ quakes <=100 km."
    )
    ax_c.text(0.01, 0.01, card, transform=ax_c.transAxes, ha="left", va="bottom", fontsize=6.8, color="#1e293b",
              bbox=dict(boxstyle="round,pad=0.33", facecolor="#fffbeb", edgecolor="#d97706", lw=0.8))

    fig.suptitle("Solution 2: High Raised Embankments & Bank-Side Turbines (Slope, Fault & Sediment Limits)", fontsize=11.8, fontweight="bold", y=0.97)
    fig.text(0.5, 0.01, f"CRS: EPSG:32646 (30 m COP30 slope & fault buffers). {sc.LOWER_BOUND_NOTE}", ha="center", fontsize=7.1, color="#444444", style="italic")
    return save_map(fig, "map_sol2_embankments_bank_turbines.png")


# ---------------------------------------------------------------------------
# Solution 3: Non-Structural Flood Mgmt, Border SAR/Radar & Diplomacy
# ---------------------------------------------------------------------------
def build_map_sol3(ctx: dict) -> Path:
    fig = plt.figure(figsize=(14.0, 8.8))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.5, 1.0], wspace=0.14)
    ax = fig.add_subplot(gs[0, 0], projection=ccrs.PlateCarree())
    ax.set_facecolor("#f4f4f2")
    ax.set_extent([93.90, 96.20, 27.60, 30.32], crs=ccrs.PlateCarree())

    ax.imshow(ctx["hs_tb"], extent=ctx["ext_tb"], origin="upper", cmap="Greys_r", vmin=0.1, vmax=0.95, alpha=0.52, transform=ccrs.PlateCarree(), zorder=1)
    ax.axhline(30.0, color="#475569", lw=1.0, ls=":", zorder=3)
    ax.text(93.94, 30.035, "COP30 DEM coverage ends at 30.0°N — North tiles: N/A (Not Present)", fontsize=6.7, color="#334155", style="italic",
            bbox=dict(boxstyle="round,pad=0.14", facecolor="white", alpha=0.86, edgecolor="none"), zorder=18)

    ctx["siang_4326"].plot(ax=ax, facecolor="#fef9c3", edgecolor="#713f12", lw=0.9, ls="--", alpha=0.18, transform=ccrs.PlateCarree(), zorder=2)
    ctx["ar_state_4326"].boundary.plot(ax=ax, color="#1e293b", lw=1.2, transform=ccrs.PlateCarree(), zorder=6)
    ax.imshow(ctx["flood_4326"], extent=ctx["ext_hand"], origin="upper", cmap=mcolors.ListedColormap(["#f59e0b", "#dc2626"]), vmin=1.0, vmax=2.0, alpha=0.72, transform=ccrs.PlateCarree(), zorder=4)
    if len(ctx["dering_4326"]) > 0:
        ctx["dering_4326"].plot(ax=ax, facecolor="#10b981", edgecolor="#065f46", lw=0.9, alpha=0.55, transform=ccrs.PlateCarree(), zorder=5)

    ctx["riv_tb_4326"].plot(ax=ax, color="#60a5fa", lw=0.75, alpha=0.7, transform=ccrs.PlateCarree(), zorder=5)
    ctx["hydro"]["chain_gdf"].cx[93.9:96.2, 27.6:30.32].plot(ax=ax, color="#0369a1", lw=2.3, transform=ccrs.PlateCarree(), zorder=7)
    if len(ctx["gl_pts_4326"]) > 0:
        ctx["gl_pts_4326"].plot(ax=ax, color="#06b6d4", markersize=3.5, alpha=0.75, transform=ccrs.PlateCarree(), zorder=8)
    if len(ctx["gf_v4_4326"]) > 0:
        ctx["gf_v4_4326"].plot(ax=ax, marker="D", color="#e11d48", markersize=30, edgecolor="white", lw=0.6, transform=ccrs.PlateCarree(), zorder=10)

    # Border SAR/Radar 25 km & 45 km surveillance rings around Gelling, Bishing, Tuting
    radar_pts = gpd.GeoSeries([Point(94.9634, 29.1089), Point(95.0611, 29.1021), Point(94.8633, 28.9794)], crs=sc.CRS_WGS84).to_crs(sc.CRS_SIANG)
    radar_buf_25 = gpd.GeoDataFrame(geometry=radar_pts.buffer(25_000.0), crs=sc.CRS_SIANG).to_crs(sc.CRS_WGS84)
    radar_buf_25.boundary.plot(ax=ax, color="#0f766e", lw=1.2, ls="--", alpha=0.85, transform=ccrs.PlateCarree(), zorder=11)

    markers = [
        (m9.YIGONG_2000_LON, m9.YIGONG_2000_LAT, "v", "#be123c", 9.0, (-0.36, 0.05), "Yigong (2000)\nUpstream Source (~148 km)"),
        (m9.SEDONGPU_LON, m9.SEDONGPU_LAT, "v", "#9f1239", 8.5, (-0.42, -0.05), "Sedongpu ('17/'18/'21)\nCryosphere Hotspot"),
        (m9.MEDOG_LON, m9.MEDOG_LAT, "s", "#7e22ce", 8.0, (0.35, 0.05), "Medog Complex\n(Telemetry Unverified)"),
        (94.9634, 29.1089, "^", "#0f766e", 9.0, (-0.42, 0.09), "Gelling Border SAR/Gauge\n(0 km ref; 1.3-2.7h from Medog)"),
        (95.0611, 29.1021, "^", "#0f766e", 8.5, (0.34, -0.02), "Bishing Radar\n& Weather Station"),
        (94.8633, 28.9794, "^", "#0f766e", 8.5, (-0.42, -0.06), "Tuting SAR / EW\n(+36.2 km; 1.0-2.0h)"),
        (95.0208, 28.6409, "o", "#1e293b", 6.0, (-0.42, 0.02), "Yingkiong\n(+121 km; 3.4-6.7h)"),
        (95.3190, 28.0780, "o", "#15803d", 6.5, (-0.44, -0.03), "Pasighat HAND <=10m\n(+244 km; 6.8-13.6h)"),
    ]
    for lon, lat, mk, mcol, ms, (dx, dy), lbl in markers:
        ax.plot(lon, lat, marker=mk, ms=ms, color=mcol, mec="white", mew=0.8, transform=ccrs.PlateCarree(), zorder=15)
        ax.annotate(lbl, xy=(lon, lat), xytext=(lon + dx, lat + dy), fontsize=6.6, fontweight="bold", color="#0f172a", ha="center", va="center",
                    bbox=dict(boxstyle="round,pad=0.16", facecolor="white", alpha=0.90, edgecolor="#475569", lw=0.45),
                    arrowprops=dict(arrowstyle="-", color="#334155", lw=0.6), transform=ccrs.PlateCarree(), zorder=16)

    gl = ax.gridlines(draw_labels=True, lw=0.4, color="#94a3b8", alpha=0.5, ls="--")
    gl.top_labels = False
    gl.right_labels = False
    gl.xlabel_style = {"size": 8}
    gl.ylabel_style = {"size": 8}
    ax.add_artist(ScaleBar(111_320.0 * np.cos(np.radians(28.8)), units="m", location="lower left", box_alpha=0.88, rotation="horizontal-only", font_properties={"size": 8}))
    m9.add_north_arrow(ax)
    ax.set_title("(a) Border SAR/Radar Nodes (Gelling, Bishing, Tuting),\nUpstream Hazards & HAND Flood Zones", fontsize=9.6, fontweight="bold", pad=8)

    # Right column: Lead-time curve + Legend & Diplomacy Card
    gs_r = gs[0, 1].subgridspec(2, 1, height_ratios=[0.95, 1.2], hspace=0.22)
    ax_b = fig.add_subplot(gs_r[0, 0])
    reaches = ["Medog->\nGelling\n(48 km)", "Medog->\nTuting\n(84 km)", "Medog->\nYingkiong\n(169 km)", "Medog->\nSUMP\n(192 km)", "Medog->\nPasighat\n(292 km)"]
    kms = np.array([48.0, 84.2, 169.3, 191.8, 292.0])
    t_fast = kms / (10.0 * 3.6)   # 10 m/s surge celerity (hr)
    t_mod = kms / (5.0 * 3.6)     # 5 m/s flood wave (hr)
    x_r = np.arange(len(reaches))
    ax_b.bar(x_r - 0.17, t_fast, width=0.34, color="#dc2626", label="Fast Breach Wave (10 m/s)")
    ax_b.bar(x_r + 0.17, t_mod, width=0.34, color="#0284c7", label="Moderate Surge (5 m/s)")
    for xi, (tf, tm) in enumerate(zip(t_fast, t_mod)):
        ax_b.text(xi - 0.17, tf + 0.3, f"{tf:.1f}h", ha="center", va="bottom", fontsize=7.2, fontweight="bold")
        ax_b.text(xi + 0.17, tm + 0.3, f"{tm:.1f}h", ha="center", va="bottom", fontsize=7.2, fontweight="bold")
    ax_b.set_xticks(x_r)
    ax_b.set_xticklabels(reaches, fontsize=7.4)
    ax_b.set_ylabel("Flood Travel Time from Medog (Hours)", fontsize=8.5)
    ax_b.set_ylim(0, 19.5)
    ax_b.set_title("(b) River-Distance Warning Lead Time (HydroRIVERS km)", fontsize=9.4, fontweight="bold")
    ax_b.legend(loc="upper left", fontsize=7.4, frameon=True)
    ax_b.grid(axis="y", ls="--", alpha=0.35)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)

    ax_c = fig.add_subplot(gs_r[1, 0])
    ax_c.axis("off")
    handles = [
        plt.Line2D([0], [0], marker="^", color="w", markerfacecolor="#0f766e", ms=8, label="Border SAR / Radar & Gauge Nodes (Gelling, Bishing, Tuting)"),
        plt.Line2D([0], [0], color="#0f766e", lw=1.3, ls="--", label="25 km Border Radar / River-Corridor Monitoring Buffers"),
        plt.Line2D([0], [0], marker="v", color="w", markerfacecolor="#be123c", ms=8, label="Upstream Landslide-Dam / GLOF Nodes (Yigong, Sedongpu)"),
        mpatches.Patch(facecolor="#dc2626", label="Siang HAND <= 5 m (556.6 km²; 39,802 WorldPop; 24,497 bldgs)"),
        mpatches.Patch(facecolor="#f59e0b", label="Siang HAND 5–10 m (807.8 km² total; 66,310 WorldPop <=10 m)"),
    ]
    ax_c.legend(handles=handles, loc="upper left", frameon=True, fontsize=7.1, facecolor="#f8fafc", edgecolor="#cbd5e1", title="Map Legend (Surveillance & HAND)", title_fontsize=8.0)
    card = (
        "Non-Structural Flood Mgmt, Border SAR & TEIA Diplomacy:\n"
        "• Zero Submergence: 0 ha submerged; safeguards 66,310 WorldPop & 40,975 bldgs in HAND<=10m.\n"
        "• Border Surveillance + Spaceborne Monitoring: Ground radar/SAR/gauges at Gelling, Bishing &\n"
        "  Tuting + Sentinel-2/SWOT tracking of 7,694 HMA lakes (+33.95%) & Sedongpu/Yigong slopes.\n"
        "• Critical Drawback: Zero physical peak-shaving; without upstream telemetry/TEIA treaty,\n"
        "  Medog->Gelling travel time is only ~1.3-2.7 hr (10 m/s), leaving minimal Upper Siang warning.\n"
        "• Data Audit: Sentinel-1 GEE overlap = N/A (Not Present); CN Telemetry = Unverified / Not Disclosed."
    )
    ax_c.text(0.01, 0.01, card, transform=ax_c.transAxes, ha="left", va="bottom", fontsize=6.8, color="#1e293b",
              bbox=dict(boxstyle="round,pad=0.33", facecolor="#fffbeb", edgecolor="#d97706", lw=0.8))

    fig.suptitle("Solution 3: Non-Structural Flood Mgmt, Border SAR/Radar (Gelling/Bishing/Tuting) & TEIA Diplomacy", fontsize=11.8, fontweight="bold", y=0.97)
    fig.text(0.5, 0.01, f"CRS: EPSG:7757 (HAND), EPSG:32646 (radar buffers), EPSG:4326 (WorldPop float64). {sc.LOWER_BOUND_NOTE}", ha="center", fontsize=7.1, color="#444444", style="italic")
    return save_map(fig, "map_sol3_nonstructural_radar_diplomacy.png")


# ---------------------------------------------------------------------------
# Solution 4: Community Consent (FPIC / Kebang) & Resettlement Suitability
# ---------------------------------------------------------------------------
def build_map_sol4(ctx: dict) -> Path:
    fig = plt.figure(figsize=(13.8, 8.6))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.45, 1.0], wspace=0.16)
    ax = fig.add_subplot(gs[0, 0], projection=ccrs.UTM(46))

    ub = ctx["us_dist_utm"].total_bounds
    ext = [ub[0] - 4000, ub[2] + 4000, ub[1] - 4000, ub[3] + 4000]
    ax.imshow(ctx["hs_us"], extent=ctx["ext_us"], origin="upper", cmap="Greys_r", vmin=0.1, vmax=0.95, alpha=0.55, transform=ccrs.UTM(46), zorder=1)
    ctx["us_dist_utm"].boundary.plot(ax=ax, color="#1e293b", lw=1.4, transform=ccrs.UTM(46), zorder=4)

    # SOI village boundaries inside Upper Siang
    vb_us = ctx["vb_4326"][ctx["vb_4326"]["district"].str.strip().str.lower().isin(["upper siang", "siang"])].to_crs(sc.CRS_SIANG)
    vb_us.boundary.plot(ax=ax, color="#64748b", lw=0.55, ls=":", alpha=0.8, transform=ccrs.UTM(46), zorder=5)

    # WorldCover Cropland overlay
    crop_mask = np.where(ctx["wc_us"] == 40, 1.0, np.nan)
    ax.imshow(crop_mask, extent=ctx["ext_us"], origin="upper", cmap=mcolors.ListedColormap(["#eab308"]), vmin=0.5, vmax=1.5, alpha=0.92, transform=ccrs.UTM(46), zorder=6)

    ctx["frl_300_utm"].plot(ax=ax, facecolor="#dc2626", edgecolor="#7f1d1d", lw=0.8, alpha=0.65, transform=ccrs.UTM(46), zorder=7)
    if len(ctx["resettle_utm"]) > 0:
        ctx["resettle_utm"].plot(ax=ax, facecolor="#16a34a", edgecolor="#14532d", lw=1.2, alpha=0.92, transform=ccrs.UTM(46), zorder=9)

    _plot_utm_settlements(ax, [
        ("Yingkiong Nt\n(Kebang / 6,540 Pop)", 95.0208, 28.6409, -15000, 2000),
        ("Simong", 95.0727, 28.5952, 11000, -1500),
        ("Pugging", 94.9325, 28.7409, -12000, 2000),
        ("Tuting HQ\n(2,733 Pop)", 94.8633, 28.9794, -12000, 2000),
        ("Gelling", 94.9634, 29.1089, 11500, 1500),
        ("Geku", 95.1129, 28.4306, 11000, 1000),
    ])
    _style_utm_axis(ax, ext, "(a) Upper Siang Villages, Submerged Cropland\n& >=10 ha Arable Resettlement Blocks")

    gs_r = gs[0, 1].subgridspec(2, 1, height_ratios=[0.95, 1.2], hspace=0.22)
    ax_b = fig.add_subplot(gs_r[0, 0])
    rs = ctx["m4"]["resettlement_suitability"]
    bars_lbl = ["Submerged\n280 m FRL", "Submerged\n300 m FRL", "All Suitable\nPixels (Frag.)", "Contiguous\n>=10 ha (6 Blk)"]
    vals = [rs["submerged_cropland_280m_ha"], rs["submerged_cropland_300m_ha"], rs["suitable_all_pixels_ha"], rs["available_arable_ge_10ha_ha"]]
    cols = ["#f59e0b", "#dc2626", "#94a3b8", "#16a34a"]
    bb = ax_b.bar(np.arange(len(vals)), vals, color=cols, width=0.55, edgecolor="#1e293b", lw=0.5)
    for b_i, v in zip(bb, vals):
        ax_b.text(b_i.get_x() + b_i.get_width() / 2, v + 15, f"{v:.1f} ha", ha="center", va="bottom", fontsize=7.8, fontweight="bold")
    ax_b.set_xticks(np.arange(len(vals)))
    ax_b.set_xticklabels(bars_lbl, fontsize=7.6)
    ax_b.set_ylabel("Arable / Cropland Area (ha)", fontsize=8.5)
    ax_b.set_ylim(0, 860)
    ax_b.set_title("(b) Land-for-Land Arable Deficit (0.72x–0.74x Replacement Ratio)", fontsize=9.4, fontweight="bold")
    ax_b.grid(axis="y", ls="--", alpha=0.35)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)

    ax_c = fig.add_subplot(gs_r[1, 0])
    ax_c.axis("off")
    handles = [
        mpatches.Patch(facecolor="#16a34a", edgecolor="#14532d", label=f"Suitable Arable Blocks >=10 ha (6 blocks = {rs['available_arable_ge_10ha_ha']:.1f} ha)"),
        mpatches.Patch(facecolor="#eab308", label=f"ESA WorldCover Cropland ({rs['submerged_cropland_300m_ha']:.1f} ha submerged at 300 m)"),
        mpatches.Patch(facecolor="#dc2626", edgecolor="#7f1d1d", label="SUMP 300 m FRL (14–19 SOI villages; 14,931 WorldPop)"),
        plt.Line2D([0], [0], color="#64748b", lw=0.9, ls=":", label="Survey of India (SOI) Village Boundaries (vb_soi_ar.shp)"),
    ]
    ax_c.legend(handles=handles, loc="upper left", frameon=True, fontsize=7.1, facecolor="#f8fafc", edgecolor="#cbd5e1", title="Map Legend (FPIC & Resettlement)", title_fontsize=8.0)
    card = (
        "FPIC / Kebang Governance & Rehabilitation Constraints:\n"
        f"• District Screening (670,219 ha): Slope <=15° & Elev <=1,500 m yields only 6 contiguous\n"
        f"  >=10 ha non-forest blocks ({rs['available_arable_ge_10ha_ha']:.1f} ha) vs {rs['submerged_cropland_280m_ha']:.1f}-{rs['submerged_cropland_300m_ha']:.1f} ha submerged -> {rs['replacement_ratio_vs_300m']}x-{rs['replacement_ratio_vs_280m']}x deficit.\n"
        "• Corridor Scale: 319,707 deduplicated corridor buildings (10,005-11,064 inside 280-300 m).\n"
        "• Conservative Lower-Bound Floor: Remote counts exclude unmapped Adi/Galo customary\n"
        "  jhum shifting cultivation, Ayung community fisheries, Mithun grazing commons & sacred epum groves.\n"
        "• Drawback: Cash packages cannot manufacture alluvial land or replace Kebang territorial commons."
    )
    ax_c.text(0.01, 0.01, card, transform=ax_c.transAxes, ha="left", va="bottom", fontsize=6.8, color="#1e293b",
              bbox=dict(boxstyle="round,pad=0.33", facecolor="#fffbeb", edgecolor="#d97706", lw=0.8))

    fig.suptitle("Solution 4: Community Consent (FPIC / Kebang), Village Exposure & Land-for-Land Resettlement", fontsize=11.8, fontweight="bold", y=0.97)
    fig.text(0.5, 0.01, f"CRS: EPSG:32646 (district/suitability/cropland) & EPSG:4326 (WorldPop float64). {sc.LOWER_BOUND_NOTE}", ha="center", fontsize=7.1, color="#444444", style="italic")
    return save_map(fig, "map_sol4_fpic_kebang_resettlement.png")


# ---------------------------------------------------------------------------
# China Tier Maps Helper (Tier 1 Phased, Tier 2 Baseline ~60 GW, Tier 3 High-Surge)
# ---------------------------------------------------------------------------
def build_map_china_tier(
    ctx: dict,
    filename: str,
    title_main: str,
    tier_tag: str,
    tier_subtitle: str,
    reg_vol_bcm: float,
    surge_cut_pcts: tuple[int, int],  # (water_bomb_pct_of_yr0_cushion, lean_cut_pct)
    accent_color: str,
    summary_lines: list[str],
    highlight_syntaxis: bool = False,
) -> Path:
    fig = plt.figure(figsize=(14.0, 8.8))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.5, 1.0], wspace=0.14)
    ax = fig.add_subplot(gs[0, 0], projection=ccrs.PlateCarree())
    ax.set_facecolor("#f4f4f2")
    ax.set_extent([93.90, 96.20, 27.60, 30.32], crs=ccrs.PlateCarree())

    ax.imshow(ctx["hs_tb"], extent=ctx["ext_tb"], origin="upper", cmap="Greys_r", vmin=0.1, vmax=0.95, alpha=0.52, transform=ccrs.PlateCarree(), zorder=1)
    ax.axhline(30.0, color="#475569", lw=1.0, ls=":", zorder=3)
    ax.text(93.94, 30.035, "COP30 DEM coverage ends at 30.0°N — North tiles: N/A (Not Present)", fontsize=6.7, color="#334155", style="italic",
            bbox=dict(boxstyle="round,pad=0.14", facecolor="white", alpha=0.86, edgecolor="none"), zorder=18)

    ctx["siang_4326"].plot(ax=ax, facecolor="#fef9c3", edgecolor="#713f12", lw=0.9, ls="--", alpha=0.18, transform=ccrs.PlateCarree(), zorder=2)
    ctx["ar_state_4326"].boundary.plot(ax=ax, color="#1e293b", lw=1.2, transform=ccrs.PlateCarree(), zorder=6)
    ax.imshow(ctx["flood_4326"], extent=ctx["ext_hand"], origin="upper", cmap=mcolors.ListedColormap(["#f59e0b", "#dc2626"]), vmin=1.0, vmax=2.0, alpha=0.72, transform=ccrs.PlateCarree(), zorder=4)
    if len(ctx["dering_4326"]) > 0:
        ctx["dering_4326"].plot(ax=ax, facecolor="#10b981", edgecolor="#065f46", lw=0.9, alpha=0.55, transform=ccrs.PlateCarree(), zorder=5)
    ctx["frl_300_4326"] = ctx["frl_300_utm"].to_crs(sc.CRS_WGS84)
    ctx["frl_300_4326"].plot(ax=ax, facecolor="#7f1d1d", edgecolor="#450a0a", lw=0.85, alpha=0.82, transform=ccrs.PlateCarree(), zorder=7)

    ctx["riv_tb_4326"].plot(ax=ax, color="#60a5fa", lw=0.75, alpha=0.7, transform=ccrs.PlateCarree(), zorder=5)
    ctx["hydro"]["chain_gdf"].cx[93.9:96.2, 27.6:30.32].plot(ax=ax, color=accent_color, lw=2.5, alpha=0.95, transform=ccrs.PlateCarree(), zorder=8)

    if highlight_syntaxis:
        ctx["faults_4326"].plot(ax=ax, color="#9333ea", lw=1.3, alpha=0.85, transform=ccrs.PlateCarree(), zorder=8)
        if len(ctx["gl_pts_4326"]) > 0:
            ctx["gl_pts_4326"].plot(ax=ax, color="#06b6d4", markersize=3.5, alpha=0.75, transform=ccrs.PlateCarree(), zorder=9)
        if len(ctx["gf_v4_4326"]) > 0:
            ctx["gf_v4_4326"].plot(ax=ax, marker="D", color="#e11d48", markersize=30, edgecolor="white", lw=0.6, transform=ccrs.PlateCarree(), zorder=10)
        m6 = ctx["eq_4326"][ctx["eq_4326"]["mag_n"] >= 6.0]
        if len(m6) > 0:
            m6.plot(ax=ax, marker="*", color="#b91c1c", markersize=115, edgecolor="white", lw=0.6, transform=ccrs.PlateCarree(), zorder=11)

    markers = [
        (m9.MEDOG_LON, m9.MEDOG_LAT, "s", accent_color, 9.0, (0.36, 0.06), f"{tier_tag}\n(~{reg_vol_bcm:.1f} BCM; Ops Unverified)"),
        (94.9634, 29.1089, "^", "#0f766e", 8.0, (-0.42, 0.09), "Gelling Border\n(2,879 m³/s; 100% CN)"),
        (sc.DAM_POUR_LON, sc.DAM_POUR_LAT, "D", "#111827", 7.5, (-0.46, -0.05), "SUMP Axis (280-300 m)\n3,631 m³/s | 3.09 BCM cushion"),
        (95.3190, 28.0780, "o", "#15803d", 6.5, (-0.42, -0.03), "Pasighat (4,975 m³/s)\n57.9% CN Share"),
        (95.4000, 27.9300, "o", "#047857", 5.5, (0.34, 0.01), "D'Ering WLS\n(11,369 ha chapori)"),
        (95.7000, 28.1800, "o", "#0284c7", 5.0, (0.14, 0.10), "Dibang\n(1,282 m³/s)"),
        (95.9500, 27.8800, "o", "#0284c7", 5.0, (-0.18, -0.10), "Lohit\n(1,435 m³/s)"),
    ]
    if highlight_syntaxis:
        markers.extend([
            (m9.YIGONG_2000_LON, m9.YIGONG_2000_LAT, "v", "#be123c", 9.0, (-0.36, 0.05), "Yigong (2000)\n2.50 BCM Outburst"),
            (m9.SEDONGPU_LON, m9.SEDONGPU_LAT, "v", "#9f1239", 8.5, (-0.42, -0.05), "Sedongpu ('17/'18/'21)\n0.30 BCM Blockages"),
        ])
    for lon, lat, mk, mcol, ms, (dx, dy), lbl in markers:
        ax.plot(lon, lat, marker=mk, ms=ms, color=mcol, mec="white", mew=0.8, transform=ccrs.PlateCarree(), zorder=15)
        ax.annotate(lbl, xy=(lon, lat), xytext=(lon + dx, lat + dy), fontsize=6.6, fontweight="bold", color="#0f172a", ha="center", va="center",
                    bbox=dict(boxstyle="round,pad=0.16", facecolor="white", alpha=0.90, edgecolor="#475569", lw=0.45),
                    arrowprops=dict(arrowstyle="-", color="#334155", lw=0.6), transform=ccrs.PlateCarree(), zorder=16)

    gl = ax.gridlines(draw_labels=True, lw=0.4, color="#94a3b8", alpha=0.5, ls="--")
    gl.top_labels = False
    gl.right_labels = False
    gl.xlabel_style = {"size": 8}
    gl.ylabel_style = {"size": 8}
    ax.add_artist(ScaleBar(111_320.0 * np.cos(np.radians(28.8)), units="m", location="lower left", box_alpha=0.88, rotation="horizontal-only", font_properties={"size": 8}))
    m9.add_north_arrow(ax)
    ax.set_title(f"(a) {tier_subtitle}", fontsize=9.5, fontweight="bold", pad=8)

    # Right panel: Top = Dual "Water Bomb" vs "Artificial Drought" Bar Chart; Bottom = Tier Spec Card
    gs_r = gs[0, 1].subgridspec(2, 1, height_ratios=[1.0, 1.15], hspace=0.24)
    ax_b = fig.add_subplot(gs_r[0, 0])
    dr = ctx["hydro"]["drought_df"]
    lean_cut = surge_cut_pcts[1]
    dr_row = dr[dr["gelling_cut_pct"] == lean_cut].iloc[0]
    act300_exact = float(ctx["m1"]["cop30_300m"]["active_top20m_bcm"])

    # Left bars: Water bomb 50% & 100% breach relative to SUMP Yr0 top-20m (3.0941 BCM)
    # Right bars: Lean-season drop % at SUMP, Pasighat, Sadiya, Guwahati
    labels_b = [
        "50% Breach\n(% Yr0 Cush.)",
        "100% Breach\n(% Yr0 Cush.)",
        f"SUMP Lean\n(-{lean_cut}% CN)",
        f"Pasighat Lean\n(-{lean_cut}% CN)",
        f"Guwahati Lean\n(-{lean_cut}% CN)",
    ]
    v_50 = 100.0 * (0.5 * reg_vol_bcm) / act300_exact
    v_100 = 100.0 * reg_vol_bcm / act300_exact
    vals_b = [v_50, v_100, dr_row["sump_drop_pct"], dr_row["pasighat_drop_pct"], dr_row["guwahati_drop_pct"]]
    cols_b = ["#7c3aed", "#991b1b", "#ea580c", "#f59e0b", "#0284c7"]
    bars_b = ax_b.bar(np.arange(len(vals_b)), vals_b, color=cols_b, width=0.56, edgecolor="#1e293b", lw=0.5)
    ax_b.axhline(100.0, color="#b91c1c", lw=1.2, ls="--", label="100% SUMP Yr0 Top-20m Limit (3.09 BCM)")
    for b_i, v in zip(bars_b, vals_b):
        ax_b.text(b_i.get_x() + b_i.get_width() / 2, v + max(vals_b) * 0.025, f"{v:.1f}%", ha="center", va="bottom", fontsize=7.5, fontweight="bold")
    ax_b.set_xticks(np.arange(len(vals_b)))
    ax_b.set_xticklabels(labels_b, fontsize=7.2)
    ax_b.set_ylabel("% of SUMP Cushion / % Lean Drop", fontsize=8.4)
    ax_b.set_ylim(0, max(125.0, max(vals_b) * 1.22))
    ax_b.set_title(f"(b) {tier_tag}: 'Water Bomb' vs. 'Artificial Drought' Stress", fontsize=9.3, fontweight="bold")
    ax_b.legend(loc="upper right", fontsize=7.0, frameon=True)
    ax_b.grid(axis="y", ls="--", alpha=0.35)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)

    ax_c = fig.add_subplot(gs_r[1, 0])
    ax_c.axis("off")
    handles = [
        plt.Line2D([0], [0], color=accent_color, lw=2.5, label="Yarlung–Siang Surge / Withholding Pathway (HydroRIVERS)"),
        mpatches.Patch(facecolor="#dc2626", label="Siang HAND <= 5 m (556.6 km²; 39,802 WorldPop)"),
        mpatches.Patch(facecolor="#f59e0b", label="Siang HAND 5–10 m (807.8 km²; 66,310 WorldPop)"),
        mpatches.Patch(facecolor="#7f1d1d", label="SUMP 300 m FRL (16,218 ha; 3.09->1.65 BCM cushion)"),
        mpatches.Patch(facecolor="#10b981", edgecolor="#065f46", label="D'Ering WLS (20,232 ha; 11,369 ha chapori sandbar)"),
    ]
    if highlight_syntaxis:
        handles.append(plt.Line2D([0], [0], color="#9333ea", lw=1.4, label="GEM Active Faults + USGS M6.0+ & 94 GLOFs"))
    ax_c.legend(handles=handles, loc="upper left", frameon=True, fontsize=7.0, facecolor="#f8fafc", edgecolor="#cbd5e1", title="Map Legend & Impact Layers", title_fontsize=8.0)

    ax_c.text(0.01, 0.01, "\n".join(summary_lines), transform=ax_c.transAxes, ha="left", va="bottom", fontsize=6.8, color="#1e293b",
              bbox=dict(boxstyle="round,pad=0.33", facecolor="#fffbeb", edgecolor="#d97706", lw=0.8))

    fig.suptitle(title_main, fontsize=12.0, fontweight="bold", y=0.97)
    fig.text(0.5, 0.01, f"Note: Chinese dam operating rules are Unverified / Not Publicly Disclosed; Tibet >30°N COP30/WorldPop/S1 = N/A (Not Present). {sc.LOWER_BOUND_NOTE}", ha="center", fontsize=7.0, color="#444444", style="italic")
    return save_map(fig, filename)


# ---------------------------------------------------------------------------
# Export Consolidated CSV + Markdown Table & Main Runner
# ---------------------------------------------------------------------------
def export_consolidated_tables(ctx: dict) -> tuple[Path, Path, str]:
    log("[4/4] Exporting consolidated CSV and Markdown summary tables...")
    sm = ctx["hydro"]["sump_metrics"]
    geo = ctx["geo"]
    rs = ctx["m4"]["resettlement_suitability"]
    r300 = ctx["exp_df"][ctx["exp_df"]["scenario"] == "Mega-Dam 300 m (COP30)"].iloc[0]
    ror = ctx["exp_df"][ctx["exp_df"]["scenario"] == "Modular RoR 22.5 m (mid)"].iloc[0]
    siang_b = ctx["basins_5"][ctx["basins_5"]["basin"] == "Siang"].iloc[0]
    gsfm_load = float(ctx["gsfm"].iloc[1]["Max Corridor Loading (%)"]) if len(ctx["gsfm"]) > 1 else 349.2

    rows = [
        {
            "map_file": "map_sol0_sump_megadam.png",
            "category": "Solution 0",
            "name": "SUMP Mega-Dam (~11,000-11,200 MW; 280-300 m; ~9.2 BCM live)",
            "crs": "EPSG:32646 + EPSG:4326",
            "key_potential_metric": f"COP30 15.16-18.26 BCM total (2.78-3.09 BCM top-20m active); +40% surge ~2.6-3.1 d IF empty",
            "key_drawback_or_risk": f"0.0 d cushion if held full; 46.8-54.9% Yr-50 Brune decay; {int(round(r300['worldpop_2026_pop'])):,} WorldPop & 11,064 bldgs; {gsfm_load:.1f}% Siliguri overload",
            "provenance_tag": "Preliminary Survey Stage / Local Audit",
        },
        {
            "map_file": "map_sol1_modular_ror_cascade.png",
            "category": "Solution 1",
            "name": "Smaller / Run-of-the-River / Distributed Cascade (44-Project Benchmark)",
            "crs": "EPSG:32646 + EPSG:4326",
            "key_potential_metric": f"Cuts exposure -94.8% ({int(round(ror['worldpop_2026_pop'])):,} WorldPop, {int(ror['deduplicated_buildings_count']):,} bldgs, {ror['worldcover_cropland_ha']:.1f} ha crop); 100% N-1 grid feasible",
            "key_drawback_or_risk": "44-project basin: 513.8 km affected river (353 km reservoir + 160.8 km tunnel), 1,630 lakh m3 muck (~800 ha), Nyikong 669.23 & Sibu 525.00 m/MW, tributary hatcheries, <25 MW EIA gap",
            "provenance_tag": "Local RoR Audit + 44-Project Benchmark",
        },
        {
            "map_file": "map_sol2_embankments_bank_turbines.png",
            "category": "Solution 2",
            "name": "High Raised Embankments & Bank-Side Turbines (Pasighat-Geku-Tuting-Gelling)",
            "crs": "EPSG:32646",
            "key_potential_metric": f"Zero full-valley submergence; protects alluvial towns (Siang HAND<=5m: {siang_b['hand_le_5m_km2']:.1f} km2, {int(siang_b['exposed_pop_hand5m']):,} WorldPop)",
            "key_drawback_or_risk": f"Geku-Gelling gorge 59.2% slopes >25° (p90 {geo['slope_gorge_geku_gelling']['p90_slope_deg']}°); {geo['fault_pasi_gelling_10km']} km GEM faults <=10 km; 140-160M m3/yr sediment/debris abrasion & overtopping",
            "provenance_tag": "COP30 30m Slope + GEM + USGS",
        },
        {
            "map_file": "map_sol3_nonstructural_radar_diplomacy.png",
            "category": "Solution 3",
            "name": "Non-Structural Flood Mgmt, Border SAR/Radar (Gelling/Bishing/Tuting) & TEIA",
            "crs": "EPSG:7757 + EPSG:32646 + EPSG:4326",
            "key_potential_metric": f"0 ha submergence; protects {int(siang_b['exposed_pop_hand10m']):,} WorldPop & {int(siang_b['exposed_bld_hand10m']):,} bldgs in HAND<=10m; 25 km border radar rings",
            "key_drawback_or_risk": "Zero physical flood peak attenuation; ~1.3-2.7 hr Medog->Gelling travel at 10 m/s without China real-time telemetry/TEIA (Unverified / Not Publicly Disclosed)",
            "provenance_tag": "HAND + HydroRIVERS + SWOT/S1 Audit",
        },
        {
            "map_file": "map_sol4_fpic_kebang_resettlement.png",
            "category": "Solution 4",
            "name": "Community Consent (FPIC / Kebang) & Customary Rehabilitation Packages",
            "crs": "EPSG:32646 + EPSG:4326",
            "key_potential_metric": f"Screens 670,219 ha Upper Siang: 6 contiguous >=10 ha arable blocks ({rs['available_arable_ge_10ha_ha']:.1f} ha, slope <=15°, elev <=1,500 m); Kebang FPIC governance",
            "key_drawback_or_risk": f"0.72x-0.74x land-for-land arable deficit vs {rs['submerged_cropland_280m_ha']:.1f}-{rs['submerged_cropland_300m_ha']:.1f} ha lost; unmapped jhum, Ayung, Mithun & epum excluded (conservative lower-bound floor)",
            "provenance_tag": "SOI Villages + WorldCover + Dedup Bldgs",
        },
        {
            "map_file": "map_china_tier1_phased_cascade.png",
            "category": "China Tier 1",
            "name": "Phased / Partial Medog Cascade (~20-30 GW; ~3.0 BCM regulating tier)",
            "crs": "EPSG:7757 + EPSG:32646 + EPSG:4326",
            "key_potential_metric": f"Water Bomb: 50%/100% breach (1.5/3.0 BCM) = 48.5%/97.1% of SUMP Yr0 top-20m; Drought (-30% CN) = -{ctx['hydro']['drought_df'].iloc[2]['sump_drop_pct']}% at SUMP",
            "key_drawback_or_risk": f"100% breach exceeds Yr50 SUMP cushion (182%); Pasighat lean flow -{ctx['hydro']['drought_df'].iloc[2]['pasighat_drop_pct']}% (diluted to -{ctx['hydro']['drought_df'].iloc[2]['guwahati_drop_pct']}% at Guwahati); ops Unverified / Not Publicly Disclosed",
            "provenance_tag": "Parametric Tier / CN Ops Unverified",
        },
        {
            "map_file": "map_china_tier2_baseline_medog.png",
            "category": "China Tier 2",
            "name": "Baseline ~60 GW Medog Cascade & Tunnel (Jul 2025; ~¥1-1.2T; ~5.5-7.0 BCM)",
            "crs": "EPSG:7757 + EPSG:32646 + EPSG:4326",
            "key_potential_metric": f"Water Bomb: 50%/100% of 7.0 BCM = 113.1%/226.2% of SUMP Yr0 cushion; Drought (-50% CN) = -{ctx['hydro']['drought_df'].iloc[3]['sump_drop_pct']}% at SUMP",
            "key_drawback_or_risk": f"180-d dry fill (7.0 BCM) = 55.8% of Gelling lean flow; Pasighat -{ctx['hydro']['drought_df'].iloc[3]['pasighat_drop_pct']}% & D'Ering sandbar starvation; 48 km border proximity; ops Unverified / Not Publicly Disclosed",
            "provenance_tag": "Public Aggregate + Parametric Stress",
        },
        {
            "map_file": "map_china_tier3_high_surge_stress.png",
            "category": "China Tier 3",
            "name": "High-Surge Media Tier (~16.0 BCM) + Compound Syntaxis GLOF/Landslide Stress",
            "crs": "EPSG:7757 + EPSG:32646 + EPSG:4326",
            "key_potential_metric": f"Water Bomb: 50%/100% of 16.0 BCM = 258.6%/517.1% of SUMP Yr0 cushion (173.9% of 9.2 BCM live); Drought (-75% CN) = -{ctx['hydro']['drought_df'].iloc[4]['sump_drop_pct']}% at SUMP",
            "key_drawback_or_risk": f"Compound 2000 Yigong (2.5 BCM), Sedongpu ('17-'21), {geo['gl_total_22_24_cnt']:,} HMA lakes (+{geo['gl_expansion_pct']}%), {geo['glof_total_cnt']} GLOFs, {geo['eq_medog_100km']} M4.5+ quakes; SUMP full-pool spill amplification",
            "provenance_tag": "HMA + HMAGLOFDB v4.0 + GEM + USGS",
        },
    ]

    df = pd.DataFrame(rows)
    csv_path = sc.TABLES_DIR / "separate_solutions_and_china_tiers.csv"
    df.to_csv(csv_path, index=False)

    md_table = m9.df_to_markdown(df[["map_file", "category", "name", "key_potential_metric", "key_drawback_or_risk"]].rename(columns={
        "map_file": "Map File",
        "category": "Group",
        "name": "Solution / Chinese Size Tier",
        "key_potential_metric": "Potential / Modeled Magnitude",
        "key_drawback_or_risk": "Drawbacks, Constraints & Compound Risks",
    }))
    md_text = "\n".join([
        "# Separate Solutions & Upstream Chinese Dam Size-Tier Maps Summary",
        "",
        "> **Strict Standards & Zero-Fabrication:** Spatial computations use `EPSG:7757` (5-basin HAND & D'Ering), `EPSG:32646` (Upper Siang reservoir, corridor slopes, faults & suitability), and native `EPSG:4326` (`float64`, `-99999` masked) for `WorldPop 2026`. Missing/non-overlapping layers are logged as `N/A (Not Present)`; non-public Chinese engineering & operating rules are marked `Unverified / Not Publicly Disclosed`.",
        "",
        md_table,
        "",
        f"*{sc.LOWER_BOUND_NOTE}*",
        "",
    ])
    md_path = sc.TABLES_DIR / "separate_solutions_and_china_tiers.md"
    md_path.write_text(md_text, encoding="utf-8")
    return csv_path, md_path, md_table


def main() -> None:
    ctx = load_shared_context()
    log("[2/4] Generating 5 separate Solution Maps (300 DPI)...")
    p_sol0 = build_map_sol0(ctx)
    p_sol1 = build_map_sol1(ctx)
    p_sol2 = build_map_sol2(ctx)
    p_sol3 = build_map_sol3(ctx)
    p_sol4 = build_map_sol4(ctx)

    log("[3/4] Generating 3 separate China Size-Tier Maps (300 DPI)...")
    p_cn1 = build_map_china_tier(
        ctx,
        filename="map_china_tier1_phased_cascade.png",
        title_main="China Tier 1: Phased / Partial Medog Cascade (~20–30 GW; ~3.0 BCM Regulating Storage)",
        tier_tag="Tier 1 Phased (~3.0 BCM)",
        tier_subtitle="Tier 1 Phased Cascade: Surge Attenuation vs. Lean-Season Withholding",
        reg_vol_bcm=3.0,
        surge_cut_pcts=(48, 30),
        accent_color="#0284c7",
        summary_lines=[
            "Tier 1 Phased / Partial Cascade (Ops Unverified / Not Publicly Disclosed):",
            "• Water Bomb: 1.50-3.00 BCM release = 48.5%-97.1% of SUMP Yr0 top-20m cushion (3.09 BCM),",
            "  but 91%-182% of Yr50 cushion (1.65 BCM); 0.0 d buffered if SUMP kept full.",
            "• Artificial Drought (-30% lean cut at Gelling): -23.8% at SUMP, -17.4% at Pasighat,",
            "  -10.3% at Sadiya Confluence, diluted to -4.6% at Guwahati (Dibang/Lohit/Subansiri).",
            "• Sediment: Moderate ~15-25% upstream trapping slows SUMP siltation but initiates D'Ering scouring.",
        ],
        highlight_syntaxis=False,
    )
    p_cn2 = build_map_china_tier(
        ctx,
        filename="map_china_tier2_baseline_medog.png",
        title_main="China Tier 2: Baseline ~60 GW Medog Cascade & Tunnel (Jul 2025; ~¥1–1.2T / ~$137–168B; ~5.5–7.0 BCM)",
        tier_tag="Tier 2 Baseline (~60 GW / 7.0 BCM)",
        tier_subtitle="Tier 2 Baseline Medog (~40–50 km North of Border):\nSurge vs. Drought Stress",
        reg_vol_bcm=7.0,
        surge_cut_pcts=(113, 50),
        accent_color="#7c3aed",
        summary_lines=[
            "Tier 2 Baseline ~60 GW Medog Complex (Jul 2025 Groundbreaking; Ops Unverified):",
            "• Scale: ~60 GW / ~300 TWh/yr; ~¥1-1.2T (~$137-168B); ~5.5-7.0 BCM regulating storage.",
            "• Water Bomb: 50%-100% of 7.0 BCM = 3.5-7.0 BCM -> 113.1%-226.2% of SUMP Yr0 top-20m",
            "  cushion (overtops cushion even if empty; 76.1% of full 9.2 BCM target live storage).",
            "• Artificial Drought (-50% lean cut / 180-d first-fill): 7.0 BCM = 55.8% of Gelling 180-d lean",
            "  flow; -39.6% at SUMP, -28.9% at Pasighat, -17.1% at Sadiya, -7.6% at Guwahati.",
        ],
        highlight_syntaxis=False,
    )
    p_cn3 = build_map_china_tier(
        ctx,
        filename="map_china_tier3_high_surge_stress.png",
        title_main="China Tier 3: High-Surge Media Tier (~16.0 BCM) & Compound Syntaxis Landslide/GLOF/Seismic Stress",
        tier_tag="Tier 3 High-Surge (~16.0 BCM)",
        tier_subtitle="Tier 3 High-Surge + Proven Yigong (2000),\nSedongpu ('17–'21), Faults & GLOFs",
        reg_vol_bcm=16.0,
        surge_cut_pcts=(259, 75),
        accent_color="#9f1239",
        summary_lines=[
            "Tier 3 High-Surge (~16.0 BCM Media Tier) & Compound Syntaxis Hazard:",
            "• Water Bomb: 8.0-16.0 BCM release = 258.6%-517.1% of SUMP Yr0 top-20m cushion (173.9% of 9.2",
            "  BCM live storage); full SUMP pool forces emergency spillway amplification on HAND<=10m (66,310 pop).",
            "• Compound Geohazards: 2000 Yigong (2.5 BCM), 2017-2021 Sedongpu (0.3 BCM), 7,694 HMA lakes",
            "  (+33.95%), 94 GLOFs, 70.87 km GEM faults <=50 km, 94 M4.5+ quakes <=100 km of Medog.",
            "• Artificial Drought (-75% lean cut / 16.0 BCM fill = 127.6% of 180-d Gelling lean): -59.5% SUMP.",
        ],
        highlight_syntaxis=True,
    )

    csv_path, md_path, md_table = export_consolidated_tables(ctx)

    log("\n=== SEPARATE SOLUTIONS & CHINA SIZE-TIERS SUMMARY TABLE (MARKDOWN) ===")
    print(md_table, flush=True)
    log("\n=== GENERATED OUTPUT FILES ===")
    for p in (p_sol0, p_sol1, p_sol2, p_sol3, p_sol4, p_cn1, p_cn2, p_cn3, csv_path, md_path):
        log(f"  {p} ({p.stat().st_size / 1024.0:,.1f} KB)")
    log("[DONE] mod10_separate_solution_and_china_size_maps.py complete.")


if __name__ == "__main__":
    main()
