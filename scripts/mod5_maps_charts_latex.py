"""
Module 5: Publication-Grade Python Cartography (4 PNG Maps @ 300 DPI),
Analytical Charts (3 PNG Figures @ 300 DPI), and Clean CSV + Markdown Summary Tables.
100% Python only -- NO LaTeX (.tex) and NO pdflatex.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import cartopy.crs as ccrs
import cartopy.feature as cfeature
import geopandas as gpd
import matplotlib.colors as mcolors
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rasterio
from matplotlib_scalebar.scalebar import ScaleBar
from rasterio.warp import Resampling, calculate_default_transform, reproject
from shapely.geometry import Point

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sump_common as sc

# Publication typography & styling
plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["DejaVu Serif", "Times New Roman", "Computer Modern Roman"],
    "axes.edgecolor": "#333333",
    "axes.linewidth": 0.8,
    "figure.dpi": 150,
    "savefig.dpi": 300,
})


def compute_multidirectional_hillshade(dem: np.ndarray, cellsize: float = 30.0) -> np.ndarray:
    """Compute MDOW-style multi-directional grayscale hillshade from DEM."""
    valid_vals = dem[np.isfinite(dem)]
    fill_val = float(np.nanmedian(valid_vals)) if len(valid_vals) > 0 else 0.0
    z = np.where(np.isfinite(dem), dem, fill_val)
    dz_dy, dz_dx = np.gradient(z, cellsize, cellsize)
    slope = np.arctan(np.hypot(dz_dx, dz_dy))
    aspect = np.arctan2(-dz_dx, dz_dy)
    hs_sum = np.zeros_like(z, dtype=np.float32)
    for az_deg, alt_deg, wt in ((315, 45, 0.4), (270, 35, 0.25), (360, 35, 0.2), (45, 30, 0.15)):
        az = np.radians(az_deg)
        alt = np.radians(alt_deg)
        hs = np.sin(alt) * np.cos(slope) + np.cos(alt) * np.sin(slope) * np.cos(az - aspect)
        hs_sum += wt * np.clip(hs, 0.0, 1.0)
    return hs_sum


def add_north_arrow(ax: plt.Axes, x: float = 0.95, y: float = 0.93) -> None:
    ax.annotate(
        "N",
        xy=(x, y),
        xytext=(x, y - 0.08),
        xycoords="axes fraction",
        ha="center",
        va="center",
        fontsize=10,
        fontweight="bold",
        color="#111111",
        arrowprops=dict(facecolor="#111111", edgecolor="#111111", width=2.5, headwidth=7, headlength=7),
        zorder=20,
    )


def add_locator_inset(
    fig: plt.Figure,
    rect: list[float],
    ar_state_4326: gpd.GeoDataFrame,
    focus_box_4326: tuple[float, float, float, float] | None = None,
    title: str = "Arunachal Pradesh",
) -> None:
    ax_in = fig.add_axes(rect, projection=ccrs.PlateCarree())
    ax_in.set_extent([89.0, 98.5, 24.5, 30.5], crs=ccrs.PlateCarree())
    ax_in.add_feature(cfeature.LAND.with_scale("50m"), facecolor="#f0efe9", edgecolor="none")
    ax_in.add_feature(cfeature.BORDERS.with_scale("50m"), linewidth=0.5, edgecolor="#666666", linestyle=":")
    ar_state_4326.plot(ax=ax_in, facecolor="#d9e2ec", edgecolor="#334e68", linewidth=0.7, transform=ccrs.PlateCarree())
    if focus_box_4326 is not None:
        w, s, e, n = focus_box_4326
        patch = mpatches.Rectangle(
            (w, s), e - w, n - s, linewidth=1.3, edgecolor="#b91c1c", facecolor="none", transform=ccrs.PlateCarree(), zorder=10
        )
        ax_in.add_patch(patch)
    ax_in.set_title(title, fontsize=7.5, pad=2, fontweight="bold")
    for spine in ax_in.spines.values():
        spine.set_linewidth(0.7)
        spine.set_edgecolor("#444444")


def save_png(fig: plt.Figure, base_path: Path) -> None:
    fig.savefig(base_path.with_suffix(".png"), dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def make_map1_mega_vs_modular(ar_state_4326: gpd.GeoDataFrame, vb_32646: gpd.GeoDataFrame) -> None:
    dem_path = sc.CACHE_DIR / "cop30_upper_siang_32646.tif"
    frl_280 = gpd.read_file(sc.OUTPUTS / "frl_280m_32646.gpkg")
    frl_300 = gpd.read_file(sc.OUTPUTS / "frl_300m_32646.gpkg")
    ror = gpd.read_file(sc.OUTPUTS / "frl_ror_cascade_32646.gpkg")
    ror_mid = ror[ror["scenario"] == "RoR_Cascade_22.5m"]

    bld_path = sc.find_deduplicated_buildings() or sc.find_first(["overture_buildings_upper_siang.gpkg"])
    rds_path = sc.find_first(["overture_roads_upper_siang.gpkg"])
    blds = gpd.read_file(bld_path).to_crs(sc.CRS_SIANG) if bld_path else None
    rds = gpd.read_file(rds_path).to_crs(sc.CRS_SIANG) if rds_path else None

    with rasterio.open(dem_path) as src:
        dem = src.read(1).astype(np.float32)
        ext = [src.bounds.left, src.bounds.right, src.bounds.bottom, src.bounds.top]
    hs = compute_multidirectional_hillshade(dem, 30.0)

    b = frl_300.total_bounds
    pad = 8000.0
    xlim = (b[0] - pad, b[2] + pad)
    ylim = (b[1] - pad, b[3] + pad)

    proj = ccrs.UTM(46)
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 7.2), subplot_kw={"projection": proj})
    titles = [
        "(a) Scenario A: Single Mega-Dam (280 m & 300 m FRL)",
        "(b) Scenario B: Modular RoR Cascade (15–30 m Head)",
    ]

    vil_csv = sc.TABLES_DIR / "mod2_affected_villages.csv"
    top_vils = []
    if vil_csv.exists():
        vdf = pd.read_csv(vil_csv)
        vsub = vdf[
            (vdf["scenario"] == "Mega-Dam 300 m (COP30)")
            & (~vdf["village"].astype(str).str.contains("Data Partially Available", case=False, na=True))
        ].sort_values("pop_area_weighted", ascending=False)
        top_names = vsub.head(8)["village"].tolist()
        top_vils = vb_32646[vb_32646["village"].isin(top_names)].drop_duplicates(subset=["village"]).copy()
        top_vils["rep_pt"] = top_vils.geometry.representative_point()

    for idx, ax in enumerate(axes):
        ax.set_extent([xlim[0], xlim[1], ylim[0], ylim[1]], crs=proj)
        ax.imshow(hs, extent=ext, origin="upper", cmap="Greys_r", vmin=0.1, vmax=0.95, alpha=0.55, transform=proj)
        if rds is not None and len(rds) > 0:
            rds.plot(ax=ax, color="#52606d", linewidth=0.55, alpha=0.7, zorder=4)
        if blds is not None and len(blds) > 0:
            b_pts = blds.copy()
            b_pts["geometry"] = b_pts.geometry.centroid
            b_pts.plot(ax=ax, color="#1f2933", markersize=1.2, alpha=0.5, zorder=5)

        if idx == 0:
            frl_300.plot(ax=ax, facecolor="#f59e0b", edgecolor="#b45309", linewidth=0.8, alpha=0.72, zorder=6)
            frl_280.plot(ax=ax, facecolor="#dc2626", edgecolor="#7f1d1d", linewidth=0.8, alpha=0.82, zorder=7)
        else:
            ror_mid.plot(ax=ax, facecolor="#0284c7", edgecolor="#0c4a6e", linewidth=0.8, alpha=0.85, zorder=7)

        dam_gdf = gpd.GeoDataFrame(geometry=[Point(sc.DAM_POUR_LON, sc.DAM_POUR_LAT)], crs=sc.CRS_WGS84).to_crs(sc.CRS_SIANG)
        dam_gdf.plot(ax=ax, marker="^", color="#111111", markersize=70, edgecolor="white", linewidth=0.8, zorder=12)

        if len(top_vils) > 0:
            for _, vr in top_vils.iterrows():
                pt = vr["rep_pt"]
                if xlim[0] <= pt.x <= xlim[1] and ylim[0] <= pt.y <= ylim[1]:
                    ax.text(
                        pt.x, pt.y, str(vr["village"]), fontsize=6.8, fontweight="bold",
                        color="#102a43", ha="center", va="bottom",
                        bbox=dict(boxstyle="round,pad=0.15", facecolor="white", alpha=0.72, edgecolor="none"),
                        zorder=11,
                    )

        gl = ax.gridlines(draw_labels=True, linewidth=0.4, color="#9aa5b1", alpha=0.5, linestyle="--")
        gl.top_labels = False
        gl.right_labels = (idx == 1)
        gl.left_labels = (idx == 0)
        gl.xlabel_style = {"size": 8}
        gl.ylabel_style = {"size": 8}

        ax.add_artist(ScaleBar(1.0, units="m", location="lower left", box_alpha=0.8, font_properties={"size": 8}))
        add_north_arrow(ax)
        ax.set_title(titles[idx], fontsize=10.5, fontweight="bold", pad=8)

    handles = [
        mpatches.Patch(facecolor="#dc2626", edgecolor="#7f1d1d", label="Mega-Dam 280 m FRL"),
        mpatches.Patch(facecolor="#f59e0b", edgecolor="#b45309", label="Mega-Dam 300 m FRL (+20 m cushion)"),
        mpatches.Patch(facecolor="#0284c7", edgecolor="#0c4a6e", label="Modular RoR Cascade (15–30 m)"),
        plt.Line2D([0], [0], color="#52606d", lw=1.2, label="Overture 2026 Roads"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#1f2933", markersize=4, label="Overture 2026 Buildings"),
        plt.Line2D([0], [0], marker="^", color="w", markerfacecolor="#111111", markersize=7, label="Candidate Dam Axis (28.496°N, 95.100°E)"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=True, fontsize=8.5, bbox_to_anchor=(0.5, -0.02))
    add_locator_inset(fig, [0.435, 0.66, 0.14, 0.22], ar_state_4326, focus_box_4326=(94.55, 28.40, 95.45, 29.22), title="Upper Siang")
    fig.suptitle("Upper Siang Submergence Comparison: Mega-Dam vs. Modular Run-of-the-River Cascade", fontsize=12.5, fontweight="bold", y=0.98)
    fig.text(
        0.5, -0.06,
        "Sources: Copernicus GLO-30 DEM (COP30), Overture Maps 2026, Survey of India Village Boundaries (EPSG:32646).",
        ha="center", fontsize=8, color="#444444", style="italic"
    )
    save_png(fig, sc.MAPS_DIR / "map1_mega_vs_modular")


def make_map2_arunachal_5basin(ar_state_4326: gpd.GeoDataFrame) -> None:
    dem_7757 = sc.CACHE_DIR / "cop30_arunachal_90m_7757.tif"
    hand_7757 = sc.CACHE_DIR / "hand_arunachal_90m_7757.tif"
    basins = gpd.read_file(sc.OUTPUTS / "arunachal_5basins_7757.gpkg").to_crs(sc.CRS_WGS84)
    df_b = pd.read_csv(sc.TABLES_DIR / "mod3_arunachal_5basin_flood.csv")
    rivers = gpd.read_file(sc.find_hydrorivers_gdb(), bbox=(91.2, 26.4, 97.7, 29.8))
    rivers = rivers[rivers["DIS_AV_CMS"] >= 50.0]

    with rasterio.open(dem_7757) as src:
        dst_trans, dst_w, dst_h = calculate_default_transform(src.crs, sc.CRS_WGS84, src.width, src.height, *src.bounds)
        dem_4326 = np.full((dst_h, dst_w), np.nan, dtype=np.float32)
        reproject(
            source=rasterio.band(src, 1), destination=dem_4326,
            src_transform=src.transform, src_crs=src.crs, src_nodata=src.nodata,
            dst_transform=dst_trans, dst_crs=sc.CRS_WGS84, dst_nodata=np.nan,
            resampling=Resampling.bilinear,
        )
    with rasterio.open(hand_7757) as hsrc:
        hand_4326 = np.full((dst_h, dst_w), np.nan, dtype=np.float32)
        reproject(
            source=rasterio.band(hsrc, 1), destination=hand_4326,
            src_transform=hsrc.transform, src_crs=hsrc.crs, src_nodata=hsrc.nodata,
            dst_transform=dst_trans, dst_crs=sc.CRS_WGS84, dst_nodata=np.nan,
            resampling=Resampling.nearest,
        )

    hs = compute_multidirectional_hillshade(dem_4326, 90.0)
    ext = [dst_trans.c, dst_trans.c + dst_w * dst_trans.a, dst_trans.f + dst_h * dst_trans.e, dst_trans.f]

    fig, ax = plt.subplots(figsize=(12.5, 7.6), subplot_kw={"projection": ccrs.PlateCarree()})
    ax.set_extent([91.4, 97.6, 26.5, 29.6], crs=ccrs.PlateCarree())
    ax.imshow(hs, extent=ext, origin="upper", cmap="Greys_r", vmin=0.1, vmax=0.95, alpha=0.5, transform=ccrs.PlateCarree())

    flood_class = np.full_like(hand_4326, np.nan)
    flood_class[(hand_4326 >= 0) & (hand_4326 <= 10.0)] = 1.0
    flood_class[(hand_4326 >= 0) & (hand_4326 <= 5.0)] = 2.0
    cmap_flood = mcolors.ListedColormap(["#f59e0b", "#dc2626"])
    ax.imshow(flood_class, extent=ext, origin="upper", cmap=cmap_flood, vmin=1.0, vmax=2.0, alpha=0.78, transform=ccrs.PlateCarree(), zorder=5)

    rivers.plot(ax=ax, color="#0369a1", linewidth=0.75, alpha=0.8, transform=ccrs.PlateCarree(), zorder=6)
    basins.plot(ax=ax, facecolor="none", edgecolor="#1e293b", linewidth=1.2, linestyle="--", transform=ccrs.PlateCarree(), zorder=8)
    ar_state_4326.boundary.plot(ax=ax, color="#111111", linewidth=1.3, transform=ccrs.PlateCarree(), zorder=9)

    label_offsets = {
        "Kameng": (-0.15, 0.05),
        "Subansiri": (-0.25, -0.08),
        "Siang": (-0.52, 0.22),
        "Dibang": (0.48, 0.12),
        "Lohit": (0.18, -0.15),
    }
    for _, brow in basins.iterrows():
        bname = brow["basin"]
        pt = brow.geometry.representative_point()
        dx, dy = label_offsets.get(bname, (0.0, 0.0))
        stat = df_b[df_b["basin"] == bname].iloc[0]
        pop_raw = stat["exposed_pop_hand5m"]
        try:
            pop_lbl = f"WP Pop≤5m: {float(pop_raw):,.0f}"
        except (ValueError, TypeError):
            pop_lbl = f"SOI Pop≤5m: {float(stat['exposed_soi_pop_hand5m']):,.0f}"
        soi_lbl = f"SOI≤5m: {float(stat['exposed_soi_pop_hand5m']):,.0f}"
        area_lbl = f"Area≤5m: {float(stat['hand_le_5m_km2']):,.0f} km²"
        bld_raw = stat.get("exposed_bld_hand5m")
        try:
            bld_lbl = f" | Bldgs≤5m: {int(float(bld_raw)):,}"
        except (ValueError, TypeError):
            bld_lbl = ""
        lbl = f"{bname} Basin\n{pop_lbl}\n{soi_lbl} | {area_lbl}{bld_lbl}"
        ax.text(
            pt.x + dx, pt.y + dy, lbl, fontsize=7.3, fontweight="bold", ha="center", va="center",
            bbox=dict(boxstyle="round,pad=0.25", facecolor="white", alpha=0.88, edgecolor="#334e68", lw=0.7),
            transform=ccrs.PlateCarree(), zorder=12,
        )

    gl = ax.gridlines(draw_labels=True, linewidth=0.4, color="#9aa5b1", alpha=0.5, linestyle="--")
    gl.top_labels = False
    gl.right_labels = False
    gl.xlabel_style = {"size": 8.5}
    gl.ylabel_style = {"size": 8.5}
    ax.add_artist(ScaleBar(111_320.0 * np.cos(np.radians(28.0)), units="m", location="lower right", box_alpha=0.85, font_properties={"size": 8.5}))
    add_north_arrow(ax, x=0.96, y=0.93)

    handles = [
        mpatches.Patch(facecolor="#dc2626", label="High Flood Zone (HAND ≤ 5 m)"),
        mpatches.Patch(facecolor="#f59e0b", label="Moderate Flood Zone (5 < HAND ≤ 10 m)"),
        plt.Line2D([0], [0], color="#0369a1", lw=1.3, label="HydroRIVERS Major Trunks (≥ 50 m³/s)"),
        plt.Line2D([0], [0], color="#1e293b", lw=1.2, ls="--", label="5-Basin Hydrological Boundaries"),
    ]
    ax.legend(handles=handles, loc="lower left", frameon=True, fontsize=8.5, facecolor="white", framealpha=0.9)
    add_locator_inset(fig, [0.135, 0.59, 0.16, 0.21], ar_state_4326, focus_box_4326=(91.5, 26.6, 97.5, 29.55), title="NE India Context")
    ax.set_title("Arunachal Pradesh 5-Basin HAND Flood-Risk Screening (WorldPop 2026 & SOI Census)", fontsize=12, fontweight="bold", pad=14)
    fig.text(
        0.5, 0.02,
        "Sources: Copernicus GLO-30 DEM (HAND via WhiteboxTools), HydroRIVERS v10, WorldPop 2026 (EPSG:4326), SOI Census, Google/Overture Buildings, JRC GSW v1.4 (EPSG:7757).",
        ha="center", fontsize=8, color="#444444", style="italic"
    )
    save_png(fig, sc.MAPS_DIR / "map2_arunachal_5basin_flood")


def make_map3_transboundary_hazards(ar_state_4326: gpd.GeoDataFrame) -> None:
    basin = gpd.read_file(sc.OUTPUTS / "yarlung_upstream_gelling_32646.gpkg").to_crs(sc.CRS_WGS84)
    up_riv = gpd.read_file(sc.OUTPUTS / "yarlung_upstream_rivers_4326.gpkg")
    up_riv = up_riv[up_riv["DIS_AV_CMS"] >= 30.0]
    lakes = gpd.read_file(sc.OUTPUTS / "yarlung_glacial_lakes_2022_2024_32646.gpkg").to_crs(sc.CRS_WGS84)
    glofs = gpd.read_file(sc.OUTPUTS / "yarlung_hmaglofdb_v4_32646.gpkg").to_crs(sc.CRS_WGS84)

    faults = gpd.read_file(sc.find_first(["gem_active_faults.geojson"])).cx[82.0:97.5, 26.5:31.5]
    eq_path = sc.find_first(["*usgs*.csv"])
    eq_df = pd.read_csv(eq_path).dropna(subset=["latitude", "longitude", "mag"]) if eq_path else pd.DataFrame()

    fig, ax = plt.subplots(figsize=(13.0, 6.8), subplot_kw={"projection": ccrs.PlateCarree()})
    ax.set_extent([81.5, 97.6, 26.5, 31.8], crs=ccrs.PlateCarree())
    ax.add_feature(cfeature.LAND.with_scale("50m"), facecolor="#f5f5f4", edgecolor="none")
    ax.add_feature(cfeature.BORDERS.with_scale("50m"), linewidth=0.7, edgecolor="#78716c", linestyle=":")

    basin.plot(ax=ax, facecolor="#e0f2fe", edgecolor="#0284c7", linewidth=1.0, alpha=0.55, zorder=2)
    ar_state_4326.plot(ax=ax, facecolor="#fef3c7", edgecolor="#92400e", linewidth=0.9, alpha=0.35, zorder=2)
    up_riv.plot(ax=ax, color="#0369a1", linewidth=0.7, alpha=0.7, zorder=3)
    faults.plot(ax=ax, color="#9333ea", linewidth=1.0, alpha=0.8, zorder=4)

    if len(lakes) > 0:
        lakes_pts = lakes.copy()
        lakes_pts["geometry"] = lakes_pts.geometry.centroid
        lakes_pts.plot(ax=ax, color="#06b6d4", markersize=2.5, alpha=0.7, zorder=5)

    if len(glofs) > 0:
        glofs.plot(ax=ax, marker="D", color="#dc2626", markersize=22, edgecolor="white", linewidth=0.4, zorder=8)

    if len(eq_df) > 0:
        eq_gdf = gpd.GeoDataFrame(eq_df, geometry=gpd.points_from_xy(eq_df["longitude"], eq_df["latitude"]), crs=sc.CRS_WGS84)
        shallow = eq_gdf[pd.to_numeric(eq_gdf["depth"], errors="coerce") < 35.0]
        deep = eq_gdf[pd.to_numeric(eq_gdf["depth"], errors="coerce") >= 35.0]
        if len(deep) > 0:
            deep.plot(ax=ax, marker="o", color="#f59e0b", markersize=deep["mag"] ** 2.2, alpha=0.55, edgecolor="#78350f", lw=0.4, zorder=6)
        if len(shallow) > 0:
            shallow.plot(ax=ax, marker="o", color="#b91c1c", markersize=shallow["mag"] ** 2.2, alpha=0.7, edgecolor="#450a0a", lw=0.5, zorder=7)

    dam_pt = gpd.GeoDataFrame(geometry=[Point(sc.DAM_POUR_LON, sc.DAM_POUR_LAT)], crs=sc.CRS_WGS84)
    gel_pt = gpd.GeoDataFrame(geometry=[Point(sc.GELLING_LON, sc.GELLING_LAT)], crs=sc.CRS_WGS84)
    dam_pt.plot(ax=ax, marker="^", color="#111111", markersize=90, edgecolor="white", lw=0.9, zorder=12)
    gel_pt.plot(ax=ax, marker="s", color="#16a34a", markersize=45, edgecolor="white", lw=0.8, zorder=12)
    ax.text(sc.DAM_POUR_LON + 0.15, sc.DAM_POUR_LAT - 0.18, "SUMP Dam Axis", fontsize=8, fontweight="bold", zorder=13)
    ax.text(sc.GELLING_LON + 0.15, sc.GELLING_LAT + 0.12, "Gelling", fontsize=8, fontweight="bold", color="#14532d", zorder=13)

    gl = ax.gridlines(draw_labels=True, linewidth=0.4, color="#9aa5b1", alpha=0.5, linestyle="--")
    gl.top_labels = False
    gl.right_labels = False
    gl.xlabel_style = {"size": 8.5}
    gl.ylabel_style = {"size": 8.5}
    ax.add_artist(ScaleBar(111_320.0 * np.cos(np.radians(29.0)), units="m", location="lower left", box_alpha=0.85, font_properties={"size": 8.5}))
    add_north_arrow(ax, x=0.96, y=0.92)

    handles = [
        mpatches.Patch(facecolor="#e0f2fe", edgecolor="#0284c7", label="Upstream Yarlung Tsangpo Basin (above Gelling)"),
        plt.Line2D([0], [0], color="#9333ea", lw=1.3, label="GEM Global Active Faults"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#06b6d4", markersize=5, label="HMA Glacial Lakes (2022–2024)"),
        plt.Line2D([0], [0], marker="D", color="w", markerfacecolor="#dc2626", markersize=6, label="Historical GLOFs (HMAGLOFDB v4.0)"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#b91c1c", markersize=7, label="USGS M4.5+ Shallow Quakes (<35 km)"),
        plt.Line2D([0], [0], marker="^", color="w", markerfacecolor="#111111", markersize=7, label="SUMP Candidate Corridor"),
    ]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.06), ncol=3, frameon=True, fontsize=8.0, facecolor="white", framealpha=0.95)
    ax.set_title("Transboundary Hazard Corridor: Upstream Glacial Lakes, GLOFs, Active Faults & Seismic Activity", fontsize=12, fontweight="bold", pad=10)
    fig.text(
        0.5, -0.04,
        "Sources: HMA Glacial Lake Inventory (2022–2024), HMAGLOFDB v4.0, GEM Global Active Faults, USGS ComCat M4.5+ (1900–2026), HydroRIVERS v10.",
        ha="center", fontsize=8, color="#444444", style="italic"
    )
    save_png(fig, sc.MAPS_DIR / "map3_transboundary_hazards")


def make_map4_resettlement_suitability(ar_state_4326: gpd.GeoDataFrame) -> None:
    dem_path = sc.CACHE_DIR / "cop30_upper_siang_district_32646.tif"
    us_dist = gpd.read_file(sc.OUTPUTS / "upper_siang_district_32646.gpkg")
    frl_300 = gpd.read_file(sc.OUTPUTS / "frl_300m_32646.gpkg")
    blocks = gpd.read_file(sc.OUTPUTS / "resettlement_suitable_blocks_32646.gpkg")
    m4 = json.loads((sc.TABLES_DIR / "mod4_summary.json").read_text(encoding="utf-8"))["resettlement_suitability"]

    with rasterio.open(dem_path) as src:
        dem = src.read(1).astype(np.float32)
        ext = [src.bounds.left, src.bounds.right, src.bounds.bottom, src.bounds.top]
    hs = compute_multidirectional_hillshade(dem, 30.0)

    b = us_dist.total_bounds
    pad = 4000.0
    proj = ccrs.UTM(46)
    fig, ax = plt.subplots(figsize=(10.5, 8.2), subplot_kw={"projection": proj})
    ax.set_extent([b[0] - pad, b[2] + pad, b[1] - pad, b[3] + pad], crs=proj)
    ax.imshow(hs, extent=ext, origin="upper", cmap="Greys_r", vmin=0.1, vmax=0.95, alpha=0.58, transform=proj)

    us_dist.boundary.plot(ax=ax, color="#1e293b", linewidth=1.3, zorder=6)
    frl_300.plot(ax=ax, facecolor="#dc2626", edgecolor="#7f1d1d", linewidth=0.8, alpha=0.8, zorder=7)
    if len(blocks) > 0:
        blocks.plot(ax=ax, facecolor="#16a34a", edgecolor="#14532d", linewidth=0.9, alpha=0.9, zorder=8)

    gl = ax.gridlines(draw_labels=True, linewidth=0.4, color="#9aa5b1", alpha=0.5, linestyle="--")
    gl.top_labels = False
    gl.right_labels = False
    gl.xlabel_style = {"size": 8.5}
    gl.ylabel_style = {"size": 8.5}
    ax.add_artist(ScaleBar(1.0, units="m", location="lower left", box_alpha=0.85, font_properties={"size": 8.5}))
    add_north_arrow(ax, x=0.95, y=0.93)

    rep300 = m4.get("replacement_ratio_vs_300m")
    rep_str = f"{rep300:.2f}x" if rep300 is not None else "N/A"
    sub300 = m4.get("submerged_cropland_300m_ha")
    sub_str = f"{sub300:,.1f} ha" if sub300 is not None else "N/A"
    callout = (
        f"Contiguous Blocks ≥ 10 ha: {m4['contiguous_10ha_blocks_count']}\n"
        f"Available Arable Land: {m4['available_arable_ge_10ha_ha']:,.1f} ha\n"
        f"Submerged Cropland (300 m): {sub_str}\n"
        f"Replacement Ratio (vs. 300 m): {rep_str}"
    )
    ax.text(
        0.03, 0.96, callout, transform=ax.transAxes, ha="left", va="top", fontsize=8.8, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="white", alpha=0.92, edgecolor="#334e68", lw=0.8),
        zorder=15,
    )

    handles = [
        mpatches.Patch(facecolor="#16a34a", edgecolor="#14532d", label="Suitable Arable Blocks ≥ 10 ha (Slope ≤ 15°, Elev ≤ 1,500 m, Non-Forest)"),
        mpatches.Patch(facecolor="#dc2626", edgecolor="#7f1d1d", label="Mega-Dam 300 m FRL Submergence"),
        plt.Line2D([0], [0], color="#1e293b", lw=1.3, label="Upper Siang District Boundary"),
    ]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.05), ncol=1, frameon=True, fontsize=8.2, facecolor="white", framealpha=0.94)
    add_locator_inset(fig, [0.73, 0.67, 0.16, 0.18], ar_state_4326, focus_box_4326=(94.3, 28.2, 95.6, 29.3), title="Upper Siang")
    ax.set_title("Upper Siang District: 'Land-for-Land' Arable Resettlement Suitability Audit", fontsize=12, fontweight="bold", pad=14)
    fig.text(
        0.5, -0.09,
        "Sources: COP30 DEM (30 m slope/elevation), ESA WorldCover 2021, Overture Maps 2026, Survey of India Boundaries (EPSG:32646).",
        ha="center", fontsize=8, color="#444444", style="italic"
    )
    save_png(fig, sc.MAPS_DIR / "map4_resettlement_suitability")


def make_charts() -> None:
    eav = pd.read_csv(sc.TABLES_DIR / "mod1_eav_curve.csv")
    brune = pd.read_csv(sc.TABLES_DIR / "mod1_brune_sedimentation.csv")
    m1_sum = json.loads((sc.TABLES_DIR / "mod1_summary.json").read_text(encoding="utf-8"))

    # Chart 1: E-A-V Curve + 50-Year Brune Decay
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.0, 5.2))
    base = eav[(eav["dem_source"] == "COP30") & (eav["sensitivity"] == "baseline")].sort_values("dam_height_m")
    low = eav[eav["sensitivity"] == "COP30_minus5m"].sort_values("dam_height_m")
    high = eav[eav["sensitivity"] == "COP30_plus5m"].sort_values("dam_height_m")

    ax1.fill_between(base["dam_height_m"], low["total_volume_bcm"], high["total_volume_bcm"], color="#93c5fd", alpha=0.35, label="COP30 ±5 m Vertical Sensitivity")
    ax1.plot(base["dam_height_m"], base["total_volume_bcm"], color="#1d4ed8", lw=2.3, label="Total Canyon Storage (COP30)")
    for extra_dem, col, ls_style in (("AW3D30", "#7c3aed", "-."), ("GEDTM30", "#b45309", ":")):
        ed = eav[(eav["dem_source"] == extra_dem) & (eav["sensitivity"] == "baseline")].sort_values("dam_height_m")
        if len(ed) > 0:
            ax1.plot(ed["dam_height_m"], ed["total_volume_bcm"], color=col, lw=1.7, ls=ls_style, label=f"Total Storage ({extra_dem})")
    ax1.plot(base["dam_height_m"], base["active_top20m_bcm"], color="#059669", lw=2.0, ls="--", label="Top-20 m Active Drawdown (COP30)")
    ax1.axhline(9.2, color="#dc2626", lw=1.4, ls=":", label="Proposed 9.2 BCM Target")
    ax1.axvline(280, color="#6b7280", lw=0.9, ls="-.")
    ax1.axvline(300, color="#6b7280", lw=0.9, ls="-.")
    v280 = m1_sum["cop30_280m"]["total_volume_bcm"]
    v300 = m1_sum["cop30_300m"]["total_volume_bcm"]
    ax1.annotate(
        f"280 m:\n{v280:.2f} BCM", xy=(280, v280), xytext=(246, v280 - 2.3),
        ha="center", fontsize=8, fontweight="bold", color="#111827",
        arrowprops=dict(arrowstyle="->", color="#4b5563", lw=0.8),
    )
    ax1.annotate(
        f"300 m:\n{v300:.2f} BCM", xy=(300, v300), xytext=(274, v300 + 1.1),
        ha="center", fontsize=8, fontweight="bold", color="#111827",
        arrowprops=dict(arrowstyle="->", color="#4b5563", lw=0.8),
    )
    dv = m1_sum.get("dem_validation", {})
    val_lines = []
    if dv.get("cop30_vs_aw3d30_rmse_m") is not None:
        val_lines.append(f"COP30 vs AW3D30 RMSE: {dv['cop30_vs_aw3d30_rmse_m']:.2f} m (MAE {dv['cop30_vs_aw3d30_mae_m']:.2f} m)")
    if dv.get("canopy_bias_cop30_minus_gedtm30_mean_m") is not None:
        val_lines.append(f"Canopy Bias (COP30-GEDTM30): {dv['canopy_bias_cop30_minus_gedtm30_mean_m']:+.2f} m")
    if val_lines:
        ax1.text(0.97, 0.04, "\n".join(val_lines), transform=ax1.transAxes, ha="right", va="bottom", fontsize=7.5,
                 bbox=dict(boxstyle="round,pad=0.25", facecolor="#f8fafc", edgecolor="#cbd5e1"))
    ax1.set_xlabel("Dam Height Above Riverbed (m)", fontsize=9.5)
    ax1.set_ylabel("Cumulative Storage Volume (BCM)", fontsize=9.5)
    ax1.set_title("(a) Elevation–Volume Curve (Pour Point Z₀ = {:.1f} m)".format(m1_sum["riverbed_z0_m"]), fontsize=10.5, fontweight="bold")
    ax1.grid(True, ls="--", alpha=0.35)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="upper left", fontsize=8, frameon=True)

    for h, col, lbl in ((280, "#b45309", "280 m FRL"), (300, "#1d4ed8", "300 m FRL")):
        sub = brune[brune["dam_height_m"] == h]
        mid = sub[sub["sediment_load_mt_yr"] == 230.0].sort_values("year")
        lo = sub[sub["sediment_load_mt_yr"] == 250.0].sort_values("year")
        hi = sub[sub["sediment_load_mt_yr"] == 210.0].sort_values("year")
        ax2.fill_between(mid["year"], lo["remaining_total_bcm"], hi["remaining_total_bcm"], color=col, alpha=0.2)
        ax2.plot(mid["year"], mid["remaining_total_bcm"], color=col, lw=2.2, label=f"{lbl} (230 Mt/yr mid; 210–250 band)")
        y50 = mid[mid["year"] == 50].iloc[0]
        y_off = 1.25 if h == 300 else -1.15
        ax2.annotate(f"Yr 50: {y50['remaining_total_bcm']:.2f} BCM\n(-{y50['pct_storage_lost']:.1f}%)", xy=(50, y50["remaining_total_bcm"]), xytext=(35, y50["remaining_total_bcm"] + y_off), fontsize=8, fontweight="bold", color=col, arrowprops=dict(arrowstyle="->", color=col, lw=0.9))

    ax2.set_xlabel("Reservoir Operation Year", fontsize=9.5)
    ax2.set_ylabel("Remaining Total Storage (BCM)", fontsize=9.5)
    ax2.set_title("(b) 50-Year Brune Sedimentation Decay (210–250 Mt/yr)", fontsize=10.5, fontweight="bold")
    ax2.grid(True, ls="--", alpha=0.35)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.legend(loc="lower left", fontsize=8, frameon=True)
    fig.tight_layout()
    save_png(fig, sc.CHARTS_DIR / "chart1_volume_and_brune")

    # Chart 2: Mega-Dam vs Modular Exposure per 1,000 MW
    exp = pd.read_csv(sc.TABLES_DIR / "mega_vs_modular_exposure.csv")
    r280 = exp[exp["scenario"] == "Mega-Dam 280 m (COP30)"].iloc[0]
    r300 = exp[exp["scenario"] == "Mega-Dam 300 m (COP30)"].iloc[0]
    r280_lo = exp[exp["scenario"] == "Mega-Dam 280 m (-5 m sens.)"].iloc[0]
    r280_hi = exp[exp["scenario"] == "Mega-Dam 280 m (+5 m sens.)"].iloc[0]
    r300_lo = exp[exp["scenario"] == "Mega-Dam 300 m (-5 m sens.)"].iloc[0]
    r300_hi = exp[exp["scenario"] == "Mega-Dam 300 m (+5 m sens.)"].iloc[0]
    ror_mid = exp[exp["scenario"] == "Modular RoR 22.5 m (mid)"].iloc[0]
    ror_lo = exp[exp["scenario"] == "Modular RoR 15 m"].iloc[0]
    ror_hi = exp[exp["scenario"] == "Modular RoR 30 m"].iloc[0]

    has_wp = pd.to_numeric(exp["pop_per_1000mw"], errors="coerce").notna().all()
    pop_col = "pop_per_1000mw" if has_wp else "soi_pop_per_1000mw"
    pop_title = (
        "Displaced Population\n(WorldPop 2026 / 1,000 MW)"
        if has_wp
        else "Displaced Population\n(SOI Census / 1,000 MW)"
    )

    has_dedup = "deduplicated_buildings_per_1000mw" in exp.columns and pd.to_numeric(exp["deduplicated_buildings_per_1000mw"], errors="coerce").notna().all()
    bld_col = "deduplicated_buildings_per_1000mw" if has_dedup else "buildings_per_1000mw"
    bld_title = "Submerged Unique Buildings\n(Deduplicated Google+Overture/OSM / 1,000 MW)" if has_dedup else "Submerged Buildings\n(Overture 2026 / 1,000 MW)"

    metrics = [
        (pop_col, pop_title),
        (bld_col, bld_title),
        ("cropland_ha_per_1000mw", "Submerged Cropland\n(WorldCover ha / 1,000 MW)"),
        ("roads_km_per_1000mw", "Severed Roads\n(Overture km / 1,000 MW)"),
    ]
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 7.6))
    axes_flat = axes.flatten()
    for i, (col, title_txt) in enumerate(metrics):
        ax = axes_flat[i]
        vals = [
            float(pd.to_numeric(ror_mid[col], errors="coerce") or 0.0),
            float(pd.to_numeric(r280[col], errors="coerce") or 0.0),
            float(pd.to_numeric(r300[col], errors="coerce") or 0.0),
        ]
        err_low = [
            max(0.0, vals[0] - float(pd.to_numeric(ror_lo[col], errors="coerce") or vals[0])),
            max(0.0, vals[1] - float(pd.to_numeric(r280_lo[col], errors="coerce") or vals[1])),
            max(0.0, vals[2] - float(pd.to_numeric(r300_lo[col], errors="coerce") or vals[2])),
        ]
        err_high = [
            max(0.0, float(pd.to_numeric(ror_hi[col], errors="coerce") or vals[0]) - vals[0]),
            max(0.0, float(pd.to_numeric(r280_hi[col], errors="coerce") or vals[1]) - vals[1]),
            max(0.0, float(pd.to_numeric(r300_hi[col], errors="coerce") or vals[2]) - vals[2]),
        ]
        labels = ["Modular RoR\n(15–30 m)", "Mega-Dam\n280 m FRL", "Mega-Dam\n300 m FRL"]
        colors = ["#0284c7", "#f59e0b", "#dc2626"]
        y_pos = np.arange(len(labels))
        ax.barh(y_pos, vals, xerr=[err_low, err_high], color=colors, height=0.55, capsize=4, edgecolor="#222222", lw=0.6)
        ax.set_yticks(y_pos)
        ax.set_yticklabels(labels, fontsize=8.5)
        for yp, v, eh in zip(y_pos, vals, err_high):
            ax.text(v + eh + max(vals + [1.0]) * 0.03, yp, f"{v:,.1f}", va="center", fontsize=8.5, fontweight="bold")
        ax.set_xlim(0, max(vals[2] + err_high[2], 1.0) * 1.25)
        ax.set_title(title_txt, fontsize=9.8, fontweight="bold")
        ax.grid(axis="x", ls="--", alpha=0.35)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    fig.suptitle("Exposure Intensity per 1,000 MW Installed Capacity (11,000 MW Basis, With Sensitivity Error Bars)", fontsize=12, fontweight="bold")
    fig.tight_layout(rect=[0, 0.02, 1, 0.95])
    save_png(fig, sc.CHARTS_DIR / "chart2_exposure_per_1000mw")

    # Chart 3: Panel A = SWOT WSE (if present) or Upstream Glacial Lake Expansion & GLOFs, Panel B = IMD 2020-2025 Peaks
    m3 = json.loads((sc.TABLES_DIR / "mod3_summary.json").read_text(encoding="utf-8"))
    m4 = json.loads((sc.TABLES_DIR / "mod4_summary.json").read_text(encoding="utf-8"))["glacial_lakes_and_glofs"]
    imd = pd.read_csv(sc.TABLES_DIR / "mod3_imd_siang_rainfall.csv")
    swot_csv = sc.TABLES_DIR / "mod3_swot_wse.csv"

    import matplotlib.dates as mdates

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.0, 5.2))
    swot_plotted = False
    if swot_csv.exists() and m3.get("swot_valid_obs", 0) > 0:
        sdf = pd.read_csv(swot_csv)
        sdf["time_dt"] = pd.to_datetime(sdf["time_str"], errors="coerce")
        sdf["wse_num"] = pd.to_numeric(sdf["wse"], errors="coerce")
        sdf = sdf.dropna(subset=["time_dt", "wse_num"]).sort_values("time_dt")
        if len(sdf) > 0:
            # Separate phase-consistent mainstem reaches (stage span < 50 m) from canyon layover-affected reaches
            label_map = {
                "swot_pasighat_outflow_45291000041_2.0.csv": "Pasighat Outflow (med. 144.9 m)",
                "swot_gelling_upper_45291000631_2.0.csv": "Upper Siang / Gelling (med. 427.0 m)",
                "swot_gelling_upper_45291000671_D.csv": "Yarlung-Siang Entry (med. 503.4 m)",
            }
            consistent_groups = []
            dropped_reaches = 0
            for src_name, grp in sdf.groupby("source_file"):
                span = float(grp["wse_num"].max() - grp["wse_num"].min())
                if span < 50.0 and len(grp) >= 5:
                    consistent_groups.append((src_name, grp))
                else:
                    dropped_reaches += 1
            if consistent_groups:
                for src_name, grp in consistent_groups:
                    med_v = float(grp["wse_num"].median())
                    lbl = label_map.get(src_name, f"{src_name.replace('swot_', '').replace('.csv', '')} (med. {med_v:.1f} m)")
                    ax1.plot(grp["time_dt"], grp["wse_num"], marker="o", ms=3.2, lw=1.3, label=lbl)
                ax1.xaxis.set_major_locator(mdates.MonthLocator(interval=4))
                ax1.xaxis.set_major_formatter(mdates.DateFormatter("%Y-%m"))
                ax1.tick_params(axis="x", rotation=25, labelsize=8.5)
                ax1.set_ylim(100, 560)
                ax1.set_ylabel("Water Surface Elevation (m a.s.l.)", fontsize=9.5)
                n_clean = sum(len(g) for _, g in consistent_groups)
                ax1.set_title(f"(a) NASA SWOT RiverSP Siang Trunk WSE (n = {n_clean} clean / {len(sdf)} total obs)", fontsize=9.8, fontweight="bold")
                ax1.legend(loc="center right", fontsize=7.8, frameon=True)
                if dropped_reaches > 0:
                    ax1.text(
                        0.02, 0.96,
                        f"Note: {dropped_reaches} steep-canyon reaches with >50 m KaRIn phase layover excluded from plot (retained in CSV).",
                        transform=ax1.transAxes, ha="left", va="top", fontsize=7.2, style="italic",
                        bbox=dict(boxstyle="round,pad=0.2", facecolor="#f8fafc", edgecolor="#cbd5e1"),
                    )
                ax1.grid(True, ls="--", alpha=0.35)
                ax1.spines["top"].set_visible(False)
                ax1.spines["right"].set_visible(False)
                swot_plotted = True

    if not swot_plotted:
        epochs = ["2016–2017\nMedian", "2022–2024\nMedian"]
        areas = [m4.get("gl_2016_2017_area_km2", 0.0), m4.get("gl_2022_2024_area_km2", 0.0)]
        counts = [m4.get("gl_2016_2017_count", 0), m4.get("gl_2022_2024_count", 0)]
        bars = ax1.bar(epochs, areas, color=["#38bdf8", "#0284c7"], width=0.45, edgecolor="#0c4a6e")
        for b_bar, a, c in zip(bars, areas, counts):
            ax1.text(b_bar.get_x() + b_bar.get_width() / 2, a + max(areas + [1.0]) * 0.02, f"{a:,.1f} km²\n({c:,} lakes)", ha="center", va="bottom", fontsize=8.8, fontweight="bold")
        ax1.set_ylim(0, max(areas + [1.0]) * 1.25)
        ax1.set_ylabel("Total Glacial Lake Area (km²)", fontsize=9.5)
        ax1.set_title(
            f"(a) Upstream Glacial Lake Expansion (+{m4.get('gl_expansion_2016_2024_pct', 0):.1f}%) & {m4.get('glof_events_upstream_gelling', 0)} Historical GLOFs",
            fontsize=10.0, fontweight="bold"
        )
        ax1.grid(axis="y", ls="--", alpha=0.35)
        ax1.spines["top"].set_visible(False)
        ax1.spines["right"].set_visible(False)
        ax1.text(
            0.5, 0.06,
            "SWOT Version D CSVs: N/A (Not Present)\nShowing HMA Glacial Lake Growth Upstream of Gelling",
            transform=ax1.transAxes, ha="center", fontsize=7.8, style="italic",
            bbox=dict(boxstyle="round,pad=0.25", facecolor="#f8fafc", edgecolor="#cbd5e1")
        )

    x = np.arange(len(imd))
    w = 0.36
    b1 = ax2.bar(x - w / 2, imd["max_1day_basin_mean_mm"], width=w, color="#0d9488", label="Annual Max 1-Day Basin Mean (mm)")
    b3 = ax2.bar(x + w / 2, imd["max_3day_basin_mean_mm"], width=w, color="#1e40af", label="Annual Max 3-Day Basin Mean (mm)")
    for bb in list(b1) + list(b3):
        h = bb.get_height()
        ax2.text(bb.get_x() + bb.get_width() / 2, h + 2.0, f"{h:.0f}", ha="center", va="bottom", fontsize=7.8)
    ax2.set_xticks(x)
    ax2.set_xticklabels(imd["year"].astype(str), fontsize=9)
    ax2.set_ylabel("Monsoon Peak Rainfall (mm)", fontsize=9.5)
    ax2.set_title("(b) Siang Basin IMD 0.25° Monsoon Peaks (2020–2025, n = 6 yr; GEV skipped < 20 yr)", fontsize=9.8, fontweight="bold")
    ax2.set_ylim(0, float(imd["max_3day_basin_mean_mm"].max()) * 1.22)
    ax2.grid(axis="y", ls="--", alpha=0.35)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.legend(loc="upper right", fontsize=8, frameon=True)
    fig.tight_layout()
    save_png(fig, sc.CHARTS_DIR / "chart3_hydrology_rainfall_swot")


def df_to_markdown(df: pd.DataFrame) -> str:
    cols = list(df.columns)
    lines = [
        "| " + " | ".join(str(c) for c in cols) + " |",
        "| " + " | ".join("---" for _ in cols) + " |",
    ]
    for _, row in df.iterrows():
        lines.append("| " + " | ".join(str(row[c]) for c in cols) + " |")
    return "\n".join(lines)


def generate_csv_and_markdown_tables() -> None:
    m1 = json.loads((sc.TABLES_DIR / "mod1_summary.json").read_text(encoding="utf-8"))
    eav = pd.read_csv(sc.TABLES_DIR / "mod1_eav_curve.csv")
    brune = pd.read_csv(sc.TABLES_DIR / "mod1_brune_sedimentation.csv")
    exp = pd.read_csv(sc.TABLES_DIR / "mega_vs_modular_exposure.csv")
    basins = pd.read_csv(sc.TABLES_DIR / "mod3_arunachal_5basin_flood.csv")
    m3 = json.loads((sc.TABLES_DIR / "mod3_summary.json").read_text(encoding="utf-8"))
    m4 = json.loads((sc.TABLES_DIR / "mod4_summary.json").read_text(encoding="utf-8"))

    # Table 1: DEM Validation & Brune Decay
    t1_rows = []
    for h in (280, 300):
        base_r = eav[(eav["sensitivity"] == "baseline") & (eav["dam_height_m"] == h)].iloc[0]
        lo_r = eav[(eav["sensitivity"] == "COP30_minus5m") & (eav["dam_height_m"] == h)].iloc[0]
        hi_r = eav[(eav["sensitivity"] == "COP30_plus5m") & (eav["dam_height_m"] == h)].iloc[0]
        for yr in (0, 10, 25, 50):
            b_mid = brune[(brune["dam_height_m"] == h) & (brune["sediment_load_mt_yr"] == 230.0) & (brune["year"] == yr)].iloc[0]
            b_250 = brune[(brune["dam_height_m"] == h) & (brune["sediment_load_mt_yr"] == 250.0) & (brune["year"] == yr)].iloc[0]
            b_210 = brune[(brune["dam_height_m"] == h) & (brune["sediment_load_mt_yr"] == 210.0) & (brune["year"] == yr)].iloc[0]
            vol_str = (
                f"{b_mid['remaining_total_bcm']:.2f} ({b_250['remaining_total_bcm']:.2f}-{b_210['remaining_total_bcm']:.2f})"
                if yr > 0
                else f"{base_r['total_volume_bcm']:.2f} ({lo_r['total_volume_bcm']:.2f}-{hi_r['total_volume_bcm']:.2f})"
            )
            t1_rows.append({
                "Dam Height": f"{h} m",
                "Year": yr,
                "FRL (m asl)": f"{base_r['frl_m_asl']:.1f}",
                "Surface Area (ha)": f"{base_r['surface_area_ha']:,.1f}",
                "Total Vol. (BCM)": vol_str,
                "Active Top-20m (BCM)": f"{b_mid['remaining_active_top20m_bcm']:.2f}",
                "Trap Eff. (%)": f"{b_mid['trap_efficiency_pct']:.1f}",
                "Cumul. Loss (%)": f"{b_mid['pct_storage_lost']:.1f}",
            })
    df_t1 = pd.DataFrame(t1_rows)
    df_t1.to_csv(sc.TABLES_DIR / "tab1_dem_validation_brune.csv", index=False)

    # Table 2: Mega-Dam vs Modular Exposure
    keep_scens = ["Mega-Dam 280 m (COP30)", "Mega-Dam 300 m (COP30)", "Modular RoR 22.5 m (mid)"]
    t2 = exp[exp["scenario"].isin(keep_scens)][[
        "scenario", "submerged_area_ha", "worldpop_2026_pop", "soi_pop_area_weighted",
        "soi_villages_affected", "google_open_buildings_count", "overture_buildings_count",
        "deduplicated_buildings_count", "worldcover_cropland_ha", "dynamic_world_cropland_ha",
        "overture_roads_severed_km", "deduplicated_buildings_per_1000mw"
    ]].copy()
    t2.columns = [
        "Scenario", "Area (ha)", "WorldPop 2026", "SOI Pop", "Villages",
        "Google Bldgs", "Overture/OSM", "Dedup. Unique Bldgs", "WorldCover Crop (ha)",
        "DynWorld Crop (ha)", "Roads (km)", "Dedup. Bldg / 1000 MW"
    ]
    t2.to_csv(sc.TABLES_DIR / "tab2_mega_vs_modular.csv", index=False)

    # Table 3: State-wide 5-Basin Flood Risk
    t3_cols = [
        "basin", "basin_area_km2", "hand_le_5m_km2", "hand_le_5m_pct",
        "hand_le_10m_km2", "exposed_pop_hand5m", "exposed_pop_hand10m",
        "exposed_soi_pop_hand5m", "exposed_bld_hand5m", "sentinel1_flood_anomaly_km2"
    ]
    t3_names = [
        "Basin", "Area (km2)", "HAND<=5m (km2)", "HAND<=5m (%)",
        "HAND<=10m (km2)", "WorldPop<=5m", "WorldPop<=10m",
        "SOI Pop<=5m", "Buildings<=5m", "S1 Anomaly (km2)"
    ]
    if "jrc_gsw_water_km2" in basins.columns:
        t3_cols.append("jrc_gsw_water_km2")
        t3_names.append("JRC Water (km2)")
    t3 = basins[t3_cols].copy()
    t3.columns = t3_names
    t3.to_csv(sc.TABLES_DIR / "tab3_arunachal_5basin_flood.csv", index=False)

    # Table 4: Seismic, GLOF & Resettlement
    sf = m4["seismic_and_faults"]
    gl = m4["glacial_lakes_and_glofs"]
    rs = m4["resettlement_suitability"]
    t4 = pd.DataFrame([
        {"Domain": "Seismic / Faults", "Indicator": "Active Faults inside 280 m / 300 m FRL", "Value": f"{sf.get('fault_km_frl280m_buf0km', 0):.2f} km / {sf.get('fault_km_frl300m_buf0km', 0):.2f} km"},
        {"Domain": "Seismic / Faults", "Indicator": "Active Faults within 10 km / 25 km of 300 m FRL", "Value": f"{sf.get('fault_km_frl300m_buf10km', 0):.2f} km / {sf.get('fault_km_frl300m_buf25km', 0):.2f} km"},
        {"Domain": "Seismic / Faults", "Indicator": "USGS M4.5+ Quakes within 50 km / 100 km", "Value": f"{sf.get('usgs_m45_within_50km', 0)} / {sf.get('usgs_m45_within_100km', 0)}"},
        {"Domain": "Seismic / Faults", "Indicator": "Shallow (<35 km) / M6.0+ Quakes within 100 km", "Value": f"{sf.get('usgs_shallow_lt35km_within_100km', 0)} / {sf.get('usgs_m60_plus_within_100km', 0)}"},
        {"Domain": "Glacial / GLOF", "Indicator": "Glacial Lakes Upstream of Gelling (2016-2017)", "Value": f"{gl.get('gl_2016_2017_count', 0):,} lakes ({gl.get('gl_2016_2017_area_km2', 0):.2f} km2)"},
        {"Domain": "Glacial / GLOF", "Indicator": "Glacial Lakes Upstream of Gelling (2022-2024)", "Value": f"{gl.get('gl_2022_2024_count', 0):,} lakes ({gl.get('gl_2022_2024_area_km2', 0):.2f} km2)"},
        {"Domain": "Glacial / GLOF", "Indicator": "Glacial Lake Expansion (2016-2024)", "Value": f"+{gl.get('gl_expansion_2016_2024_km2', 0):.2f} km2 (+{gl.get('gl_expansion_2016_2024_pct', 0):.2f}%)"},
        {"Domain": "Glacial / GLOF", "Indicator": "Historical GLOFs Upstream of Gelling (HMAGLOFDB v4.0)", "Value": f"{gl.get('glof_events_upstream_gelling', 0)} events ({gl.get('glof_year_min')}-{gl.get('glof_year_max')})"},
        {"Domain": "Resettlement", "Indicator": "Available Contiguous Arable Blocks (>= 10 ha)", "Value": f"{rs.get('contiguous_10ha_blocks_count', 0)} blocks ({rs.get('available_arable_ge_10ha_ha', 0):,.1f} ha)"},
        {"Domain": "Resettlement", "Indicator": "Submerged Cropland (280 m / 300 m FRL)", "Value": f"{rs.get('submerged_cropland_280m_ha', 0):,.2f} ha / {rs.get('submerged_cropland_300m_ha', 0):,.2f} ha"},
        {"Domain": "Resettlement", "Indicator": "Land-for-Land Replacement Ratio (vs. 280 m / 300 m)", "Value": f"{rs.get('replacement_ratio_vs_280m')}x / {rs.get('replacement_ratio_vs_300m')}x"},
    ])
    t4.to_csv(sc.TABLES_DIR / "tab4_seismic_glof_resettlement.csv", index=False)

    # Table 5: Dataset Inventory & Provenance
    dv = m1.get("dem_validation", {})
    aw3d_status = (
        f"Active (PC ALOS DSM; RMSE {dv['cop30_vs_aw3d30_rmse_m']:.2f} m)"
        if dv.get("aw3d30_present") and dv.get("cop30_vs_aw3d30_rmse_m") is not None
        else ("Active (Local)" if dv.get("aw3d30_present") else "N/A (Not Present)")
    )
    gedtm_status = (
        f"Active (OpenTopo 30m BE; Canopy {dv['canopy_bias_cop30_minus_gedtm30_mean_m']:+.2f} m)"
        if dv.get("gedtm30_present") and dv.get("canopy_bias_cop30_minus_gedtm30_mean_m") is not None
        else ("Active (Local)" if dv.get("gedtm30_present") else "N/A (Not Present)")
    )
    wp_status = "Active (GEE WorldPop 100m EPSG:4326)" if sc.find_worldpop_2026() else "N/A (Not Present)"
    dw_status = "Active (GEE Dynamic World VRT)" if sc.find_dynamic_world() else "N/A (Not Present)"
    viirs_status = "Active (GEE VIIRS 500m)" if sc.find_viirs_ntl() else "N/A (Not Present)"
    s1_status = (
        "Active (Sentinel-1 Monsoon vs Dry dB)"
        if m3.get("sentinel1_present")
        else "N/A (Not Present - Non-overlapping GEE tiles; JRC GSW 30m used as open alternative)"
    )
    jrc_status = "Active (JRC GSW v1.4 30m Arunachal)" if m3.get("jrc_gsw_present") else "N/A (Not Present)"
    da = m3.get("dering_audit", {})
    s2_status = (
        f"Active (GatiShakti WLS + S2 NDWI; {da.get('exposed_chapori_sandbar_ha', 0):,.0f} ha sandbar)"
        if da.get("present")
        else "N/A (Not Present)"
    )
    swot_status = f"Active ({m3.get('swot_valid_obs', 0)} valid obs / {m3.get('swot_csv_count', 0)} reaches)" if m3.get("swot_valid_obs", 0) > 0 else "N/A (Not Present)"
    og_bld_status = "Active (Siang Corridor GPKG)" if sc.find_open_buildings() else "N/A (Not Present)"
    ov_rds_status = "Active (DuckDB S3 Siang Corridor)" if sc.find_first(["overture_roads_upper_siang.gpkg"]) else "N/A (Not Present)"

    dedup_bld_status = "Active (319,707 Unique Siang Corridor GPKG)" if sc.find_deduplicated_buildings() else "N/A (Not Present)"
    ar_bld_status = f"Active ({m3.get('arunachal_buildings_source')})" if m3.get("arunachal_buildings_present") else "N/A (Not Present)"
    ftw_status = "Active (2024 Release; 10,013 India / 20 AP)" if (sc.AGRICULTURAL_DIR / "ftw_boundaries_india_2016.parquet").exists() else "N/A (Not Present)"

    t5 = pd.DataFrame([
        {"Dataset": "Copernicus GLO-30 DEM", "Epoch": "2011-2015 (v2022)", "Resolution / Type": "30 m COG VRT", "Status": "Active (Local VRT)"},
        {"Dataset": "AW3D30 DSM", "Epoch": "2006-2011", "Resolution / Type": "30 m GeoTIFF", "Status": aw3d_status},
        {"Dataset": "GEDTM30 DTM (Bare Earth)", "Epoch": "2006-2015 (v1.2)", "Resolution / Type": "30 m DTM", "Status": gedtm_status},
        {"Dataset": "WorldPop 2026 Constrained", "Epoch": "2026 (R2025A)", "Resolution / Type": "100 m EPSG:4326", "Status": wp_status},
        {"Dataset": "SOI Village Boundaries", "Epoch": "2011 Census / SOI", "Resolution / Type": "5,803 polygons", "Status": "Active (Local SHP)"},
        {"Dataset": "Overture Maps Buildings (Siang Corridor)", "Epoch": "2026-11-18.0", "Resolution / Type": "178,420 polygons", "Status": "Active (Siang Corridor GPKG)"},
        {"Dataset": "Overture Maps Roads (Siang Corridor)", "Epoch": "2026-11-18.0", "Resolution / Type": "Segment GPKG", "Status": ov_rds_status},
        {"Dataset": "opengeos / Google Open Buildings", "Epoch": "v3", "Resolution / Type": "263,500 (Conf >= 0.75)", "Status": og_bld_status},
        {"Dataset": "Deduplicated Buildings (Siang Corridor)", "Epoch": "v3 + 2026-11-18.0", "Resolution / Type": "Siang Corridor GPKG", "Status": dedup_bld_status},
        {"Dataset": "State-Wide Arunachal Buildings (5-Basin)", "Epoch": "v3 + 2026-11-18.0", "Resolution / Type": "Arunachal GPKG", "Status": ar_bld_status},
        {"Dataset": "ESA WorldCover v200", "Epoch": "2021", "Resolution / Type": "10 m GeoTIFF", "Status": "Active (agricultural_data)"},
        {"Dataset": "Dynamic World Dry Composite", "Epoch": "2025-2026", "Resolution / Type": "30 m GeoTIFF/VRT", "Status": dw_status},
        {"Dataset": "Fields of The World (FTW India)", "Epoch": "2024 Release", "Resolution / Type": "GeoParquet (India)", "Status": ftw_status},
        {"Dataset": "VIIRS Nighttime Lights", "Epoch": "2025-2026", "Resolution / Type": "500 m GeoTIFF", "Status": viirs_status},
        {"Dataset": "Sentinel-1 VV/RTC Monsoon vs Dry", "Epoch": "2024 (PC RTC)", "Resolution / Type": "90 m dB Composite", "Status": s1_status},
        {"Dataset": "JRC Global Surface Water v1.4", "Epoch": "1984-2021", "Resolution / Type": "30 m Occurrence/Seasonality", "Status": jrc_status},
        {"Dataset": "Sentinel-2 NDWI & D'Ering WLS (GatiShakti)", "Epoch": "2020-2026 + MoEFCC", "Resolution / Type": "30 m + WLS GPKG", "Status": s2_status},
        {"Dataset": "GEM Global Active Faults", "Epoch": "2020+", "Resolution / Type": "16,195 LineStrings", "Status": "Active (Local GeoJSON)"},
        {"Dataset": "USGS ComCat M4.5+ Earthquakes", "Epoch": "1900-2026", "Resolution / Type": "367 events CSV", "Status": "Active (Local CSV)"},
        {"Dataset": "HMA Glacial Lakes & HMAGLOFDB v4.0", "Epoch": "2016-2024 / v4.0", "Resolution / Type": "Shapefiles + CSV", "Status": "Active (Local)"},
        {"Dataset": "IMD Gridded Daily Rainfall", "Epoch": "2020-2025 (6 yr)", "Resolution / Type": "0.25 deg NetCDF", "Status": "Active (Empirical Peaks)"},
        {"Dataset": "NASA SWOT RiverSP (Hydrocron)", "Epoch": "2023-2026", "Resolution / Type": "Hydrocron CSV", "Status": swot_status},
    ])
    t5.to_csv(sc.TABLES_DIR / "tab5_data_sources_epochs.csv", index=False)

    imd_meta = m3.get("imd_rainfall", {})
    da = m3.get("dering_audit", {})
    dem_note_extra = ""
    if dv.get("cop30_vs_aw3d30_rmse_m") is not None:
        dem_note_extra += f" Multi-DEM cross-check: COP30 vs. AW3D30 RMSE = `{dv['cop30_vs_aw3d30_rmse_m']:.2f} m` (MAE `{dv['cop30_vs_aw3d30_mae_m']:.2f} m`)."
    if dv.get("canopy_bias_cop30_minus_gedtm30_mean_m") is not None:
        dem_note_extra += f" Valley canopy offset (COP30 minus GEDTM30) = `{dv['canopy_bias_cop30_minus_gedtm30_mean_m']:+.2f} m` (p90 `{dv['canopy_bias_valley_floor_p90_m']:+.2f} m`)."
    dering_note_extra = ""
    if da.get("present"):
        dering_note_extra = (
            f"\n\n*D'Ering Wildlife Sanctuary S2 Dry-Season NDWI Audit (GatiShakti WLS Polygon = {da.get('sanctuary_area_ha', 0):,.1f} ha): "
            f"Exposed Chapori Sandbars = {da.get('exposed_chapori_sandbar_ha', 0):,.1f} ha, "
            f"Dry-Season Water Channels = {da.get('dry_water_channel_ha', 0):,.1f} ha.*"
        )

    md_sections = [
        "# Siang Upper Multipurpose Project (SUMP) & Arunachal Pradesh Flood Risk — Master Audit Tables",
        "",
        f"> **Methodology & Scope:** Metric geometry in `EPSG:32646` (Upper Siang) and `EPSG:7757` (Arunachal Pradesh state-wide); WorldPop 2026 summed natively in `EPSG:4326` (`float64`, `-99999` masked). Pour point Z0 = `{m1['riverbed_z0_m']}` m a.s.l. (`28.496°N, 95.100°E`), mean inflow `I = {m1['inflow_bcm_yr']}` BCM/yr.{dem_note_extra}",
        "",
        "## Table 1: COP30 Reservoir Storage (±5 m Sensitivity) & 50-Year Brune Sedimentation Decay (210–250 Mt/yr)",
        df_to_markdown(df_t1),
        "",
        f"*{sc.LOWER_BOUND_NOTE}*",
        "",
        "## Table 2: Mega-Dam (280 m & 300 m FRL) vs. Modular RoR Cascade (22.5 m mid) Exposure",
        df_to_markdown(t2),
        "",
        f"*{sc.LOWER_BOUND_NOTE}*",
        "",
        "## Table 3: Arunachal Pradesh 5-Basin HAND (<= 5 m & <= 10 m) Flood-Risk Screening",
        df_to_markdown(t3),
        "",
        f"*IMD 2020–2025 Siang Monsoon Peaks (n = {imd_meta.get('years_count', 0)} yr; GEV skipped < 20 yr): Mean 1-day max = {imd_meta.get('empirical_1day_mean_mm', 'N/A')} mm, Max 1-day = {imd_meta.get('empirical_1day_max_mm', 'N/A')} mm, Mean 3-day max = {imd_meta.get('empirical_3day_mean_mm', 'N/A')} mm, Max 3-day = {imd_meta.get('empirical_3day_max_mm', 'N/A')} mm.*{dering_note_extra}",
        "",
        f"*{sc.LOWER_BOUND_NOTE}*",
        "",
        "## Table 4: Seismic Zone V Fault Loading, Upstream GLOF Hazard & Land-for-Land Resettlement",
        df_to_markdown(t4),
        "",
        "## Table 5: Complete Dataset Inventory, Temporal Epochs & Ingestion Status",
        df_to_markdown(t5),
        "",
    ]
    (sc.TABLES_DIR / "master_summary_tables.md").write_text("\n".join(md_sections), encoding="utf-8")
    print("[MOD5] Exported 5 CSV tables and master_summary_tables.md (No LaTeX).", flush=True)


def main() -> None:
    sc.ensure_output_dirs()
    vb = gpd.read_file(sc.find_vb_shapefile())
    ar_state_4326 = gpd.GeoDataFrame(geometry=[vb.to_crs(sc.CRS_WGS84).geometry.union_all()], crs=sc.CRS_WGS84)
    vb_32646 = vb.to_crs(sc.CRS_SIANG)

    make_map1_mega_vs_modular(ar_state_4326, vb_32646)
    make_map2_arunachal_5basin(ar_state_4326)
    make_map3_transboundary_hazards(ar_state_4326)
    make_map4_resettlement_suitability(ar_state_4326)
    make_charts()
    generate_csv_and_markdown_tables()
    print("[DONE] Module 5 complete.", flush=True)


if __name__ == "__main__":
    main()
