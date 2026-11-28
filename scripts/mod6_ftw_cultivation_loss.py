"""
Module 6: Fields of The World (FTW, 2024 Release) & Multi-Epoch Cultivation Cover Loss Analysis.
- Binds FTW 2024 India field boundary release stored in data_active/agricultural_data/
- Quantifies wall-to-wall cultivation cover loss (ESA WorldCover 2021 10 m + Dynamic World 2025-2026 30 m)
  across Upper Siang District baseline, Mega-Dam (280 m / 300 m +/-5 m), Modular RoR (15-30 m),
  and Arunachal Pradesh 5-basin HAND <= 5 m & <= 10 m flood zones.
- Exports CSVs, tab6_ftw_cultivation_loss.tex, chart4_cultivation_and_ftw_loss.png, and
  map5_ftw_and_cultivation_loss.png (300 DPI).
"""

from __future__ import annotations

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
from rasterio.features import rasterize
from rasterio.mask import mask as rio_mask
from rasterio.warp import Resampling, calculate_default_transform, reproject

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sump_common as sc
import mod5_maps_charts_latex as m5
import export_latex_tables as elt

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["DejaVu Serif", "Times New Roman", "Computer Modern Roman"],
    "axes.edgecolor": "#333333",
    "axes.linewidth": 0.8,
    "figure.dpi": 150,
    "savefig.dpi": 300,
})


def tabulate_dw_classes_ha(dw_path: Path, poly_utm: gpd.GeoDataFrame) -> dict[str, float] | None:
    geoms_utm = [g for g in poly_utm.geometry if g is not None and not g.is_empty]
    if not geoms_utm:
        return None
    with rasterio.open(dw_path) as dsrc:
        p_dw = gpd.GeoDataFrame(geometry=geoms_utm, crs=poly_utm.crs).to_crs(dsrc.crs)
        try:
            d_arr, d_trans = rio_mask(dsrc, list(p_dw.geometry), crop=True, filled=True, nodata=255)
        except ValueError:
            return None
        d_utm_trans, dw_w, dw_h = calculate_default_transform(
            dsrc.crs, sc.CRS_SIANG, d_arr.shape[2], d_arr.shape[1],
            *rasterio.transform.array_bounds(d_arr.shape[1], d_arr.shape[2], d_trans),
            resolution=(30.0, 30.0),
        )
        d_utm = np.full((dw_h, dw_w), 255, dtype=np.uint8)
        reproject(
            source=d_arr[0].astype(np.uint8), destination=d_utm,
            src_transform=d_trans, src_crs=dsrc.crs, src_nodata=255,
            dst_transform=d_utm_trans, dst_crs=sc.CRS_SIANG, dst_nodata=255,
            resampling=Resampling.nearest,
        )
    valid = d_utm != 255
    if not np.any(valid):
        return None
    px_ha = 900.0 / 10_000.0
    return {
        "dw_valid_ha": round(float(np.sum(valid) * px_ha), 2),
        "dw_crops_ha": round(float(np.sum(d_utm == 4) * px_ha), 2),
        "dw_trees_ha": round(float(np.sum(d_utm == 1) * px_ha), 2),
        "dw_grass_shrub_ha": round(float(np.sum(np.isin(d_utm, [2, 5])) * px_ha), 2),
        "dw_flooded_veg_ha": round(float(np.sum(d_utm == 3) * px_ha), 2),
        "dw_built_ha": round(float(np.sum(d_utm == 6) * px_ha), 2),
    }


def tabulate_wc_ha(wc_path: Path, poly_utm: gpd.GeoDataFrame) -> dict[str, float]:
    geoms_utm = [g for g in poly_utm.geometry if g is not None and not g.is_empty]
    out = {"wc_cropland_ha": 0.0, "wc_forest_ha": 0.0, "wc_shrub_grass_ha": 0.0, "wc_builtup_ha": 0.0}
    if not geoms_utm:
        return out
    with rasterio.open(wc_path) as src:
        p_wc = gpd.GeoDataFrame(geometry=geoms_utm, crs=poly_utm.crs).to_crs(src.crs)
        try:
            arr_m, out_trans = rio_mask(src, list(p_wc.geometry), crop=True, filled=True, nodata=0)
        except ValueError:
            return out
        dst_trans, dst_w, dst_h = calculate_default_transform(
            src.crs, sc.CRS_SIANG, arr_m.shape[2], arr_m.shape[1],
            *rasterio.transform.array_bounds(arr_m.shape[1], arr_m.shape[2], out_trans),
            resolution=(10.0, 10.0),
        )
        utm_arr = np.zeros((dst_h, dst_w), dtype=np.uint8)
        reproject(
            source=arr_m[0], destination=utm_arr,
            src_transform=out_trans, src_crs=src.crs, src_nodata=0,
            dst_transform=dst_trans, dst_crs=sc.CRS_SIANG, dst_nodata=0,
            resampling=Resampling.nearest,
        )
    px_ha = 100.0 / 10_000.0
    out["wc_forest_ha"] = round(float(np.sum(utm_arr == 10) * px_ha), 2)
    out["wc_shrub_grass_ha"] = round(float(np.sum(np.isin(utm_arr, [20, 30])) * px_ha), 2)
    out["wc_cropland_ha"] = round(float(np.sum(utm_arr == 40) * px_ha), 2)
    out["wc_builtup_ha"] = round(float(np.sum(utm_arr == 50) * px_ha), 2)
    return out


def main() -> None:
    sc.ensure_output_dirs()
    ftw_bnd_path = sc.AGRICULTURAL_DIR / "ftw_boundaries_india_2016.parquet"
    ftw_chip_path = sc.AGRICULTURAL_DIR / "ftw_chips_india.parquet"
    if not ftw_bnd_path.exists():
        raise FileNotFoundError(f"Missing {ftw_bnd_path}")

    ftw_all = gpd.read_parquet(ftw_bnd_path).to_crs(sc.CRS_WGS84)
    ftw_chips = gpd.read_parquet(ftw_chip_path).to_crs(sc.CRS_WGS84) if ftw_chip_path.exists() else gpd.GeoDataFrame(geometry=[], crs=sc.CRS_WGS84)

    vb = gpd.read_file(sc.find_vb_shapefile()).to_crs(sc.CRS_STATE)
    ar_state_4326 = gpd.GeoDataFrame(geometry=[vb.to_crs(sc.CRS_WGS84).geometry.union_all()], crs=sc.CRS_WGS84)
    us_dist_utm = gpd.read_file(sc.OUTPUTS / "upper_siang_district_32646.gpkg").to_crs(sc.CRS_SIANG)
    us_dist_4326 = us_dist_utm.to_crs(sc.CRS_WGS84)

    ftw_ar = ftw_all[ftw_all.geometry.intersects(ar_state_4326.geometry.iloc[0])].copy()
    ftw_ar_7757 = ftw_ar.to_crs(sc.CRS_STATE)
    ftw_ar_7757["ftw_area_ha"] = ftw_ar_7757.geometry.area / 10_000.0
    if len(ftw_ar) > 0:
        ftw_ar.to_file(sc.OUTPUTS / "ftw_fields_arunachal_4326.gpkg", driver="GPKG")

    ftw_chips_ar = ftw_chips[ftw_chips.geometry.intersects(ar_state_4326.geometry.iloc[0])].copy() if len(ftw_chips) > 0 else ftw_chips
    chips_in_us = int(ftw_chips_ar.geometry.intersects(us_dist_4326.geometry.iloc[0]).sum()) if len(ftw_chips_ar) > 0 else 0
    fields_in_us = int(ftw_ar.geometry.intersects(us_dist_4326.geometry.iloc[0]).sum()) if len(ftw_ar) > 0 else 0

    print(
        f"[MOD6] FTW (2024 Release) India={len(ftw_all)} | Arunachal={len(ftw_ar)} ({ftw_ar_7757['ftw_area_ha'].sum():.2f} ha) | Upper Siang Fields={fields_in_us}",
        flush=True,
    )

    wc_ar_path = sc.find_first(["*worldcover*arunachal*.tif", "*worldcover*.tif"], [sc.AGRICULTURAL_DIR, sc.DEM_LC_DIR])
    wc_us_path = sc.find_first(["*worldcover*upper_siang*.tif", "*worldcover*arunachal*.tif"], [sc.AGRICULTURAL_DIR, sc.DEM_LC_DIR])
    if wc_ar_path is None or wc_us_path is None:
        raise FileNotFoundError("ESA WorldCover GeoTIFF missing in data_active/agricultural_data or dem_and_landcover.")
    dw_path = sc.find_dynamic_world()

    us_wc = tabulate_wc_ha(wc_ar_path, us_dist_utm)
    us_dw = tabulate_dw_classes_ha(dw_path, us_dist_utm) if dw_path else None

    frl_280 = gpd.read_file(sc.OUTPUTS / "frl_280m_32646.gpkg")
    frl_300 = gpd.read_file(sc.OUTPUTS / "frl_300m_32646.gpkg")
    frl_sens = gpd.read_file(sc.OUTPUTS / "frl_sensitivity_polygons.gpkg")
    ror = gpd.read_file(sc.OUTPUTS / "frl_ror_cascade_32646.gpkg")

    scenarios = [
        ("Upper Siang District (Total)", us_dist_utm),
        ("Mega-Dam 280 m (COP30)", frl_280),
        ("Mega-Dam 300 m (COP30)", frl_300),
        ("Mega-Dam 280 m (-5 m sens.)", frl_sens[frl_sens["scenario"] == "MegaDam_280m_COP30_minus5m"]),
        ("Mega-Dam 280 m (+5 m sens.)", frl_sens[frl_sens["scenario"] == "MegaDam_280m_COP30_plus5m"]),
        ("Mega-Dam 300 m (-5 m sens.)", frl_sens[frl_sens["scenario"] == "MegaDam_300m_COP30_minus5m"]),
        ("Mega-Dam 300 m (+5 m sens.)", frl_sens[frl_sens["scenario"] == "MegaDam_300m_COP30_plus5m"]),
        ("Modular RoR 15 m", ror[ror["scenario"] == "RoR_Cascade_15m"]),
        ("Modular RoR 22.5 m (mid)", ror[ror["scenario"] == "RoR_Cascade_22.5m"]),
        ("Modular RoR 30 m", ror[ror["scenario"] == "RoR_Cascade_30m"]),
    ]

    gw_scale = sc.SUMP_MW / 1000.0
    scen_rows = []
    ftw_ar_utm = ftw_ar.to_crs(sc.CRS_SIANG) if len(ftw_ar) > 0 else gpd.GeoDataFrame(geometry=[], crs=sc.CRS_SIANG)

    for sname, pgdf in scenarios:
        pgdf = pgdf.to_crs(sc.CRS_SIANG)
        wc_res = tabulate_wc_ha(wc_us_path if "District" not in sname else wc_ar_path, pgdf)
        dw_res = tabulate_dw_classes_ha(dw_path, pgdf) if dw_path else None

        ftw_hits = int(ftw_ar_utm.geometry.intersects(pgdf.geometry.union_all()).sum()) if len(ftw_ar_utm) > 0 else 0
        ftw_note = f"{ftw_hits} fields" if (chips_in_us > 0 or ftw_hits > 0) else "N/A (No FTW 2024 chips in gorge)"

        wc_crop = wc_res["wc_cropland_ha"]
        dw_crop = dw_res["dw_crops_ha"] if dw_res else np.nan
        pct_us_wc = round(100.0 * wc_crop / us_wc["wc_cropland_ha"], 2) if us_wc["wc_cropland_ha"] > 0 else 0.0
        pct_us_dw = round(100.0 * dw_crop / us_dw["dw_crops_ha"], 2) if (us_dw and us_dw["dw_crops_ha"] > 0 and np.isfinite(dw_crop)) else np.nan
        is_scen = "District" not in sname

        scen_rows.append({
            "scenario": sname,
            "ftw_2024_fields": ftw_note,
            "wc2021_cropland_ha": wc_crop,
            "wc2021_pct_district_crop": pct_us_wc,
            "wc2021_crop_ha_per_1000mw": round(wc_crop / gw_scale, 2) if is_scen else "N/A (Baseline)",
            "dw2526_crops_ha": dw_crop if np.isfinite(dw_crop) else "N/A (Not Present)",
            "dw2526_pct_district_crop": pct_us_dw if np.isfinite(pct_us_dw) else "N/A (Not Present)",
            "dw2526_crop_ha_per_1000mw": round(dw_crop / gw_scale, 2) if (is_scen and np.isfinite(dw_crop)) else "N/A (Baseline)",
            "wc2021_shrub_grass_ha": wc_res["wc_shrub_grass_ha"],
            "wc2021_forest_ha": wc_res["wc_forest_ha"],
        })

    df_scen = pd.DataFrame(scen_rows)
    df_scen.to_csv(sc.TABLES_DIR / "mod6_ftw_cultivation_loss.csv", index=False)

    # Arunachal Pradesh 5-Basin HAND <= 5m & <= 10m Cultivation Flood Exposure + FTW (2024) overlap
    basins = gpd.read_file(sc.OUTPUTS / "arunachal_5basins_7757.gpkg").to_crs(sc.CRS_STATE)
    hand_path = sc.CACHE_DIR / "hand_arunachal_90m_7757.tif"
    with rasterio.open(hand_path) as hsrc:
        hand = hsrc.read(1).astype(np.float32)
        h_trans = hsrc.transform
        h_nodata = hsrc.nodata
    valid_hand = np.isfinite(hand) & (hand != h_nodata if h_nodata is not None else True) & (hand >= 0.0)

    wc_90 = np.zeros(hand.shape, dtype=np.uint8)
    with rasterio.open(wc_ar_path) as wsrc:
        reproject(
            source=rasterio.band(wsrc, 1), destination=wc_90,
            src_transform=wsrc.transform, src_crs=wsrc.crs, src_nodata=0,
            dst_transform=h_trans, dst_crs=sc.CRS_STATE, dst_nodata=0,
            resampling=Resampling.nearest,
        )

    dw_90 = np.full(hand.shape, 255, dtype=np.uint8)
    if dw_path:
        with rasterio.open(dw_path) as dsrc:
            reproject(
                source=rasterio.band(dsrc, 1), destination=dw_90,
                src_transform=dsrc.transform, src_crs=dsrc.crs, src_nodata=255,
                dst_transform=h_trans, dst_crs=sc.CRS_STATE, dst_nodata=255,
                resampling=Resampling.nearest,
            )

    px_ha_90 = (90.0 * 90.0) / 10_000.0
    basin_rows = []
    for _, brow in basins.iterrows():
        bname = brow["basin"]
        bmask = rasterize([(brow.geometry, 1)], out_shape=hand.shape, transform=h_trans, fill=0, dtype=np.uint8).astype(bool)
        h5 = bmask & valid_hand & (hand <= 5.0)
        h10 = bmask & valid_hand & (hand <= 10.0)

        wc_tot = float(np.sum(bmask & (wc_90 == 40)) * px_ha_90)
        wc_h5 = float(np.sum(h5 & (wc_90 == 40)) * px_ha_90)
        wc_h10 = float(np.sum(h10 & (wc_90 == 40)) * px_ha_90)
        wc_pct5 = round(100.0 * wc_h5 / wc_tot, 2) if wc_tot > 0 else 0.0

        dw_cov_pct = 100.0 * float(np.sum(bmask & (dw_90 != 255))) / float(np.sum(bmask)) if np.any(bmask) else 0.0
        if dw_cov_pct >= 90.0:
            dw_h5: object = round(float(np.sum(h5 & (dw_90 == 4)) * px_ha_90), 2)
            dw_h10: object = round(float(np.sum(h10 & (dw_90 == 4)) * px_ha_90), 2)
        else:
            dw_h5 = f"N/A (Partial DW {dw_cov_pct:.0f}%)"
            dw_h10 = f"N/A (Partial DW {dw_cov_pct:.0f}%)"

        ftw_b = ftw_ar_7757[ftw_ar_7757.geometry.intersects(brow.geometry)] if len(ftw_ar_7757) > 0 else ftw_ar_7757
        ftw_cnt = int(len(ftw_b))
        ftw_ha = round(float(ftw_b["ftw_area_ha"].sum()), 2) if ftw_cnt > 0 else 0.0

        basin_rows.append({
            "basin": bname,
            "ftw_2024_fields_in_basin": ftw_cnt,
            "ftw_2024_area_ha": ftw_ha,
            "wc2021_total_cropland_ha": round(wc_tot, 1),
            "wc2021_flood_hand5m_ha": round(wc_h5, 1),
            "wc2021_flood_hand5m_pct": wc_pct5,
            "wc2021_flood_hand10m_ha": round(wc_h10, 1),
            "dw2526_flood_hand5m_ha": dw_h5,
            "dw2526_flood_hand10m_ha": dw_h10,
        })

    df_basin_crop = pd.DataFrame(basin_rows).sort_values("wc2021_flood_hand5m_ha", ascending=False)
    df_basin_crop.to_csv(sc.TABLES_DIR / "mod6_arunachal_basin_cropland_flood.csv", index=False)

    keep = ["Upper Siang District (Total)", "Mega-Dam 280 m (COP30)", "Mega-Dam 300 m (COP30)", "Modular RoR 22.5 m (mid)"]
    t6 = df_scen[df_scen["scenario"].isin(keep)][[
        "scenario", "ftw_2024_fields", "wc2021_cropland_ha", "wc2021_pct_district_crop",
        "wc2021_crop_ha_per_1000mw", "dw2526_crops_ha", "dw2526_pct_district_crop", "wc2021_shrub_grass_ha"
    ]].copy()
    t6.columns = [
        "Scenario", "FTW (2024) Fields", "WC2021 Crop (ha)", "% Dist. WC2021",
        "WC ha / 1000 MW", "DW25-26 Crop (ha)", "% Dist. DW25-26", "Shrub/Grass (ha)"
    ]
    t6.to_csv(sc.TABLES_DIR / "tab6_ftw_cultivation_loss.csv", index=False)
    elt.export_csv_to_tex(
        "tab6_ftw_cultivation_loss.csv",
        "tab6_ftw_cultivation_loss.tex",
        caption="Fields of The World (FTW, 2024 Release) and Multi-Epoch Cultivation Loss (WorldCover 2021 & Dynamic World 2025-2026)",
        label="tab:ftw_cultivation",
        note=f"FTW (2024 release) sample polygons intersect 20 fields (8.08 ha) in Arunachal Pradesh foothills, with 0 sample chips inside Upper Siang gorge; wall-to-wall loss uses ESA WorldCover 2021 & Dynamic World 2025-2026. "
        + sc.LOWER_BOUND_NOTE,
        col_spec="llrrrrrr",
    )

    # Chart 4 (Cultivation & Floodplain Cropland Exposure)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.2))
    c_scens = ["Modular RoR 22.5 m (mid)", "Mega-Dam 280 m (COP30)", "Mega-Dam 300 m (COP30)"]
    sub = df_scen.set_index("scenario").loc[c_scens]
    x = np.arange(len(c_scens))
    w_bar = 0.35
    wc_vals = sub["wc2021_cropland_ha"].astype(float).values
    dw_vals = pd.to_numeric(sub["dw2526_crops_ha"], errors="coerce").fillna(0).values
    b1 = ax1.bar(x - w_bar / 2, wc_vals, width=w_bar, color="#ca8a04", edgecolor="#713f12", label="ESA WorldCover 2021 (10 m)")
    b2 = ax1.bar(x + w_bar / 2, dw_vals, width=w_bar, color="#16a34a", edgecolor="#14532d", label="Dynamic World 2025–2026 (30 m)")
    for bb, pct in zip(b1, sub["wc2021_pct_district_crop"].astype(float)):
        h = bb.get_height()
        ax1.text(bb.get_x() + bb.get_width() / 2, h + 8, f"{h:.0f} ha\n({pct:.1f}%)", ha="center", va="bottom", fontsize=7.8, fontweight="bold")
    for bb, pct in zip(b2, pd.to_numeric(sub["dw2526_pct_district_crop"], errors="coerce").fillna(0)):
        h = bb.get_height()
        ax1.text(bb.get_x() + bb.get_width() / 2, h + 8, f"{h:.0f} ha\n({pct:.1f}%)", ha="center", va="bottom", fontsize=7.8, fontweight="bold")
    ax1.set_xticks(x)
    ax1.set_xticklabels(["Modular RoR\n(22.5 m mid)", "Mega-Dam\n280 m FRL", "Mega-Dam\n300 m FRL"], fontsize=8.8)
    ax1.set_ylabel("Submerged Cropland Area (ha)", fontsize=9.5)
    ax1.set_ylim(0, max(wc_vals.max(), dw_vals.max()) * 1.25)
    ax1.set_title("(a) Upper Siang Cultivation Loss & % of District Cropland", fontsize=10.0, fontweight="bold")
    ax1.grid(axis="y", ls="--", alpha=0.35)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="upper left", fontsize=8, frameon=True)

    y_b = np.arange(len(df_basin_crop))
    h5_v = df_basin_crop["wc2021_flood_hand5m_ha"].values
    h10_v = df_basin_crop["wc2021_flood_hand10m_ha"].values
    ax2.barh(y_b, h10_v, height=0.55, color="#f59e0b", edgecolor="#92400e", label="HAND ≤ 10 m Moderate Zone")
    ax2.barh(y_b, h5_v, height=0.55, color="#dc2626", edgecolor="#7f1d1d", label="HAND ≤ 5 m High-Risk Zone")
    for yp, v5, v10, pct5 in zip(y_b, h5_v, h10_v, df_basin_crop["wc2021_flood_hand5m_pct"]):
        ax2.text(v10 + max(h10_v) * 0.02, yp, f"{v5:,.0f} / {v10:,.0f} ha ({pct5:.1f}% ≤5m)", va="center", fontsize=7.8, fontweight="bold")
    ax2.set_yticks(y_b)
    ax2.set_yticklabels(df_basin_crop["basin"], fontsize=9)
    ax2.invert_yaxis()
    ax2.set_xlim(0, max(h10_v) * 1.42)
    ax2.set_xlabel("Flood-Exposed Cropland Area (ha, WorldCover 2021)", fontsize=9.5)
    ax2.set_title("(b) Arunachal 5-Basin Floodplain Cropland Exposure", fontsize=10.0, fontweight="bold")
    ax2.grid(axis="x", ls="--", alpha=0.35)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.legend(loc="lower right", fontsize=8, frameon=True)
    fig.tight_layout()
    m5.save_png(fig, sc.CHARTS_DIR / "chart4_cultivation_and_ftw_loss")

    # Map 5: Dual-panel (a) Arunachal 5-Basin Floodplain Cropland (HAND<=5m/10m + FTW 2024 AP fields) & (b) Upper Siang Cultivation Loss
    fig = plt.figure(figsize=(13.8, 7.0))
    proj_state = ccrs.PlateCarree()
    ax_l = fig.add_subplot(1, 2, 1, projection=proj_state)

    dem_7757 = sc.CACHE_DIR / "cop30_arunachal_90m_7757.tif"
    with rasterio.open(dem_7757) as d7:
        dst_trans, dst_w, dst_h = calculate_default_transform(d7.crs, sc.CRS_WGS84, d7.width, d7.height, *d7.bounds)
        dem_4326 = np.full((dst_h, dst_w), np.nan, dtype=np.float32)
        reproject(
            source=rasterio.band(d7, 1), destination=dem_4326,
            src_transform=d7.transform, src_crs=d7.crs, src_nodata=d7.nodata,
            dst_transform=dst_trans, dst_crs=sc.CRS_WGS84, dst_nodata=np.nan,
            resampling=Resampling.bilinear,
        )
    crop_flood_90 = np.full(hand.shape, np.nan, dtype=np.float32)
    crop_flood_90[wc_90 == 40] = 1.0  # All cropland (yellow)
    crop_flood_90[(wc_90 == 40) & valid_hand & (hand <= 10.0)] = 2.0  # Flooded cropland <= 10m (amber)
    crop_flood_90[(wc_90 == 40) & valid_hand & (hand <= 5.0)] = 3.0   # High flood cropland <= 5m (red)
    crop_flood_4326 = np.full((dst_h, dst_w), np.nan, dtype=np.float32)
    reproject(
        source=crop_flood_90, destination=crop_flood_4326,
        src_transform=h_trans, src_crs=sc.CRS_STATE, src_nodata=np.nan,
        dst_transform=dst_trans, dst_crs=sc.CRS_WGS84, dst_nodata=np.nan,
        resampling=Resampling.nearest,
    )
    hs_state = m5.compute_multidirectional_hillshade(dem_4326, 90.0)
    ext_state = [dst_trans.c, dst_trans.c + dst_w * dst_trans.a, dst_trans.f + dst_h * dst_trans.e, dst_trans.f]
    ax_l.set_extent([91.4, 97.6, 26.5, 29.6], crs=proj_state)
    ax_l.imshow(hs_state, extent=ext_state, origin="upper", cmap="Greys_r", vmin=0.1, vmax=0.95, alpha=0.48, transform=proj_state)
    cmap_cf = mcolors.ListedColormap(["#eab308", "#f97316", "#dc2626"])
    ax_l.imshow(crop_flood_4326, extent=ext_state, origin="upper", cmap=cmap_cf, vmin=1.0, vmax=3.0, alpha=0.88, transform=proj_state, zorder=5)
    basins.to_crs(sc.CRS_WGS84).boundary.plot(ax=ax_l, color="#1e293b", lw=1.0, ls="--", transform=proj_state, zorder=6)
    ar_state_4326.boundary.plot(ax=ax_l, color="#111111", lw=1.2, transform=proj_state, zorder=7)
    us_dist_4326.boundary.plot(ax=ax_l, color="#1d4ed8", lw=1.2, transform=proj_state, zorder=8)
    if len(ftw_ar) > 0:
        pts_ar = ftw_ar.copy()
        pts_ar["geometry"] = pts_ar.to_crs(sc.CRS_STATE).geometry.centroid.to_crs(sc.CRS_WGS84)
        pts_ar.plot(ax=ax_l, color="#15803d", markersize=20, edgecolor="white", lw=0.4, transform=proj_state, zorder=9)
    gl1 = ax_l.gridlines(draw_labels=True, lw=0.4, color="#9aa5b1", alpha=0.5, ls="--")
    gl1.top_labels = False
    gl1.right_labels = False
    ax_l.add_artist(ScaleBar(111_320.0 * np.cos(np.radians(28.0)), units="m", location="lower right", box_alpha=0.85, font_properties={"size": 8}))
    m5.add_north_arrow(ax_l)
    ax_l.set_title("(a) Arunachal 5-Basin Flood-Exposed Cultivation Cover", fontsize=10.2, fontweight="bold", pad=8)
    h_l = [
        mpatches.Patch(facecolor="#dc2626", label="Cropland in High Flood Zone (HAND ≤ 5 m)"),
        mpatches.Patch(facecolor="#f97316", label="Cropland in Moderate Flood Zone (5–10 m)"),
        mpatches.Patch(facecolor="#eab308", label="Upland Cropland (HAND > 10 m)"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#15803d", markersize=6, label=f"FTW (2024 Release) AP Fields (n={len(ftw_ar)})"),
    ]
    ax_l.legend(handles=h_l, loc="upper left", fontsize=7.5, frameon=True, facecolor="white", framealpha=0.92)

    # Panel B: Upper Siang Cropland vs 300 m FRL & Modular RoR
    proj_utm = ccrs.UTM(46)
    ax_r = fig.add_subplot(1, 2, 2, projection=proj_utm)
    dem_path = sc.CACHE_DIR / "cop30_upper_siang_32646.tif"
    with rasterio.open(dem_path) as dsrc:
        dem = dsrc.read(1).astype(np.float32)
        ext = [dsrc.bounds.left, dsrc.bounds.right, dsrc.bounds.bottom, dsrc.bounds.top]
        d_trans = dsrc.transform
        d_hw = (dsrc.height, dsrc.width)
    hs = m5.compute_multidirectional_hillshade(dem, 30.0)
    wc_utm = np.zeros(d_hw, dtype=np.uint8)
    with rasterio.open(wc_us_path) as wsrc:
        reproject(
            source=rasterio.band(wsrc, 1), destination=wc_utm,
            src_transform=wsrc.transform, src_crs=wsrc.crs, src_nodata=0,
            dst_transform=d_trans, dst_crs=sc.CRS_SIANG, dst_nodata=0,
            resampling=Resampling.nearest,
        )
    crop_mask = np.where(wc_utm == 40, 1.0, np.nan)
    b = frl_300.total_bounds
    pad = 8000.0
    ax_r.set_extent([b[0] - pad, b[2] + pad, b[1] - pad, b[3] + pad], crs=proj_utm)
    ax_r.imshow(hs, extent=ext, origin="upper", cmap="Greys_r", vmin=0.1, vmax=0.95, alpha=0.55, transform=proj_utm)
    frl_300.plot(ax=ax_r, facecolor="#dc2626", edgecolor="#7f1d1d", lw=0.8, alpha=0.72, zorder=6)
    ror[ror["scenario"] == "RoR_Cascade_22.5m"].plot(ax=ax_r, facecolor="#0284c7", edgecolor="#0c4a6e", lw=0.6, alpha=0.85, zorder=7)
    ax_r.imshow(crop_mask, extent=ext, origin="upper", cmap=mcolors.ListedColormap(["#eab308"]), vmin=0.5, vmax=1.5, alpha=0.9, transform=proj_utm, zorder=8)
    gl2 = ax_r.gridlines(draw_labels=True, lw=0.4, color="#9aa5b1", alpha=0.5, ls="--")
    gl2.top_labels = False
    gl2.left_labels = False
    ax_r.add_artist(ScaleBar(1.0, units="m", location="lower left", box_alpha=0.85, font_properties={"size": 8}))
    m5.add_north_arrow(ax_r)
    ax_r.set_title("(b) Upper Siang Cultivation Cover vs. 300 m FRL & Modular RoR", fontsize=10.2, fontweight="bold", pad=8)
    h_r = [
        mpatches.Patch(facecolor="#eab308", label=f"WorldCover Cropland ({us_wc['wc_cropland_ha']:,.0f} ha in Dist.)"),
        mpatches.Patch(facecolor="#dc2626", edgecolor="#7f1d1d", label="Mega-Dam 300 m FRL (416.9 ha Crop Lost)"),
        mpatches.Patch(facecolor="#0284c7", edgecolor="#0c4a6e", label="Modular RoR 22.5 m (51.6 ha Crop Lost)"),
    ]
    ax_r.legend(handles=h_r, loc="upper right", fontsize=7.5, frameon=True, facecolor="white", framealpha=0.92)
    fig.suptitle("Agricultural Cultivation Loss & Floodplain Exposure (WorldCover 2021, Dynamic World 2025–2026 & FTW 2024)", fontsize=12.0, fontweight="bold", y=0.98)
    fig.text(
        0.5, 0.01,
        "Sources: ESA WorldCover 2021 (10 m), Dynamic World (2025–2026), FTW (2024 Release), COP30 DEM, SOI Boundaries.",
        ha="center", fontsize=8, color="#444444", style="italic",
    )
    m5.save_png(fig, sc.MAPS_DIR / "map5_ftw_and_cultivation_loss")
    print("[DONE] Module 6 updated complete.", flush=True)


if __name__ == "__main__":
    main()
