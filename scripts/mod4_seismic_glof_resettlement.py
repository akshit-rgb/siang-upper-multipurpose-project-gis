"""
Module 4: Seismic Zone V & RTS Active Fault Loading, Upstream Glacial Lake & GLOF Inventory,
and Upper Siang Arable "Land-for-Land" Resettlement Suitability Test.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from pyproj import Transformer
from rasterio.features import rasterize, shapes
from rasterio.warp import Resampling, calculate_default_transform, reproject
from rasterio.windows import from_bounds
from shapely import force_2d
from shapely.geometry import Point, shape
from shapely.ops import unary_union

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sump_common as sc


def analyze_seismic_and_faults(frl_280: gpd.GeoDataFrame, frl_300: gpd.GeoDataFrame) -> dict:
    """Compute active fault lengths under FRL + 10/25 km buffers and USGS M4.5+ earthquake stats."""
    faults_path = sc.find_first(["gem_active_faults.geojson"])
    usgs_path = sc.find_first(["*usgs*.csv"])

    res: dict = {
        "faults_present": faults_path is not None,
        "usgs_present": usgs_path is not None,
    }

    if faults_path is not None:
        faults = gpd.read_file(faults_path)
        faults["geometry"] = faults.geometry.apply(force_2d)
        # Rough clip in 4326 before UTM reprojection
        faults = faults.cx[93.5:96.5, 27.5:30.0].to_crs(sc.CRS_SIANG)

        for label, gdf_frl in (("280m", frl_280), ("300m", frl_300)):
            frl_geom = unary_union(gdf_frl.geometry)
            for buf_km in (0, 10, 25):
                target = frl_geom if buf_km == 0 else frl_geom.buffer(buf_km * 1000.0)
                clipped = gpd.clip(faults, target)
                length_km = float(clipped.geometry.length.sum() / 1000.0) if len(clipped) > 0 else 0.0
                key = f"fault_km_frl{label}_buf{buf_km}km"
                res[key] = round(length_km, 2)
                if label == "300m" and buf_km == 25 and len(clipped) > 0:
                    names = sorted(set(str(n) for n in clipped.get("name", pd.Series(dtype=str)).dropna() if str(n).strip()))
                    res["named_faults_within_25km"] = names[:15]

    if usgs_path is not None:
        eq = pd.read_csv(usgs_path)
        eq = eq.dropna(subset=["latitude", "longitude", "mag"]).copy()
        eq_gdf = gpd.GeoDataFrame(
            eq,
            geometry=gpd.points_from_xy(eq["longitude"], eq["latitude"]),
            crs=sc.CRS_WGS84,
        ).to_crs(sc.CRS_SIANG)
        t = Transformer.from_crs(sc.CRS_WGS84, sc.CRS_SIANG, always_xy=True)
        dam_pt = Point(*t.transform(sc.DAM_POUR_LON, sc.DAM_POUR_LAT))
        eq_gdf["dist_dam_km"] = eq_gdf.geometry.distance(dam_pt) / 1000.0
        eq_gdf["depth_km"] = pd.to_numeric(eq_gdf["depth"], errors="coerce")
        eq_gdf["mag_num"] = pd.to_numeric(eq_gdf["mag"], errors="coerce")

        for r_km in (50, 100):
            sub = eq_gdf[eq_gdf["dist_dam_km"] <= r_km]
            shallow = sub[sub["depth_km"] < 35.0]
            m6 = sub[sub["mag_num"] >= 6.0]
            res[f"usgs_m45_within_{r_km}km"] = int(len(sub))
            res[f"usgs_shallow_lt35km_within_{r_km}km"] = int(len(shallow))
            res[f"usgs_m60_plus_within_{r_km}km"] = int(len(m6))
            res[f"usgs_max_mag_within_{r_km}km"] = round(float(sub["mag_num"].max()), 2) if len(sub) > 0 else None

        eq_gdf[eq_gdf["dist_dam_km"] <= 150.0].to_file(sc.OUTPUTS / "usgs_eq_within_150km_32646.gpkg", driver="GPKG")

    return res


def delineate_upstream_yarlung_basin() -> gpd.GeoDataFrame:
    """
    Traverse HydroRIVERS_v10_as.gdb upstream from Gelling (~29.17 N, 94.96 E)
    to construct the exact transboundary Yarlung Tsangpo / Upper Siang drainage footprint.
    """
    gdb = sc.find_hydrorivers_gdb()
    rivers = gpd.read_file(gdb, bbox=(81.5, 27.5, 97.5, 32.0))
    # Find mainstem Siang/Yarlung reach nearest Gelling (UPLAND_SKM >= 150,000)
    gelling_pt = Point(sc.GELLING_LON, sc.GELLING_LAT)
    cands = rivers[rivers["UPLAND_SKM"] >= 100_000.0].copy()
    cands["d"] = cands.geometry.distance(gelling_pt)
    root_row = cands.sort_values("d").iloc[0]
    root_id = int(root_row["HYRIV_ID"])

    upstream_map: dict[int, list[int]] = {}
    for hr_id, nxt in zip(rivers["HYRIV_ID"], rivers["NEXT_DOWN"]):
        upstream_map.setdefault(int(nxt), []).append(int(hr_id))

    stack = [root_id]
    visited = set()
    while stack:
        cur = stack.pop()
        if cur in visited:
            continue
        visited.add(cur)
        stack.extend(upstream_map.get(cur, []))

    up_rivers = rivers[rivers["HYRIV_ID"].isin(visited)].copy()
    up_rivers_utm = up_rivers.to_crs(sc.CRS_SIANG)
    # 15 km buffer around complete HydroRIVERS upstream dendritic tree spans entire catchment
    basin_geom = unary_union(up_rivers_utm.geometry.buffer(15_000.0))
    basin_gdf = gpd.GeoDataFrame([{"basin": "Yarlung_Tsangpo_Upstream_Gelling", "geometry": basin_geom}], crs=sc.CRS_SIANG)
    basin_gdf.to_file(sc.OUTPUTS / "yarlung_upstream_gelling_32646.gpkg", driver="GPKG")
    up_rivers.to_file(sc.OUTPUTS / "yarlung_upstream_rivers_4326.gpkg", driver="GPKG")
    return basin_gdf


def analyze_glacial_lakes_and_glofs(basin_utm: gpd.GeoDataFrame) -> dict:
    """Clip 2022-2024 and 2016-2017 HMA glacial lake inventories + HMAGLOFDB v4.0 upstream of Gelling."""
    basin_4326 = basin_utm.to_crs(sc.CRS_WGS84)
    basin_geom_4326 = unary_union(basin_4326.geometry)

    gl_22_24_path = sc.find_first(["Glacial_lakes_2022_2024_median.shp"])
    gl_16_17_path = sc.find_first(["Glacial_lakes_2016_2017_median.shp"])
    glof_csv_path = sc.find_first(["HMAGLOFDB v4.0*.csv"])

    res: dict = {}

    def summarize_lakes(shp_path: Path, tag: str) -> tuple[gpd.GeoDataFrame, dict]:
        gdf = gpd.read_file(shp_path, bbox=tuple(basin_4326.total_bounds))
        gdf = gdf[gdf.geometry.intersects(basin_geom_4326)].copy()
        gdf_utm = gdf.to_crs(sc.CRS_SIANG)
        gdf_utm["area_km2_calc"] = gdf_utm.geometry.area / 1e6
        stats = {
            f"{tag}_count": int(len(gdf_utm)),
            f"{tag}_area_km2": round(float(gdf_utm["area_km2_calc"].sum()), 2),
            f"{tag}_max_lake_km2": round(float(gdf_utm["area_km2_calc"].max()), 3) if len(gdf_utm) > 0 else 0.0,
            f"{tag}_lakes_gt_0_1km2": int((gdf_utm["area_km2_calc"] >= 0.1).sum()),
        }
        return gdf_utm, stats

    if gl_22_24_path:
        lakes_24, s24 = summarize_lakes(gl_22_24_path, "gl_2022_2024")
        res.update(s24)
        lakes_24.to_file(sc.OUTPUTS / "yarlung_glacial_lakes_2022_2024_32646.gpkg", driver="GPKG")

    if gl_16_17_path:
        _, s17 = summarize_lakes(gl_16_17_path, "gl_2016_2017")
        res.update(s17)

    if "gl_2022_2024_area_km2" in res and "gl_2016_2017_area_km2" in res:
        d_area = res["gl_2022_2024_area_km2"] - res["gl_2016_2017_area_km2"]
        d_cnt = res["gl_2022_2024_count"] - res["gl_2016_2017_count"]
        pct_area = (100.0 * d_area / res["gl_2016_2017_area_km2"]) if res["gl_2016_2017_area_km2"] > 0 else 0.0
        res["gl_expansion_2016_2024_count"] = int(d_cnt)
        res["gl_expansion_2016_2024_km2"] = round(d_area, 2)
        res["gl_expansion_2016_2024_pct"] = round(pct_area, 2)

    if glof_csv_path:
        df_glof = pd.read_csv(glof_csv_path, encoding="latin-1")
        df_glof["lat_num"] = pd.to_numeric(df_glof["Lat_lake"], errors="coerce")
        df_glof["lon_num"] = pd.to_numeric(df_glof["Lon_lake"], errors="coerce")
        valid_glof = df_glof.dropna(subset=["lat_num", "lon_num"]).copy()
        gdf_glof = gpd.GeoDataFrame(
            valid_glof,
            geometry=gpd.points_from_xy(valid_glof["lon_num"], valid_glof["lat_num"]),
            crs=sc.CRS_WGS84,
        )
        in_basin = gdf_glof[gdf_glof.geometry.intersects(basin_geom_4326)].copy()
        in_basin_utm = in_basin.to_crs(sc.CRS_SIANG)
        in_basin_utm.to_file(sc.OUTPUTS / "yarlung_hmaglofdb_v4_32646.gpkg", driver="GPKG")

        yrs = pd.to_numeric(in_basin["Year_exact"], errors="coerce").fillna(
            pd.to_numeric(in_basin["Year_approx"], errors="coerce")
        )
        res["glof_events_upstream_gelling"] = int(len(in_basin))
        res["glof_unique_lakes"] = int(in_basin["Lake_name"].nunique()) if len(in_basin) > 0 else 0
        res["glof_year_min"] = int(yrs.min()) if yrs.notna().any() else None
        res["glof_year_max"] = int(yrs.max()) if yrs.notna().any() else None
        res["glof_total_recorded_lives"] = int(pd.to_numeric(in_basin["Lives_total"], errors="coerce").fillna(0).sum())

    return res


def run_resettlement_suitability(frl_280: gpd.GeoDataFrame, frl_300: gpd.GeoDataFrame) -> dict:
    """
    Upper Siang District arable 'Land-for-Land' resettlement suitability mask:
    Excludes FRL submergence, slope > 15 deg, elev > 1500 m, dense tree cover,
    and existing settlements/cropland/water. Filters contiguous blocks >= 10 ha.
    """
    vb = gpd.read_file(sc.find_vb_shapefile()).to_crs(sc.CRS_SIANG)
    upper_siang = vb[vb["district"].str.strip().str.lower() == "upper siang"].copy()
    us_geom = unary_union(upper_siang.geometry)
    us_gdf = gpd.GeoDataFrame([{"district": "Upper Siang", "geometry": us_geom}], crs=sc.CRS_SIANG)
    us_gdf.to_file(sc.OUTPUTS / "upper_siang_district_32646.gpkg", driver="GPKG")

    # Clip COP30 Arunachal VRT cleanly to Upper Siang district in EPSG:32646 at 30 m
    cop_src = sc.find_cop30_arunachal()
    bounds_4326 = us_gdf.to_crs(sc.CRS_WGS84).total_bounds
    dem_us_path = sc.DATA_FETCHED / "cop30_upper_siang_district_32646.tif"
    if not dem_us_path.exists():
        with rasterio.open(cop_src) as src:
            w, s, e, n = bounds_4326[0] - 0.05, bounds_4326[1] - 0.05, bounds_4326[2] + 0.05, bounds_4326[3] + 0.05
            win = from_bounds(w, s, e, n, src.transform).round_offsets().round_lengths()
            arr = src.read(1, window=win).astype(np.float32)
            wt = src.window_transform(win)
            dst_trans, dst_w, dst_h = calculate_default_transform(
                src.crs, sc.CRS_SIANG, win.width, win.height,
                *rasterio.windows.bounds(win, src.transform), resolution=(30.0, 30.0)
            )
            dst_arr = np.full((dst_h, dst_w), np.nan, dtype=np.float32)
            reproject(
                source=arr, destination=dst_arr, src_transform=wt, src_crs=src.crs,
                src_nodata=src.nodata, dst_transform=dst_trans, dst_crs=sc.CRS_SIANG,
                dst_nodata=np.nan, resampling=Resampling.bilinear,
            )
        with rasterio.open(
            dem_us_path, "w", driver="GTiff", height=dst_h, width=dst_w, count=1,
            dtype="float32", crs=sc.CRS_SIANG, transform=dst_trans, nodata=np.nan, compress="DEFLATE"
        ) as dst:
            dst.write(dst_arr, 1)

    with rasterio.open(dem_us_path) as dsrc:
        dem = dsrc.read(1).astype(np.float32)
        transform = dsrc.transform
        shape_hw = (dsrc.height, dsrc.width)

    # Slope in degrees (30 m grid)
    dz_dy, dz_dx = np.gradient(dem, 30.0, 30.0)
    slope_deg = np.degrees(np.arctan(np.hypot(dz_dx, dz_dy)))

    # Align ESA WorldCover onto Upper Siang 30 m grid
    wc_path = sc.find_first(["*worldcover*arunachal*.tif", "*worldcover*upper_siang*.tif", "*worldcover*.tif"])
    if wc_path is None:
        raise FileNotFoundError("ESA WorldCover GeoTIFF not found in data_active/agricultural_data.")
    wc_utm = np.zeros(shape_hw, dtype=np.uint8)
    with rasterio.open(wc_path) as wsrc:
        reproject(
            source=rasterio.band(wsrc, 1),
            destination=wc_utm,
            src_transform=wsrc.transform,
            src_crs=wsrc.crs,
            src_nodata=0,
            dst_transform=transform,
            dst_crs=sc.CRS_SIANG,
            dst_nodata=0,
            resampling=Resampling.nearest,
        )

    # District mask & FRL submergence masks
    dist_mask = rasterize([(us_geom, 1)], out_shape=shape_hw, transform=transform, fill=0, dtype=np.uint8).astype(bool)
    frl300_mask = rasterize(
        [(g, 1) for g in frl_300.geometry if g is not None],
        out_shape=shape_hw, transform=transform, fill=0, dtype=np.uint8, all_touched=True
    ).astype(bool)

    # Mask out Overture buildings (+30 m buffer) if available
    bld_path = sc.find_first(["overture_buildings_arunachal.gpkg", "overture_buildings_upper_siang.gpkg"])
    bld_mask = np.zeros(shape_hw, dtype=bool)
    if bld_path:
        blds = gpd.read_file(bld_path).to_crs(sc.CRS_SIANG)
        blds = blds[blds.geometry.intersects(us_geom)]
        if len(blds) > 0:
            bld_mask = rasterize(
                [(g.buffer(30.0), 1) for g in blds.geometry if g is not None],
                out_shape=shape_hw, transform=transform, fill=0, dtype=np.uint8, all_touched=True
            ).astype(bool)

    # Suitable pixels: inside Upper Siang, outside 300m FRL, slope <= 15 deg, elev <= 1500 m,
    # NOT tree cover (10), cropland (40), built-up (50), snow (70), water (80), outside Overture buildings
    open_non_forest_non_crop = np.isin(wc_utm, [20, 30, 60, 90, 100])
    suitable = (
        dist_mask
        & (~frl300_mask)
        & (~bld_mask)
        & np.isfinite(dem)
        & (dem <= 1500.0)
        & np.isfinite(slope_deg)
        & (slope_deg <= 15.0)
        & open_non_forest_non_crop
    )

    # Polygonize and filter contiguous blocks >= 10 ha
    geoms = [
        shape(g)
        for g, v in shapes(suitable.astype(np.uint8), mask=suitable, transform=transform)
        if v == 1
    ]
    blocks_gdf = gpd.GeoDataFrame(geometry=geoms, crs=sc.CRS_SIANG) if geoms else gpd.GeoDataFrame(geometry=[], crs=sc.CRS_SIANG)
    if len(blocks_gdf) > 0:
        blocks_gdf["area_ha"] = blocks_gdf.geometry.area / 10_000.0
        blocks_10ha = blocks_gdf[blocks_gdf["area_ha"] >= 10.0].copy()
    else:
        blocks_10ha = blocks_gdf.copy()
        blocks_10ha["area_ha"] = []

    blocks_10ha.to_file(sc.OUTPUTS / "resettlement_suitable_blocks_32646.gpkg", driver="GPKG")

    total_suitable_all_px_ha = float(np.sum(suitable) * 900.0 / 10_000.0)
    avail_10ha_blocks = float(blocks_10ha["area_ha"].sum()) if len(blocks_10ha) > 0 else 0.0

    # Read submerged cropland ha from Module 2 CSV
    exp_csv = sc.TABLES_DIR / "mega_vs_modular_exposure.csv"
    sub_crop_280, sub_crop_300 = np.nan, np.nan
    if exp_csv.exists():
        edf = pd.read_csv(exp_csv)
        r280 = edf[edf["scenario"] == "Mega-Dam 280 m (COP30)"]
        r300 = edf[edf["scenario"] == "Mega-Dam 300 m (COP30)"]
        if len(r280) > 0:
            val280 = pd.to_numeric(r280.iloc[0]["worldcover_cropland_ha"], errors="coerce")
            sub_crop_280 = float(val280) if pd.notna(val280) else np.nan
        if len(r300) > 0:
            val300 = pd.to_numeric(r300.iloc[0]["worldcover_cropland_ha"], errors="coerce")
            sub_crop_300 = float(val300) if pd.notna(val300) else np.nan

    ratio_280 = (avail_10ha_blocks / sub_crop_280) if (np.isfinite(sub_crop_280) and sub_crop_280 > 0) else None
    ratio_300 = (avail_10ha_blocks / sub_crop_300) if (np.isfinite(sub_crop_300) and sub_crop_300 > 0) else None

    return {
        "upper_siang_district_ha": round(float(us_geom.area / 10_000.0), 1),
        "suitable_all_pixels_ha": round(total_suitable_all_px_ha, 2),
        "contiguous_10ha_blocks_count": int(len(blocks_10ha)),
        "available_arable_ge_10ha_ha": round(avail_10ha_blocks, 2),
        "submerged_cropland_280m_ha": round(sub_crop_280, 2) if np.isfinite(sub_crop_280) else None,
        "submerged_cropland_300m_ha": round(sub_crop_300, 2) if np.isfinite(sub_crop_300) else None,
        "replacement_ratio_vs_280m": round(ratio_280, 2) if ratio_280 is not None else None,
        "replacement_ratio_vs_300m": round(ratio_300, 2) if ratio_300 is not None else None,
    }


def main() -> None:
    sc.ensure_output_dirs()
    frl_280 = gpd.read_file(sc.OUTPUTS / "frl_280m_32646.gpkg")
    frl_300 = gpd.read_file(sc.OUTPUTS / "frl_300m_32646.gpkg")

    seismic_stats = analyze_seismic_and_faults(frl_280, frl_300)
    print(f"[MOD4] Seismic & Fault stats: {seismic_stats}")

    basin_utm = delineate_upstream_yarlung_basin()
    glof_stats = analyze_glacial_lakes_and_glofs(basin_utm)
    print(f"[MOD4] Glacial Lake & GLOF stats: {glof_stats}")

    resettle_stats = run_resettlement_suitability(frl_280, frl_300)
    print(f"[MOD4] Resettlement suitability stats: {resettle_stats}")

    out = {
        "seismic_and_faults": seismic_stats,
        "glacial_lakes_and_glofs": glof_stats,
        "resettlement_suitability": resettle_stats,
    }
    (sc.TABLES_DIR / "mod4_summary.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print("[DONE] Module 4 complete.")


if __name__ == "__main__":
    main()
