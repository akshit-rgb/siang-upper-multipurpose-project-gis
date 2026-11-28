"""
Module 3: State-Wide Arunachal Pradesh 5-Basin HAND Flood Risk Screening,
D'Ering Sanctuary Hydropeaking Audit (if GEE/WDPA present),
NASA SWOT Version D Parsing (if present), and IMD 0.25-deg Monsoon Rainfall Peaks.
State-wide metric math in EPSG:7757; WorldPop 2026 summed in native EPSG:4326 float64.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
import whitebox
import xarray as xr
from rasterio.features import rasterize, shapes
from rasterio.mask import mask as rio_mask
from rasterio.warp import Resampling, calculate_default_transform, reproject
from rasterio.windows import from_bounds
from scipy.ndimage import distance_transform_edt
from scipy.stats import genextreme
from shapely.geometry import shape
from shapely.ops import unary_union

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sump_common as sc

# Approximate main river exit coordinates in Arunachal/Assam foothills for basin identification
BASIN_ANCHORS_4326 = {
    "Kameng": (92.85, 27.05),
    "Subansiri": (94.20, 27.55),
    "Siang": (95.30, 28.10),
    "Dibang": (95.75, 28.20),
    "Lohit": (96.20, 27.88),
}


def prepare_arunachal_dem_7757(ar_boundary_7757: gpd.GeoDataFrame, res: float = 90.0) -> Path:
    """Clip COP30 Arunachal VRT to Arunachal Pradesh + 5 km buffer and project to EPSG:7757."""
    dst_path = sc.DATA_FETCHED / f"cop30_arunachal_{int(res)}m_7757.tif"
    if dst_path.exists() and dst_path.stat().st_size > 0:
        return dst_path

    cop_vrt = sc.find_cop30_arunachal()
    buf_4326 = ar_boundary_7757.buffer(5000).to_crs(sc.CRS_WGS84).total_bounds
    with rasterio.open(cop_vrt) as src:
        w = max(src.bounds.left, buf_4326[0])
        s = max(src.bounds.bottom, buf_4326[1])
        e = min(src.bounds.right, buf_4326[2])
        n = min(src.bounds.top, buf_4326[3])
        win = from_bounds(w, s, e, n, src.transform).round_offsets().round_lengths()
        arr = src.read(1, window=win).astype(np.float32)
        win_trans = src.window_transform(win)

        dst_trans, dst_w, dst_h = calculate_default_transform(
            src.crs, sc.CRS_STATE, win.width, win.height,
            *rasterio.windows.bounds(win, src.transform), resolution=(res, res)
        )
        dst_arr = np.full((dst_h, dst_w), np.nan, dtype=np.float32)
        reproject(
            source=arr,
            destination=dst_arr,
            src_transform=win_trans,
            src_crs=src.crs,
            src_nodata=src.nodata,
            dst_transform=dst_trans,
            dst_crs=sc.CRS_STATE,
            dst_nodata=-9999.0,
            resampling=Resampling.bilinear,
        )
    profile = {
        "driver": "GTiff",
        "height": dst_h,
        "width": dst_w,
        "count": 1,
        "dtype": "float32",
        "crs": sc.CRS_STATE,
        "transform": dst_trans,
        "nodata": -9999.0,
        "compress": "DEFLATE",
        "tiled": True,
    }
    with rasterio.open(dst_path, "w", **profile) as dst:
        dst.write(dst_arr, 1)
    return dst_path


def compute_hand_whitebox(dem_7757: Path, rivers_7757: gpd.GeoDataFrame) -> Path:
    """Compute Height Above Nearest Drainage (HAND) using WhiteboxTools."""
    hand_path = sc.DATA_FETCHED / "hand_arunachal_90m_7757.tif"
    if hand_path.exists() and hand_path.stat().st_size > 0:
        return hand_path

    streams_path = sc.DATA_FETCHED / "streams_arunachal_90m_7757.tif"
    breached_path = sc.DATA_FETCHED / "cop30_arunachal_90m_breached.tif"

    with rasterio.open(dem_7757) as src:
        shape_hw = (src.height, src.width)
        transform = src.transform
        prof = src.profile.copy()

    # Rasterize HydroRIVERS perennial/significant streams (DIS_AV_CMS >= 5 or ORD_STRA >= 3)
    sig_rivers = rivers_7757[(rivers_7757["DIS_AV_CMS"] >= 5.0) | (rivers_7757["ORD_STRA"] >= 3)]
    if len(sig_rivers) == 0:
        sig_rivers = rivers_7757
    stream_arr = rasterize(
        [(g, 1) for g in sig_rivers.geometry if g is not None],
        out_shape=shape_hw,
        transform=transform,
        fill=0,
        dtype=np.uint8,
        all_touched=True,
    )
    s_prof = prof.copy()
    s_prof.update(dtype="uint8", nodata=0)
    with rasterio.open(streams_path, "w", **s_prof) as dst:
        dst.write(stream_arr, 1)

    wbt = whitebox.WhiteboxTools()
    wbt.set_verbose_mode(False)
    wbt.breach_depressions_least_cost(
        dem=str(dem_7757),
        output=str(breached_path),
        dist=10,
        fill=True,
    )
    src_dem_for_hand = breached_path if breached_path.exists() else dem_7757
    wbt.elevation_above_stream(
        dem=str(src_dem_for_hand),
        streams=str(streams_path),
        output=str(hand_path),
    )
    return hand_path


def assign_five_basins(
    ar_state_7757: gpd.GeoDataFrame,
    rivers_7757: gpd.GeoDataFrame,
    ref_shape: tuple[int, int],
    ref_transform: rasterio.Affine,
) -> tuple[np.ndarray, gpd.GeoDataFrame]:
    """
    Delimit Arunachal Pradesh's 5 major river basins (Kameng, Subansiri, Siang, Dibang, Lohit)
    via HydroRIVERS main-river network clustering and nearest-drainage assignment.
    """
    from shapely.geometry import Point

    # Identify each of the 5 major river trunk root HYRIV_IDs nearest to the 5 anchor exits
    # Note: All 5 rivers share Brahmaputra's MAIN_RIV downstream, so select by nearest DIS_AV_CMS >= 500 reach.
    major = rivers_7757[rivers_7757["DIS_AV_CMS"] >= 500.0].copy()
    if len(major) == 0:
        major = rivers_7757[rivers_7757["DIS_AV_CMS"] >= 50.0].copy()

    anchor_gdf = gpd.GeoDataFrame(
        [{"basin": k, "geometry": Point(lon, lat)} for k, (lon, lat) in BASIN_ANCHORS_4326.items()],
        crs=sc.CRS_WGS84,
    ).to_crs(sc.CRS_STATE)

    basin_river_geoms = {}
    for _, arow in anchor_gdf.iterrows():
        bname = arow["basin"]
        major["d"] = major.geometry.distance(arow.geometry)
        chosen = major.sort_values("d").iloc[0]
        basin_river_geoms[bname] = int(chosen["HYRIV_ID"])

    # Build upstream graph on rivers_7757
    upstream_map: dict[int, list[int]] = {}
    for hr_id, nxt in zip(rivers_7757["HYRIV_ID"], rivers_7757["NEXT_DOWN"]):
        upstream_map.setdefault(int(nxt), []).append(int(hr_id))

    basin_idx_map = {"Kameng": 1, "Subansiri": 2, "Siang": 3, "Dibang": 4, "Lohit": 5}
    seed_raster = np.zeros(ref_shape, dtype=np.uint8)

    basin_riv_ids: dict[str, set[int]] = {}
    for bname, root_id in basin_river_geoms.items():
        stack = [root_id]
        visited = set()
        while stack:
            cur = stack.pop()
            if cur in visited:
                continue
            visited.add(cur)
            stack.extend(upstream_map.get(cur, []))
        basin_riv_ids[bname] = visited

    # Rasterize each basin's river network and propagate to all pixels inside Arunachal via nearest stream
    for bname, rids in basin_riv_ids.items():
        sub_riv = rivers_7757[rivers_7757["HYRIV_ID"].isin(rids)]
        if len(sub_riv) == 0:
            continue
        r_mask = rasterize(
            [(g, basin_idx_map[bname]) for g in sub_riv.geometry if g is not None],
            out_shape=ref_shape,
            transform=ref_transform,
            fill=0,
            dtype=np.uint8,
            all_touched=True,
        )
        seed_raster[r_mask > 0] = basin_idx_map[bname]

    # Nearest stream basin label across entire Arunachal grid
    _, nn_idx = distance_transform_edt(seed_raster == 0, return_indices=True)
    basin_grid = seed_raster[nn_idx[0], nn_idx[1]]

    # Mask outside Arunachal state boundary
    ar_mask = rasterize(
        [(g, 1) for g in ar_state_7757.geometry if g is not None],
        out_shape=ref_shape,
        transform=ref_transform,
        fill=0,
        dtype=np.uint8,
    ).astype(bool)
    basin_grid[~ar_mask] = 0

    inv_map = {v: k for k, v in basin_idx_map.items()}
    geoms = []
    for b_id in range(1, 6):
        b_mask = basin_grid == b_id
        polys = [shape(g) for g, v in shapes(b_mask.astype(np.uint8), mask=b_mask, transform=ref_transform) if v == 1]
        if polys:
            geoms.append({"basin": inv_map[b_id], "basin_id": b_id, "geometry": unary_union(polys)})
    basins_gdf = gpd.GeoDataFrame(geoms, crs=sc.CRS_STATE)
    basins_gdf.to_file(sc.OUTPUTS / "arunachal_5basins_7757.gpkg", driver="GPKG")
    return basin_grid, basins_gdf


def sum_worldpop_4326(worldpop_path: Path, poly_7757: gpd.GeoDataFrame) -> float:
    if len(poly_7757) == 0:
        return 0.0
    poly_4326 = poly_7757.to_crs(sc.CRS_WGS84)
    geoms = [g for g in poly_4326.geometry if g is not None and not g.is_empty]
    if not geoms:
        return 0.0
    with rasterio.open(worldpop_path) as src:
        nodata = src.nodata if src.nodata is not None else -99999.0
        try:
            out_arr, _ = rio_mask(src, geoms, crop=True, filled=False, all_touched=False)
        except ValueError:
            return 0.0
        arr = out_arr[0].astype(np.float64)
        valid = (~np.ma.getmaskarray(out_arr[0])) & np.isfinite(arr) & (arr != nodata) & (arr >= 0.0)
        return float(np.sum(arr[valid], dtype=np.float64))


def analyze_imd_rainfall() -> tuple[pd.DataFrame, dict]:
    """Parse IMD 0.25-deg NetCDF files over Siang basin and compute monsoon 1-day/3-day peaks."""
    nc_files = sorted(sc.HYDROLOGY_DIR.glob("RF25_ind*_rfp25.nc"))
    if not nc_files:
        nc_files = sorted(sc.ROOT.glob("RF25_ind*_rfp25.nc"))
    if not nc_files:
        return pd.DataFrame(), {"years_count": 0, "gev_fitted": False}

    datasets = [xr.open_dataset(f, engine="netcdf4") for f in nc_files]
    ds = xr.concat(datasets, dim="TIME").sortby("TIME")
    # Clip to Siang basin bounding box (approx 94.0-95.6 E, 27.8-29.4 N)
    rain = ds["RAINFALL"].sel(LATITUDE=slice(27.75, 29.50), LONGITUDE=slice(94.00, 95.75))
    rain = rain.where(rain >= 0.0)

    # Basin spatial mean daily rainfall (mm/day) and grid-cell peak daily rainfall
    basin_daily_mean = rain.mean(dim=("LATITUDE", "LONGITUDE"), skipna=True)
    # Monsoon JJAS (months 6..9)
    jjas = basin_daily_mean.where(basin_daily_mean["TIME"].dt.month.isin([6, 7, 8, 9]), drop=True)
    jjas_3day = jjas.rolling(TIME=3, min_periods=3).sum()

    # Also compute pixel-max 1-day & 3-day within Siang box per year
    jjas_grid = rain.where(rain["TIME"].dt.month.isin([6, 7, 8, 9]), drop=True)
    jjas_grid_3d = jjas_grid.rolling(TIME=3, min_periods=3).sum()

    years = sorted(set(int(y) for y in jjas["TIME"].dt.year.values))
    rows = []
    for yr in years:
        sub1 = jjas.where(jjas["TIME"].dt.year == yr, drop=True)
        sub3 = jjas_3day.where(jjas_3day["TIME"].dt.year == yr, drop=True)
        g1 = jjas_grid.where(jjas_grid["TIME"].dt.year == yr, drop=True)
        g3 = jjas_grid_3d.where(jjas_grid_3d["TIME"].dt.year == yr, drop=True)
        rows.append({
            "year": yr,
            "jjas_total_basin_mean_mm": round(float(sub1.sum(skipna=True)), 1),
            "max_1day_basin_mean_mm": round(float(sub1.max(skipna=True)), 1),
            "max_3day_basin_mean_mm": round(float(sub3.max(skipna=True)), 1),
            "max_1day_grid_peak_mm": round(float(g1.max(skipna=True)), 1),
            "max_3day_grid_peak_mm": round(float(g3.max(skipna=True)), 1),
        })
    df_rain = pd.DataFrame(rows)
    df_rain.to_csv(sc.TABLES_DIR / "mod3_imd_siang_rainfall.csv", index=False)

    meta = {
        "years_count": len(years),
        "years_range": f"{min(years)}-{max(years)}" if years else "N/A",
        "gev_fitted": len(years) >= 20,
        "empirical_1day_mean_mm": round(float(df_rain["max_1day_basin_mean_mm"].mean()), 1),
        "empirical_1day_max_mm": round(float(df_rain["max_1day_basin_mean_mm"].max()), 1),
        "empirical_3day_mean_mm": round(float(df_rain["max_3day_basin_mean_mm"].mean()), 1),
        "empirical_3day_max_mm": round(float(df_rain["max_3day_basin_mean_mm"].max()), 1),
        "grid_peak_1day_max_mm": round(float(df_rain["max_1day_grid_peak_mm"].max()), 1),
    }

    if len(years) >= 20:
        vals1 = df_rain["max_1day_basin_mean_mm"].dropna().values
        shape_p, loc_p, scale_p = genextreme.fit(vals1)
        rp_rows = []
        for rp in (10, 25, 50, 100):
            q = float(genextreme.ppf(1.0 - 1.0 / rp, shape_p, loc=loc_p, scale=scale_p))
            rp_rows.append({"return_period_yr": rp, "max_1day_mm": round(q, 1)})
        pd.DataFrame(rp_rows).to_csv(sc.TABLES_DIR / "mod3_imd_gev_return_periods.csv", index=False)

    for d in datasets:
        d.close()
    return df_rain, meta


def main() -> None:
    sc.ensure_output_dirs()
    vb = gpd.read_file(sc.find_vb_shapefile()).to_crs(sc.CRS_STATE)
    ar_state = gpd.GeoDataFrame(geometry=[unary_union(vb.geometry)], crs=sc.CRS_STATE)

    dem_7757 = prepare_arunachal_dem_7757(ar_state, res=90.0)
    rivers_7757 = gpd.read_file(
        sc.find_hydrorivers_gdb(),
        bbox=(91.2, 26.4, 97.7, 29.8),
    ).to_crs(sc.CRS_STATE)

    hand_path = compute_hand_whitebox(dem_7757, rivers_7757)
    with rasterio.open(hand_path) as hsrc:
        hand = hsrc.read(1).astype(np.float32)
        h_trans = hsrc.transform
        h_nodata = hsrc.nodata

    basin_grid, basins_gdf = assign_five_basins(ar_state, rivers_7757, hand.shape, h_trans)

    # Check optional Sentinel-1, Sentinel-2 D'Ering, WDPA, SWOT
    s1_mon_path = sc.find_s1_monsoon()
    s1_dry_path = sc.find_s1_dry()
    s2_ndwi_path = sc.find_s2_ndwi()
    wdpa_path = sc.find_wdpa_sanctuaries()
    swot_csvs = sorted(list(sc.HYDROLOGY_DIR.rglob("*swot*.csv")))

    worldpop_path = sc.find_worldpop_2026()
    overture_bld_path = sc.find_arunachal_dedup_buildings() or sc.find_first(["overture_buildings_arunachal.gpkg"])
    if overture_bld_path is not None:
        try:
            overture_bld = gpd.read_file(overture_bld_path, columns=[]).to_crs(sc.CRS_STATE)
        except Exception:
            overture_bld = gpd.read_file(overture_bld_path).to_crs(sc.CRS_STATE)
        bld_centroids = overture_bld.copy()
        bld_centroids["geometry"] = bld_centroids.geometry.centroid
        print(f"[MOD3] State-wide building footprints loaded ({len(bld_centroids):,} features from {overture_bld_path.name}).", flush=True)
    else:
        overture_bld = None
        bld_centroids = None

    # Pre-align optional Sentinel-1 Monsoon - Dry backscatter anomaly onto 90m HAND grid
    s1_flood_mask = None
    if s1_mon_path is not None and s1_dry_path is not None:
        s1_m = np.full(hand.shape, np.nan, dtype=np.float32)
        s1_d = np.full(hand.shape, np.nan, dtype=np.float32)
        with rasterio.open(s1_mon_path) as msrc:
            reproject(
                source=rasterio.band(msrc, 1), destination=s1_m,
                src_transform=msrc.transform, src_crs=msrc.crs, src_nodata=msrc.nodata,
                dst_transform=h_trans, dst_crs=sc.CRS_STATE, dst_nodata=np.nan,
                resampling=Resampling.bilinear,
            )
        with rasterio.open(s1_dry_path) as dsrc:
            reproject(
                source=rasterio.band(dsrc, 1), destination=s1_d,
                src_transform=dsrc.transform, src_crs=dsrc.crs, src_nodata=dsrc.nodata,
                dst_transform=h_trans, dst_crs=sc.CRS_STATE, dst_nodata=np.nan,
                resampling=Resampling.bilinear,
            )
        overlap = np.isfinite(s1_m) & np.isfinite(s1_d)
        if np.any(overlap):
            s1_flood_mask = overlap & ((s1_m - s1_d) <= -2.0) & (hand <= 10.0)
        else:
            print("[MOD3] Sentinel-1 Monsoon and Dry tiles have 0 overlapping pixels; logging S1 flood anomaly as N/A.", flush=True)

    # Pre-align optional JRC Global Surface Water v1.4 (occurrence >= 10%) onto 90 m HAND grid
    jrc_occ_path = sc.find_jrc_gsw("occurrence")
    jrc_water_mask = None
    if jrc_occ_path is not None:
        jrc_occ = np.full(hand.shape, np.nan, dtype=np.float32)
        with rasterio.open(jrc_occ_path) as jsrc:
            reproject(
                source=rasterio.band(jsrc, 1), destination=jrc_occ,
                src_transform=jsrc.transform, src_crs=jsrc.crs, src_nodata=jsrc.nodata,
                dst_transform=h_trans, dst_crs=sc.CRS_STATE, dst_nodata=np.nan,
                resampling=Resampling.bilinear,
            )
        jrc_water_mask = np.isfinite(jrc_occ) & (jrc_occ >= 10.0) & (jrc_occ <= 100.0)
        print(f"[MOD3] JRC Global Surface Water aligned across Arunachal (water px >=10% occ: {int(np.sum(jrc_water_mask)):,}).", flush=True)

    px_km2 = (90.0 * 90.0) / 1e6
    valid_hand = np.isfinite(hand) & (hand != h_nodata) & (hand >= 0.0)
    flood_5m = valid_hand & (hand <= 5.0)
    flood_10m = valid_hand & (hand <= 10.0)

    vb["village_area_m2"] = vb.geometry.area
    pop_col = "total_popu" if "total_popu" in vb.columns else ("tot_p" if "tot_p" in vb.columns else None)
    vb["total_popu_num"] = pd.to_numeric(vb[pop_col], errors="coerce").fillna(0.0) if pop_col else 0.0

    def sum_soi_census_pop(target_gdf: gpd.GeoDataFrame) -> float:
        if len(target_gdf) == 0:
            return 0.0
        inter = gpd.overlay(vb[["total_popu_num", "village_area_m2", "geometry"]], target_gdf[["geometry"]], how="intersection")
        if len(inter) == 0:
            return 0.0
        frac = (inter.geometry.area / inter["village_area_m2"]).clip(upper=1.0)
        return float((inter["total_popu_num"] * frac).sum())

    basin_rows = []
    for _, brow in basins_gdf.iterrows():
        bname = brow["basin"]
        bid = int(brow["basin_id"])
        bmask = basin_grid == bid
        basin_area_km2 = float(np.sum(bmask) * px_km2)

        f5_mask = bmask & flood_5m
        f10_mask = bmask & flood_10m
        f5_km2 = float(np.sum(f5_mask) * px_km2)
        f10_km2 = float(np.sum(f10_mask) * px_km2)

        # Polygonize HAND <= 5 m and <= 10 m inside this basin for exact EPSG:4326 WorldPop & Overture count
        def mask_to_gdf_7757(m: np.ndarray) -> gpd.GeoDataFrame:
            gs = [shape(g) for g, v in shapes(m.astype(np.uint8), mask=m, transform=h_trans) if v == 1]
            return gpd.GeoDataFrame(geometry=[unary_union(gs)], crs=sc.CRS_STATE) if gs else gpd.GeoDataFrame(geometry=[], crs=sc.CRS_STATE)

        f5_gdf = mask_to_gdf_7757(f5_mask)
        f10_gdf = mask_to_gdf_7757(f10_mask)
        basin_poly_gdf = gpd.GeoDataFrame(geometry=[brow.geometry], crs=sc.CRS_STATE)

        pop_total = sum_worldpop_4326(worldpop_path, basin_poly_gdf) if worldpop_path else np.nan
        pop_f5 = sum_worldpop_4326(worldpop_path, f5_gdf) if worldpop_path else np.nan
        pop_f10 = sum_worldpop_4326(worldpop_path, f10_gdf) if worldpop_path else np.nan

        soi_tot = sum_soi_census_pop(basin_poly_gdf)
        soi_f5 = sum_soi_census_pop(f5_gdf)
        soi_f10 = sum_soi_census_pop(f10_gdf)

        if bld_centroids is not None:
            bld_tot = int(len(gpd.sjoin(bld_centroids[["geometry"]], basin_poly_gdf, predicate="within")))
            bld_f5 = int(len(gpd.sjoin(bld_centroids[["geometry"]], f5_gdf, predicate="within"))) if len(f5_gdf) > 0 else 0
            bld_f10 = int(len(gpd.sjoin(bld_centroids[["geometry"]], f10_gdf, predicate="within"))) if len(f10_gdf) > 0 else 0
        else:
            bld_tot, bld_f5, bld_f10 = np.nan, np.nan, np.nan

        s1_km2: object = (
            round(float(np.sum(bmask & s1_flood_mask) * px_km2), 2)
            if s1_flood_mask is not None
            else "N/A (Not Present)"
        )
        jrc_km2: object = (
            round(float(np.sum(bmask & jrc_water_mask) * px_km2), 2)
            if jrc_water_mask is not None
            else "N/A (Not Present)"
        )
        basin_rows.append({
            "basin": bname,
            "basin_area_km2": round(basin_area_km2, 1),
            "hand_le_5m_km2": round(f5_km2, 2),
            "hand_le_5m_pct": round(100.0 * f5_km2 / basin_area_km2, 2) if basin_area_km2 > 0 else 0.0,
            "hand_le_10m_km2": round(f10_km2, 2),
            "basin_worldpop_2026": round(pop_total, 0) if np.isfinite(pop_total) else "N/A (Not Present)",
            "exposed_pop_hand5m": round(pop_f5, 0) if np.isfinite(pop_f5) else "N/A (Not Present)",
            "exposed_pop_hand10m": round(pop_f10, 0) if np.isfinite(pop_f10) else "N/A (Not Present)",
            "pct_pop_hand5m": round(100.0 * pop_f5 / pop_total, 2) if (np.isfinite(pop_total) and pop_total > 0) else "N/A (Not Present)",
            "basin_soi_census_pop": round(soi_tot, 0),
            "exposed_soi_pop_hand5m": round(soi_f5, 0),
            "exposed_soi_pop_hand10m": round(soi_f10, 0),
            "pct_soi_pop_hand5m": round(100.0 * soi_f5 / soi_tot, 2) if soi_tot > 0 else 0.0,
            "basin_buildings_overture": bld_tot if not pd.isna(bld_tot) else "N/A (Not Present)",
            "exposed_bld_hand5m": bld_f5 if not pd.isna(bld_f5) else "N/A (Not Present)",
            "exposed_bld_hand10m": bld_f10 if not pd.isna(bld_f10) else "N/A (Not Present)",
            "sentinel1_flood_anomaly_km2": s1_km2,
            "jrc_gsw_water_km2": jrc_km2,
        })
        wp_msg = f"{pop_f5:.0f}/{pop_total:.0f}" if np.isfinite(pop_f5) else "N/A (Not Present)"
        print(
            f"[MOD3] {bname}: area={basin_area_km2:.0f} km2 | HAND<=5m={f5_km2:.1f} km2 | "
            f"WorldPop={wp_msg} | SOI_Pop(HAND<=5m)={soi_f5:.0f}/{soi_tot:.0f} | Bldgs(HAND<=5m)={bld_f5}"
        )

    df_basins = pd.DataFrame(basin_rows).sort_values("exposed_soi_pop_hand5m", ascending=False)
    df_basins.to_csv(sc.TABLES_DIR / "mod3_arunachal_5basin_flood.csv", index=False)

    # D'Ering Wildlife Sanctuary S2 Dry-Season NDWI Audit
    dering_stats: dict = {"present": False}
    if wdpa_path is not None and s2_ndwi_path is not None:
        wdpa = gpd.read_file(wdpa_path)
        name_cols = [c for c in wdpa.columns if "name" in c.lower()]
        dering = pd.DataFrame()
        for nc in name_cols:
            m = wdpa[wdpa[nc].astype(str).str.lower().str.contains("ering|daying", na=False)]
            if len(m) > 0:
                dering = m.to_crs(sc.CRS_STATE)
                break
        if len(dering) > 0:
            try:
                with rasterio.open(s2_ndwi_path) as s2src:
                    d_geom = dering.to_crs(s2src.crs)
                    ndwi_arr, ndwi_trans = rio_mask(s2src, list(d_geom.geometry), crop=True, filled=True, nodata=np.nan)
                    d_trans, dw, dh = calculate_default_transform(
                        s2src.crs, sc.CRS_STATE, ndwi_arr.shape[2], ndwi_arr.shape[1],
                        *rasterio.transform.array_bounds(ndwi_arr.shape[1], ndwi_arr.shape[2], ndwi_trans),
                        resolution=(30.0, 30.0),
                    )
                    ndwi_utm = np.full((dh, dw), np.nan, dtype=np.float32)
                    reproject(
                        source=ndwi_arr[0].astype(np.float32), destination=ndwi_utm,
                        src_transform=ndwi_trans, src_crs=s2src.crs, src_nodata=np.nan,
                        dst_transform=d_trans, dst_crs=sc.CRS_STATE, dst_nodata=np.nan,
                        resampling=Resampling.bilinear,
                    )
                valid_ndwi = np.isfinite(ndwi_utm)
                if np.any(valid_ndwi):
                    sandbar_ha = float(np.sum(valid_ndwi & (ndwi_utm < 0.0) & (ndwi_utm > -0.35)) * 900.0 / 10_000.0)
                    water_ha = float(np.sum(valid_ndwi & (ndwi_utm >= 0.0)) * 900.0 / 10_000.0)
                    dering_stats = {
                        "present": True,
                        "sanctuary_area_ha": round(float(dering.geometry.area.sum() / 10_000.0), 1),
                        "exposed_chapori_sandbar_ha": round(sandbar_ha, 1),
                        "dry_water_channel_ha": round(water_ha, 1),
                    }
            except ValueError:
                dering_stats = {"present": False}

    # SWOT Version D CSV parsing (reach_q <= 1 and valid WSE fill-value guard)
    swot_obs_count = 0
    if swot_csvs:
        swot_frames = []
        for csv_p in swot_csvs:
            try:
                sdf = pd.read_csv(csv_p)
                if "reach_q" in sdf.columns:
                    sdf = sdf[pd.to_numeric(sdf["reach_q"], errors="coerce") <= 1]
                if "wse" in sdf.columns:
                    wse_num = pd.to_numeric(sdf["wse"], errors="coerce")
                    sdf = sdf[wse_num.notna() & (wse_num > -500.0) & (wse_num < 9000.0)]
                sdf["source_file"] = csv_p.name
                if len(sdf) > 0:
                    swot_frames.append(sdf)
            except Exception:
                pass
        if swot_frames:
            swot_all = pd.concat(swot_frames, ignore_index=True)
            swot_obs_count = len(swot_all)
            swot_all.to_csv(sc.TABLES_DIR / "mod3_swot_wse.csv", index=False)

    # IMD Rainfall analysis
    _, imd_meta = analyze_imd_rainfall()

    mod3_summary = {
        "sentinel1_present": s1_flood_mask is not None,
        "jrc_gsw_present": jrc_water_mask is not None,
        "arunachal_buildings_present": bld_centroids is not None,
        "arunachal_buildings_source": overture_bld_path.name if overture_bld_path else None,
        "dering_wdpa_present": wdpa_path is not None,
        "dering_s2_ndwi_present": s2_ndwi_path is not None,
        "dering_audit": dering_stats,
        "swot_csv_count": len(swot_csvs),
        "swot_valid_obs": swot_obs_count,
        "imd_rainfall": imd_meta,
    }
    (sc.TABLES_DIR / "mod3_summary.json").write_text(json.dumps(mod3_summary, indent=2), encoding="utf-8")
    print("[DONE] Module 3 complete.")


if __name__ == "__main__":
    main()
