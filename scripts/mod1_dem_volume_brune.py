"""
Module 1: Multi-DEM Validation, Hydrologically Connected Elevation-Area-Volume (E-A-V) Curve,
Top-20 m Active Drawdown Audit, and 50-Year Brune's Curve Sedimentation Decay.
All reservoir geometry and volume calculations execute in EPSG:32646 (UTM Zone 46N).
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
from rasterio.features import shapes
from rasterio.warp import Resampling, calculate_default_transform, reproject
from rasterio.windows import from_bounds
from scipy.ndimage import label
from shapely.geometry import shape
from shapely.ops import unary_union

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sump_common as sc

# Corridor bbox in EPSG:4326 covering Parong/Dite Dime/Ugeng up past Yingkiong/Gelling
CORRIDOR_BBOX_4326 = (94.55, 28.40, 95.45, 29.22)
TARGET_RES_M = 30.0
DAM_HEIGHTS_STEP = list(range(10, 301, 10))


def reproject_dem_to_utm46n(src_path: Path, dst_path: Path, res: float = TARGET_RES_M) -> Path:
    """Clip and reproject a geographic DEM/VRT onto a clean 30 m EPSG:32646 grid."""
    if dst_path.exists() and dst_path.stat().st_size > 0:
        return dst_path
    with rasterio.open(src_path) as src:
        w, s, e, n = CORRIDOR_BBOX_4326
        win = from_bounds(w, s, e, n, src.transform).round_offsets().round_lengths()
        win_transform = src.window_transform(win)
        src_arr = src.read(1, window=win).astype(np.float32)
        src_nodata = src.nodata

        dst_transform, dst_width, dst_height = calculate_default_transform(
            src.crs,
            sc.CRS_SIANG,
            win.width,
            win.height,
            *rasterio.windows.bounds(win, src.transform),
            resolution=(res, res),
        )
        dst_arr = np.full((dst_height, dst_width), np.nan, dtype=np.float32)
        reproject(
            source=src_arr,
            destination=dst_arr,
            src_transform=win_transform,
            src_crs=src.crs,
            src_nodata=src_nodata,
            dst_transform=dst_transform,
            dst_crs=sc.CRS_SIANG,
            dst_nodata=np.nan,
            resampling=Resampling.bilinear,
        )
        profile = {
            "driver": "GTiff",
            "height": dst_height,
            "width": dst_width,
            "count": 1,
            "dtype": "float32",
            "crs": sc.CRS_SIANG,
            "transform": dst_transform,
            "nodata": np.nan,
            "compress": "DEFLATE",
            "tiled": True,
        }
        with rasterio.open(dst_path, "w", **profile) as dst:
            dst.write(dst_arr, 1)
    return dst_path


def find_optional_dem(keywords: tuple[str, ...]) -> Path | None:
    cands = []
    search_root = sc.DEM_LC_DIR if sc.DEM_LC_DIR.exists() else sc.ROOT
    for p in search_root.rglob("*"):
        if not p.is_file() or any(part in sc.EXCLUDED_DIRS for part in p.parts):
            continue
        if p.suffix.lower() in {".tif", ".tiff", ".vrt"} and p.stat().st_size > 1000:
            name_low = p.name.lower()
            if any(k in name_low for k in keywords):
                cands.append(p)
    if not cands:
        return None
    # Prefer complete clipped Upper Siang GeoTIFFs over partial GEE VRTs/tiles
    cands.sort(key=lambda p: (
        0 if "upper_siang" in p.name.lower() else 1,
        0 if p.suffix.lower() == ".vrt" else 1,
        p.name.lower(),
    ))
    return cands[0]


def align_raster_to_ref(src_path: Path, ref_profile: dict) -> np.ndarray:
    dst_arr = np.full((ref_profile["height"], ref_profile["width"]), np.nan, dtype=np.float32)
    with rasterio.open(src_path) as src:
        reproject(
            source=rasterio.band(src, 1),
            destination=dst_arr,
            src_transform=src.transform,
            src_crs=src.crs,
            src_nodata=src.nodata,
            dst_transform=ref_profile["transform"],
            dst_crs=ref_profile["crs"],
            dst_nodata=np.nan,
            resampling=Resampling.bilinear,
        )
    return dst_arr


def get_siang_river_az_and_inflow() -> tuple[tuple[float, float], float]:
    """
    Query HydroRIVERS near (28.496 N, 95.100 E) for the upstream valley unit vector
    and mean annual discharge (BCM/yr).
    """
    gdb = sc.find_hydrorivers_gdb()
    bbox = (sc.DAM_POUR_LON - 0.08, sc.DAM_POUR_LAT - 0.08, sc.DAM_POUR_LON + 0.08, sc.DAM_POUR_LAT + 0.08)
    rivers = gpd.read_file(gdb, bbox=bbox).to_crs(sc.CRS_SIANG)
    t = Transformer.from_crs(sc.CRS_WGS84, sc.CRS_SIANG, always_xy=True)
    px, py = t.transform(sc.DAM_POUR_LON, sc.DAM_POUR_LAT)
    from shapely.geometry import Point

    pt = Point(px, py)
    rivers["dist"] = rivers.geometry.distance(pt)
    main_reach = rivers.sort_values(["DIS_AV_CMS", "dist"], ascending=[False, True]).iloc[0]
    dis_cms = float(main_reach["DIS_AV_CMS"])
    inflow_bcm_yr = dis_cms * 31_557_600.0 / 1e9

    # Determine upstream direction along the main reach line
    geom = main_reach.geometry
    if geom.geom_type == "MultiLineString":
        geom = max(geom.geoms, key=lambda g: g.length)
    coords = list(geom.coords)
    # In HydroRIVERS, line direction is upstream->downstream or check y-coord (upstream is north/higher y)
    p0 = np.array(coords[0][:2], dtype=float)
    p1 = np.array(coords[-1][:2], dtype=float)
    vec = p0 - p1 if p0[1] >= p1[1] else p1 - p0
    norm = np.linalg.norm(vec)
    unit_up = (float(vec[0] / norm), float(vec[1] / norm)) if norm > 0 else (0.0, 1.0)
    return unit_up, inflow_bcm_yr


def locate_pour_point_and_dam_mask(
    dem: np.ndarray,
    transform: rasterio.Affine,
    unit_up: tuple[float, float],
) -> tuple[int, int, float, np.ndarray, int, int]:
    """
    Snap pour point to local riverbed minimum near (28.496 N, 95.100 E),
    build a narrow perpendicular canyon dam barrier + downstream exclusion zone
    so flood-fill expands strictly upstream.
    """
    t = Transformer.from_crs(sc.CRS_WGS84, sc.CRS_SIANG, always_xy=True)
    px, py = t.transform(sc.DAM_POUR_LON, sc.DAM_POUR_LAT)
    col0, row0 = ~transform * (px, py)
    r0, c0 = int(round(row0)), int(round(col0))

    # Search 1,500 m (50 px) window around nominal pour point for riverbed thalweg minimum
    rad = 40
    r_min, r_max = max(0, r0 - rad), min(dem.shape[0], r0 + rad + 1)
    c_min, c_max = max(0, c0 - rad), min(dem.shape[1], c0 + rad + 1)
    sub = dem[r_min:r_max, c_min:c_max]
    rel_r, rel_c = np.unravel_index(np.nanargmin(sub), sub.shape)
    pour_r = r_min + int(rel_r)
    pour_c = c_min + int(rel_c)
    z0 = float(dem[pour_r, pour_c])

    # Compute pixel center coordinates in EPSG:32646
    pour_x, pour_y = transform * (pour_c + 0.5, pour_r + 0.5)
    rows_idx, cols_idx = np.indices(dem.shape)
    xs = transform.c + (cols_idx + 0.5) * transform.a
    ys = transform.f + (rows_idx + 0.5) * transform.e

    ux, uy = unit_up
    nx, ny = -uy, ux  # perpendicular across canyon
    dx = xs - pour_x
    dy = ys - pour_y
    along = dx * ux + dy * uy       # + upstream, - downstream
    across = np.abs(dx * nx + dy * ny)

    # Dam barrier across gorge (+/- 4 km perpendicular, along in [-1500 m, +30 m])
    # Prevents flood-fill from spilling downstream past the dam axis
    blocked = (across <= 4000.0) & (along >= -1500.0) & (along <= 30.0)

    # Pick upstream seed 120 m upstream of the dam line in the lowest riverbed cell
    seed_mask = (across <= 500.0) & (along > 60.0) & (along <= 240.0) & np.isfinite(dem)
    if np.any(seed_mask):
        cand_vals = np.where(seed_mask, dem, np.inf)
        seed_r, seed_c = np.unravel_index(np.argmin(cand_vals), dem.shape)
    else:
        seed_r, seed_c = max(0, pour_r - 3), pour_c
    return pour_r, pour_c, z0, blocked, int(seed_r), int(seed_c)


def compute_connected_impoundment(
    dem: np.ndarray,
    blocked: np.ndarray,
    seed_r: int,
    seed_c: int,
    frl_elev: float,
    cell_area_m2: float = 900.0,
) -> tuple[np.ndarray, float, float]:
    """Return boolean mask of hydrologically connected flooded cells, area (ha), and volume (BCM)."""
    floodable = np.isfinite(dem) & (~blocked) & (dem <= frl_elev)
    floodable[seed_r, seed_c] = True
    # 4-connectivity avoids leaking across diagonal saddle cells
    labeled, _ = label(floodable)
    seed_label = labeled[seed_r, seed_c]
    if seed_label == 0:
        return np.zeros_like(floodable, dtype=bool), 0.0, 0.0
    comp = labeled == seed_label
    depths = np.maximum(0.0, frl_elev - dem[comp])
    area_ha = float(np.sum(comp) * cell_area_m2 / 10_000.0)
    vol_bcm = float(np.sum(depths) * cell_area_m2 / 1e9)
    return comp, area_ha, vol_bcm


def mask_to_gdf(mask: np.ndarray, transform: rasterio.Affine, label_str: str, frl_m: float) -> gpd.GeoDataFrame:
    geoms = [
        shape(geom)
        for geom, val in shapes(mask.astype(np.uint8), mask=mask, transform=transform)
        if val == 1
    ]
    merged = unary_union(geoms)
    return gpd.GeoDataFrame(
        [{"scenario": label_str, "frl_m_asl": frl_m, "geometry": merged}],
        crs=sc.CRS_SIANG,
    )


def brune_trap_efficiency(c_over_i: float) -> float:
    """Gill (1979) analytical fit to Brune (1953) median trap efficiency curve."""
    if c_over_i <= 0:
        return 0.0
    return float(c_over_i / (0.012 + 1.02 * c_over_i))


def simulate_brune_decay(
    init_total_bcm: float,
    init_active_bcm: float,
    inflow_bcm_yr: float,
    sed_loads_mt_yr: tuple[float, ...] = (210.0, 230.0, 250.0),
    bulk_density_t_m3: float = 1.2,
    years: int = 50,
) -> pd.DataFrame:
    """
    Simulate 50-year storage decay via annual Brune's Curve trap efficiency updates.
    Reports both total storage decay and proportional active-cushion decay (noting
    delta/live-zone deposition risk in Himalayan gorges).
    """
    rows = []
    active_frac = init_active_bcm / init_total_bcm if init_total_bcm > 0 else 0.0
    for load_mt in sed_loads_mt_yr:
        sed_vol_bcm_yr = (load_mt * 1e6 / bulk_density_t_m3) / 1e9  # Mt -> m3 -> BCM
        cap = init_total_bcm
        cum_loss = 0.0
        for yr in range(0, years + 1):
            ci = cap / inflow_bcm_yr if inflow_bcm_yr > 0 else 0.0
            te = brune_trap_efficiency(ci)
            active_est = cap * active_frac
            rows.append({
                "sediment_load_mt_yr": load_mt,
                "year": yr,
                "remaining_total_bcm": round(cap, 4),
                "remaining_active_top20m_bcm": round(active_est, 4),
                "cumulative_sed_loss_bcm": round(cum_loss, 4),
                "pct_storage_lost": round(100.0 * cum_loss / init_total_bcm, 2) if init_total_bcm > 0 else 0.0,
                "c_over_i_ratio": round(ci, 5),
                "trap_efficiency_pct": round(100.0 * te, 2),
            })
            if yr < years:
                trapped = min(cap, sed_vol_bcm_yr * te)
                cap = max(0.0, cap - trapped)
                cum_loss += trapped
    return pd.DataFrame(rows)


def main() -> None:
    sc.ensure_output_dirs()
    cop_src = sc.find_cop30_upper_siang()
    cop_utm_path = sc.DATA_FETCHED / "cop30_upper_siang_32646.tif"
    reproject_dem_to_utm46n(cop_src, cop_utm_path, TARGET_RES_M)

    with rasterio.open(cop_utm_path) as src:
        cop_dem = src.read(1).astype(np.float32)
        ref_profile = src.profile.copy()
        transform = src.transform

    # Check optional AW3D30 & GEDTM30
    aw3d_src = find_optional_dem(("aw3d", "alos"))
    gedtm_src = find_optional_dem(("gedtm", "dtm"))

    dem_dict: dict[str, np.ndarray] = {"COP30": cop_dem}
    dem_validation = {
        "aw3d30_present": False,
        "gedtm30_present": False,
        "cop30_vs_aw3d30_rmse_m": None,
        "cop30_vs_aw3d30_mae_m": None,
        "canopy_bias_cop30_minus_gedtm30_mean_m": None,
        "canopy_bias_valley_floor_p90_m": None,
    }

    if aw3d_src is not None:
        aw3d_dem = align_raster_to_ref(aw3d_src, ref_profile)
        valid = np.isfinite(cop_dem) & np.isfinite(aw3d_dem)
        if np.sum(valid) > 1000:
            dem_dict["AW3D30"] = aw3d_dem
            dem_validation["aw3d30_present"] = True
            diff = cop_dem[valid] - aw3d_dem[valid]
            dem_validation["cop30_vs_aw3d30_rmse_m"] = round(float(np.sqrt(np.mean(diff ** 2))), 3)
            dem_validation["cop30_vs_aw3d30_mae_m"] = round(float(np.mean(np.abs(diff))), 3)
        else:
            print(f"[MOD1] AW3D30 ({aw3d_src.name}) has 0/insufficient corridor overlap; skipping AW3D30 comparison.", flush=True)

    if gedtm_src is not None:
        gedtm_dem = align_raster_to_ref(gedtm_src, ref_profile)
        if np.sum(np.isfinite(cop_dem) & np.isfinite(gedtm_dem)) > 1000:
            dem_dict["GEDTM30"] = gedtm_dem
            dem_validation["gedtm30_present"] = True

    unit_up, inflow_bcm_yr = get_siang_river_az_and_inflow()
    pour_r, pour_c, z0, blocked, seed_r, seed_c = locate_pour_point_and_dam_mask(
        cop_dem, transform, unit_up
    )
    print(f"[MOD1] Pour point snapped: row={pour_r}, col={pour_c}, riverbed Z0={z0:.2f} m a.s.l.")
    print(f"[MOD1] Siang mean annual inflow (HydroRIVERS DIS_AV_CMS): {inflow_bcm_yr:.2f} BCM/yr")

    if dem_validation["gedtm30_present"]:
        # Compute canopy bias along valley floor (within 350 m above riverbed)
        valley_mask = np.isfinite(cop_dem) & np.isfinite(dem_dict["GEDTM30"]) & (cop_dem <= z0 + 350.0)
        if np.any(valley_mask):
            canopy = cop_dem[valley_mask] - dem_dict["GEDTM30"][valley_mask]
            dem_validation["canopy_bias_cop30_minus_gedtm30_mean_m"] = float(np.mean(canopy))
            dem_validation["canopy_bias_valley_floor_p90_m"] = float(np.percentile(canopy, 90))

    # Build E-A-V curve across available DEMs + COP30 +/-5m vertical sensitivity bounds
    eav_rows = []
    for dem_name, arr in dem_dict.items():
        # Re-check local Z0 for this DEM at pour_r/pour_c window
        patch = arr[max(0, pour_r - 5):pour_r + 6, max(0, pour_c - 5):pour_c + 6]
        if not np.any(np.isfinite(patch)):
            print(f"[MOD1] {dem_name} lacks coverage at dam pour point; excluding from E-A-V.", flush=True)
            continue
        local_z0 = float(np.nanmin(patch))
        prev_vol = {}
        for h in DAM_HEIGHTS_STEP:
            frl = local_z0 + h
            mask, area_ha, vol_bcm = compute_connected_impoundment(
                arr, blocked, seed_r, seed_c, frl, TARGET_RES_M * TARGET_RES_M
            )
            prev_vol[h] = vol_bcm
            active_20m = vol_bcm - prev_vol.get(h - 20, 0.0) if h >= 20 else vol_bcm
            eav_rows.append({
                "dem_source": dem_name,
                "sensitivity": "baseline",
                "dam_height_m": h,
                "riverbed_z0_m": round(local_z0, 2),
                "frl_m_asl": round(frl, 2),
                "surface_area_ha": round(area_ha, 2),
                "surface_area_km2": round(area_ha / 100.0, 3),
                "total_volume_bcm": round(vol_bcm, 4),
                "active_top20m_bcm": round(active_20m, 4),
                "dead_below_top20m_bcm": round(vol_bcm - active_20m, 4),
            })

            # Save key FRL polygons for COP30 baseline
            if dem_name == "COP30" and h in (280, 300):
                gdf_poly = mask_to_gdf(mask, transform, f"MegaDam_{h}m", frl)
                out_gpkg = sc.OUTPUTS / f"frl_{h}m_32646.gpkg"
                gdf_poly.to_file(out_gpkg, driver="GPKG")
                print(f"[MOD1] Saved {out_gpkg.name}: area={area_ha:.1f} ha ({area_ha/100:.2f} km2), vol={vol_bcm:.3f} BCM")

    # Add +/- 5 m vertical sensitivity bounds on COP30 when AW3D30/GEDTM30 absent (or always as COP30 uncertainty)
    sens_gdfs = []
    for sens_label, delta_h in (("COP30_minus5m", -5.0), ("COP30_plus5m", 5.0)):
        prev_vol = {}
        for h in DAM_HEIGHTS_STEP:
            frl = z0 + h + delta_h
            mask, area_ha, vol_bcm = compute_connected_impoundment(
                cop_dem, blocked, seed_r, seed_c, frl, TARGET_RES_M * TARGET_RES_M
            )
            prev_vol[h] = vol_bcm
            active_20m = vol_bcm - prev_vol.get(h - 20, 0.0) if h >= 20 else vol_bcm
            eav_rows.append({
                "dem_source": "COP30",
                "sensitivity": sens_label,
                "dam_height_m": h,
                "riverbed_z0_m": round(z0, 2),
                "frl_m_asl": round(frl, 2),
                "surface_area_ha": round(area_ha, 2),
                "surface_area_km2": round(area_ha / 100.0, 3),
                "total_volume_bcm": round(vol_bcm, 4),
                "active_top20m_bcm": round(active_20m, 4),
                "dead_below_top20m_bcm": round(vol_bcm - active_20m, 4),
            })
            if h in (280, 300):
                sens_gdfs.append(mask_to_gdf(mask, transform, f"MegaDam_{h}m_{sens_label}", frl))

    if sens_gdfs:
        pd.concat(sens_gdfs, ignore_index=True).to_file(
            sc.OUTPUTS / "frl_sensitivity_polygons.gpkg", driver="GPKG"
        )

    eav_df = pd.DataFrame(eav_rows)
    eav_df.to_csv(sc.TABLES_DIR / "mod1_eav_curve.csv", index=False)

    # 50-year Brune's Curve for 280 m and 300 m FRL (COP30 baseline)
    brune_frames = []
    for h in (280, 300):
        row_b = eav_df[
            (eav_df["dem_source"] == "COP30")
            & (eav_df["sensitivity"] == "baseline")
            & (eav_df["dam_height_m"] == h)
        ].iloc[0]
        sim_df = simulate_brune_decay(
            init_total_bcm=float(row_b["total_volume_bcm"]),
            init_active_bcm=float(row_b["active_top20m_bcm"]),
            inflow_bcm_yr=inflow_bcm_yr,
        )
        sim_df.insert(0, "dam_height_m", h)
        brune_frames.append(sim_df)

    brune_df = pd.concat(brune_frames, ignore_index=True)
    brune_df.to_csv(sc.TABLES_DIR / "mod1_brune_sedimentation.csv", index=False)

    # Save summary JSON for Module 5 tables & charts
    summary = {
        "pour_point_lon": sc.DAM_POUR_LON,
        "pour_point_lat": sc.DAM_POUR_LAT,
        "riverbed_z0_m": round(z0, 2),
        "inflow_bcm_yr": round(inflow_bcm_yr, 2),
        "dem_validation": dem_validation,
        "cop30_280m": eav_df[(eav_df["dem_source"] == "COP30") & (eav_df["sensitivity"] == "baseline") & (eav_df["dam_height_m"] == 280)].iloc[0].to_dict(),
        "cop30_300m": eav_df[(eav_df["dem_source"] == "COP30") & (eav_df["sensitivity"] == "baseline") & (eav_df["dam_height_m"] == 300)].iloc[0].to_dict(),
    }
    (sc.TABLES_DIR / "mod1_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print("[DONE] Module 1 complete.")


if __name__ == "__main__":
    main()
