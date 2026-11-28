"""
Module 2: Mega-Dam (280 m & 300 m FRL) vs. Modular RoR Cascade (15-30 m head) Exposure Audit.
Intersects both scenarios against Overture Maps 2026, WorldPop 2026 (native EPSG:4326 float64 sum),
SOI Village Boundaries (vb_soi_ar.shp), ESA WorldCover 2021, and optional GEE layers.
Normalizes key losses per 1,000 MW of installed capacity (11,000 MW baseline).
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from rasterio.features import rasterize, shapes
from rasterio.mask import mask as rio_mask
from rasterio.warp import Resampling, calculate_default_transform, reproject
from scipy.ndimage import distance_transform_edt, label
from shapely.geometry import shape
from shapely.ops import unary_union

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sump_common as sc


def build_ror_cascade_polygons(dem_utm_path: Path) -> gpd.GeoDataFrame:
    """
    Derive Scenario B (Modular Cascade, 15-30 m head) confined to the incised Siang gorge
    between the candidate dam site (28.496 N) and Gelling (29.170 N) using identical COP30 rules.
    """
    with rasterio.open(dem_utm_path) as src:
        dem = src.read(1).astype(np.float32)
        transform = src.transform
        shape_hw = (src.height, src.width)

    gdb = sc.find_hydrorivers_gdb()
    bbox_corridor = (94.65, sc.DAM_POUR_LAT, 95.35, sc.GELLING_LAT)
    rivers = gpd.read_file(gdb, bbox=bbox_corridor)
    # Mainstem & major tributaries inside incised gorge (DIS_AV_CMS >= 30 m3/s)
    rivers = rivers[rivers["DIS_AV_CMS"] >= 30.0].to_crs(sc.CRS_SIANG)
    if len(rivers) == 0:
        rivers = gpd.read_file(gdb, bbox=bbox_corridor).to_crs(sc.CRS_SIANG)

    river_mask = rasterize(
        [(geom, 1) for geom in rivers.geometry if geom is not None],
        out_shape=shape_hw,
        transform=transform,
        fill=0,
        dtype=np.uint8,
        all_touched=True,
    ).astype(bool)

    # Distance to nearest mainstem river cell & nearest river cell elevation
    dist_px, indices = distance_transform_edt(~river_mask, return_indices=True)
    dist_m = dist_px * 30.0
    nearest_river_elev = dem[indices[0], indices[1]]

    gdfs = []
    for head_label, head_m in (("RoR_Cascade_15m", 15.0), ("RoR_Cascade_22.5m", 22.5), ("RoR_Cascade_30m", 30.0)):
        cand = (
            np.isfinite(dem)
            & np.isfinite(nearest_river_elev)
            & (dist_m <= 450.0)
            & (dem <= nearest_river_elev + head_m)
        ) | river_mask
        # Keep components touching the river network
        labeled, _ = label(cand)
        river_labels = np.unique(labeled[river_mask])
        river_labels = river_labels[river_labels > 0]
        final_mask = np.isin(labeled, river_labels)

        geoms = [
            shape(g)
            for g, v in shapes(final_mask.astype(np.uint8), mask=final_mask, transform=transform)
            if v == 1
        ]
        merged = unary_union(geoms) if geoms else None
        gdfs.append(
            gpd.GeoDataFrame(
                [{"scenario": head_label, "head_m": head_m, "geometry": merged}],
                crs=sc.CRS_SIANG,
            )
        )
    out = pd.concat(gdfs, ignore_index=True)
    out.to_file(sc.OUTPUTS / "frl_ror_cascade_32646.gpkg", driver="GPKG")
    return out


def sum_worldpop_native_4326(worldpop_path: Path, poly_utm: gpd.GeoDataFrame) -> float:
    """
    CRITICAL RULE: Never reproject WorldPop 2026 (EPSG:4326).
    Reproject polygon to EPSG:4326, mask NoData (-99999), and sum in float64.
    """
    poly_4326 = poly_utm.to_crs(sc.CRS_WGS84)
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
        total = float(np.sum(arr[valid], dtype=np.float64))
        # Fallback check: if narrow gorge polygon misses all pixel centers, check all_touched=True note
        return total


def tabulate_worldcover_ha(wc_path: Path, poly_utm: gpd.GeoDataFrame) -> dict[str, float]:
    """Reproject polygon to WorldCover CRS, clip, and compute hectares per class in EPSG:32646."""
    res_out = {
        "cropland_ha": 0.0,
        "forest_ha": 0.0,
        "shrub_grass_ha": 0.0,
        "builtup_ha": 0.0,
        "water_wetland_ha": 0.0,
        "bare_snow_ha": 0.0,
    }
    if poly_utm is None or len(poly_utm) == 0:
        return res_out

    with rasterio.open(wc_path) as src:
        poly_wc = poly_utm.to_crs(src.crs)
        geoms = [g for g in poly_wc.geometry if g is not None and not g.is_empty]
        if not geoms:
            return res_out
        try:
            arr_masked, out_trans = rio_mask(src, geoms, crop=True, filled=True, nodata=0)
        except ValueError:
            return res_out
        arr = arr_masked[0]
        # Reproject clipped categorical grid to EPSG:32646 10m for exact metric hectares
        dst_trans, dst_w, dst_h = calculate_default_transform(
            src.crs, sc.CRS_SIANG, arr.shape[1], arr.shape[0],
            *rasterio.transform.array_bounds(arr.shape[0], arr.shape[1], out_trans),
            resolution=(10.0, 10.0),
        )
        utm_arr = np.zeros((dst_h, dst_w), dtype=np.uint8)
        reproject(
            source=arr,
            destination=utm_arr,
            src_transform=out_trans,
            src_crs=src.crs,
            src_nodata=0,
            dst_transform=dst_trans,
            dst_crs=sc.CRS_SIANG,
            dst_nodata=0,
            resampling=Resampling.nearest,
        )
    px_ha = (10.0 * 10.0) / 10_000.0
    res_out["forest_ha"] = float(np.sum(utm_arr == 10) * px_ha)
    res_out["shrub_grass_ha"] = float(np.sum(np.isin(utm_arr, [20, 30])) * px_ha)
    res_out["cropland_ha"] = float(np.sum(utm_arr == 40) * px_ha)
    res_out["builtup_ha"] = float(np.sum(utm_arr == 50) * px_ha)
    res_out["bare_snow_ha"] = float(np.sum(np.isin(utm_arr, [60, 70, 100])) * px_ha)
    res_out["water_wetland_ha"] = float(np.sum(np.isin(utm_arr, [80, 90, 95])) * px_ha)
    return res_out


def main() -> None:
    sc.ensure_output_dirs()
    dem_utm = sc.DATA_FETCHED / "cop30_upper_siang_32646.tif"
    if not dem_utm.exists():
        raise FileNotFoundError("Run mod1_dem_volume_brune.py first to generate cop30_upper_siang_32646.tif")

    # Load Scenario A polygons (Mega-Dam 280m, 300m, plus +/-5m sensitivity)
    frl_280 = gpd.read_file(sc.OUTPUTS / "frl_280m_32646.gpkg")
    frl_300 = gpd.read_file(sc.OUTPUTS / "frl_300m_32646.gpkg")
    frl_sens = gpd.read_file(sc.OUTPUTS / "frl_sensitivity_polygons.gpkg")

    # Build Scenario B polygons (Modular RoR Cascade)
    ror_gdfs = build_ror_cascade_polygons(dem_utm)

    scenarios: list[tuple[str, str, gpd.GeoDataFrame]] = [
        ("Mega-Dam 280 m (COP30)", "Mega-Dam", frl_280),
        ("Mega-Dam 300 m (COP30)", "Mega-Dam", frl_300),
        ("Mega-Dam 280 m (-5 m sens.)", "Sensitivity", frl_sens[frl_sens["scenario"] == "MegaDam_280m_COP30_minus5m"]),
        ("Mega-Dam 280 m (+5 m sens.)", "Sensitivity", frl_sens[frl_sens["scenario"] == "MegaDam_280m_COP30_plus5m"]),
        ("Mega-Dam 300 m (-5 m sens.)", "Sensitivity", frl_sens[frl_sens["scenario"] == "MegaDam_300m_COP30_minus5m"]),
        ("Mega-Dam 300 m (+5 m sens.)", "Sensitivity", frl_sens[frl_sens["scenario"] == "MegaDam_300m_COP30_plus5m"]),
        ("Modular RoR 15 m", "Modular RoR", ror_gdfs[ror_gdfs["scenario"] == "RoR_Cascade_15m"]),
        ("Modular RoR 22.5 m (mid)", "Modular RoR", ror_gdfs[ror_gdfs["scenario"] == "RoR_Cascade_22.5m"]),
        ("Modular RoR 30 m", "Modular RoR", ror_gdfs[ror_gdfs["scenario"] == "RoR_Cascade_30m"]),
    ]

    # Load exposure layers
    worldpop_path = sc.find_worldpop_2026()
    wc_path = sc.find_first(["*worldcover*upper_siang*.tif", "*worldcover*.tif"])
    overture_bld_path = sc.find_first(["overture_buildings_upper_siang.gpkg"])
    overture_rds_path = sc.find_first(["overture_roads_upper_siang.gpkg"])
    google_bld_path = sc.find_open_buildings()
    dedup_bld_path = sc.find_deduplicated_buildings()
    viirs_path = sc.find_viirs_ntl()
    dw_path = sc.find_dynamic_world()

    vb_gdf = gpd.read_file(sc.find_vb_shapefile()).to_crs(sc.CRS_SIANG)
    vb_gdf["village_area_m2"] = vb_gdf.geometry.area
    us_dist_geom = unary_union(vb_gdf[vb_gdf["district"].str.strip().str.lower() == "upper siang"].geometry)

    # Pre-compute Upper Siang total VIIRS radiance if VIIRS NTL raster is available
    us_viirs_total = None
    if viirs_path is not None and us_dist_geom is not None and not us_dist_geom.is_empty:
        with rasterio.open(viirs_path) as vsrc:
            us_gdf_v = gpd.GeoDataFrame(geometry=[us_dist_geom], crs=sc.CRS_SIANG).to_crs(vsrc.crs)
            try:
                varr, _ = rio_mask(vsrc, list(us_gdf_v.geometry), crop=True, filled=False)
                vdata = varr[0].astype(np.float64)
                vmask = (~np.ma.getmaskarray(varr[0])) & np.isfinite(vdata) & (vdata > 0)
                us_viirs_total = float(np.sum(vdata[vmask]))
            except ValueError:
                us_viirs_total = None

    google_bld = None
    if google_bld_path is not None:
        google_bld = (
            gpd.read_parquet(google_bld_path) if google_bld_path.suffix.lower() == ".parquet"
            else gpd.read_file(google_bld_path)
        ).to_crs(sc.CRS_SIANG)

    dedup_bld = None
    if dedup_bld_path is not None:
        dedup_bld = gpd.read_file(dedup_bld_path).to_crs(sc.CRS_SIANG)
        dedup_bld["bld_area_m2"] = dedup_bld.geometry.area

    overture_bld = gpd.read_file(overture_bld_path).to_crs(sc.CRS_SIANG) if overture_bld_path else None
    if overture_bld is not None:
        overture_bld["bld_area_m2"] = overture_bld.geometry.area
    overture_rds = gpd.read_file(overture_rds_path).to_crs(sc.CRS_SIANG) if overture_rds_path else None

    rivers_corridor = gpd.read_file(
        sc.find_hydrorivers_gdb(),
        bbox=(94.55, 28.40, 95.45, 29.22),
    ).to_crs(sc.CRS_SIANG)

    gw_scale = sc.SUMP_MW / 1000.0  # 11.0 (per 1,000 MW)

    rows = []
    village_records = []

    for scen_name, group_name, poly_gdf in scenarios:
        poly_gdf = poly_gdf.copy()
        geoms_valid = [g for g in poly_gdf.geometry if g is not None and not g.is_empty]
        if not geoms_valid:
            continue
        poly_union = unary_union(geoms_valid)
        area_ha = float(poly_union.area / 10_000.0) if poly_union else 0.0

        # 1. WorldPop 2026 (EPSG:4326 native)
        pop_wp = sum_worldpop_native_4326(worldpop_path, poly_gdf) if worldpop_path else np.nan

        # 2. SOI Village Census intersection
        vil_inter = gpd.overlay(vb_gdf, gpd.GeoDataFrame(geometry=[poly_union], crs=sc.CRS_SIANG), how="intersection")
        vil_count = int(vil_inter["village"].nunique()) if len(vil_inter) > 0 else 0
        if len(vil_inter) > 0:
            vil_inter["frac"] = (vil_inter.geometry.area / vil_inter["village_area_m2"]).clip(upper=1.0)
            vil_inter["pop_weighted"] = pd.to_numeric(vil_inter["total_popu"], errors="coerce").fillna(0) * vil_inter["frac"]
            pop_soi_weighted = float(vil_inter["pop_weighted"].sum())
            if scen_name in ("Mega-Dam 280 m (COP30)", "Mega-Dam 300 m (COP30)", "Modular RoR 22.5 m (mid)"):
                for _, vr in vil_inter.iterrows():
                    village_records.append({
                        "scenario": scen_name,
                        "district": vr.get("district", ""),
                        "subdistrict": vr.get("subdistric", ""),
                        "village": vr.get("village", ""),
                        "census_pop_total": float(pd.to_numeric(vr.get("total_popu", 0), errors="coerce") or 0),
                        "submerged_area_ha": round(float(vr.geometry.area / 10_000.0), 2),
                        "pct_village_submerged": round(float(vr["frac"] * 100.0), 2),
                        "pop_area_weighted": round(float(vr["pop_weighted"]), 1),
                    })
        else:
            pop_soi_weighted = 0.0

        # 3. Overture Maps 2026 Buildings
        if overture_bld is not None and len(overture_bld) > 0:
            idx_hits = list(overture_bld.sindex.intersection(poly_union.bounds))
            cand_bld = overture_bld.iloc[idx_hits]
            hit_bld = cand_bld[cand_bld.geometry.intersects(poly_union)]
            bld_count = int(len(hit_bld))
            bld_area_ha = float(hit_bld["bld_area_m2"].sum() / 10_000.0)
        else:
            bld_count, bld_area_ha = np.nan, np.nan

        # 4. Overture Roads & Bridge/Crossing Nodes
        if overture_rds is not None and len(overture_rds) > 0:
            idx_r = list(overture_rds.sindex.intersection(poly_union.bounds))
            cand_rds = overture_rds.iloc[idx_r]
            clipped_rds = gpd.clip(cand_rds, poly_union)
            roads_km = float(clipped_rds.geometry.length.sum() / 1000.0) if len(clipped_rds) > 0 else 0.0
            # Bridge/crossing nodes: Overture road segments crossing HydroRIVERS inside FRL
            if len(clipped_rds) > 0 and len(rivers_corridor) > 0:
                crossings = gpd.sjoin(clipped_rds[["geometry"]], rivers_corridor[["HYRIV_ID", "geometry"]], predicate="intersects")
                bridge_nodes = int(crossings.index.nunique())
            else:
                bridge_nodes = 0
        else:
            roads_km, bridge_nodes = np.nan, np.nan

        # 5. ESA WorldCover 2021
        wc_stats = tabulate_worldcover_ha(wc_path, poly_gdf) if wc_path else {
            k: np.nan for k in ("cropland_ha", "forest_ha", "shrub_grass_ha", "builtup_ha", "water_wetland_ha", "bare_snow_ha")
        }

        # 6. Google Open Buildings v3 + Deduplicated Unique Footprints (Google + non-overlapping Overture/OSM)
        if google_bld is not None and len(google_bld) > 0:
            g_hits = list(google_bld.sindex.intersection(poly_union.bounds))
            g_cnt: object = int(google_bld.iloc[g_hits].geometry.intersects(poly_union).sum())
        else:
            g_cnt = "N/A (Not Present)"

        if dedup_bld is not None and len(dedup_bld) > 0:
            d_hits = list(dedup_bld.sindex.intersection(poly_union.bounds))
            d_cand = dedup_bld.iloc[d_hits]
            d_hit = d_cand[d_cand.geometry.intersects(poly_union)]
            dedup_cnt: object = int(len(d_hit))
            dedup_area_ha: object = round(float(d_hit["bld_area_m2"].sum() / 10_000.0), 3)
            dedup_per_gw: object = round(float(len(d_hit)) / gw_scale, 1)
        else:
            dedup_cnt, dedup_area_ha, dedup_per_gw = "N/A (Not Present)", "N/A (Not Present)", "N/A (Not Present)"

        # 7. Optional Dynamic World 2025-2026 (class 4 = crops)
        if dw_path is not None:
            try:
                with rasterio.open(dw_path) as dsrc:
                    p_dw = poly_gdf.to_crs(dsrc.crs)
                    d_arr, d_trans = rio_mask(dsrc, [g for g in p_dw.geometry if g is not None], crop=True, filled=True, nodata=255)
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
                    dw_crop_ha: object = round(float(np.sum(d_utm == 4) * 900.0 / 10_000.0), 2)
            except ValueError:
                dw_crop_ha = "N/A (Not Present)"
        else:
            dw_crop_ha = "N/A (Not Present)"

        # 8. Optional VIIRS NTL 2025-2026 Radiance Share
        if viirs_path is not None and us_viirs_total and us_viirs_total > 0:
            with rasterio.open(viirs_path) as vsrc:
                p_v = poly_gdf.to_crs(vsrc.crs)
                try:
                    va, _ = rio_mask(vsrc, [g for g in p_v.geometry if g is not None and not g.is_empty], crop=True, filled=False)
                    vd = va[0].astype(np.float64)
                    vm = (~np.ma.getmaskarray(va[0])) & np.isfinite(vd) & (vd > 0)
                    viirs_pct: object = round(100.0 * float(np.sum(vd[vm])) / us_viirs_total, 2)
                except ValueError:
                    viirs_pct = "N/A (Not Present)"
        else:
            viirs_pct = "N/A (Not Present)"

        row = {
            "scenario": scen_name,
            "group": group_name,
            "submerged_area_ha": round(area_ha, 2),
            "worldpop_2026_pop": round(pop_wp, 1) if np.isfinite(pop_wp) else "N/A (Not Present)",
            "soi_villages_affected": vil_count,
            "soi_pop_area_weighted": round(pop_soi_weighted, 1),
            "overture_buildings_count": bld_count,
            "overture_building_area_ha": round(bld_area_ha, 3) if np.isfinite(bld_area_ha) else np.nan,
            "google_open_buildings_count": g_cnt,
            "deduplicated_buildings_count": dedup_cnt,
            "deduplicated_building_area_ha": dedup_area_ha,
            "deduplicated_buildings_per_1000mw": dedup_per_gw,
            "worldcover_cropland_ha": round(wc_stats["cropland_ha"], 2),
            "worldcover_forest_ha": round(wc_stats["forest_ha"], 2),
            "worldcover_shrub_grass_ha": round(wc_stats["shrub_grass_ha"], 2),
            "worldcover_builtup_ha": round(wc_stats["builtup_ha"], 2),
            "dynamic_world_cropland_ha": dw_crop_ha,
            "overture_roads_severed_km": round(roads_km, 2) if np.isfinite(roads_km) else np.nan,
            "bridge_crossing_nodes": bridge_nodes,
            "viirs_ntl_share_pct": viirs_pct,
            # Per 1,000 MW normalized metrics
            "pop_per_1000mw": round(pop_wp / gw_scale, 1) if np.isfinite(pop_wp) else "N/A (Not Present)",
            "soi_pop_per_1000mw": round(pop_soi_weighted / gw_scale, 1),
            "buildings_per_1000mw": round(bld_count / gw_scale, 1) if not pd.isna(bld_count) else np.nan,
            "cropland_ha_per_1000mw": round(wc_stats["cropland_ha"] / gw_scale, 2) if np.isfinite(wc_stats["cropland_ha"]) else np.nan,
            "roads_km_per_1000mw": round(roads_km / gw_scale, 2) if np.isfinite(roads_km) else np.nan,
        }
        rows.append(row)
        wp_str = f"{pop_wp:.0f}" if np.isfinite(pop_wp) else "Pending GEE WorldPop"
        print(
            f"[MOD2] {scen_name}: area={area_ha:.1f} ha | WorldPop={wp_str} | SOI_Pop={pop_soi_weighted:.0f} | "
            f"Villages={vil_count} | Bldgs={bld_count} | Cropland={wc_stats['cropland_ha']:.1f} ha | Roads={roads_km:.1f} km"
        )

    out_df = pd.DataFrame(rows)
    out_df.to_csv(sc.TABLES_DIR / "mega_vs_modular_exposure.csv", index=False)
    if village_records:
        pd.DataFrame(village_records).sort_values(["scenario", "submerged_area_ha"], ascending=[True, False]).to_csv(
            sc.TABLES_DIR / "mod2_affected_villages.csv", index=False
        )
    print("[DONE] Module 2 complete.")


if __name__ == "__main__":
    main()
