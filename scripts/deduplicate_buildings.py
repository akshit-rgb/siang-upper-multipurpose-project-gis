"""
Spatial Deduplication of Building Footprints in the Impacted Siang Corridor:
Merges Google Open Buildings (opengeos, confidence >= 0.75) as the primary footprint dataset
with Overture Maps 2026 (which includes OpenStreetMap / Microsoft / community footprints),
removing any overlapping Overture/OSM footprints to eliminate double-counting.
Outputs:
- data_active/buildings_and_infra/deduplicated_buildings_siang_corridor.gpkg
- outputs/tables/building_deduplication_summary.json
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sump_common as sc


def main() -> None:
    sc.ensure_output_dirs()
    gg_path = sc.find_open_buildings()
    ov_path = sc.find_first(["overture_buildings_upper_siang.gpkg"], [sc.BUILDINGS_DIR, sc.DATA_ACTIVE])
    if gg_path is None:
        raise FileNotFoundError("Google Open Buildings layer (opengeos_buildings_siang_corridor.gpkg) not found.")

    print(f"[DEDUP] Loading Google Open Buildings: {gg_path.name}", flush=True)
    gg = gpd.read_file(gg_path).to_crs(sc.CRS_SIANG)
    gg = gg[gg.geometry.notna() & (~gg.geometry.is_empty)].copy()
    gg["source_layer"] = "Google_OpenBuildings_v3"
    gg["footprint_area_m2"] = gg.geometry.area
    n_gg = len(gg)

    if ov_path is None:
        out_path = sc.BUILDINGS_DIR / "deduplicated_buildings_siang_corridor.gpkg"
        gg[["source_layer", "footprint_area_m2", "geometry"]].to_file(out_path, driver="GPKG")
        print(f"[DEDUP] Overture not present; saved {n_gg} Google footprints.", flush=True)
        return

    print(f"[DEDUP] Loading Overture/OSM 2026 Buildings: {ov_path.name}", flush=True)
    ov = gpd.read_file(ov_path).to_crs(sc.CRS_SIANG)
    ov = ov[ov.geometry.notna() & (~ov.geometry.is_empty)].copy()
    ov["source_layer"] = "Overture_2026_OSM"
    ov["footprint_area_m2"] = ov.geometry.area
    n_ov = len(ov)

    # Spatial join to identify any Overture/OSM footprint that overlaps a Google footprint
    # Rule: remove Overture footprint if it intersects a Google footprint with overlap >= 10%
    # of min(area_ov, area_gg) OR if its centroid falls inside a Google footprint.
    print("[DEDUP] Running spatial overlap test (EPSG:32646)...", flush=True)
    ov_idx = ov.reset_index(drop=True)
    gg_idx = gg.reset_index(drop=True)
    pairs = gpd.sjoin(
        ov_idx[["footprint_area_m2", "geometry"]],
        gg_idx[["footprint_area_m2", "geometry"]],
        how="inner",
        predicate="intersects",
        lsuffix="ov",
        rsuffix="gg",
    )

    overlap_ov_indices: set[int] = set()
    if len(pairs) > 0:
        ov_geoms = ov_idx.geometry.values
        gg_geoms = gg_idx.geometry.values
        for ov_i, row in pairs.iterrows():
            if ov_i in overlap_ov_indices:
                continue
            gg_i = int(row["index_gg"])
            g_ov = ov_geoms[ov_i]
            g_gg = gg_geoms[gg_i]
            inter_a = g_ov.intersection(g_gg).area
            min_a = min(g_ov.area, g_gg.area)
            if min_a > 0 and (inter_a / min_a >= 0.10 or g_ov.centroid.within(g_gg) or g_gg.centroid.within(g_ov)):
                overlap_ov_indices.add(int(ov_i))

    ov_unique = ov_idx.drop(index=list(overlap_ov_indices)).copy()
    n_removed = len(overlap_ov_indices)
    n_ov_kept = len(ov_unique)

    # Also check internal duplicate polygons inside Google Open Buildings? (Usually none, keep intact)
    dedup = pd.concat(
        [
            gg_idx[["source_layer", "footprint_area_m2", "geometry"]],
            ov_unique[["source_layer", "footprint_area_m2", "geometry"]],
        ],
        ignore_index=True,
    )
    dedup = gpd.GeoDataFrame(dedup, geometry="geometry", crs=sc.CRS_SIANG).to_crs(sc.CRS_WGS84)

    out_path = sc.BUILDINGS_DIR / "deduplicated_buildings_siang_corridor.gpkg"
    dedup.to_file(out_path, driver="GPKG")

    summary = {
        "corridor_bbox_4326": list(sc.UPPER_SIANG_BBOX),
        "google_open_buildings_count": int(n_gg),
        "overture_osm_buildings_count": int(n_ov),
        "overlapping_overture_osm_removed": int(n_removed),
        "non_overlapping_overture_osm_added": int(n_ov_kept),
        "deduplicated_unique_buildings_count": int(len(dedup)),
        "deduplicated_total_footprint_ha": round(float(dedup["footprint_area_m2"].sum() / 10_000.0), 3),
    }
    (sc.TABLES_DIR / "building_deduplication_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"[DONE] Deduplication complete: {summary}", flush=True)


if __name__ == "__main__":
    main()
