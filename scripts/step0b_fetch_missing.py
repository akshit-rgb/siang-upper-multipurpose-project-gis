"""
Step 0b: Impacted-Corridor Data Fetcher for SUMP Audit.
- Ensures data_active/buildings_and_infra/siang_impacted_corridor.geojson exists (94.50, 27.80, 95.60, 29.20)
- Queries opengeos/open-buildings (Google Open Buildings, confidence >= 0.75) strictly inside the impacted corridor
- Streams Overture Maps 2026 (2026-11-18.0) buildings & roads via DuckDB strictly for the impacted corridor
- Attempts a fast 15s-timeout NASA Hydrocron SWOT Version D fetch if Arunachal_SWORD_Reaches.shp is present
"""

from __future__ import annotations

import json
import sys
import urllib.request
from pathlib import Path

import duckdb
import geopandas as gpd
from shapely.geometry import Point

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sump_common as sc

ROOT = sc.ROOT
BLD_DIR = sc.BUILDINGS_DIR
HYD_DIR = sc.HYDROLOGY_DIR
UPPER_SIANG_BBOX = sc.UPPER_SIANG_BBOX


def ensure_corridor_geojson() -> Path:
    BLD_DIR.mkdir(parents=True, exist_ok=True)
    gj_path = BLD_DIR / "siang_impacted_corridor.geojson"
    if not gj_path.exists() or gj_path.stat().st_size == 0:
        w, s, e, n = UPPER_SIANG_BBOX
        payload = {
            "type": "FeatureCollection",
            "name": "siang_impacted_corridor",
            "crs": {"type": "name", "properties": {"name": "urn:ogc:def:crs:OGC:1.3:CRS84"}},
            "features": [
                {
                    "type": "Feature",
                    "properties": {"name": "Siang Impacted Corridor", "xmin": w, "ymin": s, "xmax": e, "ymax": n},
                    "geometry": {
                        "type": "Polygon",
                        "coordinates": [[[w, s], [e, s], [e, n], [w, n], [w, s]]],
                    },
                }
            ],
        }
        gj_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
        print(f"[OK] Created {gj_path.relative_to(ROOT)}", flush=True)
    return gj_path


def fetch_opengeos_buildings_corridor(corridor_gj: Path) -> None:
    out_gpkg = BLD_DIR / "opengeos_buildings_siang_corridor.gpkg"
    if out_gpkg.exists() and out_gpkg.stat().st_size > 0:
        print(f"[SKIP] {out_gpkg.name} already exists.", flush=True)
        return

    raw_gpkg = BLD_DIR / "_tmp_opengeos_raw.gpkg"
    raw_gpkg.unlink(missing_ok=True)
    try:
        from open_buildings.download_buildings import download as ob_download, geojson_to_quadkey
        from open_buildings.settings import Source, settings

        fc = json.loads(corridor_gj.read_text(encoding="utf-8"))
        feat = fc["features"][0]
        w, s, e, n = UPPER_SIANG_BBOX
        print(f"[FETCH] opengeos/open-buildings (Google source, country=IN) for {UPPER_SIANG_BBOX}...", flush=True)

        try:
            ob_download(
                geojson_data=feat,
                dst=raw_gpkg,
                source=Source.GOOGLE,
                country_iso="IN",
                verbose=True,
                overwrite=True,
            )
        except Exception as ob_exc:
            print(f"[INFO] open_buildings.download raised ({ob_exc}); running direct DuckDB query on open_buildings S3 source...", flush=True)
            qk = geojson_to_quadkey(feat)
            base_url = settings.sources[Source.GOOGLE].base_url.replace("*/*.parquet", "country_iso=IN/*.parquet")
            con = duckdb.connect()
            con.execute("INSTALL httpfs; LOAD httpfs; INSTALL spatial; LOAD spatial;")
            con.execute("SET s3_region='us-west-2'; SET geometry_always_xy = true; SET http_timeout=60000;")
            cols_info = con.execute(f"DESCRIBE SELECT * FROM read_parquet('{base_url}', hive_partitioning=1)").fetchall()
            col_types = {r[0]: str(r[1]) for r in cols_info}
            geom_type = col_types.get("geometry", "")
            geom_expr = "geometry::GEOMETRY" if "GEOMETRY" in geom_type.upper() else "ST_GeomFromWKB(geometry)"
            conf_filter = "AND confidence >= 0.75" if "confidence" in col_types else ""
            spatial_filter = (
                f"bbox.xmin <= {e} AND bbox.xmax >= {w} AND bbox.ymin <= {n} AND bbox.ymax >= {s}"
                if "bbox" in col_types
                else f"ST_Intersects({geom_expr}, ST_MakeEnvelope({w}, {s}, {e}, {n}))"
            )
            qk_filter = f"AND quadkey LIKE '{qk}%'" if ("quadkey" in col_types and qk) else ""
            sql_copy = f"""
            COPY (
                SELECT * EXCLUDE (geometry), {geom_expr} AS geometry
                FROM read_parquet('{base_url}', hive_partitioning=1)
                WHERE {spatial_filter} {qk_filter} {conf_filter}
            ) TO '{raw_gpkg.as_posix()}' WITH (FORMAT GDAL, DRIVER 'GPKG', SRS 'EPSG:4326');
            """
            con.execute(sql_copy)
            con.close()

        if not raw_gpkg.exists() or raw_gpkg.stat().st_size == 0:
            print("[SKIP-WARN] opengeos/open-buildings returned 0 features or failed to write; continuing.", flush=True)
            return

        gdf = gpd.read_file(raw_gpkg).to_crs(sc.CRS_WGS84)
        gdf = gdf.cx[w:e, s:n].copy()
        conf_col = next((c for c in gdf.columns if "conf" in c.lower()), None)
        if conf_col is not None:
            gdf[conf_col] = gpd.pd.to_numeric(gdf[conf_col], errors="coerce")
            gdf = gdf[gdf[conf_col] >= 0.75].copy()
        if len(gdf) > 0:
            gdf.to_file(out_gpkg, driver="GPKG")
            print(f"[OK] Saved {out_gpkg.name} ({len(gdf)} buildings, conf >= 0.75)", flush=True)
        else:
            print("[SKIP-WARN] opengeos/open-buildings had 0 features >= 0.75 confidence in corridor.", flush=True)
    except Exception as exc:
        print(f"[SKIP-WARN] opengeos/open-buildings fetch failed/timed out ({exc}); continuing without blocking.", flush=True)
    finally:
        raw_gpkg.unlink(missing_ok=True)


def fetch_overture_siang_corridor() -> None:
    targets = [
        ("overture_buildings_upper_siang", "buildings", "building",
         "id, class, subtype, height, num_floors, geometry"),
        ("overture_roads_upper_siang", "transportation", "segment",
         "id, class, subtype, names.primary AS name, geometry"),
    ]
    if all((BLD_DIR / f"{n}.gpkg").exists() and (BLD_DIR / f"{n}.gpkg").stat().st_size > 0 for n, *_ in targets):
        print("[SKIP] Overture Upper Siang buildings & roads GeoPackages already exist.", flush=True)
        return

    release = "2026-11-18.0"
    print(f"[FETCH] DuckDB Overture ({release}) for Upper Siang corridor {UPPER_SIANG_BBOX}...", flush=True)
    con = duckdb.connect()
    con.execute("INSTALL spatial; LOAD spatial;")
    con.execute("INSTALL httpfs; LOAD httpfs;")
    con.execute("SET s3_region='us-west-2';")
    con.execute("SET geometry_always_xy = true;")
    con.execute("SET http_timeout = 60000;")

    w, s, e, n = UPPER_SIANG_BBOX
    for base_name, theme, typ, cols in targets:
        gpkg_path = BLD_DIR / f"{base_name}.gpkg"
        pq_path = BLD_DIR / f"{base_name}.parquet"
        if gpkg_path.exists() and gpkg_path.stat().st_size > 0:
            print(f"[SKIP] {gpkg_path.name} exists", flush=True)
            continue

        s3_glob = f"s3://overturemaps-us-west-2/release/{release}/theme={theme}/type={typ}/*"
        if not (pq_path.exists() and pq_path.stat().st_size > 0):
            print(f"[FETCH] Streaming S3 -> {pq_path.name} ...", flush=True)
            sql_pq = f"""
            COPY (
                SELECT {cols}
                FROM read_parquet('{s3_glob}', filename=false, hive_partitioning=1)
                WHERE bbox.xmin <= {e} AND bbox.xmax >= {w}
                  AND bbox.ymin <= {n} AND bbox.ymax >= {s}
            ) TO '{pq_path.as_posix()}' (FORMAT PARQUET);
            """
            con.execute(sql_pq)
            print(f"[OK] Saved {pq_path.name} ({pq_path.stat().st_size / 1e6:.2f} MB)", flush=True)

        print(f"[CONVERT] {pq_path.name} -> {gpkg_path.name} ...", flush=True)
        con.execute(f"""
            COPY (SELECT * FROM read_parquet('{pq_path.as_posix()}'))
            TO '{gpkg_path.as_posix()}' WITH (FORMAT GDAL, DRIVER 'GPKG', SRS 'EPSG:4326');
        """)
        print(f"[OK] Saved {gpkg_path.name} ({gpkg_path.stat().st_size / 1e6:.2f} MB)", flush=True)


def fetch_swot_hydrocron_if_sword_present() -> None:
    HYD_DIR.mkdir(parents=True, exist_ok=True)
    existing_swot = list(HYD_DIR.rglob("*swot*.csv"))
    if existing_swot:
        print(f"[SKIP] SWOT CSVs present ({len(existing_swot)} files).", flush=True)
        return
    sword_path = sc.find_sword_reaches()
    if sword_path is None:
        print("[SKIP] Arunachal_SWORD_Reaches.shp not present; skipping Hydrocron SWOT fetch.", flush=True)
        return

    print(f"[SWOT] Finding Siang corridor reach_ids from {sword_path.name}...", flush=True)
    sword = gpd.read_file(sword_path).to_crs(sc.CRS_WGS84)
    id_col = next((c for c in sword.columns if "reach_id" in c.lower()), None)
    if not id_col:
        print("[WARN] No reach_id column found in SWORD shapefile.", flush=True)
        return

    targets = {
        "Pasighat": Point(95.33, 28.07),
        "Dam_Corridor": Point(sc.DAM_POUR_LON, sc.DAM_POUR_LAT),
        "Gelling": Point(sc.GELLING_LON, sc.GELLING_LAT),
    }
    for label, pt in targets.items():
        sword["d"] = sword.geometry.distance(pt)
        rid = str(sword.sort_values("d").iloc[0][id_col])
        out_csv = HYD_DIR / f"swot_{label.lower()}_{rid}.csv"
        url = (
            "https://soto.podaac.earthdatacloud.nasa.gov/hydrocron/v1/timeseries"
            f"?feature=Reach&feature_id={rid}&start_time=2023-01-01T00:00:00Z"
            "&end_time=2026-12-31T23:59:59Z&output=csv&fields=reach_id,time_str,wse,width,reach_q&collection_name=SWOT_L2_HR_RiverSP_D"
        )
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "SUMP-Audit/1.0"})
            with urllib.request.urlopen(req, timeout=20) as resp:
                raw_txt = resp.read().decode("utf-8", errors="replace")
            if raw_txt.lstrip().startswith("{"):
                txt = json.loads(raw_txt).get("results", {}).get("csv", "")
            else:
                txt = raw_txt
            if "time_str" in txt and len(txt.strip().splitlines()) > 1:
                out_csv.write_text(txt, encoding="utf-8")
                print(f"[OK] SWOT {label} (reach {rid}) saved ({len(txt.strip().splitlines())-1} obs)", flush=True)
            else:
                print(f"[SKIP-WARN] SWOT {label} (reach {rid}) returned empty.", flush=True)
        except Exception as exc:
            print(f"[SKIP-WARN] SWOT {label} (reach {rid}) skipped ({exc})", flush=True)


def main() -> None:
    sc.ensure_output_dirs()
    corridor_gj = ensure_corridor_geojson()
    fetch_opengeos_buildings_corridor(corridor_gj)
    fetch_overture_siang_corridor()
    fetch_swot_hydrocron_if_sword_present()
    print("[DONE] step0b_fetch_missing.py complete.", flush=True)


if __name__ == "__main__":
    main()
