from __future__ import annotations

import sys
from pathlib import Path

import duckdb
import geopandas as gpd
import mercantile
from shapely.geometry import box

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sump_common as sc


def get_arunachal_quadkeys(ar_poly, zoom: int = 8) -> list[str]:
    w, s, e, n = ar_poly.bounds
    tiles = list(mercantile.tiles(w, s, e, n, zooms=zoom))
    qks = []
    for t in tiles:
        tb = mercantile.bounds(t)
        if ar_poly.intersects(box(tb.west, tb.south, tb.east, tb.north)):
            qks.append(mercantile.quadkey(t))
    return sorted(qks)


def fetch_arunachal_buildings() -> None:
    dedup_out = sc.BUILDINGS_DIR / "deduplicated_buildings_arunachal.gpkg"
    ov_out = sc.BUILDINGS_DIR / "overture_buildings_arunachal.gpkg"
    g_out = sc.BUILDINGS_DIR / "opengeos_buildings_arunachal.gpkg"
    if dedup_out.exists() and dedup_out.stat().st_size > 1_000_000 and ov_out.exists() and ov_out.stat().st_size > 1_000_000:
        print("[SKIP] State-wide Arunachal buildings already exist.", flush=True)
        return

    vb = gpd.read_file(sc.find_vb_shapefile()).to_crs(sc.CRS_WGS84)
    ar_poly = vb.geometry.union_all().buffer(0.005).simplify(0.002, preserve_topology=True)
    ar_wkt = ar_poly.wkt
    qks = get_arunachal_quadkeys(ar_poly, zoom=8)
    print(f"[INFO] Arunachal polygon covered by {len(qks)} zoom-8 quadkey tiles: {qks[:5]} ...", flush=True)

    qk_clause = " OR ".join(f"quadkey LIKE '{q}%'" for q in qks)

    con = duckdb.connect()
    con.execute("INSTALL spatial; LOAD spatial; INSTALL httpfs; LOAD httpfs;")
    con.execute("SET s3_region='us-west-2'; SET geometry_always_xy = true; SET http_timeout = 120000; SET threads = 2;")
    for opt_sql in (
        "SET http_retries = 8;",
        "SET http_retry_backoff = 2.0;",
        "SET enable_http_metadata_cache = true;",
        "SET enable_object_cache = true;",
    ):
        try:
            con.execute(opt_sql)
        except Exception:
            pass

    from open_buildings.settings import Source, settings

    # 1. Google Open Buildings via source.coop quadkey-pruned query
    if not (g_out.exists() and g_out.stat().st_size > 500_000):
        g_url = settings.sources[Source.GOOGLE].base_url.replace("*/*.parquet", "country_iso=IN/*.parquet")
        cols_info = con.execute(f"DESCRIBE SELECT * FROM read_parquet('{g_url}', hive_partitioning=1)").fetchall()
        col_types = {r[0]: str(r[1]) for r in cols_info}
        geom_expr = "geometry::GEOMETRY" if "GEOMETRY" in col_types.get("geometry", "").upper() else "ST_GeomFromWKB(geometry)"
        conf_filter = "AND confidence >= 0.75" if "confidence" in col_types else ""
        print(f"[GOOGLE-AR] Querying Google Open Buildings across {len(qks)} zoom-8 quadkeys...", flush=True)
        g_pq = sc.CACHE_DIR / "_tmp_google_ar_qk.parquet"
        con.execute(f"""
            COPY (
                SELECT row_number() OVER () AS uid, {geom_expr} AS geometry
                FROM read_parquet('{g_url}', hive_partitioning=1)
                WHERE ({qk_clause}) {conf_filter}
                  AND ST_Intersects({geom_expr}, ST_GeomFromText('{ar_wkt}'))
            ) TO '{g_pq.as_posix()}' (FORMAT PARQUET);
        """)
        print(f"  -> {g_pq.name} ({g_pq.stat().st_size / 1e6:.2f} MB), exporting GPKG...", flush=True)
        con.execute(f"""
            COPY (SELECT uid, geometry FROM read_parquet('{g_pq.as_posix()}'))
            TO '{g_out.as_posix()}' WITH (FORMAT GDAL, DRIVER 'GPKG', SRS 'EPSG:4326');
        """)
        g_pq.unlink(missing_ok=True)
        print(f"[OK] Saved {g_out.name} ({g_out.stat().st_size / 1e6:.2f} MB)", flush=True)

    # 2. Overture Buildings via opengeos/source.coop country_iso=IN quadkey-pruned query
    if not (ov_out.exists() and ov_out.stat().st_size > 500_000):
        ov_url = settings.sources[Source.OVERTURE].base_url
        if "*/*.parquet" in ov_url:
            ov_url = ov_url.replace("*/*.parquet", "country_iso=IN/*.parquet")
        elif "*.parquet" in ov_url:
            ov_url = ov_url.replace("*.parquet", "country_iso=IN/*.parquet")
        print(f"[OVERTURE-AR] Querying {ov_url} across {len(qks)} zoom-8 quadkeys...", flush=True)
        cols_info = con.execute(f"DESCRIBE SELECT * FROM read_parquet('{ov_url}', hive_partitioning=1)").fetchall()
        col_types = {r[0]: str(r[1]) for r in cols_info}
        geom_expr = "geometry::GEOMETRY" if "GEOMETRY" in col_types.get("geometry", "").upper() else "ST_GeomFromWKB(geometry)"
        ov_pq = sc.CACHE_DIR / "_tmp_ov_ar_qk.parquet"
        con.execute(f"""
            COPY (
                SELECT id, class, {geom_expr} AS geometry
                FROM read_parquet('{ov_url}', hive_partitioning=1)
                WHERE ({qk_clause})
                  AND ST_Intersects({geom_expr}, ST_GeomFromText('{ar_wkt}'))
            ) TO '{ov_pq.as_posix()}' (FORMAT PARQUET);
        """)
        print(f"  -> {ov_pq.name} ({ov_pq.stat().st_size / 1e6:.2f} MB), exporting GPKG...", flush=True)
        con.execute(f"""
            COPY (SELECT id, class, geometry FROM read_parquet('{ov_pq.as_posix()}'))
            TO '{ov_out.as_posix()}' WITH (FORMAT GDAL, DRIVER 'GPKG', SRS 'EPSG:4326');
        """)
        ov_pq.unlink(missing_ok=True)
        print(f"[OK] Saved {ov_out.name} ({ov_out.stat().st_size / 1e6:.2f} MB)", flush=True)

    # 3. Deduplicate state-wide
    if ov_out.exists() and g_out.exists() and not (dedup_out.exists() and dedup_out.stat().st_size > 1_000_000):
        print("[DEDUP-AR] Deduplicating Google + Overture across Arunachal Pradesh...", flush=True)
        con.execute("CREATE OR REPLACE TABLE g_ar AS SELECT uid, geom FROM ST_Read('{}')".format(g_out.as_posix()))
        con.execute("CREATE INDEX g_ar_idx ON g_ar USING RTREE (geom)")
        con.execute("CREATE OR REPLACE TABLE ov_ar AS SELECT id, class, geom FROM ST_Read('{}')".format(ov_out.as_posix()))
        con.execute("""
            CREATE OR REPLACE TABLE ov_ar_non_overlap AS
            SELECT o.* FROM ov_ar o
            WHERE NOT EXISTS (SELECT 1 FROM g_ar g WHERE ST_Intersects(o.geom, g.geom))
        """)
        n_g = con.execute("SELECT COUNT(*) FROM g_ar").fetchone()[0]
        n_ov_tot = con.execute("SELECT COUNT(*) FROM ov_ar").fetchone()[0]
        n_ov_uniq = con.execute("SELECT COUNT(*) FROM ov_ar_non_overlap").fetchone()[0]
        con.execute(f"""
            COPY (
                SELECT CAST(uid AS VARCHAR) AS src_id, 'Google_Open_Buildings_v3' AS source_dataset, geom AS geometry FROM g_ar
                UNION ALL
                SELECT CAST(id AS VARCHAR) AS src_id, 'Overture_NonOverlapping' AS source_dataset, geom AS geometry FROM ov_ar_non_overlap
            ) TO '{dedup_out.as_posix()}' WITH (FORMAT GDAL, DRIVER 'GPKG', SRS 'EPSG:4326');
        """)
        print(f"[OK] Saved {dedup_out.name}: Google={n_g:,} + Non-overlapping Overture={n_ov_uniq:,} (removed {n_ov_tot - n_ov_uniq:,}) = {n_g + n_ov_uniq:,}!", flush=True)
    con.close()


if __name__ == "__main__":
    fetch_arunachal_buildings()
