"""
Step 0c: Download & clip all previously missing datasets & open alternatives:
1. AW3D30 DSM (30 m) from Microsoft Planetary Computer STAC -> aw3d30_upper_siang.tif
2. GEDTM30 Bare-Earth DTM (30 m) from OpenTopography COG VRT (chunked) -> gedtm30_upper_siang.tif
3. JRC Global Surface Water v1.4 (30 m) across Arunachal Pradesh -> jrc_gsw_*_arunachal.tif
4. Planetary Computer Sentinel-1 RTC (Monsoon 2024 vs Dry 2024, greedy cover, 90 m EPSG:7757 dB) -> s1_rtc_*_arunachal_db_90m.tif
5. PM GatiShakti / MoEFCC Arunachal Sanctuaries & D'Ering WLS -> boundaries/arunachal_wdpa_gatishakti.gpkg
6. NASA Hydrocron SWOT Version D CSVs across Siang corridor reaches (Gelling -> Yingkiong -> Dam -> Pasighat)
7. State-wide Arunachal Pradesh buildings (Overture 2026 + Google Open Buildings conf >= 0.75, deduplicated)
"""

from __future__ import annotations

import json
import sys
import time
import warnings
from pathlib import Path

import duckdb
import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from rasterio.merge import merge
from rasterio.warp import Resampling, reproject
from rasterio.windows import from_bounds
import requests
from shapely.geometry import Point, box

warnings.filterwarnings("ignore")

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sump_common as sc

CORRIDOR_DEM_BBOX = (94.45, 28.35, 95.55, 29.25)
ARUNACHAL_BBOX = (91.45, 26.55, 97.55, 29.55)


def fetch_aw3d30() -> None:
    out_path = sc.DEM_LC_DIR / "aw3d30_upper_siang.tif"
    if out_path.exists() and out_path.stat().st_size > 1_000_000:
        print(f"[SKIP] {out_path.name} already exists ({out_path.stat().st_size/1e6:.2f} MB).", flush=True)
        return

    print("[AW3D30] Querying Planetary Computer STAC (alos-dem)...", flush=True)
    r = requests.post(
        "https://planetarycomputer.microsoft.com/api/stac/v1/search",
        json={"collections": ["alos-dem"], "bbox": list(CORRIDOR_DEM_BBOX), "limit": 20},
        timeout=30,
    )
    r.raise_for_status()
    feats = r.json().get("features", [])
    print(f"[AW3D30] Found {len(feats)} ALOS AW3D30 tiles.", flush=True)
    if not feats:
        return

    tmp_tiles = []
    w, s, e, n = CORRIDOR_DEM_BBOX
    env_opts = {"GDAL_DISABLE_READDIR_ON_OPEN": "EMPTY_DIR", "CPL_VSIL_CURL_ALLOWED_EXTENSIONS": ".tif"}
    with rasterio.Env(**env_opts):
        for i, feat in enumerate(feats):
            href = feat["assets"]["data"]["href"]
            sr = requests.get("https://planetarycomputer.microsoft.com/api/sas/v1/sign", params={"href": href}, timeout=20)
            sr.raise_for_status()
            signed = sr.json()["href"]
            with rasterio.open(f"/vsicurl/{signed}") as src:
                bw, bs, be, bn = max(w, src.bounds.left), max(s, src.bounds.bottom), min(e, src.bounds.right), min(n, src.bounds.top)
                if bw >= be or bs >= bn:
                    continue
                win = from_bounds(bw, bs, be, bn, src.transform).round_offsets().round_lengths()
                arr = src.read(1, window=win).astype(np.float32)
                arr[arr <= -9999] = np.nan
                t_path = sc.CACHE_DIR / f"_tmp_aw3d_{i}.tif"
                prof = src.profile.copy()
                prof.update(height=arr.shape[0], width=arr.shape[1], transform=src.window_transform(win), dtype="float32", nodata=np.nan, compress="DEFLATE")
                with rasterio.open(t_path, "w", **prof) as dst:
                    dst.write(arr, 1)
                tmp_tiles.append(t_path)

    if tmp_tiles:
        srcs = [rasterio.open(p) for p in tmp_tiles]
        mosaic, out_trans = merge(srcs, nodata=np.nan)
        out_prof = srcs[0].profile.copy()
        out_prof.update(height=mosaic.shape[1], width=mosaic.shape[2], transform=out_trans, compress="DEFLATE", tiled=True)
        for src in srcs:
            src.close()
        with rasterio.open(out_path, "w", **out_prof) as dst:
            dst.write(mosaic[0].astype(np.float32), 1)
        for p in tmp_tiles:
            p.unlink(missing_ok=True)
        print(f"[OK] Saved {out_path.name} ({out_path.stat().st_size / 1e6:.2f} MB)", flush=True)


def fetch_gedtm30() -> None:
    out_path = sc.DEM_LC_DIR / "gedtm30_upper_siang.tif"
    if out_path.exists() and out_path.stat().st_size > 1_000_000:
        print(f"[SKIP] {out_path.name} already exists ({out_path.stat().st_size/1e6:.2f} MB).", flush=True)
        return

    vrt_url = "https://opentopography.s3.sdsc.edu/raster/GEDTM30/GEDTM30_be.vrt"
    print(f"[GEDTM30] Streaming chunked windows over {CORRIDOR_DEM_BBOX} from OpenTopography...", flush=True)
    w, s, e, n = CORRIDOR_DEM_BBOX
    lon_edges = [94.45, 94.82, 95.18, 95.55]
    lat_edges = [28.35, 28.65, 28.95, 29.25]
    tmp_chunks = []

    env_opts = {
        "GDAL_DISABLE_READDIR_ON_OPEN": "EMPTY_DIR",
        "GDAL_HTTP_TIMEOUT": "90",
        "GDAL_HTTP_MAX_RETRY": "3",
        "GDAL_HTTP_RETRY_DELAY": "2",
    }
    with rasterio.Env(**env_opts):
        with rasterio.open(f"/vsicurl/{vrt_url}") as src:
            nodata = src.nodata
            idx = 0
            for xi in range(len(lon_edges) - 1):
                for yi in range(len(lat_edges) - 1):
                    idx += 1
                    cw, ce = lon_edges[xi], lon_edges[xi + 1]
                    cs, cn = lat_edges[yi], lat_edges[yi + 1]
                    t_path = sc.CACHE_DIR / f"_tmp_gedtm_c{idx}.tif"
                    if t_path.exists() and t_path.stat().st_size > 50_000:
                        tmp_chunks.append(t_path)
                        continue
                    for attempt in range(3):
                        try:
                            win = from_bounds(cw, cs, ce, cn, src.transform).round_offsets().round_lengths()
                            arr = src.read(1, window=win).astype(np.float32)
                            if nodata is not None:
                                arr[np.abs(arr - nodata) < 1e10] = np.nan
                            arr[arr > 10000.0] = np.nan
                            arr[arr < -500.0] = np.nan
                            prof = src.profile.copy()
                            prof.update(
                                driver="GTiff",
                                height=arr.shape[0],
                                width=arr.shape[1],
                                transform=src.window_transform(win),
                                dtype="float32",
                                nodata=np.nan,
                                compress="DEFLATE",
                            )
                            with rasterio.open(t_path, "w", **prof) as dst:
                                dst.write(arr, 1)
                            tmp_chunks.append(t_path)
                            print(f"  -> GEDTM30 chunk {idx}/9 ({arr.shape[1]}x{arr.shape[0]} px, mean={np.nanmean(arr):.1f} m)", flush=True)
                            break
                        except Exception as ex:
                            print(f"  [RETRY {attempt+1}] chunk {idx}: {ex}", flush=True)
                            time.sleep(2)

    if len(tmp_chunks) >= 6:
        srcs = [rasterio.open(p) for p in tmp_chunks]
        mosaic, out_trans = merge(srcs, nodata=np.nan)
        out_prof = srcs[0].profile.copy()
        out_prof.update(height=mosaic.shape[1], width=mosaic.shape[2], transform=out_trans, compress="DEFLATE", tiled=True)
        for src in srcs:
            src.close()
        with rasterio.open(out_path, "w", **out_prof) as dst:
            dst.write(mosaic[0].astype(np.float32), 1)
        for p in tmp_chunks:
            p.unlink(missing_ok=True)
        valid = np.isfinite(mosaic[0])
        print(f"[OK] Saved {out_path.name} ({out_path.stat().st_size / 1e6:.2f} MB, valid={100*np.mean(valid):.1f}%)", flush=True)
    else:
        print(f"[WARN] GEDTM30 only retrieved {len(tmp_chunks)}/9 chunks; skipping merge.", flush=True)


def fetch_jrc_gsw() -> None:
    w, s, e, n = ARUNACHAL_BBOX
    layers = [
        ("occurrence", "https://storage.googleapis.com/global-surface-water/downloads2021/occurrence/occurrence_90E_30Nv1_4_2021.tif"),
        ("seasonality", "https://storage.googleapis.com/global-surface-water/downloads2021/seasonality/seasonality_90E_30Nv1_4_2021.tif"),
        ("extent", "https://storage.googleapis.com/global-surface-water/downloads2021/extent/extent_90E_30Nv1_4_2021.tif"),
    ]
    for lname, url in layers:
        out_path = sc.DEM_LC_DIR / f"jrc_gsw_{lname}_arunachal.tif"
        if out_path.exists() and out_path.stat().st_size > 500_000:
            print(f"[SKIP] {out_path.name} already exists ({out_path.stat().st_size/1e6:.2f} MB).", flush=True)
            continue
        tmp_full = sc.CACHE_DIR / f"_tmp_jrc_{lname}_90E_30N.tif"
        print(f"[JRC-GSW] Downloading 30m {lname} tile & clipping to Arunachal...", flush=True)
        for attempt in range(3):
            try:
                if not (tmp_full.exists() and tmp_full.stat().st_size > 10_000_000):
                    with requests.get(url, stream=True, timeout=60) as r:
                        r.raise_for_status()
                        with tmp_full.open("wb") as f:
                            for chunk in r.iter_content(chunk_size=1024 * 1024):
                                if chunk:
                                    f.write(chunk)
                with rasterio.open(tmp_full) as src:
                    win = from_bounds(w, s, e, n, src.transform).round_offsets().round_lengths()
                    arr = src.read(1, window=win)
                    prof = src.profile.copy()
                    prof.update(
                        driver="GTiff",
                        height=arr.shape[0],
                        width=arr.shape[1],
                        transform=src.window_transform(win),
                        compress="DEFLATE",
                        tiled=True,
                    )
                    with rasterio.open(out_path, "w", **prof) as dst:
                        dst.write(arr, 1)
                tmp_full.unlink(missing_ok=True)
                print(f"[OK] Saved {out_path.name} ({out_path.stat().st_size / 1e6:.2f} MB)", flush=True)
                break
            except Exception as ex:
                print(f"  [RETRY {attempt+1}] JRC {lname}: {ex}", flush=True)
                time.sleep(3)


def fetch_sentinel1_rtc_arunachal() -> None:
    """
    Build 90 m EPSG:7757 Monsoon (Jul-Sep 2024) and Dry (Jan-Feb 2024) VV backscatter composites (dB)
    over Arunachal Pradesh using a greedy spatial cover (~25 scenes per season) + collection SAS token.
    """
    mon_out = sc.DEM_LC_DIR / "s1_rtc_monsoon_arunachal_db_90m.tif"
    dry_out = sc.DEM_LC_DIR / "s1_rtc_dry_arunachal_db_90m.tif"
    if mon_out.exists() and mon_out.stat().st_size > 500_000 and dry_out.exists() and dry_out.stat().st_size > 500_000:
        print("[SKIP] Sentinel-1 RTC state-wide dB composites already exist.", flush=True)
        return

    hand_path = sc.CACHE_DIR / "hand_arunachal_90m_7757.tif"
    if not hand_path.exists():
        print("[S1-RTC] Skipping state S1 mosaic because hand_arunachal_90m_7757.tif not built yet.", flush=True)
        return
    with rasterio.open(hand_path) as hsrc:
        dst_h, dst_w = hsrc.height, hsrc.width
        dst_trans = hsrc.transform
        dst_crs = hsrc.crs

    # Collection-level SAS token works for ALL items in sentinel-1-rtc!
    tok_r = requests.get("https://planetarycomputer.microsoft.com/api/sas/v1/token/sentinel-1-rtc", timeout=20)
    tok_r.raise_for_status()
    sas_token = tok_r.json()["token"]

    def build_season_composite(date_range: str, out_tif: Path, label: str) -> None:
        if out_tif.exists() and out_tif.stat().st_size > 500_000:
            print(f"[SKIP] {out_tif.name} already exists.", flush=True)
            return
        print(f"[S1-RTC] Searching Planetary Computer {label} ({date_range})...", flush=True)
        r = requests.post(
            "https://planetarycomputer.microsoft.com/api/stac/v1/search",
            json={"collections": ["sentinel-1-rtc"], "bbox": list(ARUNACHAL_BBOX), "datetime": date_range, "limit": 200},
            timeout=30,
        )
        r.raise_for_status()
        feats = r.json().get("features", [])
        # Keep only one latest frame per burst/track grid cell so we cover the state fast
        seen_orbits: dict[tuple, dict] = {}
        for f in feats:
            props = f.get("properties", {})
            b = f.get("bbox", [0, 0, 0, 0])
            key = (props.get("sat:relative_orbit"), round(b[1], 1), round(b[0], 1))
            if key not in seen_orbits:
                seen_orbits[key] = f
        selected = list(seen_orbits.values())
        print(f"[S1-RTC] {label}: {len(feats)} total -> {len(selected)} spatially deduplicated scenes.", flush=True)

        sum_db = np.zeros((dst_h, dst_w), dtype=np.float64)
        cnt_db = np.zeros((dst_h, dst_w), dtype=np.int16)

        with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", GDAL_HTTP_TIMEOUT="60", GDAL_HTTP_MAX_RETRY="2"):
            for idx, feat in enumerate(selected):
                if "vv" not in feat.get("assets", {}):
                    continue
                href = feat["assets"]["vv"]["href"]
                signed = f"{href}?{sas_token}" if "?" not in href else f"{href}&{sas_token}"
                try:
                    tmp_arr = np.full((dst_h, dst_w), np.nan, dtype=np.float32)
                    with rasterio.open(f"/vsicurl/{signed}") as src:
                        reproject(
                            source=rasterio.band(src, 1),
                            destination=tmp_arr,
                            src_transform=src.transform,
                            src_crs=src.crs,
                            src_nodata=src.nodata,
                            dst_transform=dst_trans,
                            dst_crs=dst_crs,
                            dst_nodata=np.nan,
                            resampling=Resampling.average,
                        )
                    valid = np.isfinite(tmp_arr) & (tmp_arr > 1e-6) & (tmp_arr < 50.0)
                    if np.any(valid):
                        sum_db[valid] += 10.0 * np.log10(tmp_arr[valid])
                        cnt_db[valid] += 1
                    if (idx + 1) % 8 == 0 or (idx + 1) == len(selected):
                        print(f"  [{label}] {idx+1}/{len(selected)} | coverage={100*np.mean(cnt_db>0):.1f}%", flush=True)
                except Exception as exc:
                    print(f"  [{label}] {feat.get('id')} skipped: {exc}", flush=True)

        comp = np.full((dst_h, dst_w), np.nan, dtype=np.float32)
        m = cnt_db > 0
        comp[m] = (sum_db[m] / cnt_db[m]).astype(np.float32)
        prof = {
            "driver": "GTiff", "height": dst_h, "width": dst_w, "count": 1,
            "dtype": "float32", "crs": dst_crs, "transform": dst_trans,
            "nodata": np.nan, "compress": "DEFLATE", "tiled": True,
        }
        with rasterio.open(out_tif, "w", **prof) as dst:
            dst.write(comp, 1)
        print(f"[OK] Saved {out_tif.name} ({out_tif.stat().st_size / 1e6:.2f} MB, valid={100*np.mean(m):.1f}%)", flush=True)

    build_season_composite("2024-07-01/2024-08-31", mon_out, "Monsoon-2024")
    build_season_composite("2024-01-01/2024-02-28", dry_out, "Dry-2024")


def fetch_wdpa_gatishakti() -> None:
    out_gpkg = sc.BOUNDARIES_DIR / "arunachal_wdpa_gatishakti.gpkg"
    if out_gpkg.exists() and out_gpkg.stat().st_size > 20_000:
        print(f"[SKIP] {out_gpkg.name} already exists ({out_gpkg.stat().st_size/1e3:.1f} KB).", flush=True)
        return

    print("[WDPA/PA] Fetching official PM GatiShakti / MoEFCC Arunachal Protected Areas...", flush=True)
    url = "https://github.com/ramSeraph/indian_admin_boundaries/releases/download/forests/GatiShakti_Wildlife_Sanctuaries_and_National_Parks.parquet"
    con = duckdb.connect()
    con.execute("INSTALL httpfs; LOAD httpfs; INSTALL spatial; LOAD spatial;")
    con.execute("SET geometry_always_xy = true; SET http_timeout = 60000;")
    con.execute(f"""
        COPY (
            SELECT * EXCLUDE (bbox)
            FROM read_parquet('{url}')
            WHERE lower(coalesce(state,'')) LIKE '%arunachal%'
               OR lower(coalesce(name,'')) LIKE '%ering%'
               OR lower(coalesce(name,'')) LIKE '%daying%'
               OR lower(coalesce(pa_name,'')) LIKE '%ering%'
        ) TO '{out_gpkg.as_posix()}' WITH (FORMAT GDAL, DRIVER 'GPKG', SRS 'EPSG:4326');
    """)
    con.close()
    print(f"[OK] Saved {out_gpkg.name}", flush=True)


def fetch_swot_version_d() -> None:
    existing = sorted(sc.HYDROLOGY_DIR.glob("swot_*.csv"))
    if len(existing) >= 5:
        print(f"[SKIP] {len(existing)} SWOT CSVs already present in hydrology/.", flush=True)
        return
    sword_path = sc.find_sword_reaches()
    if sword_path is None:
        return
    print("[SWOT] Querying Hydrocron SWOT reaches along Siang...", flush=True)
    sword = gpd.read_file(sword_path).to_crs(sc.CRS_WGS84)
    stations = [
        ("Gelling_Upper", 94.96, 29.12),
        ("Yingkiong_Reservoir", 95.04, 28.61),
        ("Dam_Axis_Corridor", 95.10, 28.496),
        ("Pasighat_Outflow", 95.34, 28.07),
        ("DEring_Confluence", 95.42, 27.95),
    ]
    picked_ids = []
    for label, lon, lat in stations:
        sword["dist_pt"] = sword.geometry.distance(Point(lon, lat))
        for _, r in sword.sort_values("dist_pt").head(4).iterrows():
            rid = str(int(r["reach_id"]))
            if rid not in [x[1] for x in picked_ids]:
                picked_ids.append((label, rid, float(r.get("width", 0.0))))

    url = "https://soto.podaac.earthdatacloud.nasa.gov/hydrocron/v1/timeseries"
    for label, rid, w_m in picked_ids:
        for coll in ("SWOT_L2_HR_RiverSP_D", "SWOT_L2_HR_RiverSP_2.0"):
            r = requests.get(
                url,
                params={
                    "feature": "Reach", "feature_id": rid,
                    "start_time": "2023-01-01T00:00:00Z", "end_time": "2026-12-31T23:59:59Z",
                    "output": "csv", "fields": "reach_id,time_str,wse,width,slope,reach_q,ice_clim_f",
                    "collection_name": coll,
                },
                timeout=20,
            )
            if r.status_code == 200:
                csv_txt = r.json().get("results", {}).get("csv", "")
                if csv_txt and len(csv_txt.strip().splitlines()) > 1:
                    out_csv = sc.HYDROLOGY_DIR / f"swot_{label.lower()}_{rid}_{coll.split('_')[-1]}.csv"
                    out_csv.write_text(csv_txt, encoding="utf-8")
                    print(f"  [OK] {out_csv.name}", flush=True)
                    break


def fetch_and_dedup_arunachal_buildings() -> None:
    dedup_out = sc.BUILDINGS_DIR / "deduplicated_buildings_arunachal.gpkg"
    ov_out = sc.BUILDINGS_DIR / "overture_buildings_arunachal.gpkg"
    if dedup_out.exists() and dedup_out.stat().st_size > 1_000_000 and ov_out.exists() and ov_out.stat().st_size > 1_000_000:
        print("[SKIP] State-wide Arunachal buildings (Overture + Deduplicated) already exist.", flush=True)
        return

    vb = gpd.read_file(sc.find_vb_shapefile()).to_crs(sc.CRS_WGS84)
    ar_poly = vb.geometry.union_all().buffer(0.01)
    ar_wkt = ar_poly.wkt
    w, s, e, n = ARUNACHAL_BBOX

    con = duckdb.connect()
    con.execute("INSTALL spatial; LOAD spatial;")
    con.execute("INSTALL httpfs; LOAD httpfs;")
    con.execute("SET s3_region='us-west-2'; SET geometry_always_xy = true; SET http_timeout = 120000;")

    ov_pq = sc.BUILDINGS_DIR / "overture_buildings_arunachal.parquet"
    if not (ov_pq.exists() and ov_pq.stat().st_size > 500_000):
        s3_ov = "s3://overturemaps-us-west-2/release/2026-11-18.0/theme=buildings/type=building/*"
        print(f"[BLDG-AR] Streaming Overture 2026-11-18.0 for Arunachal {ARUNACHAL_BBOX}...", flush=True)
        con.execute(f"""
            COPY (
                SELECT id, class, subtype, height, num_floors, geometry
                FROM read_parquet('{s3_ov}', filename=false, hive_partitioning=1)
                WHERE bbox.xmin <= {e} AND bbox.xmax >= {w}
                  AND bbox.ymin <= {n} AND bbox.ymax >= {s}
            ) TO '{ov_pq.as_posix()}' (FORMAT PARQUET);
        """)
        print(f"  -> {ov_pq.name} ({ov_pq.stat().st_size / 1e6:.2f} MB)", flush=True)

    if not (ov_out.exists() and ov_out.stat().st_size > 500_000):
        print("[BLDG-AR] Clipping Overture parquet to Arunachal polygon...", flush=True)
        con.execute(f"""
            COPY (
                SELECT id, class, subtype, height, num_floors, geometry
                FROM read_parquet('{ov_pq.as_posix()}')
                WHERE ST_Intersects(geometry, ST_GeomFromText('{ar_wkt}'))
            ) TO '{ov_out.as_posix()}' WITH (FORMAT GDAL, DRIVER 'GPKG', SRS 'EPSG:4326');
        """)
        print(f"[OK] Saved {ov_out.name} ({ov_out.stat().st_size / 1e6:.2f} MB)", flush=True)

    from open_buildings.settings import Source, settings
    g_base_url = settings.sources[Source.GOOGLE].base_url.replace("*/*.parquet", "country_iso=IN/*.parquet")
    g_pq = sc.CACHE_DIR / "_tmp_google_arunachal.parquet"
    g_out = sc.BUILDINGS_DIR / "opengeos_buildings_arunachal.gpkg"
    if not (g_out.exists() and g_out.stat().st_size > 500_000):
        print("[BLDG-AR] Streaming Google Open Buildings (country=IN, conf>=0.75) for Arunachal...", flush=True)
        try:
            cols_info = con.execute(f"DESCRIBE SELECT * FROM read_parquet('{g_base_url}', hive_partitioning=1)").fetchall()
            col_types = {r[0]: str(r[1]) for r in cols_info}
            geom_expr = "geometry::GEOMETRY" if "GEOMETRY" in col_types.get("geometry", "").upper() else "ST_GeomFromWKB(geometry)"
            conf_filter = "AND confidence >= 0.75" if "confidence" in col_types else ""
            if "bbox" in col_types:
                sp_filter = f"bbox.xmin <= {e} AND bbox.xmax >= {w} AND bbox.ymin <= {n} AND bbox.ymax >= {s}"
            else:
                sp_filter = f"ST_Intersects({geom_expr}, ST_MakeEnvelope({w}, {s}, {e}, {n}))"
            con.execute(f"""
                COPY (
                    SELECT * EXCLUDE (geometry), {geom_expr} AS geometry
                    FROM read_parquet('{g_base_url}', hive_partitioning=1)
                    WHERE {sp_filter} {conf_filter}
                ) TO '{g_pq.as_posix()}' (FORMAT PARQUET);
            """)
            con.execute(f"""
                COPY (
                    SELECT * EXCLUDE (geometry), geometry
                    FROM read_parquet('{g_pq.as_posix()}')
                    WHERE ST_Intersects(geometry, ST_GeomFromText('{ar_wkt}'))
                ) TO '{g_out.as_posix()}' WITH (FORMAT GDAL, DRIVER 'GPKG', SRS 'EPSG:4326');
            """)
            print(f"[OK] Saved {g_out.name} ({g_out.stat().st_size / 1e6:.2f} MB)", flush=True)
        except Exception as exc:
            print(f"[WARN] State-wide Google Open Buildings fetch issue ({exc}).", flush=True)
        finally:
            g_pq.unlink(missing_ok=True)

    if g_out.exists() and g_out.stat().st_size > 500_000 and not (dedup_out.exists() and dedup_out.stat().st_size > 500_000):
        print("[BLDG-AR] Deduplicating Google Open Buildings + Overture 2026 across Arunachal...", flush=True)
        con.execute("CREATE OR REPLACE TABLE g_ar AS SELECT row_number() OVER () AS uid, geom FROM ST_Read('{}')".format(g_out.as_posix()))
        con.execute("CREATE INDEX g_ar_idx ON g_ar USING RTREE (geom)")
        con.execute("CREATE OR REPLACE TABLE ov_ar AS SELECT id, class, subtype, geom FROM ST_Read('{}')".format(ov_out.as_posix()))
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
                SELECT CAST(id AS VARCHAR) AS src_id, 'Overture_2026_NonOverlapping' AS source_dataset, geom AS geometry FROM ov_ar_non_overlap
            ) TO '{dedup_out.as_posix()}' WITH (FORMAT GDAL, DRIVER 'GPKG', SRS 'EPSG:4326');
        """)
        print(f"[OK] Saved {dedup_out.name}: Google={n_g:,} + Non-overlapping Overture={n_ov_uniq:,} (removed {n_ov_tot - n_ov_uniq:,}) = {n_g + n_ov_uniq:,}!", flush=True)
    con.close()


def main() -> None:
    sc.ensure_output_dirs()
    steps = [
        ("AW3D30", fetch_aw3d30),
        ("GEDTM30", fetch_gedtm30),
        ("JRC_GSW", fetch_jrc_gsw),
        ("GatiShakti_WDPA", fetch_wdpa_gatishakti),
        ("SWOT_Version_D", fetch_swot_version_d),
        ("Arunachal_Buildings", fetch_and_dedup_arunachal_buildings),
        ("Sentinel1_RTC", fetch_sentinel1_rtc_arunachal),
    ]
    for name, fn in steps:
        try:
            fn()
        except Exception as exc:
            print(f"[WARN] {name} step encountered an error ({exc}); continuing.", flush=True)
    print("[DONE] fetch_missing_all.py finished.", flush=True)


if __name__ == "__main__":
    main()
