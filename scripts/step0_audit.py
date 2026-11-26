"""
Step 0: Folder Audit & Data Standardization for the Siang Upper Multipurpose Project (SUMP).
Scans data_active/ recursively for spatial, tabular, and NetCDF datasets
(ignoring _archive_zips, outputs, scripts, and _cache),
reports CRS, resolution/dimensions/feature count, and bounding boxes,
and rebuilds Virtual Rasters (.vrt) for COP30 and tiled GEE GeoTIFFs.
"""

from __future__ import annotations

import csv
import re
import shutil
import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any

import pyogrio
import rasterio
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sump_common as sc

TARGET_EXTS = {".tif", ".tiff", ".gpkg", ".shp", ".geojson", ".csv", ".nc", ".vrt", ".parquet"}
SKIP_PARTS = {"outputs", "scripts", "_archive_zips", "_cache", "__pycache__"}


def format_bbox(bounds: tuple[float, float, float, float] | list[float] | None) -> str:
    if not bounds or len(bounds) != 4:
        return "N/A"
    return f"({bounds[0]:.4f}, {bounds[1]:.4f}, {bounds[2]:.4f}, {bounds[3]:.4f})"


def inspect_raster(path: Path) -> dict[str, Any]:
    with rasterio.open(path) as src:
        crs = str(src.crs) if src.crs else "None"
        res_x, res_y = src.res
        detail = f"{src.width}x{src.height} px, res=({res_x:.6g}, {res_y:.6g}), bands={src.count}"
        bounds = (src.bounds.left, src.bounds.bottom, src.bounds.right, src.bounds.top)
        return {"crs": crs, "metric": detail, "bbox": format_bbox(bounds)}


def inspect_vector(path_or_uri: str) -> dict[str, Any]:
    try:
        layers = pyogrio.list_layers(path_or_uri)
        if len(layers) == 1:
            info = pyogrio.read_info(path_or_uri, layer=layers[0][0])
            crs = str(info.get("crs") or "None")
            feat_count = info.get("features", "?")
            geom_type = info.get("geometry_type", "?")
            bounds = info.get("total_bounds")
            return {
                "crs": crs,
                "metric": f"{feat_count} features ({geom_type})",
                "bbox": format_bbox(bounds),
            }
        details = []
        first_crs = set()
        agg_bounds = None
        for layer_name, _ in layers:
            info = pyogrio.read_info(path_or_uri, layer=layer_name)
            first_crs.add(str(info.get("crs") or "None"))
            details.append(f"{layer_name}: {info.get('features', '?')} ({info.get('geometry_type', '?')})")
            b = info.get("total_bounds")
            if b is not None and len(b) == 4:
                if agg_bounds is None:
                    agg_bounds = list(b)
                else:
                    agg_bounds[0] = min(agg_bounds[0], b[0])
                    agg_bounds[1] = min(agg_bounds[1], b[1])
                    agg_bounds[2] = max(agg_bounds[2], b[2])
                    agg_bounds[3] = max(agg_bounds[3], b[3])
        return {
            "crs": ", ".join(sorted(first_crs)),
            "metric": "; ".join(details),
            "bbox": format_bbox(agg_bounds),
        }
    except Exception as exc:
        return {"crs": "Error", "metric": f"Vector read error: {exc}", "bbox": "N/A"}


def inspect_csv(path: Path) -> dict[str, Any]:
    with path.open("r", encoding="utf-8", errors="replace", newline="") as f:
        reader = csv.reader(f)
        headers = next(reader, [])
        row_count = sum(1 for _ in reader)
    col_preview = ", ".join(headers[:6]) + ("..." if len(headers) > 6 else "")
    return {
        "crs": "Tabular (N/A)",
        "metric": f"{row_count} rows, {len(headers)} cols ({col_preview})",
        "bbox": "N/A",
    }


def inspect_parquet(path: Path) -> dict[str, Any]:
    try:
        import geopandas as gpd

        gdf = gpd.read_parquet(path)
        crs = str(gdf.crs) if gdf.crs else "None"
        bounds = tuple(float(x) for x in gdf.total_bounds) if len(gdf) > 0 else None
        geom_types = ", ".join(sorted(gdf.geometry.geom_type.dropna().unique())) if "geometry" in gdf else "Unknown"
        return {
            "crs": crs,
            "metric": f"{len(gdf)} features ({geom_types})",
            "bbox": format_bbox(bounds),
        }
    except Exception:
        try:
            import duckdb

            con = duckdb.connect()
            cnt = con.execute("SELECT COUNT(*) FROM read_parquet(?)", [str(path)]).fetchone()[0]
            cols = [r[0] for r in con.execute("DESCRIBE SELECT * FROM read_parquet(?)", [str(path)]).fetchall()]
            col_preview = ", ".join(cols[:6]) + ("..." if len(cols) > 6 else "")
            return {
                "crs": "Parquet",
                "metric": f"{cnt} rows, {len(cols)} cols ({col_preview})",
                "bbox": "N/A",
            }
        except Exception as exc:
            return {"crs": "Error", "metric": f"Parquet read error: {exc}", "bbox": "N/A"}


def inspect_netcdf(path: Path) -> dict[str, Any]:
    last_err = None
    for engine in ("netcdf4", "scipy", "h5netcdf", None):
        try:
            kwargs = {"engine": engine} if engine else {}
            with xr.open_dataset(path, **kwargs) as ds:
                dims = ", ".join(f"{k}={v}" for k, v in ds.sizes.items())
                vars_list = ", ".join(list(ds.data_vars.keys()))
                lat_name = next((c for c in ds.coords if "lat" in c.lower()), None)
                lon_name = next((c for c in ds.coords if "lon" in c.lower()), None)
                bbox = "N/A"
                if lat_name and lon_name:
                    lats = ds.coords[lat_name].values
                    lons = ds.coords[lon_name].values
                    bbox = format_bbox((float(lons.min()), float(lats.min()), float(lons.max()), float(lats.max())))
                    if len(lats) > 1 and len(lons) > 1:
                        dlat = abs(float(lats[1] - lats[0]))
                        dlon = abs(float(lons[1] - lons[0]))
                        dims += f" | res=({dlon:.4g} deg, {dlat:.4g} deg)"
                return {
                    "crs": ds.attrs.get("crs", "Geographic Lat/Lon (assumed EPSG:4326)"),
                    "metric": f"vars=[{vars_list}], dims=({dims})",
                    "bbox": bbox,
                }
        except Exception as exc:
            last_err = exc
    return {"crs": "Error", "metric": f"NetCDF open error: {last_err}", "bbox": "N/A"}


def build_vrt(vrt_path: Path, tiles: list[Path]) -> Path | None:
    """Build a valid GDAL VRT with paths relative to vrt_path.parent."""
    tiles = sorted(tiles)
    if not tiles:
        return None
    gdalbuildvrt = shutil.which("gdalbuildvrt")
    if gdalbuildvrt:
        vrt_path.unlink(missing_ok=True)
        subprocess.run([gdalbuildvrt, str(vrt_path), *[str(t) for t in tiles]], check=True)
        return vrt_path
    try:
        from osgeo import gdal  # type: ignore

        vrt_path.unlink(missing_ok=True)
        ds = gdal.BuildVRT(str(vrt_path), [str(t) for t in tiles])
        if ds is not None:
            ds.FlushCache()
            ds = None
            return vrt_path
    except ImportError:
        pass

    gdal_dtype_map = {
        "uint8": "Byte",
        "int8": "Int8",
        "uint16": "UInt16",
        "int16": "Int16",
        "uint32": "UInt32",
        "int32": "Int32",
        "float32": "Float32",
        "float64": "Float64",
    }

    metas = []
    for t in tiles:
        with rasterio.open(t) as src:
            rel_t = t.relative_to(vrt_path.parent).as_posix()
            metas.append({
                "rel": rel_t,
                "crs_wkt": src.crs.to_wkt() if src.crs else "",
                "res": src.res,
                "bounds": src.bounds,
                "width": src.width,
                "height": src.height,
                "count": src.count,
                "dtypes": src.dtypes,
                "nodata": src.nodata,
                "blockx": src.block_shapes[0][1] if src.block_shapes else 256,
                "blocky": src.block_shapes[0][0] if src.block_shapes else 256,
            })
    ref = metas[0]
    res_x, res_y = ref["res"]
    min_x = min(m["bounds"].left for m in metas)
    max_y = max(m["bounds"].top for m in metas)
    max_x = max(m["bounds"].right for m in metas)
    min_y = min(m["bounds"].bottom for m in metas)
    total_w = int(round((max_x - min_x) / res_x))
    total_h = int(round((max_y - min_y) / res_y))

    root_el = ET.Element("VRTDataset", rasterXSize=str(total_w), rasterYSize=str(total_h))
    if ref["crs_wkt"]:
        srs_el = ET.SubElement(root_el, "SRS", dataAxisToSRSAxisMapping="2,1")
        srs_el.text = ref["crs_wkt"]
    gt_el = ET.SubElement(root_el, "GeoTransform")
    gt_el.text = f" {min_x:.16g}, {res_x:.16g}, 0.0, {max_y:.16g}, 0.0, {-res_y:.16g}"

    for b_idx in range(1, ref["count"] + 1):
        dt = ref["dtypes"][b_idx - 1]
        nodata_val = ref["nodata"]
        if nodata_val is None and dt in ("float32", "float64"):
            nodata_val = float("nan")
        band_el = ET.SubElement(
            root_el,
            "VRTRasterBand",
            dataType=gdal_dtype_map.get(dt, "Float32"),
            band=str(b_idx),
        )
        if nodata_val is not None:
            nd_el = ET.SubElement(band_el, "NoDataValue")
            nd_el.text = "nan" if (isinstance(nodata_val, float) and nodata_val != nodata_val) else repr(nodata_val)
        for m in metas:
            src_el = ET.SubElement(band_el, "SimpleSource")
            fn_el = ET.SubElement(src_el, "SourceFilename", relativeToVRT="1")
            fn_el.text = m["rel"]
            sb_el = ET.SubElement(src_el, "SourceBand")
            sb_el.text = str(b_idx)
            ET.SubElement(
                src_el,
                "SourceProperties",
                RasterXSize=str(m["width"]),
                RasterYSize=str(m["height"]),
                DataType=gdal_dtype_map.get(m["dtypes"][b_idx - 1], "Float32"),
                BlockXSize=str(m["blockx"]),
                BlockYSize=str(m["blocky"]),
            )
            ET.SubElement(src_el, "SrcRect", xOff="0", yOff="0", xSize=str(m["width"]), ySize=str(m["height"]))
            dst_x = int(round((m["bounds"].left - min_x) / res_x))
            dst_y = int(round((max_y - m["bounds"].top) / res_y))
            ET.SubElement(src_el, "DstRect", xOff=str(dst_x), yOff=str(dst_y), xSize=str(m["width"]), ySize=str(m["height"]))

    tree = ET.ElementTree(root_el)
    ET.indent(tree, space="  ")
    tree.write(vrt_path, encoding="utf-8", xml_declaration=False)
    with rasterio.open(vrt_path) as check_ds:
        _ = check_ds.bounds
    return vrt_path


def rebuild_all_vrts() -> list[tuple[str, int, str]]:
    results = []
    cop_dir = sc.DEM_LC_DIR / "cop30"
    if cop_dir.exists():
        all_cop = sorted(cop_dir.glob("Copernicus_DSM_COG_10_*.tif"))
        if all_cop:
            v1 = build_vrt(sc.DEM_LC_DIR / "cop30_arunachal.vrt", all_cop)
            results.append(("cop30_arunachal.vrt", len(all_cop), "ok" if v1 else "fail"))
        us_tiles = [
            p for p in all_cop
            if any(tag in p.name for tag in ("N27_00_E094", "N27_00_E095", "N28_00_E094", "N28_00_E095", "N29_00_E094", "N29_00_E095"))
        ]
        if us_tiles:
            v2 = build_vrt(sc.DEM_LC_DIR / "cop30_upper_siang.vrt", us_tiles)
            results.append(("cop30_upper_siang.vrt", len(us_tiles), "ok" if v2 else "fail"))

    gee_pattern = re.compile(r"^(.+?)(?:-\d{6,12}-\d{6,12}|-\d{6,12}|_tile_?\d+|_\d+_\d+)$", re.IGNORECASE)
    for target_dir in (sc.DEM_LC_DIR, sc.AGRICULTURAL_DIR):
        groups: dict[str, list[Path]] = {}
        if target_dir.exists():
            for f in sorted(target_dir.glob("*.tif")):
                m = gee_pattern.match(f.stem)
                if m:
                    groups.setdefault(m.group(1), []).append(f)
        for prefix, tiles in sorted(groups.items()):
            vrt_path = target_dir / f"{prefix}.vrt"
            v = build_vrt(vrt_path, tiles)
            results.append((vrt_path.name, len(tiles), "ok" if v else "fail"))
    return results


def main(root_dir: str | Path | None = None) -> None:
    root = Path(root_dir).resolve() if root_dir else sc.ROOT
    scan_root = sc.DATA_ACTIVE if sc.DATA_ACTIVE.exists() else root

    vrt_res = rebuild_all_vrts()
    print(f"VRT mosaics rebuilt: {len(vrt_res)}", flush=True)
    for name, n_tiles, st in vrt_res:
        print(f"  - {name} ({n_tiles} tiles): {st}", flush=True)

    files: list[Path] = []
    gdb_dirs = sorted(
        p for p in scan_root.rglob("*.gdb")
        if p.is_dir() and (p / "gdb").is_file() and not any(part in SKIP_PARTS for part in p.relative_to(root).parts)
    )
    for p in sorted(scan_root.rglob("*")):
        rel_parts = p.relative_to(root).parts
        if any(part in SKIP_PARTS for part in rel_parts):
            continue
        if any(str(part).lower().endswith(".gdb") for part in rel_parts):
            continue
        if p.is_file() and p.suffix.lower() in TARGET_EXTS and p.stat().st_size > 0:
            files.append(p)

    all_entries = sorted(files + gdb_dirs, key=lambda x: str(x.relative_to(root)).lower())
    print(f"\nAudit Root: {scan_root}")
    print(f"Total active datasets audited: {len(all_entries)}\n")

    rows = []
    for entry in all_entries:
        rel = entry.relative_to(root)
        if entry.is_dir() and entry.suffix.lower() == ".gdb":
            ext = ".gdb"
            size_mb = sum(f.stat().st_size for f in entry.rglob("*") if f.is_file()) / (1024 * 1024)
            info = inspect_vector(str(entry))
        else:
            ext = entry.suffix.lower()
            size_mb = entry.stat().st_size / (1024 * 1024)
            if ext in {".tif", ".tiff", ".vrt"}:
                info = inspect_raster(entry)
            elif ext in {".gpkg", ".shp", ".geojson"}:
                info = inspect_vector(str(entry))
            elif ext == ".csv":
                info = inspect_csv(entry)
            elif ext == ".parquet":
                info = inspect_parquet(entry)
            elif ext == ".nc":
                info = inspect_netcdf(entry)
            else:
                info = {"crs": "N/A", "metric": "N/A", "bbox": "N/A"}

        rows.append({
            "file": str(rel),
            "ext": ext,
            "size_mb": f"{size_mb:.2f}",
            "crs": info["crs"],
            "metric": info["metric"],
            "bbox": info["bbox"],
        })

    print("| File / Dataset | Type | Size (MB) | CRS | Resolution / Count / Dimensions | Bounding Box (W, S, E, N) |")
    print("|---|---|---:|---|---|---|")
    for r in rows:
        print(f"| `{r['file']}` | {r['ext']} | {r['size_mb']} | {r['crs']} | {r['metric']} | {r['bbox']} |")


if __name__ == "__main__":
    main()
