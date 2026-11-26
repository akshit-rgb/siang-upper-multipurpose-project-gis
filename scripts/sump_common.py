"""
Shared constants, spatial helpers, and dataset discovery utilities
for the Siang Upper Multipurpose Project (SUMP) Policy Audit.
"""

from __future__ import annotations

from pathlib import Path
from typing import Iterable

ROOT = Path(__file__).resolve().parent.parent
DATA_ACTIVE = ROOT / "data_active"
BOUNDARIES_DIR = DATA_ACTIVE / "boundaries"
HYDROLOGY_DIR = DATA_ACTIVE / "hydrology"
HAZARDS_DIR = DATA_ACTIVE / "hazards"
DEM_LC_DIR = DATA_ACTIVE / "dem_and_landcover"
AGRICULTURAL_DIR = DATA_ACTIVE / "agricultural_data"
BUILDINGS_DIR = DATA_ACTIVE / "buildings_and_infra"
CACHE_DIR = DATA_ACTIVE / "_cache"
DATA_FETCHED = CACHE_DIR  # Alias for derived intermediate rasters

OUTPUTS = ROOT / "outputs"
MAPS_DIR = OUTPUTS / "maps"
CHARTS_DIR = OUTPUTS / "charts"
TABLES_DIR = OUTPUTS / "tables"

# Strict CRS standards
CRS_STATE = "EPSG:7757"   # WGS 84 / Arunachal Pradesh (metric)
CRS_SIANG = "EPSG:32646"  # WGS 84 / UTM Zone 46N (metric)
CRS_WGS84 = "EPSG:4326"   # Geographic (WorldPop native)

# Candidate dam pour point (Parong / Dite Dime / Ugeng corridor) & Yingkiong / Gelling refs
DAM_POUR_LON = 95.100
DAM_POUR_LAT = 28.496
YINGKIONG_LON = 95.044
YINGKIONG_LAT = 28.613
GELLING_LON = 94.960
GELLING_LAT = 29.170

# Installed capacity & engineering assumptions
SUMP_MW = 11000.0  # 11,000-11,200 MW; normalized per 1,000 MW (11.0 GW baseline)

# Bounding boxes (W, S, E, N) in EPSG:4326
ARUNACHAL_BBOX = (91.50, 26.60, 97.50, 29.55)
UPPER_SIANG_BBOX = (94.50, 27.80, 95.60, 29.20)

# ESA WorldCover 2021 v200 class mapping
WORLDCOVER_CLASSES = {
    10: "Tree cover",
    20: "Shrubland",
    30: "Grassland",
    40: "Cropland",
    50: "Built-up",
    60: "Bare / sparse vegetation",
    70: "Snow and ice",
    80: "Permanent water bodies",
    90: "Herbaceous wetland",
    95: "Mangroves",
    100: "Moss and lichen",
}

LOWER_BOUND_NOTE = (
    "Note: Remote biophysical totals represent a conservative lower-bound floor and exclude "
    "unmapped customary jhum shifting cultivation, Ayung community fisheries, Mithun free-range "
    "grazing commons, and sacred epum groves."
)

EXCLUDED_DIRS = {"outputs", "scripts", "_archive_zips", "_cache", "__pycache__"}


def ensure_output_dirs() -> None:
    for d in (OUTPUTS, MAPS_DIR, CHARTS_DIR, TABLES_DIR, CACHE_DIR, BUILDINGS_DIR, AGRICULTURAL_DIR):
        d.mkdir(parents=True, exist_ok=True)


def _is_valid_match(p: Path) -> bool:
    if not p.is_file():
        return False
    if any(part in EXCLUDED_DIRS for part in p.parts):
        return False
    if p.suffix.lower() == ".zip" or "_tmp_" in p.name.lower():
        return False
    return p.stat().st_size > 0


def find_first(patterns: Iterable[str], search_dirs: Iterable[Path] | None = None) -> Path | None:
    dirs = (
        list(search_dirs)
        if search_dirs
        else [BOUNDARIES_DIR, HYDROLOGY_DIR, HAZARDS_DIR, DEM_LC_DIR, AGRICULTURAL_DIR, BUILDINGS_DIR, DATA_ACTIVE, ROOT]
    )
    for d in dirs:
        if not d.exists():
            continue
        for pat in patterns:
            matches = sorted(m for m in d.rglob(pat) if _is_valid_match(m))
            if matches:
                return matches[0]
    return None


def find_vb_shapefile() -> Path:
    p = find_first(["vb_soi_ar.shp"], [BOUNDARIES_DIR, DATA_ACTIVE, ROOT])
    if p is None:
        raise FileNotFoundError("vb_soi_ar.shp not found in data_active/boundaries.")
    return p


def find_hydrorivers_gdb() -> Path:
    for base in (HYDROLOGY_DIR, DATA_ACTIVE, ROOT):
        if not base.exists():
            continue
        for p in sorted(base.rglob("HydroRIVERS_v10_as.gdb")):
            if any(part in EXCLUDED_DIRS for part in p.parts):
                continue
            if p.is_dir() and (p / "gdb").is_file():
                return p
    raise FileNotFoundError("Extracted HydroRIVERS_v10_as.gdb not found.")


def find_cop30_arunachal() -> Path:
    p = find_first(["cop30_arunachal.vrt", "*cop30*arunachal*.tif", "*COP30*.vrt"], [DEM_LC_DIR, DATA_ACTIVE])
    if p is None:
        raise FileNotFoundError("COP30 Arunachal DEM/VRT not found.")
    return p


def find_cop30_upper_siang() -> Path:
    p = find_first(["cop30_upper_siang.vrt", "cop30_arunachal.vrt"], [DEM_LC_DIR, DATA_ACTIVE])
    if p is None:
        return find_cop30_arunachal()
    return p


def find_worldpop_2026() -> Path | None:
    return find_first(["Arunachal_WorldPop_2026_CN_100m.tif", "*WorldPop*2026*.tif", "*worldpop*2026*.tif"], [DEM_LC_DIR, DATA_ACTIVE])


def find_wdpa_sanctuaries() -> Path | None:
    return find_first(
        ["arunachal_wdpa_gatishakti.gpkg", "Arunachal_WDPA_Sanctuaries_2026.shp", "*WDPA*Sanctuar*.shp", "*WDPA*.gpkg"],
        [BOUNDARIES_DIR, DEM_LC_DIR, DATA_ACTIVE],
    )


def find_hydrobasins(level: int = 6) -> Path | None:
    return find_first([f"Arunachal_HydroBASINS_L{level}.shp", f"*HydroBASINS*L{level}*.shp"], [HYDROLOGY_DIR, DEM_LC_DIR, DATA_ACTIVE])


def find_sword_reaches() -> Path | None:
    return find_first(["Arunachal_SWORD_Reaches.shp", "*SWORD*.shp"], [HYDROLOGY_DIR, DATA_ACTIVE])


def find_viirs_ntl() -> Path | None:
    return find_first(["AP_VIIRS_NTL_2025_2026_500m.tif", "*VIIRS*NTL*.tif", "*viirs*.tif"], [DEM_LC_DIR, DATA_ACTIVE])


def find_dynamic_world() -> Path | None:
    return find_first(["AP_DynamicWorld_Dry2526_30m.vrt", "AP_DynamicWorld_Dry2526_30m*.tif", "*DynamicWorld*.vrt", "*DynamicWorld*.tif"], [AGRICULTURAL_DIR, DEM_LC_DIR, DATA_ACTIVE])


def find_s2_ndwi() -> Path | None:
    return find_first(["AP_S2_NDWI_DryJanFeb_2020_2026_30m.vrt", "AP_S2_NDWI_DryJanFeb_2020_2026_30m*.tif", "*S2_NDWI*.vrt", "*S2_NDWI*.tif"], [DEM_LC_DIR, DATA_ACTIVE])


def find_s1_monsoon() -> Path | None:
    return find_first(
        ["s1_rtc_monsoon_arunachal_db_90m.tif", "AP_S1_VV_Monsoon_2020_2026_30m.vrt", "AP_S1_VV_Monsoon_2020_2026_30m*.tif", "*S1_VV_Monsoon*.vrt", "*S1_VV_Monsoon*.tif"],
        [DEM_LC_DIR, DATA_ACTIVE],
    )


def find_s1_dry() -> Path | None:
    return find_first(
        ["s1_rtc_dry_arunachal_db_90m.tif", "AP_S1_VV_Dry_2025_2026_30m.vrt", "AP_S1_VV_Dry_2025_2026_30m*.tif", "*S1_VV_Dry*.vrt", "*S1_VV_Dry*.tif"],
        [DEM_LC_DIR, DATA_ACTIVE],
    )


def find_jrc_gsw(layer: str = "occurrence") -> Path | None:
    return find_first([f"jrc_gsw_{layer}_arunachal.tif", f"*jrc_gsw*{layer}*.tif"], [DEM_LC_DIR, DATA_ACTIVE])


def find_arunachal_dedup_buildings() -> Path | None:
    return find_first(["deduplicated_buildings_arunachal.gpkg", "overture_buildings_arunachal.gpkg"], [BUILDINGS_DIR, DATA_ACTIVE])


def find_open_buildings() -> Path | None:
    return find_first(
        [
            "opengeos_buildings_siang_corridor.gpkg",
            "*opengeos_buildings*.gpkg",
            "*open_buildings*upper_siang*.gpkg",
            "*open_buildings*.gpkg",
            "*open_buildings*.parquet",
        ],
        [BUILDINGS_DIR, DATA_ACTIVE],
    )


def find_deduplicated_buildings() -> Path | None:
    return find_first(["deduplicated_buildings_siang_corridor.gpkg"], [BUILDINGS_DIR, DATA_ACTIVE])
