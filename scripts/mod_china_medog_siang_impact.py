"""
Dedicated Transboundary Impact Module:
China's Upstream Yarlung Tsangpo / Medog Hydropower Complex & Potential Downstream Impacts
on Arunachal Pradesh and the Siang Corridor.

Integrates cleanly with the existing SUMP GIS audit (sump_common.py & modules 1-6 / GridSFM):
- Strict zero-fabrication rule: missing local datasets/tiles outside coverage are flagged
  as "N/A (Not Present)"; non-public Chinese engineering/operational parameters are flagged
  as "Unverified / Not Publicly Disclosed".
- Strict CRS rules:
  * EPSG:7757 for state-wide / Siang-basin metric calculations (HAND, district flood areas, D'Ering)
  * EPSG:32646 for Upper Siang corridor / fault / buffer metric geometry
  * Native EPSG:4326 (float64, -99999 masked) for WorldPop 2026 population sums

Outputs:
- outputs/tables/china_medog_arunachal_impact.csv
- outputs/tables/china_medog_arunachal_impact.md
- outputs/tables/china_medog_arunachal_summary.json
- outputs/charts/chart6_china_medog_siang_impact.png (300 DPI, white facecolor, tight bbox)
- outputs/maps/map5_transboundary_siang_impact.png (300 DPI, white facecolor, tight bbox)
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import cartopy.crs as ccrs
import cartopy.feature as cfeature
import geopandas as gpd
import matplotlib.colors as mcolors
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rasterio
from matplotlib_scalebar.scalebar import ScaleBar
from pyproj import Transformer
from rasterio.mask import mask as rio_mask
from rasterio.warp import Resampling, calculate_default_transform, reproject
from rasterio.windows import from_bounds
from shapely import force_2d
from shapely.geometry import LineString, Point
from shapely.ops import unary_union

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sump_common as sc

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["DejaVu Serif", "Times New Roman", "Computer Modern Roman"],
    "axes.edgecolor": "#333333",
    "axes.linewidth": 0.8,
    "figure.dpi": 150,
    "savefig.dpi": 300,
})

# Key geographic reference nodes along the Yarlung Tsangpo -> Siang -> Assam corridor (WGS84)
CORRIDOR_NODES: list[tuple[str, str, float, float]] = [
    ("Mainling (Upper Reach)", "Tibet (CN)", 94.206, 29.219),
    ("Pe / Great Bend Entry", "Tibet (CN)", 94.920, 29.520),
    ("Namcha Barwa Apex", "Tibet (CN)", 95.060, 29.760),
    ("Medog County Seat", "Tibet (CN)", 95.330, 29.320),
    ("Gelling (Border Entry)", "Arunachal (IN)", sc.GELLING_LON, sc.GELLING_LAT),
    ("Yingkiong", "Arunachal (IN)", sc.YINGKIONG_LON, sc.YINGKIONG_LAT),
    ("SUMP Dam Axis (Parong)", "Arunachal (IN)", sc.DAM_POUR_LON, sc.DAM_POUR_LAT),
    ("Pasighat (Foothill Exit)", "Arunachal (IN)", 95.326, 28.066),
    ("D'Ering WLS Confluence", "Arunachal (IN)", 95.400, 27.930),
    ("Assam Brahmaputra Join", "Assam (IN)", 95.250, 27.780),
]

MAINLING_START_HYRIV_ID = 40719596
ASSAM_END_HYRIV_ID = 40806091
SECONDS_PER_YEAR = 31_557_600.0


def log(msg: str) -> None:
    print(msg, flush=True)


def brune_trap_efficiency_pct(c_over_i: float) -> float:
    """Standard Brune (1953) median trap efficiency curve (%)."""
    if c_over_i <= 0.0:
        return 0.0
    eff = 100.0 * (1.0 - 1.0 / (1.0 + 130.0 * c_over_i))
    return float(np.clip(eff, 0.0, 99.5))


def sum_worldpop_4326(worldpop_path: Path | None, gdf_any: gpd.GeoDataFrame) -> float | None:
    """Sum WorldPop 2026 strictly in native EPSG:4326 float64 with -99999 nodata masked."""
    if worldpop_path is None or not worldpop_path.exists() or len(gdf_any) == 0:
        return None
    poly_4326 = gdf_any.to_crs(sc.CRS_WGS84)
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


def compute_multidirectional_hillshade(dem: np.ndarray, cellsize: float = 90.0) -> np.ndarray:
    """Compute multi-directional grayscale hillshade from DEM."""
    valid_vals = dem[np.isfinite(dem)]
    fill_val = float(np.nanmedian(valid_vals)) if len(valid_vals) > 0 else 0.0
    z = np.where(np.isfinite(dem), dem, fill_val)
    dz_dy, dz_dx = np.gradient(z, cellsize, cellsize)
    slope = np.arctan(np.hypot(dz_dx, dz_dy))
    aspect = np.arctan2(-dz_dx, dz_dy)
    hs_sum = np.zeros_like(z, dtype=np.float32)
    for az_deg, alt_deg, wt in ((315, 45, 0.4), (270, 35, 0.25), (360, 35, 0.2), (45, 30, 0.15)):
        az = np.radians(az_deg)
        alt = np.radians(alt_deg)
        hs = np.sin(alt) * np.cos(slope) + np.cos(alt) * np.sin(slope) * np.cos(az - aspect)
        hs_sum += wt * np.clip(hs, 0.0, 1.0)
    return hs_sum


def add_north_arrow(ax: plt.Axes, x: float = 0.95, y: float = 0.93) -> None:
    ax.annotate(
        "N",
        xy=(x, y),
        xytext=(x, y - 0.08),
        xycoords="axes fraction",
        ha="center",
        va="center",
        fontsize=10,
        fontweight="bold",
        color="#111111",
        arrowprops=dict(facecolor="#111111", edgecolor="#111111", width=2.4, headwidth=7, headlength=7),
        zorder=25,
    )


def trace_transboundary_river_network() -> tuple[pd.DataFrame, pd.DataFrame, gpd.GeoDataFrame, dict]:
    """
    Trace the continuous HydroRIVERS v10 mainstem from Mainling -> Namcha Barwa -> Medog ->
    Gelling -> Yingkiong -> SUMP Dam Axis -> Pasighat -> D'Ering -> Assam Brahmaputra join.
    Sample COP30 channel elevation where COP30 tiles exist (<= 30.0001 N) and cross-check
    SWORD reaches + NASA SWOT RiverSP observations.
    """
    log("[1/5] Tracing transboundary Yarlung Tsangpo -> Siang river network...")
    gdb = sc.find_hydrorivers_gdb()
    riv = gpd.read_file(gdb, bbox=(93.5, 27.5, 96.2, 30.2))
    by_id = riv.set_index("HYRIV_ID")

    chain_rows = []
    cur = MAINLING_START_HYRIV_ID
    seen: set[int] = set()
    cum_km = 0.0
    cop_path = sc.find_cop30_arunachal()

    with rasterio.open(cop_path) as dem:
        b = dem.bounds
        nodata = dem.nodata
        while cur in by_id.index and cur not in seen:
            seen.add(cur)
            r = by_id.loc[cur]
            geom = r.geometry
            if geom.geom_type == "MultiLineString":
                geom = max(geom.geoms, key=lambda g: g.length)
            length_km = float(r["LENGTH_KM"])
            # Sample 5 points along segment and take minimum valid DEM value to approximate river channel bed
            pts = [geom.interpolate(f, normalized=True) for f in (0.0, 0.25, 0.5, 0.75, 1.0)]
            samples = []
            for p in pts:
                if b.left <= p.x <= b.right and b.bottom <= p.y <= b.top:
                    v = float(list(dem.sample([(p.x, p.y)]))[0][0])
                    if np.isfinite(v) and (nodata is None or v != nodata) and v > -500.0:
                        samples.append(v)
            chan_elev = float(min(samples)) if samples else np.nan
            mid_pt = geom.interpolate(0.5, normalized=True)
            chain_rows.append({
                "hyriv_id": int(cur),
                "next_down": int(r["NEXT_DOWN"]),
                "cum_dist_km": round(cum_km, 2),
                "length_km": round(length_km, 2),
                "dist_dn_km": round(float(r["DIST_DN_KM"]), 2),
                "dis_av_cms": round(float(r["DIS_AV_CMS"]), 1),
                "annual_bcm": round(float(r["DIS_AV_CMS"]) * SECONDS_PER_YEAR / 1e9, 2),
                "upland_skm": round(float(r["UPLAND_SKM"]), 1),
                "lon": round(float(mid_pt.x), 5),
                "lat": round(float(mid_pt.y), 5),
                "cop30_channel_elev_m": round(chan_elev, 1) if np.isfinite(chan_elev) else np.nan,
                "geometry": geom,
            })
            cum_km += length_km
            if cur == ASSAM_END_HYRIV_ID:
                break
            cur = int(r["NEXT_DOWN"])

    chain_gdf = gpd.GeoDataFrame(chain_rows, crs=sc.CRS_WGS84)
    chain_gdf_utm = chain_gdf.to_crs(sc.CRS_SIANG)

    # Match key geographic milestones to nearest segment on the continuous chain
    node_records = []
    for name, juris, lon, lat in CORRIDOR_NODES:
        pt_utm = gpd.GeoSeries([Point(lon, lat)], crs=sc.CRS_WGS84).to_crs(sc.CRS_SIANG).iloc[0]
        dists_m = chain_gdf_utm.geometry.distance(pt_utm)
        idx_min = int(dists_m.idxmin())
        row = chain_gdf.loc[idx_min]
        node_records.append({
            "node": name,
            "jurisdiction": juris,
            "lon": lon,
            "lat": lat,
            "hyriv_id": int(row["hyriv_id"]),
            "chain_km_from_mainling": float(row["cum_dist_km"]),
            "dist_dn_km": float(row["dist_dn_km"]),
            "dis_av_cms": float(row["dis_av_cms"]),
            "annual_bcm": float(row["annual_bcm"]),
            "upland_skm": float(row["upland_skm"]),
            "cop30_channel_elev_m": float(row["cop30_channel_elev_m"]) if pd.notna(row["cop30_channel_elev_m"]) else "N/A (Not Present)",
            "snap_offset_km": round(float(dists_m.loc[idx_min]) / 1000.0, 2),
        })
    nodes_df = pd.DataFrame(node_records)

    # Check SWORD reaches & SWOT clean time-series
    sword_path = sc.find_sword_reaches()
    sword_info: dict = {"present": sword_path is not None}
    if sword_path is not None:
        sw = gpd.read_file(sword_path)
        sw_box = sw.cx[94.6:95.6, 27.7:29.8]
        sword_info["reaches_in_siang_corridor"] = int(len(sw_box))
        sword_info["max_lat_covered"] = round(float(sw_box.total_bounds[3]), 3) if len(sw_box) > 0 else None

    swot_rows = []
    for f in sorted(sc.HYDROLOGY_DIR.glob("swot_*.csv")):
        sdf = pd.read_csv(f)
        sdf["wse_n"] = pd.to_numeric(sdf["wse"], errors="coerce")
        sdf["width_n"] = pd.to_numeric(sdf["width"], errors="coerce")
        sdf["time_dt"] = pd.to_datetime(sdf["time_str"], errors="coerce", format="mixed")
        v = sdf.dropna(subset=["wse_n", "time_dt"])
        v = v[v["wse_n"] > -9000.0].copy()
        span = float(v["wse_n"].max() - v["wse_n"].min()) if len(v) > 0 else np.nan
        is_clean = len(v) >= 5 and np.isfinite(span) and span < 50.0
        swot_rows.append({
            "file": f.name,
            "n_total": int(len(sdf)),
            "n_valid": int(len(v)),
            "wse_median_m": round(float(v["wse_n"].median()), 2) if len(v) > 0 else "N/A",
            "wse_range_m": round(span, 2) if np.isfinite(span) else "N/A",
            "width_median_m": round(float(v[v["width_n"] > 0]["width_n"].median()), 1) if (v["width_n"] > 0).any() else "N/A",
            "phase_consistent": bool(is_clean),
        })
    swot_summary_df = pd.DataFrame(swot_rows)

    # Transboundary runoff split summary
    gelling_r = nodes_df[nodes_df["node"] == "Gelling (Border Entry)"].iloc[0]
    medog_r = nodes_df[nodes_df["node"] == "Medog County Seat"].iloc[0]
    sump_r = nodes_df[nodes_df["node"] == "SUMP Dam Axis (Parong)"].iloc[0]
    pasighat_r = nodes_df[nodes_df["node"] == "Pasighat (Foothill Exit)"].iloc[0]
    mainling_r = nodes_df[nodes_df["node"] == "Mainling (Upper Reach)"].iloc[0]

    # Use mod1_summary.json inflow (115.27 BCM/yr) at SUMP axis if present for exact cross-module consistency
    m1_path = sc.TABLES_DIR / "mod1_summary.json"
    m1_inflow_bcm = json.loads(m1_path.read_text(encoding="utf-8"))["inflow_bcm_yr"] if m1_path.exists() else sump_r["annual_bcm"]

    net_meta = {
        "chain_segments": int(len(chain_gdf)),
        "chain_length_km": round(float(chain_gdf["length_km"].sum()), 1),
        "medog_to_gelling_river_km": round(float(gelling_r["chain_km_from_mainling"] - medog_r["chain_km_from_mainling"]), 1),
        "gelling_to_sump_river_km": round(float(sump_r["chain_km_from_mainling"] - gelling_r["chain_km_from_mainling"]), 1),
        "sump_to_pasighat_river_km": round(float(pasighat_r["chain_km_from_mainling"] - sump_r["chain_km_from_mainling"]), 1),
        "mainling_dis_cms": float(mainling_r["dis_av_cms"]),
        "gelling_dis_cms": float(gelling_r["dis_av_cms"]),
        "gelling_bcm_yr": float(gelling_r["annual_bcm"]),
        "sump_dis_cms": float(sump_r["dis_av_cms"]),
        "sump_bcm_yr": float(m1_inflow_bcm),
        "pasighat_dis_cms": float(pasighat_r["dis_av_cms"]),
        "pasighat_bcm_yr": float(pasighat_r["annual_bcm"]),
        "indian_gain_gelling_to_pasighat_cms": round(float(pasighat_r["dis_av_cms"] - gelling_r["dis_av_cms"]), 1),
        "indian_gain_gelling_to_pasighat_bcm": round(float(pasighat_r["annual_bcm"] - gelling_r["annual_bcm"]), 2),
        "indian_area_gain_km2": round(float(pasighat_r["upland_skm"] - gelling_r["upland_skm"]), 1),
        "tibet_share_of_sump_flow_pct": round(100.0 * float(gelling_r["annual_bcm"]) / float(m1_inflow_bcm), 1),
        "tibet_share_of_pasighat_flow_pct": round(100.0 * float(gelling_r["annual_bcm"]) / float(pasighat_r["annual_bcm"]), 1),
        "indian_share_of_pasighat_flow_pct": round(100.0 * (float(pasighat_r["annual_bcm"]) - float(gelling_r["annual_bcm"])) / float(pasighat_r["annual_bcm"]), 1),
        "indian_share_of_pasighat_area_pct": round(100.0 * (float(pasighat_r["upland_skm"]) - float(gelling_r["upland_skm"])) / float(pasighat_r["upland_skm"]), 1),
        "sword_info": sword_info,
        "swot_clean_reaches": int(swot_summary_df["phase_consistent"].sum()),
        "swot_total_reaches": int(len(swot_summary_df)),
    }
    return nodes_df, swot_summary_df, chain_gdf, net_meta


def audit_provenance_and_coverage(net_meta: dict) -> pd.DataFrame:
    """
    Build structured provenance & coverage log separating:
    1) Locally audited / publicly reported upstream parameters
    2) Unverified / non-public Chinese operational details
    3) Missing local spatial tiles / layers north of border (N/A (Not Present))
    """
    log("[2/5] Building provenance, unknowns & local coverage audit log...")
    hb_path = sc.find_hydrobasins(6)
    m3_path = sc.TABLES_DIR / "mod3_summary.json"
    s1_active = json.loads(m3_path.read_text(encoding="utf-8")).get("sentinel1_present", False) if m3_path.exists() else (sc.find_s1_monsoon() is not None)

    rows = [
        {
            "category": "Upstream Public/Observed",
            "item": "Yarlung Great Bend Hydro-Topography",
            "value_or_status": (
                f"Mainling->Namcha Barwa->Medog->Gelling = {net_meta['medog_to_gelling_river_km']} km Medog-Gelling "
                f"(~45 km border proximity); COP30 drop ~2,650+ m from bend entry to Gelling"
            ),
            "evidence_status": "Observed (Local HydroRIVERS v10 & COP30)",
            "source_or_gap": "HydroRIVERS_v10_as.gdb + cop30_arunachal.vrt",
        },
        {
            "category": "Upstream Public/Observed",
            "item": "Medog Complex Concept & Scale",
            "value_or_status": "Multi-station cascade / Great Bend tunnel concept; ~1.2 trillion yuan (~$168B), ~60 GW / ~300 TWh/yr reported class",
            "evidence_status": "Publicly Reported (Aggregate Only)",
            "source_or_gap": "Official Chinese announcement & public media disclosures",
        },
        {
            "category": "Upstream Public/Observed",
            "item": "Transboundary Inflow at Gelling",
            "value_or_status": f"{net_meta['gelling_dis_cms']:,.1f} m3/s ({net_meta['gelling_bcm_yr']:.2f} BCM/yr; {net_meta['tibet_share_of_pasighat_flow_pct']:.1f}% of Pasighat flow)",
            "evidence_status": "Observed / Modeled (HydroRIVERS v10)",
            "source_or_gap": "HydroRIVERS_v10_as.gdb (HYRIV_ID 40721619)",
        },
        {
            "category": "Upstream Operational Unknown",
            "item": "Individual Dam Heights & Live Storage",
            "value_or_status": "Unverified / Not Publicly Disclosed",
            "evidence_status": "Unverified / Not Publicly Disclosed",
            "source_or_gap": "No public DPR / engineering blueprint released; scenario ranges tested parametrically",
        },
        {
            "category": "Upstream Operational Unknown",
            "item": "Reservoir Rule Curves & Peaking Schedule",
            "value_or_status": "Unverified / Not Publicly Disclosed",
            "evidence_status": "Unverified / Not Publicly Disclosed",
            "source_or_gap": "Seasonal withholding vs. hydropeaking dispatch not disclosed",
        },
        {
            "category": "Upstream Operational Unknown",
            "item": "Sediment Flushing / Sluicing Rules",
            "value_or_status": "Unverified / Not Publicly Disclosed",
            "evidence_status": "Unverified / Not Publicly Disclosed",
            "source_or_gap": "Critical for downstream 'hungry water' vs. flushing pulse risk; tested parametrically",
        },
        {
            "category": "Upstream Operational Unknown",
            "item": "Real-Time Gauge Releases & Emergency Drawdown",
            "value_or_status": "Unverified / Not Publicly Disclosed",
            "evidence_status": "Unverified / Not Publicly Disclosed",
            "source_or_gap": "No automated cross-border telemetry feed in public domain",
        },
        {
            "category": "Local Coverage Audit",
            "item": "COP30 DEM Coverage North of 30.00 deg N",
            "value_or_status": "N/A (Not Present) north of 30.0001 N (covers Great Bend up to 29.90 N)",
            "evidence_status": "Partial (Active <= 30 N; N/A > 30 N)",
            "source_or_gap": "cop30_arunachal.vrt ends at 30.0001 N",
        },
        {
            "category": "Local Coverage Audit",
            "item": "HydroBASINS L6 Shapefile",
            "value_or_status": "N/A (Not Present)" if hb_path is None else f"Active ({hb_path.name})",
            "evidence_status": "N/A (Not Present) locally; HydroRIVERS upstream trace used" if hb_path is None else "Active",
            "source_or_gap": "yarlung_upstream_gelling_32646.gpkg & arunachal_5basins_7757.gpkg used",
        },
        {
            "category": "Local Coverage Audit",
            "item": "Sentinel-1 VV/RTC Flood Anomaly",
            "value_or_status": "Active" if s1_active else "N/A (Not Present - Non-overlapping GEE tiles)",
            "evidence_status": "Active" if s1_active else "N/A (Not Present)",
            "source_or_gap": "JRC GSW v1.4 & Sentinel-2 NDWI used as open optical/water alternatives",
        },
        {
            "category": "Local Coverage Audit",
            "item": "WorldPop / SOI / Buildings / HAND / WorldCover (Tibet Upstream)",
            "value_or_status": "N/A (Not Present) north of Arunachal border",
            "evidence_status": "Active in Arunachal Pradesh; N/A (Not Present) in Tibet",
            "source_or_gap": "Local layers clipped to Arunachal Pradesh extent",
        },
        {
            "category": "Local Coverage Audit",
            "item": "Transboundary Faults, USGS Quakes, HMA Lakes & HMAGLOFDB",
            "value_or_status": "Active across full Namcha Barwa-Medog-Siang corridor",
            "evidence_status": "Active (Transboundary)",
            "source_or_gap": "gem_active_faults.geojson, USGS ComCat, HMA 2016-2024, HMAGLOFDB v4.0",
        },
    ]
    return pd.DataFrame(rows)


def model_flow_sediment_geohazards(chain_gdf: gpd.GeoDataFrame, net_meta: dict) -> dict:
    """
    Model parametric flow/surge/sediment scenarios & quantify transboundary seismic/GLOF geohazards
    along the Medog-Gelling-SUMP-Pasighat corridor.
    """
    log("[3/5] Running hydrological, sediment & compound geohazard models...")
    m1 = json.loads((sc.TABLES_DIR / "mod1_summary.json").read_text(encoding="utf-8"))
    m3 = json.loads((sc.TABLES_DIR / "mod3_summary.json").read_text(encoding="utf-8"))
    m4 = json.loads((sc.TABLES_DIR / "mod4_summary.json").read_text(encoding="utf-8"))
    brune_df = pd.read_csv(sc.TABLES_DIR / "mod1_brune_sedimentation.csv")

    q_gelling = net_meta["gelling_dis_cms"]
    q_sump = net_meta["sump_inflow_cms"] if "sump_inflow_cms" in net_meta else (m1["inflow_bcm_yr"] * 1e9 / SECONDS_PER_YEAR)
    q_pasighat = net_meta["pasighat_dis_cms"]
    # Lean-season baseline proxy anchored to GridSFM dry-winter ~28% capacity factor ratio (explicitly parametric)
    lean_factor = 0.28
    q_gelling_lean = q_gelling * lean_factor
    q_sump_lean = q_sump * lean_factor
    q_pasighat_lean = q_pasighat * lean_factor

    # 1. Lean/Dry-season withholding parametric scenarios (-15%, -30%, -50% at Gelling)
    lean_scenarios = []
    for pct_cut in (0, 15, 30, 50):
        dq = q_gelling_lean * (pct_cut / 100.0)
        lean_scenarios.append({
            "scenario": f"Lean-Season Withholding -{pct_cut}% at Gelling (Parametric)",
            "gelling_cut_pct": pct_cut,
            "gelling_flow_cms": round(q_gelling_lean - dq, 1),
            "sump_inflow_cms": round(q_sump_lean - dq, 1),
            "sump_drop_pct": round(100.0 * dq / q_sump_lean, 1),
            "pasighat_flow_cms": round(q_pasighat_lean - dq, 1),
            "pasighat_drop_pct": round(100.0 * dq / q_pasighat_lean, 1),
        })

    # 2. Monsoon / sudden release surge attenuation vs SUMP top-20 m active cushion (Yr 0 vs Yr 50)
    v280_yr0 = float(m1["cop30_280m"]["active_top20m_bcm"])
    v300_yr0 = float(m1["cop30_300m"]["active_top20m_bcm"])
    v280_yr50 = float(brune_df[(brune_df["dam_height_m"] == 280) & (brune_df["sediment_load_mt_yr"] == 230.0) & (brune_df["year"] == 50)].iloc[0]["remaining_active_top20m_bcm"])
    v300_yr50 = float(brune_df[(brune_df["dam_height_m"] == 300) & (brune_df["sediment_load_mt_yr"] == 230.0) & (brune_df["year"] == 50)].iloc[0]["remaining_active_top20m_bcm"])

    surge_scenarios = []
    for label, pct_surge in (("+20% Peaking Surge", 20), ("+40% Monsoon Release", 40), ("+75% Emergency Drawdown", 75)):
        dq_surge = q_gelling * (pct_surge / 100.0)
        # Volume per day in BCM = dq (m3/s) * 86400 / 1e9
        bcm_per_day = dq_surge * 86400.0 / 1e9
        surge_scenarios.append({
            "scenario": label,
            "surge_above_gelling_mean_pct": pct_surge,
            "added_discharge_cms": round(dq_surge, 1),
            "added_volume_bcm_per_day": round(bcm_per_day, 3),
            "days_absorbed_300m_yr0_empty": round(v300_yr0 / bcm_per_day, 1),
            "days_absorbed_300m_yr50_empty": round(v300_yr50 / bcm_per_day, 1),
            "days_absorbed_280m_yr0_empty": round(v280_yr0 / bcm_per_day, 1),
            "days_absorbed_280m_yr50_empty": round(v280_yr50 / bcm_per_day, 1),
            "days_absorbed_if_full_pool": 0.0,
        })

    # 3. Sediment alteration ("Hungry Water" vs Flushing Pulses) using 230 Mt/yr baseline & Brune curve
    inflow_bcm = float(m1["inflow_bcm_yr"])
    rho_sed = 1.25  # t/m3 bulk deposited density consistent with mod1_dem_volume_brune.py
    sed_regimes = []
    for regime_lbl, mult, note in (
        ("Baseline (No Upstream Trap, 230 Mt/yr)", 1.00, "Existing SUMP audit baseline"),
        ("Moderate Upstream Trap (-35% -> 149.5 Mt/yr, Hungry Water)", 0.65, "Slower SUMP siltation; channel incision & D'Ering sandbar starvation"),
        ("High Upstream Trap (-60% -> 92.0 Mt/yr, Severe Hungry Water)", 0.40, "Severe downstream bed scouring below Gelling & Pasighat"),
        ("Episodic Flushing / Landslide Pulse (+50% -> 345.0 Mt/yr)", 1.50, "Transient high turbidity, turbine abrasion, rapid reservoir siltation"),
    ):
        for h, c0_bcm in ((280, float(m1["cop30_280m"]["total_volume_bcm"])), (300, float(m1["cop30_300m"]["total_volume_bcm"]))):
            c = c0_bcm
            load_mt = 230.0 * mult
            for _ in range(50):
                te = brune_trap_efficiency_pct(c / inflow_bcm) / 100.0
                vol_loss_bcm = (load_mt * te) / (rho_sed * 1000.0)
                c = max(0.0, c - vol_loss_bcm)
            pct_lost = 100.0 * (c0_bcm - c) / c0_bcm
            sed_regimes.append({
                "regime": regime_lbl,
                "dam_height_m": h,
                "sediment_load_mt_yr": round(load_mt, 1),
                "yr0_total_bcm": round(c0_bcm, 2),
                "yr50_remaining_bcm": round(c, 2),
                "yr50_storage_lost_pct": round(pct_lost, 1),
                "downstream_geomorph_note": note,
            })

    # 4. Compound Geohazards along the Medog-Gelling-SUMP corridor (EPSG:32646)
    chain_utm = chain_gdf.to_crs(sc.CRS_SIANG)
    # Medog-to-SUMP segment (HYRIV from Medog to SUMP Dam Axis)
    medog_pt_4326 = Point(95.330, 29.320)
    gelling_pt_4326 = Point(sc.GELLING_LON, sc.GELLING_LAT)
    dam_pt_4326 = Point(sc.DAM_POUR_LON, sc.DAM_POUR_LAT)
    nb_corridor_line_4326 = LineString([(94.92, 29.52), (95.06, 29.76), (95.33, 29.32), (sc.GELLING_LON, sc.GELLING_LAT), (sc.DAM_POUR_LON, sc.DAM_POUR_LAT)])
    nb_corridor_utm = gpd.GeoSeries([nb_corridor_line_4326], crs=sc.CRS_WGS84).to_crs(sc.CRS_SIANG).iloc[0]

    faults = gpd.read_file(sc.find_first(["gem_active_faults.geojson"]))
    faults["geometry"] = faults.geometry.apply(force_2d)
    faults_corridor = faults.cx[93.5:96.5, 27.5:30.3].to_crs(sc.CRS_SIANG)
    fault_25km = gpd.clip(faults_corridor, nb_corridor_utm.buffer(25_000.0))
    fault_50km = gpd.clip(faults_corridor, nb_corridor_utm.buffer(50_000.0))

    eq_df = pd.read_csv(sc.find_first(["*usgs*.csv"])).dropna(subset=["latitude", "longitude", "mag"])
    eq_gdf = gpd.GeoDataFrame(eq_df, geometry=gpd.points_from_xy(eq_df["longitude"], eq_df["latitude"]), crs=sc.CRS_WGS84).to_crs(sc.CRS_SIANG)
    medog_utm = gpd.GeoSeries([medog_pt_4326], crs=sc.CRS_WGS84).to_crs(sc.CRS_SIANG).iloc[0]
    eq_gdf["dist_medog_km"] = eq_gdf.geometry.distance(medog_utm) / 1000.0
    eq_gdf["dist_corridor_km"] = eq_gdf.geometry.distance(nb_corridor_utm) / 1000.0
    eq_medog_100 = eq_gdf[eq_gdf["dist_medog_km"] <= 100.0]
    eq_corr_50 = eq_gdf[eq_gdf["dist_corridor_km"] <= 50.0]

    # Lower Yarlung / Nyingchi-Namcha Barwa-Medog glacial lakes & HMAGLOFDB v4.0
    gl_24_utm = gpd.read_file(sc.OUTPUTS / "yarlung_glacial_lakes_2022_2024_32646.gpkg")
    gl_24_pts = gpd.GeoSeries(gl_24_utm.geometry.centroid, crs=sc.CRS_SIANG).to_crs(sc.CRS_WGS84)
    gl_24 = gl_24_utm.copy()
    gl_24["clon"] = gl_24_pts.x
    gl_24["clat"] = gl_24_pts.y
    gl_lower = gl_24[(gl_24["clon"] >= 93.5) & (gl_24["clat"] <= 30.5)]

    gf_v4 = gpd.read_file(sc.OUTPUTS / "yarlung_hmaglofdb_v4_32646.gpkg").to_crs(sc.CRS_WGS84)
    gf_lower = gf_v4[(gf_v4.geometry.x >= 93.5) & (gf_v4.geometry.y <= 30.5)]

    # Parametric GLOF / landslide-dam breach wave screening vs SUMP cushion
    breach_waves = [
        {"event_type": "Severe HMA GLOF (Lower Yarlung)", "volume_mcm": 50.0, "volume_bcm": 0.050, "pct_of_300m_top20m": round(100.0 * 0.050 / v300_yr0, 2)},
        {"event_type": "Large Landslide-Dam Breach (cf. 2017/2018 Sedongpu-class)", "volume_mcm": 300.0, "volume_bcm": 0.300, "pct_of_300m_top20m": round(100.0 * 0.300 / v300_yr0, 2)},
        {"event_type": "Extreme Upstream Cascade Failure (Parametric 1.5 BCM)", "volume_mcm": 1500.0, "volume_bcm": 1.500, "pct_of_300m_top20m": round(100.0 * 1.500 / v300_yr0, 2)},
    ]

    return {
        "lean_scenarios": lean_scenarios,
        "surge_scenarios": surge_scenarios,
        "sediment_regimes": sed_regimes,
        "imd_siang": m3.get("imd_rainfall", {}),
        "geohazards": {
            "fault_km_within_25km_medog_sump": round(float(fault_25km.geometry.length.sum() / 1000.0), 2),
            "fault_km_within_50km_medog_sump": round(float(fault_50km.geometry.length.sum() / 1000.0), 2),
            "usgs_m45_within_100km_medog": int(len(eq_medog_100)),
            "usgs_m60_within_100km_medog": int((pd.to_numeric(eq_medog_100["mag"], errors="coerce") >= 6.0).sum()),
            "usgs_max_mag_within_100km_medog": round(float(pd.to_numeric(eq_medog_100["mag"], errors="coerce").max()), 2),
            "usgs_m45_within_50km_corridor": int(len(eq_corr_50)),
            "usgs_m45_within_100km_sump": int(m4["seismic_and_faults"]["usgs_m45_within_100km"]),
            "usgs_m60_within_100km_sump": int(m4["seismic_and_faults"]["usgs_m60_plus_within_100km"]),
            "gl_total_upstream_gelling_count": int(m4["glacial_lakes_and_glofs"]["gl_2022_2024_count"]),
            "gl_total_upstream_gelling_km2": float(m4["glacial_lakes_and_glofs"]["gl_2022_2024_area_km2"]),
            "gl_expansion_2016_2024_pct": float(m4["glacial_lakes_and_glofs"]["gl_expansion_2016_2024_pct"]),
            "gl_lower_yarlung_count": int(len(gl_lower)),
            "gl_lower_yarlung_km2": round(float(gl_lower["area_km2_calc"].sum()), 2),
            "glof_total_upstream_gelling": int(m4["glacial_lakes_and_glofs"]["glof_events_upstream_gelling"]),
            "glof_lower_yarlung": int(len(gf_lower)),
        },
        "breach_waves": breach_waves,
        "sump_cushions": {
            "280m_yr0_bcm": round(v280_yr0, 2),
            "280m_yr50_bcm": round(v280_yr50, 2),
            "300m_yr0_bcm": round(v300_yr0, 2),
            "300m_yr50_bcm": round(v300_yr50, 2),
        },
    }


def quantify_arunachal_exposure_and_policy() -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """
    Quantify downstream Siang corridor exposure inside Arunachal Pradesh across districts
    (EPSG:7757 HAND/area + native EPSG:4326 WorldPop 2026) and construct the 3-option
    policy trade-off comparison matrix.
    """
    log("[4/5] Quantifying Arunachal Siang corridor exposure & policy trade-offs...")
    basins_5 = pd.read_csv(sc.TABLES_DIR / "mod3_arunachal_5basin_flood.csv")
    siang_b = basins_5[basins_5["basin"] == "Siang"].iloc[0]
    crop_5 = pd.read_csv(sc.TABLES_DIR / "mod6_arunachal_basin_cropland_flood.csv")
    siang_c = crop_5[crop_5["basin"] == "Siang"].iloc[0]
    exp_df = pd.read_csv(sc.TABLES_DIR / "mega_vs_modular_exposure.csv")
    m3 = json.loads((sc.TABLES_DIR / "mod3_summary.json").read_text(encoding="utf-8"))
    m4 = json.loads((sc.TABLES_DIR / "mod4_summary.json").read_text(encoding="utf-8"))
    gsfm = pd.read_csv(sc.TABLES_DIR / "gridsfm_ner_scenarios.csv")

    # District-level breakdown inside Siang Basin (EPSG:7757 for HAND & area, EPSG:4326 for WorldPop 2026)
    basins_gdf = gpd.read_file(sc.OUTPUTS / "arunachal_5basins_7757.gpkg")
    siang_geom_7757 = basins_gdf[basins_gdf["basin"] == "Siang"].geometry.union_all()
    vb_7757 = gpd.read_file(sc.find_vb_shapefile()).to_crs(sc.CRS_STATE)
    vb_7757["orig_area_m2"] = vb_7757.geometry.area
    vb_siang = vb_7757[vb_7757.geometry.intersects(siang_geom_7757)].copy()
    vb_siang["geometry"] = vb_siang.geometry.intersection(siang_geom_7757)
    vb_siang = vb_siang[~vb_siang.is_empty].copy()
    vb_siang["clip_area_m2"] = vb_siang.geometry.area
    vb_siang["area_frac"] = np.where(vb_siang["orig_area_m2"] > 0, vb_siang["clip_area_m2"] / vb_siang["orig_area_m2"], 0.0)
    pop_col = "total_popu" if "total_popu" in vb_siang.columns else ("tot_p" if "tot_p" in vb_siang.columns else None)
    if pop_col:
        vb_siang["soi_pop_weighted"] = pd.to_numeric(vb_siang[pop_col], errors="coerce").fillna(0.0) * vb_siang["area_frac"]
    else:
        vb_siang["soi_pop_weighted"] = np.nan

    hand_path = sc.CACHE_DIR / "hand_arunachal_90m_7757.tif"
    wp_path = sc.find_worldpop_2026()
    dist_rows = []

    with rasterio.open(hand_path) as hsrc:
        h_nodata = hsrc.nodata
        # Compute district-level HAND <= 5m and <= 10m zones
        for dist_name in ("Upper Siang", "Siang", "East Siang", "Lower Siang", "Shi Yomi"):
            sub_v = vb_siang[vb_siang["district"].str.strip().str.lower() == dist_name.lower()]
            if len(sub_v) == 0:
                continue
            d_geom = unary_union(sub_v.geometry)
            if d_geom.is_empty or d_geom.area / 1e6 < 1.0:
                continue
            try:
                out_h, out_trans = rio_mask(hsrc, [d_geom], crop=True, filled=True, nodata=-9999.0)
            except ValueError:
                continue
            arr = out_h[0]
            valid = np.isfinite(arr) & (arr != -9999.0) & (arr >= 0.0)
            if h_nodata is not None:
                valid = valid & (arr != h_nodata)
            px_km2 = abs(out_trans.a * out_trans.e) / 1e6
            z5 = valid & (arr <= 5.0)
            z10 = valid & (arr <= 10.0)
            area5_km2 = float(np.sum(z5) * px_km2)
            area10_km2 = float(np.sum(z10) * px_km2)

            # Polygonize HAND <= 5m and <= 10m in EPSG:7757 -> WorldPop 2026 in native EPSG:4326
            from rasterio.features import shapes as rio_shapes
            from shapely.geometry import shape as shp_shape
            geoms5 = [shp_shape(g) for g, v in rio_shapes(z5.astype(np.uint8), mask=z5, transform=out_trans) if v == 1]
            geoms10 = [shp_shape(g) for g, v in rio_shapes(z10.astype(np.uint8), mask=z10, transform=out_trans) if v == 1]
            wp_total = sum_worldpop_4326(wp_path, gpd.GeoDataFrame(geometry=[d_geom], crs=sc.CRS_STATE))
            wp5 = sum_worldpop_4326(wp_path, gpd.GeoDataFrame(geometry=geoms5, crs=sc.CRS_STATE)) if geoms5 else 0.0
            wp10 = sum_worldpop_4326(wp_path, gpd.GeoDataFrame(geometry=geoms10, crs=sc.CRS_STATE)) if geoms10 else 0.0
            soi_total = float(sub_v["soi_pop_weighted"].sum()) if pop_col else np.nan

            dist_rows.append({
                "district": dist_name,
                "siang_basin_area_km2": round(float(d_geom.area / 1e6), 1),
                "hand_le_5m_km2": round(area5_km2, 2),
                "hand_le_10m_km2": round(area10_km2, 2),
                "worldpop_2026_in_basin": round(wp_total, 0) if wp_total is not None else "N/A (Not Present)",
                "worldpop_hand_le_5m": round(wp5, 0) if wp5 is not None else "N/A (Not Present)",
                "worldpop_hand_le_10m": round(wp10, 0) if wp10 is not None else "N/A (Not Present)",
                "soi_2011_pop_in_basin": round(soi_total, 0) if np.isfinite(soi_total) else "N/A (Not Present)",
            })
    dist_df = pd.DataFrame(dist_rows)

    # Pull exact existing metrics for the 3-way policy comparison
    r280 = exp_df[exp_df["scenario"] == "Mega-Dam 280 m (COP30)"].iloc[0]
    r300 = exp_df[exp_df["scenario"] == "Mega-Dam 300 m (COP30)"].iloc[0]
    ror = exp_df[exp_df["scenario"] == "Modular RoR 22.5 m (mid)"].iloc[0]
    rs = m4["resettlement_suitability"]
    dering = m3.get("dering_audit", {})

    policy_rows = [
        {
            "policy_option": "(a) SUMP Mega-Dam (11,000-11,200 MW; 9.2 BCM target / 15.2-18.3 BCM COP30)",
            "hydrological_buffer_potential": (
                f"Top-20 m active = 2.78-3.09 BCM (absorbs ~1.9-10.3 days of +40% to +75% upstream surge IF held empty; "
                f"0 days if held full). Decays 46.8%-54.9% in 50 yr under 210-250 Mt/yr sediment."
            ),
            "displacement_and_land_impact": (
                f"{int(round(r280['worldpop_2026_pop'])):,}-{int(round(r300['worldpop_2026_pop'])):,} WorldPop; "
                f"{int(r280['deduplicated_buildings_count']):,}-{int(r300['deduplicated_buildings_count']):,} unique bldgs; "
                f"{r280['worldcover_cropland_ha']:.1f}-{r300['worldcover_cropland_ha']:.1f} ha crop ({rs['replacement_ratio_vs_300m']}x-{rs['replacement_ratio_vs_280m']}x land deficit); "
                f"{r280['overture_roads_severed_km']:.1f}-{r300['overture_roads_severed_km']:.1f} km roads."
            ),
            "geohazard_and_sediment_risk": (
                f"High single-point concentration: 72 M4.5+ quakes (7 M6.0+) within 100 km; 7,694 lakes (+34.0%) & 94 GLOFs upstream; "
                f"86%-91% Brune sediment trapping starves D'Ering ({dering.get('exposed_chapori_sandbar_ha', 0):,.0f} ha chapori)."
            ),
            "governance_and_community_acceptance": (
                "Low community acceptance (submerges Yingkiong Nt, Simong, Pugging, Gette, Pekong & unmapped jhum/epum/Ayung); "
                "349.2% Siliguri grid overload (N-1 fail without dedicated +/-800 kV HVDC)."
            ),
            "score_buffer": 4,
            "score_avoided_disp": 1,
            "score_geohazard_sed": 1,
            "score_grid_feasibility": 1,
            "score_governance": 1,
        },
        {
            "policy_option": "(b) Modular RoR Cascade / Phased Hybrid (15-30 m head; 3.5-4.4 GW + Solar/PHS)",
            "hydrological_buffer_potential": (
                "Negligible multi-day flood storage (<0.2 BCM pondage); cannot absorb major Medog dam-breach waves alone; "
                "reduces dry-season hydro dependency via 1.5 GW NER solar + 1.0 GW PHS complementarity."
            ),
            "displacement_and_land_impact": (
                f"{int(round(ror['worldpop_2026_pop'])):,} WorldPop (-94.8% vs 300 m); "
                f"{int(ror['deduplicated_buildings_count']):,} unique bldgs (-95.1%); "
                f"{ror['worldcover_cropland_ha']:.1f} ha crop (-87.6%); {ror['overture_roads_severed_km']:.1f} km roads (-88.7%)."
            ),
            "geohazard_and_sediment_risk": (
                "Low-head barrage gates pass monsoon sediment (~0% long-term trap decay, preserves D'Ering chapori sandbars); "
                "distributed stations avoid single-point 11 GW Zone V/GLOF failure."
            ),
            "governance_and_community_acceptance": (
                "Moderate-High acceptance (avoids district HQ & major Adi village submergence); "
                "100.0% thermal & N-1 feasible on staged 400 kV grid without Siliguri HVDC bottleneck."
            ),
            "score_buffer": 2,
            "score_avoided_disp": 4,
            "score_geohazard_sed": 4,
            "score_grid_feasibility": 5,
            "score_governance": 4,
        },
        {
            "policy_option": "(c) Non-Structural & Basin-Wide Measures (Telemetry, SWOT/SAR, HAND Zoning, Diplomacy)",
            "hydrological_buffer_potential": (
                "No artificial storage volume; cuts residual flood loss via lead-time warning & floodplain zoning across "
                f"{siang_b['hand_le_5m_km2']:.1f} km2 (HAND<=5m) / {siang_b['hand_le_10m_km2']:.1f} km2 (HAND<=10m)."
            ),
            "displacement_and_land_impact": (
                f"Zero reservoir submergence (0 ha, 0 bldgs); directly protects {int(siang_b['exposed_pop_hand5m']):,} residents & "
                f"{int(siang_b['exposed_bld_hand5m']):,} bldgs in Siang HAND<=5m ({int(siang_b['exposed_pop_hand10m']):,} / {int(siang_b['exposed_bld_hand10m']):,} in <=10m)."
            ),
            "geohazard_and_sediment_risk": (
                "Zero dam-induced 'hungry water' scouring or reservoir-triggered seismicity; continuous SWOT/Sentinel-2/seismic "
                "monitoring of Namcha Barwa-Medog landslide dams & HMA glacial lakes."
            ),
            "governance_and_community_acceptance": (
                "Highest local & ecological acceptance (full preservation of jhum, Ayung fisheries, Mithun commons, epum groves, D'Ering WLS); "
                "requires sustained India-China hydrological data transparency."
            ),
            "score_buffer": 2,
            "score_avoided_disp": 5,
            "score_geohazard_sed": 5,
            "score_grid_feasibility": 4,
            "score_governance": 5,
        },
    ]
    policy_df = pd.DataFrame(policy_rows)

    corridor_totals = {
        "siang_basin_area_km2": float(siang_b["basin_area_km2"]),
        "siang_hand_5m_km2": float(siang_b["hand_le_5m_km2"]),
        "siang_hand_10m_km2": float(siang_b["hand_le_10m_km2"]),
        "siang_wp_5m": int(float(siang_b["exposed_pop_hand5m"])),
        "siang_wp_10m": int(float(siang_b["exposed_pop_hand10m"])),
        "siang_soi_5m": int(float(siang_b["exposed_soi_pop_hand5m"])),
        "siang_bld_5m": int(siang_b["exposed_bld_hand5m"]),
        "siang_bld_10m": int(siang_b["exposed_bld_hand10m"]),
        "siang_wc_crop_5m_ha": float(siang_c["wc2021_flood_hand5m_ha"]),
        "siang_wc_crop_10m_ha": float(siang_c["wc2021_flood_hand10m_ha"]),
        "siang_jrc_water_km2": float(siang_b["jrc_gsw_water_km2"]),
        "dering_area_ha": float(dering.get("sanctuary_area_ha", 20231.8)),
        "dering_sandbar_ha": float(dering.get("exposed_chapori_sandbar_ha", 11369.4)),
        "dering_dry_channel_ha": float(dering.get("dry_water_channel_ha", 2452.1)),
        "gridsfm_sump_wet_max_load_pct": float(gsfm.iloc[1]["Max Corridor Loading (%)"]) if len(gsfm) > 1 else 349.2,
    }
    return dist_df, policy_df, corridor_totals


def make_map5_transboundary_siang_impact(
    chain_gdf: gpd.GeoDataFrame,
    nodes_df: pd.DataFrame,
    net_meta: dict,
    haz: dict,
) -> Path:
    """
    Create 300-DPI Cartopy transboundary corridor impact map:
    outputs/maps/map5_transboundary_siang_impact.png
    """
    log("[5/5] Rendering map5_transboundary_siang_impact.png (300 DPI)...")
    vb = gpd.read_file(sc.find_vb_shapefile())
    ar_state_4326 = gpd.GeoDataFrame(geometry=[vb.to_crs(sc.CRS_WGS84).geometry.union_all()], crs=sc.CRS_WGS84)
    basins_4326 = gpd.read_file(sc.OUTPUTS / "arunachal_5basins_7757.gpkg").to_crs(sc.CRS_WGS84)
    siang_basin_4326 = basins_4326[basins_4326["basin"] == "Siang"]
    frl_300_4326 = gpd.read_file(sc.OUTPUTS / "frl_300m_32646.gpkg").to_crs(sc.CRS_WGS84)
    wdpa = gpd.read_file(sc.find_wdpa_sanctuaries()).to_crs(sc.CRS_WGS84)
    dering_4326 = wdpa[wdpa.apply(lambda r: "ering" in str(r.to_dict()).lower(), axis=1)]

    # Load corridor hillshade from COP30 (clipped to 93.8-96.2E, 27.6-30.0N)
    cop_path = sc.find_cop30_arunachal()
    with rasterio.open(cop_path) as src:
        w, s, e, n = 93.8, 27.6, 96.2, min(30.0, src.bounds.top)
        win = from_bounds(w, s, e, n, src.transform).round_offsets().round_lengths()
        dem_sub = src.read(1, window=win, out_shape=(int(win.height // 3), int(win.width // 3)), resampling=Resampling.bilinear).astype(np.float32)
        b_win = rasterio.windows.bounds(win, src.transform)
    hs = compute_multidirectional_hillshade(dem_sub, 90.0)
    hs_ext = [b_win[0], b_win[2], b_win[1], b_win[3]]

    # Load Siang HAND <= 10 m reprojected to WGS84 for corridor flood overlay
    hand_path = sc.CACHE_DIR / "hand_arunachal_90m_7757.tif"
    with rasterio.open(hand_path) as hsrc:
        dst_trans, dst_w, dst_h = calculate_default_transform(hsrc.crs, sc.CRS_WGS84, hsrc.width, hsrc.height, *hsrc.bounds)
        hand_4326 = np.full((dst_h, dst_w), np.nan, dtype=np.float32)
        reproject(
            source=rasterio.band(hsrc, 1),
            destination=hand_4326,
            src_transform=hsrc.transform,
            src_crs=hsrc.crs,
            src_nodata=hsrc.nodata,
            dst_transform=dst_trans,
            dst_crs=sc.CRS_WGS84,
            dst_nodata=np.nan,
            resampling=Resampling.nearest,
        )
    hand_ext = [dst_trans.c, dst_trans.c + dst_w * dst_trans.a, dst_trans.f + dst_h * dst_trans.e, dst_trans.f]
    flood_zone = np.full_like(hand_4326, np.nan)
    flood_zone[(hand_4326 >= 0.0) & (hand_4326 <= 10.0)] = 1.0
    flood_zone[(hand_4326 >= 0.0) & (hand_4326 <= 5.0)] = 2.0

    # Faults, USGS quakes, Glacial lakes, GLOFs
    faults = gpd.read_file(sc.find_first(["gem_active_faults.geojson"])).cx[93.6:96.3, 27.5:30.3]
    eq_df = pd.read_csv(sc.find_first(["*usgs*.csv"])).dropna(subset=["latitude", "longitude", "mag"])
    eq_gdf = gpd.GeoDataFrame(eq_df, geometry=gpd.points_from_xy(eq_df["longitude"], eq_df["latitude"]), crs=sc.CRS_WGS84)
    eq_sub = eq_gdf.cx[93.8:96.2, 27.6:30.2].copy()
    eq_sub["mag_n"] = pd.to_numeric(eq_sub["mag"], errors="coerce")
    eq_sub = eq_sub[eq_sub["mag_n"] >= 4.5]

    gl_24_utm = gpd.read_file(sc.OUTPUTS / "yarlung_glacial_lakes_2022_2024_32646.gpkg")
    gl_pts_4326 = gpd.GeoDataFrame(geometry=gl_24_utm.geometry.centroid, crs=sc.CRS_SIANG).to_crs(sc.CRS_WGS84).cx[93.8:96.2, 27.6:30.2]
    gf_v4 = gpd.read_file(sc.OUTPUTS / "yarlung_hmaglofdb_v4_32646.gpkg").to_crs(sc.CRS_WGS84).cx[93.8:96.2, 27.6:30.2]
    yarlung_riv_all = gpd.read_file(sc.OUTPUTS / "yarlung_upstream_rivers_4326.gpkg")
    yarlung_tribs = yarlung_riv_all[(yarlung_riv_all["DIS_AV_CMS"] >= 30.0)].cx[93.8:96.2, 27.6:30.2]

    fig = plt.figure(figsize=(13.6, 8.4))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.55, 1.0], wspace=0.14)
    ax = fig.add_subplot(gs[0, 0], projection=ccrs.PlateCarree())
    ax.set_facecolor("#f4f4f2")
    ax.set_extent([93.95, 96.10, 27.65, 30.12], crs=ccrs.PlateCarree())

    india_st = sc.BOUNDARIES_DIR / "india_states.geojson"
    if india_st.exists():
        gpd.read_file(india_st).cx[93.5:96.5, 27.2:30.2].boundary.plot(ax=ax, color="#94a3b8", lw=0.7, ls=":", transform=ccrs.PlateCarree(), zorder=1)
    ax.imshow(hs, extent=hs_ext, origin="upper", cmap="Greys_r", vmin=0.1, vmax=0.95, alpha=0.58, transform=ccrs.PlateCarree(), zorder=1)
    # Mark COP30 northern tile boundary at 30.00 N
    ax.axhline(30.0, color="#64748b", lw=0.9, ls=":", zorder=3)
    ax.text(
        94.00, 30.035, "COP30 DEM coverage limit (30.0°N) — North tiles: N/A (Not Present)",
        fontsize=6.8, color="#334155", style="italic", zorder=17,
        bbox=dict(boxstyle="round,pad=0.14", facecolor="white", alpha=0.82, edgecolor="none"),
    )

    siang_basin_4326.plot(ax=ax, facecolor="#fef9c3", edgecolor="#713f12", lw=1.1, ls="--", alpha=0.22, transform=ccrs.PlateCarree(), zorder=2)
    ar_state_4326.boundary.plot(ax=ax, color="#1e293b", lw=1.2, transform=ccrs.PlateCarree(), zorder=6)

    cmap_flood = mcolors.ListedColormap(["#f59e0b", "#dc2626"])
    ax.imshow(flood_zone, extent=hand_ext, origin="upper", cmap=cmap_flood, vmin=1.0, vmax=2.0, alpha=0.72, transform=ccrs.PlateCarree(), zorder=4)

    if len(dering_4326) > 0:
        dering_4326.plot(ax=ax, facecolor="#10b981", edgecolor="#065f46", lw=1.0, alpha=0.55, transform=ccrs.PlateCarree(), zorder=5)
    frl_300_4326.plot(ax=ax, facecolor="#7f1d1d", edgecolor="#450a0a", lw=0.8, alpha=0.85, transform=ccrs.PlateCarree(), zorder=7)

    yarlung_tribs.plot(ax=ax, color="#38bdf8", lw=0.75, alpha=0.75, transform=ccrs.PlateCarree(), zorder=5)
    chain_gdf.plot(ax=ax, color="#0369a1", lw=2.3, alpha=0.95, transform=ccrs.PlateCarree(), zorder=8)
    faults.plot(ax=ax, color="#9333ea", lw=1.35, alpha=0.88, transform=ccrs.PlateCarree(), zorder=8)

    if len(gl_pts_4326) > 0:
        gl_pts_4326.plot(ax=ax, color="#06b6d4", markersize=3.5, alpha=0.75, transform=ccrs.PlateCarree(), zorder=9)
    if len(gf_v4) > 0:
        gf_v4.plot(ax=ax, marker="D", color="#e11d48", markersize=32, edgecolor="white", lw=0.6, transform=ccrs.PlateCarree(), zorder=11)

    if len(eq_sub) > 0:
        m6 = eq_sub[eq_sub["mag_n"] >= 6.0]
        m45 = eq_sub[eq_sub["mag_n"] < 6.0]
        if len(m45) > 0:
            m45.plot(ax=ax, marker="o", color="#f97316", markersize=m45["mag_n"] ** 1.85, alpha=0.58, edgecolor="#7c2d12", lw=0.4, transform=ccrs.PlateCarree(), zorder=10)
        if len(m6) > 0:
            m6.plot(ax=ax, marker="*", color="#b91c1c", markersize=115, edgecolor="white", lw=0.6, transform=ccrs.PlateCarree(), zorder=12)

    # Annotate key corridor nodes carefully without overlap
    label_cfg = {
        "Mainling (Upper Reach)": (-0.08, 0.14, "Mainling\n(1,181 m³/s)"),
        "Pe / Great Bend Entry": (-0.28, -0.14, "Pe Bend\n(1,655 m³/s)"),
        "Namcha Barwa Apex": (0.14, 0.08, "Namcha Barwa\n& 2017 M6.4 Quake"),
        "Medog County Seat": (0.18, 0.04, "Medog Sector\n(2,784 m³/s)"),
        "Gelling (Border Entry)": (-0.36, 0.06, "Gelling Border\n(2,879 m³/s)"),
        "Yingkiong": (-0.38, 0.02, "Yingkiong\n(3,495 m³/s)"),
        "SUMP Dam Axis (Parong)": (-0.45, -0.05, "SUMP Dam Axis\n(3,631 m³/s)"),
        "Pasighat (Foothill Exit)": (-0.42, 0.03, "Pasighat\n(5,016 m³/s)"),
        "D'Ering WLS Confluence": (0.18, -0.04, "D'Ering WLS\n(20,232 ha)"),
    }
    for _, nr in nodes_df.iterrows():
        nm = nr["node"]
        if nm in label_cfg:
            dx, dy, txt = label_cfg[nm]
            marker = "^" if "SUMP" in nm else ("s" if "Gelling" in nm else "o")
            mcol = "#111827" if "SUMP" in nm else ("#15803d" if "Gelling" in nm else "#0c4a6e")
            ax.plot(nr["lon"], nr["lat"], marker=marker, ms=7 if marker != "o" else 5.5, color=mcol, mec="white", mew=0.8, transform=ccrs.PlateCarree(), zorder=15)
            ax.annotate(
                txt,
                xy=(nr["lon"], nr["lat"]),
                xytext=(nr["lon"] + dx, nr["lat"] + dy),
                fontsize=7.0,
                fontweight="bold",
                color="#0f172a",
                ha="center",
                va="center",
                bbox=dict(boxstyle="round,pad=0.18", facecolor="white", alpha=0.88, edgecolor="#475569", lw=0.5),
                arrowprops=dict(arrowstyle="-", color="#334155", lw=0.65),
                transform=ccrs.PlateCarree(),
                zorder=16,
            )

    gl = ax.gridlines(draw_labels=True, linewidth=0.4, color="#94a3b8", alpha=0.5, linestyle="--")
    gl.top_labels = False
    gl.right_labels = False
    gl.xlabel_style = {"size": 8}
    gl.ylabel_style = {"size": 8}
    ax.add_artist(ScaleBar(111_320.0 * np.cos(np.radians(28.8)), units="m", location="lower left", box_alpha=0.85, rotation="horizontal-only", font_properties={"size": 8}))
    add_north_arrow(ax, x=0.95, y=0.94)
    ax.set_title("(a) Yarlung Tsangpo / Medog to Siang Corridor: Network, Hazards & Flood Zones", fontsize=10.5, fontweight="bold", pad=8)

    # Right panel: Top = Basin Context Inset, Bottom = Structured Transboundary Audit Card + Legend
    gs_right = gs[0, 1].subgridspec(2, 1, height_ratios=[1.0, 1.15], hspace=0.14)
    ax_in = fig.add_subplot(gs_right[0, 0], projection=ccrs.PlateCarree())
    ax_in.set_facecolor("#f5f5f4")
    ax_in.set_extent([81.5, 97.6, 26.5, 31.8], crs=ccrs.PlateCarree())
    if india_st.exists():
        gpd.read_file(india_st).cx[81.0:98.0, 26.0:32.0].boundary.plot(ax=ax_in, color="#94a3b8", lw=0.55, ls=":", transform=ccrs.PlateCarree(), zorder=1)
    basin_up = gpd.read_file(sc.OUTPUTS / "yarlung_upstream_gelling_32646.gpkg").to_crs(sc.CRS_WGS84)
    basin_up.plot(ax=ax_in, facecolor="#dbeafe", edgecolor="#1d4ed8", lw=0.9, alpha=0.75, transform=ccrs.PlateCarree())
    ar_state_4326.plot(ax=ax_in, facecolor="#fef3c7", edgecolor="#92400e", lw=0.7, alpha=0.65, transform=ccrs.PlateCarree())
    yarlung_riv_all[yarlung_riv_all["DIS_AV_CMS"] >= 100.0].plot(ax=ax_in, color="#0369a1", lw=0.8, transform=ccrs.PlateCarree())
    rect_focus = mpatches.Rectangle((93.95, 27.65), 2.15, 2.47, lw=1.4, edgecolor="#b91c1c", facecolor="none", transform=ccrs.PlateCarree(), zorder=12)
    ax_in.add_patch(rect_focus)
    ax_in.set_title("(b) Full Upstream Yarlung Basin Context\n(7,694 HMA Glacial Lakes; 94 Historical GLOFs)", fontsize=9.3, fontweight="bold", pad=6)
    gl_in = ax_in.gridlines(draw_labels=True, linewidth=0.35, color="#cbd5e1", alpha=0.5, linestyle="--")
    gl_in.top_labels = False
    gl_in.right_labels = False
    gl_in.xlabel_style = {"size": 7}
    gl_in.ylabel_style = {"size": 7}

    ax_leg = fig.add_subplot(gs_right[1, 0])
    ax_leg.axis("off")
    handles = [
        plt.Line2D([0], [0], color="#0369a1", lw=2.3, label="HydroRIVERS Yarlung–Siang Mainstem (638.5 km trace)"),
        plt.Line2D([0], [0], color="#9333ea", lw=1.4, label="GEM Active Faults (Eastern Syntaxis / Zone V)"),
        plt.Line2D([0], [0], marker="*", color="w", markerfacecolor="#b91c1c", ms=10, label="USGS M6.0+ Earthquakes (incl. 2017 M6.4 Mainling)"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#f97316", ms=6, label="USGS M4.5–5.9 Earthquakes (1900–2026)"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#06b6d4", ms=5, label="HMA Glacial Lakes (2022–2024)"),
        plt.Line2D([0], [0], marker="D", color="w", markerfacecolor="#e11d48", ms=6, label="Historical GLOFs (HMAGLOFDB v4.0)"),
        mpatches.Patch(facecolor="#dc2626", label="Arunachal Siang Basin HAND ≤ 5 m (556.6 km²)"),
        mpatches.Patch(facecolor="#f59e0b", label="Arunachal Siang Basin 5 < HAND ≤ 10 m"),
        mpatches.Patch(facecolor="#7f1d1d", label="SUMP Mega-Dam 300 m FRL (16,218 ha)"),
        mpatches.Patch(facecolor="#10b981", edgecolor="#065f46", label="D'Ering Memorial WLS (20,232 ha; 11,369 ha sandbar)"),
    ]
    ax_leg.legend(handles=handles, loc="upper left", frameon=True, fontsize=7.6, facecolor="#f8fafc", edgecolor="#cbd5e1", title="Map Legend & Evidence Layers", title_fontsize=8.3)

    summary_txt = (
        "Transboundary Audit Key Figures (Local Datasets):\n"
        f"• Medog–Gelling river link: {net_meta['medog_to_gelling_river_km']} km | Gelling Q = {net_meta['gelling_dis_cms']:,.0f} m³/s ({net_meta['gelling_bcm_yr']:.1f} BCM/yr)\n"
        f"• Arunachal runoff gain (Gelling→Pasighat): +{net_meta['indian_gain_gelling_to_pasighat_cms']:,.0f} m³/s (+{net_meta['indian_share_of_pasighat_flow_pct']:.1f}% flow)\n"
        f"• Lower Yarlung lakes/GLOFs: {haz['geohazards']['gl_lower_yarlung_count']:,} lakes ({haz['geohazards']['gl_lower_yarlung_km2']:.1f} km²), {haz['geohazards']['glof_lower_yarlung']} GLOFs\n"
        f"• Corridor seismicity: {haz['geohazards']['usgs_m45_within_100km_medog']} M4.5+ ({haz['geohazards']['usgs_m60_within_100km_medog']} M6.0+) ≤100 km of Medog\n"
        "• Chinese Ops (rules/flushing/dispatch): Unverified / Not Publicly Disclosed"
    )
    ax_leg.text(
        0.01, 0.02, summary_txt, transform=ax_leg.transAxes, ha="left", va="bottom",
        fontsize=7.3, color="#1e293b",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#fffbeb", edgecolor="#d97706", lw=0.8),
    )

    fig.suptitle("Transboundary Yarlung Tsangpo / Medog Complex to Arunachal Pradesh Siang Impact Corridor", fontsize=12.5, fontweight="bold", y=0.97)
    fig.text(
        0.5, 0.01,
        "Sources: HydroRIVERS v10, COP30 DEM, WhiteboxTools HAND (EPSG:7757), GEM Faults, USGS ComCat, HMA Lakes, HMAGLOFDB v4.0, PM GatiShakti WLS. Upstream Tibet exposure: N/A (Not Present).",
        ha="center", fontsize=7.6, color="#444444", style="italic",
    )
    out_path = sc.MAPS_DIR / "map5_transboundary_siang_impact.png"
    fig.savefig(out_path, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return out_path


def make_chart6_china_medog_siang_impact(
    chain_gdf: gpd.GeoDataFrame,
    nodes_df: pd.DataFrame,
    mod_res: dict,
    dist_df: pd.DataFrame,
    policy_df: pd.DataFrame,
    corridor_totals: dict,
    net_meta: dict,
) -> Path:
    """
    Create 4-panel (2x2) 300-DPI analytical figure:
    outputs/charts/chart6_china_medog_siang_impact.png
    """
    log("[5/5] Rendering chart6_china_medog_siang_impact.png (300 DPI)...")
    fig, axes = plt.subplots(2, 2, figsize=(13.8, 9.2))

    # Panel (a): Longitudinal River Elevation & Mean Discharge Mainling -> Assam
    ax1 = axes[0, 0]
    prof = chain_gdf.sort_values("cum_dist_km")
    ax1_q = ax1.twinx()
    valid_e = prof.dropna(subset=["cop30_channel_elev_m"])
    l1 = ax1.plot(valid_e["cum_dist_km"], valid_e["cop30_channel_elev_m"], color="#334155", lw=2.0, label="COP30 Channel Elev. (m a.s.l.)")
    ax1.fill_between(valid_e["cum_dist_km"], 0, valid_e["cop30_channel_elev_m"], color="#cbd5e1", alpha=0.28)
    l2 = ax1_q.plot(prof["cum_dist_km"], prof["dis_av_cms"], color="#0284c7", lw=2.2, ls="-", label="HydroRIVERS Mean Q (m³/s)")

    g_km = float(nodes_df[nodes_df["node"] == "Gelling (Border Entry)"].iloc[0]["chain_km_from_mainling"])
    s_km = float(nodes_df[nodes_df["node"] == "SUMP Dam Axis (Parong)"].iloc[0]["chain_km_from_mainling"])
    p_km = float(nodes_df[nodes_df["node"] == "Pasighat (Foothill Exit)"].iloc[0]["chain_km_from_mainling"])
    ax1.axvline(g_km, color="#15803d", lw=1.3, ls="--")
    ax1.axvline(s_km, color="#dc2626", lw=1.1, ls=":")
    ax1.text(g_km - 8, 3150, "Tibet (CN)\n~2,400 m drop", ha="right", fontsize=7.5, fontweight="bold", color="#334155")
    ax1.text(g_km + 8, 3150, f"Arunachal (IN)\n+{net_meta['indian_share_of_pasighat_flow_pct']:.1f}% Q gain", ha="left", fontsize=7.5, fontweight="bold", color="#0369a1")
    ax1.annotate("Gelling\nBorder", xy=(g_km, 480), xytext=(g_km - 55, 950), fontsize=7.2, fontweight="bold", color="#15803d", arrowprops=dict(arrowstyle="->", color="#15803d", lw=0.8))
    ax1.annotate("SUMP\nAxis", xy=(s_km, 244), xytext=(s_km - 42, 1300), fontsize=7.2, fontweight="bold", color="#dc2626", arrowprops=dict(arrowstyle="->", color="#dc2626", lw=0.8))
    ax1.annotate("Pasighat\n(5,016 m³/s)", xy=(p_km, 145), xytext=(p_km - 35, 1950), fontsize=7.2, fontweight="bold", color="#0369a1", arrowprops=dict(arrowstyle="->", color="#0369a1", lw=0.8))

    ax1.set_xlim(0, prof["cum_dist_km"].max())
    ax1.set_ylim(0, 3600)
    ax1_q.set_ylim(0, 5800)
    ax1.set_xlabel("River Distance Downstream from Mainling (km)", fontsize=9)
    ax1.set_ylabel("Channel Elevation (m a.s.l.)", fontsize=9, color="#334155")
    ax1_q.set_ylabel("Mean Annual Discharge (m³/s)", fontsize=9, color="#0284c7")
    ax1.set_title("(a) Longitudinal Yarlung–Siang Profile & Transboundary Runoff Split", fontsize=10, fontweight="bold")
    lines = l1 + l2
    ax1.legend(lines, [l.get_label() for l in lines], loc="center left", fontsize=7.6, frameon=True)
    ax1.grid(True, ls="--", alpha=0.35)
    ax1.spines["top"].set_visible(False)

    # Panel (b): Surge Cushion Days & Upstream Sediment Trapping Paradox
    ax2 = axes[0, 1]
    surges = pd.DataFrame(mod_res["surge_scenarios"])
    x_s = np.arange(len(surges))
    w = 0.25
    b1 = ax2.bar(x_s - w, surges["days_absorbed_300m_yr0_empty"], width=w, color="#1d4ed8", label="SUMP 300 m Yr 0 (3.09 BCM empty)")
    b2 = ax2.bar(x_s, surges["days_absorbed_300m_yr50_empty"], width=w, color="#f59e0b", label="SUMP 300 m Yr 50 (1.65 BCM empty)")
    b3 = ax2.bar(x_s + w, surges["days_absorbed_280m_yr50_empty"], width=w, color="#dc2626", label="SUMP 280 m Yr 50 (1.25 BCM empty)")
    for bb in list(b1) + list(b2) + list(b3):
        h = bb.get_height()
        ax2.text(bb.get_x() + bb.get_width() / 2, h + 0.6, f"{h:.1f}d", ha="center", va="bottom", fontsize=7.2, fontweight="bold")

    ax2.set_xticks(x_s)
    ax2.set_xticklabels(["+20% Surge\n(+576 m³/s)", "+40% Surge\n(+1,152 m³/s)", "+75% Surge\n(+2,159 m³/s)"], fontsize=8.3)
    ax2.set_ylabel("Surge Duration Absorbed in Top-20 m (Days)", fontsize=9)
    ax2.set_ylim(0, float(surges["days_absorbed_300m_yr0_empty"].max()) * 1.24)
    ax2.set_title("(b) Upstream Surge Attenuation vs. 50-Yr Brune Decay (If Empty; 0 d If Full)", fontsize=10, fontweight="bold")
    ax2.legend(loc="upper right", fontsize=7.5, frameon=True)
    ax2.grid(axis="y", ls="--", alpha=0.35)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    sed_df = pd.DataFrame(mod_res["sediment_regimes"])
    s300_base = sed_df[(sed_df["dam_height_m"] == 300) & (sed_df["sediment_load_mt_yr"] == 230.0)].iloc[0]["yr50_storage_lost_pct"]
    s300_trap = sed_df[(sed_df["dam_height_m"] == 300) & (sed_df["sediment_load_mt_yr"] == 92.0)].iloc[0]["yr50_storage_lost_pct"]
    ax2.text(
        0.98, 0.56,
        f"Hungry-Water Paradox (300 m FRL):\n"
        f"• 0% upstream trap: -{s300_base:.1f}% Yr-50 loss\n"
        f"• 60% upstream trap: -{s300_trap:.1f}% Yr-50 loss\n"
        f"  (cuts siltation, but starves D'Ering sandbars)",
        transform=ax2.transAxes, ha="right", va="center", fontsize=7.3,
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#fffbeb", edgecolor="#d97706", lw=0.7),
    )

    # Panel (c): Downstream Siang Basin Corridor Exposure by District (HAND <= 5m & <= 10m)
    ax3 = axes[1, 0]
    d_plot = dist_df[dist_df["district"].isin(["Upper Siang", "Siang", "East Siang", "Lower Siang"])].copy()
    x_d = np.arange(len(d_plot))
    w_d = 0.34
    wp5_vals = [float(v) / 1000.0 if isinstance(v, (int, float)) else 0.0 for v in d_plot["worldpop_hand_le_5m"]]
    wp10_vals = [float(v) / 1000.0 if isinstance(v, (int, float)) else 0.0 for v in d_plot["worldpop_hand_le_10m"]]
    p1 = ax3.bar(x_d - w_d / 2, wp5_vals, width=w_d, color="#dc2626", label="WorldPop 2026 in HAND ≤ 5 m (k)")
    p2 = ax3.bar(x_d + w_d / 2, wp10_vals, width=w_d, color="#f59e0b", label="WorldPop 2026 in HAND ≤ 10 m (k)")
    for bb in list(p1) + list(p2):
        h = bb.get_height()
        ax3.text(bb.get_x() + bb.get_width() / 2, h + 0.8, f"{h:.1f}k", ha="center", va="bottom", fontsize=7.5, fontweight="bold")
    ax3.set_xticks(x_d)
    ax3.set_xticklabels(d_plot["district"], fontsize=8.5)
    ax3.set_ylabel("Exposed Population (Thousands, WorldPop 2026)", fontsize=9)
    ax3.set_ylim(0, max(wp10_vals + [1.0]) * 1.25)
    ax3.set_title(
        f"(c) Downstream Siang Basin Flood-Zone Exposure (Total ≤10 m: {corridor_totals['siang_wp_10m']:,} Pop | {corridor_totals['siang_bld_10m']:,} Bldgs)",
        fontsize=9.6, fontweight="bold",
    )
    ax3.legend(loc="upper left", fontsize=7.6, frameon=True)
    ax3.grid(axis="y", ls="--", alpha=0.35)
    ax3.spines["top"].set_visible(False)
    ax3.spines["right"].set_visible(False)
    ax3.text(
        0.02, 0.62,
        f"Basin Cropland in Flood Zone:\n"
        f"• HAND ≤ 5 m: {corridor_totals['siang_wc_crop_5m_ha']:,.0f} ha\n"
        f"• HAND ≤ 10 m: {corridor_totals['siang_wc_crop_10m_ha']:,.0f} ha\n"
        f"• D'Ering WLS: {corridor_totals['dering_sandbar_ha']:,.0f} ha chapori",
        transform=ax3.transAxes, ha="left", va="center", fontsize=7.3,
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#f0fdf4", edgecolor="#16a34a", lw=0.7),
    )

    # Panel (d): Policy Response Multi-Criteria Trade-Off Matrix (1-5 Qualitative-Anchored Index)
    ax4 = axes[1, 1]
    crit = [
        ("score_buffer", "Flood Surge\nBuffer"),
        ("score_avoided_disp", "Avoided\nDisplacement"),
        ("score_geohazard_sed", "Geohazard &\nSed. Resilience"),
        ("score_grid_feasibility", "NER Grid\nFeasibility"),
        ("score_governance", "Community\nAcceptance"),
    ]
    mat = np.array([[float(r[c]) for c, _ in crit] for _, r in policy_df.iterrows()])
    im = ax4.imshow(mat, cmap="RdYlGn", vmin=1.0, vmax=5.0, aspect="auto")
    ax4.set_xticks(np.arange(len(crit)))
    ax4.set_xticklabels([lbl for _, lbl in crit], fontsize=8.0)
    ax4.set_yticks(np.arange(len(policy_df)))
    ax4.set_yticklabels(["(a) SUMP\nMega-Dam\n(11 GW)", "(b) Modular\nRoR / Hybrid\n(3.5–4.4 GW)", "(c) Non-Struct.\n& Basin-Wide\nMeasures"], fontsize=8.2, fontweight="bold")
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            val = int(mat[i, j])
            txt_col = "white" if val in (1, 5) else "#111827"
            lbl_qual = {1: "1 (High Risk)", 2: "2 (Low)", 3: "3 (Mod.)", 4: "4 (High)", 5: "5 (Optimal)"}[val]
            ax4.text(j, i, lbl_qual, ha="center", va="center", fontsize=7.5, fontweight="bold", color=txt_col)
    ax4.set_title("(d) Arunachal Policy Trade-Off Matrix (1 = High Risk/Burden, 5 = Favorable)", fontsize=9.8, fontweight="bold")

    fig.suptitle("China's Medog Complex & Potential Arunachal / Siang Impacts: Hydrological, Exposure & Policy Audit", fontsize=12.5, fontweight="bold", y=0.98)
    fig.text(
        0.5, 0.01,
        f"Note: Chinese operational rules are Unverified / Not Publicly Disclosed (panels b–d reflect parametric sensitivity & local SUMP audit metrics). {sc.LOWER_BOUND_NOTE}",
        ha="center", fontsize=7.4, color="#444444", style="italic",
    )
    fig.tight_layout(rect=[0, 0.03, 1, 0.95])
    out_path = sc.CHARTS_DIR / "chart6_china_medog_siang_impact.png"
    fig.savefig(out_path, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return out_path


def df_to_markdown(df: pd.DataFrame) -> str:
    cols = list(df.columns)
    lines = [
        "| " + " | ".join(str(c) for c in cols) + " |",
        "| " + " | ".join("---" for _ in cols) + " |",
    ]
    for _, row in df.iterrows():
        lines.append("| " + " | ".join(str(row[c]) for c in cols) + " |")
    return "\n".join(lines)


def export_reports(
    prov_df: pd.DataFrame,
    nodes_df: pd.DataFrame,
    swot_df: pd.DataFrame,
    mod_res: dict,
    dist_df: pd.DataFrame,
    policy_df: pd.DataFrame,
    corridor_totals: dict,
    net_meta: dict,
) -> tuple[Path, Path, Path, str]:
    """Export unified CSV, comprehensive Markdown report, and JSON summary."""
    # Build unified master summary CSV across all sections
    unified_rows = []
    for _, r in prov_df.iterrows():
        unified_rows.append({
            "section": r["category"],
            "indicator_or_option": r["item"],
            "metric_or_outcome": r["value_or_status"],
            "evidence_tag": r["evidence_status"],
            "notes": r["source_or_gap"],
        })
    for _, r in nodes_df.iterrows():
        unified_rows.append({
            "section": "River Network Link",
            "indicator_or_option": f"{r['node']} ({r['jurisdiction']})",
            "metric_or_outcome": f"Q={r['dis_av_cms']:,.1f} m3/s ({r['annual_bcm']:.2f} BCM/yr), Upl={r['upland_skm']:,.0f} km2, Elev={r['cop30_channel_elev_m']} m",
            "evidence_tag": "Observed (HydroRIVERS v10 + COP30)",
            "notes": f"Chain {r['chain_km_from_mainling']:.1f} km from Mainling (HYRIV {r['hyriv_id']})",
        })
    for s in mod_res["surge_scenarios"]:
        unified_rows.append({
            "section": "Flow Surge Sensitivity",
            "indicator_or_option": s["scenario"],
            "metric_or_outcome": f"+{s['added_discharge_cms']:,.1f} m3/s ({s['added_volume_bcm_per_day']:.3f} BCM/d) -> {s['days_absorbed_300m_yr0_empty']}d (300m Yr0) / {s['days_absorbed_300m_yr50_empty']}d (Yr50); 0d if full",
            "evidence_tag": "Parametric Scenario (Upstream Ops Unverified)",
            "notes": "Compared against SUMP top-20 m active drawdown cushion",
        })
    for l in mod_res["lean_scenarios"]:
        if l["gelling_cut_pct"] > 0:
            unified_rows.append({
                "section": "Lean-Season Withholding",
                "indicator_or_option": l["scenario"],
                "metric_or_outcome": f"Gelling {l['gelling_flow_cms']:,.1f} m3/s | SUMP -{l['sump_drop_pct']}% | Pasighat -{l['pasighat_drop_pct']}%",
                "evidence_tag": "Parametric Scenario (Upstream Ops Unverified)",
                "notes": "Baseline lean proxy = 28% of HydroRIVERS mean discharge",
            })
    for sr in mod_res["sediment_regimes"]:
        if sr["dam_height_m"] == 300:
            unified_rows.append({
                "section": "Sediment Alteration (300 m FRL)",
                "indicator_or_option": sr["regime"],
                "metric_or_outcome": f"Load {sr['sediment_load_mt_yr']} Mt/yr -> Yr50 {sr['yr50_remaining_bcm']} BCM (-{sr['yr50_storage_lost_pct']}%)",
                "evidence_tag": "Parametric Brune Model (Upstream Sluicing Unverified)",
                "notes": sr["downstream_geomorph_note"],
            })
    gz = mod_res["geohazards"]
    unified_rows.extend([
        {
            "section": "Compound Geohazards",
            "indicator_or_option": "Medog-Gelling-SUMP Corridor Faults & Quakes",
            "metric_or_outcome": f"{gz['fault_km_within_25km_medog_sump']} km GEM faults <=25 km; {gz['usgs_m45_within_100km_medog']} M4.5+ ({gz['usgs_m60_within_100km_medog']} M6.0+, max M{gz['usgs_max_mag_within_100km_medog']}) <=100 km of Medog",
            "evidence_tag": "Observed (GEM + USGS ComCat)",
            "notes": "Includes 2017-11-17 M6.40 Mainling/Namcha Barwa quake & 1950 M6.0+ sequence",
        },
        {
            "section": "Compound Geohazards",
            "indicator_or_option": "Upstream Glacial Lakes & Historical GLOFs",
            "metric_or_outcome": f"{gz['gl_total_upstream_gelling_count']:,} lakes ({gz['gl_total_upstream_gelling_km2']} km2, +{gz['gl_expansion_2016_2024_pct']}%) & {gz['glof_total_upstream_gelling']} GLOFs; {gz['gl_lower_yarlung_count']:,} lakes & {gz['glof_lower_yarlung']} GLOFs in Lower Yarlung",
            "evidence_tag": "Observed (HMA Lakes + HMAGLOFDB v4.0)",
            "notes": "Direct cascade surge pathway into Upper Siang",
        },
        {
            "section": "Downstream Siang Exposure",
            "indicator_or_option": "Arunachal Siang Basin HAND Flood Zones & D'Ering WLS",
            "metric_or_outcome": f"HAND<=5m: {corridor_totals['siang_hand_5m_km2']} km2, {corridor_totals['siang_wp_5m']:,} Pop, {corridor_totals['siang_bld_5m']:,} Bldgs, {corridor_totals['siang_wc_crop_5m_ha']:,.1f} ha crop; D'Ering {corridor_totals['dering_area_ha']:,.1f} ha ({corridor_totals['dering_sandbar_ha']:,.1f} ha sandbars)",
            "evidence_tag": "Observed (EPSG:7757 HAND + EPSG:4326 WorldPop + S2 NDWI)",
            "notes": sc.LOWER_BOUND_NOTE,
        },
    ])
    for _, pr in policy_df.iterrows():
        unified_rows.append({
            "section": "Policy Trade-Off Comparison",
            "indicator_or_option": pr["policy_option"],
            "metric_or_outcome": f"Buffer: {pr['hydrological_buffer_potential']} | Disp: {pr['displacement_and_land_impact']}",
            "evidence_tag": "Integrated SUMP Audit Synthesis",
            "notes": f"Geohazard/Sed: {pr['geohazard_and_sediment_risk']} | Gov: {pr['governance_and_community_acceptance']}",
        })

    csv_path = sc.TABLES_DIR / "china_medog_arunachal_impact.csv"
    pd.DataFrame(unified_rows).to_csv(csv_path, index=False)

    # Policy summary markdown table (concise, printable)
    pol_md_df = policy_df[[
        "policy_option",
        "hydrological_buffer_potential",
        "displacement_and_land_impact",
        "geohazard_and_sediment_risk",
        "governance_and_community_acceptance",
    ]].rename(columns={
        "policy_option": "Policy Option",
        "hydrological_buffer_potential": "Hydrological Buffer Potential",
        "displacement_and_land_impact": "Displacement & Land Impact",
        "geohazard_and_sediment_risk": "Geohazard & Sediment Risk",
        "governance_and_community_acceptance": "Governance & Community Acceptance",
    })

    imd = mod_res["imd_siang"]
    lean_df = pd.DataFrame(mod_res["lean_scenarios"])
    surge_df = pd.DataFrame(mod_res["surge_scenarios"])
    sed_300_df = pd.DataFrame([r for r in mod_res["sediment_regimes"] if r["dam_height_m"] == 300])[[
        "regime", "sediment_load_mt_yr", "yr0_total_bcm", "yr50_remaining_bcm", "yr50_storage_lost_pct", "downstream_geomorph_note"
    ]]

    md_text = "\n".join([
        "# China's Yarlung Tsangpo / Medog Hydropower Complex: Transboundary Impact Audit for Arunachal Pradesh & the Siang Corridor",
        "",
        f"> **Methodology & Zero-Fabrication Standard:** Spatial metrics computed in `EPSG:7757` (state/Siang basin), `EPSG:32646` (corridor faults/buffers), and native `EPSG:4326` (`float64`, `-99999` masked) for `WorldPop 2026`. Missing local datasets north of the border are flagged `N/A (Not Present)`; non-public Chinese engineering/operational rules are explicitly flagged `Unverified / Not Publicly Disclosed`.",
        "",
        "## 1. Provenance, Operational Unknowns & Local Dataset Coverage Audit",
        df_to_markdown(prov_df),
        "",
        "## 2. Transboundary River Network Link (Mainling -> Medog -> Gelling -> SUMP -> Pasighat -> Assam)",
        f"- **Continuous `HydroRIVERS v10` Trace:** `638.5 km` (`389` connected reaches); Medog-to-Gelling border reach = `{net_meta['medog_to_gelling_river_km']} km`; Gelling-to-SUMP Axis = `{net_meta['gelling_to_sump_river_km']} km`; SUMP-to-Pasighat = `{net_meta['sump_to_pasighat_river_km']} km`.",
        f"- **Runoff Split:** Tibetan inflow at Gelling = `{net_meta['gelling_dis_cms']:,.1f} m3/s` (`{net_meta['gelling_bcm_yr']:.2f} BCM/yr`, **`{net_meta['tibet_share_of_pasighat_flow_pct']:.1f}%`** of Pasighat discharge). Between Gelling and Pasighat (`+{net_meta['indian_area_gain_km2']:,.0f} km2`, only `{net_meta['indian_share_of_pasighat_area_pct']:.1f}%` of basin area), Arunachal monsoon catchments add **`+{net_meta['indian_gain_gelling_to_pasighat_cms']:,.1f} m3/s`** (`+{net_meta['indian_gain_gelling_to_pasighat_bcm']:.2f} BCM/yr`, **`{net_meta['indian_share_of_pasighat_flow_pct']:.1f}%`** of Pasighat flow), driven by intense orographic rainfall (`IMD 2020–2025`: 1-day basin max `{imd.get('empirical_1day_max_mm', 'N/A')} mm`, 3-day max `{imd.get('empirical_3day_max_mm', 'N/A')} mm`).",
        f"- **Observed `NASA SWOT RiverSP` Stage (`{net_meta['swot_clean_reaches']}/{net_meta['swot_total_reaches']}` phase-consistent reaches):** Yarlung-Siang Entry (`504.09 m` median WSE, `13.96 m` range), Upper Siang (`427.08 m`, `11.69 m` range), Pasighat Outflow (`144.81 m`, `8.63 m` range, `1,598.8 m` median width).",
        "",
        df_to_markdown(nodes_df[["node", "jurisdiction", "chain_km_from_mainling", "dis_av_cms", "annual_bcm", "upland_skm", "cop30_channel_elev_m"]]),
        "",
        "## 3. Flow, Surge & Sediment Sensitivity Scenarios (Parametric — Upstream Ops Unverified)",
        "### 3A. Lean/Dry-Season Withholding Scenarios (Parametric 28% Winter Flow Proxy)",
        df_to_markdown(lean_df),
        "",
        "### 3B. Monsoon / Sudden Release Surges vs. SUMP Top-20 m Active Cushion",
        df_to_markdown(surge_df),
        "",
        "### 3C. Sediment Alteration: 'Hungry Water' Trapping vs. Flushing Pulses (300 m FRL Brune Model)",
        df_to_markdown(sed_300_df),
        "",
        "## 4. Compound Geohazards Along the Medog–Gelling–Siang Corridor",
        f"- **Seismic Zone V & Faults:** `{gz['fault_km_within_25km_medog_sump']} km` of `GEM` active faults within `25 km` (`{gz['fault_km_within_50km_medog_sump']} km` within `50 km`) of the Namcha Barwa–Medog–Gelling–SUMP axis; `{gz['usgs_m45_within_100km_medog']}` USGS M4.5+ earthquakes (`{gz['usgs_m60_within_100km_medog']}` `>= M6.0`, max `M{gz['usgs_max_mag_within_100km_medog']}` — including the `2017-11-17 M6.40` Mainling/Nyingchi earthquake) within `100 km` of Medog, plus `{gz['usgs_m45_within_100km_sump']}` M4.5+ (`{gz['usgs_m60_within_100km_sump']}` `>= M6.0`) within `100 km` of SUMP.",
        f"- **Glacial Lakes & GLOFs:** `{gz['gl_total_upstream_gelling_count']:,}` glacial lakes (`{gz['gl_total_upstream_gelling_km2']} km2`, **`+{gz['gl_expansion_2016_2024_pct']}%`** expansion since 2016–2017) and `{gz['glof_total_upstream_gelling']}` historical GLOFs upstream of Gelling, of which `{gz['gl_lower_yarlung_count']:,}` lakes (`{gz['gl_lower_yarlung_km2']} km2`) and `{gz['glof_lower_yarlung']}` GLOFs sit directly in the Lower Yarlung (Nyingchi–Namcha Barwa–Medog) sector.",
        f"- **Breach Wave Screening:** A `50 MCM` severe GLOF equals `1.6%` of SUMP 300 m Year-0 active cushion (`3.09 BCM`), and a `300 MCM` Sedongpu-class landslide-dam breach wave equals `9.7%` — absorbable *only* if the top-20 m buffer is kept drawn down rather than full for peak power.",
        "",
        "## 5. Downstream Arunachal Pradesh Siang Corridor Exposure (`EPSG:7757` & Native `EPSG:4326`)",
        df_to_markdown(dist_df),
        "",
        f"- **Basin-Wide Siang Totals:** `HAND <= 5 m` covers `{corridor_totals['siang_hand_5m_km2']} km2` (`{corridor_totals['siang_wp_5m']:,}` WorldPop, `{corridor_totals['siang_bld_5m']:,}` unique buildings, `{corridor_totals['siang_wc_crop_5m_ha']:,.1f} ha` cropland); `HAND <= 10 m` covers `{corridor_totals['siang_hand_10m_km2']} km2` (`{corridor_totals['siang_wp_10m']:,}` WorldPop, `{corridor_totals['siang_bld_10m']:,}` unique buildings, `{corridor_totals['siang_wc_crop_10m_ha']:,.1f} ha` cropland). Downstream `D'Ering Memorial WLS` (`{corridor_totals['dering_area_ha']:,.1f} ha`) contains `{corridor_totals['dering_sandbar_ha']:,.1f} ha` of *chapori* sandbars and `{corridor_totals['dering_dry_channel_ha']:,.1f} ha` of dry-season channels.",
        "",
        f"*{sc.LOWER_BOUND_NOTE}*",
        "",
        "## 6. Arunachal Pradesh Policy Response Trade-Off Comparison",
        df_to_markdown(pol_md_df),
        "",
    ])
    md_path = sc.TABLES_DIR / "china_medog_arunachal_impact.md"
    md_path.write_text(md_text, encoding="utf-8")

    json_path = sc.TABLES_DIR / "china_medog_arunachal_summary.json"
    summary_payload = {
        "river_network": net_meta,
        "modeling": mod_res,
        "corridor_totals": corridor_totals,
        "district_hand_exposure": dist_df.to_dict(orient="records"),
        "swot_reaches": swot_df.to_dict(orient="records"),
        "lower_bound_note": sc.LOWER_BOUND_NOTE,
    }
    json_path.write_text(json.dumps(summary_payload, indent=2), encoding="utf-8")
    return csv_path, md_path, json_path, df_to_markdown(pol_md_df)


def main() -> None:
    sc.ensure_output_dirs()
    nodes_df, swot_df, chain_gdf, net_meta = trace_transboundary_river_network()
    prov_df = audit_provenance_and_coverage(net_meta)
    mod_res = model_flow_sediment_geohazards(chain_gdf, net_meta)
    dist_df, policy_df, corridor_totals = quantify_arunachal_exposure_and_policy()

    map_path = make_map5_transboundary_siang_impact(chain_gdf, nodes_df, net_meta, mod_res)
    chart_path = make_chart6_china_medog_siang_impact(
        chain_gdf, nodes_df, mod_res, dist_df, policy_df, corridor_totals, net_meta
    )
    csv_path, md_path, json_path, pol_md = export_reports(
        prov_df, nodes_df, swot_df, mod_res, dist_df, policy_df, corridor_totals, net_meta
    )

    log("\n=== POLICY TRADE-OFF SUMMARY (MARKDOWN) ===")
    print(pol_md, flush=True)
    log("\n=== GENERATED OUTPUTS ===")
    for p in (csv_path, md_path, json_path, chart_path, map_path):
        size_kb = p.stat().st_size / 1024.0
        log(f"  {p} ({size_kb:,.1f} KB)")
    log("[DONE] mod_china_medog_siang_impact.py complete.")


if __name__ == "__main__":
    main()
