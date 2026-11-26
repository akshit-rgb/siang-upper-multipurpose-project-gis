"""
Master end-to-end runner for Modules 1 through 5 of the SUMP Policy Audit.
Prints timestamped progress lines with flush=True.
"""

from __future__ import annotations

import datetime as dt
import subprocess
import sys
import time
from pathlib import Path

SCRIPTS_DIR = Path(__file__).resolve().parent
MODULES = [
    "mod1_dem_volume_brune.py",
    "mod2_exposure_comparison.py",
    "mod3_flood_hydrology.py",
    "mod4_seismic_glof_resettlement.py",
    "mod5_maps_charts_latex.py",
]


def ts() -> str:
    return dt.datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def main() -> None:
    for script in MODULES:
        path = SCRIPTS_DIR / script
        print(f"\n{'=' * 72}\n[{ts()}] START {script}\n{'=' * 72}", flush=True)
        t0 = time.time()
        proc = subprocess.run([sys.executable, "-u", str(path)], check=False)
        elapsed = time.time() - t0
        if proc.returncode != 0:
            raise SystemExit(f"[{ts()}] ERROR {script} failed with exit code {proc.returncode} after {elapsed:.1f}s")
        print(f"[{ts()}] DONE  {script} ({elapsed:.1f}s)", flush=True)


if __name__ == "__main__":
    main()
