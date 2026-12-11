"""Step 2f: CMIP6 monthly fields for the CONUS box from the Copernicus CDS.

Used for the future half of the paper: monthly change factors (deltas) per model,
scenario and calendar month, applied to the observed CRU and nClimGrid inputs.

Dataset projections-cmip6, monthly, one realisation per model as the CDS serves it.
Models: one per modelling centre, spread over climate sensitivity (ECS, K):
    inm_cm5_0 1.9, gfdl_esm4 2.6, miroc6 2.6, mpi_esm1_2_lr 3.0, mri_esm2_0 3.1,
    cmcc_esm2 3.6, access_cm2 4.7, ukesm1_0_ll 5.3
All eight have every variable below for historical, SSP2-4.5 and SSP5-8.5 (checked
against the CDS constraints on 2026-12-09). Relative humidity is served for only six
models, so specific humidity is used; vapour pressure for Penman PET is computed
from it with a standard surface pressure from elevation.
Variables: tas, tasmax, tasmin (monthly means of daily values), pr, huss, sfcWind, rsds.
Periods:
    baseline 1991-2020 = historical 1991-2014 + scenario 2015-2020 (each scenario)
    mid-century 2041-2060, end of century 2081-2100
Area: the config box plus a 2 degree margin, so coarse model cells cover the edges.

One request per model x experiment x variable; each result is unpacked to
raw/cmip6/<model>/<experiment>_<variable>.nc and skipped if it already exists
(written as .part first, so a broken download never looks complete). Requests run a
few at a time; a failed request is logged and the rest go on; run again to retry.

Run: ~/us_mock_data/venv/Scripts/python.exe Codes/us_mock/02_indices/f_download_cmip6.py
     add --check to list what is missing without downloading
"""
from __future__ import annotations

import shutil
import sys
import tempfile
import zipfile
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
from utils import cds_client, data_path, log, read_config  # noqa: E402

DATASET = "projections-cmip6"
MODELS = ["inm_cm5_0", "gfdl_esm4", "miroc6", "mpi_esm1_2_lr", "mri_esm2_0",
          "cmcc_esm2", "access_cm2", "ukesm1_0_ll"]
VARIABLES = {
    "tas": "near_surface_air_temperature",
    "tasmax": "daily_maximum_near_surface_air_temperature",
    "tasmin": "daily_minimum_near_surface_air_temperature",
    "pr": "precipitation",
    "huss": "near_surface_specific_humidity",
    "sfcWind": "near_surface_wind_speed",
    "rsds": "surface_downwelling_shortwave_radiation",
}
YEARS = {
    "historical": list(range(1991, 2015)),
    "ssp2_4_5": list(range(2015, 2021)) + list(range(2041, 2061)) + list(range(2081, 2101)),
    "ssp5_8_5": list(range(2015, 2021)) + list(range(2041, 2061)) + list(range(2081, 2101)),
}
MARGIN = 2.0
WORKERS = 4


def request(cfg: dict, model: str, experiment: str, variable: str) -> dict:
    lon_min, lat_min, lon_max, lat_max = cfg["bbox"]
    return {
        "temporal_resolution": "monthly",
        "experiment": experiment,
        "variable": VARIABLES[variable],
        "model": model,
        "year": [str(y) for y in YEARS[experiment]],
        "month": [f"{m:02d}" for m in range(1, 13)],
        "area": [lat_max + MARGIN, lon_min - MARGIN, lat_min - MARGIN, lon_max + MARGIN],
    }


def unpack(zip_path: Path, out: Path) -> None:
    """Take the single data netCDF out of the CDS zip (the zip also holds metadata
    files). Only plain .nc member names are read; nothing else is extracted."""
    with zipfile.ZipFile(zip_path) as z:
        nc = [n for n in z.namelist() if n.endswith(".nc") and "/" not in n and ".." not in n]
        if len(nc) != 1:
            raise RuntimeError(f"expected one .nc in {zip_path.name}, found {nc}")
        part = out.with_suffix(".nc.part")
        with z.open(nc[0]) as src, open(part, "wb") as dst:
            shutil.copyfileobj(src, dst)
    part.replace(out)


def fetch(cfg: dict, raw: Path, model: str, experiment: str, variable: str) -> str:
    out = raw / model / f"{experiment}_{variable}.nc"
    if out.exists():
        return f"cached  {out.relative_to(raw)}"
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=raw) as tmp:
        zp = Path(tmp) / "download.zip"
        cds_client().retrieve(DATASET, request(cfg, model, experiment, variable), str(zp))
        unpack(zp, out)
    return f"saved   {out.relative_to(raw)} ({out.stat().st_size / 1e6:.1f} MB)"


def main() -> None:
    cfg = read_config()
    raw = data_path(cfg, "raw", "cmip6")
    raw.mkdir(parents=True, exist_ok=True)
    jobs = [(m, e, v) for m in MODELS for e in YEARS for v in VARIABLES]
    missing = [j for j in jobs if not (raw / j[0] / f"{j[1]}_{j[2]}.nc").exists()]
    log(f"{len(jobs)} files planned, {len(jobs) - len(missing)} cached, {len(missing)} to fetch")
    if "--check" in sys.argv:
        for m, e, v in missing:
            log(f"missing {m}/{e}_{v}.nc")
        return
    failed = []
    with ThreadPoolExecutor(max_workers=WORKERS) as pool:
        futures = {pool.submit(fetch, cfg, raw, *j): j for j in missing}
        for f in as_completed(futures):
            m, e, v = futures[f]
            try:
                log(f.result())
            except Exception as err:  # keep going; a rerun retries the failures
                failed.append((m, e, v))
                log(f"FAILED  {m}/{e}_{v}: {str(err).splitlines()[0][:200]}")
    log(f"done: {len(missing) - len(failed)} fetched, {len(failed)} failed")
    if failed:
        sys.exit(1)


if __name__ == "__main__":
    main()
