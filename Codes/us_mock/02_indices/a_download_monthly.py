"""Step 2a: ERA5 monthly means for the CONUS box from the Copernicus CDS.

Variables: total precipitation and 2 m temperature, monthly averaged reanalysis,
0.25 degree native grid, years read_start to output_end (config.yaml).
One request per block of years; each block is cached as one netCDF in
raw/era5_monthly/ and skipped if it already exists.

Units as delivered: tp is a mean daily rate in metres per day (multiply by
1000 and by the days in the month for a monthly total in mm); t2m is kelvin.
Those conversions happen in the index script, not here.

Run: py -3.13 Codes/us_mock/02_indices/a_download_monthly.py
"""
from __future__ import annotations

import sys
import zipfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
from utils import cds_client, data_path, log, read_config  # noqa: E402

DATASET = "reanalysis-era5-single-levels-monthly-means"
BLOCK_YEARS = 10


def year_blocks(y1: int, y2: int, size: int) -> list[tuple[int, int]]:
    return [(s, min(s + size - 1, y2)) for s in range(y1, y2 + 1, size)]


def request(cfg: dict, years: tuple[int, int]) -> dict:
    lon_min, lat_min, lon_max, lat_max = cfg["bbox"]
    return {
        "product_type": ["monthly_averaged_reanalysis"],
        "variable": ["total_precipitation", "2m_temperature"],
        "year": [str(y) for y in range(years[0], years[1] + 1)],
        "month": [f"{m:02d}" for m in range(1, 13)],
        "time": ["00:00"],
        "area": [lat_max, lon_min, lat_min, lon_max],  # north, west, south, east
        "data_format": "netcdf",
        "download_format": "unarchived",
    }


def merge_zip(zip_path: Path, out: Path) -> None:
    """Merge the per-stream netCDFs of a CDS zip into one file. tp is stamped
    06:00 and t2m 00:00 on the first of the month, so both are set to the month
    start before the merge."""
    import pandas as pd
    import xarray as xr

    unpack = out.parent / (out.stem + "_unzip")
    unpack.mkdir(exist_ok=True)
    with zipfile.ZipFile(zip_path) as z:
        names = [n for n in z.namelist() if n.endswith(".nc")]
        if not names:
            raise RuntimeError("no netCDF inside the CDS zip")
        z.extractall(unpack, members=names)
    parts = []
    for n in names:
        with xr.open_dataset(unpack / n) as d:
            d = d.load()
        t = pd.DatetimeIndex(d["valid_time"].values)
        d = d.assign_coords(valid_time=t.to_period("M").to_timestamp())
        parts.append(d.drop_vars(["number", "expver"], errors="ignore"))
    ds = xr.merge(parts, join="exact")
    missing = {"tp", "t2m"} - set(ds.data_vars)
    if missing:
        raise RuntimeError(f"variables missing from the CDS zip: {missing}")
    tmp_out = out.with_suffix(".tmp.nc")
    ds.to_netcdf(tmp_out)
    tmp_out.replace(out)
    for n in names:
        (unpack / n).unlink()
    unpack.rmdir()


def fetch(client, cfg: dict, years: tuple[int, int]) -> Path:
    out = data_path(cfg, "raw", "era5_monthly", f"era5_monthly_{years[0]}_{years[1]}.nc")
    if out.exists() and out.stat().st_size > 0:
        log("cached", out.name)
        return out
    part = out.with_suffix(".part")
    if not (part.exists() and zipfile.is_zipfile(part)):
        log("requesting", years[0], "-", years[1])
        client.retrieve(DATASET, request(cfg, years), str(part))
    # The CDS returns a zip with one netCDF per stream when variables differ in
    # type (t2m is instantaneous, tp is accumulated); merge them into one file
    if zipfile.is_zipfile(part):
        merge_zip(part, out)
        part.unlink()
    else:
        part.replace(out)
    log("wrote", out.name, f"{out.stat().st_size / 1e6:.1f} MB")
    return out


def check(files: list[Path], cfg: dict) -> None:
    import xarray as xr

    parts = [xr.open_dataset(f) for f in files]
    tname = "valid_time" if "valid_time" in parts[0].dims else "time"
    ds = xr.concat([p[["tp", "t2m"]] for p in parts], dim=tname)
    t = ds[tname].values
    log("variables:", list(ds.data_vars), "| dims:", dict(ds.sizes))
    log("first and last month:", str(t[0])[:7], str(t[-1])[:7])
    n_expected = 12 * (cfg["output_end"] - cfg["read_start"] + 1)
    if len(t) != n_expected:
        raise RuntimeError(f"{len(t)} months, expected {n_expected}")
    if ds["tp"].isnull().all(dim=tname).any() or ds["t2m"].isnull().all(dim=tname).any():
        raise RuntimeError("some grid points have no data at all")
    lat, lon = ds["latitude"].values, ds["longitude"].values
    log("grid: lon", lon.min(), "to", lon.max(), "| lat", lat.min(), "to", lat.max(),
        "| step", abs(float(lon[1] - lon[0])))
    log("tp units:", ds["tp"].attrs.get("units"), "| t2m units:", ds["t2m"].attrs.get("units"))
    for p in parts:
        p.close()


def main() -> None:
    cfg = read_config()
    client = cds_client()
    files = [fetch(client, cfg, b)
             for b in year_blocks(cfg["read_start"], cfg["output_end"], BLOCK_YEARS)]
    check(files, cfg)


if __name__ == "__main__":
    main()
