"""Step 2e: ERA5-Land monthly root-zone soil moisture for the CONUS box (CDS).

Dataset reanalysis-era5-land-monthly-means, volumetric soil water layers 1-3
(0-7, 7-28, 28-100 cm, m3/m3), 0.1 degree, years SM_YEARS. One request per block
of years. Each block is reduced at once to root-zone soil moisture,
    sm = (7 * swvl1 + 21 * swvl2 + 72 * swvl3) / 100   (depth-weighted, 0-100 cm)
and saved as raw/era5land_sm/rz_<y1>_<y2>.nc (float32, compressed); the raw
download is then deleted. Sea cells are missing in ERA5-Land and stay missing.

Run: py -3.13 Codes/us_mock/02_indices/e_download_soilm.py
"""
from __future__ import annotations

import sys
import zipfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
from utils import cds_client, data_path, log, read_config  # noqa: E402

DATASET = "reanalysis-era5-land-monthly-means"
SM_YEARS = (1980, 2023)
BLOCK_YEARS = 4
LAYERS = {"swvl1": 7.0, "swvl2": 21.0, "swvl3": 72.0}


def year_blocks(y1: int, y2: int, size: int) -> list[tuple[int, int]]:
    return [(s, min(s + size - 1, y2)) for s in range(y1, y2 + 1, size)]


def request(cfg: dict, years: tuple[int, int]) -> dict:
    lon_min, lat_min, lon_max, lat_max = cfg["bbox"]
    return {
        "product_type": ["monthly_averaged_reanalysis"],
        "variable": [f"volumetric_soil_water_layer_{i}" for i in (1, 2, 3)],
        "year": [str(y) for y in range(years[0], years[1] + 1)],
        "month": [f"{m:02d}" for m in range(1, 13)],
        "time": ["00:00"],
        "area": [lat_max, lon_min, lat_min, lon_max],  # north, west, south, east
        "data_format": "netcdf",
        "download_format": "unarchived",
    }


def open_download(part: Path):
    """The download is one netCDF, or a zip of netCDFs; return one dataset."""
    import xarray as xr

    if not zipfile.is_zipfile(part):
        with xr.open_dataset(part) as d:
            return d.load()
    unpack = part.parent / (part.stem + "_unzip")
    unpack.mkdir(exist_ok=True)
    with zipfile.ZipFile(part) as z:
        names = [n for n in z.namelist() if n.endswith(".nc")]
        if not names:
            raise RuntimeError("no netCDF inside the CDS zip")
        z.extractall(unpack, members=names)
    parts = []
    for n in names:
        with xr.open_dataset(unpack / n) as d:
            parts.append(d.load())
        (unpack / n).unlink()
    unpack.rmdir()
    return xr.merge(parts, join="exact")


def root_zone(ds, years: tuple[int, int]):
    import pandas as pd

    tname = "valid_time" if "valid_time" in ds.dims else "time"
    missing = set(LAYERS) - set(ds.data_vars)
    if missing:
        raise RuntimeError(f"layers missing from the download: {missing}")
    sm = sum(ds[v] * w for v, w in LAYERS.items()) / sum(LAYERS.values())
    t = pd.DatetimeIndex(ds[tname].values).to_period("M").to_timestamp()
    sm = sm.assign_coords({tname: t}).rename({tname: "time"}).astype("float32")
    n_expected = 12 * (years[1] - years[0] + 1)
    if sm.sizes["time"] != n_expected:
        raise RuntimeError(f"{sm.sizes['time']} months, expected {n_expected}")
    return sm.rename("sm").to_dataset().drop_vars(["number", "expver"], errors="ignore")


def fetch(client, cfg: dict, years: tuple[int, int]) -> Path:
    out = data_path(cfg, "raw", "era5land_sm", f"rz_{years[0]}_{years[1]}.nc")
    if out.exists() and out.stat().st_size > 0:
        log("cached", out.name)
        return out
    part = out.with_name(f"download_{years[0]}_{years[1]}.part")
    if not part.exists() or part.stat().st_size == 0:
        log("requesting", years[0], "-", years[1])
        client.retrieve(DATASET, request(cfg, years), str(part))
    ds = open_download(part)
    rz = root_zone(ds, years)
    v = rz["sm"]
    log(f"  {years[0]}-{years[1]}: sm mean {float(v.mean()):.3f}, range {float(v.min()):.3f}-{float(v.max()):.3f} m3/m3,"
        f" land share {float(v.isel(time=0).notnull().mean()):.2f}")
    tmp = out.with_suffix(".tmp.nc")
    rz.to_netcdf(tmp, encoding={"sm": {"zlib": True, "complevel": 4}})
    tmp.replace(out)
    part.unlink()
    log("wrote", out.name, f"{out.stat().st_size / 1e6:.1f} MB")
    return out


def main() -> None:
    cfg = read_config()
    client = cds_client()
    for b in year_blocks(SM_YEARS[0], SM_YEARS[1], BLOCK_YEARS):
        fetch(client, cfg, b)


if __name__ == "__main__":
    main()
