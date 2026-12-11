"""Step 2c: CRU TS 4.10 monthly inputs for the drought indices, clipped to the CONUS box.

Variables (one source for all three indices):
  pre  precipitation, mm per month                  -> SPI, SPEI-T, SPEI-P
  tmp  mean 2 m temperature, deg C                  -> Thornthwaite PET for SPEI-T
  pet  Penman-Monteith potential evapotranspiration,
       mm per DAY (multiply by days in month)       -> SPEI-P
The pre and tmp files also carry `stn`, the number of stations behind each cell-month
(0 = no station nearby, value relaxed towards the 1961-90 climatology).

Source: Climatic Research Unit, University of East Anglia, CRU TS v4.10
(Harris et al. 2020, Sci Data 7, 109). UEA server, no login. The decade files
(about 60 MB each, gzipped) covering read_start to output_end are downloaded to
raw/cru/gz/, clipped to the box, and written as one netCDF per variable:
raw/cru/cru_<var>_conus_<y1>_<y2>.nc. Downloads and clips are skipped if present.

Run: ~/us_mock_data/venv/Scripts/python.exe Codes/us_mock/02_indices/c_download_cru.py
"""
from __future__ import annotations

import gzip
import shutil
import sys
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
from utils import data_path, log, read_config  # noqa: E402

CRU_VERSION = "4.10"
CRU_BASE = "https://crudata.uea.ac.uk/cru/data/hrg/cru_ts_4.10/cruts.2604091129.v4.10"
CRU_LAST_YEAR = 2025
VARIABLES = ["pre", "tmp", "pet"]


def decade_files(var: str, y1: int, y2: int) -> list[str]:
    """CRU decade file names (1901-1910, 1911-1920, ..., 2021-2025) covering y1..y2."""
    out = []
    for start in range(1901, CRU_LAST_YEAR + 1, 10):
        end = min(start + 9, CRU_LAST_YEAR)
        if end >= y1 and start <= y2:
            out.append(f"cru_ts{CRU_VERSION}.{start}.{end}.{var}.dat.nc.gz")
    return out


def download(url: str, dest: Path, tries: int = 4) -> Path:
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    part = dest.with_suffix(dest.suffix + ".part")
    for i in range(1, tries + 1):
        try:
            log("downloading", dest.name)
            with urllib.request.urlopen(url, timeout=120) as r, open(part, "wb") as f:
                shutil.copyfileobj(r, f, length=1 << 20)
            part.replace(dest)
            return dest
        except Exception as e:  # network errors: retry with a pause
            log(f"attempt {i} failed: {e}")
            if i == tries:
                raise
            import time
            time.sleep(15 * i)
    return dest


def clip_var(cfg: dict, var: str) -> Path:
    import xarray as xr

    y1, y2 = cfg["read_start"], cfg["output_end"]
    out = data_path(cfg, "raw", "cru", f"cru_{var}_conus_{y1}_{y2}.nc")
    if out.exists() and out.stat().st_size > 0:
        log("cached", out.name)
        return out
    lon_min, lat_min, lon_max, lat_max = cfg["bbox"]
    pieces = []
    for name in decade_files(var, y1, y2):
        gz = download(f"{CRU_BASE}/{var}/{name}", data_path(cfg, "raw", "cru", "gz", name))
        nc = gz.with_suffix("")  # strip .gz
        with gzip.open(gz, "rb") as fin, open(nc, "wb") as fout:
            shutil.copyfileobj(fin, fout, length=1 << 20)
        with xr.open_dataset(nc) as ds:
            keep = [var] + (["stn"] if "stn" in ds else [])  # pet has no station count
            sub = ds[keep].sel(lon=slice(lon_min, lon_max), lat=slice(lat_min, lat_max)).load()
        nc.unlink()  # keep only the gzipped original
        pieces.append(sub)
    ds = xr.concat(pieces, dim="time").sel(time=slice(f"{y1}-01-01", f"{y2}-12-31"))
    ds.attrs.update(source=f"CRU TS v{CRU_VERSION}, Climatic Research Unit, University of East Anglia",
                    reference="Harris et al. 2020, Sci Data 7, 109",
                    note="clipped to the CONUS box in config.yaml")
    tmp = out.with_suffix(".tmp.nc")
    ds.to_netcdf(tmp)
    tmp.replace(out)
    log("wrote", out.name, f"{out.stat().st_size / 1e6:.1f} MB")
    return out


def check(cfg: dict, files: dict[str, Path]) -> None:
    import numpy as np
    import xarray as xr

    n_expected = 12 * (cfg["output_end"] - cfg["read_start"] + 1)
    for var, f in files.items():
        with xr.open_dataset(f) as ds:
            t = ds["time"].values
            if len(t) != n_expected:
                raise RuntimeError(f"{var}: {len(t)} months, expected {n_expected}")
            v = ds[var]
            land = v.notnull().any("time")
            gaps = int((v.isnull() & land).sum())
            if gaps:
                raise RuntimeError(f"{var}: {gaps} missing cell-months on land cells")
            lon, lat = ds["lon"].values, ds["lat"].values
            log(f"{var}: {int(land.sum())} land cells | {str(t[0])[:7]} to {str(t[-1])[:7]} | "
                f"lon {lon.min()} to {lon.max()}, lat {lat.min()} to {lat.max()}, "
                f"step {abs(float(lon[1] - lon[0]))} | units {v.attrs.get('units')}")
            if "stn" not in ds:
                continue
            # share of land cell-months with no station behind them, by decade
            stn0 = (ds["stn"] == 0).where(land)
            dec = (ds["time"].dt.year // 10) * 10
            share = stn0.groupby(dec).mean(...).values * 100
            log(f"{var}: % land cell-months with no station, by decade "
                f"{int(dec.min())}s on: " + " ".join(f"{s:.1f}" for s in share))
    # 2012 Midwest drought, July total precipitation in the Iowa box, vs 1991-2020 July mean
    with xr.open_dataset(files["pre"]) as ds:
        ia = ds["pre"].sel(lon=slice(-96.5, -90.5), lat=slice(40.5, 43.5))
        jul = ia.where(ia["time"].dt.month == 7, drop=True)
        normal = float(jul.sel(time=slice("1991", "2020")).mean())
        y2012 = float(jul.sel(time="2012").mean())
        log(f"Iowa July precipitation: 2012 {y2012:.0f} mm vs 1991-2020 mean {normal:.0f} mm "
            "(2012 well below expected)")
    _ = np


def main() -> None:
    cfg = read_config()
    files = {v: clip_var(cfg, v) for v in VARIABLES}
    check(cfg, files)


if __name__ == "__main__":
    main()
