"""Step 2d: monthly SPI, SPEI-T and SPEI-P on the CRU TS 4.10 grid (0.5 deg), CONUS.

In:  raw/cru/cru_{pre,tmp,pet}_conus_<read_start>_<output_end>.nc  (from c_download_cru.py)
Out: derived/indices_cru_monthly.parquet
     one row per cell x month, output_start to output_end, columns
     lon, lat, year, month, spi_3 ... spei_p_12 (float32)

Method (same choices as the GWSC v2 pipeline):
  SPI     precipitation, gamma fit
  SPEI-T  precipitation minus Thornthwaite PET from CRU mean temperature, Pearson III fit
  SPEI-P  precipitation minus CRU Penman-Monteith PET (mm/day x days in month), Pearson III fit
  Scales from config (3, 6, 12 months). Fit on the fixed calibration period in
  config (1991-2020) for each cell and calendar month; every month from
  read_start on is scored against that fit. climate-indices 3.0.0 clips the
  output to +-3.09 and gives zero-precipitation months the probability of zero.
  read_start (1959) only supplies the lead-in months for the longer scales.

Cells: only cells with all three inputs (CRU has no PET on 30 coastal and island
slivers that do have precipitation), so the three indices share one footprint.

Run:  ~/us_mock_data/venv/Scripts/python.exe Codes/us_mock/02_indices/d_indices.py
      add --test for a quick run on the Iowa box only (output not written)
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
from climate_indices import compute, indices

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
from utils import data_path, log, read_config  # noqa: E402

IOWA = dict(lon=slice(-96.5, -90.5), lat=slice(40.5, 43.5))


def load_inputs(cfg: dict, test: bool) -> xr.Dataset:
    y1, y2 = cfg["read_start"], cfg["output_end"]
    ds = xr.merge([xr.open_dataset(data_path(cfg, "raw", "cru", f"cru_{v}_conus_{y1}_{y2}.nc"))[v]
                   for v in ("pre", "tmp", "pet")], join="exact")
    if test:
        ds = ds.sel(**IOWA)
    ds = ds.load()
    ds["pet"] = ds["pet"] * ds["time"].dt.days_in_month  # mm/day to mm/month
    ds["pet"].attrs["units"] = "mm/month"
    t0 = pd.Timestamp(ds["time"].values[0])  # CRU stamps mid-month
    if (t0.year, t0.month) != (y1, 1) or ds.sizes["time"] % 12:
        raise RuntimeError("inputs must start in January of read_start and cover whole years")
    return ds


def to_cells(ds: xr.Dataset) -> xr.Dataset:
    """Stack to (time, cell), keeping cells with complete pre, tmp and pet."""
    st = ds.stack(cell=("lat", "lon"))
    ok = {v: st[v].notnull().all("time") for v in ("pre", "tmp", "pet")}
    land = st["pre"].notnull().any("time")
    keep = ok["pre"] & ok["tmp"] & ok["pet"]
    log(f"cells with precipitation: {int(land.sum())}, with all three inputs: {int(keep.sum())}")
    if int((land & ~keep & ok["pet"]).sum()):
        raise RuntimeError("cells with PET but incomplete precipitation or temperature")
    return st.isel(cell=keep.values)


def compute_indices(cfg: dict, st: xr.Dataset) -> dict[str, np.ndarray]:
    y0 = cfg["read_start"]
    c1, c2 = cfg["calibration"]
    monthly = compute.Periodicity.monthly
    # time-major arrays of shape (time, 1, cell): three dimensions, so the library
    # reads them as one grid and fits every cell in one pass
    pre = st["pre"].values[:, None, :].astype("float64")
    tmp = st["tmp"].values[:, None, :].astype("float64")
    pet_p = st["pet"].values[:, None, :].astype("float64")
    lat = st["lat"].values[None, :].astype("float64")
    pet_t = indices.pet(temperature_celsius=tmp, latitude_degrees=lat,
                        data_start_year=y0, spatial_time_major=True)
    log(f"Thornthwaite PET: mean {np.nanmean(pet_t) * 12:.0f} mm/yr; "
        f"CRU Penman PET: mean {np.nanmean(pet_p) * 12:.0f} mm/yr")
    out = {}
    for s in cfg["scales"]:
        common = dict(scale=s, periodicity=monthly, data_start_year=y0,
                      calibration_year_initial=c1, calibration_year_final=c2,
                      spatial_time_major=True)
        out[f"spi_{s}"] = indices.spi(values=pre, distribution=indices.Distribution.gamma, **common)
        out[f"spei_t_{s}"] = indices.spei(precips_mm=pre, pet_mm=pet_t,
                                          distribution=indices.Distribution.pearson, **common)
        out[f"spei_p_{s}"] = indices.spei(precips_mm=pre, pet_mm=pet_p,
                                          distribution=indices.Distribution.pearson, **common)
        log(f"scale {s} done")
    for k, v in out.items():
        if v.shape != pre.shape:
            raise RuntimeError(f"{k}: shape {v.shape}, expected {pre.shape}")
        out[k] = v[:, 0, :]
    return out


def to_table(cfg: dict, st: xr.Dataset, idx: dict[str, np.ndarray]) -> pd.DataFrame:
    t = pd.DatetimeIndex(st["time"].values)
    n_t, n_c = len(t), st.sizes["cell"]
    df = pd.DataFrame({
        "lon": np.tile(st["lon"].values.astype("float32"), n_t),
        "lat": np.tile(st["lat"].values.astype("float32"), n_t),
        "year": np.repeat(t.year.values.astype("int16"), n_c),
        "month": np.repeat(t.month.values.astype("int8"), n_c),
    })
    for k, v in idx.items():
        df[k] = v.reshape(-1).astype("float32")  # (time, cell) row-major: time outer
    return df[df["year"] >= cfg["output_start"]].reset_index(drop=True)


def check(cfg: dict, df: pd.DataFrame) -> None:
    cols = [c for c in df.columns if c.startswith("sp")]
    c1, c2 = cfg["calibration"]
    cal = df[(df.year >= c1) & (df.year <= c2)]
    g = cal.groupby(["lon", "lat"])[cols]
    m, sd = g.mean(), g.std()
    summary = pd.DataFrame({
        "missing_%": df[cols].isna().mean() * 100,
        "at_clip_%": (df[cols].abs() >= 3.09 - 1e-6).mean() * 100,
        f"cell_mean_{c1}_{c2}_median": m.median(),
        f"cell_sd_{c1}_{c2}_median": sd.median(),
        "cell_mean_worst": m.abs().max(),
    }).round(3)
    log("checks per index (mean about 0 and sd about 1 in the calibration years):")
    print(summary.to_string(), flush=True)
    ia = df[(df.lon.between(-96.5, -90.5)) & (df.lat.between(40.5, 43.5)) & (df.year == 2012)]
    ia = ia.groupby("month")[cols].mean().loc[[6, 7, 8, 9]].round(2)
    log("Iowa box mean, June-September 2012 (2012 drought: well below -1 expected for 3 and 6 months):")
    print(ia.to_string(), flush=True)
    if (summary["missing_%"] > 1).any():
        raise RuntimeError("more than 1% missing for some index; inspect before use")


def main() -> None:
    test = "--test" in sys.argv
    cfg = read_config()
    ds = load_inputs(cfg, test)
    st = to_cells(ds)
    idx = compute_indices(cfg, st)
    df = to_table(cfg, st, idx)
    log(f"{len(df):,} rows, {df[['lon', 'lat']].drop_duplicates().shape[0]} cells, "
        f"{df.year.min()}-{df.year.max()}")
    check(cfg, df)
    if test:
        log("test run: nothing written")
        return
    out = data_path(cfg, "derived", "indices_cru_monthly.parquet")
    tmp = out.with_suffix(".tmp.parquet")
    df.to_parquet(tmp, index=False)
    tmp.replace(out)
    log("wrote", out.name, f"{out.stat().st_size / 1e6:.0f} MB")


if __name__ == "__main__":
    main()
