"""Step 2g: monthly CMIP6 change factors (deltas) on the CRU 0.5 degree cells.

In:  raw/cmip6/<model>/<experiment>_<variable>.nc   (f_download_cmip6.py)
     raw/era5_orography.nc                          (downloaded here once: ERA5 surface
                                                     geopotential, for surface pressure)
     raw/cru/cru_pet_conus_*.nc                     (cell list and a PET sanity check)
Out: derived/future/cmip6_deltas.parquet
     one row per model x scenario x period x cell x calendar month:
       d_tas, d_tasmax, d_tasmin   additive change, deg C
       r_pr, r_pet                 ratio change, capped to [RATIO_MIN, RATIO_MAX]
       r_pr_raw, r_pet_raw         the same before the cap (for reporting only)

Method (delta method, one change factor per calendar month):
  baseline = 1991-2020 = historical 1991-2014 + that scenario's 2015-2020
  periods  = mid 2041-2060, end 2081-2100; scenarios SSP2-4.5 and SSP5-8.5
  Each model's climatology (mean of each calendar month over the years) is taken on
  its own grid; temperature changes are future minus baseline, precipitation and PET
  changes are future over baseline. The change fields are then interpolated
  bilinearly to the CRU cell centres (the request box has a 2 degree margin, so
  every CRU cell sits inside the model grid).
  PET for the ratio is FAO-56 Penman-Monteith (grass reference, the same family as
  CRU PET), computed per model month from tas, tasmax, tasmin, huss, sfcWind and rsds:
    vapour pressure from specific humidity and surface pressure; surface pressure
    from elevation (FAO-56 eq. 7); wind from 10 m to 2 m (eq. 47); net radiation from
    rsds with albedo 0.23 and the FAO-56 net longwave term; soil heat flux 0.
  Ratios are capped because a near-zero baseline month (a dry month, or winter PET)
  can give a huge ratio; the share of capped values is reported.

Run:  ~/us_mock_data/venv/Scripts/python.exe -I Codes/us_mock/02_indices/g_cmip6_deltas.py
"""
from __future__ import annotations

import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
from utils import cds_client, data_path, log, read_config  # noqa: E402

MODELS = ["inm_cm5_0", "gfdl_esm4", "miroc6", "mpi_esm1_2_lr", "mri_esm2_0",
          "cmcc_esm2", "access_cm2", "ukesm1_0_ll"]
SCENARIOS = ["ssp2_4_5", "ssp5_8_5"]
BASELINE = (1991, 2020)
PERIODS = {"mid": (2041, 2060), "end": (2081, 2100)}
VARS = ["tas", "tasmax", "tasmin", "pr", "huss", "sfcWind", "rsds"]
RATIO_MIN, RATIO_MAX = 0.25, 4.0
MID_MONTH_DOY = np.array([15, 46, 74, 105, 135, 166, 196, 227, 258, 288, 319, 349])


# ---------------------------------------------------------------- inputs

def orography(cfg: dict) -> xr.DataArray:
    """ERA5 surface elevation (m) on the config box plus a margin; downloaded once."""
    out = data_path(cfg, "raw", "era5_orography.nc")
    if not out.exists():
        lon_min, lat_min, lon_max, lat_max = cfg["bbox"]
        req = {"product_type": ["reanalysis"], "variable": ["geopotential"],
               "year": ["2020"], "month": ["01"], "day": ["01"], "time": ["00:00"],
               "area": [lat_max + 3, lon_min - 3, lat_min - 3, lon_max + 3],
               "data_format": "netcdf", "download_format": "unarchived"}
        with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
            part = Path(tmp) / "z.nc"
            cds_client().retrieve("reanalysis-era5-single-levels", req, str(part))
            part.replace(out)
        log("downloaded", out.name)
    ds = xr.open_dataset(out)
    z = ds["z"].squeeze(drop=True) / 9.80665
    z = z.rename({"latitude": "lat", "longitude": "lon"}).sortby("lat")
    return z.clip(min=0)


def read_var(raw: Path, model: str, exp: str, var: str) -> xr.DataArray:
    ds = xr.open_dataset(raw / model / f"{exp}_{var}.nc",
                         decode_times=xr.coders.CFDatetimeCoder(use_cftime=True))
    da = ds[var]
    da = da.assign_coords(year=("time", [t.year for t in da["time"].values]),
                          month=("time", [t.month for t in da["time"].values]))
    lon = da["lon"].values
    da = da.assign_coords(lon=np.where(lon > 180, lon - 360, lon)).sortby("lon").sortby("lat")
    return da.load()


def model_series(raw: Path, model: str, scenario: str) -> dict[str, xr.DataArray]:
    """Historical + scenario, one monthly series per variable, on the model grid."""
    out = {}
    for v in VARS:
        h, s = read_var(raw, model, "historical", v), read_var(raw, model, scenario, v)
        da = xr.concat([h, s], dim="time")
        years = da["year"].values
        if len(np.unique(np.c_[years, da["month"].values], axis=0)) != da.sizes["time"]:
            raise RuntimeError(f"{model} {scenario} {v}: duplicate months")
        out[v] = da
    ref = out["tas"]
    for v in VARS[1:]:
        if not (np.allclose(out[v]["lat"], ref["lat"]) and np.allclose(out[v]["lon"], ref["lon"])):
            raise RuntimeError(f"{model}: {v} is on a different grid from tas")
        out[v] = out[v].assign_coords(lat=ref["lat"], lon=ref["lon"])
    return out


# ---------------------------------------------------------------- FAO-56 Penman-Monteith

def sat_vp(t):
    return 0.6108 * np.exp(17.27 * t / (t + 237.3))


def extraterrestrial_rad(lat_deg: np.ndarray, doy: np.ndarray) -> np.ndarray:
    """Ra, MJ m-2 day-1 (FAO-56 eq. 21), shape (month, lat)."""
    phi = np.radians(lat_deg)[None, :]
    j = doy[:, None]
    dr = 1 + 0.033 * np.cos(2 * np.pi * j / 365)
    dec = 0.409 * np.sin(2 * np.pi * j / 365 - 1.39)
    ws = np.arccos(np.clip(-np.tan(phi) * np.tan(dec), -1, 1))
    return 24 * 60 / np.pi * 0.0820 * dr * (ws * np.sin(phi) * np.sin(dec)
                                            + np.cos(phi) * np.cos(dec) * np.sin(ws))


def penman_fao56(f: dict[str, xr.DataArray], elev: xr.DataArray) -> xr.DataArray:
    """Monthly reference ET (mm/day) on the model grid."""
    t = f["tas"] - 273.15
    tx = f["tasmax"] - 273.15
    tn = f["tasmin"] - 273.15
    p = 101.3 * ((293 - 0.0065 * elev) / 293) ** 5.26                 # kPa
    q = f["huss"]
    ea = q * p / (0.622 + 0.378 * q)
    es = (sat_vp(tx) + sat_vp(tn)) / 2
    ea = np.minimum(ea, es)
    delta = 4098 * sat_vp(t) / (t + 237.3) ** 2
    gamma = 0.000665 * p
    u2 = f["sfcWind"] * 4.87 / np.log(67.8 * 10 - 5.42)
    rs = f["rsds"] * 0.0864                                            # W m-2 to MJ m-2 day-1
    ra = xr.DataArray(extraterrestrial_rad(f["tas"]["lat"].values, MID_MONTH_DOY),
                      dims=("m", "lat"), coords={"m": np.arange(1, 13), "lat": f["tas"]["lat"]})
    ra = ra.sel(m=f["tas"]["month"]).drop_vars("m")
    rso = (0.75 + 2e-5 * elev) * ra
    rns = 0.77 * rs
    rnl = 4.903e-9 * ((tx + 273.16) ** 4 + (tn + 273.16) ** 4) / 2 \
        * (0.34 - 0.14 * np.sqrt(ea)) * (1.35 * np.minimum(rs / rso, 1.0) - 0.35)
    rn = rns - rnl
    et0 = (0.408 * delta * rn + gamma * 900 / (t + 273) * u2 * (es - ea)) / (delta + gamma * (1 + 0.34 * u2))
    return et0.clip(min=0)


# ---------------------------------------------------------------- deltas

def clim(da: xr.DataArray, y1: int, y2: int) -> xr.DataArray:
    sel = da.where((da["year"] >= y1) & (da["year"] <= y2), drop=True)
    n = sel.groupby("month").count("time")
    if int(n.min()) != y2 - y1 + 1:
        raise RuntimeError(f"{da.name}: {y1}-{y2} not complete ({int(n.min())} years in some month)")
    return sel.groupby("month").mean("time")


def to_cells(da: xr.DataArray, cells: pd.DataFrame) -> np.ndarray:
    """Bilinear interpolation of a (month, lat, lon) field to the CRU cells: (month, cell)."""
    out = da.interp(lon=xr.DataArray(cells["lon"].values, dims="cell"),
                    lat=xr.DataArray(cells["lat"].values, dims="cell"))
    v = out.transpose("month", "cell").values
    if np.isnan(v).any():
        raise RuntimeError("CRU cell outside the model grid")
    return v


def cru_cells_and_pet(cfg: dict) -> tuple[pd.DataFrame, np.ndarray]:
    y1, y2 = cfg["read_start"], cfg["output_end"]
    pet = xr.open_dataset(data_path(cfg, "raw", "cru", f"cru_pet_conus_{y1}_{y2}.nc"))["pet"]
    pet = pet.sel(time=slice(f"{BASELINE[0]}-01-01", f"{BASELINE[1]}-12-31"))
    c = pet.groupby("time.month").mean("time").stack(cell=("lat", "lon"))
    c = c.isel(cell=c.notnull().all("month").values)
    cells = pd.DataFrame({"lat": c["lat"].values, "lon": c["lon"].values})
    return cells, c.transpose("month", "cell").values


def main() -> None:
    cfg = read_config()
    raw = data_path(cfg, "raw", "cmip6")
    cells, cru_pet = cru_cells_and_pet(cfg)
    log(f"{len(cells)} CRU cells with PET")
    z = orography(cfg)
    rows, checks = [], []
    for model in MODELS:
        for sc in SCENARIOS:
            f = model_series(raw, model, sc)
            elev = z.interp(lat=f["tas"]["lat"], lon=f["tas"]["lon"]).fillna(0)
            f["pet"] = penman_fao56(f, elev)
            base = {v: clim(f[v], *BASELINE) for v in ["tas", "tasmax", "tasmin", "pr", "pet"]}
            pet_b = to_cells(base["pet"], cells)
            checks.append({"model": model, "scenario": sc,
                           "pet_base_mm_yr": float(np.mean(pet_b.sum(0) * 30.44)),
                           "cru_pet_mm_yr": float(np.mean(cru_pet.sum(0) * 30.44)),
                           "pattern_corr": float(np.corrcoef(pet_b.ravel(), cru_pet.ravel())[0, 1])})
            for per, (y1, y2) in PERIODS.items():
                fut = {v: clim(f[v], y1, y2) for v in base}
                d = {f"d_{v}": to_cells(fut[v] - base[v], cells) for v in ["tas", "tasmax", "tasmin"]}
                for v in ["pr", "pet"]:
                    d[f"r_{v}_raw"] = to_cells(fut[v] / base[v], cells)
                    d[f"r_{v}"] = np.clip(d[f"r_{v}_raw"], RATIO_MIN, RATIO_MAX)
                n_c = len(cells)
                df = pd.DataFrame({
                    "model": model, "scenario": sc, "period": per,
                    "lon": np.tile(cells["lon"].values, 12).astype("float32"),
                    "lat": np.tile(cells["lat"].values, 12).astype("float32"),
                    "month": np.repeat(np.arange(1, 13), n_c).astype("int8")})
                for k, v in d.items():
                    df[k] = v.reshape(-1).astype("float32")          # (month, cell): month outer
                rows.append(df)
            log(f"{model} {sc} done")
    out = pd.concat(rows, ignore_index=True)
    for k in ["model", "scenario", "period"]:
        out[k] = out[k].astype("category")

    # checks
    chk = pd.DataFrame(checks)
    log("baseline 1991-2020 Penman PET from each model vs CRU PET (CONUS cell mean, mm/yr):")
    print(chk.round(2).to_string(index=False), flush=True)
    gs = out[out["month"].between(4, 9)]
    summ = gs.groupby(["scenario", "period", "model"], observed=True).agg(
        d_tas=("d_tas", "mean"), d_tasmax=("d_tasmax", "mean"), r_pr=("r_pr", "mean"), r_pet=("r_pet", "mean"))
    log("growing-season (Apr-Sep) mean change over CONUS cells:")
    print(summ.round(3).to_string(), flush=True)
    cap = {v: float(((out[f"r_{v}_raw"] < RATIO_MIN) | (out[f"r_{v}_raw"] > RATIO_MAX)).mean() * 100)
           for v in ["pr", "pet"]}
    log(f"capped ratios: pr {cap['pr']:.3f}%, pet {cap['pet']:.3f}% of cell-months")
    if out[[c for c in out.columns if c.startswith(("d_", "r_"))]].isna().any().any():
        raise RuntimeError("missing change factors")
    if not (chk["pattern_corr"] > 0.8).all():
        raise RuntimeError("model baseline PET pattern far from CRU PET; check the Penman inputs")
    bad = summ[(summ["d_tas"] <= 0)]
    if len(bad):
        raise RuntimeError(f"growing-season warming not positive for {list(bad.index)}")

    dest = data_path(cfg, "derived", "future", "cmip6_deltas.parquet")
    tmp = dest.with_suffix(".tmp.parquet")
    out.to_parquet(tmp, index=False)
    tmp.replace(dest)
    log(f"wrote {dest.name}: {len(out):,} rows, {dest.stat().st_size / 1e6:.0f} MB")


if __name__ == "__main__":
    main()
