"""Step 2h: future SPI, SPEI-T and SPEI-P by the delta method, scored on the frozen fit.

In:  raw/cru/cru_{pre,tmp,pet}_conus_*.nc         (same inputs as d_indices.py)
     derived/future/cmip6_deltas.parquet           (g_cmip6_deltas.py)
     derived/indices_cru_monthly.parquet           (d_indices.py; zero-change check only)
Out: derived/future/indices_<scenario>_<period>.parquet, one file per scenario x period,
     one row per model x cell x growing-season month (April-September) of 1981-2023:
     model, lon, lat, year, month, spi_3 ... spei_p_12, pre (changed precipitation, mm)

Method:
  Future weather = the observed CRU months of 1980-2023 with each model's monthly change
  applied: precipitation x r_pr, Penman PET x r_pet, temperature + d_tas (Thornthwaite
  PET is recomputed from the changed temperature). The years keep their observed order,
  so each future year is "that observed year, in the warmer climate".
  Frozen fit: the changed block is appended after the observed record (1959-2025) and
  the indices are computed on the joined series with the calibration years set to
  1991-2020, which lie in the observed part. The fit is therefore exactly the observed
  one used in d_indices.py; the changed block is only scored against it. The 1980 lead-in
  year of the block absorbs the join, so 1981 onward uses only changed months.
  Thornthwaite heat index: climate-indices computes it from the mean of the whole input
  series, so appending warmer years would silently change the observed PET and the fit.
  Here it is frozen at the observed record's value (what d_indices.py used), with the
  same equation; the code checks it reproduces the library on the observed series.
  Zero-change check: the same machinery with all changes set to zero must reproduce
  indices_cru_monthly.parquet for 1981-2023.

Re-standardised variant (--restd, step F4): each index is fitted on the changed block
  itself (calibration = the changed 1991-2020), and the Thornthwaite heat index comes from
  the whole observed record with the temperature change added, as if the index were set
  up afresh in the future climate. Drought is then measured against the new normal, so
  the mean shift of F2 is removed by construction. Zero-change check as above (the fit
  uses only the calibration years, and a zero change gives the observed heat index).
  Out: derived/future/indices_restd_<scenario>_<period>.parquet (same layout).

Run:  ~/us_mock_data/venv/Scripts/python.exe -I Codes/us_mock/02_indices/h_future_indices.py [--restd]
"""
from __future__ import annotations

import calendar
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from climate_indices import compute, eto, indices

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from utils import data_path, log, read_config  # noqa: E402
from d_indices import load_inputs, to_cells  # noqa: E402

BLOCK = (1980, 2023)       # changed years; 1980 is lead-in for the 12-month scale
KEEP = (1981, 2023)        # yield window
GS = [4, 5, 6, 7, 8, 9]
INDEX_COLS = [f"{k}_{s}" for s in (3, 6, 12) for k in ("spi", "spei_t", "spei_p")]


# ---------------------------------------------------------------- Thornthwaite, frozen heat index

def heat_index(tmp: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Heat index I and exponent a per cell from a (time, cell) series of whole years,
    as climate-indices computes them (negative temperatures count as zero)."""
    v = np.maximum(tmp, 0.0).reshape(-1, 12, tmp.shape[1])
    i = np.sum(np.power(np.nanmean(v, axis=0) / 5.0, 1.514), axis=0)
    a = 6.75e-07 * i ** 3 - 7.71e-05 * i ** 2 + 1.792e-02 * i + 0.49239
    return i, a


def thornthwaite(tmp: np.ndarray, lat: np.ndarray, start_year: int, i: np.ndarray, a: np.ndarray) -> np.ndarray:
    """Monthly Thornthwaite PET (mm/month) for a (time, cell) series of whole years,
    with a given heat index; same equation and day lengths as climate-indices."""
    v = np.maximum(tmp, 0.0).reshape(-1, 12, tmp.shape[1])
    lat_r = np.radians(lat)
    dl = {leap: eto._monthly_mean_daylight_hours(lat_r, leap) for leap in (False, True)}   # (12, cell)
    out = np.empty_like(v)
    for y in range(v.shape[0]):
        leap = calendar.isleap(start_year + y)
        days = (eto._MONTH_DAYS_LEAP if leap else eto._MONTH_DAYS_NONLEAP)[:, None]
        out[y] = 16 * (dl[leap] / 12.0) * (days / 30.0) * ((10.0 * v[y] / i) ** a)
    return out.reshape(tmp.shape)


# ---------------------------------------------------------------- indices on a joined series

def joined_indices(cfg: dict, obs: dict[str, np.ndarray], blk: dict[str, np.ndarray],
                   n_rep: int) -> dict[str, np.ndarray]:
    """obs: observed (time, cell) pre, pet_t, pet_p for read_start..output_end.
    blk: changed (block time, cell * n_rep) arrays. Returns each index on the block
    months, (block time, cell * n_rep)."""
    y0 = cfg["read_start"]
    c1, c2 = cfg["calibration"]
    n_obs = obs["pre"].shape[0]
    j = {k: np.concatenate([np.tile(obs[k], (1, n_rep)), blk[k]], axis=0)[:, None, :] for k in obs}
    common = dict(periodicity=compute.Periodicity.monthly, data_start_year=y0,
                  calibration_year_initial=c1, calibration_year_final=c2, spatial_time_major=True)
    out = {}
    for s in cfg["scales"]:
        out[f"spi_{s}"] = indices.spi(values=j["pre"], scale=s, distribution=indices.Distribution.gamma, **common)
        out[f"spei_t_{s}"] = indices.spei(precips_mm=j["pre"], pet_mm=j["pet_t"], scale=s,
                                          distribution=indices.Distribution.pearson, **common)
        out[f"spei_p_{s}"] = indices.spei(precips_mm=j["pre"], pet_mm=j["pet_p"], scale=s,
                                          distribution=indices.Distribution.pearson, **common)
    return {k: v[n_obs:, 0, :] for k, v in out.items()}


def block_indices(cfg: dict, blk: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
    """Indices fitted on the block alone (re-standardised): calibration 1991-2020 within
    the block. Same shapes as joined_indices."""
    c1, c2 = cfg["calibration"]
    j = {k: v[:, None, :] for k, v in blk.items()}
    common = dict(periodicity=compute.Periodicity.monthly, data_start_year=BLOCK[0],
                  calibration_year_initial=c1, calibration_year_final=c2, spatial_time_major=True)
    out = {}
    for s in cfg["scales"]:
        out[f"spi_{s}"] = indices.spi(values=j["pre"], scale=s, distribution=indices.Distribution.gamma, **common)
        out[f"spei_t_{s}"] = indices.spei(precips_mm=j["pre"], pet_mm=j["pet_t"], scale=s,
                                          distribution=indices.Distribution.pearson, **common)
        out[f"spei_p_{s}"] = indices.spei(precips_mm=j["pre"], pet_mm=j["pet_p"], scale=s,
                                          distribution=indices.Distribution.pearson, **common)
    return {k: v[:, 0, :] for k, v in out.items()}


def change_block(obs_blk: dict[str, np.ndarray], lat: np.ndarray, i: np.ndarray, a: np.ndarray,
                 d: dict[str, np.ndarray], restd: bool = False) -> dict[str, np.ndarray]:
    """Apply (12, cell) change factors to the observed block months; returns changed
    pre, pet_t, pet_p of shape (block time, cell). restd: heat index from the whole
    observed record (obs_blk["tmp_full"]) plus the change, instead of the frozen one."""
    n_y = obs_blk["pre"].shape[0] // 12
    rep = lambda f: np.tile(f, (n_y, 1))                                       # noqa: E731
    tmp = obs_blk["tmp"] + rep(d["d_tas"])
    if restd:
        full = obs_blk["tmp_full"]
        i, a = heat_index(full + np.tile(d["d_tas"], (full.shape[0] // 12, 1)))
    return {"pre": obs_blk["pre"] * rep(d["r_pr"]),
            "pet_t": thornthwaite(tmp, lat, BLOCK[0], i, a),
            "pet_p": obs_blk["pet_p"] * rep(d["r_pet"])}


def keep_mask(n_t: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    years = np.repeat(np.arange(BLOCK[0], BLOCK[1] + 1), 12)
    months = np.tile(np.arange(1, 13), BLOCK[1] - BLOCK[0] + 1)
    m = (years >= KEEP[0]) & np.isin(months, GS)
    assert len(years) == n_t
    return m, years[m], months[m]


def main() -> None:
    cfg = read_config()
    restd = "--restd" in sys.argv
    run = (lambda o, blk, n: block_indices(cfg, blk)) if restd else (lambda o, blk, n: joined_indices(cfg, o, blk, n))  # noqa: E731
    prefix = "indices_restd_" if restd else "indices_"
    log("re-standardised: each index fitted on the changed block" if restd else "frozen: indices scored on the observed fit")
    st = to_cells(load_inputs(cfg, test=False))
    y0, y_end = cfg["read_start"], cfg["output_end"]
    lon, lat = st["lon"].values, st["lat"].values
    n_c = len(lon)
    obs = {"pre": st["pre"].values.astype("float64"), "tmp": st["tmp"].values.astype("float64"),
           "pet_p": st["pet"].values.astype("float64")}
    i, a = heat_index(obs["tmp"])
    obs["pet_t"] = thornthwaite(obs["tmp"], lat, y0, i, a)
    lib = indices.pet(temperature_celsius=obs["tmp"][:, None, :], latitude_degrees=lat[None, :],
                      data_start_year=y0, spatial_time_major=True)[:, 0, :]
    err = float(np.nanmax(np.abs(obs["pet_t"] - lib)))
    log(f"Thornthwaite with frozen heat index vs climate-indices on the observed series: max diff {err:.2e} mm")
    if err > 1e-6:
        raise RuntimeError("own Thornthwaite does not match the library")

    t_years = np.repeat(np.arange(y0, y_end + 1), 12)
    b = (t_years >= BLOCK[0]) & (t_years <= BLOCK[1])
    obs_blk = {k: obs[k][b] for k in ("pre", "tmp", "pet_p")}
    obs_blk["tmp_full"] = obs["tmp"]
    m, yy, mm = keep_mask(int(b.sum()))
    o = {k: obs[k] for k in ("pre", "pet_t", "pet_p")}

    # zero-change check against d_indices.py output
    zero = {"d_tas": np.zeros((12, n_c)), "r_pr": np.ones((12, n_c)), "r_pet": np.ones((12, n_c))}
    z = run(o, change_block(obs_blk, lat, i, a, zero, restd), 1)
    ref = pd.read_parquet(data_path(cfg, "derived", "indices_cru_monthly.parquet"))
    ref = ref[(ref.year >= KEEP[0]) & (ref.year <= KEEP[1]) & ref.month.isin(GS)]
    mine = pd.DataFrame({"lon": np.tile(lon, m.sum()).astype("float32"), "lat": np.tile(lat, m.sum()).astype("float32"),
                         "year": np.repeat(yy, n_c), "month": np.repeat(mm, n_c)})
    for k in INDEX_COLS:
        mine[k] = z[k][m].reshape(-1)
    cmp = ref.merge(mine, on=["lon", "lat", "year", "month"], suffixes=("_ref", ""))
    if len(cmp) != len(ref) or len(cmp) != len(mine):
        raise RuntimeError(f"zero-change rows do not line up: ref {len(ref)}, mine {len(mine)}, joined {len(cmp)}")
    worst = max(float(np.nanmax(np.abs(cmp[k] - cmp[f"{k}_ref"]))) for k in INDEX_COLS)
    nan_gap = sum(int((cmp[k].isna() != cmp[f"{k}_ref"].isna()).sum()) for k in INDEX_COLS)
    log(f"zero-change check: max |diff| vs indices_cru_monthly = {worst:.2e}, missing mismatches {nan_gap}")
    if worst > 1e-5 or nan_gap:
        raise RuntimeError("zero-change run does not reproduce the observed indices")
    del z, ref, mine, cmp

    # changed runs: one batch per scenario x period, all models side by side
    dl = pd.read_parquet(data_path(cfg, "derived", "future", "cmip6_deltas.parquet"))
    dl[["lon", "lat"]] = dl[["lon", "lat"]].round(4)
    key = pd.DataFrame({"lon": np.round(lon, 4), "lat": np.round(lat, 4), "cell": np.arange(n_c)})
    for (sc, per), g in dl.groupby(["scenario", "period"], observed=True):
        models = sorted(g["model"].unique())
        blk = {"pre": [], "pet_t": [], "pet_p": []}
        for mdl in models:
            gm = g[g["model"] == mdl].merge(key, on=["lon", "lat"], how="inner")
            if len(gm) != 12 * n_c:
                raise RuntimeError(f"{mdl} {sc} {per}: change factors for {len(gm) // 12} of {n_c} cells")
            d = {}
            for k in ("d_tas", "r_pr", "r_pet"):
                arr = np.full((12, n_c), np.nan)
                arr[gm["month"].values - 1, gm["cell"].values] = gm[k].values
                d[k] = arr
            for k, v in change_block(obs_blk, lat, i, a, d, restd).items():
                blk[k].append(v)
        blk = {k: np.concatenate(v, axis=1) for k, v in blk.items()}
        res = run(o, blk, len(models))
        n_k = int(m.sum())
        df = pd.DataFrame({
            "model": np.repeat(models, n_k * n_c),
            "lon": np.tile(np.tile(lon, n_k), len(models)).astype("float32"),
            "lat": np.tile(np.tile(lat, n_k), len(models)).astype("float32"),
            "year": np.tile(np.repeat(yy, n_c), len(models)).astype("int16"),
            "month": np.tile(np.repeat(mm, n_c), len(models)).astype("int8")})
        # (time, model*cell) -> model outer, then time, then cell
        flat = lambda x: x[m].reshape(n_k, len(models), n_c).transpose(1, 0, 2).reshape(-1)  # noqa: E731
        for k in INDEX_COLS:
            df[k] = flat(res[k]).astype("float32")
        df["pre"] = flat(blk["pre"]).astype("float32")
        df["model"] = df["model"].astype("category")
        miss = df[INDEX_COLS].isna().mean().max() * 100
        gsm = df.groupby("model", observed=True)[["spi_3", "spei_t_3", "spei_p_3"]].mean().round(2)
        log(f"{sc} {per}: {len(models)} models, {len(df):,} rows, max missing {miss:.2f}%; "
            f"mean growing-season index (observed 1981-2023 is about 0):")
        print(gsm.T.to_string(), flush=True)
        if miss > 1:
            raise RuntimeError("more than 1% missing in a future index")
        dest = data_path(cfg, "derived", "future", f"{prefix}{sc}_{per}.parquet")
        tmp = dest.with_suffix(".tmp.parquet")
        df.to_parquet(tmp, index=False)
        tmp.replace(dest)
        log(f"wrote {dest.name} ({dest.stat().st_size / 1e6:.0f} MB)")


if __name__ == "__main__":
    main()
