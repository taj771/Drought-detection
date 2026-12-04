# Databricks notebook source
# =============================================================================
# C4. Change per model and projection from ERA5
# =============================================================================
# Turns C3's drought events (and C2's SPI) into projected drought statistics,
# with the change-factor (delta) method of the team's CMIP6 templates
# (ConsecutiveDryDays_Template.R).
#
# Four statistics, per pixel, configuration and window, each for ERA5 and for
# every model and scenario:
#   frequency        droughts per decade (droughts counted by start year)
#   duration         mean drought length in months (0 when there is none)
#   time_in_drought  % of months with SPI below the threshold
#   peak_spi         mean lowest SPI of the droughts (none when there is none)
# A baseline drought still under way in December 2020 is cut there, as the
# ERA5 record ends then (see cut_at).
#
# Steps:
#   1. For each model, compare its future window (near 2025-2045, far
#      2050-2070) with its own baseline (2000-2020), per pixel:
#      frequency, duration and time in drought as a ratio future / baseline
#      (0/0 = 1, x/0 = 2, as in the team template); peak SPI as a difference
#      future - baseline, since SPI is negative.
#   2. Projection = ERA5 2000-2020 value x ratio (or + difference), per pixel.
#      ERA5 enters only here; the models give the change, not the level.
#   3. Average over the area (the country, and each zone when the ERA5 run
#      wrote pixel_zones.parquet), per model.
#   4. Across models: median and 2.5% / 97.5% quantiles, and how many models
#      put the area above or below ERA5. Done for all models and again without
#      SENSITIVITY_DROP (KIOST-ESM, the model furthest from ERA5's rainfall
#      pattern in the baseline check; see README).
#
# Inputs (VOLUME_PATH):
#   cmip6/cmip6_spi.parquet            (C2)
#   cmip6/cmip6_drought_events.parquet (C3)
#   spi_results.parquet                (ERA5 arm, 01)
#   all_drought_events.parquet         (ERA5 arm, 03)
#   pixel_zones.parquet                (ERA5 arm, 00; optional)
# Outputs (VOLUME_PATH/cmip6):
#   cmip6_change_pixel.parquet       one row per model, scenario, window,
#                                    configuration, statistic and pixel
#   cmip6_projection_summary.parquet one row per area, configuration,
#                                    scenario, window, statistic and model set
# =============================================================================

# -- JOB SETTINGS -------------------------------------------------------------
def job_param(name, default):
    """Job parameter on Databricks (arrives as a notebook widget); default elsewhere."""
    try:
        return dbutils.widgets.get(name).strip() or default
    except Exception:
        return default

COUNTRY_TAG = job_param("COUNTRY", "Benin")
print(f"=== COUNTRY = {COUNTRY_TAG} ===")

# -- USER SETTINGS ------------------------------------------------------------
# (config_id, index column, threshold) -- same as C3 and the ERA5 arm
CONFIGS = [
    ("S3-T-050",  "spi3",  -0.5),
    ("S12-T-050", "spi12", -0.5),
]
BASELINE = ("baseline", 2000, 2020)
FUTURES  = [("near", 2025, 2045), ("far", 2050, 2070)]
RATIO_STATS = ["frequency", "duration", "time_in_drought"]
DIFF_STATS  = ["peak_spi"]
SENSITIVITY_DROP = "KIOST-ESM"
QUANTILES = (0.025, 0.975)

VOLUME_PATH  = f"/Volumes/projects/gwsc_drought/drought_outputs/operational/{COUNTRY_TAG}"
CMIP_SPI     = f"{VOLUME_PATH}/cmip6/cmip6_spi.parquet"
CMIP_EVENTS  = f"{VOLUME_PATH}/cmip6/cmip6_drought_events.parquet"
ERA5_SPI     = f"{VOLUME_PATH}/spi_results.parquet"
ERA5_EVENTS  = f"{VOLUME_PATH}/all_drought_events.parquet"
ZONES_PATH   = f"{VOLUME_PATH}/pixel_zones.parquet"
OUT_PIXEL    = f"{VOLUME_PATH}/cmip6/cmip6_change_pixel.parquet"
OUT_SUMMARY  = f"{VOLUME_PATH}/cmip6/cmip6_projection_summary.parquet"
# -----------------------------------------------------------------------------

import os
import numpy as np
import pandas as pd

WINDOWS = [BASELINE] + FUTURES
STATS = RATIO_STATS + DIFF_STATS
INDICES = sorted({idx for _, idx, _ in CONFIGS})
STAT_COLS = ["x", "y", "config_id", "window", "stat", "value"]


def cut_at(e: pd.DataFrame, spi: pd.DataFrame, idx: str, end_year: int) -> pd.DataFrame:
    """Cut droughts still under way at the end of end_year there: length and
    peak use only the months up to December end_year. The ERA5 record ends in
    December 2020, so ERA5 baseline droughts are cut there; cutting the model
    baseline the same way keeps the two like for like (and makes both
    scenarios' baselines identical)."""
    cut = f"{end_year}-12-01"
    late = e.end_date > cut
    if not late.any():
        return e
    e = e.copy()
    for i, r in e[late].iterrows():
        s = spi[(spi.x == r.x) & (spi.y == r.y)]
        ym = s.year * 100 + s.month
        start = int(r.start_date[:4]) * 100 + int(r.start_date[5:7])
        v = s.loc[(ym >= start) & (ym <= end_year * 100 + 12), idx]
        e.at[i, "duration_months"] = len(v)
        e.at[i, "peak_index"] = v.min()
    return e


def pixel_stats(spi: pd.DataFrame, ev: pd.DataFrame) -> pd.DataFrame:
    """The four statistics per pixel, configuration and window for one series
    set (ERA5, or one model and scenario). Windows are by drought start year;
    baseline droughts are cut at the end of the baseline (see cut_at)."""
    px = spi[["x", "y"]].drop_duplicates()
    out = []
    for cid, idx, thr in CONFIGS:
        e_c = ev[ev.config_id == cid]
        for w, y0, y1 in WINDOWS:
            s = spi[(spi.year >= y0) & (spi.year <= y1)]
            below = (s[idx] < thr).astype(float).where(s[idx].notna())
            tid = below.groupby([s.x, s.y]).mean().mul(100).rename("time_in_drought")
            e = e_c[(e_c.event_year >= y0) & (e_c.event_year <= y1)]
            if w == BASELINE[0]:
                e = cut_at(e, spi, idx, y1)
            g = e.groupby(["x", "y"]).agg(n=("duration_months", "size"),
                                          duration=("duration_months", "mean"),
                                          peak_spi=("peak_index", "mean"))
            df = px.merge(g, on=["x", "y"], how="left").merge(
                tid.reset_index(), on=["x", "y"], how="left")
            df["frequency"] = df["n"].fillna(0) / (y1 - y0 + 1) * 10
            df["duration"] = df["duration"].fillna(0)
            long = df.melt(id_vars=["x", "y"], value_vars=STATS,
                           var_name="stat", value_name="value")
            long["config_id"] = cid
            long["window"] = w
            out.append(long[STAT_COLS])
    return pd.concat(out, ignore_index=True)


def model_stats(spi: pd.DataFrame, ev: pd.DataFrame) -> pd.DataFrame:
    """pixel_stats for one model and scenario, keyed (cogroup function)."""
    key = spi[["model", "scenario"]].iloc[0]
    out = pixel_stats(spi, ev)
    out.insert(0, "scenario", key.scenario)
    out.insert(0, "model", key.model)
    # Plain object strings: concatenated Arrow-backed strings arrive as chunked
    # arrays, which Spark's output conversion rejects
    for c in ["model", "scenario", "config_id", "window", "stat"]:
        out[c] = out[c].astype(object)
    return out


def change(base: pd.Series, fut: pd.Series, stat: str) -> pd.Series:
    """Model change future vs baseline: ratio (0/0 = 1, x/0 = 2) or difference."""
    if stat in DIFF_STATS:
        return fut - base
    r = fut / base.where(base != 0)
    r = r.where(base != 0, np.where(fut == 0, 1.0, 2.0))
    return r


# -- Run ----------------------------------------------------------------------
try:
    from pyspark.sql import SparkSession
    from pyspark.sql.types import StructType, StructField, DoubleType, StringType
    spark = SparkSession.builder.getOrCreate()
    print("Spark session active:", spark.version)
except ImportError:
    spark = None   # local test: build cmip_stats, era5_spi, era5_ev, zones directly

if spark is not None:
    S, D = StringType(), DoubleType()
    schema = StructType([StructField(c, t) for c, t in [
        ("model", S), ("scenario", S), ("x", D), ("y", D), ("config_id", S),
        ("window", S), ("stat", S), ("value", D)]])
    spi_sdf = spark.read.parquet(CMIP_SPI).select("model", "scenario", "x", "y",
                                                  "year", "month", *INDICES)
    ev_sdf = spark.read.parquet(CMIP_EVENTS).select(
        "model", "scenario", "x", "y", "config_id", "event_year",
        "start_date", "end_date", "duration_months", "peak_index")
    print("Statistics per model and scenario ...")
    cmip_stats = (spi_sdf.groupBy("model", "scenario")
                  .cogroup(ev_sdf.groupBy("model", "scenario"))
                  .applyInPandas(model_stats, schema=schema)
                  .toPandas())
    era5_spi = pd.read_parquet(ERA5_SPI, columns=["x", "y", "year", "month", *INDICES])
    era5_ev = pd.read_parquet(ERA5_EVENTS, columns=["x", "y", "config_id", "event_year",
                                                    "start_date", "end_date",
                                                    "duration_months", "peak_index"])
    zones = pd.read_parquet(ZONES_PATH) if os.path.exists(ZONES_PATH) else None

# ERA5 baseline statistics per pixel
era5_stats = pixel_stats(era5_spi[(era5_spi.year >= BASELINE[1]) & (era5_spi.year <= BASELINE[2])],
                         era5_ev)
era5_base = (era5_stats[era5_stats.window == BASELINE[0]]
             .drop(columns="window").rename(columns={"value": "era5_base"}))

# Per pixel: model change and projection
k = ["model", "scenario", "x", "y", "config_id", "stat"]
base = (cmip_stats[cmip_stats.window == BASELINE[0]]
        .drop(columns="window").rename(columns={"value": "model_base"}))
fut = (cmip_stats[cmip_stats.window != BASELINE[0]]
       .rename(columns={"value": "model_future"}))
pix = fut.merge(base, on=k, how="left")
pix["change"] = np.nan
for st in STATS:
    m = pix.stat == st
    pix.loc[m, "change"] = change(pix.loc[m, "model_base"], pix.loc[m, "model_future"], st)
pix["change_type"] = np.where(pix.stat.isin(DIFF_STATS), "difference", "ratio")
pix = pix.merge(era5_base, on=["x", "y", "config_id", "stat"], how="left")
pix["projection"] = np.where(pix.change_type == "ratio",
                             pix.era5_base * pix.change, pix.era5_base + pix.change)

# Areas: the country, plus each zone when the ERA5 run wrote the zone lookup
px = pix[["x", "y"]].drop_duplicates()
areas = px.assign(area_type="country", area=COUNTRY_TAG)
if zones is not None:
    z = zones[["x", "y", "zone"]].dropna().rename(columns={"zone": "area"})
    areas = pd.concat([areas, px.merge(z, on=["x", "y"]).assign(area_type="zone")],
                      ignore_index=True)

# Per model: area mean of the projection, and of ERA5 over the same pixels
# (peak SPI is missing where a pixel has no drought in a window)
a = pix.merge(areas, on=["x", "y"])
a["era5_same"] = a.era5_base.where(a.projection.notna())
g = ["area_type", "area", "config_id", "scenario", "window", "stat"]
per_model = (a.groupby(g + ["model"])
             .agg(projection=("projection", "mean"), era5_same=("era5_same", "mean"))
             .reset_index())
era5_area = (a[a.model == a.model.iloc[0]].drop_duplicates(["area_type", "area", "x", "y", "config_id", "stat"])
             .groupby(["area_type", "area", "config_id", "stat"]).era5_base.mean()
             .rename("era5_base").reset_index())

# Across models, for all models and without SENSITIVITY_DROP
rows = []
for label, pm in [("all", per_model),
                  (f"without {SENSITIVITY_DROP}", per_model[per_model.model != SENSITIVITY_DROP])]:
    d = pm.projection - pm.era5_same
    s = (pm.assign(up=d > 1e-9, down=d < -1e-9, diff=d)
         .groupby(g).agg(n_models=("model", "nunique"),
                         proj_median=("projection", "median"),
                         proj_q025=("projection", lambda v: v.quantile(QUANTILES[0])),
                         proj_q975=("projection", lambda v: v.quantile(QUANTILES[1])),
                         change_median=("diff", "median"),
                         n_up=("up", "sum"), n_down=("down", "sum"))
         .reset_index())
    rows.append(s.assign(model_set=label))
summary = pd.concat(rows, ignore_index=True).merge(
    era5_area, on=["area_type", "area", "config_id", "stat"], how="left")
summary = summary[["area_type", "area", "config_id", "scenario", "window", "stat",
                   "model_set", "n_models", "era5_base", "proj_median", "proj_q025",
                   "proj_q975", "change_median", "n_up", "n_down"]]


# -- Checks -------------------------------------------------------------------
n_px = cmip_stats[["x", "y"]].drop_duplicates().shape[0]
n_era5 = era5_spi[["x", "y"]].drop_duplicates().merge(
    cmip_stats[["x", "y"]].drop_duplicates()).shape[0]
print(f"Pixels: {n_px} CMIP6, {n_era5} matched to ERA5")
if n_era5 != n_px:
    raise ValueError("CMIP6 pixels missing from the ERA5 run")

# Both scenarios share 2000-2020 (C1), so their baselines must agree
b = base.pivot_table(index=["model", "x", "y", "config_id", "stat"],
                     columns="scenario", values="model_base", dropna=False)
gap = (b["ssp245"] - b["ssp585"]).abs().max()
if gap > 1e-9:
    raise ValueError(f"baseline differs between scenarios (max {gap})")
print("Baseline identical in both scenarios")

# Ratios must be finite; only peak SPI may be missing (no drought in a window)
bad = pix[(pix.change_type == "ratio") & ~np.isfinite(pix.change)]
if len(bad):
    raise ValueError(f"{len(bad)} ratios not finite")
print("Peak SPI missing (no drought in a window), share of pixel rows:",
      round(pix[pix.stat == "peak_spi"].change.isna().mean() * 100, 1), "%")

pd.set_option("display.width", 200)
show = summary[(summary.area_type == "country") & (summary.model_set == "all")].copy()
show["projection (2.5-97.5%)"] = (show.proj_median.round(2).astype(str) + " ("
                                  + show.proj_q025.round(2).astype(str) + " to "
                                  + show.proj_q975.round(2).astype(str) + ")")
show["models up/down"] = show.n_up.astype(int).astype(str) + "/" + show.n_down.astype(int).astype(str)
print(f"\n{COUNTRY_TAG}, all models: ERA5 2000-2020 and median projection")
print(show.sort_values(["stat", "config_id", "window", "scenario"])
      [["stat", "config_id", "window", "scenario", "era5_base",
        "projection (2.5-97.5%)", "models up/down"]]
      .round(2).to_string(index=False))

s = summary[summary.area_type == "country"].pivot_table(
    index=["stat", "config_id", "window", "scenario"], columns="model_set",
    values="proj_median")
print(f"\nMedian projection with and without {SENSITIVITY_DROP}")
print(s.round(2).to_string())


# -- Save ---------------------------------------------------------------------
if spark is not None:
    pix.to_parquet(OUT_PIXEL, index=False)
    summary.to_parquet(OUT_SUMMARY, index=False)
    print(f"Saved: {OUT_PIXEL}\nSaved: {OUT_SUMMARY}")
