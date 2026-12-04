# Databricks notebook source
# =============================================================================
# C3. Drought detection per CMIP6 model, scenario and cell
# =============================================================================
# Turns C2's monthly SPI into drought events with the same rule as the ERA5
# arm (03_v2_Drought_Detection_pandas_udf.py), for the same two
# configurations:
#
#   S3-T-050   SPI-3,  start threshold -0.5
#   S12-T-050  SPI-12, start threshold -0.5
#
# An event is a run of consecutive months below the threshold (minimum one
# month). The rule is copied, not imported, as the arms are kept independent
# (ARCHITECTURE.md section 7); keep it identical to the ERA5 arm's.
#
# Counting rule, as in the ERA5 arm: events are detected on the whole series
# (1991-2070) and counted in the window their first month falls in
# (baseline 2000-2020, near 2025-2045, far 2050-2070), so a drought that runs
# across a window edge is not split and counted twice. A drought still under
# way in December 2070 is cut at the end of the data, so its length may be
# understated. Events that start outside every window keep window = null.
#
# Input:  cmip6/cmip6_spi.parquet (C2)
# Output: cmip6/cmip6_drought_events.parquet
#   One row per event: the ERA5 arm's event columns plus model, scenario and
#   window. C4 summarises them.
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
MIN_DURATION = 1
# (config_id, index column, start threshold) -- same as the ERA5 arm
CONFIGS = [
    ("S3-T-050",  "spi3",  -0.5),
    ("S12-T-050", "spi12", -0.5),
]
WINDOWS = {"baseline": (2000, 2020), "near": (2025, 2045), "far": (2050, 2070)}
SHARED_END  = 2020    # last year both scenarios share (C1)
VOLUME_PATH = f"/Volumes/projects/gwsc_drought/drought_outputs/operational/{COUNTRY_TAG}"
IN_PATH     = f"{VOLUME_PATH}/cmip6/cmip6_spi.parquet"
OUT_PATH    = f"{VOLUME_PATH}/cmip6/cmip6_drought_events.parquet"
# -----------------------------------------------------------------------------

import numpy as np
import pandas as pd

KEYS = ["model", "scenario", "x", "y"]
INDICES = sorted({idx for _, idx, _ in CONFIGS})


# -- Detection (same rule as the ERA5 arm) ------------------------------------
def severity_class(peak):
    if peak >= -1.0:                return "Mild"
    if -1.5 <= peak < -1.0:        return "Moderate"
    if -2.0 <= peak < -1.5:        return "Severe"
    return "Extreme"

def detect_runs(iv, dt, start_thr, min_duration):
    """Events for one series and config: runs of months below start_thr."""
    mask = ~np.isnan(iv)
    iv = iv[mask]; dt = dt[mask]
    n = len(iv)
    if n < min_duration:
        return []
    below = iv < start_thr
    if not below.any():
        return []
    # Run-length encoding of `below`
    change = np.flatnonzero(np.diff(below.astype(int))) + 1
    starts = np.concatenate(([0], change))
    ends = np.concatenate((change, [n]))   # exclusive end
    events = []
    for s, e in zip(starts, ends):
        if not below[s] or (e - s) < min_duration:
            continue
        ev = iv[s:e]; ed = dt[s:e]
        peak = float(np.min(ev))
        events.append({
            "drought_id": len(events) + 1,
            "start_date": pd.Timestamp(ed[0]),
            "end_date": pd.Timestamp(ed[-1]),
            "duration_months": int(len(ed)),
            "entry_index": float(ev[0]),
            "peak_index": peak,
            "peak_date": pd.Timestamp(ed[int(np.argmin(ev))]),
            "cum_deficit_neg": float(ev[ev < 0].sum()),
            "total_severity": float(ev.sum()),
            "min_cum_deficit": float(np.min(np.cumsum(ev))),
            "severity_class": severity_class(peak),
        })
    return events

def window_of(year):
    for name, (y0, y1) in WINDOWS.items():
        if y0 <= year <= y1:
            return name
    return None

EVENT_COLS = [
    "model", "scenario", "x", "y", "config_id", "index", "method", "start_thr",
    "min_duration", "drought_id", "start_date", "end_date", "duration_months",
    "entry_index", "peak_index", "peak_date", "cum_deficit_neg", "total_severity",
    "min_cum_deficit", "severity_class", "event_year", "window",
]

def detect_series(pdf: pd.DataFrame) -> pd.DataFrame:
    """Both configs for one model-scenario-cell series."""
    pdf = pdf.sort_values(["year", "month"]).reset_index(drop=True)
    dt = pd.to_datetime(dict(year=pdf["year"], month=pdf["month"], day=1)).values
    key = {k: pdf[k].iloc[0] for k in KEYS}
    out = []
    for cid, idx, thr in CONFIGS:
        iv = pdf[idx].to_numpy(dtype=float)
        for ev in detect_runs(iv, dt, thr, MIN_DURATION):
            ev2 = {**key, "config_id": cid, "index": idx, "method": "threshold",
                   "start_thr": thr, "min_duration": MIN_DURATION, **ev}
            ev2["start_date"] = str(ev2["start_date"].date())
            ev2["end_date"]   = str(ev2["end_date"].date())
            ev2["peak_date"]  = str(ev2["peak_date"].date())
            ev2["event_year"] = int(ev2["start_date"][:4])
            ev2["window"]     = window_of(ev2["event_year"])
            out.append(ev2)
    if not out:
        return pd.DataFrame(columns=EVENT_COLS)
    return pd.DataFrame(out)[EVENT_COLS]


# -- Run ----------------------------------------------------------------------
try:
    from pyspark.sql import SparkSession
    from pyspark.sql.types import StructType, StructField, DoubleType, IntegerType, StringType
    spark = SparkSession.builder.getOrCreate()
    print("Spark session active:", spark.version)
except ImportError:
    spark = None   # local test: call detect_series directly

if spark is not None:
    S, D, I = StringType(), DoubleType(), IntegerType()
    types = {"model": S, "scenario": S, "x": D, "y": D, "config_id": S, "index": S,
             "method": S, "start_thr": D, "min_duration": I, "drought_id": I,
             "start_date": S, "end_date": S, "duration_months": I, "entry_index": D,
             "peak_index": D, "peak_date": S, "cum_deficit_neg": D, "total_severity": D,
             "min_cum_deficit": D, "severity_class": S, "event_year": I, "window": S}
    schema = StructType([StructField(c, types[c]) for c in EVENT_COLS])

    spi_sdf = spark.read.parquet(IN_PATH).select(*KEYS, "year", "month", *INDICES)
    n_par = spark.sparkContext.defaultParallelism * 2
    print("Running detection per model-scenario-cell ...")
    events = (spi_sdf.repartition(n_par, *KEYS)
              .groupBy(*KEYS).applyInPandas(detect_series, schema=schema)
              .toPandas())
    n_series = spi_sdf.select(*KEYS).distinct().count()


# -- Checks -------------------------------------------------------------------
print(f"Events: {len(events):,} from {n_series:,} series")

# Every model, scenario and configuration must have events.
have = events.groupby(["model", "scenario", "config_id"]).size()
want = pd.MultiIndex.from_product(
    [sorted(events.model.unique()), sorted(events.scenario.unique()), [c[0] for c in CONFIGS]])
missing = want.difference(have.index)
if len(missing):
    raise ValueError(f"no events for {list(missing)[:5]} ...")

# Both scenarios share the series to SHARED_END (C1), so events that end
# before its last month must be the same in both. An event still under way in
# December SHARED_END may run on differently in each scenario, so it is left
# out.
k = ["model", "x", "y", "config_id", "start_date", "end_date", "peak_index"]
early = events[events.end_date < f"{SHARED_END}-12-01"]
a = early[early.scenario == "ssp245"][k].sort_values(k).reset_index(drop=True)
b = early[early.scenario == "ssp585"][k].sort_values(k).reset_index(drop=True)
if not a.equals(b):
    raise ValueError("ssp245 and ssp585 events differ inside the shared window")
print(f"Shared window: events ending before December {SHARED_END} identical in both scenarios")

# Events per decade per cell, median across models, by window.
n_cells = events.groupby(["x", "y"]).ngroups
rows = []
for name, (y0, y1) in WINDOWS.items():
    w = events[events.window == name]
    per_model = (w.groupby(["config_id", "scenario", "model"]).size()
                 / n_cells / (y1 - y0 + 1) * 10)
    dur = w.groupby(["config_id", "scenario", "model"]).duration_months.mean()
    rows.append(pd.DataFrame({"window": name,
                              "events_per_decade": per_model,
                              "mean_duration": dur}).reset_index())
summary = (pd.concat(rows).groupby(["config_id", "window", "scenario"])
           [["events_per_decade", "mean_duration"]].median().round(2))
print("Median across models:")
print(summary.to_string())


# -- Save ---------------------------------------------------------------------
events = events.astype({"x": float, "y": float, "drought_id": "int32",
                        "duration_months": "int32", "min_duration": "int32",
                        "event_year": "int32"})
if spark is not None:
    events.to_parquet(OUT_PATH, index=False)
    print(f"Saved: {OUT_PATH}")
