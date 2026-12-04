# Databricks notebook source
# =============================================================================
# 03_v2. Drought Detection — PySpark Pandas UDF (distributed, multi-node)
# =============================================================================
# Turns the monthly SPI series into discrete drought events, one pixel per
# applyInPandas call, for the two production configurations:
#
#   S3-T-050   SPI-3,  start threshold -0.5
#   S12-T-050  SPI-12, start threshold -0.5
#
# An event is a run of consecutive months below the threshold (minimum one
# month). The research repository runs the wider set (SPEI, other scales and
# thresholds, cumulative method); this script keeps the production two only.
#
# Counting rule: droughts are detected on the full SPI series 01 writes
# (OUTPUT_START-REF_END, 1975-2020, all scored against the one 1991-2020 fit)
# and counted by the year they start. The summaries keep only droughts that
# start in the baseline window (BASELINE_START-BASELINE_END, 2000-2020), so
# droughts starting before 2000 are left out. A drought still under way in
# December 2020 is cut at the end of the record, so its length may be
# understated. Detecting on the full series means a drought that starts in the
# 1990s and runs into 2000 is not split and recounted as a new 2000 drought.
# all_drought_events keeps every event from 1975 on; the R figure templates
# split it by start year into the periods set in Drought.yaml ("1985" =
# 1975-1995, "2010" = 2000-2020).
#
# Input (parquet, VOLUME_PATH):
#   spi_results.parquet   — from 01_v2
#
# Outputs (parquet, VOLUME_PATH):
#   all_drought_events.parquet  — one row per event, all of OUTPUT_START-REF_END
#   drought_summary_yearly_baseline<start>_<end>.parquet
#                               — per config, country and start year
#   drought_annual_summary_baseline<start>_<end>.parquet
#                               — per config and country
# =============================================================================

# -- JOB SETTINGS -------------------------------------------------------------
# On Databricks this file runs as its own job task, and the job parameters
# arrive as notebook widgets, so every task in a run uses the same values.
# Run anywhere else (no dbutils), the defaults below are used.
def job_param(name, default):
    """Job parameter on Databricks (arrives as a notebook widget); default elsewhere."""
    try:
        return dbutils.widgets.get(name).strip() or default
    except Exception:
        return default

COUNTRY_TAG      = job_param("COUNTRY", "Benin")
# Fit window (01), detection start and baseline window (reporting), see databricks.yml.
REF_START        = int(job_param("REF_START", "1991"))
REF_END          = int(job_param("REF_END", "2020"))
OUTPUT_START     = int(job_param("OUTPUT_START", "1975"))
BASELINE_START   = int(job_param("BASELINE_START", "2000"))
BASELINE_END     = int(job_param("BASELINE_END", "2020"))
if not OUTPUT_START <= REF_START <= BASELINE_START <= BASELINE_END <= REF_END:
    raise ValueError(f"need OUTPUT_START {OUTPUT_START} <= REF_START {REF_START} <= "
                     f"baseline {BASELINE_START}-{BASELINE_END} <= REF_END {REF_END}")
print(f"=== COUNTRY = {COUNTRY_TAG}, detect {OUTPUT_START}-{REF_END}, "
      f"BASELINE {BASELINE_START}-{BASELINE_END} ===")

# -- USER SETTINGS ------------------------------------------------------------
MIN_DURATION     = 1
# (config_id, index column, start threshold)
CONFIGS = [
    ("S3-T-050",  "spi3",  -0.5),
    ("S12-T-050", "spi12", -0.5),
]
VOLUME_PATH      = f"/Volumes/projects/gwsc_drought/drought_outputs/operational/{COUNTRY_TAG}"
# -----------------------------------------------------------------------------

from pyspark.sql import SparkSession
spark = SparkSession.builder.getOrCreate()

import os
import numpy as np
import pandas as pd
from pyspark.sql import functions as F
from pyspark.sql.types import (
    StructType, StructField, DoubleType, IntegerType, StringType
)

print("Spark session active:", spark.version)

SPI_PATH = f"{VOLUME_PATH}/spi_results.parquet"
INDICES  = sorted({idx for _, idx, _ in CONFIGS})
BASELINE_TAG = f"baseline{BASELINE_START}_{BASELINE_END}"


# -- Step 1: Load SPI (Spark) -------------------------------------------------
print("Loading spi_results.parquet...")
spi = (
    spark.read.parquet(SPI_PATH)
    .select("x", "y", "country", "year", "month", *INDICES)
    .filter((F.col("year") >= OUTPUT_START) & (F.col("year") <= REF_END))
    .filter(F.col("country") == COUNTRY_TAG)
)

# Repartition by pixel for even UDF distribution
n_par = spark.sparkContext.defaultParallelism * 2
spi = spi.repartition(n_par, "x", "y")
print(f"SPI ready. Partitions: {n_par}. Configurations: {[c[0] for c in CONFIGS]}")


# -- Step 2: Detection (runs inside the pandas UDF, per pixel) -----------------
def severity_class(peak):
    if peak >= -1.0:                return "Mild"
    if -1.5 <= peak < -1.0:        return "Moderate"
    if -2.0 <= peak < -1.5:        return "Severe"
    return "Extreme"

def detect_runs(iv, dt, start_thr, min_duration):
    """Events for one pixel and config: runs of months below start_thr."""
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

EVENT_SCHEMA = StructType([
    StructField("x", DoubleType()), StructField("y", DoubleType()),
    StructField("country", StringType()),
    StructField("config_id", StringType()), StructField("index", StringType()),
    StructField("method", StringType()), StructField("start_thr", DoubleType()),
    StructField("min_duration", IntegerType()),
    StructField("drought_id", IntegerType()),
    StructField("start_date", StringType()), StructField("end_date", StringType()),
    StructField("duration_months", IntegerType()),
    StructField("entry_index", DoubleType()), StructField("peak_index", DoubleType()),
    StructField("peak_date", StringType()),
    StructField("cum_deficit_neg", DoubleType()), StructField("total_severity", DoubleType()),
    StructField("min_cum_deficit", DoubleType()), StructField("severity_class", StringType()),
    StructField("event_year", IntegerType()),
])

def detect_pixel(pdf: pd.DataFrame) -> pd.DataFrame:
    """Both configs for one pixel. pdf = one pixel's monthly time series."""
    pdf = pdf.sort_values(["year", "month"]).reset_index(drop=True)
    dt = pd.to_datetime(dict(year=pdf["year"], month=pdf["month"], day=1)).values
    px = float(pdf["x"].iloc[0]); py = float(pdf["y"].iloc[0])
    country = pdf["country"].iloc[0]
    out = []
    for cid, idx, thr in CONFIGS:
        iv = pdf[idx].to_numpy(dtype=float)
        for ev in detect_runs(iv, dt, thr, MIN_DURATION):
            ev2 = {"x": px, "y": py, "country": country,
                   "config_id": cid, "index": idx, "method": "threshold",
                   "start_thr": thr, "min_duration": MIN_DURATION, **ev}
            ev2["start_date"] = str(ev2["start_date"].date())
            ev2["end_date"]   = str(ev2["end_date"].date())
            ev2["peak_date"]  = str(ev2["peak_date"].date())
            ev2["event_year"] = int(ev2["start_date"][:4])
            out.append(ev2)
    if not out:
        return pd.DataFrame(columns=[f.name for f in EVENT_SCHEMA.fields])
    return pd.DataFrame(out)[[f.name for f in EVENT_SCHEMA.fields]]

print("Running distributed detection...")
events_sdf = spi.groupBy("x", "y").applyInPandas(detect_pixel, schema=EVENT_SCHEMA)
events_sdf = events_sdf.filter(~F.isnan("peak_index") & F.col("country").isNotNull()).cache()
n_events = events_sdf.count()
print(f"Detection complete: {n_events:,} events")


# -- Step 3: Summaries (distributed Spark aggregations) -----------------------
# total pixels per country (from index data, pre-detection)
ppc = (spi.select("x", "y", "country").distinct()
       .groupBy("country").agg(F.count(F.lit(1)).alias("total_pixels_country")))

grp = ["config_id", "index", "method", "start_thr", "min_duration", "country", "event_year"]

# Summaries count only droughts that start inside the baseline window (see the
# counting rule in the header). all_drought_events keeps every event.
baseline_events = events_sdf.filter(
    (F.col("event_year") >= BASELINE_START) & (F.col("event_year") <= BASELINE_END))

# Per-pixel-year, then per-config-year
px_yr = baseline_events.groupBy(*grp, "x", "y").agg(
    F.count(F.lit(1)).alias("pixel_n_events"),
    F.mean("duration_months").alias("pixel_mean_duration"),
    F.mean("peak_index").alias("pixel_mean_peak"),
    F.mean("total_severity").alias("pixel_mean_severity"),
)

cy = px_yr.groupBy(*grp).agg(
    F.count(F.lit(1)).alias("pixels_with_drought"),
    F.sum("pixel_n_events").alias("total_pixel_events"),
    F.round(F.mean("pixel_n_events"), 1).alias("mean_events_per_pixel"),
    F.round(F.mean("pixel_mean_duration"), 1).alias("mean_duration_months"),
    F.round(F.mean("pixel_mean_peak"), 2).alias("mean_peak_index"),
    F.round(F.mean("pixel_mean_severity"), 2).alias("mean_total_severity"),
)

drought_summary_yearly = (cy.join(ppc, on="country", how="left")
    .withColumn("pct_pixels_affected",
                F.round(100 * F.col("pixels_with_drought") / F.col("total_pixels_country"), 1)))

# Annual summary — one row per config per country. Per-year averages divide by
# the full baseline length, so a year with no drought starts counts as zero
# rather than being left out (which would push the averages up).
N_BASELINE_YEARS = BASELINE_END - BASELINE_START + 1
gcfg = ["config_id", "index", "method", "start_thr", "min_duration", "country"]
drought_annual_summary = (drought_summary_yearly.groupBy(*gcfg).agg(
    F.round(F.sum("total_pixel_events") /
            (F.first("total_pixels_country") * F.lit(N_BASELINE_YEARS)), 3
            ).alias("annual_freq_events"),
    F.round(F.sum("pct_pixels_affected") / F.lit(N_BASELINE_YEARS), 1).alias("annual_pct_pixels"),
    F.round(F.mean("mean_duration_months"), 1).alias("annual_mean_duration"),
    F.round(F.mean("mean_peak_index"), 2).alias("annual_mean_peak"),
    F.round(F.mean("mean_total_severity"), 2).alias("annual_mean_severity"),
))


# -- Step 4: Write outputs (collect to driver, Volume parquet) ----------------
print("Writing outputs...")
os.makedirs(VOLUME_PATH, exist_ok=True)

drought_summary_yearly.toPandas().to_parquet(
    f"{VOLUME_PATH}/drought_summary_yearly_{BASELINE_TAG}.parquet", index=False)
drought_annual_summary.toPandas().to_parquet(
    f"{VOLUME_PATH}/drought_annual_summary_{BASELINE_TAG}.parquet", index=False)
events_sdf.toPandas().to_parquet(
    f"{VOLUME_PATH}/all_drought_events.parquet", index=False)

print(f"Done. {n_events:,} events ({OUTPUT_START}-{REF_END}), "
      f"configs={[c[0] for c in CONFIGS]}, country={COUNTRY_TAG}")
print(f"Outputs: all_drought_events / drought_summary_yearly_{BASELINE_TAG} / "
      f"drought_annual_summary_{BASELINE_TAG} (.parquet)")
