# Databricks notebook source
# =============================================================================
# 01_v2. SPI Calculation — PySpark Pandas UDF (distributed, multi-node)
# =============================================================================
# Architecture: PySpark Pandas UDF grouped by (x, y) — one pixel per task.
# Reads the monthly series built by 00_v2_ERA5_Monthly (era5_monthly.parquet).
# Dedupe, completeness checks and the polygon clip all happen in 00.
#
# Computes SPI at the two production scales, 3 and 12 months. The gamma
# distribution is fitted on REF_START-REF_END (1991-2020; WMO recommends a
# 30-year normal) and SPI is written for OUTPUT_START-REF_END (1975-2020), so
# the figures can compare 1975-1995 with 2000-2020 on the same yardstick.
# Downstream summaries report on 2000-2020 (BASELINE_START-BASELINE_END), the
# current GWSC baseline. 05 exports the same fit for the NMME arm.
#
# How each month is scored:
#   1991-2020: indices.spi() on the 1990-2020 slice, fitting on 1991-2020,
#              exactly as before OUTPUT_START existed.
#   1975-1990: the frozen 1991-2020 fit (alpha, beta and p0), with the same
#              formula A3 uses to score NMME. indices.spi() cannot do this: it
#              takes p0 from every year it is given, so feeding it 1974-2020
#              would move p0 and change the 1991-2020 values.
# One small seam: the library's p0 comes from its 1990-2020 slice, the frozen
# p0 from 1991-2020 only. They differ only where accumulated rain can be zero
# (far-north Benin, SPI-3, Jan/Feb windows), cells where SPI-3 cannot fall
# below -0.5 anyway (see ARCHITECTURE.md).
# ERA5 before 1979 is the back-extension (pre-satellite) and is less certain,
# so 1975-1978 carry more doubt than later years.
#
# Input: era5_monthly.parquet in VOLUME_PATH, built by 00_v2_ERA5_Monthly from
#        `era5-daily-data`.silver_staging.era5_daily_nn (global, 0.25 deg).
# SPI method: climate-indices package (gamma distribution, matches R SPEI pkg)
#
# Requires: climate-indices — pip-installed below if absent.
#
# Output: spi_results.parquet in VOLUME_PATH, read by 03 and the R figure
#         templates.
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

COUNTRY_TAG     = job_param("COUNTRY", "Benin")
# Fit window. The gamma distribution is fitted on these years only.
REF_START       = int(job_param("REF_START", "1991"))
REF_END         = int(job_param("REF_END", "2020"))
# First year SPI is written. Months before REF_START are scored with the frozen
# REF_START-REF_END fit, so every year is measured against the same climate.
OUTPUT_START    = int(job_param("OUTPUT_START", "1975"))
if OUTPUT_START > REF_START:
    raise ValueError(f"OUTPUT_START {OUTPUT_START} is after REF_START {REF_START}")
print(f"=== COUNTRY = {COUNTRY_TAG}, fit {REF_START}-{REF_END}, "
      f"output {OUTPUT_START}-{REF_END} ===")

# -- USER SETTINGS ------------------------------------------------------------
# One year of rainfall before OUTPUT_START is read so the 3- and 12-month totals
# for early OUTPUT_START months are complete (SPI-12 for Jan OUTPUT_START needs
# the previous 11 months). It feeds the totals only and is dropped from the
# output. A whole year, not 11 months, because climate-indices reads the series
# as whole calendar years from January. The library call still gets its own
# lead-in year (REF_START - 1), the same one 05 uses, so its fit matches 05's
# exported parameters.
LEAD_IN_START   = OUTPUT_START - 1
# Per-country output dir: filenames stay identical across countries, so runs for
# different countries never collide and downstream scripts need no rename logic.
VOLUME_PATH     = f"/Volumes/projects/gwsc_drought/drought_outputs/operational/{COUNTRY_TAG}"
# -----------------------------------------------------------------------------

# Self-install rather than rely on cluster libraries: a cluster rebuild drops
# every attached library, and this script then fails at import. Same block as
# 05 so both steps have identical dependency handling.
import subprocess, sys

def pip_install(pkg):
    subprocess.check_call([sys.executable, "-m", "pip", "install", pkg, "-q"])

# Pinned: releases can change SPI values (3.0.0 fixed the probability of zero
# rainfall). Must match init_numpy_pin.sh. Fails loudly if the cluster has a
# different version.
CLIMATE_INDICES = "3.0.0"
try:
    import climate_indices
except ImportError:
    pip_install(f"climate-indices=={CLIMATE_INDICES}")
from importlib.metadata import version
assert version("climate-indices") == CLIMATE_INDICES, (
    f"climate-indices {version('climate-indices')} installed, expected {CLIMATE_INDICES}"
)

from pyspark.sql import SparkSession
spark = SparkSession.builder.getOrCreate()

import os
import numpy as np
import pandas as pd
from pyspark.sql.types import (
    StructType, StructField, DoubleType, IntegerType, StringType
)
from pyspark.sql import functions as F
from pyspark.sql.functions import pandas_udf, PandasUDFType

print("Spark session active:", spark.version)


# -- Monthly ERA5 (built once by 00_v2_ERA5_Monthly) ---------------------------
# Already deduplicated to one row per pixel-day, aggregated to monthly, stripped
# of incomplete months and clipped to the country polygon. This script only
# applies its own year window. Read and filtered in Spark, so the monthly data
# never passes through the driver; only a one-row summary is collected.
monthly_path = f"{VOLUME_PATH}/era5_monthly.parquet"
print(f"Loading monthly ERA5: {monthly_path}")
monthly_spark = (
    spark.read.parquet(monthly_path)
    .filter((F.col("year") >= LEAD_IN_START) & (F.col("year") <= REF_END))
)
_summary = monthly_spark.agg(
    F.count(F.lit(1)).alias("rows"),
    F.countDistinct("x", "y").alias("pixels"),
    F.max(F.col("year") * 100 + F.col("month")).alias("last"),
).first()
if _summary["rows"] == 0:
    raise ValueError(f"no monthly rows for {COUNTRY_TAG} in {LEAD_IN_START}-{REF_END}")
print(f"Monthly ERA5: {_summary['rows']:,} rows, {_summary['pixels']} pixels")
# Logged so a rerun without step 00 (--only) shows which file it used.
_built = pd.Timestamp(os.path.getmtime(monthly_path), unit="s").strftime("%Y-%m-%d %H:%M")
print(f"era5_monthly.parquet written {_built} UTC; last month used {_summary['last']}")

# climate-indices reads each series as whole calendar years from January, so a
# pixel with a missing month would shift every later month. 00 drops months
# with too many missing days, which only ever hits the unfinished latest
# month, outside this window. Fail rather than write misaligned SPI. Same
# check as 05.
expected_rows = 12 * (REF_END - LEAD_IN_START + 1)
n_gappy = (monthly_spark.groupBy("x", "y").count()
           .filter(F.col("count") != expected_rows).count())
if n_gappy:
    raise ValueError(f"{n_gappy} pixels do not have all {expected_rows} months "
                     f"for {LEAD_IN_START}-{REF_END}")

# Repartition by pixel for even UDF distribution
n_par = spark.sparkContext.defaultParallelism * 2
monthly_spark = monthly_spark.repartition(n_par, "x", "y")
print(f"Monthly Spark DF ready. Partitions: {n_par}")


# -- SPI Pandas UDF -----------------------------------------------------------
spi_schema = StructType([
    StructField("x",                 DoubleType(),  True),
    StructField("y",                 DoubleType(),  True),
    StructField("country",           StringType(),  True),
    StructField("year",              IntegerType(), True),
    StructField("month",             IntegerType(), True),
    StructField("monthly_precip",    DoubleType(),  True),
    StructField("n_days_observed",   IntegerType(), True),
    StructField("n_days_missing",    IntegerType(), True),
    StructField("spi3",              DoubleType(),  True),
    StructField("spi12",             DoubleType(),  True),
])

@pandas_udf(spi_schema, PandasUDFType.GROUPED_MAP)
def spi_udf(df: pd.DataFrame) -> pd.DataFrame:
    from climate_indices import indices, compute

    df = df.sort_values(["year", "month"]).reset_index(drop=True)
    precip = df["monthly_precip"].values.astype(float)
    years  = df["year"].to_numpy(int)
    months = df["month"].to_numpy(int)

    def safe_spi(precip_arr, scale, start_year):
        min_obs = max(scale * 4, 24)
        valid = precip_arr[~np.isnan(precip_arr)]
        if len(valid) < min_obs:
            return np.full(len(precip_arr), np.nan)
        try:
            result = indices.spi(
                values=precip_arr,
                scale=scale,
                distribution=indices.Distribution.gamma,
                data_start_year=start_year,
                calibration_year_initial=REF_START,
                calibration_year_final=REF_END,
                periodicity=compute.Periodicity.monthly
            )
            return np.where(np.isinf(result), np.nan, result)
        except Exception:
            return np.full(len(precip_arr), np.nan)

    def frozen_spi(scale):
        """SPI from the frozen REF_START-REF_END fit: alpha and beta from the same
        fitter indices.spi uses, p0 = share of zero totals in the fit years (as 05
        exports). Same formula as A3's spi_from_params, which scores NMME."""
        from scipy.stats import gamma, norm
        try:
            acc = compute.sum_to_scale(precip, scale)
            alphas, betas = compute.gamma_parameters(
                acc,
                data_start_year=LEAD_IN_START,
                calibration_start_year=REF_START,
                calibration_end_year=REF_END,
                periodicity=compute.Periodicity.monthly,
            )
            in_ref = (years >= REF_START) & (years <= REF_END)
            p0 = np.full(13, np.nan)              # indexed by calendar month 1-12
            for m in range(1, 13):
                sel = in_ref & (months == m) & ~np.isnan(acc)
                if sel.any():
                    p0[m] = (acc[sel] == 0).sum() / sel.sum()
            a, b, p = alphas[months - 1], betas[months - 1], p0[months]
            with np.errstate(invalid="ignore", divide="ignore"):
                # Zeros belong to the point mass p0, not the gamma; clip to
                # +/-3.09 as indices.spi() does.
                g = np.where(acc == 0, 0.0, gamma.cdf(acc, a=a, scale=b))
                return np.clip(norm.ppf(p + (1.0 - p) * g), -3.09, 3.09)
        except Exception:
            return np.full(len(precip), np.nan)

    # 1991-2020: the library call on exactly the 1990-2020 slice it has always
    # had, so these values do not change. Before 1991: the frozen formula.
    lib = years >= REF_START - 1
    fit_years = years >= REF_START
    for col, sc in (("spi3", 3), ("spi12", 12)):
        out = np.full(len(df), np.nan)
        out[lib] = safe_spi(precip[lib], sc, REF_START - 1)
        out[~fit_years] = frozen_spi(sc)[~fit_years]
        df[col] = out

    return df[[
        "x", "y", "country", "year", "month",
        "monthly_precip",
        "n_days_observed", "n_days_missing",
        "spi3", "spi12"
    ]].astype({
        "x": float, "y": float, "country": str,
        "year": "int32", "month": "int32",
        "monthly_precip": float,
        "n_days_observed": "int32", "n_days_missing": "int32",
        "spi3": float, "spi12": float
    })


# -- Apply UDF + save directly from Spark (no collect to driver) --------------
print("Running SPI via Pandas UDF (distributed, no driver collect)...")
os.makedirs(VOLUME_PATH, exist_ok=True)
out_path = f"{VOLUME_PATH}/spi_results.parquet"

spi_sdf = (monthly_spark.groupby("x", "y").apply(spi_udf)
           .filter(F.col("year") >= OUTPUT_START))   # drop the lead-in year

# Disable Arrow — climate-indices on workers changes numpy version, conflicts with pyarrow
spark.conf.set("spark.sql.execution.arrow.pyspark.enabled", "false")

# Collect to driver then save — Volume path doesn't support Spark native writer
print("Collecting SPI results to driver...")
spi_results = spi_sdf.toPandas()
n_pixels = spi_results[["x", "y"]].drop_duplicates().shape[0]
print(f"SPI complete! {len(spi_results):,} rows, {n_pixels} pixels")

spi_results.to_parquet(out_path, index=False)
print(f"Saved: {out_path}")
