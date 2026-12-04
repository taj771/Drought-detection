# Databricks notebook source
# =============================================================================
# 05_v2. Reference Period Parameters — PySpark Pandas UDF (distributed)
# =============================================================================
# Exports the frozen SPI distribution fitted on the reference window
# (REF_START-REF_END, 1991-2020): alpha, beta and p0 per pixel, scale and
# calendar month. The NMME and CMIP6 arms apply these parameters unchanged, so
# every arm measures drought against the same 1991-2020 yardstick.
#
# WMO recommends a 30-year normal, hence 1991-2020. The current GWSC workflow
# uses 2000-2020 and is in the process of changing, so ERA5 summaries report on
# 2000-2020 as common ground (see 03). The fit itself uses all 30 years.
#
# The fitted distribution is
#
#     H(x) = p0 + (1 - p0) * G(x; alpha, beta)
#
# where p0 is the share of reference years with zero rainfall total and G is
# the Gamma fitted to the non-zero totals. alpha and beta come from
# climate_indices' own fitter (L-moments, not MLE), the same call that 01's SPI
# makes internally, so the exported parameters are the ones behind 01's SPI.
# p0 is measured with `== 0`, matching the library: a trace of rain is a
# positive value and belongs in the Gamma.
#
# Scales 3 and 12 are exported, the two production scales used by 01 and
# every NMME step.
#
# Lead-in: as in 01, one year of rainfall before REF_START is read so the 3- and
# 12-month totals for early REF_START months are complete. Only
# REF_START-REF_END totals enter the fit.
#
# Input (parquet, VOLUME_PATH):
#   era5_monthly.parquet                         — from 00_v2
#
# Output (parquet, VOLUME_PATH):
#   era5_spi_params_ref<REF_START>_<REF_END>.parquet
#     x, y, country, spi_scale, calendar_month, alpha, beta, p0,
#     spi_min (lowest SPI reachable, from p0), n_ref_years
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

COUNTRY_TAG    = job_param("COUNTRY", "Benin")
REF_START      = int(job_param("REF_START", "1991"))
REF_END        = int(job_param("REF_END", "2020"))
print(f"=== COUNTRY = {COUNTRY_TAG}, REF {REF_START}-{REF_END} ===")

# -- USER SETTINGS ------------------------------------------------------------
LEAD_IN_START  = REF_START - 1   # same lead-in as 01
SCALES         = [3, 12]
# Per-country output dir: filenames stay identical across countries, so runs for
# different countries never collide and downstream scripts need no rename logic.
VOLUME_PATH    = f"/Volumes/projects/gwsc_drought/drought_outputs/operational/{COUNTRY_TAG}"
# -----------------------------------------------------------------------------

# Self-install rather than rely on cluster libraries: a cluster rebuild drops
# every attached library, and this script then fails at import. Same block as
# 01 so both steps have identical dependency handling.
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

import numpy as np
import pandas as pd
from pyspark.sql import functions as F
from pyspark.sql.types import (
    StructType, StructField, DoubleType, IntegerType, StringType
)

print("Spark session active:", spark.version)

MONTHLY_PATH = f"{VOLUME_PATH}/era5_monthly.parquet"
OUT_NAME     = f"era5_spi_params_ref{REF_START}_{REF_END}.parquet"
N_REF_YEARS  = REF_END - REF_START + 1


# =============================================================================
# Fit UDF — one pixel per call
# =============================================================================
PARAM_SCHEMA = StructType([
    StructField("x", DoubleType()), StructField("y", DoubleType()),
    StructField("country", StringType()),
    StructField("spi_scale", IntegerType()),
    StructField("calendar_month", IntegerType()),
    StructField("alpha", DoubleType()), StructField("beta", DoubleType()),
    StructField("p0", DoubleType()), StructField("spi_min", DoubleType()),
    StructField("n_ref_years", IntegerType()),
])

def fit_pixel(pdf: pd.DataFrame) -> pd.DataFrame:
    from climate_indices import compute
    from scipy.stats import norm

    pdf = pdf.sort_values(["year", "month"]).reset_index(drop=True)
    px = float(pdf["x"].iloc[0]); py = float(pdf["y"].iloc[0])
    country = pdf["country"].iloc[0]
    start_year = int(pdf["year"].iloc[0])
    precip = pdf["monthly_precip"].to_numpy(float)
    years  = pdf["year"].to_numpy(int)
    months = pdf["month"].to_numpy(int)
    in_ref = (years >= REF_START) & (years <= REF_END)

    rows = []
    for sc in SCALES:
        # Same accumulation and fitter that indices.spi uses in 01.
        acc = compute.sum_to_scale(precip, sc)
        alphas, betas = compute.gamma_parameters(
            acc,
            data_start_year=start_year,
            calibration_start_year=REF_START,
            calibration_end_year=REF_END,
            periodicity=compute.Periodicity.monthly,
        )
        for m in range(1, 13):
            sel = in_ref & (months == m) & ~np.isnan(acc)
            n = int(sel.sum())
            p0 = float((acc[sel] == 0).sum() / n) if n else np.nan
            rows.append({
                "x": px, "y": py, "country": country,
                "spi_scale": sc, "calendar_month": m,
                "alpha": float(alphas[m - 1]), "beta": float(betas[m - 1]),
                "p0": p0,
                "spi_min": float(norm.ppf(p0)) if p0 > 0 else -np.inf,
                "n_ref_years": n,
            })
    return pd.DataFrame(rows)[[f.name for f in PARAM_SCHEMA.fields]]


# =============================================================================
# Load, check, fit
# =============================================================================
print(f"Loading {MONTHLY_PATH} ({LEAD_IN_START}-{REF_END}, fit {REF_START}-{REF_END})...")
monthly = (spark.read.parquet(MONTHLY_PATH)
           .select("x", "y", "country", "year", "month", "monthly_precip")
           .filter(F.col("country") == COUNTRY_TAG)
           .filter((F.col("year") >= LEAD_IN_START) & (F.col("year") <= REF_END)))

# The fitter reads each series as whole calendar years from January, so a
# pixel with a missing month would shift every later month. Fail rather than
# export misaligned parameters.
expected_rows = 12 * (REF_END - LEAD_IN_START + 1)
n_gappy = (monthly.groupBy("x", "y").count()
           .filter(F.col("count") != expected_rows).count())
if n_gappy:
    raise ValueError(f"{n_gappy} pixels do not have all {expected_rows} months "
                     f"for {LEAD_IN_START}-{REF_END}")

n_par = spark.sparkContext.defaultParallelism * 2
monthly = monthly.repartition(n_par, "x", "y")

params = monthly.groupBy("x", "y").applyInPandas(fit_pixel, schema=PARAM_SCHEMA).toPandas()


# =============================================================================
# Checks — every cell must use all reference years, and a failed Gamma fit is
# only acceptable where the cell is dry in every reference year (p0 = 1).
# =============================================================================
short = params[params["n_ref_years"] != N_REF_YEARS]
if not short.empty:
    raise ValueError(f"{len(short)} (pixel, scale, month) cells have fewer than "
                     f"{N_REF_YEARS} reference years")

bad = params[~np.isfinite(params["alpha"]) | ~np.isfinite(params["beta"])]
if not (bad["p0"] >= 1.0).all():
    raise ValueError(f"{int((bad['p0'] < 1.0).sum())} cells have a non-finite "
                     f"Gamma fit but p0 < 1")

params.to_parquet(f"{VOLUME_PATH}/{OUT_NAME}", index=False)

n_pixels = params[["x", "y"]].drop_duplicates().shape[0]
print(f"Saved: {OUT_NAME} ({len(params):,} rows, {n_pixels} pixels)")
for sc in SCALES:
    sub = params[params["spi_scale"] == sc]
    print(f"  SPI-{sc:<2} alpha [{sub['alpha'].min():.3f}, {sub['alpha'].max():.3f}]  "
          f"p0 > 0 in {int((sub['p0'] > 0).sum())} cells")
print("Script 05_v2 complete — frozen reference-period parameters written.")
