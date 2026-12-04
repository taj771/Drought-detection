# Databricks notebook source
# =============================================================================
# C2. SPI-3 and SPI-12 per CMIP6 model, fitted on the model's own climate
# =============================================================================
# Reads the monthly series from C1 and scores every month 1991-2070 with SPI-3
# and SPI-12, one model-scenario-cell series at a time.
#
# Fit: for each model and cell, the gamma distribution (alpha, beta) and the
# probability of a zero total (p0) are fitted on that model's own 1991-2020
# rainfall, per calendar month, and then frozen. Every month, baseline and
# future, is scored against that one fit, so a drier future reads as lower SPI
# rather than being absorbed into a refitted normal. No correction toward ERA5
# is made: standardising each model against itself removes its mean bias.
#
# Both scenarios share the 1990-2020 series (see C1), so their fits are the
# same and their 1991-2020 SPI is identical; the script checks this.
#
# Scoring uses the same frozen formula as the ERA5 arm (01, months before the
# fit window) and A3 (NMME): alpha and beta from climate-indices'
# gamma_parameters, p0 = share of zero totals in the fit years, zeros scored as
# p0, SPI = Phi^-1(p0 + (1 - p0) G(x)), clipped to +/-3.09. indices.spi() is not
# used because it takes p0 from every year it is given, which would let the
# future move the fit.
#
# Two limits are reported, not corrected:
#   - Dry-season floor: where p0 > Phi(THRESHOLD), a fully dry window scores
#     above the drought threshold, so drought cannot be flagged there (same
#     SPI limit as the ERA5 arm; see ARCHITECTURE.md).
#   - Clipping: months at +/-3.09. A model whose future leaves its own
#     1991-2020 range piles up at the limit; the share is printed per scenario
#     and window.
#
# Input:  cmip6/cmip6_monthly.parquet (C1)
# Output: cmip6/cmip6_spi.parquet
#   Columns: model, scenario, x, y, year, month, monthly_precip, spi3, spi12
#   1991-2070 (1990 is the lead-in year for the 12-month totals and is dropped).
# =============================================================================

# -- JOB SETTINGS -------------------------------------------------------------
def job_param(name, default):
    """Job parameter on Databricks (arrives as a notebook widget); default elsewhere."""
    try:
        return dbutils.widgets.get(name).strip() or default
    except Exception:
        return default

COUNTRY_TAG = job_param("COUNTRY", "Benin")
REF_START   = int(job_param("REF_START", "1991"))
REF_END     = int(job_param("REF_END", "2020"))
print(f"=== COUNTRY = {COUNTRY_TAG}, fit {REF_START}-{REF_END} per model ===")

# -- USER SETTINGS ------------------------------------------------------------
SCALES      = (3, 12)
THRESHOLD   = -0.5                  # drought threshold, for the dry-season floor report
CLIP        = 3.09                  # same limits as climate-indices
WINDOWS     = {"baseline": (2000, 2020), "near": (2025, 2045), "far": (2050, 2070)}
VOLUME_PATH = f"/Volumes/projects/gwsc_drought/drought_outputs/operational/{COUNTRY_TAG}"
IN_PATH     = f"{VOLUME_PATH}/cmip6/cmip6_monthly.parquet"
OUT_PATH    = f"{VOLUME_PATH}/cmip6/cmip6_spi.parquet"
# -----------------------------------------------------------------------------

import subprocess, sys

def pip_install(pkg):
    subprocess.check_call([sys.executable, "-m", "pip", "install", pkg, "-q"])

# Same pin as the ERA5 arm (01, 05): releases can change SPI values.
CLIMATE_INDICES = "3.0.0"
try:
    import climate_indices
except ImportError:
    pip_install(f"climate-indices=={CLIMATE_INDICES}")
from importlib.metadata import version
assert version("climate-indices") == CLIMATE_INDICES, (
    f"climate-indices {version('climate-indices')} installed, expected {CLIMATE_INDICES}"
)

import numpy as np
import pandas as pd

KEYS = ["model", "scenario", "x", "y"]
OUT_COLS = ["model", "scenario", "x", "y", "year", "month", "monthly_precip", "spi3", "spi12"]


def spi_series(df: pd.DataFrame) -> pd.DataFrame:
    """SPI-3 and SPI-12 for one model-scenario-cell series, frozen REF fit."""
    from climate_indices import compute
    from scipy.stats import gamma, norm

    df = df.sort_values(["year", "month"]).reset_index(drop=True)
    precip = df["monthly_precip"].to_numpy(float)
    years  = df["year"].to_numpy(int)
    months = df["month"].to_numpy(int)
    start  = int(years[0])
    in_ref = (years >= REF_START) & (years <= REF_END)

    for scale in SCALES:
        col = f"spi{scale}"
        try:
            acc = compute.sum_to_scale(precip, scale)
            alphas, betas = compute.gamma_parameters(
                acc,
                data_start_year=start,
                calibration_start_year=REF_START,
                calibration_end_year=REF_END,
                periodicity=compute.Periodicity.monthly,
            )
            p0 = np.full(13, np.nan)                 # indexed by calendar month 1-12
            for m in range(1, 13):
                sel = in_ref & (months == m) & ~np.isnan(acc)
                if sel.any():
                    p0[m] = (acc[sel] == 0).sum() / sel.sum()
            a, b, p = alphas[months - 1], betas[months - 1], p0[months]
            with np.errstate(invalid="ignore", divide="ignore"):
                g = np.where(acc == 0, 0.0, gamma.cdf(acc, a=a, scale=b))
                spi = np.clip(norm.ppf(p + (1.0 - p) * g), -CLIP, CLIP)
            df[col] = np.where(np.isinf(spi), np.nan, spi)
            # p0 per row, for the dry-season floor report
            df[f"p0_{scale}"] = p
        except Exception:
            df[col] = np.nan
            df[f"p0_{scale}"] = np.nan
    return df


# -- Run ----------------------------------------------------------------------
try:
    from pyspark.sql import SparkSession, functions as F
    from pyspark.sql.types import StructType, StructField, DoubleType, IntegerType, StringType
    spark = SparkSession.builder.getOrCreate()
    print("Spark session active:", spark.version)
except ImportError:
    spark = None   # local test: call spi_series directly

if spark is not None:
    monthly = spark.read.parquet(IN_PATH)
    n_par = spark.sparkContext.defaultParallelism * 2
    schema = StructType(
        [StructField("model", StringType()), StructField("scenario", StringType()),
         StructField("x", DoubleType()), StructField("y", DoubleType()),
         StructField("year", IntegerType()), StructField("month", IntegerType()),
         StructField("monthly_precip", DoubleType())]
        + [StructField(f"spi{s}", DoubleType()) for s in SCALES]
        + [StructField(f"p0_{s}", DoubleType()) for s in SCALES]
    )

    def udf(pdf: pd.DataFrame) -> pd.DataFrame:
        out = spi_series(pdf[KEYS + ["year", "month", "monthly_precip"]])
        return out[[f.name for f in schema.fields]].astype(
            {"year": "int32", "month": "int32"})

    # Same as the ERA5 arm: climate-indices on the workers conflicts with the
    # cluster's pyarrow, so results come back without Arrow.
    spark.conf.set("spark.sql.execution.arrow.pyspark.enabled", "false")
    print("Running SPI per model-scenario-cell ...")
    spi = (monthly.repartition(n_par, *KEYS)
           .groupBy(*KEYS).applyInPandas(udf, schema=schema)
           .toPandas())
    print(f"  {len(spi):,} rows")


# -- Checks -------------------------------------------------------------------
spi = spi[spi.year >= REF_START].reset_index(drop=True)   # drop the lead-in year

n_series = spi.groupby(KEYS).ngroups
for s in SCALES:
    bad = spi.groupby(KEYS)[f"spi{s}"].apply(lambda v: v.isna().all())
    if bad.any():
        raise ValueError(f"SPI-{s}: {int(bad.sum())} of {n_series} series could not be fitted")
    n_nan = int(spi[f"spi{s}"].isna().sum())
    print(f"SPI-{s}: {n_nan:,} empty months (cells where the fit left a calendar month undefined)")

# Both scenarios share 1990-2020, so 1991-2020 SPI must match exactly.
k = ["model", "x", "y", "year", "month"]
ref = spi[spi.year <= REF_END]
a = ref[ref.scenario == "ssp245"].set_index(k)[[f"spi{s}" for s in SCALES]].sort_index()
b = ref[ref.scenario == "ssp585"].set_index(k)[[f"spi{s}" for s in SCALES]].sort_index()
if not a.equals(b):
    raise ValueError("ssp245 and ssp585 SPI differ inside the shared fit window")
print("Shared fit window: ssp245 and ssp585 SPI identical")

# Fit window sanity: SPI over 1991-2020 should be centred on 0 with sd near 1.
for s in SCALES:
    v = a[f"spi{s}"]
    print(f"SPI-{s} 1991-2020: mean {v.mean():+.3f}, sd {v.std():.3f}")

# Dry-season floor: share of cell-months where SPI cannot reach THRESHOLD.
from scipy.stats import norm
p_floor = norm.cdf(THRESHOLD)
for s in SCALES:
    share = (a.reset_index().merge(
        ref[ref.scenario == "ssp245"][k + [f"p0_{s}"]], on=k)[f"p0_{s}"] > p_floor).mean()
    print(f"SPI-{s}: {100 * share:.2f}% of cell-months cannot fall below {THRESHOLD} (dry-season floor)")

# Clipping and drought share per scenario and window, median across models.
rows = []
for name, (y0, y1) in WINDOWS.items():
    w = spi[spi.year.between(y0, y1)]
    for s in SCALES:
        g = w.groupby(["scenario", "model"])[f"spi{s}"]
        rows.append(pd.DataFrame({
            "window": name, "scale": s,
            "below_thr_pct": 100 * g.apply(lambda v: (v < THRESHOLD).mean()),
            "clip_low_pct": 100 * g.apply(lambda v: (v <= -CLIP).mean()),
            "clip_high_pct": 100 * g.apply(lambda v: (v >= CLIP).mean()),
        }).reset_index())
summary = (pd.concat(rows).groupby(["scale", "window", "scenario"])
           [["below_thr_pct", "clip_low_pct", "clip_high_pct"]].median().round(2))
print("Median across models (% of cell-months):")
print(summary.to_string())


# -- Save ---------------------------------------------------------------------
out = spi[OUT_COLS].astype({
    "model": str, "scenario": str, "x": float, "y": float,
    "year": "int32", "month": "int32", "monthly_precip": float,
    "spi3": float, "spi12": float,
}).sort_values(["model", "scenario", "x", "y", "year", "month"]).reset_index(drop=True)
print(f"SPI: {len(out):,} rows, {n_series:,} series, {REF_START}-{int(out.year.max())}")

if spark is not None:
    out.to_parquet(OUT_PATH, index=False)
    print(f"Saved: {OUT_PATH}")
