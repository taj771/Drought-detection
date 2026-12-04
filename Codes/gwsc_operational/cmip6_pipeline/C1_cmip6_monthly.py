# Databricks notebook source
# =============================================================================
# C1. CMIP6 daily -> monthly precipitation, per model and scenario
# =============================================================================
# Builds the monthly rainfall series that C2 (SPI per model) reads.
#
# Data source: the DS team's CMIP6 tables, the same ones the team template
# (cmip_clip) reads:
#   `cmip6-daily-data`.silver_staging.cmip6_daily_data_silver_<t>_approximate_staging_res5
#   for t = historical, ssp245, ssp585; 17 models, 0.25 deg, pr in kg m-2 s-1.
#
# Method (delta / change factor, as the team does): each model's SPI is fitted
# on its own 1991-2020 rainfall and applied to its own future. Model rain is not
# corrected toward ERA5 here; ERA5 enters only when C4 multiplies the ERA5
# baseline drought statistics by each model's future/baseline ratio.
#
# Pixels are the ERA5 arm's country pixels (era5_monthly.parquet from step 00),
# so both arms describe the same cells. Every ERA5 cell centre exists on the
# CMIP grid at the same coordinate; the lookup below stops if one does not.
#
# Three things the source does that this script corrects for:
#   - Timestamps sit at 12:00 UTC, except KIOST-ESM at 00:00 UTC. The calendar
#     day is the UTC date of the timestamp, so the session time zone is pinned
#     to UTC; in any zone west of UTC, KIOST's midnight would fall on the day
#     before.
#   - Border cells appear once per country they touch (same values). Rows are
#     reduced to one per model-cell-day; two rows that disagree stop the run.
#   - Models use different calendars. A no-leap model has no 29 February, so
#     its February always has 28 days; that is its calendar, not a gap.
#
# Series: every model has one unbroken ssp245 series and one ssp585 series,
# 1990-2070. Up to 2020 both are the same: historical 1990-2014, then ssp245
# 2015-2020 (the team's CMIP6 products build their 2000-2020 baseline the same
# way). After 2020 each follows its own scenario. Both scenarios therefore
# share one SPI fit (1991-2020) and one baseline (2000-2020), and differ only
# in the future. 1990 is a lead-in year so the first 12-month totals of the
# fit window are complete, as in the ERA5 arm.
#
# Output: cmip6/cmip6_monthly.parquet in VOLUME_PATH.
#   Columns: model, scenario, source, x, y, year, month, monthly_precip (mm),
#            n_days, days_expected
#   source = the table the row came from (historical / ssp245 / ssp585).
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
YEAR_START  = 1990   # lead-in year before the 1991-2020 fit window
HIST_END    = 2014   # last year of the historical runs
BASE_END    = 2020   # last year shared by both scenarios (end of fit and baseline)
YEAR_END    = 2070   # end of the last future window (2050-2070)
SCENARIOS   = ["ssp245", "ssp585"]
VOLUME_PATH = f"/Volumes/projects/gwsc_drought/drought_outputs/operational/{COUNTRY_TAG}"
PIXEL_PATH  = f"{VOLUME_PATH}/era5_monthly.parquet"
OUT_DIR     = f"{VOLUME_PATH}/cmip6"
OUT_PATH    = f"{OUT_DIR}/cmip6_monthly.parquet"
# -----------------------------------------------------------------------------

CMIP_SCHEMA = "`cmip6-daily-data`.silver_staging"
GRID_TABLE  = f"{CMIP_SCHEMA}.cmip_grid"
def cmip_table(source):
    return f"{CMIP_SCHEMA}.cmip6_daily_data_silver_{source}_approximate_staging_res5"

# Years read from each table.
SOURCE_YEARS = {"historical": (YEAR_START, HIST_END)}
SOURCE_YEARS.update({s: (HIST_END + 1, YEAR_END) for s in SCENARIOS})

import os
import pandas as pd

try:
    from pyspark.sql import SparkSession, functions as F
    from pyspark.sql.types import StructType, StructField, LongType, DoubleType
    spark = SparkSession.builder.getOrCreate()
    spark.conf.set("spark.sql.session.timeZone", "UTC")   # calendar day = UTC date
    print("Spark session active:", spark.version)
except ImportError:
    spark = None   # local test of the pandas part only


def read_monthly_from_spark():
    """Country pixels -> CMIP grid cells -> daily rows -> one row per model-cell-month."""

    # -- Country pixels, from the ERA5 arm ------------------------------------
    pixels = pd.read_parquet(PIXEL_PATH, columns=["x", "y"]).drop_duplicates()
    pixels = pixels.assign(x=pixels.x.round(3), y=pixels.y.round(3))
    print(f"ERA5 country pixels: {len(pixels)}")

    # -- Their CMIP grid_index ------------------------------------------------
    # Matched by coordinate. grid_index is a 64-bit integer above 2^53; it stays
    # exact here (Spark long -> pandas int64) but must never pass through a
    # float, which rounds its last digit and matches nothing.
    pad = 0.01
    grid = (
        spark.table(GRID_TABLE)
        .select("grid_index", "lat",
                F.when(F.col("lon") > 180, F.col("lon") - 360).otherwise(F.col("lon")).alias("lon"))
        .filter(
            (F.col("lon") >= float(pixels.x.min()) - pad) & (F.col("lon") <= float(pixels.x.max()) + pad) &
            (F.col("lat") >= float(pixels.y.min()) - pad) & (F.col("lat") <= float(pixels.y.max()) + pad)
        )
        .distinct()
        .toPandas()
    )
    grid = grid.assign(x=grid.lon.round(3), y=grid.lat.round(3))[["grid_index", "x", "y"]].drop_duplicates()
    cells = pixels.merge(grid, on=["x", "y"], how="left")
    if cells.grid_index.isna().any():
        n = int(cells.grid_index.isna().sum())
        raise ValueError(f"{n} ERA5 pixel(s) have no cell at the same coordinate in {GRID_TABLE}")
    if cells.duplicated(["x", "y"]).any():
        raise ValueError(f"some ERA5 pixels map to more than one grid_index in {GRID_TABLE}")
    cells = cells.astype({"grid_index": "int64"})
    print(f"CMIP cells matched: {len(cells)}")

    cells_spark = spark.createDataFrame(
        cells[["grid_index", "x", "y"]],
        schema=StructType([
            StructField("grid_index", LongType(),   False),
            StructField("x",          DoubleType(), False),
            StructField("y",          DoubleType(), False),
        ]),
    )
    gi_min, gi_max = int(cells.grid_index.min()), int(cells.grid_index.max())

    # -- Daily rows -> monthly, one table at a time ---------------------------
    # The grid_index range filter lets Delta skip files (the tables are
    # clustered on grid_index); the broadcast join then keeps the exact cells.
    parts = []
    for source, (y0, y1) in SOURCE_YEARS.items():
        daily = (
            spark.table(cmip_table(source))
            .filter(F.col("grid_index").between(gi_min, gi_max))
            .filter((F.col("time") >= f"{y0}-01-01") & (F.col("time") < f"{y1 + 1}-01-01"))
            .join(F.broadcast(cells_spark), on="grid_index", how="inner")
            .withColumn("date", F.to_date("time"))
            .withColumn("lon_180", F.when(F.col("lon") > 180, F.col("lon") - 360).otherwise(F.col("lon")))
            .withColumn("off_cell", ((F.abs(F.col("lon_180") - F.col("x")) > 0.01)
                                     | (F.abs(F.col("lat") - F.col("y")) > 0.01)).cast("int"))
        )
        # One row per model-cell-day. Border cells carry one row per country;
        # the copies must agree, or the day is flagged as a conflict.
        per_day = (
            daily.groupBy("model", "x", "y", "date")
            .agg(
                F.max("pr").alias("pr"),
                (F.max("pr") != F.min("pr")).cast("int").alias("conflict"),
                F.max("off_cell").alias("off_cell"),
                F.sum(F.col("pr").isNull().cast("int")).alias("pr_null"),
            )
        )
        monthly = (
            per_day
            .withColumn("year",  F.year("date"))
            .withColumn("month", F.month("date"))
            .groupBy("model", "x", "y", "year", "month")
            .agg(
                (F.sum("pr") * 86400).alias("monthly_precip"),   # kg m-2 s-1 daily mean -> mm/day, summed
                F.count("date").alias("n_days"),
                F.sum((F.col("pr_null") > 0).cast("int")).alias("n_days_null"),
                F.sum(F.coalesce(F.col("conflict"), F.lit(0))).alias("n_conflict_days"),
                F.sum("off_cell").alias("n_off_cell_days"),
                F.max((F.dayofmonth("date") == 29) & (F.col("month") == 2)).cast("int").alias("has_feb29"),
            )
            .withColumn("source", F.lit(source))
        )
        print(f"Aggregating {source} {y0}-{y1} ...")
        parts.append(monthly.toPandas())
        print(f"  {len(parts[-1]):,} model-cell-months")

    return pd.concat(parts, ignore_index=True), len(cells)


if spark is not None:
    monthly_df, n_cells = read_monthly_from_spark()


# -- Guards -------------------------------------------------------------------
n_off = int(monthly_df["n_off_cell_days"].sum())
if n_off:
    raise ValueError(
        f"{n_off} daily row(s) sit at a different coordinate from the cell their "
        f"grid_index was matched to; grid_index in the data does not agree with {GRID_TABLE}."
    )

n_conflict = int(monthly_df["n_conflict_days"].sum())
if n_conflict:
    worst = monthly_df.nlargest(1, "n_conflict_days").iloc[0]
    raise ValueError(
        f"{n_conflict} model-cell-day(s) carry two rows (one per country) with different "
        f"rainfall (e.g. {worst.model} {int(worst.year)}-{int(worst.month):02d}). "
        f"Cannot choose between them."
    )

# Calendar length per model. A model whose table has no 29 February anywhere
# runs a 365-day calendar, so its leap-year Februaries have 28 days. Checked per
# table, since a model could in principle change calendar between experiments.
leap_models = (monthly_df.groupby(["source", "model"])["has_feb29"].max()
               .rename("model_has_leap").reset_index())
monthly_df = monthly_df.merge(leap_models, on=["source", "model"], how="left")
days_in_month = pd.to_datetime(
    dict(year=monthly_df.year, month=monthly_df.month, day=1)).dt.days_in_month
noleap_feb = (monthly_df.month == 2) & (days_in_month == 29) & (monthly_df.model_has_leap == 0)
monthly_df["days_expected"] = days_in_month - noleap_feb.astype(int)

# A calendar longer than the Gregorian one (e.g. 360-day models with a
# 30 February) would break the rule above. None of the 17 models has one; stop
# if a later model does, rather than sum it under the wrong expectation.
over = monthly_df[monthly_df.n_days > days_in_month]
if len(over):
    raise ValueError(
        f"{len(over)} model-cell-month(s) have more days than the calendar month "
        f"(models: {sorted(over.model.unique())}). A 360-day calendar needs its own rule."
    )

# Model output has no reporting delay, so every day should be there. Any gap is
# a source problem: stop rather than sum a partial month that reads as drought.
gaps = monthly_df[(monthly_df.n_days < monthly_df.days_expected) | (monthly_df.n_days_null > 0)]
if len(gaps):
    by_model = gaps.groupby(["source", "model"]).size().to_dict()
    raise ValueError(f"{len(gaps)} model-cell-month(s) are missing days: {by_model}")

# Every model must be in all three tables, with every cell and every month of
# its years. A model missing a future table cannot give a ratio; a missing
# historical table leaves no baseline to fit.
models_by_source = monthly_df.groupby("source")["model"].apply(lambda s: set(s.unique()))
models = set.intersection(*models_by_source)
for source, have in models_by_source.items():
    extra = sorted(have - models)
    if extra:
        raise ValueError(f"model(s) {extra} appear in {source} but not in every table")
for source, (y0, y1) in SOURCE_YEARS.items():
    want = n_cells * (y1 - y0 + 1) * 12
    got = monthly_df[monthly_df.source == source].groupby("model").size()
    short = got[got != want]
    if len(short) or source not in models_by_source:
        raise ValueError(
            f"{source}: expected {want:,} model-cell-months per model "
            f"({n_cells} cells x {y1 - y0 + 1} years); got {short.to_dict()}"
        )
print(f"Models: {len(models)} -- {', '.join(sorted(models))}")


# -- Build each scenario's series ----------------------------------------------
# Shared part to BASE_END: historical, then ssp245. Then the scenario's own
# years. The source column records which table each month came from.
keep = ["model", "source", "x", "y", "year", "month", "monthly_precip", "n_days", "days_expected"]
shared = monthly_df.loc[(monthly_df.source == "historical")
                        | ((monthly_df.source == "ssp245") & (monthly_df.year <= BASE_END)), keep]
out = pd.concat(
    [pd.concat([shared, monthly_df.loc[(monthly_df.source == s) & (monthly_df.year > BASE_END), keep]])
     .assign(scenario=s)
     for s in SCENARIOS],
    ignore_index=True,
)
out = out[["model", "scenario", "source", "x", "y", "year", "month",
           "monthly_precip", "n_days", "days_expected"]].astype({
    "model": str, "scenario": str, "source": str, "x": float, "y": float,
    "year": "int32", "month": "int32", "monthly_precip": float,
    "n_days": "int32", "days_expected": "int32",
}).sort_values(["model", "scenario", "x", "y", "year", "month"]).reset_index(drop=True)

n_series = out.groupby(["model", "scenario", "x", "y"]).ngroups
n_months = (YEAR_END - YEAR_START + 1) * 12
if (out.groupby(["model", "scenario", "x", "y"]).size() != n_months).any():
    raise ValueError(f"some series do not have {n_months} months after the join")
print(f"Monthly series: {len(out):,} rows, {n_series:,} series "
      f"({len(models)} models x {len(SCENARIOS)} scenarios x {n_cells} cells), "
      f"{YEAR_START}-01 to {YEAR_END}-12")


# -- Save ---------------------------------------------------------------------
if spark is not None:
    os.makedirs(OUT_DIR, exist_ok=True)
    out.to_parquet(OUT_PATH, index=False)
    print(f"Saved: {OUT_PATH}")
