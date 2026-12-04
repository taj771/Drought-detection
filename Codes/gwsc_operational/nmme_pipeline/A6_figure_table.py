# Databricks notebook source
"""
A6 -- the small table the R outlook figure is drawn from.

A3 holds SPI for every pixel, model and month. The figure needs one line per
series: the country-mean SPI for the last 12 observed months, then each model's
country-mean SPI for the 12 forecast months. This script reduces A3's output to
exactly that, so the R side only reads and plots.

One row per month, scale and series. Series are:
  ERA5   -- observed months. A2 copies the observed history into every model's
            series, so these values are identical across models; one copy is kept.
  MME    -- the multi-model mean, drawn bold.
  <name> -- each member model, drawn thin. Their minimum and maximum give the band.

n_members_below counts how many of the member models have a country-mean SPI
below the threshold in that month. It is on forecast rows only, and it is a
count, not a probability (see A5).

Country mean is the plain mean over pixels with a value. SPI is already
standardised per pixel, so every pixel counts equally.

Zones: when step 00 wrote pixel_zones.parquet (job parameters ZONE_SHAPEFILE
and ZONE_FIELD), every mean, count and check above is done per zone instead,
over that zone's pixels. The zone column holds the zone name; without zones it
holds the country name, so the table has the same columns either way.
"""

import re
from pathlib import Path

import numpy as np
import pandas as pd

# -- Configuration -----------------------------------------------------------

# On Databricks this file runs as its own job task, and the job parameters
# arrive as notebook widgets, so every task in a run uses the same values.
# Run anywhere else (no dbutils), the defaults below are used.
def job_param(name, default):
    """Job parameter on Databricks (arrives as a notebook widget); default elsewhere."""
    try:
        return dbutils.widgets.get(name).strip() or default
    except Exception:
        return default

COUNTRY = job_param("COUNTRY", "Benin")
print(f"=== COUNTRY = {COUNTRY} ===")

VOLUME_PATH = Path(f"/Volumes/projects/gwsc_drought/drought_outputs/operational/{COUNTRY}")
NMME_ROOT = VOLUME_PATH / "nmme"

# Input from A3 and output, both in the newest issue folder.
SPI_NAME = "spi_forecast.parquet"
OUT_NAME = "figure_table.parquet"
# Optional pixel -> zone lookup from step 00, next to era5_monthly.parquet
ZONES_PARQUET = VOLUME_PATH / "pixel_zones.parquet"

# SPI-3 and SPI-12 at -0.5, matching the ERA5 production arm.
SCALES = [3, 12]
THRESHOLD = -0.5

# Observed months shown ahead of the forecast.
OBSERVED_MONTHS = 12

MME_MODEL = "MME"
OBSERVED_LABEL = "ERA5"


def latest_issue_dir(nmme_root):
    """Newest nmme/<YYYYMM> folder: the forecast issue A0 fetched in this run."""
    issues = sorted(
        p for p in nmme_root.iterdir() if p.is_dir() and re.fullmatch(r"\d{6}", p.name)
    ) if nmme_root.exists() else []
    if not issues:
        raise FileNotFoundError(f"no YYYYMM issue folder under {nmme_root}. Run A0 first.")
    return issues[-1]


def add_zones(spi):
    """Zone of each pixel from step 00's lookup, or the country when there is none.

    Pixels outside every zone are left out: they belong to no zone's mean.
    """
    if not ZONES_PARQUET.exists():
        print("No pixel_zones.parquet: one series for the whole country")
        return spi.assign(zone=COUNTRY)
    zones = pd.read_parquet(ZONES_PARQUET, columns=["x", "y", "zone"])
    out = spi.merge(zones, on=["x", "y"], how="inner")
    n_all = spi[["x", "y"]].drop_duplicates().shape[0]
    n_in = out[["x", "y"]].drop_duplicates().shape[0]
    if n_in == 0:
        raise ValueError(f"no pixel of {SPI_NAME} matches {ZONES_PARQUET}; "
                         f"rerun step 00 for {COUNTRY}")
    counts = out[["x", "y", "zone"]].drop_duplicates().zone.value_counts().sort_index()
    print("Zones from pixel_zones.parquet: "
          + ", ".join(f"{z} = {n}" for z, n in counts.items())
          + f" pixels; {n_all - n_in} pixel(s) outside every zone left out")
    return out


def country_mean(spi, scales):
    """Long table of mean SPI per (zone, month, model, scale)."""
    keys = ["zone", "year", "month", "t", "lead", "source", "model"]
    long = spi.melt(
        id_vars=keys + ["x", "y"],
        value_vars=[f"spi{s}" for s in scales],
        var_name="spi_scale",
        value_name="spi",
    )
    long["spi_scale"] = long.spi_scale.str.removeprefix("spi").astype(int)
    return (
        long.groupby(keys + ["spi_scale"], as_index=False)
        .agg(spi=("spi", "mean"), n_pixels=("spi", "count"))
    )


def observed_rows(means, n_months):
    """Last n observed months, one copy (they are the same in every model)."""
    obs = means[means.source == "observed"]
    spread = obs.groupby(["zone", "t", "spi_scale"]).spi.agg(lambda v: v.max() - v.min())
    if (spread.dropna() > 1e-9).any():
        raise ValueError("observed SPI differs between models; A2's splice is not shared")
    last_t = sorted(obs.t.unique())[-n_months:]
    obs = obs[obs.t.isin(last_t)].drop_duplicates(["zone", "t", "spi_scale"]).copy()
    obs["model"] = OBSERVED_LABEL
    return obs


def members_below(forecast, threshold):
    """Per (month, scale): how many member models sit below the threshold."""
    members = forecast[forecast.model != MME_MODEL]
    return (
        members.assign(below=members.spi < threshold)
        .groupby(["zone", "t", "spi_scale"], as_index=False)
        .agg(n_members_below=("below", "sum"), n_members=("model", "nunique"))
    )


def main():
    issue_dir = latest_issue_dir(NMME_ROOT)
    spi_parquet = issue_dir / SPI_NAME
    if not spi_parquet.exists():
        raise FileNotFoundError(f"{spi_parquet} not found. Run A3 first.")

    spi = add_zones(pd.read_parquet(spi_parquet))
    issue = int(spi.issue.iloc[0])
    means = country_mean(spi, SCALES)

    forecast = means[means.source == "forecast"]
    table = pd.concat(
        [
            observed_rows(means, OBSERVED_MONTHS),
            forecast.merge(members_below(forecast, THRESHOLD), on=["zone", "t", "spi_scale"]),
        ],
        ignore_index=True,
    )

    # Every plotted month must average the whole zone (or country). A pixel with
    # no SPI in some month would otherwise shrink that month's mean to part of
    # the area without any sign of it in the figure.
    n_zone = spi[["x", "y", "zone"]].drop_duplicates().zone.value_counts()
    partial = table[table.n_pixels != table.zone.map(n_zone)]
    if not partial.empty:
        raise ValueError(
            f"{len(partial)} row(s) average fewer pixels than their zone has "
            f"(lowest {int(partial.n_pixels.min())}), e.g. {partial.zone.iloc[0]} "
            f"{int(partial.year.iloc[0])}-{int(partial.month.iloc[0]):02d} "
            f"SPI-{int(partial.spi_scale.iloc[0])} {partial.model.iloc[0]}. "
            f"Check A3's output for missing SPI."
        )

    table.insert(0, "country", COUNTRY)
    table.insert(1, "issue", issue)
    table["date"] = pd.to_datetime(dict(year=table.year, month=table.month, day=1))
    table["threshold"] = THRESHOLD
    table = table[
        ["country", "zone", "issue", "date", "year", "month", "lead", "source", "spi_scale",
         "model", "spi", "n_pixels", "threshold", "n_members_below", "n_members"]
    ].sort_values(["zone", "spi_scale", "date", "model"]).reset_index(drop=True)

    n_zones = table.zone.nunique()
    print(f"issue {issue}, {COUNTRY}, {n_zones} zone(s): "
          f"{(table.source == 'observed').sum() // (len(SCALES) * n_zones)} observed months, "
          f"{table[table.source == 'forecast'].date.nunique()} forecast months, "
          f"{table[table.source == 'forecast'].model.nunique()} forecast series")
    for (zone, scale), mme in table[table.model == MME_MODEL].groupby(["zone", "spi_scale"]):
        print(f"\n{zone}, SPI-{scale}, {MME_MODEL} and members below {THRESHOLD}:")
        for r in mme.itertuples():
            print(f"  {r.date:%Y-%m}  {r.spi:6.2f}   "
                  f"{int(r.n_members_below)}/{int(r.n_members)} below")

    path = issue_dir / OUT_NAME
    table.to_parquet(path, index=False)
    print(f"\nwrote {path}  ({len(table):,} rows)")


if __name__ == "__main__":
    main()
