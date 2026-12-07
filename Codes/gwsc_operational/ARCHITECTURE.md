# GWSC Drought Indices — Architecture

> GitHub repo:
> <https://github.com/Global-Water-Security-Center/gwsc-drought-indices>

---

## 1. The big picture

Drought is detected the same way regardless of where the rainfall comes from.
What changes is the source: measured past, seasonal forecast, or climate
projection. The repository is organised along that line — three arms, one per
data source, in separate folders under `Codes/`.

| Folder | Arm | Data source | Horizon | Status |
|--------|-----|-------------|---------|--------|
| `Codes/era5_pipeline/` | ERA5 | ERA5 reanalysis, 1950–present | Past | Running |
| `Codes/nmme_pipeline/` | NMME | NMME seasonal forecast + ERA5 history | Next ~12 months | Running |
| `Codes/cmip6_pipeline/` | CMIP6 | CMIP6 climate projections | Decades | Running |

The arms are deliberately independent. Each one reads its own data and writes
its own outputs; none imports from another. Where they share a method — the
drought detection rule, the frozen-parameter idea — the logic is duplicated
rather than shared, so that a change made for a forecast reason cannot
silently alter a historical result. The cost is some repetition. The benefit is
that each arm can be run, changed and reasoned about on its own.

---

## 2. The weather data

**ERA5** is the common reference. It is a global gridded reanalysis covering
1950 to the present, at 0.25 degree resolution. Both running arms use it: the
ERA5 arm as its only source, the NMME arm for the observed months that precede
a forecast and for the reference period the forecast is scored against.

Two variables are used: total precipitation and mean temperature, aggregated
to monthly values per grid cell.

> **Tech notes**
> - Source table: `era5-daily-data.silver_staging.era5_daily_nn` (PET-matched
>   grid, global, 1950–present).
> - Country boundaries: `…esri_worldcountryboundaries_global_silver`
>   (`chip_wkb` polygons), read in-cluster — no shapefile downloads.
> - Pixels are clipped to the boundary polygon, not just a bounding box. A
>   bounding box admits ocean and neighbouring-country pixels; for Benin that
>   is roughly double the true count.
> - From 2025-01 the source holds most pixel-days twice, as data_version v1
>   (preliminary) and v2 (reprocessed), with identical values. Monthly
>   aggregation keeps one row per pixel-day, preferring the highest version,
>   and stops on any same-version disagreement. Months that did not fully
>   report (the trailing month always) are dropped, not summed.

---

## 3. Arm 1 — ERA5 (historical)

Detects drought in the measured record. This is the arm that establishes what
drought has looked like historically, and it produces the reference-period
parameters the forecast arm depends on conceptually.

**What it does, step by step:**

0. **Build monthly weather** — daily ERA5 summed to monthly rainfall and
   averaged temperature once per run, deduplicated, incomplete months dropped,
   clipped to the country.
1. **Calculate the drought index** — for every grid cell and month, how dry is
   it versus normal? The index is SPI (precipitation only) over two
   accumulation periods: 3 months and 12 months.
2. **Detect drought events** — turn the monthly SPI series into discrete
   events with a start, an end, a duration and a severity. An event is a run of
   months with SPI below -0.5. Two configurations come out: SPI-3 at -0.5
   (`S3-T-050`) and SPI-12 at -0.5 (`S12-T-050`).
3. **Freeze reference parameters** — fit the index distributions over the
   reference window and export them, so that later runs are scored against a
   fixed climate rather than a drifting one.

**What you get out:** an event table per configuration per country, the index
time series, and the frozen reference-period parameters.

**Checking the output (outside the job):** `Codes/figure_generation` holds the
R sanity checks (04), run by hand after a pipeline run: sampled events plotted,
extreme durations listed, known drought years cross-checked, zero-output pixels
mapped, and a symmetric-threshold test. They need the R geo packages, which
`Codes/figure_generation/init/init_geo_libs.sh` installs on the cluster.

This arm is the production cut. SPEI (Thornthwaite and Penman-Monteith), the
other accumulation periods and thresholds, and the cumulative detection method
are in the research repository (taj771/Drought-detection), which runs all 75
configurations.

> **Tech notes**
> - Every job step is Python (`pandas_udf` / `applyInPandas`).
> - Runs as a single Databricks multi-task Job (`drought_pipeline_era5`):
>   monthly aggregation (00) → SPI calculation (01) → detection (03), with the
>   frozen parameter export (05) running from 00 alongside 01 and 03.
> - Each job task runs one script directly as a notebook and is named after
>   it, so the job graph shows the script and its output and errors.
> - The `COUNTRY` job parameter selects the country; `--only` at launch picks
>   which tasks run. See the comments in `databricks.yml`.

---

## 4. Arm 2 — NMME (seasonal forecast)

Produces a drought outlook for the coming months from the NMME seasonal
forecast ensemble, for SPI-3 and SPI-12 at -0.5. Runs as part of the same
Databricks job as the ERA5 arm (tasks `A0_download_nmme` to `A6_figure_table`).

The problem this arm solves is that a forecast is not a climate record. It is
about twelve months long, it stores anomalies rather than absolute rainfall, it
sits on a coarser grid than ERA5, and it contains no calibration history of its
own. Each step below addresses one of those gaps.

**What it does, step by step:**

1. **Fetch the forecast** (`A0`) — download the most recent NMME monthly
   forecast from the University of Oklahoma archive.
2. **Observed ERA5** — taken from the ERA5 arm's step 00, which runs to the
   latest complete month. The observed months spliced in at step 4 must run
   right up to the issue date: a recent forecast spliced onto stale history is
   a silent error, so `A2` stops if there is a gap.
3. **Reconstruct absolute rainfall** (`A1`) — convert NMME anomalies to
   absolute monthly precipitation and disaggregate from the forecast's native
   grid onto the ERA5 grid, following the BCSD family (Wood et al. 2004;
   Voisin et al. 2010).
4. **Splice observed history onto the forecast** (`A2`) — SPI-3 for the first
   forecast month needs the two months before it, which are already in the
   past. Observed months are concatenated in front of the forecast, with no
   blending or weighting: one series where the past is measured and the future
   is predicted. This follows standard operational practice (Dutra 2014).
5. **Compute SPI against frozen parameters** (`A3`) — apply the frozen
   reference-period distribution rather than fitting one. Refitting per run
   would score each forecast against its own recent climate, so "drought" would
   drift with the baseline instead of being a fixed standard. SPI is capped at
   +/-3.09, the same limits `climate_indices` uses.
6. **Detect events** (`A4`) — the same run-length rule as the ERA5 arm.
   Duplicated deliberately: an operational event and a historical event have to
   mean the same thing or the two arms cannot be compared.
7. **Produce the outlook** (`A5`) — cut A3's forecast SPI down to the forecast
   horizon and summarise it per month and configuration (how much of the
   country is in drought, and how many models agree) and per pixel (the same,
   for mapping). A4's events are printed alongside as a check but are not part
   of the saved outlook. No later step reads these files yet; they are kept for
   outlook maps.
8. **Figure table** (`A6`) — country-mean SPI for the last 12 observed months
   and each forecast model, with a count of how many models fall below the
   threshold each month. The R template `NMME_Outlook_Template.R` draws the
   outlook figure from it.

**Frozen parameters** come from the ERA5 arm's step 05, which fits alpha, beta
and p0 together over the reference window (1991-2020). `A4` and `A5` use p0 to
mark which (pixel, scale, calendar month) combinations can reach the threshold
at all, since a cell with a high chance of zero rainfall has a floor on how low
its SPI can go.

**Known SPI limit in the dry season.** When a window often has no rain at all,
a fully dry window is normal for that time of year, and SPI scores it near
normal rather than as drought. For Benin (fit 1991-2020, reported 2000-2020)
this matters only for SPI-3 in 13 of 154 pixels in the far north, for windows
ending in January or February: there SPI cannot go below -0.5, so drought
cannot be flagged. That is about 1% of SPI-3 pixel-months. SPI-12 is not
affected. This is how SPI behaves in arid seasons, not a code error.

> **Tech note.** All three frozen parameters come from one fit over one window.
> p0 and the Gamma are not independent — p0 is the mass the Gamma does not
> describe — so pairing a p0 from one window with a Gamma from another describes
> no climate in particular.

---

## 5. Arm 3 — CMIP6 (climate projection)

Runs as part of the same Databricks job as the ERA5 arm (tasks
`C1_cmip6_monthly` to `C4_cmip6_projection`). The arm follows the change-factor (delta) method
the data science team uses for its CMIP6 products, so it does not reuse the
NMME splice.

- **Data.** The team's CMIP6 tables
  (`cmip6_daily_data_silver_<historical|ssp245|ssp585>_approximate_staging_res5`),
  17 models, 0.25°, the same cell centres as the ERA5 pixels. These are NASA's
  NEX-GDDP-CMIP6 (Thrasher et al. 2022), the source the team's CMIP6 products
  use: one run per model, already bias-corrected and downscaled to 0.25°
  against an observed dataset (GMFD).
- **SPI per model, fitted on the model itself.** Each model's gamma is fitted on
  its own 1991–2020 rainfall (historical to 2014, then ssp245 to 2020), frozen,
  and applied to its whole series. ssp585 shares the same series up to 2020,
  so both scenarios have one fit and one baseline and differ only after 2020. No further correction toward ERA5 is made:
  standardising each model against its own climate removes its mean bias, so
  the frozen ERA5 parameters are not used here.
- **Change, not level.** Drought statistics are computed on each model's
  2000–2020 baseline and its future windows (2025–2045, 2050–2070). The
  projection is the ERA5 2000–2020 value changed by each model's
  future-versus-baseline change, then summarised across the models. ERA5 enters
  only at this step.

Steps: C1 monthly rainfall, C2 SPI per model, C3 drought detection at −0.5
and C4 change and projection (run for Benin and Eritrea), C5 figures (the R template
`CMIP6_Projection_Template.R` in `Codes/figure_generation`). C4 follows the team's
change-factor templates: per pixel and model, a ratio (future / baseline; 0/0 =
1, x/0 = 2) for frequency, duration and time in drought, and a difference for
peak SPI; ERA5 2000–2020 times the ratio gives the projection; area mean per
model, then the median and 2.5% / 97.5% quantiles across the 17 models, with
the number of models agreeing on the sign of the change.

---

## 6. How it's run & deployed

- Code lives on GitHub (`gwsc-drought-indices`, branch `main`).
- The ERA5 arm is deployed to Databricks as an asset bundle and run there:
  `databricks bundle deploy --target dev` then
  `databricks bundle run drought_pipeline_era5 --target dev`.
- The NMME arm runs in the same job, after step 00 (observed months) and
  step 05 (frozen parameters). `A0` needs internet access to the University of
  Oklahoma archive.
- The CMIP6 arm runs in the same job: C1 after step 00 (the country pixels),
  and C4 after steps 01 and 03 (the ERA5 2000-2020 baseline).
- Outputs are written to a shared Volume under
  `/Volumes/projects/gwsc_drought/`.

---

## 7. Key decisions

- **Three arms, not one configurable pipeline.** Past, forecast and projection
  differ in horizon, uncertainty and how often they run. Keeping them separate
  means a forecast change cannot silently move a historical number.
- **Duplicate the detection rule rather than share it.** Sharing would couple
  the arms; the rule is short and stable, and the arms must agree on what an
  event means. Duplication is the cheaper risk.
- **Frozen reference parameters, never refitted per run.** Otherwise "drought"
  drifts with whatever baseline each run happens to carry.
- **Hybrid Python and R in the ERA5 arm.** Python where distribution gives a
  real speed-up (per-pixel index fitting); R where the statistics libraries are
  stronger.
- **Splice, don't blend.** Observed months are concatenated in front of the
  forecast with no weighting, so it is always clear which months are measured
  and which are predicted.
