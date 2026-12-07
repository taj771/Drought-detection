# CMIP6 arm

Drought projections from CMIP6 climate models, using the change-factor (delta)
method the data science team uses for its CMIP6 products. See
`ARCHITECTURE.md` section 5 for the design.

## Method

1. Read the team's CMIP6 daily rainfall tables
   (`cmip6-daily-data.silver_staging.cmip6_daily_data_silver_<t>_approximate_staging_res5`,
   t = historical, ssp245, ssp585) for the 17 models, at the ERA5 arm's
   country pixels. The tables hold NASA's NEX-GDDP-CMIP6 (Thrasher et al.
   2022), the source of the team's CMIP6 products (see the 54_Argentina and
   61_Mexico project READMEs): one run per model, already bias-corrected and
   downscaled to 0.25° against an observed dataset (GMFD).
2. Build one series per model and scenario, 1990–2070. Up to 2020 both
   scenarios are the same (historical to 2014, then ssp245 2015–2020); after
   2020 each follows its own scenario.
3. Fit SPI for each model on its own 1991–2020 rainfall, freeze the fit, and
   apply it to the model's full series. Both scenarios share this fit. No
   further correction toward ERA5: each model is standardised against its own
   climate.
4. Detect droughts at −0.5 with the same rule as the ERA5 arm.
5. Compare each model's future windows (2025–2045, 2050–2070) with its
   2000–2020 baseline, following the team's change-factor method (as in
   `ConsecutiveDryDays_Template.R`):
   - per pixel and model, the change is a ratio, future / baseline (0/0 = 1,
     x/0 = 2), for drought frequency, duration and time in drought (share of
     months below −0.5); a difference for peak SPI;
   - projection = ERA5 2000–2020 value × ratio (or + difference), per pixel;
   - average over the area (country or zone) per model, then take the median
     and the 2.5% / 97.5% quantiles across the 17 models;
   - report how many of the 17 models agree on the sign of the change.

## Steps

| Step | Script | Status |
|------|--------|--------|
| C1 | `C1_cmip6_monthly.py`: daily to monthly rainfall per model and scenario | Dev run passed (Benin) |
| C2 | `C2_cmip6_spi.py`: SPI-3 and SPI-12 per model, frozen 1991–2020 fit | Dev run passed (Benin) |
| C3 | `C3_cmip6_detection.py`: drought events at −0.5, same rule as ERA5 | Dev run passed (Benin) |
| C4 | `C4_cmip6_projection.py`: change per model and projection (step 5 above) | Dev run passed (Benin) |
| C5 | `Codes/figure_generation/R/CMIP6_Projection_Template.R`: projection, change and model agreement figures, tables | Master script run passed (Benin, Eritrea) |

The four steps run as tasks C1 to C4 of the pipeline job
(`drought_pipeline_era5`), after the ERA5 steps they read. Full job run passed
for Eritrea (15 tasks, 45 minutes).

Output folder: `operational/<country>/cmip6/` on the Volume. C4 writes
`cmip6_change_pixel.parquet` (change and projection per pixel, model and
scenario) and `cmip6_projection_summary.parquet` (per country, and per zone
when `pixel_zones.parquet` exists: median and 2.5% / 97.5% quantiles across
the models, models up / down, with and without KIOST-ESM).

Two details in C4:

- A drought is counted in the window in which it starts.
- A baseline drought still under way at the end of 2020 is cut at December
  2020: its length and peak use only the months up to then. The ERA5 record
  used for the baseline ends in December 2020, so its droughts are cut there
  too; cutting the model baseline the same way keeps the two comparable and
  makes the ssp245 and ssp585 baselines identical. About 0.7% of model
  baseline droughts are affected.

## Model check against ERA5 (Benin, 2000–2020)

All 17 models follow ERA5's seasonal rainfall (correlation 0.95–1.00, August
peak, bias −2% to +19%). Every model spends less time in drought than ERA5
(SPI-12: 16–38% of months vs 39%), which is why the change, not the level, is
used. All 17 are kept. KIOST-ESM matches ERA5's rainfall pattern least well
(spatial correlation 0.43, year-to-year variation 2.9 times ERA5's), so C4
also reports the result without it.

## Reading the result

For Benin, most models project fewer SPI droughts by 2050–2070 (SPI-12
frequency under ssp585: ERA5 5.7 per decade, projected median 4.0, 14 of 17
models down). This is in line with the CMIP6 projection of a wetter central and
eastern Sahel (IPCC AR6, medium confidence), but SPI measures rainfall
deficits only. Studies using indices that include evaporation (SPEI) project
more drought across West Africa as temperatures rise, so fewer rainfall
droughts should not be read as less water stress. The spread across models is
wide; report the range, not only the median.

## Open questions

- How the team's join job matched NEX-GDDP cells to the grid (the cell centres
  already agree, so this is a detail).
