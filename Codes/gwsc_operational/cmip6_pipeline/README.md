# CMIP6 arm — in progress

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
| C4 | Change per model and projection | Not started; method agreed (step 5 above) |
| C5 | Figures | Not started |

Output folder: `operational/<country>/cmip6/` on the Volume.

## Model check against ERA5 (Benin, 2000–2020)

All 17 models follow ERA5's seasonal rainfall (correlation 0.95–1.00, August
peak, bias −2% to +19%). Every model spends less time in drought than ERA5
(SPI-12: 16–38% of months vs 39%), which is why the change, not the level, is
used. All 17 are kept. KIOST-ESM matches ERA5's rainfall pattern least well
(spatial correlation 0.43, year-to-year variation 2.9 times ERA5's), so C4
also reports the result without it.

## Open questions

- How the team's join job matched NEX-GDDP cells to the grid (the cell centres
  already agree, so this is a detail).
