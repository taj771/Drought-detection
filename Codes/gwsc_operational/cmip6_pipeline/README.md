# CMIP6 arm — in progress

Drought projections from CMIP6 climate models, using the change-factor (delta)
method the data science team uses for its CMIP6 products. See
`ARCHITECTURE.md` section 5 for the design.

## Method

1. Read the team's CMIP6 daily rainfall tables
   (`cmip6-daily-data.silver_staging.cmip6_daily_data_silver_<t>_approximate_staging_res5`,
   t = historical, ssp245, ssp585) for the 17 models, at the ERA5 arm's
   country pixels.
2. Fit SPI for each model on its own 1991–2020 rainfall (historical to 2014,
   ssp245 2015–2020), freeze the fit, and apply it to the model's full series.
   No correction toward ERA5: each model is standardised against its own
   climate.
3. Detect droughts at −0.5 with the same rule as the ERA5 arm.
4. Compare each model's future windows (2025–2045, 2050–2070) with its
   2000–2020 baseline, apply that change to the ERA5 2000–2020 value, and
   summarise across the models.

## Steps

| Step | Script | Status |
|------|--------|--------|
| C1 | `C1_cmip6_monthly.py`: daily to monthly rainfall per model and scenario | Written, not yet run on the job |
| C2 | SPI-3 and SPI-12 per model | Not started |
| C3 | Drought detection | Not started |
| C4 | Change per model and projection | Not started; method to agree with the team |
| C5 | Figures | Not started |

Output folder: `operational/<country>/cmip6/` on the Volume.

## Open questions

- Confirm the source of the team tables (NEX-GDDP or other), which run of each
  model, and how they were regridded.
- C4: whether to take the change per pixel or per area, ratio or difference
  for each metric, and how to report model agreement.
