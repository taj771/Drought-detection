# US mock: which drought index tracks economic disruption?

A test run of the drought-index horse race on the contiguous US, before the global panel. County-year outcomes (crop yields, farm income, GDP by industry) are regressed on about 36 drought index specifications (SPI, SPEI-Thornthwaite, SPEI-Penman at 3, 6 and 12 months; several thresholds and forms), with raw weather and the US Drought Monitor as competitors. Specifications are ranked by out-of-sample fit with whole years held out, then narrowed with a Model Confidence Set.

The full plan is in `outputs/us_mock_plan/00_MASTER_PLAN.md`; the step files next to it have the detail.

Everything runs on a local machine from public data. No Databricks.

## Steps

| Step | Folder | Language | What it does |
|---|---|---|---|
| 1 | `01_outcomes/` | R | County corn and soybean yields (USDA NASS), farm income and GDP by industry (BEA), Drought Monitor area in drought |
| 2 | `02_indices/` | Python | Monthly SPI and SPEI per ERA5 pixel, plus monthly weather and degree days, from public ERA5 and CRU |
| 3 | `03_crosswalk/` | R | Pixel-to-county weights: area, cropland, corn and soybean |
| 4 | `04_panel/` | R | County-year regressors for every specification |
| 5 | `05_race/` | R | Estimation, held-out-year scoring, Model Confidence Set, damage figures |

Steps 1, 2 and 3 do not depend on each other. Step 4 needs all three; step 5 needs step 4.

## Shared files

- `config.yaml`: data folder, bounding box, years, calibration period, index grid, seasons, windows. Both R and Python read it.
- `R/utils.R`: config, data paths, parquet read and write, API keys, FIPS formatting.
- `python/utils.py`: config, data paths, tiles.
- `python/requirements.txt`: Python packages for step 2.

## Data

Data never goes in the repo. It lives in `~/us_mock_data/` (set by `data_root` in `config.yaml`):

```
~/us_mock_data/
  raw/       downloads, kept so later runs read the cache
  derived/   files built by the steps
```

## Setup

1. R packages: `here`, `yaml`, `arrow`, `data.table`, `httr2`, `sf`, `terra`, `exactextractr`, `fixest`, `ggplot2`.
2. Python (3.13): `py -3.13 -m pip install -r Codes/us_mock/python/requirements.txt`
3. Keys, in user-level files only:
   - `~/.Renviron`: `NASS_API_KEY=...` (quickstats.nass.usda.gov/api) and `BEA_API_KEY=...` (apps.bea.gov/api/signup)
   - `~/.cdsapirc`: Copernicus Climate Data Store key, for ERA5 monthly means
   - ERA5 daily temperature comes from the public ERA5 copy on Google Cloud and needs no key.

## Step 2 runs one tile at a time

`python/utils.py` splits the bounding box into 5-degree tiles. Every step 2 script takes a tile id, so the same code runs on a laptop now and as one GitHub Actions job per tile for the global run later.
