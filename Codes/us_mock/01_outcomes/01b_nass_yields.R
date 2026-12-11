# Step 1b: county corn and soybean yields from USDA NASS Quick Stats
#
# Output: derived/outcome_yield.parquet
#   one row per county x crop x series (total, irrigated, nonirrigated) x year
# Raw responses are cached in raw/nass/; a rerun only calls the API for missing files.
# Needs NASS_API_KEY in the user-level ~/.Renviron.
#
# Run 01a_crosswalk.R first: county codes are checked against it and it adds
# unit_fips, east_100 and in_panel.

source(here::here("Codes/us_mock/R/utils.R"))
source(here::here("Codes/us_mock/R/http.R"))
source(here::here("Codes/us_mock/R/nass_yields.R"))
source(here::here("Codes/us_mock/R/geo_crosswalk.R"))

cfg   <- read_config()
key   <- api_key("NASS_API_KEY")
years <- unlist(cfg$windows$yields)
states <- setdiff(state.abb, c("AK", "HI"))   # 48 contiguous states

# 1. Pull (cached)
raw <- list()
for (crop in cfg$nass$crops) {
  files <- character(0)
  for (st in states) {
    files <- c(files, nass_pull_state(cfg, crop, st, years, key))
  }
  log_msg(crop, ": ", length(files), " state files")
  raw[[crop]] <- nass_read(files, crop)
}

# 2. Clean and reshape
long <- nass_clean(data.table::rbindlist(raw))

# Historic codes to 2021 codes, then every county must be in the crosswalk
cw <- read_pq(cfg, "derived", "geo_crosswalk.parquet")
long[, county_fips := recode_fips(county_fips, read_fips_recode())]
long <- long[!is.na(county_fips)]
unmatched <- long[!county_fips %in% cw$county_fips, .N, by = .(county_fips, county_name)]
if (nrow(unmatched)) { print(unmatched); stop("NASS counties not in the crosswalk") }
log_msg("status counts:")
print(long[, .N, by = .(crop, stat, status)][order(crop, stat, status)])

yield <- nass_wide(long)
yield <- add_yield_transforms(yield, years, cfg$nass$min_years)
yield <- merge(yield, cw[, .(county_fips, unit_fips, east_100, in_panel)], by = "county_fips")

stopifnot(
  !anyDuplicated(yield[, .(county_fips, crop, series, year)]),
  all(nchar(yield$county_fips) == 5),
  all(yield$yield_bu_ac >= 0, na.rm = TRUE)
)

# 3. Quick checks against known national numbers
nat <- national_yield(yield)
log_msg("national yield from county rows (expected corn 2012 about 123 bu/ac, 20-25% below trend):")
print(nat[year %in% c(1983, 1988, 1993, 2011, 2012, 2013, 2023)], digits = 3)
print(nat[, .(slope_bu_ac_per_yr = coef(lm(yield ~ year))[2]), by = crop], digits = 3)
log_msg("counties with a corn yield, by decade:")
print(yield[crop == "corn" & series == "total" & !is.na(yield_bu_ac),
            .(counties = data.table::uniqueN(county_fips)), by = .(decade = 10 * (year %/% 10))])
log_msg("counties passing min_years = ", cfg$nass$min_years, ":")
print(yield[series == "total", .(counties = data.table::uniqueN(county_fips[min_obs_ok])), by = crop])

# 4. Write
data.table::setcolorder(yield, c("county_fips", "state_fips", "county_name", "crop", "series", "year"))
write_pq(yield, cfg, "derived", "outcome_yield.parquet")
