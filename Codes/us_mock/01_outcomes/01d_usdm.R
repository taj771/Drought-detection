# Step 1d: US Drought Monitor, county percent area in drought (a competitor, not an outcome)
#
# Outputs:
#   derived/predictor_usdm.parquet       county x year
#   derived/predictor_usdm_unit.parquet  BEA unit x year (land-area weighted), for BEA outcomes
# Windows: growing season (config seasons$growing) and calendar year.
# Weekly raw files are cached in raw/usdm/. No key. Run 01a_crosswalk.R first.
# The Drought Monitor starts in 2000, so every race against it uses 2000 onward
# for all competitors.

source(here::here("Codes/us_mock/R/utils.R"))
source(here::here("Codes/us_mock/R/http.R"))
source(here::here("Codes/us_mock/R/geo_crosswalk.R"))
source(here::here("Codes/us_mock/R/usdm_county.R"))

cfg <- read_config()
cw  <- read_pq(cfg, "derived", "geo_crosswalk.parquet")
years  <- unlist(cfg$windows$usdm)
states <- c(setdiff(state.abb, c("AK", "HI")), "DC")

# 1. Pull (cached): 49 areas x 4-year blocks
files <- character(0)
for (st in states) {
  for (b in year_blocks(years)) files <- c(files, usdm_get(cfg, st, b))
}
log_msg(length(files), " files")

# 2. Weekly table, checked
wk <- usdm_read(files)
wk <- wk[year >= years[1] & year <= years[2]]
wk <- usdm_check_weekly(wk)
wk[, county_fips := recode_fips(county_fips, read_fips_recode())]
wk <- wk[!is.na(county_fips)]
unmatched <- wk[!county_fips %in% cw$county_fips, .(weeks = .N), by = .(county_fips, county_name)]
if (nrow(unmatched)) {
  print(unmatched)
  if (any(substr(unmatched$county_fips, 1, 2) != "09")) stop("USDM counties not in the crosswalk")
  log_msg("Connecticut planning regions left out (Connecticut is out of the panel)")
  wk <- wk[county_fips %in% cw$county_fips]
}
stopifnot(!anyDuplicated(wk[, .(county_fips, map_date)]))

# 3. Annual summaries
windows <- list(gs = unlist(cfg$seasons$growing), cal = unlist(cfg$seasons$calendar))
ann <- usdm_annualise(wk, windows)
ann <- merge(ann, cw[, .(county_fips, unit_fips, state_fips, in_panel)], by = "county_fips")

# 4. Checks
log_msg("weeks per county-year (52 or 53 expected):")
print(ann[, .N, by = n_weeks_cal][order(n_weeks_cal)])
nat <- merge(wk, cw[, .(county_fips, land_km2)], by = "county_fips")[
  , .(d1_area_pct = weighted.mean(d1p, land_km2)), by = map_date]
log_msg("CONUS share in D1 or worse: peak ", round(max(nat$d1_area_pct), 1), "% on ",
        nat[which.max(d1_area_pct), map_date], " (about 60-65% in summer or autumn 2012 expected)")
log_msg("yearly maximum of that share:")
print(nat[, .(max_pct = round(max(d1_area_pct), 1)), by = .(year = format(map_date, "%Y"))][, t(max_pct)])

data.table::setcolorder(ann, c("county_fips", "unit_fips", "state_fips", "year"))
write_pq(ann, cfg, "derived", "predictor_usdm.parquet")
write_pq(usdm_to_units(ann[, !c("unit_fips", "state_fips", "in_panel")], cw),
         cfg, "derived", "predictor_usdm_unit.parquet")
