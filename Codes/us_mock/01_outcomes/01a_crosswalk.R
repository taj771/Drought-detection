# Step 1a: county crosswalk
#
# Output: derived/geo_crosswalk.parquet, one row per county in the 48 states + DC
#   county_fips, unit_fips (BEA reporting unit), state_fips, state_abbr, county_name,
#   land_km2, lon, lat, east_100, ct_flag, in_panel
# Needs BEA_API_KEY (for BEA's county list). Census shapes need no key.

source(here::here("Codes/us_mock/R/utils.R"))
source(here::here("Codes/us_mock/R/http.R"))
source(here::here("Codes/us_mock/R/geo_crosswalk.R"))

cfg <- read_config()
key <- api_key("BEA_API_KEY")

base   <- build_county_base(census_counties(cfg))
geo    <- bea_geofips(cfg, key)
combos <- bea_combined_areas(geo, base)
cw     <- build_crosswalk(base, combos, unlist(cfg$drop_states))

# Checks
stopifnot(!anyDuplicated(cw$county_fips), all(nchar(cw$county_fips) == 5),
          all(nchar(cw$unit_fips) == 5))
log_msg(nrow(cw), " counties, ", data.table::uniqueN(cw$unit_fips), " BEA units, ",
        nrow(combos), " counties in ", data.table::uniqueN(combos$unit_fips), " Virginia groups")
log_msg(sum(cw$east_100), " counties east of 100W; ", sum(!cw$in_panel), " left out (Connecticut)")

# BEA county codes in the contiguous US that the crosswalk does not hold, and the reverse
bea_cty <- geo[!grepl("000$", geo_fips) & !substr(geo_fips, 1, 2) %in% c("00", "02", "15") &
                 as.integer(substr(geo_fips, 1, 2)) < 60]
miss_bea <- bea_cty[!geo_fips %in% cw$unit_fips]
miss_cw  <- cw[!unit_fips %in% bea_cty$geo_fips]
log_msg("BEA codes not in crosswalk: ", nrow(miss_bea))
if (nrow(miss_bea)) print(miss_bea, nrows = 50)
log_msg("crosswalk units not in BEA: ", nrow(miss_cw))
if (nrow(miss_cw)) print(miss_cw[, .(county_fips, unit_fips, county_name)], nrows = 50)

write_pq(cw, cfg, "derived", "geo_crosswalk.parquet")
