# Step 1e: county irrigated share of corn and soybean acres (Census of Agriculture)
#
# Used to split counties into mainly rainfed and irrigated (05_horse_race/08_rainfed.R).
# Quick Stats has county Census rows for 1997, 2002, ..., 2022. Per county and Census year:
#   crop share   = irrigated harvested acres of the crop / all harvested acres of the crop
#                  (no irrigated row while the crop is grown = share 0; withheld (D) = unknown)
#   county share = irrigated farmland / harvested cropland, all crops (capped at 1;
#                  withheld far less often, about 8% against 25% for the crop share)
#   share        = crop share where known, else county share (share_source says which)
# share_early = mean over 1997 and 2002, the earliest Census years, so later droughts do
# not move the split; share_all = mean over every Census year. Unknown years are ignored;
# NA when no year is known.
#
# Output: derived/irrigation_county.parquet
#   county_fips, crop, share_early, share_all, crop_share_early, county_share_early,
#   early_from_county (TRUE when share_early used the county share in any year), acres_early
# Needs NASS_API_KEY in the user-level ~/.Renviron.

source(here::here("Codes/us_mock/R/utils.R"))
source(here::here("Codes/us_mock/R/http.R"))
source(here::here("Codes/us_mock/R/nass_yields.R"))
source(here::here("Codes/us_mock/R/geo_crosswalk.R"))

cfg <- read_config()
key <- api_key("NASS_API_KEY")
cw  <- read_pq(cfg, "derived", "geo_crosswalk.parquet")
rec <- read_fips_recode()

# Read one crop (or "all"): county x year with total, irrigated and the share
census_share <- function(crop, absent_is_zero) {
  x <- lapply(c(total = "total", irrigated = "irrigated"), function(s) {
    d <- nass_census_read(nass_census_pull(cfg, crop, s, key))
    d[, county_fips := recode_fips(county_fips, rec)]
    d <- d[!is.na(county_fips) & county_fips %in% cw$county_fips]      # drops Hawaii and Alaska
    d[, .(value = if (any(status != "ok")) NA_real_ else sum(value)), by = .(county_fips, year)]  # merged codes add up
  })
  m <- merge(x$total[, .(county_fips, year, total = value)], x$irrigated[, .(county_fips, year, irr = value, listed = TRUE)],
             by = c("county_fips", "year"), all.x = TRUE)
  if (absent_is_zero) m[is.na(listed), irr := 0]
  m[, share := data.table::fifelse(!is.na(total) & total > 0 & !is.na(irr), pmin(irr / total, 1), NA_real_)]
  m[, .(county_fips, year, total, share)]
}

all_ct <- census_share("all", absent_is_zero = FALSE)
log_msg("county share (all crops): unknown in ", all_ct[is.na(share), .N], " of ", nrow(all_ct), " county-years")
mean_or_na <- function(v) if (any(!is.na(v))) mean(v, na.rm = TRUE) else NA_real_

out <- list()
for (crop in cfg$nass$crops) {
  m <- merge(census_share(crop, absent_is_zero = TRUE), all_ct[, .(county_fips, year, share_ct = share)],
             by = c("county_fips", "year"), all.x = TRUE)
  m[, `:=`(from_county = is.na(share) & !is.na(share_ct), share_use = data.table::fifelse(is.na(share), share_ct, share))]
  log_msg(crop, ": ", m[, data.table::uniqueN(county_fips)], " counties; crop share unknown in ", m[is.na(share), .N],
          " of ", nrow(m), " county-years, filled from the county share in ", m[(from_county), .N], ", still unknown ",
          m[is.na(share_use), .N])
  out[[crop]] <- m[, .(share_early = mean_or_na(share_use[year <= 2002]), share_all = mean_or_na(share_use),
                       crop_share_early = mean_or_na(share[year <= 2002]), county_share_early = mean_or_na(share_ct[year <= 2002]),
                       early_from_county = any(from_county[year <= 2002]), acres_early = mean_or_na(total[year <= 2002])),
                   by = county_fips][, crop := crop]
}
irr <- data.table::rbindlist(out)
stopifnot(!anyDuplicated(irr[, .(county_fips, crop)]))

# Checks: high in Nebraska, Kansas, Colorado, Arkansas, Texas; near zero in Iowa,
# Illinois, Indiana, Ohio, Minnesota. Crop and county shares should agree where both known.
irr <- merge(irr, cw[, .(county_fips, state_fips, east_100)], by = "county_fips")
st <- irr[!is.na(share_early) & !is.na(acres_early),
          .(share = round(sum(share_early * acres_early) / sum(acres_early), 3)), by = .(crop, state_fips)]
log_msg("acre-weighted early share, selected states:")
print(data.table::dcast(st[state_fips %in% c("31", "20", "08", "05", "48", "19", "17", "18", "39", "27")],
                        state_fips ~ crop, value.var = "share"))
log_msg("correlation crop share vs county share (early, both known): ",
        paste(irr[!is.na(crop_share_early) & !is.na(county_share_early),
                  .(r = round(stats::cor(crop_share_early, county_share_early), 2)), by = crop][, paste0(crop, " ", r)], collapse = ", "))
log_msg("counties by early share class (east of 100W):")
print(data.table::dcast(irr[(east_100), .N, by = .(crop, class = cut(share_early, c(-Inf, 0.05, 0.10, 0.20, Inf), right = FALSE))],
                        class ~ crop, value.var = "N"))
write_pq(irr[, .(county_fips, crop, share_early, share_all, crop_share_early, county_share_early, early_from_county, acres_early)],
         cfg, "derived", "irrigation_county.parquet")
