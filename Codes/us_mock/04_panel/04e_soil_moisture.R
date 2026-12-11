# Step 4e: growing-season root-zone soil moisture per county (ERA5-Land)
#
# Source: raw/era5land_sm/rz_<y1>_<y2>.nc from 02_indices/e_download_soilm.py, monthly
#   root-zone (0-100 cm, depth-weighted) volumetric soil water, m3/m3, 0.1 degree.
# Method: per cell and year, mean over the growing-season months; then per county the
#   area-weighted mean over the cells the county overlaps (exactextractr, partial cells
#   by covered fraction). ERA5-Land has no values over sea and large lakes; a coastal
#   county with no overlapping land cell takes the land cell nearest its centre
#   (flagged).
# Caveat: ERA5-Land is driven by the same ERA5 weather as the indices, so soil moisture
#   is a modelled water balance, not an independent measurement.
# Out: derived/soilm_county.parquet  county_fips, year,
#      sm__mean__area__gs   (m3/m3)
#      sm_anom__mean__area__gs  (minus the county's 1991-2020 mean)
#      sm_filled  (TRUE when the county is on the nearest land cell)
# Run: Rscript Codes/us_mock/04_panel/04e_soil_moisture.R

source(here::here("Codes/us_mock/R/utils.R"))
source(here::here("Codes/us_mock/R/http.R"))
source(here::here("Codes/us_mock/R/geo_crosswalk.R"))

cfg <- read_config()
months <- unlist(cfg$seasons$growing)
calib  <- unlist(cfg$calibration)
cw <- read_pq(cfg, "derived", "geo_crosswalk.parquet")

# 1. Season mean per cell and year, block by block
files <- sort(list.files(data_path(cfg, "raw", "era5land_sm"), "^rz_[0-9]{4}_[0-9]{4}[.]nc$", full.names = TRUE))
stopifnot("no soil moisture files" = length(files) > 0)
season_block <- function(f) {
  nc <- ncdf4::nc_open(f)
  tm <- as.Date(ncdf4::ncvar_get(nc, "time"), origin = sub(".*since ", "", ncdf4::ncatt_get(nc, "time", "units")$value))
  ncdf4::nc_close(nc)
  r <- terra::rast(f, subds = "sm")
  stopifnot("layer count differs from the time axis" = terra::nlyr(r) == length(tm))
  yr <- as.integer(format(tm, "%Y")); mo <- as.integer(format(tm, "%m"))
  stopifnot("months out of order or missing" = identical(mo, rep(1:12, length(unique(yr)))))
  out <- lapply(sort(unique(yr)), function(y) terra::mean(r[[which(yr == y & mo %in% months)]]))
  out <- terra::rast(out); names(out) <- sort(unique(yr))
  out
}
r <- terra::rast(lapply(files, season_block))
years <- as.integer(names(r))
stopifnot("years missing or repeated" = identical(years, seq(min(years), max(years))))
log_msg("season means: ", terra::nlyr(r), " years (", min(years), "-", max(years), "), grid ",
        paste(dim(r)[1:2], collapse = " x "), ", resolution ", paste(round(terra::res(r), 4), collapse = " x "))

# 2. County means; coastal counties without land cells get the neighbour fill
shp <- census_counties(cfg)
shp <- shp[shp$GEOID %in% cw$county_fips, "GEOID"]
shp <- sf::st_transform(sf::st_make_valid(shp), terra::crs(r))
extract_mean <- function(x) as.matrix(exactextractr::exact_extract(x, shp, "mean", progress = FALSE))
v <- extract_mean(r)
miss <- which(rowSums(is.na(v)) > 0)
if (length(miss)) {
  land <- terra::as.data.frame(r, xy = TRUE, na.rm = TRUE)
  stopifnot("land mask changes between years" = !anyNA(land))
  ctr <- sf::st_coordinates(sf::st_point_on_surface(shp[miss, ]))
  near <- vapply(seq_len(nrow(ctr)), function(i)
    which.min((land$x - ctr[i, 1])^2 * cos(ctr[i, 2] * pi / 180)^2 + (land$y - ctr[i, 2])^2), 0L)
  v[miss, ] <- as.matrix(land[near, -(1:2)])
  log_msg("counties on the nearest land cell (no overlapping cell has values): ", length(miss))
  print(merge(data.table::data.table(county_fips = shp$GEOID[miss],
                                     km = round(111 * sqrt((land$x[near] - ctr[, 1])^2 * cos(ctr[, 2] * pi / 180)^2 +
                                                           (land$y[near] - ctr[, 2])^2))),
              cw[, .(county_fips, state_abbr, county_name)], by = "county_fips"))
}
stopifnot("county still without soil moisture" = !anyNA(v))

out <- data.table::data.table(county_fips = rep(shp$GEOID, times = length(years)),
                              year = rep(years, each = nrow(shp)),
                              sm__mean__area__gs = as.vector(v))
out[, sm_filled := county_fips %in% shp$GEOID[miss]]
out[, sm_anom__mean__area__gs := sm__mean__area__gs - mean(sm__mean__area__gs[year >= calib[1] & year <= calib[2]]),
    by = county_fips]

# 3. Checks: plausible range; wet east, dry west; 1988 and 2012 dry in the Corn Belt
stopifnot("soil moisture outside 0-0.8 m3/m3" = all(out$sm__mean__area__gs > 0 & out$sm__mean__area__gs < 0.8),
          "county set differs from the crosswalk" = setequal(out$county_fips, cw$county_fips))
z <- merge(out, cw[, .(county_fips, east_100)], by = "county_fips")
log_msg("mean root-zone soil moisture: east of 100W ", round(z[(east_100), mean(sm__mean__area__gs)], 3),
        ", west ", round(z[!(east_100), mean(sm__mean__area__gs)], 3), " m3/m3")
belt <- c("19", "17", "18", "29", "31", "20")
cb <- out[substr(county_fips, 1, 2) %in% belt, .(anom = mean(sm_anom__mean__area__gs)), by = year]
log_msg("Corn Belt (IA IL IN MO NE KS) driest 5 growing seasons (anomaly, m3/m3):")
print(cb[order(anom)][1:5], digits = 3)
stopifnot("2012 not among the 5 driest Corn Belt seasons" = 2012 %in% cb[order(anom)][1:5, year])

write_pq(out, cfg, "derived", "soilm_county.parquet")
