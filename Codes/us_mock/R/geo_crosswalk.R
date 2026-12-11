# County crosswalk: one row per county, with the BEA reporting unit it belongs to
#
# county_fips: Census 2021 county (cb_2021, the vintage step 3 also uses)
# unit_fips:   county_fips, except Virginia counties and independent cities that BEA
#              reports together (codes 519xx), which take the BEA group code

CENSUS_COUNTIES_URL <- "https://www2.census.gov/geo/tiger/GENZ2021/shp/cb_2021_us_county_500k.zip"
BEA_API <- "https://apps.bea.gov/api/data"

# Census county shapes (cached zip), returned as sf with lon/lat centroids
census_counties <- function(cfg) {
  zip <- req_cached(CENSUS_COUNTIES_URL, list(), data_path(cfg, "raw", "geo", basename(CENSUS_COUNTIES_URL)),
                    accept = "application/zip", binary = TRUE)
  dir <- data_path(cfg, "raw", "geo", "cb_2021_us_county_500k")
  if (!length(list.files(dir, pattern = "\\.shp$"))) unzip(zip, exdir = dir)
  sf::st_read(list.files(dir, pattern = "\\.shp$", full.names = TRUE), quiet = TRUE)
}

# Base table for the 48 contiguous states + DC
build_county_base <- function(shp) {
  shp <- shp[!shp$STATEFP %in% c("02", "15") & as.integer(shp$STATEFP) < 60, ]
  cen <- sf::st_coordinates(sf::st_point_on_surface(sf::st_transform(shp, 5070)) |>
                              sf::st_transform(4326))
  data.table::data.table(
    county_fips = shp$GEOID, state_fips = shp$STATEFP, state_abbr = shp$STUSPS,
    county_name = shp$NAMELSAD, land_km2 = shp$ALAND / 1e6,
    lon = cen[, 1], lat = cen[, 2])
}

# Error check for BEA responses (BEA sends errors with HTTP 200)
bea_check <- function(body) {
  j <- jsonlite::fromJSON(body)
  e <- j$BEAAPI$Error
  if (is.null(e)) e <- j$BEAAPI$Results$Error
  if (is.null(e)) NULL else paste(unlist(e), collapse = " | ")
}

# BEA county list (codes and names), from the county personal income table
bea_geofips <- function(cfg, key) {
  f <- req_cached(BEA_API,
    list(UserID = key, method = "GetParameterValuesFiltered", datasetname = "Regional",
         TargetParameter = "GeoFips", TableName = "CAINC1", ResultFormat = "JSON"),
    data_path(cfg, "raw", "bea", "geofips_CAINC1.json"),
    redact = key, check = bea_check, min_interval_s = 2)
  g <- data.table::as.data.table(jsonlite::fromJSON(f)$BEAAPI$Results$ParamValue)
  data.table::setnames(g, c("Key", "Desc"), c("geo_fips", "geo_name"))
  g[]
}

# Members of each Virginia BEA group, matched to Census names.
# BEA writes the county first, then the independent cities:
#   "Augusta, Staunton + Waynesboro, VA*" = Augusta County + Staunton city + Waynesboro city
bea_combined_areas <- function(geo, base) {
  va <- geo[substr(geo_fips, 1, 2) == "51" & grepl("+", geo_name, fixed = TRUE)]
  out <- data.table::rbindlist(lapply(seq_len(nrow(va)), function(i) {
    nm <- sub(", VA\\*?$", "", va$geo_name[i])
    parts <- trimws(unlist(strsplit(nm, ",|\\+")))
    # "Fairfax City" is Fairfax city; the first name is a county even if it ends
    # in "City" ("James City" is James City County)
    full <- c(paste(parts[1], "County"), paste(sub(" City$", "", parts[-1]), "city"))
    data.table::data.table(unit_fips = va$geo_fips[i], unit_name = va$geo_name[i], member = full)
  }))
  va_base <- base[state_fips == "51", .(county_fips, member = county_name)]
  out <- merge(out, va_base, by = "member", all.x = TRUE)
  if (anyNA(out$county_fips)) {
    stop("BEA group members not found in Census names: ",
         paste(out[is.na(county_fips), member], collapse = "; "))
  }
  out[, .(unit_fips, unit_name, county_fips)]
}

# Historic county codes used by older data, mapped to the 2021 code (NA = dropped)
read_fips_recode <- function() {
  data.table::fread(here::here("Codes/us_mock/01_outcomes/fips_recode.csv"),
                    colClasses = "character")
}

recode_fips <- function(fips, recode) {
  i <- match(fips, recode$old_fips)
  out <- fips
  out[!is.na(i)] <- recode$new_fips[i[!is.na(i)]]
  out[out == ""] <- NA_character_
  out
}

# Join the base, the BEA groups and the flags
build_crosswalk <- function(base, combos, drop_states) {
  cw <- merge(base, combos[, .(county_fips, unit_fips)], by = "county_fips", all.x = TRUE)
  cw[is.na(unit_fips), unit_fips := county_fips]
  cw[, east_100 := lon > -100]
  cw[, ct_flag := state_fips == "09"]
  cw[, in_panel := !state_fips %in% drop_states]
  data.table::setcolorder(cw, c("county_fips", "unit_fips", "state_fips", "state_abbr", "county_name"))
  data.table::setorder(cw, county_fips)
  cw[]
}
