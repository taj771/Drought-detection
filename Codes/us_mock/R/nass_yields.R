# NASS Quick Stats: county corn and soybean yields, harvested area and production
# API docs: https://quickstats.nass.usda.gov/api

NASS_API <- "https://quickstats.nass.usda.gov/api"

# Series names as NASS writes them (checked with get_param_values, 2026-12-07)
nass_short_descs <- function(crop) {
  stem <- switch(crop,
    corn     = c(total = "CORN, GRAIN", irrigated = "CORN, GRAIN, IRRIGATED",
                 nonirrigated = "CORN, GRAIN, NON-IRRIGATED"),
    soybeans = c(total = "SOYBEANS", irrigated = "SOYBEANS, IRRIGATED",
                 nonirrigated = "SOYBEANS, NON-IRRIGATED"))
  stats <- c(yield = " - YIELD, MEASURED IN BU / ACRE",
             area  = " - ACRES HARVESTED",
             prod  = " - PRODUCTION, MEASURED IN BU")
  grid <- expand.grid(series = names(stem), stat = names(stats), stringsAsFactors = FALSE)
  grid$short_desc <- paste0(stem[grid$series], stats[grid$stat])
  data.table::as.data.table(grid)
}

# Fixed query for one crop and state over a span of years
nass_query <- function(crop, state, years, key) {
  list(key = key,
       source_desc = "SURVEY", sector_desc = "CROPS", agg_level_desc = "COUNTY",
       freq_desc = "ANNUAL", reference_period_desc = "YEAR",
       commodity_desc = toupper(crop), state_alpha = state,
       short_desc = nass_short_descs(crop)$short_desc,
       year__GE = years[1], year__LE = years[2])
}

# Number of rows a query would return (the API refuses more than 50,000)
nass_count <- function(query) {
  resp <- request(paste0(NASS_API, "/get_counts/")) |>
    req_url_query(!!!query, .multi = "explode") |>
    req_throttle(rate = 1) |> req_timeout(120) |>
    req_retry(max_tries = 5, retry_on_failure = TRUE, backoff = function(i) 10 * i) |>
    req_perform()
  resp_body_json(resp)$count
}

# Pull one crop and state into raw/nass/; split the years if over the row cap.
# Returns the cache files. A state with no county rows gets an empty marker file.
nass_pull_state <- function(cfg, crop, state, years, key) {
  f <- data_path(cfg, "raw", "nass", sprintf("%s_%s_%d_%d.json", crop, state, years[1], years[2]))
  none <- sub("\\.json$", ".none", f)
  if (file.exists(none)) return(character(0))
  if (file.exists(f)) return(f)

  q <- nass_query(crop, state, years, key)
  n <- nass_count(q)
  if (n == 0) { file.create(none); return(character(0)) }
  if (n > 50000) {
    mid <- floor(mean(years))
    return(c(nass_pull_state(cfg, crop, state, c(years[1], mid), key),
             nass_pull_state(cfg, crop, state, c(mid + 1, years[2]), key)))
  }
  q$format <- "JSON"
  req_cached(paste0(NASS_API, "/api_GET/"), q, f, redact = key)
}

# Read the raw files into one tidy table: county x crop x series x stat x year
nass_read <- function(files, crop) {
  descs <- nass_short_descs(crop)
  out <- data.table::rbindlist(lapply(files, function(f) {
    d <- data.table::as.data.table(jsonlite::fromJSON(f)$data)
    d <- d[, .(state_fips_code, county_code, county_name, year = as.integer(year),
               short_desc, Value)]
    d[, source_vintage := file_date(f)]
  }))
  out <- merge(out, descs, by = "short_desc")
  out[, crop := crop]
  out
}

# Value strings to numbers plus a status column; drop non-county rows
nass_clean <- function(dt) {
  # 998 = "other (combined) counties", 999 = state remainder; not real counties
  dt <- dt[!county_code %in% c("998", "999") & nzchar(county_code)]
  dt[, county_fips := paste0(state_fips_code, county_code)]
  v <- trimws(dt$Value)
  dt[, status := data.table::fcase(v == "(D)", "D", v == "(Z)", "Z",
                                   v == "(NA)", "NA", v == "(S)", "S",
                                   grepl("^\\(", v), "other", default = "ok")]
  dt[, value := data.table::fifelse(status == "ok",
                                    suppressWarnings(as.numeric(gsub(",", "", v))), NA_real_)]
  bad <- dt[status == "ok" & is.na(value)]
  if (nrow(bad)) stop(nrow(bad), " NASS values could not be parsed, e.g. ", bad$Value[1])
  dt
}

# One row per county x crop x series x year with yield, area and production
nass_wide <- function(dt) {
  dup <- dt[, .N, by = .(county_fips, crop, series, stat, year)][N > 1]
  if (nrow(dup)) stop(nrow(dup), " duplicated NASS county-year rows, e.g. ",
                      dup$county_fips[1], " ", dup$year[1])
  w <- data.table::dcast(dt, county_fips + state_fips_code + county_name + crop + series + year
                         ~ stat, value.var = c("value", "status"), fun.aggregate = function(x) x[1L])
  data.table::setnames(w,
    c("state_fips_code", "value_yield", "value_area", "value_prod", "status_yield"),
    c("state_fips", "yield_bu_ac", "area_harv_ac", "production_bu", "status"))
  w[, intersect(c("status_area", "status_prod"), names(w)) := NULL]
  vint <- dt[, .(source_vintage = max(source_vintage)), by = .(crop)]
  merge(w, vint, by = "crop")
}

# Logs, trends and flags. The detrended columns use all years, so they are for
# description and plots only; the leave-one-year-out models fit trends in each fold.
add_yield_transforms <- function(dt, years, min_years) {
  dt <- dt[year >= years[1] & year <= years[2]]
  dt[, log_yield := data.table::fifelse(yield_bu_ac > 0, log(yield_bu_ac), NA_real_)]
  dt[, n_years := sum(!is.na(log_yield)), by = .(county_fips, crop, series)]
  dt[, min_obs_ok := n_years >= min_years]

  # Residual from a state quadratic trend in log yield, per crop and series
  dt[, t := year - years[1]]
  dt[, log_yield_dt_state := {
    ok <- !is.na(log_yield)
    r <- rep(NA_real_, .N)
    if (sum(ok) >= 10) r[ok] <- resid(lm(log_yield[ok] ~ t[ok] + I(t[ok]^2)))
    r
  }, by = .(state_fips, crop, series)]

  # Percent deviation from a county linear trend in levels (enough years only)
  dt[, yield_anom_pct := {
    ok <- !is.na(yield_bu_ac)
    r <- rep(NA_real_, .N)
    if (min_obs_ok[1] && sum(ok) >= 10) {
      fit <- fitted(lm(yield_bu_ac[ok] ~ t[ok]))
      r[ok] <- 100 * (yield_bu_ac[ok] / fit - 1)
    }
    r
  }, by = .(county_fips, crop, series)]
  dt[, t := NULL]

  lim <- list(corn = c(5, 300), soybeans = c(3, 100))
  dt[, range_flag := !is.na(yield_bu_ac) &
       (yield_bu_ac < sapply(lim, `[`, 1)[crop] | yield_bu_ac > sapply(lim, `[`, 2)[crop])]
  dt[, ct_flag := state_fips == "09"]
  dt
}

# National yield rebuilt from county rows (sum of production / sum of area),
# with the percent gap from a linear trend; used to check the pull
national_yield <- function(dt) {
  n <- dt[series == "total" & !is.na(production_bu) & !is.na(area_harv_ac) & area_harv_ac > 0,
          .(yield = sum(production_bu) / sum(area_harv_ac), n_counties = .N), by = .(crop, year)]
  n[, trend := fitted(lm(yield ~ year)), by = crop]
  n[, dev_pct := 100 * (yield / trend - 1)]
  data.table::setorder(n, crop, year)
  n[]
}

# Census of Agriculture: county harvested acres, all practices and irrigated, one file
# per crop and series (Quick Stats has county Census rows from 1997 onward).
# crop = "all": county-wide harvested cropland and irrigated farmland (withheld far
# less often than the crop-specific irrigated acres)
census_short_descs <- function(crop) {
  if (crop == "all") return(c(total = "AG LAND, CROPLAND, HARVESTED - ACRES", irrigated = "AG LAND, IRRIGATED - ACRES"))
  stem <- switch(crop, corn = "CORN, GRAIN", soybeans = "SOYBEANS")
  c(total = paste0(stem, " - ACRES HARVESTED"), irrigated = paste0(stem, ", IRRIGATED - ACRES HARVESTED"))
}

nass_census_pull <- function(cfg, crop, series, key) {
  f <- data_path(cfg, "raw", "nass", sprintf("census_%s_%s_acres.json", crop, series))
  if (file.exists(f)) return(f)
  q <- list(key = key, source_desc = "CENSUS", agg_level_desc = "COUNTY", domain_desc = "TOTAL",
            short_desc = census_short_descs(crop)[[series]])
  n <- nass_count(q)
  if (n == 0 || n > 50000) stop("Census query for ", crop, " ", series, " returns ", n, " rows")
  q$format <- "JSON"
  req_cached(paste0(NASS_API, "/api_GET/"), q, f, redact = key)
}

# One row per county x year: value (NA when withheld) and status, as in nass_clean
nass_census_read <- function(f) {
  d <- data.table::as.data.table(jsonlite::fromJSON(f)$data)
  d <- d[, .(state_fips_code, county_code, year = as.integer(year), Value)]
  d <- nass_clean(d)
  d[, .(county_fips, year, value, status)]
}
