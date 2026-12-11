# US Drought Monitor county statistics (weekly maps, from 2000)
# API: https://usdmdataservices.unl.edu/api (no key)
# statisticsType=1 returns cumulative percent area: D1 = share of the county in D1
# or worse. "None" = 100 - D0.

USDM_API <- "https://usdmdataservices.unl.edu/api/CountyStatistics/GetDroughtSeverityStatisticsByAreaPercent"

# One state and block of years (cached csv)
usdm_get <- function(cfg, state, years) {
  f <- data_path(cfg, "raw", "usdm", sprintf("usdm_%s_%d_%d.csv", state, years[1], years[2]))
  req_cached(USDM_API,
             list(aoi = state, startdate = sprintf("1/1/%d", years[1]),
                  enddate = sprintf("12/31/%d", years[2]), statisticsType = 1),
             f, accept = "text/csv", timeout_s = 60,
             check = function(b) if (!startsWith(b, "MapDate")) substr(b, 1, 200) else NULL)
}

# Year blocks of `size` years covering the window
year_blocks <- function(years, size = 4) {
  starts <- seq(years[1], years[2], by = size)
  lapply(starts, function(s) c(s, min(s + size - 1, years[2])))
}

# Read the cached files; one row per county x map week
usdm_read <- function(files) {
  dt <- data.table::rbindlist(lapply(files, data.table::fread,
                                     colClasses = list(character = c("MapDate", "FIPS"))))
  dt <- unique(dt, by = c("FIPS", "MapDate"))   # blocks overlap by one week at the edges
  dt[, map_date := as.Date(MapDate, "%Y%m%d")]
  dt[, `:=`(county_fips = FIPS, year = as.integer(format(map_date, "%Y")),
            month = as.integer(format(map_date, "%m")))]
  data.table::setnames(dt, c("D0", "D1", "D2", "D3", "D4"), c("d0p", "d1p", "d2p", "d3p", "d4p"))
  dt[, .(county_fips, county_name = County, map_date, year, month, none = None,
         d0p, d1p, d2p, d3p, d4p)]
}

# Stop if the file is not cumulative or out of range. A handful of county-weeks in
# the service have classes out of order (for example D2 above D0); those are
# dropped and listed, but more than max_bad_share of them stops the run.
usdm_check_weekly <- function(dt, max_bad_share = 1e-4) {
  tol <- 0.05
  stopifnot(
    "USDM values outside 0-100" = dt[, all(c(d0p, d1p, d2p, d3p, d4p) >= -tol &
                                         c(d0p, d1p, d2p, d3p, d4p) <= 100 + tol)],
    "USDM not cumulative (None + D0 should be 100)" = dt[, all(abs(none + d0p - 100) < 0.1)]
  )
  ordered <- dt[, d0p >= d1p - tol & d1p >= d2p - tol & d2p >= d3p - tol & d3p >= d4p - tol]
  if (any(!ordered)) {
    log_msg(sum(!ordered), " county-weeks with classes out of order (D0 >= D1 >= ... >= D4), dropped:")
    print(dt[!ordered])
    if (mean(!ordered) > max_bad_share) stop("too many USDM county-weeks with classes out of order")
  }
  dt[ordered]
}

# Annual summaries per county for each window of months
#   dN_mean:   mean percent area in DN or worse
#   dsci_mean: drought severity and coverage index, d0p + ... + d4p (0-500)
#   wk_d1, wk_d2: weeks with more than half the county in D1 (D2) or worse
#   d2_max:    largest weekly percent area in D2 or worse
usdm_annualise <- function(dt, windows) {
  out <- lapply(names(windows), function(w) {
    s <- dt[month %in% windows[[w]], .(
      d0_mean = mean(d0p), d1_mean = mean(d1p), d2_mean = mean(d2p),
      d3_mean = mean(d3p), d4_mean = mean(d4p),
      dsci_mean = mean(d0p + d1p + d2p + d3p + d4p),
      wk_d1 = sum(d1p > 50), wk_d2 = sum(d2p > 50),
      d2_max = max(d2p), n_weeks = .N), by = .(county_fips, year)]
    data.table::setnames(s, setdiff(names(s), c("county_fips", "year")),
                         paste0(setdiff(names(s), c("county_fips", "year")), "_", w))
    s
  })
  Reduce(function(a, b) merge(a, b, by = c("county_fips", "year"), all = TRUE), out)
}

# Same columns on BEA units, weighted by land area
usdm_to_units <- function(ann, cw) {
  d <- merge(ann, cw[, .(county_fips, unit_fips, land_km2)], by = "county_fips")
  vars <- setdiff(names(ann), c("county_fips", "year"))
  d[, lapply(.SD, stats::weighted.mean, w = land_km2), by = .(unit_fips, year), .SDcols = vars]
}
