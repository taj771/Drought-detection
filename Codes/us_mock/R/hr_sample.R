# Step 5 samples: outcome + regressors on one common set of rows

# Spec definitions from the panel lookup: one entry per core index column, plus the
# rainfall-temperature competitor (rain, rain^2, temperature, temperature^2), plus
# the USDM columns if usdm = TRUE. Names are the spec labels used in all outputs.
race_specs <- function(look, usdm = FALSE, season_tag = "gs", dd = TRUE) {
  ix <- look[stage == "core" & source == "index" & season == season_tag, spec]
  s <- stats::setNames(as.list(ix), ix)
  s[["weather_pr_tmean"]] <- c("pr100", "pr100_sq", "tmean", "tmean_sq")
  if (dd) s[["weather_sr"]] <- c("gdd100", "edd100", "pr100", "pr100_sq")   # Schlenker-Roberts
  if (usdm) {
    for (u in look[stage == "core" & source == "usdm" & season == season_tag, spec]) s[[u]] <- u
  }
  spec_list(s)
}

# Derived weather columns used by the competitors (rain in 100 mm so squares stay small;
# degree days in 100s, from derived/degree_days_county.parquet when dd is given)
add_weather_terms <- function(p, season = "gs", dd = NULL) {
  if (!is.null(dd)) {
    p <- merge(p, dd, by = c("county_fips", "year"), all.x = TRUE)
    p[, `:=`(gdd100 = get(paste0("gdd__sum__daily__", season)) / 100,
             edd100 = get(paste0("edd__sum__daily__", season)) / 100)]
  }
  p[, pr100 := get(paste0("pr__total__area__", season)) / 100]
  p[, tmean := get(paste0("tmean__mean__area__", season))]
  p[, `:=`(pr100_sq = pr100^2, tmean_sq = tmean^2)]
  p[]
}

# Yield sample: one crop, one NASS series (default all-practice), 48 states less
# Connecticut, outliers out, counties with at least min_years usable years (optionally
# only the given counties); weight = mean harvested acres
yield_sample <- function(cfg, crop_name, panel, specs, years = cfg$windows$yields,
                         series_name = "total", min_years = cfg$nass$min_years, counties = NULL) {
  y <- read_pq(cfg, "derived", "outcome_yield.parquet")
  y <- y[crop == crop_name & series == series_name & year >= years[1] & year <= years[2]]
  if (!is.null(counties)) y <- y[county_fips %in% counties]
  log_n <- list(all = y[, .(rows = .N, counties = data.table::uniqueN(county_fips))])
  y <- y[(in_panel) & !ct_flag & !range_flag & !is.na(log_yield)]
  log_n$usable <- y[, .(rows = .N, counties = data.table::uniqueN(county_fips))]
  cols <- unique(unlist(specs))
  d <- merge(y[, .(county = county_fips, state = state_fips, year, y = log_yield, area_harv_ac)],
             panel[, c("county_fips", "year", cols), with = FALSE],
             by.x = c("county", "year"), by.y = c("county_fips", "year"))
  d <- d[stats::complete.cases(d)]
  log_n$with_regressors <- d[, .(rows = .N, counties = data.table::uniqueN(county))]
  d[, n_years := .N, by = county]
  d <- d[n_years >= min_years]
  log_n$min_years <- d[, .(rows = .N, counties = data.table::uniqueN(county))]
  d[, w := mean(area_harv_ac), by = county]
  d[, w := w / mean(w)]
  d[, c("n_years", "area_harv_ac") := NULL]
  list(data = prep_engine_data(d), attrition = data.table::rbindlist(log_n, idcol = "rule"))
}
