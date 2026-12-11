# Step 5: irrigation test 1 - irrigated vs non-irrigated yields in the same counties
#
# NASS publishes separate irrigated and non-irrigated yields for some counties (mostly
# Nebraska, Kansas, the Dakotas, Colorado; soybeans also Arkansas). Same county, same
# year, same weather: only access to water differs. If drought indices measure water
# shortage, they should matter for non-irrigated yields and much less for irrigated.
#
# Sample: counties with at least 20 usable years of BOTH series in 1981-2018 (NASS stops
# the split after 2018), and only county-years present in both series, so the two fits
# use identical weather rows. Weights: mean harvested acres of each series.
#
# Specs: sr (degree days + rain + rain^2), dd, each core index alone, each index + sr.
# 1. Prediction: leave-one-year-out (F1, F3) skill per series, gain of index+sr over sr,
#    one-sided Diebold-Mariano p (index+sr better than sr).
# 2. Coefficients: series stacked, every regressor interacted with the series, fixed
#    effects county x series and year x series (F1), errors clustered by county (only a
#    handful of states). Dry effect per series and the p-value of the difference, for
#    the index alone and for the index next to sr.
# 3. Damage, 1988 and 2012: each series fitted without the drought year (F1); implied
#    loss vs observed (sample yield against a linear trend fitted without that year).
#    Point estimates only: a state bootstrap with about five states is not usable.
# Out: derived/race/<crop>_irrigation_{oos,coef,damage}.csv
# Run: Rscript Codes/us_mock/05_horse_race/07_irrigation.R [corn|soybeans]

source(here::here("Codes/us_mock/R/utils.R"))
source(here::here("Codes/us_mock/R/hr_engine.R"))
source(here::here("Codes/us_mock/R/hr_sample.R"))
source(here::here("Codes/us_mock/R/hr_damage.R"))

crop_name <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(crop_name)) crop_name <- "corn"
years <- c(1981L, 2018L)
min_years <- 20L
series_set <- c("irrigated", "nonirrigated")
event_years <- c(1988L, 2012L)
fes <- c("F1", "F3")
cfg <- read_config()
out_dir <- data_path(cfg, "derived", "race")

look  <- read_pq(cfg, "derived", "panel_lookup.parquet")
panel <- add_weather_terms(read_pq(cfg, "derived", "panel_county.parquet"),
                           dd = read_pq(cfg, "derived", "degree_days_county.parquet"))
base <- race_specs(look)
idx <- setdiff(names(base), c("fe_only", "weather_pr_tmean", "weather_sr"))
sr <- base$weather_sr
s <- list(sr = sr, dd = c("gdd100", "edd100"))
for (k in idx) { s[[k]] <- k; s[[paste0(k, "+sr")]] <- c(k, sr) }
specs <- spec_list(s)

# Paired counties, then county-years present in both series
y <- read_pq(cfg, "derived", "outcome_yield.parquet")
y <- y[crop == crop_name & series %in% series_set & year >= years[1] & year <= years[2] &
       (in_panel) & !ct_flag & !range_flag & !is.na(log_yield)]
nb <- y[, .N, by = .(county_fips, series)][N >= min_years, .N, by = county_fips][N == 2, county_fips]
ds <- lapply(stats::setNames(series_set, series_set), function(sn)
  yield_sample(cfg, crop_name, panel, specs, years = years, series_name = sn,
               min_years = min_years, counties = nb)$data)
key <- function(x) paste(x$county, x$year)
common <- intersect(key(ds$irrigated), key(ds$nonirrigated))
ds <- lapply(ds, function(x) x[key(x) %in% common])
stopifnot(nrow(ds$irrigated) == nrow(ds$nonirrigated))
log_msg(crop_name, ": ", length(nb), " paired counties, ", length(common), " county-years per series; states ",
        paste(ds$irrigated[, .N, by = state][order(-N), paste0(sub("^s", "", state), ":", N)], collapse = " "))
log_msg("mean log yield gap (irrigated - non-irrigated): ",
        round(mean(ds$irrigated$y) - mean(ds$nonirrigated$y), 3))

dm_p <- function(a, b, lag = 1) {
  u <- a - b; n <- length(u); e <- u - mean(u)
  v <- sum(e^2) / n
  for (l in seq_len(lag)) v <- v + 2 * (1 - l / (lag + 1)) * sum(e[-(1:l)] * e[1:(n - l)]) / n
  stats::pnorm(mean(u) / sqrt(v / n))
}

# 1. Out-of-sample prediction per series
oos <- list()
for (sn in series_set) for (f in fes) {
  t0 <- Sys.time()
  L <- cv_losses(ds[[sn]], specs, f, "loyo")
  r <- skill(L)
  r[, `:=`(series = sn, fe = f, gain_vs_sr = 1 - mse / mse[spec == "sr"],
           dm_p = vapply(spec, function(m) if (!grepl("[+]sr$", m)) NA_real_ else dm_p(L[, m], L[, "sr"]), 0))]
  oos[[paste(sn, f)]] <- r
  log_msg(sn, " ", f, " done in ", format(round(Sys.time() - t0, 1)))
}
oos <- data.table::rbindlist(oos)

# 2. Stacked coefficients: does the dry effect differ between the series?
st <- data.table::rbindlist(lapply(series_set, function(sn) ds[[sn]][, series := sn]))
st[, `:=`(cs = interaction(county, series, drop = TRUE), ys = interaction(year_f, series, drop = TRUE))]
cols <- unique(unlist(specs))
for (cc in cols) for (sn in series_set)
  data.table::set(st, j = paste0(cc, "__", sn), value = st[[cc]] * (st$series == sn))
coef_one <- function(k, with_sr) {
  xs <- c(k, if (with_sr) sr)
  rhs <- as.vector(outer(xs, series_set, paste, sep = "__"))
  m <- fixest::feols(stats::as.formula(paste("y ~", paste(rhs, collapse = " + "), "| cs + ys")),
                     st, weights = ~w, cluster = ~county, notes = FALSE)
  b <- stats::coef(m); V <- stats::vcov(m)
  ki <- paste0(k, "__irrigated"); kn <- paste0(k, "__nonirrigated")
  g <- look[spec == k, sign_dry]
  diff_se <- sqrt(V[ki, ki] + V[kn, kn] - 2 * V[ki, kn])
  data.table::data.table(index_col = k, with = if (with_sr) "sr" else "alone",
                         dry_irr = g * b[[ki]], p_irr = fixest::coeftable(m)[ki, 4],
                         dry_non = g * b[[kn]], p_non = fixest::coeftable(m)[kn, 4],
                         p_diff = 2 * stats::pnorm(-abs((b[[kn]] - b[[ki]]) / diff_se)))
}
co <- data.table::rbindlist(c(lapply(idx, coef_one, with_sr = FALSE), lapply(idx, coef_one, with_sr = TRUE)))
co <- merge(co, look[, .(index_col = spec, index, scale, form, thr)], by = "index_col")
co[, crop := crop_name]

# 3. Damage in 1988 and 2012 per series, drought year held out (point estimates)
dmg <- list()
for (sn in series_set) {
  d <- ds[[sn]]
  cty <- d[, .(prod = w[1] * mean(exp(y))), by = county][, county_fips := sub("^c", "", county)]
  nat <- d[, .(y = log(sum(w * exp(y)) / sum(w))), by = year]
  for (ey in event_years) {
    di <- damage_inputs(panel, cty$county_fips, cols, event_year = ey)
    sh <- cty[match(di$id, county_fips), prod]; sh <- sh / sum(sh)
    tr <- stats::lm(y ~ year, nat[year != ey])
    obs <- exp(nat[year == ey, y] - stats::predict(tr, nat[year == ey])) - 1
    for (f in fes) {
      est <- damage_all(betas_all(d[year != ey], specs, f), specs, di$dx, sh)[-1]
      dmg[[paste(sn, ey, f)]] <- data.table::data.table(series = sn, event_year = ey, fe = f, spec = names(est),
                                                        observed = obs, damage = est)
    }
  }
}
dmg <- data.table::rbindlist(dmg)

# Report
pct <- function(v) round(100 * v, 1)
idx_sr <- paste0(idx, "+sr")
for (f in fes) {
  x <- oos[fe == f]
  log_msg(f, " skill (sr | best index alone | best index+sr gain over sr, DM p<0.05 count of 36):")
  for (sn in series_set) {
    xs <- x[series == sn]
    log_msg("  ", sn, ": sr ", round(xs[spec == "sr", skill], 3), " | index alone ", round(max(xs[spec %in% idx, skill]), 3),
            " | gain ", round(max(xs[spec %in% idx_sr, gain_vs_sr]), 4), ", DM ", xs[spec %in% idx_sr & dm_p < 0.05, .N])
  }
}
for (w in c("alone", "sr")) {
  x <- co[with == w]
  log_msg("dry effect, index ", w, ": median non-irrigated ", signif(stats::median(x$dry_non), 2),
          " vs irrigated ", signif(stats::median(x$dry_irr), 2), "; non larger for ", x[dry_non > dry_irr, .N],
          " of 36; difference p<0.05 for ", x[p_diff < 0.05, .N], "; non p<0.05 for ", x[p_non < 0.05, .N],
          ", irrigated p<0.05 for ", x[p_irr < 0.05, .N])
}
for (sn in series_set) for (ey in event_years) for (f in fes) {
  x <- dmg[series == sn & event_year == ey & fe == f]; xi <- x[spec %in% idx_sr]
  log_msg(sn, " ", ey, " ", f, ": observed ", pct(x$observed[1]), "%; sr ", pct(x[spec == "sr", damage]),
          "%; index+sr ", pct(min(xi$damage)), " to ", pct(max(xi$damage)), "%; index alone ",
          pct(min(x[spec %in% idx, damage])), " to ", pct(max(x[spec %in% idx, damage])), "%")
}
oos[, crop := crop_name]; dmg[, crop := crop_name]
data.table::fwrite(oos, file.path(out_dir, paste0(crop_name, "_irrigation_oos.csv")))
data.table::fwrite(co, file.path(out_dir, paste0(crop_name, "_irrigation_coef.csv")))
data.table::fwrite(dmg, file.path(out_dir, paste0(crop_name, "_irrigation_damage.csv")))
log_msg("wrote ", out_dir, "/", crop_name, "_irrigation_{oos,coef,damage}.csv")
