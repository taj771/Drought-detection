# Step 5: implied drought-year damage with the drought year held out of the fit
#
# 04_damage_beyond_heat.R fits on every year, 2012 included, so the 2012 damage it
# implies is partly fitted to 2012 itself, and it only shows specs picked by an
# out-of-sample test. Here, for each major drought year (1988, 2002, 2012):
#   - every spec (sr, dd, and each core index added to sr) is fitted on all other years
#   - its implied damage for the held-out year is compared with the observed shortfall
#     (national yield against a linear trend fitted without that year)
#   - the in-sample damage (fit on all years) is kept alongside, to show how much of the
#     earlier 2012 result came from fitting 2012
# Damage as in 02_damage_rw.R / R/hr_damage.R. State bootstrap on the training years,
# the same states for every spec in a draw, so the shift from sr has its own interval.
# Out: derived/race/<crop>_damage_holdout.csv
# Run: Rscript Codes/us_mock/05_horse_race/06_damage_holdout.R [corn|soybeans] [B]

source(here::here("Codes/us_mock/R/utils.R"))
source(here::here("Codes/us_mock/R/hr_engine.R"))
source(here::here("Codes/us_mock/R/hr_sample.R"))
source(here::here("Codes/us_mock/R/hr_damage.R"))

a <- commandArgs(trailingOnly = TRUE)
crop_name <- if (length(a) >= 1) a[1] else "corn"
B <- if (length(a) >= 2) as.integer(a[2]) else 500L
event_years <- c(1988L, 2002L, 2012L)
cfg <- read_config()
out_dir <- data_path(cfg, "derived", "race")

look  <- read_pq(cfg, "derived", "panel_lookup.parquet")
panel <- add_weather_terms(read_pq(cfg, "derived", "panel_county.parquet"),
                           dd = read_pq(cfg, "derived", "degree_days_county.parquet"))
base <- race_specs(look)
idx <- setdiff(names(base), c("fe_only", "weather_pr_tmean", "weather_sr"))
sr <- base$weather_sr
s <- list(sr = sr, dd = c("gdd100", "edd100"))
for (k in idx) s[[paste0(k, "+sr")]] <- c(k, sr)
specs <- spec_list(s)
d <- yield_sample(cfg, crop_name, panel, base)$data      # same rows as 01 and 03
cols <- unique(unlist(specs))
cty <- d[, .(prod = w[1] * mean(exp(y))), by = county][, county_fips := sub("^c", "", county)]
nat <- d[, .(y = log(sum(w * exp(y)) / sum(w))), by = year]
log_msg(crop_name, ": ", nrow(d), " county-years, ", length(specs) - 1, " specs, B = ", B)

out <- list()
for (ey in event_years) {
  di <- damage_inputs(panel, cty$county_fips, cols, event_year = ey)
  sh <- cty[match(di$id, county_fips), prod]; sh <- sh / sum(sh)
  stopifnot(!anyNA(sh), !anyNA(di$dx))
  tr <- stats::lm(y ~ year, nat[year != ey])
  obs <- exp(nat[year == ey, y] - stats::predict(tr, nat[year == ey])) - 1
  train <- d[year != ey]
  for (f in c("F1", "F3")) {
    t0 <- Sys.time()
    ins <- damage_all(betas_all(d, specs, f), specs, di$dx, sh)[-1]
    est <- damage_all(betas_all(train, specs, f), specs, di$dx, sh)[-1]
    dr <- boot_damage(train, specs, f, di$dx, sh, B = B, workers = 16)[, -1, drop = FALSE]
    dsh <- dr - dr[, "sr"]
    out[[paste(ey, f)]] <- data.table::data.table(
      event_year = ey, fe = f, spec = names(est), observed = obs, damage_in_sample = ins,
      damage = est, lo = apply(dr, 2, stats::quantile, 0.025), hi = apply(dr, 2, stats::quantile, 0.975),
      shift = est - est[["sr"]], shift_lo = apply(dsh, 2, stats::quantile, 0.025),
      shift_hi = apply(dsh, 2, stats::quantile, 0.975), gap_closed = (est - est[["sr"]]) / (obs - est[["sr"]]),
      obs_in_ci = obs >= apply(dr, 2, stats::quantile, 0.025) & obs <= apply(dr, 2, stats::quantile, 0.975))
    log_msg(ey, " ", f, " done in ", format(round(Sys.time() - t0, 1)))
  }
}
out <- data.table::rbindlist(out)
out[, `:=`(index_col = sub("[+]sr$", "", spec), crop = crop_name)]
out <- merge(out, look[, .(index_col = spec, index, scale, form, thr)], by = "index_col", all.x = TRUE)
out[, name := ifelse(is.na(index), spec, paste0(index, "-", scale, " ", ifelse(is.na(thr), form, paste0(form, thr)), " +sr"))]

# Report: per year and fixed effects, the benchmark, the spread across index specs,
# the closest index spec, and how many shifts from sr have an interval excluding 0
pct <- function(v) round(100 * v, 1)
for (ey in event_years) for (f in c("F1", "F3")) {
  x <- out[event_year == ey & fe == f]; xi <- x[!is.na(index)]
  b <- xi[which.min(abs(damage - observed))]
  log_msg(ey, " ", f, ": observed ", pct(x$observed[1]), "%; sr ", pct(x[spec == "sr", damage]),
          "% [", pct(x[spec == "sr", lo]), ", ", pct(x[spec == "sr", hi]), "] (in sample ",
          pct(x[spec == "sr", damage_in_sample]), "%); index specs ", pct(min(xi$damage)), " to ",
          pct(max(xi$damage)), "%; closest ", b$name, " ", pct(b$damage), "% (gap closed ", round(b$gap_closed, 2),
          "); shift interval excludes 0 for ", xi[shift_lo > 0 | shift_hi < 0, .N], " of ", nrow(xi))
}
data.table::fwrite(out[order(event_year, fe, damage)], file.path(out_dir, paste0(crop_name, "_damage_holdout.csv")))
log_msg("wrote ", out_dir, "/", crop_name, "_damage_holdout.csv")
