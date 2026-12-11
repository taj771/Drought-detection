# Step 5: irrigation tests 2 and 3 - the comparison on mainly rainfed counties
#
# Irrigated counties damp the drought signal and mix two kinds of farming. Counties are
# classed by their early irrigated share (01_outcomes/01e_irrigation_census.R: 1997-2002
# Census mean, crop-specific where published, else county-wide). Samples:
#   full        every county (as 03 and 06)
#   east        east of 100 W only
#   rainfed10   east of 100 W and early share < 10%           (main)
#   rainfed5    east of 100 W and early share < 5%            (robustness)
#   rainfed20   east of 100 W and early share < 20%           (robustness)
#   irrigated20 early share >= 20%, any longitude             (contrast)
# Counties with no known share are left out of the share-based samples.
# Per sample, specs sr, dd, each core index alone and each index + sr:
#   1. leave-one-year-out (F1, F3): skill, gain of index+sr over sr, one-sided DM p and
#      the Holm-adjusted count
#   2. damage in 1988 and 2012, drought year held out, F1 and F3 (as 06); state bootstrap
#      with B draws for rainfed10 only, point estimates for the other samples
# Out: derived/race/<crop>_rainfed_{oos,damage}.csv
# Run: Rscript Codes/us_mock/05_horse_race/08_rainfed.R [corn|soybeans] [B=500]

source(here::here("Codes/us_mock/R/utils.R"))
source(here::here("Codes/us_mock/R/hr_engine.R"))
source(here::here("Codes/us_mock/R/hr_sample.R"))
source(here::here("Codes/us_mock/R/hr_damage.R"))

a <- commandArgs(trailingOnly = TRUE)
crop_name <- if (length(a) >= 1) a[1] else "corn"
B <- if (length(a) >= 2) as.integer(a[2]) else 500L
event_years <- c(1988L, 2012L)
fes <- c("F1", "F3")
boot_sample <- "rainfed10"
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
idx_sr <- paste0(idx, "+sr")
cols <- unique(unlist(specs))

cw  <- read_pq(cfg, "derived", "geo_crosswalk.parquet")
irr <- merge(read_pq(cfg, "derived", "irrigation_county.parquet")[crop == crop_name], cw[, .(county_fips, east_100)],
             by = "county_fips", all.y = TRUE)
known <- !is.na(irr$share_early)
samples <- list(
  full        = NULL,
  east        = irr[(east_100), county_fips],
  rainfed10   = irr[known & east_100 & share_early < 0.10, county_fips],
  rainfed5    = irr[known & east_100 & share_early < 0.05, county_fips],
  rainfed20   = irr[known & east_100 & share_early < 0.20, county_fips],
  irrigated20 = irr[known & share_early >= 0.20, county_fips])

dm_p <- function(a, b, lag = 1) {
  u <- a - b; n <- length(u); e <- u - mean(u)
  v <- sum(e^2) / n
  for (l in seq_len(lag)) v <- v + 2 * (1 - l / (lag + 1)) * sum(e[-(1:l)] * e[1:(n - l)]) / n
  stats::pnorm(mean(u) / sqrt(v / n))
}

oos <- list(); dmg <- list()
for (sm in names(samples)) {
  d <- yield_sample(cfg, crop_name, panel, specs, counties = samples[[sm]])$data
  log_msg(sm, ": ", nrow(d), " county-years, ", data.table::uniqueN(d$county), " counties, ", data.table::uniqueN(d$state), " states")

  # 1. Out-of-sample prediction
  for (f in fes) {
    L <- cv_losses(d, specs, f, "loyo")
    r <- skill(L)
    r[, `:=`(sample = sm, fe = f, n_rows = nrow(d), n_counties = data.table::uniqueN(d$county),
             gain_vs_sr = 1 - mse / mse[spec == "sr"],
             dm_p = vapply(spec, function(m) if (!m %in% idx_sr) NA_real_ else dm_p(L[, m], L[, "sr"]), 0))]
    oos[[paste(sm, f)]] <- r
  }

  # 2. Damage in 1988 and 2012, drought year held out
  cty <- d[, .(prod = w[1] * mean(exp(y))), by = county][, county_fips := sub("^c", "", county)]
  nat <- d[, .(y = log(sum(w * exp(y)) / sum(w))), by = year]
  for (ey in event_years) {
    di <- damage_inputs(panel, cty$county_fips, cols, event_year = ey)
    sh <- cty[match(di$id, county_fips), prod]; sh <- sh / sum(sh)
    stopifnot(!anyNA(sh), !anyNA(di$dx))
    tr <- stats::lm(y ~ year, nat[year != ey])
    obs <- exp(nat[year == ey, y] - stats::predict(tr, nat[year == ey])) - 1
    train <- d[year != ey]
    for (f in fes) {
      est <- damage_all(betas_all(train, specs, f), specs, di$dx, sh)[-1]
      r <- data.table::data.table(sample = sm, event_year = ey, fe = f, spec = names(est), observed = obs, damage = est,
                                  shift = est - est[["sr"]])
      if (sm == boot_sample) {
        t0 <- Sys.time()
        dr <- boot_damage(train, specs, f, di$dx, sh, B = B, workers = 16)[, -1, drop = FALSE]
        dsh <- dr - dr[, "sr"]
        q <- function(m, p) apply(m, 2, stats::quantile, p)
        r[, `:=`(lo = q(dr, 0.025), hi = q(dr, 0.975), shift_lo = q(dsh, 0.025), shift_hi = q(dsh, 0.975))]
        log_msg("  bootstrap ", ey, " ", f, " in ", format(round(Sys.time() - t0, 1)))
      }
      dmg[[paste(sm, ey, f)]] <- r
    }
  }
}
oos <- data.table::rbindlist(oos, fill = TRUE)
dmg <- data.table::rbindlist(dmg, fill = TRUE)

# Report
pct <- function(v) round(100 * v, 1)
for (f in fes) {
  log_msg(f, ": sample | sr skill | best index alone skill | best index+sr gain over sr | DM p<0.05 (Holm) of 36")
  for (sm in names(samples)) {
    x <- oos[sample == sm & fe == f]
    log_msg(sprintf("  %-11s | %.3f | %.3f | %.4f | %d (%d)", sm, x[spec == "sr", skill], max(x[spec %in% idx, skill]),
                    max(x[spec %in% idx_sr, gain_vs_sr]), x[spec %in% idx_sr & dm_p < 0.05, .N],
                    sum(stats::p.adjust(x[spec %in% idx_sr, dm_p], "holm") < 0.05)))
  }
}
for (ey in event_years) for (f in fes) {
  log_msg(ey, " ", f, ": sample | observed | sr | index+sr range | index alone range")
  for (sm in names(samples)) {
    x <- dmg[sample == sm & event_year == ey & fe == f]
    extra <- if (sm == boot_sample) paste0("; sr CI [", pct(x[spec == "sr", lo]), ", ", pct(x[spec == "sr", hi]),
                                           "]; shift CI excludes 0 for ", x[spec %in% idx_sr & (shift_lo > 0 | shift_hi < 0), .N], " of 36") else ""
    log_msg(sprintf("  %-11s | %5.1f | %5.1f | %5.1f to %5.1f | %5.1f to %5.1f", sm, pct(x$observed[1]), pct(x[spec == "sr", damage]),
                    pct(min(x[spec %in% idx_sr, damage])), pct(max(x[spec %in% idx_sr, damage])),
                    pct(min(x[spec %in% idx, damage])), pct(max(x[spec %in% idx, damage]))), extra)
  }
}
oos[, crop := crop_name]; dmg[, crop := crop_name]
data.table::fwrite(oos, file.path(out_dir, paste0(crop_name, "_rainfed_oos.csv")))
data.table::fwrite(dmg, file.path(out_dir, paste0(crop_name, "_rainfed_damage.csv")))
log_msg("wrote ", out_dir, "/", crop_name, "_rainfed_{oos,damage}.csv")
