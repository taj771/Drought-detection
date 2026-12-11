# Step 5: do drought indices add anything once root-zone soil moisture is in the model?
#
# Soil moisture (04_panel/04e_soil_moisture.R, ERA5-Land, growing-season mean, m3/m3)
# enters as level and square next to the Schlenker-Roberts terms:
#   sr      degree days 10-29 and above 29 C, rain, rain^2
#   srsm    sr + soil moisture + soil moisture^2
# Specs: sr, srsm, each core index + sr, each core index + srsm.
# Samples: full (as 03 and 06) and rainfed10 (east of 100 W, early irrigated share < 10%,
# as 08). Per sample:
#   1. leave-one-year-out (F1, F3): skill; gain of srsm over sr; gain of index+srsm over
#      srsm with one-sided DM p and the Holm-adjusted count (also index+sr over sr, for
#      the side-by-side)
#   2. damage in 1988 and 2012, drought year held out (as 06), point estimates
# Caveat: ERA5-Land runs on the same ERA5 weather as the indices; soil moisture is a
# stronger version of the same water signal, not independent evidence.
# Out: derived/race/<crop>_soilm_{oos,damage}.csv
# Run: Rscript Codes/us_mock/05_horse_race/09_soilm.R [corn|soybeans]

source(here::here("Codes/us_mock/R/utils.R"))
source(here::here("Codes/us_mock/R/hr_engine.R"))
source(here::here("Codes/us_mock/R/hr_sample.R"))
source(here::here("Codes/us_mock/R/hr_damage.R"))

crop_name <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(crop_name)) crop_name <- "corn"
event_years <- c(1988L, 2012L)
fes <- c("F1", "F3")
cfg <- read_config()
out_dir <- data_path(cfg, "derived", "race")

look  <- read_pq(cfg, "derived", "panel_lookup.parquet")
panel <- add_weather_terms(read_pq(cfg, "derived", "panel_county.parquet"),
                           dd = read_pq(cfg, "derived", "degree_days_county.parquet"))
sm <- read_pq(cfg, "derived", "soilm_county.parquet")
panel <- merge(panel, sm[, .(county_fips, year, sm = sm__mean__area__gs)], by = c("county_fips", "year"), all.x = TRUE)
panel[, sm_sq := sm^2]
base <- race_specs(look)
idx <- setdiff(names(base), c("fe_only", "weather_pr_tmean", "weather_sr"))
sr <- base$weather_sr
srsm <- c(sr, "sm", "sm_sq")
s <- list(sr = sr, srsm = srsm)
for (k in idx) { s[[paste0(k, "+sr")]] <- c(k, sr); s[[paste0(k, "+srsm")]] <- c(k, srsm) }
specs <- spec_list(s)
idx_sr <- paste0(idx, "+sr"); idx_srsm <- paste0(idx, "+srsm")
cols <- unique(unlist(specs))

cw  <- read_pq(cfg, "derived", "geo_crosswalk.parquet")
irr <- merge(read_pq(cfg, "derived", "irrigation_county.parquet")[crop == crop_name], cw[, .(county_fips, east_100)],
             by = "county_fips", all.y = TRUE)
samples <- list(full = NULL, rainfed10 = irr[!is.na(share_early) & east_100 & share_early < 0.10, county_fips])

dm_p <- function(a, b, lag = 1) {
  u <- a - b; n <- length(u); e <- u - mean(u)
  v <- sum(e^2) / n
  for (l in seq_len(lag)) v <- v + 2 * (1 - l / (lag + 1)) * sum(e[-(1:l)] * e[1:(n - l)]) / n
  stats::pnorm(mean(u) / sqrt(v / n))
}
ref_of <- function(m) if (m %in% idx_sr) "sr" else if (m %in% idx_srsm) "srsm" else if (m == "srsm") "sr" else NA_character_

oos <- list(); dmg <- list()
for (smp in names(samples)) {
  d <- yield_sample(cfg, crop_name, panel, specs, counties = samples[[smp]])$data
  log_msg(smp, ": ", nrow(d), " county-years, ", data.table::uniqueN(d$county), " counties, ", data.table::uniqueN(d$state), " states")

  # 1. Out-of-sample prediction
  for (f in fes) {
    L <- cv_losses(d, specs, f, "loyo")
    r <- skill(L)
    r[, ref := vapply(spec, ref_of, "")]
    r[, `:=`(sample = smp, fe = f, n_rows = nrow(d),
             gain_vs_ref = vapply(seq_len(.N), function(i) if (is.na(ref[i])) NA_real_ else 1 - mse[i] / mse[spec == ref[i]], 0),
             dm_p = vapply(seq_len(.N), function(i) if (is.na(ref[i])) NA_real_ else dm_p(L[, spec[i]], L[, ref[i]]), 0))]
    oos[[paste(smp, f)]] <- r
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
    for (f in fes) {
      est <- damage_all(betas_all(d[year != ey], specs, f), specs, di$dx, sh)[-1]
      dmg[[paste(smp, ey, f)]] <- data.table::data.table(sample = smp, event_year = ey, fe = f, spec = names(est),
                                                         observed = obs, damage = est)
    }
  }
}
oos <- data.table::rbindlist(oos, fill = TRUE)
dmg <- data.table::rbindlist(dmg, fill = TRUE)

# Report
pct <- function(v) round(100 * v, 1)
holm_n <- function(p) sum(stats::p.adjust(p, "holm") < 0.05)
for (f in fes) for (smp in names(samples)) {
  x <- oos[sample == smp & fe == f]
  log_msg(f, " ", smp, ": skill sr ", round(x[spec == "sr", skill], 3), ", srsm ", round(x[spec == "srsm", skill], 3),
          " (gain ", round(x[spec == "srsm", gain_vs_ref], 4), ", DM p ", signif(x[spec == "srsm", dm_p], 2), ")")
  for (g in list(c("index+sr over sr", "idx_sr"), c("index+srsm over srsm", "idx_srsm"))) {
    xi <- x[spec %in% get(g[2])]
    log_msg("    ", g[1], ": best gain ", round(max(xi$gain_vs_ref), 4), ", median ", round(stats::median(xi$gain_vs_ref), 4),
            "; DM p<0.05 ", xi[dm_p < 0.05, .N], " of 36 (Holm ", holm_n(xi$dm_p), "); best ", xi[which.max(gain_vs_ref), spec])
  }
}
for (ey in event_years) for (f in fes) for (smp in names(samples)) {
  x <- dmg[sample == smp & event_year == ey & fe == f]
  log_msg(ey, " ", f, " ", smp, ": observed ", pct(x$observed[1]), "; sr ", pct(x[spec == "sr", damage]),
          "; srsm ", pct(x[spec == "srsm", damage]), "; index+sr ", pct(min(x[spec %in% idx_sr, damage])), " to ",
          pct(max(x[spec %in% idx_sr, damage])), "; index+srsm ", pct(min(x[spec %in% idx_srsm, damage])), " to ",
          pct(max(x[spec %in% idx_srsm, damage])))
}
oos[, crop := crop_name]; dmg[, crop := crop_name]
data.table::fwrite(oos, file.path(out_dir, paste0(crop_name, "_soilm_oos.csv")))
data.table::fwrite(dmg, file.path(out_dir, paste0(crop_name, "_soilm_damage.csv")))
log_msg("wrote ", out_dir, "/", crop_name, "_soilm_{oos,damage}.csv")
