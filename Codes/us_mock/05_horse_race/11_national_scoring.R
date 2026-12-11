# Step 5 mechanism M2: score the specs on the national total, where damage is measured
#
# 10_tail_share.R found that index+sr predictions differ by about 1% per county against
# a county prediction error of about 15%, so county-level cross-validation cannot tell
# the specs apart. Damage, however, is a national total, in which county noise cancels.
# Here each spec is scored on the same quantity: the national yield of the held-out year.
#
# Leave-one-year-out, F3 only (county + state trends; F1 year effects absorb the national
# level, so F1 cannot predict it). Samples full and rainfed10 (as 08/09). Specs fe_only,
# sr, each core index alone and each index + sr. Per held-out year t, over the counties
# in the test year, with production weights (mean acres x mean yield, as in 06):
#   national actual     Y_t = log( sum sh * exp(y) / sum sh )
#   national predicted  P_t = log( sum sh * exp(pred) / sum sh )
#   national error      e_t = Y_t - P_t      (log points; loss = e_t^2, one per year)
# Reports per sample:
#   national RMSE, gain over sr, one-sided DM p (Newey-West lag 1) with Holm count,
#   Model Confidence Set at 10% over sr and the index+sr specs (Tmax, B = 5000),
#   rank correlation between county-level and national gains over sr,
#   share of the national loss differential from the 5 largest years,
#   national disagreement across index+sr specs against the national error of sr.
# Out: derived/race/<crop>_national_{oos,years}.csv
# Run: Rscript Codes/us_mock/05_horse_race/11_national_scoring.R [corn|soybeans]

source(here::here("Codes/us_mock/R/utils.R"))
source(here::here("Codes/us_mock/R/hr_engine.R"))
source(here::here("Codes/us_mock/R/hr_sample.R"))
source(here::here("Codes/us_mock/R/hr_mcs.R"))

crop_name <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(crop_name)) crop_name <- "corn"
fe_tag <- "F3"
cfg <- read_config()
out_dir <- data_path(cfg, "derived", "race")

look  <- read_pq(cfg, "derived", "panel_lookup.parquet")
panel <- add_weather_terms(read_pq(cfg, "derived", "panel_county.parquet"),
                           dd = read_pq(cfg, "derived", "degree_days_county.parquet"))
base <- race_specs(look)
idx <- setdiff(names(base), c("fe_only", "weather_pr_tmean", "weather_sr"))
sr <- base$weather_sr
s <- list(sr = sr)
for (k in idx) { s[[k]] <- k; s[[paste0(k, "+sr")]] <- c(k, sr) }
specs <- spec_list(s)
idx_sr <- paste0(idx, "+sr")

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
top_share <- function(v, k = 5) { a <- abs(v); sum(sort(a, decreasing = TRUE)[seq_len(k)]) / sum(a) }

oos <- list(); yrs_out <- list()
for (smp in names(samples)) {
  d <- yield_sample(cfg, crop_name, panel, specs, counties = samples[[smp]])$data
  years <- sort(unique(d$year))
  sh <- d[, .(sh = w[1] * mean(exp(y))), by = county]
  log_msg(smp, ": ", nrow(d), " county-years, ", data.table::uniqueN(d$county), " counties, ", length(years), " years")

  rows <- data.table::rbindlist(lapply(years, function(ty) fold_losses(d, specs, fe_tag, ty, keep_rows = TRUE)$rows))
  rows <- merge(rows, d[, .(county, year, y)], by = c("county", "year"))
  rows <- merge(rows, sh, by = "county")
  rows[, pred := y - err]
  nat <- rows[, .(Y = log(sum(sh * exp(y)) / sum(sh)), P = log(sum(sh * exp(pred)) / sum(sh)),
                  county_mse = sum(w * err^2) / sum(w)), by = .(spec, year)]
  nat[, e := Y - P]
  E  <- as.matrix(data.table::dcast(nat, year ~ spec, value.var = "e")[, names(specs), with = FALSE])
  Lc <- as.matrix(data.table::dcast(nat, year ~ spec, value.var = "county_mse")[, names(specs), with = FALSE])
  rownames(E) <- rownames(Lc) <- years
  L <- E^2

  r <- data.table::data.table(spec = colnames(L), nat_mse = colMeans(L), county_mse = colMeans(Lc))
  r[, `:=`(nat_rmse_pct = 100 * sqrt(nat_mse),
           nat_gain_vs_sr = 1 - nat_mse / nat_mse[spec == "sr"],
           county_gain_vs_sr = 1 - county_mse / county_mse[spec == "sr"],
           dm_p = vapply(spec, function(m) if (!m %in% idx_sr) NA_real_ else dm_p(L[, m], L[, "sr"]), 0),
           top5_share = vapply(spec, function(m) if (!m %in% idx_sr) NA_real_ else top_share(L[, m] - L[, "sr"]), 0))]
  set <- mcs(L[, c("sr", idx_sr)], B = 5000)
  r <- merge(r, set[, .(spec, mcs_p)], by = "spec", all.x = TRUE)
  r[, `:=`(crop = crop_name, sample = smp, fe = fe_tag, holm_p = NA_real_)]
  r[spec %in% idx_sr, holm_p := stats::p.adjust(dm_p, "holm")]
  oos[[smp]] <- r

  # Per year: national error of sr, spread of the national prediction across index+sr specs
  yrs_out[[smp]] <- data.table::data.table(crop = crop_name, sample = smp, year = years, Y = nat[spec == "sr"][order(year), Y],
                                           e_fe_only = E[, "fe_only"], e_sr = E[, "sr"],
                                           e_idx_sr_min = apply(E[, idx_sr], 1, min), e_idx_sr_max = apply(E[, idx_sr], 1, max),
                                           spread_sd = apply(E[, idx_sr], 1, stats::sd))

  x <- r[spec %in% idx_sr]
  log_msg(sprintf("  national RMSE (pct): fe_only %.2f, sr %.2f, best index alone %.2f, best index+sr %.2f",
                  r[spec == "fe_only", nat_rmse_pct], r[spec == "sr", nat_rmse_pct], min(r[spec %in% idx, nat_rmse_pct]),
                  min(x$nat_rmse_pct)))
  log_msg(sprintf("  index+sr over sr, national: best gain %.3f, median %.3f; DM p<0.05 %d of %d (Holm %d)",
                  max(x$nat_gain_vs_sr), stats::median(x$nat_gain_vs_sr), x[dm_p < 0.05, .N], nrow(x), x[holm_p < 0.05, .N]))
  log_msg(sprintf("  same at county level: best gain %.3f, median %.3f; rank correlation county vs national %.2f",
                  max(x$county_gain_vs_sr), stats::median(x$county_gain_vs_sr),
                  stats::cor(x$county_gain_vs_sr, x$nat_gain_vs_sr, method = "spearman")))
  log_msg(sprintf("  MCS 10%%: %d of %d kept, sr %s; median top-5-year share of national loss differential %.2f",
                  r[!is.na(mcs_p) & mcs_p >= 0.10, .N], length(idx_sr) + 1,
                  if (r[spec == "sr", mcs_p] >= 0.10) "kept" else "dropped", stats::median(x$top5_share)))
  log_msg(sprintf("  national error sd of sr %.2f pct; mean spread across index+sr specs %.2f pct",
                  100 * stats::sd(E[, "sr"]), 100 * mean(yrs_out[[smp]]$spread_sd)))
  log_msg("  best 5 index+sr by national MSE:")
  print(x[order(nat_mse)][1:5, .(spec, nat_rmse_pct = round(nat_rmse_pct, 2), nat_gain = round(nat_gain_vs_sr, 3),
                                 county_gain = round(county_gain_vs_sr, 4), dm_p = signif(dm_p, 2), mcs_p = round(mcs_p, 2))])
  log_msg("  largest national misses of sr (pct) and the index+sr range:")
  z <- yrs_out[[smp]][order(-abs(e_sr))][1:6]
  print(z[, .(year, e_sr = round(100 * e_sr, 1), idx_min = round(100 * e_idx_sr_min, 1), idx_max = round(100 * e_idx_sr_max, 1))])
}
oos <- data.table::rbindlist(oos)
yrs_out <- data.table::rbindlist(yrs_out)
data.table::fwrite(oos, file.path(out_dir, paste0(crop_name, "_national_oos.csv")))
data.table::fwrite(yrs_out, file.path(out_dir, paste0(crop_name, "_national_years.csv")))
log_msg("wrote ", out_dir, "/", crop_name, "_national_{oos,years}.csv")
