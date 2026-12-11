# Step 5 mechanism M1: where do the drought-index specs disagree?
#
# With heat + rain (sr) in the model, every index + sr spec is tied with sr out of
# sample, yet the specs give different 1988/2012 losses. Hypothesis: the specs differ
# only in a few severe years, which an average over all years barely sees.
#
# Leave-one-year-out (F1, F3), samples full and rainfed10 (as 08/09), specs sr and each
# core index + sr. Per held-out year t:
#   loss differential   d_t = MSE_t(index+sr) - MSE_t(sr)          (per index spec)
#   disagreement vs sr  a_t = weighted mean over counties of (pred index+sr - pred sr)^2
#   spread over indices s_t = weighted mean over counties of the variance of the
#                              predictions across the 36 index+sr specs
# Summaries (benchmark if every year counted the same: 5 / number of years):
#   top5_abs_d   share of sum |d_t| from the 5 years with the largest |d_t| (median over specs)
#   top5_a       share of sum a_t from the 5 largest a_t (median over specs)
#   top5_s       share of sum s_t from the 5 largest s_t
#   severe5_*    the same shares from the 5 years most severe by weather alone, chosen
#                before looking at yields: national acre-weighted z(EDD) - z(rain)
#   ratio_s      mean s_t in the 5 severe years / mean s_t in the other years
# Out: derived/race/<crop>_tail_share.csv (summary), <crop>_tail_share_years.csv (per year)
# Run: Rscript Codes/us_mock/05_horse_race/10_tail_share.R [corn|soybeans]

source(here::here("Codes/us_mock/R/utils.R"))
source(here::here("Codes/us_mock/R/hr_engine.R"))
source(here::here("Codes/us_mock/R/hr_sample.R"))

crop_name <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(crop_name)) crop_name <- "corn"
fes <- c("F1", "F3")
k_top <- 5L
cfg <- read_config()
out_dir <- data_path(cfg, "derived", "race")

look  <- read_pq(cfg, "derived", "panel_lookup.parquet")
panel <- add_weather_terms(read_pq(cfg, "derived", "panel_county.parquet"),
                           dd = read_pq(cfg, "derived", "degree_days_county.parquet"))
base <- race_specs(look)
idx <- setdiff(names(base), c("fe_only", "weather_pr_tmean", "weather_sr"))
sr <- base$weather_sr
s <- list(sr = sr)
for (k in idx) s[[paste0(k, "+sr")]] <- c(k, sr)
specs <- spec_list(s)
idx_sr <- paste0(idx, "+sr")

cw  <- read_pq(cfg, "derived", "geo_crosswalk.parquet")
irr <- merge(read_pq(cfg, "derived", "irrigation_county.parquet")[crop == crop_name], cw[, .(county_fips, east_100)],
             by = "county_fips", all.y = TRUE)
samples <- list(full = NULL, rainfed10 = irr[!is.na(share_early) & east_100 & share_early < 0.10, county_fips])

top_share <- function(v, k) { a <- abs(v); sum(sort(a, decreasing = TRUE)[seq_len(k)]) / sum(a) }
set_share <- function(v, yrs, all_yrs) sum(abs(v[all_yrs %in% yrs])) / sum(abs(v))

summ <- list(); per_year <- list()
for (smp in names(samples)) {
  d <- yield_sample(cfg, crop_name, panel, specs, counties = samples[[smp]])$data
  years <- sort(unique(d$year))
  log_msg(smp, ": ", nrow(d), " county-years, ", data.table::uniqueN(d$county), " counties, ", length(years), " years")

  # Severe years by weather alone (no yields): national acre-weighted EDD and rain
  wx <- d[, .(edd = sum(w * edd100) / sum(w), pr = sum(w * pr100) / sum(w)), by = year]
  wx[, severity := as.numeric(scale(edd)) - as.numeric(scale(pr))]
  severe <- wx[order(-severity)][seq_len(k_top), year]
  log_msg("  severe years by weather: ", paste(sort(severe), collapse = ", "))

  for (f in fes) {
    t0 <- Sys.time()
    rows <- data.table::rbindlist(lapply(years, function(ty)
      fold_losses(d, specs, f, ty, keep_rows = TRUE)$rows[spec != "fe_only"]))
    E <- data.table::dcast(rows, year + county + w ~ spec, value.var = "err")
    eS <- E[["sr"]]
    EI <- as.matrix(E[, idx_sr, with = FALSE])
    # errors e = y - pred, so pred_index - pred_sr = e_sr - e_index
    dis <- (eS - EI)^2
    spread <- apply(EI, 1, stats::var)
    yr <- E$year; wv <- E$w
    wmean <- function(v) { r <- tapply(v * wv, yr, sum) / tapply(wv, yr, sum); stats::setNames(as.vector(r), names(r)) }
    mse_sr <- wmean(eS^2)
    mse_ix <- apply(EI^2, 2, wmean)
    a_t <- apply(dis, 2, wmean)
    s_t <- wmean(spread)
    yy <- as.integer(names(s_t))
    d_t <- mse_ix - mse_sr                       # years x specs

    gain <- 1 - colSums(mse_ix) / sum(mse_sr)
    summ[[paste(smp, f)]] <- data.table::data.table(
      crop = crop_name, sample = smp, fe = f, n_years = length(yy), benchmark = k_top / length(yy),
      median_gain = stats::median(gain),
      top5_abs_d = stats::median(apply(d_t, 2, top_share, k = k_top)),
      top5_a = stats::median(apply(a_t, 2, top_share, k = k_top)),
      top5_s = top_share(s_t, k_top),
      severe5_abs_d = stats::median(apply(d_t, 2, set_share, yrs = severe, all_yrs = yy)),
      severe5_a = stats::median(apply(a_t, 2, set_share, yrs = severe, all_yrs = yy)),
      severe5_s = set_share(s_t, severe, yy),
      ratio_s = mean(s_t[yy %in% severe]) / mean(s_t[!yy %in% severe]),
      top_years_s = paste(sort(yy[order(-s_t)][seq_len(k_top)]), collapse = " "),
      severe_years = paste(sort(severe), collapse = " "))
    per_year[[paste(smp, f)]] <- data.table::data.table(
      crop = crop_name, sample = smp, fe = f, year = yy, severe = yy %in% severe,
      severity = wx[match(yy, year), severity], mse_sr = mse_sr,
      median_abs_d = apply(abs(d_t), 1, stats::median), median_a = apply(a_t, 1, stats::median), spread = s_t)
    log_msg("  ", f, " done in ", format(round(Sys.time() - t0, 1)))
  }
}
summ <- data.table::rbindlist(summ)
per_year <- data.table::rbindlist(per_year)

pct <- function(v) round(100 * v, 1)
log_msg("Share of disagreement from 5 years (uniform benchmark ", pct(summ$benchmark[1]), "%):")
print(summ[, .(sample, fe, gain = pct(median_gain), top5_abs_d = pct(top5_abs_d), top5_a = pct(top5_a), top5_s = pct(top5_s),
               severe5_abs_d = pct(severe5_abs_d), severe5_a = pct(severe5_a), severe5_s = pct(severe5_s),
               ratio_s = round(ratio_s, 1), top_years_s, severe_years)])
data.table::fwrite(summ, file.path(out_dir, paste0(crop_name, "_tail_share.csv")))
data.table::fwrite(per_year, file.path(out_dir, paste0(crop_name, "_tail_share_years.csv")))
log_msg("wrote ", out_dir, "/", crop_name, "_tail_share{,_years}.csv")
