# Step 5: does a drought index add information once heat is in the model?
#
# Specs (all on the yield sample of 01_yield_race.R):
#   sr          degree days 10-29 C + degree days > 29 C + rain + rain^2 (Schlenker-Roberts)
#   dd          degree days only
#   <idx>+sr    each core index added to sr          (on top of rain)
#   <idx>+dd    each core index with degree days     (index in place of rain)
# Leave-one-year-out under F1, F2, F3. For each spec: skill against the no-drought model,
# gain over sr (1 - MSE / MSE_sr), a Diebold-Mariano test of the yearly loss difference
# against sr (one-sided: spec better; 43 yearly differences, Newey-West lag 1), and the
# Model Confidence Set. Full-sample F1 coefficient of the index in <idx>+sr, state-clustered.
# Out: derived/race/<crop>_beyond_heat.csv
# Run: Rscript Codes/us_mock/05_horse_race/03_index_beyond_heat.R [corn|soybeans]

source(here::here("Codes/us_mock/R/utils.R"))
source(here::here("Codes/us_mock/R/hr_engine.R"))
source(here::here("Codes/us_mock/R/hr_mcs.R"))
source(here::here("Codes/us_mock/R/hr_sample.R"))

crop_name <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(crop_name)) crop_name <- "corn"
cfg <- read_config()
out_dir <- data_path(cfg, "derived", "race")

look  <- read_pq(cfg, "derived", "panel_lookup.parquet")
panel <- add_weather_terms(read_pq(cfg, "derived", "panel_county.parquet"),
                           dd = read_pq(cfg, "derived", "degree_days_county.parquet"))
base <- race_specs(look)
idx <- setdiff(names(base), c("fe_only", "weather_pr_tmean", "weather_sr"))
sr <- base$weather_sr; ddc <- c("gdd100", "edd100")
s <- list(sr = sr, dd = ddc)
for (k in idx) { s[[paste0(k, "+sr")]] <- c(k, sr); s[[paste0(k, "+dd")]] <- c(k, ddc) }
specs <- spec_list(s)
d <- yield_sample(cfg, crop_name, panel, base)$data      # same rows as 01
log_msg(crop_name, ": ", nrow(d), " county-years, ", length(specs) - 1, " specs")

# Diebold-Mariano on yearly losses: H1 spec has lower loss than sr
dm_p <- function(a, b, lag = 1) {
  u <- a - b; n <- length(u); e <- u - mean(u)
  v <- sum(e^2) / n
  for (l in seq_len(lag)) v <- v + 2 * (1 - l / (lag + 1)) * sum(e[-(1:l)] * e[1:(n - l)]) / n
  stats::pnorm(mean(u) / sqrt(v / n))
}

res <- list()
for (f in names(FE_FORMULAS)) {
  t0 <- Sys.time()
  L <- cv_losses(d, specs, f, "loyo")
  r <- merge(skill(L), mcs(L, B = 5000)[, .(spec, mcs_p)], by = "spec")
  r[, `:=`(fe = f, gain_vs_sr = 1 - mse / mse[spec == "sr"],
           dm_p = vapply(spec, function(m) if (m %in% c("sr", "fe_only")) NA_real_ else dm_p(L[, m], L[, "sr"]), 0))]
  res[[f]] <- r
  log_msg(f, " done in ", format(round(Sys.time() - t0, 1)), "; MCS at 10%: ", r[mcs_p >= 0.10, .N], " specs")
}
res <- data.table::rbindlist(res)

# Full-sample index coefficient in <idx>+sr (F1, state-clustered)
co <- data.table::rbindlist(lapply(idx, function(k) {
  m <- fixest::feols(stats::as.formula(paste("y ~", paste(c(k, sr), collapse = " + "), "| county + year_f")),
                     d, weights = ~w, cluster = ~state, notes = FALSE)
  ct <- fixest::coeftable(m)
  data.table::data.table(spec = paste0(k, "+sr"), dry_effect = ct[k, 1] * look[spec == k, sign_dry], p_coef = ct[k, 4])
}))
res <- merge(res, co, by = "spec", all.x = TRUE)
res[, `:=`(index_col = sub("[+](sr|dd)$", "", spec), with = ifelse(grepl("[+]", spec), sub(".*[+]", "", spec), NA_character_))]
res <- merge(res, look[, .(index_col = spec, index, scale, form, thr)], by = "index_col", all.x = TRUE)
res[, crop := crop_name]

# Report
nm <- function(x) ifelse(is.na(x$index), x$spec, paste0(x$index, "-", x$scale, " ", ifelse(is.na(x$thr), x$form, paste0(x$form, x$thr)), " +", x$with))
for (f in names(FE_FORMULAS)) {
  x <- res[fe == f]
  log_msg(f, ": sr skill ", round(x[spec == "sr", skill], 3), "; dd-only ", round(x[spec == "dd", skill], 3),
          ". Index + sr: gain over sr > 0 for ", x[with == "sr" & gain_vs_sr > 0, .N], " of 36, DM p < 0.05 for ",
          x[with == "sr" & dm_p < 0.05, .N], " (Holm: ", sum(stats::p.adjust(x[with == "sr", dm_p], "holm") < 0.05), ")",
          ". Index + dd beats sr for ", x[with == "dd" & gain_vs_sr > 0, .N], " of 36. MCS: ",
          paste(x[mcs_p >= 0.10][order(mse), nm(.SD)][1:min(6, x[mcs_p >= 0.10, .N])], collapse = "; "),
          if (x[mcs_p >= 0.10, .N] > 6) paste0(" ... (", x[mcs_p >= 0.10, .N], ")") else "")
  print(x[with == "sr"][order(-gain_vs_sr)][1:8, .(name = nm(.SD), gain_vs_sr = round(gain_vs_sr, 4), dm_p = signif(dm_p, 2),
                                                  mcs_p = round(mcs_p, 3), dry_effect = signif(dry_effect, 2), p_coef = signif(p_coef, 2))])
}
data.table::fwrite(res[order(fe, mse)], file.path(out_dir, paste0(crop_name, "_beyond_heat.csv")))
log_msg("wrote ", out_dir, "/", crop_name, "_beyond_heat.csv")
