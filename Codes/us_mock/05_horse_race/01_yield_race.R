# Step 5, first real run: crop yields, core horse race
#
# Sample: one crop (default corn), 1981-2023, counties with >= 30 usable years,
#   weighted by mean harvested acres (time-fixed). All specs on the same rows.
# Specs: 36 core indices (growing season, cell-first, area weights), the rainfall-
#   temperature competitor (rain, rain^2, temperature, temperature^2), no-drought model.
# For F1, F2, F3: leave-one-year-out losses, skill, Model Confidence Set (10%).
# Full-sample F1 coefficients with state-clustered SEs for every spec.
# Placebo: next year's value of the best index (should have no skill).
# Out: derived/race/<crop>_losses.rds, <crop>_results.csv, <crop>_attrition.csv
# Run: Rscript Codes/us_mock/05_horse_race/01_yield_race.R [corn|soybeans]

source(here::here("Codes/us_mock/R/utils.R"))
source(here::here("Codes/us_mock/R/hr_engine.R"))
source(here::here("Codes/us_mock/R/hr_mcs.R"))
source(here::here("Codes/us_mock/R/hr_sample.R"))
source(here::here("Codes/us_mock/R/panel_functions.R"))

crop_name <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(crop_name)) crop_name <- "corn"
cfg <- read_config()
out_dir <- data_path(cfg, "derived", "race")
dir.create(out_dir, showWarnings = FALSE)

# 1. Sample
look  <- read_pq(cfg, "derived", "panel_lookup.parquet")
panel <- add_weather_terms(read_pq(cfg, "derived", "panel_county.parquet"),
                           dd = read_pq(cfg, "derived", "degree_days_county.parquet"))
specs <- race_specs(look)
smp <- yield_sample(cfg, crop_name, panel, specs)
d <- smp$data
log_msg(crop_name, ": ", nrow(d), " county-years, ", data.table::uniqueN(d$county), " counties, ",
        length(specs) - 1, " specs + no-drought model")
print(smp$attrition)

# 2. Out-of-sample race, three fixed-effect versions
res <- list(); losses <- list()
for (f in names(FE_FORMULAS)) {
  t0 <- Sys.time()
  L <- cv_losses(d, specs, f, "loyo")
  losses[[f]] <- L
  sk <- skill(L)
  mc <- mcs(L, B = 5000)
  r <- merge(sk, mc[, .(spec, mcs_p)], by = "spec")
  r[, `:=`(fe = f, rank = rank(mse, ties.method = "first"))]
  res[[f]] <- r
  log_msg(f, " done in ", format(round(Sys.time() - t0, 1)), "; MCS at 10%: ", r[mcs_p >= 0.10, .N], " specs")
}
res <- data.table::rbindlist(res)

# 3. Full-sample F1 coefficients, state-clustered (one feols per spec)
dir_of <- stats::setNames(look$sign_dry, look$spec)
coefs <- data.table::rbindlist(lapply(names(specs)[-1], function(s) {
  cm <- specs[[s]]
  m <- fixest::feols(stats::as.formula(paste("y ~", paste(cm, collapse = " + "), "| county + year_f")),
                     d, weights = ~w, cluster = ~state, notes = FALSE)
  ct <- fixest::coeftable(m)
  data.table::data.table(spec = s, term = rownames(ct), beta = ct[, 1], se = ct[, 2], p = ct[, 4])
}))
coefs[, dry_effect := beta * ifelse(spec %in% names(dir_of), dir_of[spec], NA)]   # < 0 = drought lowers yield

# 4. Labels and report
lab <- look[, .(spec, index, scale, form, thr)]
tab <- merge(res, lab, by = "spec", all.x = TRUE)
tab <- merge(tab, coefs[!grepl("^weather_", spec), .(spec, beta, se, p, dry_effect)], by = "spec", all.x = TRUE)
tab[, form_thr := ifelse(is.na(thr), form, paste0(form, thr))]
show <- function(f, n = 12) {
  x <- tab[fe == f][order(rank)]
  x[, .(rank, spec = ifelse(is.na(index), spec, paste0(index, "-", scale, " ", form_thr)),
        skill = round(skill, 3), mcs_p = round(mcs_p, 3), dry_effect = signif(dry_effect, 2), p = signif(p, 2))][1:n]
}
for (f in names(FE_FORMULAS)) { log_msg(f, " top 12 (skill = 1 - MSE / MSE no-drought):"); print(show(f)) }

# 5. Sanity checks (plan section 8; degree days not built yet, so check 1 uses rain-temperature)
f1 <- tab[fe == "F1"]
core <- f1[!spec %in% c("fe_only", "weather_pr_tmean", "weather_sr")]
best <- core[which.min(mse), spec]
log_msg("check 1  rain-temperature competitor skill F1 = ", round(f1[spec == "weather_pr_tmean", skill], 3),
        " (want clearly > 0)")
log_msg("check 1b Schlenker-Roberts (degree days + rain) skill F1 = ", round(f1[spec == "weather_sr", skill], 3),
        " (want > 0 and edd100 < 0)")
print(coefs[grepl("^weather_", spec), .(spec, term, beta = signif(beta, 3), se = signif(se, 2), p = signif(p, 2))])
log_msg("check 2  best index ", best, ": dry effect ", signif(core[spec == best, dry_effect], 3),
        ", state-clustered p = ", signif(core[spec == best, p], 2), " (want < 0, p < 0.05)")
log_msg("check 2b indices with drought lowering yield (dry effect < 0): ", core[dry_effect < 0, .N], " of ", nrow(core))
log_msg("check 3  core indices with skill > 0 under F1: ", core[skill > 0, .N], " of ", nrow(core), " (want >= half)")
# placebo: next year's value of the best index
lead <- panel[, .(county = paste0("c", county_fips), year = year - 1L, lead = get(best))]
dl <- merge(d, lead, by = c("county", "year"))
dl <- dl[county %in% dl[, .N, by = county][N >= cfg$nass$min_years, county]]
Lp <- cv_losses(dl, spec_list(list(best = best, lead = "lead")), "F1", "loyo")
log_msg("check 5  placebo: skill of next year's ", best, " = ", round(skill(Lp)[spec == "lead", skill], 4),
        " (same rows: this year's = ", round(skill(Lp)[spec == "best", skill], 3), "; want lead near 0)")

# 6. Save
saveRDS(list(losses = losses, specs = specs, attrition = smp$attrition), file.path(out_dir, paste0(crop_name, "_losses.rds")))
data.table::fwrite(tab[order(fe, rank)], file.path(out_dir, paste0(crop_name, "_results.csv")))
data.table::fwrite(smp$attrition, file.path(out_dir, paste0(crop_name, "_attrition.csv")))
log_msg("wrote ", out_dir, "/", crop_name, "_{losses.rds,results.csv,attrition.csv}")
