# Step 5: implied 2012 damage per spec, state bootstrap, Romano-Wolf
#
# For one crop: full-sample betas under F1 and F3 (F3 = no year effects, the check on
# F1 extrapolating a within-year coefficient to a national event), implied damage of
# the 2012 drought for every spec, state-pairs bootstrap (B draws, same states for
# all specs), Romano-Wolf step-down on the F1 MCS set (the one pre-declared family).
# Benchmark: observed 2012 deviation of the sample's production-weighted yield from
# its 1981-2023 log-linear trend (2012 left out of the trend fit).
# Needs 01_yield_race.R output (<crop>_results.csv for the MCS set).
# Out: derived/race/<crop>_damage.csv, <crop>_damage_draws.rds
# Run: Rscript Codes/us_mock/05_horse_race/02_damage_rw.R [corn|soybeans] [B]

source(here::here("Codes/us_mock/R/utils.R"))
source(here::here("Codes/us_mock/R/hr_engine.R"))
source(here::here("Codes/us_mock/R/hr_sample.R"))
source(here::here("Codes/us_mock/R/hr_damage.R"))

a <- commandArgs(trailingOnly = TRUE)
crop_name <- if (length(a) >= 1) a[1] else "corn"
B <- if (length(a) >= 2) as.integer(a[2]) else 2000L
cfg <- read_config()
out_dir <- data_path(cfg, "derived", "race")

look  <- read_pq(cfg, "derived", "panel_lookup.parquet")
panel <- add_weather_terms(read_pq(cfg, "derived", "panel_county.parquet"),
                           dd = read_pq(cfg, "derived", "degree_days_county.parquet"))
specs <- race_specs(look)
d <- yield_sample(cfg, crop_name, panel, specs)$data
res <- data.table::fread(file.path(out_dir, paste0(crop_name, "_results.csv")))
cols <- unique(unlist(specs))

# Production shares and event inputs, same county order
cty <- d[, .(prod = w[1] * mean(exp(y))), by = county][, county_fips := sub("^c", "", county)]
di <- damage_inputs(panel, cty$county_fips, cols)
s <- cty[match(di$id, county_fips), prod]; s <- s / sum(s)
stopifnot(!anyNA(s), !anyNA(di$dx))

# Observed benchmark
nat <- d[, .(y = log(sum(w * exp(y)) / sum(w))), by = year]
tr <- stats::lm(y ~ year, nat[year != 2012])
obs <- exp(nat[year == 2012, y] - stats::predict(tr, nat[year == 2012])) - 1
log_msg(crop_name, ": observed 2012 deviation from trend (sample, fixed acre weights) = ", round(100 * obs, 1), "%")

# Estimates and bootstrap
out <- list(); draws <- list()
for (f in c("F1", "F3")) {
  t0 <- Sys.time()
  est <- damage_all(betas_all(d, specs, f), specs, di$dx, s)[-1]
  dr <- boot_damage(d, specs, f, di$dx, s, B = B, workers = 16)[, -1, drop = FALSE]
  draws[[f]] <- dr
  r <- data.table::data.table(spec = names(est), fe = f, damage = est, se = apply(dr, 2, stats::sd),
                              lo = apply(dr, 2, stats::quantile, 0.025), hi = apply(dr, 2, stats::quantile, 0.975))
  out[[f]] <- r
  log_msg(f, ": ", B, " state draws in ", format(round(Sys.time() - t0, 1)))
}
out <- data.table::rbindlist(out)

# Romano-Wolf on the F1 MCS set (family declared before looking at damages)
fam <- res[fe == "F1" & mcs_p >= 0.10 & spec != "fe_only", spec]
rw <- romano_wolf(out[fe == "F1"][match(fam, spec), stats::setNames(damage, spec)], draws$F1[, fam, drop = FALSE])
stopifnot(all(rw$p_rw >= rw$p_raw - 1e-12))
out <- merge(out, rw[, .(spec, fe = "F1", t, p_raw, p_rw, p_holm)], by = c("spec", "fe"), all.x = TRUE)
out <- merge(out, res[, .(spec, fe, skill, mcs_p, index, scale, form_thr)], by = c("spec", "fe"), all.x = TRUE)
out[, `:=`(crop = crop_name, observed_2012 = obs, in_mcs_f1 = spec %in% fam)]

# Report
lab <- function(x) ifelse(is.na(x$index) | !nzchar(x$index), x$spec, paste0(x$index, "-", x$scale, " ", x$form_thr))
pct <- function(v) round(100 * v, 1)
w1 <- data.table::dcast(out, spec ~ fe, value.var = "damage")
w1 <- merge(w1, out[fe == "F1", .(spec, index, scale, form_thr, in_mcs_f1, p_rw, skill)], by = "spec")
w1[, name := lab(w1)]
data.table::setorder(w1, F1)
log_msg("implied 2012 damage, % (F1 sorted; MCS = in F1 set at 10%; p_rw = Romano-Wolf on that set):")
print(w1[, .(name, F1 = pct(F1), F3 = pct(F3), mcs = ifelse(in_mcs_f1, "yes", ""), p_rw = signif(p_rw, 2),
             skill = round(skill, 3))], nrows = 50)
m <- w1[in_mcs_f1 == TRUE]
log_msg("MCS specs: F1 damage ", pct(min(m$F1)), "% to ", pct(max(m$F1)), "%, median ", pct(stats::median(m$F1)),
        "%; F3 ", pct(min(m$F3)), "% to ", pct(max(m$F3)), "%, median ", pct(stats::median(m$F3)), "%")
log_msg("all specs:  F1 ", pct(min(w1$F1)), "% to ", pct(max(w1$F1)), "%; F3 ", pct(min(w1$F3)), "% to ", pct(max(w1$F3)), "%")
log_msg("Romano-Wolf p < 0.05: ", rw[p_rw < 0.05, .N], " of ", nrow(rw), " MCS specs (Holm: ", rw[p_holm < 0.05, .N], ")")

data.table::fwrite(out[order(fe, damage)], file.path(out_dir, paste0(crop_name, "_damage.csv")))
saveRDS(list(draws = draws, s = s, county = di$id, observed = obs, family = fam), file.path(out_dir, paste0(crop_name, "_damage_draws.rds")))
log_msg("wrote ", out_dir, "/", crop_name, "_damage.csv and _damage_draws.rds")
