# Step 5: implied 2012 damage when a 3-month dry-spell index is added to degree days + rain
#
# Specs: sr (degree days 10-29 C, degree days > 29 C, rain, rain^2), dd, and every
# <index>+sr spec with a one-sided Diebold-Mariano p < 0.05 against sr under F1
# (from 03_index_beyond_heat.R). Damage under F1 and F3 as in 02_damage_rw.R; state
# bootstrap with the same states for every spec, so the shift from sr
# (damage_spec - damage_sr) gets its own interval.
# Out: derived/race/<crop>_damage_beyond_heat.csv
# Run: Rscript Codes/us_mock/05_horse_race/04_damage_beyond_heat.R [corn|soybeans] [B]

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
base <- race_specs(look)
bh <- data.table::fread(file.path(out_dir, paste0(crop_name, "_beyond_heat.csv")))
pick <- bh[fe == "F1" & with == "sr" & dm_p < 0.05][order(dm_p), index_col]
if (!length(pick)) pick <- bh[fe == "F1" & with == "sr"][order(-gain_vs_sr), index_col][1:3]
sr <- base$weather_sr
specs <- spec_list(c(list(sr = sr, dd = c("gdd100", "edd100")),
                     stats::setNames(lapply(pick, function(k) c(k, sr)), paste0(pick, "+sr"))))
d <- yield_sample(cfg, crop_name, panel, base)$data
cols <- unique(unlist(specs))

cty <- d[, .(prod = w[1] * mean(exp(y))), by = county][, county_fips := sub("^c", "", county)]
di <- damage_inputs(panel, cty$county_fips, cols)
s <- cty[match(di$id, county_fips), prod]; s <- s / sum(s)
stopifnot(!anyNA(s), !anyNA(di$dx))
nat <- d[, .(y = log(sum(w * exp(y)) / sum(w))), by = year]
tr <- stats::lm(y ~ year, nat[year != 2012])
obs <- exp(nat[year == 2012, y] - stats::predict(tr, nat[year == 2012])) - 1
log_msg(crop_name, ": ", length(pick), " index specs; observed 2012 = ", round(100 * obs, 1), "%")

out <- list()
for (f in c("F1", "F3")) {
  est <- damage_all(betas_all(d, specs, f), specs, di$dx, s)[-1]
  dr <- boot_damage(d, specs, f, di$dx, s, B = B, workers = 16)[, -1, drop = FALSE]
  sh <- dr - dr[, "sr"]
  out[[f]] <- data.table::data.table(
    spec = names(est), fe = f, damage = est, lo = apply(dr, 2, stats::quantile, 0.025),
    hi = apply(dr, 2, stats::quantile, 0.975), shift = est - est[["sr"]],
    shift_lo = apply(sh, 2, stats::quantile, 0.025), shift_hi = apply(sh, 2, stats::quantile, 0.975),
    gap_closed = (est - est[["sr"]]) / (obs - est[["sr"]]))
}
out <- data.table::rbindlist(out)
out[, `:=`(index_col = sub("[+]sr$", "", spec), crop = crop_name, observed_2012 = obs)]
out <- merge(out, look[, .(index_col = spec, index, scale, form, thr)], by = "index_col", all.x = TRUE)
pct <- function(v) round(100 * v, 1)
out[, name := ifelse(is.na(index), spec, paste0(index, "-", scale, " ", ifelse(is.na(thr), form, paste0(form, thr)), " +sr"))]
for (f in c("F1", "F3")) {
  log_msg(f, " (observed ", pct(obs), "%):")
  print(out[fe == f][order(damage), .(name, damage = pct(damage), ci = paste0("[", pct(lo), ", ", pct(hi), "]"),
                                      shift = pct(shift), shift_ci = paste0("[", pct(shift_lo), ", ", pct(shift_hi), "]"),
                                      gap_closed = round(gap_closed, 2))])
}
data.table::fwrite(out[order(fe, damage)], file.path(out_dir, paste0(crop_name, "_damage_beyond_heat.csv")))
log_msg("wrote ", out_dir, "/", crop_name, "_damage_beyond_heat.csv")
