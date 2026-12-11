# Step 5: does the shape of a drought event matter for yield, beyond its total deficit?
#
# Question: at the same severity (total deficit), do a mild long spell and a sharp short
# spell cost the same? E.g. 4 months at -0.5 and 2 months at -1.0 both have severity 2.
# Events and their season attributes come from 04d_events.R (county index, dominant event
# overlapping April-September, full duration).
#
# For each index (start level thr), on the yield sample of 01_yield_race.R, every model
# includes degree days + rain (sr) and county + year effects:
#   1. Damage grid (full sample, F1, state-clustered): dummies for duration bin x intensity
#      bin, no event = reference. Effects in % of yield.
#   2. Nested test, in sample: severity = duration x intensity, so
#        y ~ f(severity) + duration + intensity + sr
#      nests "severity only". Wald test of duration = intensity = 0 (state-clustered).
#      f(severity) three ways: linear; event dummy + cubic; event dummy + severity steps.
#      Duration and severity are highly correlated, so a linear f would let curvature in
#      severity show up as a duration effect; the flexible forms guard against that.
#   3. Out of sample (leave one year out, F1 F2 F3): sr; severity; flexible severity (event
#      dummy + cubic) with and without duration + intensity; duration + intensity;
#      duration x intensity (with both main effects); grid; grid + timing (months of
#      lead, July-August flag); and the continuous deficit form (cens 0) for comparison.
#      Skill against no-drought, gain over sr, Diebold-Mariano against severity only, MCS.
# Out: derived/race/<crop>_event_shape_{grid,oos,nested}_<thr>_<mode>_s<scales>.csv (e.g. corn_event_shape_grid_m0.5_season_s3.csv)
# Run: Rscript Codes/us_mock/05_horse_race/05_event_shape.R [corn|soybeans] [thr] [index_cols comma-separated] [full|season]
# season: duration, intensity and severity of the in-season part of the event only

source(here::here("Codes/us_mock/R/utils.R"))
source(here::here("Codes/us_mock/R/hr_engine.R"))
source(here::here("Codes/us_mock/R/hr_mcs.R"))
source(here::here("Codes/us_mock/R/hr_sample.R"))

a <- commandArgs(trailingOnly = TRUE)
crop_name <- if (length(a) >= 1) a[1] else "corn"
start_thr <- if (length(a) >= 2) as.numeric(a[2]) else -0.5
ks <- if (length(a) >= 3) strsplit(a[3], ",")[[1]] else c("spi_3", "spei_t_3", "spei_p_3")
mode <- if (length(a) >= 4) a[4] else "full"   # full: whole event; season: its April-September part only
stopifnot(mode %in% c("full", "season"))
cfg <- read_config()
out_dir <- data_path(cfg, "derived", "race")
tag <- sprintf("%s_%s_s%s", sub("-", "m", start_thr), mode,   # file tag: start level, event mode, scales
               paste(sort(unique(as.integer(sub(".*_", "", ks)))), collapse = "-"))

look  <- read_pq(cfg, "derived", "panel_lookup.parquet")
panel <- add_weather_terms(read_pq(cfg, "derived", "panel_county.parquet"),
                           dd = read_pq(cfg, "derived", "degree_days_county.parquet"))
base <- race_specs(look)
sr <- base$weather_sr
d0 <- yield_sample(cfg, crop_name, panel, base)$data       # same rows as 01
d0[, county_fips := sub("^c", "", as.character(county))]
se <- read_pq(cfg, "derived", "events_season_county.parquet")[abs(thr - start_thr) < 1e-9 & index_col %in% ks]
log_msg(crop_name, ": ", nrow(d0), " county-years; start level ", start_thr, "; events: ", mode, "; indices ", paste(ks, collapse = ", "))

dur_bins <- c(0, 1, 2, 3, 6, Inf); dur_lab <- c("1", "2", "3", "4-6", "7+")
int_bins <- c(0, 1, 1.5, Inf);     int_lab <- c("<1", "1-1.5", "1.5+")
sev_bins <- c(0, 1, 2, 3, 4, 6, 8, Inf)                     # severity steps for the "bins" null (first bin = reference)
dm_p <- function(a, b, lag = 1) {                        # H1: a has lower loss than b
  u <- a - b; n <- length(u); e <- u - mean(u)
  v <- sum(e^2) / n
  for (l in seq_len(lag)) v <- v + 2 * (1 - l / (lag + 1)) * sum(e[-(1:l)] * e[1:(n - l)]) / n
  stats::pnorm(mean(u) / sqrt(v / n))
}
clus <- function(fml, d) fixest::feols(stats::as.formula(fml), d, weights = ~w, cluster = ~state, notes = FALSE)

grid_out <- list(); oos_out <- list(); nest_out <- list()
for (k in ks) {
  e <- if (mode == "full") se[index_col == k, .(county_fips, year, has_event, dur, intensity, severity, lead, midsummer)] else
    se[index_col == k, .(county_fips, year, has_event, dur = in_season_is, intensity = is_int, severity = is_sev,
                         lead = 0L, midsummer = is_mid)]
  d <- merge(d0, e, by = c("county_fips", "year"), all.x = TRUE)
  stopifnot("county-year without event attributes" = !anyNA(d$has_event))
  d[, `:=`(ev_any = as.numeric(has_event), ev_sev = severity, ev_sev2 = (severity / 5)^2, ev_sev3 = (severity / 5)^3,
           ev_dur = dur, ev_int = intensity, ev_dxi = dur * intensity, ev_lead = lead, ev_mid = midsummer)]
  d[, cell := ifelse(has_event == 1, paste0("d", as.character(cut(dur, dur_bins, dur_lab)), "_i",
                                            as.character(cut(intensity, int_bins, int_lab, right = FALSE))), "none")]
  cells <- sort(setdiff(unique(d$cell), "none"))
  gcols <- make.names(paste0("g_", cells))
  for (j in seq_along(cells)) data.table::set(d, j = gcols[j], value = as.numeric(d$cell == cells[j]))
  cens <- look[stage == "core" & form == "cens" & paste0(index, "_", scale) == k, spec]
  stopifnot(length(cens) == 1)

  # 1. Damage grid
  m <- clus(paste("y ~", paste(c(gcols, sr), collapse = " + "), "| county + year_f"), d)
  ct <- fixest::coeftable(m)[gcols, , drop = FALSE]
  g <- data.table::data.table(index_col = k, cell = cells, n = as.integer(table(d$cell)[cells]),
                              mean_sev = d[, .(s = mean(severity)), by = cell][match(cells, cell), s],
                              effect_pct = 100 * (exp(ct[, 1]) - 1), se_pct = 100 * ct[, 2], p = ct[, 4])
  g[, c("dur_bin", "int_bin") := data.table::tstrsplit(sub("^d", "", cell), "_i")]
  grid_out[[k]] <- g

  # 2. Nested test: does shape matter at fixed severity?
  #    linear: severity enters linearly, no event dummy (first version; kept for comparison)
  #    poly:   event dummy + cubic in severity, so curvature in severity cannot pose as shape
  #    bins:   event dummy + severity-bin dummies (step function, no functional form)
  sb <- paste0("sb_", seq_along(sev_bins[-1]))
  for (j in seq_along(sb)) data.table::set(d, j = sb[j], value = as.numeric(d$has_event == 1 & d$severity > sev_bins[j] & d$severity <= sev_bins[j + 1]))
  sb <- sb[vapply(sb, function(s) sum(d[[s]]) > 0, logical(1))]
  nulls <- list(linear = "ev_sev", poly = c("ev_any", "ev_sev", "ev_sev2", "ev_sev3"), bins = c("ev_any", sb[-1]))
  for (nm in names(nulls)) {
    rhs <- paste(c(nulls[[nm]], sr), collapse = " + ")
    m0 <- clus(paste("y ~", rhs, "| county + year_f"), d)
    m1 <- clus(paste("y ~ ev_dur + ev_int +", rhs, "| county + year_f"), d)
    c1 <- fixest::coeftable(m1)
    wt <- fixest::wald(m1, keep = "^ev_dur$|^ev_int$", print = FALSE)
    # the example: 4 months at -0.5 minus 2 months at -1.0 (same severity 2), shape terms only
    a <- c(ev_dur = 2, ev_int = -0.5)
    ex <- sum(a * c1[names(a), 1])
    ex_se <- sqrt(drop(t(a) %*% stats::vcov(m1)[names(a), names(a)] %*% a))   # state-clustered
    nest_out[[paste(k, nm)]] <- data.table::data.table(index_col = k, null = nm, dur_pct = 100 * c1["ev_dur", 1],
      dur_p = c1["ev_dur", 4], int_pct = 100 * c1["ev_int", 1], int_p = c1["ev_int", 4], wald_p = wt$p,
      example_long_minus_sharp_pct = 100 * ex, example_lo95 = 100 * (ex - 1.96 * ex_se),
      example_hi95 = 100 * (ex + 1.96 * ex_se), example_p = 2 * stats::pnorm(-abs(ex / ex_se)),
      r2_gain = fixest::r2(m1, "wr2") - fixest::r2(m0, "wr2"))
  }
  x <- data.table::rbindlist(nest_out[paste(k, names(nulls))])
  log_msg(k, " shape at fixed severity (duration % per month [p]; intensity % per unit [p]; Wald p):")
  print(x[, .(null, duration = sprintf("%+.2f [%.2g]", dur_pct, dur_p), intensity = sprintf("%+.2f [%.2g]", int_pct, int_p),
              wald_p = signif(wald_p, 2), `4x0.5 minus 2x1.0` = sprintf("%+.1f [%+.1f, %+.1f] p=%.2g", example_long_minus_sharp_pct,
                                                            example_lo95, example_hi95, example_p))])
  wt <- list(p = x[null == "poly", wald_p])

  # 3. Out of sample
  specs <- spec_list(list(sr = sr, severity = c("ev_sev", sr),
                          sev_flex = c(nulls$poly, sr), sev_flex_shape = c(nulls$poly, "ev_dur", "ev_int", sr),
                          dur_int = c("ev_dur", "ev_int", sr),
                          dur_x_int = c("ev_dur", "ev_int", "ev_dxi", sr), grid = c(gcols, sr),
                          grid_timing = c(gcols, if (mode == "full") "ev_lead", "ev_mid", sr), cens0 = c(cens, sr)))
  for (f in names(FE_FORMULAS)) {
    L <- cv_losses(d, specs, f, "loyo")
    r <- merge(skill(L), mcs(L, B = 5000)[, .(spec, mcs_p)], by = "spec")
    r[, `:=`(index_col = k, fe = f, gain_vs_sr = 1 - mse / mse[spec == "sr"],
             dm_vs_severity = vapply(spec, function(s) if (s %in% c("severity", "fe_only")) NA_real_ else dm_p(L[, s], L[, "severity"]), 0),
             dm_shape_vs_flex_2s = vapply(spec, function(s) if (s != "sev_flex_shape") NA_real_ else {
               p <- dm_p(L[, s], L[, "sev_flex"]); 2 * min(p, 1 - p) }, 0),
             wald_shape_p = wt$p)]
    oos_out[[paste(k, f)]] <- r
  }
}
grid_out <- data.table::rbindlist(grid_out); oos_out <- data.table::rbindlist(oos_out)
grid_out[, `:=`(crop = crop_name, thr = start_thr)]; oos_out[, `:=`(crop = crop_name, thr = start_thr)]

# Report
for (k in ks) {
  log_msg(k, " damage grid, % yield effect vs no event (n county-years) [mean severity]:")
  g <- grid_out[index_col == k]
  g[, txt := sprintf("%6.1f%s (%d) [%.1f]", effect_pct, ifelse(p < 0.01, "**", ifelse(p < 0.05, "* ", "  ")), n, mean_sev)]
  print(data.table::dcast(g, factor(dur_bin, dur_lab) ~ factor(int_bin, int_lab), value.var = "txt", fill = ""))
}
log_msg("out of sample (gain over sr; DM p vs severity-only; MCS p):")
oos_out[, txt := sprintf("%+.4f / %s / %.2f", gain_vs_sr, ifelse(is.na(dm_vs_severity), "  -  ", sprintf("%.3f", dm_vs_severity)), mcs_p)]
print(data.table::dcast(oos_out[spec != "fe_only"], index_col + fe ~ factor(spec, names(specs)[-1]), value.var = "txt"))

data.table::fwrite(grid_out[, setdiff(names(grid_out), "txt"), with = FALSE], file.path(out_dir, sprintf("%s_event_shape_grid_%s.csv", crop_name, tag)))
data.table::fwrite(oos_out[, !"txt"], file.path(out_dir, sprintf("%s_event_shape_oos_%s.csv", crop_name, tag)))
nest_out <- data.table::rbindlist(nest_out)[, `:=`(crop = crop_name, thr = start_thr, mode = mode)]
data.table::fwrite(nest_out, file.path(out_dir, sprintf("%s_event_shape_nested_%s.csv", crop_name, tag)))
log_msg("shape vs flexible severity out of sample (two-sided DM p, sev_flex_shape vs sev_flex):")
print(data.table::dcast(oos_out[spec == "sev_flex_shape"], index_col ~ fe, value.var = "dm_shape_vs_flex_2s"))
log_msg("wrote ", out_dir, "/", crop_name, "_event_shape_{grid,oos}_", tag, ".csv")
