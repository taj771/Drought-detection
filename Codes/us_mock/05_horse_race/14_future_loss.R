# Step 5 future F3: projected yield change under CMIP6 climate, and how much of its
# spread comes from the drought index choice versus the climate model
#
# Every spec (sr, each of the 36 core indices added to sr, and each index alone) is
# fitted on 1981-2023
# (all years, F1 and F3). Its projected change for one GCM x scenario x period is
#   change_m = sum_i s_i * mean_t [ exp( beta_m' (x_fut[i,t] - x_obs[i,t]) ) ] - 1
# x_obs = observed weather of county i in year t; x_fut = the same year with that GCM's
# monthly change factors applied (04f_future_panel.R; a zero change reproduces x_obs
# exactly). Fixed effects cancel, so the change is pure weather. s_i = county share of
# mean production in the yield sample. Squared rain is squared before differencing.
#
# Spread: per FE x scenario x period, the 36 index specs x 8 GCMs form a full table, so
# the sum of squares splits exactly into index choice, GCM and their interaction; the
# index choice splits further into family, window and form (3 x 3 x 4 grid).
# Sampling: state bootstrap of the betas (same states for every spec in a draw); the
# change factors are held fixed. spec_share as in 13_damage_band.R.
# Support: share of county-years whose future extreme degree days exceed the county's
# observed 1981-2023 maximum (the fitted edd effect is linear, so beyond that it
# extrapolates).
# Re-standardised variant (step F4, third argument restd): the same fits, projected with
# the index columns of panel_restd_<scenario>_<period> (each index refitted on the changed
# climate, 04f restd); rain and degree days are the same as the frozen panels.
# Out: derived/race/<crop>_future_loss<_restd>.csv, <crop>_future_split<_restd>.csv,
#      <crop>_future_edd<_restd>.csv
# Run: Rscript Codes/us_mock/05_horse_race/14_future_loss.R [corn|soybeans] [B] [restd]

source(here::here("Codes/us_mock/R/utils.R"))
source(here::here("Codes/us_mock/R/hr_engine.R"))
source(here::here("Codes/us_mock/R/hr_sample.R"))
source(here::here("Codes/us_mock/R/hr_damage.R"))

a <- commandArgs(trailingOnly = TRUE)
crop_name <- if (length(a) >= 1) a[1] else "corn"
B <- if (length(a) >= 2) as.integer(a[2]) else 500L
restd <- identical(a[3], "restd")
sfx <- if (restd) "_restd" else ""
cfg <- read_config()
out_dir <- data_path(cfg, "derived", "race")
fut_dir <- data_path(cfg, "derived", "future")
scenarios <- c("ssp2_4_5", "ssp5_8_5"); periods <- c("mid", "end")

look  <- read_pq(cfg, "derived", "panel_lookup.parquet")
dd_obs <- read_pq(cfg, "derived", "degree_days_county.parquet")
panel <- add_weather_terms(read_pq(cfg, "derived", "panel_county.parquet"), dd = dd_obs)
base <- race_specs(look)
idx <- setdiff(names(base), c("fe_only", "weather_pr_tmean", "weather_sr"))
sr <- base$weather_sr
s <- list(sr = sr)
for (k in idx) s[[paste0(k, "+sr")]] <- c(k, sr)
for (k in idx) s[[k]] <- k                           # index alone, as most of the literature
specs <- s                                          # no fe_only: it projects no change
cols <- unique(unlist(specs))
d <- yield_sample(cfg, crop_name, panel, base)$data  # same rows as 01, 03, 06
cty <- d[, .(prod = w[1] * mean(exp(y))), by = county][, county_fips := sub("^c", "", county)]
cty[, s := prod / sum(prod)]
log_msg(crop_name, if (restd) " (re-standardised indices)" else " (frozen indices)", ": ", nrow(d), " county-years, ", nrow(cty), " counties, ", length(specs), " specs, B = ", B)

# Every spec is sr columns and/or one index column: the projection is the sr part as one
# small matrix product plus the index part column by column
idx_of <- vapply(specs, function(cm) { k <- setdiff(cm, sr); if (length(k)) k else NA_character_ }, "")

# Weather terms in the units the specs use
terms_of <- function(p) {
  p[, `:=`(pr100 = pr__total__area__gs / 100, gdd100 = gdd__sum__daily__gs / 100,
           edd100 = edd__sum__daily__gs / 100)]
  p[, pr100_sq := pr100^2]
  p
}
obs <- panel[county_fips %in% cty$county_fips & year >= 1981 & year <= 2023, c("county_fips", "year", cols), with = FALSE]
data.table::setkey(obs, county_fips, year)
stopifnot("observed panel has gaps" = !anyNA(obs), nrow(obs) == nrow(cty) * 43)
# county weight per row: s_i / years, so the weighted sum is sum_i s_i * mean_t
row_w <- cty[match(obs$county_fips, county_fips), s] / 43

# dx per GCM x scenario x period, plus the edd support check
dx <- list(); edd_tab <- list()
edd_max <- obs[, .(edd_max = max(edd100)), by = county_fips]
for (sc in scenarios) for (pe in periods) {
  f <- terms_of(read_pq(cfg, "derived", "future", paste0(if (restd) "panel_restd_" else "panel_", sc, "_", pe, ".parquet")))
  f <- f[county_fips %in% cty$county_fips]
  for (g in unique(f$model)) {
    x <- f[model == g, c("county_fips", "year", cols), with = FALSE]
    data.table::setkey(x, county_fips, year)
    stopifnot("future panel misaligned" = identical(x$county_fips, obs$county_fips) && identical(x$year, obs$year),
              "future panel has gaps" = !anyNA(x))
    dx[[paste(sc, pe, g, sep = "|")]] <- as.matrix(x[, ..cols]) - as.matrix(obs[, ..cols])
    over <- x$edd100 > edd_max[match(x$county_fips, county_fips), edd_max]
    edd_tab[[paste(sc, pe, g)]] <- data.table::data.table(
      scenario = sc, period = pe, model = g, share_over_county_max = mean(over),
      share_over_prod_wt = sum(row_w * over), share_over_sample_max = mean(x$edd100 > max(obs$edd100)),
      edd_obs_mean = sum(row_w * obs$edd100) * 100, edd_fut_mean = sum(row_w * x$edd100) * 100)
  }
}
edd_tab <- data.table::rbindlist(edd_tab)[, crop := crop_name]
log_msg(length(dx), " GCM x scenario x period panels, ", nrow(obs), " county-years each")

# National change for every spec and panel from a list of betas: panels x specs
project <- function(betas) {
  Bs <- matrix(0, length(sr), length(specs), dimnames = list(sr, names(specs)))
  bk <- numeric(length(specs))
  for (j in seq_along(specs)) {
    b <- betas[[j]]; cm <- specs[[j]]
    hs <- intersect(cm, sr); if (length(hs)) Bs[hs, j] <- b[match(hs, cm)]
    if (!is.na(idx_of[j])) bk[j] <- b[match(idx_of[j], cm)]
  }
  has <- which(!is.na(idx_of))
  t(vapply(dx, function(D) {
    E <- D[, sr, drop = FALSE] %*% Bs
    E[, has] <- E[, has] + D[, idx_of[has], drop = FALSE] * rep(bk[has], each = nrow(D))
    colSums(exp(E) * row_w) - 1
  }, numeric(length(specs))))
}

# State bootstrap: betas refitted per draw and projected in the worker (the change
# factors are fixed); returns a list of panels x specs matrices
boot_project <- function(d, fe_tag, B, seed = 1, workers = 12) {
  d <- data.table::copy(d)
  d[, `:=`(county = as.character(county), state = as.character(state))]
  states <- unique(d$state)
  one <- function(b) {
    set.seed(seed * 100000 + b)
    fixest::setFixest_nthreads(1)
    project(betas_all(boot_draw(d, states), specs, fe_tag))
  }
  future::plan(future::multisession, workers = workers)
  on.exit(future::plan(future::sequential))
  future.apply::future_lapply(seq_len(B), one, future.seed = NULL,
    future.globals = list(d = d, states = states, specs = specs, fe_tag = fe_tag, seed = seed,
                          betas_all = betas_all, boot_draw = boot_draw, fe_pass = fe_pass, wls = wls,
                          FE_FORMULAS = FE_FORMULAS, project = project, dx = dx, sr = sr,
                          idx_of = idx_of, row_w = row_w),
    future.packages = c("data.table", "fixest"))
}

key <- data.table::tstrsplit(names(dx), "|", fixed = TRUE)
res <- list()
for (fe in c("F1", "F3")) {
  t0 <- Sys.time()
  est <- project(betas_all(d, specs, fe))
  draws <- boot_project(d, fe, B)
  arr <- simplify2array(draws)                       # panels x specs x B
  lo <- apply(arr, c(1, 2), stats::quantile, 0.025)
  hi <- apply(arr, c(1, 2), stats::quantile, 0.975)
  sdv <- apply(arr, c(1, 2), stats::sd)
  for (m in colnames(est)) {
    res[[paste(fe, m)]] <- data.table::data.table(fe = fe, scenario = key[[1]], period = key[[2]], model = key[[3]],
                                                  spec = m, change = est[, m], lo = lo[, m], hi = hi[, m], boot_sd = sdv[, m])
  }
  log_msg(fe, " done in ", format(round(Sys.time() - t0, 1)))
}
res <- data.table::rbindlist(res)[, crop := crop_name]
res[, base := sub("[+]sr$", "", spec)]
res[, set := data.table::fifelse(spec == "sr", "sr", data.table::fifelse(grepl("[+]sr$", spec), "with_sr", "alone"))]
res[spec != "sr", `:=`(family = sub("_[0-9]+__.*", "", base),
                      window = sub("^[a-z_]*_([0-9]+)__.*$", "\\1", base),
                      form = vapply(strsplit(base, "__"), `[`, "", 2))]

# Exact two-way split (36 index specs x 8 GCMs), then the spec part by family/window/form;
# done separately for the index + sr specs and the index-alone specs
split <- res[set != "sr", {
  gm <- mean(change)
  sp <- .SD[, .(v = mean(change)), by = .(spec, family, window, form)]
  gc <- .SD[, .(v = mean(change)), by = model]
  ss_tot <- sum((change - gm)^2)
  ss_spec <- 8 * sum((sp$v - gm)^2); ss_gcm <- 36 * sum((gc$v - gm)^2)
  fac <- function(g) 8 * sum(tapply(sp$v, g, function(u) length(u) * (mean(u) - gm)^2))
  sr_x <- res[spec == "sr" & fe == .BY$fe & scenario == .BY$scenario & period == .BY$period]
  list(n = .N, sr_mean = mean(sr_x$change), sr_gcm_min = min(sr_x$change), sr_gcm_max = max(sr_x$change),
       index_mean = gm, spec_mean_min = min(sp$v), spec_mean_max = max(sp$v),
       best_spec = sp$spec[which.max(sp$v)], worst_spec = sp$spec[which.min(sp$v)],
       gcm_mean_min = min(gc$v), gcm_mean_max = max(gc$v),
       share_spec = ss_spec / ss_tot, share_gcm = ss_gcm / ss_tot, share_inter = 1 - (ss_spec + ss_gcm) / ss_tot,
       spec_family = fac(sp$family) / ss_spec, spec_window = fac(sp$window) / ss_spec, spec_form = fac(sp$form) / ss_spec,
       spec_share_vs_sampling = stats::var(sp$v) / (stats::var(sp$v) + mean(boot_sd^2)),
       ci_width_median = stats::median(hi - lo))
}, by = .(set, fe, scenario, period)]
stopifnot("expected 36 specs x 8 GCMs per cell" = all(split$n == 288), nrow(split) == 16)
split[, crop := crop_name]

# Family means per GCM: does the index family split the projection?
fam <- res[set != "sr", .(change = mean(change)), by = .(set, fe, scenario, period, family)]

data.table::fwrite(res, file.path(out_dir, paste0(crop_name, "_future_loss", sfx, ".csv")))
data.table::fwrite(split, file.path(out_dir, paste0(crop_name, "_future_split", sfx, ".csv")))
data.table::fwrite(edd_tab, file.path(out_dir, paste0(crop_name, "_future_edd", sfx, ".csv")))

p <- function(v) round(100 * v, 1)
log_msg(crop_name, ": projected national yield change, percent (36 index specs per set)")
print(split[order(set, fe, scenario, period), .(set, fe, scenario, period, sr = p(sr_mean), sr_gcm = paste0(p(sr_gcm_min), "..", p(sr_gcm_max)),
                                           index_mean = p(index_mean), spec_band = paste0(p(spec_mean_min), "..", p(spec_mean_max)),
                                           gcm_band = paste0(p(gcm_mean_min), "..", p(gcm_mean_max)), ci_w = p(ci_width_median))])
log_msg("share of the spread: index choice, GCM, interaction; index choice split by family/window/form")
print(split[order(set, fe, scenario, period), .(set, fe, scenario, period, spec = round(share_spec, 3), gcm = round(share_gcm, 3),
                                           inter = round(share_inter, 3), family = round(spec_family, 2),
                                           window = round(spec_window, 2), form = round(spec_form, 2),
                                           vs_sampling = round(spec_share_vs_sampling, 2))])
log_msg("family means:")
print(data.table::dcast(fam[, .(set, fe, scenario, period, family, change = p(change))], set + fe + scenario + period ~ family, value.var = "change"))
log_msg("extreme degree days beyond each county's observed max (share of county-years, range over GCMs):")
print(edd_tab[, .(over_county_max = paste0(p(min(share_over_county_max)), "..", p(max(share_over_county_max))),
                  over_sample_max = paste0(p(min(share_over_sample_max)), "..", p(max(share_over_sample_max))),
                  edd_obs = round(edd_obs_mean[1]), edd_fut = paste0(round(min(edd_fut_mean)), "..", round(max(edd_fut_mean)))),
              by = .(scenario, period)])
log_msg("wrote ", out_dir, "/", crop_name, "_future_{loss,split,edd}", sfx, ".csv")
