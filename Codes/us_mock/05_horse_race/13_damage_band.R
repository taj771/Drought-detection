# Step 5 mechanism M4: the damage band across specs the data cannot rule out
#
# 08/11 keep every index + sr spec in the Model Confidence Set, and 12 shows that 43
# years have almost no power to find the right one. So every spec is a defensible
# choice, and the honest damage estimate is the band they span. This script measures
# that band and splits it by the choices that build an index.
#
# Inputs (drought year held out of the fit, state bootstrap intervals):
#   <crop>_rainfed_damage.csv  (08_rainfed.R)       samples full, rainfed10; 1988, 2012
#   <crop>_damage_holdout.csv  (06_damage_holdout.R) sample full; 2002
# Per crop x sample x drought year x FE, over the 36 index + sr specs:
#   band          min, max and range of the damage, sd across specs
#   sampling      median 95% interval width of one spec; sd_within = width / 3.92
#   spec_share    between-spec variance / (between + mean within-spec variance): the share
#                 of total uncertainty (choice + sampling) that comes from the index choice
#   anova shares  the 36 specs are a full 3 x 3 x 4 grid (family x window x form), so the
#                 sums of squares split exactly into family, window, form and interactions
#   vs observed   sr damage, observed shortfall, specs whose interval covers the observed
# Pooled over FE (F1, F3) the same split adds FE as a fourth choice.
# Out: derived/race/<crop>_damage_band.csv, <crop>_damage_band_anova.csv
# Run: Rscript Codes/us_mock/05_horse_race/13_damage_band.R [corn|soybeans]

source(here::here("Codes/us_mock/R/utils.R"))

crop_name <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(crop_name)) crop_name <- "corn"
cfg <- read_config()
out_dir <- data_path(cfg, "derived", "race")

keep <- c("sample", "event_year", "fe", "spec", "observed", "damage", "lo", "hi")
rf <- data.table::fread(file.path(out_dir, paste0(crop_name, "_rainfed_damage.csv")))
ho <- data.table::fread(file.path(out_dir, paste0(crop_name, "_damage_holdout.csv")))[, sample := "full"]
# 08 has no bootstrap for its full-sample rows; take the full sample from 06 (same fits)
chk <- merge(rf[sample == "full", .(event_year, fe, spec, d8 = damage)], ho[, .(event_year, fe, spec, d6 = damage)],
             by = c("event_year", "fe", "spec"))
stopifnot("06 and 08 full-sample damage differ" = nrow(chk) > 0 && max(abs(chk$d8 - chk$d6)) < 1e-6)
dm <- rbind(ho[, ..keep], rf[sample == "rainfed10", ..keep])
sr <- dm[spec == "sr"]
x <- dm[grepl("[+]sr$", spec)]
x[, base := sub("[+]sr$", "", spec)]
x[, `:=`(family = sub("_[0-9]+__.*", "", base),
         window = sub("^[a-z_]*_([0-9]+)__.*$", "\\1", base),
         form = vapply(strsplit(base, "__"), `[`, "", 2))]
stopifnot("expected the 36-spec grid in every cell" =
            all(x[, .(n = .N, g = data.table::uniqueN(paste(family, window, form))), by = .(sample, event_year, fe)][, n == 36 & g == 36]),
          "family/window/form not 3 x 3 x 4" =
            data.table::uniqueN(x$family) == 3 && data.table::uniqueN(x$window) == 3 && data.table::uniqueN(x$form) == 4)

ss_shares <- function(z, terms) {
  fit <- stats::aov(stats::as.formula(paste("damage ~", paste(terms, collapse = " + "))), data = z)
  a <- summary(fit)[[1]]
  ss <- stats::setNames(a[["Sum Sq"]], trimws(rownames(a)))
  names(ss)[names(ss) == "Residuals"] <- "interactions"
  as.list(ss / sum(ss))
}

band <- x[, {
  wid <- hi - lo; w_sd <- wid / 3.92
  sr_d <- sr[sample == .BY$sample & event_year == .BY$event_year & fe == .BY$fe]
  c(list(observed = observed[1], sr = sr_d$damage, sr_lo = sr_d$lo, sr_hi = sr_d$hi,
         band_min = min(damage), band_max = max(damage), band_range = max(damage) - min(damage),
         spec_sd = stats::sd(damage), ci_width_median = stats::median(wid),
         spec_share = stats::var(damage) / (stats::var(damage) + mean(w_sd^2)),
         n_cover_obs = sum(lo <= observed & hi >= observed),
         n_closer_than_sr = sum(abs(damage - observed) < abs(sr_d$damage - observed)),
         best = base[which.min(abs(damage - observed))], worst = base[which.max(abs(damage - observed))]),
    ss_shares(.SD, c("family", "window", "form")))
}, by = .(sample, event_year, fe)]
band[, crop := crop_name]

pooled <- x[, c(list(range_all = max(damage) - min(damage), sd_all = stats::sd(damage)),
                ss_shares(.SD, c("fe", "family", "window", "form"))), by = .(sample, event_year)]
pooled[, crop := crop_name]

data.table::fwrite(band, file.path(out_dir, paste0(crop_name, "_damage_band.csv")))
data.table::fwrite(pooled, file.path(out_dir, paste0(crop_name, "_damage_band_anova.csv")))

p <- function(v) round(100 * v, 1)
log_msg(crop_name, ": damage band over the 36 index + sr specs (percent of national yield; drought year held out)")
print(band[order(sample, event_year, fe), .(sample, year = event_year, fe, obs = p(observed), sr = p(sr),
                                            min = p(band_min), max = p(band_max), range = p(band_range),
                                            ci_width = p(ci_width_median), spec_share = round(spec_share, 2),
                                            covers = n_cover_obs, closer = n_closer_than_sr)])
log_msg("share of the spread across specs from each choice (within one FE):")
print(band[order(sample, event_year, fe), .(sample, year = event_year, fe, family = round(family, 2), window = round(window, 2),
                                            form = round(form, 2), inter = round(interactions, 2))])
log_msg("pooled over F1 and F3, FE as a fourth choice:")
print(pooled[order(sample, event_year), .(sample, year = event_year, range = p(range_all), fe = round(fe, 2), family = round(family, 2),
                                          window = round(window, 2), form = round(form, 2), inter = round(interactions, 2))])
log_msg("wrote ", out_dir, "/", crop_name, "_damage_band{,_anova}.csv")
