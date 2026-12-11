# Figures for the paper draft (paper.qmd).
#
# Reads only the result CSVs written by the scripts in 05_horse_race and saves
# one PNG per figure (300 dpi, 6.5 in wide) to reports/paper/figures/.
#
# Run from the repository root:
#   Rscript Codes/us_mock/reports/paper/make_figures.R
#
# The result folder defaults to ~/us_mock_data/derived/race and can be changed
# with the environment variable US_MOCK_RACE_DIR. The projection figures
# (Section 3.6) are built by the functions at the end of the file.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# ---------------------------------------------------------------- paths ----

race_dir <- Sys.getenv(
  "US_MOCK_RACE_DIR",
  file.path(Sys.getenv("USERPROFILE", path.expand("~")),
            "us_mock_data", "derived", "race")
)
fig_dir <- file.path("Codes", "us_mock", "reports", "paper", "figures")
if (!dir.exists(dirname(fig_dir))) {
  stop("Run this script from the repository root.")
}
dir.create(fig_dir, showWarnings = FALSE)
stopifnot(dir.exists(race_dir))

crops <- c("corn", "soybeans")
read_both <- function(suffix) {
  rbindlist(lapply(crops, function(cr) {
    x <- fread(file.path(race_dir, paste0(cr, "_", suffix, ".csv")))
    x[, crop := cr]
    x
  }), use.names = TRUE, fill = TRUE)
}

# --------------------------------------------------------------- labels ----

minus <- "−"
crop_lab <- c(corn = "Corn", soybeans = "Soybeans")
fe_lab <- c(F1 = "County and year effects", F3 = "County effects, state trends")
fam_lab <- c(spi = "SPI", spei_t = "SPEI (Thornthwaite)",
             spei_p = "SPEI (Penman)")
form_lab <- c(mean = "Mean",
              min = "Minimum",
              share_m10 = paste0("Share of months below ", minus, "1"),
              cens_00 = "Mean shortfall below 0")
win_lab <- c(`3` = "3 months", `6` = "6 months", `12` = "12 months")

spec_pattern <- "^(spi|spei_t|spei_p)_([0-9]+)__(mean|min|share_m10|cens_00)__"

# Adds family, window and form columns parsed from the specification name.
parse_spec <- function(x, col = "spec") {
  s <- x[[col]]
  ok <- grepl(spec_pattern, s)
  x[, is_index := ok]
  x[, family := ifelse(ok, sub(paste0(spec_pattern, ".*"), "\\1", s), NA)]
  x[, window := ifelse(ok, sub(paste0(spec_pattern, ".*"), "\\2", s), NA)]
  x[, sform  := ifelse(ok, sub(paste0(spec_pattern, ".*"), "\\3", s), NA)]
  x[, with_weather := grepl("+sr", s, fixed = TRUE)]
  x[, family := factor(family, names(fam_lab))]
  x[, window := factor(window, names(win_lab))]
  x[, sform  := factor(sform, names(form_lab))]
  x[]
}

add_labels <- function(x) {
  x[, crop_f := factor(crop_lab[crop], crop_lab)]
  if ("fe" %in% names(x) && is.character(x$fe)) {
    x[, fe_f := factor(fe_lab[fe], fe_lab)]
  }
  x[]
}

num_lab <- scales::label_number(style_negative = "minus", accuracy = 1)
num_lab1 <- scales::label_number(style_negative = "minus", accuracy = 0.1)

# ---------------------------------------------------------------- style ----

# Okabe-Ito colours. Every colour scale is paired with a second cue (shape,
# line type, position or a printed number), so figures also read in greyscale.
col_form <- setNames(c("#0072B2", "#D55E00", "#009E73", "#CC79A7"),
                     names(form_lab))
shape_form <- setNames(c(21, 24, 22, 23), names(form_lab))
col_two <- c("#1B3A5C", "#E69F00")

theme_paper <- function(base_size = 9) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(linewidth = 0.25, colour = "grey90"),
      strip.background = element_rect(fill = "grey94", colour = "grey40"),
      strip.text = element_text(size = base_size),
      legend.position = "bottom",
      legend.title = element_text(size = base_size),
      legend.text = element_text(size = base_size - 0.5),
      legend.key.height = unit(10, "pt"),
      legend.margin = margin(0, 0, 0, 0),
      legend.box.spacing = unit(4, "pt"),
      axis.text = element_text(colour = "black"),
      plot.margin = margin(4, 6, 4, 4)
    )
}

save_fig <- function(p, name, height, width = 6.5) {
  f <- file.path(fig_dir, paste0(name, ".png"))
  ggsave(f, p, width = width, height = height, dpi = 300, bg = "white")
  cat("saved", f, "\n")
}

show <- function(title, x) {
  cat("\n---- ", title, " ----\n", sep = "")
  print(x, nrows = 200)
}
options(width = 200, datatable.print.class = FALSE)

# ============================================================================
# Figure 1. The four seasonal forms, on two stylized seasons.
# The monthly values are illustrative, not data: both seasons have the same
# mean, so the mean cannot tell them apart while the other forms can.
# ============================================================================

months <- c("Apr", "May", "Jun", "Jul", "Aug", "Sep")
forms_dt <- rbind(
  data.table(season = "Short, sharp drought", month = months,
             value = c(0.4, 0.2, -1.8, -1.6, 0.3, 0.1)),
  data.table(season = "Long, mild drought", month = months,
             value = c(-0.2, -0.5, -0.6, -0.5, -0.4, -0.2))
)
forms_dt[, month := factor(month, months)]
forms_dt[, season := factor(season, unique(season))]
forms_dt[, depth := fifelse(value < -1, "Below −1",
                    fifelse(value < 0, "Between −1 and 0", "Above 0"))]
forms_dt[, depth := factor(depth,
                           c("Above 0", "Between −1 and 0", "Below −1"))]

forms_sum <- forms_dt[, .(
  mean = mean(value),
  min = min(value),
  share_m10 = mean(value < -1),
  cens_00 = mean(pmin(value, 0))
), by = season]
show("Fig 1: seasonal forms of the two stylized seasons", forms_sum)

fmt2 <- function(v) sub("-", minus, formatC(v, format = "f", digits = 2))
forms_sum[, label := paste0(
  form_lab["mean"], ": ", fmt2(mean), "\n",
  form_lab["min"], ": ", fmt2(min), "\n",
  form_lab["share_m10"], ": ", fmt2(share_m10), "\n",
  form_lab["cens_00"], ": ", fmt2(cens_00)
)]

p_forms <- ggplot(forms_dt, aes(month, value)) +
  geom_col(aes(fill = depth), colour = "grey20", linewidth = 0.25,
           width = 0.7) +
  geom_hline(yintercept = 0, linewidth = 0.4) +
  geom_hline(yintercept = -1, linewidth = 0.4, linetype = "dashed") +
  geom_label(data = forms_sum, aes(x = 6.45, y = -2.9, label = label),
             hjust = 1, vjust = 0, size = 2.7, lineheight = 1.05,
             fill = "white", linewidth = 0.2,
             label.padding = unit(3, "pt")) +
  facet_wrap(~season) +
  scale_fill_manual(values = c("Above 0" = "white",
                               "Between −1 and 0" = "grey72",
                               "Below −1" = "grey25"),
                    name = "Monthly index value") +
  scale_y_continuous(limits = c(-2.95, 0.8), breaks = seq(-2, 0, 1),
                     labels = num_lab) +
  labs(x = "Growing-season month", y = "Monthly drought index") +
  theme_paper()
save_fig(p_forms, "fig_forms", height = 3.2)

# ============================================================================
# Figure 2. Out-of-sample skill by model class.
# ============================================================================

res <- parse_spec(read_both("results"))[fe %in% c("F1", "F3")]
bh  <- parse_spec(read_both("beyond_heat"))[fe %in% c("F1", "F3")]

skill_dt <- rbind(
  res[is_index == TRUE & with_weather == FALSE,
      .(crop, fe, group = "Index alone", skill)],
  res[spec == "weather_sr", .(crop, fe, group = "Weather alone", skill)],
  bh[is_index == TRUE & with == "sr",
     .(crop, fe, group = "Index + weather", skill)]
)
skill_dt[, group := factor(group,
                           c("Index + weather", "Weather alone", "Index alone"))]
skill_dt[, skill_pct := 100 * skill]
invisible(add_labels(skill_dt))
show("Fig 2: skill (% error reduction vs fixed effects only)",
     skill_dt[, .(n = .N, min = round(min(skill_pct), 1),
                  median = round(median(skill_pct), 1),
                  max = round(max(skill_pct), 1)),
              by = .(crop, fe, group)][order(crop, fe, group)])

p_skill <- ggplot(skill_dt, aes(skill_pct, group)) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey40") +
  geom_point(data = skill_dt[group != "Weather alone"],
             shape = 124, size = 3.2, colour = col_two[1], alpha = 0.8) +
  geom_point(data = skill_dt[group == "Weather alone"],
             shape = 23, size = 2.6, fill = col_two[2], colour = "black",
             stroke = 0.4) +
  facet_grid(fe_f ~ crop_f) +
  scale_x_continuous(labels = num_lab) +
  labs(x = "Reduction in held-out prediction error relative to fixed effects only (%)",
       y = NULL) +
  theme_paper() +
  theme(panel.grid.major.y = element_blank())
save_fig(p_skill, "fig_skill", height = 3.3)

# ============================================================================
# Figure 3. Gain from adding each index specification to the weather controls.
# ============================================================================

gain_dt <- bh[is_index == TRUE & with == "sr"]
gain_dt[, gain_pct := 100 * gain_vs_sr]
gain_dt[, holm_p := p.adjust(dm_p, method = "holm"), by = .(crop, fe)]
gain_dt[, sig_raw := dm_p < 0.05]
gain_dt[, row := paste0(sub(" months", "-month", win_lab[as.character(window)]),
                        " ", fam_lab[as.character(family)])]
row_levels <- as.vector(t(outer(fam_lab, c("3-month", "6-month", "12-month"),
                                function(f, w) paste(w, f))))
gain_dt[, row := factor(row, rev(row_levels))]
gain_dt[, fill_col := ifelse(sig_raw, col_form[as.character(sform)], "white")]
invisible(add_labels(gain_dt))

show("Fig 3: gain over weather alone, summary",
     gain_dt[, .(n = .N,
                 min_gain = round(min(gain_pct), 2),
                 median_gain = round(median(gain_pct), 2),
                 max_gain = round(max(gain_pct), 2),
                 n_p05_uncorrected = sum(sig_raw),
                 n_p05_holm = sum(holm_p < 0.05),
                 min_holm_p = round(min(holm_p), 3),
                 min_mcs_p = round(min(mcs_p), 3)),
             by = .(crop, fe)])
show("Fig 3: weather benchmark, confidence-set p-value",
     bh[spec == "sr", .(crop, fe, skill = round(100 * skill, 1), mcs_p)])
show("Fig 3: largest gains",
     gain_dt[order(-gain_pct), .(crop, fe, spec, gain_pct = round(gain_pct, 2),
                                 dm_p = round(dm_p, 3))][1:8])

p_gain <- ggplot(gain_dt, aes(gain_pct, row)) +
  geom_vline(xintercept = 0, linewidth = 0.4) +
  geom_point(aes(shape = sform, colour = sform, fill = fill_col),
             size = 1.9, stroke = 0.6) +
  facet_grid(fe_f ~ crop_f) +
  scale_shape_manual(values = shape_form, labels = form_lab,
                     name = "Seasonal form") +
  scale_colour_manual(values = col_form, labels = form_lab,
                      name = "Seasonal form") +
  scale_fill_identity() +
  scale_x_continuous(labels = num_lab1) +
  guides(shape = guide_legend(nrow = 1, override.aes = list(fill = "white"))) +
  labs(x = "Change in held-out prediction error from adding the index to weather controls (% reduction)",
       y = NULL) +
  theme_paper() +
  theme(axis.title.x = element_text(size = 8))
save_fig(p_gain, "fig_gain", height = 5.6)

# ============================================================================
# Figure 4. National prediction error by year, weather alone and index range.
# ============================================================================

ny <- read_both("national_years")[sample == "full"]
ny[, `:=`(e_sr = 100 * e_sr, lo = 100 * e_idx_sr_min, hi = 100 * e_idx_sr_max)]
invisible(add_labels(ny))
ny_top <- ny[, .SD[which.max(abs(e_sr))], by = crop_f]
show("Fig 4: largest national misses of the weather benchmark",
     ny[order(crop, -abs(e_sr)), head(.SD, 4), by = crop,
        .SDcols = c("year", "e_sr", "lo", "hi")])
show("Fig 4: error size against spread across index specifications",
     ny[, .(rmse_weather = round(sqrt(mean(e_sr^2)), 2),
            median_index_range = round(median(hi - lo), 2),
            max_index_range = round(max(hi - lo), 2)), by = crop])

drought_years <- data.table(year = c(1988, 2002, 2012))
p_nat <- ggplot(ny, aes(year)) +
  geom_rect(data = drought_years, inherit.aes = FALSE,
            aes(xmin = year - 0.5, xmax = year + 0.5, ymin = -Inf, ymax = Inf),
            fill = "grey85") +
  geom_hline(yintercept = 0, linewidth = 0.4) +
  geom_linerange(aes(ymin = lo, ymax = hi, colour = "Range across the 36 index specifications"),
                 linewidth = 1.6) +
  geom_point(aes(y = e_sr, shape = "Weather alone"), size = 1.1) +
  geom_text(data = ny_top, aes(y = e_sr, label = year), hjust = -0.35,
            size = 2.7) +
  facet_wrap(~crop_f, ncol = 1) +
  scale_colour_manual(values = col_two[2], name = NULL) +
  scale_shape_manual(values = 16, name = NULL) +
  scale_x_continuous(breaks = seq(1985, 2020, 5)) +
  scale_y_continuous(labels = num_lab) +
  labs(x = NULL,
       y = "Observed minus predicted national yield (%)") +
  theme_paper()
save_fig(p_nat, "fig_national_error", height = 4.4)

# ============================================================================
# Figure 5. Power simulation: how often the comparison recovers the truth.
# ============================================================================

ps <- read_both("power_sim")[sample == "full" & truth != "sr"]
n_models <- uniqueN(read_both("power_sim")$truth)
power_dt <- ps[, .(pick = 100 * mean(pick), rank = median(rank),
                   same_family = 100 * mean(fam),
                   same_window = 100 * mean(win_same),
                   same_form = 100 * mean(form)),
               by = .(crop, scoring, k_years, years_equiv)]
show("Fig 5: recovery of the true model (mean over 36 index truths)",
     power_dt[order(crop, scoring, k_years)])
show("Fig 5: most recoverable truths at 43 years, county scoring",
     ps[scoring == "county" & k_years == 1][order(crop, -pick),
        head(.SD, 3), by = crop, .SDcols = c("truth", "pick", "rank")])

measure_lab <- c(pick = "True model picked (% of runs)",
                 rank = paste0("Median rank of true model (of ", n_models, ")"))
power_long <- melt(power_dt, id.vars = c("crop", "scoring", "years_equiv"),
                   measure.vars = c("pick", "rank"), variable.name = "measure")
power_long[, measure_f := factor(measure_lab[as.character(measure)], measure_lab)]
power_long[, scoring_f := factor(
  ifelse(scoring == "county", "Scored on county yields",
         "Scored on national yield"),
  c("Scored on county yields", "Scored on national yield"))]
invisible(add_labels(power_long))
chance <- data.table(
  measure_f = factor(measure_lab, measure_lab),
  y = c(100 / n_models, (n_models + 1) / 2)
)
chance_text <- data.table(
  measure_f = factor(measure_lab, measure_lab),
  crop_f = factor("Corn", crop_lab),
  y = c(100 / n_models, (n_models + 1) / 2),
  label = "Random pick"
)

p_power <- ggplot(power_long, aes(years_equiv, value)) +
  geom_hline(data = chance, aes(yintercept = y), linetype = "dotted",
             linewidth = 0.5) +
  geom_text(data = chance_text, aes(x = 688, y = y, label = label),
            hjust = 1, vjust = -0.5, size = 2.6) +
  geom_line(aes(colour = scoring_f, linetype = scoring_f), linewidth = 0.7) +
  geom_point(aes(colour = scoring_f, shape = scoring_f), size = 1.9,
             fill = "white", stroke = 0.7) +
  facet_grid(measure_f ~ crop_f, scales = "free_y", switch = "y") +
  scale_x_continuous(trans = "log2", breaks = c(43, 86, 172, 344, 688)) +
  scale_colour_manual(values = col_two, name = NULL) +
  scale_linetype_manual(values = c("solid", "dashed"), name = NULL) +
  scale_shape_manual(values = c(16, 24), name = NULL) +
  expand_limits(y = 0) +
  labs(x = "Length of record (years, log scale; 43 = the actual panel)",
       y = NULL) +
  theme_paper() +
  theme(strip.placement = "outside",
        strip.background.y = element_blank(),
        strip.text.y.left = element_text(size = 9),
        legend.key.width = unit(26, "pt"))
save_fig(p_power, "fig_power", height = 4.4)

# ============================================================================
# Figure 6. Held-out national damage in the three drought years.
# ============================================================================

ho <- parse_spec(read_both("damage_holdout"))[fe %in% c("F1", "F3")]
ho <- ho[is_index == TRUE | spec == "sr"]
for (v in c("observed", "damage", "lo", "hi", "shift", "shift_lo", "shift_hi")) {
  set(ho, j = v, value = 100 * ho[[v]])
}
row_lab <- c("Weather alone", form_lab)
ho[, row_id := fifelse(spec == "sr", 5, 5 - as.integer(sform))]
ho[, y := row_id + fifelse(fe == "F1", 0.17, -0.17)]
invisible(add_labels(ho))
ho[, panel := paste0(crop_lab[crop], ", ", event_year)]
panel_levels <- as.vector(t(outer(c(1988, 2002, 2012), crop_lab,
                                  function(y, c) paste0(c, ", ", y))))
ho[, panel := factor(panel, panel_levels)]
ho[, window_f := factor(win_lab[as.character(window)], win_lab)]
obs_dt <- unique(ho[, .(panel, observed)])

show("Fig 6: observed loss, weather alone and range across index specifications",
     merge(
       ho[spec == "sr", .(crop, event_year, fe, observed = round(observed, 1),
                          weather = round(damage, 1), w_lo = round(lo, 1),
                          w_hi = round(hi, 1))],
       ho[is_index == TRUE,
          .(index_min = round(min(damage), 1), index_max = round(max(damage), 1),
            range = round(max(damage) - min(damage), 1),
            max_abs_shift = round(max(abs(shift)), 1),
            n_shift_sig = sum(shift_lo > 0 | shift_hi < 0),
            n_closer = sum(abs(damage - observed) < abs(damage - shift - observed)),
            n_ci_covers_obs = sum(lo <= observed & hi >= observed)),
          by = .(crop, event_year, fe)],
       by = c("crop", "event_year", "fe")))
show("Fig 6: mean damage by seasonal form",
     dcast(ho[is_index == TRUE, .(damage = round(mean(damage), 1)),
              by = .(crop, event_year, fe, sform)],
           crop + event_year + fe ~ sform, value.var = "damage"))

p_damage <- ggplot(ho, aes(damage, y)) +
  geom_vline(data = obs_dt, aes(xintercept = observed), linewidth = 0.6) +
  geom_errorbar(data = ho[spec == "sr"],
                aes(xmin = lo, xmax = hi, colour = fe_f),
                orientation = "y", width = 0, linewidth = 0.5,
                show.legend = FALSE) +
  geom_point(data = ho[spec == "sr"], aes(colour = fe_f), shape = 18,
             size = 2.6, show.legend = FALSE) +
  geom_point(data = ho[is_index == TRUE],
             aes(colour = fe_f, shape = window_f), size = 1.5, stroke = 0.6) +
  facet_wrap(~panel, ncol = 2, scales = "free_x") +
  scale_y_continuous(breaks = 5:1, labels = row_lab,
                     limits = c(0.6, 5.4), expand = c(0, 0)) +
  scale_x_continuous(labels = num_lab) +
  scale_colour_manual(values = col_two, name = "Fixed effects") +
  scale_shape_manual(values = c(1, 2, 0), name = "Index window") +
  guides(colour = guide_legend(order = 1, override.aes = list(shape = 15, size = 2.4)),
         shape = guide_legend(order = 2)) +
  labs(x = "National yield loss in the held-out drought year (% of normal yield)",
       y = NULL) +
  theme_paper() +
  theme(panel.grid.major.y = element_blank(),
        legend.box = "vertical",
        legend.spacing.y = unit(1, "pt"))
save_fig(p_damage, "fig_damage", height = 7)

# ============================================================================
# Figure 7. Sources of the spread in damage estimates.
# ============================================================================

an <- read_both("damage_band_anova")
part_lab <- c(fe = "Fixed effects", family = "Index family",
              window = "Index window", form = "Seasonal form",
              interactions = "Interactions between index choices")
an_long <- melt(an, id.vars = c("crop", "sample", "event_year"),
                measure.vars = names(part_lab), variable.name = "part",
                value.name = "share")
an_long[, share := 100 * share]
an_long[, part_f := factor(part_lab[as.character(part)], part_lab)]
an_long[, sample_f := factor(
  ifelse(sample == "full", "All counties", "Rainfed counties"),
  c("All counties", "Rainfed counties"))]
an_long[, year_f := factor(event_year, c(2012, 2002, 1988))]
invisible(add_labels(an_long))
an_long[, label := ifelse(share >= 4.5, sprintf("%.0f", share), "")]
show("Fig 7: share of spread in damage estimates (%)",
     dcast(an_long, sample + crop + event_year ~ part, value.var = "share",
           fun.aggregate = function(v) round(sum(v), 1)))

col_part <- setNames(c("#3B3B3B", "#56B4E9", "#0072B2", "#E69F00", "#F2F2F2"),
                     part_lab)
txt_part <- setNames(c("white", "black", "white", "black", "black"), part_lab)

p_var <- ggplot(an_long, aes(share, year_f, fill = part_f)) +
  geom_col(position = position_stack(reverse = TRUE), colour = "grey20",
           linewidth = 0.25, width = 0.72) +
  geom_text(aes(label = label, colour = part_f),
            position = position_stack(vjust = 0.5, reverse = TRUE),
            size = 2.6, show.legend = FALSE) +
  facet_grid(sample_f ~ crop_f, scales = "free_y", space = "free_y") +
  scale_fill_manual(values = col_part, name = NULL) +
  scale_colour_manual(values = txt_part, guide = "none") +
  scale_x_continuous(expand = c(0, 0), limits = c(0, 100.5),
                     breaks = seq(0, 100, 25)) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
  labs(x = "Share of the spread in national damage estimates (%)",
       y = "Drought year") +
  theme_paper() +
  theme(panel.grid.major.y = element_blank(),
        panel.spacing.x = unit(10, "pt"))
save_fig(p_var, "fig_variance", height = 3.6)

# ============================================================================
# Figure 8. Irrigation check: index effect on irrigated and non-irrigated
# yields in the same counties.
# ============================================================================

ic <- parse_spec(read_both("irrigation_coef"), col = "index_col")
ic[, with_f := factor(ifelse(with == "alone", "Index alone", "Index + weather"),
                      c("Index alone", "Index + weather"))]
invisible(add_labels(ic))
show("Fig 8: dry-year effect, irrigated against non-irrigated",
     ic[, .(n = .N,
            mean_irr = round(mean(dry_irr), 3), mean_non = round(mean(dry_non), 3),
            median_irr = round(median(dry_irr), 3),
            median_non = round(median(dry_non), 3),
            n_non_more_negative = sum(dry_non < dry_irr),
            n_diff_p05 = sum(p_diff < 0.05)),
        by = .(crop, with)])

lims <- range(c(ic$dry_irr, ic$dry_non, 0))
p_irr <- ggplot(ic, aes(dry_irr, dry_non)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.4) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey50") +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey50") +
  geom_point(aes(shape = sform, colour = sform), size = 1.7, stroke = 0.6,
             fill = "white") +
  facet_grid(with_f ~ crop_f) +
  scale_shape_manual(values = shape_form, labels = form_lab,
                     name = "Seasonal form") +
  scale_colour_manual(values = col_form, labels = form_lab,
                      name = "Seasonal form") +
  scale_x_continuous(labels = num_lab1) +
  scale_y_continuous(labels = num_lab1) +
  coord_equal(xlim = lims, ylim = lims) +
  guides(shape = guide_legend(nrow = 1)) +
  labs(x = "Effect of drier conditions on irrigated yield (log points per unit)",
       y = "Effect on non-irrigated yield\n(log points per unit)") +
  theme_paper()
save_fig(p_irr, "fig_irrigation", height = 6.3)

# ============================================================================
# Projection figures (Section 3.6). County and year effects throughout.
# "Historical fit" keeps the 1991-2020 index calibration; "refitted" refits
# each index to the future climate.
# ============================================================================

scen_lab <- c("ssp2_4_5.mid" = "SSP2-4.5\n2041\u20132060",
              "ssp2_4_5.end" = "SSP2-4.5\n2081\u20132100",
              "ssp5_8_5.mid" = "SSP5-8.5\n2041\u20132060",
              "ssp5_8_5.end" = "SSP5-8.5\n2081\u20132100")
gcm_lab <- c(access_cm2 = "ACCESS-CM2", cmcc_esm2 = "CMCC-ESM2",
             gfdl_esm4 = "GFDL-ESM4", inm_cm5_0 = "INM-CM5-0",
             miroc6 = "MIROC6", mpi_esm1_2_lr = "MPI-ESM1-2-LR",
             mri_esm2_0 = "MRI-ESM2-0", ukesm1_0_ll = "UKESM1-0-LL")
calib_lab <- c(hist = "Historical index fit (1991\u20132020)",
               restd = "Index refitted to the future climate")
shape_fam <- setNames(c(21, 24, 22), names(fam_lab))
col_fam <- setNames(c("#0072B2", "#D55E00", "#009E73"), names(fam_lab))

add_scen <- function(x) {
  x[, scen := factor(scen_lab[paste(scenario, period, sep = ".")], scen_lab)]
  x[]
}

read_future <- function(stem) {
  x <- rbind(cbind(read_both(stem), calib = "hist"),
             cbind(read_both(paste0(stem, "_restd")), calib = "restd"))
  x[, calib_f := factor(calib_lab[calib], calib_lab)]
  invisible(add_scen(x))
  x
}

# Figure 9. With weather controls: loss by climate model, weather alone
# against the range over the 36 index specifications.
fig_future_gcm <- function() {
  fl <- read_future("future_loss")[fe == "F1" & calib == "hist"]
  fl <- fl[paste(scenario, period) %in% c("ssp2_4_5 mid", "ssp5_8_5 end")]
  sr <- fl[set == "sr", .(crop, scen, model, change = 100 * change,
                          lo = 100 * lo, hi = 100 * hi)]
  band <- fl[set == "with_sr", .(n_spec = .N, band_lo = 100 * min(change),
                                 band_hi = 100 * max(change)),
             by = .(crop, scen, model)]
  d <- merge(sr, band, by = c("crop", "scen", "model"))
  ord <- d[crop == "corn" & scen == scen_lab["ssp5_8_5.end"]][order(change), model]
  d[, model_f := factor(gcm_lab[model], gcm_lab[ord])]
  d[, scen_f := factor(sub("\n", ", ", scen), sub("\n", ", ", scen_lab))]
  invisible(add_labels(d))
  show("Fig 9: projected change by climate model (%), weather alone and index range",
       d[order(crop, scen, change),
         .(crop, scen = sub("\n", " ", scen), model, weather = round(change, 1),
           lo = round(lo, 1), hi = round(hi, 1), n_spec,
           band_lo = round(band_lo, 1), band_hi = round(band_hi, 1),
           band_width = round(band_hi - band_lo, 1))])
  show("Fig 9: spread across climate models against spread across specifications",
       d[, .(gcm_range = round(max(change) - min(change), 1),
             median_band_width = round(median(band_hi - band_lo), 1)),
         by = .(crop, scen = sub("\n", " ", scen))])

  p <- ggplot(d, aes(y = model_f)) +
    geom_vline(xintercept = 0, linewidth = 0.4) +
    geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0,
                  linewidth = 0.35) +
    geom_linerange(aes(xmin = band_lo, xmax = band_hi,
                       colour = "Range across the 36 index specifications with weather controls"),
                   linewidth = 2.6) +
    geom_point(aes(x = change, shape = "Weather alone, with 95% interval"),
               size = 1.5) +
    facet_grid(scen_f ~ crop_f) +
    scale_colour_manual(values = col_two[2], name = NULL) +
    scale_shape_manual(values = 16, name = NULL) +
    scale_x_continuous(labels = num_lab) +
    guides(shape = guide_legend(order = 1), colour = guide_legend(order = 2)) +
    labs(x = "Projected change in national yield (%)", y = NULL) +
    theme_paper() +
    theme(panel.grid.major.y = element_blank(), legend.box = "vertical",
          legend.spacing.y = unit(0, "pt"))
  save_fig(p, "fig_future_gcm", height = 4.6)
}

# Figure 10. Index alone: projected change by family, historical fit against
# the refitted index. One marker per specification, averaged over models.
fig_future_alone <- function() {
  fl <- read_future("future_loss")[fe == "F1" & set == "alone"]
  d <- fl[, .(change = 100 * mean(change), n_gcm = .N),
          by = .(crop, calib_f, scen, family, window, form)]
  d[, family := factor(family, names(fam_lab))]
  invisible(add_labels(d))
  show("Fig 10: index alone, mean change by family (%)",
       dcast(d[, .(change = round(mean(change), 2)),
               by = .(crop, calib_f, scen = sub("\n", " ", scen), family)],
             crop + calib_f + scen ~ family, value.var = "change"))
  show("Fig 10: index alone, range over the 36 specifications (%)",
       d[, .(n = .N, min = round(min(change), 2), max = round(max(change), 2)),
         by = .(crop, calib_f, scen = sub("\n", " ", scen))])

  p <- ggplot(d, aes(scen, change)) +
    geom_hline(yintercept = 0, linewidth = 0.4) +
    geom_point(aes(shape = family, colour = family), fill = "white",
               size = 1.6, stroke = 0.6,
               position = position_dodge(width = 0.7)) +
    facet_grid(calib_f ~ crop_f) +
    scale_shape_manual(values = shape_fam, labels = fam_lab,
                       name = "Index family") +
    scale_colour_manual(values = col_fam, labels = fam_lab,
                        name = "Index family") +
    scale_y_continuous(labels = num_lab) +
    labs(x = NULL, y = "Projected change in national yield (%)") +
    theme_paper() +
    theme(panel.grid.major.x = element_blank(),
          axis.text.x = element_text(size = 7.5))
  save_fig(p, "fig_future_alone", height = 4.8)
}

# Figure 11. Sources of the spread in projections, historical fit.
fig_future_split <- function() {
  fs <- read_future("future_split")[fe == "F1" & calib == "hist"]
  fs[, `:=`(gcm = share_gcm, family = share_spec * spec_family,
            other = share_spec * (1 - spec_family), inter = share_inter)]
  src_lab <- c(gcm = "Climate model", family = "Index family",
               other = "Index window, form and their interactions",
               inter = "Climate model \u00d7 index")
  d <- melt(fs, id.vars = c("crop", "set", "scen"),
            measure.vars = names(src_lab), variable.name = "part",
            value.name = "share")
  d[, share := 100 * share]
  d[, part_f := factor(src_lab[as.character(part)], src_lab)]
  d[, set_f := factor(ifelse(set == "alone", "Index alone", "Index + weather"),
                      c("Index + weather", "Index alone"))]
  d[, scen_f := factor(sub("\n", ", ", scen), rev(sub("\n", ", ", scen_lab)))]
  d[, label := ifelse(share >= 4.5, sprintf("%.0f", share), "")]
  invisible(add_labels(d))
  show("Fig 11: share of the spread in projections (%)",
       dcast(d, crop + set + scen_f ~ part, value.var = "share",
             fun.aggregate = function(v) round(sum(v), 1)))
  show("Fig 11: family share of the index part (%)",
       fs[set == "alone", .(crop, scen = sub("\n", " ", scen),
                            share_spec = round(100 * share_spec, 1),
                            family_of_spec = round(100 * spec_family, 1))])

  col_src <- setNames(c("#3B3B3B", "#56B4E9", "#E69F00", "#F2F2F2"), src_lab)
  txt_src <- setNames(c("white", "black", "black", "black"), src_lab)
  p <- ggplot(d, aes(share, scen_f, fill = part_f)) +
    geom_col(position = position_stack(reverse = TRUE), colour = "grey20",
             linewidth = 0.25, width = 0.72) +
    geom_text(aes(label = label, colour = part_f),
              position = position_stack(vjust = 0.5, reverse = TRUE),
              size = 2.6, show.legend = FALSE) +
    facet_grid(set_f ~ crop_f) +
    scale_fill_manual(values = col_src, name = NULL) +
    scale_colour_manual(values = txt_src, guide = "none") +
    scale_x_continuous(expand = c(0, 0), limits = c(0, 100.5),
                       breaks = seq(0, 100, 25)) +
    guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
    labs(x = "Share of the spread in projected yield change (%)", y = NULL) +
    theme_paper() +
    theme(panel.grid.major.y = element_blank(),
          panel.spacing.x = unit(10, "pt"))
  save_fig(p, "fig_future_split", height = 3.9)
}

# Figure 12. How far projected extreme heat lies outside the observed record.
fig_future_edd <- function() {
  ed <- add_scen(read_both("future_edd"))
  meas_lab <- c(share_over_county_max = "Above the county's own\nobserved maximum",
                share_over_sample_max = "Above the highest value\nobserved in any county")
  d <- melt(ed, id.vars = c("crop", "scen", "model"),
            measure.vars = names(meas_lab), variable.name = "measure",
            value.name = "share")
  d[, share := 100 * share]
  d[, measure_f := factor(meas_lab[as.character(measure)], meas_lab)]
  invisible(add_labels(d))
  show("Fig 12: share of future county-years beyond observed extreme degree days (%)",
       d[, .(n_gcm = .N, min = round(min(share), 1),
             median = round(median(share), 1), max = round(max(share), 1)),
         by = .(crop, measure, scen = sub("\n", " ", scen))])
  show("Fig 12: mean extreme degree days, observed and projected",
       ed[, .(observed = round(edd_obs_mean[1]), future_min = round(min(edd_fut_mean)),
              future_max = round(max(edd_fut_mean))),
          by = .(crop, scen = sub("\n", " ", scen))])
  med <- d[, .(share = median(share)), by = .(crop_f, measure_f, scen)]

  p <- ggplot(d, aes(scen, share)) +
    geom_point(shape = 1, size = 1.7, stroke = 0.6, colour = col_two[1],
               position = position_jitter(width = 0.12, height = 0, seed = 1)) +
    geom_errorbar(data = med, aes(ymin = share, ymax = share), width = 0.5,
                  linewidth = 0.7) +
    facet_grid(measure_f ~ crop_f, switch = "y") +
    scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25)) +
    labs(x = NULL,
         y = "Share of future county-years with extreme degree days (%)") +
    theme_paper() +
    theme(panel.grid.major.x = element_blank(),
          strip.placement = "outside",
          strip.background.y = element_blank(),
          axis.text.x = element_text(size = 7.5))
  save_fig(p, "fig_future_edd", height = 4.4)
}

fig_future_gcm()
fig_future_alone()
fig_future_split()
fig_future_edd()

cat("\nAll figures written to", fig_dir, "\n")
