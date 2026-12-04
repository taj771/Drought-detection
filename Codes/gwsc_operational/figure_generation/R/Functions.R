### FUNCTIONS TO BE USED IN TEMPLATES
library(ggplot2)
library(dplyr)

# Readable names for the drought configurations written by the ERA5 pipeline
config_labels <- c('S3-T-050' = 'SPI-3', 'S12-T-050' = 'SPI-12')

label_configs <- function(dataframe) {
  dataframe %>%
    mutate(config = factor(config_labels[config_id], levels = config_labels[configs]))
}

# Tag each year with the period it falls in; years outside every period get NA.
# Works for any number of periods in Drought.yaml (periods must not overlap).
add_period <- function(dataframe, year_col) {
  dataframe %>%
    mutate(period = NA_character_) %>%
    mutate(period = Reduce(function(current, i) {
      if_else({{ year_col }} >= periods$start_year[i] & {{ year_col }} <= periods$end_year[i],
              periods$period[i], current)
    }, seq_len(nrow(periods)), period),
    period = factor(period, levels = periods$period))
}

# Shared look for every drought figure
drought_theme <- function() {
  theme_classic() +
    theme(text = element_text(family = "mono", size = 10), # same font as the axis titles
          panel.grid.major.y = element_line(color = alpha("#8e908f", 0.7), linetype = '15', linewidth = 1),
          axis.title = element_text(family = "mono", size = 11, color = "#000000", face = 'bold'),
          axis.text = element_text(size = 10, color = "#636363"),
          axis.line.y = element_blank(),
          axis.line.x = element_line(color = "#636363"),
          strip.background = element_blank(),
          axis.ticks = element_blank()) +
    theme(panel.background = element_rect(fill = 'transparent'),
          plot.background = element_rect(fill = 'transparent', color = NA),
          legend.background = element_rect(fill = 'transparent'))
}

# Interpretation sentences ------------------------------------------------------
# Each template writes Tables/Interpretation.txt: one plain-language sentence per
# figure, filled in from that run's own numbers, so it fits any country or zone.

# How each index is described in words
config_terms <- c('SPI-3' = 'short-term (SPI-3)', 'SPI-12' = 'long-term (SPI-12)')

# Period years as "1975-1995" (en dash), from a period label in `periods`
period_years <- function(period) {
  i <- match(as.character(period), periods$period)
  paste0(periods$start_year[i], '\u2013', periods$end_year[i])
}

# Where the numbers apply: the country, or a zone of it
place_name <- function(category) {
  if (by.zone) paste0('the ', category, ' zone of ', roi) else roi
}

# Percent change in words, e.g. "about 15% more"
change_words <- function(pct, more = 'more', fewer = 'fewer') {
  if (is.na(pct)) return('no change could be computed')
  if (abs(pct) < 1) return('about the same')
  paste0('about ', round(abs(pct)), '% ', if (pct > 0) more else fewer)
}

# Each later period against the first, e.g. "12.9 in 1975-1995 and 14.8 in
# 2000-2020, about 15% more". pct = FALSE leaves out the percent change.
compare_periods <- function(values, period, unit = '', more = 'more', fewer = 'fewer', pct = TRUE) {
  out <- paste0(values[1], unit, ' in ', period_years(period[1]))
  for (j in seq_along(values)[-1]) {
    out <- paste0(out, ' and ', values[j], unit, ' in ', period_years(period[j]))
    if (pct) out <- paste0(out, ', ', change_words(100 * (values[j] - values[1]) / values[1], more, fewer))
  }
  out
}

# Added under every figure that compares periods
trend_note <- function() {
  if (nrow(periods) >= 2) 'Both periods are scored with the same 1991\u20132020 fit, so the change compares two periods; it is not a trend.' else NULL
}

write_interpretation <- function(lines, template) {
  dir.create(file.path(fig.dir, template, 'Tables'), recursive = TRUE, showWarnings = FALSE)
  writeLines(lines, file.path(fig.dir, template, 'Tables/Interpretation.txt'), useBytes = TRUE)
}

# Footnote text for a figure: the sentences wrapped to the figure width, and the
# extra height (inches) the figure needs to fit them
figure_caption <- function(lines, width_in) {
  wrapped <- unlist(lapply(lines, strwrap, width = floor(width_in * 15)))
  list(text = paste(wrapped, collapse = '
'), height = 0.16 * length(wrapped) + 0.1)
}

caption_theme <- function() {
  theme(text = element_text(family = 'mono'), # same font as the axis titles
        plot.caption = element_text(hjust = 0, size = 8, color = '#333333'),
        plot.caption.position = 'plot')
}

# CMIP6 projection figures -------------------------------------------------------
# Adapted from the team's CMIP6 functions (projection_graph, difference_graph,
# model_agreement_direction in the 54_Argentina Functions.R). Same layout: ERA5
# baseline as a point, each future period and scenario as a crossbar (median,
# 2.5% to 97.5% across the models), period and scenario written above it. Here
# the data frame is passed in rather than read from the global environment, the
# look is drought_theme(), and the panels come from a `facets` formula, so one
# figure can hold all four drought statistics.

# One colour per bar: ERA5 baseline, then each future period and scenario
cmip_colors_discrete <- c('ERA5' = '#2c7fb8',
                          '2035|SSP2-4.5' = '#fdb863', '2035|SSP5-8.5' = '#e66101',
                          '2060|SSP2-4.5' = '#d6604d', '2060|SSP5-8.5' = '#b2182b')

# dataframe: one row per bar, with columns period (factor), scenario ('ERA5' for
# the baseline), group (a name of cmip_colors_discrete), the value columns, and
# the facet columns. Value columns are given unquoted, as in the team version.
projection_graph <- function(dataframe, y_val, y_min, y_max, y_lab, facets, y_lab_type = '') {
  base <- dataframe %>% filter(scenario == 'ERA5')
  fut <- dataframe %>% filter(scenario != 'ERA5')
  ggplot() +
    geom_point(data = base, aes(x = period, y = {{ y_val }}, color = group), size = 5) +
    geom_crossbar(data = fut,
                  aes(x = period, y = {{ y_val }}, ymin = {{ y_min }}, ymax = {{ y_max }},
                      color = group, fill = group, group = group),
                  width = 0.5, alpha = 0.5, position = position_dodge(0.8)) +
    geom_text(data = base, aes(x = period, y = {{ y_val }}, label = 'ERA5', color = group),
              vjust = -1.2, family = 'mono', size = 3) +
    geom_text(data = fut, aes(x = period, y = {{ y_max }}, label = scenario, color = group, group = group),
              position = position_dodge(0.8), vjust = -0.5, family = 'mono', size = 3) +
    facet_grid(facets, scales = 'free_y') +
    scale_color_manual(values = cmip_colors_discrete) +
    scale_fill_manual(values = cmip_colors_discrete) +
    scale_y_continuous(labels = ~ paste0(.x, y_lab_type), expand = expansion(mult = c(0.05, 0.2))) +
    labs(x = 'Time Period', y = y_lab) +
    drought_theme() +
    theme(legend.position = 'none')
}

# Change from the baseline: crossbars only, with a line at no change (yint)
difference_graph <- function(dataframe, y_val, y_min, y_max, y_lab, facets, yint = 0, y_lab_type = '') {
  ggplot(dataframe) +
    geom_hline(yintercept = yint, color = '#636363') +
    geom_crossbar(aes(x = period, y = {{ y_val }}, ymin = {{ y_min }}, ymax = {{ y_max }},
                      color = group, fill = group, group = group),
                  width = 0.5, alpha = 0.5, position = position_dodge(0.8)) +
    geom_text(aes(x = period, y = {{ y_max }}, label = scenario, color = group, group = group),
              position = position_dodge(0.8), vjust = -0.5, family = 'mono', size = 3) +
    facet_grid(facets, scales = 'free_y') +
    scale_color_manual(values = cmip_colors_discrete) +
    scale_fill_manual(values = cmip_colors_discrete) +
    scale_y_continuous(labels = ~ paste0(.x, y_lab_type), expand = expansion(mult = c(0.05, 0.2))) +
    labs(x = 'Time Period', y = y_lab) +
    drought_theme() +
    theme(legend.position = 'none')
}

# Per pixel, how many models show an increase (metric above thresh: 1 for a
# ratio, 0 for a difference). The team's seven classes are counts out of 17
# models; here they are the same shares of however many models are present, so
# with 17 models the classes are identical to the team's.
agreement_levels <- c('All Agree - Increase', 'Most Agree - Increase', 'Slightly more indicate increase',
                      '50-50', 'Slightly more indicate decrease', 'Most Agree - Decrease', 'All Agree - Decrease')
agreement_colors <- c('All Agree - Decrease' = '#BB0103', 'Most Agree - Decrease' = '#ff5e3f',
                      'Slightly more indicate decrease' = '#ffa47d', '50-50' = '#FFFFFF',
                      'Slightly more indicate increase' = '#E7F9FF', 'Most Agree - Increase' = '#8F88D2',
                      'All Agree - Increase' = '#1207A3')

model_agreement_direction <- function(dataframe, metric, thresh, title, facets) {
  agree <- dataframe %>%
    group_by(x, y, period, scenario) %>%
    summarize(model_pos = sum({{ metric }} > thresh, na.rm = TRUE),
              n_models = sum(!is.na({{ metric }})), .groups = 'drop') %>%
    mutate(k = model_pos * 17 / n_models, # count on the team's 17-model scale
           bins = case_when(k <= 1 ~ 'All Agree - Decrease',
                            k <= 4 ~ 'Most Agree - Decrease',
                            k <= 7 ~ 'Slightly more indicate decrease',
                            k <= 9 ~ '50-50',
                            k <= 12 ~ 'Slightly more indicate increase',
                            k <= 15 ~ 'Most Agree - Increase',
                            TRUE ~ 'All Agree - Increase'),
           bins = factor(bins, levels = agreement_levels))
  ggplot(agree) +
    geom_raster(aes(x = x, y = y, fill = bins)) +
    geom_spatvector(data = shapefile_proj, fill = 'transparent', color = 'gray20') +
    zone_layer + # zone borders, when zones are set
    facet_grid(facets) +
    scale_fill_manual(values = agreement_colors, limits = rev(agreement_levels), drop = FALSE) +
    labs(fill = 'Model\nAgreement', title = title, x = '', y = '') +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}
