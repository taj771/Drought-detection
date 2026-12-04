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
