#Templates
#CMIP6 Projection
#Last Updated December 4, 2026

#This script shows how drought is projected to change by mid-century, from the
#17 CMIP6 models, for one drought index. Four drought statistics are shown:
#droughts per decade, drought length, share of months in drought, and the mean
#peak index value of a drought. Each is shown for ERA5 in 2000-2020 and for
#two future periods (2035 = 2025-2045, 2060 = 2050-2070) under two scenarios
#(SSP2-4.5 and SSP5-8.5).

#Inputs:
# CMIP6 projection summary (cmip6/cmip6_projection_summary.parquet) and
# change per pixel and model (cmip6/cmip6_change_pixel.parquet)
# from the CMIP6 pipeline, step C4_cmip6_projection
# insert your project information in Drought.yaml

#Outputs:
# projection graph: ERA5 2000-2020, then the model median with the 2.5% to
#   97.5% range across the models for each future period and scenario
# change graph: the same, as the change from 2000-2020 (percent, or a
#   difference for the peak index value)
# model agreement maps: per grid square, how many models project an increase
# tables of the projection and change, with and without KIOST-ESM

#Project Specific Notes:
# Change-factor (delta) method, as in the team's CMIP6 templates: each model's
# future is compared with its own 2000-2020, and that change is applied to the
# ERA5 2000-2020 value. Values are area means (the team's method), not the
# medians across grid squares used in the ERA5 figures, so the ERA5 baseline
# here can differ slightly from the DroughtFrequency and DroughtDuration tables.
# KIOST-ESM matches ERA5's rainfall pattern least well; the tables also give
# the result without it.

# File Structure -----------------------------
#Create folders for figure outputs
dir.create(file.path(fig.dir, "CMIP6Projection/PDF"),recursive = TRUE)
dir.create(file.path(fig.dir, "CMIP6Projection/PNG"),recursive = TRUE)
dir.create(file.path(fig.dir, "CMIP6Projection/Tables"),recursive = TRUE)


# Data Acquisition ---------------------------------------
# Pull in data from Databricks
cmip_summary <- spark_read_parquet(sc, name = 'cmip_summary', path = paste0(volume.path, '/cmip6/cmip6_projection_summary.parquet'), memory = FALSE)
cmip_pixel <- spark_read_parquet(sc, name = 'cmip_pixel', path = paste0(volume.path, '/cmip6/cmip6_change_pixel.parquet'), memory = FALSE)

# Collect data into R Session, only the configurations in this pass
cmip_summary <- cmip_summary %>% filter(config_id %in% !!configs) %>% collect()
cmip_pixel <- cmip_pixel %>% filter(config_id %in% !!configs) %>%
  select(model, scenario, x, y, config_id, window, stat, change, change_type) %>%
  collect()


# Join to Categorical Variable ------------------------
# The summary already holds one row per area: the country, and each zone when
# C4 found pixel_zones.parquet. Keep the rows that match this run's categories.
cmip_summary <- cmip_summary %>%
  filter(area_type == category_name) %>%
  rename(!!category_name := area)
want.areas <- sort(unique(as.character(cat.var[[category_name]])))
if (!identical(sort(unique(cmip_summary[[category_name]])), want.areas)) {
  stop(paste0("CMIP6 summary areas (", paste(sort(unique(cmip_summary[[category_name]])), collapse = ', '),
              ") do not match the other figures (", paste(want.areas, collapse = ', '),
              "). Rerun C4_cmip6_projection after step 00."))
}

cmip_pixel <- cmip_pixel %>%
  inner_join(cat.var %>% select(x, y, all_of(category_names)), by = c("x", "y")) # pixels outside every zone drop out


## Data Aggregation-------

# Labels: the C4 windows as periods, written like the Drought.yaml periods
cmip_periods <- c(base = '2010 (2000-2020)', near = '2035 (2025-2045)', far = '2060 (2050-2070)')
scenario_labels <- c(ssp245 = 'SSP2-4.5', ssp585 = 'SSP5-8.5')
stat_levels <- c('frequency', 'duration', 'time_in_drought', 'peak_spi')
stat_labels <- c(frequency = 'Droughts per decade', duration = 'Drought length (months)',
                 time_in_drought = 'Months in drought (%)', peak_spi = 'Peak index value')
change_labels <- c(frequency = 'Droughts per decade (% change)', duration = 'Drought length (% change)',
                   time_in_drought = 'Months in drought (% change)', peak_spi = 'Peak index value (difference)')

label_cmip <- function(dataframe) {
  dataframe %>%
    mutate(period = factor(cmip_periods[window], levels = cmip_periods),
           scenario = scenario_labels[scenario],
           group = paste0(substr(period, 1, 4), '|', scenario),
           stat = factor(stat, levels = stat_levels))
}

# Projection: ERA5 baseline (one row per area and statistic), then the model
# median and range for each future period and scenario
cmip_proj <- cmip_summary %>% filter(model_set == 'all') %>% label_cmip()
cmip_base <- cmip_proj %>%
  distinct(config_id, across(all_of(category_names)), stat, era5_base) %>%
  mutate(period = factor(cmip_periods[['base']], levels = cmip_periods),
         scenario = 'ERA5', group = 'ERA5', value = era5_base, lwr = NA_real_, upr = NA_real_)
cmip_proj_bars <- bind_rows(
  cmip_base,
  cmip_proj %>% mutate(value = proj_median, lwr = proj_q025, upr = proj_q975)) %>%
  mutate(stat_label = factor(stat_labels[as.character(stat)], levels = stat_labels)) %>%
  label_configs()

# Change: per model, the area mean of each grid square's change, then the median
# and 2.5% / 97.5% across the models. A ratio is shown as a percent change.
cmip_change_model <- cmip_pixel %>%
  group_by(model, scenario, config_id, window, stat, change_type, across(all_of(category_names))) %>%
  summarize(change = mean(change, na.rm = TRUE), .groups = 'drop') %>%
  mutate(change = if_else(change_type == 'ratio', 100 * (change - 1), change))
cmip_change <- cmip_change_model %>%
  group_by(scenario, config_id, window, stat, change_type, across(all_of(category_names))) %>%
  summarize(value = median(change), lwr = quantile(change, 0.025), upr = quantile(change, 0.975),
            n_models = n(), .groups = 'drop') %>%
  label_cmip() %>%
  mutate(stat_label = factor(change_labels[as.character(stat)], levels = change_labels)) %>%
  label_configs()

# Table: both model sets, rounded
cmip_table <- cmip_summary %>%
  label_cmip() %>%
  label_configs() %>%
  transmute(config, across(all_of(category_names)), stat, period, scenario, model_set, n_models,
            era5_2000_2020 = round(era5_base, 2), projected_median = round(proj_median, 2),
            projected_2.5pct = round(proj_q025, 2), projected_97.5pct = round(proj_q975, 2),
            models_up = n_up, models_down = n_down) %>%
  arrange(config, across(all_of(category_names)), stat, model_set, period, scenario)
write.csv(cmip_table, file.path(fig.dir, 'CMIP6Projection/Tables/CMIP6Projection.csv'), row.names = FALSE)
write.csv(cmip_change %>% select(config, all_of(category_names), stat, period, scenario, n_models,
                                 median_change = value, change_2.5pct = lwr, change_97.5pct = upr, change_type) %>%
            mutate(across(c(median_change, change_2.5pct, change_97.5pct), ~ round(.x, 2))),
          file.path(fig.dir, 'CMIP6Projection/Tables/CMIP6Change.csv'), row.names = FALSE)

# Panels: one row per statistic; one column per zone when zones are set
cmip.facets <- if (by.zone) as.formula(paste('stat_label ~', category_name)) else stat_label ~ .
cmip.width <- if (by.zone) 2 + 3 * cat.no else 7


# Interpretation ---------------------------------
# One sentence per area for droughts per decade and months in drought, by
# 2050-2070, then the key to the figures.

cmip.lines <- c()
for (cat.value in unique(cmip_proj[[category_name]])) {
  p <- cmip_proj %>% filter(.data[[category_name]] == cat.value, window == 'far')
  term <- config_terms[[as.character(label_configs(p)$config[1])]]
  f <- p %>% filter(stat == 'frequency') %>% arrange(scenario)
  t <- p %>% filter(stat == 'time_in_drought') %>% arrange(scenario)
  cmip.lines <- c(cmip.lines, paste0(
    'In ', place_name(cat.value), ', ERA5 had ', sprintf('%.1f', f$era5_base[1]), ' ', term,
    ' droughts per decade in 2000–2020. By 2050–2070 the model median is ',
    paste0(sprintf('%.1f', f$proj_median), ' under ', f$scenario, ' (', f$n_down, ' of ', f$n_models, ' models fewer)',
           collapse = ' and '),
    '. Months in drought: ', round(t$era5_base[1]), '% in ERA5, ',
    paste0(round(t$proj_median), '% under ', t$scenario, collapse = ' and '), '.'))
}
cmip.key <- paste0('Bars: median of the ', max(cmip_proj$n_models), ' models, with the 2.5% to 97.5% range across them. ',
                   "Each model's change from its own 2000–2020 is applied to ERA5 2000–2020; values are area means. ",
                   'SPI measures rainfall only: fewer rainfall droughts do not mean less water stress as temperatures rise.')
write_interpretation(c(cmip.lines, cmip.key), 'CMIP6Projection')
cmip.caption <- figure_caption(c(cmip.lines, cmip.key), cmip.width)


# Graph Visualizations ---------------------------------

cmip.title <- if (by.zone) as.character(unique(cmip_proj_bars$config)) else NULL

Projection <- projection_graph(cmip_proj_bars, value, lwr, upr, '', cmip.facets) +
  labs(title = cmip.title, caption = cmip.caption$text) +
  caption_theme()
ggsave(file.path(fig.dir, 'CMIP6Projection/PDF/CMIP6Projection.pdf'), Projection, height = 10 + cmip.caption$height, width = cmip.width, units = 'in', bg = "transparent")
ggsave(file.path(fig.dir, 'CMIP6Projection/PNG/CMIP6Projection.png'), Projection, height = 10 + cmip.caption$height, width = cmip.width, units = 'in', dpi = 300, bg = "transparent")

Change <- difference_graph(cmip_change, value, lwr, upr, 'Change from 2000–2020', cmip.facets) +
  labs(title = cmip.title, caption = figure_caption(cmip.key, cmip.width)$text) +
  caption_theme()
change.height <- 10 + figure_caption(cmip.key, cmip.width)$height
ggsave(file.path(fig.dir, 'CMIP6Projection/PDF/CMIP6Change.pdf'), Change, height = change.height, width = cmip.width, units = 'in', bg = "transparent")
ggsave(file.path(fig.dir, 'CMIP6Projection/PNG/CMIP6Change.png'), Change, height = change.height, width = cmip.width, units = 'in', dpi = 300, bg = "transparent")

# Model agreement maps, one per statistic: rows = future period, columns = scenario.
# All 17 models; a ratio above 1 or a difference above 0 counts as an increase.
# For the peak index value, an increase means milder droughts (closer to zero).
for (s in stat_levels) {
  d <- cmip_pixel %>% filter(stat == s) %>% label_cmip()
  thresh <- if (d$change_type[1] == 'ratio') 1 else 0
  Agreement <- model_agreement_direction(d, change, thresh,
                                         paste0(config_labels[[configs]], ': ', stat_labels[[s]]),
                                         period ~ scenario)
  ggsave(file.path(fig.dir, paste0('CMIP6Projection/PDF/CMIP6Agreement_', s, '.pdf')), Agreement, height = 7, width = 7, units = 'in', bg = "transparent")
  ggsave(file.path(fig.dir, paste0('CMIP6Projection/PNG/CMIP6Agreement_', s, '.png')), Agreement, height = 7, width = 7, units = 'in', dpi = 300, bg = "transparent")
}
