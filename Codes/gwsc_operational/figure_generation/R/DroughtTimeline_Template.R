#Templates
#Drought Timeline
#Last Updated December 4, 2026

#This script plots the median index value across all locations each month, with
#months below the drought threshold shown in drought colour.

#Inputs:
# ERA5 SPI-3 and SPI-12 in tabular format (spi_results.parquet)
# from the ERA5 pipeline job, step 01_v2_SPI
# insert your project information in Drought.yaml

#Outputs:
# bar time series of the median SPI-3 and SPI-12, one panel per index

#Project Specific Notes:
#

# File Structure -----------------------------
#Create folders for figure outputs
dir.create(file.path(fig.dir, "DroughtTimeline/PDF"),recursive = TRUE)
dir.create(file.path(fig.dir, "DroughtTimeline/PNG"),recursive = TRUE)


# Data Acquisition ---------------------------------------
# Pull in data from Databricks
era5_spi <- spark_read_parquet(sc, name = 'era5_spi', path = paste0(volume.path, '/spi_results.parquet'), memory = FALSE)

# Collect data into R Session
era5_spi <- collect(era5_spi)


# Join to Categorical Variable ------------------------
era5_spi <- era5_spi %>%
  select(-country) %>%
  inner_join(cat.var, by=c("x","y")) # pixels outside every zone drop out


## Data Aggregation-------

#median index value across locations each month
era5_timeline <- era5_spi %>%
  select(x, y, year, month, spi3, spi12, all_of(category_names)) %>%
  pivot_longer(c(spi3, spi12), names_to = 'index', values_to = 'value') %>%
  filter(!is.na(value)) %>%
  mutate(config_id = recode(index, spi3 = 'S3-T-050', spi12 = 'S12-T-050'),
         date = as.Date(paste(year, month, "01", sep = "-"))) %>%
  filter(config_id %in% configs) %>%
  group_by(config_id, date, across(all_of(category_names))) %>%
  summarize(median_value = median(value), .groups = 'drop') %>%
  mutate(in_drought = factor(median_value < drought.threshold, levels = c(FALSE, TRUE))) %>%
  label_configs()


# Interpretation ---------------------------------
# One sentence per panel, filled in from this run's numbers.

time.lines <- c()
for (cat.value in unique(era5_timeline[[category_name]])) {
  t <- era5_timeline %>% filter(.data[[category_name]] == cat.value)
  term <- config_terms[[as.character(t$config[1])]]
  place <- place_name(cat.value)
  by.period <- t %>% add_period(year(date)) %>% filter(!is.na(period)) %>%
    group_by(period) %>% summarize(pct_months = round(100 * mean(median_value < drought.threshold)), .groups = 'drop') %>%
    arrange(period)
  last <- t %>% slice_max(date, n = 1, with_ties = FALSE)
  time.lines <- c(time.lines, paste0(
    'The median ', term, ' value across ', place, ' was below ', drought.threshold, ' (in drought) in ',
    compare_periods(by.period$pct_months, by.period$period, '% of months', pct = FALSE), '. In the latest month, ',
    format(last$date, '%B %Y'), ', it was ', round(last$median_value, 2),
    if (last$median_value < drought.threshold) ' (in drought).' else ' (not in drought).'))
}
write_interpretation(time.lines, 'DroughtTimeline')
time.caption <- figure_caption(time.lines, 11)


# Graph Visualizations ---------------------------------

Timeline <- ggplot(era5_timeline, aes(x = date, y = median_value, fill = in_drought)) +
  geom_col(width = 27) +
  geom_hline(yintercept = drought.threshold, linetype = 'dashed', color = "#636363") +
  facet_wrap(vars(.data[[cat.facet]]), ncol = 1) + # one panel per index, or per zone
  scale_fill_manual(values = c('FALSE' = drought_colors_discrete[1], 'TRUE' = drought_colors_discrete[2]),
                    labels = c('FALSE' = 'Not in drought', 'TRUE' = 'In drought'), drop = FALSE) +
  labs(x = 'Date', y = 'Index Value (median)', fill = '',
       title = if (by.zone) as.character(unique(era5_timeline$config)) else NULL,
       caption = time.caption$text) +
  drought_theme() +
  caption_theme()

ggsave(file.path(fig.dir, 'DroughtTimeline/PDF/DroughtTimeline.pdf'), Timeline, height = ts.height + time.caption$height, width = 11, units = 'in', bg = "transparent")
ggsave(file.path(fig.dir, 'DroughtTimeline/PNG/DroughtTimeline.png'), Timeline, height = ts.height + time.caption$height, width = 11, units = 'in', dpi = 300, bg = "transparent")
