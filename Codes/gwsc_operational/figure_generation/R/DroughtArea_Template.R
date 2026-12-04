#Templates
#Drought Area
#Last Updated December 4, 2026

#This script plots the share of the area in drought each month. A location is in
#drought when its index value is below the drought threshold.

#Inputs:
# ERA5 SPI-3 and SPI-12 in tabular format (spi_results.parquet)
# from the ERA5 pipeline job, step 01_v2_SPI
# insert your project information in Drought.yaml

#Outputs:
# time series of the percent of locations in drought, one panel per index,
# with each period in Drought.yaml shaded (currently 1985 = 1975-1995 and 2010 = 2000-2020)

#Project Specific Notes:
#

# File Structure -----------------------------
#Create folders for figure outputs
dir.create(file.path(fig.dir, "DroughtArea/PDF"),recursive = TRUE)
dir.create(file.path(fig.dir, "DroughtArea/PNG"),recursive = TRUE)
dir.create(file.path(fig.dir, "DroughtArea/Tables"),recursive = TRUE)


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

#percent of locations below the threshold each month
era5_area <- era5_spi %>%
  select(x, y, year, month, spi3, spi12, all_of(category_names)) %>%
  pivot_longer(c(spi3, spi12), names_to = 'index', values_to = 'value') %>%
  filter(!is.na(value)) %>%
  mutate(config_id = recode(index, spi3 = 'S3-T-050', spi12 = 'S12-T-050'),
         date = as.Date(paste(year, month, "01", sep = "-"))) %>%
  filter(config_id %in% configs) %>%
  group_by(config_id, date, across(all_of(category_names))) %>%
  summarize(pct_area = 100 * mean(value < drought.threshold), .groups = 'drop') %>%
  label_configs()

write.csv(era5_area, file.path(fig.dir, 'DroughtArea/Tables/DroughtArea_monthly.csv'), row.names = FALSE)

period_shading <- periods %>%
  mutate(period = factor(period, levels = periods$period),
         start = as.Date(paste0(start_year, "-01-01")),
         end = as.Date(paste0(end_year, "-12-31")))


# Interpretation ---------------------------------
# One sentence per panel, filled in from this run's numbers.

area.lines <- c()
for (cat.value in unique(era5_area[[category_name]])) {
  a <- era5_area %>% filter(.data[[category_name]] == cat.value)
  term <- config_terms[[as.character(a$config[1])]]
  place <- place_name(cat.value)
  by.period <- a %>% add_period(year(date)) %>% filter(!is.na(period)) %>%
    group_by(period) %>% summarize(mean_pct = round(mean(pct_area)), .groups = 'drop') %>% arrange(period)
  top <- a %>% slice_max(pct_area, n = 1, with_ties = FALSE)
  area.lines <- c(area.lines, paste0(
    'In an average month, the share of ', place, ' in ', term, ' drought (index below ', drought.threshold, ') was ',
    compare_periods(by.period$mean_pct, by.period$period, '%', pct = FALSE), '. The largest share was ',
    round(top$pct_area), '%, in ', format(top$date, '%B %Y'), '.'))
}
write_interpretation(area.lines, 'DroughtArea')
area.caption <- figure_caption(area.lines, 11)


# Graph Visualizations ---------------------------------

AreaTS <- ggplot() +
  geom_rect(data = period_shading, aes(xmin = start, xmax = end, ymin = -Inf, ymax = Inf, fill = period), alpha = 0.12) +
  geom_line(data = era5_area, aes(x = date, y = pct_area), color = drought_colors_discrete[2], linewidth = 0.3) +
  facet_wrap(vars(.data[[cat.facet]]), ncol = 1) + # one panel per index, or per zone
  scale_fill_manual(values = period_colors_discrete) +
  labs(x = 'Date', y = 'Area in Drought (%)', fill = 'Period',
       title = if (by.zone) as.character(unique(era5_area$config)) else NULL,
       caption = area.caption$text) +
  drought_theme() +
  caption_theme()

ggsave(file.path(fig.dir, 'DroughtArea/PDF/DroughtArea_TimeSeries.pdf'), AreaTS, height = ts.height + area.caption$height, width = 11, units = 'in', bg = "transparent")
ggsave(file.path(fig.dir, 'DroughtArea/PNG/DroughtArea_TimeSeries.png'), AreaTS, height = ts.height + area.caption$height, width = 11, units = 'in', dpi = 300, bg = "transparent")
