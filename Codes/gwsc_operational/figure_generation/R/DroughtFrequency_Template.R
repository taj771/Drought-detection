#Templates
#Drought Frequency
#Last Updated December 4, 2026

#This script maps how many droughts start per decade at each location, for each
#period in Drought.yaml (currently 1985 = 1975-1995 and 2010 = 2000-2020). A drought counts in
#the period its first month falls in.

#Inputs:
# ERA5 drought events in tabular format (all_drought_events.parquet)
# from the ERA5 pipeline job, step 03_v2_Drought_Detection
# insert your project information in Drought.yaml

#Outputs:
# maps of droughts per decade for each period,
# bar graph of the median droughts per decade, table of the medians,
# table of the percent change from the first period

#Project Specific Notes:
#

# File Structure -----------------------------
#Create folders for figure outputs
dir.create(file.path(fig.dir, "DroughtFrequency/PDF"),recursive = TRUE)
dir.create(file.path(fig.dir, "DroughtFrequency/PNG"),recursive = TRUE)
dir.create(file.path(fig.dir, "DroughtFrequency/Tables"),recursive = TRUE)


# Data Acquisition ---------------------------------------
# Pull in data from Databricks
era5_events <- spark_read_parquet(sc, name = 'era5_events', path = paste0(volume.path, '/all_drought_events.parquet'), memory = FALSE)

# Collect data into R Session
era5_events <- collect(era5_events)


# Join to Categorical Variable ------------------------
era5_events <- era5_events %>%
  select(-country) %>%
  inner_join(cat.var, by=c("x","y")) # pixels outside every zone drop out


## Data Aggregation-------

#count droughts per location in each period, keeping locations with no droughts as zero
era5_freq <- era5_events %>%
  filter(config_id %in% configs) %>%
  add_period(event_year) %>%
  filter(!is.na(period)) %>%
  count(config_id, period, x, y, name = 'n_events')

era5_freq <- cat.var %>%
  cross_join(expand_grid(config_id = configs, period = factor(periods$period, levels = periods$period))) %>%
  left_join(era5_freq, by = c("config_id", "period", "x", "y")) %>%
  mutate(n_years = (periods$end_year - periods$start_year + 1)[match(period, periods$period)],
         n_events = replace_na(n_events, 0),
         events_per_decade = 10 * n_events / n_years) %>%
  label_configs()

#median across locations
era5_freq_median <- era5_freq %>%
  group_by(config, period, across(all_of(category_names))) %>%
  summarize(median_events_per_decade = round(median(events_per_decade), 1), .groups = 'drop')

write.csv(era5_freq_median, file.path(fig.dir, 'DroughtFrequency/Tables/DroughtFrequency_median.csv'), row.names = FALSE)

#percent change in median droughts per decade from the first period to each later one.
#Both periods are scored with the same 1991-2020 fit, so this compares the two
#periods; it is not a trend.
if (nrow(periods) >= 2) {
  era5_freq_change <- era5_freq_median %>%
    group_by(config, across(all_of(category_names))) %>%
    arrange(period, .by_group = TRUE) %>%
    mutate(first_period = first(period),
           first_median = first(median_events_per_decade),
           pct_change = round(100 * (median_events_per_decade - first_median) / first_median, 1)) %>%
    filter(period != first_period) %>%
    ungroup()
  write.csv(era5_freq_change, file.path(fig.dir, 'DroughtFrequency/Tables/DroughtFrequency_change.csv'), row.names = FALSE)
}


# One map per period, side by side; add width per extra period
map.width <- 1 + 3 * nrow(periods)


# Interpretation ---------------------------------
# One sentence per figure, filled in from this run's numbers.

bar.lines <- c()
map.lines <- c()
for (cat.value in unique(era5_freq_median[[category_name]])) {
  m <- era5_freq_median %>% filter(.data[[category_name]] == cat.value) %>% arrange(period)
  f <- era5_freq %>% filter(.data[[category_name]] == cat.value)
  term <- config_terms[[as.character(m$config[1])]]
  place <- place_name(cat.value)

  # Bar graph: typical grid square, first period against each later one
  bar <- paste0('Bar graph: A typical grid square in ', place, ' had ', m$median_events_per_decade[1], ' ',
                term, ' droughts per decade in ', period_years(m$period[1]))
  if (nrow(m) >= 2) {
    for (j in 2:nrow(m)) {
      pct <- 100 * (m$median_events_per_decade[j] - m$median_events_per_decade[1]) / m$median_events_per_decade[1]
      bar <- paste0(bar, ' and ', m$median_events_per_decade[j], ' in ', period_years(m$period[j]),
                    ', ', change_words(pct))
    }
  }
  bar <- paste0(bar, '.')

  # Map: spread across grid squares in each period (middle half)
  spread <- f %>% group_by(period) %>%
    summarize(q25 = round(quantile(events_per_decade, 0.25), 1),
              q75 = round(quantile(events_per_decade, 0.75), 1), .groups = 'drop') %>%
    arrange(period)
  ranges <- paste0('between ', spread$q25, ' and ', spread$q75)
  map <- paste0('Map: Each grid square shows its own count. Half of the grid squares in ', place, ' had ',
                ranges[1], ' ', term, ' droughts per decade in ', period_years(spread$period[1]))
  if (nrow(spread) >= 2) {
    map <- paste0(map, ', and ', paste0(ranges[-1], ' in ', period_years(spread$period[-1]), collapse = ', and '))
  }
  map <- paste0(map, '.')

  bar.lines <- c(bar.lines, bar)
  map.lines <- c(map.lines, map)
}
trend.note <- if (nrow(periods) >= 2) 'Both periods are scored with the same 1991–2020 fit, so the change compares two periods; it is not a trend.' else NULL
write_interpretation(c(bar.lines, map.lines, trend.note), 'DroughtFrequency')

# Footnotes under the figures: the same sentences, without the "Bar graph:"/"Map:" tag
map.caption <- figure_caption(c(sub('^Map: ', '', map.lines), trend.note), map.width)
bar.caption <- figure_caption(c(sub('^Bar graph: ', '', bar.lines), trend.note), box.width)


# Raster Visualizations ---------------------------------

FreqMap <- ggplot() +
  geom_raster(data = era5_freq, aes(x = x, y = y, fill = events_per_decade)) +
  geom_spatvector(data = shapefile_proj, fill = 'transparent', color = 'gray20') +
  zone_layer + # zone borders, when zones are set
  facet_grid(config ~ period) + # periods side by side (one index per figure)
  scale_fill_continuous_sequential(pal = 'OrRd') +
  labs(title = paste0("Droughts per decade, threshold ", drought.threshold), fill = 'Droughts\nper decade', x = "", y = "",
       caption = map.caption$text) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  caption_theme()

ggsave(file.path(fig.dir, 'DroughtFrequency/PDF/DroughtFrequency_Map.pdf'), FreqMap, height = 5.5 + map.caption$height, width = map.width, units = 'in', bg = "transparent")
ggsave(file.path(fig.dir, 'DroughtFrequency/PNG/DroughtFrequency_Map.png'), FreqMap, height = 5.5 + map.caption$height, width = map.width, units = 'in', dpi = 300, bg = "transparent")


# Graph Visualizations ---------------------------------

FreqBar <- ggplot(era5_freq_median, aes(x = .data[[cat.x]], y = median_events_per_decade, fill = period)) +
  geom_col(position = position_dodge(0.8), width = 0.7) +
  geom_text(aes(label = median_events_per_decade, color = period), position = position_dodge(0.8), vjust = -0.5, family = "mono") +
  scale_fill_manual(values = period_colors_discrete) +
  scale_color_manual(values = period_colors_discrete, guide = 'none') +
  labs(x = cat.x.lab, y = 'Droughts per Decade (median)', fill = 'Period',
       title = if (by.zone) as.character(unique(era5_freq_median$config)) else NULL,
       caption = bar.caption$text) +
  drought_theme() +
  caption_theme()

ggsave(file.path(fig.dir, 'DroughtFrequency/PDF/DroughtFrequency_Bar.pdf'), FreqBar, height = 4 + bar.caption$height, width = box.width, units = 'in', bg = "transparent")
ggsave(file.path(fig.dir, 'DroughtFrequency/PNG/DroughtFrequency_Bar.png'), FreqBar, height = 4 + bar.caption$height, width = box.width, units = 'in', dpi = 300, bg = "transparent")

