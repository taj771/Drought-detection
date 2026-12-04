#Templates
#Drought Duration and Peak
#Last Updated December 4, 2026

#This script shows how long droughts last and how dry they get at their peak,
#for each period in Drought.yaml (currently 1985 = 1975-1995 and 2010 = 2000-2020). A drought
#counts in the period its first month falls in.

#Inputs:
# ERA5 drought events in tabular format (all_drought_events.parquet)
# from the ERA5 pipeline job, step 03_v2_Drought_Detection
# insert your project information in Drought.yaml

#Outputs:
# box plots of mean drought duration and mean peak index per location,
# table of the medians across locations,
# interpretation sentences (Tables/Interpretation.txt, also under each figure)

#Project Specific Notes:
#

# File Structure -----------------------------
#Create folders for figure outputs
dir.create(file.path(fig.dir, "DroughtDuration/PDF"),recursive = TRUE)
dir.create(file.path(fig.dir, "DroughtDuration/PNG"),recursive = TRUE)
dir.create(file.path(fig.dir, "DroughtDuration/Tables"),recursive = TRUE)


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

#mean duration and peak of the droughts at each location in each period
era5_duration <- era5_events %>%
  filter(config_id %in% configs) %>%
  add_period(event_year) %>%
  filter(!is.na(period)) %>%
  group_by(config_id, period, x, y, across(all_of(category_names))) %>%
  summarize(mean_duration = mean(duration_months),
            mean_peak = mean(peak_index), .groups = 'drop') %>%
  label_configs()

#median across locations
era5_duration_median <- era5_duration %>%
  group_by(config, period, across(all_of(category_names))) %>%
  summarize(median_duration_months = round(median(mean_duration), 1),
            median_peak_index = round(median(mean_peak), 2), .groups = 'drop')

write.csv(era5_duration_median, file.path(fig.dir, 'DroughtDuration/Tables/DroughtDuration_median.csv'), row.names = FALSE)


# Interpretation ---------------------------------
# One sentence per figure, filled in from this run's numbers.

dur.lines <- c()
peak.lines <- c()
for (cat.value in unique(era5_duration_median[[category_name]])) {
  m <- era5_duration_median %>% filter(.data[[category_name]] == cat.value) %>% arrange(period)
  term <- config_terms[[as.character(m$config[1])]]
  place <- place_name(cat.value)
  dur.lines <- c(dur.lines, paste0(
    'In a typical grid square in ', place, ', ', term, ' droughts lasted ',
    compare_periods(m$median_duration_months, m$period, ' months', more = 'longer', fewer = 'shorter'), '.'))
  peak <- paste0('At their driest point, ', term, ' droughts in a typical grid square in ', place,
                 ' reached an index value of ', compare_periods(m$median_peak_index, m$period, pct = FALSE))
  if (nrow(m) >= 2) {
    peak <- paste0(peak, if (tail(m$median_peak_index, 1) < m$median_peak_index[1]) ', so drier' else
                   if (tail(m$median_peak_index, 1) > m$median_peak_index[1]) ', so less dry' else ', the same')
  }
  peak.lines <- c(peak.lines, paste0(peak, ' (lower is drier).'))
}
write_interpretation(c(paste('Duration box plot:', dur.lines), paste('Peak box plot:', peak.lines), trend_note()), 'DroughtDuration')
dur.caption <- figure_caption(c(dur.lines, trend_note()), box.width)
peak.caption <- figure_caption(c(peak.lines, trend_note()), box.width)


# Graph Visualizations ---------------------------------

DurationBox <- ggplot(era5_duration, aes(x = .data[[cat.x]], y = mean_duration, fill = period)) +
  geom_boxplot(position = position_dodge(0.8), width = 0.6, outlier.size = 0.8) +
  scale_fill_manual(values = period_colors_discrete) +
  labs(x = cat.x.lab, y = 'Drought Duration (months)', fill = 'Period',
       title = if (by.zone) as.character(unique(era5_duration$config)) else NULL,
       caption = dur.caption$text) +
  drought_theme() +
  caption_theme()

ggsave(file.path(fig.dir, 'DroughtDuration/PDF/DroughtDuration_Box.pdf'), DurationBox, height = 4 + dur.caption$height, width = box.width, units = 'in', bg = "transparent")
ggsave(file.path(fig.dir, 'DroughtDuration/PNG/DroughtDuration_Box.png'), DurationBox, height = 4 + dur.caption$height, width = box.width, units = 'in', dpi = 300, bg = "transparent")

PeakBox <- ggplot(era5_duration, aes(x = .data[[cat.x]], y = mean_peak, fill = period)) +
  geom_boxplot(position = position_dodge(0.8), width = 0.6, outlier.size = 0.8) +
  scale_fill_manual(values = period_colors_discrete) +
  labs(x = cat.x.lab, y = 'Peak Index Value (lower is drier)', fill = 'Period',
       title = if (by.zone) as.character(unique(era5_duration$config)) else NULL,
       caption = peak.caption$text) +
  drought_theme() +
  caption_theme()

ggsave(file.path(fig.dir, 'DroughtDuration/PDF/DroughtPeak_Box.pdf'), PeakBox, height = 4 + peak.caption$height, width = box.width, units = 'in', bg = "transparent")
ggsave(file.path(fig.dir, 'DroughtDuration/PNG/DroughtPeak_Box.png'), PeakBox, height = 4 + peak.caption$height, width = box.width, units = 'in', dpi = 300, bg = "transparent")
