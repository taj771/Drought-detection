#Templates
#NMME Outlook
#Last Updated December 4, 2026

#This script plots the country-mean SPI as one bar per month: the last 12
#observed months, then the 12-month NMME forecast that follows. Bars below the
#drought threshold are coloured as drought. Forecast bars show the multi-model
#mean (MME), with an error bar from the lowest to the highest model that month,
#and lighter colours so they stand apart from the observed months. The label
#above each forecast month counts how many of the models put the country below
#the drought threshold.

#Inputs:
# NMME figure table (nmme/<YYYYMM>/figure_table.parquet)
# from the ERA5 pipeline job, step A6_figure_table. The newest forecast issue is used.
# insert your project information in Drought.yaml

#Outputs:
# bar chart of observed and forecast SPI for one index, saved as PDF
# (Figures/<index>/NMMEOutlook/PDF) and PNG (Figures/<index>/NMMEOutlook/PNG)

#Project Specific Notes:
# With zones (pixel_zones.parquet on the Volume), A6 writes one series per zone
# and this figure draws one panel per zone; the mean is then the zone mean.
# The model count is a count, not a probability: five models are too few to
# turn into a percentage chance. For the same reason the error bar shows the
# full range of the models rather than a standard deviation.

# File Structure -----------------------------
#Create folders for figure outputs
dir.create(file.path(fig.dir, "NMMEOutlook/PDF"),recursive = TRUE)
dir.create(file.path(fig.dir, "NMMEOutlook/PNG"),recursive = TRUE)


# Data Acquisition ---------------------------------------
# Pull in data from Databricks. Issue folders are named YYYYMM; only the newest
# one is read.
issue.folders <- DBI::dbGetQuery(sc, paste0("LIST '", volume.path, "/nmme/'"))$name
issue.folders <- sub('/$', '', issue.folders)
issue.folders <- issue.folders[grepl('^[0-9]{6}$', issue.folders)]
if (length(issue.folders) == 0) stop(paste0("No NMME issue folders in ", volume.path, "/nmme/"))
newest.issue <- max(issue.folders)
nmme_table <- spark_read_parquet(sc, name = 'nmme_table', path = paste0(volume.path, '/nmme/', newest.issue, '/figure_table.parquet'), memory = FALSE)

# Collect data into R Session
nmme_table <- collect(nmme_table)

# Dates arrive as date-times; as.Date keeps the forecast start on the 1st of the
# month whatever the local time zone
nmme_table <- nmme_table %>%
  filter(issue == max(issue)) %>%
  mutate(date = as.Date(date))

# The table's threshold must be the one in Drought.yaml, or the bar colours and
# the "models below" labels would use two different thresholds
table.threshold <- unique(nmme_table$threshold)
if (length(table.threshold) != 1 || !isTRUE(all.equal(table.threshold, drought.threshold))) {
  stop(paste0("NMME figure table threshold (", paste(table.threshold, collapse = ', '),
              ") does not match Drought.yaml threshold (", drought.threshold,
              "). Change THRESHOLD in A6_figure_table.py or the yaml so they agree."))
}
# The issue month comes from the issue column (e.g. 202610), not the first
# forecast row: when ERA5 already holds the issue month, A2 keeps the observed
# month and the forecast starts one month later.
issue.month <- make_date(max(nmme_table$issue) %/% 100, max(nmme_table$issue) %% 100, 1)
first.forecast <- min(nmme_table$date[nmme_table$source == 'forecast'])

# The table must be split the same way as the other figures: by zone when the
# zone lookup exists, one series for the country otherwise. A mismatch means A6
# ran before (or without) step 00's zone lookup.
# Tables written before zones were added have no zone column; for a run that is
# not split by zone, that one series is the whole country.
if (!'zone' %in% names(nmme_table) && !by.zone) nmme_table$zone <- nmme_table$country
nmme.zones <- sort(unique(nmme_table$zone))
want.zones <- sort(unique(as.character(cat.var[[category_name]])))
if (!identical(nmme.zones, want.zones)) {
  stop(paste0("NMME figure table zones (", paste(nmme.zones, collapse = ', '),
              ") do not match the zones of the other figures (", paste(want.zones, collapse = ', '),
              "). Rerun A6_figure_table after step 00."))
}
nmme_table <- nmme_table %>% select(-country) %>% rename(!!category_name := zone)


## Data Aggregation-------

# Name each scale after its drought configuration, so it shares labels with the
# other templates, and keep the configurations chosen in Drought.yaml
nmme_outlook <- nmme_table %>%
  mutate(config_id = paste0('S', spi_scale, '-T-', sprintf('%03d', round(abs(threshold) * 100)))) %>%
  filter(config_id %in% configs) %>%
  label_configs()

# Every configuration asked for in Drought.yaml must be in the table
missing.configs <- setdiff(configs, unique(nmme_outlook$config_id))
if (length(missing.configs) > 0) {
  stop(paste0("No NMME rows for ", paste(missing.configs, collapse = ', '),
              ". A6_figure_table.py writes SPI-3 and SPI-12 only."))
}

# Lowest and highest model each forecast month (the MME is not one of the models)
nmme_range <- nmme_outlook %>%
  filter(source == 'forecast', model != 'MME') %>%
  group_by(config, date, across(all_of(category_names))) %>%
  summarize(min_spi = min(spi), max_spi = max(spi), .groups = 'drop')

# One bar per month: observed ERA5, then the MME forecast. Each bar is coloured
# by whether it is below the threshold, in a darker shade when observed.
bar_levels <- c('Observed, drought', 'Observed, no drought',
                'Forecast, drought', 'Forecast, no drought')
nmme_bars <- nmme_outlook %>%
  filter(source == 'observed' | model == 'MME') %>%
  mutate(bar_type = paste0(ifelse(source == 'observed', 'Observed', 'Forecast'), ', ',
                           ifelse(spi < drought.threshold, 'drought', 'no drought')),
         bar_type = factor(bar_type, levels = bar_levels)) %>%
  left_join(nmme_range, by = c('config', 'date', category_names))

# How many models are below the threshold, shown above each forecast month
nmme_count <- nmme_bars %>%
  filter(source == 'forecast') %>%
  mutate(label = paste0(n_members_below, '/', n_members))


# Interpretation ---------------------------------
# One sentence per panel, filled in from this run's numbers, then the key to
# the figure.

nmme.lines <- c()
for (cat.value in unique(nmme_bars[[category_name]])) {
  b <- nmme_bars %>% filter(.data[[category_name]] == cat.value) %>% arrange(date)
  term <- config_terms[[as.character(b$config[1])]]
  obs <- b %>% filter(source == 'observed') %>% slice_max(date, n = 1, with_ties = FALSE)
  fc <- b %>% filter(source == 'forecast')
  first.fc <- fc %>% slice_min(date, n = 1, with_ties = FALSE)
  nmme.lines <- c(nmme.lines, paste0(
    'The mean ', term, ' value for ', place_name(cat.value), ' was ', round(obs$spi, 2), ' in ',
    format(obs$date, '%B %Y'), if (obs$spi < drought.threshold) ' (in drought)' else ' (not in drought)',
    '. The forecast model mean is below ', drought.threshold, ' in ', sum(fc$spi < drought.threshold), ' of the next ',
    nrow(fc), ' months; in ', format(first.fc$date, '%B %Y'), ', ', first.fc$n_members_below, ' of ',
    first.fc$n_members, ' models are below ', drought.threshold, '.'))
}
nmme.key <- paste0('NMME forecast issued ', format(issue.month, '%B %Y'),
                   '. Forecast bars: mean of the models; error bars: lowest to highest model; ',
                   'labels: models below ', drought.threshold, '.')
write_interpretation(c(nmme.lines, nmme.key), 'NMMEOutlook')
nmme.caption <- figure_caption(c(nmme.lines, nmme.key), 9)


# Graph Visualizations ---------------------------------

bar_colors <- c('Observed, drought' = drought_colors_discrete[2],
                'Observed, no drought' = drought_colors_discrete[1],
                'Forecast, drought' = lighten(drought_colors_discrete[2], 0.5),
                'Forecast, no drought' = lighten(drought_colors_discrete[1], 0.5))

Outlook <- ggplot(nmme_bars, aes(x = date, y = spi)) +
  geom_col(aes(fill = bar_type), width = 25) +
  geom_errorbar(data = nmme_count, aes(ymin = min_spi, ymax = max_spi), width = 10, color = "#252525", linewidth = 0.4) +
  geom_hline(yintercept = 0, color = "#636363") +
  geom_hline(yintercept = drought.threshold, linetype = 'dashed', color = "#636363") +
  geom_vline(xintercept = first.forecast - 15, color = "#636363") +
  geom_text(data = nmme_count, aes(y = Inf, label = label), vjust = 1.2, size = 2.8, color = "#636363") +
  facet_wrap(vars(.data[[cat.facet]]), ncol = 1) + # one panel per index, or per zone
  scale_fill_manual(values = bar_colors, drop = FALSE) +
  scale_x_date(date_breaks = '3 months', date_labels = '%b\n%Y') +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.2))) +
  labs(x = 'Date', y = if (by.zone) 'Index Value (zone mean)' else 'Index Value (country mean)', fill = '',
       title = if (by.zone) as.character(unique(nmme_bars$config)) else NULL,
       caption = nmme.caption$text) +
  drought_theme() +
  caption_theme()

ggsave(file.path(fig.dir, 'NMMEOutlook/PDF/NMMEOutlook.pdf'), Outlook, height = ts.height + nmme.caption$height, width = 9, units = 'in', bg = "transparent")
ggsave(file.path(fig.dir, 'NMMEOutlook/PNG/NMMEOutlook.png'), Outlook, height = ts.height + nmme.caption$height, width = 9, units = 'in', dpi = 300, bg = "transparent")
