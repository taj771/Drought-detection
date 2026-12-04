#SOURCE SCRIPT ------------------------------
# Fill in variables and run to generate standard outputs
# Note: comment out any analyses you wish to skip in the "#Source Templates" section

# Load necessary libraries -------------
library(here)
library(yaml)
library(sparklyr)
library(dplyr)
library(ggplot2)
library(colorspace)
library(tidyterra)
library(terra)
library(tidyr)
library(lubridate)
source(here('R/Functions.R'))

# create a spark connection -----------
sc <- spark_connect(
  cluster_id = Sys.getenv("DATABRICKS_CLUSTER_ID"),
  method = "databricks_connect"
)

# define project yaml file --------
job_config <- yaml::read_yaml(here("Drought.yaml"))

#Define color palettes
period_colors_discrete = c("#2c7fb8","#f95d6a") # one colour per period, in Drought.yaml order
drought_colors_discrete = c("#2c7fb8","#b73074") # wet / normal, drought

# Define project variables -----------------------------
roi <- job_config$project$roi # example: 'Benin', must match the COUNTRY the ERA5 pipeline job ran with
volume.path <- file.path(job_config$project$volume, roi) # folder on Databricks holding the pipeline outputs
configs <- unlist(job_config$drought_configs$value) # example: c('S3-T-050', 'S12-T-050')
drought.threshold <- job_config$drought_configs$threshold # example: -0.5

# One row per period in Drought.yaml, labelled with its years, e.g. '2010 (2000-2020)'
periods <- data.frame(start_year = sapply(job_config$periods, `[[`, 'start'),
                      end_year = sapply(job_config$periods, `[[`, 'end'))
periods$period <- paste0(sapply(job_config$periods, `[[`, 'name'),
                         ' (', periods$start_year, '-', periods$end_year, ')')

# One row per pixel with its category. With no zone lookup on the Volume this is
# every pixel of the SPI output, labelled with the country. When the pipeline job
# ran with ZONE_SHAPEFILE and ZONE_FIELD, step 00 wrote pixel_zones.parquet
# (x, y, country, zone) and every figure and table is split by zone. The NMME
# step A6 reads the same lookup, so the outlook is split the same way.
volume.files <- DBI::dbGetQuery(sc, paste0("LIST '", volume.path, "/'"))$name
volume.files <- sub('/$', '', volume.files)
zone_layer <- NULL # zone borders drawn on maps, only when zones are set
if (!'pixel_zones.parquet' %in% volume.files) {
  cat.var <- spark_read_parquet(sc, name = 'cat_var', path = paste0(volume.path, '/spi_results.parquet'), memory = FALSE)
  cat.var <- cat.var %>% distinct(x, y, country)
  cat.var <- collect(cat.var)
  category_name = 'country'
} else {
  cat.var <- spark_read_parquet(sc, name = 'cat_var', path = paste0(volume.path, '/pixel_zones.parquet'), memory = FALSE)
  cat.var <- collect(cat.var) %>% select(x, y, country, zone)
  category_name = 'zone'
  zone.counts <- table(cat.var$zone)
  message('Zones from pixel_zones.parquet: ',
          paste(names(zone.counts), zone.counts, sep = ' = ', collapse = ', '), ' pixels')
  small <- names(zone.counts)[zone.counts < 10]
  if (length(small) > 0) warning('Zones with fewer than 10 pixels, medians unstable: ', paste(small, collapse = ', '))
  # Zone borders on the maps: optional, from the same shapefile the job used
  zone.shp <- job_config$project$zone_shapefile
  if (!is.null(zone.shp) && zone.shp != '') {
    zones <- project(vect(here(zone.shp)), 'EPSG:4326')
    zone_layer <- geom_spatvector(data = zones, fill = 'transparent', color = 'gray50', linewidth = 0.3)
  }
}
category_name2 = NA
cat.no = length(unique(cat.var[[category_name]])) # number of categories (1 for the whole country)
category_names <- c(category_name, category_name2)
category_names <- category_names[!sapply(category_names, is.na)]

# How the figures show categories. One category (the whole country): the index on
# the x axis and one panel per index, as before. Several zones: the zone on the x
# axis and one panel per zone, with the index in the title.
by.zone <- cat.no > 1
cat.x <- if (by.zone) category_name else 'config'
cat.x.lab <- if (by.zone) 'Zone' else 'Drought Index'
cat.facet <- if (by.zone) category_name else 'config'
box.width <- max(5, 2 + 1.5 * cat.no)          # bar and box plots
ts.height <- if (by.zone) 1 + 2 * cat.no else 3 # time series, one panel per zone

shapefile <- vect(here(job_config$project$shapefile))
shapefile_proj <- project(shapefile,"EPSG:4326")

# Source templates --------------------------------------------------------------
# The templates run once per drought configuration, so each index gets its own
# folder of figures and tables: Figures/SPI-3/, Figures/SPI-12/. Each template
# keeps only the configurations in `configs`, so setting it to one configuration
# per pass is all that is needed.
all.configs <- configs
# CMIP6 figures only when the CMIP6 pipeline (step C4) has run for this country
cmip6.files <- if ('cmip6' %in% volume.files) sub('/$', '', DBI::dbGetQuery(sc, paste0("LIST '", volume.path, "/cmip6/'"))$name) else character(0)
has.cmip6 <- all(c('cmip6_projection_summary.parquet', 'cmip6_change_pixel.parquet') %in% cmip6.files)
if (!has.cmip6) message('No CMIP6 projection outputs in ', volume.path, '/cmip6/: CMIP6 figures skipped')
# Top folder for the figures; set figures_dir in Drought.yaml to keep runs apart
figures.root <- job_config$project$figures_dir
if (is.null(figures.root) || figures.root == '') figures.root <- 'Figures'
for (cfg in all.configs) {
  configs <- cfg
  fig.dir <- here(figures.root, config_labels[[cfg]])
  source(here("R/DroughtFrequency_Template.R"))
  source(here("R/DroughtDuration_Template.R"))
  source(here("R/DroughtArea_Template.R"))
  source(here("R/DroughtTimeline_Template.R"))
  source(here("R/NMME_Outlook_Template.R"))
  if (has.cmip6) source(here("R/CMIP6_Projection_Template.R"))
}
configs <- all.configs
