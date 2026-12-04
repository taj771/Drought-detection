# =============================================================================
# 00. Data access for the figure scripts
# =============================================================================
# The only script that talks to Databricks. Every figure script sources it and
# uses the reader functions below; none of them opens a connection or builds a
# path itself.
#
# Runs locally. Connects to a Databricks cluster through Databricks Connect,
# reads the pipeline outputs where they sit on the Volume, filters them in
# Spark and brings only the filtered result to this machine.
#
# One-time setup (see README.md):
#   pysparklyr::install_databricks(version = "16.4")
#   ~/.Renviron: DATABRICKS_HOST, DATABRICKS_CLUSTER_ID (and DATABRICKS_TOKEN
#   if your Databricks CLI login is not picked up)
#
# Settings come from ../config.yaml.
# =============================================================================

library(sparklyr)
library(dplyr)
library(yaml)
library(ggplot2)

# -- Settings -----------------------------------------------------------------
FIG_ROOT <- here::here("Codes", "figure_generation")
cfg      <- yaml::read_yaml(file.path(FIG_ROOT, "config.yaml"))

COUNTRY     <- cfg$country
CONFIGS     <- unlist(cfg$configs)
VOLUME_PATH <- file.path(cfg$volume, COUNTRY)
OUT_DIR     <- here::here(cfg$out_dir, COUNTRY)

# -- Connection ---------------------------------------------------------------
# Reuse an open connection, so run_all.R starts the cluster once. The cluster
# starts on first connect if it is off (a few minutes).
if (!exists("sc") || !sparklyr::connection_is_open(sc)) {
  sc <- spark_connect(
    cluster_id = Sys.getenv("DATABRICKS_CLUSTER_ID"),
    method     = "databricks_connect"
  )
}

# -- Readers ------------------------------------------------------------------
# Lazy Spark table over one parquet file in VOLUME_PATH. Nothing is read until
# collect(), so filters and selects run on the cluster.
volume_tbl <- function(file) {
  path <- file.path(VOLUME_PATH, file)
  tbl(sc, sql(sprintf("SELECT * FROM parquet.`%s`", path)))
}

# One row per drought event, production configurations only.
get_events <- function(configs = CONFIGS, years = NULL) {
  q <- volume_tbl("all_drought_events.parquet") |>
    filter(config_id %in% !!configs)
  if (!is.null(years)) {
    q <- q |> filter(event_year >= !!min(years), event_year <= !!max(years))
  }
  collect(q)
}

# Monthly SPI-3 and SPI-12 per pixel.
get_spi <- function(years = NULL, cols = c("x", "y", "year", "month",
                                           "monthly_precip", "spi3", "spi12")) {
  q <- volume_tbl("spi_results.parquet") |> select(all_of(cols))
  if (!is.null(years)) {
    q <- q |> filter(year >= !!min(years), year <= !!max(years))
  }
  collect(q)
}

# One row per configuration and year.
get_yearly_summary <- function(configs = CONFIGS) {
  volume_tbl("drought_summary_yearly_ref.parquet") |>
    filter(config_id %in% !!configs) |>
    collect()
}

# One row per configuration.
get_annual_summary <- function(configs = CONFIGS) {
  volume_tbl("drought_annual_summary_ref.parquet") |>
    filter(config_id %in% !!configs) |>
    collect()
}

# -- Output -------------------------------------------------------------------
# Writes <OUT_DIR>/<name>/<name>.pdf and .png, so every figure is named and
# sized the same way.
save_fig <- function(p, name, width = 8, height = 5) {
  dir <- file.path(OUT_DIR, name)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  for (ext in c("pdf", "png")) {
    ggsave(file.path(dir, paste0(name, ".", ext)), p,
           width = width, height = height, dpi = 300)
  }
  message("Saved: ", file.path(dir, name), ".pdf/.png")
  invisible(dir)
}
