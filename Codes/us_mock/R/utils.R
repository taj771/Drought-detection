# Shared helpers for the R steps (01 outcomes, 03 crosswalk, 04 panel, 05 race)
# Usage at the top of a script:
#   source(here::here("Codes/us_mock/R/utils.R"))
#   cfg <- read_config()

library(yaml)
library(arrow)
library(data.table)

# Read config.yaml and expand the data root to a full path
read_config <- function(path = here::here("Codes/us_mock/config.yaml")) {
  cfg <- yaml::read_yaml(path)
  cfg$data_root <- normalizePath(path.expand(cfg$data_root), winslash = "/", mustWork = FALSE)
  cfg
}

# Path inside the data root, e.g. data_path(cfg, "raw", "nass"); creates the folder
data_path <- function(cfg, ...) {
  p <- file.path(cfg$data_root, ...)
  dir <- if (grepl("\\.[A-Za-z0-9]+$", p)) dirname(p) else p
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  p
}

# Parquet read and write; files always go to the data root, never the repo
write_pq <- function(dt, cfg, ...) {
  p <- data_path(cfg, ...)
  arrow::write_parquet(dt, p)
  log_msg("wrote ", p, " (", format(nrow(dt), big.mark = ","), " rows)")
  invisible(p)
}

read_pq <- function(cfg, ...) {
  data.table::as.data.table(arrow::read_parquet(file.path(cfg$data_root, ...)))
}

# Time-stamped message
log_msg <- function(...) {
  message(format(Sys.time(), "%H:%M:%S"), "  ", ...)
}

# Read an API key from the environment (user-level ~/.Renviron); stop if missing
api_key <- function(name) {
  key <- Sys.getenv(name)
  if (key == "") stop(name, " is not set. Add it to your user-level ~/.Renviron and restart R.")
  key
}

# County FIPS as 5-character strings (never integers: leading zeros matter)
fips5 <- function(x) formatC(as.integer(gsub("\\D", "", as.character(x))), width = 5, flag = "0")
