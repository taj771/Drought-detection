# =============================================================================
# Run every figure script in order
# =============================================================================
# Opens one Databricks connection (00_data_access.R), runs each 0X_fig_*.R
# script against it, then disconnects. Edit ../config.yaml to change country.
# =============================================================================

source(here::here("Codes", "figure_generation", "R", "00_data_access.R"))

fig_scripts <- sort(list.files(file.path(FIG_ROOT, "R"),
                               pattern = "^[0-9]+_fig_.*\\.R$",
                               full.names = TRUE))

for (f in fig_scripts) {
  message("Running ", basename(f))
  source(f, local = new.env())
}

spark_disconnect(sc)
