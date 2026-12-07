# Drought Figures

R project that builds figures and tables from the ERA5 drought pipeline outputs.
It follows the same layout as the other data science R projects: a master
script, a project yaml, and one template per figure set. It runs on your own
machine and reads the pipeline outputs on Databricks, so nothing is downloaded
by hand.

## Layout

```
Drought_Figures.Rproj         open this first, so here() points at this folder
Master_Source_Script.R        libraries, connection, project variables, runs the templates
Drought.yaml                  country, Volume path, configurations, periods
R/
  Functions.R                 shared helpers and the figure theme
  DroughtFrequency_Template.R droughts per decade: maps, bar graph, table
  DroughtDuration_Template.R  drought length and peak: box plots, table
  DroughtArea_Template.R      percent of the country (or zone) in drought each month
  DroughtTimeline_Template.R  median index value each month
  NMME_Outlook_Template.R     last 12 observed months and the 12-month NMME forecast
  CMIP6_Projection_Template.R CMIP6 projection and change to 2035 and 2060, model agreement maps
  04. Sanity_Checks.R         algorithm checks (runs on a Databricks cluster)
Datasets/shapefiles/          country outline used on the maps
init/                         cluster init scripts for the R geo packages
archive/                      earlier version of these scripts, not used
```

Outputs are written to one folder per index, `Figures/SPI-3/` and
`Figures/SPI-12/`. Inside each are `<Template>/PDF/`, `<Template>/PNG/` (300 dpi
copies of the same figures) and `<Template>/Tables/`; the CMIP6 figures go to
`CMIP6/`. The master script runs
every template once per configuration in `Drought.yaml`. Figures are not
committed.

## Inputs

The templates read the pipeline outputs for one country from
`/Volumes/projects/gwsc_drought/drought_outputs/operational/<Country>/`:

- `all_drought_events.parquet`: one row per drought event (step 03)
- `spi_results.parquet`: monthly SPI-3 and SPI-12 per location (step 01)
- `nmme/<YYYYMM>/figure_table.parquet`: country-mean SPI, observed and forecast,
  per model (step A6_figure_table); the newest issue is used
- `cmip6/cmip6_projection_summary.parquet` and `cmip6/cmip6_change_pixel.parquet`:
  CMIP6 projection per area and change per pixel and model (CMIP6 pipeline,
  step C4). The CMIP6 figures run only when both files exist.

Each file is read with `spark_read_parquet()` and then `collect()`ed into the
R session.

Current settings in `Drought.yaml`: Benin, SPI-3 and SPI-12 at a threshold of
-0.5, results reported on the 2000-2020 baseline. SPI itself is fitted on
1991-2020 (the WMO 30-year normal) by the pipeline job; 2000-2020 is the window
the current GWSC workflow uses.

## One-time setup

1. Install the R packages: `here`, `yaml`, `sparklyr`, `pysparklyr`, `dplyr`,
   `tidyr`, `lubridate`, `ggplot2`, `colorspace`, `terra`, `tidyterra`.
2. Create the Python environment Databricks Connect needs. Match the cluster's
   Databricks Runtime version:
   ```r
   pysparklyr::install_databricks(version = "16.4")
   ```
3. Use your own cluster. Clone the `figure_gen` cluster settings (single node,
   same Databricks Runtime and init script) and set yourself as the single user.
4. Add to `~/.Renviron`, then restart R:
   ```
   DATABRICKS_HOST=https://dbc-9c907c32-f434.cloud.databricks.com
   DATABRICKS_CLUSTER_ID=<your cluster id>
   DATABRICKS_CONFIG_PROFILE=DEFAULT
   ```
   If you are logged in with the Databricks CLI (`databricks auth login`), no
   token is needed; set `DATABRICKS_CONFIG_PROFILE` to the profile name for
   this workspace in `~/.databrickscfg`. Otherwise add
   `DATABRICKS_TOKEN=<personal access token>`.

## Running

Open `Drought_Figures.Rproj`, set the country in `Drought.yaml`, then run
`Master_Source_Script.R`. It sources every template at the end; comment out the
ones you do not need. The cluster starts on first connect if it is off, which
takes a few minutes.

For a new country, also add its outline to `Datasets/shapefiles/` and point
`project: shapefile` in `Drought.yaml` at it. Set `project: figures_dir` (for
example `Figures_India_kz`) to keep a run's figures apart from `Figures/`.

## Zones (e.g. Koppen K-zones)

Zones are set on the pipeline job, not here. When the job runs with
`ZONE_SHAPEFILE` and `ZONE_FIELD`, step 00 writes `pixel_zones.parquet` (x, y,
country, zone) to the country folder. The master script finds that file and
splits every figure and table by zone, including the NMME outlook (one panel
per zone). Zone values are medians across each zone's pixels; the NMME outlook
uses zone means. Pixels outside every zone stay in the country results only.
Without the file, everything is for the whole country as before.

`project: zone_shapefile` in `Drought.yaml` is optional and only draws the zone
borders on the maps. Use the same shapefile the job used.

### Example: India by zone

The India run used the `QnD` field of `MergedKoppenIndia_Fixed.shp` (zones
Deccan, Ganges, Himalaya, Northeast, Thar, WGhats). Its outputs, and both
shapefiles, are in
`/Volumes/projects/gwsc_drought/drought_outputs/operational/India/`.

1. Clone the repository, or run `git pull` on `main` if you already have it.
2. Copy `India_outline.*` and `MergedKoppenIndia_Fixed.*` (`.shp .shx .dbf
   .prj .cpg`) from the Volume folder `India/zones/` into
   `Datasets/shapefiles/India/`, for example with the Databricks CLI:
   ```
   databricks fs cp -r dbfs:/Volumes/projects/gwsc_drought/drought_outputs/operational/India/zones Datasets/shapefiles/India
   ```
3. Set `Drought.yaml`:
   ```yaml
   project:
     roi: India
     shapefile: Datasets/shapefiles/India/India_outline.shp
     figures_dir: Figures_India_kz
     zone_shapefile: Datasets/shapefiles/India/MergedKoppenIndia_Fixed.shp
   ```
4. Run `Master_Source_Script.R`. It prints the zone pixel counts (Deccan =
   1962, Ganges = 1416, Himalaya = 248, Northeast = 398, Thar = 280, WGhats =
   131) and writes the figures to `Figures_India_kz/SPI-3/` and `SPI-12/`.

## Adding a template

Copy an existing template and keep the same sections: File Structure, Data
Acquisition, Join to Categorical Variable, Data Aggregation, then the
visualizations. Add a `source()` line for it at the end of
`Master_Source_Script.R`.
