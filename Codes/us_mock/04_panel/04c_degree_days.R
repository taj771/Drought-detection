# Step 4c: growing-season degree days per county from NOAA nClimGrid-Daily
#
# Source: nClimGrid-Daily county averages of daily max and min temperature
#   https://www.ncei.noaa.gov/data/nclimgrid-daily/access/averages/<year>/
#   {tmax,tmin}-<yyyymm>-cty-scaled.csv (one row per county-month, 31 day columns,
#   -999.99 = no such day). About 1 MB per file; growing season 1981-2023 = 516 files.
# Method: single-sine degree days per county-day (R/degree_days.R), summed over April-
#   September. Degree days 10-29 C (gdd) and above 29 C (edd), in degree-days.
# Caveat: the files are county averages, so degree days are computed after averaging
#   over the county (the plan prefers per grid cell). Section 4 measures that gap on
#   one gridded month (July 2012) and reports it.
# Out: derived/degree_days_county.parquet  county_fips, year, gdd__sum__daily__gs,
#      edd__sum__daily__gs
# Run: Rscript Codes/us_mock/04_panel/04c_degree_days.R

source(here::here("Codes/us_mock/R/utils.R"))
source(here::here("Codes/us_mock/R/http.R"))
source(here::here("Codes/us_mock/R/geo_crosswalk.R"))
source(here::here("Codes/us_mock/R/degree_days.R"))

cfg <- read_config()
years  <- cfg$windows$yields[[1]]:cfg$windows$yields[[2]]
months <- unlist(cfg$seasons$growing)
base   <- "https://www.ncei.noaa.gov/data/nclimgrid-daily/access"
raw    <- data_path(cfg, "raw", "nclimgrid", "cty")
dir.create(raw, recursive = TRUE, showWarnings = FALSE)

# 1. Download (cached; .part then rename so a broken download never looks complete)
fetch <- function(url, dest) {
  if (file.exists(dest)) return(invisible(dest))
  for (k in 1:4) {
    ok <- tryCatch(utils::download.file(url, paste0(dest, ".part"), mode = "wb", quiet = TRUE) == 0,
                   error = function(e) FALSE)
    if (ok) { file.rename(paste0(dest, ".part"), dest); return(invisible(dest)) }
    Sys.sleep(5 * k)
  }
  stop("download failed: ", url)
}
grid_ym <- data.table::CJ(year = years, month = months, var = c("tmax", "tmin"))
grid_ym[, file := sprintf("%s-%d%02d-cty-scaled.csv", var, year, month)]
t0 <- Sys.time()
for (i in seq_len(nrow(grid_ym))) {
  fetch(sprintf("%s/averages/%d/%s", base, grid_ym$year[i], grid_ym$file[i]), file.path(raw, grid_ym$file[i]))
}
log_msg(nrow(grid_ym), " county files present (", format(round(Sys.time() - t0, 1)), ")")

# 2. Read: long county x day, tmax and tmin side by side
read_cty <- function(f) {
  x <- data.table::fread(f, header = FALSE, colClasses = list(character = 2))
  x <- x[V1 == "cty"]
  data.table::melt(x[, c(2:6, 7:37), with = FALSE], id.vars = 1:5, variable.name = "day", value.name = "t")
}
d <- data.table::rbindlist(lapply(file.path(raw, grid_ym$file), read_cty))
data.table::setnames(d, c("V2", "V3", "V4", "V5", "V6"), c("ncei_code", "name", "year", "month", "var"))
d <- d[t > -999]
# NOAA numbers states alphabetically (01 AL, 02 AZ, ...); the county part is the FIPS
# county code. Map the state through the "AL: Autauga" name prefix.
cw <- read_pq(cfg, "derived", "geo_crosswalk.parquet")
st <- unique(cw[, .(abbr = state_abbr, state_fips = substr(county_fips, 1, 2))])
d[, abbr := sub(":.*", "", name)]
stopifnot("state abbreviation not in the crosswalk" = all(unique(d$abbr) %in% st$abbr))
d[st, county_fips := paste0(i.state_fips, substr(ncei_code, 3, 5)), on = "abbr"]
d[, c("ncei_code", "name", "abbr") := NULL]
d[, var := tolower(var)]
d <- data.table::dcast(d, county_fips + year + month + day ~ var, value.var = "t")
stopifnot("tmin above tmax" = d[, all(tmin <= tmax + 1e-6)],
          "missing tmax or tmin" = !anyNA(d$tmax) && !anyNA(d$tmin))
ndays <- d[, .N, by = .(county_fips, year)]
stopifnot("incomplete growing season" = all(ndays$N == 183))   # Apr-Sep

# 3. Degree days, season sums
dd <- degree_days(d$tmax, d$tmin)
d[, `:=`(gdd = dd$gdd, edd = dd$edd)]
out <- d[, .(gdd__sum__daily__gs = sum(gdd), edd__sum__daily__gs = sum(edd)), by = .(county_fips, year)]

# County codes: nClimGrid vintage vs the panel's
miss <- setdiff(cw$county_fips, out$county_fips)
extra <- setdiff(unique(out$county_fips), cw$county_fips)
log_msg("panel counties without degree days: ", length(miss), if (length(miss)) paste0(" (", paste(head(miss, 15), collapse = " "), ")"),
        "; nClimGrid codes not in the panel: ", length(extra), if (length(extra)) paste0(" (", paste(head(extra, 15), collapse = " "), ")"))

# 4. Checks
belt <- c("19", "17", "18", "29", "31", "20")
cb <- merge(out, cw[, .(county_fips)], by = "county_fips")[substr(county_fips, 1, 2) %in% belt,
          .(gdd = mean(gdd__sum__daily__gs), edd = mean(edd__sum__daily__gs)), by = year]
log_msg("Corn Belt (IA IL IN MO NE KS) April-September: gdd mean ", round(mean(cb$gdd)),
        " (plan: about 1,500-2,200), edd mean ", round(mean(cb$edd), 1), "; top 5 edd years:")
print(cb[order(-edd)][1:5], digits = 4)
stopifnot("gdd out of range in the Corn Belt" = mean(cb$gdd) > 1300 && mean(cb$gdd) < 2500,
          "2012 edd not above 2009" = cb[year == 2012, edd] > cb[year == 2009, edd])

# Averaging gap on July 2012: degree days per 1/24-degree cell, then county mean,
# against degree days from the county-average temperatures
gf <- data_path(cfg, "raw", "nclimgrid", "grid", "ncdd-201207-grd-scaled.nc")
dir.create(dirname(gf), showWarnings = FALSE)
fetch(sprintf("%s/grids/2012/ncdd-201207-grd-scaled.nc", base), gf)
tx <- terra::rast(gf, subds = "tmax"); tn <- terra::rast(gf, subds = "tmin")
vx <- terra::values(tx); vn <- terra::values(tn)
ok <- !is.na(vx[, 1])
cell_edd <- rowSums(matrix(degree_days(vx[ok, ], vn[ok, ])$edd, sum(ok)))
cell_gdd <- rowSums(matrix(degree_days(vx[ok, ], vn[ok, ])$gdd, sum(ok)))
r <- terra::rast(tx, nlyrs = 2); names(r) <- c("edd", "gdd")
v <- matrix(NA_real_, terra::ncell(r), 2); v[ok, ] <- cbind(cell_edd, cell_gdd); terra::values(r) <- v
shp <- census_counties(cfg); shp <- shp[shp$GEOID %in% cw$county_fips, "GEOID"]
ex <- exactextractr::exact_extract(r, shp, "mean", progress = FALSE)
cmp <- merge(data.table::data.table(county_fips = shp$GEOID, edd_cell = ex$mean.edd, gdd_cell = ex$mean.gdd),
             d[year == 2012 & month == 7, .(edd_cty = sum(edd), gdd_cty = sum(gdd)), by = county_fips], by = "county_fips")
cmp <- cmp[!is.na(edd_cell)]
log_msg("July 2012, cell-first vs county-average-first (", nrow(cmp), " counties): edd corr ",
        round(cmp[, cor(edd_cell, edd_cty)], 4), ", median ratio ", round(cmp[edd_cell > 5, stats::median(edd_cty / edd_cell)], 3),
        " (Corn Belt ", round(cmp[edd_cell > 5 & substr(county_fips, 1, 2) %in% belt, stats::median(edd_cty / edd_cell)], 3),
        "); gdd corr ", round(cmp[, cor(gdd_cell, gdd_cty)], 4), ", median ratio ", round(cmp[, stats::median(gdd_cty / gdd_cell)], 3))

write_pq(out, cfg, "derived", "degree_days_county.parquet")
