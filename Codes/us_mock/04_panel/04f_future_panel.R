# Step 4f: future county regressors (delta method), one file per scenario x period
#
# In:  derived/future/indices_<scenario>_<period>.parquet  (02h: changed indices + rain)
#      derived/future/cmip6_deltas.parquet                 (02g: d_tasmax, d_tasmin)
#      raw/nclimgrid/cty/{tmax,tmin}-<yyyymm>-cty-scaled.csv (04c downloads)
#      derived/xw_county_cell.parquet, panel_lookup.parquet, panel_county.parquet,
#      degree_days_county.parquet, indices_cru_monthly.parquet (checks)
# Out: derived/future/panel_<scenario>_<period>.parquet
#      model, county_fips, year (the observed year whose weather was changed), the 36
#      core index columns (<index>_<scale>__<form>__pf__area__gs), pr__total__area__gs,
#      gdd__sum__daily__gs, edd__sum__daily__gs
#      derived/future/nclimgrid_daily_gs.parquet (cache of the daily county temperatures)
# Method:
#   Index columns: same forms as 04a (form on each cell, then the area-weighted county
#     mean), on the changed growing-season months.
#   Rain: growing-season total of the changed CRU precipitation, area-weighted.
#   Degree days: each county-day of nClimGrid tmax / tmin is shifted by that county's
#     d_tasmax / d_tasmin for the calendar month (cell changes, area-weighted to the
#     county), then the same single-sine degree days as 04c.
# Checks: the same code on the observed inputs (no change) must reproduce the 36 core
#   columns and the rain total in panel_county.parquet, and degree_days_county.parquet.
# The nClimGrid reader repeats the one in 04c (same files, same state mapping).
# Re-standardised variant (step F4, argument restd): reads indices_restd_<scenario>_<period>
#   (02h --restd), builds the index columns the same way, and takes rain and degree days
#   from the frozen panel_<scenario>_<period> (the weather is identical; only the index fit
#   differs). Out: derived/future/panel_restd_<scenario>_<period>.parquet
# Run: Rscript Codes/us_mock/04_panel/04f_future_panel.R [restd]

source(here::here("Codes/us_mock/R/utils.R"))
source(here::here("Codes/us_mock/R/cell_overlap.R"))
source(here::here("Codes/us_mock/R/panel_functions.R"))
source(here::here("Codes/us_mock/R/degree_days.R"))

cfg <- read_config()
restd <- identical(commandArgs(trailingOnly = TRUE)[1], "restd")
years <- cfg$windows$yields[[1]]:cfg$windows$yields[[2]]
gs <- unlist(cfg$seasons$growing)
n_y <- length(years); n_m <- length(gs)

# 1. Cells, weights, core columns
cells <- unique(data.table::as.data.table(arrow::read_parquet(
  data_path(cfg, "derived", "indices_cru_monthly.parquet"), col_select = c("lon", "lat"))))
cells[, `:=`(lon = round(as.numeric(lon), 6), lat = round(as.numeric(lat), 6))]
grid <- infer_grid(cells)
cells <- cell_keys(cells, grid)
data.table::setorder(cells, iy, ix)
xw <- read_pq(cfg, "derived", "xw_county_cell.parquet")
W <- weight_matrix(xw, "county_fips", cells)
look <- read_pq(cfg, "derived", "panel_lookup.parquet")
core <- look[stage == "core" & source == "index" & season == "gs", spec]
stopifnot(length(core) == 36)
core_k <- sub("__.*", "", core)
core_lab <- vapply(strsplit(core, "__"), `[`, "", 2)
form_of <- list(mean = c("mean", NA), min = c("min", NA), share_m10 = c("share", -1), cens_00 = c("cens", 0))
stopifnot(all(core_lab %in% names(form_of)))

# cell x growing-season month x year array from a long table with lon, lat, year, month
to_array <- function(x, col) {
  x <- cell_keys(x[, .(lon = round(as.numeric(lon), 6), lat = round(as.numeric(lat), 6), year, month, v = get(col))], grid)
  j <- match(x[, paste(ix, iy)], cells[, paste(ix, iy)])
  stopifnot("rows on cells outside the grid" = !anyNA(j))
  a <- array(NA_real_, c(nrow(cells), n_m, n_y))
  a[cbind(j, match(x$month, gs), x$year - years[1] + 1L)] <- x$v
  stopifnot("cell-months missing" = !anyNA(a))
  a
}

# County columns from long monthly cell data (indices and, if present, rain)
county_columns <- function(x) {
  out <- data.table::data.table(county_fips = rep(rownames(W), times = n_y), year = rep(years, each = nrow(W)))
  arrs <- list()
  for (i in seq_along(core)) {
    k <- core_k[i]
    if (is.null(arrs[[k]])) arrs[[k]] <- aperm(to_array(x, k), c(2, 1, 3))   # months, cells, years
    f <- form_of[[core_lab[i]]]
    data.table::set(out, j = core[i], value = as.vector(as.matrix(W %*% apply_form(arrs[[k]], f[1], as.numeric(f[2])))))
  }
  if ("pre" %in% names(x)) {
    a <- to_array(x, "pre")
    data.table::set(out, j = "pr__total__area__gs",
                    value = as.vector(as.matrix(W %*% apply(a, c(1, 3), sum))))
  }
  out
}

# 2. Daily county temperatures (growing season), cached
cache <- data_path(cfg, "derived", "future", "nclimgrid_daily_gs.parquet")
if (!file.exists(cache)) {
  raw <- data_path(cfg, "raw", "nclimgrid", "cty")
  files <- data.table::CJ(year = years, month = gs, var = c("tmax", "tmin"))[
    , sprintf("%s-%d%02d-cty-scaled.csv", var, year, month)]
  stopifnot("nClimGrid county files missing: run 04c first" = all(file.exists(file.path(raw, files))))
  read_cty <- function(f) {
    x <- data.table::fread(f, header = FALSE, colClasses = list(character = 2))
    x <- x[V1 == "cty"]
    data.table::melt(x[, c(2:6, 7:37), with = FALSE], id.vars = 1:5, variable.name = "day", value.name = "t")
  }
  d <- data.table::rbindlist(lapply(file.path(raw, files), read_cty))
  data.table::setnames(d, c("V2", "V3", "V4", "V5", "V6"), c("ncei_code", "name", "year", "month", "var"))
  d <- d[t > -999]
  cw <- read_pq(cfg, "derived", "geo_crosswalk.parquet")
  st <- unique(cw[, .(abbr = state_abbr, state_fips = substr(county_fips, 1, 2))])
  d[, abbr := sub(":.*", "", name)]
  d[st, county_fips := paste0(i.state_fips, substr(ncei_code, 3, 5)), on = "abbr"]
  d[, var := tolower(var)]
  d <- data.table::dcast(d[, .(county_fips, year, month, day, var, t)], county_fips + year + month + day ~ var, value.var = "t")
  write_pq(d, cfg, "derived", "future", "nclimgrid_daily_gs.parquet")
}
d <- read_pq(cfg, "derived", "future", "nclimgrid_daily_gs.parquet")
d <- d[county_fips %in% rownames(W)]
d_ci <- match(d$county_fips, rownames(W))
d_mi <- match(d$month, 1:12)
d[, grp := .GRP, by = .(county_fips, year)]
d_grp <- d$grp
d_key <- unique(d[, .(county_fips, year)])
dd_sums <- function(dx = NULL, dn = NULL) {
  tx <- d$tmax; tn <- d$tmin
  if (!is.null(dx)) { tx <- tx + dx[cbind(d_ci, d_mi)]; tn <- tn + dn[cbind(d_ci, d_mi)] }
  dd <- degree_days(tx, tn)
  data.table::data.table(d_key, gdd__sum__daily__gs = as.vector(rowsum(dd$gdd, d_grp, reorder = FALSE)),
                         edd__sum__daily__gs = as.vector(rowsum(dd$edd, d_grp, reorder = FALSE)))
}

# 3. Zero-change checks
obs <- data.table::as.data.table(arrow::read_parquet(data_path(cfg, "derived", "indices_cru_monthly.parquet")))
obs <- obs[year %in% years & month %in% gs]
pre <- read_cru_matrix(cfg, "pre", cells, years)            # cells x months, Jan-Dec each year
pre_long <- data.table::data.table(lon = rep(cells$lon, times = ncol(pre)), lat = rep(cells$lat, times = ncol(pre)),
                                   year = rep(rep(years, each = 12), each = nrow(cells)),
                                   month = rep(rep(1:12, n_y), each = nrow(cells)), pre = as.vector(pre))
obs <- merge(obs[, lon := round(as.numeric(lon), 6)][, lat := round(as.numeric(lat), 6)],
             pre_long, by = c("lon", "lat", "year", "month"))
mine <- county_columns(obs)
ref <- read_pq(cfg, "derived", "panel_county.parquet")[year %in% years, c("county_fips", "year", core, "pr__total__area__gs"), with = FALSE]
cmp <- merge(mine, ref, by = c("county_fips", "year"), suffixes = c("", ".ref"))
stopifnot("zero-change rows lost" = nrow(cmp) == nrow(ref))
err <- max(vapply(c(core, "pr__total__area__gs"), function(k) max(abs(cmp[[k]] - cmp[[paste0(k, ".ref")]])), 0))
log_msg("zero-change check, 36 core columns + rain vs panel_county: max |diff| ", signif(err, 3))
stopifnot("zero-change regressors differ" = err < 1e-4)
dd0 <- merge(dd_sums(), read_pq(cfg, "derived", "degree_days_county.parquet"), by = c("county_fips", "year"), suffixes = c("", ".ref"))
err_dd <- dd0[, max(abs(gdd__sum__daily__gs - gdd__sum__daily__gs.ref), abs(edd__sum__daily__gs - edd__sum__daily__gs.ref))]
log_msg("zero-change check, degree days vs degree_days_county (", nrow(dd0), " county-years): max |diff| ", signif(err_dd, 3))
stopifnot("zero-change degree days differ" = err_dd < 1e-6, nrow(dd0) > 0.95 * nrow(d_key))
rm(obs, pre_long, mine, ref, cmp, dd0); invisible(gc())

# 4. Future panels
dl <- read_pq(cfg, "derived", "future", "cmip6_deltas.parquet")
dl[, `:=`(lon = round(as.numeric(lon), 6), lat = round(as.numeric(lat), 6))]
dl <- cell_keys(dl, grid)
dl[, j := match(paste(ix, iy), cells[, paste(ix, iy)])]
dl <- dl[!is.na(j)]
belt <- c("19", "17", "18", "29", "31", "20")
base_cb <- merge(read_pq(cfg, "derived", "panel_county.parquet")[year %in% years & substr(county_fips, 1, 2) %in% belt,
                                                                  .(county_fips, year, pr__total__area__gs)],
                 read_pq(cfg, "derived", "degree_days_county.parquet"), by = c("county_fips", "year"), all.x = TRUE)
pat <- if (restd) "^indices_restd_ssp.*[.]parquet$" else "^indices_ssp.*[.]parquet$"
for (f in list.files(data_path(cfg, "derived", "future"), pat, full.names = TRUE)) {
  tag <- sub("^indices_(restd_)?(.*)[.]parquet$", "\\2", basename(f))
  x <- data.table::as.data.table(arrow::read_parquet(f))
  x[, model := as.character(model)]
  out <- list()
  if (restd) frozen <- read_pq(cfg, "derived", "future", paste0("panel_", tag, ".parquet"))
  for (mdl in sort(unique(x$model))) {
    p <- county_columns(x[model == mdl])
    if (restd) {   # same weather as the frozen panel: reuse its degree days, check its rain
      fz <- frozen[model == mdl, .(county_fips, year, pr_frozen = pr__total__area__gs, gdd__sum__daily__gs, edd__sum__daily__gs)]
      p <- merge(p, fz, by = c("county_fips", "year"), all.x = TRUE)
      stopifnot("rain differs from the frozen panel" = isTRUE(all.equal(p$pr__total__area__gs, p$pr_frozen)))
      p[, `:=`(pr_frozen = NULL, model = mdl)]
      out[[mdl]] <- p
      next
    }
    sc <- sub("_(mid|end)$", "", tag); per <- sub(".*_", "", tag)
    g <- dl[model == mdl & scenario == sc & period == per]
    stopifnot("cells without change factors" = data.table::uniqueN(g$j) == nrow(cells), nrow(g) == 12 * nrow(cells))
    cm <- function(col) { m <- matrix(NA_real_, nrow(cells), 12); m[cbind(g$j, g$month)] <- g[[col]]; as.matrix(W %*% m) }
    dd <- dd_sums(cm("d_tasmax"), cm("d_tasmin"))
    p <- merge(p, dd, by = c("county_fips", "year"), all.x = TRUE)
    p[, model := mdl]
    out[[mdl]] <- p
  }
  out <- data.table::rbindlist(out)
  data.table::setcolorder(out, c("model", "county_fips", "year"))
  stopifnot("missing index or rain values" = !anyNA(out[, c(core, "pr__total__area__gs"), with = FALSE]))
  cb <- out[substr(county_fips, 1, 2) %in% belt, .(edd = mean(edd__sum__daily__gs, na.rm = TRUE),
                                                    pr = mean(pr__total__area__gs),
                                                    spei_p_3 = mean(spei_p_3__mean__pf__area__gs),
                                                    spi_3 = mean(spi_3__mean__pf__area__gs)), by = model]
  log_msg(tag, ": Corn Belt 1981-2023 mean in the changed climate (observed: edd ",
          round(base_cb[, mean(edd__sum__daily__gs, na.rm = TRUE)], 1), ", rain ", round(base_cb[, mean(pr__total__area__gs)]),
          " mm, indices about 0)")
  print(cb, digits = 3)
  write_pq(out, cfg, "derived", "future", paste0(if (restd) "panel_restd_" else "panel_", tag, ".parquet"))
}
