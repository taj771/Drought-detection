# Step 4b: add raw-weather and USDM competitors and last-year values to the 4a panels
#
# In:  derived/regressors_{county,unit}.parquet, regressor_lookup.parquet (04a),
#      raw/cru/cru_{pre,tmp}_conus_*.nc (02c), derived/predictor_usdm{,_unit}.parquet (01)
# Out: derived/panel_county.parquet, panel_unit.parquet  (input to step 5)
#      derived/panel_lookup.parquet  (04a lookup plus the new columns; adds source, first_year)
# New columns (area weights, both seasons):
#   pr__total__area__<s>     season total precipitation, mm          (dry = low)
#   tmean__mean__area__<s>   season mean temperature, deg C          (dry = high)
#   usdm_d1p__mean__area__<s>, usdm_d2p__...  mean weekly share of the area in D1 or
#                            worse / D2 or worse, 0-1, from 2000 (NA before)
#   <col>_l1  last year's value, for every core-stage column (other lags: add_lag1 in step 5)
# Squares of pr and tmean are formed in step 5. Degree days and cropland weights come later.

source(here::here("Codes/us_mock/R/utils.R"))
source(here::here("Codes/us_mock/R/cell_overlap.R"))
source(here::here("Codes/us_mock/R/panel_functions.R"))

cfg <- read_config()
years   <- cfg$output_start:cfg$output_end
n_y     <- length(years)
seasons <- list(gs = unlist(cfg$seasons$growing), cy = unlist(cfg$seasons$calendar))

# 1. Cells and weights (same as 4a)
cells <- unique(data.table::as.data.table(arrow::read_parquet(
  data_path(cfg, "derived", "indices_cru_monthly.parquet"), col_select = c("lon", "lat"))))
cells[, `:=`(lon = round(as.numeric(lon), 6), lat = round(as.numeric(lat), 6))]
grid  <- infer_grid(cells)
cells <- cell_keys(cells, grid)
data.table::setorder(cells, iy, ix)
xw <- read_pq(cfg, "derived", "xw_county_cell.parquet")
cw <- read_pq(cfg, "derived", "geo_crosswalk.parquet")
Ws <- list(county = weight_matrix(xw, "county_fips", cells),
           unit   = weight_matrix(unit_crosswalk(xw, cw), "unit_fips", cells))

# 2. Weather
pre <- read_cru_matrix(cfg, "pre", cells, years)
tmp <- read_cru_matrix(cfg, "tmp", cells, years)
look_new <- list()
weather <- lapply(names(Ws), function(g) {
  W <- Ws[[g]]
  out <- data.table::data.table(id = rep(rownames(W), times = n_y), year = rep(years, each = nrow(W)))
  for (s in names(seasons)) {
    data.table::set(out, j = paste("pr", "total", "area", s, sep = "__"),
                    value = season_value(pre, W, n_y, seasons[[s]], "sum"))
    data.table::set(out, j = paste("tmean", "mean", "area", s, sep = "__"),
                    value = season_value(tmp, W, n_y, seasons[[s]], "mean"))
  }
  data.table::setnames(out, "id", paste0(g, "_fips"))
  out
})
names(weather) <- names(Ws)
for (s in names(seasons)) {
  look_new[[length(look_new) + 1]] <- data.table::data.table(
    spec = paste(c("pr", "tmean"), c("total", "mean"), "area", s, sep = "__"),
    source = "weather", index = c("pr", "tmean"), form = c("total", "mean"),
    weight = "area", season = s, sign_dry = c(-1L, 1L), first_year = min(years))
}

# 3. USDM (cumulative percent area, so D1 already means D1 or worse); 0-1 shares
usdm_cols <- function(u, id_col) {
  out <- u[, c(id_col, "year"), with = FALSE]
  for (s in names(seasons)) {
    tag <- if (s == "gs") "gs" else "cal"
    for (d in c("d1", "d2")) {
      data.table::set(out, j = paste0("usdm_", d, "p__mean__area__", s),
                      value = u[[paste0(d, "_mean_", tag)]] / 100)
    }
  }
  out
}
usdm <- list(county = usdm_cols(read_pq(cfg, "derived", "predictor_usdm.parquet"), "county_fips"),
             unit   = usdm_cols(read_pq(cfg, "derived", "predictor_usdm_unit.parquet"), "unit_fips"))
for (s in names(seasons)) {
  look_new[[length(look_new) + 1]] <- data.table::data.table(
    spec = paste0("usdm_", c("d1", "d2"), "p__mean__area__", s),
    source = "usdm", index = c("usdm_d1p", "usdm_d2p"), form = "mean",
    weight = "area", season = s, sign_dry = 1L, first_year = min(usdm$county$year))
}

# 4. Lookup: 04a rows plus the new ones
look <- read_pq(cfg, "derived", "regressor_lookup.parquet")
look[, `:=`(source = "index", first_year = min(years))]
look_new <- data.table::rbindlist(look_new)
look_new[, stage := ifelse(season == "gs", "core", "aggregation")]
look <- data.table::rbindlist(list(look, look_new), use.names = TRUE, fill = TRUE)
lag_cols <- look[stage == "core", spec]
look[, has_l1 := spec %in% lag_cols]

# 5. Assemble, lag, check
panels <- list()
for (g in names(Ws)) {
  id <- paste0(g, "_fips")
  p <- read_pq(cfg, "derived", sprintf("regressors_%s.parquet", g))
  n0 <- nrow(p)
  p <- merge(p, weather[[g]], by = c(id, "year"))
  p <- merge(p, usdm[[g]], by = c(id, "year"), all.x = TRUE)
  stopifnot("rows lost in merge" = nrow(p) == n0,
            "column in lookup missing from panel" = all(look$spec %in% names(p)))
  p <- add_lag1(p, id, lag_cols)
  panels[[g]] <- p
  log_msg(g, ": ", nrow(p), " rows, ", ncol(p) - 2, " columns (", length(lag_cols), " lags)")
}
p <- panels$county

no_usdm <- setdiff(names(p), grep("^usdm_", names(p), value = TRUE))
first <- p$year == min(years)
stopifnot(
  "missing values outside USDM and first-year lags" =
    !anyNA(p[, setdiff(no_usdm, grep("_l1$", no_usdm, value = TRUE)), with = FALSE]),
  "missing lag after the first year" =
    !anyNA(p[!first, grep("^(sp|pr|tm).*_l1$", names(p), value = TRUE), with = FALSE]),
  "precipitation negative" = all(p$pr__total__area__gs >= 0),
  "USDM share outside 0-1" = p[, all(usdm_d1p__mean__area__gs >= 0 & usdm_d1p__mean__area__gs <= 1, na.rm = TRUE)],
  "D2 above D1" = p[, all(usdm_d2p__mean__area__gs <= usdm_d1p__mean__area__gs + 1e-9, na.rm = TRUE)],
  "growing season rain above calendar year" = all(p$pr__total__area__gs <= p$pr__total__area__cy + 1e-6))
# lag equals last year's value
k <- "spi_3__mean__pf__area__gs"
chk <- merge(p[, .(county_fips, year, l1 = get(paste0(k, "_l1")))],
             p[, .(county_fips, year = year + 1L, v = get(k))], by = c("county_fips", "year"))
stopifnot("lag is not last year's value" = chk[, all(l1 == v)])
# a dropped year gives NA, not the value from two years back
gap <- add_lag1(p[year != 2000, .(county_fips, year, x = get(k))], "county_fips", "x")
stopifnot("lag skips over a missing year" = gap[year == 2001, all(is.na(x_l1))])
log_msg("hard checks passed")

# Sanity checks (reported)
belt <- c("19", "17", "18", "29", "31", "20")
b <- p[substr(county_fips, 1, 2) %in% belt,
       .(pr = mean(pr__total__area__gs), tmean = mean(tmean__mean__area__gs),
         d2p = mean(usdm_d2p__mean__area__gs)), by = year]
log_msg("Corn Belt growing season: 2012 rain ", round(b[year == 2012, pr]), " mm (normal 1991-2020 ",
        round(b[year %in% 1991:2020, mean(pr)]), "), rank ", b[, rank(pr)][b$year == 2012], " of ", nrow(b),
        "; tmean ", round(b[year == 2012, tmean], 1), " C (rank from hottest ",
        b[, rank(-tmean)][b$year == 2012], "); 1993 rain ", round(b[year == 1993, pr]), " mm")
log_msg("Corn Belt USDM D2+ share by year, top 3 since 2000: ",
        paste(b[!is.na(d2p)][order(-d2p)][1:3, sprintf("%d (%.2f)", year, d2p)], collapse = ", "))
# within county: rain levels differ hugely between places, SPI does not
wc <- p[, .(pr = pr__total__area__gs - mean(pr__total__area__gs),
            spi = spi_3__mean__pf__area__gs - mean(spi_3__mean__pf__area__gs)), by = county_fips]
log_msg("county-years: corr of growing-season rain with SPI-3 mean, pooled ",
        round(p[, cor(pr__total__area__gs, spi_3__mean__pf__area__gs)], 2),
        ", within county ", round(wc[, cor(pr, spi)], 2))
log_msg("county-years: corr of SPI-3 mean with last year's value ",
        round(p[!first, cor(spi_3__mean__pf__area__gs, spi_3__mean__pf__area__gs_l1)], 2),
        "; SPI-12 ", round(p[!first, cor(spi_12__mean__pf__area__gs, spi_12__mean__pf__area__gs_l1)], 2))
print(look[, .N, by = .(source, stage)])

write_pq(panels$county, cfg, "derived", "panel_county.parquet")
write_pq(panels$unit, cfg, "derived", "panel_unit.parquet")
write_pq(look, cfg, "derived", "panel_lookup.parquet")
