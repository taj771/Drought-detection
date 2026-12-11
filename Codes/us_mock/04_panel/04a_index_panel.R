# Step 4a: yearly drought regressors per county and per BEA unit, area weights
#
# Outputs (derived/):
#   regressors_county.parquet  county_fips x year, one column per regressor
#   regressors_unit.parquet    unit_fips x year (BEA units; Virginia groups combined)
#   regressor_lookup.parquet   one row per regressor: index, scale, form, thr, order,
#                              weight, season, sign_dry (+1 if larger = drier), stage
# Column names: <index>_<scale>__<form>__<order>__<weight>__<season>,
#   e.g. spi_3__share_m10__pf__area__gs = growing-season share of months with SPI-3
#   below -1.0, computed on each cell then averaged over the county.
# Stages for step 5: core (36), threshold (27), aggregation (the rest).
# Cropland weights and lagged columns come later. Needs 02d and 03a outputs.

source(here::here("Codes/us_mock/R/utils.R"))
source(here::here("Codes/us_mock/R/cell_overlap.R"))
source(here::here("Codes/us_mock/R/panel_functions.R"))

cfg <- read_config()
years   <- cfg$output_start:cfg$output_end
seasons <- list(gs = unlist(cfg$seasons$growing), cy = unlist(cfg$seasons$calendar))

# 1. Inputs
idx <- read_pq(cfg, "derived", "indices_cru_monthly.parquet")
idx[, `:=`(lon = round(as.numeric(lon), 6), lat = round(as.numeric(lat), 6))]
index_cols <- grep("^spe?i", names(idx), value = TRUE)
stopifnot(setequal(unique(idx$year), years), !anyNA(idx[, ..index_cols]))
cells <- unique(idx[, .(lon, lat)])
grid  <- infer_grid(cells)
idx   <- cell_keys(idx, grid)
cells <- cell_keys(cells, grid)
data.table::setorder(cells, iy, ix)

xw <- read_pq(cfg, "derived", "xw_county_cell.parquet")
cw <- read_pq(cfg, "derived", "geo_crosswalk.parquet")
xu <- unit_crosswalk(xw, cw)

z <- index_matrices(idx, cells, index_cols)
stopifnot(all(vapply(z, function(m) !anyNA(m) && ncol(m) == 12 * length(years), logical(1))))
rm(idx); invisible(gc())

# 2. Build
out <- list()
for (g in c("county", "unit")) {
  W <- if (g == "county") weight_matrix(xw, "county_fips", cells) else weight_matrix(xu, "unit_fips", cells)
  res <- build_index_panel(z, W, years, seasons)
  data.table::setnames(res$panel, "id", paste0(g, "_fips"))
  out[[g]] <- res
  log_msg(g, ": ", nrow(W), " units x ", length(years), " years, ", nrow(res$lookup), " regressors")
}
look <- out$county$lookup
p <- out$county$panel

# 3. Hard checks (county panel)
v <- function(k, lab, o = "pf", s = "gs") p[[paste(k, lab, o, "area", s, sep = "__")]]
stopifnot("missing values" = !anyNA(p), "duplicate county-year" = !anyDuplicated(p[, .(county_fips, year)]))
for (k in index_cols) for (s in names(seasons)) {
  stopifnot(
    "share outside 0-1" = all(v(k, "share_m10", s = s) >= -1e-12 & v(k, "share_m10", s = s) <= 1 + 1e-12),
    "cens negative" = all(v(k, "cens_00", s = s) >= 0),
    "min above mean" = all(v(k, "min", s = s) <= v(k, "mean", s = s) + 1e-9),
    "share not falling with a stricter threshold" =
      all(v(k, "share_m05", s = s) >= v(k, "share_m10", s = s) - 1e-12 &
          v(k, "share_m10", s = s) >= v(k, "share_m15", s = s) - 1e-12),
    # averaging first can only shrink deficits and raise the lowest month
    "cens: pf below mf" = all(v(k, "cens_00", "pf", s) >= v(k, "cens_00", "mf", s) - 1e-9),
    "min: pf above mf" = all(v(k, "min", "pf", s) <= v(k, "min", "mf", s) + 1e-9))
}
# Toy case: two cells, one county, weights 0.25 / 0.75, one 6-month season
toy <- list(a = c(-2, -1, 0, 1, -0.5, -1.5), b = c(0, 0, 0, 0, 0, 0))
W1 <- Matrix::Matrix(c(0.25, 0.75), 1, 2, sparse = TRUE)
arr <- aperm(array(rbind(toy$a, toy$b), c(2, 6, 1)), c(2, 1, 3))
um  <- aperm(array(as.matrix(W1 %*% rbind(toy$a, toy$b)), c(1, 6, 1)), c(2, 1, 3))
stopifnot(
  abs(as.numeric(W1 %*% apply_form(arr, "share", -1)) - 0.25 * 2 / 6) < 1e-12,  # months -2 and -1.5
  abs(as.numeric(W1 %*% apply_form(arr, "cens", 0)) - 0.25 * 5 / 6) < 1e-12,    # (2+1+0.5+1.5)/6
  abs(apply_form(um, "cens", 0) - 0.25 * 5 / 6) < 1e-12,                        # no wet month in a
  apply_form(um, "share", -1) == 0,                                             # county never below -1
  abs(as.numeric(W1 %*% apply_form(arr, "min", NA)) - (-0.5)) < 1e-12,
  abs(apply_form(um, "min", NA) - (-0.5)) < 1e-12)
log_msg("hard checks passed")

# 4. Sanity checks (reported)
stg <- look[, .N, by = stage]
log_msg("regressors by stage: ", paste(stg$stage, stg$N, collapse = ", "))
belt <- c("19", "17", "18", "29", "31", "20")   # IA, IL, IN, MO, NE, KS
yr <- p[, .(county_fips, year, spi3 = v("spi_3", "mean"), spei_p3 = v("spei_p_3", "mean"),
            share = v("spi_3", "share_m10"))][substr(county_fips, 1, 2) %in% belt,
                                                lapply(.SD, mean), by = year, .SDcols = c("spi3", "spei_p3", "share")]
log_msg("Corn Belt (IA IL IN MO NE KS) growing season, driest 5 years by SPEI-P-3 mean:")
print(yr[order(spei_p3)][1:5], digits = 2)
log_msg("1993 (flood, expect wet): SPI-3 mean ", round(yr[year == 1993, spi3], 2))
tx <- p[, .(county_fips, year, spi3 = v("spi_3", "mean"))][substr(county_fips, 1, 2) == "48", .(spi3 = mean(spi3)), by = year]
log_msg("Texas 2011 growing season SPI-3 mean ", round(tx[year == 2011, spi3], 2),
        " (rank ", tx[, rank(spi3)][tx$year == 2011], " of ", nrow(tx), ")")
usdm <- read_pq(cfg, "derived", "predictor_usdm.parquet")
cmp <- merge(p[, .(county_fips, year, share = v("spi_3", "share_m10"), speip = v("spei_p_6", "mean"))],
             usdm[, .(county_fips, year, d1 = d1_mean_gs)], by = c("county_fips", "year"))
log_msg("county-years 2000+ vs USDM D1+ (growing season): corr with SPI-3 share below -1 = ",
        round(cmp[, cor(share, d1)], 2), ", with SPEI-P-6 mean = ", round(cmp[, cor(speip, d1)], 2))
gap <- look[order == "mf", .(spec)][, {
  pf_nm <- sub("__mf__", "__pf__", spec)
  .(mean_gap = mean(p[[pf_nm]] - p[[spec]]), cor = cor(p[[pf_nm]], p[[spec]]))
}, by = spec]
log_msg("cell-first vs county-first (pf - mf), by form, median over regressors:")
gap[, form := look[match(gap$spec, look$spec), paste(form, thr)]]
print(gap[, .(mean_gap = median(mean_gap), cor = median(cor)), by = form], digits = 3)

# 5. Write
write_pq(out$county$panel, cfg, "derived", "regressors_county.parquet")
write_pq(out$unit$panel, cfg, "derived", "regressors_unit.parquet")
write_pq(look, cfg, "derived", "regressor_lookup.parquet")
