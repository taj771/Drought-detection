# Step 4: turn monthly cell indices into yearly values per county (or BEA unit)
#
# Forms over the season months of one year (z = index, c = threshold):
#   mean   mean of z                          negative = dry
#   min    lowest month                        negative = dry
#   share  share of months with z < c          positive = dry
#   cens   mean of max(0, c - z), the deficit  positive = dry
#          below c (wet months cannot offset dry ones)
# Order of operations:
#   pf  form on each cell first, then the weighted mean over cells (default)
#   mf  weighted mean over cells each month first, then the form
#   For `mean` the two are identical, so only pf is built.

# Forms to build: one row each
form_grid <- function() {
  data.table::data.table(
    form = c("mean", "min", "share", "share", "share", "cens", "cens"),
    thr  = c(NA, NA, -0.5, -1.0, -1.5, 0, -1.0))
}

form_label <- function(form, thr) {
  ifelse(is.na(thr), form, paste0(form, "_", ifelse(thr < 0, "m", ""), sprintf("%02d", round(abs(thr) * 10))))
}

# Apply one form over the first dimension of an array (months, units, years);
# returns a units x years matrix
apply_form <- function(a, form, thr = NA) {
  switch(form,
    mean  = colMeans(a, dims = 1),
    min   = Reduce(pmin, lapply(seq_len(dim(a)[1]), function(i) a[i, , , drop = TRUE])),
    share = colMeans(a < thr, dims = 1),
    cens  = colMeans(pmax(thr - a, 0), dims = 1),
    stop("unknown form ", form))
}

# Index columns as cell x month matrices (cells in `cells` order, months in time order)
index_matrices <- function(idx, cells, index_cols) {
  t_key <- idx[, (year - min(year)) * 12L + month]
  j <- match(idx[, paste(ix, iy)], cells[, paste(ix, iy)])
  stopifnot("index rows on cells outside the grid" = !anyNA(j))
  n_t <- max(t_key)
  out <- lapply(index_cols, function(k) {
    m <- matrix(NA_real_, nrow(cells), n_t)
    m[cbind(j, t_key)] <- idx[[k]]
    m
  })
  names(out) <- index_cols
  out
}

# Sparse weight matrix, units x cells; each row sums to 1
weight_matrix <- function(xw, id_col, cells, w_col = "w_area") {
  units <- sort(unique(xw[[id_col]]))
  i <- match(xw[[id_col]], units)
  j <- match(xw[, paste(ix, iy)], cells[, paste(ix, iy)])
  stopifnot("crosswalk cell without index values" = !anyNA(j))
  W <- Matrix::sparseMatrix(i = i, j = j, x = xw[[w_col]], dims = c(length(units), nrow(cells)))
  rownames(W) <- units
  stopifnot("weights do not sum to 1" = all(abs(Matrix::rowSums(W) - 1) < 1e-9))
  W
}

# Area weights for BEA units: add up overlap areas of member counties, renormalise
unit_crosswalk <- function(xw, cw) {
  u <- merge(xw[, .(county_fips, ix, iy, lon, lat, overlap_km2)],
             cw[, .(county_fips, unit_fips)], by = "county_fips")
  u <- u[, .(overlap_km2 = sum(overlap_km2)), by = .(unit_fips, ix, iy, lon, lat)]
  u[, w_area := overlap_km2 / sum(overlap_km2), by = unit_fips]
  u[]
}

# All yearly values for one geography. Returns list(panel = wide table, lookup)
#   z: list of cell x month matrices; W: units x cells; seasons: named list of months
build_index_panel <- function(z, W, years, seasons, weight_name = "area") {
  n_y <- length(years)
  forms <- form_grid()
  units <- rownames(W)
  panel <- data.table::data.table(id = rep(units, times = n_y), year = rep(years, each = length(units)))
  look <- list()
  for (k in names(z)) {
    zc <- z[[k]]
    zu <- as.matrix(W %*% zc)                     # units x months, for mf
    for (s in names(seasons)) {
      m <- seasons[[s]]
      a_c <- aperm(array(zc, c(nrow(zc), 12, n_y))[, m, , drop = FALSE], c(2, 1, 3))
      a_u <- aperm(array(zu, c(nrow(zu), 12, n_y))[, m, , drop = FALSE], c(2, 1, 3))
      for (r in seq_len(nrow(forms))) {
        f <- forms$form[r]; thr <- forms$thr[r]
        lab <- form_label(f, thr)
        pf <- as.matrix(W %*% apply_form(a_c, f, thr))
        nm <- paste(k, lab, "pf", weight_name, s, sep = "__")
        data.table::set(panel, j = nm, value = as.vector(pf))
        look[[nm]] <- list(spec = nm, index = sub("_[0-9]+$", "", k), scale = as.integer(sub(".*_", "", k)),
                           form = f, thr = thr, order = "pf", weight = weight_name, season = s)
        if (f != "mean") {
          mf <- apply_form(a_u, f, thr)
          nm <- paste(k, lab, "mf", weight_name, s, sep = "__")
          data.table::set(panel, j = nm, value = as.vector(mf))
          look[[nm]] <- modifyList(look[[length(look)]], list(spec = nm, order = "mf"))
        }
      }
    }
  }
  look <- data.table::rbindlist(look)
  look[, sign_dry := ifelse(form %in% c("mean", "min"), -1L, 1L)]
  look[, stage := data.table::fcase(
    order == "pf" & season == "gs" & (form %in% c("mean", "min") | (form == "share" & thr == -1) |
                                        (form == "cens" & thr == 0)), "core",
    order == "pf" & season == "gs", "threshold",
    default = "aggregation")]
  list(panel = panel, lookup = look)
}

# CRU monthly variable on the index cells, as a cell x month matrix (output years only)
#   var: "pre" (mm/month) or "tmp" (deg C); cells: data.table lon, lat in matrix row order
read_cru_matrix <- function(cfg, var, cells, years) {
  f <- data_path(cfg, "raw", "cru", sprintf("cru_%s_conus_%d_%d.nc", var, cfg$read_start, cfg$output_end))
  r <- terra::rast(f, subds = var)
  tm <- terra::time(r)
  keep <- as.integer(format(tm, "%Y")) %in% years
  stopifnot("months out of order or missing" =
              identical(as.integer(format(tm[keep], "%m")), rep(1:12, length(years))))
  j <- terra::cellFromXY(r, as.matrix(cells[, .(lon, lat)]))
  stopifnot("index cell outside the CRU file" = !anyNA(j))
  m <- terra::values(r)[j, keep, drop = FALSE]
  stopifnot("missing CRU values on index cells" = !anyNA(m))
  m
}

# Season total (fun = "sum") or mean over the season months, per cell then
# weighted over cells. Both are linear, so cell-first and county-first agree.
season_value <- function(zc, W, n_y, months, fun = c("sum", "mean")) {
  fun <- match.arg(fun)
  a <- aperm(array(zc, c(nrow(zc), 12, n_y))[, months, , drop = FALSE], c(2, 1, 3))
  v <- colMeans(a, dims = 1)
  if (fun == "sum") v <- v * length(months)
  as.vector(as.matrix(W %*% v))
}

# Previous-year value as <col>_l1, by a keyed join on year + 1 (a missing year
# gives NA rather than the value from two years back)
add_lag1 <- function(panel, id_col, cols) {
  prev <- panel[, c(id_col, "year", cols), with = FALSE]
  prev[, year := year + 1L]
  data.table::setnames(prev, cols, paste0(cols, "_l1"))
  merge(panel, prev, by = c(id_col, "year"), all.x = TRUE, sort = TRUE)
}
