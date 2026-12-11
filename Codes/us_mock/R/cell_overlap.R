# County x grid-cell overlap (step 3)
# Every county gets every cell it touches, weighted by the area of the overlap
# (exactextractr coverage_area: true area on a lon/lat grid). No point-in-polygon
# join, so a small county inside one cell still gets that cell with weight 1.

# Grid from the cell centres of the index file. Stops unless spacing is one value
# and every centre sits on the same offset.
infer_grid <- function(cells) {
  res <- unique(round(diff(sort(unique(cells$lon))), 6))
  res_y <- unique(round(diff(sort(unique(cells$lat))), 6))
  r <- min(res)
  stopifnot("grid spacing differs between lon and lat" = min(res_y) == r,
            "cell centres not on one grid" = all(abs((res / r) - round(res / r)) < 1e-6),
            "longitudes must be -180 to 180" = all(cells$lon >= -180 & cells$lon <= 180))
  off_x <- unique(round((cells$lon - r / 2) %% r, 6))
  off_y <- unique(round((cells$lat - r / 2) %% r, 6))
  stopifnot("cell centres not on one offset" = length(off_x) == 1 && length(off_y) == 1)
  list(res = r, x0 = min(cells$lon), y0 = min(cells$lat))
}

# Integer keys for joins (never join on floating-point lon/lat)
cell_keys <- function(dt, grid) {
  dt[, `:=`(ix = as.integer(round((lon - grid$x0) / grid$res)),
            iy = as.integer(round((lat - grid$y0) / grid$res)))]
  dt[]
}

# Template raster over the box, cell edges on the grid; values are terra cell numbers
make_template <- function(grid, bbox) {
  h <- grid$res / 2
  snap_lo <- function(v, c0) c0 - h - grid$res * ceiling((c0 - h - v) / grid$res - 1e-9)
  snap_hi <- function(v, c0) c0 - h + grid$res * ceiling((v - (c0 - h)) / grid$res - 1e-9)
  r <- terra::rast(xmin = snap_lo(bbox[1], grid$x0), xmax = snap_hi(bbox[3], grid$x0),
                   ymin = snap_lo(bbox[2], grid$y0), ymax = snap_hi(bbox[4], grid$y0),
                   resolution = grid$res, crs = "EPSG:4326")
  terra::values(r) <- seq_len(terra::ncell(r))
  r
}

# Overlap area of every county with every template cell
#   polys: sf with an id column; returns id, lon, lat, overlap_km2, cell_km2
extract_overlaps <- function(polys, id_col, template) {
  ex <- exactextractr::exact_extract(template, polys, include_cols = id_col,
                                     coverage_area = TRUE, progress = FALSE)
  dt <- data.table::rbindlist(ex)
  data.table::setnames(dt, "value", "cell")
  dt <- dt[, .(overlap_km2 = sum(coverage_area) / 1e6), by = c(id_col, "cell")]
  xy <- terra::xyFromCell(template, dt$cell)
  dt[, `:=`(lon = round(xy[, 1], 6), lat = round(xy[, 2], 6))]
  cell_km2 <- terra::cellSize(template, unit = "km")
  dt[, cell_km2 := terra::values(cell_km2)[cell, 1]]
  dt[, cell_frac := overlap_km2 / cell_km2]
  dt[, cell := NULL]
  dt[]
}

# Keep cells that have index values, renormalise, and record what was lost.
# A county left with no cell takes the nearest cell with values (flag_nearest).
restrict_to_cells <- function(ov, cells, id_col, grid) {
  ov <- cell_keys(ov, grid)
  cells <- cell_keys(data.table::copy(cells), grid)
  ov[, has_index := paste(ix, iy) %in% cells[, paste(ix, iy)]]
  tot <- ov[, .(area_km2 = sum(overlap_km2), kept_km2 = sum(overlap_km2[has_index])), by = id_col]
  tot[, w_lost_area := 1 - kept_km2 / area_km2]
  out <- ov[(has_index)]
  lost <- tot[kept_km2 == 0, get(id_col)]
  if (length(lost)) {
    cen <- ov[get(id_col) %in% lost, .(lon = weighted.mean(lon, overlap_km2),
                                       lat = weighted.mean(lat, overlap_km2)), by = id_col]
    near <- cen[, {
      d <- (cells$lon - lon)^2 * cos(lat * pi / 180)^2 + (cells$lat - lat)^2
      j <- which.min(d)
      .(lon = cells$lon[j], lat = cells$lat[j])
    }, by = id_col]
    near <- cell_keys(near, grid)
    near[, `:=`(overlap_km2 = NA_real_, cell_km2 = NA_real_, cell_frac = NA_real_, has_index = TRUE)]
    out <- data.table::rbindlist(list(out, near), use.names = TRUE)
  }
  out[, flag_nearest := get(id_col) %in% lost]
  out[, w_area := if (flag_nearest[1]) 1 else overlap_km2 / sum(overlap_km2), by = id_col]
  out[, has_index := NULL]
  out <- merge(out, tot[, c(id_col, "area_km2", "w_lost_area"), with = FALSE], by = id_col)
  out[, n_cells := .N, by = id_col]
  data.table::setcolorder(out, c(id_col, "lon", "lat", "ix", "iy", "w_area"))
  data.table::setorderv(out, c(id_col, "iy", "ix"))
  out[]
}
