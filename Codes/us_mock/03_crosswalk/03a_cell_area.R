# Step 3a: county x CRU cell overlap, area weights
#
# Output: derived/xw_county_cell.parquet, one row per county x cell that overlap
#   county_fips, lon, lat, ix, iy (integer cell keys), w_area (sums to 1 per county),
#   overlap_km2, cell_km2, cell_frac (share of the cell inside the county),
#   area_km2 (county area), w_lost_area (share of the county on cells with no index),
#   flag_nearest (county had no cell with index values; nearest cell used), n_cells
# Cropland weights are added in step 3b.
# Needs: derived/geo_crosswalk.parquet (01a), derived/indices_cru_monthly.parquet (02d),
# and the Census county shapes cached by 01a.

source(here::here("Codes/us_mock/R/utils.R"))
source(here::here("Codes/us_mock/R/http.R"))
source(here::here("Codes/us_mock/R/geo_crosswalk.R"))
source(here::here("Codes/us_mock/R/cell_overlap.R"))

cfg <- read_config()
cw  <- read_pq(cfg, "derived", "geo_crosswalk.parquet")

# 1. Counties (48 states + DC), lon/lat
shp <- census_counties(cfg)
shp <- shp[shp$GEOID %in% cw$county_fips, "GEOID"]
names(shp)[1] <- "county_fips"
shp <- sf::st_transform(sf::st_make_valid(shp), 4326)
stopifnot(nrow(shp) == nrow(cw), !anyDuplicated(shp$county_fips))

# 2. Grid from the cells of the index file
cells <- unique(data.table::as.data.table(arrow::read_parquet(
  data_path(cfg, "derived", "indices_cru_monthly.parquet"), col_select = c("lon", "lat"))))
cells[, `:=`(lon = round(as.numeric(lon), 6), lat = round(as.numeric(lat), 6))]
grid <- infer_grid(cells)
log_msg(nrow(cells), " cells with index values, spacing ", grid$res, " degrees")
template <- make_template(grid, unlist(cfg$bbox))

# 3. Overlaps, then keep cells with index values
ov <- extract_overlaps(shp, "county_fips", template)
xw <- restrict_to_cells(ov, cells, "county_fips", grid)

# 4. Checks
stopifnot(
  "county missing" = setequal(unique(xw$county_fips), cw$county_fips),
  "weights do not sum to 1" = xw[, abs(sum(w_area) - 1) < 1e-9, by = county_fips][, all(V1)],
  "weight outside 0-1" = all(xw$w_area >= 0 & xw$w_area <= 1),
  "duplicate county-cell" = !anyDuplicated(xw[, .(county_fips, ix, iy)])
)
area_geo <- data.table::data.table(county_fips = shp$county_fips,
                                   geo_km2 = as.numeric(sf::st_area(shp)) / 1e6)
chk <- merge(unique(xw[, .(county_fips, area_km2)]), area_geo, by = "county_fips")
log_msg("overlap area vs polygon area: largest gap ",
        signif(chk[, max(abs(area_km2 / geo_km2 - 1))] * 100, 2), "%")
# exactextractr's cell areas run about 0.2% (at most 0.5%, far south) above sf's
# polygon areas: a difference in the area formula, the same for neighbouring cells,
# so it cancels in the weights. A missing piece of a county would show as a shortfall.
stopifnot("overlap area does not add up to county area" = chk[, all(abs(area_km2 / geo_km2 - 1) < 0.01)])
per_cell <- ov[, .(used = sum(overlap_km2), cell_km2 = cell_km2[1]), by = .(lon, lat)]
log_msg("largest share of one cell given out to counties: ", round(per_cell[, max(used / cell_km2)], 4))
stopifnot("cell area counted twice" = per_cell[, all(used <= cell_km2 * 1.01)])  # same 0.2% formula gap

attrs <- unique(xw[, .(county_fips, n_cells, w_lost_area, flag_nearest)])
log_msg("cells per county: ", paste(names(quantile(attrs$n_cells)), quantile(attrs$n_cells), collapse = ", "))
log_msg("counties inside a single cell: ", sum(attrs$n_cells == 1))
log_msg("counties losing area to cells with no index: ", sum(attrs$w_lost_area > 0),
        " (more than 10%: ", sum(attrs$w_lost_area > 0.1), ")")
if (any(attrs$w_lost_area > 0.1)) print(merge(attrs[w_lost_area > 0.1], cw[, .(county_fips, state_abbr, county_name)],
                                              by = "county_fips")[order(-w_lost_area)])
log_msg("counties on the nearest cell (no overlapping cell has values): ", sum(attrs$flag_nearest))
story <- xw[county_fips == "19169", .(lon, lat, w_area = round(w_area, 3))]
log_msg("Story County IA (19169):"); print(story)

write_pq(xw, cfg, "derived", "xw_county_cell.parquet")
