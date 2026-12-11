# Step 4d: drought events per county and their growing-season characteristics
#
# The county index is the area-weighted mean of its cells each month (one event series
# per county). Events are runs of months below a start level (R/events.R), found on the
# whole 1960-2025 series. Each county-year gets the dominant event (largest severity)
# overlapping the growing season, with its full duration, peak, intensity, severity,
# months in season, months of lead before the season and a July-August flag.
#
# Outputs (derived/):
#   events_county.parquet         one row per event: county_fips, index_col, thr, start/end
#                                 (year, month), duration, peak, intensity, severity
#   events_season_county.parquet  county_fips x year x index_col x thr: season attributes
# Start levels: -0.5 (main: lets mild long spells count) and -1.0 (robustness).

source(here::here("Codes/us_mock/R/utils.R"))
source(here::here("Codes/us_mock/R/cell_overlap.R"))
source(here::here("Codes/us_mock/R/panel_functions.R"))
source(here::here("Codes/us_mock/R/events.R"))

cfg <- read_config()
years  <- cfg$output_start:cfg$output_end
season <- unlist(cfg$seasons$growing)
thrs   <- c(-0.5, -1.0)

# 1. County monthly index
idx <- read_pq(cfg, "derived", "indices_cru_monthly.parquet")
idx[, `:=`(lon = round(as.numeric(lon), 6), lat = round(as.numeric(lat), 6))]
index_cols <- grep("^spe?i", names(idx), value = TRUE)
cells <- unique(idx[, .(lon, lat)])
grid  <- infer_grid(cells)
idx   <- cell_keys(idx, grid); cells <- cell_keys(cells, grid)
data.table::setorder(cells, iy, ix)
z <- index_matrices(idx, cells, index_cols)
rm(idx); invisible(gc())
W <- weight_matrix(read_pq(cfg, "derived", "xw_county_cell.parquet"), "county_fips", cells)
counties <- rownames(W)
zc <- lapply(z, function(m) as.matrix(W %*% m))
stopifnot(all(vapply(zc, function(m) !anyNA(m) && ncol(m) == 12 * length(years), logical(1))))
log_msg(length(counties), " counties x ", 12 * length(years), " months x ", length(index_cols), " indices")

# 2. Events and season link
t0 <- Sys.time()
ev_all <- list(); se_all <- list()
for (k in index_cols) for (th in thrs) {
  m <- zc[[k]]
  ev <- lapply(seq_along(counties), function(i) detect_events(m[i, ], th))
  se <- lapply(seq_along(counties), function(i) season_events(ev[[i]], years, years[1], season, z = m[i, ]))
  ev <- data.table::rbindlist(ev, idcol = "i"); se <- data.table::rbindlist(se, idcol = "i")
  ev[, `:=`(county_fips = counties[i], index_col = k, thr = th)]
  se[, `:=`(county_fips = counties[i], index_col = k, thr = th)]
  ev_all[[paste(k, th)]] <- ev; se_all[[paste(k, th)]] <- se
}
ev <- data.table::rbindlist(ev_all)[, i := NULL]
se <- data.table::rbindlist(se_all)[, i := NULL]
ym <- function(t) list(years[1] + (t - 1L) %/% 12L, (t - 1L) %% 12L + 1L)
ev[, c("start_year", "start_month") := ym(start)][, c("end_year", "end_month") := ym(end)][, c("start", "end") := NULL]
log_msg(nrow(ev), " events, ", nrow(se), " county-year rows in ", format(round(Sys.time() - t0, 1)))

# 3. Hard checks
stopifnot(
  "severity != duration x intensity" = ev[, all(abs(severity - duration * intensity) < 1e-9)],
  "peak not below start level" = ev[, all(peak < thr)],
  "intensity below start level" = ev[, all(intensity > -thr - 1e-9)],
  "in-season months above duration or season" = se[has_event == 1, all(in_season <= dur & in_season <= length(season))],
  "in-season part empty or shallower than the start level" =
    se[has_event == 1, all(in_season_is >= 1 & is_int > -thr - 1e-9 & in_season_is <= length(season))],
  "duplicate county-year" = !anyDuplicated(se[, .(county_fips, year, index_col, thr)]))
stricter <- merge(se[thr == -0.5, .(county_fips, year, index_col, h5 = has_event)],
                  se[thr == -1.0, .(county_fips, year, index_col, h10 = has_event)], by = c("county_fips", "year", "index_col"))
stopifnot("event at -1.0 without one at -0.5" = stricter[, all(h5 >= h10)])
log_msg("hard checks passed")

# 4. Sanity checks (reported)
belt <- c("19", "17", "18", "29", "31", "20")
cb <- se[substr(county_fips, 1, 2) %in% belt & index_col == "spi_3" & thr == -0.5]
log_msg("Corn Belt SPI-3, start -0.5: share of counties with a growing-season event, top 5 years:")
print(cb[, .(share = round(mean(has_event), 2), mean_dur = round(mean(dur[has_event == 1]), 1),
             mean_sev = round(mean(severity[has_event == 1]), 2)), by = year][order(-share)][1:5])
log_msg("share of county-years with an event, by index and start level (1981-2023):")
print(data.table::dcast(se[year %in% 1981:2023, .(share = round(mean(has_event), 2)), by = .(index_col, thr)],
                        index_col ~ thr, value.var = "share"))
# Shape variation at the same severity: is there identifying variation for the user's
# example (mild-long vs sharp-short)? Duration x intensity bins, SPI-3 at -0.5
b <- se[index_col == "spi_3" & thr == -0.5 & has_event == 1 & year %in% 1981:2023]
b[, dur_bin := cut(dur, c(0, 1, 2, 3, 6, Inf), c("1", "2", "3", "4-6", "7+"))]
b[, int_bin := cut(intensity, c(0.5, 1, 1.5, Inf), c("0.5-1", "1-1.5", "1.5+"), right = FALSE)]
log_msg("SPI-3 events (start -0.5) touching the growing season, county-years by duration x intensity:")
print(data.table::dcast(b[, .N, by = .(dur_bin, int_bin)], dur_bin ~ int_bin, value.var = "N", fill = 0))
b[, sev_bin := cut(severity, c(1.5, 2.5))]
log_msg("severity 1.5-2.5 only (same total deficit): ", b[!is.na(sev_bin) & dur >= 4, .N], " long-mild (4+ months) vs ",
        b[!is.na(sev_bin) & dur <= 2, .N], " short-sharp (1-2 months)")
log_msg("correlation of duration and intensity across events (SPI-3, -0.5): ", round(b[, cor(dur, intensity)], 2))

# 5. Write (plain columns: stray attributes on a column would be stored in the file footer)
for (x in list(ev, se)) for (j in names(x)) data.table::set(x, j = j, value = as.vector(x[[j]]))
write_pq(ev, cfg, "derived", "events_county.parquet")
write_pq(se, cfg, "derived", "events_season_county.parquet")
