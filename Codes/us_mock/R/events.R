# Drought events on one monthly index series, and their link to a season
#
# Event: a run of consecutive months with z < thr (minimum length 1 month, no gap
# merging), the same rule as the GWSC pipeline's threshold method. Runs are found on the
# whole series, so an event can start before the season or in the previous year.
# Per event:
#   duration   months in the run
#   peak       lowest index value
#   intensity  mean of -z over the run (average depth)
#   severity   sum of -z over the run (= duration x intensity); 4 months at -0.5 and
#              2 months at -1.0 both give 2

# All runs of z < thr in one series. Returns a data.table: start, end (positions), attributes.
detect_events <- function(z, thr) {
  below <- !is.na(z) & z < thr
  r <- rle(below)
  end <- cumsum(r$lengths); start <- end - r$lengths + 1L
  k <- which(r$values)
  if (!length(k)) return(data.table::data.table(start = integer(0), end = integer(0), duration = integer(0),
                                                peak = numeric(0), intensity = numeric(0), severity = numeric(0)))
  s <- start[k]; e <- end[k]
  cs <- cumsum(c(0, -ifelse(below, z, 0)))
  sev <- cs[e + 1L] - cs[s]
  data.table::data.table(start = s, end = e, duration = e - s + 1L,
                         peak = vapply(seq_along(s), function(i) min(z[s[i]:e[i]]), 0),
                         intensity = sev / (e - s + 1L), severity = sev)
}

# Link events to the season of each year. t = 1 is January of year0.
# For every year, the dominant event is the one with the largest severity among events
# that overlap the season months. Returns one row per year (no event: has_event = 0,
# attributes 0, peak NA).
#   dur, peak, intensity, severity  of the dominant event, full length (before-season months count)
#   in_season   months of the dominant event inside the season
#   lead        months the dominant event had run before the season started (0 = began in season)
#   midsummer   1 if the dominant event covers any of `peak_months` (July-August for corn)
#   n_events    events overlapping the season
# With z (the series the events came from), the in-season part of an event is also
# scored: is_sev = sum of -z over its months inside the season, is_int = is_sev / months
# inside, is_peak = lowest value inside. The in-season dominant event (largest is_sev)
# can differ from the full-length one; its in-season months are in_season_is.
season_events <- function(ev, years, year0, season, peak_months = c(7L, 8L), z = NULL) {
  out <- data.table::data.table(year = years, has_event = 0L, n_events = 0L, dur = 0L, in_season = 0L, lead = 0L,
                                peak = NA_real_, intensity = 0, severity = 0, midsummer = 0L)
  if (!is.null(z)) out[, `:=`(in_season_is = 0L, is_sev = 0, is_int = 0, is_peak = NA_real_, is_mid = 0L)]
  if (!nrow(ev)) return(out)
  for (i in seq_along(years)) {
    s0 <- (years[i] - year0) * 12L + min(season); s1 <- (years[i] - year0) * 12L + max(season)
    hit <- which(ev$start <= s1 & ev$end >= s0)
    if (!length(hit)) next
    j <- hit[which.max(ev$severity[hit])]
    pk <- (years[i] - year0) * 12L + peak_months
    data.table::set(out, i, c("has_event", "n_events", "dur", "in_season", "lead", "peak", "intensity", "severity", "midsummer"),
                    list(1L, length(hit), ev$duration[j], min(ev$end[j], s1) - max(ev$start[j], s0) + 1L,
                         max(0L, s0 - ev$start[j]), ev$peak[j], ev$intensity[j], ev$severity[j],
                         as.integer(any(pk >= ev$start[j] & pk <= ev$end[j]))))
    if (!is.null(z)) {
      parts <- lapply(hit, function(h) seq(max(ev$start[h], s0), min(ev$end[h], s1)))
      sev <- vapply(parts, function(p) -sum(z[p]), 0)
      q <- which.max(sev); p <- parts[[q]]
      data.table::set(out, i, c("in_season_is", "is_sev", "is_int", "is_peak", "is_mid"),
                      list(length(p), sev[q], sev[q] / length(p), min(z[p]), as.integer(any(pk %in% p))))
    }
  }
  out
}
