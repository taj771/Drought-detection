# Tests for event detection (R/events.R)
# Run: Rscript Codes/us_mock/05_horse_race/tests/test_events.R

source(here::here("Codes/us_mock/R/events.R"))
suppressMessages(library(data.table))

# 1. Two events with the same severity, different shape
z <- c(0, -0.6, -0.4, 0.2, -0.5, -0.5, -0.5, -0.5, 1, -1, -1, 0.3)
e <- detect_events(z, -0.45)
stopifnot(nrow(e) == 3,
          identical(e$start, c(2L, 5L, 10L)), identical(e$end, c(2L, 8L, 11L)),
          identical(e$duration, c(1L, 4L, 2L)),
          isTRUE(all.equal(e$severity, c(0.6, 2, 2))),            # 4 x 0.5 = 2 x 1.0
          isTRUE(all.equal(e$intensity, c(0.6, 0.5, 1))),
          isTRUE(all.equal(e$peak, c(-0.6, -0.5, -1))))
cat("1. runs, severity 4 x 0.5 = 2 x 1.0, intensity, peak: ok\n")

# 2. No event, all-dry, NA breaks a run
stopifnot(nrow(detect_events(c(0, 1, 2), -0.5)) == 0,
          detect_events(rep(-2, 5), -0.5)$duration == 5L,
          identical(detect_events(c(-1, NA, -1), -0.5)$duration, c(1L, 1L)))
cat("2. edge cases: ok\n")

# 3. Season link: year 2 event starts in February (before an April-September season)
#    and runs to July; year 1 has a small event in May and a bigger one in August
z <- rep(0, 36)
z[5] <- -0.6                     # year 1 May
z[8:9] <- -1                     # year 1 Aug-Sep, severity 2
z[14:19] <- -0.7                 # year 2 Feb-Jul, severity 4.2
s <- season_events(detect_events(z, -0.5), years = 1:3, year0 = 1L, season = 4:9)
stopifnot(identical(s$has_event, c(1L, 1L, 0L)), identical(s$n_events, c(2L, 1L, 0L)),
          s$dur[1] == 2L, isTRUE(all.equal(s$severity[1], 2)), s$midsummer[1] == 1L, s$lead[1] == 0L,
          s$dur[2] == 6L, s$in_season[2] == 4L, s$lead[2] == 2L, s$midsummer[2] == 1L,
          isTRUE(all.equal(s$intensity[2], 0.7)), is.na(s$peak[3]), s$severity[3] == 0)
cat("3. season link: dominant event, full duration, lead, in-season months, midsummer: ok\n")

# 4. In-season part: year 2 event Feb-Jul keeps only Apr-Jul (4 months x 0.7 = 2.8);
#    a year where the full-length winner is mostly outside the season loses to a
#    smaller event that sits inside it
s <- season_events(detect_events(z, -0.5), years = 1:3, year0 = 1L, season = 4:9, z = z)
stopifnot(s$in_season_is[2] == 4L, isTRUE(all.equal(s$is_sev[2], 2.8)), isTRUE(all.equal(s$is_int[2], 0.7)),
          s$is_peak[2] == -0.7, s$is_mid[2] == 1L, isTRUE(all.equal(s$is_sev[1], 2)), s$is_sev[3] == 0)
z2 <- rep(0, 24); z2[1:4] <- -2; z2[6] <- -0.6      # Jan-Apr at -2 (1 month in season), June at -0.6
s2 <- season_events(detect_events(z2, -0.5), years = 1:2, year0 = 1L, season = 4:9, z = z2)
stopifnot(s2$severity[1] == 8, s2$dur[1] == 4L,                   # full-length winner: Jan-Apr
          isTRUE(all.equal(s2$is_sev[1], 2)), s2$in_season_is[1] == 1L, s2$is_peak[1] == -2)
cat("4. in-season part and in-season dominant event: ok\n")
cat("all event tests passed\n")
