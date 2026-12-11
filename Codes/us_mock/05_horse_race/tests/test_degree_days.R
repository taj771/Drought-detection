# Test the sine degree-day formula against brute-force integration of the sine day
# Run: Rscript Codes/us_mock/05_horse_race/tests/test_degree_days.R
source(here::here("Codes/us_mock/R/degree_days.R"))
set.seed(4)
tmin <- runif(2000, -10, 30); tmax <- tmin + runif(2000, 0, 20)
tmax[1:5] <- tmin[1:5]                         # zero daily range
s <- seq(0, 2 * pi, length.out = 20001)[-1]   # one day, fine steps
brute <- function(b) vapply(seq_along(tmax), function(i) {
  T <- (tmax[i] + tmin[i]) / 2 + (tmax[i] - tmin[i]) / 2 * sin(s)
  mean(pmax(T - b, 0))
}, numeric(1))
for (b in c(10, 29)) stopifnot(max(abs(dd_above(tmax, tmin, b) - brute(b))) < 1e-3)
dd <- degree_days(tmax, tmin)
stopifnot(all(dd$gdd >= -1e-12), all(dd$gdd <= 19 + 1e-12), all(dd$edd >= 0),
          abs(degree_days(35, 25)$edd - 2.1235) < 1e-3)   # M=30, W=5, b=29: worked example
cat("degree days match brute-force integration (max error < 0.001): ok\n")
