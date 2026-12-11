# Simulated county-year panel for the step 5 tests (needs R/hr_engine.R loaded)
suppressMessages(library(data.table))
set.seed(42)

# Simulated panel: 300 counties in 30 states, 1981-2023, 5% of rows missing.
# Drought = state-year shock + county noise (spatially correlated, like the real thing).
sim_panel <- function() {
  g <- CJ(county = sprintf("c%03d", 1:300), year = 1981:2023)
  g[, state := sprintf("s%02d", (as.integer(substr(county, 2, 4)) - 1) %/% 10)]
  shock <- unique(g[, .(state, year)])[, s := rnorm(.N)]
  g <- merge(g, shock, by = c("state", "year"))
  g[, x_true := 0.8 * s + 0.6 * rnorm(.N)]
  g[, x_true := x_true / sd(x_true)]
  for (k in 1:5) g[, (paste0("x_noisy", k)) := 0.8 * x_true + 0.6 * rnorm(.N)]  # r = 0.8
  g[, x_junk := rnorm(.N)]
  a <- g[, .(a = rnorm(1)), by = county]; yr <- g[, .(gy = rnorm(1, 0, 0.5)), by = year]
  st <- g[, .(tr = rnorm(1, 0, 0.01)), by = state]
  g <- merge(merge(merge(g, a, by = "county"), yr, by = "year"), st, by = "state")
  g[, y := a + gy + tr * (year - 2000) + 0.1 * x_true + rnorm(.N, 0, 0.15)]
  g[, w := runif(1, 0.5, 2), by = county]
  g <- g[sample(.N, round(.N * 0.95))]
  prep_engine_data(g)
}
