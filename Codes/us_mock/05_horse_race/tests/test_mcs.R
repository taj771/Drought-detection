# Tests for the Model Confidence Set (R/hr_mcs.R)
#   1. Toy loss matrix: two equal best models and three clearly worse ones.
#   2. Cross-check against the MCS package (same losses, same statistic).
#   3. Simulated panel from test_engine.R: the true spec stays in the set at 10%,
#      the no-drought model and the pure-noise column drop out.
# Run: Rscript Codes/us_mock/05_horse_race/tests/test_mcs.R

source(here::here("Codes/us_mock/R/hr_engine.R"))
source(here::here("Codes/us_mock/R/hr_mcs.R"))
suppressMessages(library(data.table))

# 1. toy
set.seed(7)
n_t <- 43
common <- rnorm(n_t, 1, 0.3)
L <- cbind(a = common + rnorm(n_t, 0, 0.05), b = common + rnorm(n_t, 0, 0.05),
           c = common + 0.3 + rnorm(n_t, 0, 0.05), d = common + 0.5 + rnorm(n_t, 0, 0.05),
           e = common + 0.8 + rnorm(n_t, 0, 0.05))
for (st in c("Tmax", "TR")) for (bl in c(1, 2)) {
  r <- mcs(L, B = 2000, block = bl, stat = st)
  stopifnot(setequal(r[mcs_p >= 0.10, spec], c("a", "b")))
}
cat("1. toy: set at 10% is {a, b} for Tmax and TR, iid and 2-year blocks: ok\n")

# 2. MCS package cross-check (its bootstrap differs, so compare the set, not p-values)
if (requireNamespace("MCS", quietly = TRUE)) {
  set.seed(3)
  L2 <- cbind(a = common + rnorm(n_t, 0, 0.1), b = common + 0.02 + rnorm(n_t, 0, 0.1),
              c = common + 0.15 + rnorm(n_t, 0, 0.1), d = common + 0.4 + rnorm(n_t, 0, 0.1))
  ours <- mcs(L2, B = 5000, stat = "Tmax")
  pk <- suppressMessages(MCS::MCSprocedure(L2, alpha = 0.10, B = 5000, statistic = "Tmax",
                                           k = 1, verbose = FALSE))
  pk_p <- setNames(pk@show[, "MCS p-Value"], rownames(pk@show))   # every model, with p-value
  ours_p <- setNames(ours$mcs_p, ours$spec)[names(pk_p)]
  cat("2. MCS p-values, package / ours:",
      paste(sprintf("%s %.3f/%.3f", names(pk_p), pk_p, ours_p), collapse = ", "), "\n")
  stopifnot(setequal(names(pk_p)[pk_p >= 0.10], names(ours_p)[ours_p >= 0.10]),
            max(abs(pk_p - ours_p)) < 0.03)   # bootstrap noise only
  cat("   same set, p-values within bootstrap noise: ok\n")
}

# 3. simulated panel
source(here::here("Codes/us_mock/05_horse_race/tests/sim_panel.R"))
d <- sim_panel()
specs <- spec_list(list(true = "x_true", noisy1 = "x_noisy1", noisy2 = "x_noisy2",
                        noisy3 = "x_noisy3", noisy4 = "x_noisy4", noisy5 = "x_noisy5",
                        junk = "x_junk"))
for (f in names(FE_FORMULAS)) {
  r <- mcs(cv_losses(d, specs, f, "loyo"), B = 5000)
  cat(sprintf("3. %s: %s\n", f, paste(sprintf("%s %.3f", r$spec, r$mcs_p), collapse = ", ")))
  stopifnot(r[spec == "true", mcs_p] >= 0.10, r[spec == "fe_only", mcs_p] < 0.10,
            r[spec == "junk", mcs_p] < 0.10)
}
cat("all MCS tests passed\n")
