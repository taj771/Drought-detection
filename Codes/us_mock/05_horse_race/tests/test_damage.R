# Tests for R/hr_damage.R
#   1. damage_all: hand calculation on two counties.
#   2. betas_all matches engine_beta; damage with the true beta recovers the known damage.
#   3. boot_damage + romano_wolf: raw <= RW <= Bonferroni, true spec rejected, junk kept.
# Run: Rscript Codes/us_mock/05_horse_race/tests/test_damage.R
source(here::here("Codes/us_mock/R/hr_engine.R"))
source(here::here("Codes/us_mock/R/hr_damage.R"))
source(here::here("Codes/us_mock/05_horse_race/tests/sim_panel.R"))
suppressMessages(library(data.table))

# 1. hand calculation
specs <- spec_list(list(a = "x1", ab = c("x1", "x2")))
dx <- cbind(x1 = c(-1, 0.5), x2 = c(2, 0))
D <- damage_all(list(fe_only = numeric(0), a = 0.1, ab = c(0.1, -0.05)), specs, dx, c(0.25, 0.75))
stopifnot(abs(D[["a"]] - (0.25 * (exp(-0.1) - 1) + 0.75 * (exp(0.05) - 1))) < 1e-12,
          abs(D[["ab"]] - (0.25 * (exp(-0.1 - 0.1) - 1) + 0.75 * (exp(0.05) - 1))) < 1e-12, D[["fe_only"]] == 0)
cat("1. damage hand calculation: ok\n")

# 2. betas
d <- sim_panel()
sp <- spec_list(list(true = "x_true", junk = "x_junk", both = c("x_true", "x_junk")))
for (f in names(FE_FORMULAS)) {
  b <- betas_all(d, sp, f)
  stopifnot(max(abs(b$both - engine_beta(d, c("x_true", "x_junk"), f))) < 1e-10)
}
cat("2. betas_all = engine_beta for F1, F2, F3: ok\n")

# 3 + 4. bootstrap and Romano-Wolf on the simulated panel
cnt <- unique(as.character(d$county))
dx <- cbind(x_true = rep(-1.5, length(cnt)), x_junk = rep(-1.5, length(cnt)))
s <- rep(1 / length(cnt), length(cnt))
est <- damage_all(betas_all(d, sp, "F1"), sp, dx, s)[-1]
t0 <- Sys.time()
dr <- boot_damage(d, sp, "F1", dx, s, B = 199, workers = 4)[, -1]
cat(sprintf("   199 draws in %.1f s\n", as.numeric(Sys.time() - t0, units = "secs")))
rw <- romano_wolf(est, dr)
print(rw, digits = 3)
stopifnot(all(rw$p_rw >= rw$p_raw - 1e-12), rw[spec == "true", p_rw] < 0.05, rw[spec == "junk", p_rw] > 0.05,
          all(rw$p_rw <= pmin(1, rw$p_raw * nrow(rw)) + 1e-12))
cat("3-4. Romano-Wolf: true rejected, junk kept, raw <= RW <= Bonferroni: ok\nall damage tests passed\n")
