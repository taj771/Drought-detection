# Tests for the step 5 engine (R/hr_engine.R) on a simulated panel.
#   1. Full-sample coefficients equal fixest's, every fixed-effect structure.
#   2. F3 held-out predictions equal fixest's predict().
#   3. F1/F2 held-out errors equal those built from a per-spec fixest fit
#      (checks that fixed effects can be combined linearly across columns).
#   4. One true spec among noisy copies: the engine ranks it first and every
#      drought spec beats the no-drought model.
# Run: Rscript Codes/us_mock/05_horse_race/tests/test_engine.R

source(here::here("Codes/us_mock/R/hr_engine.R"))
suppressMessages(library(data.table))

source(here::here("Codes/us_mock/05_horse_race/tests/sim_panel.R"))
d <- sim_panel()
specs <- spec_list(list(true = "x_true", noisy1 = "x_noisy1", noisy2 = "x_noisy2",
                        noisy3 = "x_noisy3", noisy4 = "x_noisy4", noisy5 = "x_noisy5",
                        junk = "x_junk", two = c("x_true", "x_junk")))
fe_rhs <- c(F1 = "county + year_f", F2 = "county + year_f + state[t]", F3 = "county + state[t, t2]")

# 1. coefficients
for (f in names(FE_FORMULAS)) for (s in c("true", "noisy1", "two")) {
  cm <- specs[[s]]
  b_fx <- coef(fixest::feols(as.formula(paste("y ~", paste(cm, collapse = "+"), "|", fe_rhs[[f]])),
                             d, weights = ~w))
  stopifnot(max(abs(engine_beta(d, cm, f) - b_fx)) < 1e-8)
}
cat("1. engine coefficients match fixest (F1, F2, F3): ok\n")

# 2. F3 held-out predictions
ty <- 2012
trn <- d[year != ty]; te <- d[year == ty & county %in% trn$county]
m3 <- fixest::feols(y ~ x_true + x_junk | county + state[t, t2], trn, weights = ~w)
e_fx <- te$y - predict(m3, newdata = te)
fl <- fold_losses(d, specs["two"], "F3", ty, keep_rows = TRUE)$rows
stopifnot(max(abs(fl$err - e_fx)) < 1e-8)
cat("2. F3 held-out errors match fixest predict(): ok\n")

# 3. F1 / F2 held-out errors from a per-spec fit
for (f in c("F1", "F2")) {
  m <- fixest::feols(as.formula(paste("y ~ x_true + x_junk |", fe_rhs[[f]])), trn, weights = ~w)
  fx <- fixest::fixef(m)
  fx$year_f <- NULL
  part <- fe_predict(list(fx), te)[, 1]
  e <- te$y - part - drop(as.matrix(te[, .(x_true, x_junk)]) %*% coef(m))
  e <- e - sum(te$w * e) / sum(te$w)
  fl <- fold_losses(d, specs["two"], f, ty, keep_rows = TRUE)$rows
  stopifnot(max(abs(fl$err - e)) < 1e-8)
}
cat("3. F1/F2 held-out errors match a per-spec fixest fit: ok\n")

# 4. known true spec
t0 <- Sys.time()
for (f in names(FE_FORMULAS)) {
  sk <- skill(cv_losses(d, specs, f, "loyo"))[order(mse)]
  cat(sprintf("4. %s leave-one-year-out ranking: %s\n", f,
              paste(sprintf("%s %.3f", sk$spec, sk$skill), collapse = ", ")))
  stopifnot(sk$spec[1] %in% c("true", "two"),
            all(sk[spec %in% c("true", paste0("noisy", 1:5)), skill] > 0),
            sk[spec == "junk", skill] < 0.01)
}
cat("   ", format(round(Sys.time() - t0, 1)), "for 3 x 43 folds\n")
cat("all engine tests passed\n")
