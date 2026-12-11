# Step 5 engine: out-of-sample losses for many specifications that share one sample
#
# Every spec m is   y = f_m(x_m) + fixed effects + e,   f_m linear in its columns.
# Because all specs use the same rows, weights and fixed effects, each fold needs one
# fixest pass over [y, all spec columns] (training rows); each spec is then a closed-form
# weighted least squares on its demeaned columns (Frisch-Waugh). Fixed effects are
# linear in the outcome, so a spec's county effects and state trends are the outcome's
# minus beta times the regressors' - no fixest call per spec.
#
# Fixed-effect structures (year is centred on 2000 inside the engine):
#   F1  county + year
#   F2  county + year + state trend
#   F3  county + state trend + state quadratic trend (no year effects)
# Held-out years have no year effect. For F1/F2 the test-year residuals are centred on
# their weighted cross-county mean (same for every spec and for the no-drought model):
# the loss then scores within-year, cross-county skill. F3 predicts outright.

FE_FORMULAS <- c(F1 = "county + year_f",
                 F2 = "county + year_f + state[t]",
                 F3 = "county + state[t, t2]")

# Specs: named list of column vectors. "fe_only" (no columns) is always added as model 0.
spec_list <- function(cols_by_spec) c(list(fe_only = character(0)), cols_by_spec)

# d: data.table with county, state, year, y, w (time-fixed weight) and every spec column
prep_engine_data <- function(d) {
  d <- data.table::copy(d)
  # letter prefix: fixest drops leading zeros from numeric-looking fixed-effect names
  # ("01001" comes back as "1001"), which would leave states 01-09 without predictions
  d[, `:=`(t = year - 2000L, t2 = (year - 2000L)^2, year_f = factor(year),
           county = factor(paste0("c", county)), state = factor(paste0("s", state)))]
  d[]
}

# One fixest pass over [y, cols] on the training rows.
# Returns residuals (demeaned columns) and the fixed effects of every column.
fe_pass <- function(train, cols, fe) {
  fml <- stats::as.formula(paste0("c(", paste(c("y", cols), collapse = ", "), ") ~ 1 | ", fe))
  m <- fixest::feols(fml, data = train, weights = ~w, notes = FALSE, warn = FALSE)
  if (!inherits(m, "fixest_multi")) m <- list(m)
  stopifnot("rows dropped by fixest" = all(vapply(m, function(e) e$nobs == nrow(train), logical(1))))
  list(resid = vapply(m, stats::resid, numeric(nrow(train))),
       fixef = lapply(m, fixest::fixef))
}

# Fixed-effect part of each column on new rows, leaving out year effects
# (unknown for a held-out year). NA where a county has no training row.
fe_predict <- function(fx, newd) {
  out <- matrix(0, nrow(newd), length(fx))
  for (k in seq_along(fx)) {
    for (nm in names(fx[[k]])) {
      if (nm == "year_f") next
      v <- fx[[k]][[nm]]
      if (grepl("\\[\\[", nm)) {
        f <- sub("\\[\\[.*", "", nm); s <- sub(".*\\[\\[(.*)\\]\\]", "\\1", nm)
        out[, k] <- out[, k] + unname(v[as.character(newd[[f]])]) * newd[[s]]
      } else {
        out[, k] <- out[, k] + unname(v[as.character(newd[[nm]])])
      }
    }
  }
  out
}

# Weighted least squares without intercept, closed form; returns beta
wls <- function(X, y, w) {
  if (!ncol(X)) return(numeric(0))
  Xw <- X * w
  drop(solve(crossprod(Xw, X), crossprod(Xw, y)))
}

# Losses for one fold. Returns a data.table: one row per spec x test year with the
# weighted mean squared error, plus the per-row errors if keep_rows.
fold_losses <- function(d, specs, fe_tag, test_years, keep_rows = FALSE) {
  cols <- unique(unlist(specs))
  train <- d[!year %in% test_years]
  test  <- d[year %in% test_years]
  test  <- test[county %in% unique(train$county)]
  fp <- fe_pass(train, cols, FE_FORMULAS[[fe_tag]])
  colnames(fp$resid) <- c("y", cols)
  r_te <- as.matrix(test[, c("y", cols), with = FALSE]) - fe_predict(fp$fixef, test)
  colnames(r_te) <- c("y", cols)
  if (fe_tag != "F3") {   # centre each test year on its weighted mean
    for (yy in unique(test$year)) {
      i <- which(test$year == yy)
      r_te[i, ] <- sweep(r_te[i, , drop = FALSE], 2, colSums(r_te[i, , drop = FALSE] * test$w[i]) / sum(test$w[i]))
    }
  }
  out <- vector("list", length(specs))
  for (m in seq_along(specs)) {
    cm <- specs[[m]]
    b <- wls(fp$resid[, cm, drop = FALSE], fp$resid[, "y"], train$w)
    e <- r_te[, "y"] - if (length(cm)) drop(r_te[, cm, drop = FALSE] %*% b) else 0
    out[[m]] <- data.table::data.table(spec = names(specs)[m], year = test$year, county = test$county,
                                       w = test$w, err = e)
  }
  out <- data.table::rbindlist(out)
  yl <- out[, .(mse = sum(w * err^2) / sum(w), n = .N), by = .(spec, year)]
  if (keep_rows) list(year_loss = yl, rows = out) else yl
}

# Fold definitions: list of test-year vectors
make_folds <- function(years, scheme = c("loyo", "block5", "split2010")) {
  scheme <- match.arg(scheme)
  years <- sort(unique(years))
  switch(scheme,
    loyo = as.list(years),
    block5 = unname(split(years, (years - min(years)) %/% 5)),
    split2010 = list(years[years > 2010]))
}

# All folds: T x M matrix of year losses (rows = held-out years, columns = specs)
cv_losses <- function(d, specs, fe_tag, scheme = "loyo") {
  folds <- make_folds(d$year, scheme)
  yl <- data.table::rbindlist(lapply(folds, function(ty) fold_losses(d, specs, fe_tag, ty)))
  L <- data.table::dcast(yl, year ~ spec, value.var = "mse")
  M <- as.matrix(L[, names(specs), with = FALSE])
  rownames(M) <- L$year
  M
}

# Out-of-sample skill: 1 - MSE_m / MSE_fe_only, pooled over held-out years
skill <- function(L) {
  mse <- colMeans(L)
  data.table::data.table(spec = colnames(L), mse = mse, rmse = sqrt(mse),
                         skill = 1 - mse / mse[["fe_only"]])
}

# Full-sample coefficients by the engine (for the check against feols)
engine_beta <- function(d, cols, fe_tag) {
  fp <- fe_pass(d, cols, FE_FORMULAS[[fe_tag]])
  colnames(fp$resid) <- c("y", cols)
  wls(fp$resid[, cols, drop = FALSE], fp$resid[, "y"], d$w)
}
