# Step 5: implied damage of a 2012-type drought, state bootstrap, Romano-Wolf
#
# Per spec m (linear in its columns x_m, log outcome):
#   D_m = sum_i s_i * [ exp( beta_m' (x_m[i,2012] - x_m_normal[i]) ) - 1 ]
#   s_i = county share of mean production; x_normal = county 1991-2020 mean of each
#   index column (an average year, matching "deviation from trend"); for the
#   rain-temperature spec the normal is built from mean rain and mean temperature
#   (then squared), not from the mean of the squares.
# Uncertainty: pairs bootstrap over states, the same drawn states for every spec in
# a draw; each draw is one fixest pass over all columns plus closed-form WLS.

# Rows of x2012 and xnormal per county, columns = every spec column
damage_inputs <- function(panel, counties, cols, event_year = 2012L, normal = c(1991L, 2020L)) {
  p <- panel[county_fips %in% counties]
  sq <- grep("_sq$", cols, value = TRUE)
  base <- unique(c(setdiff(cols, sq), sub("_sq$", "", sq)))
  xe <- p[year == event_year, c("county_fips", base), with = FALSE]
  xn <- p[year >= normal[1] & year <= normal[2], lapply(.SD, mean), by = county_fips, .SDcols = base]
  for (x in list(xe, xn)) for (q in sq) data.table::set(x, j = q, value = x[[sub("_sq$", "", q)]]^2)
  data.table::setkey(xe, county_fips); data.table::setkey(xn, county_fips)
  stopifnot(identical(xe$county_fips, xn$county_fips))
  list(id = xe$county_fips, dx = as.matrix(xe[, ..cols]) - as.matrix(xn[, ..cols]))
}

# Damage for every spec from a named list of betas
damage_all <- function(betas, specs, dx, s) {
  vapply(names(specs), function(m) {
    cm <- specs[[m]]
    if (!length(cm)) return(0)
    sum(s * (exp(drop(dx[, cm, drop = FALSE] %*% betas[[m]])) - 1))
  }, numeric(1))
}

# Betas for every spec on one data set: one fixest pass, then WLS per spec
betas_all <- function(d, specs, fe_tag) {
  cols <- unique(unlist(specs))
  fp <- fe_pass(d, cols, FE_FORMULAS[[fe_tag]])
  colnames(fp$resid) <- c("y", cols)
  lapply(specs, function(cm) wls(fp$resid[, cm, drop = FALSE], fp$resid[, "y"], d$w))
}

# One bootstrap data set: states drawn with replacement; a state drawn twice enters
# as two separate states with separate counties (fixed effects stay per copy)
boot_draw <- function(d, states) {
  pick <- sample(states, length(states), replace = TRUE)
  out <- data.table::rbindlist(lapply(seq_along(pick), function(k) {
    x <- d[state == pick[k]]
    x[, `:=`(county = paste0(county, "_", k), state = paste0(state, "_", k))]
  }))
  out[, `:=`(county = factor(county), state = factor(state))]
  out
}

# B bootstrap damages (B x specs matrix), in parallel over draws
boot_damage <- function(d, specs, fe_tag, dx, s, B = 999, seed = 1, workers = 8) {
  d <- data.table::copy(d)
  d[, `:=`(county = as.character(county), state = as.character(state))]
  states <- unique(d$state)
  one <- function(b) {
    set.seed(seed * 100000 + b)
    fixest::setFixest_nthreads(1)
    damage_all(betas_all(boot_draw(d, states), specs, fe_tag), specs, dx, s)
  }
  if (workers > 1) {
    future::plan(future::multisession, workers = workers)
    on.exit(future::plan(future::sequential))
    res <- future.apply::future_lapply(seq_len(B), one, future.seed = NULL,
      future.globals = list(d = d, states = states, specs = specs, fe_tag = fe_tag, dx = dx, s = s,
                            seed = seed, betas_all = betas_all, damage_all = damage_all,
                            boot_draw = boot_draw, fe_pass = fe_pass, wls = wls, FE_FORMULAS = FE_FORMULAS),
      future.packages = c("data.table", "fixest"))
  } else res <- lapply(seq_len(B), one)
  do.call(rbind, res)
}

# Romano-Wolf step-down max-|t| (studentised by bootstrap SE), plus unadjusted
# bootstrap p and Holm. est: named estimates; draws: B x m (same names)
romano_wolf <- function(est, draws) {
  se <- apply(draws, 2, stats::sd)
  t0 <- abs(est / se)
  tb <- abs(sweep(draws, 2, est) / rep(se, each = nrow(draws)))   # centred at the estimate
  o <- order(t0, decreasing = TRUE)
  p_rw <- numeric(length(est))
  for (j in seq_along(o)) {
    rest <- o[j:length(o)]
    p_rw[o[j]] <- mean(apply(tb[, rest, drop = FALSE], 1, max) >= t0[o[j]])
  }
  p_rw[o] <- cummax(p_rw[o])                                      # monotone
  p_raw <- colMeans(tb >= rep(t0, each = nrow(tb)))
  data.table::data.table(spec = names(est), est = est, se = se, t = est / se,
                         p_raw = p_raw, p_rw = p_rw, p_holm = stats::p.adjust(p_raw, "holm"))
}
