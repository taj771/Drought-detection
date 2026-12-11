# Step 5 mechanism M3: could the race find the right index if one were right?
#
# 10/11 found every index + sr spec tied with sr, at county and at national level. A tie
# can mean the specs are truly equivalent, or that 43 years are too few to tell them
# apart. Here each spec in turn is made the truth and the race is rerun on simulated
# yields whose answer is known.
#
# Data-generating process for truth j (F3, full sample by default):
#   y*_ct = yfit_j,ct + lambda * v_t * u_j,ct
#   yfit_j   in-sample fit of spec j (county effects, state trends, its index + sr terms)
#   u_j      its in-sample residuals (real noise: floods, 2003, spatial correlation)
#   v_t      +1/-1 per year, the same for every county (wild bootstrap by year), so each
#            year keeps its noise size and its spatial pattern
#   lambda   noise scale; lambda = 1/sqrt(k) acts like k times as many years (to first
#            order the DM statistic grows with sqrt(T)/lambda), k = 1, 2, 4, 8, 16
# The racers are sr and the 36 index + sr specs. Truths are the same 37 (truth sr = no
# index matters, which measures false alarms). Each replicate is scored as in 08/11:
# leave-one-year-out, county loss (weighted MSE per held-out year) and national loss
# (squared error of the production-weighted national log yield of the held-out year).
#
# Speed: every spec is linear given the fixed effects, so the leave-one-year-out fit is
# a closed-form projection (county dummies + state linear and quadratic trends, a sparse
# Cholesky per fold). A replicate only changes the signs v_t, and the projection is
# linear in y, so each fold projects one column per training year per truth and every
# replicate is a matrix product. The first fold is checked against fold_losses (the
# engine used everywhere else) with v = 1 and lambda = 1, which reproduces the real data.
#
# Reports per truth, noise scale and scoring:
#   pick     share of replicates where the truth has the lowest mean loss of the 37
#   fam/win/form  share where the winner has the truth's family / window / form
#   power_sr one-sided DM (Newey-West lag 1) truth better than sr at 5%
#   ruled_out share of the 36 rivals the truth beats at 5% after Holm (a cheap stand-in
#            for how small a confidence set could get)
#   rank     median rank of the truth (1 = best)
#   false_alarm (truth sr only) share of replicates where any index + sr spec beats sr
#            at 5% after Holm
# Out: derived/race/<crop>_power_sim{,_confusion}.csv
# Run: Rscript Codes/us_mock/05_horse_race/12_power_sim.R [corn|soybeans] [full|rainfed10] [R]

source(here::here("Codes/us_mock/R/utils.R"))
source(here::here("Codes/us_mock/R/hr_engine.R"))
source(here::here("Codes/us_mock/R/hr_sample.R"))

args <- commandArgs(trailingOnly = TRUE)
crop_name <- if (length(args) >= 1) args[1] else "corn"
smp       <- if (length(args) >= 2) args[2] else "full"
n_rep     <- if (length(args) >= 3) as.integer(args[3]) else 100L
n_truth_max <- if (length(args) >= 4) as.integer(args[4]) else Inf   # for timing runs only
k_years <- c(1, 2, 4, 8, 16)
lambdas <- 1 / sqrt(k_years)
cfg <- read_config()
out_dir <- data_path(cfg, "derived", "race")

look  <- read_pq(cfg, "derived", "panel_lookup.parquet")
panel <- add_weather_terms(read_pq(cfg, "derived", "panel_county.parquet"),
                           dd = read_pq(cfg, "derived", "degree_days_county.parquet"))
base <- race_specs(look)
idx <- setdiff(names(base), c("fe_only", "weather_pr_tmean", "weather_sr"))
sr <- base$weather_sr
s <- list(sr = sr)
for (k in idx) s[[paste0(k, "+sr")]] <- c(k, sr)
racers <- s                                  # 37 specs, no fe_only
truths <- names(racers)[seq_len(min(length(racers), n_truth_max))]
cols <- unique(unlist(racers))

counties <- NULL
if (smp == "rainfed10") {
  cw  <- read_pq(cfg, "derived", "geo_crosswalk.parquet")
  irr <- merge(read_pq(cfg, "derived", "irrigation_county.parquet")[crop == crop_name], cw[, .(county_fips, east_100)],
               by = "county_fips", all.y = TRUE)
  counties <- irr[!is.na(share_early) & east_100 & share_early < 0.10, county_fips]
}
d <- yield_sample(cfg, crop_name, panel, spec_list(racers), counties = counties)$data
years <- sort(unique(d$year)); n_y <- length(years)
log_msg(crop_name, " ", smp, ": ", nrow(d), " county-years, ", data.table::uniqueN(d$county), " counties, ",
        n_y, " years; ", length(truths), " truths x ", n_rep, " replicates x ", length(lambdas), " noise scales")
sh <- d[, .(sh = w[1] * mean(exp(y))), by = county]
d[sh, sh := i.sh, on = "county"]

# Sparse fixed-effect design: county dummies + state x t + state x t^2 (= F3)
fe_design <- function(dd, cl, sl) {
  n <- nrow(dd); ci <- match(as.character(dd$county), cl); si <- match(as.character(dd$state), sl)
  stopifnot(!anyNA(ci), !anyNA(si))
  Matrix::sparseMatrix(i = rep(seq_len(n), 3), j = c(ci, length(cl) + si, length(cl) + length(sl) + si),
                       x = c(rep(1, n), dd$t, dd$t2), dims = c(n, length(cl) + 2 * length(sl)))
}
projector <- function(D, w) {
  ch <- Matrix::Cholesky(Matrix::crossprod(D, D * w))
  function(Y) as.matrix(Matrix::solve(ch, Matrix::crossprod(D, Y * w)))   # FE coefficients
}

# Truths: in-sample fit on the full sample
cl <- levels(droplevels(d$county)); sl <- levels(droplevels(d$state))
D_all <- fe_design(d, cl, sl); coef_all <- projector(D_all, d$w)
X_all <- as.matrix(d[, c("y", cols), with = FALSE])
R_all <- X_all - as.matrix(D_all %*% coef_all(X_all))
beta <- lapply(racers, function(cm) wls(R_all[, cm, drop = FALSE], R_all[, "y"], d$w))
U <- vapply(names(racers), function(j) R_all[, "y"] - drop(R_all[, racers[[j]], drop = FALSE] %*% beta[[j]]), numeric(nrow(d)))
Yfit <- d$y - U
chk <- engine_beta(d, sr, "F3")
stopifnot("full-sample projection differs from fixest" = max(abs(chk - beta$sr)) < 1e-6)

# Year signs: one column per replicate, shared by every truth and fold (one simulated world)
set.seed(20261209)
V <- matrix(sample(c(-1, 1), n_y * n_rep, replace = TRUE), n_y, n_rep, dimnames = list(years, NULL))

n_r <- length(racers); rn <- names(racers)
Lc <- Ln <- lapply(setNames(truths, truths), function(j) array(NA_real_, c(n_y, n_r, n_rep, length(lambdas))))

t_start <- Sys.time()
for (fi in seq_along(years)) {
  t0 <- years[fi]
  tr <- which(d$year != t0)
  te <- which(d$year == t0 & d$county %in% unique(d$county[tr]))
  dtr <- d[tr]; dte <- d[te]
  clf <- unique(as.character(dtr$county)); slf <- unique(as.character(dtr$state))
  Dtr <- fe_design(dtr, clf, slf); Dte <- fe_design(dte, clf, slf)
  coef_f <- projector(Dtr, dtr$w)
  Xtr <- X_all[tr, ]; Xte <- X_all[te, ]
  cx <- coef_f(Xtr)
  Rtr <- Xtr - as.matrix(Dtr %*% cx); Rte <- Xte - as.matrix(Dte %*% cx)
  wtr <- dtr$w; wte <- dte$w
  C <- crossprod(Rtr * wtr, Rtr)
  A <- lapply(racers, function(cm) solve(C[cm, cm, drop = FALSE]))
  ytr_yr <- match(dtr$year, years); trY <- setdiff(seq_len(n_y), fi)
  Vtr <- V[trY, , drop = FALSE]; vte <- V[fi, ]

  # Engine check on the first fold: v = 1, lambda = 1 gives back the real data
  if (fi == 1) {
    eng <- fold_losses(d, spec_list(racers[c("sr", rn[2])]), "F3", t0, keep_rows = TRUE)$rows
    for (m in c("sr", rn[2])) {
      cm <- racers[[m]]
      b <- A[[m]] %*% crossprod(Rtr[, cm, drop = FALSE] * wtr, Rtr[, "y"])
      e <- Rte[, "y"] - drop(Rte[, cm, drop = FALSE] %*% b)
      e_eng <- eng[spec == m][match(as.character(dte$county), as.character(county)), err]
      stopifnot("closed-form fold differs from the engine" = max(abs(e - e_eng)) < 1e-6)
    }
    log_msg("  fold check against the engine passed")
  }

  for (j in truths) {
    cj <- racers[[j]]; bj <- beta[[j]]
    sig_te <- drop(Rte[, cj, drop = FALSE] %*% bj)
    # Noise split by training year: column tau holds u_j in year tau, zero elsewhere
    Up <- Matrix::sparseMatrix(i = seq_along(tr), j = match(ytr_yr, trY), x = U[tr, j], dims = c(length(tr), length(trY)))
    cu <- coef_f(Up)
    fep <- as.matrix(Dte %*% cu)                       # FE prediction of each noise column on test rows
    Q <- as.matrix(Matrix::crossprod(Rtr * wtr, Up))   # X'W noise, all columns (X is W-orthogonal to the FE)
    noise_te <- outer(U[te, j], vte) - fep %*% Vtr     # n_te x R, before lambda
    nz_lvl <- outer(U[te, j], vte)
    for (li in seq_along(lambdas)) {
      lam <- lambdas[li]
      r_te <- sig_te + lam * noise_te
      ystar <- Yfit[te, j] + lam * nz_lvl
      Ynat <- log(colSums(dte$sh * exp(ystar)) / sum(dte$sh))
      for (mi in seq_len(n_r)) {
        cm <- racers[[mi]]
        bm <- drop(A[[mi]] %*% (C[cm, cj, drop = FALSE] %*% bj)) + lam * (A[[mi]] %*% Q[cm, , drop = FALSE] %*% Vtr)
        err <- r_te - Rte[, cm, drop = FALSE] %*% bm
        Lc[[j]][fi, mi, , li] <- colSums(wte * err^2) / sum(wte)
        Pnat <- log(colSums(dte$sh * exp(ystar - err)) / sum(dte$sh))
        Ln[[j]][fi, mi, , li] <- (Ynat - Pnat)^2
      }
    }
  }
  if (fi %in% c(1, 5, 20, n_y)) log_msg("  fold ", fi, "/", n_y, " done, ", format(round(Sys.time() - t_start, 1)))
}

# DM p-values (one-sided, H1: column a has lower loss than each column of B), Newey-West lag 1
dm_mat <- function(a, B) {
  U <- a - B; n <- nrow(U); E <- sweep(U, 2, colMeans(U))
  v <- colSums(E^2) / n + 2 * 0.5 * colSums(E[-1, , drop = FALSE] * E[-n, , drop = FALSE]) / n
  stats::pnorm(colMeans(U) / sqrt(pmax(v, 1e-300) / n))
}
parts <- function(x) {
  x <- sub("[+]sr$", "", x)
  data.table::data.table(family = sub("_[0-9]+__.*", "", x), window = sub("^[a-z_]+?_([0-9]+)__.*", "\\1", x),
                         form = vapply(strsplit(x, "__"), `[`, "", 2))
}
pr <- parts(rn); pr[rn == "sr", c("family", "window", "form") := "none"]

res <- list(); conf <- list()
for (j in truths) {
  ji <- match(j, rn)
  for (sc in c("county", "national")) {
    Lj <- if (sc == "county") Lc[[j]] else Ln[[j]]
    for (li in seq_along(lambdas)) {
      out <- vapply(seq_len(n_rep), function(r) {
        L <- Lj[, , r, li]
        mu <- colMeans(L); win <- which.min(mu)
        p_riv <- dm_mat(L[, ji], L[, -ji, drop = FALSE])
        p_sr <- if (j == "sr") NA_real_ else dm_mat(L[, ji], L[, 1, drop = FALSE])
        # rival better than sr: the DM statistic for sr-better with the sign flipped, so p = 1 - p
        fa <- if (j == "sr") as.numeric(any(stats::p.adjust(1 - dm_mat(L[, 1], L[, -1, drop = FALSE]), "holm") < 0.05)) else NA_real_
        c(win = win, rank = rank(mu)[ji], p_sr = p_sr, ruled = mean(stats::p.adjust(p_riv, "holm") < 0.05), fa = fa)
      }, numeric(5))
      win <- out["win", ]
      res[[length(res) + 1]] <- data.table::data.table(
        crop = crop_name, sample = smp, truth = j, scoring = sc, k_years = k_years[li], years_equiv = n_y * k_years[li],
        pick = mean(win == ji), fam = mean(pr$family[win] == pr$family[ji]), win_same = mean(pr$window[win] == pr$window[ji]),
        form = mean(pr$form[win] == pr$form[ji]), power_sr = mean(out["p_sr", ] < 0.05), ruled_out = mean(out["ruled", ]),
        rank = stats::median(out["rank", ]), false_alarm = mean(out["fa", ]))
      if (li == 1) conf[[length(conf) + 1]] <- data.table::data.table(crop = crop_name, sample = smp, scoring = sc, truth = j,
                                                                    winner = rn[win])[, .N, by = .(crop, sample, scoring, truth, winner)]
    }
  }
}
res <- data.table::rbindlist(res); conf <- data.table::rbindlist(conf)

tag <- if (smp == "full") "" else paste0("_", smp)
data.table::fwrite(res, file.path(out_dir, paste0(crop_name, "_power_sim", tag, ".csv")))
data.table::fwrite(conf, file.path(out_dir, paste0(crop_name, "_power_sim_confusion", tag, ".csv")))

pct <- function(v) round(100 * v, 1)
log_msg("Mean over index truths (chance pick = 1/37 = 2.7%, same family 1/3, window 1/3, form 1/4):")
print(res[truth != "sr", .(pick = pct(mean(pick)), fam = pct(mean(fam)), window = pct(mean(win_same)), form = pct(mean(form)),
                           power_sr = pct(mean(power_sr)), ruled_out = pct(mean(ruled_out)), rank = stats::median(rank)),
          by = .(scoring, years_equiv)])
log_msg("Truth sr (no index matters): false alarm rate, and how often sr wins:")
print(res[truth == "sr", .(scoring, years_equiv, false_alarm = pct(false_alarm), sr_wins = pct(pick))])
log_msg("wrote ", out_dir, "/", crop_name, "_power_sim", tag, "{,_confusion}.csv; total ", format(round(Sys.time() - t_start, 1)))
