# Model Confidence Set (Hansen, Lunde and Nason 2011) on a year-loss matrix
#
# L: T x M matrix of losses, rows = held-out years in time order, columns = models.
# Years are resampled (iid, or moving blocks), the same draws for every model, so the
# cross-model correlation is kept. Each round tests "all remaining models are equally
# good"; if rejected, the worst model is dropped. A model's MCS p-value is the largest
# test p-value up to the round it was dropped; the set at level alpha is every model
# with p-value >= alpha.
#   stat = "Tmax": each model's mean loss against the set average, studentised
#   stat = "TR":   largest studentised pairwise difference

boot_index <- function(n_t, B, block = 1, seed = 1) {
  set.seed(seed)
  if (block <= 1) return(matrix(sample.int(n_t, n_t * B, replace = TRUE), B, n_t))
  n_b <- ceiling(n_t / block)
  t(vapply(seq_len(B), function(b) {
    s <- sample.int(n_t - block + 1, n_b, replace = TRUE)
    as.vector(outer(0:(block - 1), s, `+`))[seq_len(n_t)]
  }, integer(n_t)))
}

mcs <- function(L, B = 5000, block = 1, stat = c("Tmax", "TR"), seed = 1) {
  stat <- match.arg(stat)
  stopifnot(!anyNA(L), ncol(L) >= 2, !is.null(colnames(L)))
  idx <- boot_index(nrow(L), B, block, seed)
  mu  <- colMeans(L)
  mub <- t(apply(idx, 1, function(i) colMeans(L[i, , drop = FALSE])))   # B x M
  alive <- colnames(L)
  p_round <- c(); dropped <- c()
  while (length(alive) > 1) {
    m <- mu[alive]; mb <- mub[, alive, drop = FALSE]
    if (stat == "Tmax") {
      d  <- m - mean(m)
      db <- sweep(mb - rowMeans(mb), 2, d)              # centred bootstrap deviations
      se <- sqrt(colMeans(db^2))
      t_obs <- d / se
      t_b <- apply(sweep(db, 2, se, "/"), 1, max)
      worst <- names(which.max(t_obs))
      p <- mean(t_b >= max(t_obs))
    } else {
      k <- length(alive)
      D  <- outer(m, m, "-")
      tij <- matrix(0, k, k, dimnames = list(alive, alive)); tmax_b <- numeric(B)
      for (i in seq_len(k - 1)) for (j in (i + 1):k) {
        dbij <- (mb[, i] - mb[, j]) - D[i, j]
        se <- sqrt(mean(dbij^2))
        tij[i, j] <- D[i, j] / se; tij[j, i] <- -tij[i, j]
        tmax_b <- pmax(tmax_b, abs(dbij) / se)
      }
      worst <- alive[which.max(apply(tij, 1, max))]
      p <- mean(tmax_b >= max(abs(tij)))
    }
    p_round <- c(p_round, p); dropped <- c(dropped, worst)
    alive <- setdiff(alive, worst)
  }
  p_mcs <- c(cummax(p_round), 1)
  out <- data.table::data.table(spec = c(dropped, alive), mcs_p = p_mcs,
                                drop_order = seq_along(p_mcs), mean_loss = mu[c(dropped, alive)])
  out[order(-mcs_p, mean_loss)]
}
