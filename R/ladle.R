# Copyright (c) 2026 Chi Yang, Faculty of Geographical Science, Beijing Normal University
# SPDX-License-Identifier: MIT
#
# Ladle estimator of the number of leading components (Luo and Li, 2016).
#
# This is an MFPCA-specific implementation of the published method.  It does
# not reproduce the multi-method ladle() function distributed with the
# supplementary material.
#
# The supplementary R code to Luo and Li (2016) computes, for k = 1, ..., r,
#
#   f_n^0(k) = average_bootstrap { 1 - |det(B_k*^T B_k)| },
#
# where B_k and B_k* are the leading k eigenvectors of the full-sample and
# bootstrap covariance estimates.  Two details matter for MFPCA:
#
#   1. MFPCA returns eigenvectors v of B Q (B = basis Gram matrix, Q =
#      coefficient covariance).  The coefficient vectors c of the eigenfunctions
#      satisfy c propto B^{-1} v and are orthonormal with respect to B.  The
#      raw v vectors are not orthonormal, so det(v*^T v) is not the function-
#      space subspace overlap.  We therefore transform v to coordinates z with
#      z^T z = c^T B c for every bootstrap sample before computing the overlap.
#   2. The supplementary code uses p = number of coordinates of the candidate
#      matrix and r = floor(p / log(p)) for p > 10.  For the functional
#      covariance we use p = "rank" (the number of nonzero eigenvalues) by
#      default, and retain p = "basis" (M+ = sum_j M_j) as an option.

ladle_rule <- function(p) {
  if (p > 10) as.integer(p / log(p)) else as.integer(p - 1L)
}

# Compute the ladle objective for one value of p from a vector of fn0 values
# (index 1 corresponds to k = 0) and the leading eigenvalues.
ladle_objective <- function(fn0, lambda, p) {
  r <- ladle_rule(p)
  r <- min(r, length(fn0) - 1L, length(lambda) - 1L)
  if (r < 1L) stop("The ladle estimator has no candidate order (r < 1).")
  fn0 <- fn0[seq_len(r + 1L)]
  lambda <- lambda[seq_len(r + 1L)]
  fn <- fn0 / (1 + sum(fn0))
  phin <- lambda / (1 + sum(lambda))
  gn <- fn + phin
  list(
    p = p,
    r = r,
    fn0 = fn0,
    fn = fn,
    lam = lambda,
    phin = phin,
    gn = gn,
    d = which.min(gn) - 1L
  )
}

ladle_rank <- function(mats, basis, weights, fit, rank, cfg,
                       transforms = NULL, verbose = TRUE) {
  n <- nrow(mats[[1L]])
  nboot <- cfg$ladle$nboot %||% as.integer(n / 2)
  nboot <- as.integer(nboot)
  if (!is.finite(nboot) || nboot < 1L) {
    stop("cfg$ladle$nboot must be a positive integer.")
  }
  p_basis <- length(mats) * basis$nbasis
  p_value <- if (identical(cfg$ladle$p, "basis")) p_basis else rank
  r <- ladle_rule(p_value)
  if (r < 1L) {
    stop("The number of candidate components (r = ", r, ") is less than one.")
  }
  if (r >= rank) {
    warning("The ladle search range r = ", r,
            " reaches the estimated covariance rank (", rank,
            "); it has been reduced to rank - 1.")
    r <- rank - 1L
  }
  if (r < 1L) stop("The estimated covariance rank is too small for the ladle estimator.")

  if (is.null(transforms)) {
    transforms <- make_vector_transform(rep(list(basis), length(mats)))
  }
  V_full <- fit$vectors[, seq_len(r), drop = FALSE]
  Z_full <- transform_mfpca_vectors(V_full, transforms)
  lambda <- fit$values[seq_len(r + 1L)]
  if (length(lambda) < r + 1L) stop("Not enough eigenvalues for the ladle estimator.")

  fn0 <- numeric(r + 1L)                 # function-space overlaps
  n_ok <- 0L
  argvals <- seq_len(ncol(mats[[1L]]))

  for (b in seq_len(nboot)) {
    set.seed(cfg$ladle$seed + b)
    drawn <- FALSE
    for (attempt in seq_len(10L)) {
      u <- sample.int(n, n, replace = TRUE)
      mats_b <- lapply(mats, function(m) m[u, , drop = FALSE])
      w_b <- variance_weights(mats_b, argvals)
      if (all(is.finite(w_b)) && all(w_b > 0)) {
        drawn <- TRUE
        break
      }
    }
    if (!drawn) {
      stop("Could not draw a bootstrap sample with positive finite weights.")
    }
    fit_b <- tryCatch(
      fit_mfpca(mats_b, basis, w_b, M = r),
      error = function(e) {
        stop("MFPCA failed in bootstrap replicate ", b, ": ",
             conditionMessage(e), call. = FALSE)
      }
    )
    V_b <- fit_b$vectors[, seq_len(r), drop = FALSE]
    Z_b <- transform_mfpca_vectors(V_b, transforms)

    ov <- prefix_overlaps(Z_b, Z_full)
    fn0[seq_len(r) + 1L] <- fn0[seq_len(r) + 1L] + (1 - ov)
    n_ok <- n_ok + 1L
    if (verbose && (b %% 25L == 0L || b == nboot)) {
      message("Ladle bootstrap: ", b, "/", nboot)
    }
  }

  fn0 <- fn0 / n_ok
  fn0[1L] <- 0
  res <- ladle_objective(fn0, lambda, p_value)
  res$nboot <- n_ok
  res$seed <- cfg$ladle$seed
  res$rank <- rank
  res$p_basis <- p_basis
  res
}

# Base-R diagnostic plot of the ladle objective.
plot_ladle <- function(res, file = NULL) {
  obj <- res
  if (is.null(file)) stop("'file' must be a path for the PNG output.")
  grDevices::png(file, width = 1200, height = 800, res = 130)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::plot(obj$gn ~ seq(0L, obj$r), type = "b", pch = 19,
                 xlab = "Number of components k",
                 ylab = expression(g[n](k)),
                 main = paste0("Ladle plot (p = ", obj$p, ", r = ", obj$r, ")"))
  graphics::abline(v = obj$d, lty = 2, col = "red")
  graphics::legend("topright", legend = paste("d =", obj$d),
                   lty = 2, col = "red", bty = "n")
  invisible(file)
}
