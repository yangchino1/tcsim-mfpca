# Copyright (c) 2026 Chi Yang, Faculty of Geographical Science, Beijing Normal University
# SPDX-License-Identifier: MIT
#
# MFPCA fitting, automatic rank detection and basis preparation.

create_track_basis <- function(N, order = 4L) {
  if (N < 2L) stop("At least two time points are needed to build the basis.")
  fda::create.bspline.basis(breaks = seq_len(N), norder = as.integer(order))
}

# Fit MFPCA with a shared B-spline basis for all element functions.
fit_mfpca <- function(mats, basis, weights, M, fit = FALSE, verbose = FALSE) {
  argvals <- seq_len(ncol(mats[[1L]]))
  fds <- lapply(mats, function(m) {
    funData::funData(argvals = argvals, X = m)
  })
  mfd <- funData::multiFunData(fds)
  expansions <- lapply(mats, function(z) {
    list(type = "fda", basis = basis)
  })
  MFPCA::MFPCA(
    mFData = mfd,
    M = as.integer(M),
    uniExpansions = expansions,
    weights = weights,
    fit = fit,
    verbose = verbose
  )
}

# Estimate the rank of the estimated covariance matrix.  The centred covariance
# of n curves has rank at most n - 1, so the largest eigenvalue that can be
# nonzero is min(n - 1, total basis dimension).  Eigenvalues below
# max(eigenvalue) * rank_tol are treated as numerical zeros.
estimate_mfpca_rank <- function(mats, basis, weights, cfg) {
  n <- nrow(mats[[1L]])
  p_basis <- length(mats) * basis$nbasis
  M_probe <- min(n - 1L, p_basis)
  if (M_probe < 1L) stop("Not enough curves to estimate the covariance rank.")
  # The probe may include numerically zero/negative eigenvalues (and hence
  # harmless sqrt warnings in MFPCA) when the true rank is much smaller than
  # n - 1.  Only the eigenvalues are used here; the final fit is refitted at
  # the detected rank below.
  fit_probe <- suppressWarnings(fit_mfpca(mats, basis, weights, M = M_probe))
  values <- fit_probe$values
  if (!any(is.finite(values))) stop("MFPCA returned no finite eigenvalues.")
  max_value <- max(values, na.rm = TRUE)
  if (!is.finite(max_value) || max_value <= 0) {
    stop("All MFPCA eigenvalues are non-positive.")
  }
  rank <- sum(is.finite(values) & values > max_value * cfg$rank_tol)
  if (rank < 1L) stop("Could not identify any positive MFPCA eigenvalue.")
  fit <- if (rank == M_probe) {
    fit_probe
  } else {
    fit_mfpca(mats, basis, weights, M = rank)
  }
  list(
    fit = fit,
    rank = rank,
    p_basis = p_basis,
    M_probe = M_probe,
    values_probe = values,
    basis = basis
  )
}
