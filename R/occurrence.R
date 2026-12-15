# Copyright (c) 2026 Chi Yang, Faculty of Geographical Science, Beijing Normal University
# SPDX-License-Identifier: MIT
#
# Annual TC occurrence model: Conway-Maxwell-Poisson (CMP) regression
# (Sellers and Shmueli, 2010).  The CMP distribution handles both
# over-dispersion (nu < 1) and under-dispersion (nu > 1); Poisson is the
# special case nu = 1.

fit_occurrence <- function(counts, cfg) {
  if (length(counts) < 2L) {
    stop("At least two annual counts are needed to fit the occurrence model.")
  }
  if (!requireNamespace("COMPoissonReg", quietly = TRUE)) {
    stop("Package 'COMPoissonReg' is required.")
  }
  dat <- data.frame(OCC = as.integer(counts))
  fit <- COMPoissonReg::glm.cmp(OCC ~ 1, data = dat)
  coefs <- stats::coef(fit)
  if (length(coefs) < 2L) stop("Unexpected CMP coefficient vector.")
  lambda <- exp(coefs[[1L]])
  nu <- exp(coefs[[2L]])
  if (!is.finite(lambda) || !is.finite(nu) || lambda <= 0 || nu <= 0) {
    stop("The fitted CMP parameters are not positive and finite.")
  }
  list(
    fit = fit,
    lambda = unname(lambda),
    nu = unname(nu),
    counts = as.integer(counts),
    mean = mean(counts),
    variance = stats::var(counts)
  )
}

simulate_annual_counts <- function(nyears, occurrence, seed) {
  set.seed(seed)
  as.integer(COMPoissonReg::rcmp(
    n = as.integer(nyears),
    lambda = occurrence$lambda,
    nu = occurrence$nu
  ))
}
