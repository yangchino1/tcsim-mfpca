# Copyright (c) 2026 Chi Yang, Faculty of Geographical Science, Beijing Normal University
# SPDX-License-Identifier: MIT
#
# Unit tests for the pure helper functions and the MFPCA vector transform.
# Run from the repository root: Rscript tests/test-helpers.R

for (f in c("config.R", "utils.R", "data-prep.R", "mfpca-fit.R", "ladle.R",
            "occurrence.R", "simulation.R", "netcdf-io.R")) {
  source(file.path("R", f))
}

stopifnot(identical(ladle_rule(10), 9L))
stopifnot(identical(ladle_rule(11), as.integer(11 / log(11))))
stopifnot(identical(ladle_rule(882), 130L))

# Basin coverage and pressure-policy helpers.
stopifnot(basin_info("WP")$pressure_start == 2002L)
stopifnot(inherits(try(basin_info("SL"), silent = TRUE), "try-error"))
cfg <- default_config()
cfg$basin <- "AL"
cfg$season_start <- 2001L
cfg$use_pressure <- NULL
cfg <- apply_pressure_policy(cfg, verbose = FALSE)
stopifnot(isTRUE(cfg$use_pressure))
cfg <- default_config()
cfg$basin <- "WP"
cfg$season_start <- 2001L
cfg$use_pressure <- NULL
cfg <- apply_pressure_policy(cfg, verbose = FALSE)
stopifnot(isFALSE(cfg$use_pressure))
cfg <- default_config()
cfg$basin <- "WP"
cfg$season_start <- 2001L
cfg$use_pressure <- TRUE
stopifnot(inherits(try(apply_pressure_policy(cfg, verbose = FALSE),
                       silent = TRUE), "try-error"))

# Prefix overlaps for identical and orthogonal bases.
A <- diag(3)
stopifnot(all.equal(prefix_overlaps(A, A), rep(1, 3)))
B <- A[, c(2, 1, 3)]
stopifnot(abs(subspace_overlap(A[, 1, drop = FALSE], B[, 1, drop = FALSE])) < 1e-12)

# MFPCA returns vectors of B Q, not orthonormal coefficient vectors.  The
# transform must give z with z^T z = I without changing the represented
# function (up to normalization).
set.seed(42)
N <- 20L
n <- 10L
X <- matrix(rnorm(n * N), n, N)
mats <- list(ONE = X)
basis <- create_track_basis(N, 4L)
fit <- fit_mfpca(mats, basis, weights = 1, M = 4L)
tr <- make_vector_transform(list(basis))
Z <- transform_mfpca_vectors(fit$vectors[, 1:4, drop = FALSE], tr)
stopifnot(max(abs(crossprod(Z) - diag(4))) < 1e-8)
# Recover c = R^{-1} z (R = chol(B)) and compare with the fitted functions.
R <- chol(fda::inprod(basis, basis))
C <- solve(R, Z)
argvals <- seq_len(N)
basmat <- t(fda::getbasismatrix(argvals, basis))
f_from_C <- t(C) %*% basmat
f_fit <- fit$functions[[1L]]@X[1:4, , drop = FALSE]
# Eigenvectors may have arbitrary signs; compare each column up to sign.
for (j in 1:4) {
  e1 <- max(abs(f_from_C[j, ] - f_fit[j, ]))
  e2 <- max(abs(f_from_C[j, ] + f_fit[j, ]))
  stopifnot(min(e1, e2) < 1e-8)
}

# Date regularization must not skip a day when the first day has four records.
make_seg <- function(dat) {
  data.frame(DAT = dat, LON = 0, LAT = 0, MWS = 40, PRS = 1000,
             SPD = 10, DIR = 90)
}
seg <- assign_sim_time(make_seg(c(10, 10, 10, 10, 11, 11, 11, 11)), 1L)
stopifnot(identical(seg$DAT, c(10, 10, 10, 10, 11, 11, 11, 11)))
stopifnot(identical(as.numeric(seg$H), c(0, 6, 12, 18, 0, 6, 12, 18)))
stopifnot(all(seg$Y == 1))

# Starting at 18 Z: the first day has one record.
seg <- assign_sim_time(make_seg(c(10, 11, 11, 11, 11)), 1L)
stopifnot(identical(as.numeric(seg$H), c(18, 0, 6, 12, 18)))
stopifnot(identical(seg$DAT, c(10, 11, 11, 11, 11)))

# A track crossing the end of a non-leap year advances the year.
seg <- assign_sim_time(make_seg(c(365, 365, 365, 365, 365, 365)), 7L)
stopifnot(identical(as.numeric(seg$Y), c(7, 7, 7, 7, 8, 8)))
stopifnot(identical(as.numeric(seg$DAT), c(365, 365, 365, 365, 1, 1)))

# 3-hourly records: eight records per day.
seg <- assign_sim_time(make_seg(rep(10, 8)), 1L, dt = 3)
stopifnot(identical(as.numeric(seg$H), seq(0, 21, by = 3)))
stopifnot(all(seg$DAT == 10))

# Zero-count years and all-weak tracks return empty lists rather than 1:0 loops.
cfg <- default_config()
stopifnot(length(extract_segments(0, 0, rep(5, 4), rep(1000, 4),
                                  rep(1, 4), rep(1, 4), rep(1, 4), cfg)) == 0L)
stopifnot(length(extract_segments(0, 0, c(5, 40, 40), rep(1000, 3),
                                  rep(1, 3), rep(1, 3), rep(1, 3), cfg)) == 1L)
stopifnot(length(simulate_one_year(1L, 0L, NULL, 1L, 1L, 1L, NULL, NULL,
                                   cfg)) == 0L)

cat("All helper tests passed.\n")
