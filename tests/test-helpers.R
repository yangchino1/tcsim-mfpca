# Copyright (c) 2026 Chi Yang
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
stopifnot(default_config()$impute$m == 5L)
stopifnot(default_config()$simulation$min_segment_length == 2L)
stopifnot(is.null(default_config()$simulation$pressure_fill))
stopifnot(default_config()$simulation$rmw_transform == "log")
stopifnot(is.null(default_config()$simulation$rmw_max))

# Basin coverage and pressure-policy helpers.
stopifnot(basin_info("WP")$pressure_start == 2002L)
stopifnot(basin_info("AL")$rmw_start == 2001L)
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

# RMW policy and variable selection.
cfg <- default_config()
cfg$basin <- "AL"
cfg$season_start <- 2001L
cfg$use_pressure <- NULL
cfg <- apply_pressure_policy(cfg, verbose = FALSE)
cfg <- apply_rmw_policy(cfg, verbose = FALSE)
stopifnot(!any(resolve_variables(cfg) == "RMW"))
cfg$use_rmw <- TRUE
cfg <- apply_rmw_policy(cfg, verbose = FALSE)
stopifnot("RMW" %in% resolve_variables(cfg))
cfg <- default_config()
cfg$basin <- "SH"
cfg$season_start <- 2001L
cfg$use_rmw <- TRUE
stopifnot(inherits(try(apply_rmw_policy(cfg, verbose = FALSE),
                       silent = TRUE), "try-error"))
cfg <- default_config()
cfg$use_rmw <- TRUE
stopifnot(grepl("_rmw\\.nc$", default_output_nc(cfg)))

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
cfg$simulation$min_segment_length <- 1L
stopifnot(length(extract_segments(0, 0, rep(5, 4), rep(1000, 4),
                                  rep(1, 4), rep(1, 4), rep(1, 4), cfg)) == 0L)
stopifnot(length(extract_segments(0, 0, c(5, 40, 40), rep(1000, 3),
                                  rep(1, 3), rep(1, 3), rep(1, 3), cfg)) == 1L)
stopifnot(length(simulate_one_year(1L, 0L, NULL, 1L, 1L, 1L, NULL, NULL,
                                   cfg)) == 0L)

# Simulated segments shorter than min_segment_length are dropped.
cfg <- default_config()
stopifnot(length(extract_segments(0, 0, 40, 1000, 1, 1, 1, cfg)) == 0L)
stopifnot(length(extract_segments(0, 0, c(5, 40, 40), rep(1000, 3),
                                  rep(1, 3), rep(1, 3), rep(1, 3), cfg)) == 1L)
stopifnot(length(extract_segments(0, 0, c(5, 40, 40, 40), rep(1000, 4),
                                  rep(1, 4), rep(1, 4), rep(1, 4), cfg)) == 1L)

# Two-point motion has complete speed and direction (last uses backward
# difference).
motion <- compute_motion(c(0, 1), c(0, 1), dt = 6)
stopifnot(length(motion$spd) == 2L, all(is.finite(motion$spd)),
          length(motion$dir) == 2L, all(is.finite(motion$dir)))

# pressure_fill = NULL resolves to the maximum imputed PRS; a user value wins.
cfg <- default_config()
tr <- data.frame(PRS = c(1000, 1010, 1005))
resolved <- resolve_pressure_fill(cfg, tr, "PRS")
stopifnot(resolved$simulation$pressure_fill == 1010)
cfg$simulation$pressure_fill <- 999
resolved <- resolve_pressure_fill(cfg, tr, "PRS")
stopifnot(resolved$simulation$pressure_fill == 999)

# After lysis, RMW is padded with the configured large radius.
tr <- data.frame(USA_ATCF_ID = c("A", "B", "B"), SEASON = 2001L,
                 RMW = c(50, 60, 70))

# Identity scale: raw values are padded with the raw fill constant.
cfg <- default_config()
cfg$simulation$rmw_transform <- "identity"
cfg$simulation$rmw_fill <- 1000
built <- build_padded_matrices(tr, "RMW", cfg)
stopifnot(identical(unname(built$mats$RMW["A", ]), c(50, 1000)))

cfg$simulation$rmw_fill <- "last"
built_last <- build_padded_matrices(tr, "RMW", cfg)
stopifnot(identical(unname(built_last$mats$RMW["A", ]), c(50, 50)))
stopifnot(identical(unname(built_last$mats$RMW["B", ]), c(60, 70)))

# Default log-scale RMW pipeline: transform before imputation, pad on the log
# scale, exponentiate back and apply rmw_min/rmw_max after simulation.
cfg <- default_config()
tr_log <- apply_rmw_transform(tr, cfg, "RMW")
stopifnot(identical(unname(tr_log$RMW), log(c(50, 60, 70))))

cfg$simulation$rmw_fill <- 1000
built_log <- build_padded_matrices(tr_log, "RMW", cfg)
stopifnot(identical(unname(built_log$mats$RMW["A", ]), log(c(50, 1000))))

post <- postprocess_rmw(log(c(50, 3, 400, 759)), cfg)
stopifnot(identical(post, c(50, 5, 400, 759)))   # default: no upper bound

cfg$simulation$rmw_max <- 400
stopifnot(identical(postprocess_rmw(log(c(50, 3, 400, 759)), cfg),
                    c(50, 5, 400, 400)))

# rmw_max = "auto" resolves to the maximum imputed RMW on the nmile scale.
cfg <- default_config()
cfg$simulation$rmw_max <- "auto"
tr_auto <- data.frame(RMW = log(c(50, 230, 70)))
resolved <- resolve_rmw_max(cfg, tr_auto, "RMW")
stopifnot(resolved$simulation$rmw_max == 230)
cfg$simulation$rmw_transform <- "identity"
cfg$simulation$rmw_max <- "auto"
resolved <- resolve_rmw_max(cfg, data.frame(RMW = c(50, 230, 70)), "RMW")
stopifnot(resolved$simulation$rmw_max == 230)
cfg$simulation$rmw_max <- 300
resolved <- resolve_rmw_max(cfg, data.frame(RMW = c(50, 230, 70)), "RMW")
stopifnot(resolved$simulation$rmw_max == 300)

cat("All helper tests passed.\n")
