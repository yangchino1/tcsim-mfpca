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
stopifnot(is.null(default_config()$obs_output))

# CLI overrides: --rmw_max=NULL maps to no cap; obs_output is parsed.
cfg <- default_config()
cfg <- apply_cli_overrides(cfg, parse_cli_args("--rmw_max=NULL"))
stopifnot(is.null(cfg$simulation$rmw_max))
cfg <- default_config()
cfg <- apply_cli_overrides(cfg, parse_cli_args("--rmw_max=auto"))
stopifnot(identical(cfg$simulation$rmw_max, "auto"))
cfg <- default_config()
cfg <- apply_cli_overrides(cfg, parse_cli_args("--rmw_max=230"))
stopifnot(identical(cfg$simulation$rmw_max, 230))
cfg <- default_config()
cfg <- apply_cli_overrides(cfg, parse_cli_args("--obs_output=auto"))
stopifnot(identical(cfg$obs_output, "auto"))
cfg <- default_config()
cfg$use_rmw <- TRUE
stopifnot(grepl("_rmw_obs\\.nc$", default_obs_output_nc(cfg)))

# Data-source policy: agency.
stopifnot(default_config()$agency == "usa")
cfg <- default_config()
cfg <- apply_cli_overrides(cfg, parse_cli_args("--agency=cma"))
stopifnot(identical(cfg$agency, "cma"))
cfg <- default_config()
cfg$agency <- "cma"
cfg <- apply_agency_policy(cfg, verbose = FALSE)
stopifnot(identical(cfg$basin, "WP"))
stopifnot(identical(cfg$simulation$mws_round, 1L))
stopifnot(is.null(cfg$simulation$mws_min), is.null(cfg$lmi_threshold))
cfg <- default_config()
cfg$agency <- "cma"
cfg$use_rmw <- TRUE
stopifnot(inherits(try(apply_agency_policy(cfg, verbose = FALSE),
                       silent = TRUE), "try-error"))
cfg <- default_config()
cfg$agency <- "cma"
cfg$basin <- "WP"
stopifnot(identical(agency_suffix(cfg), "_cma"))
stopifnot(grepl("_cma\\.nc$", default_output_nc(cfg)))
stopifnot(grepl("_cma_obs\\.nc$", default_obs_output_nc(cfg)))
cfg <- default_config()
cfg$agency <- "cma"
cfg$use_pressure <- NULL
cfg <- apply_pressure_policy(cfg, verbose = FALSE)
stopifnot(isTRUE(cfg$use_pressure))
cfg <- default_config()
cfg$agency <- "cma"
cfg$season_start <- 1979L
cfg$use_pressure <- TRUE
stopifnot(inherits(try(apply_pressure_policy(cfg, verbose = FALSE),
                       silent = TRUE), "try-error"))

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
cfg$simulation$rmw_transform <- "identity"
stopifnot(grepl("_rmw_identity\\.nc$", default_output_nc(cfg)))
cfg <- default_config()
stopifnot(!grepl("_rmw", default_output_nc(cfg)))
stopifnot(identical(rmw_suffix(cfg), ""))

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
tr <- data.frame(TRACK_ID = c("A", "B", "B"), SEASON = 2001L,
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

# The raw-observation NetCDF keeps every gap as NA and mirrors the simulation
# layout.
if (requireNamespace("ncdf4", quietly = TRUE)) {
  raw <- data.frame(
    TRACK_ID = c("AL01", "AL01", "AL02", "AL02", "AL02"),
    SEASON = rep(2001L, 5), DATE = c(200L, 200L, 201L, 201L, 201L),
    ISO_TIME = as.POSIXct(c("2001-07-19 00:00:00", "2001-07-19 06:00:00",
                            "2001-07-20 00:00:00", "2001-07-20 06:00:00",
                            "2001-07-20 12:00:00"), tz = "UTC"),
    LON = c(-60, -61, 10, 10.5, NA), LAT = c(15, 15.5, 20, 21, 21),
    USA_WIND = c(30, 35, NA, 40, 45),
    USA_PRES = c(1000, NA, 995, 990, 985),
    STORM_SPEED = c(5, 5, 6, 6, 6), STORM_DIR = c(90, 90, 45, 45, 45),
    USA_RMW = c(50, NA, 60, 65, 70),
    stringsAsFactors = FALSE
  )
  tmp <- tempfile(fileext = ".nc")
  write_obs_netcdf(raw, tmp, include_rmw = TRUE)
  nc <- ncdf4::nc_open(tmp)
  sids <- ncdf4::ncvar_get(nc, "sid")
  ids <- if (is.matrix(sids)) {
    apply(sids, 2L, paste, collapse = "")
  } else {
    as.vector(sids)
  }
  stopifnot(identical(trimws(ids), c("AL01", "AL02")))
  stopifnot(identical(dim(ncdf4::ncvar_get(nc, "mws")), c(3L, 2L)))
  stopifnot(is.na(ncdf4::ncvar_get(nc, "mws")[1L, 2L]))
  stopifnot(is.na(ncdf4::ncvar_get(nc, "pres")[2L, 1L]))
  stopifnot(is.na(ncdf4::ncvar_get(nc, "rmw")[2L, 1L]))
  stopifnot(is.na(ncdf4::ncvar_get(nc, "lon")[3L, 2L]))
  stopifnot(identical(as.numeric(ncdf4::ncvar_get(nc, "hour")[, 1L]),
                      c(0, 6, NA)))
  stopifnot(ncdf4::ncvar_get(nc, "mws")[2L, 1L] == 35)
  ncdf4::nc_close(nc)
  unlink(tmp)

  # CMA raw-observation output: CMA fields, category variable, no RMW.
  raw_cma <- data.frame(
    TRACK_ID = c("W01", "W01", "W02", "W02"),
    SEASON = rep(2001L, 4), DATE = c(200L, 200L, 201L, 201L),
    ISO_TIME = as.POSIXct(c("2001-07-19 00:00:00", "2001-07-19 06:00:00",
                            "2001-07-20 00:00:00", "2001-07-20 06:00:00"),
                          tz = "UTC"),
    LON = c(120, 121, 130, 131), LAT = c(20, 20.5, 21, 21.5),
    CMA_CAT = c(1L, 2L, 3L, NA), CMA_WIND = c(25, 40, 60, 65),
    CMA_PRES = c(995, NA, 970, 965),
    STORM_SPEED = c(5, 5, 6, 6), STORM_DIR = c(90, 90, 45, 45),
    stringsAsFactors = FALSE
  )
  tmp2 <- tempfile(fileext = ".nc")
  write_obs_netcdf(raw_cma, tmp2, agency = "cma")
  nc2 <- ncdf4::nc_open(tmp2)
  stopifnot(is.na(ncdf4::ncvar_get(nc2, "pres")[2L, 1L]))
  stopifnot(ncdf4::ncvar_get(nc2, "cat")[2L, 1L] == 2L)
  stopifnot(is.na(ncdf4::ncvar_get(nc2, "cat")[2L, 2L]))
  stopifnot(ncdf4::ncvar_get(nc2, "mws")[1L, 1L] == 25)
  stopifnot(!"rmw" %in% names(nc2$var))
  ncdf4::nc_close(nc2)
  unlink(tmp2)
}

# CMA intensity filter: keep storms reaching CMA_CAT >= 2; category 9 counts
# as unknown and does not qualify a storm.
cfg <- default_config()
cfg$agency <- "cma"
df <- data.frame(
  TRACK_ID = c("A", "A", "B", "B", "C", "C"),
  MWS = c(20, 40, 30, 30, 35, 35),
  CMA_CAT = c(1, 2, 1, 1, 9, 9),
  stringsAsFactors = FALSE
)
out <- filter_by_lmi(df, cfg)
stopifnot(identical(sort(unique(out$TRACK_ID)), "A"))

# CMA wind thresholds resolve from the modelling sample.
cfg <- default_config()
cfg$agency <- "cma"
cfg$simulation$mws_min <- NULL
cfg$lmi_threshold <- NULL
tr2 <- data.frame(MWS = c(15, 30, 26, 40), CMA_CAT = c(1, 2, 2, 3))
cfg <- resolve_cma_thresholds(cfg, tr2)
stopifnot(cfg$simulation$mws_min == 15, cfg$lmi_threshold == 26)

# CMA tracks derive MWS/PRS from the CMA fields and carry no RMW.
cfg <- default_config()
cfg$agency <- "cma"
cfg$min_track_length <- 2L
sel_cma <- data.frame(
  TRACK_ID = c("S1", "S1"),
  SEASON = c(2001L, 2001L),
  ISO_TIME = as.POSIXct(c("2001-07-19 00:00:00", "2001-07-19 06:00:00"),
                        tz = "UTC"),
  LAT = c(20, 20.5), LON = c(120, 120.5),
  CMA_CAT = c(1, 2), CMA_WIND = c(25, 40), CMA_PRES = c(995, 980),
  STORM_SPEED = c(5, 5), STORM_DIR = c(90, 90),
  DATE = c(200L, 200L),
  stringsAsFactors = FALSE
)
trk <- prepare_tracks(sel_cma, cfg)
stopifnot(identical(trk$MWS, c(25, 40)))
stopifnot(identical(trk$PRS, c(995, 980)))
stopifnot("RMW" %in% names(trk), all(is.na(trk$RMW)))
stopifnot(identical(trk$TRACK_ID, c("S1", "S1")))

# Wind and position are never imputed: rows with missing wind/lon/lat are
# dropped in prepare_tracks, and impute_model_variables refuses such gaps.
cfg <- default_config()
cfg$agency <- "cma"
cfg$min_track_length <- 2L
sel_drop <- data.frame(
  TRACK_ID = c(rep("S3", 4), rep("S4", 2)),
  SEASON = 2001L,
  ISO_TIME = as.POSIXct(c("2001-07-19 00:00:00", "2001-07-19 06:00:00",
                          "2001-07-19 12:00:00", "2001-07-19 18:00:00",
                          "2001-07-20 00:00:00", "2001-07-20 06:00:00"),
                        tz = "UTC"),
  LAT = c(20, 20.5, NA, 21.5, 22, 22.5), LON = c(120, 120.5, 121, 121.5, 122, 122.5),
  CMA_CAT = c(1, 2, 2, 3, 1, 2), CMA_WIND = c(25, NA, 40, 45, 30, 35),
  CMA_PRES = c(995, 985, 980, 970, 990, 985),
  STORM_SPEED = c(5, 5, 5, 5, 5, 5), STORM_DIR = c(90, 90, 90, 90, 90, 90),
  DATE = c(200L, 200L, 200L, 200L, 201L, 201L),
  stringsAsFactors = FALSE
)
trk_drop <- prepare_tracks(sel_drop, cfg)
stopifnot(identical(unique(trk_drop$TRACK_ID), "S4"))
stopifnot(identical(trk_drop$MWS, c(30, 35)))
cfg <- default_config()
df_na_lon <- data.frame(LON = c(1, NA), LAT = c(1, 2), MWS = c(30, 35),
                        PRS = c(1000, 990), VX = c(1, 1), VY = c(1, 1))
stopifnot(inherits(try(impute_model_variables(df_na_lon,
                    c("LON", "LAT", "MWS", "PRS", "VX", "VY"), cfg),
                    silent = TRUE), "try-error"))
df_na_mws <- data.frame(LON = c(1, 2), LAT = c(1, 2), MWS = c(NA, 35),
                        PRS = c(1000, 990), VX = c(1, 1), VY = c(1, 1))
stopifnot(inherits(try(impute_model_variables(df_na_mws,
                    c("LON", "LAT", "MWS", "PRS", "VX", "VY"), cfg),
                    silent = TRUE), "try-error"))

# Storms whose records no longer sit on the nominal time grid (internal holes
# opened by the never-impute drop) are detected and dropped entirely.
trk_irr <- data.frame(TRACK_ID = rep("T1", 3),
                      ISO_TIME = as.POSIXct(c("2001-01-01 00:00:00",
                                              "2001-01-01 06:00:00",
                                              "2001-01-01 18:00:00"),
                                            tz = "UTC"))
trk_reg <- data.frame(TRACK_ID = rep("T2", 3),
                      ISO_TIME = as.POSIXct(c("2001-01-01 00:00:00",
                                              "2001-01-01 06:00:00",
                                              "2001-01-01 12:00:00"),
                                            tz = "UTC"))
stopifnot(has_irregular_spacing(trk_irr$ISO_TIME, 6L))
stopifnot(!has_irregular_spacing(trk_reg$ISO_TIME, 6L))

cat("All helper tests passed.\n")
