# Copyright (c) 2026 Chi Yang
# SPDX-License-Identifier: MIT
#
# Full-track simulation following Yang et al. (2021).
#
# A synthetic TC is built as
#   x(t) = mu(t) + sum_{m=1}^{d} rho_{i,m} psi_m(t)
#                + sum_{m=d+1}^{M} N(0, nu_m) psi_m(t),
# where the first d "fixed-effect" scores rho_{i,1:d} are taken from a randomly
# selected historical storm i and the remaining scores are drawn independently
# from N(0, nu_m).  The simulated element functions are then post-processed:
# MWS is rounded to the nearest 5 kt, points with rounded MWS <= 10 kt are
# split off, and segments whose LMI is below 35 kt are discarded.

round_to_step <- function(x, step) {
  (x %/% step + round((x %% step) / step)) * step
}

# Translation speed (kt) and direction (degrees clockwise from north) from
# consecutive positions.  Interior speeds are centred differences; the first
# and last speeds use forward and backward differences.  Directions use the
# next point, except the last point, which uses the previous point (backward
# difference) so that a two-record track has complete speed and direction.
compute_motion <- function(lon, lat, dt = 6) {
  n <- length(lon)
  if (n < 2L) {
    return(list(spd = NA_real_, dir = NA_real_))
  }
  # IBTrACS uses 0-360 degrees in some basins (e.g. WP); geosphere expects
  # longitudes in [-180, 180].  Wrap only for the distance/bearing calculation;
  # the simulated longitude is kept in the basin's native convention.
  lon_w <- ((lon + 180) %% 360) - 180
  p1 <- cbind(lon_w[-n], lat[-n])
  p2 <- cbind(lon_w[-1L], lat[-1L])
  dis <- geosphere::distGeo(p1, p2)          # metres
  spd <- numeric(n)
  spd[1L] <- dis[1L]                         # forward difference
  spd[n] <- dis[n - 1L]                      # backward difference
  if (n > 2L) {
    spd[2L:(n - 1L)] <- (dis[-length(dis)] + dis[-1L]) / 2
  }
  spd <- round(spd / 1852 / dt)
  bea <- geosphere::bearing(p1, p2)
  bea <- ifelse(bea >= 0, bea, bea + 360)
  dir <- round(c(bea, bea[length(bea)]))
  list(spd = spd, dir = dir)
}

# Extract contiguous segments with rounded MWS above the minimum and keep only
# those whose lifetime maximum reaches the LMI threshold.  RMW is optional and
# is carried through when present in the fitted model.
extract_segments <- function(lon, lat, mws, prs, dat, spd, dir, cfg, rmw = NULL) {
  keep <- mws > cfg$simulation$mws_min
  if (!any(keep)) return(list())
  r <- rle(keep)
  ends <- cumsum(r$lengths)
  starts <- ends - r$lengths + 1L
  segs <- lapply(which(r$values), function(j) {
    idx <- starts[j]:ends[j]
    if (length(idx) < cfg$simulation$min_segment_length) return(NULL)
    if (max(mws[idx]) < cfg$lmi_threshold) return(NULL)
    data.frame(
      LON = lon[idx], LAT = lat[idx], MWS = mws[idx], PRS = prs[idx],
      RMW = if (is.null(rmw)) rep(NA_real_, length(idx)) else rmw[idx],
      DAT = dat[idx], SPD = spd[idx], DIR = dir[idx]
    )
  })
  Filter(Negate(is.null), segs)
}

# Convert simulated RMW back to nautical miles, round it and apply the
# configured bounds.  With rmw_transform = "log" the simulated values are
# log(RMW) and are exponentiated here; rmw_min and rmw_max are applied on the
# original scale.
postprocess_rmw <- function(rmw, cfg) {
  if (identical(tolower(cfg$simulation$rmw_transform), "log")) {
    rmw <- exp(rmw)
  }
  out <- pmax(round(rmw), cfg$simulation$rmw_min)
  if (is.numeric(cfg$simulation$rmw_max)) {
    out <- pmin(out, round(cfg$simulation$rmw_max))
  }
  out
}

# Assign year, ordinal day (1-365) and UTC hour to one simulated segment.
# The inverse-trigonometric dates from SIN/COS only identify a day, not an hour.
# The first run of equal days identifies the starting hour (00, 06, 12 or 18 Z).
# With regularize = TRUE, all subsequent records form a regular time series;
# with regularize = FALSE, the inverse-trigonometric day sequence is retained.
assign_sim_time <- function(seg, sim_year, regularize = TRUE, dt = 6) {
  n <- nrow(seg)
  dat <- seg$DAT
  dat[dat <= 0L] <- dat[dat <= 0L] + 365L
  dat <- pmin(pmax(dat, 1L), 365L)
  per_day <- as.integer(24 / dt)
  first_run <- min(rle(dat)$lengths[1L], per_day)
  start_hour <- (per_day - first_run) * dt
  step <- seq_len(n) - 1L
  hour <- (start_hour + dt * step) %% 24L
  if (isTRUE(regularize)) {
    # Regular calendar with 24 / dt records per day.
    day_offset <- floor((start_hour / dt + step) / per_day)
    total_day <- dat[1L] + day_offset
    seg$Y <- sim_year + floor((total_day - 1L) / 365)
    seg$DAT <- ((total_day - 1L) %% 365) + 1L
    seg$H <- hour
  } else {
    seg$Y <- sim_year + as.integer(dat > 365L)
    seg$DAT <- ifelse(dat > 365L, dat - 365L, dat)
    seg$H <- hour
  }
  seg
}

# Simulate one year's worth of candidate tracks from the fitted MFPCA model.
# Returns a list of accepted segments.
simulate_one_year <- function(year, no, fit, M, M0, n_hist, fun_mats, mean_mats,
                              cfg) {
  if (no <= 0L) return(list())
  idx <- sample.int(n_hist, no, replace = TRUE)
  fixed <- if (M0 > 0L) {
    fit$scores[idx, seq_len(M0), drop = FALSE]
  } else {
    matrix(numeric(0), nrow = no, ncol = 0L)
  }
  n_random <- M - M0
  sc <- if (n_random > 0L) {
    rand <- matrix(stats::rnorm(no * n_random), nrow = no, ncol = n_random)
    rand <- sweep(rand, 2L, sqrt(pmax(fit$values[(M0 + 1L):M], 0)), "*")
    cbind(fixed, rand)
  } else {
    fixed
  }

  vals <- lapply(seq_along(fun_mats), function(j) {
    # fun_mats[[j]] is M x N; scores are no x M.
    out <- sc %*% fun_mats[[j]][seq_len(M), , drop = FALSE]
    sweep(out, 2L, mean_mats[[j]], "+")
  })
  names(vals) <- names(fun_mats)
  N <- ncol(fun_mats[[1L]])

  accepted <- list()
  for (i in seq_len(no)) {
    lon <- vals$LON[i, ]
    lat <- vals$LAT[i, ]
    mws <- round_to_step(vals$MWS[i, ], cfg$simulation$mws_round)
    prs <- if ("PRS" %in% names(vals)) round(vals$PRS[i, ]) else rep(NA_real_, N)
    rmw <- if ("RMW" %in% names(vals)) {
      postprocess_rmw(vals$RMW[i, ], cfg)
    } else {
      rep(NA_real_, N)
    }
    phase <- atan2(vals$SIN[i, ], vals$COS[i, ])
    phase <- ifelse(phase < 0, phase + 2 * pi, phase)
    dat <- round(phase / (2 * pi) * 365)
    motion <- compute_motion(lon, lat, cfg$time_resolution)
    segs <- extract_segments(lon, lat, mws, prs, dat,
                             motion$spd, motion$dir, cfg, rmw = rmw)
    if (length(segs) > 0L) {
      accepted <- c(accepted, segs)
    }
  }
  accepted
}

simulate_tc_tracks <- function(fit, variables, M, M0, n_hist, counts, cfg) {
  if (M < 1L) stop("The fitted MFPCA model has no components.")
  if (M0 < 0L || M0 > M) stop("The fixed-effect rank must be between 0 and M.")
  if (length(counts) != cfg$simulation$nyears) {
    stop("The occurrence vector must have length cfg$simulation$nyears.")
  }
  # The list elements of multiFunData are not named by default in all versions;
  # index by position and attach the variable names explicitly.
  fun_mats <- setNames(
    lapply(seq_along(variables), function(j) {
      fit$functions[[j]]@X[seq_len(M), , drop = FALSE]
    }),
    variables
  )
  mean_mats <- lapply(seq_along(variables), function(j) {
    as.numeric(fit$meanFunction[[j]]@X)
  })
  set.seed(cfg$simulation$seed)

  years <- vector("list", cfg$simulation$nyears)
  for (yr in seq_len(cfg$simulation$nyears)) {
    segs <- simulate_one_year(yr, counts[yr], fit, M, M0, n_hist,
                              fun_mats, mean_mats, cfg)
    if (length(segs) > 0L) {
      for (j in seq_along(segs)) {
        seg <- assign_sim_time(segs[[j]], yr,
                               regularize = cfg$simulation$regularize_dates,
                               dt = cfg$time_resolution)
        seg$ID <- paste(yr, j, sep = "-")
        segs[[j]] <- seg
      }
    }
    years[[yr]] <- segs
    if (isTRUE(cfg$verbose) && (yr %% 100L == 0L || yr == cfg$simulation$nyears)) {
      message("Simulated year ", yr, "/", cfg$simulation$nyears)
    }
  }
  out <- do.call(c, years)
  if (is.null(out)) out <- list()
  out
}
