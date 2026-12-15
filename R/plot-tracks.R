# Copyright (c) 2026 Chi Yang, Faculty of Geographical Science, Beijing Normal University
# SPDX-License-Identifier: MIT
#
# Figure 3-style comparison of observed, fitted, and simulated TC tracks.
# The functions here are called by scripts/plot_fig3.R.

read_sim_xy <- function(path) {
  if (!requireNamespace("ncdf4", quietly = TRUE)) {
    stop("Package 'ncdf4' is required to read simulated tracks.")
  }
  nc <- ncdf4::nc_open(path)
  on.exit(ncdf4::nc_close(nc), add = TRUE)
  lon <- ncdf4::ncvar_get(nc, "lon")
  lat <- ncdf4::ncvar_get(nc, "lat")
  if (is.null(dim(lon))) lon <- matrix(lon, ncol = 1L)
  if (is.null(dim(lat))) lat <- matrix(lat, ncol = 1L)
  list(lon = lon, lat = lat)
}

# Observed tracks from the fitted-model object (which stores the padded
# matrices and the observed track lengths).
observed_from_model <- function(model) {
  if (is.null(model$padded) || is.null(model$lengths)) {
    stop("The model object does not contain 'padded' and 'lengths'.")
  }
  lapply(seq_along(model$lengths), function(i) {
    n <- model$lengths[i]
    data.frame(LON = model$padded$LON[i, seq_len(n)],
               LAT = model$padded$LAT[i, seq_len(n)])
  })
}

# Reconstruct the fitted tracks from the MFPCA scores and eigenfunctions.  All
# fitted components (rank) are used, so this is the in-sample reconstruction.
fitted_from_model <- function(model) {
  fit <- model$fit
  variables <- model$variables
  M <- length(fit$values)
  sc <- fit$scores[, seq_len(M), drop = FALSE]
  jlon <- match("LON", variables)
  jlat <- match("LAT", variables)
  lon_fun <- fit$functions[[jlon]]@X[seq_len(M), , drop = FALSE]
  lat_fun <- fit$functions[[jlat]]@X[seq_len(M), , drop = FALSE]
  lon <- sweep(sc %*% lon_fun, 2L,
               as.numeric(fit$meanFunction[[jlon]]@X), "+")
  lat <- sweep(sc %*% lat_fun, 2L,
               as.numeric(fit$meanFunction[[jlat]]@X), "+")
  lapply(seq_along(model$lengths), function(i) {
    n <- model$lengths[i]
    data.frame(LON = lon[i, seq_len(n)], LAT = lat[i, seq_len(n)])
  })
}

# Fallback when no model RDS is available: prepare the observed sample directly
# from the IBTrACS file.  This is used only for the observation-versus-simulation
# panel; the fitted panel requires the model object.
observed_from_config <- function(cfg) {
  bt <- read_ibtracs(cfg$input_csv)
  sel <- select_track_rows(bt, cfg)
  tracks <- prepare_tracks(sel, cfg)
  variables <- resolve_variables(cfg)
  imp <- impute_model_variables(tracks, variables, cfg)
  tracks <- filter_by_lmi(imp$data, cfg)
  spl <- split(tracks, tracks$USA_ATCF_ID)
  lapply(spl, function(d) data.frame(LON = d$LON, LAT = d$LAT))
}

lon_axis_labels <- function(x) {
  ifelse(x < 0, paste0(abs(x), "\u00b0W"),
         ifelse(x == 0, "0\u00b0", paste0(x, "\u00b0E")))
}

lat_axis_labels <- function(x) {
  ifelse(x < 0, paste0(abs(x), "\u00b0S"),
         ifelse(x == 0, "0\u00b0", paste0(x, "\u00b0N")))
}

draw_track_list <- function(tracks, col, lwd = 0.4) {
  for (d in tracks) {
    if (nrow(d) < 2L) next
    graphics::lines(d$LON, d$LAT, col = col, lwd = lwd)
  }
}

draw_sim_tracks <- function(sim, col, lwd = 0.3) {
  for (i in seq_len(ncol(sim$lon))) {
    ok <- !is.na(sim$lon[, i]) & !is.na(sim$lat[, i])
    if (sum(ok) < 2L) next
    graphics::lines(sim$lon[ok, i], sim$lat[ok, i], col = col, lwd = lwd)
  }
}

plot_track_panel <- function(obs, sim = NULL, fit = NULL, xlim, ylim,
                             title, kind = c("fitted", "simulated")) {
  kind <- match.arg(kind)
  graphics::plot(NA, xlim = xlim, ylim = ylim, axes = FALSE,
                 xlab = "Longitude", ylab = "Latitude", main = title)
  maps::map("world", add = TRUE, fill = TRUE, col = "grey85",
            border = "grey65", xlim = xlim, ylim = ylim)
  if (!is.null(sim)) {
    draw_sim_tracks(sim, col = grDevices::adjustcolor("blue", alpha.f = 0.22),
                    lwd = 0.28)
  }
  if (!is.null(fit)) {
    draw_track_list(fit, col = grDevices::adjustcolor("blue", alpha.f = 0.75),
                    lwd = 0.70)
  }
  draw_track_list(obs, col = grDevices::adjustcolor("red", alpha.f = 0.80),
                  lwd = if (kind == "fitted") 0.35 else 0.45)
  x_ticks <- pretty(xlim, n = 6)
  y_ticks <- pretty(ylim, n = 6)
  graphics::axis(1, at = x_ticks, labels = lon_axis_labels(x_ticks))
  graphics::axis(2, at = y_ticks, labels = lat_axis_labels(y_ticks),
                 las = 1, cex.axis = 0.8)
  graphics::box()
  if (kind == "fitted") {
    graphics::legend("topleft", legend = c("Observation", "Fitted value"),
                     col = c("red", "blue"), lty = 1, lwd = c(0.8, 0.6),
                     bty = "n", cex = 0.8)
  } else {
    graphics::legend("topleft", legend = c("Observation", "Simulation"),
                     col = c("red", "blue"), lty = 1, lwd = c(0.8, 0.6),
                     bty = "n", cex = 0.8)
  }
  invisible(NULL)
}

# Plot one basin.  If model is NULL, only the observation-vs-simulation panel
# is produced.  The axes limits follow Figure 3 of Yang et al. (2021).
plot_basin_fig3 <- function(basin, obs, sim, model = NULL, file,
                            time_resolution = 6L) {
  basin <- toupper(basin)
  fill <- list(AL = list(xlim = c(-110, 10), ylim = c(10, 70)),
               WP = list(xlim = c(100, 180), ylim = c(0, 50)))
  if (!basin %in% names(fill)) {
    stop("Figure 3-style axes are defined only for AL and WP.")
  }
  lim <- fill[[basin]]
  fit <- if (!is.null(model)) fitted_from_model(model) else NULL
  n_panels <- if (is.null(fit)) 1L else 2L
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  grDevices::png(file, width = 1200, height = if (n_panels == 2L) 1500 else 800,
                 res = 130)
  on.exit(grDevices::dev.off(), add = TRUE)
  old <- graphics::par(mfrow = c(n_panels, 1L), mar = c(4, 4, 2.5, 1.5),
                       oma = c(0, 0, 0, 0))
  on.exit(graphics::par(old), add = TRUE)
  if (!is.null(fit)) {
    plot_track_panel(obs, fit = fit, xlim = lim$xlim, ylim = lim$ylim,
                     title = paste0(basin, " (", time_resolution,
                                    " h records): observed vs fitted"),
                     kind = "fitted")
  }
  plot_track_panel(obs, sim = sim, xlim = lim$xlim, ylim = lim$ylim,
                   title = paste0(basin, " (", time_resolution,
                                  " h records): observed vs simulated"),
                   kind = "simulated")
  invisible(file)
}
