#!/usr/bin/env Rscript
# Copyright (c) 2026 Chi Yang
# SPDX-License-Identifier: MIT
#
# Make Figure 3-style observed/fitted/simulated track comparison figures.
#
# Examples:
#   Rscript scripts/plot_fig3.R --basin=AL
#   Rscript scripts/plot_fig3.R --basin=WP
#   Rscript scripts/plot_fig3.R --basin=all
#   Rscript scripts/plot_fig3.R --basin=AL --use_rmw=TRUE
#   Rscript scripts/plot_fig3.R --basin=AL --use_rmw=TRUE --rmw_transform=identity
#
# The script expects the simulation NetCDF and, for the fitted panel, the model
# RDS written by bt_sim.R (save_model = TRUE, the default).

script_dir <- local({
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0L) {
    dirname(normalizePath(sub("^--file=", "", file_arg[1L])))
  } else {
    getwd()
  }
})
root_dir <- dirname(script_dir)

suppressPackageStartupMessages(library(funData))

for (f in c("config.R", "utils.R", "data-prep.R", "mfpca-fit.R",
            "ladle.R", "occurrence.R", "simulation.R", "netcdf-io.R",
            "plot-tracks.R")) {
  source(file.path(root_dir, "R", f), chdir = FALSE)
}

cli <- parse_cli_args(commandArgs(trailingOnly = TRUE))
basin_arg <- toupper(cli$basin %||% "AL")
if (!basin_arg %in% c("AL", "WP", "ALL")) {
  stop("--basin must be AL, WP, or ALL.")
}
res_arg <- as.integer(cli$time_resolution %||% 6L)
if (!res_arg %in% c(3L, 6L)) stop("--time_resolution must be 3 or 6.")
if (!requireNamespace("maps", quietly = TRUE)) {
  stop("Package 'maps' is required for the track comparison figures.")
}

one_basin <- function(basin, sim_path = NULL, model_path = NULL,
                      out_path = NULL) {
  cfg <- default_config()
  cfg$basin <- basin
  cfg$time_resolution <- res_arg
  if (!is.null(cli$agency)) {
    cfg$agency <- tolower(cli$agency)
  }
  if (!is.null(cli$season_start)) {
    cfg$season_start <- as.integer(cli$season_start)
  }
  if (!is.null(cli$season_end)) {
    cfg$season_end <- as.integer(cli$season_end)
  }
  if (!is.null(cli$use_pressure)) {
    cfg$use_pressure <- as.logical(cli$use_pressure)
  }
  if (!is.null(cli$use_rmw)) {
    cfg$use_rmw <- as.logical(cli$use_rmw)
  }
  if (!is.null(cli$rmw_transform)) {
    cfg$simulation$rmw_transform <- tolower(cli$rmw_transform)
  }
  if (!is.null(cli$input)) {
    cfg$input_csv <- resolve_path(cli$input, root_dir)
  } else {
    cfg$input_csv <- resolve_path(cfg$input_csv, root_dir)
  }
  cfg <- apply_agency_policy(cfg, verbose = FALSE)
  cfg <- apply_pressure_policy(cfg, verbose = FALSE)
  cfg <- apply_rmw_policy(cfg, verbose = FALSE)

  default_sim <- file.path(root_dir, default_output_nc(cfg))
  sim_path <- sim_path %||% default_sim
  default_model <- sub("\\.nc$", "_model.rds", sim_path)
  model_path <- model_path %||% default_model
  out_path <- out_path %||%
    file.path(root_dir, "figures", sprintf("fig3_%s.png", basin))

  if (!file.exists(sim_path)) {
    stop("Simulation file not found: ", sim_path,
         "\nRun bt_sim.R for this basin first.")
  }
  sim <- read_sim_xy(sim_path)
  model <- if (file.exists(model_path)) readRDS(model_path) else NULL
  if (!is.null(model)) {
    obs <- observed_from_model(model)
  } else {
    message("Model file not found (", model_path,
            "); only the observation-vs-simulation panel will be drawn.")
    obs <- observed_from_config(cfg)
  }
  plot_basin_fig3(basin, obs, sim, model = model, file = out_path,
                  time_resolution = res_arg)
  message("Wrote ", out_path)
  invisible(out_path)
}

if (basin_arg == "ALL") {
  for (b in c("AL", "WP")) {
    one_basin(b)
  }
} else {
  one_basin(basin_arg, sim_path = cli$sim, model_path = cli$model,
            out_path = cli$output)
}
