#!/usr/bin/env Rscript
# Copyright (c) 2026 Chi Yang
# SPDX-License-Identifier: MIT
#
# Full-track tropical cyclone simulation using multivariate functional PCA.
# This is a refactored version of the R code accompanying
# Yang et al. (2021), Earth and Space Science, doi:10.1029/2021EA001748.
#
# Run from the repository root:
#   Rscript bt_sim.R
# or with selected overrides:
#   Rscript bt_sim.R --basin=AL --season_start=2001 --nyears=1000
#

script_dir <- local({
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0L) {
    dirname(normalizePath(sub("^--file=", "", file_arg[1L])))
  } else {
    getwd()
  }
})

r_dir <- file.path(script_dir, "R")
for (f in c("config.R", "utils.R", "data-prep.R", "mfpca-fit.R",
            "ladle.R", "occurrence.R", "simulation.R", "netcdf-io.R",
            "workflow.R")) {
  source(file.path(r_dir, f), chdir = FALSE)
}

cfg <- default_config()
cfg <- apply_cli_overrides(cfg, parse_cli_args(commandArgs(trailingOnly = TRUE)))
if (is.null(cfg$output_nc)) cfg$output_nc <- default_output_nc(cfg)
cfg$input_csv <- resolve_path(cfg$input_csv, script_dir)
cfg$output_nc <- resolve_path(cfg$output_nc, script_dir)
if (!is.null(cfg$obs_output)) {
  obs_path <- if (identical(tolower(cfg$obs_output), "auto")) {
    default_obs_output_nc(cfg)
  } else {
    cfg$obs_output
  }
  cfg$obs_output <- resolve_path(obs_path, script_dir)
}

if (isTRUE(cfg$verbose)) {
  message("TCsim: basin = ", cfg$basin,
          ", seasons = ", cfg$season_start,
          "-", cfg$season_end %||% "latest",
          ", resolution = ", cfg$time_resolution, " h",
          ", years = ", cfg$simulation$nyears)
}

result <- run_tc_sim(cfg)
invisible(result)
