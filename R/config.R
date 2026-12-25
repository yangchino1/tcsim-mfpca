# Copyright (c) 2026 Chi Yang
# SPDX-License-Identifier: MIT
#
# Configuration for the TC full-track simulation workflow.
#
# All paths are resolved relative to the directory containing bt_sim.R unless
# they are absolute.  The defaults reproduce the North Atlantic example in
# Yang et al. (2021) with the IBTrACS data updated to the latest file.

default_config <- function() {
  list(
    # ---- input / output -------------------------------------------------
    input_csv = "ibtracs.since1980.list.v04r01.csv",
    output_nc = NULL,        # NULL -> output/tc_sim_<BASIN>_<resolution>h[_rmw].nc
    obs_output = NULL,       # NULL: no raw-observation NetCDF; "auto" or a path

    # ---- study region and sample ---------------------------------------
    basin = "AL",            # ATCF prefix; see basin_coverage_table()
    agency = "usa",          # data source: "usa" (HURDAT2/JTWC) or "cma" (WP only)
    season_start = 2001L,
    season_end = NULL,       # NULL uses the last available season in the file
    use_pressure = NULL,     # NULL: include PRS only if season_start >= pressure_start
    use_rmw = FALSE,         # TRUE: include radius of maximum wind (USA_RMW)
    variables = NULL,        # NULL -> derived from use_pressure/use_rmw, see resolve_variables()
    lmi_threshold = 35,      # kt; IBTrACS USA winds are multiples of 5 kt
    min_track_length = 2L,   # minimum number of records after genesis
    time_resolution = 6L,    # 3 or 6 hours; 3-hourly data are interpolated

    # ---- missing-value imputation --------------------------------------
    impute = list(
      enabled = TRUE,
      method = "rf",
      ntree = 100L,
      maxit = 5L,
      m = 5L,                  # number of imputations; all are averaged
      seed = 1234567L
    ),

    # ---- MFPCA ----------------------------------------------------------
    basis_order = 4L,        # cubic B-splines: M_j = N + 2
    rank_tol = 1e-12,        # relative eigenvalue tolerance for the rank

    # ---- ladle order determination (Luo and Li, 2016) ------------------
    ladle = list(
      nboot = NULL,          # NULL -> floor(n / 2), as in the supplement
      seed = 7654321L,
      p = "rank"             # "rank" (number of nonzero eigenvalues) or "basis" (M+ = sum M_j)
    ),

    # ---- occurrence model ----------------------------------------------
    occurrence = list(
      seed = 2345678L
    ),

    # ---- simulation -----------------------------------------------------
    simulation = list(
      nyears = 1000L,
      seed = 7654321L,
      fixed_rank = NULL,       # NULL -> use the ladle estimate
      mws_min = 10,            # remove points with rounded MWS <= mws_min (kt)
      mws_round = 5,           # round simulated MWS to this multiple (kt)
      min_segment_length = 2L, # minimum number of records in a simulated segment
      regularize_dates = TRUE, # TRUE -> regular time steps; FALSE -> keep inverse-trigonometric dates
      pressure_fill = NULL,    # NULL -> maximum imputed PRS in the basin sample; numeric allowed
      rmw_transform = "log",   # "identity" or "log"; log imputes/simulates log(RMW)
      rmw_fill = "last",       # "last" or a fixed nmile value (e.g. 1000)
      rmw_min = 5,             # nmile; lower bound for simulated radius
      rmw_max = NULL           # nmile; NULL = no cap, "auto" = basin max, or a number
    ),

    # ---- output / diagnostics ------------------------------------------
    output = list(
      diagnostics = TRUE,
      plot_ladle = TRUE,
      save_model = TRUE
    ),

    verbose = TRUE
  )
}

# Basin coverage used by the USA fields.  HURDAT2 covers the North Atlantic and
# eastern/central North Pacific; JTWC covers the western North Pacific, Indian
# Ocean and Southern Hemisphere.  The basin flag is the first two letters of
# USA_ATCF_ID.  pressure_start and rmw_start are the first seasons with usable
# USA_PRES and USA_RMW coverage in IBTrACS v04r01 (6-hourly main tracks; updated
# April 2025 issue).
basin_coverage_table <- function() {
  data.frame(
    basin = c("AL", "EP", "CP", "WP", "IO", "SH"),
    source = c("HURDAT2", "HURDAT2 / JTWC", "HURDAT2 / JTWC",
               "JTWC", "JTWC", "JTWC"),
    usa_agency = c("hurdat_atl", "hurdat_epa, jtwc_ep",
                   "hurdat_epa, jtwc_cp", "jtwc_wp", "jtwc_io", "jtwc_sh"),
    pressure_start = c(1992L, 2001L, 2001L, 2002L, 2002L, 2002L),
    rmw_start = c(2001L, 2001L, 2001L, 2001L, 2001L, 2002L),
    stringsAsFactors = FALSE
  )
}

basin_info <- function(basin) {
  tab <- basin_coverage_table()
  info <- tab[tab$basin == toupper(basin), , drop = FALSE]
  if (nrow(info) != 1L) {
    stop("Basin '", basin, "' is outside the HURDAT/JTWC coverage used here. ",
         "Choose one of: ", paste(tab$basin, collapse = ", "), ".")
  }
  info
}

# Resolve the data-source policy.  "usa" keeps the HURDAT2/JTWC pipeline
# unchanged.  "cma" uses the CMA best-track fields, is defined only for the WP
# basin, and has no RMW counterpart; its wind thresholds are derived from the
# data (see resolve_cma_thresholds()) instead of the USA constants.
apply_agency_policy <- function(cfg, verbose = cfg$verbose) {
  cfg$agency <- tolower(cfg$agency)
  if (!cfg$agency %in% c("usa", "cma")) {
    stop("cfg$agency must be 'usa' or 'cma'.")
  }
  if (identical(cfg$agency, "cma")) {
    if (!identical(toupper(cfg$basin), "WP")) {
      if (isTRUE(verbose)) {
        message("agency = cma is defined only for basin WP; basin set to WP.")
      }
      cfg$basin <- "WP"
    }
    if (isTRUE(cfg$use_rmw)) {
      stop("USA_RMW has no CMA counterpart; use_rmw must be FALSE with ",
           "agency = 'cma'.")
    }
    # CMA winds are reported on a 1-kt grid: round simulated MWS to the
    # nearest integer instead of the USA 5-kt step.  The minimum wind and the
    # segment LMI threshold are derived from the data (NULL = automatic).
    cfg$simulation$mws_round <- 1L
    cfg$simulation$mws_min <- NULL
    cfg$lmi_threshold <- NULL
  }
  cfg
}

# File-name suffix describing the RMW pipeline: "" when RMW is not modelled,
# "_rmw" for the default log scale, "_rmw_identity" for the raw nmile scale.
rmw_suffix <- function(cfg) {
  if (!isTRUE(cfg$use_rmw)) return("")
  paste0("_rmw",
         if (identical(tolower(cfg$simulation$rmw_transform), "identity")) {
           "_identity"
         } else {
           ""
         })
}

# File-name suffix describing the data source: "" for the default USA fields,
# "_cma" for the CMA fields.
agency_suffix <- function(cfg) {
  if (identical(tolower(cfg$agency), "cma")) "_cma" else ""
}

# Default output file name: basin flag, temporal resolution, and the RMW
# pipeline suffix are included; the CMA agency adds a "_cma" marker.
default_output_nc <- function(cfg) {
  file.path("output",
            sprintf("tc_sim_%s_%dh%s%s.nc", toupper(cfg$basin),
                    as.integer(cfg$time_resolution),
                    agency_suffix(cfg),
                    rmw_suffix(cfg)))
}

# Default file name for the raw (unimputed) observation records written by
# --obs_output=auto.  The layout mirrors the simulation NetCDF so that both
# files can be read with the same code.
default_obs_output_nc <- function(cfg) {
  file.path("output",
            sprintf("tc_sim_%s_%dh%s%s_obs.nc", toupper(cfg$basin),
                    as.integer(cfg$time_resolution),
                    agency_suffix(cfg),
                    if (isTRUE(cfg$use_rmw)) "_rmw" else ""))
}

# Resolve the pressure policy.  With use_pressure = NULL, PRS is included only
# when the requested sample starts at or after the basin's pressure_start;
# otherwise PRS is omitted with a message.  With use_pressure = TRUE,
# an earlier season_start is an error.  With use_pressure = FALSE, PRS is never
# included.
apply_pressure_policy <- function(cfg, verbose = cfg$verbose) {
  cfg$basin <- toupper(cfg$basin)
  is_cma <- identical(cfg$agency, "cma")
  if (is_cma) {
    # CMA_PRES is present from 1980 onward (the start of the input file) with
    # year-to-year gaps; the gaps are closed by the imputation step.
    pressure_start <- 1980L
    source_name <- "CMA_PRES"
    region_name <- "WP (CMA)"
  } else {
    info <- basin_info(cfg$basin)
    pressure_start <- info$pressure_start
    source_name <- "USA_PRES"
    region_name <- info$basin
  }
  if (is.null(cfg$use_pressure)) {
    cfg$use_pressure <- cfg$season_start >= pressure_start
    if (!cfg$use_pressure && isTRUE(verbose)) {
      message("PRS is not included: ", source_name, " for ", region_name,
              " starts in ", pressure_start,
              ", after season_start = ", cfg$season_start,
              ". Set season_start >= ", pressure_start,
              " to include PRS, or use_pressure = FALSE to keep this period.")
    }
  } else if (isTRUE(cfg$use_pressure) &&
             cfg$season_start < pressure_start) {
    stop(source_name, " for ", region_name, " starts in ",
         pressure_start, ", but season_start = ", cfg$season_start,
         ". Set season_start >= ", pressure_start,
         " or use_pressure = FALSE.")
  }
  cfg
}

# RMW is available later than pressure in some basins.  When use_rmw = TRUE,
# require the requested sample to start at or after the basin's rmw_start.
apply_rmw_policy <- function(cfg, verbose = cfg$verbose) {
  cfg$basin <- toupper(cfg$basin)
  info <- basin_info(cfg$basin)
  if (isTRUE(cfg$use_rmw) && cfg$season_start < info$rmw_start) {
    stop("USA_RMW for ", info$basin, " starts in ", info$rmw_start,
         ", but season_start = ", cfg$season_start,
         ". Set season_start >= ", info$rmw_start,
         " or use_rmw = FALSE.")
  }
  cfg
}

# Derive the multivariate functional variables from the configuration.
resolve_variables <- function(cfg) {
  if (!is.null(cfg$variables)) {
    return(as.character(cfg$variables))
  }
  if (is.null(cfg$use_pressure)) {
    stop("Call apply_pressure_policy() before resolve_variables().")
  }
  c("LON", "LAT", "MWS", if (isTRUE(cfg$use_pressure)) "PRS",
    if (isTRUE(cfg$use_rmw)) "RMW", "SIN", "COS", "VX", "VY", "STA")
}

# Basic validation before reading the (large) input file.
validate_config <- function(cfg) {
  if (!is.list(cfg)) stop("'cfg' must be a list.")
  if (!is.character(cfg$basin) || length(cfg$basin) != 1L) {
    stop("cfg$basin must be a single character string.")
  }
  basin_info(cfg$basin)
  if (!is.numeric(cfg$time_resolution) ||
      !cfg$time_resolution %in% c(3, 6)) {
    stop("cfg$time_resolution must be 3 or 6 hours.")
  }
  if (!is.logical(cfg$use_rmw) || length(cfg$use_rmw) != 1L) {
    stop("cfg$use_rmw must be TRUE or FALSE.")
  }
  if (!is.character(cfg$agency) || length(cfg$agency) != 1L ||
      !tolower(cfg$agency) %in% c("usa", "cma")) {
    stop("cfg$agency must be 'usa' or 'cma'.")
  }
  if (!is.numeric(cfg$season_start) || length(cfg$season_start) != 1L) {
    stop("cfg$season_start must be a single year.")
  }
  if (!is.null(cfg$season_end) &&
      (!is.numeric(cfg$season_end) || length(cfg$season_end) != 1L)) {
    stop("cfg$season_end must be NULL or a single year.")
  }
  if (!is.null(cfg$season_end) && cfg$season_end < cfg$season_start) {
    stop("cfg$season_end must be greater than or equal to cfg$season_start.")
  }
  if (!is.null(cfg$obs_output) &&
      (!is.character(cfg$obs_output) || length(cfg$obs_output) != 1L ||
       !nzchar(cfg$obs_output))) {
    stop("cfg$obs_output must be NULL, 'auto', or a single file path.")
  }
  if (!is.numeric(cfg$lmi_threshold) || length(cfg$lmi_threshold) != 1L) {
    stop("cfg$lmi_threshold must be a single number.")
  }
  if (!is.numeric(cfg$impute$ntree) || cfg$impute$ntree < 1) {
    stop("cfg$impute$ntree must be positive.")
  }
  if (!is.numeric(cfg$impute$m) || cfg$impute$m < 1) {
    stop("cfg$impute$m must be a positive integer.")
  }
  if (is.character(cfg$simulation$rmw_fill)) {
    if (!identical(tolower(cfg$simulation$rmw_fill), "last")) {
      stop("cfg$simulation$rmw_fill must be a positive number or 'last'.")
    }
  } else if (!is.numeric(cfg$simulation$rmw_fill) ||
             cfg$simulation$rmw_fill <= 0) {
    stop("cfg$simulation$rmw_fill must be a positive number or 'last'.")
  }
  if (!is.numeric(cfg$simulation$rmw_min) ||
      cfg$simulation$rmw_min < 0) {
    stop("cfg$simulation$rmw_min must be non-negative.")
  }
  if (!is.null(cfg$simulation$pressure_fill) &&
      (!is.numeric(cfg$simulation$pressure_fill) ||
       cfg$simulation$pressure_fill <= 0)) {
    stop("cfg$simulation$pressure_fill must be NULL (automatic) or positive.")
  }
  if (!tolower(cfg$simulation$rmw_transform) %in% c("identity", "log")) {
    stop("cfg$simulation$rmw_transform must be 'identity' or 'log'.")
  }
  if (is.character(cfg$simulation$rmw_max)) {
    if (!identical(tolower(cfg$simulation$rmw_max), "auto")) {
      stop("cfg$simulation$rmw_max must be NULL, 'auto', or a number >= rmw_min.")
    }
  } else if (!is.null(cfg$simulation$rmw_max) &&
             (!is.numeric(cfg$simulation$rmw_max) ||
              cfg$simulation$rmw_max < cfg$simulation$rmw_min)) {
    stop("cfg$simulation$rmw_max must be NULL, 'auto', or a number >= rmw_min.")
  }
  if (!is.character(cfg$ladle$p) ||
      !cfg$ladle$p %in% c("basis", "rank")) {
    stop("cfg$ladle$p must be 'basis' or 'rank'.")
  }
  if (!is.numeric(cfg$simulation$nyears) || cfg$simulation$nyears < 1) {
    stop("cfg$simulation$nyears must be positive.")
  }
  if (!is.null(cfg$simulation$fixed_rank) &&
      (!is.numeric(cfg$simulation$fixed_rank) ||
       cfg$simulation$fixed_rank < 0)) {
    stop("cfg$simulation$fixed_rank must be NULL or a non-negative integer.")
  }
  if (!is.numeric(cfg$simulation$min_segment_length) ||
      cfg$simulation$min_segment_length < 1) {
    stop("cfg$simulation$min_segment_length must be a positive integer.")
  }
  invisible(TRUE)
}

# Ordered list of required R packages.  MFPCA depends on funData; foreach is
# used internally by MFPCA; Matrix is used for the basis Gram matrices.
required_packages <- function() {
  c("MFPCA", "funData", "fda", "foreach", "Matrix", "mice",
    "COMPoissonReg", "geosphere", "ncdf4")
}

check_packages <- function(verbose = TRUE) {
  needed <- required_packages()
  installed <- rownames(utils::installed.packages())
  missing <- setdiff(needed, installed)
  if (length(missing) > 0L) {
    stop("Missing R packages: ", paste(missing, collapse = ", "),
         ". Install them with install.packages().")
  }
  if (verbose) {
    message("All required R packages are available.")
  }
  invisible(TRUE)
}
