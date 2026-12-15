# Copyright (c) 2026 Chi Yang, Faculty of Geographical Science, Beijing Normal University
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
    output_nc = NULL,        # NULL -> output/tc_sim_<BASIN>_<resolution>h.nc

    # ---- study region and sample ---------------------------------------
    basin = "AL",            # ATCF prefix; see basin_coverage_table()
    season_start = 2001L,
    season_end = NULL,       # NULL uses the last available season in the file
    use_pressure = NULL,     # NULL: include PRS only if season_start >= pressure_start
    variables = NULL,        # NULL -> derived from use_pressure, see resolve_variables()
    lmi_threshold = 35,      # kt; IBTrACS USA winds are multiples of 5 kt
    min_track_length = 2L,   # minimum number of records after genesis
    time_resolution = 6L,    # 3 or 6 hours; 3-hourly data are interpolated

    # ---- missing-value imputation --------------------------------------
    impute = list(
      enabled = TRUE,
      method = "rf",
      ntree = 100L,
      maxit = 5L,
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
      regularize_dates = TRUE, # TRUE -> regular time steps; FALSE -> keep inverse-trigonometric dates
      pressure_fill = 1021.36  # hPa; MSLP after lysis (Knaff and Zehr, 2007)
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
# USA_ATCF_ID.  pressure_start is the first season with complete USA_PRES
# coverage in IBTrACS v04r01 (6-hourly main tracks; updated April 2025 issue).
basin_coverage_table <- function() {
  data.frame(
    basin = c("AL", "EP", "CP", "WP", "IO", "SH"),
    source = c("HURDAT2", "HURDAT2 / JTWC", "HURDAT2 / JTWC",
               "JTWC", "JTWC", "JTWC"),
    usa_agency = c("hurdat_atl", "hurdat_epa, jtwc_ep",
                   "hurdat_epa, jtwc_cp", "jtwc_wp", "jtwc_io", "jtwc_sh"),
    pressure_start = c(1992L, 2001L, 2001L, 2002L, 2002L, 2002L),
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

# Default output file name: basin flag and temporal resolution are included.
default_output_nc <- function(cfg) {
  file.path("output",
            sprintf("tc_sim_%s_%dh.nc", toupper(cfg$basin),
                    as.integer(cfg$time_resolution)))
}

# Resolve the pressure policy.  With use_pressure = NULL, PRS is included only
# when the requested sample starts at or after the basin's pressure_start;
# otherwise PRS is omitted with a message.  With use_pressure = TRUE,
# an earlier season_start is an error.  With use_pressure = FALSE, PRS is never
# included.
apply_pressure_policy <- function(cfg, verbose = cfg$verbose) {
  cfg$basin <- toupper(cfg$basin)
  info <- basin_info(cfg$basin)
  if (is.null(cfg$use_pressure)) {
    cfg$use_pressure <- cfg$season_start >= info$pressure_start
    if (!cfg$use_pressure && isTRUE(verbose)) {
      message("PRS is not included: complete USA_PRES for ", info$basin,
              " starts in ", info$pressure_start,
              ", after season_start = ", cfg$season_start,
              ". Set season_start >= ", info$pressure_start,
              " to include PRS, or use_pressure = FALSE to keep this period.")
    }
  } else if (isTRUE(cfg$use_pressure) &&
             cfg$season_start < info$pressure_start) {
    stop("Complete USA_PRES for ", info$basin, " starts in ",
         info$pressure_start, ", but season_start = ", cfg$season_start,
         ". Set season_start >= ", info$pressure_start,
         " or use_pressure = FALSE.")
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
    "SIN", "COS", "VX", "VY", "STA")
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
  if (!is.numeric(cfg$lmi_threshold) || length(cfg$lmi_threshold) != 1L) {
    stop("cfg$lmi_threshold must be a single number.")
  }
  if (!is.numeric(cfg$impute$ntree) || cfg$impute$ntree < 1) {
    stop("cfg$impute$ntree must be positive.")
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
