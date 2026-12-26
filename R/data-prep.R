# Copyright (c) 2026 Chi Yang
# SPDX-License-Identifier: MIT
#
# 1. Read and select IBTrACS records
# 2. Derive the variables used by MFPCA
# 3. Impute missing values and select the modelling sample
# 4. Pad tracks to a common length and build the MFPCA input matrices

# Read an IBTrACS CSV whose first line is the variable names, the second line
# contains units, and the remaining lines contain the data.
read_ibtracs <- function(path) {
  if (!file.exists(path)) {
    stop("IBTrACS file not found: ", path,
         "\nDownload it from https://www.ncei.noaa.gov/data/international-best-track-archive-for-climate-stewardship-ibtracs/")
  }
  header <- utils::read.csv(path, nrows = 1L, header = FALSE,
                            stringsAsFactors = FALSE, check.names = FALSE,
                            comment.char = "", quote = "\"")
  x <- utils::read.csv(path, skip = 2L, header = FALSE,
                       stringsAsFactors = FALSE, na.strings = " ",
                       check.names = FALSE, comment.char = "", quote = "\"")
  if (ncol(x) != ncol(header)) {
    stop("The IBTrACS header and data have different numbers of columns.")
  }
  names(x) <- as.character(header[1L, ])
  x
}

select_track_rows <- function(bt, cfg) {
  is_cma <- identical(cfg$agency, "cma")
  if (is_cma) {
    required <- c("TRACK_TYPE", "SID", "BASIN", "SEASON", "ISO_TIME", "LON",
                  "LAT", "CMA_CAT", "CMA_WIND", "CMA_PRES",
                  "STORM_SPEED", "STORM_DIR")
  } else {
    info <- basin_info(cfg$basin)
    required <- c("TRACK_TYPE", "USA_ATCF_ID", "SEASON", "ISO_TIME", "LON",
                  "LAT", "USA_WIND", "USA_PRES", "STORM_SPEED", "STORM_DIR",
                  "USA_AGENCY", if (isTRUE(cfg$use_rmw)) "USA_RMW")
  }
  missing <- setdiff(required, names(bt))
  if (length(missing) > 0L) {
    stop("The IBTrACS file is missing required columns: ",
         paste(missing, collapse = ", "))
  }

  bt <- bt[bt$TRACK_TYPE == "main", , drop = FALSE]
  bt$ISO_TIME <- as.POSIXct(bt$ISO_TIME, format = "%Y-%m-%d %H:%M:%S",
                            tz = "UTC")
  keep_time <- !is.na(bt$ISO_TIME)
  if (any(!keep_time)) {
    warning(sum(!keep_time), " rows with an invalid ISO_TIME were dropped.")
    bt <- bt[keep_time, , drop = FALSE]
  }

  season <- as.integer(bt$SEASON)
  hour <- as.integer(format(bt$ISO_TIME, "%H"))
  minute <- as.integer(format(bt$ISO_TIME, "%M"))
  if (is_cma) {
    basin_rows <- !is.na(bt$BASIN) & bt$BASIN == "WP"
    season_end <- cfg$season_end %||%
      max(season[basin_rows], na.rm = TRUE)
    if (!is.finite(season_end)) {
      stop("No WP main-track records were found for agency cma.")
    }
    keep <- basin_rows &
      season >= cfg$season_start & season <= season_end &
      hour %% cfg$time_resolution == 0L & minute == 0L
    if (!any(keep)) {
      stop("No main-track records were found for agency cma in ",
           cfg$season_start, "-", season_end, ".")
    }
    sel_cols <- c("SID", "SEASON", "ISO_TIME", "LAT", "LON", "CMA_CAT",
                  "CMA_WIND", "CMA_PRES", "STORM_SPEED", "STORM_DIR")
    sel <- bt[keep, sel_cols, drop = FALSE]
    sel$TRACK_ID <- sel$SID
    log_msg(cfg, "agency = cma: selecting BASIN WP main-track records by SID.")
  } else {
    basin_rows <- !is.na(bt$USA_ATCF_ID) &
      substr(bt$USA_ATCF_ID, 1L, 2L) == cfg$basin
    season_end <- cfg$season_end %||%
      max(season[basin_rows], na.rm = TRUE)
    if (!is.finite(season_end)) {
      stop("No records were found for basin ", cfg$basin, ".")
    }
    keep <- !is.na(bt$USA_ATCF_ID) &
      substr(bt$USA_ATCF_ID, 1L, 2L) == cfg$basin &
      season >= cfg$season_start & season <= season_end &
      hour %% cfg$time_resolution == 0L & minute == 0L
    if (!any(keep)) {
      stop("No 6-hourly main-track records were found for basin ", cfg$basin,
           " in ", cfg$season_start, "-", season_end, ".")
    }
    sel_cols <- c("USA_ATCF_ID", "SEASON", "ISO_TIME", "LAT", "LON",
                  "USA_WIND", "USA_PRES", "STORM_SPEED", "STORM_DIR",
                  "USA_AGENCY")
    if (isTRUE(cfg$use_rmw)) sel_cols <- c(sel_cols, "USA_RMW")
    sel <- bt[keep, sel_cols, drop = FALSE]
    sel$TRACK_ID <- sel$USA_ATCF_ID
    agencies <- sort(unique(stats::na.omit(sel$USA_AGENCY)))
    expected_agency <- trimws(strsplit(info$usa_agency, ",", fixed = TRUE)[[1L]])
    if (!any(agencies %in% expected_agency)) {
      stop("No USA_AGENCY value matching ", info$usa_agency,
           " was found for basin ", info$basin,
           "; the selected records are outside the HURDAT/JTWC coverage.")
    }
    log_msg(cfg, "USA_AGENCY values in selected records: ",
            if (length(agencies)) paste(agencies, collapse = ", ") else "none",
            " (missing agency values are retained).")
  }
  sel$DATE <- as.integer(format(sel$ISO_TIME, "%j"))
  rownames(sel) <- NULL
  attr(sel, "season_end") <- season_end
  sel
}

# Return one data frame per storm, trimmed to start at the first non-missing
# wind observation (USA_WIND or CMA_WIND; pre-genesis records with STA < 0 are
# discarded).
prepare_tracks <- function(sel, cfg) {
  is_cma <- identical(cfg$agency, "cma")
  wind_field <- if (is_cma) "CMA_WIND" else "USA_WIND"
  pres_field <- if (is_cma) "CMA_PRES" else "USA_PRES"
  sel <- sel[order(sel$TRACK_ID, sel$ISO_TIME), , drop = FALSE]
  spl <- split(sel, sel$TRACK_ID)
  out <- vector("list", length(spl))
  names(out) <- names(spl)
  n_no_wind <- 0L
  n_short <- 0L
  n_no_span <- 0L
  n_drop_na <- 0L
  n_irregular <- 0L
  for (id in names(spl)) {
    d <- spl[[id]]
    observed <- which(!is.na(d[[wind_field]]))
    if (length(observed) == 0L) {
      n_no_wind <- n_no_wind + 1L
      next
    }
    d <- d[observed[1L]:nrow(d), , drop = FALSE]
    # Wind and position are never imputed: rows with missing wind, longitude
    # or latitude are dropped outright for every agency.  Only the remaining
    # gaps (PRS, RMW, VX/VY) are closed by imputation.
    drop_na <- is.na(d[[wind_field]]) | is.na(d$LON) | is.na(d$LAT)
    n_drop_na <- n_drop_na + sum(drop_na)
    d <- d[!drop_na, , drop = FALSE]
    if (nrow(d) < cfg$min_track_length) {
      n_short <- n_short + 1L
      next
    }
    # Storms whose records no longer sit on the nominal time grid (internal
    # holes opened by the row drop above) are dropped entirely, because MFPCA
    # uses the record index as the time axis.
    if (has_irregular_spacing(d$ISO_TIME, cfg$time_resolution)) {
      n_irregular <- n_irregular + 1L
      next
    }
    t0 <- d$ISO_TIME[1L]
    t1 <- d$ISO_TIME[nrow(d)]
    span <- as.numeric(difftime(t1, t0, units = "secs"))
    if (!is.finite(span) || span <= 0) {
      n_no_span <- n_no_span + 1L
      next
    }
    d$SEASON <- d$SEASON[1L]
    d$STA <- as.numeric(difftime(d$ISO_TIME, t0, units = "secs")) / span
    d$SIN <- sin(2 * pi * d$DATE / 365)
    d$COS <- cos(2 * pi * d$DATE / 365)
    d$VX <- d$STORM_SPEED * sin(pi * d$STORM_DIR / 180)
    d$VY <- d$STORM_SPEED * cos(pi * d$STORM_DIR / 180)
    d$MWS <- d[[wind_field]]
    d$PRS <- d[[pres_field]]
    d$RMW <- if (!is_cma && "USA_RMW" %in% names(d)) d$USA_RMW else NA_real_
    out[[id]] <- d
  }
  out <- Filter(Negate(is.null), out)
  if (length(out) == 0L) {
    stop("No storms remain after trimming tracks to the first observed wind.")
  }
  if (n_no_wind + n_short + n_no_span + n_drop_na + n_irregular > 0L) {
    message("Dropped storms before imputation: no wind (", n_no_wind,
            "), too short (", n_short, "), zero time span (", n_no_span,
            "), irregular spacing (", n_irregular,
            "). Dropped records with missing wind/lon/lat: ", n_drop_na, ".")
  }
  combined <- do.call(rbind, out)
  rownames(combined) <- NULL
  combined
}

# Does one storm's remaining records keep the nominal time spacing?  Dropping
# rows with missing wind/position can open time holes inside a track (USA gaps
# occur only at the track tail, so USA spacing stays regular; a few CMA storms
# have internal gaps).  Such storms are dropped entirely in prepare_tracks()
# because MFPCA uses the record index as the time axis.
has_irregular_spacing <- function(t, res) {
  if (length(t) < 2L) return(FALSE)
  dt <- as.numeric(difftime(t[-1L], t[-length(t)], units = "hours"))
  any(dt != res)
}

# Apply the configured scale to RMW before imputation and MFPCA.  With
# rmw_transform = "log" the whole RMW pipeline (imputation, padding, MFPCA and
# simulation) runs on log(RMW); the simulated values are exponentiated back in
# postprocess_rmw().  The identity option leaves RMW unchanged.
apply_rmw_transform <- function(df, cfg, variables) {
  if ("RMW" %in% variables && "RMW" %in% names(df) &&
      identical(tolower(cfg$simulation$rmw_transform), "log")) {
    df$RMW <- log(df$RMW)
  }
  df
}

# Random-forest multiple imputation of the numeric model variables.  Wind and
# position (MWS, LON, LAT) are never imputed: rows with such gaps are dropped
# in prepare_tracks(), and this function refuses to run if any survive.  The
# remaining gaps (PRS, RMW, VX, VY) are filled only at the missing cells;
# observed values are never modified.  Identifiers, season labels and time are
# never imputed and are used only as predictors.  All m completed data sets
# are used by averaging their imputed values; the procedure is skipped when
# there is nothing to impute.
impute_model_variables <- function(df, variables, cfg) {
  for (nm in c("MWS", "LON", "LAT")) {
    if (nm %in% names(df) && anyNA(df[[nm]])) {
      stop("Rows with missing ", nm, " must be dropped in prepare_tracks(); ",
           nm, " is never imputed.")
    }
  }
  # LON/LAT/MWS stay in this candidate list only to keep the historical column
  # order of the imputation data frame, so that the seeded mice random-forest
  # stream remains reproducible across versions; the guard above guarantees
  # they contain no missing values here.
  targets <- intersect(intersect(c("LON", "LAT", "MWS", "PRS", "RMW", "VX", "VY"),
                                 variables), names(df))
  if (length(targets) == 0L) {
    return(list(data = df, n_missing = 0L, imputed = FALSE))
  }
  predictors <- intersect(c("SEASON", "DATE", variables), names(df))
  use <- unique(c(targets, predictors))
  dat <- df[, use, drop = FALSE]
  n_missing <- sum(vapply(dat, function(z) sum(is.na(z)), integer(1)))
  if (n_missing == 0L) {
    return(list(data = df, n_missing = 0L, imputed = FALSE))
  }
  if (!isTRUE(cfg$impute$enabled)) {
    stop("Missing values were found but cfg$impute$enabled is FALSE.")
  }
  if (!requireNamespace("mice", quietly = TRUE)) {
    stop("Package 'mice' is required to impute missing values.")
  }
  # Constant complete predictors add no information and can upset some
  # random-forest implementations, so remove them unless they are targets.
  keep_cols <- vapply(names(dat), function(nm) {
    nm %in% targets || anyNA(dat[[nm]]) || length(unique(dat[[nm]])) > 1L
  }, logical(1))
  dat <- dat[, keep_cols, drop = FALSE]
  all_missing <- vapply(dat[targets], function(z) all(is.na(z)), logical(1))
  if (any(all_missing)) {
    stop("Cannot impute variables with no observed values: ",
         paste(names(all_missing)[all_missing], collapse = ", "))
  }
  args <- list(
    data = dat,
    m = as.integer(cfg$impute$m),
    method = cfg$impute$method,
    maxit = cfg$impute$maxit,
    seed = cfg$impute$seed,
    printFlag = FALSE
  )
  if (identical(cfg$impute$method, "rf")) {
    args$ntree <- cfg$impute$ntree
  }
  imp <- do.call(mice::mice, args)
  completed_list <- lapply(seq_len(imp$m), function(i) mice::complete(imp, i))
  completed <- completed_list[[1L]]
  if (length(completed_list) > 1L) {
    for (nm in names(completed)) {
      completed[[nm]] <- Reduce(`+`, lapply(completed_list, function(x) x[[nm]])) /
        length(completed_list)
    }
  }
  if (anyNA(completed)) {
    stop("mice returned a data set that still contains missing values.")
  }
  for (nm in names(completed)) {
    df[[nm]] <- completed[[nm]]
  }
  list(data = df, n_missing = n_missing, imputed = TRUE, m = imp$m)
}

# Apply the intensity filter to the imputed sample and report the number of
# retained storms.  USA records keep the LMI threshold; CMA records keep only
# storms whose life history reaches CMA_CAT >= 2 (category 9, "unknown", does
# not count).
filter_by_lmi <- function(df, cfg) {
  if (identical(cfg$agency, "cma")) {
    if (!"CMA_CAT" %in% names(df)) {
      stop("CMA_CAT is required to filter the CMA sample.")
    }
    cat_max <- stats::ave(df$CMA_CAT, df$TRACK_ID, FUN = function(z) {
      z <- z[!is.na(z) & z %in% 0:6]
      if (length(z) == 0L) NA_real_ else max(z)
    })
    keep <- !is.na(cat_max) & cat_max >= 2
    if (any(!keep)) {
      message("Dropped ", sum(!keep), " rows from storms whose maximum ",
              "CMA_CAT < 2 (agency = cma; category 9 treated as unknown).")
    }
  } else {
    lmi <- stats::ave(df$MWS, df$TRACK_ID,
                      FUN = function(z) max(z, na.rm = TRUE))
    keep <- !is.na(lmi) & lmi >= cfg$lmi_threshold
    if (any(!keep)) {
      message("Dropped ", sum(!keep), " rows from storms with LMI < ",
              cfg$lmi_threshold, " kt.")
    }
  }
  out <- df[keep, , drop = FALSE]
  if (nrow(out) == 0L) {
    stop("No storms reach the intensity threshold.")
  }
  rownames(out) <- NULL
  out
}

# agency = cma: derive the wind thresholds from the modelling sample.  The
# minimum MWS is the observed minimum CMA_WIND; the segment LMI threshold is
# the minimum wind recorded at CMA_CAT == 2, the wind proxy of "reaching
# category 2".  NULL values are resolved automatically; user-supplied values
# are kept.
resolve_cma_thresholds <- function(cfg, tracks) {
  if (!identical(cfg$agency, "cma")) return(cfg)
  if (is.null(cfg$simulation$mws_min)) {
    value <- floor(min(tracks$MWS, na.rm = TRUE))
    if (!is.finite(value)) {
      stop("No finite CMA_WIND values are available to derive mws_min.")
    }
    cfg$simulation$mws_min <- value
  }
  if (is.null(cfg$lmi_threshold)) {
    w2 <- tracks$MWS[!is.na(tracks$CMA_CAT) & tracks$CMA_CAT == 2]
    value <- floor(min(w2))
    if (!is.finite(value)) {
      stop("No CMA_CAT == 2 records are available to derive the LMI threshold.")
    }
    cfg$lmi_threshold <- value
  }
  cfg
}

# Resolve the post-lysis pressure padding value.  NULL means the maximum
# imputed PRS in the modelling sample for this basin; a user-supplied numeric
# value is left unchanged.
resolve_pressure_fill <- function(cfg, tracks, variables) {
  if ("PRS" %in% variables && is.null(cfg$simulation$pressure_fill)) {
    if (!"PRS" %in% names(tracks)) {
      stop("PRS is in the variable list but no PRS column is present in the tracks.")
    }
    value <- max(tracks$PRS, na.rm = TRUE)
    if (!is.finite(value)) {
      stop("No finite PRS values are available to define pressure_fill.")
    }
    cfg$simulation$pressure_fill <- value
  }
  cfg
}

# Resolve the simulated-RMW upper bound.  "auto" means the maximum imputed RMW
# in the modelling sample for this basin, expressed on the original nmile
# scale; NULL (no cap) and numeric values are left unchanged.
resolve_rmw_max <- function(cfg, tracks, variables) {
  if ("RMW" %in% variables &&
      is.character(cfg$simulation$rmw_max) &&
      identical(tolower(cfg$simulation$rmw_max), "auto")) {
    if (!"RMW" %in% names(tracks)) {
      stop("RMW is in the variable list but no RMW column is present in the tracks.")
    }
    value <- tracks$RMW
    if (identical(tolower(cfg$simulation$rmw_transform), "log")) {
      value <- exp(value)
    }
    value <- round(max(value, na.rm = TRUE))
    if (!is.finite(value)) {
      stop("No finite RMW values are available to define rmw_max.")
    }
    cfg$simulation$rmw_max <- value
  }
  cfg
}

# Pad every storm to the maximum observed lifetime and return one n x N matrix
# per variable.  LON, LAT, SIN and COS are held at their final observed value
# after lysis; MWS, VX and VY are set to zero; PRS is set to the post-lysis
# value resolved by resolve_pressure_fill() (basin maximum by default); RMW is
# set to its post-lysis fill value (`last` by default, or a fixed radius); STA is
# set to one.
build_padded_matrices <- function(tracks, variables, cfg) {
  cfg <- resolve_pressure_fill(cfg, tracks, variables)
  spl <- split(tracks, tracks$TRACK_ID)
  spl <- spl[order(names(spl))]
  lengths <- vapply(spl, nrow, integer(1))
  N <- max(lengths)
  ids <- names(spl)
  seasons <- vapply(spl, function(d) as.integer(d$SEASON[1L]), integer(1))

  last_value_vars <- c("LON", "LAT", "SIN", "COS")
  rmw_fill <- cfg$simulation$rmw_fill
  rmw_last <- is.character(rmw_fill) && identical(tolower(rmw_fill), "last")
  rmw_log <- identical(tolower(cfg$simulation$rmw_transform), "log")
  constants <- c(MWS = 0, PRS = cfg$simulation$pressure_fill,
                 VX = 0, VY = 0, STA = 1)
  if (!rmw_last) {
    rmw_const <- as.numeric(rmw_fill)
    constants <- c(constants, RMW = if (rmw_log) log(rmw_const) else rmw_const)
  }
  mats <- vector("list", length(variables))
  names(mats) <- variables
  for (v in variables) {
    if (!v %in% names(spl[[1L]])) {
      stop("Variable ", v, " is not available in the prepared tracks.")
    }
    rows <- lapply(spl, function(d) {
      z <- d[[v]]
      a <- length(z)
      fill <- if (v %in% last_value_vars ||
                  (v == "RMW" && rmw_last)) z[a] else constants[[v]]
      if (is.null(fill)) {
        stop("No padding rule is defined for variable ", v, ".")
      }
      c(z, rep(fill, N - a))
    })
    mats[[v]] <- do.call(rbind, rows)
    rownames(mats[[v]]) <- ids
    if (anyNA(mats[[v]])) {
      stop("Missing values remain in the padded matrix for ", v, ".")
    }
  }

  list(
    mats = mats,
    N = N,
    ids = ids,
    seasons = seasons,
    lengths = lengths,
    n = length(ids)
  )
}

# Annual counts from the modelling sample (LMI-filtered).  Years with no
# retained TC are included as zeros.
annual_counts <- function(seasons, season_start, season_end) {
  years <- seq.int(as.integer(season_start), as.integer(season_end))
  counts <- as.integer(table(factor(seasons, levels = years)))
  names(counts) <- years
  counts
}
