# Copyright (c) 2026 Chi Yang, Faculty of Geographical Science, Beijing Normal University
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
  info <- basin_info(cfg$basin)
  required <- c("TRACK_TYPE", "USA_ATCF_ID", "SEASON", "ISO_TIME", "LON", "LAT",
                "USA_WIND", "USA_PRES", "STORM_SPEED", "STORM_DIR",
                "USA_AGENCY")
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
  sel <- bt[keep, c("USA_ATCF_ID", "SEASON", "ISO_TIME", "LAT", "LON",
                    "USA_WIND", "USA_PRES", "STORM_SPEED", "STORM_DIR",
                    "USA_AGENCY"),
            drop = FALSE]
  sel$DATE <- as.integer(format(sel$ISO_TIME, "%j"))
  rownames(sel) <- NULL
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
  attr(sel, "season_end") <- season_end
  sel
}

# Return one data frame per storm, trimmed to start at the first non-missing
# USA_WIND observation (pre-genesis records with STA < 0 are discarded).
prepare_tracks <- function(sel, cfg) {
  sel <- sel[order(sel$USA_ATCF_ID, sel$ISO_TIME), , drop = FALSE]
  spl <- split(sel, sel$USA_ATCF_ID)
  out <- vector("list", length(spl))
  names(out) <- names(spl)
  n_no_wind <- 0L
  n_short <- 0L
  n_no_span <- 0L
  for (id in names(spl)) {
    d <- spl[[id]]
    observed <- which(!is.na(d$USA_WIND))
    if (length(observed) == 0L) {
      n_no_wind <- n_no_wind + 1L
      next
    }
    d <- d[observed[1L]:nrow(d), , drop = FALSE]
    if (nrow(d) < cfg$min_track_length) {
      n_short <- n_short + 1L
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
    d$MWS <- d$USA_WIND
    d$PRS <- d$USA_PRES
    out[[id]] <- d
  }
  out <- Filter(Negate(is.null), out)
  if (length(out) == 0L) {
    stop("No storms remain after trimming tracks to the first observed wind.")
  }
  if (n_no_wind + n_short + n_no_span > 0L) {
    message("Dropped storms before imputation: no wind (", n_no_wind,
            "), too short (", n_short, "), zero time span (", n_no_span, ").")
  }
  combined <- do.call(rbind, out)
  rownames(combined) <- NULL
  combined
}

# Single random-forest imputation of the numeric model variables.  Identifiers,
# season labels and time are never imputed; they are used only as predictors.
# m = 1 is explicit, and imputation is skipped when there is nothing to impute.
impute_model_variables <- function(df, variables, cfg) {
  targets <- intersect(intersect(c("LON", "LAT", "MWS", "PRS", "VX", "VY"),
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
    m = 1L,
    method = cfg$impute$method,
    maxit = cfg$impute$maxit,
    seed = cfg$impute$seed,
    printFlag = FALSE
  )
  if (identical(cfg$impute$method, "rf")) {
    args$ntree <- cfg$impute$ntree
  }
  imp <- do.call(mice::mice, args)
  completed <- mice::complete(imp, 1L)
  if (anyNA(completed)) {
    stop("mice returned a data set that still contains missing values.")
  }
  for (nm in names(completed)) {
    df[[nm]] <- completed[[nm]]
  }
  list(data = df, n_missing = n_missing, imputed = TRUE)
}

# Apply the LMI threshold to the imputed sample and report the number of
# retained storms.
filter_by_lmi <- function(df, cfg) {
  lmi <- stats::ave(df$MWS, df$USA_ATCF_ID,
                    FUN = function(z) max(z, na.rm = TRUE))
  keep <- !is.na(lmi) & lmi >= cfg$lmi_threshold
  if (any(!keep)) {
    message("Dropped ", sum(!keep), " rows from storms with LMI < ",
            cfg$lmi_threshold, " kt.")
  }
  out <- df[keep, , drop = FALSE]
  if (nrow(out) == 0L) {
    stop("No storms reach the LMI threshold of ", cfg$lmi_threshold, " kt.")
  }
  rownames(out) <- NULL
  out
}

# Pad every storm to the maximum observed lifetime and return one n x N matrix
# per variable.  LON, LAT, SIN and COS are held at their final observed value
# after lysis; MWS, VX and VY are set to zero; PRS is set to the post-lysis
# MSLP used by Yang et al. (2021); STA is set to one.
build_padded_matrices <- function(tracks, variables, cfg) {
  spl <- split(tracks, tracks$USA_ATCF_ID)
  spl <- spl[order(names(spl))]
  lengths <- vapply(spl, nrow, integer(1))
  N <- max(lengths)
  ids <- names(spl)
  seasons <- vapply(spl, function(d) as.integer(d$SEASON[1L]), integer(1))

  last_value_vars <- c("LON", "LAT", "SIN", "COS")
  constants <- c(MWS = 0, PRS = cfg$simulation$pressure_fill,
                 VX = 0, VY = 0, STA = 1)
  mats <- vector("list", length(variables))
  names(mats) <- variables
  for (v in variables) {
    if (!v %in% names(spl[[1L]])) {
      stop("Variable ", v, " is not available in the prepared tracks.")
    }
    rows <- lapply(spl, function(d) {
      z <- d[[v]]
      a <- length(z)
      fill <- if (v %in% last_value_vars) z[a] else constants[[v]]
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
