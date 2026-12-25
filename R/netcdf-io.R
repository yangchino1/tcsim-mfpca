# Copyright (c) 2026 Chi Yang
# SPDX-License-Identifier: MIT
#
# Write the simulated tracks to a NetCDF file with dimensions (record time,
# storm) and one variable per simulated field.
# IDs are written with a dynamically sized string dimension.

write_simulation_netcdf <- function(tracks, path, variables, meta = list()) {
  if (length(tracks) == 0L) {
    stop("There are no simulated tracks to write.")
  }
  if (!requireNamespace("ncdf4", quietly = TRUE)) {
    stop("Package 'ncdf4' is required.")
  }
  nn <- length(tracks)
  nm <- max(vapply(tracks, nrow, integer(1)))
  ids <- vapply(tracks, function(d) as.character(d$ID[1L]), character(1))
  id_nchar <- max(nchar(ids))
  if (!is.finite(id_nchar) || id_nchar < 1L) id_nchar <- 1L

  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  dim_num <- ncdf4::ncdim_def("num", units = "", vals = seq_len(nn),
                              create_dimvar = FALSE)
  dim_rec <- ncdf4::ncdim_def("rec", units = "", vals = seq_len(nm),
                              create_dimvar = FALSE)
  dim_nchar <- ncdf4::ncdim_def("nchar", units = "", vals = seq_len(id_nchar),
                                create_dimvar = FALSE)

  sid <- ncdf4::ncvar_def("sid", units = "", dim = list(dim_nchar, dim_num),
                          prec = "char", longname = "Storm ID")
  var_specs <- list(
    year = list(field = "Y", units = "years",
                longname = "Simulation year (non-leap)", prec = "integer"),
    date = list(field = "DAT", units = "days",
                longname = "Day of year (non-leap, 1-365)", prec = "integer"),
    hour = list(field = "H", units = "hours",
                longname = "UTC hour of day", prec = "integer"),
    lon = list(field = "LON", units = "degrees_east",
               longname = "Central longitude", prec = "float"),
    lat = list(field = "LAT", units = "degrees_north",
               longname = "Central latitude", prec = "float"),
    mws = list(field = "MWS", units = "knots",
               longname = "Maximum sustained wind speed", prec = "float"),
    pres = list(field = "PRS", units = "hPa",
                longname = "Minimum sea level pressure", prec = "float"),
    rmw = list(field = "RMW", units = "nmile",
               longname = "Radius of maximum wind", prec = "integer"),
    spd = list(field = "SPD", units = "knots",
               longname = "Storm translation speed", prec = "float"),
    dir = list(field = "DIR", units = "degrees",
               longname = "Storm translation direction (clockwise from north)",
               prec = "float")
  )
  has_pressure <- any(vapply(tracks, function(d) {
    "PRS" %in% names(d) && any(!is.na(d$PRS))
  }, logical(1)))
  if (!has_pressure || !"PRS" %in% variables) {
    # Pressure was not part of the fitted MFPCA model.
    var_specs$pres <- NULL
  }
  has_rmw <- any(vapply(tracks, function(d) {
    "RMW" %in% names(d) && any(!is.na(d$RMW))
  }, logical(1)))
  if (!has_rmw || !"RMW" %in% variables) {
    # RMW was not part of the fitted MFPCA model.
    var_specs$rmw <- NULL
  }

  vars <- list(sid)
  for (nmv in names(var_specs)) {
    sp <- var_specs[[nmv]]
    vars[[length(vars) + 1L]] <- ncdf4::ncvar_def(
      name = nmv, units = sp$units, dim = list(dim_rec, dim_num),
      prec = sp$prec, longname = sp$longname
    )
  }
  names(vars) <- c("sid", names(var_specs))

  nc <- ncdf4::nc_create(path, vars = vars)
  on.exit(ncdf4::nc_close(nc), add = TRUE)

  ncdf4::ncvar_put(nc, vars$sid, vals = ids)
  for (nmv in names(var_specs)) {
    sp <- var_specs[[nmv]]
    if (sp$prec == "integer") {
      arr <- array(NA_integer_, dim = c(nm, nn))
    } else {
      arr <- array(NA_real_, dim = c(nm, nn))
    }
    for (i in seq_len(nn)) {
      d <- tracks[[i]]
      z <- d[[sp$field]]
      if (is.null(z)) {
        z <- if (sp$prec == "integer") rep(NA_integer_, nrow(d)) else rep(NA_real_, nrow(d))
      }
      arr[seq_len(nrow(d)), i] <- z
    }
    ncdf4::ncvar_put(nc, vars[[nmv]], vals = arr)
  }

  ncdf4::ncatt_put(nc, 0, "title",
                   "Synthetic tropical cyclone tracks from an MFPCA model")
  ncdf4::ncatt_put(nc, 0, "source",
                   "IBTrACS best-track data and the MFPCA full-track simulation of Yang et al. (2021)")
  ncdf4::ncatt_put(nc, 0, "references",
                   "Yang et al. (2021), Earth and Space Science, doi:10.1029/2021EA001748; Happ and Greven (2018); Luo and Li (2016)")
  ncdf4::ncatt_put(nc, 0, "simulation_years",
                   as.character(meta$nyears %||% NA))
  ncdf4::ncatt_put(nc, 0, "fixed_effect_rank",
                   as.character(meta$M0 %||% NA))
  ncdf4::ncatt_put(nc, 0, "mfpca_rank",
                   as.character(meta$M %||% NA))
  ncdf4::ncatt_put(nc, 0, "ladle_p",
                   as.character(meta$ladle_p %||% NA))
  ncdf4::ncatt_put(nc, 0, "history",
                   paste0("Created ", format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ",
                                            tz = "UTC"),
                          " with TCsim bt_sim.R"))
  invisible(path)
}

# Write the raw (unimputed) observation records of the modelling sample to a
# NetCDF file with the same (record time, storm) layout as the simulation
# output.  Nothing is imputed or filled: every gap that the imputation step
# would have closed is written as NA.  This file supports imputation
# diagnostics and provides the original observational basis for evaluating
# simulated tracks.
write_obs_netcdf <- function(raw, path, agency = "usa", include_rmw = TRUE) {
  if (!requireNamespace("ncdf4", quietly = TRUE)) {
    stop("Package 'ncdf4' is required.")
  }
  if (!is.data.frame(raw) || nrow(raw) == 0L) {
    stop("The raw observation table is empty.")
  }
  is_cma <- identical(tolower(agency), "cma")
  wind_field <- if (is_cma) "CMA_WIND" else "USA_WIND"
  pres_field <- if (is_cma) "CMA_PRES" else "USA_PRES"
  required <- c("TRACK_ID", "SEASON", "ISO_TIME", "DATE", "LON", "LAT",
                wind_field, pres_field, "STORM_SPEED", "STORM_DIR",
                if (is_cma) "CMA_CAT" else character())
  missing_cols <- setdiff(required, names(raw))
  if (length(missing_cols) > 0L) {
    stop("The raw observation table is missing columns: ",
         paste(missing_cols, collapse = ", "))
  }
  if (!is_cma && isTRUE(include_rmw) && !"USA_RMW" %in% names(raw)) {
    stop("USA_RMW was requested but is not present in the raw table.")
  }
  raw$HOUR <- as.integer(format(raw$ISO_TIME, "%H"))

  spl <- split(raw, raw$TRACK_ID)
  spl <- spl[order(names(spl))]
  ids <- names(spl)
  nn <- length(spl)
  nm <- max(vapply(spl, nrow, integer(1)))
  id_nchar <- max(nchar(ids))
  if (!is.finite(id_nchar) || id_nchar < 1L) id_nchar <- 1L

  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  dim_num <- ncdf4::ncdim_def("num", units = "", vals = seq_len(nn),
                              create_dimvar = FALSE)
  dim_rec <- ncdf4::ncdim_def("rec", units = "", vals = seq_len(nm),
                              create_dimvar = FALSE)
  dim_nchar <- ncdf4::ncdim_def("nchar", units = "", vals = seq_len(id_nchar),
                                create_dimvar = FALSE)

  sid <- ncdf4::ncvar_def("sid", units = "", dim = list(dim_nchar, dim_num),
                          prec = "char", longname = "Storm ID")
  var_specs <- list(
    year = list(field = "SEASON", units = "years",
                longname = "Season (year)", prec = "integer"),
    date = list(field = "DATE", units = "days",
                longname = "Day of year", prec = "integer"),
    hour = list(field = "HOUR", units = "hours",
                longname = "UTC hour of day", prec = "integer"),
    lon = list(field = "LON", units = "degrees_east",
               longname = "Central longitude (raw)", prec = "float"),
    lat = list(field = "LAT", units = "degrees_north",
               longname = "Central latitude (raw)", prec = "float"),
    mws = list(field = wind_field, units = "knots",
               longname = "Maximum sustained wind (raw)", prec = "float"),
    pres = list(field = pres_field, units = "hPa",
                longname = "Minimum sea level pressure (raw)", prec = "float"),
    spd = list(field = "STORM_SPEED", units = "knots",
               longname = "Storm translation speed (raw)", prec = "float"),
    dir = list(field = "STORM_DIR", units = "degrees",
               longname = "Storm translation direction (raw)", prec = "float")
  )
  if (is_cma) {
    var_specs$cat <- list(field = "CMA_CAT", units = "",
                          longname = "CMA intensity category (raw)",
                          prec = "integer")
  }
  if (!is_cma && isTRUE(include_rmw)) {
    var_specs$rmw <- list(field = "USA_RMW", units = "nmile",
                          longname = "Radius of maximum wind (raw)",
                          prec = "float")
  }

  vars <- list(sid)
  for (nmv in names(var_specs)) {
    sp <- var_specs[[nmv]]
    vars[[length(vars) + 1L]] <- ncdf4::ncvar_def(
      name = nmv, units = sp$units, dim = list(dim_rec, dim_num),
      prec = sp$prec, longname = sp$longname
    )
  }
  names(vars) <- c("sid", names(var_specs))

  nc <- ncdf4::nc_create(path, vars = vars)
  on.exit(ncdf4::nc_close(nc), add = TRUE)

  ncdf4::ncvar_put(nc, vars$sid, vals = ids)
  for (nmv in names(var_specs)) {
    sp <- var_specs[[nmv]]
    if (sp$prec == "integer") {
      arr <- array(NA_integer_, dim = c(nm, nn))
    } else {
      arr <- array(NA_real_, dim = c(nm, nn))
    }
    for (i in seq_len(nn)) {
      d <- spl[[i]]
      arr[seq_len(nrow(d)), i] <- d[[sp$field]]
    }
    ncdf4::ncvar_put(nc, vars[[nmv]], vals = arr)
  }

  ncdf4::ncatt_put(nc, 0, "title",
                   "Raw IBTrACS observations of the MFPCA modelling sample")
  ncdf4::ncatt_put(nc, 0, "source",
                   "IBTrACS best-track data (HURDAT2/JTWC fields); no imputation or post-lysis filling, missing values are NA")
  ncdf4::ncatt_put(nc, 0, "references",
                   "Yang et al. (2021), Earth and Space Science, doi:10.1029/2021EA001748")
  ncdf4::ncatt_put(nc, 0, "history",
                   paste0("Created ", format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ",
                                             tz = "UTC"),
                          " with TCsim bt_sim.R"))
  invisible(path)
}
