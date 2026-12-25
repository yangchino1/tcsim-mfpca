# Copyright (c) 2026 Chi Yang
# SPDX-License-Identifier: MIT
#
# End-to-end workflow: data preparation -> MFPCA -> ladle order selection ->
# occurrence model -> full-track simulation -> NetCDF output.

run_tc_sim <- function(cfg = default_config()) {
  validate_config(cfg)
  cfg <- apply_agency_policy(cfg)
  if (is.null(cfg$output_nc)) cfg$output_nc <- default_output_nc(cfg)
  cfg <- apply_pressure_policy(cfg)
  cfg <- apply_rmw_policy(cfg)
  check_packages(verbose = cfg$verbose)
  variables <- resolve_variables(cfg)
  required_vars <- c("LON", "LAT", "MWS", "SIN", "COS")
  if (!all(required_vars %in% variables)) {
    stop("The variable list must contain: ",
         paste(required_vars, collapse = ", "))
  }
  log_msg(cfg, "Reading IBTrACS data: ", cfg$input_csv)
  bt <- read_ibtracs(cfg$input_csv)
  log_msg(cfg, "Selecting basin ", cfg$basin, ", ",
          cfg$season_start, " onward; PRS = ", cfg$use_pressure,
          ", RMW = ", cfg$use_rmw, ", agency = ", cfg$agency, " ...")
  sel <- select_track_rows(bt, cfg)
  season_end <- attr(sel, "season_end")
  log_msg(cfg, "Preparing storm tracks ...")
  tracks <- prepare_tracks(sel, cfg)
  raw_obs <- tracks
  tracks <- apply_rmw_transform(tracks, cfg, variables)

  log_msg(cfg, "Imputing missing model variables if needed ...")
  imp <- impute_model_variables(tracks, variables, cfg)
  tracks <- imp$data
  if (isTRUE(imp$imputed)) {
    log_msg(cfg, "Imputed ", imp$n_missing,
            " missing values with mice (method = ", cfg$impute$method,
            ", m = ", imp$m, " imputations averaged, seed = ",
            cfg$impute$seed, ").")
  } else {
    log_msg(cfg, "No missing model values; imputation skipped.")
  }
  tracks <- filter_by_lmi(tracks, cfg)
  cfg <- resolve_cma_thresholds(cfg, tracks)
  if (identical(cfg$agency, "cma")) {
    log_msg(cfg, "CMA thresholds from data: mws_min = ",
            cfg$simulation$mws_min, " kt (minimum CMA_WIND), LMI = ",
            cfg$lmi_threshold, " kt (minimum wind at CMA_CAT == 2), ",
            "mws_round = ", cfg$simulation$mws_round, " kt.")
  }
  if (!is.null(cfg$obs_output)) {
    raw_obs <- raw_obs[raw_obs$TRACK_ID %in% unique(tracks$TRACK_ID), ,
                       drop = FALSE]
    if (nrow(raw_obs) == 0L) {
      stop("The raw observation sample is empty after LMI filtering.")
    }
    log_msg(cfg, "Writing ", nrow(raw_obs),
            " raw observation records (unimputed, NA where missing) to ",
            cfg$obs_output)
    write_obs_netcdf(raw_obs, cfg$obs_output,
                     agency = cfg$agency,
                     include_rmw = isTRUE(cfg$use_rmw))
  }
  cfg <- resolve_pressure_fill(cfg, tracks, variables)
  cfg <- resolve_rmw_max(cfg, tracks, variables)
  if ("PRS" %in% variables) {
    log_msg(cfg, "Post-lysis PRS fill: ",
            signif(cfg$simulation$pressure_fill, 5), " hPa.")
  }
  if ("RMW" %in% variables) {
    log_msg(cfg, "Simulated RMW cap: ",
            if (is.null(cfg$simulation$rmw_max)) {
              "none"
            } else {
              paste(cfg$simulation$rmw_max, "nmile")
            })
  }

  log_msg(cfg, "Padding tracks and building MFPCA matrices ...")
  built <- build_padded_matrices(tracks, variables, cfg)
  mats <- built$mats
  N <- built$N
  n <- built$n
  log_msg(cfg, "Model sample: ", n, " storms, maximum lifetime ", N,
          " records, ", length(variables), " element functions.")

  weights <- variance_weights(mats, seq_len(N))
  if (any(!is.finite(weights)) || any(weights <= 0)) {
    stop("Some MFPCA weights are not positive and finite; check constant or empty element functions.")
  }
  basis <- create_track_basis(N, cfg$basis_order)
  log_msg(cfg, "Fitting MFPCA and detecting the covariance rank ...")
  rank_fit <- estimate_mfpca_rank(mats, basis, weights, cfg)
  fit <- rank_fit$fit
  rank <- rank_fit$rank
  log_msg(cfg, "Estimated covariance rank: ", rank,
          " (total basis dimension ", rank_fit$p_basis, ").")

  transforms <- make_vector_transform(rep(list(basis), length(variables)))
  log_msg(cfg, "Running the ladle estimator (bootstrap replications) ...")
  ladle <- ladle_rank(mats, basis, weights, fit, rank, cfg,
                      transforms = transforms,
                      verbose = cfg$verbose)
  log_msg(cfg, "Ladle estimate of the fixed-effect rank: ", ladle$d,
          " (p = ", ladle$p, ", r = ", ladle$r, ", nboot = ", ladle$nboot, ").")

  log_msg(cfg, "Fitting the annual occurrence model ...")
  counts_obs <- annual_counts(built$seasons, cfg$season_start, season_end)
  occurrence <- fit_occurrence(counts_obs, cfg)
  log_msg(cfg, "CMP occurrence: lambda = ", signif(occurrence$lambda, 4),
          ", nu = ", signif(occurrence$nu, 4),
          " (observed mean = ", signif(occurrence$mean, 4),
          ", variance = ", signif(occurrence$variance, 4), ").")
  counts_sim <- simulate_annual_counts(cfg$simulation$nyears, occurrence,
                                       cfg$occurrence$seed)

  M <- rank
  M0 <- cfg$simulation$fixed_rank %||% ladle$d
  M0 <- as.integer(M0)
  if (is.na(M0) || M0 < 0L || M0 > M) {
    stop("The fixed-effect rank must be between 0 and the MFPCA rank (", M, ").")
  }
  if (M0 == 0L) {
    warning("The ladle estimator selected d = 0; all components are treated as random effects.")
  }
  if (M0 == M) {
    warning("The fixed-effect rank equals the full MFPCA rank; no random component remains.")
  }

  log_msg(cfg, "Simulating ", cfg$simulation$nyears,
          " years of TC tracks (fixed effect d = ", M0, ") ...")
  tracks_sim <- simulate_tc_tracks(
    fit = fit, variables = variables, M = M, M0 = M0,
    n_hist = n, counts = counts_sim, cfg = cfg
  )
  if (length(tracks_sim) == 0L) {
    stop("The simulation produced no tracks; check the occurrence model and MWS threshold.")
  }
  log_msg(cfg, "Writing ", length(tracks_sim), " simulated tracks to ",
          cfg$output_nc)
  write_simulation_netcdf(
    tracks_sim, cfg$output_nc, variables,
    meta = list(nyears = cfg$simulation$nyears, M0 = M0, M = M,
                ladle_p = ladle$p)
  )

  out_dir <- dirname(cfg$output_nc)
  out_stem <- sub("\\.nc$", "", basename(cfg$output_nc))
  diag_file <- function(suffix) {
    file.path(out_dir, paste0(out_stem, "_", suffix))
  }
  if (isTRUE(cfg$output$diagnostics)) {
    write.csv(
      data.frame(
        k = 0:ladle$r,
        fn0 = ladle$fn0,
        fn = ladle$fn,
        lambda = ladle$lam,
        phin = ladle$phin,
        gn = ladle$gn
      ),
      diag_file("ladle_curve.csv"),
      row.names = FALSE
    )
    summary_lines <- c(
      paste("Input:", cfg$input_csv),
      paste("Agency:", cfg$agency),
      paste("Basin:", cfg$basin, " Season range:", cfg$season_start, "-", season_end),
      paste("Model sample size:", n),
      paste("Maximum lifetime (6-hourly records):", N),
      paste("Variables:", paste(variables, collapse = ", ")),
      paste("RMW transform:",
            if ("RMW" %in% variables) {
              cfg$simulation$rmw_transform
            } else {
              "not used"
            }),
      paste("Post-lysis PRS fill:",
            if ("PRS" %in% variables) {
              paste(cfg$simulation$pressure_fill, "hPa")
            } else {
              "not used"
            }),
      paste("MFPCA covariance rank:", rank),
      paste("Total basis dimension M+:", rank_fit$p_basis),
      paste("Ladle p:", ladle$p, " r:", ladle$r, " nboot:", ladle$nboot,
            " seed:", ladle$seed),
      paste("Ladle fixed-effect rank d:", ladle$d),
      paste("CMP lambda:", occurrence$lambda, " nu:", occurrence$nu),
      paste("Occurrence observed mean:", occurrence$mean,
            " variance:", occurrence$variance),
      paste("Simulated years:", cfg$simulation$nyears,
            " seed:", cfg$simulation$seed),
      paste("Fixed-effect rank used:", M0),
      paste("Minimum simulated segment length:",
            cfg$simulation$min_segment_length),
      paste("Post-lysis RMW fill:",
            if ("RMW" %in% variables) {
              if (is.character(cfg$simulation$rmw_fill)) {
                "last observed RMW"
              } else {
                paste(cfg$simulation$rmw_fill, "nmile")
              }
            } else {
              "not used"
            }),
      paste("Simulated RMW bounds (nmile):",
            if ("RMW" %in% variables) {
              paste(cfg$simulation$rmw_min, "to",
                    if (is.null(cfg$simulation$rmw_max)) {
                      "Inf"
                    } else {
                      cfg$simulation$rmw_max
                    })
            } else {
              "not used"
            }),
      paste("Total simulated tracks:", length(tracks_sim)),
      paste("NetCDF output:", cfg$output_nc)
    )
    writeLines(summary_lines, diag_file("model_summary.txt"))
    writeLines(capture.output(sessionInfo()),
               diag_file("sessionInfo.txt"))
    if (isTRUE(cfg$output$plot_ladle)) {
      plot_ladle(ladle, diag_file("ladle_plot.png"))
    }
  }
  if (isTRUE(cfg$output$save_model)) {
    saveRDS(
      list(
        fit = fit, basis = basis, weights = weights, variables = variables,
        rank = rank, M0 = M0, ladle = ladle, occurrence = occurrence,
        counts_obs = counts_obs, counts_sim = counts_sim,
        tracks = tracks, padded = mats, lengths = built$lengths,
        ids = built$ids, N = N, config = cfg
      ),
      diag_file("model.rds")
    )
  }

  invisible(list(
    fit = fit, basis = basis, weights = weights, variables = variables,
    rank = rank, M0 = M0, ladle = ladle, occurrence = occurrence,
    counts_obs = counts_obs, counts_sim = counts_sim,
    tracks = tracks_sim, config = cfg
  ))
}
