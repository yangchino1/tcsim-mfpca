# Copyright (c) 2026 Chi Yang
# SPDX-License-Identifier: MIT
#
# Small utilities used throughout the workflow.

`%||%` <- function(x, y) if (is.null(x)) y else x

log_msg <- function(cfg, ...) {
  if (isTRUE(cfg$verbose)) message(...)
}

resolve_path <- function(path, base_dir) {
  if (grepl("^(/|[A-Za-z]:[/\\\\])", path)) {
    return(path)
  }
  file.path(base_dir, path)
}

# Trapezoidal integration weights for equally spaced argvals 1, ..., N.
trapezoid_weights <- function(argvals) {
  n <- length(argvals)
  if (n < 2L) stop("At least two argvals are required for integration.")
  d <- diff(argvals)
  c(d[1L], d[-1L] + d[-length(d)], d[length(d)]) / 2
}

# MFPCA weights: inverse of the time-integrated pointwise variance of each
# element function (Happ and Greven, 2018).
variance_weights <- function(mats, argvals) {
  w_int <- trapezoid_weights(argvals)
  vapply(mats, function(m) {
    v <- apply(m, 2L, stats::var, na.rm = TRUE)
    iv <- sum(v * w_int)
    if (!is.finite(iv) || iv <= 0) {
      return(NA_real_)
    }
    1 / iv
  }, numeric(1))
}

# Precompute the transformation from MFPCA's returned vectors to coefficient
# vectors that are orthonormal in the L2 geometry of the element functions.
#
# MFPCA returns eigenvectors v of B * Q (where B is the block diagonal Gram
# matrix of the basis and Q is the covariance of the basis coefficients).  The
# coefficient vector c of the corresponding eigenfunction is proportional to
# B^{-1} v.  With B = R^T R, z = R B^{-1} v satisfies z^T z = c^T B c, i.e. z
# is a Euclidean-orthonormal coordinate vector of the same function.
make_vector_transform <- function(bases) {
  lapply(bases, function(b) {
    B <- fda::inprod(b, b)
    R <- chol(B)
    list(B = B, R = R, B_inv = solve(B))
  })
}

transform_mfpca_vectors <- function(V, transforms, tol = 1e-6) {
  if (!is.matrix(V)) stop("'V' must be a matrix.")
  sizes <- vapply(transforms, function(t) nrow(t$B), integer(1))
  if (nrow(V) != sum(sizes)) {
    stop("The number of rows of V does not match the total basis dimension.")
  }
  Z <- matrix(0, nrow = nrow(V), ncol = ncol(V))
  offset <- 0L
  for (j in seq_along(transforms)) {
    idx <- offset + seq_len(sizes[j])
    Vj <- V[idx, , drop = FALSE]
    Z[idx, ] <- transforms[[j]]$R %*% (transforms[[j]]$B_inv %*% Vj)
    offset <- offset + sizes[j]
  }
  norms <- sqrt(colSums(Z^2))
  if (any(!is.finite(norms)) || any(norms <= 0)) {
    stop("Cannot normalize the transformed MFPCA vectors.")
  }
  Z <- sweep(Z, 2L, norms, "/")
  err <- max(abs(crossprod(Z) - diag(ncol(Z))))
  if (!is.finite(err) || err > tol) {
    warning("Transformed eigenvectors are not orthonormal to tolerance ",
            tol, " (max error ", signif(err, 3), ").")
  }
  Z
}

# |det(A^T B)| for two matrices with orthonormal columns.  This is the
# subspace-overlap measure used by Luo and Li (2016).
subspace_overlap <- function(A, B) {
  abs(det(crossprod(A, B)))
}

# Leading submatrices of the overlap matrix, for k = 1, ..., ncol(A).
prefix_overlaps <- function(A, B) {
  G <- crossprod(A, B)
  n <- ncol(G)
  vapply(seq_len(n), function(k) {
    abs(det(G[seq_len(k), seq_len(k), drop = FALSE]))
  }, numeric(1))
}

# Parse simple --key=value command-line arguments.
parse_cli_args <- function(args) {
  out <- list()
  for (a in args) {
    if (!grepl("^--", a)) next
    a <- sub("^--", "", a)
    if (grepl("=", a, fixed = TRUE)) {
      key <- sub("=.*$", "", a)
      value <- sub("^[^=]*=", "", a)
      out[[key]] <- value
    } else {
      out[[a]] <- "TRUE"
    }
  }
  out
}

apply_cli_overrides <- function(cfg, cli) {
  for (key in names(cli)) {
    value <- cli[[key]]
    cfg <- switch(
      key,
      input = { cfg$input_csv <- value; cfg },
      output = { cfg$output_nc <- value; cfg },
      obs_output = { cfg$obs_output <- value; cfg },
      basin = { cfg$basin <- value; cfg },
      agency = { cfg$agency <- tolower(value); cfg },
      season_start = { cfg$season_start <- as.integer(value); cfg },
      season_end = { cfg$season_end <- as.integer(value); cfg },
      use_pressure = { cfg$use_pressure <- as.logical(value); cfg },
      use_rmw = { cfg$use_rmw <- as.logical(value); cfg },
      time_resolution = { cfg$time_resolution <- as.integer(value); cfg },
      min_track_length = {
        cfg$min_track_length <- as.integer(value)
        cfg
      },
      nyears = { cfg$simulation$nyears <- as.integer(value); cfg },
      nboot = { cfg$ladle$nboot <- as.integer(value); cfg },
      p = { cfg$ladle$p <- value; cfg },
      fixed_rank = { cfg$simulation$fixed_rank <- as.integer(value); cfg },
      min_segment_length = {
        cfg$simulation$min_segment_length <- as.integer(value)
        cfg
      },
      impute_m = { cfg$impute$m <- as.integer(value); cfg },
      pressure_fill = {
        cfg$simulation$pressure_fill <- if (tolower(value) == "auto") {
          NULL
        } else {
          as.numeric(value)
        }
        cfg
      },
      rmw_fill = {
        cfg$simulation$rmw_fill <- if (tolower(value) == "last") {
          "last"
        } else {
          as.numeric(value)
        }
        cfg
      },
      rmw_transform = { cfg$simulation$rmw_transform <- tolower(value); cfg },
      rmw_min = { cfg$simulation$rmw_min <- as.numeric(value); cfg },
      rmw_max = {
        cfg$simulation$rmw_max <- switch(
          tolower(value),
          auto = "auto",
          null = NULL,
          as.numeric(value)
        )
        cfg
      },
      no_impute = { cfg$impute$enabled <- !as.logical(value); cfg },
      diagnostics = { cfg$output$diagnostics <- as.logical(value); cfg },
      plot_ladle = { cfg$output$plot_ladle <- as.logical(value); cfg },
      save_model = { cfg$output$save_model <- as.logical(value); cfg },
      seed = {
        cfg$ladle$seed <- as.integer(value)
        cfg$simulation$seed <- as.integer(value)
        cfg$impute$seed <- as.integer(value)
        cfg$occurrence$seed <- as.integer(value)
        cfg
      },
      verbose = { cfg$verbose <- as.logical(value); cfg },
      stop("Unknown command-line option: --", key)
    )
  }
  cfg
}
