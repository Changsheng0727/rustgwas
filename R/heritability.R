# REML variance-component estimation for a single quantitative phenotype.

.heritability_validate_phenotype <- function(phenotype) {
  if (!is.numeric(phenotype) || !is.null(dim(phenotype)) ||
      length(phenotype) == 0L || any(is.nan(phenotype)) ||
      any(is.infinite(phenotype))) {
    stop("`phenotype` must be a non-empty numeric vector with finite values or NA.",
         call. = FALSE)
  }
  as.double(phenotype)
}

.heritability_validate_geno <- function(geno) {
  if (exists(".validate_genotype", mode = "function")) {
    return(.validate_genotype(geno, "geno"))
  }
  if (!is.matrix(geno) || !is.numeric(geno) || nrow(geno) == 0L ||
      ncol(geno) == 0L) {
    stop("`geno` must be a non-empty numeric sample-by-marker matrix.",
         call. = FALSE)
  }
  observed <- geno[!is.na(geno)]
  if (any(is.nan(observed)) || any(is.infinite(observed)) ||
      any(observed < 0 | observed > 2) ||
      any(abs(observed - round(observed)) > sqrt(.Machine$double.eps))) {
    stop("`geno` must contain diploid dosages 0, 1, or 2, or NA.",
         call. = FALSE)
  }
  storage.mode(geno) <- "double"
  geno
}

.heritability_valid_ids <- function(ids, n) {
  !is.null(ids) && length(ids) == n && !anyNA(ids) &&
    all(nzchar(ids)) && !anyDuplicated(ids)
}

.heritability_reorder_square <- function(K, ids) {
  rn <- rownames(K)
  cn <- colnames(K)
  if (is.null(rn) || is.null(cn)) return(K)
  if (!identical(rn, cn)) {
    stop("`K` must have identical row and column sample IDs.", call. = FALSE)
  }
  if (is.null(ids)) return(K)
  if (!.heritability_valid_ids(ids, length(ids))) return(K)
  if (!.heritability_valid_ids(rn, nrow(K))) return(K)
  if (identical(rn, ids)) return(K)
  if (!setequal(rn, ids)) {
    stop("Sample IDs in `K` and `phenotype` do not match.", call. = FALSE)
  }
  K[ids, ids, drop = FALSE]
}

.heritability_covariates <- function(covariates, n, phenotype_ids = NULL) {
  if (is.null(covariates)) {
    X <- matrix(1, nrow = n, ncol = 1L,
                dimnames = list(NULL, "(Intercept)"))
    return(list(matrix = X, names = colnames(X)))
  }
  covariate_ids <- rownames(covariates)
  if (is.numeric(covariates) && is.null(dim(covariates))) {
    covariates <- matrix(covariates, ncol = 1L)
  }
  if (!(is.matrix(covariates) || is.data.frame(covariates)) ||
      nrow(covariates) != n || ncol(covariates) == 0L) {
    stop("`covariates` must have one or more numeric columns and one row per sample.",
         call. = FALSE)
  }
  if (is.null(covariate_ids)) covariate_ids <- rownames(as.matrix(covariates))
  if (!is.null(phenotype_ids) &&
      .heritability_valid_ids(phenotype_ids, n) &&
      .heritability_valid_ids(covariate_ids, n)) {
    if (!identical(covariate_ids, phenotype_ids)) {
      if (!setequal(covariate_ids, phenotype_ids)) {
        stop("Sample IDs in `covariates` and `phenotype` do not match.",
             call. = FALSE)
      }
      covariates <- covariates[phenotype_ids, , drop = FALSE]
    }
  }
  covariates <- as.matrix(covariates)
  if (!is.numeric(covariates) || any(is.nan(covariates)) ||
      any(is.infinite(covariates))) {
    stop("`covariates` must contain finite numeric values or NA.",
         call. = FALSE)
  }
  if (is.null(colnames(covariates))) {
    colnames(covariates) <- paste0("covariate_", seq_len(ncol(covariates)))
  }
  storage.mode(covariates) <- "double"
  X <- cbind(`(Intercept)` = 1, covariates)
  list(matrix = X, names = colnames(X))
}

.heritability_independent_columns <- function(X, tol = 1e-10) {
  if (ncol(X) == 1L) {
    return(list(matrix = X, keep = TRUE, rank = 1L))
  }
  keep <- TRUE
  current_rank <- 1L
  for (j in 2:ncol(X)) {
    candidate <- X[, c(which(keep), j), drop = FALSE]
    candidate_rank <- base::qr(candidate, tol = tol, LAPACK = FALSE)$rank
    if (candidate_rank > current_rank) {
      keep[j] <- TRUE
      current_rank <- candidate_rank
    } else {
      keep[j] <- FALSE
    }
  }
  list(matrix = X[, keep, drop = FALSE], keep = keep, rank = current_rank)
}

.heritability_profile_value <- function(h2, y, X, eigenvalues, eigenvectors,
                                        residual_df, covariance_floor,
                                        qr_tol) {
  if (!is.finite(h2) || h2 < 0 || h2 > 1) return(NULL)
  covariance_eigenvalues <- (1 - h2) + h2 * eigenvalues
  scale_value <- max(1, covariance_eigenvalues)
  if (any(!is.finite(covariance_eigenvalues)) ||
      any(covariance_eigenvalues <= covariance_floor * scale_value)) {
    return(NULL)
  }

  y_rotated <- drop(base::crossprod(eigenvectors, y))
  X_rotated <- base::crossprod(eigenvectors, X)
  root <- sqrt(covariance_eigenvalues)
  y_weighted <- y_rotated / root
  X_weighted <- X_rotated / root
  fit <- base::qr(X_weighted, tol = qr_tol, LAPACK = FALSE)
  if (fit$rank != ncol(X_weighted)) return(NULL)
  residual <- base::qr.resid(fit, y_weighted)
  rss <- sum(residual * residual)
  if (!is.finite(rss) || rss <= 0 || residual_df <= 0) return(NULL)
  diagonal <- diag(base::qr.R(fit))
  if (any(!is.finite(diagonal)) || any(diagonal == 0)) return(NULL)

  sigma_total2 <- rss / residual_df
  log_det_h <- sum(log(covariance_eigenvalues))
  log_det_x <- 2 * sum(log(abs(diagonal)))
  log_likelihood <- -0.5 * (
    residual_df * (log(2 * pi) + 1 + log(sigma_total2)) +
      log_det_h + log_det_x
  )
  if (!is.finite(log_likelihood)) return(NULL)

  beta <- base::qr.coef(fit, y_weighted)
  list(
    h2 = h2,
    sigma_total2 = sigma_total2,
    sigma_g2 = h2 * sigma_total2,
    sigma_e2 = (1 - h2) * sigma_total2,
    rss = rss,
    logLik = log_likelihood,
    beta = as.double(beta)
  )
}

.heritability_ci_endpoint <- function(profile, h2_hat, cutoff, direction,
                                      grid_size = 401L) {
  if (direction == "lower") {
    grid <- seq(0, h2_hat, length.out = grid_size)
  } else {
    grid <- seq(h2_hat, 1, length.out = grid_size)
  }
  values <- vapply(grid, function(value) {
    fit <- profile(value)
    if (is.null(fit) || !is.finite(fit$logLik)) return(NA_real_)
    fit$logLik - cutoff
  }, numeric(1L))

  if (direction == "lower") {
    if (is.finite(values[[1L]]) && values[[1L]] >= 0) return(0)
    candidates <- which(
      is.finite(values[-length(values)]) &
        is.finite(values[-1L]) &
        values[-length(values)] <= 0 & values[-1L] >= 0
    )
    if (length(candidates) == 0L) return(NA_real_)
    index <- candidates[[length(candidates)]]
  } else {
    if (is.finite(values[[length(values)]]) &&
        values[[length(values)]] >= 0) return(1)
    candidates <- which(
      is.finite(values[-length(values)]) &
        is.finite(values[-1L]) &
        values[-length(values)] >= 0 & values[-1L] <= 0
    )
    if (length(candidates) == 0L) return(NA_real_)
    index <- candidates[[1L]]
  }

  root <- tryCatch(
    stats::uniroot(
      function(value) {
        fit <- profile(value)
        if (is.null(fit) || !is.finite(fit$logLik)) {
          return(-1e100)
        }
        fit$logLik - cutoff
      },
      interval = c(grid[[index]], grid[[index + 1L]]),
      tol = 1e-8
    )$root,
    error = function(e) NA_real_
  )
  as.double(root)
}

#' Estimate quantitative-trait heritability by profile REML.
#'
#' The fitted model is `y = X beta + g + e`, where `g` has covariance
#' `sigma_g2 * K` and `e` has covariance `sigma_e2 * I`. A one-dimensional
#' REML profile over `h2 = sigma_g2 / (sigma_g2 + sigma_e2)` is evaluated
#' using the eigen-decomposition of `K`. At each value of `h2`, the total
#' variance is profiled analytically and the fixed effects are fitted by
#' weighted least squares. This is a dense, in-memory implementation intended
#' for moderate sample sizes and quantitative traits.
#'
#' `K` must be on the relationship scale intended for interpretation. The
#' default `kinship_vanraden(geno)` is usually close to the conventional
#' genomic relationship scale, but a user-supplied matrix is not silently
#' rescaled. Thus the reported `h2` is scale-dependent when `K` is not
#' appropriately normalized. `K` is symmetrized only when its asymmetry is
#' numerical; clearly indefinite matrices are rejected, while tiny negative
#' eigenvalues caused by roundoff are clipped to zero. A singular positive
#' semidefinite `K` is accepted, but an exact `h2 = 1` covariance is not
#' evaluated when it would be singular.
#'
#' Missing phenotype and covariate rows are removed before fitting. The row
#' order of `phenotype`, `geno`, `K`, and `covariates` must agree; when valid,
#' unique sample IDs are present on both objects, a square `K` or covariate
#' matrix is reordered to the phenotype IDs. Fixed-effect columns that are
#' linearly dependent on the intercept or on earlier covariates are dropped
#' and reported in the result.
#'
#' The returned `logLik` is the profiled restricted log-likelihood and `AIC`
#' is a descriptive REML AIC using `rank(X) + 2` parameters. REML AIC values
#' should not be compared across different fixed-effect designs. The
#' confidence interval is an approximate profile-likelihood interval for
#' `h2`, using a standard chi-square(1) cutoff. At or near a variance-component
#' boundary, that cutoff does not account for the boundary mixture distribution
#' and the interval does not guarantee nominal coverage. `sigma_g2` and
#' `sigma_e2` standard errors are returned as `NA` because their joint
#' uncertainty is not estimated by a plug-in formula. The curvature-based
#' `h2` standard error is also returned as `NA` at a boundary or when the
#' profile is too flat or unstable.
#'
#' @param phenotype Numeric quantitative-trait vector. `NA` values are
#'   omitted; `NaN` and infinite values are rejected.
#' @param geno Optional numeric sample-by-marker dosage matrix. It is required
#'   when `K` is `NULL` and is passed to `kinship_vanraden()`.
#' @param K Optional numeric square genomic relationship matrix. If supplied,
#'   it must have one row and column per phenotype value.
#' @param covariates Optional numeric vector, matrix, or data frame with one
#'   row per phenotype value. An intercept is always included.
#' @param ci_level Confidence level for the approximate profile-likelihood
#'   interval. Must be strictly between 0 and 1.
#' @param grid_size Number of equally spaced profile points used to locate
#'   candidate optima and confidence-limit brackets. Larger values are slower
#'   but can be useful for an irregular profile.
#' @param tol Positive finite optimization tolerance for the one-dimensional
#'   profile search.
#' @return An object of class `rustgwas_heritability`, containing `sigma_g2`,
#'   `sigma_e2`, `h2`, `logLik`, `AIC`, fixed-effect estimates, approximate
#'   `standard_errors`, an approximate `confidence_interval` for `h2`, and
#'   `confidence_interval_method`. `converged` is `TRUE` only when at least one
#'   local optimization succeeds and the selected profile agrees with a
#'   successful optimized candidate or selected boundary profile. The result
#'   also contains the profile table, boundary information, and diagnostic
#'   details about `K` and the retained samples.
#' @export
heritability_reml <- function(phenotype, geno = NULL, K = NULL,
                              covariates = NULL, ci_level = 0.95,
                              grid_size = 201L, tol = 1e-8) {
  phenotype <- .heritability_validate_phenotype(phenotype)
  n_total <- length(phenotype)
  phenotype_ids <- names(phenotype)

  if (!is.numeric(ci_level) || length(ci_level) != 1L ||
      is.na(ci_level) || !is.finite(ci_level) || ci_level <= 0 ||
      ci_level >= 1) {
    stop("`ci_level` must be one finite number strictly between 0 and 1.",
         call. = FALSE)
  }
  if (!is.numeric(grid_size) || length(grid_size) != 1L ||
      is.na(grid_size) || !is.finite(grid_size) ||
      grid_size != as.integer(grid_size) || grid_size < 21L) {
    stop("`grid_size` must be an integer of at least 21.", call. = FALSE)
  }
  if (!is.numeric(tol) || length(tol) != 1L || is.na(tol) ||
      !is.finite(tol) || tol <= 0) {
    stop("`tol` must be one positive finite number.", call. = FALSE)
  }
  grid_size <- as.integer(grid_size)
  tol <- as.double(tol)

  if (is.null(K)) {
    if (is.null(geno)) {
      stop("Supply `K` or supply `geno` so K can be computed.", call. = FALSE)
    }
    geno <- .heritability_validate_geno(geno)
    if (nrow(geno) != n_total) {
      stop("`geno` must have one row per phenotype value.", call. = FALSE)
    }
    geno_ids <- rownames(geno)
    if (.heritability_valid_ids(phenotype_ids, n_total) &&
        .heritability_valid_ids(geno_ids, n_total) &&
        !identical(phenotype_ids, geno_ids)) {
      if (!setequal(phenotype_ids, geno_ids)) {
        stop("Sample IDs in `geno` and `phenotype` do not match.",
             call. = FALSE)
      }
      geno <- geno[phenotype_ids, , drop = FALSE]
    }
    if (!exists("kinship_vanraden", mode = "function")) {
      stop("`kinship_vanraden()` is required to compute the default K.",
           call. = FALSE)
    }
    K <- kinship_vanraden(geno)
  } else {
    if (!is.matrix(K) || !is.numeric(K) || nrow(K) != n_total ||
        ncol(K) != n_total) {
      stop("`K` must be a numeric square matrix with one row per phenotype value.",
           call. = FALSE)
    }
    K <- .heritability_reorder_square(K, phenotype_ids)
  }
  if (any(is.nan(K)) || any(is.infinite(K)) || anyNA(K)) {
    stop("`K` must contain only finite, non-missing values.", call. = FALSE)
  }
  storage.mode(K) <- "double"

  covariate_info <- .heritability_covariates(
    covariates, n_total, phenotype_ids = phenotype_ids
  )
  covariate_matrix <- covariate_info$matrix
  complete <- !is.na(phenotype) &
    rowSums(is.na(covariate_matrix)) == 0L
  if (sum(complete) == 0L) {
    stop("No complete phenotype and covariate rows are available.",
         call. = FALSE)
  }
  y <- phenotype[complete]
  X <- covariate_matrix[complete, , drop = FALSE]
  K <- K[complete, complete, drop = FALSE]
  n <- length(y)

  independent <- .heritability_independent_columns(X)
  X <- independent$matrix
  kept_names <- colnames(X)
  dropped_names <- covariate_info$names[!independent$keep]
  rank_x <- independent$rank
  residual_df <- n - rank_x
  if (residual_df < 2L) {
    stop("At least two residual degrees of freedom are required for REML.",
         call. = FALSE)
  }

  asymmetry <- max(abs(K - base::t(K)))
  k_scale <- max(1, max(abs(K)))
  symmetry_tolerance <- 1e-8 * k_scale
  if (!is.finite(asymmetry) || asymmetry > symmetry_tolerance) {
    stop("`K` must be symmetric up to numerical tolerance.", call. = FALSE)
  }
  K <- (K + base::t(K)) / 2
  decomposition <- base::eigen(K, symmetric = TRUE)
  original_eigenvalues <- decomposition$values
  eigen_tolerance <- 1e-8 * k_scale
  if (min(original_eigenvalues) < -eigen_tolerance) {
    stop(paste0("`K` is materially indefinite (minimum eigenvalue = ",
                format(min(original_eigenvalues), digits = 6), ")."),
         call. = FALSE)
  }
  eigenvalues <- pmax(original_eigenvalues, 0)
  clipped <- sum(original_eigenvalues < 0)
  if (max(eigenvalues) <= eigen_tolerance) {
    stop("`K` has no positive genetic relationship variance.", call. = FALSE)
  }
  if (max(eigenvalues) - min(eigenvalues) <=
      eigen_tolerance * max(1, max(eigenvalues))) {
    stop("Variance components are not identifiable because K is proportional to the identity.",
         call. = FALSE)
  }

  baseline_fit <- stats::lm.fit(X, y)
  baseline_residual <- baseline_fit$residuals
  baseline_rss <- sum(baseline_residual * baseline_residual)
  y_scale <- max(1, sum((y - mean(y))^2))
  if (!is.finite(baseline_rss) || baseline_rss <=
      .Machine$double.eps * y_scale) {
    stop("No residual phenotype variation remains after fixed effects.",
         call. = FALSE)
  }

  covariance_floor <- 1e-12
  qr_tol <- max(1e-10, min(1e-5, sqrt(tol)))
  profile <- function(value) {
    .heritability_profile_value(
      value, y, X, eigenvalues, decomposition$vectors, residual_df,
      covariance_floor, qr_tol
    )
  }

  grid <- seq(0, 1, length.out = grid_size)
  grid_fits <- lapply(grid, profile)
  grid_log_likelihood <- vapply(grid_fits, function(fit) {
    if (is.null(fit)) -Inf else fit$logLik
  }, numeric(1L))
  if (!any(is.finite(grid_log_likelihood))) {
    stop("REML profile likelihood could not be evaluated on [0, 1].",
         call. = FALSE)
  }

  candidate_values <- grid[is.finite(grid_log_likelihood)]
  optimized_values <- numeric()
  local_maxima <- which(is.finite(grid_log_likelihood))
  local_maxima <- local_maxima[
    vapply(local_maxima, function(i) {
      left <- if (i == 1L) -Inf else grid_log_likelihood[i - 1L]
      right <- if (i == length(grid)) -Inf else grid_log_likelihood[i + 1L]
      grid_log_likelihood[i] >= left && grid_log_likelihood[i] >= right
    }, logical(1L))
  ]
  if (length(local_maxima) > 0L) {
    local_maxima <- utils::head(
      local_maxima[order(grid_log_likelihood[local_maxima], decreasing = TRUE)],
      8L
    )
    for (index in local_maxima) {
      lower <- grid[max(1L, index - 1L)]
      upper <- grid[min(length(grid), index + 1L)]
      if (upper > lower) {
        optimized <- tryCatch(
          stats::optimize(
            function(value) {
              fit <- profile(value)
              if (is.null(fit) || !is.finite(fit$logLik)) return(1e100)
              -fit$logLik
            },
            interval = c(lower, upper), tol = tol
          ),
          error = function(e) NULL
        )
        if (!is.null(optimized) && is.finite(optimized$minimum)) {
          candidate_values <- c(candidate_values, optimized$minimum)
          optimized_values <- c(optimized_values, optimized$minimum)
        }
      }
    }
  }
  candidate_fits <- lapply(candidate_values, profile)
  candidate_log_likelihood <- vapply(candidate_fits, function(fit) {
    if (is.null(fit)) -Inf else fit$logLik
  }, numeric(1L))
  best_index <- which.max(candidate_log_likelihood)
  best <- candidate_fits[[best_index]]
  if (is.null(best) || !is.finite(best$logLik)) {
    stop("REML profile optimization failed to produce a finite estimate.",
         call. = FALSE)
  }

  optimized_fits <- lapply(optimized_values, profile)
  optimized_fits <- Filter(function(fit) {
    !is.null(fit) && is.finite(fit$logLik)
  }, optimized_fits)

  boundary_tolerance <- max(1e-6, 10 * tol)
  fit_at_zero <- profile(0)
  fit_at_one <- profile(1)
  best_scale <- max(1, abs(best$logLik))
  boundary_profile_selected <- FALSE
  if (!is.null(fit_at_zero) && is.finite(fit_at_zero$logLik) &&
      fit_at_zero$logLik >= best$logLik - 1e-8 * best_scale) {
    best <- fit_at_zero
    boundary_profile_selected <- TRUE
  } else if (!is.null(fit_at_one) && is.finite(fit_at_one$logLik) &&
             fit_at_one$logLik >= best$logLik - 1e-8 * best_scale) {
    best <- fit_at_one
    boundary_profile_selected <- TRUE
  }
  boundary <- "none"
  if (best$h2 <= boundary_tolerance) {
    boundary <- if (best$h2 == 0) "lower" else "near_lower"
  } else if (best$h2 >= 1 - boundary_tolerance) {
    boundary <- if (best$h2 == 1) "upper" else "near_upper"
  }

  profile_agreement_tolerance <- max(1e-8, 10 * tol)
  log_likelihood_tolerance <- 1e-8 * max(1, abs(best$logLik))
  matches_optimized_candidate <- any(vapply(optimized_fits, function(fit) {
    abs(fit$h2 - best$h2) <= profile_agreement_tolerance ||
      abs(fit$logLik - best$logLik) <= log_likelihood_tolerance
  }, logical(1L)))
  converged <- length(optimized_fits) > 0L &&
    (matches_optimized_candidate || boundary_profile_selected)

  profile_cutoff <- best$logLik -
    0.5 * stats::qchisq(ci_level, df = 1)
  lower_ci <- .heritability_ci_endpoint(
    profile, best$h2, profile_cutoff, "lower", grid_size = max(201L, grid_size)
  )
  upper_ci <- .heritability_ci_endpoint(
    profile, best$h2, profile_cutoff, "upper", grid_size = max(201L, grid_size)
  )
  h2_ci <- c(lower = lower_ci, upper = upper_ci)

  h2_se <- NA_real_
  if (boundary == "none" && best$h2 > 0 && best$h2 < 1) {
    step <- min(1e-3, best$h2 / 2, (1 - best$h2) / 2)
    left <- profile(best$h2 - step)
    right <- profile(best$h2 + step)
    if (!is.null(left) && !is.null(right) &&
        is.finite(left$logLik) && is.finite(right$logLik)) {
      curvature <- (right$logLik - 2 * best$logLik + left$logLik) /
        (step * step)
      if (is.finite(curvature) && curvature < -sqrt(.Machine$double.eps)) {
        h2_se <- sqrt(-1 / curvature)
      }
    }
  }

  profile_table <- data.frame(
    h2 = grid,
    sigma_g2 = vapply(grid_fits, function(fit) {
      if (is.null(fit)) NA_real_ else fit$sigma_g2
    }, numeric(1L)),
    sigma_e2 = vapply(grid_fits, function(fit) {
      if (is.null(fit)) NA_real_ else fit$sigma_e2
    }, numeric(1L)),
    logLik = grid_log_likelihood,
    check.names = FALSE
  )
  profile_table$logLik[!is.finite(profile_table$logLik)] <- NA_real_

  confidence_interval_method <-
    "Approximate profile likelihood using a chi-square(1) cutoff"
  limitations <- c(
    "Dense in-memory REML; computational cost grows cubically with sample count.",
    "The h2 interval is an approximate profile-likelihood interval using a chi-square(1) cutoff; component SEs are NA.",
    "REML AIC is descriptive and should not compare different fixed-effect designs.",
    "Heritability interpretation depends on the scale and normalization of K."
  )
  if (clipped > 0L) {
    limitations <- c(limitations,
      "Tiny negative K eigenvalues were clipped to zero as numerical roundoff.")
  }
  if (boundary != "none") {
    limitations <- c(limitations,
      "The estimate is at or near a variance-component boundary; h2 curvature SE is NA and the chi-square(1) profile interval does not guarantee nominal coverage under the boundary mixture distribution.")
  }
  if (!converged) {
    limitations <- c(limitations,
      "No successful local optimization candidate supported the selected profile; the estimate may rely only on finite grid points and converged is FALSE.")
  }
  if (anyNA(h2_ci)) {
    limitations <- c(limitations,
      "One or both profile confidence limits could not be bracketed reliably and are NA.")
  }

  aic <- -2 * best$logLik + 2 * (rank_x + 2L)
  beta <- best$beta
  names(beta) <- kept_names
  estimates <- c(sigma_g2 = best$sigma_g2, sigma_e2 = best$sigma_e2,
                 h2 = best$h2)
  standard_errors <- c(sigma_g2 = NA_real_, sigma_e2 = NA_real_, h2 = h2_se)

  structure(
    list(
      method = "profile REML",
      estimates = estimates,
      sigma_g2 = unname(best$sigma_g2),
      sigma_e2 = unname(best$sigma_e2),
      h2 = unname(best$h2),
      standard_errors = standard_errors,
      confidence_interval = h2_ci,
      h2_ci = h2_ci,
      ci_level = as.double(ci_level),
      confidence_interval_method = confidence_interval_method,
      logLik = unname(best$logLik),
      logLik_REML = unname(best$logLik),
      AIC = unname(aic),
      fixed_effects = beta,
      residual_sum_of_squares = unname(best$rss),
      total_variance = unname(best$sigma_total2),
      n = as.integer(n),
      n_complete = as.integer(n),
      rank = as.integer(rank_x),
      residual_df = as.integer(residual_df),
      retained_samples = which(complete),
      dropped_fixed_effects = dropped_names,
      boundary = boundary,
      converged = converged,
      profile = profile_table,
      K_diagnostics = list(
        min_eigenvalue = unname(min(original_eigenvalues)),
        max_eigenvalue = unname(max(original_eigenvalues)),
        clipped_negative_eigenvalues = as.integer(clipped),
        mean_diagonal = mean(diag(K)),
        symmetry_error = unname(asymmetry),
        symmetry_tolerance = unname(symmetry_tolerance)
      ),
      limitations = limitations,
      call = match.call()
    ),
    class = "rustgwas_heritability"
  )
}
