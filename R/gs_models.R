# Genomic-selection models implemented with base R and the package GRM kernels.

.gs_validate_iterations <- function(iterations, name = "iterations") {
  if (!is.numeric(iterations) || length(iterations) != 1L ||
      is.na(iterations) || !is.finite(iterations) ||
      iterations != as.integer(iterations) || iterations < 1L) {
    stop(sprintf("`%s` must be one positive integer.", name), call. = FALSE)
  }
  as.integer(iterations)
}

.gs_validate_seed <- function(seed) {
  if (is.null(seed)) return(NULL)
  if (!is.numeric(seed) || length(seed) != 1L || is.na(seed) ||
      !is.finite(seed) || seed != as.integer(seed)) {
    stop("`seed` must be NULL or one finite integer.", call. = FALSE)
  }
  as.integer(seed)
}

.gs_validate_genotype <- function(geno, name = "geno") {
  if (exists(".validate_genotype", mode = "function")) {
    return(.validate_genotype(geno, name))
  }
  if (!is.matrix(geno) || !is.numeric(geno) || nrow(geno) == 0L ||
      ncol(geno) == 0L) {
    stop(sprintf("`%s` must be a non-empty numeric matrix.", name),
         call. = FALSE)
  }
  if (anyNA(geno) && any(is.nan(geno))) {
    stop(sprintf("`%s` contains invalid NaN values.", name), call. = FALSE)
  }
  observed <- geno[!is.na(geno)]
  if (any(!is.finite(observed)) || any(observed < 0 | observed > 2) ||
      any(abs(observed - round(observed)) > sqrt(.Machine$double.eps))) {
    stop(sprintf("`%s` must contain diploid dosages 0, 1, or 2.", name),
         call. = FALSE)
  }
  storage.mode(geno) <- "double"
  geno
}

.gs_validate_phenotype <- function(phenotype, n) {
  if (exists(".validate_phenotype", mode = "function")) {
    return(.validate_phenotype(phenotype, n, allow_na = TRUE))
  }
  if (!is.numeric(phenotype) || !is.null(dim(phenotype)) ||
      length(phenotype) != n || any(is.nan(phenotype)) ||
      any(is.infinite(phenotype))) {
    stop("`phenotype` must be a numeric vector with one value per sample.",
         call. = FALSE)
  }
  as.double(phenotype)
}

.gs_validate_marker_identity <- function(train_geno, test_geno) {
  if (ncol(train_geno) != ncol(test_geno)) {
    stop("Training and test matrices must contain the same markers.",
         call. = FALSE)
  }
  train_ids <- colnames(train_geno)
  test_ids <- colnames(test_geno)
  if (is.null(train_ids) && is.null(test_ids)) return(invisible(TRUE))
  valid_ids <- function(ids) {
    !is.null(ids) && !anyNA(ids) && all(nzchar(ids)) &&
      !anyDuplicated(ids)
  }
  if (!valid_ids(train_ids) || !valid_ids(test_ids) ||
      !identical(train_ids, test_ids)) {
    stop(paste0("Training and test marker IDs must be identical and unique, or ",
                "both matrices must be unnamed for positional matching."),
         call. = FALSE)
  }
  invisible(TRUE)
}

.gs_validate_test <- function(train_geno, test_geno) {
  if (is.null(test_geno)) return(NULL)
  test_geno <- .gs_validate_genotype(test_geno, "test_geno")
  .gs_validate_marker_identity(train_geno, test_geno)
  test_geno
}

.gs_validate_mcmc <- function(iterations, burn_in, thin) {
  iterations <- .gs_validate_iterations(iterations)
  if (!is.numeric(burn_in) || length(burn_in) != 1L || is.na(burn_in) ||
      !is.finite(burn_in) || burn_in != as.integer(burn_in) || burn_in < 0L) {
    stop("`burn_in` must be one non-negative integer.", call. = FALSE)
  }
  burn_in <- as.integer(burn_in)
  thin <- .gs_validate_iterations(thin, "thin")
  if (burn_in >= iterations) {
    stop("`burn_in` must be smaller than `iterations`.", call. = FALSE)
  }
  saved <- floor((iterations - burn_in) / thin)
  if (saved < 1L) {
    stop("The MCMC settings must retain at least one posterior draw.",
         call. = FALSE)
  }
  list(iterations = iterations, burn_in = burn_in, thin = thin,
       saved = as.integer(saved))
}

.gs_local_rng <- function(seed, expr) {
  seed <- .gs_validate_seed(seed)
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", envir = .GlobalEnv) else NULL
  if (!is.null(seed)) set.seed(seed)
  on.exit({
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  force(expr)
}

.gs_prepare_genotypes <- function(train_geno, test_geno = NULL) {
  called <- colSums(!is.na(train_geno))
  means <- rep(0, ncol(train_geno))
  has_data <- called > 0L
  if (any(has_data)) {
    means[has_data] <- colMeans(train_geno[, has_data, drop = FALSE],
                                na.rm = TRUE)
  }
  center <- function(geno) {
    result <- matrix(0, nrow(geno), ncol(geno), dimnames = dimnames(geno))
    for (j in seq_len(ncol(geno))) {
      observed <- !is.na(geno[, j])
      if (any(observed)) result[observed, j] <- geno[observed, j] - means[j]
    }
    result
  }
  x_train <- center(train_geno)
  variance <- colSums(x_train^2)
  used <- has_data & is.finite(variance) & variance > 1e-12
  list(
    x_train = x_train,
    x_test = if (is.null(test_geno)) NULL else center(test_geno),
    means = means,
    used = used,
    marker_ids = colnames(train_geno)
  )
}

.gs_center_with_means <- function(geno, means) {
  result <- matrix(0, nrow(geno), ncol(geno), dimnames = dimnames(geno))
  for (j in seq_len(ncol(geno))) {
    observed <- !is.na(geno[, j])
    if (any(observed)) result[observed, j] <- geno[observed, j] - means[j]
  }
  result
}

.gs_prediction <- function(x, effects, intercept) {
  values <- as.double(intercept + if (ncol(x) == 0L) 0 else x %*% effects)
  if (!is.null(rownames(x))) names(values) <- rownames(x)
  values
}

.gs_fit_data <- function(train_geno, phenotype, test_geno) {
  train_geno <- .gs_validate_genotype(train_geno, "train_geno")
  phenotype <- .gs_validate_phenotype(phenotype, nrow(train_geno))
  test_geno <- .gs_validate_test(train_geno, test_geno)
  observed <- which(!is.na(phenotype))
  if (length(observed) < 2L) {
    stop("At least two non-missing phenotypes are required.", call. = FALSE)
  }
  prepared <- .gs_prepare_genotypes(train_geno[observed, , drop = FALSE],
                                     test_geno)
  list(train_geno = train_geno, phenotype = phenotype, test_geno = test_geno,
       observed = observed, prepared = prepared,
       y = phenotype[observed], intercept = mean(phenotype[observed]))
}

.gs_model_result <- function(fit, effects, parameters, class_name,
                             relationship_matrix = NULL) {
  x_all <- .gs_center_with_means(fit$train_geno, fit$prepared$means)
  x_test <- if (is.null(fit$test_geno)) NULL else
    .gs_center_with_means(fit$test_geno, fit$prepared$means)
  effects_full <- as.double(effects)
  names(effects_full) <- fit$prepared$marker_ids
  fitted <- .gs_prediction(x_all, effects_full, parameters$intercept)
  predictions <- if (is.null(fit$test_geno)) NULL else
    .gs_prediction(x_test, effects_full, parameters$intercept)
  result <- c(
    list(
      fitted_values = fitted,
      predictions = predictions,
      marker_effects = effects_full,
      breeding_values = fitted - parameters$intercept,
      intercept = parameters$intercept,
      lambda = parameters$lambda,
      training_rows = fit$observed,
      marker_means = stats::setNames(fit$prepared$means, fit$prepared$marker_ids),
      marker_used = stats::setNames(fit$prepared$used, fit$prepared$marker_ids),
      parameters = parameters
    ),
    if (is.null(relationship_matrix)) list() else
      list(relationship_matrix = relationship_matrix)
  )
  structure(result, class = class_name)
}

.gs_predict_from_object <- function(object, newdata) {
  newdata <- .gs_validate_genotype(newdata, "newdata")
  train_ids <- names(object$marker_means)
  if (!is.null(train_ids)) {
    test_ids <- colnames(newdata)
    if (is.null(test_ids) || !identical(train_ids, test_ids)) {
      stop("`newdata` must have the same marker IDs and order as training data.",
           call. = FALSE)
    }
  } else if (ncol(newdata) != length(object$marker_means)) {
    stop("`newdata` must have the same number of markers as training data.",
         call. = FALSE)
  }
  means <- as.double(object$marker_means)
  x <- matrix(0, nrow(newdata), ncol(newdata), dimnames = dimnames(newdata))
  for (j in seq_len(ncol(newdata))) {
    observed <- !is.na(newdata[, j])
    if (any(observed)) x[observed, j] <- newdata[observed, j] - means[j]
  }
  .gs_prediction(x, object$marker_effects, object$intercept)
}

.gs_validate_lambda <- function(lambda) {
  if (!is.numeric(lambda) || length(lambda) != 1L || is.na(lambda) ||
      !is.finite(lambda) || lambda <= 0) {
    stop("`lambda` must be one positive finite number.", call. = FALSE)
  }
  as.double(lambda)
}

#' Fit a marker-effect RR-BLUP model.
#'
#' Missing phenotypes are omitted. Missing genotypes are mean-imputed using
#' training allele means. The fit uses a VanRaden GRM and the existing
#' cross-GRM kernel; `lambda` is a GRM-scale ridge penalty. All matrices are
#' dense and held in memory, so very large marker panels may require a
#' command-line genotype tool instead.
#'
#' @param train_geno Sample-by-marker diploid dosage matrix.
#' @param phenotype Numeric phenotype vector; `NA` values are omitted.
#' @param lambda Positive GRM-scale ridge penalty.
#' @param test_geno Optional test dosage matrix with matching marker IDs.
#' @return An object of class `rustgwas_rrblup`.
#' @export
rrblup_fit <- function(train_geno, phenotype, lambda = 1, test_geno = NULL) {
  lambda <- .gs_validate_lambda(lambda)
  fit <- .gs_fit_data(train_geno, phenotype, test_geno)
  observed_geno <- fit$train_geno[fit$observed, , drop = FALSE]
  K <- as.matrix(kinship_vanraden(observed_geno))
  n_fit <- nrow(K)
  alpha <- base::solve(K + diag(lambda, n_fit), fit$y - fit$intercept)
  prepared <- fit$prepared
  denominator <- 2 * sum((prepared$means[prepared$used] / 2) *
                           (1 - prepared$means[prepared$used] / 2))
  effects <- rep(0, ncol(fit$train_geno))
  if (is.finite(denominator) && denominator > 1e-12) {
    effects[prepared$used] <- drop(
      crossprod(prepared$x_train[, prepared$used, drop = FALSE], alpha) /
        denominator
    )
  }
  parameters <- list(
    intercept = fit$intercept,
    lambda = lambda,
    penalty_scale = "VanRaden GRM",
    n_observed = length(fit$observed)
  )
  result <- .gs_model_result(fit, effects, parameters,
                             "rustgwas_rrblup", K)
  result$alpha <- alpha
  if (inherits(result, "rustgwas_rrblup") && denominator > 1e-12) {
    train_cross <- .cross_relationship(observed_geno, fit$train_geno)
    result$breeding_values <- drop(train_cross %*% alpha)
    result$fitted_values <- result$intercept + result$breeding_values
    if (!is.null(rownames(fit$train_geno))) {
      names(result$breeding_values) <- rownames(fit$train_geno)
      names(result$fitted_values) <- rownames(fit$train_geno)
    }
    if (!is.null(fit$test_geno)) {
      test_cross <- .cross_relationship(observed_geno, fit$test_geno)
      result$predictions <- result$intercept + drop(test_cross %*% alpha)
      if (!is.null(rownames(fit$test_geno))) {
        names(result$predictions) <- rownames(fit$test_geno)
      }
    }
  }
  result
}

.gs_inverse_gamma <- function(shape, rate) {
  value <- 1 / stats::rgamma(1L, shape = shape, rate = rate)
  max(value, .Machine$double.xmin)
}

.gs_validate_draws <- function(fit) {
  p <- sum(fit$prepared$used)
  list(p = p, used = which(fit$prepared$used), x = fit$prepared$x_train[, fit$prepared$used,
                                                                        drop = FALSE],
       y = fit$y - fit$intercept)
}

.gs_bayes_ridge_sampler <- function(fit, settings, seed) {
  state <- .gs_validate_draws(fit)
  p <- state$p
  n <- length(state$y)
  beta <- numeric(p)
  residual <- state$y
  scale_y <- stats::var(state$y)
  if (!is.finite(scale_y) || scale_y <= 1e-12) scale_y <- 1
  sigma_e2 <- scale_y
  sigma_b2 <- scale_y / max(1, p)
  sum_beta <- numeric(p)
  sum_beta2 <- numeric(p)
  sum_e <- 0
  sum_b <- 0

  .gs_local_rng(seed, {
    for (iteration in seq_len(settings$iterations)) {
      if (p > 0L) {
        for (j in seq_len(p)) {
          xj <- state$x[, j]
          residual <- residual + xj * beta[j]
          precision <- sum(xj * xj) / sigma_e2 + 1 / sigma_b2
          variance <- 1 / max(precision, .Machine$double.xmin)
          mean_j <- variance * sum(xj * residual) / sigma_e2
          beta[j] <- stats::rnorm(1L, mean_j, sqrt(variance))
          residual <- residual - xj * beta[j]
        }
      }
      sigma_e2 <- .gs_inverse_gamma(0.001 + n / 2,
                                    0.001 + sum(residual^2) / 2)
      sigma_b2 <- .gs_inverse_gamma(0.001 + p / 2,
                                    0.001 + sum(beta^2) / 2)
      if (iteration > settings$burn_in &&
          (iteration - settings$burn_in) %% settings$thin == 0L) {
        sum_beta <- sum_beta + beta
        sum_beta2 <- sum_beta2 + beta^2
        sum_e <- sum_e + sigma_e2
        sum_b <- sum_b + sigma_b2
      }
    }
  })
  beta_mean <- if (p > 0L) sum_beta / settings$saved else numeric()
  beta_sd <- if (p > 0L) sqrt(pmax(sum_beta2 / settings$saved - beta_mean^2, 0)) else numeric()
  effects <- numeric(ncol(fit$train_geno))
  effects_sd <- numeric(ncol(fit$train_geno))
  effects[state$used] <- beta_mean
  effects_sd[state$used] <- beta_sd
  parameters <- list(
    intercept = fit$intercept,
    sigma_e2 = sum_e / settings$saved,
    sigma_b2 = sum_b / settings$saved,
    lambda = (sum_e / settings$saved) / max(sum_b / settings$saved, .Machine$double.xmin),
    iterations = settings$iterations,
    burn_in = settings$burn_in,
    thin = settings$thin,
    posterior_draws = settings$saved
  )
  list(effects = effects, effects_sd = effects_sd, parameters = parameters)
}

#' Fit a Bayesian ridge genomic-selection model.
#'
#' This uses a Gibbs sampler with normal marker effects and inverse-gamma
#' variance updates. Missing phenotypes are omitted and missing genotypes use
#' training mean imputation. The implementation is dense and in-memory; keep
#' the default iteration count modest for exploratory analyses.
#'
#' @param train_geno Sample-by-marker diploid dosage matrix.
#' @param phenotype Numeric phenotype vector; `NA` values are omitted.
#' @param iterations Total Gibbs iterations.
#' @param burn_in Number of initial iterations discarded.
#' @param thin Keep every `thin`-th post-burn-in draw.
#' @param seed Optional integer seed. A supplied seed is reproducible and does
#'   not alter the caller's global random-number state.
#' @param test_geno Optional test dosage matrix with matching marker IDs.
#' @return An object of class `rustgwas_bayes_ridge`.
#' @export
bayes_ridge_fit <- function(train_geno, phenotype, iterations = 2000,
                             burn_in = 500, thin = 5, seed = NULL,
                             test_geno = NULL) {
  settings <- .gs_validate_mcmc(iterations, burn_in, thin)
  seed <- .gs_validate_seed(seed)
  fit <- .gs_fit_data(train_geno, phenotype, test_geno)
  sampled <- .gs_bayes_ridge_sampler(fit, settings, seed)
  result <- .gs_model_result(fit, sampled$effects, sampled$parameters,
                             "rustgwas_bayes_ridge")
  result$marker_effect_sd <- stats::setNames(sampled$effects_sd,
                                              names(result$marker_effects))
  result
}

.gs_inverse_gaussian <- function(mean, shape) {
  if (!is.finite(mean) || mean <= 0 || !is.finite(shape) || shape <= 0) {
    return(NA_real_)
  }
  normal_sq <- stats::rnorm(1L)^2
  root <- sqrt(4 * mean * shape * normal_sq + mean^2 * normal_sq^2)
  candidate <- mean + mean^2 * normal_sq / (2 * shape) -
    mean * root / (2 * shape)
  candidate <- max(candidate, .Machine$double.xmin)
  if (stats::runif(1L) <= mean / (mean + candidate)) {
    candidate
  } else {
    max(mean^2 / candidate, .Machine$double.xmin)
  }
}

.gs_bayes_lasso_sampler <- function(fit, settings, seed) {
  state <- .gs_validate_draws(fit)
  p <- state$p
  n <- length(state$y)
  beta <- numeric(p)
  tau <- rep(1, p)
  lambda2 <- 1
  residual <- state$y
  scale_y <- stats::var(state$y)
  if (!is.finite(scale_y) || scale_y <= 1e-12) scale_y <- 1
  sigma_e2 <- scale_y
  sum_beta <- numeric(p)
  sum_beta2 <- numeric(p)
  sum_e <- 0
  sum_lambda <- 0

  .gs_local_rng(seed, {
    for (iteration in seq_len(settings$iterations)) {
      if (p > 0L) {
        for (j in seq_len(p)) {
          xj <- state$x[, j]
          residual <- residual + xj * beta[j]
          precision <- sum(xj * xj) / sigma_e2 + 1 / (sigma_e2 * tau[j])
          variance <- 1 / max(precision, .Machine$double.xmin)
          mean_j <- variance * sum(xj * residual) / sigma_e2
          beta[j] <- stats::rnorm(1L, mean_j, sqrt(variance))
          residual <- residual - xj * beta[j]
        }
        for (j in seq_len(p)) {
          if (abs(beta[j]) <= 1e-10) {
            # Zero-effect limit under the normal-exponential variance mixture.
            tau[j] <- stats::rgamma(1L, shape = 0.5, rate = lambda2 / 2)
          } else {
            inverse_tau <- .gs_inverse_gaussian(
              sqrt(lambda2 * sigma_e2 / max(beta[j]^2, .Machine$double.xmin)),
              lambda2
            )
            tau[j] <- if (is.finite(inverse_tau) && inverse_tau > 0) {
              1 / inverse_tau
            } else {
              1
            }
          }
          tau[j] <- max(tau[j], .Machine$double.xmin)
        }
        lambda2 <- stats::rgamma(1L, shape = 1 + p,
                                 rate = 1 + sum(tau) / 2)
        lambda2 <- max(lambda2, .Machine$double.xmin)
      }
      prior_quadratic <- if (p > 0L) sum(beta^2 / tau) else 0
      sigma_e2 <- .gs_inverse_gamma(
        0.001 + (n + p) / 2,
        0.001 + (sum(residual^2) + prior_quadratic) / 2
      )
      if (iteration > settings$burn_in &&
          (iteration - settings$burn_in) %% settings$thin == 0L) {
        sum_beta <- sum_beta + beta
        sum_beta2 <- sum_beta2 + beta^2
        sum_e <- sum_e + sigma_e2
        sum_lambda <- sum_lambda + sqrt(lambda2)
      }
    }
  })
  beta_mean <- if (p > 0L) sum_beta / settings$saved else numeric()
  beta_sd <- if (p > 0L) sqrt(pmax(sum_beta2 / settings$saved - beta_mean^2, 0)) else numeric()
  effects <- numeric(ncol(fit$train_geno))
  effects_sd <- numeric(ncol(fit$train_geno))
  effects[state$used] <- beta_mean
  effects_sd[state$used] <- beta_sd
  parameters <- list(
    intercept = fit$intercept,
    sigma_e2 = sum_e / settings$saved,
    lambda = sum_lambda / settings$saved,
    lambda_prior = "lambda^2 ~ Gamma(1 + p, 1 + sum(tau) / 2)",
    iterations = settings$iterations,
    burn_in = settings$burn_in,
    thin = settings$thin,
    posterior_draws = settings$saved
  )
  list(effects = effects, effects_sd = effects_sd, parameters = parameters)
}

#' Fit a Bayesian LASSO genomic-selection model.
#'
#' Marker effects use the normal-exponential mixture representation of the
#' Bayesian LASSO. The shrinkage parameter is sampled under a unit-rate gamma
#' hyperprior. Missing phenotypes are omitted and missing genotypes use
#' training mean imputation. This is a dense in-memory sampler intended for
#' paper-scale prototypes; large panels need more iterations, benchmarking,
#' and an external memory-efficient backend.
#'
#' @param train_geno Sample-by-marker diploid dosage matrix.
#' @param phenotype Numeric phenotype vector; `NA` values are omitted.
#' @param iterations Total Gibbs iterations.
#' @param burn_in Number of initial iterations discarded.
#' @param thin Keep every `thin`-th post-burn-in draw.
#' @param seed Optional integer seed. A supplied seed is reproducible and does
#'   not alter the caller's global random-number state.
#' @param test_geno Optional test dosage matrix with matching marker IDs.
#' @return An object of class `rustgwas_bayes_lasso`.
#' @export
bayes_lasso_fit <- function(train_geno, phenotype, iterations = 2000,
                             burn_in = 500, thin = 5, seed = NULL,
                             test_geno = NULL) {
  settings <- .gs_validate_mcmc(iterations, burn_in, thin)
  seed <- .gs_validate_seed(seed)
  fit <- .gs_fit_data(train_geno, phenotype, test_geno)
  sampled <- .gs_bayes_lasso_sampler(fit, settings, seed)
  result <- .gs_model_result(fit, sampled$effects, sampled$parameters,
                             "rustgwas_bayes_lasso")
  result$marker_effect_sd <- stats::setNames(sampled$effects_sd,
                                              names(result$marker_effects))
  result
}

#' @export
print.rustgwas_rrblup <- function(x, ...) {
  cat("<rustgwas_rrblup>\n")
  cat(sprintf("  training samples: %d\n", length(x$fitted_values)))
  cat(sprintf("  test predictions: %d\n", length(x$predictions)))
  cat(sprintf("  lambda: %g (%s)\n", x$lambda, x$parameters$penalty_scale))
  invisible(x)
}

#' @export
print.rustgwas_bayes_ridge <- function(x, ...) {
  cat("<rustgwas_bayes_ridge>\n")
  cat(sprintf("  training samples: %d\n", length(x$fitted_values)))
  cat(sprintf("  test predictions: %d\n", length(x$predictions)))
  cat(sprintf("  posterior draws: %d\n", x$parameters$posterior_draws))
  invisible(x)
}

#' @export
print.rustgwas_bayes_lasso <- function(x, ...) {
  cat("<rustgwas_bayes_lasso>\n")
  cat(sprintf("  training samples: %d\n", length(x$fitted_values)))
  cat(sprintf("  test predictions: %d\n", length(x$predictions)))
  cat(sprintf("  posterior draws: %d\n", x$parameters$posterior_draws))
  invisible(x)
}

#' Predict from a genomic-selection model.
#'
#' Generate predictions from a fitted RR-BLUP, Bayesian ridge, or Bayesian
#' LASSO model. When `newdata` is `NULL`, the fitted values for the training
#' samples are returned. Otherwise, `newdata` must be a numeric sample-by-marker
#' matrix containing diploid marker dosages.
#'
#' Marker columns must use the same marker IDs and order as the training
#' matrix. If the training matrix had marker IDs, `colnames(newdata)` must
#' match them exactly; if it did not, markers are matched positionally and the
#' number of columns must be unchanged. `NA` genotype values are replaced by
#' the corresponding training marker means before prediction.
#'
#' @param object A fitted genomic-selection model returned by `rrblup_fit`,
#'   `bayes_ridge_fit`, or `bayes_lasso_fit`.
#' @param newdata Optional numeric sample-by-marker dosage matrix for the
#'   samples to predict. Its marker IDs and column order must match the
#'   training data; `NA` values are mean-imputed from the training markers.
#' @param ... Unused; included for compatibility with `predict()`.
#' @return A numeric prediction vector. Its names are taken from the row names
#'   of `newdata` when present. With `newdata = NULL`, the vector contains the
#'   training fitted values and is named from the training row names when
#'   available.
#' @rdname predict-rustgwas
#' @export
predict.rustgwas_rrblup <- function(object, newdata = NULL, ...) {
  if (is.null(newdata)) return(object$fitted_values)
  .gs_predict_from_object(object, newdata)
}

#' @rdname predict-rustgwas
#' @export
predict.rustgwas_bayes_ridge <- function(object, newdata = NULL, ...) {
  if (is.null(newdata)) return(object$fitted_values)
  .gs_predict_from_object(object, newdata)
}

#' @rdname predict-rustgwas
#' @export
predict.rustgwas_bayes_lasso <- function(object, newdata = NULL, ...) {
  if (is.null(newdata)) return(object$fitted_values)
  .gs_predict_from_object(object, newdata)
}
