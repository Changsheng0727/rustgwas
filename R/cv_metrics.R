#' Evaluate genomic predictions with common prediction metrics.
#'
#' Missing pairs are omitted from all metrics. `bias` is defined as
#' `predicted - observed`, and `slope` is the slope from `predicted ~ observed`.
#'
#' @param observed Numeric observed values.
#' @param predicted Numeric predicted values with the same length as
#'   `observed`.
#' @return A named list containing `n`, `correlation`, `rmse`, `mae`, `bias`,
#'   `r_squared`, and `slope`.
#' @export
prediction_metrics <- function(observed, predicted) {
  if (!is.numeric(observed) || !is.numeric(predicted) ||
      !is.null(dim(observed)) || !is.null(dim(predicted)) ||
      length(observed) != length(predicted)) {
    stop("`observed` and `predicted` must be numeric vectors of equal length.",
         call. = FALSE)
  }
  if (any(is.nan(observed)) || any(is.nan(predicted)) ||
      any(is.infinite(observed)) || any(is.infinite(predicted))) {
    stop("`observed` and `predicted` may contain finite values or NA only.",
         call. = FALSE)
  }

  complete <- !is.na(observed) & !is.na(predicted)
  y <- as.double(observed[complete])
  y_hat <- as.double(predicted[complete])
  n <- length(y)
  result <- list(
    n = as.integer(n),
    correlation = NA_real_,
    rmse = NA_real_,
    mae = NA_real_,
    bias = NA_real_,
    r_squared = NA_real_,
    slope = NA_real_
  )
  if (n == 0L) {
    return(result)
  }

  error <- y_hat - y
  result$rmse <- sqrt(mean(error^2))
  result$mae <- mean(abs(error))
  result$bias <- mean(error)
  if (n >= 2L && stats::sd(y) > 0 && stats::sd(y_hat) > 0) {
    result$correlation <- stats::cor(y, y_hat)
    result$r_squared <- result$correlation^2
  }
  if (n >= 2L && stats::var(y) > 0) {
    result$slope <- sum((y - mean(y)) * (y_hat - mean(y_hat))) /
      sum((y - mean(y))^2)
  }
  result
}

.cv_validate_scalar <- function(x, name, integer = FALSE, lower = -Inf) {
  valid <- is.numeric(x) && length(x) == 1L && !is.na(x) && is.finite(x) &&
    x >= lower
  if (integer) {
    valid <- valid && abs(x - round(x)) <= sqrt(.Machine$double.eps)
  }
  if (!valid) {
    kind <- if (integer) "one finite integer" else "one finite number"
    stop(sprintf("`%s` must be %s >= %g.", name, kind, lower),
         call. = FALSE)
  }
  if (integer) as.integer(x) else as.double(x)
}

.cv_impute_center <- function(geno, means = NULL) {
  if (is.null(means)) {
    means <- vapply(seq_len(ncol(geno)), function(j) {
      values <- geno[, j]
      if (all(is.na(values))) 0 else mean(values, na.rm = TRUE)
    }, numeric(1L))
  }
  result <- geno
  for (j in seq_len(ncol(result))) {
    missing <- is.na(result[, j])
    if (any(missing)) result[missing, j] <- means[j]
  }
  sweep(result, 2L, means, "-")
}

.cv_ridge_fit <- function(train_geno, phenotype, test_geno, lambda) {
  means <- vapply(seq_len(ncol(train_geno)), function(j) {
    values <- train_geno[, j]
    if (all(is.na(values))) 0 else mean(values, na.rm = TRUE)
  }, numeric(1L))
  x <- .cv_impute_center(train_geno, means)
  x_test <- .cv_impute_center(test_geno, means)
  intercept <- mean(phenotype)
  centered_y <- phenotype - intercept
  system <- tcrossprod(x) + diag(lambda, nrow(x))
  alpha <- tryCatch(
    base::solve(system, centered_y),
    error = function(e) base::qr.solve(system, centered_y)
  )
  list(
    predictions = intercept + drop(x_test %*% crossprod(x, alpha)),
    intercept = intercept,
    coefficients = drop(crossprod(x, alpha)),
    means = means
  )
}

.cv_fit_gblup <- function(train_geno, phenotype, test_geno, lambda, ...) {
  fit <- gblup(train_geno, phenotype, test_geno = test_geno, lambda = lambda)
  list(predictions = as.double(fit$predictions), model = fit)
}

.cv_fit_rrblup <- function(train_geno, phenotype, test_geno, lambda, ...) {
  fit <- rrblup_fit(train_geno, phenotype, lambda = lambda,
                    test_geno = test_geno)
  list(predictions = as.double(fit$predictions), model = fit)
}

.cv_fit_bayes_ridge <- function(train_geno, phenotype, test_geno, lambda,
                                iterations, burn_in, thin, seed, ...) {
  fit <- bayes_ridge_fit(
    train_geno, phenotype, iterations = iterations, burn_in = burn_in,
    thin = thin, seed = seed, test_geno = test_geno
  )
  list(predictions = as.double(fit$predictions), model = fit)
}

.cv_soft_threshold <- function(value, threshold) {
  sign(value) * max(abs(value) - threshold, 0)
}

.cv_fit_bayes_lasso <- function(train_geno, phenotype, test_geno, lambda,
                                iterations, burn_in, thin, seed, ...) {
  fit <- bayes_lasso_fit(
    train_geno, phenotype, iterations = iterations, burn_in = burn_in,
    thin = thin, seed = seed, test_geno = test_geno
  )
  list(predictions = as.double(fit$predictions), model = fit)
}

.cv_fit_method <- function(method, train_geno, phenotype, test_geno, lambda,
                           iterations, burn_in, thin, seed) {
  fitters <- list(
    gblup = .cv_fit_gblup,
    rrblup = .cv_fit_rrblup,
    bayes_ridge = .cv_fit_bayes_ridge,
    bayes_lasso = .cv_fit_bayes_lasso
  )
  fitters[[method]](
    train_geno = train_geno,
    phenotype = phenotype,
    test_geno = test_geno,
    lambda = lambda,
    iterations = iterations,
    burn_in = burn_in,
    thin = thin,
    seed = seed
  )
}

.cv_fold_seed <- function(seed, repeat_id, fold_id) {
  modulus <- 2147483647
  as.integer((as.double(seed) + 104729 * repeat_id + 1009 * fold_id) %% modulus)
}

.cv_summary <- function(fold_metrics, predictions) {
  pooled <- prediction_metrics(predictions$observed, predictions$predicted)
  metric_names <- c("correlation", "rmse", "mae", "bias", "r_squared", "slope")
  aggregate_metric <- function(values, fun) {
    if (all(is.na(values))) NA_real_ else fun(values, na.rm = TRUE)
  }
  fold_mean <- vapply(metric_names, function(name) {
    aggregate_metric(fold_metrics[[name]], mean)
  }, numeric(1L))
  fold_sd <- vapply(metric_names, function(name) {
    aggregate_metric(fold_metrics[[name]], stats::sd)
  }, numeric(1L))
  list(
    n = pooled$n,
    correlation = pooled$correlation,
    rmse = pooled$rmse,
    mae = pooled$mae,
    bias = pooled$bias,
    r_squared = pooled$r_squared,
    slope = pooled$slope,
    fold_mean = fold_mean,
    fold_sd = fold_sd
  )
}

#' Repeated K-fold cross-validation for genomic selection.
#'
#' The test phenotypes are retained only for post-fit evaluation. Each model
#' is fitted with training genotypes and training phenotypes only. The
#' `bayes_ridge` and `bayes_lasso` methods call the corresponding Gibbs
#' samplers and predict with posterior mean marker effects. Fold-specific seeds
#' are derived deterministically without altering the caller's RNG state.
#'
#' @param train_geno Numeric sample-by-marker dosage matrix in `[0, 2]`; `NA`
#'   values are mean-imputed using training-fold marker means.
#' @param phenotype Numeric phenotype vector; missing values are excluded from
#'   fold assignment and are never used for fitting or evaluation.
#' @param method One of `"gblup"`, `"rrblup"`, `"bayes_ridge"`, or
#'   `"bayes_lasso"`.
#' @param folds Number of folds; must be at least 2 and no greater than the
#'   number of non-missing phenotypes.
#' @param repeats Number of independent repeated K-fold partitions.
#' @param seed Seed used for reproducible fold assignment.
#' @param lambda Positive GRM-scale penalty for GBLUP and RR-BLUP. Bayesian
#'   methods estimate their shrinkage parameters from posterior draws.
#' @param iterations Positive total MCMC iterations for Bayesian methods.
#' @param burn_in Non-negative MCMC burn-in iterations. It must be smaller than
#'   `iterations` for Bayesian methods.
#' @param thin Positive MCMC thinning interval for Bayesian methods.
#' @return A `rustgwas_cv` list with `fold_metrics`, `summary`, and
#'   out-of-fold `predictions`.
#' @export
cross_validate_gs <- function(
    train_geno, phenotype,
    method = c("gblup", "rrblup", "bayes_ridge", "bayes_lasso"),
    folds = 5, repeats = 1, seed = 1, lambda = 1,
    iterations = 1000, burn_in = 250, thin = 5) {
  if (exists(".validate_genotype", mode = "function")) {
    train_geno <- .validate_genotype(train_geno, "train_geno")
  } else {
    if (!is.matrix(train_geno) || !is.numeric(train_geno) ||
        nrow(train_geno) == 0L || ncol(train_geno) == 0L) {
      stop("`train_geno` must be a non-empty numeric matrix.", call. = FALSE)
    }
    storage.mode(train_geno) <- "double"
  }
  phenotype <- .validate_phenotype(
    phenotype, nrow(train_geno), allow_na = TRUE
  )
  method <- match.arg(method)
  folds <- .cv_validate_scalar(folds, "folds", integer = TRUE, lower = 2)
  repeats <- .cv_validate_scalar(repeats, "repeats", integer = TRUE, lower = 1)
  seed <- .cv_validate_scalar(seed, "seed", integer = TRUE, lower = 0)
  lambda <- .cv_validate_scalar(lambda, "lambda", lower = 0)
  if (lambda == 0) stop("`lambda` must be positive.", call. = FALSE)
  iterations <- .cv_validate_scalar(
    iterations, "iterations", integer = TRUE, lower = 1
  )
  burn_in <- .cv_validate_scalar(
    burn_in, "burn_in", integer = TRUE, lower = 0
  )
  thin <- .cv_validate_scalar(thin, "thin", integer = TRUE, lower = 1)
  if (method %in% c("bayes_ridge", "bayes_lasso") && burn_in >= iterations) {
    stop("`burn_in` must be smaller than `iterations` for Bayesian methods.",
         call. = FALSE)
  }

  observed <- which(!is.na(phenotype))
  if (length(observed) == 0L) {
    stop("All phenotypes are missing; at least two observed phenotypes are required.",
         call. = FALSE)
  }
  if (folds > length(observed)) {
    stop(sprintf("`folds` (%d) cannot exceed the %d samples with observed phenotypes.",
                 folds, length(observed)), call. = FALSE)
  }

  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", envir = .GlobalEnv) else NULL
  on.exit({
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(seed)

  fold_rows <- list()
  prediction_rows <- list()
  fold_counter <- 0L
  for (repeat_id in seq_len(repeats)) {
    assignments <- sample(rep(seq_len(folds), length.out = length(observed)))
    for (fold_id in seq_len(folds)) {
      fold_counter <- fold_counter + 1L
      test_rows <- observed[assignments == fold_id]
      train_rows <- observed[assignments != fold_id]
      fit <- tryCatch(
        .cv_fit_method(
          method = method,
          train_geno = train_geno[train_rows, , drop = FALSE],
          phenotype = phenotype[train_rows],
          test_geno = train_geno[test_rows, , drop = FALSE],
           lambda = lambda,
           iterations = iterations,
           burn_in = burn_in,
           thin = thin,
           seed = .cv_fold_seed(seed, repeat_id, fold_id)
         ),
        error = function(error) {
          stop(sprintf("Model fitting failed in repeat %d, fold %d: %s",
                       repeat_id, fold_id, conditionMessage(error)),
               call. = FALSE)
        }
      )
      predicted <- as.double(fit$predictions)
      if (length(predicted) != length(test_rows)) {
        stop(sprintf(paste0("Model returned %d predictions for %d test samples in ",
                            "repeat %d, fold %d."),
                     length(predicted), length(test_rows),
                     repeat_id, fold_id), call. = FALSE)
      }
      metrics <- prediction_metrics(phenotype[test_rows], predicted)
      fold_rows[[fold_counter]] <- data.frame(
        `repeat` = repeat_id,
        fold = fold_id,
        n_train = length(train_rows),
        n_test = length(test_rows),
        n = metrics$n,
        correlation = metrics$correlation,
        rmse = metrics$rmse,
        mae = metrics$mae,
        bias = metrics$bias,
        r_squared = metrics$r_squared,
        slope = metrics$slope,
        check.names = FALSE
      )
      prediction_rows[[fold_counter]] <- data.frame(
        `repeat` = repeat_id,
        fold = fold_id,
        sample_index = test_rows,
        sample_id = if (is.null(rownames(train_geno))) {
          as.character(test_rows)
        } else {
          rownames(train_geno)[test_rows]
        },
        observed = phenotype[test_rows],
        predicted = predicted,
        check.names = FALSE,
        stringsAsFactors = FALSE
      )
    }
  }

  fold_metrics <- do.call(rbind, fold_rows)
  predictions <- do.call(rbind, prediction_rows)
  rownames(fold_metrics) <- NULL
  rownames(predictions) <- NULL
  structure(
    list(
      method = method,
      folds = folds,
      repeats = repeats,
      seed = seed,
      lambda = lambda,
      iterations = iterations,
      burn_in = burn_in,
      thin = thin,
      fold_metrics = fold_metrics,
      summary = .cv_summary(fold_metrics, predictions),
      predictions = predictions
    ),
    class = "rustgwas_cv"
  )
}
