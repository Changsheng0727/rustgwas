.validate_genotype <- function(geno, name = "geno") {
  if (!is.matrix(geno) || !is.numeric(geno) || nrow(geno) == 0L ||
      ncol(geno) == 0L) {
    stop(sprintf("`%s` must be a non-empty numeric sample-by-marker matrix.",
                 name), call. = FALSE)
  }
  if (any(is.nan(geno)) || any(is.infinite(geno))) {
    stop(sprintf("`%s` may contain only finite dosages or NA.", name),
         call. = FALSE)
  }
  observed <- geno[!is.na(geno)]
  if (length(observed) > 0L && any(observed < 0 | observed > 2)) {
    stop(sprintf("`%s` dosages must be between 0 and 2.", name), call. = FALSE)
  }
  if (length(observed) > 0L &&
      any(abs(observed - round(observed)) > sqrt(.Machine$double.eps))) {
    stop(sprintf("`%s` dosages must be 0, 1, or 2.", name), call. = FALSE)
  }
  storage.mode(geno) <- "double"
  geno
}

.validate_phenotype <- function(phenotype, n, allow_na = FALSE) {
  if (!is.numeric(phenotype) || !is.null(dim(phenotype)) ||
      length(phenotype) != n || any(is.nan(phenotype)) ||
      any(is.infinite(phenotype)) || (!allow_na && anyNA(phenotype))) {
    missing_text <- if (allow_na) " or NA" else ""
    stop(sprintf(paste0("`phenotype` must contain one value per sample and ",
                        "be a numeric vector of finite values%s."),
                 missing_text), call. = FALSE)
  }
  as.double(phenotype)
}

.marker_ids <- function(geno) {
  if (is.null(colnames(geno))) {
    paste0("marker_", seq_len(ncol(geno)))
  } else {
    colnames(geno)
  }
}

.pick_result_column <- function(x, choices, position = NULL) {
  hit <- intersect(choices, names(x))
  if (length(hit) > 0L) {
    return(x[[hit[[1L]]]])
  }
  if (!is.null(position) && ncol(x) >= position) {
    return(x[[position]])
  }
  NULL
}

.parse_rust_gwas <- function(value, n_markers) {
  value <- as.data.frame(value, stringsAsFactors = FALSE)
  if (nrow(value) != n_markers) {
    stop("Rust GWAS output has an unexpected number of rows.", call. = FALSE)
  }
  estimate <- .pick_result_column(
    value, c("estimate", "beta", "effect", "coefficient"), 1L
  )
  standard_error <- .pick_result_column(
    value, c("standard_error", "std_error", "std.error", "se"), 2L
  )
  if (is.null(estimate) || is.null(standard_error)) {
    stop("Rust GWAS output must contain an effect and standard error.",
         call. = FALSE)
  }
  list(
    estimate = as.double(estimate),
    standard_error = as.double(standard_error)
  )
}

.validate_covariates <- function(covariates, n) {
  if (is.numeric(covariates) && is.null(dim(covariates))) {
    covariates <- matrix(covariates, ncol = 1L)
  }
  if (!(is.matrix(covariates) || is.data.frame(covariates)) ||
      nrow(covariates) != n) {
    stop("`covariates` must have one numeric row per sample.", call. = FALSE)
  }
  covariates <- as.matrix(covariates)
  if (!is.numeric(covariates) || ncol(covariates) == 0L ||
      any(is.nan(covariates)) || any(is.infinite(covariates))) {
    stop("`covariates` must contain finite numeric values or NA.",
         call. = FALSE)
  }
  storage.mode(covariates) <- "double"
  covariates
}

.finish_gwas <- function(parsed, n_observed, covariate_rank = 1L,
                         rust_df = n_observed - 2L) {
  estimate <- parsed$estimate
  standard_error <- parsed$standard_error
  n_observed <- rep(as.integer(n_observed), length.out = length(estimate))
  rust_df <- rep(as.integer(rust_df), length.out = length(estimate))

  df <- rep(NA_integer_, length(estimate))
  estimable <- n_observed >= (covariate_rank + 2L)
  df[estimable] <- as.integer(
    n_observed[estimable] - covariate_rank - 1L
  )

  positive_se <- estimable & rust_df > 0L & is.finite(standard_error) &
    standard_error > 0
  if (any(positive_se)) {
    standard_error[positive_se] <- standard_error[positive_se] *
      sqrt(rust_df[positive_se] / df[positive_se])
  }

  statistic <- rep(NA_real_, length(estimate))
  finite_se <- estimable & is.finite(estimate) & is.finite(standard_error) &
    standard_error > 0
  statistic[finite_se] <- estimate[finite_se] / standard_error[finite_se]

  zero_se_nonzero <- estimable & is.finite(estimate) &
    is.finite(standard_error) & standard_error == 0 & estimate != 0
  statistic[zero_se_nonzero] <- sign(estimate[zero_se_nonzero]) * Inf

  p_value <- rep(NA_real_, length(statistic))
  finite_statistic <- estimable & is.finite(statistic)
  p_value[finite_statistic] <- 2 * stats::pt(
    -abs(statistic[finite_statistic]), df = df[finite_statistic]
  )
  p_value[zero_se_nonzero] <- 0

  list(
    estimate = estimate,
    standard_error = standard_error,
    statistic = statistic,
    df = as.integer(df),
    p_value = p_value
  )
}

#' Compute marker quality-control statistics.
#'
#' @param geno Numeric sample-by-marker dosage matrix in `[0, 2]`; `NA` is
#'   allowed.
#' @return A `rustgwas_qc` data frame with one row per marker.
#' @export
geno_qc <- function(geno) {
  geno <- .validate_genotype(geno)
  result <- as.data.frame(marker_qc_rust(geno), stringsAsFactors = FALSE)
  if (nrow(result) != ncol(geno)) {
    stop("Rust QC output has an unexpected number of rows.", call. = FALSE)
  }
  marker <- .marker_ids(geno)
  if ("marker" %in% names(result)) {
    result$marker <- marker
    result <- result[c("marker", setdiff(names(result), "marker"))]
  } else {
    result <- data.frame(marker = marker, result, check.names = FALSE)
  }
  if (!"missing_rate" %in% names(result) && "call_rate" %in% names(result)) {
    result$missing_rate <- 1 - result$call_rate
  }
  rownames(result) <- NULL
  class(result) <- c("rustgwas_qc", "data.frame")
  result
}

.validate_filter_threshold <- function(value, name, lower, upper) {
  if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
      !is.finite(value) || value < lower || value > upper) {
    stop(sprintf("`%s` must be one finite number in [%g, %g].",
                 name, lower, upper), call. = FALSE)
  }
  as.double(value)
}

#' Filter markers by minor-allele frequency and call rate.
#'
#' @param geno Numeric sample-by-marker dosage matrix in `[0, 2]`; `NA` is
#'   allowed.
#' @param maf_min Minimum minor-allele frequency to retain. Must be in
#'   `[0, 0.5]`.
#' @param call_rate_min Minimum fraction of non-missing genotypes to retain.
#'   Must be in `[0, 1]`.
#' @return A list with `genotype` (the filtered matrix), `keep` (a logical
#'   vector aligned with the input markers), and `qc` (the complete QC table
#'   before filtering).
#' @export
geno_filter <- function(geno, maf_min = 0.05, call_rate_min = 0.90) {
  geno <- .validate_genotype(geno)
  maf_min <- .validate_filter_threshold(maf_min, "maf_min", 0, 0.5)
  call_rate_min <- .validate_filter_threshold(
    call_rate_min, "call_rate_min", 0, 1
  )

  qc <- geno_qc(geno)
  required <- c("maf", "call_rate")
  if (!all(required %in% names(qc))) {
    stop("QC output must contain `maf` and `call_rate` columns.",
         call. = FALSE)
  }
  keep <- !is.na(qc$maf) & !is.na(qc$call_rate) &
    qc$maf >= maf_min & qc$call_rate >= call_rate_min
  filtered <- geno[, keep, drop = FALSE]

  list(genotype = filtered, keep = keep, qc = qc)
}

#' Compute a VanRaden genomic relationship matrix.
#'
#' @param geno Numeric sample-by-marker dosage matrix in `[0, 2]`; `NA` is
#'   allowed.
#' @return A `rustgwas_grm` relationship matrix.
#' @export
kinship_vanraden <- function(geno) {
  geno <- .validate_genotype(geno)
  result <- as.matrix(vanraden_grm_rust(geno))
  expected <- c(nrow(geno), nrow(geno))
  if (!is.numeric(result) || !identical(dim(result), expected)) {
    stop("Rust GRM output has unexpected dimensions.", call. = FALSE)
  }
  if (any(!is.finite(result))) {
    stop("Rust GRM output contains non-finite values.", call. = FALSE)
  }
  if (!is.null(rownames(geno))) {
    dimnames(result) <- list(rownames(geno), rownames(geno))
  }
  class(result) <- c("rustgwas_grm", class(result))
  result
}

#' Run a single-marker linear GWAS.
#'
#' @param geno Numeric sample-by-marker dosage matrix in `[0, 2]`; `NA` is
#'   allowed.
#' @param phenotype Numeric phenotype vector, with optional `NA` values.
#' @param map Optional data frame or matrix with one row per marker.
#' @param covariates Optional numeric covariate vector, matrix, or data frame.
#' @return A `rustgwas_gwas` data frame with the existing effect, standard
#'   error, t statistic, degrees of freedom, and two-sided p-value columns,
#'   plus `n` (marker-specific complete-case sample size) and `q_value`
#'   (Benjamini-Hochberg adjusted p-value).
#' @export
gwas_scan <- function(geno, phenotype, map = NULL, covariates = NULL) {
  geno <- .validate_genotype(geno)
  phenotype <- .validate_phenotype(phenotype, nrow(geno), allow_na = TRUE)
  marker <- .marker_ids(geno)
  if (!is.null(map)) {
    if (!(is.data.frame(map) || is.matrix(map)) || nrow(map) != ncol(geno)) {
      stop("`map` must have one row per marker.", call. = FALSE)
    }
    map <- as.data.frame(map, stringsAsFactors = FALSE)
  }

  estimate <- standard_error <- statistic <- p_value <-
    rep(NA_real_, ncol(geno))
  df <- rep(NA_integer_, ncol(geno))
  n <- rep(0L, ncol(geno))

  if (is.null(covariates)) {
    parsed <- .parse_rust_gwas(
      gwas_linear_rust(geno, phenotype), ncol(geno)
    )
    n_observed <- colSums(!is.na(geno) & !is.na(phenotype))
    n <- as.integer(n_observed)
    finished <- .finish_gwas(parsed, n_observed)
    estimate <- finished$estimate
    standard_error <- finished$standard_error
    statistic <- finished$statistic
    df <- finished$df
    p_value <- finished$p_value
  } else {
    covariates <- .validate_covariates(covariates, nrow(geno))
    for (j in seq_len(ncol(geno))) {
      complete <- !is.na(geno[, j]) & !is.na(phenotype)
      complete <- complete & rowSums(is.na(covariates)) == 0L
      n_observed <- sum(complete)
      n[j] <- as.integer(n_observed)
      if (n_observed == 0L) {
        next
      }

      design <- cbind(`(Intercept)` = 1, covariates[complete, , drop = FALSE])
      design_qr <- base::qr(design)
      rank <- design_qr$rank
      marker_df <- n_observed - rank - 1L
      if (marker_df <= 0L || n_observed - 2L <= 0L) {
        next
      }
      df[j] <- as.integer(marker_df)

      y_residual <- base::qr.resid(design_qr, phenotype[complete])
      g_residual <- base::qr.resid(design_qr, geno[complete, j])
      residual_geno <- matrix(g_residual, ncol = 1L,
                              dimnames = list(NULL, marker[j]))
      parsed <- .parse_rust_gwas(
        gwas_linear_rust(residual_geno, y_residual), 1L
      )
      finished <- .finish_gwas(
        parsed,
        n_observed = n_observed,
        covariate_rank = rank,
        rust_df = n_observed - 2L
      )
      estimate[j] <- finished$estimate[[1L]]
      standard_error[j] <- finished$standard_error[[1L]]
      statistic[j] <- finished$statistic[[1L]]
      p_value[j] <- finished$p_value[[1L]]
    }
  }

  result <- data.frame(
    marker = marker,
    estimate = estimate,
    standard_error = standard_error,
    statistic = statistic,
    df = df,
    p_value = p_value,
    n = n,
    q_value = stats::p.adjust(p_value, method = "BH"),
    check.names = FALSE
  )
  if (!is.null(map)) {
    if ("marker" %in% names(map)) {
      result$marker <- NULL
    }
    result <- data.frame(map, result, check.names = FALSE)
  }
  rownames(result) <- NULL
  class(result) <- c("rustgwas_gwas", "data.frame")
  result
}

.validate_marker_match <- function(train_geno, test_geno) {
  if (ncol(train_geno) != ncol(test_geno)) {
    stop("Genotype matrices must have the same markers in the same order.",
         call. = FALSE)
  }
  train_names <- colnames(train_geno)
  test_names <- colnames(test_geno)
  if (xor(is.null(train_names), is.null(test_names)) ||
      (!is.null(train_names) && !identical(train_names, test_names))) {
    stop("Genotype matrices must have the same markers in the same order.",
         call. = FALSE)
  }
  invisible(TRUE)
}

.cross_relationship <- function(train_geno, test_geno) {
  result <- as.matrix(cross_grm_rust(train_geno, test_geno))
  expected <- c(nrow(test_geno), nrow(train_geno))
  if (identical(dim(result), rev(expected))) {
    result <- t(result)
  }
  if (!is.numeric(result) || !identical(dim(result), expected) ||
      any(!is.finite(result))) {
    stop("Rust cross-GRM output has unexpected dimensions or values.",
         call. = FALSE)
  }
  result
}

#' Fit a ridge GBLUP model and predict training or test samples.
#'
#' @param train_geno Training sample-by-marker dosage matrix.
#' @param phenotype Numeric training phenotype vector; `NA` rows are omitted
#'   from fitting and can still receive predictions.
#' @param test_geno Optional sample-by-marker dosage matrix with identical
#'   marker columns and order.
#' @param lambda Positive finite ridge penalty.
#' @return A `rustgwas_gblup` object containing fitted values and predictions.
#' @export
gblup <- function(train_geno, phenotype, test_geno = NULL, lambda = 1) {
  train_geno <- .validate_genotype(train_geno, "train_geno")
  phenotype <- .validate_phenotype(phenotype, nrow(train_geno), allow_na = TRUE)
  if (!is.numeric(lambda) || length(lambda) != 1L || is.na(lambda) ||
      !is.finite(lambda) || lambda <= 0) {
      stop("`lambda` must be one positive finite number.", call. = FALSE)
  }
  testing_training <- is.null(test_geno)
  if (!testing_training) {
    test_geno <- .validate_genotype(test_geno, "test_geno")
    .validate_marker_match(train_geno, test_geno)
  }

  observed <- which(!is.na(phenotype))
  if (length(observed) == 0L) {
    stop("At least one non-missing phenotype is required.", call. = FALSE)
  }
  fit_geno <- train_geno[observed, , drop = FALSE]
  fit_phenotype <- phenotype[observed]
  fit_grm <- as.matrix(vanraden_grm_rust(fit_geno))
  expected <- c(length(observed), length(observed))
  if (!is.numeric(fit_grm) || !identical(dim(fit_grm), expected) ||
      any(!is.finite(fit_grm))) {
    stop("Rust GRM output has unexpected dimensions or values.", call. = FALSE)
  }

  intercept <- mean(fit_phenotype)
  alpha <- base::solve(
    fit_grm + diag(as.double(lambda), length(observed)),
    fit_phenotype - intercept
  )

  train_cross <- .cross_relationship(fit_geno, train_geno)
  breeding_values <- drop(train_cross %*% alpha)
  training_predictions <- intercept + breeding_values
  predictions <- NULL
  if (!testing_training) {
    test_cross <- .cross_relationship(fit_geno, test_geno)
    predictions <- intercept + drop(test_cross %*% alpha)
  }
  if (!is.null(rownames(train_geno))) {
    names(training_predictions) <- rownames(train_geno)
  }
  if (!testing_training && !is.null(rownames(test_geno))) {
    names(predictions) <- rownames(test_geno)
  }

  structure(
    list(
      fitted_values = training_predictions,
      breeding_values = breeding_values,
      predictions = predictions,
      lambda = as.double(lambda),
      intercept = intercept,
      training_rows = observed
    ),
    class = "rustgwas_gblup"
  )
}

#' @export
print.rustgwas_qc <- function(x, ...) {
  cat(sprintf("<rustgwas_qc> %d markers\n", nrow(x)))
  print.data.frame(utils::head(x, 10L), ...)
  if (nrow(x) > 10L) cat(sprintf("... %d more markers\n", nrow(x) - 10L))
  invisible(x)
}

#' @export
print.rustgwas_grm <- function(x, ...) {
  cat(sprintf("<rustgwas_grm> %d samples\n", nrow(x)))
  print(unclass(x), ...)
  invisible(x)
}

#' @export
print.rustgwas_gwas <- function(x, ...) {
  cat(sprintf("<rustgwas_gwas> %d markers\n", nrow(x)))
  print.data.frame(utils::head(x, 10L), ...)
  if (nrow(x) > 10L) cat(sprintf("... %d more markers\n", nrow(x) - 10L))
  invisible(x)
}

#' @export
print.rustgwas_gblup <- function(x, ...) {
  cat("<rustgwas_gblup>\n")
  cat(sprintf("  training samples: %d\n", length(x$fitted_values)))
  cat(sprintf("  test predictions: %d\n", length(x$predictions)))
  cat(sprintf("  lambda: %g\n", x$lambda))
  invisible(x)
}
