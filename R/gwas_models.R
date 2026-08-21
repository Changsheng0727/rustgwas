#' Principal-component analysis of a dense genotype matrix.
#'
#' Genotypes are expected in sample-by-marker orientation as numeric diploid
#' hard calls (`0`, `1`, `2`) with `NA` for missing calls. Missing values are
#' imputed with the called-marker mean before centering and optional scaling.
#' A marker with no called values is imputed with zero. This implementation is
#' intentionally dense and in-memory; it does not read PLINK, VCF, BGEN, or
#' other on-disk genotype formats directly.
#'
#' @param geno Numeric sample-by-marker genotype matrix in `[0, 2]`.
#' @param n_components Number of principal components to return. Must be a
#'   positive integer no larger than `min(nrow(geno), ncol(geno))`.
#' @param center Logical; center each marker before decomposition.
#' @param scale Logical; scale each marker after centering. Zero-variance
#'   markers use a scale of one.
#' @return A list with `scores`, `loadings`, `eigenvalues`,
#'   `explained_variance`, `sample_names`, and `marker_names`. The centering
#'   and scaling vectors are also returned as `center` and `scale`.
#' @export
pca_genotype <- function(geno, n_components = 10L, center = TRUE,
                          scale = FALSE) {
  geno <- .gwas_models_validate_geno(geno)
  n <- nrow(geno)
  p <- ncol(geno)
  if (missing(n_components)) n_components <- min(10L, min(n, p))
  if (!is.numeric(n_components) || length(n_components) != 1L ||
      is.na(n_components) || !is.finite(n_components) ||
      n_components < 1 || n_components != as.integer(n_components) ||
      n_components > min(n, p)) {
    stop("`n_components` must be an integer in [1, min(nrow(geno), ncol(geno))].",
         call. = FALSE)
  }
  if (length(center) != 1L || is.na(center) || !is.logical(center) ||
      length(scale) != 1L || is.na(scale) || !is.logical(scale)) {
    stop("`center` and `scale` must be single non-missing logical values.",
         call. = FALSE)
  }

  sample_names <- .gwas_models_sample_names(geno)
  marker_names <- .gwas_models_marker_names(geno)
  called_mean <- colMeans(geno, na.rm = TRUE)
  called_mean[!is.finite(called_mean)] <- 0
  x <- geno
  for (j in seq_len(p)) {
    missing <- is.na(x[, j])
    if (any(missing)) x[missing, j] <- called_mean[j]
  }

  center_values <- if (center) colMeans(x) else rep(0, p)
  x <- sweep(x, 2L, center_values, "-")
  scale_values <- rep(1, p)
  if (scale) {
    if (n < 2L) {
      stop("`scale = TRUE` requires at least two samples.", call. = FALSE)
    }
    scale_values <- sqrt(colSums(x * x) / (n - 1L))
    scale_values[!is.finite(scale_values) | scale_values == 0] <- 1
    x <- sweep(x, 2L, scale_values, "/")
  }

  decomposition <- base::svd(x, nu = as.integer(n_components),
                              nv = as.integer(n_components))
  singular_values <- decomposition$d
  retained <- seq_len(n_components)
  eigenvalues <- singular_values[retained]^2 / max(1, n - 1L)
  total_variance <- sum(x * x) / max(1, n - 1L)
  explained <- if (total_variance > 0) eigenvalues / total_variance else
    rep(NA_real_, length(eigenvalues))
  scores <- decomposition$u[, seq_len(n_components), drop = FALSE] %*%
    diag(singular_values[seq_len(n_components)], n_components)
  loadings <- decomposition$v[, seq_len(n_components), drop = FALSE]
  dimnames(scores) <- list(sample_names, paste0("PC", seq_len(n_components)))
  dimnames(loadings) <- list(marker_names, paste0("PC", seq_len(n_components)))
  names(eigenvalues) <- names(explained) <- paste0("PC", seq_len(n_components))

  list(
    scores = scores,
    loadings = loadings,
    eigenvalues = eigenvalues,
    explained_variance = explained,
    sample_names = sample_names,
    marker_names = marker_names,
    center = center_values,
    scale = scale_values
  )
}

#' Run an EMMAX/GLS-style mixed-model GWAS scan.
#'
#' The model for each marker is `y = X beta + g alpha + error`, with
#' covariance `V = K + lambda * I`. `X` always contains an intercept and may
#' contain user-supplied covariates. Each marker is fitted on its own complete
#' cases for phenotype, covariates, and genotype. The supplied kinship matrix
#' is subset to those same samples, so marker-specific missingness is handled
#' without silently reusing a mismatched residual vector.
#'
#' When `lambda = NULL`, a deterministic method-of-moments estimate is made
#' once from the phenotype-complete samples. After removing the intercept and
#' complete covariates by ordinary least squares, the estimate solves the two
#' moments `E(z'z) = sigma_g^2 tr(K) + sigma_e^2 n` and
#' `E(z'Kz) = sigma_g^2 tr(K^2) + sigma_e^2 tr(K)`. Negative or undefined
#' moment estimates are clipped to a positive finite scale, with a fallback
#' of `lambda = 1` for degenerate kinship matrices. A supplied `lambda` must
#' be finite and strictly positive; it is a GRM-scale penalty.
#'
#' This is a dense, in-memory implementation for diploid hard-call matrices.
#' It does not replace specialized large-scale tools such as GEMMA, EMMAX,
#' GCTA, or PLINK for very large cohorts.
#'
#' @param geno Numeric sample-by-marker genotype matrix in `[0, 2]`; `NA` is
#'   allowed.
#' @param phenotype Numeric phenotype vector with one value per sample; `NA`
#'   values are omitted marker by marker.
#' @param K Optional numeric `n x n` kinship matrix. By default,
#'   `kinship_vanraden(geno)` is used.
#' @param covariates Optional numeric vector, matrix, or data frame with one
#'   row per sample. An intercept is added automatically.
#' @param lambda Optional positive finite GRM-scale penalty. `NULL` uses the
#'   method-of-moments estimate described above.
#' @return A `rustgwas_gwas_mlm` data frame with marker, beta, standard_error,
#'   statistic, df, p_value, n, and q_value columns. The chosen `lambda` is
#'   stored in the `lambda` attribute.
#' @export
gwas_mlm <- function(geno, phenotype, K = NULL, covariates = NULL,
                      lambda = NULL) {
  geno <- .gwas_models_validate_geno(geno)
  n <- nrow(geno)
  p <- ncol(geno)
  phenotype <- .gwas_models_validate_pheno(phenotype, n)
  covariates <- .gwas_models_validate_covariates(covariates, n)
  if (is.null(K)) {
    if (!exists("kinship_vanraden", mode = "function")) {
      stop("`kinship_vanraden()` is unavailable in this package build.",
           call. = FALSE)
    }
    K <- kinship_vanraden(geno)
  }
  K <- .gwas_models_validate_kinship(K, n)
  geno_ids <- rownames(geno)
  K_ids <- rownames(K)
  K_col_ids <- colnames(K)
  if (!is.null(geno_ids) && (!is.null(K_ids) || !is.null(K_col_ids))) {
    if (is.null(K_ids) || is.null(K_col_ids) ||
        !identical(K_ids, K_col_ids) || !identical(geno_ids, K_ids)) {
      stop("Named `K` must have matching sample row and column IDs in geno order.",
           call. = FALSE)
    }
  }
  if (!is.null(covariates) && !is.null(rownames(covariates)) &&
      !is.null(geno_ids) && !identical(rownames(covariates), geno_ids)) {
    stop("Named `covariates` must have sample IDs matching geno row order.",
         call. = FALSE)
  }

  phenotype_complete <- !is.na(phenotype)
  if (!is.null(covariates)) {
    phenotype_complete <- phenotype_complete &
      rowSums(is.na(covariates)) == 0L
  }
  if (sum(phenotype_complete) < 2L) {
    stop("At least two complete phenotype/covariate samples are required.",
         call. = FALSE)
  }
  if (is.null(lambda)) {
    lambda <- .gwas_models_mom_lambda(
      phenotype[phenotype_complete],
      K[phenotype_complete, phenotype_complete, drop = FALSE],
      if (is.null(covariates)) NULL else covariates[phenotype_complete, ,
                                                     drop = FALSE]
    )
  } else {
    .gwas_models_validate_lambda(lambda)
  }

  marker_names <- .gwas_models_marker_names(geno)
  out <- data.frame(
    marker = marker_names,
    beta = rep(NA_real_, p),
    standard_error = rep(NA_real_, p),
    statistic = rep(NA_real_, p),
    df = rep(NA_integer_, p),
    p_value = rep(NA_real_, p),
    n = integer(p),
    q_value = rep(NA_real_, p),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  for (j in seq_len(p)) {
    complete <- !is.na(phenotype) & !is.na(geno[, j])
    if (!is.null(covariates)) complete <- complete &
      rowSums(is.na(covariates)) == 0L
    ids <- which(complete)
    n_obs <- length(ids)
    out$n[j] <- as.integer(n_obs)
    if (n_obs < 2L) next

    X <- cbind(`(Intercept)` = 1, if (is.null(covariates)) NULL else
      covariates[ids, , drop = FALSE], marker = geno[ids, j])
    V <- K[ids, ids, drop = FALSE]
    V <- (V + t(V)) / 2
    V <- V + diag(as.double(lambda), n_obs)
    fit <- .gwas_models_gls(X, phenotype[ids], V)
    if (is.null(fit) || fit$rank < ncol(X) || fit$df <= 0L) next

    marker_index <- ncol(X)
    beta <- fit$coefficients[marker_index]
    se <- fit$standard_error[marker_index]
    out$beta[j] <- beta
    out$standard_error[j] <- se
    out$df[j] <- as.integer(fit$df)
    if (is.finite(beta) && is.finite(se) && se > 0) {
      out$statistic[j] <- beta / se
      out$p_value[j] <- 2 * stats::pt(-abs(out$statistic[j]), fit$df)
    } else if (is.finite(beta) && is.finite(se) && se == 0 && beta != 0) {
      out$statistic[j] <- sign(beta) * Inf
      out$p_value[j] <- 0
    }
  }
  out$q_value <- adjust_gwas_pvalues(out$p_value, "BH")
  attr(out, "lambda") <- as.double(lambda)
  attr(out, "kinship") <- K
  attr(out, "covariate_columns") <- if (is.null(covariates)) 0L else
    ncol(covariates)
  class(out) <- c("rustgwas_gwas_mlm", "data.frame")
  out
}

#' Adjust GWAS p-values for multiple testing.
#'
#' @param p_values Numeric vector of p-values in `[0, 1]` or `NA`.
#' @param methods Multiple-testing method: `bonferroni`, `holm`, `BH`, or
#'   `FDR` (`FDR` is an alias for `BH`).
#' @return A numeric vector of adjusted p-values, preserving names and `NA`.
#' @export
adjust_gwas_pvalues <- function(p_values,
                                methods = c("bonferroni", "holm", "BH",
                                            "FDR")) {
  if (!is.numeric(p_values)) {
    stop("`p_values` must be numeric values in [0, 1] or NA.", call. = FALSE)
  }
  invalid <- !is.na(p_values) &
    (!is.finite(p_values) | p_values < 0 | p_values > 1)
  if (any(invalid)) {
    stop("`p_values` must be numeric values in [0, 1] or NA.", call. = FALSE)
  }
  method <- match.arg(methods)
  method_for_stats <- if (identical(method, "FDR")) "BH" else method
  stats::p.adjust(p_values, method = method_for_stats)
}

.gwas_models_validate_geno <- function(geno) {
  if (!is.matrix(geno) || !is.numeric(geno) || nrow(geno) == 0L ||
      ncol(geno) == 0L) {
    stop("`geno` must be a non-empty numeric sample-by-marker matrix.",
         call. = FALSE)
  }
  if (any(is.nan(geno)) || any(is.infinite(geno))) {
    stop("`geno` may contain only finite dosages or NA.", call. = FALSE)
  }
  observed <- geno[!is.na(geno)]
  if (length(observed) > 0L &&
      (any(observed < 0 | observed > 2) ||
       any(abs(observed - round(observed)) > sqrt(.Machine$double.eps)))) {
    stop("`geno` dosages must be integer hard calls in [0, 2].", call. = FALSE)
  }
  storage.mode(geno) <- "double"
  geno
}

.gwas_models_validate_pheno <- function(phenotype, n) {
  if (!is.numeric(phenotype) || !is.null(dim(phenotype)) ||
      length(phenotype) != n || any(is.nan(phenotype)) ||
      any(is.infinite(phenotype))) {
    stop("`phenotype` must be a numeric vector with one finite value per sample; NA is allowed.",
         call. = FALSE)
  }
  as.double(phenotype)
}

.gwas_models_validate_covariates <- function(covariates, n) {
  if (is.null(covariates)) return(NULL)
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
    stop("`covariates` must contain finite numeric values or NA.", call. = FALSE)
  }
  storage.mode(covariates) <- "double"
  covariates
}

.gwas_models_validate_kinship <- function(K, n) {
  if (!is.matrix(K) || !is.numeric(K) || !identical(dim(K), c(n, n)) ||
      any(!is.finite(K))) {
    stop("`K` must be a finite numeric n-by-n kinship matrix.", call. = FALSE)
  }
  if (max(abs(K - t(K))) > 1e-8 * max(1, max(abs(K)))) {
    stop("`K` must be symmetric within numerical tolerance.", call. = FALSE)
  }
  K <- (K + t(K)) / 2
  eigenvalues <- tryCatch(
    base::eigen(K, symmetric = TRUE, only.values = TRUE)$values,
    error = function(e) NULL
  )
  if (is.null(eigenvalues) || any(!is.finite(eigenvalues))) {
    stop("`K` must have finite eigenvalues.", call. = FALSE)
  }
  tolerance <- 1e-8 * max(1, max(abs(K)))
  if (min(eigenvalues) < -tolerance) {
    stop("`K` must be positive semidefinite within numerical tolerance.",
         call. = FALSE)
  }
  K
}

.gwas_models_validate_lambda <- function(lambda) {
  if (!is.numeric(lambda) || length(lambda) != 1L || is.na(lambda) ||
      !is.finite(lambda) || lambda <= 0) {
    stop("`lambda` must be one finite positive number or NULL.", call. = FALSE)
  }
  as.double(lambda)
}

.gwas_models_sample_names <- function(geno) {
  if (is.null(rownames(geno))) paste0("sample_", seq_len(nrow(geno))) else
    rownames(geno)
}

.gwas_models_marker_names <- function(geno) {
  if (is.null(colnames(geno))) paste0("marker_", seq_len(ncol(geno))) else
    colnames(geno)
}

.gwas_models_mom_lambda <- function(y, K, covariates = NULL) {
  n <- length(y)
  X <- cbind(`(Intercept)` = 1, covariates)
  residual <- tryCatch({
    fit <- stats::lm.fit(X, y)
    if (fit$rank < ncol(X)) base::qr.resid(base::qr(X), y) else fit$residuals
  }, error = function(e) y - mean(y))
  residual <- as.double(residual)
  K <- (K + t(K)) / 2
  tr_k <- sum(diag(K))
  tr_k2 <- sum(K * K)
  z2 <- sum(residual * residual)
  zkz <- as.double(crossprod(residual, K %*% residual))
  determinant <- tr_k2 * n - tr_k^2
  scale <- max(z2 / max(1, n - 1L), .Machine$double.eps)
  if (!is.finite(determinant) || determinant <= sqrt(.Machine$double.eps) ||
      !is.finite(z2) || !is.finite(zkz)) return(1)
  sigma_g2 <- (zkz * n - z2 * tr_k) / determinant
  sigma_e2 <- (z2 * tr_k2 - zkz * tr_k) / determinant
  sigma_g2 <- max(as.double(sigma_g2), scale * 1e-8)
  sigma_e2 <- max(as.double(sigma_e2), scale * 1e-8)
  ratio <- sigma_e2 / sigma_g2
  if (!is.finite(ratio) || ratio <= 0) 1 else ratio
}

.gwas_models_gls <- function(X, y, V) {
  n <- nrow(X)
  ViX <- tryCatch(base::solve(V, X), error = function(e) NULL)
  Viy <- tryCatch(base::solve(V, y), error = function(e) NULL)
  if (is.null(ViX) || is.null(Viy)) return(NULL)
  normal <- crossprod(X, ViX)
  normal_qr <- base::qr(normal, tol = 1e-10)
  if (normal_qr$rank < ncol(X)) {
    return(list(rank = normal_qr$rank, df = n - normal_qr$rank))
  }
  covariance <- tryCatch(base::solve(normal), error = function(e) NULL)
  if (is.null(covariance)) return(NULL)
  coefficients <- drop(covariance %*% crossprod(X, Viy))
  residual <- y - drop(X %*% coefficients)
  weighted_residual <- tryCatch(base::solve(V, residual), error = function(e) NULL)
  if (is.null(weighted_residual)) return(NULL)
  df <- n - ncol(X)
  if (df <= 0L) return(list(rank = ncol(X), df = df))
  sigma2 <- as.double(crossprod(residual, weighted_residual) / df)
  standard_error <- sqrt(pmax(0, sigma2 * diag(covariance)))
  list(
    rank = ncol(X),
    df = df,
    coefficients = coefficients,
    standard_error = standard_error
  )
}
