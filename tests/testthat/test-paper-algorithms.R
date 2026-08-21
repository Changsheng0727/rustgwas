.paper_component <- function(x, candidates) {
  hit <- intersect(candidates, names(x))
  if (length(hit) == 0L) return(NULL)
  x[[hit[[1L]]]]
}

.paper_data <- function(seed = 20260807L) {
  set.seed(seed)
  n <- 24L
  m <- 8L
  geno <- matrix(rbinom(n * m, 2L, 0.35), nrow = n, ncol = m)
  colnames(geno) <- paste0("m", seq_len(m))
  rownames(geno) <- paste0("s", seq_len(n))
  covariate <- as.numeric(scale(seq_len(n)))
  phenotype <- 1.5 + 1.25 * geno[, 2L] + 0.65 * covariate +
    rnorm(n, sd = 0.35)
  list(geno = geno, phenotype = phenotype, covariate = covariate)
}

test_that("PCA returns requested dimensions and valid variance summaries", {
  dat <- .paper_data()
  fit <- rustgwas::pca_genotype(dat$geno, n_components = 3L)

  expect_true(is.list(fit))
  scores <- .paper_component(fit, c("scores", "x", "components"))
  variance <- .paper_component(
    fit, c("variance_explained", "explained_variance", "proportion_variance")
  )
  expect_false(is.null(scores))
  expect_false(is.null(variance))
  expect_equal(dim(as.matrix(scores)), c(nrow(dat$geno), 3L))
  expect_length(variance, 3L)
  expect_true(all(is.finite(variance)))
  expect_true(all(variance >= 0 & variance <= 1))
  expect_true(sum(variance) <= 1 + 1e-10)
  expect_true(all(diff(variance) <= 1e-10))
})

test_that("MLM detects a simulated causal marker and follows simple regression direction", {
  dat <- .paper_data()
  K <- diag(nrow(dat$geno))
  fit <- rustgwas::gwas_mlm(
    dat$geno, dat$phenotype, covariates = dat$covariate, K = K
  )
  reference <- stats::coef(stats::lm(dat$phenotype ~ dat$geno[, 2L] + dat$covariate))[[2L]]
  marker <- .paper_component(fit, c("marker", "snp", "id"))
  estimate <- .paper_component(fit, c("estimate", "beta", "effect"))
  p_value <- .paper_component(fit, c("p_value", "p", "P.value"))

  expect_true(is.data.frame(fit))
  expect_false(is.null(marker))
  expect_false(is.null(estimate))
  expect_false(is.null(p_value))
  expect_equal(marker[[which.min(p_value)]], "m2")
  expect_gt(estimate[[which(marker == "m2")]], 0)
  expect_gt(estimate[[which(marker == "m2")]] * reference, 0)
})

test_that("MLM p-value adjustment matches the requested multiple-testing method", {
  dat <- .paper_data()
  fit <- rustgwas::gwas_mlm(
    dat$geno, dat$phenotype, covariates = dat$covariate,
    K = diag(nrow(dat$geno))
  )
  p_value <- .paper_component(fit, c("p_value", "p", "P.value"))
  adjusted <- fit$q_value
  expect_equal(adjusted, stats::p.adjust(p_value, method = "BH"),
               tolerance = 1e-12)
  expect_equal(rustgwas::adjust_gwas_pvalues(p_value, methods = "BH"),
               adjusted, tolerance = 1e-12)
  expect_equal(rustgwas::adjust_gwas_pvalues(p_value, methods = "FDR"),
               adjusted, tolerance = 1e-12)
  expect_equal(rustgwas::adjust_gwas_pvalues(p_value, methods = "bonferroni"),
               stats::p.adjust(p_value, method = "bonferroni"),
               tolerance = 1e-12)
})

test_that("rrBLUP fit and predict return finite reproducible predictions", {
  dat <- .paper_data()
  cv <- rustgwas::cross_validate_gs(
    dat$geno, dat$phenotype, method = "rrblup", folds = 3L,
    repeats = 1L, seed = 77L, lambda = 1
  )
  expect_s3_class(cv, "rustgwas_cv")
  expect_true(is.data.frame(cv$predictions))
  expect_equal(nrow(cv$predictions), nrow(dat$geno))
  expect_true(all(is.finite(cv$predictions$predicted)))
  expect_true(all(cv$fold_metrics$n_train > 0L))
  expect_true(all(cv$fold_metrics$n_test > 0L))
})

test_that("Bayesian ridge is deterministic with a fixed seed and small iteration count", {
  dat <- .paper_data()
  fit1 <- rustgwas::cross_validate_gs(
    dat$geno, dat$phenotype, method = "bayes_ridge", folds = 3L,
    repeats = 1L, seed = 77L, lambda = 1, iterations = 25L,
    burn_in = 5L, thin = 2L
  )
  fit2 <- rustgwas::cross_validate_gs(
    dat$geno, dat$phenotype, method = "bayes_ridge", folds = 3L,
    repeats = 1L, seed = 77L, lambda = 1, iterations = 25L,
    burn_in = 5L, thin = 2L
  )

  expect_s3_class(fit1, "rustgwas_cv")
  expect_equal(fit1$predictions, fit2$predictions, tolerance = 1e-12)
  expect_equal(fit1$summary, fit2$summary, tolerance = 1e-12)
  expect_true(all(is.finite(fit1$predictions$predicted)))
})

test_that("prediction_metrics reports standard prediction statistics", {
  observed <- c(1, 2, 3, 4, 5)
  predicted <- c(1.1, 1.9, 3.2, 3.8, 5.1)
  metrics <- rustgwas::prediction_metrics(observed, predicted)

  expect_true(is.list(metrics) || is.data.frame(metrics))
  values <- as.list(metrics)
  names(values) <- names(metrics)
  rmse <- .paper_component(values, c("rmse", "RMSE"))
  cor_value <- .paper_component(values, c("correlation", "cor", "accuracy"))
  expect_false(is.null(rmse))
  expect_false(is.null(cor_value))
  expect_equal(as.numeric(rmse), sqrt(mean((observed - predicted)^2)),
               tolerance = 1e-12)
  expect_true(is.finite(as.numeric(cor_value)))
  expect_error(rustgwas::prediction_metrics(observed, predicted[-1L]))
})

test_that("repeated GS cross-validation is deterministic and has no train-test leakage", {
  dat <- .paper_data()
  cv1 <- rustgwas::cross_validate_gs(
    dat$geno, dat$phenotype, method = "rrblup", folds = 3L,
    repeats = 2L, seed = 19L, lambda = 1
  )
  cv2 <- rustgwas::cross_validate_gs(
    dat$geno, dat$phenotype, method = "rrblup", folds = 3L,
    repeats = 2L, seed = 19L, lambda = 1
  )
  expect_true(is.list(cv1))
  expect_equal(cv1, cv2, tolerance = 1e-12)
  expect_s3_class(cv1, "rustgwas_cv")
  expect_equal(nrow(cv1$fold_metrics), 6L)
  expect_equal(nrow(cv1$predictions), 2L * nrow(dat$geno))
  expect_true(all(is.finite(cv1$predictions$predicted)))
  expect_true(all(cv1$fold_metrics$n_train + cv1$fold_metrics$n_test ==
                    nrow(dat$geno)))
  for (repeat_id in unique(cv1$predictions[["repeat"]])) {
    rows <- cv1$predictions$sample_index[
      cv1$predictions[["repeat"]] == repeat_id
    ]
    expect_equal(sort(rows), seq_len(nrow(dat$geno)))
  }

  shifted <- dat$phenotype
  shifted[1:8] <- shifted[1:8] + 100
  cv_shifted <- rustgwas::cross_validate_gs(
    dat$geno, shifted, method = "rrblup", folds = 3L,
    repeats = 1L, seed = 19L, lambda = 1
  )
  expect_false(isTRUE(all.equal(cv1$predictions$predicted,
                                cv_shifted$predictions$predicted)))
})

test_that("plot functions work on a non-interactive device", {
  dat <- .paper_data()
  scan <- data.frame(
    marker = colnames(dat$geno),
    chromosome = rep(1:2, length.out = ncol(dat$geno)),
    position = seq_len(ncol(dat$geno)),
    p_value = c(0.001, 0.2, 0.04, 0.8, 0.03, 0.6, 0.5, 0.01)
  )
  path <- tempfile(fileext = ".pdf")
  grDevices::pdf(path, width = 5, height = 4)
  on.exit({
    if (grDevices::dev.cur() > 1) grDevices::dev.off()
    unlink(path)
  }, add = TRUE)
  manhattan <- rustgwas::plot_manhattan(
    scan, chromosome_col = "chromosome", position_col = "position"
  )
  qq <- rustgwas::plot_qq(scan)
  prediction <- rustgwas::plot_prediction(
    dat$phenotype, dat$phenotype + 0.1
  )
  grDevices::dev.off()
  expect_true(file.exists(path))
  expect_gt(file.info(path)$size, 0)
  expect_equal(nrow(manhattan), nrow(scan))
  expect_equal(nrow(qq), nrow(scan))
  expect_equal(nrow(prediction$metrics), 1L)
})

test_that("paper-analysis APIs reject invalid inputs", {
  dat <- .paper_data()
  expect_error(rustgwas::pca_genotype(dat$geno, n_components = 0L))
  expect_error(rustgwas::pca_genotype(dat$geno, n_components = ncol(dat$geno) + 1L))
  expect_error(rustgwas::gwas_mlm(dat$geno, dat$phenotype[-1L]))
  expect_error(rustgwas::gwas_mlm(dat$geno, dat$phenotype, K = diag(3)))
  expect_error(rustgwas::cross_validate_gs(
    dat$geno, dat$phenotype, folds = 1L, repeats = 1L
  ))
  expect_error(rustgwas::prediction_metrics(dat$phenotype, rep(1, 2)))
})

test_that("genotype table I/O is a lightweight paper-workflow round trip", {
  dat <- .paper_data()
  dat$geno[1L, 1L] <- NA_real_
  path <- tempfile(fileext = ".csv")
  on.exit(unlink(path), add = TRUE)
  rustgwas::write_genotype_table(dat$geno, path, sep = ",")
  restored <- rustgwas::read_genotype_table(path, sep = ",")
  expect_equal(unname(as.matrix(restored)), unname(dat$geno), tolerance = 0)
  expect_equal(dimnames(as.matrix(restored)), dimnames(dat$geno))
})
