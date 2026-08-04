test_that("geno_qc returns exact deterministic marker statistics", {
  geno <- cbind(
    m1 = c(0, 1, 2, 1, 0),
    m2 = c(0, NA, 2, 1, 0),
    m3 = rep(1, 5),
    m4 = rep(NA_real_, 5)
  )

  qc <- geno_qc(geno)

  expect_s3_class(qc, "data.frame")
  expect_equal(qc$marker, colnames(geno))
  expect_equal(qc$call_rate, c(1, 4 / 5, 1, 0), tolerance = 1e-12)
  expect_equal(qc$missing_rate, c(0, 1 / 5, 0, 1), tolerance = 1e-12)
  expect_equal(qc$allele_frequency, c(0.4, 0.375, 0.5, NA_real_), tolerance = 1e-12)
  expect_equal(qc$maf, c(0.4, 0.375, 0.5, NA_real_), tolerance = 1e-12)
})

test_that("kinship_vanraden handles missing data and is symmetric and finite", {
  geno <- cbind(
    m1 = c(0, 1, 2, 1, 0),
    m2 = c(0, NA, 2, 1, 0),
    m3 = rep(1, 5),
    m4 = rep(NA_real_, 5)
  )

  grm <- kinship_vanraden(geno)
  p <- c(0.4, 0.375, 0.5, NA_real_)
  imputed <- geno
  imputed[is.na(imputed)] <- rep(2 * p, each = nrow(geno))[is.na(imputed)]
  centered <- sweep(imputed, 2, 2 * p, "-")
  centered[, 3:4] <- 0
  expected <- tcrossprod(centered[, 1:2]) /
    (2 * sum(p[1:2] * (1 - p[1:2])))

  expect_true(is.matrix(grm))
  expect_equal(dim(grm), c(nrow(geno), nrow(geno)))
  expect_equal(grm, t(grm), tolerance = 1e-12)
  expect_true(all(is.finite(grm)))
  expect_equal(grm, expected, tolerance = 1e-10)
})

test_that("gwas_scan finds the causal marker with correct p-value and df", {
  n <- 12L
  causal <- rep(0:2, each = 4)
  other <- rep(c(0, 1, 2, 1), 3)
  geno <- cbind(causal = causal, other = other)
  phenotype <- 2 + 1.5 * causal + c(-0.4, 0.2, 0.1, -0.1,
                                    0.3, -0.2, 0.05, -0.15,
                                    -0.25, 0.1, 0.2, -0.05)

  result <- gwas_scan(geno, phenotype)
  reference <- summary(lm(phenotype ~ causal))$coefficients
  causal_row <- result[result$marker == "causal", , drop = FALSE]

  expect_s3_class(result, "rustgwas_gwas")
  expect_equal(result$marker[which.min(result$p_value)], "causal")
  expect_equal(causal_row$estimate, unname(reference["causal", "Estimate"]),
               tolerance = 1e-12)
  expect_equal(causal_row$df, n - 2L)
  expect_equal(causal_row$p_value, unname(reference["causal", "Pr(>|t|)"]),
               tolerance = 1e-10)
})

test_that("gwas_scan adjusts for covariates and retains residual df", {
  n <- 12L
  causal <- rep(0:2, each = 4)
  covariate <- c(-2, -1, 0, 1, -1.5, -0.5, 0.5, 1.5, -1.2, -0.2, 0.8, 1.8)
  geno <- cbind(causal = causal, nuisance = rep(c(0, 1, 2, 1), 3))
  phenotype <- 3 + 1.2 * causal + 2 * covariate +
    c(-0.3, 0.1, 0.2, -0.2, 0.15, -0.1, 0.05, -0.05,
      -0.2, 0.25, 0.1, -0.15)

  result <- gwas_scan(geno, phenotype, covariates = covariate)
  reference <- summary(lm(phenotype ~ causal + covariate))$coefficients
  causal_row <- result[result$marker == "causal", , drop = FALSE]

  expect_equal(result$marker[which.min(result$p_value)], "causal")
  expect_equal(causal_row$df, n - 3L)
  expect_equal(causal_row$estimate, unname(reference["causal", "Estimate"]),
               tolerance = 1e-10)
  expect_equal(causal_row$p_value, unname(reference["causal", "Pr(>|t|)"]),
               tolerance = 1e-8)
})

test_that("gblup produces train/test predictions and cross-GRM identity", {
  train_geno <- rbind(
    c(0, 0, 0), c(0, 1, 1), c(0, 2, 2),
    c(1, 0, 1), c(1, 1, 2), c(1, 2, 0)
  )
  colnames(train_geno) <- c("m1", "m2", "m3")
  phenotype <- c(1.0, 2.2, 3.1, 2.4, 3.6, 1.8)
  lambda <- 0.5

  fitted <- gblup(train_geno, phenotype, lambda = lambda)
  same_samples <- gblup(
    train_geno, phenotype, test_geno = train_geno, lambda = lambda
  )
  test_geno <- train_geno[c(2L, 5L), , drop = FALSE]
  predicted <- gblup(
    train_geno, phenotype, test_geno = test_geno, lambda = lambda
  )

  expect_s3_class(fitted, "rustgwas_gblup")
  expect_length(fitted$fitted_values, nrow(train_geno))
  expect_null(fitted$predictions)
  expect_true(all(is.finite(fitted$fitted_values)))
  expect_equal(same_samples$predictions, fitted$fitted_values, tolerance = 1e-10)
  expect_length(predicted$predictions, nrow(test_geno))
  expect_true(all(is.finite(predicted$predictions)))
  expect_equal(predicted$predictions, fitted$fitted_values[c(2L, 5L)],
               tolerance = 1e-10)
})

test_that("analysis APIs reject invalid genotypes and marker mismatches", {
  geno <- matrix(c(0, 1, 2, 1, 0, 2), nrow = 3)
  colnames(geno) <- c("m1", "m2")

  expect_error(geno_qc(replace(geno, 1, 2.5)), "between 0 and 2")
  expect_error(geno_qc(replace(geno, 1, Inf)), "finite")
  expect_error(gwas_scan(geno, c(1, 2)), "one value per sample")
  expect_error(
    gblup(geno, 1:3, test_geno = geno[, c("m2", "m1"), drop = FALSE]),
    "same markers in the same order"
  )
})
