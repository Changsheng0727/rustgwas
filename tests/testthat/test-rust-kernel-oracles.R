test_that("marker QC follows the sample-by-marker column-major contract", {
  geno <- cbind(
    missing = c(0, 1, 2, NA_real_, 1),
    all_missing = rep(NA_real_, 5),
    monomorphic = rep(2, 5),
    mixed = c(0, 2, 1, 0, 2)
  )

  result <- as.data.frame(rustgwas:::marker_qc_rust(geno),
                          stringsAsFactors = FALSE)
  called <- colSums(!is.na(geno))
  allele_frequency <- colSums(geno, na.rm = TRUE) / (2 * called)
  allele_frequency[called == 0L] <- NA_real_
  maf <- pmin(allele_frequency, 1 - allele_frequency)
  heterozygosity <- colSums(geno == 1, na.rm = TRUE) / called
  heterozygosity[called == 0L] <- NA_real_

  expect_equal(result$n_called, as.integer(called))
  expect_equal(result$call_rate, unname(called / nrow(geno)),
               tolerance = 1e-15)
  expect_equal(result$allele_frequency, unname(allele_frequency),
               tolerance = 1e-15)
  expect_equal(result$maf, unname(maf), tolerance = 1e-15)
  expect_equal(result$heterozygosity, unname(heterozygosity),
               tolerance = 1e-15)
  expect_equal(result$n_called, c(4L, 0L, 5L, 5L))
  expect_true(is.na(result$allele_frequency[[2L]]))
  expect_true(is.na(result$maf[[2L]]))
  expect_true(is.na(result$heterozygosity[[2L]]))
})

test_that("VanRaden GRM matches a base R oracle with unusable markers", {
  geno <- cbind(
    polymorphic = c(0, 1, 2, 1, 0),
    missing = c(0, NA_real_, 2, 1, 0),
    monomorphic = rep(1, 5),
    all_missing = rep(NA_real_, 5),
    zero = rep(0, 5)
  )

  result <- as.matrix(rustgwas:::vanraden_grm_rust(geno))
  frequency <- colSums(geno, na.rm = TRUE) /
    (2 * colSums(!is.na(geno)))
  usable <- is.finite(frequency) &
    2 * frequency * (1 - frequency) > 1e-12
  for (j in seq_len(ncol(geno))) {
    called <- !is.na(geno[, j])
    centered <- geno[, j]
    centered[!called] <- 2 * frequency[[j]]
    centered <- centered - 2 * frequency[[j]]
    usable[j] <- usable[j] && sum(centered[called]^2) > 1e-12
  }
  centered <- geno[, usable, drop = FALSE]
  means <- 2 * frequency[usable]
  for (j in seq_len(ncol(centered))) {
    missing <- is.na(centered[, j])
    if (any(missing)) centered[missing, j] <- means[[j]]
    centered[, j] <- centered[, j] - means[[j]]
  }
  denominator <- sum(2 * frequency[usable] * (1 - frequency[usable]))
  expected <- tcrossprod(centered) / denominator

  expect_equal(dim(result), c(nrow(geno), nrow(geno)))
  expect_equal(result, expected, tolerance = 1e-12)
  expect_equal(result, t(result), tolerance = 1e-12)
  expect_true(all(is.finite(result)))
})

test_that("Rust single-marker GWAS matches lm including marker missingness", {
  geno <- cbind(
    marker_a = c(0, 1, 2, 0, 1, 2, 1, 0),
    marker_b = c(2, 2, 1, 0, 1, 0, 2, 1),
    marker_missing = c(0, 1, NA_real_, 2, 1, 0, NA_real_, 2),
    monomorphic = rep(1, 8),
    all_missing = rep(NA_real_, 8)
  )
  phenotype <- c(1.2, 2.1, 4.1, 1.0, 2.8, 3.5, 2.5, 1.4)

  result <- as.data.frame(
    rustgwas:::gwas_linear_rust(geno, phenotype),
    stringsAsFactors = FALSE
  )
  expect_equal(result$n, c(8L, 8L, 6L, 8L, 0L))

  for (j in seq_len(3L)) {
    complete <- !is.na(geno[, j])
    x <- geno[complete, j]
    y <- phenotype[complete]
    fit <- stats::lm(y ~ x)
    coefficients <- summary(fit)$coefficients
    expected <- coefficients[2L, c("Estimate", "Std. Error", "t value")]
    expect_equal(result$beta[[j]], unname(expected[["Estimate"]]),
                 tolerance = 1e-12)
    expect_equal(result$standard_error[[j]],
                 unname(expected[["Std. Error"]]), tolerance = 1e-12)
    expect_equal(result$statistic[[j]], unname(expected[["t value"]]),
                 tolerance = 1e-12)
    expect_equal(result$df[[j]], as.integer(length(y) - 2L))
  }
  expect_true(all(is.na(result$beta[4:5])))
  expect_true(all(is.na(result$standard_error[4:5])))
  expect_true(all(is.na(result$statistic[4:5])))
  expect_equal(result$df[[4L]], 6L)
  expect_true(is.na(result$df[[5L]]))
})

test_that("cross-GRM is test-by-train for rectangular and non-symmetric square inputs", {
  train <- rbind(
    c(0, 0, 1, NA_real_),
    c(1, 2, 1, NA_real_),
    c(2, 1, 1, NA_real_)
  )
  colnames(train) <- paste0("m", seq_len(ncol(train)))
  test_rect <- rbind(
    c(2, 0, 1, NA_real_),
    c(NA_real_, 2, 1, NA_real_)
  )
  colnames(test_rect) <- colnames(train)
  test_square <- rbind(
    c(2, 0, 1, NA_real_),
    c(0, 2, 1, NA_real_),
    c(1, 0, 1, NA_real_)
  )
  colnames(test_square) <- colnames(train)

  cross_oracle <- function(train, test) {
    frequency <- colSums(train, na.rm = TRUE) /
      (2 * colSums(!is.na(train)))
    usable <- vapply(seq_len(ncol(train)), function(j) {
      if (!is.finite(frequency[[j]]) ||
          2 * frequency[[j]] * (1 - frequency[[j]]) <= 1e-12) {
        return(FALSE)
      }
      called <- !is.na(train[, j])
      centered <- train[called, j] - 2 * frequency[[j]]
      sum(centered^2) > 1e-12
    }, logical(1L))
    train_centered <- train[, usable, drop = FALSE]
    test_centered <- test[, usable, drop = FALSE]
    means <- 2 * frequency[usable]
    for (j in seq_along(means)) {
      missing_train <- is.na(train_centered[, j])
      missing_test <- is.na(test_centered[, j])
      if (any(missing_train)) train_centered[missing_train, j] <- means[[j]]
      if (any(missing_test)) test_centered[missing_test, j] <- means[[j]]
      train_centered[, j] <- train_centered[, j] - means[[j]]
      test_centered[, j] <- test_centered[, j] - means[[j]]
    }
    denominator <- sum(2 * frequency[usable] * (1 - frequency[usable]))
    tcrossprod(test_centered, train_centered) / denominator
  }

  rectangular <- as.matrix(rustgwas:::cross_grm_rust(train, test_rect))
  square <- as.matrix(rustgwas:::cross_grm_rust(train, test_square))

  expect_equal(dim(rectangular), c(2L, 3L))
  expect_equal(rectangular, cross_oracle(train, test_rect), tolerance = 1e-12)
  expect_equal(dim(square), c(3L, 3L))
  expect_equal(square, cross_oracle(train, test_square), tolerance = 1e-12)
  expect_false(isTRUE(all.equal(square, t(square))))
})
