test_that("geno_filter keeps markers that pass MAF and missingness thresholds", {
  geno <- cbind(
    keep = c(0, 1, 2, 1, 0, 2, 1, 0),
    low_maf = rep(0, 8),
    too_many_missing = c(0, 1, NA, NA, 2, 1, 0, 2)
  )
  filtered <- rustgwas::geno_filter(
    geno, maf_min = 0.20, call_rate_min = 0.80
  )

  expect_named(filtered, c("genotype", "keep", "qc"))
  expect_equal(filtered$keep, c(TRUE, FALSE, FALSE))
  expect_equal(filtered$genotype, geno[, "keep", drop = FALSE])
})

test_that("gwas_scan reports marker-specific complete-case counts", {
  geno <- cbind(
    causal = c(0, 1, 2, 0, 1, 2, 0, 1),
    missing = c(0, NA, 2, 0, 1, 2, NA, 1)
  )
  phenotype <- c(1, 2, 4, 1, 3, 5, 1, 3)
  result <- gwas_scan(geno, phenotype)

  expect_equal(result$n, c(8L, 6L))
})

test_that("gwas_scan q_value is the BH adjustment of p_value", {
  set.seed(42)
  geno <- cbind(
    causal = rep(0:2, length.out = 12L),
    nuisance = rep(c(0, 1, 2, 1), 3L),
    noise = c(0, 2, 1, 0, 1, 2, 0, 1, 2, 0, 1, 2)
  )
  phenotype <- 1.5 + 1.2 * geno[, "causal"] + rnorm(12L, sd = 0.25)
  result <- gwas_scan(geno, phenotype)

  expect_equal(result$q_value, stats::p.adjust(result$p_value, "BH"),
               tolerance = 1e-12)
  expect_true(all(result$q_value >= result$p_value | is.na(result$q_value)))
})

test_that("genotype table write and read preserve values and dimnames", {
  geno <- matrix(
    c(0, 1, NA, 2, 1, 0, 2, 1, 0, 2, 1, 0),
    nrow = 4L,
    dimnames = list(paste0("sample_", 1:4), paste0("marker_", 1:3))
  )
  path <- tempfile(fileext = ".tsv")
  on.exit(unlink(path), add = TRUE)

  rustgwas::write_genotype_table(geno, path)
  roundtrip <- as.matrix(rustgwas::read_genotype_table(path))

  expect_equal(dim(roundtrip), dim(geno))
  expect_equal(unname(roundtrip), unname(geno), tolerance = 0)
  expect_equal(dimnames(roundtrip), dimnames(geno))
})

test_that("VanRaden GRM satisfies symmetry, centering, and permutation invariants", {
  geno <- cbind(
    m1 = c(0, 1, 2, 0, 1, 2),
    m2 = c(0, 0, 1, 1, 2, 2),
    m3 = rep(1, 6),
    m4 = c(0, NA, 2, 1, 0, 2)
  )
  K <- kinship_vanraden(geno)

  expect_true(is.matrix(K))
  expect_equal(K, t(K), tolerance = 1e-12)
  expect_true(all(is.finite(K)))
  expect_lt(max(abs(rowSums(K))), 1e-12)

  permutation <- c(3L, 1L, 6L, 2L, 5L, 4L)
  expect_equal(
    kinship_vanraden(geno[permutation, , drop = FALSE]),
    K[permutation, permutation],
    tolerance = 1e-12
  )

  extended <- cbind(geno, monomorphic = 1, all_missing = NA_real_)
  expect_equal(kinship_vanraden(extended), K, tolerance = 1e-12)
})

test_that("GBLUP preserves train/test identity and omits missing phenotypes", {
  geno <- rbind(
    c(0, 0, 0), c(0, 1, 1), c(0, 2, 2),
    c(1, 0, 1), c(1, 1, 2), c(1, 2, 0)
  )
  colnames(geno) <- c("m1", "m2", "m3")
  rownames(geno) <- paste0("sample_", seq_len(nrow(geno)))
  phenotype <- c(1.0, 2.2, 3.1, 2.4, 3.6, 1.8)

  fit <- gblup(geno, phenotype, test_geno = geno, lambda = 0.5)
  fit_missing <- gblup(
    geno, replace(phenotype, c(2L, 5L), NA_real_),
    test_geno = geno, lambda = 0.5
  )

  expect_s3_class(fit, "rustgwas_gblup")
  expect_equal(fit$predictions, fit$fitted_values, tolerance = 1e-10)
  expect_equal(names(fit$fitted_values), rownames(geno))
  expect_equal(fit_missing$training_rows, c(1L, 3L, 4L, 6L))
  expect_length(fit_missing$predictions, nrow(geno))
  expect_true(all(is.finite(fit_missing$predictions)))
  expect_equal(fit_missing$intercept, mean(phenotype[-c(2L, 5L)]),
               tolerance = 1e-12)
})

test_that("GWAS marks n below three as non-estimable", {
  geno <- cbind(
    n_zero = c(NA, NA, NA, NA),
    n_one = c(0, NA, NA, NA),
    n_two = c(0, 1, NA, NA),
    estimable = c(0, 1, 2, 0)
  )
  phenotype <- c(1, 2, 4, 1)
  result <- gwas_scan(geno, phenotype)

  expect_equal(result$n, c(0L, 1L, 2L, 4L))
  expect_true(all(is.na(result$df[1:3])))
  expect_equal(result$df[[4L]], 2L)
})

test_that("perfect nonzero effects return signed Inf statistics and zero p-values", {
  genotype <- c(0, 1, 2, 0, 1, 2)
  geno <- cbind(positive = genotype, negative = 2 - genotype)
  phenotype <- 3 + 2 * genotype
  result <- gwas_scan(geno, phenotype)

  expect_equal(result$estimate, c(2, -2), tolerance = 1e-12)
  expect_equal(result$standard_error, c(0, 0), tolerance = 0)
  expect_equal(result$statistic, c(Inf, -Inf))
  expect_equal(result$p_value, c(0, 0))
  expect_equal(result$q_value, c(0, 0))
})
