.workflow_data <- function(seed = 20260807L) {
  set.seed(seed)
  geno <- matrix(rbinom(48L * 16L, 2L, 0.35), nrow = 48L)
  rownames(geno) <- paste0("sample_", seq_len(nrow(geno)))
  colnames(geno) <- paste0("m", seq_len(ncol(geno)))
  phenotype <- 1 + geno[, 2L] - 0.6 * geno[, 7L] + rnorm(nrow(geno))
  list(geno = geno, phenotype = phenotype)
}

test_that("sample QC and HWE report paper-level quality statistics", {
  geno <- cbind(
    hwe = c(0, 0, 0, 1, 1, 1, 1, 2, 2, 2),
    monomorphic = rep(0, 10),
    missing = c(0, 1, 2, rep(NA_real_, 7))
  )
  rownames(geno) <- paste0("s", seq_len(nrow(geno)))

  samples <- rustgwas::sample_qc(geno, call_rate_min = 0.5)
  hwe <- rustgwas::hwe_test(geno, method = "exact", p_adjust = "BH")

  expect_s3_class(samples, "rustgwas_sample_qc")
  expect_equal(samples$missing_rate, unname(rowMeans(is.na(geno))))
  expect_equal(samples$keep, samples$call_rate >= 0.5)
  expect_s3_class(hwe, "rustgwas_hwe")
  expect_equal(hwe$marker, colnames(geno))
  expect_equal(hwe$status[hwe$marker == "monomorphic"], "monomorphic")
  expect_equal(hwe$p_value[hwe$marker == "monomorphic"], 1)
  expect_equal(hwe$expected_min[hwe$marker == "monomorphic"], 0)
  expect_true(all(hwe$p_value >= 0 & hwe$p_value <= 1, na.rm = TRUE))
})

test_that("LD pruning and clumping remove correlated secondary markers", {
  geno <- cbind(
    lead = rep(0:2, 4),
    duplicate = rep(0:2, 4),
    independent = rep(c(0, 2), 6)
  )
  colnames(geno) <- c("lead", "duplicate", "independent")

  pruned <- rustgwas::ld_prune(
    geno, window_size = 3L, step = 1L, r2_threshold = 0.9
  )
  association <- data.frame(
    marker = colnames(geno),
    chr = 1,
    pos = c(1, 2, 100),
    p_value = c(1e-8, 1e-6, 0.01)
  )
  clumped <- rustgwas::ld_clump(
    association, geno, chr_col = "chr", pos_col = "pos",
    p_col = "p_value", window_size = 10, r2_threshold = 0.9
  )

  expect_s3_class(pruned, "rustgwas_ld_prune")
  expect_equal(pruned$keep, c(TRUE, FALSE, TRUE))
  expect_s3_class(clumped, "rustgwas_ld_clump")
  expect_equal(clumped$index, c(1L, 3L))
})

test_that("profile REML returns finite bounded variance components", {
  dat <- .workflow_data()
  K <- rustgwas::kinship_vanraden(dat$geno)
  fit <- rustgwas::heritability_reml(
    dat$phenotype, K = K, grid_size = 41L
  )

  expect_s3_class(fit, "rustgwas_heritability")
  expect_true(is.finite(fit$h2))
  expect_gte(fit$h2, 0)
  expect_lte(fit$h2, 1)
  expect_gte(fit$sigma_g2, 0)
  expect_gte(fit$sigma_e2, 0)
  expect_true(is.finite(fit$logLik))
  expect_equal(sum(fit$estimates[1:2]), fit$total_variance,
               tolerance = 1e-8)
})

test_that("PLINK BED decoding makes the counted allele explicit", {
  bed <- tempfile(fileext = ".bed")
  on.exit(unlink(bed), add = TRUE)
  writeBin(as.raw(c(108, 27, 1, 228, 0, 75, 3)), bed)

  a1 <- rustgwas::read_plink_bed(
    bed, n_samples = 5L, n_markers = 2L, allele = "A1"
  )
  a2 <- rustgwas::read_plink_bed(
    bed, n_samples = 5L, n_markers = 2L, allele = "A2"
  )
  expected_a1 <- matrix(
    c(2, NA, 1, 0, 2, 0, 1, 2, NA, 0), nrow = 5L
  )

  expect_equal(as.vector(a1), as.vector(expected_a1))
  expect_equal(as.vector(a2), as.vector(2 - expected_a1))
  expect_identical(attr(a1, "coded_allele"), "A1")
  expect_identical(attr(a2, "coded_allele"), "A2")
})

test_that("VCF decoding preserves sample order and rejects phased calls", {
  path <- tempfile(fileext = ".vcf")
  on.exit(unlink(path), add = TRUE)
  writeLines(c(
    "##fileformat=VCFv4.2",
    paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER",
            "INFO", "FORMAT", "s1", "s2"), collapse = "\t"),
    paste(c("1", "10", "rs1", "A", "G", ".", "PASS", ".", "GT",
            "0/1", "1/1"), collapse = "\t")
  ), path)
  geno <- rustgwas::read_vcf_genotype(path, samples = c("s2", "s1"))

  expect_equal(as.vector(geno), c(2, 1))
  expect_equal(rownames(geno), c("s2", "s1"))

  lines <- readLines(path)
  lines[[3L]] <- sub("0/1", "0|1", lines[[3L]], fixed = TRUE)
  writeLines(lines, path)
  expect_error(rustgwas::read_vcf_genotype(path), "phased")
})

test_that("square cross-GRM predictions retain test-by-train orientation", {
  train <- rbind(c(0, 0, 2), c(0, 1, 1), c(2, 2, 0))
  test <- rbind(c(2, 0, 0), c(1, 2, 0), c(0, 2, 2))
  colnames(train) <- colnames(test) <- paste0("m", 1:3)
  phenotype <- c(1, 2, 4)
  lambda <- 0.7

  fit <- rustgwas::gblup(
    train, phenotype, test_geno = test, lambda = lambda
  )
  K_train <- as.matrix(rustgwas:::vanraden_grm_rust(train))
  K_cross <- as.matrix(rustgwas:::cross_grm_rust(train, test))
  alpha <- solve(
    K_train + diag(lambda, nrow(train)),
    phenotype - mean(phenotype)
  )
  expected <- mean(phenotype) + drop(K_cross %*% alpha)

  expect_false(isTRUE(all.equal(K_cross, t(K_cross))))
  expect_equal(fit$predictions, expected, tolerance = 1e-10)
})

test_that("paper bundle writes a reproducible manifest and protects outputs", {
  path <- tempfile("rustgwas-paper-")
  on.exit(unlink(path, recursive = TRUE), add = TRUE)
  manifest <- rustgwas::export_paper_bundle(
    list(qc = data.frame(marker = "m1", call_rate = 1),
         model = list(predictions = c(1.2, 1.4))),
    path,
    parameters = list(seed = 42L, folds = 5L)
  )

  expect_s3_class(manifest, "rustgwas_paper_manifest")
  expect_true(file.exists(file.path(path, "manifest.csv")))
  expect_true(file.exists(file.path(path, "sessionInfo.txt")))
  expect_error(
    rustgwas::export_paper_bundle(list(x = 1), path),
    "overwrite"
  )
})
