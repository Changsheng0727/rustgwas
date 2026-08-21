write_plink_test_bed <- function(genotype, path) {
  stopifnot(is.matrix(genotype))
  encoded <- c("0" = 3L, "1" = 2L, "2" = 0L)
  bytes <- raw()
  for (j in seq_len(ncol(genotype))) {
    dosage <- genotype[, j]
    codes <- ifelse(is.na(dosage), 1L, encoded[as.character(dosage)])
    for (start in seq.int(1L, length(codes), by = 4L)) {
      block <- codes[start:min(start + 3L, length(codes))]
      packed <- sum(bitwShiftL(block, 2L * (seq_along(block) - 1L)))
      bytes <- c(bytes, as.raw(packed))
    }
  }
  writeBin(c(as.raw(c(108L, 27L, 1L)), bytes), path)
}

test_that("standard BIM metadata follows matrix IDs, order, and counted allele", {
  bed <- tempfile(fileext = ".bed")
  on.exit(unlink(bed), add = TRUE)
  genotype <- rbind(c(0, 2), c(1, NA), c(2, 0))
  write_plink_test_bed(genotype, bed)
  bim <- data.frame(
    V1 = c("2", "1"), V2 = c("rs_second", "rs_first"),
    V3 = c("0", "0"), V4 = c("202", "101"),
    V5 = c("G", "A"), V6 = c("T", "C"),
    stringsAsFactors = FALSE
  )
  fam <- data.frame(V1 = c("fam_b", "fam_a", "fam_c"),
                    V2 = c("sample_b", "sample_a", "sample_c"),
                    stringsAsFactors = FALSE)

  a1 <- rustgwas::read_plink_bed(bed, bim = bim, fam = fam, allele = "A1")
  map_a1 <- attr(a1, "marker_map")
  expect_identical(rownames(a1), fam$V2)
  expect_identical(colnames(a1), bim$V2)
  expect_identical(map_a1$marker, colnames(a1))
  expect_identical(map_a1$chromosome, bim$V1)
  expect_identical(map_a1$position, bim$V4)
  expect_identical(map_a1$a1, bim$V5)
  expect_identical(map_a1$a2, bim$V6)
  expect_identical(map_a1$coded_allele, bim$V5)
  expect_identical(map_a1$other_allele, bim$V6)
  expect_identical(attr(a1, "coded_allele"), "A1")

  a2 <- rustgwas::read_plink_bed(bed, bim = bim, fam = fam, allele = "A2")
  map_a2 <- attr(a2, "marker_map")
  expect_identical(map_a2$marker, colnames(a2))
  expect_identical(map_a2$coded_allele, bim$V6)
  expect_identical(map_a2$other_allele, bim$V5)
  expect_identical(attr(a2, "coded_allele"), "A2")
})

test_that("BIM metadata validates alleles and preserves short-BIM compatibility", {
  bed <- tempfile(fileext = ".bed")
  on.exit(unlink(bed), add = TRUE)
  write_plink_test_bed(matrix(c(0, 1), ncol = 1L), bed)
  standard_bim <- data.frame(
    V1 = c("1"), V2 = c("rs1"), V3 = c("0"), V4 = c("10"),
    V5 = c("A"), V6 = c("G"), stringsAsFactors = FALSE
  )
  duplicate_bim <- rbind(standard_bim, transform(standard_bim, V4 = "20"))
  duplicate_bed <- tempfile(fileext = ".bed")
  on.exit(unlink(duplicate_bed), add = TRUE)
  write_plink_test_bed(matrix(c(0, 1, 2, 0), ncol = 2L), duplicate_bed)

  expect_error(
    rustgwas::read_plink_bed(duplicate_bed, bim = duplicate_bim, n_samples = 2L),
    "unique"
  )
  expect_error(
    rustgwas::read_plink_bed(bed, bim = transform(standard_bim, V5 = ""),
                             n_samples = 2L),
    "A1 and A2"
  )
  expect_error(
    rustgwas::read_plink_bed(bed, bim = transform(standard_bim, V6 = NA_character_),
                             n_samples = 2L),
    "A1 and A2"
  )
  short_bim <- standard_bim[, 1:2]
  compatible <- rustgwas::read_plink_bed(bed, bim = short_bim, n_samples = 2L)
  expect_null(attr(compatible, "marker_map"))
  expect_identical(attr(compatible, "coded_allele"), "A1")
})

test_that("PLINK BED decoding respects padding for partial final bytes", {
  for (n_samples in c(1L, 2L, 3L, 5L, 7L)) {
    bed <- tempfile(fileext = ".bed")
    on.exit(unlink(bed), add = TRUE)
    expected <- c(0, 1, 2, NA_real_, 2, 1, 0)[seq_len(n_samples)]
    write_plink_test_bed(matrix(expected, ncol = 1L), bed)
    observed <- rustgwas::read_plink_bed(
      bed, n_samples = n_samples, n_markers = 1L, allele = "A1"
    )
    expect_equal(as.vector(observed), expected,
                 info = paste("n_samples =", n_samples))
  }
})
