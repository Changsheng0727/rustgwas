.qc_validate_hard_calls <- function(geno) {
  if (!is.matrix(geno) || !is.numeric(geno) || nrow(geno) == 0L ||
      ncol(geno) == 0L) {
    stop("`geno` must be a non-empty numeric sample-by-marker matrix.",
         call. = FALSE)
  }
  if (any(is.nan(geno)) || any(is.infinite(geno))) {
    stop("`geno` may contain only finite hard calls or NA.", call. = FALSE)
  }
  observed <- geno[!is.na(geno)]
  if (length(observed) > 0L && any(observed < 0 | observed > 2)) {
    stop("`geno` hard calls must be 0, 1, or 2.", call. = FALSE)
  }
  if (length(observed) > 0L &&
      any(abs(observed - round(observed)) > sqrt(.Machine$double.eps))) {
    stop("`geno` must contain diploid hard calls coded as 0, 1, or 2.",
         call. = FALSE)
  }
  storage.mode(geno) <- "double"
  geno
}

.qc_validate_optional_threshold <- function(value, name, lower, upper) {
  if (is.null(value)) {
    return(NULL)
  }
  if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
      !is.finite(value) || value < lower || value > upper) {
    stop(sprintf("`%s` must be NULL or one finite number in [%g, %g].",
                 name, lower, upper), call. = FALSE)
  }
  as.double(value)
}

.qc_sample_ids <- function(geno, sample_ids = NULL) {
  n <- nrow(geno)
  if (is.null(sample_ids)) {
    sample_ids <- rownames(geno)
    if (is.null(sample_ids)) {
      sample_ids <- paste0("sample_", seq_len(n))
    }
  }
  if (!is.character(sample_ids) || length(sample_ids) != n ||
      anyNA(sample_ids) || any(!nzchar(sample_ids)) ||
      anyDuplicated(sample_ids)) {
    stop("`sample_ids` must be unique, non-empty character labels.",
         call. = FALSE)
  }
  sample_ids
}

.qc_marker_ids <- function(geno) {
  marker_ids <- colnames(geno)
  if (is.null(marker_ids)) {
    marker_ids <- paste0("marker_", seq_len(ncol(geno)))
  }
  if (anyNA(marker_ids) || any(!nzchar(marker_ids)) ||
      anyDuplicated(marker_ids)) {
    stop("`geno` column names must be unique, non-empty marker labels.",
         call. = FALSE)
  }
  marker_ids
}

#' Compute sample-level genotype quality-control statistics.
#'
#' The function treats `geno` as a diploid dosage matrix with one row per
#' sample and one column per marker. A call is present when its value is not
#' `NA`. Heterozygosity is the fraction of called markers coded as dosage 1;
#' it is not computed over missing markers.
#'
#' @param geno Numeric sample-by-marker matrix containing diploid hard calls
#'   coded as 0, 1, or 2. `NA` is allowed. Fractional dosages are rejected.
#' @param sample_ids Optional character vector of unique sample labels. When
#'   omitted, unique row names are used; otherwise labels `sample_1`,
#'   `sample_2`, and so on are generated.
#' @param call_rate_min Optional lower threshold in `[0, 1]`. Samples below
#'   this threshold are flagged as outliers.
#' @param heterozygosity_min Optional lower threshold for the observed
#'   heterozygosity rate in `[0, 1]`.
#' @param heterozygosity_max Optional upper threshold for the observed
#'   heterozygosity rate in `[0, 1]`.
#' @return A data frame with one row per sample and columns `sample`,
#'   `n_called`, `n_missing`, `call_rate`, `missing_rate`,
#'   `n_heterozygous`, `heterozygosity_rate`, threshold pass flags,
#'   `is_outlier`, and `keep`. The result has class `rustgwas_sample_qc`.
#'   If a sample has no called markers, its heterozygosity rate is `NA`.
#' @details
#'   Without thresholds, `is_outlier` is always `FALSE` because the function
#'   reports statistics but does not infer an outlier rule. If a
#'   heterozygosity threshold is supplied, a sample with no called markers is
#'   flagged because its heterozygosity rate is undefined. Thresholds are
#'   evaluated independently and `is_outlier` is the negation of all active
#'   pass flags.
#' @examples
#' geno <- matrix(c(0, 1, NA, 2, 1, 1, 0, 2), nrow = 4, byrow = TRUE)
#' sample_qc(geno, call_rate_min = 0.75, heterozygosity_max = 0.8)
#' @export
sample_qc <- function(geno, sample_ids = NULL, call_rate_min = NULL,
                       heterozygosity_min = NULL,
                       heterozygosity_max = NULL) {
  geno <- .qc_validate_hard_calls(geno)
  sample_ids <- .qc_sample_ids(geno, sample_ids)
  call_rate_min <- .qc_validate_optional_threshold(
    call_rate_min, "call_rate_min", 0, 1
  )
  heterozygosity_min <- .qc_validate_optional_threshold(
    heterozygosity_min, "heterozygosity_min", 0, 1
  )
  heterozygosity_max <- .qc_validate_optional_threshold(
    heterozygosity_max, "heterozygosity_max", 0, 1
  )
  if (!is.null(heterozygosity_min) && !is.null(heterozygosity_max) &&
      heterozygosity_min > heterozygosity_max) {
    stop("`heterozygosity_min` must not exceed `heterozygosity_max`.",
         call. = FALSE)
  }

  n_called <- rowSums(!is.na(geno))
  n_missing <- ncol(geno) - n_called
  call_rate <- n_called / ncol(geno)
  n_heterozygous <- rowSums(!is.na(geno) & geno == 1)
  heterozygosity_rate <- rep(NA_real_, nrow(geno))
  has_calls <- n_called > 0L
  heterozygosity_rate[has_calls] <-
    n_heterozygous[has_calls] / n_called[has_calls]

  call_rate_pass <- rep(TRUE, nrow(geno))
  if (!is.null(call_rate_min)) {
    call_rate_pass <- call_rate >= call_rate_min
  }
  heterozygosity_pass <- rep(TRUE, nrow(geno))
  if (!is.null(heterozygosity_min)) {
    heterozygosity_pass <- heterozygosity_pass &
      !is.na(heterozygosity_rate) &
      heterozygosity_rate >= heterozygosity_min
  }
  if (!is.null(heterozygosity_max)) {
    heterozygosity_pass <- heterozygosity_pass &
      !is.na(heterozygosity_rate) &
      heterozygosity_rate <= heterozygosity_max
  }
  is_outlier <- !(call_rate_pass & heterozygosity_pass)

  result <- data.frame(
    sample = sample_ids,
    n_called = as.integer(n_called),
    n_missing = as.integer(n_missing),
    call_rate = as.double(call_rate),
    missing_rate = as.double(1 - call_rate),
    n_heterozygous = as.integer(n_heterozygous),
    heterozygosity_rate = as.double(heterozygosity_rate),
    call_rate_pass = as.logical(call_rate_pass),
    heterozygosity_pass = as.logical(heterozygosity_pass),
    is_outlier = as.logical(is_outlier),
    keep = as.logical(!is_outlier),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  rownames(result) <- NULL
  class(result) <- c("rustgwas_sample_qc", "data.frame")
  result
}

.qc_hwe_exact_p <- function(n_hom_ref, n_het, n_hom_alt) {
  n <- as.double(n_hom_ref + n_het + n_hom_alt)
  ref_alleles <- 2 * n_hom_ref + n_het
  alt_alleles <- 2 * n_hom_alt + n_het
  rare_is_ref <- ref_alleles <= alt_alleles
  rare_alleles <- min(ref_alleles, alt_alleles)
  rare_hom_observed <- if (rare_is_ref) n_hom_ref else n_hom_alt
  common_hom_observed <- if (rare_is_ref) n_hom_alt else n_hom_ref

  h_min <- as.integer(rare_alleles %% 2)
  h_max <- as.integer(min(rare_alleles, 2 * n - rare_alleles))
  heterozygotes <- seq.int(h_min, h_max, by = 2L)
  rare_hom <- (rare_alleles - heterozygotes) / 2
  common_hom <- n - rare_hom - heterozygotes

  total_alleles <- 2 * n
  log_denominator <- lgamma(total_alleles + 1) -
    lgamma(rare_alleles + 1) -
    lgamma(total_alleles - rare_alleles + 1)
  log_probability <- lgamma(n + 1) - lgamma(rare_hom + 1) -
    lgamma(heterozygotes + 1) - lgamma(common_hom + 1) +
    heterozygotes * log(2) - log_denominator

  observed_heterozygotes <- as.double(n_het)
  observed_rare_hom <- as.double(rare_hom_observed)
  observed_common_hom <- as.double(common_hom_observed)
  observed_log_probability <- lgamma(n + 1) -
    lgamma(observed_rare_hom + 1) -
    lgamma(observed_heterozygotes + 1) -
    lgamma(observed_common_hom + 1) +
    observed_heterozygotes * log(2) - log_denominator

  log_max <- max(log_probability)
  weights <- exp(log_probability - log_max)
  selected <- log_probability <= observed_log_probability + 1e-12
  p_value <- sum(weights[selected]) / sum(weights)
  min(max(as.double(p_value), 0), 1)
}

.qc_validate_min_called <- function(value) {
  if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
      !is.finite(value) || value < 2 ||
      abs(value - round(value)) > sqrt(.Machine$double.eps)) {
    stop("`min_called` must be one integer of at least 2.", call. = FALSE)
  }
  as.integer(value)
}

.qc_validate_p_adjust <- function(value) {
  if (!is.character(value) || length(value) != 1L || is.na(value) ||
      !(value %in% stats::p.adjust.methods)) {
    stop("`p_adjust` must be one method supported by stats::p.adjust().",
         call. = FALSE)
  }
  value
}

#' Test Hardy-Weinberg equilibrium for bi-allelic hard calls.
#'
#' Genotypes are interpreted as diploid dosages: 0 is homozygous reference,
#' 1 is heterozygous, and 2 is homozygous alternate. Missing calls are
#' removed independently for each marker. The test is applied to the pooled
#' sample and assumes unrelated diploid individuals from one randomly mating
#' population. Population structure, family relatedness, case-control
#' ascertainment, sex chromosomes, and non-diploid organisms require a
#' study-specific stratified or specialized HWE analysis.
#'
#' @param geno Numeric sample-by-marker matrix of diploid hard calls coded as
#'   0, 1, or 2. `NA` is allowed; fractional dosages are rejected.
#' @param method Test to use: `"exact"` for the conditional exact test of
#'   Wigginton et al. or `"chisq"` for the one-degree-of-freedom asymptotic
#'   chi-square test. The exact test is the default and is recommended for
#'   small samples or rare alleles.
#' @param min_called Minimum number of non-missing genotypes required for a
#'   marker to be tested. Must be an integer of at least 2. Markers below this
#'   threshold receive `NA` for the p-value and status `insufficient_n`.
#' @param chisq_min_expected For `method = "chisq"`, the minimum expected
#'   genotype count required by default. The conventional default is 5.
#' @param allow_small_chisq If `FALSE`, chi-square p-values are returned as
#'   `NA` when any nonzero expected genotype count is below
#'   `chisq_min_expected`. If `TRUE`, the asymptotic p-value is returned but
#'   the marker remains labelled `small_expected_counts`. This option has no
#'   effect for the exact test.
#' @param p_adjust Multiple-testing adjustment for the returned p-values.
#'   Use any method accepted by `stats::p.adjust()`, including `"none"`,
#'   `"BH"`, `"bonferroni"`, and `"holm"`.
#' @return A data frame with one row per marker and observed genotype counts,
#'   allele frequencies, HWE expected counts, test statistic, p-value,
#'   adjusted p-value, and a `status` column. The result has class
#'   `rustgwas_hwe`. Exact tests report `NA` for `statistic` and `df` because
#'   their null distribution is discrete and conditional. Monomorphic
#'   markers receive p-value 1 for either method. Markers with insufficient
#'   calls receive `NA` p-values. By default, chi-square tests with small
#'   expected counts also receive `NA` p-values rather than an unreliable
#'   asymptotic result.
#' @details
#'   The exact test conditions on the observed allele count and sums the
#'   probabilities of all genotype configurations no more likely than the
#'   observed configuration. It remains defined for rare alleles and small
#'   samples. The chi-square test is only asymptotically valid; with the
#'   default `allow_small_chisq = FALSE`, it is deliberately withheld when
#'   any nonzero expected cell is below `chisq_min_expected`. Applying a
#'   pooled HWE test to structured populations can produce Wahlund-effect
#'   departures and should not be used as an unconditional genome-wide filter.
#' @examples
#' geno <- matrix(c(0, 0, 1, 1, 2, 2, NA, 1), nrow = 4, byrow = TRUE)
#' hwe_test(geno, method = "exact")
#' @export
hwe_test <- function(geno, method = c("exact", "chisq"), min_called = 2L,
                     chisq_min_expected = 5, allow_small_chisq = FALSE,
                     p_adjust = "none") {
  geno <- .qc_validate_hard_calls(geno)
  method <- match.arg(method)
  min_called <- .qc_validate_min_called(min_called)
  if (!is.numeric(chisq_min_expected) ||
      length(chisq_min_expected) != 1L || is.na(chisq_min_expected) ||
      !is.finite(chisq_min_expected) || chisq_min_expected <= 0) {
    stop("`chisq_min_expected` must be one positive finite number.",
         call. = FALSE)
  }
  chisq_min_expected <- as.double(chisq_min_expected)
  if (!is.logical(allow_small_chisq) || length(allow_small_chisq) != 1L ||
      is.na(allow_small_chisq)) {
    stop("`allow_small_chisq` must be TRUE or FALSE.", call. = FALSE)
  }
  p_adjust <- .qc_validate_p_adjust(p_adjust)
  marker_ids <- .qc_marker_ids(geno)
  n_markers <- ncol(geno)

  n_called <- integer(n_markers)
  n_hom_ref <- integer(n_markers)
  n_het <- integer(n_markers)
  n_hom_alt <- integer(n_markers)
  ref_frequency <- alt_frequency <- rep(NA_real_, n_markers)
  expected_hom_ref <- expected_het <- expected_hom_alt <-
    rep(NA_real_, n_markers)
  expected_min <- rep(NA_real_, n_markers)
  statistic <- rep(NA_real_, n_markers)
  df <- rep(NA_integer_, n_markers)
  p_value <- rep(NA_real_, n_markers)
  status <- rep("insufficient_n", n_markers)

  for (j in seq_len(n_markers)) {
    calls <- geno[, j]
    calls <- calls[!is.na(calls)]
    n <- length(calls)
    n_called[j] <- as.integer(n)
    if (n > 0L) {
      counts <- tabulate(as.integer(calls) + 1L, nbins = 3L)
      n_hom_ref[j] <- counts[[1L]]
      n_het[j] <- counts[[2L]]
      n_hom_alt[j] <- counts[[3L]]
    }
    if (n < min_called) {
      next
    }

    p <- (2 * n_hom_ref[j] + n_het[j]) / (2 * n)
    q <- 1 - p
    ref_frequency[j] <- p
    alt_frequency[j] <- q
    expected <- n * c(p^2, 2 * p * q, q^2)
    expected_hom_ref[j] <- expected[[1L]]
    expected_het[j] <- expected[[2L]]
    expected_hom_alt[j] <- expected[[3L]]
    positive_expected <- expected > 0
    expected_min[j] <- min(expected)

    monomorphic <- n_hom_ref[j] == n || n_hom_alt[j] == n
    if (monomorphic) {
      p_value[j] <- 1
      status[j] <- "monomorphic"
      if (method == "chisq") {
        statistic[j] <- 0
        df[j] <- 1L
      }
      next
    }

    if (method == "exact") {
      p_value[j] <- .qc_hwe_exact_p(
        n_hom_ref[j], n_het[j], n_hom_alt[j]
      )
      status[j] <- "ok"
      next
    }

    statistic[j] <- sum((c(n_hom_ref[j], n_het[j], n_hom_alt[j]) -
                           expected)^2 / expected,
                        na.rm = TRUE)
    df[j] <- 1L
    small_expected <- any(positive_expected & expected < chisq_min_expected)
    if (small_expected && !isTRUE(allow_small_chisq)) {
      status[j] <- "small_expected_counts"
      next
    }
    p_value[j] <- stats::pchisq(statistic[j], df = 1L, lower.tail = FALSE)
    status[j] <- if (small_expected) {
      "small_expected_counts"
    } else {
      "ok"
    }
  }

  p_adjusted <- stats::p.adjust(p_value, method = p_adjust)
  result <- data.frame(
    marker = marker_ids,
    n_called = n_called,
    n_hom_ref = n_hom_ref,
    n_heterozygous = n_het,
    n_hom_alt = n_hom_alt,
    ref_allele_frequency = ref_frequency,
    alt_allele_frequency = alt_frequency,
    expected_hom_ref = expected_hom_ref,
    expected_heterozygous = expected_het,
    expected_hom_alt = expected_hom_alt,
    expected_min = expected_min,
    statistic = statistic,
    df = df,
    method = rep(method, n_markers),
    p_value = p_value,
    p_adjusted = p_adjusted,
    status = status,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  rownames(result) <- NULL
  class(result) <- c("rustgwas_hwe", "data.frame")
  result
}
