set.seed(1)
suppressPackageStartupMessages(library(rustgwas))

n <- 500L
p <- 2000L
freq <- runif(p, 0.05, 0.5)
geno <- vapply(freq, function(x) rbinom(n, 2L, x), numeric(n))
colnames(geno) <- paste0("marker_", seq_len(p))
phenotype <- 0.8 * geno[, 20L] - 0.5 * geno[, 700L] + rnorm(n)

elapsed <- function(fun, repetitions = 3L) {
  unname(stats::median(replicate(
    repetitions, system.time(fun())[["elapsed"]]
  )))
}

base_qc_fun <- function(x) {
  called <- colSums(!is.na(x))
  af <- colSums(x, na.rm = TRUE) / (2 * called)
  data.frame(
    call_rate = called / nrow(x),
    allele_frequency = af,
    maf = pmin(af, 1 - af),
    heterozygosity = colSums(x == 1, na.rm = TRUE) / called
  )
}

base_grm_fun <- function(x) {
  af <- colMeans(x, na.rm = TRUE) / 2
  centered <- sweep(x, 2L, 2 * af, "-")
  centered[is.na(centered)] <- 0
  variable <- colSums(centered^2) > 0
  tcrossprod(centered[, variable, drop = FALSE]) /
    (2 * sum(af[variable] * (1 - af[variable])))
}

base_gwas_fun <- function(x, y) {
  out <- matrix(
    NA_real_, nrow = ncol(x), ncol = 4L,
    dimnames = list(colnames(x), c("estimate", "se", "statistic", "p_value"))
  )
  for (j in seq_len(ncol(x))) {
    fit <- stats::lm.fit(cbind(1, x[, j]), y)
    df <- nrow(x) - 2L
    ssx <- sum((x[, j] - mean(x[, j]))^2)
    sse <- sum(fit$residuals^2)
    se <- sqrt((sse / df) / ssx)
    statistic <- fit$coefficients[[2L]] / se
    out[j, ] <- c(
      fit$coefficients[[2L]], se, statistic,
      2 * stats::pt(-abs(statistic), df = df)
    )
  }
  out
}

# Warm up the compiled path so dynamic-library initialization is not timed.
invisible(geno_qc(geno))
invisible(kinship_vanraden(geno))
invisible(gwas_scan(geno, phenotype))

rust_qc_value <- geno_qc(geno)
rust_grm_value <- kinship_vanraden(geno)
rust_gwas_value <- gwas_scan(geno, phenotype)
base_qc_value <- base_qc_fun(geno)
base_grm_value <- base_grm_fun(geno)
base_gwas_value <- base_gwas_fun(geno, phenotype)

max_abs <- function(x, y) max(abs(x - y), na.rm = TRUE)
qc_error <- max(
  max_abs(rust_qc_value$call_rate, base_qc_value$call_rate),
  max_abs(rust_qc_value$allele_frequency, base_qc_value$allele_frequency),
  max_abs(rust_qc_value$maf, base_qc_value$maf),
  max_abs(rust_qc_value$heterozygosity, base_qc_value$heterozygosity)
)
grm_error <- max_abs(rust_grm_value, base_grm_value)
gwas_error <- max(
  max_abs(rust_gwas_value$estimate, base_gwas_value[, "estimate"]),
  max_abs(rust_gwas_value$standard_error, base_gwas_value[, "se"]),
  max_abs(rust_gwas_value$statistic, base_gwas_value[, "statistic"]),
  max_abs(rust_gwas_value$p_value, base_gwas_value[, "p_value"])
)

rust_seconds <- c(
  QC = elapsed(function() geno_qc(geno)),
  `VanRaden GRM` = elapsed(function() kinship_vanraden(geno)),
  `linear GWAS` = elapsed(function() gwas_scan(geno, phenotype))
)
base_seconds <- c(
  QC = elapsed(function() base_qc_fun(geno)),
  `VanRaden GRM` = elapsed(function() base_grm_fun(geno)),
  `linear GWAS` = elapsed(function() base_gwas_fun(geno, phenotype))
)

report <- data.frame(
  operation = names(rust_seconds),
  rust_seconds = unname(rust_seconds),
  base_r_seconds = unname(base_seconds),
  relative_speed_base_over_rust = unname(base_seconds / rust_seconds),
  numerical_max_abs_error = c(qc_error, grm_error, gwas_error),
  row.names = NULL,
  check.names = FALSE
)

cat("# rustgwas benchmark report\n\n")
cat(sprintf("Dataset: %d samples x %d markers; median of 3 timed runs.\n\n", n, p))
print(report, digits = 6, row.names = FALSE)
