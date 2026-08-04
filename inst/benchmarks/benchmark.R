set.seed(1)
suppressPackageStartupMessages(library(rustgwas))

n <- 500L
p <- 2000L
freq <- runif(p, 0.05, 0.5)
geno <- vapply(freq, function(x) rbinom(n, 2L, x), numeric(n))
phenotype <- 0.8 * geno[, 20L] - 0.5 * geno[, 700L] + rnorm(n)

elapsed <- function(expr) unname(system.time(force(expr))[["elapsed"]])

rust_qc <- elapsed(geno_qc(geno))
base_qc <- elapsed({
  called <- colSums(!is.na(geno))
  af <- colSums(geno, na.rm = TRUE) / (2 * called)
  list(call_rate = called / nrow(geno), maf = pmin(af, 1 - af))
})

rust_grm <- elapsed(kinship_vanraden(geno))
base_grm <- elapsed({
  af <- colMeans(geno, na.rm = TRUE) / 2
  centered <- sweep(geno, 2, 2 * af, "-")
  centered[is.na(centered)] <- 0
  variable <- colSums(centered^2) > 0
  tcrossprod(centered[, variable, drop = FALSE]) /
    (2 * sum(af[variable] * (1 - af[variable])))
})

rust_gwas <- elapsed(gwas_scan(geno, phenotype))
base_gwas <- elapsed({
  vapply(seq_len(ncol(geno)), function(j) {
    stats::coef(stats::lm.fit(cbind(1, geno[, j]), phenotype))[[2L]]
  }, numeric(1))
})

print(data.frame(
  operation = c("QC", "VanRaden GRM", "linear GWAS"),
  rust_seconds = c(rust_qc, rust_grm, rust_gwas),
  base_r_seconds = c(base_qc, base_grm, base_gwas)
))
