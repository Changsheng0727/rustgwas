set.seed(20260804)
suppressPackageStartupMessages(library(rustgwas))

n <- 240L
p <- 800L
allele_frequency <- runif(p, 0.05, 0.5)
geno <- vapply(allele_frequency, function(freq) rbinom(n, 2L, freq), numeric(n))
colnames(geno) <- sprintf("SNP%04d", seq_len(p))
rownames(geno) <- sprintf("ID%03d", seq_len(n))
geno[sample(length(geno), floor(0.01 * length(geno)))] <- NA_real_

map <- data.frame(
  marker = colnames(geno),
  chromosome = rep(1:8, length.out = p),
  position = seq_len(p) * 1000L
)

geno_for_trait <- geno
for (j in seq_len(ncol(geno_for_trait))) {
  geno_for_trait[is.na(geno_for_trait[, j]), j] <-
    mean(geno_for_trait[, j], na.rm = TRUE)
}
causal <- c(37L, 284L, 691L)
phenotype <- drop(geno_for_trait[, causal, drop = FALSE] %*% c(1.2, -0.9, 0.7)) +
  rnorm(n, sd = 1.5)

qc <- geno_qc(geno)
kinship <- kinship_vanraden(geno)
gwas <- gwas_scan(geno, phenotype, map = map)

train <- seq_len(180L)
test <- setdiff(seq_len(n), train)
gs <- gblup(
  train_geno = geno[train, , drop = FALSE],
  phenotype = phenotype[train],
  test_geno = geno[test, , drop = FALSE],
  lambda = 1
)

print(utils::head(qc[order(qc$maf), ]))
print(utils::head(gwas[order(gwas$p_value), ]))
cat("GBLUP test correlation:",
    cor(gs$predictions, phenotype[test], use = "complete.obs"), "\n")
