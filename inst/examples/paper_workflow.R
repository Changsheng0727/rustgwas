set.seed(20260807)
suppressPackageStartupMessages(library(rustgwas))

n <- 120L
p <- 300L
freq <- runif(p, 0.1, 0.5)
geno <- vapply(freq, function(x) rbinom(n, 2L, x), numeric(n))
rownames(geno) <- sprintf("line_%03d", seq_len(n))
colnames(geno) <- sprintf("SNP_%04d", seq_len(p))
geno[sample(length(geno), 120L)] <- NA_real_

geno_for_trait <- geno
for (j in seq_len(ncol(geno_for_trait))) {
  geno_for_trait[is.na(geno_for_trait[, j]), j] <-
    mean(geno_for_trait[, j], na.rm = TRUE)
}
covariate <- scale(rnorm(n))[, 1L]
causal <- c(17L, 113L, 241L)
phenotype <- drop(geno_for_trait[, causal, drop = FALSE] %*% c(1.4, -1.0, 0.8)) +
  0.7 * covariate + rnorm(n, sd = 1.2)

qc <- geno_qc(geno)
sample_stats <- sample_qc(geno, call_rate_min = 0.90)
hwe <- hwe_test(geno, method = "exact", p_adjust = "BH")
filtered <- geno_filter(geno, maf_min = 0.05, call_rate_min = 0.90)
ld <- ld_prune(filtered$genotype, window_size = 50L, step = 10L,
               r2_threshold = 0.2)
pca <- pca_genotype(ld$genotype, n_components = 5L)
covariates <- cbind(environment = covariate,
                    pca$scores[, 1:3, drop = FALSE])
glm <- gwas_scan(filtered$genotype, phenotype, covariates = covariates)
K <- kinship_vanraden(filtered$genotype)
mlm <- gwas_mlm(
  filtered$genotype, phenotype, covariates = covariates, K = K
)
heritability <- heritability_reml(phenotype, K = K,
                                  covariates = covariates[, "environment"])

cv <- cross_validate_gs(
  filtered$genotype, phenotype, method = "rrblup",
  folds = 3L, repeats = 2L, seed = 20260807, lambda = 1
)

grDevices::png("paper_manhattan.png", width = 1200, height = 800, res = 120)
plot_manhattan(
  transform(glm, chromosome = rep(1:5, length.out = nrow(glm)),
            position = seq_len(nrow(glm))),
  chromosome_col = "chromosome", position_col = "position"
)
grDevices::dev.off()

export_paper_bundle(
  list(qc = qc, sample_qc = sample_stats, hwe = hwe, ld = ld,
       pca = pca, glm = glm, mlm = mlm, heritability = heritability,
       cv = cv),
  "paper_experiment_results",
  parameters = list(seed = 20260807L, maf_min = 0.05,
                    call_rate_min = 0.90, folds = 3L, repeats = 2L),
  overwrite = TRUE
)

print(cv$summary)
