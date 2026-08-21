# Public example: the wheat data distributed with the BGLR package.
# The BGLR matrix is a 0/1 allele indicator; rustgwas expects diploid 0/2 dosage.

suppressPackageStartupMessages({
  library(BGLR)
  library(rustgwas)
})

set.seed(20260821)
output_dir <- Sys.getenv(
  "RUSTGWAS_EXAMPLE_OUT",
  unset = file.path(getwd(), "public_wheat_example_results")
)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

data(wheat, package = "BGLR")
geno <- 2 * wheat.X
rownames(geno) <- paste0("wheat_line_", seq_len(nrow(geno)))
colnames(geno) <- colnames(wheat.X)
phenotype <- as.numeric(wheat.Y[, 1L])
names(phenotype) <- rownames(geno)

marker_qc <- geno_qc(geno)
sample_stats <- sample_qc(geno, call_rate_min = 0.99)
filtered <- geno_filter(geno, maf_min = 0.05, call_rate_min = 0.99)
hwe <- hwe_test(filtered$genotype, method = "exact", p_adjust = "BH")

ld <- ld_prune(
  filtered$genotype,
  window_size = 50L,
  step = 1L,
  r2_threshold = 0.20
)
pca <- pca_genotype(ld$genotype, n_components = 5L)
covariates <- pca$scores[, 1:3, drop = FALSE]
K <- kinship_vanraden(filtered$genotype)

gwas_linear <- gwas_scan(
  filtered$genotype,
  phenotype,
  covariates = covariates
)
gwas_linear <- gwas_linear[order(gwas_linear$p_value, na.last = TRUE), ,
                            drop = FALSE]

# The dense MLM implementation is intentionally demonstrated on a smaller
# marker panel while the GRM and linear scan use the complete filtered panel.
mlm_index <- seq_len(min(80L, ncol(filtered$genotype)))
gwas_mixed <- gwas_mlm(
  filtered$genotype[, mlm_index, drop = FALSE],
  phenotype,
  K = K,
  covariates = covariates,
  lambda = 1
)
gwas_mixed <- gwas_mixed[order(gwas_mixed$p_value, na.last = TRUE), ,
                          drop = FALSE]

cv <- cross_validate_gs(
  filtered$genotype,
  phenotype,
  method = "rrblup",
  folds = 3L,
  repeats = 2L,
  seed = 20260821L,
  lambda = 1
)

png(file.path(output_dir, "manhattan_linear_gwas.png"),
    width = 1400, height = 900, res = 120)
plot_manhattan(
  gwas_linear,
  p_col = "p_value",
  main = "BGLR wheat trait 1: linear GWAS"
)
dev.off()

png(file.path(output_dir, "qq_linear_gwas.png"),
    width = 1100, height = 1100, res = 120)
plot_qq(
  gwas_linear,
  p_col = "p_value",
  main = "BGLR wheat trait 1: GWAS QQ plot"
)
dev.off()

png(file.path(output_dir, "rrblup_prediction.png"),
    width = 1100, height = 900, res = 120)
plot_prediction(
  cv$predictions$observed,
  cv$predictions$predicted,
  main = "BGLR wheat: repeated RR-BLUP cross-validation"
)
dev.off()

manifest <- export_paper_bundle(
  list(
    marker_qc = marker_qc,
    sample_qc = sample_stats,
    filtered = filtered,
    hwe = hwe,
    ld_prune = ld,
    pca = pca,
    grm = K,
    gwas_linear = gwas_linear,
    gwas_mixed_demo = gwas_mixed,
    cross_validation = cv
  ),
  output_dir,
  parameters = list(
    dataset = "BGLR::wheat",
    phenotype = "wheat.Y[, 1]",
    source_encoding = "0/1 allele indicator converted to 0/2 dosage",
    n_samples = nrow(geno),
    n_markers = ncol(geno),
    maf_min = 0.05,
    call_rate_min = 0.99,
    ld_window_size = 50L,
    ld_r2_threshold = 0.20,
    mlm_demo_markers = length(mlm_index),
    cv_method = "rrblup",
    cv_folds = 3L,
    cv_repeats = 2L,
    seed = 20260821L
  ),
  overwrite = TRUE
)

write.csv(
  gwas_linear[seq_len(min(20L, nrow(gwas_linear))), , drop = FALSE],
  file.path(output_dir, "top20_linear_gwas.csv"),
  row.names = FALSE
)
write.csv(cv$summary, file.path(output_dir, "cv_summary.csv"), row.names = TRUE)

report <- c(
  "rustgwas public example report",
  "Dataset: BGLR::wheat (public example data distributed with BGLR)",
  sprintf("Samples: %d", nrow(geno)),
  sprintf("Markers: %d", ncol(geno)),
  "Phenotype: wheat.Y[, 1]",
  "Source genotype encoding: 0/1 allele indicator; converted to diploid 0/2 dosage",
  sprintf("Markers after QC: %d", ncol(filtered$genotype)),
  sprintf("Markers after LD pruning: %d", ncol(ld$genotype)),
  sprintf("Linear GWAS markers: %d", nrow(gwas_linear)),
  sprintf("Mixed-model demonstration markers: %d", nrow(gwas_mixed)),
  sprintf("RR-BLUP CV mean correlation: %.6f", cv$summary$fold_mean[["correlation"]]),
  sprintf("RR-BLUP CV mean RMSE: %.6f", cv$summary$fold_mean[["rmse"]]),
  "The dense MLM demonstration uses the first 80 filtered markers to keep this example reproducible and reasonably fast.",
  sprintf("Manifest rows: %d", nrow(manifest))
)
writeLines(report, file.path(output_dir, "README.txt"), useBytes = TRUE)

print(cv$summary)
cat(paste(report, collapse = "\n"), "\n")
