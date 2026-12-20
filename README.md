# rustgwas

`rustgwas` is an R package for reproducible quantitative-trait GWAS and genomic selection. Rust-backed kernels accelerate genotype QC, VanRaden genomic relationship matrices (GRMs), cross-GRMs, and single-marker linear scans; R provides validated paper-oriented models, diagnostics, cross-validation, visualization, and export.

## Paper workflow coverage

- Input: delimited dosage tables, PLINK 1 BED/BIM/FAM, and uncompressed biallelic SNP VCF.
- QC: marker MAF/call rate, sample missingness/heterozygosity, exact or chi-square HWE, and marker/sample filtering.
- Structure: LD pruning, PCA, VanRaden GRM, and LD clumping of association hits.
- GWAS: covariate-adjusted linear scans, EMMAX/GLS-style mixed-model scans, BH/FDR/Holm/Bonferroni correction, Manhattan plots, and QQ plots.
- Genomic selection: GBLUP, RR-BLUP, Bayesian Ridge, Bayesian LASSO, repeated K-fold cross-validation, and prediction metrics/plots.
- Quantitative genetics: dense profile-REML variance components and SNP heritability.
- Reproducibility: structured paper bundles containing tables, models, parameters, manifests, and session information.

## Windows prerequisites

- R 4.6.0: `C:\Program Files\R\R-4.6.0`
- Rtools45: `C:\rtools45`
- Rust installed with `rustup`
- RStudio is optional: `D:\Program Files\RStudio`

In PowerShell, install the GNU Rust target used by Rtools:

```powershell
rustup target add x86_64-pc-windows-gnu
rustc --version
cargo --version
```

Restart RStudio after changing `PATH`, then verify:

```r
R.version.string
Sys.which(c("R", "Rscript", "make", "rustc", "cargo"))
```

## Install and build

From PowerShell:

```powershell
Set-Location E:\AI_MATHMODELING\rustgwas
& "C:\Program Files\R\R-4.6.0\bin\R.exe" -e 'install.packages("rextendr", repos="https://cloud.r-project.org")'
& "C:\Program Files\R\R-4.6.0\bin\R.exe" CMD INSTALL .
```

For package development, regenerate extendr wrappers and R documentation before installation:

```r
setwd("E:/AI_MATHMODELING/rustgwas")
devtools::document()
```

Check the installed package:

```powershell
& "C:\Program Files\R\R-4.6.0\bin\R.exe" CMD build .
& "C:\Program Files\R\R-4.6.0\bin\R.exe" CMD check rustgwas_0.3.0.tar.gz --no-manual
```

## User manual

- [Chinese LaTeX source](docs/rustgwas_manual.tex)
- [Chinese PDF manual](docs/rustgwas_manual.pdf)

## Reproducible GWAS and genomic selection

```r
set.seed(42)
n <- 80L; m <- 40L
geno <- matrix(rbinom(n * m, 2L, 0.30), nrow = n, ncol = m)
rownames(geno) <- paste0("sample_", seq_len(n))
colnames(geno) <- paste0("SNP_", seq_len(m))
geno[sample.int(length(geno), 20L)] <- NA_real_

# Keep hard calls for QC/HWE and use a separate mean-imputed matrix only for
# the simulated trait and methods that explicitly require complete dosages.
geno_raw <- geno
geno_model <- geno
means <- colMeans(geno_model, na.rm = TRUE)
miss <- which(is.na(geno), arr.ind = TRUE)
geno_model[miss] <- means[miss[, 2L]]
y <- 1.5 * geno_model[, 3L] - 1.0 * geno_model[, 12L] + rnorm(n)

library(rustgwas)
qc <- geno_qc(geno_raw)
filtered <- geno_filter(geno_raw, maf_min = 0.05, call_rate_min = 0.90)
sample_stats <- sample_qc(geno_raw, call_rate_min = 0.90)
hwe <- hwe_test(geno_raw, method = "exact", p_adjust = "BH")
ld <- ld_prune(filtered$genotype, window_size = 50L,
               step = 10L, r2_threshold = 0.2)

pca <- pca_genotype(ld$genotype, n_components = 5L)
grm <- kinship_vanraden(filtered$genotype)
gwas_glm <- gwas_scan(filtered$genotype, y,
                      covariates = pca$scores[, 1:3, drop = FALSE])
gwas_mixed <- gwas_mlm(filtered$genotype, y, K = grm,
                       covariates = pca$scores[, 1:3, drop = FALSE])
head(gwas_mixed[order(gwas_mixed$p_value), ])
heritability <- heritability_reml(y, K = grm)

set.seed(7)
train <- sample.int(n, 60L); test <- setdiff(seq_len(n), train)
fit <- gblup(geno_model[train, , drop = FALSE], y[train],
             test_geno = geno_model[test, , drop = FALSE], lambda = 1)
fit$predictions

cv <- cross_validate_gs(
  geno, y, method = "rrblup", folds = 5L, repeats = 3L, seed = 7L
)
cv$summary

# Delimited genotype files use the same samples-in-rows convention.
write_genotype_table(geno, "genotypes.tsv")
geno_again <- read_genotype_table("genotypes.tsv")

bundle <- export_paper_bundle(
  list(qc = qc, sample_qc = sample_stats, hwe = hwe, pca = pca,
       gwas_glm = gwas_glm, gwas_mlm = gwas_mixed,
       heritability = heritability, cross_validation = cv),
  "paper_results",
  parameters = list(seed = 7L, maf_min = 0.05, call_rate_min = 0.90)
)
```

## Data contract and outputs

- `geno` is a numeric matrix with **samples in rows and markers in columns**. Phenotypes must follow the sample-row order.
- Genotypes are additive diploid alternate-allele dosages: `0`, `1`, or `2`; missing values are `NA`.
- Missing dosages are mean-imputed from the relevant training or analysis set where documented. Keep marker IDs, coded alleles, and marker order identical between training and test matrices.
- PLINK BED has no universal REF/ALT meaning. `read_plink_bed()` requires an explicit A1/A2 dosage convention and records it in the `coded_allele` attribute. VCF input returns ALT dosage.
- Model result objects retain parameters, sample counts, diagnostics, and limitations needed for method reporting.

## Limitations

- Additive diploid hard calls only: no dominance, haplotypes, polyploid dosage, genotype probabilities, BGEN, allele-flip reconciliation, or compressed VCF.
- Dense in-memory matrices only. For biobank-scale association, LD, PCA, or Bayesian sampling, use established disk-backed command-line tools and use this package for validated moderate-scale workflows.
- GWAS currently supports quantitative traits. Logistic, survival, multi-trait, gene-environment, rare-variant burden, and full LOCO scans are not included.
- `gwas_mlm()` is an EMMAX/GLS-style scan. Its automatic penalty estimate is a screening estimate; use `heritability_reml()` or external REML software for reported variance components.
- HWE filtering is population-dependent and should generally be optional in structured breeding populations.
- Bayesian models require enough iterations and convergence assessment for publication; short settings are suitable only for tests and exploratory work.

## License

[![License: MITNC-1.0](https://img.shields.io/badge/License-MITNC--1.0-red.svg)](https://github.com/the-shop/mitnc/blob/main/LICENSE)

This project is licensed under the MIT + NO CLAUDE License (MITNC-1.0). See the [LICENSE](LICENSE) file for details.

