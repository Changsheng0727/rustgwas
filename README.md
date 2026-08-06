# rustgwas

`rustgwas` is an R package with Rust-backed kernels for genotype QC, VanRaden genomic relationship matrices (GRMs), single-marker GWAS, and fixed-penalty ridge GBLUP. R remains the user-facing interface; Rust supplies the compiled numerical core.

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
& "C:\Program Files\R\R-4.6.0\bin\R.exe" CMD check . --no-manual
```

## Reproducible GWAS and genomic selection

```r
set.seed(42)
n <- 80L; m <- 40L
geno <- matrix(rbinom(n * m, 2L, 0.30), nrow = n, ncol = m)
rownames(geno) <- paste0("sample_", seq_len(n))
colnames(geno) <- paste0("SNP_", seq_len(m))
geno[sample.int(length(geno), 20L)] <- NA_real_

# Mean-impute missing calls for this example and make a quantitative trait.
means <- colMeans(geno, na.rm = TRUE)
miss <- which(is.na(geno), arr.ind = TRUE)
geno[miss] <- means[miss[, 2L]]
y <- 1.5 * geno[, 3L] - 1.0 * geno[, 12L] + rnorm(n)

library(rustgwas)
qc <- geno_qc(geno)
filtered <- geno_filter(geno, maf_min = 0.05, call_rate_min = 0.90)
grm <- kinship_vanraden(geno)
gwas <- gwas_scan(geno, y)
head(gwas[order(gwas$p_value), ])

set.seed(7)
train <- sample.int(n, 60L); test <- setdiff(seq_len(n), train)
fit <- gblup(geno[train, , drop = FALSE], y[train],
             test_geno = geno[test, , drop = FALSE], lambda = 1)
fit$predictions

# Delimited genotype files use the same samples-in-rows convention.
write_genotype_table(geno, "genotypes.tsv")
geno_again <- read_genotype_table("genotypes.tsv")
```

## Data contract and outputs

- `geno` is a numeric matrix with **samples in rows and markers in columns**. Phenotypes must follow the sample-row order.
- Genotypes are additive diploid alternate-allele dosages: `0`, `1`, or `2`; missing values are `NA`.
- The current wrappers accept missing dosages. For reproducible analyses, impute marker means after removing all-missing or monomorphic markers; keep marker IDs and order identical between training and test matrices.
- `geno_qc()` returns one row per marker with QC statistics. `geno_filter()` returns a filtered matrix, marker keep vector, and full QC table. `kinship_vanraden()` returns an `n x n` GRM. `gwas_scan()` returns marker effects, standard errors, test statistics, degrees of freedom, marker-specific sample sizes, p-values, and BH q-values. `gblup()` returns fitted values, breeding values, optional test predictions, and `lambda`.

## Limitations

- Additive diploid dosage only: no dominance, haplotypes, polyploid dosage, genotype probabilities, or allele-flip reconciliation.
- Dense in-memory matrices only; memory scales with samples times markers. Delimited-table I/O is supported; PLINK BED/BIM/FAM, VCF, BGEN, dosage probabilities, and compressed genotype formats are not parsed directly.
- GWAS is quantitative-trait, single-marker linear regression; it is not logistic GWAS or a mixed-model association test.
- Genomic selection is fixed-`lambda` ridge GBLUP using a VanRaden GRM. `lambda` must be finite and positive; variance-component estimation, cross-validation, and multi-trait models are not included.
