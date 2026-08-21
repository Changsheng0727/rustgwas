#' Mean-impute a dense genotype matrix for LD calculations.
#'
#' This private helper keeps the public LD functions self-contained. It uses
#' the called mean of each marker and uses zero for a marker with no called
#' values.
#'
#' @param geno Numeric sample-by-marker dosage matrix.
#' @return A list with the imputed matrix and one imputation mean per marker.
#' @noRd
.rustgwas_ld_impute <- function(geno) {
  means <- colMeans(geno, na.rm = TRUE)
  means[!is.finite(means)] <- 0
  imputed <- geno
  for (j in seq_len(ncol(imputed))) {
    missing <- is.na(imputed[, j])
    if (any(missing)) imputed[missing, j] <- means[j]
  }
  list(genotype = imputed, means = as.double(means))
}

.rustgwas_ld_validate_genotype <- function(geno, name = "geno") {
  if (!is.matrix(geno) || !is.numeric(geno) || nrow(geno) == 0L ||
      ncol(geno) == 0L) {
    stop(sprintf("%s must be a non-empty numeric sample-by-marker matrix.",
                 name), call. = FALSE)
  }
  if (any(is.nan(geno)) || any(is.infinite(geno))) {
    stop(sprintf("%s may contain finite dosages or NA only.", name),
         call. = FALSE)
  }
  observed <- geno[!is.na(geno)]
  if (length(observed) > 0L &&
      (any(observed < 0 | observed > 2) ||
       any(abs(observed - round(observed)) > sqrt(.Machine$double.eps)))) {
    stop(sprintf("%s dosages must be integer hard calls in [0, 2].", name),
         call. = FALSE)
  }
  storage.mode(geno) <- "double"
  geno
}

.rustgwas_ld_marker_ids <- function(geno) {
  ids <- colnames(geno)
  if (is.null(ids)) ids <- paste0("marker_", seq_len(ncol(geno)))
  ids <- as.character(ids)
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
    stop("Genotype marker names must be non-missing, non-empty, and unique.",
         call. = FALSE)
  }
  ids
}

.rustgwas_ld_validate_scalar <- function(value, name, lower, upper,
                                          integer = FALSE) {
  if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
      !is.finite(value) || value < lower || value > upper ||
      (integer && value != as.integer(value))) {
    type_text <- if (integer) "a finite integer" else "one finite number"
    stop(sprintf("%s must be %s in [%g, %g].", name, type_text,
                 lower, upper), call. = FALSE)
  }
  if (integer) as.integer(value) else as.double(value)
}

.rustgwas_ld_r2 <- function(x, y) {
  x <- x - mean(x)
  y <- y - mean(y)
  denominator <- sum(x * x) * sum(y * y)
  if (!is.finite(denominator) || denominator <= .Machine$double.eps) {
    return(NA_real_)
  }
  value <- (sum(x * y)^2) / denominator
  if (!is.finite(value)) return(NA_real_)
  min(1, max(0, as.double(value)))
}

.rustgwas_ld_column <- function(x, column, label) {
  if (length(column) != 1L || (is.character(column) && is.na(column)) ||
      (is.numeric(column) && (is.na(column) ||
                              column != as.integer(column)))) {
    stop(sprintf("%s must identify one column by name or integer index.",
                 label), call. = FALSE)
  }
  if (is.numeric(column)) {
    index <- as.integer(column)
    if (index < 1L || index > ncol(x)) {
      stop(sprintf("%s is outside the GWAS result columns.", label),
           call. = FALSE)
    }
    return(index)
  }
  if (!is.character(column) || !nzchar(column) ||
      !(column %in% names(x))) {
    stop(sprintf("%s was not found in the GWAS result columns.", label),
         call. = FALSE)
  }
  match(column, names(x))
}

.rustgwas_ld_numeric_column <- function(value, label) {
  original_missing <- is.na(value)
  if (is.factor(value)) value <- as.character(value)
  converted <- suppressWarnings(as.double(value))
  invalid <- !original_missing & (is.na(converted) | is.nan(converted) |
                                  !is.finite(converted))
  if (any(invalid)) {
    stop(sprintf("%s must contain numeric finite values or NA.", label),
         call. = FALSE)
  }
  converted
}

.rustgwas_ld_marker_column <- function(gwas, marker_col) {
  if (!is.null(marker_col)) {
    return(.rustgwas_ld_column(gwas, marker_col, "marker_col"))
  }
  candidates <- c("marker", "Marker", "SNP", "snp", "rsid", "RSID",
                  "variant", "variant_id", "id", "ID")
  hit <- intersect(candidates, names(gwas))
  if (length(hit) == 0L) NULL else match(hit[[1L]], names(gwas))
}

#' Prune markers in linkage disequilibrium using a greedy sliding window.
#'
#' Markers are processed in their input order when no genomic metadata is
#' supplied. When `chromosome` and `position` are supplied, markers are split
#' by chromosome and sorted within each chromosome by position and then by
#' their original input index. Windows are applied separately to those sorted
#' groups, so markers from different chromosomes are never compared. Within a
#' window, the first currently retained marker is kept and any later currently
#' retained marker with squared genotype correlation at least `r2_threshold`
#' is removed. Each marker pair covered by the window scheme is evaluated at
#' most once, even when windows overlap. Missing genotypes are mean-imputed
#' separately for every marker before correlations are calculated. A marker
#' with no called genotypes has undefined genotype variance and its pairwise
#' `r2` is `NA`; an undefined pair is never used to remove another marker.
#'
#' This function uses a dense, in-memory sample-by-marker matrix and is not a
#' replacement for PLINK or other disk-backed LD tools for very large studies.
#' Let n be the number of samples, p the number of markers, W the window size,
#' and S the step. The worst-case time complexity is
#' O(n * p * W^2 / S) because overlapping windows can repeat pairwise
#' comparisons. Working memory is O(n * p + n + p) and does not allocate a
#' genome-wide p-by-p LD matrix.
#'
#' @param geno Numeric sample-by-marker dosage matrix containing diploid hard
#'   calls 0, 1, and 2; NA is allowed.
#' @param window_size Number of consecutive marker positions in each LD
#'   window. It must be a positive integer. This is a marker count, not a
#'   physical genomic distance.
#' @param step Number of marker positions between successive window starts.
#'   It must be a positive integer no larger than window_size. The default is
#'   `1L`, producing overlapping sliding windows. `NULL` is accepted for
#'   backward compatibility and also uses `1L`.
#' @param r2_threshold Pairwise squared genotype-correlation threshold in
#'   `[0, 1]`. Pairs at or above the threshold are considered in LD.
#' @param chromosome Optional chromosome labels, one per marker. It must be
#'   supplied together with `position`; labels must be non-missing and
#'   non-empty. When omitted, the input marker order is used and no chromosome
#'   boundary is inferred.
#' @param position Optional non-negative finite physical positions, one per
#'   marker. It must be supplied together with `chromosome`. Positions are
#'   used only to order markers within each chromosome; `window_size` remains
#'   a marker-count window.
#' @return A list with keep, index, genotype, ld_summary, imputed_genotype,
#'   imputation_means, window_size, step, r2_threshold, chromosome, and
#'   position. keep is a logical vector aligned to the input markers. index
#'   contains one-based indices of retained markers. genotype preserves the
#'   original calls and missing values for retained markers; imputed_genotype
#'   contains the matrix used for LD.
#'   ld_summary contains marker indices, retention status, comparison counts,
#'   defined-comparison counts, mean and maximum observed r2, and the marker
#'   that removed each pruned marker. `n_comparisons` counts unique attempted
#'   pairs; undefined pairs are included in that count but not in the r2
#'   summaries.
#' @export
#' @examples
#' set.seed(1)
#' x <- matrix(sample(c(0, 1, 2, NA), 60, replace = TRUE), nrow = 10)
#' colnames(x) <- paste0("m", seq_len(ncol(x)))
#' pruned <- ld_prune(
#'   x, window_size = 4, step = 1, r2_threshold = 0.8,
#'   chromosome = rep(1:2, each = ncol(x) / 2),
#'   position = seq_len(ncol(x))
#' )
#' pruned$index
ld_prune <- function(geno, window_size = 50L, step = 1L,
                      r2_threshold = 0.2, chromosome = NULL,
                      position = NULL) {
  geno <- .rustgwas_ld_validate_genotype(geno)
  marker <- .rustgwas_ld_marker_ids(geno)
  p <- ncol(geno)
  window_size <- .rustgwas_ld_validate_scalar(
    window_size, "window_size", 1, .Machine$integer.max, integer = TRUE
  )
  if (is.null(step)) step <- 1L
  step <- .rustgwas_ld_validate_scalar(
    step, "step", 1, window_size, integer = TRUE
  )
  r2_threshold <- .rustgwas_ld_validate_scalar(
    r2_threshold, "r2_threshold", 0, 1
  )

  if (xor(is.null(chromosome), is.null(position))) {
    stop("`chromosome` and `position` must be supplied together.",
         call. = FALSE)
  }
  has_metadata <- !is.null(chromosome)
  if (has_metadata) {
    if (!is.atomic(chromosome) || !is.null(dim(chromosome)) ||
        length(chromosome) != p) {
      stop("`chromosome` must have one non-missing label per marker.",
           call. = FALSE)
    }
    chromosome <- as.character(chromosome)
    if (anyNA(chromosome) || any(!nzchar(trimws(chromosome)))) {
      stop("`chromosome` must contain non-missing, non-empty labels.",
           call. = FALSE)
    }
    if (!is.numeric(position) || !is.null(dim(position)) ||
        length(position) != p ||
        anyNA(position) || any(!is.finite(position)) || any(position < 0)) {
      stop("`position` must contain one non-negative finite value per marker.",
           call. = FALSE)
    }
    position <- as.double(position)
  }

  imputed <- .rustgwas_ld_impute(geno)
  keep <- rep(TRUE, p)
  compared <- integer(p)
  defined_comparisons <- integer(p)
  r2_sum <- numeric(p)
  r2_max <- rep(NA_real_, p)
  pruned_by_index <- rep(NA_integer_, p)
  pruned_by_r2 <- rep(NA_real_, p)

  groups <- if (has_metadata) {
    split(seq_len(p), chromosome, drop = TRUE)
  } else {
    list(all_markers = seq_len(p))
  }
  groups <- lapply(groups, function(indices) {
    if (has_metadata) {
      indices[order(position[indices], indices)]
    } else {
      indices
    }
  })

  for (order_idx in groups) {
    group_size <- length(order_idx)
    if (group_size < 2L) next
    starts <- seq.int(1L, group_size, by = step)
    for (start in starts) {
      end <- as.integer(min(as.double(group_size), as.double(start) +
        as.double(window_size) - 1))
      if (end <= start) next
      for (i in seq.int(start, end - 1L)) {
        original_i <- order_idx[[i]]
        if (!keep[original_i]) next
        for (j in seq.int(i + 1L, end)) {
          # An overlapping window can cover the same pair repeatedly. This
          # arithmetic identifies the first eligible window without storing
          # an O(p^2) pair table.
          first_start <- max(1, as.double(j) - as.double(window_size) + 1)
          first_start <- 1 + ceiling((first_start - 1) / step) * step
          if (start != first_start) next

          original_j <- order_idx[[j]]
          if (!keep[original_j]) next
          r2 <- .rustgwas_ld_r2(
            imputed$genotype[, original_i],
            imputed$genotype[, original_j]
          )
          compared[c(original_i, original_j)] <-
            compared[c(original_i, original_j)] + 1L
          if (is.na(r2)) next
          defined_comparisons[c(original_i, original_j)] <-
            defined_comparisons[c(original_i, original_j)] + 1L
          r2_sum[c(original_i, original_j)] <-
            r2_sum[c(original_i, original_j)] + r2
          r2_max[original_i] <- if (is.na(r2_max[original_i])) {
            r2
          } else {
            max(r2_max[original_i], r2)
          }
          r2_max[original_j] <- if (is.na(r2_max[original_j])) {
            r2
          } else {
            max(r2_max[original_j], r2)
          }
          if (r2 >= r2_threshold) {
            keep[original_j] <- FALSE
            pruned_by_index[original_j] <- original_i
            pruned_by_r2[original_j] <- r2
          }
        }
      }
    }
  }

  mean_r2 <- r2_sum / pmax(defined_comparisons, 1L)
  mean_r2[defined_comparisons == 0L] <- NA_real_
  pruned_by_marker <- rep(NA_character_, p)
  removed <- !is.na(pruned_by_index)
  pruned_by_marker[removed] <- marker[pruned_by_index[removed]]
  ld_summary <- data.frame(
    marker = marker,
    index = seq_len(p),
    keep = keep,
    n_comparisons = compared,
    n_defined_comparisons = defined_comparisons,
    mean_r2 = mean_r2,
    max_r2 = r2_max,
    pruned_by_index = pruned_by_index,
    pruned_by = pruned_by_marker,
    pruned_r2 = pruned_by_r2,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  retained <- geno[, keep, drop = FALSE]
  if (ncol(retained) > 0L) colnames(retained) <- marker[keep]

  structure(
    list(
      keep = keep,
      index = which(keep),
      genotype = retained,
      ld_summary = ld_summary,
      imputed_genotype = imputed$genotype,
      imputation_means = imputed$means,
      window_size = window_size,
      step = step,
      r2_threshold = r2_threshold,
      chromosome = if (has_metadata) chromosome else NULL,
      position = if (has_metadata) position else NULL
    ),
    class = "rustgwas_ld_prune"
  )
}

#' Clump GWAS markers by p-value and local linkage disequilibrium.
#'
#' Candidate markers are sorted by increasing p-value, with input order as a
#' deterministic tie breaker. Only markers with p-values at or below
#' `lead_p_threshold` can become leads. The first unassigned lead-eligible
#' marker becomes a lead marker. Only markers with p-values at or below
#' `secondary_p_threshold` can be assigned to a lead; the lead itself is kept
#' even when the two thresholds differ. Other markers on the same chromosome
#' within `window_size` base-pair units are assigned to that lead when their
#' squared genotype correlation is at least `r2_threshold`. Markers below the
#' LD threshold remain eligible to become independent leads. Missing p-values
#' or coordinates are not eligible leads and are not assigned to a lead.
#' An undefined genotype correlation, including a marker with zero variance,
#' never assigns a secondary marker.
#'
#' When `lead_p_threshold = NULL`, the lead threshold is automatically set to
#' `0.05 / m`, where `m` is the number of finite p-values in `gwas` (a
#' Bonferroni threshold). If there are no finite p-values, the returned lead
#' threshold is `NA` and no marker is lead-eligible.
#'
#' Genotype columns are matched to a marker column in gwas when marker_col is
#' supplied or when a conventional marker column name is detected. If no
#' marker column is available, rows are matched to genotype columns by input
#' order and the two counts must agree. Missing genotypes are mean-imputed
#' separately by marker before calculating r2.
#'
#' This is a dense, in-memory implementation intended for moderate-sized
#' analyses and reproducible paper workflows. Let N be the number of samples
#' and M the number of eligible GWAS rows. Chromosome groups are position
#' sorted once, giving typical time complexity O(M * log(M) + N * M * L)
#' when at most L markers occur in a physical window. The worst-case
#' complexity is O(N * M^2) when every marker is in one window. Working memory
#' is O(N * P + M), where P is the number of genotype markers, and no
#' genome-wide LD matrix is materialized.
#'
#' @param gwas GWAS result data frame or matrix with one row per marker.
#' @param geno Numeric sample-by-marker dosage matrix containing diploid hard
#'   calls 0, 1, and 2; NA is allowed.
#' @param chr_col Chromosome column name or one-based integer index in gwas.
#' @param pos_col Physical position column name or one-based integer index in
#'   gwas. Its units define the units of window_size.
#' @param p_col P-value column name or one-based integer index in gwas.
#' @param marker_col Optional marker-ID column name or one-based integer index.
#'   If omitted, common names such as marker, SNP, rsid, and ID are searched
#'   before falling back to row-order matching.
#' @param window_size Non-negative physical distance used for clumping, in the
#'   same units as pos_col (usually base pairs).
#' @param r2_threshold Pairwise squared genotype-correlation threshold in
#'   `[0, 1]`.
#' @param lead_p_threshold Optional finite p-value threshold in `[0, 1]` for
#'   lead markers. `NULL` uses the `0.05 / m` Bonferroni threshold described in
#'   the details.
#' @param secondary_p_threshold Finite p-value threshold in `[0, 1]` for
#'   secondary markers that may be assigned to a lead. The default is `1`.
#' @return A list with lead and clumped data frames containing the retained
#'   lead rows in p-value order; keep, a logical vector aligned to the input
#'   rows; index, the one-based lead-row indices in selection order; and
#'   assignments, a data frame describing `eligible`, `lead_eligible`,
#'   `clump_eligible`, lead assignment, and `r2_to_lead` for every input row.
#'   The actual p-value thresholds, effective test count, validated settings,
#'   and genotype column mapping are also returned. `n_comparisons` counts
#'   attempted pairs and `n_defined_comparisons` counts pairs with defined r2.
#' @export
#' @examples
#' set.seed(2)
#' x <- matrix(sample(0:2, 40, replace = TRUE), nrow = 10)
#' colnames(x) <- paste0("m", seq_len(ncol(x)))
#' association <- data.frame(
#'   marker = colnames(x), chr = 1, pos = seq(1, 40, by = 10),
#'   p_value = c(1e-8, 0.2, 1e-6, 0.1)
#' )
#' clumped <- ld_clump(association, x, "chr", "pos", "p_value",
#'                     window_size = 15, r2_threshold = 0.2,
#'                     lead_p_threshold = 0.05,
#'                     secondary_p_threshold = 0.2)
#' clumped$assignments[, c("marker", "lead_eligible", "clump_eligible")]
ld_clump <- function(gwas, geno, chr_col = "chr", pos_col = "pos",
                     p_col = "p_value", marker_col = NULL,
                     window_size = 250000, r2_threshold = 0.2,
                     lead_p_threshold = NULL,
                     secondary_p_threshold = 1) {
  if (!(is.data.frame(gwas) || is.matrix(gwas)) || nrow(gwas) == 0L ||
      ncol(gwas) == 0L) {
    stop("gwas must be a non-empty data frame or matrix.", call. = FALSE)
  }
  gwas <- as.data.frame(gwas, stringsAsFactors = FALSE,
                        check.names = FALSE)
  geno <- .rustgwas_ld_validate_genotype(geno, "geno")
  genotype_markers <- .rustgwas_ld_marker_ids(geno)
  n_rows <- nrow(gwas)
  n_markers <- ncol(geno)
  chr_index <- .rustgwas_ld_column(gwas, chr_col, "chr_col")
  pos_index <- .rustgwas_ld_column(gwas, pos_col, "pos_col")
  p_index <- .rustgwas_ld_column(gwas, p_col, "p_col")
  marker_index <- .rustgwas_ld_marker_column(gwas, marker_col)
  window_size <- .rustgwas_ld_validate_scalar(
    window_size, "window_size", 0, .Machine$double.xmax
  )
  r2_threshold <- .rustgwas_ld_validate_scalar(
    r2_threshold, "r2_threshold", 0, 1
  )
  if (!is.null(lead_p_threshold)) {
    lead_p_threshold <- .rustgwas_ld_validate_scalar(
      lead_p_threshold, "lead_p_threshold", 0, 1
    )
  }
  secondary_p_threshold <- .rustgwas_ld_validate_scalar(
    secondary_p_threshold, "secondary_p_threshold", 0, 1
  )

  chromosome <- as.character(gwas[[chr_index]])
  chromosome[is.na(gwas[[chr_index]])] <- NA_character_
  chromosome_missing <- is.na(chromosome) | !nzchar(trimws(chromosome))
  position <- .rustgwas_ld_numeric_column(gwas[[pos_index]], "pos_col")
  p_value <- .rustgwas_ld_numeric_column(gwas[[p_index]], "p_col")
  if (any(!is.na(position) & position < 0)) {
    stop("pos_col must contain non-negative positions or NA.", call. = FALSE)
  }
  if (any(!is.na(p_value) & (p_value < 0 | p_value > 1))) {
    stop("p_col must contain p-values in [0, 1] or NA.", call. = FALSE)
  }
  finite_p <- !is.na(p_value) & is.finite(p_value)
  effective_tests <- sum(finite_p)
  if (is.null(lead_p_threshold)) {
    lead_p_threshold <- if (effective_tests > 0L) {
      0.05 / effective_tests
    } else {
      NA_real_
    }
  }

  if (is.null(marker_index)) {
    if (n_rows != n_markers) {
      stop(paste0("Without marker_col, gwas rows and genotype markers must ",
                  "have the same count for row-order matching."),
           call. = FALSE)
    }
    gwas_marker <- genotype_markers
    genotype_index <- seq_len(n_markers)
  } else {
    gwas_marker <- as.character(gwas[[marker_index]])
    if (anyNA(gwas_marker) || any(!nzchar(gwas_marker)) ||
        anyDuplicated(gwas_marker)) {
      stop("The GWAS marker column must contain unique non-missing IDs.",
           call. = FALSE)
    }
    genotype_index <- match(gwas_marker, genotype_markers)
    if (anyNA(genotype_index)) {
      stop("Every GWAS marker must match one genotype column.", call. = FALSE)
    }
  }

  imputed <- .rustgwas_ld_impute(geno[, genotype_index, drop = FALSE])
  eligible <- !chromosome_missing & !is.na(position) & is.finite(position) &
    !is.na(p_value) & is.finite(p_value)
  lead_eligible <- eligible & is.finite(lead_p_threshold) &
    p_value <= lead_p_threshold
  clump_eligible <- eligible & p_value <= secondary_p_threshold
  candidate_order <- order(p_value, seq_len(n_rows), na.last = NA)
  candidate_order <- candidate_order[lead_eligible[candidate_order]]

  keep <- rep(FALSE, n_rows)
  assigned <- rep(FALSE, n_rows)
  lead_index <- rep(NA_integer_, n_rows)
  r2_to_lead <- rep(NA_real_, n_rows)
  comparison_count <- integer(n_rows)
  defined_comparison_count <- integer(n_rows)
  group_rows <- split(which(eligible), chromosome[eligible], drop = TRUE)
  group_rows <- lapply(group_rows, function(rows) {
    rows[order(position[rows], rows)]
  })

  for (lead in candidate_order) {
    if (assigned[lead]) next
    keep[lead] <- TRUE
    assigned[lead] <- TRUE
    lead_index[lead] <- lead
    r2_to_lead[lead] <- 1
    group <- group_rows[[chromosome[lead]]]
    group_position <- position[group]
    left <- findInterval(position[lead] - window_size, group_position,
                         left.open = TRUE) + 1L
    right <- findInterval(position[lead] + window_size, group_position)
    if (left > right) next
    neighbors <- group[seq.int(left, right)]
    neighbors <- neighbors[neighbors != lead]
    if (length(neighbors) == 0L) next
    for (other in neighbors) {
      if (assigned[other] || !clump_eligible[other]) next
      comparison_count[c(lead, other)] <-
        comparison_count[c(lead, other)] + 1L
      r2 <- .rustgwas_ld_r2(imputed$genotype[, lead],
                            imputed$genotype[, other])
      if (is.na(r2)) next
      defined_comparison_count[c(lead, other)] <-
        defined_comparison_count[c(lead, other)] + 1L
      if (r2 >= r2_threshold) {
        assigned[other] <- TRUE
        lead_index[other] <- lead
        r2_to_lead[other] <- r2
      }
    }
  }

  lead_indices <- candidate_order[keep[candidate_order]]
  lead <- gwas[lead_indices, , drop = FALSE]
  rownames(lead) <- rownames(gwas)[lead_indices]
  lead_marker <- rep(NA_character_, n_rows)
  assigned_rows <- !is.na(lead_index)
  lead_marker[assigned_rows] <- gwas_marker[lead_index[assigned_rows]]
  assignments <- data.frame(
    index = seq_len(n_rows),
    marker = gwas_marker,
    chromosome = chromosome,
    position = position,
    p_value = p_value,
    eligible = eligible,
    lead_eligible = lead_eligible,
    clump_eligible = clump_eligible,
    keep = keep,
    lead_index = lead_index,
    lead_marker = lead_marker,
    n_comparisons = comparison_count,
    n_defined_comparisons = defined_comparison_count,
    r2_to_lead = r2_to_lead,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  structure(
    list(
      lead = lead,
      clumped = lead,
      keep = keep,
      index = lead_indices,
      assignments = assignments,
      window_size = window_size,
      r2_threshold = r2_threshold,
      lead_p_threshold = unname(lead_p_threshold),
      secondary_p_threshold = secondary_p_threshold,
      effective_tests = as.integer(effective_tests),
      genotype_index = genotype_index,
      imputation_means = imputed$means
    ),
    class = "rustgwas_ld_clump"
  )
}
