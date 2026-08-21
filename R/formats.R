#' Read a PLINK 1 binary genotype file
#'
#' Reads an uncompressed PLINK 1 `.bed` file in SNP-major mode. The two-bit
#' PLINK encoding is converted to diploid dosage for the selected BIM allele;
#' PLINK missing calls are returned as `NA`. A BED/BIM pair does not by itself
#' define a reference/alternate VCF allele, so dosage is labeled as A1 or A2.
#' Dimensions are taken from `fam`
#' and `bim` when those files or data frames are supplied. Otherwise both
#' `n_samples` and `n_markers` are required, except that `n_markers` can be
#' inferred from the BED file size when `n_samples` is known.
#'
#' @param bed Path to an uncompressed PLINK 1 SNP-major BED file.
#' @param bim Optional path to a BIM file or a data frame with at least two
#'   columns. Column 2 supplies marker IDs; missing `.` IDs use `CHR:BP` when
#'   the standard chromosome and position columns are available. A standard
#'   six-column BIM adds a `marker_map` attribute with the physical position
#'   and actual A1/A2 bases. With fewer than six BIM columns, actual bases
#'   cannot be traced and no `marker_map` is returned.
#' @param fam Optional path to a FAM file or a data frame with at least two
#'   columns. Columns 1 and 2 supply family and individual IDs.
#' @param n_samples Optional number of samples when `fam` is not supplied.
#' @param n_markers Optional number of markers when `bim` is not supplied.
#' @param allele Which BIM allele to count: `"A1"` (the default) or `"A2"`.
#'
#' @return A numeric sample-by-marker matrix with row and column names. Its
#'   `coded_allele` attribute records whether dosage counts BIM A1 or A2. For
#'   a standard six-column BIM, its `marker_map` attribute is ordered exactly
#'   as the matrix columns and contains chromosome, marker, position, A1, A2,
#'   coded_allele, and other_allele.
#' @export
read_plink_bed <- function(bed, bim = NULL, fam = NULL,
                           n_samples = NULL, n_markers = NULL,
                           allele = c("A1", "A2")) {
  allele <- match.arg(allele)
  .formats_validate_path(bed, "`bed`")
  if (!file.exists(bed) || dir.exists(bed)) {
    stop("`bed` must point to an existing file.", call. = FALSE)
  }
  if (grepl("\\.gz$", bed, ignore.case = TRUE)) {
    stop("Compressed BED files are not supported; provide an uncompressed BED file.",
         call. = FALSE)
  }

  bim_data <- .formats_read_sidecar(bim, "BIM", min_columns = 2L)
  fam_data <- .formats_read_sidecar(fam, "FAM", min_columns = 2L)
  if (!is.null(bim_data) && !is.null(n_markers) &&
      nrow(bim_data) != .formats_positive_integer(n_markers, "`n_markers`")) {
    stop("`n_markers` does not match the number of rows in `bim`.",
         call. = FALSE)
  }
  if (!is.null(fam_data) && !is.null(n_samples) &&
      nrow(fam_data) != .formats_positive_integer(n_samples, "`n_samples`")) {
    stop("`n_samples` does not match the number of rows in `fam`.",
         call. = FALSE)
  }

  n_samples <- if (!is.null(fam_data)) {
    nrow(fam_data)
  } else if (!is.null(n_samples)) {
    .formats_positive_integer(n_samples, "`n_samples`")
  } else {
    stop("Supply `fam` or `n_samples` to determine the sample count.",
         call. = FALSE)
  }
  n_markers <- if (!is.null(bim_data)) {
    nrow(bim_data)
  } else if (!is.null(n_markers)) {
    .formats_positive_integer(n_markers, "`n_markers`")
  } else {
    .formats_infer_bed_markers(bed, n_samples)
  }

  bytes_per_marker <- ceiling(n_samples / 4)
  file_size <- file.info(bed)$size
  expected_size <- 3 + bytes_per_marker * n_markers
  if (!isTRUE(file_size == expected_size)) {
    stop(sprintf(
      "BED file size is inconsistent with %d samples and %d markers (expected %d bytes, found %d).",
      n_samples, n_markers, expected_size, file_size
    ), call. = FALSE)
  }

  raw <- readBin(bed, what = "raw", n = as.integer(file_size))
  if (length(raw) < 3L || !identical(as.integer(raw[1:3]), c(108L, 27L, 1L))) {
    stop("BED must have the PLINK 1 SNP-major magic header 6c 1b 01.",
         call. = FALSE)
  }

  sample_ids <- .formats_fam_ids(fam_data, n_samples)
  marker_ids <- .formats_bim_ids(bim_data, n_markers)
  result <- matrix(
    NA_real_, nrow = n_samples, ncol = n_markers,
    dimnames = list(sample_ids, marker_ids)
  )
  sample_index <- seq_len(n_samples)
  byte_index <- (sample_index - 1L) %/% 4L + 1L
  shifts <- 2L * ((sample_index - 1L) %% 4L)
  decode <- if (identical(allele, "A1")) {
    c(2, NA_real_, 1, 0)
  } else {
    c(0, NA_real_, 1, 2)
  }
  for (j in seq_len(n_markers)) {
    start <- 3L + (j - 1L) * bytes_per_marker + 1L
    bytes <- as.integer(raw[start:(start + bytes_per_marker - 1L)])
    codes <- bitwAnd(bitwShiftR(bytes[byte_index], shifts), 3L)
    result[, j] <- decode[codes + 1L]
  }
  attr(result, "coded_allele") <- allele
  marker_map <- .formats_bim_marker_map(bim_data, marker_ids, allele)
  if (!is.null(marker_map)) attr(result, "marker_map") <- marker_map
  result
}

#' Read diploid genotypes from an uncompressed VCF file
#'
#' Reads VCF text records and returns alternate-allele dosage for biallelic
#' SNPs. `0/0`, `0/1`, and `1/1` become `0`, `1`, and `2`, respectively.
#' Missing GT values become `NA`. Only unphased diploid biallelic SNP calls
#' are supported; phased calls, multi-allelic variants, indels, and symbolic
#' alleles are rejected explicitly.
#'
#' @param vcf Path to an uncompressed VCF text file.
#' @param na_strings Character GT tokens to treat as missing.
#' @param samples Optional character vector of sample IDs to retain, in the
#'   requested order.
#'
#' @return A numeric sample-by-variant matrix with a `variant_map` attribute.
#'   The attribute is a data frame containing `chrom`, `pos`, `id`, `ref`, and
#'   `alt` for each matrix column.
#' @export
read_vcf_genotype <- function(vcf, na_strings = c(".", "./.", ".|."),
                              samples = NULL) {
  .formats_validate_path(vcf, "`vcf`")
  if (!file.exists(vcf) || dir.exists(vcf)) {
    stop("`vcf` must point to an existing file.", call. = FALSE)
  }
  if (grepl("\\.gz$", vcf, ignore.case = TRUE)) {
    stop("Compressed VCF files are not supported; provide uncompressed VCF text.",
         call. = FALSE)
  }
  if (!is.character(na_strings) || anyNA(na_strings)) {
    stop("`na_strings` must be a character vector without NA values.",
         call. = FALSE)
  }
  if (!is.null(samples) && (!is.character(samples) || anyNA(samples) ||
                            any(!nzchar(samples)) || anyDuplicated(samples))) {
    stop("`samples` must be a unique character vector without empty values.",
         call. = FALSE)
  }

  lines <- tryCatch(
    readLines(vcf, warn = FALSE),
    error = function(error) {
      stop("Could not read VCF: ", conditionMessage(error), call. = FALSE)
    }
  )
  header_rows <- which(startsWith(lines, "#CHROM"))
  if (length(header_rows) != 1L) {
    stop("VCF must contain exactly one #CHROM header line.", call. = FALSE)
  }
  header <- strsplit(lines[header_rows], "\\t", fixed = FALSE)[[1L]]
  if (length(header) < 10L ||
      !identical(header[seq_len(9L)],
                 c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"))) {
    stop("VCF #CHROM header must contain the standard 9 columns and at least one sample.",
         call. = FALSE)
  }
  available_samples <- header[-seq_len(9L)]
  if (anyNA(available_samples) || any(!nzchar(available_samples)) ||
      anyDuplicated(available_samples)) {
    stop("VCF sample IDs must be non-empty and unique.", call. = FALSE)
  }
  selected <- if (is.null(samples)) {
    seq_along(available_samples)
  } else {
    missing_samples <- setdiff(samples, available_samples)
    if (length(missing_samples) > 0L) {
      stop("Requested VCF sample(s) not found: ",
           paste(missing_samples, collapse = ", "), call. = FALSE)
    }
    match(samples, available_samples)
  }
  selected_names <- available_samples[selected]

  records <- lines[!startsWith(lines, "#") & nzchar(trimws(lines))]
  if (length(records) == 0L) {
    result <- matrix(NA_real_, nrow = length(selected), ncol = 0L,
                     dimnames = list(selected_names, character()))
    attr(result, "variant_map") <- data.frame(
      chrom = character(), pos = integer(), id = character(),
      ref = character(), alt = character(), stringsAsFactors = FALSE
    )
    return(result)
  }

  variant_map <- vector("list", length(records))
  result <- matrix(NA_real_, nrow = length(selected), ncol = length(records),
                   dimnames = list(selected_names, NULL))
  for (j in seq_along(records)) {
    fields <- strsplit(records[[j]], "\\t", fixed = FALSE)[[1L]]
    if (length(fields) != length(header)) {
      stop(sprintf("VCF record %d has %d fields; expected %d.",
                   j, length(fields), length(header)), call. = FALSE)
    }
    chrom <- fields[[1L]]
    pos <- suppressWarnings(as.integer(fields[[2L]]))
    id <- fields[[3L]]
    ref <- toupper(fields[[4L]])
    alt <- toupper(fields[[5L]])
    if (!nzchar(chrom) || is.na(pos) || pos < 1L) {
      stop(sprintf("VCF record %d has an invalid chromosome or position.", j),
           call. = FALSE)
    }
    if (grepl(",", alt, fixed = TRUE)) {
      stop(sprintf("VCF record %d is multi-allelic; only biallelic SNPs are supported.", j),
           call. = FALSE)
    }
    if (!grepl("^[ACGTN]$", ref) || !grepl("^[ACGTN]$", alt)) {
      if (nchar(ref) != 1L || nchar(alt) != 1L) {
        stop(sprintf("VCF record %d is an indel; only SNPs are supported.", j),
             call. = FALSE)
      }
      stop(sprintf("VCF record %d contains unsupported symbolic or non-DNA alleles.", j),
           call. = FALSE)
    }
    if (is.na(id) || !nzchar(id) || identical(id, ".")) {
      id <- paste(chrom, pos, ref, alt, sep = ":")
    }
    if (j > 1L && id %in% vapply(variant_map[seq_len(j - 1L)],
                                 `[[`, character(1), "id")) {
      stop(sprintf("VCF variant ID `%s` is duplicated.", id), call. = FALSE)
    }
    format_fields <- strsplit(fields[[9L]], ":", fixed = TRUE)[[1L]]
    gt_index <- match("GT", format_fields)
    if (is.na(gt_index)) {
      stop(sprintf("VCF record %d has no GT field in FORMAT.", j), call. = FALSE)
    }
    sample_values <- fields[9L + selected]
    for (i in seq_along(sample_values)) {
      gt_parts <- strsplit(sample_values[[i]], ":", fixed = TRUE)[[1L]]
      gt <- if (length(gt_parts) < gt_index) "" else gt_parts[[gt_index]]
      if (!nzchar(gt) || gt %in% na_strings) {
        result[i, j] <- NA_real_
      } else {
        if (grepl("|", gt, fixed = TRUE)) {
          stop(sprintf("VCF record %d contains phased genotype `%s`; phased calls are unsupported.",
                       j, gt), call. = FALSE)
        }
        alleles <- strsplit(gt, "/", fixed = TRUE)[[1L]]
        if (length(alleles) != 2L || any(!alleles %in% c("0", "1"))) {
          stop(sprintf("VCF record %d contains unsupported GT `%s`; expected unphased diploid 0/0, 0/1, or 1/1.",
                       j, gt), call. = FALSE)
        }
        result[i, j] <- sum(alleles == "1")
      }
    }
    variant_map[[j]] <- list(chrom = chrom, pos = pos, id = id,
                             ref = ref, alt = alt)
  }
  variant_ids <- vapply(variant_map, `[[`, character(1), "id")
  colnames(result) <- variant_ids
  attr(result, "variant_map") <- data.frame(
    chrom = vapply(variant_map, `[[`, character(1), "chrom"),
    pos = vapply(variant_map, `[[`, integer(1), "pos"),
    id = variant_ids,
    ref = vapply(variant_map, `[[`, character(1), "ref"),
    alt = vapply(variant_map, `[[`, character(1), "alt"),
    stringsAsFactors = FALSE
  )
  result
}

.formats_validate_path <- function(path, name) {
  if (!is.character(path) || length(path) != 1L || is.na(path) ||
      !nzchar(path)) {
    stop(sprintf("%s must be one non-empty character path.", name), call. = FALSE)
  }
  invisible(TRUE)
}

.formats_positive_integer <- function(value, name) {
  if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
      !is.finite(value) || value < 1 || value != floor(value) ||
      value > .Machine$integer.max) {
    stop(sprintf("%s must be one positive integer.", name), call. = FALSE)
  }
  as.integer(value)
}

.formats_read_sidecar <- function(path, type, min_columns) {
  if (is.null(path)) return(NULL)
  if (is.data.frame(path)) {
    data <- path
  } else {
    .formats_validate_path(path, sprintf("`%s`", tolower(type)))
    if (!file.exists(path) || dir.exists(path)) {
      stop(sprintf("`%s` must point to an existing file.", tolower(type)),
           call. = FALSE)
    }
    data <- tryCatch(
      utils::read.table(path, header = FALSE, sep = "", quote = "",
                        comment.char = "", stringsAsFactors = FALSE,
                        colClasses = "character", fill = FALSE),
      error = function(error) {
        stop(sprintf("Could not read %s file: %s", type,
                     conditionMessage(error)), call. = FALSE)
      }
    )
  }
  if (ncol(data) < min_columns) {
    stop(sprintf("%s input must contain at least %d columns.", type,
                 min_columns), call. = FALSE)
  }
  if (nrow(data) < 1L) {
    stop(sprintf("%s input must contain at least one row.", type),
         call. = FALSE)
  }
  data
}

.formats_infer_bed_markers <- function(bed, n_samples) {
  size <- file.info(bed)$size
  bytes_per_marker <- ceiling(n_samples / 4)
  payload <- size - 3
  if (payload < bytes_per_marker || payload %% bytes_per_marker != 0) {
    stop("Cannot infer marker count from BED size; supply `n_markers` or `bim`.",
         call. = FALSE)
  }
  as.integer(payload / bytes_per_marker)
}

.formats_fam_ids <- function(fam, n_samples) {
  if (is.null(fam)) return(paste0("sample_", seq_len(n_samples)))
  family <- as.character(fam[[1L]])
  individual <- as.character(fam[[2L]])
  if (anyNA(family) || anyNA(individual) || any(!nzchar(family)) ||
      any(!nzchar(individual))) {
    stop("FAM family and individual IDs must be non-empty.", call. = FALSE)
  }
  ids <- individual
  if (anyDuplicated(ids)) ids <- paste(family, individual, sep = ":")
  if (anyDuplicated(ids)) stop("FAM-derived sample IDs must be unique.", call. = FALSE)
  ids
}

.formats_bim_ids <- function(bim, n_markers) {
  if (is.null(bim)) return(paste0("marker_", seq_len(n_markers)))
  ids <- as.character(bim[[2L]])
  missing_id <- is.na(ids) | !nzchar(ids) | ids == "."
  if (any(missing_id)) {
    if (ncol(bim) < 4L) {
      stop("BIM rows with missing marker IDs require chromosome and position columns.",
           call. = FALSE)
    }
    fallback <- paste(as.character(bim[[1L]]), as.character(bim[[4L]]),
                      sep = ":")
    if (anyNA(fallback) || any(!nzchar(fallback))) {
      stop("BIM fallback marker IDs must be non-empty.", call. = FALSE)
    }
    ids[missing_id] <- fallback[missing_id]
  }
  if (anyNA(ids) || any(!nzchar(ids))) {
    stop("BIM marker IDs must be non-empty.", call. = FALSE)
  }
  if (anyDuplicated(ids)) stop("BIM marker IDs must be unique.", call. = FALSE)
  ids
}

.formats_bim_marker_map <- function(bim, marker_ids, allele) {
  if (is.null(bim) || ncol(bim) < 6L) return(NULL)
  if (length(marker_ids) != nrow(bim)) {
    stop("Internal error: BIM marker metadata has the wrong length.",
         call. = FALSE)
  }
  chromosome <- as.character(bim[[1L]])
  position <- as.character(bim[[4L]])
  a1 <- as.character(bim[[5L]])
  a2 <- as.character(bim[[6L]])
  invalid_allele <- is.na(a1) | is.na(a2) | !nzchar(a1) | !nzchar(a2) |
    a1 == "." | a2 == "."
  if (any(invalid_allele)) {
    stop("Standard BIM A1 and A2 alleles must be non-missing and non-empty.",
         call. = FALSE)
  }
  coded_allele <- if (identical(allele, "A1")) a1 else a2
  other_allele <- if (identical(allele, "A1")) a2 else a1
  marker_map <- data.frame(
    chromosome = chromosome,
    marker = as.character(marker_ids),
    position = position,
    a1 = a1,
    a2 = a2,
    coded_allele = coded_allele,
    other_allele = other_allele,
    stringsAsFactors = FALSE
  )
  marker_map
}
