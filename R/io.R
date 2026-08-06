#' Read a sample-by-marker genotype table
#'
#' Reads a CSV/TSV-like text file whose first selected column contains sample
#' identifiers and whose remaining columns contain diploid genotype dosages.
#' Missing values are returned as `NA`. Marker names are taken from the header
#' when `header = TRUE`; otherwise base R's default names are used.
#'
#' @param path Path to a delimited text file.
#' @param sample_column One-based column number, or (when `header = TRUE`) a
#'   column name, containing sample identifiers.
#' @param sep Field separator, normally `"\\t"` or `","`.
#' @param header Logical; whether the first line contains column names.
#' @param na_strings Character values that should be interpreted as missing.
#' @param check_names Logical; passed to [utils::read.table()] to control
#'   syntactic repair of marker names.
#'
#' @return A numeric matrix with samples in rows, markers in columns, sample
#'   identifiers as row names, and marker identifiers as column names.
#' @export
read_genotype_table <- function(path, sample_column = 1, sep = "\t",
                                header = TRUE,
                                na_strings = c("NA", "-", "."),
                                check_names = FALSE) {
  .validate_io_path(path, "`path`")
  .validate_io_separator(sep)
  if (!file.exists(path) || dir.exists(path)) {
    stop("path must point to an existing input file.", call. = FALSE)
  }
  if (!is.logical(header) || length(header) != 1L || is.na(header)) {
    stop("`header` must be one non-missing logical value.", call. = FALSE)
  }
  if (!is.logical(check_names) || length(check_names) != 1L ||
      is.na(check_names)) {
    stop("`check_names` must be one non-missing logical value.", call. = FALSE)
  }
  if (!is.character(na_strings) || anyNA(na_strings)) {
    stop("`na_strings` must be a character vector without NA values.",
         call. = FALSE)
  }
  if (!is.numeric(sample_column) && !is.character(sample_column)) {
    stop("`sample_column` must be a column number or column name.",
         call. = FALSE)
  }
  if (length(sample_column) != 1L || is.na(sample_column)) {
    stop("`sample_column` must contain exactly one non-missing value.",
         call. = FALSE)
  }
  if (is.numeric(sample_column) &&
      (!is.finite(sample_column) || sample_column != floor(sample_column) ||
       sample_column < 1 || sample_column > .Machine$integer.max)) {
    stop("Numeric `sample_column` must be a positive integer.", call. = FALSE)
  }
  if (is.character(sample_column) && !isTRUE(header)) {
    stop("A character `sample_column` requires `header = TRUE`.",
         call. = FALSE)
  }

  table <- tryCatch(
    utils::read.table(
      file = path,
      header = header,
      sep = sep,
      quote = "\"",
      comment.char = "",
      na.strings = na_strings,
      colClasses = "character",
      check.names = check_names,
      stringsAsFactors = FALSE,
      strip.white = TRUE,
      blank.lines.skip = TRUE,
      fill = FALSE
    ),
    error = function(error) {
      stop("Could not read genotype table: ", conditionMessage(error),
           call. = FALSE)
    }
  )
  if (nrow(table) == 0L || ncol(table) < 2L) {
    stop("The genotype table must contain samples and at least one marker.",
         call. = FALSE)
  }

  sample_index <- if (is.character(sample_column)) {
    match(sample_column, names(table))
  } else {
    as.integer(sample_column)
  }
  if (is.na(sample_index) || sample_index > ncol(table)) {
    stop("`sample_column` does not identify a column in the input table.",
         call. = FALSE)
  }

  sample_ids <- as.character(table[[sample_index]])
  if (anyNA(sample_ids) || any(!nzchar(trimws(sample_ids)))) {
    stop("Sample identifiers must be non-missing and non-empty.",
         call. = FALSE)
  }
  if (anyDuplicated(sample_ids)) {
    stop("Sample identifiers must be unique.", call. = FALSE)
  }

  marker_index <- setdiff(seq_len(ncol(table)), sample_index)
  marker_ids <- names(table)[marker_index]
  if (length(marker_ids) == 0L || anyNA(marker_ids) ||
      any(!nzchar(trimws(marker_ids)))) {
    stop("Marker identifiers must be non-missing and non-empty.",
         call. = FALSE)
  }
  if (anyDuplicated(marker_ids)) {
    stop("Marker identifiers must be unique.", call. = FALSE)
  }

  genotype <- matrix(
    NA_real_, nrow = nrow(table), ncol = length(marker_index),
    dimnames = list(sample_ids, marker_ids)
  )
  for (j in seq_along(marker_index)) {
    raw <- as.character(table[[marker_index[[j]]]])
    raw[!is.na(raw) & raw %in% na_strings] <- NA_character_
    values <- suppressWarnings(as.numeric(raw))
    invalid <- !is.na(raw) & is.na(values)
    if (any(invalid)) {
      bad <- unique(raw[invalid])
      stop(sprintf(
        "Marker `%s` contains non-numeric genotype value(s): %s.",
        marker_ids[[j]], paste(utils::head(bad, 3L), collapse = ", ")
      ), call. = FALSE)
    }
    genotype[, j] <- values
  }
  .validate_io_dosages(genotype)
  genotype
}

#' Write a sample-by-marker genotype table
#'
#' Writes genotype dosages as a delimited text file with sample identifiers in
#' the first column and marker identifiers in the header. The output can be
#' read back with [read_genotype_table()] using the same `sep`.
#'
#' @param geno A numeric sample-by-marker matrix or numeric data frame. It must
#'   have unique, non-empty row names and column names.
#' @param path Output file path. An existing file is overwritten.
#' @param sep Field separator, normally `"\\t"` or `","`.
#' @param na Text used for missing genotype values.
#'
#' @return `path`, invisibly.
#' @export
write_genotype_table <- function(geno, path, sep = "\t", na = "NA") {
  .validate_io_path(path, "`path`")
  .validate_io_separator(sep)
  if (!dir.exists(dirname(path))) {
    stop("The directory containing path does not exist.", call. = FALSE)
  }
  if (!is.character(na) || length(na) != 1L || is.na(na) || !nzchar(na)) {
    stop("`na` must be one non-empty character value.", call. = FALSE)
  }
  if (is.data.frame(geno)) {
    if (!all(vapply(geno, is.numeric, logical(1)))) {
      stop("`geno` data frames must contain numeric columns only.",
           call. = FALSE)
    }
    geno <- as.matrix(geno)
  }
  if (!is.matrix(geno) || !is.numeric(geno) || nrow(geno) == 0L ||
      ncol(geno) == 0L) {
    stop("`geno` must be a non-empty numeric matrix or data frame.",
         call. = FALSE)
  }
  .validate_io_dosages(geno)
  sample_ids <- rownames(geno)
  marker_ids <- colnames(geno)
  if (is.null(sample_ids) || is.null(marker_ids)) {
    stop("`geno` must have sample row names and marker column names.",
         call. = FALSE)
  }
  if (anyNA(sample_ids) || any(!nzchar(trimws(sample_ids))) ||
      anyDuplicated(sample_ids)) {
    stop("Sample row names must be non-missing, non-empty, and unique.",
         call. = FALSE)
  }
  if (anyNA(marker_ids) || any(!nzchar(trimws(marker_ids))) ||
      anyDuplicated(marker_ids)) {
    stop("Marker column names must be non-missing, non-empty, and unique.",
         call. = FALSE)
  }

  output <- as.data.frame(geno, check.names = FALSE, stringsAsFactors = FALSE)
  utils::write.table(
    output,
    file = path,
    sep = sep,
    quote = FALSE,
    na = na,
    row.names = TRUE,
    col.names = NA,
    qmethod = "double"
  )
  invisible(path)
}

.validate_io_path <- function(path, name) {
  if (!is.character(path) || length(path) != 1L || is.na(path) ||
      !nzchar(path)) {
    stop(sprintf("%s must be one non-empty character path.", name),
         call. = FALSE)
  }
  invisible(TRUE)
}

.validate_io_separator <- function(sep) {
  if (!is.character(sep) || length(sep) != 1L || is.na(sep) ||
      !nzchar(sep)) {
    stop("`sep` must be one non-empty character separator.", call. = FALSE)
  }
  invisible(TRUE)
}

.validate_io_dosages <- function(geno) {
  if (any(is.nan(geno)) || any(is.infinite(geno))) {
    stop("Genotypes may contain only finite dosages or NA.", call. = FALSE)
  }
  observed <- geno[!is.na(geno)]
  if (length(observed) > 0L &&
      (any(observed < 0 | observed > 2) ||
       any(abs(observed - round(observed)) > sqrt(.Machine$double.eps)))) {
    stop("Genotypes must be diploid dosages 0, 1, or 2, with NA for missing values.",
         call. = FALSE)
  }
  invisible(TRUE)
}
