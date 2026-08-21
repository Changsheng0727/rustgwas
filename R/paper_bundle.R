#' Export a reproducible paper analysis bundle.
#'
#' Writes the principal objects from a paper analysis to a directory together
#' with a session record, a parameter summary, and a machine-readable manifest.
#' Data frames and matrices are written as CSV files when they have ordinary
#' rectangular columns, and also as RDS files that preserve their original
#' class and attributes. Other objects are written as RDS files. Lists are
#' written as RDS files and their children are exported recursively under a
#' directory with the same base name.
#'
#' @param results A named list of analysis results. Data frames and matrices
#'   are exported as both CSV and RDS files when possible; the RDS copy is the
#'   original object, including its class and attributes. Lists are exported
#'   as RDS files and traversed recursively; all other objects are exported as
#'   RDS files.
#' @param output_dir Output directory for the bundle. It is created
#'   recursively when it does not exist. An existing path that is not a
#'   directory is rejected.
#' @param parameters Optional named list of analysis parameters. The complete
#'   list is saved as `parameters.rds`; a compact text and CSV summary is also
#'   written.
#' @param overwrite Logical; if `FALSE` (the default), any existing target
#'   artifact causes an error. If `TRUE`, only the target artifacts generated
#'   by this call may be replaced; unrelated files in `output_dir` are left
#'   untouched.
#'
#' @return A data frame with one row per exported result or metadata artifact.
#'   Columns include `relative_path`, `source`, `artifact_type`, `format`,
#'   `object_class`, and `bytes`. The returned object has class
#'   `rustgwas_paper_manifest` and an `output_dir` attribute. The manifest is
#'   also written to `manifest.csv` and `manifest.rds`.
#'
#' @details
#'   The bundle uses only base R and the standard `utils` package. Result
#'   names are converted to conservative ASCII file names; duplicate or
#'   empty child names receive a deterministic suffix. CSV-compatible data
#'   frames and matrices are written twice: the CSV copy remains convenient
#'   for inspection, while the RDS copy preserves the original object,
#'   including custom classes and attributes such as `variant_map` or model
#'   diagnostics. A list is both saved as one RDS object and traversed so that
#'   tabular children remain easy to inspect. Non-tabular children, including
#'   fitted model objects, are saved as RDS files.
#'
#'   Existing directories are not cleared. With `overwrite = TRUE`, files at
#'   planned target paths are replaced, but stale files from an earlier bundle
#'   remain. This function does not compress or convert large matrices to a
#'   sparse representation, and CSV export can be slow and memory intensive
#'   for large genomic data. Objects that cannot be serialized by `saveRDS()`
#'   are rejected. The returned manifest does not include the two manifest
#'   files themselves, avoiding a self-referential manifest.
#'
#' @examples
#' \dontrun{
#' results <- list(
#'   qc = data.frame(marker = c("m1", "m2"), call_rate = c(1, 0.98)),
#'   pca = matrix(c(1, 0, 0, 1), nrow = 2),
#'   model = list(method = "GBLUP", predictions = c(1.2, 1.5))
#' )
#' manifest <- export_paper_bundle(
#'   results,
#'   file.path(tempdir(), "paper_bundle"),
#'   parameters = list(seed = 42L, folds = 5L)
#' )
#' manifest
#' }
#' @export
export_paper_bundle <- function(results, output_dir, parameters = list(),
                                overwrite = FALSE) {
  .paper_bundle_validate_results(results)
  .paper_bundle_validate_parameters(parameters)
  .paper_bundle_validate_overwrite(overwrite)
  output_dir <- .paper_bundle_prepare_output_dir(output_dir)

  result_plans <- .paper_bundle_plan_results(results)
  result_files <- vapply(
    result_plans,
    function(item) item$relative_path,
    character(1)
  )
  result_dirs <- unique(vapply(
    result_plans,
    function(item) item$directory,
    character(1)
  ))
  result_dirs <- result_dirs[nzchar(result_dirs)]

  metadata_files <- c(
    "sessionInfo.txt",
    "parameters.txt",
    "parameters.csv",
    "parameters.rds",
    "manifest.csv",
    "manifest.rds"
  )
  all_files <- c(result_files, metadata_files)
  .paper_bundle_check_plan(
    output_dir = output_dir,
    files = all_files,
    directories = result_dirs,
    overwrite = overwrite
  )

  for (item in result_plans) {
    target <- file.path(output_dir, item$relative_path)
    .paper_bundle_write_atomic(
      target,
      overwrite = overwrite,
      writer = function(path) {
        if (identical(item$format, "csv")) {
          .paper_bundle_write_csv(item$object, path)
        } else {
          saveRDS(item$object, file = path, compress = TRUE)
        }
      }
    )
  }

  session_lines <- utils::capture.output(utils::sessionInfo())
  .paper_bundle_write_atomic(
    file.path(output_dir, "sessionInfo.txt"),
    overwrite = overwrite,
    writer = function(path) .paper_bundle_write_text(session_lines, path)
  )

  parameter_lines <- utils::capture.output(
    utils::str(parameters, give.attr = FALSE, max.level = 3L,
               list.len = 100L, vec.len = 20L)
  )
  .paper_bundle_write_atomic(
    file.path(output_dir, "parameters.txt"),
    overwrite = overwrite,
    writer = function(path) .paper_bundle_write_text(parameter_lines, path)
  )

  parameter_summary <- .paper_bundle_parameter_summary(parameters)
  .paper_bundle_write_atomic(
    file.path(output_dir, "parameters.csv"),
    overwrite = overwrite,
    writer = function(path) {
      .paper_bundle_write_csv(parameter_summary, path, row_names = FALSE)
    }
  )
  .paper_bundle_write_atomic(
    file.path(output_dir, "parameters.rds"),
    overwrite = overwrite,
    writer = function(path) saveRDS(parameters, file = path, compress = TRUE)
  )

  manifest <- .paper_bundle_build_manifest(
    output_dir = output_dir,
    result_plans = result_plans,
    metadata_files = metadata_files[seq_len(4L)]
  )
  class(manifest) <- c("rustgwas_paper_manifest", "data.frame")
  attr(manifest, "output_dir") <- output_dir

  .paper_bundle_write_atomic(
    file.path(output_dir, "manifest.csv"),
    overwrite = overwrite,
    writer = function(path) {
      .paper_bundle_write_csv(manifest, path, row_names = FALSE)
    }
  )
  .paper_bundle_write_atomic(
    file.path(output_dir, "manifest.rds"),
    overwrite = overwrite,
    writer = function(path) saveRDS(manifest, file = path, compress = TRUE)
  )

  manifest
}

.paper_bundle_validate_results <- function(results) {
  if (!is.list(results)) {
    stop("`results` must be a named list.", call. = FALSE)
  }
  if (length(results) == 0L) {
    return(invisible(TRUE))
  }
  result_names <- names(results)
  if (is.null(result_names) || length(result_names) != length(results) ||
      anyNA(result_names) || any(!nzchar(trimws(result_names)))) {
    stop("`results` must have unique, non-empty names.", call. = FALSE)
  }
  if (anyDuplicated(result_names)) {
    stop("`results` must have unique, non-empty names.", call. = FALSE)
  }
  invisible(TRUE)
}

.paper_bundle_validate_parameters <- function(parameters) {
  if (!is.list(parameters)) {
    stop("`parameters` must be a named list.", call. = FALSE)
  }
  if (length(parameters) > 0L) {
    parameter_names <- names(parameters)
    if (is.null(parameter_names) || length(parameter_names) != length(parameters) ||
        anyNA(parameter_names) || any(!nzchar(trimws(parameter_names))) ||
        anyDuplicated(parameter_names)) {
      stop("`parameters` must have unique, non-empty names.", call. = FALSE)
    }
  }
  invisible(TRUE)
}

.paper_bundle_validate_overwrite <- function(overwrite) {
  if (!is.logical(overwrite) || length(overwrite) != 1L || is.na(overwrite)) {
    stop("`overwrite` must be one non-missing logical value.", call. = FALSE)
  }
  invisible(TRUE)
}

.paper_bundle_prepare_output_dir <- function(output_dir) {
  if (!is.character(output_dir) || length(output_dir) != 1L ||
      is.na(output_dir) || !nzchar(output_dir)) {
    stop("`output_dir` must be one non-empty character path.", call. = FALSE)
  }
  output_dir <- path.expand(output_dir)
  if (file.exists(output_dir) && !dir.exists(output_dir)) {
    stop("`output_dir` exists but is not a directory.", call. = FALSE)
  }
  if (!dir.exists(output_dir)) {
    created <- dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    if (!isTRUE(created) && !dir.exists(output_dir)) {
      stop("Could not create `output_dir`.", call. = FALSE)
    }
  }
  normalized <- normalizePath(output_dir, winslash = "/", mustWork = TRUE)
  if (!dir.exists(normalized)) {
    stop("`output_dir` is not a directory.", call. = FALSE)
  }
  normalized
}

.paper_bundle_ascii_name <- function(value, fallback = "item") {
  value <- as.character(value)[1L]
  if (is.na(value) || !nzchar(trimws(value))) {
    value <- fallback
  }
  converted <- iconv(value, from = "", to = "ASCII//TRANSLIT", sub = "_")
  if (is.na(converted) || !nzchar(converted)) {
    converted <- fallback
  }
  converted <- gsub("[^A-Za-z0-9._-]+", "_", converted)
  converted <- gsub("^[.]+", "_", converted)
  converted <- gsub("_+", "_", converted)
  converted <- sub("[ .]+$", "", converted)
  if (!nzchar(converted) || converted %in% c(".", "..")) {
    converted <- fallback
  }
  windows_stem <- toupper(sub("\\..*$", "", converted))
  reserved <- c("CON", "PRN", "AUX", "NUL", paste0("COM", 1:9),
                paste0("LPT", 1:9))
  if (windows_stem %in% reserved) {
    converted <- paste0("_", converted)
  }
  converted
}

.paper_bundle_child_names <- function(value) {
  raw_names <- names(value)
  if (is.null(raw_names)) {
    raw_names <- rep("", length(value))
  }
  labels <- vapply(
    seq_along(value),
    function(index) {
      fallback <- paste0("item_", index)
      raw <- raw_names[[index]]
      if (is.na(raw) || !nzchar(trimws(raw))) fallback else raw
    },
    character(1)
  )
  safe_names <- vapply(
    seq_along(labels),
    function(index) .paper_bundle_ascii_name(labels[[index]],
                                              paste0("item_", index)),
    character(1)
  )
  make.unique(safe_names, sep = "__")
}

.paper_bundle_object_class <- function(object) {
  object_class <- class(object)
  if (is.null(object_class) || length(object_class) == 0L) {
    object_class <- typeof(object)
  }
  paste(object_class, collapse = "|")
}

.paper_bundle_csv_compatible <- function(object) {
  if (is.data.frame(object)) {
    return(!any(vapply(object, is.list, logical(1))))
  }
  is.matrix(object) && !is.list(object)
}

.paper_bundle_plan_node <- function(object, source, relative_base,
                                    directory = "") {
  if (.paper_bundle_csv_compatible(object)) {
    return(list(
      list(
        object = object,
        source = source,
        relative_path = paste0(relative_base, ".csv"),
        directory = directory,
        format = "csv",
        artifact_type = "result"
      ),
      list(
        object = object,
        source = source,
        relative_path = paste0(relative_base, ".rds"),
        directory = directory,
        format = "rds",
        artifact_type = "result"
      )
    ))
  }

  if (!is.list(object) || is.data.frame(object)) {
    return(list(list(
      object = object,
      source = source,
      relative_path = paste0(relative_base, ".rds"),
      directory = directory,
      format = "rds",
      artifact_type = "result"
    )))
  }

  plans <- list(list(
    object = object,
    source = source,
    relative_path = paste0(relative_base, ".rds"),
    directory = directory,
    format = "rds",
    artifact_type = "result"
  ))
  if (length(object) == 0L) {
    return(plans)
  }

  child_dir <- relative_base
  child_names <- .paper_bundle_child_names(object)
  for (index in seq_along(object)) {
    raw_name <- names(object)[[index]]
    if (is.null(raw_name) || is.na(raw_name) || !nzchar(raw_name)) {
      raw_name <- paste0("item_", index)
    }
    child_source <- paste0(source, "$", raw_name)
    child_plans <- .paper_bundle_plan_node(
      object[[index]],
      source = child_source,
      relative_base = file.path(child_dir, child_names[[index]]),
      directory = child_dir
    )
    plans <- c(plans, child_plans)
  }
  plans
}

.paper_bundle_plan_results <- function(results) {
  if (length(results) == 0L) {
    return(list())
  }
  result_names <- .paper_bundle_child_names(results)
  raw_names <- names(results)
  plans <- list()
  for (index in seq_along(results)) {
    plans <- c(
      plans,
      .paper_bundle_plan_node(
        results[[index]],
        source = paste0("results$", raw_names[[index]]),
        relative_base = file.path("results", result_names[[index]]),
        directory = "results"
      )
    )
  }
  plans
}

.paper_bundle_check_plan <- function(output_dir, files, directories,
                                     overwrite) {
  files <- unique(files)
  directories <- unique(c("results", directories))
  for (relative_dir in directories) {
    directory <- file.path(output_dir, relative_dir)
    if (file.exists(directory) && !dir.exists(directory)) {
      stop("Planned directory is blocked by an existing file: ",
           relative_dir, call. = FALSE)
    }
  }
  for (relative_file in files) {
    target <- file.path(output_dir, relative_file)
    if (dir.exists(target)) {
      stop("Planned file path is an existing directory: ", relative_file,
           call. = FALSE)
    }
    if (file.exists(target) && !isTRUE(overwrite)) {
      stop("Refusing to overwrite existing artifact: ", relative_file,
           ". Use `overwrite = TRUE` to replace planned artifacts.",
           call. = FALSE)
    }
    parent <- dirname(target)
    if (file.exists(parent) && !dir.exists(parent)) {
      stop("Artifact parent is blocked by an existing file: ",
           relative_file, call. = FALSE)
    }
  }
  invisible(TRUE)
}

.paper_bundle_write_atomic <- function(path, overwrite, writer) {
  parent <- dirname(path)
  if (!dir.exists(parent)) {
    created <- dir.create(parent, recursive = TRUE, showWarnings = FALSE)
    if (!isTRUE(created) && !dir.exists(parent)) {
      stop("Could not create artifact directory: ", parent, call. = FALSE)
    }
  }
  if (dir.exists(path)) {
    stop("Cannot write artifact because the target is a directory: ", path,
         call. = FALSE)
  }
  temporary <- tempfile(
    pattern = paste0(".", .paper_bundle_ascii_name(basename(path)), "_"),
    tmpdir = parent
  )
  on.exit(unlink(temporary, force = TRUE), add = TRUE)
  tryCatch(
    writer(temporary),
    error = function(error) {
      stop("Could not write artifact `", path, "`: ",
           conditionMessage(error), call. = FALSE)
    }
  )
  if (file.exists(path)) {
    if (!isTRUE(overwrite)) {
      stop("Refusing to overwrite existing artifact: ", path, call. = FALSE)
    }
    unlink(path, force = TRUE)
    if (file.exists(path)) {
      stop("Could not replace existing artifact: ", path, call. = FALSE)
    }
  }
  if (!isTRUE(file.rename(temporary, path))) {
    stop("Could not finalize artifact: ", path, call. = FALSE)
  }
  invisible(path)
}

.paper_bundle_write_text <- function(lines, path) {
  connection <- file(path, open = "wt", encoding = "UTF-8")
  on.exit(close(connection), add = TRUE)
  writeLines(as.character(lines), connection, useBytes = TRUE)
  invisible(path)
}

.paper_bundle_write_csv <- function(object, path, row_names = TRUE) {
  if (is.matrix(object)) {
    object <- as.data.frame(object, check.names = FALSE,
                            stringsAsFactors = FALSE)
  }
  if (!is.data.frame(object)) {
    stop("CSV export requires a data frame or matrix.", call. = FALSE)
  }
  utils::write.csv(
    object,
    file = path,
    row.names = row_names,
    na = "NA",
    fileEncoding = "UTF-8"
  )
  invisible(path)
}

.paper_bundle_parameter_summary <- function(parameters) {
  if (length(parameters) == 0L) {
    return(data.frame(
      name = character(),
      class = character(),
      length = integer(),
      summary = character(),
      stringsAsFactors = FALSE
    ))
  }
  parameter_names <- names(parameters)
  summary_text <- vapply(
    seq_along(parameters),
    function(index) {
      description <- utils::capture.output(
        utils::str(parameters[[index]], give.attr = FALSE, max.level = 1L)
      )
      paste(description, collapse = " ")
    },
    character(1)
  )
  summary_text <- vapply(
    summary_text,
    function(value) {
      if (nchar(value) > 2000L) paste0(substr(value, 1L, 1997L), "...")
      else value
    },
    character(1)
  )
  data.frame(
    name = parameter_names,
    class = vapply(parameters, .paper_bundle_object_class, character(1)),
    length = as.integer(vapply(parameters, length, integer(1))),
    summary = summary_text,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

.paper_bundle_build_manifest <- function(output_dir, result_plans,
                                         metadata_files) {
  metadata <- lapply(
    metadata_files,
    function(relative_path) list(
      relative_path = relative_path,
      source = sub("\\.[^.]+$", "", relative_path),
      artifact_type = "metadata",
      format = sub("^.*\\.", "", relative_path),
      object_class = if (identical(relative_path, "parameters.rds")) {
        "list"
      } else if (identical(relative_path, "parameters.csv")) {
        "data.frame"
      } else {
        "character"
      }
    )
  )
  result_entries <- lapply(
    result_plans,
    function(item) list(
      relative_path = gsub("\\\\", "/", item$relative_path),
      source = item$source,
      artifact_type = item$artifact_type,
      format = item$format,
      object_class = .paper_bundle_object_class(item$object)
    )
  )
  entries <- c(result_entries, metadata)
  manifest <- data.frame(
    relative_path = vapply(entries, function(item) item$relative_path,
                           character(1)),
    source = vapply(entries, function(item) item$source, character(1)),
    artifact_type = vapply(entries, function(item) item$artifact_type,
                           character(1)),
    format = vapply(entries, function(item) item$format, character(1)),
    object_class = vapply(entries, function(item) item$object_class,
                          character(1)),
    bytes = NA_real_,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  for (index in seq_len(nrow(manifest))) {
    artifact <- file.path(output_dir, manifest$relative_path[[index]])
    size <- file.info(artifact)$size
    if (is.na(size)) {
      stop("Could not determine artifact size: ", manifest$relative_path[[index]],
           call. = FALSE)
    }
    manifest$bytes[[index]] <- as.double(size)
  }
  manifest
}
