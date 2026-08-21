.plot_resolve_column <- function(x, column, label) {
  if (length(column) != 1L || is.na(column)) {
    stop(sprintf("`%s` must be one column name or index.", label),
         call. = FALSE)
  }
  if (is.numeric(column)) {
    if (!is.finite(column) || column != as.integer(column) ||
        column < 1L || column > ncol(x)) {
      stop(sprintf("`%s` is not a valid column index.", label), call. = FALSE)
    }
    return(x[[as.integer(column)]])
  }
  if (is.character(column) && column %in% names(x)) {
    return(x[[column]])
  }
  stop(sprintf("Column `%s` was not found in the input data.", column),
       call. = FALSE)
}

.plot_marker_ids <- function(x) {
  choices <- c("marker", "marker_id", "SNP", "snp", "id", "ID")
  hit <- intersect(choices, names(x))
  if (length(hit) > 0L) {
    ids <- as.character(x[[hit[[1L]]]])
    if (anyNA(ids) || any(!nzchar(ids))) {
      stop("The marker ID column must contain non-empty values.", call. = FALSE)
    }
    return(ids)
  }
  rn <- rownames(x)
  if (!is.null(rn) && length(rn) == nrow(x) &&
      !identical(rn, as.character(seq_len(nrow(x))))) {
    return(rn)
  }
  paste0("marker_", seq_len(nrow(x)))
}

.plot_validate_p <- function(p, label = "p-values") {
  if (!is.numeric(p) || !is.null(dim(p))) {
    stop(sprintf("`%s` must be a numeric vector.", label), call. = FALSE)
  }
  if (any(is.nan(p)) || any(is.infinite(p)) ||
      any(p < 0 | p > 1, na.rm = TRUE)) {
    stop(sprintf("`%s` must contain values in [0, 1] or NA.", label),
         call. = FALSE)
  }
  as.double(p)
}

.plot_chromosome_order <- function(chromosome) {
  text <- as.character(chromosome)
  core <- sub("^chr", "", text, ignore.case = TRUE)
  numeric_part <- suppressWarnings(as.numeric(core))
  special <- match(toupper(core), c("X", "Y", "XY", "MT", "M"))
  numeric_key <- ifelse(!is.na(numeric_part),
                        sprintf("0_%020.8f", numeric_part),
                        ifelse(!is.na(special),
                               sprintf("1_%02d", special),
                               paste0("2_", toupper(text))))
  unique(text[order(numeric_key, text)])
}

.plot_call <- function(fun, dots, required) {
  args <- dots
  args[names(required)] <- required
  do.call(fun, args)
}

#' Draw a publication-style Manhattan plot.
#'
#' The input is normally the data frame returned by [gwas_scan()]. The plot
#' uses `chromosome_col` and `position_col` when supplied; otherwise marker
#' order is used within chromosomes, or across the complete marker table when
#' no chromosome column is present. Chromosome labels may be numeric or text.
#'
#' P-values that are `NA` are omitted. Exact zero p-values are displayed at a
#' finite upper plotting coordinate while their original value is retained in
#' the returned data.
#'
#' @param gwas A data frame containing GWAS results.
#' @param chromosome_col Optional chromosome column name or one-based index.
#' @param position_col Optional physical-position column name or index.
#' @param p_col P-value column name or one-based index.
#' @param genomewide Genome-wide significance threshold in `(0, 1)`.
#' @param suggestive Suggestive significance threshold in `(0, 1)`.
#' @param colors Two alternating chromosome colors.
#' @param main Plot title.
#' @param ... Additional graphical parameters passed to [plot()].
#' @return Invisibly, a data frame containing the plotted coordinates and
#'   marker metadata.
#' @export
plot_manhattan <- function(gwas, chromosome_col = NULL, position_col = NULL,
                           p_col = "p_value", genomewide = 5e-8,
                           suggestive = 1e-5,
                           colors = c("#2C3E50", "#1F77B4"),
                           main = "Manhattan plot", ...) {
  if (!is.data.frame(gwas) || nrow(gwas) == 0L) {
    stop("`gwas` must be a non-empty data frame.", call. = FALSE)
  }
  p <- .plot_validate_p(.plot_resolve_column(gwas, p_col, "p_col"),
                        "p-values")
  if (length(genomewide) != 1L || !is.finite(genomewide) ||
      genomewide <= 0 || genomewide >= 1) {
    stop("`genomewide` must be one probability in (0, 1).", call. = FALSE)
  }
  if (length(suggestive) != 1L || !is.finite(suggestive) ||
      suggestive <= 0 || suggestive >= 1) {
    stop("`suggestive` must be one probability in (0, 1).", call. = FALSE)
  }
  if (genomewide >= suggestive) {
    stop("`genomewide` must be smaller than `suggestive`.", call. = FALSE)
  }
  if (!is.character(colors) || length(colors) < 2L || anyNA(colors) ||
      any(!nzchar(colors))) {
    stop("`colors` must contain at least two non-empty color values.",
         call. = FALSE)
  }

  chromosome <- if (is.null(chromosome_col)) {
    rep("All", nrow(gwas))
  } else {
    value <- .plot_resolve_column(gwas, chromosome_col, "chromosome_col")
    if (!(is.numeric(value) || is.character(value) || is.factor(value))) {
      stop("The chromosome column must be numeric, character, or factor.",
           call. = FALSE)
    }
    as.character(value)
  }
  if (anyNA(chromosome) || any(!nzchar(chromosome))) {
    stop("The chromosome column must not contain missing or empty values.",
         call. = FALSE)
  }
  position <- if (is.null(position_col)) {
    NULL
  } else {
    value <- .plot_resolve_column(gwas, position_col, "position_col")
    if (!is.numeric(value) || !is.null(dim(value)) || anyNA(value) ||
        any(!is.finite(value)) || any(value < 0)) {
      stop("The position column must contain finite non-negative numbers.",
           call. = FALSE)
    }
    as.double(value)
  }

  chromosome_levels <- .plot_chromosome_order(chromosome)
  chromosome_index <- match(chromosome, chromosome_levels)
  if (is.null(position)) {
    position <- stats::ave(seq_len(nrow(gwas)), chromosome_index,
                           FUN = seq_along)
  }
  original_index <- seq_len(nrow(gwas))
  order_index <- order(chromosome_index, position, original_index)
  chromosome_index <- chromosome_index[order_index]
  chromosome <- chromosome[order_index]
  position <- position[order_index]
  p <- p[order_index]
  marker <- .plot_marker_ids(gwas)[order_index]

  width <- as.numeric(tapply(position, chromosome_index, max))
  if (any(!is.finite(width))) {
    stop("Unable to determine chromosome plotting widths.", call. = FALSE)
  }
  gap <- if (is.null(position_col)) 1 else max(width, 1) * 0.02
  offsets <- c(0, cumsum(width + gap))
  offsets <- offsets[seq_along(width)]
  cumulative_position <- offsets[chromosome_index] + position

  log10_p <- rep(NA_real_, length(p))
  positive_p <- !is.na(p) & p > 0
  log10_p[positive_p] <- -log10(p[positive_p])
  finite_log10_p <- log10_p[is.finite(log10_p)]
  finite_max <- if (length(finite_log10_p)) max(finite_log10_p) else 1
  zero_cap <- max(1, finite_max + 1)
  plot_log10_p <- log10_p
  plot_log10_p[!is.na(p) & p == 0] <- zero_cap
  threshold_y <- -log10(c(suggestive, genomewide))
  y_max <- max(c(plot_log10_p, threshold_y), na.rm = TRUE)
  y_max <- max(1, y_max * 1.05)
  x_max <- max(cumulative_position, na.rm = TRUE)
  x_limits <- range(c(0, x_max), finite = TRUE)
  if (diff(x_limits) == 0) x_limits <- x_limits + c(-0.5, 0.5)

  dots <- list(...)
  plot_args <- list(
    x = cumulative_position,
    y = plot_log10_p,
    type = "n",
    xaxt = "n",
    xlab = "Chromosome",
    ylab = expression(-log[10](italic(p))),
    main = main,
    xlim = x_limits,
    ylim = c(0, y_max)
  )
  plot_args[names(dots)] <- dots
  plot_args$x <- cumulative_position
  plot_args$y <- plot_log10_p
  plot_args$type <- "n"
  plot_args$xaxt <- "n"
  .plot_call(graphics::plot, list(), plot_args)

  for (i in seq_along(chromosome_levels)) {
    keep <- chromosome_index == i & !is.na(plot_log10_p)
    if (any(keep)) {
      graphics::points(cumulative_position[keep], plot_log10_p[keep],
                       col = colors[(i - 1L) %% length(colors) + 1L], pch = 20)
    }
  }
  centers <- vapply(seq_along(chromosome_levels), function(i) {
    mean(cumulative_position[chromosome_index == i])
  }, numeric(1L))
  graphics::axis(1, at = centers, labels = chromosome_levels, las = 1)
  graphics::abline(h = threshold_y[[1L]], col = "#7F8C8D", lty = 3, lwd = 1.2)
  graphics::abline(h = threshold_y[[2L]], col = "#C0392B", lty = 2, lwd = 1.2)
  usr <- graphics::par("usr")
  label_x <- usr[1L] + 0.01 * diff(usr[1:2])
  graphics::text(label_x, threshold_y[[1L]], "suggestive", pos = 4,
                 offset = 0.2, cex = 0.8, col = "#7F8C8D", xpd = NA)
  graphics::text(label_x, threshold_y[[2L]], "genome-wide", pos = 4,
                 offset = 0.2, cex = 0.8, col = "#C0392B", xpd = NA)

  data.frame(
    marker = marker,
    chromosome = chromosome,
    position = as.double(position),
    p_value = p,
    log10_p = log10_p,
    plot_log10_p = plot_log10_p,
    cumulative_position = as.double(cumulative_position),
    chromosome_index = as.integer(chromosome_index),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

#' Draw a publication-style GWAS quantile-quantile plot.
#'
#' @param gwas_or_p A numeric vector of p-values or a GWAS result data frame.
#' @param p_col P-value column name or one-based index when `gwas_or_p` is a
#'   data frame.
#' @param main Plot title.
#' @param ... Additional graphical parameters passed to [plot()].
#' @return Invisibly, a list with the cleaned p-values, theoretical values,
#'   observed values, and finite plotting coordinates.
#' @export
plot_qq <- function(gwas_or_p, p_col = "p_value", main = "GWAS QQ plot", ...) {
  if (is.data.frame(gwas_or_p)) {
    p <- .plot_resolve_column(gwas_or_p, p_col, "p_col")
  } else {
    p <- gwas_or_p
  }
  p <- .plot_validate_p(p, "p-values")
  p <- p[!is.na(p)]
  if (length(p) == 0L) {
    stop("At least one non-missing p-value is required.", call. = FALSE)
  }
  p <- sort(p, decreasing = FALSE)
  n <- length(p)
  theoretical <- -log10(stats::ppoints(n))
  observed <- rep(NA_real_, n)
  positive <- p > 0
  observed[positive] <- -log10(p[positive])
  finite_observed <- observed[is.finite(observed)]
  observed_cap <- if (length(finite_observed)) max(finite_observed) + 1 else 1
  plot_observed <- observed
  plot_observed[!is.finite(plot_observed)] <- observed_cap
  max_value <- max(c(theoretical, plot_observed), na.rm = TRUE)
  limits <- c(0, max(1, max_value * 1.05))

  dots <- list(...)
  plot_args <- list(
    x = theoretical,
    y = plot_observed,
    xlab = expression(Expected~~-log[10](italic(p))),
    ylab = expression(Observed~~-log[10](italic(p))),
    main = main,
    pch = 20,
    col = "#1F4E79",
    xlim = limits,
    ylim = limits
  )
  plot_args[names(dots)] <- dots
  plot_args$x <- theoretical
  plot_args$y <- plot_observed
  .plot_call(graphics::plot, list(), plot_args)
  graphics::abline(0, 1, col = "#7F8C8D", lty = 2, lwd = 1.2)
  if (any(!is.finite(observed))) {
    graphics::points(theoretical[!is.finite(observed)], plot_observed[!is.finite(observed)],
                     pch = 20, col = "#C0392B")
  }

  data.frame(
    p_value = p,
    theoretical = theoretical,
    observed = observed,
    plot_observed = plot_observed,
    stringsAsFactors = FALSE
  )
}

#' Plot observed versus genomic-prediction values.
#'
#' The plot includes a one-to-one reference line and, when estimable, a least
#' squares regression line. Missing pairs are removed before calculating the
#' metrics and drawing the plot.
#'
#' @param observed Numeric observed phenotype values.
#' @param predicted Numeric genomic prediction values of the same length.
#' @param main Plot title.
#' @param ... Additional graphical parameters passed to [plot()].
#' @return Invisibly, a list with a one-row metrics data frame and the complete
#'   pairwise-complete plotting data.
#' @export
plot_prediction <- function(observed, predicted, main = "Genomic prediction",
                            ...) {
  if (!is.numeric(observed) || !is.null(dim(observed)) ||
      !is.numeric(predicted) || !is.null(dim(predicted)) ||
      length(observed) != length(predicted)) {
    stop("`observed` and `predicted` must be numeric vectors of equal length.",
         call. = FALSE)
  }
  if (any(is.nan(observed)) || any(is.infinite(observed)) ||
      any(is.nan(predicted)) || any(is.infinite(predicted))) {
    stop("Prediction inputs may contain finite values or NA only.",
         call. = FALSE)
  }
  keep <- !is.na(observed) & !is.na(predicted)
  if (sum(keep) < 2L) {
    stop("At least two complete observed/predicted pairs are required.",
         call. = FALSE)
  }
  obs <- as.double(observed[keep])
  pred <- as.double(predicted[keep])
  fit <- tryCatch(stats::lm.fit(cbind(1, obs), pred),
                  error = function(e) NULL)
  fitted <- if (!is.null(fit)) as.double(fit$fitted.values) else rep(NA_real_,
                                                                       length(obs))
  residual <- pred - obs
  rmse <- sqrt(mean(residual^2))
  mae <- mean(abs(residual))
  bias <- mean(residual)
  correlation <- if (stats::sd(obs) > 0 && stats::sd(pred) > 0) {
    stats::cor(obs, pred)
  } else {
    NA_real_
  }
  observed_sse <- sum((obs - mean(obs))^2)
  r_squared <- if (observed_sse > 0) {
    1 - sum(residual^2) / observed_sse
  } else {
    NA_real_
  }
  slope <- if (!is.null(fit) && length(fit$coefficients) >= 2L) {
    unname(fit$coefficients[[2L]])
  } else {
    NA_real_
  }
  intercept <- if (!is.null(fit)) unname(fit$coefficients[[1L]]) else NA_real_

  limits <- range(c(obs, pred), finite = TRUE)
  span <- diff(limits)
  if (span == 0) span <- max(abs(limits), 1)
  limits <- limits + c(-0.05, 0.05) * span
  dots <- list(...)
  plot_args <- list(
    x = obs,
    y = pred,
    xlab = "Observed",
    ylab = "Predicted",
    main = main,
    pch = 20,
    col = "#1F4E79",
    xlim = limits,
    ylim = limits
  )
  plot_args[names(dots)] <- dots
  plot_args$x <- obs
  plot_args$y <- pred
  .plot_call(graphics::plot, list(), plot_args)
  graphics::abline(0, 1, col = "#7F8C8D", lty = 2, lwd = 1.2)
  if (is.finite(slope) && is.finite(intercept)) {
    graphics::abline(intercept, slope, col = "#C0392B", lty = 1, lwd = 1.2)
  }
  legend_text <- c(
    sprintf("n = %d", length(obs)),
    sprintf("r = %s", ifelse(is.finite(correlation), formatC(correlation, 3,
                                                              format = "f"), "NA")),
    sprintf("RMSE = %s", formatC(rmse, 3, format = "f")),
    sprintf("MAE = %s", formatC(mae, 3, format = "f"))
  )
  graphics::legend("topleft", legend = legend_text, bty = "n", text.col = "#2C3E50",
                   cex = 0.85)

  metrics <- data.frame(
    n = length(obs),
    correlation = correlation,
    r_squared = r_squared,
    rmse = rmse,
    mae = mae,
    bias = bias,
    slope = slope,
    intercept = intercept,
    stringsAsFactors = FALSE
  )
  list(
    metrics = metrics,
    data = data.frame(observed = obs, predicted = pred, fitted = fitted,
                      residual = residual, stringsAsFactors = FALSE)
  )
}
