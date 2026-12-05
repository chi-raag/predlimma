#' Print and summarize `pred_limma()` results
#'
#' Compact display and summary methods for the `pred_limma_result` data frame
#' returned by [pred_limma()]. Because `pred_limma_result` inherits directly
#' from [base::data.frame], all standard data-frame operations and tidyverse
#' verbs work seamlessly while printing surfaces key empirical Bayes and
#' assistance metadata without flooding the console.
#'
#' @param x,object A `pred_limma_result` object returned by [pred_limma()].
#' @param n Maximum number of rows to print (defaults to `10`). Set to `Inf` or
#'   use `as.data.frame(x)` to print every row.
#' @param alpha Numeric vector of Benjamini--Hochberg adjusted `p`-value
#'   thresholds to tabulate in `summary()`.
#' @param ... Additional arguments passed to [base::print.data.frame()].
#' @returns `print()` returns `x` invisibly. `summary()` returns an object of
#'   class `"summary.pred_limma_result"` containing sample counts, assistance
#'   counts, empirical Bayes prior details, and a `discoveries` data frame.
#' @name pred_limma_result-methods
#' @seealso [pred_limma()]
#' @examples
#' fit <- pred_limma(
#'   y = predlimma_example$y,
#'   predictions = predlimma_example$predictions,
#'   design = predlimma_example$design,
#'   coef = "disease",
#'   predictability = predlimma_example$predictability
#' )
#' print(fit, n = 5)
#' summary(fit)
NULL

format_trend_label <- function(trend_fitted, abundance_trend_fitted) {
  parts <- character(0L)
  if (isTRUE(abundance_trend_fitted)) {
    parts <- c(parts, "abundance")
  }
  if (isTRUE(trend_fitted)) {
    parts <- c(parts, "predictability")
  }
  if (length(parts) == 0L) {
    "constant prior"
  } else {
    paste(paste(parts, collapse = " + "), "trend")
  }
}

#' @rdname pred_limma_result-methods
#' @export
print.pred_limma_result <- function(x, n = 10L, ...) {
  n_rows <- nrow(x)
  n_meas <- attr(x, "n_measured")
  n_unmeas <- attr(x, "n_unmeasured")
  df_prior <- attr(x, "df_prior")
  thr <- attr(x, "threshold")
  fb <- attr(x, "fallback")
  trend_lbl <- format_trend_label(
    attr(x, "trend_fitted"),
    attr(x, "abundance_trend_fitted")
  )

  n_assisted <- if ("assisted" %in% names(x)) sum(x$assisted, na.rm = TRUE) else NA_integer_
  df_str <- if (is.null(df_prior) || !is.numeric(df_prior)) {
    "NA"
  } else if (is.infinite(df_prior)) {
    "Inf"
  } else {
    formatC(df_prior, digits = 2, format = "f")
  }
  thr_str <- if (is.null(thr) || !is.numeric(thr) || is.na(thr)) {
    "none"
  } else {
    formatC(thr, digits = 4, format = "f")
  }

  header <- sprintf(
    "# A pred_limma_result: %d feature%s",
    n_rows, if (n_rows == 1L) "" else "s"
  )
  if (!is.null(n_meas) && !is.null(n_unmeas)) {
    header <- paste0(
      header,
      sprintf(" | %d measured, %d unmeasured", n_meas, n_unmeas)
    )
  }
  cat(header, "\n", sep = "")
  if (!is.na(n_assisted)) {
    cat(sprintf(
      "# Assisted: %d/%d (threshold = %s) | prior df = %s (%s)\n",
      n_assisted, n_rows, thr_str, df_str, trend_lbl
    ))
  } else {
    cat(sprintf(
      "# Prior df = %s (%s) | threshold = %s\n",
      df_str, trend_lbl, thr_str
    ))
  }
  if (length(fb) > 0L) {
    cat(sprintf(
      "# Fallback to measured-only: %d feature%s\n",
      length(fb), if (length(fb) == 1L) "" else "s"
    ))
  }

  n_show <- if (is.infinite(n)) n_rows else max(0L, min(n_rows, as.integer(n)))
  df_plain <- as.data.frame(x)
  if (n_show > 0L) {
    print.data.frame(df_plain[seq_len(n_show), , drop = FALSE], row.names = FALSE, ...)
  } else {
    cat("# <0 rows shown>\n")
  }
  remaining <- n_rows - n_show
  if (remaining > 0L) {
    cat(sprintf(
      "# i %d more row%s (use `print(x, n = ...)` or `as.data.frame(x)` to see more)\n",
      remaining, if (remaining == 1L) "" else "s"
    ))
  }
  invisible(x)
}

#' @rdname pred_limma_result-methods
#' @export
summary.pred_limma_result <- function(object, alpha = c(0.05, 0.10), ...) {
  if (!is.numeric(alpha) || length(alpha) == 0L || anyNA(alpha) ||
      any(alpha <= 0 | alpha >= 1)) {
    cli::cli_abort("{.arg alpha} must be numeric values strictly between 0 and 1.")
  }
  q_vals <- object$adj.p.value
  is_asst <- if (is.logical(object$assisted) && length(object$assisted) == nrow(object)) {
    !is.na(object$assisted) & object$assisted
  } else {
    rep(FALSE, nrow(object))
  }

  disc <- data.frame(
    q_threshold = alpha,
    significant = vapply(alpha, function(a) sum(!is.na(q_vals) & q_vals <= a), integer(1L)),
    assisted = vapply(alpha, function(a) sum(!is.na(q_vals) & q_vals <= a & is_asst), integer(1L)),
    measured_only = vapply(alpha, function(a) sum(!is.na(q_vals) & q_vals <= a & !is_asst), integer(1L)),
    row.names = NULL
  )

  res <- list(
    n_features = nrow(object),
    n_estimable = sum(!is.na(object$p.value)),
    n_selected = sum(object$selected, na.rm = TRUE),
    n_assisted = sum(object$assisted, na.rm = TRUE),
    n_fallback = length(attr(object, "fallback")),
    n_measured = attr(object, "n_measured"),
    n_unmeasured = attr(object, "n_unmeasured"),
    df_prior = attr(object, "df_prior"),
    threshold = attr(object, "threshold"),
    trend_fitted = isTRUE(attr(object, "trend_fitted")),
    abundance_trend_fitted = isTRUE(attr(object, "abundance_trend_fitted")),
    discoveries = disc
  )
  class(res) <- "summary.pred_limma_result"
  res
}

#' @rdname pred_limma_result-methods
#' @export
print.summary.pred_limma_result <- function(x, ...) {
  df_str <- if (is.infinite(x$df_prior)) {
    "Inf"
  } else {
    formatC(x$df_prior, digits = 2, format = "f")
  }
  thr_str <- if (is.null(x$threshold) || is.na(x$threshold)) {
    "none (select = FALSE)"
  } else {
    formatC(x$threshold, digits = 4, format = "f")
  }
  trend_lbl <- format_trend_label(x$trend_fitted, x$abundance_trend_fitted)

  cat("predlimma moderated test summary\n")
  cat(sprintf(
    "  Samples:      %d measured, %d unmeasured (%d total)\n",
    x$n_measured, x$n_unmeasured, x$n_measured + x$n_unmeasured
  ))
  cat(sprintf(
    "  Features:     %d total, %d estimable\n",
    x$n_features, x$n_estimable
  ))
  cat(sprintf(
    "  Assistance:   %d selected, %d assisted, %d fallback (threshold = %s)\n",
    x$n_selected, x$n_assisted, x$n_fallback, thr_str
  ))
  cat(sprintf(
    "  EB prior:     df_prior = %s (%s)\n",
    df_str, trend_lbl
  ))
  cat("  BH discoveries:\n")
  print.data.frame(x$discoveries, row.names = FALSE)
  invisible(x)
}

#' @rdname pred_limma_result-methods
#' @export
`[.pred_limma_result` <- function(x, ...) {
  out <- NextMethod("[")
  if (is.data.frame(out)) {
    class(out) <- "data.frame"
  }
  out
}
