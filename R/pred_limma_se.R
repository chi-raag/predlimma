#' Prediction-assisted moderated tests from a SummarizedExperiment
#'
#' @description
#' A [SummarizedExperiment::SummarizedExperiment] interface to [pred_limma()].
#' The object holds every participant: features in rows, participants in
#' columns. One assay holds the measured values, missing for participants who
#' were not measured; another holds the predictions for everyone. The design
#' variables come from `colData()` and each feature's predictability from
#' `rowData()`.
#'
#' @param object A `SummarizedExperiment` with row and column names.
#' @param design A formula evaluated in `colData(object)`, or a numeric design
#'   matrix with one row per column of `object`. It must include an intercept.
#' @param coef Column of the design matrix to test, by name or position.
#' @param measured Name of the assay of measured values. A participant who was
#'   not measured has `NA` in every row; partly missing columns are an error.
#' @param predicted Name of the assay of predictions for every participant.
#' @param predictability Name of the `rowData(object)` column holding each
#'   feature's source-cohort predictability, a numeric vector as in
#'   [pred_limma()], or `NULL` with `select = FALSE`.
#' @param ... Further arguments to [pred_limma()], such as `select` or
#'   `trend`.
#'
#' @returns The data frame of [pred_limma()].
#' @export
#' @examples
#' library(SummarizedExperiment)
#' set.seed(1)
#' ids <- paste0("s", 1:120)
#' features <- paste0("m", 1:30)
#' disease <- rep(0:1, 60)
#' signal <- matrix(rnorm(30 * 120), 30, dimnames = list(features, ids))
#' predicted <- signal + rnorm(length(signal))
#' measured <- 0.7 * signal + rnorm(length(signal)) +
#'   outer(rep(c(1, 0), c(5, 25)), disease)
#' measured[, sample(120, 80)] <- NA
#' se <- SummarizedExperiment(
#'   assays = list(measured = measured, predicted = predicted),
#'   colData = DataFrame(disease = disease, age = rnorm(120), row.names = ids),
#'   rowData = DataFrame(predictability = rep(0.3, 30), row.names = features)
#' )
#' fit <- pred_limma_se(se, ~ disease + age, coef = "disease")
#' head(fit)
pred_limma_se <- function(object, design, coef = 2, measured = "measured",
                          predicted = "predicted",
                          predictability = "predictability", ...) {
  if (!methods::is(object, "SummarizedExperiment")) {
    cli::cli_abort("{.arg object} must be a {.cls SummarizedExperiment}.")
  }
  samples <- colnames(object)
  if (is.null(samples) || is.null(rownames(object))) {
    cli::cli_abort("{.arg object} needs row and column names.")
  }
  missing <- setdiff(c(measured, predicted),
                     SummarizedExperiment::assayNames(object))
  if (length(missing) > 0) {
    cli::cli_abort("{.arg object} has no assay named {.val {missing}}.")
  }
  values <- as.matrix(SummarizedExperiment::assay(object, measured))
  observed <- colSums(!is.na(values))
  partly <- observed > 0 & observed < nrow(values)
  if (any(partly)) {
    cli::cli_abort(c(
      "Each column of the {.val {measured}} assay must be fully observed or
       fully missing.",
      "i" = "{sum(partly)} column{?s} {?is/are} partly missing."
    ))
  }
  x <- se_design(design, object)
  z <- se_predictability(predictability, object)
  pred_limma(
    values[, observed > 0, drop = FALSE],
    as.matrix(SummarizedExperiment::assay(object, predicted)),
    x, coef = coef, predictability = z, ...
  )
}

se_design <- function(design, object) {
  samples <- colnames(object)
  if (inherits(design, "formula")) {
    data <- as.data.frame(SummarizedExperiment::colData(object))
    x <- stats::model.matrix(design, data = data)
    if (nrow(x) != length(samples)) {
      cli::cli_abort("The design variables have missing values.")
    }
    rownames(x) <- samples
    return(x)
  }
  x <- as.matrix(design)
  if (nrow(x) != length(samples)) {
    cli::cli_abort("{.arg design} needs one row per column of {.arg object}.")
  }
  if (is.null(rownames(x))) {
    rownames(x) <- samples
  }
  x
}

se_predictability <- function(predictability, object) {
  if (!is.character(predictability)) {
    return(predictability)
  }
  info <- SummarizedExperiment::rowData(object)
  if (length(predictability) != 1 || !predictability %in% colnames(info)) {
    cli::cli_abort(
      "{.code rowData(object)} has no column {.val {predictability}}."
    )
  }
  stats::setNames(as.numeric(info[[predictability]]), rownames(object))
}
