#' Check for unequal case/control variances before testing
#'
#' Pooled-variance tests ([pred_limma()] and limma) are anti-conservative when
#' the smaller measured group is the more variable one. This diagnostic
#' estimates one case/control variance ratio across features with
#' [limma::arrayWeights()] (`var.group` set to the disease column). It then
#' reports the factor by which a pooled analysis understates the variance of
#' the disease contrast; see [understatement_factor()].
#'
#' @param y Numeric matrix of measured outcomes, features in rows and measured
#'   samples in columns.
#' @param design Design matrix for the measured samples, one row per column of
#'   `y`, including a 0/1 disease column.
#' @param coef The disease column of `design`, by name or position.
#' @param threshold Understatement factor above which `warning` is `TRUE`.
#' @returns A one-row data frame with these columns:
#'   * `n_case` and `n_control`;
#'   * `variance_ratio`: case over control;
#'   * `understatement`: the factor;
#'   * `warning`.
#' @export
#' @examples
#' set.seed(3)
#' disease <- rep(c(1, 0), c(12, 28))
#' design <- cbind(1, disease)
#' y <- matrix(rnorm(200 * 40), 200) %*% diag(ifelse(disease == 1, 2, 1))
#' variance_ratio_diagnostic(y, design, coef = 2)
variance_ratio_diagnostic <- function(y, design, coef = 2, threshold = 1.1) {
  y <- as.matrix(y)
  design <- as.matrix(design)
  if (nrow(design) != ncol(y)) {
    cli::cli_abort("{.arg design} needs one row per column of {.arg y}.")
  }
  groups <- design[, coef]
  if (!all(groups %in% c(0, 1)) || length(unique(groups)) != 2) {
    cli::cli_abort("{.arg coef} must be a 0/1 column with both groups present.")
  }
  weights <- limma::arrayWeights(y, design = design, var.group = groups)
  ratio <- unname(weights[groups == 0][1] / weights[groups == 1][1])
  n_case <- sum(groups == 1)
  n_control <- sum(groups == 0)
  factor <- understatement_factor(ratio, n_case, n_control)
  data.frame(
    n_case = n_case,
    n_control = n_control,
    variance_ratio = ratio,
    understatement = factor,
    warning = factor > threshold
  )
}

#' Pooled-variance understatement factor for a two-group contrast
#'
#' The true variance of a difference in group means divided by the variance a
#' pooled analysis reports:
#' \deqn{R = \frac{r / n_1 + 1 / n_0}{s^2_{pool} (1 / n_1 + 1 / n_0)}, \quad
#' s^2_{pool} = \frac{(n_1 - 1) r + (n_0 - 1)}{n_1 + n_0 - 2},}{
#' R = (r / n1 + 1 / n0) / (s2_pool (1 / n1 + 1 / n0)),
#' s2_pool = ((n1 - 1) r + (n0 - 1)) / (n1 + n0 - 2),}
#' where \eqn{r} is the case/control variance ratio. \eqn{R > 1} means pooled
#' standard errors are too small. \eqn{R = 1} whenever the groups have equal
#' sizes.
#'
#' @param ratio Case/control variance ratio.
#' @param n_case,n_control Group sizes.
#' @returns The factor, a single number.
#' @export
#' @examples
#' understatement_factor(4, 6, 14)
#' understatement_factor(4, 10, 10)
understatement_factor <- function(ratio, n_case, n_control) {
  pooled <- ((n_case - 1) * ratio + (n_control - 1)) / (n_case + n_control - 2)
  (ratio / n_case + 1 / n_control) / (pooled * (1 / n_case + 1 / n_control))
}
