#' Prediction-assisted moderated tests for partially measured features
#'
#' @description
#' Tests one coefficient of a linear model, usually disease status, for every
#' feature (for example a metabolite) when the feature is measured for only
#' some participants and an externally trained prediction of it is available
#' for everyone.
#'
#' Each estimate is the double-sampling regression estimator: regress the
#' measured outcome on the design and the prediction, then add back the
#' prediction's coefficient estimated in all participants. Residual variances
#' are moderated across features with limma's empirical Bayes prior, and a
#' full-cohort term covers the population target.
#'
#' Predictions are used only for features whose source-cohort predictability
#' exceeds the variance break-even `1 / (n - p - 1)` ([selection_threshold()]).
#' Other features get limma's measured-only model. So does a selected feature
#' whose prediction is constant, or collinear with the design, in the measured
#' samples: such a prediction carries no information there. This uses the rank
#' rule of [stats::lm()], and a message reports how many features fall back.
#' When at least `min_assisted` features are assisted, the prior's log scale
#' trends linearly in `log(1 - predictability)`.
#'
#' @param y Numeric matrix of measured outcomes: features in rows, measured
#'   samples in columns. Row and column names are required.
#' @param predictions Numeric matrix of predictions for the same features (rows,
#'   matched by name) and all samples (columns, named). The model that made
#'   them must never have seen these samples' outcomes.
#' @param design Numeric design matrix for all samples. Its rows are named as
#'   the columns of `predictions`, and it includes an intercept column.
#' @param coef Column of `design` to test, by name or position.
#' @param predictability Numeric vector of each feature's predictability in
#'   \[0, 1\], named by feature or in the row order of `y`. Use the squared
#'   partial correlation of outcome and out-of-fold prediction given the
#'   design in the source cohort where the predictor was trained
#'   ([partial_r2()]). Required unless `select = FALSE`.
#' @param select Use predictions only for features above the break-even
#'   threshold. With `select = FALSE` and no `predictability`, every feature is
#'   assisted and no trend is fitted; this loses power for features whose
#'   predictions are uninformative.
#' @param trend Fit the predictability trend in the prior, subject to
#'   `min_assisted`.
#' @param min_assisted Minimum number of assisted features for fitting the
#'   trend.
#' @param z_cap Cap on predictability in the trend covariate.
#' @param conf_level Confidence level of the intervals.
#'
#' @returns A data frame with one row per feature and these columns:
#'   * `feature`, `estimate`, `std.error`, `statistic`, `df`, `p.value`;
#'   * `adj.p.value`: Benjamini-Hochberg, with failed tests counted as
#'     `p = 1`;
#'   * `conf.low`, `conf.high`;
#'   * `selected`: predictability above the threshold, or `TRUE` for every
#'     feature when `select = FALSE`;
#'   * `assisted`: the prediction was used, that is, the feature was selected
#'     and its prediction is not constant or collinear with the design in the
#'     measured samples;
#'   * `slope`: the fitted prediction coefficient, 0 when not assisted.
#'
#'   Attributes record the prior df, the selection threshold, whether the trend
#'   was fitted, the sample sizes, and the selected features that fell back to
#'   the measured-only test (`fallback`).
#'
#' @seealso [variance_ratio_diagnostic()] checks for unequal case/control
#'   variances, which make every pooled-variance test (limma included)
#'   anti-conservative when the smaller group is the more variable one.
#' @export
#' @examples
#' set.seed(1)
#' ids <- paste0("s", 1:120)
#' disease <- rep(0:1, 60)
#' design <- cbind(intercept = 1, disease = disease, age = rnorm(120))
#' rownames(design) <- ids
#' signal <- matrix(rnorm(30 * 120), 30,
#'   dimnames = list(paste0("m", 1:30), ids)
#' )
#' predictions <- signal + rnorm(length(signal))
#' outcome <- 0.7 * signal + rnorm(length(signal)) +
#'   outer(rep(c(1, 0), c(5, 25)), disease)
#' measured <- sample(ids, 40)
#' fit <- pred_limma(outcome[, measured], predictions, design,
#'   coef = "disease", predictability = rep(0.3, 30)
#' )
#' head(fit)
pred_limma <- function(y, predictions, design, coef = 2,
                       predictability = NULL, select = TRUE, trend = TRUE,
                       min_assisted = 20, z_cap = 0.95, conf_level = 0.95) {
  if (is.null(predictability) && select) {
    cli::cli_abort(c(
      "{.arg predictability} is required to choose which features to assist.",
      "i" = "Compute it in the source cohort with {.fn partial_r2} on out-of-fold
             predictions.",
      "i" = "Or set {.code select = FALSE} to assist every feature."
    ))
  }
  data <- check_inputs(y, predictions, design, coef)
  k <- data$coef
  x <- data$x
  n <- nrow(x)
  p <- ncol(x)
  g <- ncol(data$y)
  if (n <= p + 1) {
    cli::cli_abort("Need more than {p + 1} measured samples; got {n}.")
  }
  fit <- regression_fits(x, data$y, data$f, data$xu, data$fu, k)
  threshold <- selection_threshold(n, p)
  if (is.null(predictability)) {
    z <- rep(NA_real_, g)
    selected <- rep(TRUE, g)
  } else {
    z <- check_predictability(predictability, rownames(y))
    selected <- if (select) z > threshold else rep(TRUE, g)
  }
  assisted <- selected & fit$usable
  fallback <- rownames(y)[selected & !assisted]
  if (length(fallback) > 0) {
    cli::cli_inform(c(
      "{length(fallback)} selected feature{?s} use{?s/} the measured-only test.",
      "i" = "Their predictions are constant, or collinear with the design, in
             the measured samples."
    ))
  }
  fit_trend <- !is.null(predictability) && trend &&
    sum(assisted) >= min_assisted
  slope <- ifelse(assisted, fit$slope, 0)
  estimate <- ifelse(assisted, fit$theta_limma + fit$slope * fit$delta,
    fit$theta_limma
  )
  s2 <- ifelse(assisted, fit$s2_reg, fit$s2_limma)
  v <- ifelse(assisted, fit$v_reg, fit$c_l)
  population <- ifelse(assisted, fit$slope^2 * fit$var_gamma, 0)
  df_resid <- ifelse(assisted, n - p - 1, n - p)
  var_post <- s2
  df_prior <- 0
  df_total <- df_resid
  if (g >= 3) {
    prior_design <- NULL
    if (fit_trend) {
      covariate <- ifelse(assisted, log1p(-pmin(z, z_cap)), 0)
      prior_design <- cbind(1, covariate)
    }
    squeezed <- squeeze_moments(s2, df_resid, prior_design)
    var_post <- squeezed$var_post
    df_prior <- squeezed$df_prior
    df_total <- pmin(df_resid + df_prior, sum(df_resid))
  }
  std_error <- sqrt(var_post * v + population)
  statistic <- estimate / std_error
  p_value <- 2 * stats::pt(abs(statistic), df_total, lower.tail = FALSE)
  quantile <- stats::qt(1 - (1 - conf_level) / 2, df_total)
  out <- data.frame(
    feature = rownames(y),
    estimate = estimate,
    std.error = std_error,
    statistic = statistic,
    df = df_total,
    p.value = p_value,
    adj.p.value = stats::p.adjust(ifelse(is.na(p_value), 1, p_value), "BH"),
    conf.low = estimate - quantile * std_error,
    conf.high = estimate + quantile * std_error,
    selected = selected,
    assisted = assisted,
    slope = slope,
    row.names = NULL
  )
  attr(out, "df_prior") <- df_prior
  attr(out, "threshold") <- threshold
  attr(out, "trend_fitted") <- fit_trend
  attr(out, "n_measured") <- n
  attr(out, "n_unmeasured") <- nrow(data$xu)
  attr(out, "fallback") <- fallback
  out
}

#' Break-even predictability for prediction assistance
#'
#' Under the working linear model, the double-sampling regression estimator has
#' lower variance than measured-only OLS exactly when the squared partial
#' correlation of outcome and prediction exceeds `1 / (n - p - 1)`. This holds
#' whatever the measured fraction.
#'
#' @param n Number of measured samples.
#' @param p Number of design columns, including the intercept.
#' @returns The threshold, a single number.
#' @export
#' @examples
#' selection_threshold(20, 3)
selection_threshold <- function(n, p) {
  if (n <= p + 1) {
    cli::cli_abort("{.arg n} must exceed {.arg p} + 1.")
  }
  1 / (n - p - 1)
}

#' Squared partial correlation of outcomes and predictions
#'
#' Computes each feature's predictability score for [pred_limma()] in a source
#' cohort. Use out-of-fold predictions so that the score is not inflated by
#' overfitting.
#'
#' @param y Numeric matrix of outcomes, features in rows and samples in
#'   columns.
#' @param predictions Numeric matrix of predictions with the same dimensions.
#' @param design Design matrix with one row per sample (column of `y`).
#' @returns A named numeric vector of squared partial correlations given
#'   `design`.
#' @export
#' @examples
#' set.seed(2)
#' design <- cbind(1, rep(0:1, 50))
#' y <- matrix(rnorm(500), 5)
#' predictions <- y + matrix(rnorm(500), 5)
#' partial_r2(y, predictions, design)
partial_r2 <- function(y, predictions, design) {
  y <- as.matrix(y)
  predictions <- as.matrix(predictions)
  design <- as.matrix(design)
  if (!identical(dim(y), dim(predictions)) || nrow(design) != ncol(y)) {
    cli::cli_abort(
      "{.arg y}, {.arg predictions} and {.arg design} must be conformable."
    )
  }
  resid <- function(m) t(m) - design %*% qr.solve(design, t(m))
  ry <- resid(y)
  rf <- resid(predictions)
  r2 <- colSums(ry * rf)^2 / (colSums(ry^2) * colSums(rf^2))
  r2[!is.finite(r2)] <- 0
  stats::setNames(r2, rownames(y))
}

regression_fits <- function(x, y, f, xu, fu, k) {
  n <- nrow(x)
  p <- ncol(x)
  pinv <- solve(crossprod(x), t(x))
  beta <- pinv %*% y
  gamma_l <- pinv %*% f
  y_res <- y - x %*% beta
  f_res <- f - x %*% gamma_l
  sff <- colSums(f_res^2)
  spread <- colSums(sweep(f, 2, colMeans(f))^2)
  # The first guard alone passes exact constants on roundoff, so also apply
  # the rank rule lm() uses: the QR residual must exceed 1e-7 of the column.
  qr_res <- qr.resid(qr(x), f)
  usable <- sff > 1e-10 * spread &
    sqrt(colSums(qr_res^2)) > 1e-7 * sqrt(colSums(f^2))
  slope <- ifelse(usable, colSums(f_res * y_res) / sff, NA_real_)
  s2_reg <- colSums((y_res - sweep(f_res, 2, slope, "*"))^2) / (n - p - 1)
  xa <- rbind(x, xu)
  fa <- rbind(f, fu)
  xa_inv <- solve(crossprod(xa))
  pinv_a <- xa_inv %*% t(xa)
  gamma_a <- pinv_a %*% fa
  delta <- gamma_a[k, ] - gamma_l[k, ]
  leverage <- rowSums((xa %*% xa_inv) * xa)
  weights <- pinv_a[k, ]^2 / (1 - leverage)
  var_gamma <- colSums(weights * (fa - xa %*% gamma_a)^2)
  list(
    theta_limma = beta[k, ],
    s2_limma = colSums(y_res^2) / (n - p),
    c_l = sum(pinv[k, ]^2),
    slope = slope,
    s2_reg = s2_reg,
    v_reg = sum(pinv[k, ]^2) + delta^2 / sff,
    delta = delta,
    var_gamma = var_gamma,
    usable = usable
  )
}

check_inputs <- function(y, predictions, design, coef) {
  for (arg in c("y", "predictions", "design")) {
    value <- get(arg)
    if (!is.matrix(value) || !is.numeric(value) || anyNA(value)) {
      cli::cli_abort("{.arg {arg}} must be a numeric matrix without missing values.")
    }
  }
  unnamed <- c(
    is.null(rownames(y)), is.null(colnames(y)), is.null(rownames(predictions)),
    is.null(colnames(predictions)), is.null(rownames(design))
  )
  if (any(unnamed)) {
    cli::cli_abort(c(
      "Features and samples are matched by name.",
      "i" = "{.arg y} and {.arg predictions} need row and column names, and
        {.arg design} needs row names."
    ))
  }
  if (!all(rownames(y) %in% rownames(predictions))) {
    cli::cli_abort("Every feature of {.arg y} needs a row in {.arg predictions}.")
  }
  same_samples <- setequal(colnames(predictions), rownames(design))
  if (!same_samples || anyDuplicated(colnames(predictions))) {
    cli::cli_abort(
      "Columns of {.arg predictions} and rows of {.arg design} must be the
       same unique samples."
    )
  }
  measured <- colnames(y)
  if (anyDuplicated(measured) || !all(measured %in% colnames(predictions))) {
    cli::cli_abort("Columns of {.arg y} must be unique samples in {.arg predictions}.")
  }
  if (!any(apply(design, 2, function(col) all(col == 1)))) {
    cli::cli_abort("{.arg design} must include an intercept column.")
  }
  if (is.character(coef)) {
    k <- match(coef, colnames(design))
  } else {
    k <- as.integer(coef)
  }
  if (length(k) != 1 || is.na(k) || k < 1 || k > ncol(design)) {
    cli::cli_abort("{.arg coef} must name or index one column of {.arg design}.")
  }
  unmeasured <- setdiff(colnames(predictions), measured)
  x <- design[measured, , drop = FALSE]
  if (qr(x)$rank < ncol(x)) {
    cli::cli_abort("The design for the measured samples is rank deficient.")
  }
  f_all <- predictions[rownames(y), , drop = FALSE]
  list(
    x = x,
    xu = design[unmeasured, , drop = FALSE],
    y = t(y),
    f = t(f_all[, measured, drop = FALSE]),
    fu = t(f_all[, unmeasured, drop = FALSE]),
    coef = k
  )
}

check_predictability <- function(predictability, features) {
  z <- predictability
  if (!is.null(names(z))) {
    if (!all(features %in% names(z))) {
      cli::cli_abort("{.arg predictability} must cover every feature of {.arg y}.")
    }
    z <- z[features]
  }
  z <- as.numeric(z)
  if (length(z) != length(features) || anyNA(z) || any(z < 0 | z > 1)) {
    cli::cli_abort(
      "{.arg predictability} needs one value in [0, 1] per feature."
    )
  }
  z
}
