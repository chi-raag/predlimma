#' Prediction-assisted moderated tests for partially measured features
#'
#' @description
#' Tests one coefficient or linear contrast of a linear model (usually disease
#' status or a group comparison) for every feature when the feature is measured
#' for only some participants and an externally trained prediction of it is
#' available for everyone.
#'
#' Each estimate is the double-sampling regression estimator: regress the
#' measured outcome on the design and the prediction, then add back the
#' prediction's contrast estimated in all participants. Residual variances are
#' moderated across features with limma's empirical Bayes prior (fitted via
#' inverse-trigamma weighted least squares to accommodate feature-varying
#' degrees of freedom), and a full-cohort HC2 term covers the population
#' target.
#'
#' Predictions are used only for features whose source-cohort predictability
#' exceeds the feature's variance break-even `1 / (n_j - p - 1)`
#' ([selection_threshold()]). Other features get limma's measured-only model.
#' So does a selected feature whose prediction is constant, or collinear with
#' the design, in the measured samples: such a prediction carries no
#' information there. This uses the rank rule of [stats::lm()], and a message
#' reports how many features fall back. When at least `min_assisted` estimable
#' features are assisted, the prior's log scale trends linearly in
#' `log(1 - predictability)`. By default (`abundance_trend = TRUE`), the
#' prior's log scale also includes a natural cubic spline trend in each
#' feature's measured mean abundance (as in `limma::eBayes(..., trend = TRUE)`).
#'
#' Per-feature missing values (`NA`) are allowed in `y`: complete features run
#' on the vectorized QR/BLAS path, while features with partial missingness are
#' fitted on their observed measured samples with feature-specific degrees of
#' freedom (features with too few observations or rank-deficient observed
#' designs return `NA` and receive `p = 1` in BH adjustment).
#'
#' @param y Numeric matrix of measured outcomes: features in rows, measured
#'   samples in columns. Row and column names are required. Per-feature `NA`
#'   values are supported; infinite values are not allowed.
#' @param predictions Numeric matrix of predictions for the same features (rows,
#'   matched by name) and all samples (columns, named), without missing values.
#'   The model that made them must never have seen these samples' outcomes.
#' @param design Numeric design matrix for all samples, without missing values.
#'   Its rows are named as the columns of `predictions`, and its column space
#'   must span the constant vector (either an intercept column or a cell-means
#'   parameterization such as `~ 0 + group`).
#' @param coef Column of `design` to test, by name or position. Ignored when
#'   `contrast` is supplied.
#' @param predictability Numeric vector of each feature's predictability in
#'   \[0, 1\], named by feature or in the row order of `y`. Use the squared
#'   partial correlation of outcome and out-of-fold prediction given the
#'   design in the source cohort where the predictor was trained
#'   ([partial_r2()]). Required unless `select = FALSE`.
#' @param select Use predictions only for features above the break-even
#'   threshold. With `select = FALSE` and no `predictability`, every estimable
#'   feature with `n_j > p + 1` is assisted and no predictability trend is
#'   fitted; this loses power for features whose predictions are uninformative.
#' @param trend Fit the predictability trend in the prior, subject to
#'   `min_assisted`.
#' @param abundance_trend Fit a natural cubic spline trend in each feature's
#'   measured mean abundance (`rowMeans(y, na.rm = TRUE)`) in the variance
#'   prior, mirroring `limma::eBayes(..., trend = TRUE)`. Set to `FALSE` to
#'   omit the abundance trend.
#' @param min_assisted Minimum number of assisted features for fitting the
#'   predictability trend.
#' @param z_cap Cap on predictability in the trend covariate.
#' @param conf_level Confidence level of the intervals.
#' @param contrast Optional numeric contrast vector specifying an arbitrary
#'   linear combination `c^T beta` of columns of `design` (overrides `coef`).
#'   May be an unnamed vector of length `ncol(design)` or a named vector whose
#'   names match columns of `design` (unmentioned columns default to `0`).
#'
#' @returns A data frame of class `c("pred_limma_result", "data.frame")` with
#'   one row per feature and these columns:
#'   * `feature`, `estimate`, `std.error`, `statistic`, `df`, `p.value`;
#'   * `adj.p.value`: Benjamini-Hochberg, with failed or unestimable tests
#'     counted as `p = 1`;
#'   * `conf.low`, `conf.high`;
#'   * `selected`: predictability above the feature's threshold (and
#'     `n_j > p + 1`), or `TRUE` for estimable features with `n_j > p + 1` when
#'     `select = FALSE`;
#'   * `assisted`: the prediction was used, that is, the feature was selected
#'     and its prediction is not constant or collinear with the design in the
#'     observed measured samples;
#'   * `slope`: the fitted prediction coefficient, 0 when not assisted.
#'
#'   Attributes record the prior df, the nominal selection threshold, whether
#'   the predictability trend (`trend_fitted`) and abundance trend
#'   (`abundance_trend_fitted`) were fitted, the sample sizes, and the selected
#'   features that fell back to the measured-only test (`fallback`). See
#'   [pred_limma_result-methods] for compact `print()` and `summary()` methods.
#'
#' @seealso [variance_ratio_diagnostic()] checks for unequal case/control
#'   variances, which make every pooled-variance test (limma included)
#'   liberal when the smaller group is the more variable one.
#'   [pred_limma_result-methods] documents `print()` and `summary()`.
#' @export
#' @examples
#' fit <- pred_limma(
#'   y = predlimma_example$y,
#'   predictions = predlimma_example$predictions,
#'   design = predlimma_example$design,
#'   coef = "disease",
#'   predictability = predlimma_example$predictability
#' )
#' fit
#' head(fit[order(fit$p.value), c("feature", "estimate", "p.value", "adj.p.value", "assisted")])
#' summary(fit)
pred_limma <- function(y, predictions, design, coef = 2,
                       predictability = NULL, select = TRUE, trend = TRUE,
                       abundance_trend = TRUE, min_assisted = 20, z_cap = 0.95,
                       conf_level = 0.95, contrast = NULL) {
  if (!is.logical(abundance_trend) || length(abundance_trend) != 1L ||
      is.na(abundance_trend)) {
    cli::cli_abort("{.arg abundance_trend} must be {.code TRUE} or {.code FALSE}.")
  }
  if (is.null(predictability) && select) {
    cli::cli_abort(c(
      "{.arg predictability} is required to choose which features to assist.",
      "i" = "Compute it in the source cohort with {.fn partial_r2} on out-of-fold
             predictions.",
      "i" = "Or set {.code select = FALSE} to assist every feature."
    ))
  }
  data <- check_inputs(y, predictions, design, coef, contrast)
  x_meas <- data$x_meas
  x_all <- data$x_all
  n <- nrow(x_meas)
  p <- ncol(x_meas)
  g <- nrow(data$y)
  if (n <= p + 1L) {
    cli::cli_abort("Need more than {p + 1} measured samples; got {n}.")
  }
  threshold <- selection_threshold(n, p)
  if (is.null(predictability)) {
    z <- rep(NA_real_, g)
    z_for_assist <- rep(0, g)
  } else {
    z <- check_predictability(predictability, rownames(data$y))
    z_for_assist <- z
  }

  fit <- regression_fits(
    x_meas = x_meas,
    x_all = x_all,
    y = data$y,
    f_all = data$f_all,
    meas_idx = data$meas_idx,
    c_vec = data$c_vec,
    z_for_assist = z_for_assist,
    select = select
  )

  selected <- fit$selected
  assisted <- fit$assisted
  fallback <- rownames(data$y)[selected & !assisted & fit$estimable]
  if (length(fallback) > 0L) {
    cli::cli_inform(c(
      "{length(fallback)} selected feature{?s} use{?s/} the measured-only test.",
      "i" = "Their predictions are constant, or collinear with the design, in
             the measured samples."
    ))
  }

  estimate <- fit$estimate
  s2 <- fit$s2
  v <- fit$v
  population <- fit$population
  df_resid <- fit$df_resid
  slope <- fit$slope
  amean <- fit$amean

  ok_mask <- is.finite(s2) & s2 >= 0 & is.finite(df_resid) & df_resid > 0
  n_ok <- sum(ok_mask)
  fit_trend <- !is.null(predictability) && trend &&
    sum(assisted & ok_mask) >= min_assisted
  fit_abundance <- FALSE
  var_post <- s2
  df_prior <- 0
  df_total <- df_resid
  if (n_ok >= 3L) {
    prior_design <- matrix(1, g, 1)
    if (fit_trend) {
      covariate <- ifelse(assisted, log1p(-pmin(z, z_cap)), 0)
      prior_design <- cbind(prior_design, covariate)
    }
    if (abundance_trend) {
      finite_y <- data$y[!is.na(data$y)]
      y_max <- if (length(finite_y) > 0L) max(abs(finite_y)) else 0
      tol <- 1e-10 * y_max
      ab_ok <- abundance_basis(amean[ok_mask], tol = tol)
      if (!is.null(ab_ok)) {
        ab <- matrix(0, g, ncol(ab_ok))
        ab[ok_mask, ] <- ab_ok
        base_ok <- prior_design[ok_mask, , drop = FALSE]
        cand_ok <- cbind(base_ok, ab_ok)
        r_base <- qr(base_ok)$rank
        r_cand <- qr(cand_ok)$rank
        if (r_cand > r_base && n_ok - r_cand >= 1L) {
          prior_design <- cbind(prior_design, ab)
          fit_abundance <- TRUE
        }
      }
    }
    if (ncol(prior_design) == 1L) {
      prior_design <- NULL
    }
    squeezed <- squeeze_moments(s2, df_resid, prior_design)
    var_post <- squeezed$var_post
    df_prior <- squeezed$df_prior
    df_cap <- sum(df_resid[ok_mask])
    df_total <- ifelse(ok_mask, pmin(df_resid + df_prior, df_cap), NA_real_)
  } else {
    fit_trend <- FALSE
  }

  std_error <- sqrt(var_post * v + population)
  statistic <- estimate / std_error
  p_value <- 2 * stats::pt(abs(statistic), df_total, lower.tail = FALSE)
  quantile <- stats::qt(1 - (1 - conf_level) / 2, df_total)
  bad <- !(is.finite(estimate) & is.finite(std_error) & std_error > 0 &
    is.finite(df_total) & df_total > 0)
  if (any(bad)) {
    std_error[bad] <- NA_real_
    statistic[bad] <- NA_real_
    p_value[bad] <- NA_real_
    quantile[bad] <- NA_real_
  }

  out <- data.frame(
    feature = rownames(data$y),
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
  attr(out, "abundance_trend_fitted") <- fit_abundance
  attr(out, "n_measured") <- n
  attr(out, "n_unmeasured") <- nrow(x_all) - n
  attr(out, "fallback") <- fallback
  class(out) <- c("pred_limma_result", "data.frame")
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
  q_mat <- qr.Q(qr(design))
  ry <- y - tcrossprod(y %*% q_mat, q_mat)
  rf <- predictions - tcrossprod(predictions %*% q_mat, q_mat)
  r2 <- rowSums(ry * rf)^2 / (rowSums(ry * ry) * rowSums(rf * rf))
  r2[!is.finite(r2)] <- 0
  stats::setNames(r2, rownames(y))
}

qr_contrast_vec <- function(qr_obj, c_vec) {
  r_mat <- qr.R(qr_obj)
  q_mat <- qr.Q(qr_obj)
  r_c <- backsolve(r_mat, c_vec[qr_obj$pivot], transpose = TRUE)
  list(
    q_mat = q_mat,
    r_c = as.numeric(r_c),
    q_c = as.numeric(q_mat %*% r_c),
    c_var = sum(r_c * r_c)
  )
}

regression_fits <- function(x_meas, x_all, y, f_all, meas_idx, c_vec,
                            z_for_assist, select) {
  n <- nrow(x_meas)
  n_all <- nrow(x_all)
  p <- ncol(x_meas)
  g <- nrow(y)

  # All-cohort contrast & HC2 variance of gamma (QR + column-contiguous BLAS chunks)
  qr_a <- qr(x_all)
  if (qr_a$rank < p) {
    cli::cli_abort("The full-cohort design matrix is rank deficient.")
  }
  qa_obj <- qr_contrast_vec(qr_a, c_vec)
  qa_mat <- qa_obj$q_mat
  qa_vec <- qa_obj$q_c
  h_a <- rowSums(qa_mat * qa_mat)
  one_minus_h <- 1 - h_a
  weights <- ifelse(
    one_minus_h > 1e-12,
    (qa_vec * qa_vec) / ifelse(one_minus_h > 1e-12, one_minus_h, 1),
    0
  )

  # Single BLAS dgemm yields both projection and contrast without re-scanning f_all
  proj_all <- f_all %*% qa_mat
  gamma_a_c <- as.numeric(proj_all %*% qa_obj$r_c)

  # Chunk along contiguous columns (samples) to cap scratch RAM at ~64 MB
  chunk_cols <- max(256L, as.integer(floor(8e6 / max(g, 1L))))
  if (n_all <= chunk_cols) {
    res <- f_all - tcrossprod(proj_all, qa_mat)
    var_gamma <- as.numeric((res * res) %*% weights)
  } else {
    var_gamma <- numeric(g)
    for (start in seq.int(1L, n_all, by = chunk_cols)) {
      stop <- min(start + chunk_cols - 1L, n_all)
      cols <- start:stop
      f_blk <- f_all[, cols, drop = FALSE]
      res <- f_blk - tcrossprod(proj_all, qa_mat[cols, , drop = FALSE])
      var_gamma <- var_gamma + as.numeric((res * res) %*% weights[cols])
    }
  }

  if (anyNA(y)) {
    has_na <- rowSums(is.na(y)) > 0L
    complete_idx <- which(!has_na)
    partial_idx <- which(has_na)
  } else {
    complete_idx <- seq_len(g)
    partial_idx <- integer(0L)
  }

  estimate <- rep(NA_real_, g)
  s2 <- rep(NA_real_, g)
  v <- rep(NA_real_, g)
  population <- rep(0, g)
  df_resid <- rep(NA_real_, g)
  slope <- rep(0, g)
  selected <- rep(FALSE, g)
  assisted <- rep(FALSE, g)
  estimable <- rep(FALSE, g)
  amean <- rep(NA_real_, g)

  # Fast vectorized QR/BLAS path for complete measured features
  if (length(complete_idx) > 0L) {
    qr_l <- qr(x_meas)
    ql_obj <- qr_contrast_vec(qr_l, c_vec)
    ql_mat <- ql_obj$q_mat
    ql_vec <- ql_obj$q_c
    c_l <- ql_obj$c_var

    yc <- if (length(complete_idx) == g) y else y[complete_idx, , drop = FALSE]
    fc <- if (length(complete_idx) == g) {
      f_all[, meas_idx, drop = FALSE]
    } else {
      f_all[complete_idx, meas_idx, drop = FALSE]
    }

    theta_limma <- as.numeric(yc %*% ql_vec)
    gamma_l_c <- as.numeric(fc %*% ql_vec)
    y_res <- yc - tcrossprod(yc %*% ql_mat, ql_mat)
    f_res <- fc - tcrossprod(fc %*% ql_mat, ql_mat)
    s2_limma <- rowSums(y_res * y_res) / (n - p)

    sff <- rowSums(f_res * f_res)
    spread <- rowSums((fc - rowMeans(fc))^2)
    usable <- sff > 1e-10 * spread &
      sqrt(sff) > 1e-7 * sqrt(rowSums(fc * fc))

    thr_c <- selection_threshold(n, p)
    sel_c <- if (select) z_for_assist[complete_idx] > thr_c else rep(TRUE, length(complete_idx))
    asst_c <- sel_c & usable

    safe_sff <- ifelse(usable, sff, 1)
    slope_c <- ifelse(usable, rowSums(f_res * y_res) / safe_sff, 0)
    resid_reg <- y_res - f_res * slope_c
    s2_reg <- rowSums(resid_reg * resid_reg) / (n - p - 1)
    delta_c <- gamma_a_c[complete_idx] - gamma_l_c
    v_reg <- c_l + ifelse(usable, (delta_c * delta_c) / safe_sff, 0)
    pop_c <- ifelse(asst_c, (slope_c * slope_c) * var_gamma[complete_idx], 0)

    selected[complete_idx] <- sel_c
    assisted[complete_idx] <- asst_c
    estimable[complete_idx] <- TRUE
    slope[complete_idx] <- ifelse(asst_c, slope_c, 0)
    estimate[complete_idx] <- ifelse(asst_c, theta_limma + slope_c * delta_c, theta_limma)
    s2[complete_idx] <- ifelse(asst_c, s2_reg, s2_limma)
    v[complete_idx] <- ifelse(asst_c, v_reg, c_l)
    population[complete_idx] <- pop_c
    df_resid[complete_idx] <- ifelse(asst_c, n - p - 1, n - p)
    amean[complete_idx] <- rowMeans(yc)
  }

  # Observed-sample QR path for features with per-feature NAs in y
  if (length(partial_idx) > 0L) {
    f_meas <- f_all[partial_idx, meas_idx, drop = FALSE]
    for (idx_pos in seq_along(partial_idx)) {
      j <- partial_idx[idx_pos]
      obs <- which(!is.na(y[j, ]))
      nj <- length(obs)
      if (nj <= p) {
        next
      }
      xj <- x_meas[obs, , drop = FALSE]
      qr_j <- qr(xj)
      if (qr_j$rank < p) {
        next
      }
      yj <- y[j, obs]
      fj <- f_meas[idx_pos, obs]
      amean[j] <- mean(yj)
      estimable[j] <- TRUE

      qj_obj <- qr_contrast_vec(qr_j, c_vec)
      qj_mat <- qj_obj$q_mat
      qj_vec <- qj_obj$q_c
      c_lj <- qj_obj$c_var

      theta_lj <- sum(qj_vec * yj)
      y_res_j <- yj - as.numeric(qj_mat %*% crossprod(qj_mat, yj))
      s2_lj <- sum(y_res_j * y_res_j) / (nj - p)

      sel_j <- if (nj > p + 1L) {
        if (select) z_for_assist[j] > selection_threshold(nj, p) else TRUE
      } else {
        FALSE
      }
      selected[j] <- sel_j

      asst_j <- FALSE
      if (sel_j) {
        f_res_j <- fj - as.numeric(qj_mat %*% crossprod(qj_mat, fj))
        sff_j <- sum(f_res_j * f_res_j)
        spread_j <- sum((fj - mean(fj))^2)
        f_norm_j <- sqrt(sum(fj * fj))
        usable_j <- sff_j > 1e-10 * spread_j && sqrt(sff_j) > 1e-7 * f_norm_j
        if (usable_j) {
          asst_j <- TRUE
          slope_j <- sum(f_res_j * y_res_j) / sff_j
          resid_reg_j <- y_res_j - slope_j * f_res_j
          s2_reg_j <- sum(resid_reg_j * resid_reg_j) / (nj - p - 1)
          gamma_lj <- sum(qj_vec * fj)
          delta_j <- gamma_a_c[j] - gamma_lj
          estimate[j] <- theta_lj + slope_j * delta_j
          s2[j] <- s2_reg_j
          v[j] <- c_lj + (delta_j * delta_j) / sff_j
          population[j] <- (slope_j * slope_j) * var_gamma[j]
          df_resid[j] <- nj - p - 1
          slope[j] <- slope_j
        }
      }
      assisted[j] <- asst_j
      if (!asst_j) {
        estimate[j] <- theta_lj
        s2[j] <- s2_lj
        v[j] <- c_lj
        population[j] <- 0
        df_resid[j] <- nj - p
        slope[j] <- 0
      }
    }
  }

  list(
    estimate = estimate,
    s2 = s2,
    v = v,
    population = population,
    df_resid = df_resid,
    slope = slope,
    selected = selected,
    assisted = assisted,
    estimable = estimable,
    amean = amean
  )
}

check_inputs <- function(y, predictions, design, coef, contrast = NULL) {
  if (!is.matrix(y) || !is.numeric(y) || any(is.infinite(y))) {
    cli::cli_abort("{.arg y} must be a numeric matrix without infinite values.")
  }
  for (arg in c("predictions", "design")) {
    value <- get(arg)
    if (!is.matrix(value) || !is.numeric(value) ||
        (length(value) > 0L && !all(is.finite(range(value))))) {
      cli::cli_abort(
        "{.arg {arg}} must be a finite numeric matrix without missing values."
      )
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

  # Verify the constant vector 1 lies in col(design) (allows intercept or cell-means)
  x_all <- design[colnames(predictions), , drop = FALSE]
  ones <- rep(1, nrow(x_all))
  if (max(abs(qr.resid(qr(x_all), ones))) > 1e-8) {
    cli::cli_abort(
      "{.arg design} must include an intercept or span the constant vector."
    )
  }

  p <- ncol(x_all)
  if (!is.null(contrast)) {
    if (!is.numeric(contrast) || anyNA(contrast) || any(is.infinite(contrast))) {
      cli::cli_abort("{.arg contrast} must be a finite numeric vector.")
    }
    if (!is.null(names(contrast))) {
      if (is.null(colnames(x_all)) || anyDuplicated(names(contrast)) ||
          !all(names(contrast) %in% colnames(x_all))) {
        cli::cli_abort(
          "Named {.arg contrast} entries must match unique column names of {.arg design}."
        )
      }
      c_vec <- rep(0, p)
      c_vec[match(names(contrast), colnames(x_all))] <- as.numeric(contrast)
    } else {
      if (length(contrast) != p) {
        cli::cli_abort(
          "Unnamed {.arg contrast} must have length {p} (matching ncol(design))."
        )
      }
      c_vec <- as.numeric(contrast)
    }
    if (!any(c_vec != 0)) {
      cli::cli_abort("{.arg contrast} must contain at least one non-zero entry.")
    }
  } else {
    if (is.character(coef)) {
      k <- match(coef, colnames(x_all))
    } else {
      k <- as.integer(coef)
    }
    if (length(k) != 1L || is.na(k) || k < 1L || k > p) {
      cli::cli_abort("{.arg coef} must name or index one column of {.arg design}.")
    }
    c_vec <- rep(0, p)
    c_vec[k] <- 1
  }

  meas_idx <- match(measured, colnames(predictions))
  x_meas <- x_all[meas_idx, , drop = FALSE]
  if (qr(x_meas)$rank < p) {
    cli::cli_abort("The design for the measured samples is rank deficient.")
  }
  f_all <- if (identical(rownames(y), rownames(predictions))) {
    predictions
  } else {
    predictions[rownames(y), , drop = FALSE]
  }
  list(
    x_meas = x_meas,
    x_all = x_all,
    y = y,
    f_all = f_all,
    meas_idx = meas_idx,
    c_vec = c_vec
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
