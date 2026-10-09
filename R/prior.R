# limma's moment estimator for the scaled inverse chi-square prior of feature
# variances (fitFDist), generalised to a linear design for the prior mean of
# log variances and to per-feature degrees of freedom. With equal df and no
# design it reproduces limma::squeezeVar(); limma itself switches to
# fitFDistUnequalDF1() when df differ, so this is the moment version.
fit_prior_moments <- function(x, df, design = NULL) {
  n <- length(x)
  df <- rep_len(df, n)
  ok <- is.finite(x) & x >= 0 & is.finite(df) & df > 0
  a <- if (is.null(design)) matrix(1, n, 1) else as.matrix(design)
  v <- x[ok]
  d <- df[ok]
  m <- stats::median(v)
  v <- pmax(v, (if (m > 0) m else 1) * 1e-5)
  e <- log(v) - digamma(d / 2) + log(d / 2)
  fit <- stats::lm.fit(a[ok, , drop = FALSE], e)
  fitted <- e - fit$residuals
  excess <- sum(fit$residuals^2) / (length(e) - fit$rank) -
    mean(trigamma(d / 2))
  var_prior <- rep(NA_real_, n)
  if (excess > 0) {
    df_prior <- 2 * limma::trigammaInverse(excess)
    var_prior[ok] <- exp(fitted + digamma(df_prior / 2) - log(df_prior / 2))
  } else {
    df_prior <- Inf
    var_prior[ok] <- if (is.null(design)) mean(v) else exp(fitted)
  }
  list(df_prior = df_prior, var_prior = var_prior)
}

# Posterior variances (df * x + d0 * s0^2) / (df + d0), or the prior variance
# when the prior df are infinite.
squeeze_moments <- function(x, df, design = NULL) {
  prior <- fit_prior_moments(x, df, design)
  if (is.infinite(prior$df_prior)) {
    var_post <- prior$var_prior
  } else {
    var_post <- (df * x + prior$df_prior * prior$var_prior) /
      (df + prior$df_prior)
  }
  list(var_post = var_post, df_prior = prior$df_prior)
}
