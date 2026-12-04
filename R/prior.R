# limma's moment estimator for the scaled inverse chi-square prior of feature
# variances (fitFDist), generalised to a linear design for the prior mean of
# log variances and to feature-varying degrees of freedom via inverse-trigamma
# weighted least squares (w_j = 1 / trigamma(d_j / 2)) with the exact unbiased
# excess-variance denominator sum_j w_j (1 - h_{w,jj}). With equal df and no
# design it reproduces limma::squeezeVar() identically.
fit_prior_moments <- function(x, df, design = NULL) {
  n <- length(x)
  df <- rep_len(df, n)
  ok <- is.finite(x) & x >= 0 & is.finite(df) & df > 0
  var_prior <- rep(NA_real_, n)
  n_ok <- sum(ok)
  if (n_ok == 0L) {
    return(list(df_prior = 0, var_prior = var_prior))
  }
  a <- if (is.null(design)) matrix(1, n, 1) else as.matrix(design)
  v <- x[ok]
  d <- df[ok]
  a_ok <- a[ok, , drop = FALSE]
  m <- stats::median(v)
  v <- pmax(v, (if (m > 0) m else 1) * 1e-5)
  e <- log(v) - digamma(d / 2) + log(d / 2)
  w <- 1 / trigamma(d / 2)
  sw <- sqrt(w)
  aw <- a_ok * sw
  ew <- e * sw
  qr_w <- qr(aw)
  rank <- qr_w$rank
  if (rank == 0L || n_ok <= rank) {
    var_prior[ok] <- if (is.null(design)) sum(d * v) / sum(d) else exp(e)
    return(list(df_prior = Inf, var_prior = var_prior))
  }
  qk <- qr.Q(qr_w)[, seq_len(rank), drop = FALSE]
  rk <- qr.R(qr_w)[seq_len(rank), seq_len(rank), drop = FALSE]
  coef_p <- backsolve(rk, crossprod(qk, ew))
  coef <- rep(0, ncol(a_ok))
  coef[qr_w$pivot[seq_len(rank)]] <- as.numeric(coef_p)
  fitted <- as.numeric(a_ok %*% coef)
  resid <- e - fitted
  hw <- rowSums(qk * qk)
  denom <- sum(w * (1 - hw))
  excess <- if (denom > 0) (sum(w * resid * resid) - (n_ok - rank)) / denom else 0
  if (excess > 0) {
    df_prior <- 2 * limma::trigammaInverse(excess)
    var_prior[ok] <- exp(fitted + digamma(df_prior / 2) - log(df_prior / 2))
  } else {
    df_prior <- Inf
    var_prior[ok] <- if (is.null(design)) sum(d * v) / sum(d) else exp(fitted)
  }
  list(df_prior = df_prior, var_prior = var_prior)
}

# Non-intercept natural cubic spline columns of measured mean abundance,
# matching limma::fitFDist()'s degrees-of-freedom rule and handling tied or
# roundoff-level abundance values cleanly without warnings or errors.
abundance_basis <- function(amean, tol = 0) {
  m <- length(amean)
  if (m < 3L) {
    return(NULL)
  }
  rng <- range(amean)
  if (!all(is.finite(rng)) || rng[2] - rng[1] <= tol) {
    return(NULL)
  }
  df <- min(1L + (m >= 3L) + (m >= 6L) + (m >= 30L), length(unique(amean)))
  if (df < 2L) {
    return(NULL)
  }
  u <- (amean - rng[1]) / (rng[2] - rng[1])
  if (df == 2L) {
    return(matrix(u, ncol = 1L))
  }
  probs <- seq(0, 1, length.out = df)[-c(1L, df)]
  raw_knots <- stats::quantile(amean, probs, names = FALSE)
  cand <- sort(raw_knots[raw_knots > rng[1] + tol & raw_knots < rng[2] - tol])
  interior <- numeric(0)
  for (k in cand) {
    if (length(interior) == 0L || k - interior[length(interior)] > tol) {
      interior <- c(interior, k)
    }
  }
  if (length(interior) == 0L) {
    return(matrix(u, ncol = 1L))
  }
  splines::ns(amean, knots = interior, Boundary.knots = rng, intercept = FALSE)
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
