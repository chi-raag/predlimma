test_that("matches the Python implementation with the trend fitted", {
  d <- read_fixture()
  fit <- pred_limma(d$y, d$predictions, d$design,
    coef = "disease", predictability = read_z("z_trend.csv")
  )
  expect_true(attr(fit, "trend_fitted"))
  expect_true(attr(fit, "abundance_trend_fitted"))
  expect_matches_python(fit, read_expected("expected_trend.csv"))
})

test_that("matches the Python implementation when abundance_trend = FALSE", {
  d <- read_fixture()
  fit <- pred_limma(d$y, d$predictions, d$design,
    coef = "disease", predictability = read_z("z_trend.csv"),
    abundance_trend = FALSE
  )
  expect_true(attr(fit, "trend_fitted"))
  expect_false(attr(fit, "abundance_trend_fitted"))
  expect_matches_python(fit, read_expected("expected_no_abundance_trend.csv"))
})

test_that("matches the Python implementation when the guard drops the trend", {
  d <- read_fixture()
  fit <- pred_limma(d$y, d$predictions, d$design,
    coef = 2, predictability = read_z("z_guard.csv")
  )
  expect_false(attr(fit, "trend_fitted"))
  expect_true(attr(fit, "abundance_trend_fitted"))
  expect_equal(sum(fit$assisted), 5)
  expect_matches_python(fit, read_expected("expected_guard.csv"))
})

test_that("matches the Python implementation with every feature assisted", {
  d <- read_fixture()
  fit <- pred_limma(d$y, d$predictions, d$design, coef = "disease", select = FALSE)
  expect_true(attr(fit, "abundance_trend_fitted"))
  expect_matches_python(fit, read_expected("expected_all_assisted.csv"))
})

test_that("matches the Python implementation with tied abundance values", {
  d <- read_fixture()
  y_tied <- read_matrix("y_tied_abundance.csv")
  fit <- pred_limma(y_tied, d$predictions, d$design,
    coef = "disease", predictability = read_z("z_trend.csv")
  )
  expect_true(attr(fit, "abundance_trend_fitted"))
  expect_matches_python(fit, read_expected("expected_tied_abundance.csv"))

  y_const <- sweep(d$y, 1, rowMeans(d$y), "-")
  fit_c <- pred_limma(y_const, d$predictions, d$design,
    coef = "disease", predictability = read_z("z_trend.csv")
  )
  ref_c <- pred_limma(y_const, d$predictions, d$design,
    coef = "disease", predictability = read_z("z_trend.csv"),
    abundance_trend = FALSE
  )
  expect_false(attr(fit_c, "abundance_trend_fitted"))
  expect_equal(fit_c$p.value, ref_c$p.value, tolerance = 1e-12)
})

test_that("predictability is required unless selection is switched off", {
  d <- read_fixture()
  expect_error(pred_limma(d$y, d$predictions, d$design), "predictability")
})

test_that("with no feature assisted it reproduces limma-trend by default", {
  d <- read_fixture()
  zero <- stats::setNames(rep(0, nrow(d$y)), rownames(d$y))
  fit <- pred_limma(d$y, d$predictions, d$design,
    coef = 2, predictability = zero, trend = FALSE
  )
  x <- d$design[colnames(d$y), ]
  reference <- limma::eBayes(limma::lmFit(d$y, x), trend = TRUE)
  expect_true(attr(fit, "abundance_trend_fitted"))
  expect_equal(fit$estimate, unname(reference$coefficients[, 2]),
    tolerance = 1e-10
  )
  expect_equal(fit$p.value, unname(reference$p.value[, 2]), tolerance = 1e-8)
  expect_equal(fit$df, unname(reference$df.total), tolerance = 1e-8)

  fit_flat <- pred_limma(d$y, d$predictions, d$design,
    coef = 2, predictability = zero, trend = FALSE, abundance_trend = FALSE
  )
  ref_flat <- limma::eBayes(limma::lmFit(d$y, x), trend = FALSE)
  expect_false(attr(fit_flat, "abundance_trend_fitted"))
  expect_equal(fit_flat$p.value, unname(ref_flat$p.value[, 2]), tolerance = 1e-8)
  expect_equal(fit_flat$df, unname(ref_flat$df.total), tolerance = 1e-8)
})

test_that("matches the Python implementation with degenerate predictions", {
  d <- read_fixture()
  predictions <- read_matrix("predictions_degenerate.csv")
  expect_message(
    fit <- pred_limma(d$y, predictions, d$design,
      coef = "disease", predictability = read_z("z_degenerate.csv")
    ),
    "7 selected features use the measured-only test"
  )
  expect_equal(attr(fit, "fallback"), sprintf("m%02d", 0:6))
  expect_true(all(fit$selected[1:7]))
  expect_matches_python(fit, read_expected("expected_degenerate.csv"))
})

test_that("a degenerate prediction gives the result of an unselected feature", {
  d <- read_fixture()
  predictions <- read_matrix("predictions_degenerate.csv")
  z <- read_z("z_degenerate.csv")
  fit <- suppressMessages(
    pred_limma(d$y, predictions, d$design, predictability = z)
  )
  unselected <- z
  unselected[1:7] <- 0
  reference <- pred_limma(d$y, predictions, d$design,
    predictability = unselected
  )
  columns <- c("estimate", "std.error", "df", "p.value", "assisted", "slope")
  expect_identical(fit[columns], reference[columns])
  expect_identical(attr(fit, "df_prior"), attr(reference, "df_prior"))
  expect_length(attr(reference, "fallback"), 0)
})

test_that("with every prediction degenerate it reproduces limma-trend", {
  d <- read_fixture()
  constant <- d$predictions
  constant[] <- rep(seq_len(nrow(constant)) / 7, ncol(constant))
  fit <- suppressMessages(pred_limma(d$y, constant, d$design,
    coef = 2, predictability = rep(0.5, nrow(d$y))
  ))
  expect_false(any(fit$assisted))
  expect_true(attr(fit, "abundance_trend_fitted"))
  x <- d$design[colnames(d$y), ]
  reference <- limma::eBayes(limma::lmFit(d$y, x), trend = TRUE)
  expect_equal(fit$estimate, unname(reference$coefficients[, 2]),
    tolerance = 1e-10
  )
  expect_equal(fit$p.value, unname(reference$p.value[, 2]), tolerance = 1e-8)
})

test_that("results are invariant to affine transformations of predictions", {
  d <- read_fixture()
  z <- read_z("z_trend.csv")
  scale <- seq(-2, 2, length.out = nrow(d$predictions))
  scale[scale == 0] <- 0.5
  age <- d$design[colnames(d$predictions), "age"]
  shifted <- d$predictions * scale + outer(rep(1, nrow(d$predictions)), age)
  a <- pred_limma(d$y, d$predictions, d$design, predictability = z)
  b <- pred_limma(d$y, shifted, d$design, predictability = z)
  expect_equal(a$estimate, b$estimate, tolerance = 1e-8)
  expect_equal(a$p.value, b$p.value, tolerance = 1e-8)
})

test_that("sample order does not matter", {
  d <- read_fixture()
  z <- read_z("z_trend.csv")
  a <- pred_limma(d$y, d$predictions, d$design, predictability = z)
  shuffled <- d$predictions[rev(rownames(d$predictions)), rev(colnames(d$predictions))]
  b <- pred_limma(d$y[, rev(colnames(d$y))], shuffled,
    d$design[rev(rownames(d$design)), ],
    predictability = z
  )
  expect_equal(a$p.value, b$p.value, tolerance = 1e-8)
})

test_that("partial_r2 matches the Python implementation", {
  d <- read_fixture()
  measured <- colnames(d$y)
  r2 <- partial_r2(
    d$y, d$predictions[rownames(d$y), measured],
    d$design[measured, ]
  )
  expected <- read_matrix("expected_partial_r2.csv")[, "r2"]
  expect_equal(unname(r2), unname(expected), tolerance = 1e-10)
})

test_that("selection_threshold is the variance break-even", {
  expect_equal(selection_threshold(20, 3), 1 / 16)
  expect_error(selection_threshold(4, 3))
})

test_that("inputs are checked", {
  d <- read_fixture()
  unnamed <- d$y
  dimnames(unnamed) <- NULL
  expect_error(
    pred_limma(unnamed, d$predictions, d$design, select = FALSE),
    "matched by name"
  )
  expect_error(
    pred_limma(d$y, d$predictions, d$design, coef = "sex", select = FALSE),
    "coef"
  )
  expect_error(
    pred_limma(d$y, d$predictions, d$design, predictability = rep(2, nrow(d$y))),
    "predictability"
  )
  expect_error(
    pred_limma(d$y[, 1:4], d$predictions, d$design, select = FALSE),
    "measured samples"
  )
  expect_error(
    pred_limma(d$y, d$predictions, d$design, select = FALSE, abundance_trend = NA),
    "abundance_trend"
  )
  expect_error(
    pred_limma(d$y, d$predictions, d$design[, -1, drop = FALSE], select = FALSE),
    "intercept"
  )
  expect_error(
    pred_limma(d$y, d$predictions, d$design, select = FALSE, contrast = c(0, 0, 0)),
    "non-zero"
  )
})

test_that("matches the Python implementation with per-feature missing values (NA)", {
  d <- read_fixture()
  y_na <- read_matrix("y_missing.csv")
  fit <- pred_limma(y_na, d$predictions, d$design,
    coef = "disease", predictability = read_z("z_trend.csv")
  )
  expected <- read_expected("expected_missing.csv")
  expect_equal(is.na(fit$p.value), is.na(expected$p_value))
  expect_true(all(is.na(fit$p.value[16:17])))
  expect_true(all(is.finite(fit$adj.p.value)))
  ok <- !is.na(expected$p_value)
  expect_matches_python(fit[ok, ], expected[ok, ])

  # When z = 0, unassisted estimates match limma::lmFit() with NAs identically
  zero <- stats::setNames(rep(0, nrow(y_na)), rownames(y_na))
  fit0 <- pred_limma(y_na, d$predictions, d$design,
    coef = "disease", predictability = zero, trend = FALSE
  )
  x <- d$design[colnames(y_na), ]
  ref <- suppressWarnings(limma::lmFit(y_na, x))
  expect_equal(fit0$estimate[ok], unname(ref$coefficients[ok, 2]), tolerance = 1e-10)
})

test_that("matches the Python implementation with arbitrary linear contrasts and cell-means designs", {
  y_c <- read_matrix("contrast_y.csv")
  f_c <- read_matrix("contrast_predictions.csv")
  x_c <- read_matrix("contrast_design.csv")
  z_c <- read_z("contrast_z.csv")
  expected <- read_expected("expected_contrast.csv")

  fit_vec <- pred_limma(y_c, f_c, x_c,
    predictability = z_c, contrast = c(0, -1, 1, 0)
  )
  expect_matches_python(fit_vec, expected)

  fit_named <- pred_limma(y_c, f_c, x_c,
    predictability = z_c, contrast = c(grp2 = 1, grp1 = -1)
  )
  expect_equal(fit_named$estimate, fit_vec$estimate, tolerance = 1e-14)
  expect_equal(fit_named$p.value, fit_vec$p.value, tolerance = 1e-14)

  # Unassisted contrast matches limma::contrasts.fit() + eBayes(trend = TRUE)
  zero <- stats::setNames(rep(0, nrow(y_c)), rownames(y_c))
  fit0 <- pred_limma(y_c, f_c, x_c,
    predictability = zero, trend = FALSE, contrast = c(grp2 = 1, grp1 = -1)
  )
  xm <- x_c[colnames(y_c), ]
  ref <- limma::eBayes(
    limma::contrasts.fit(limma::lmFit(y_c, xm), matrix(c(0, -1, 1, 0), ncol = 1)),
    trend = TRUE
  )
  expect_equal(fit0$estimate, unname(ref$coefficients[, 1]), tolerance = 1e-10)
  expect_equal(fit0$p.value, unname(ref$p.value[, 1]), tolerance = 1e-8)
})

test_that("QR handles ill-conditioned covariates and leverage-1 rows without NaNs", {
  d <- read_fixture()
  z <- read_z("z_trend.csv")
  set.seed(42)
  big <- 1e6 + stats::rnorm(nrow(d$design))
  x_ill <- cbind(d$design, big = big)
  x_cen <- cbind(d$design, big = big - 1e6)
  f_ill <- pred_limma(d$y, d$predictions, x_ill, coef = "disease", predictability = z)
  f_cen <- pred_limma(d$y, d$predictions, x_cen, coef = "disease", predictability = z)
  expect_equal(f_ill$estimate, f_cen$estimate, tolerance = 1e-8)
  expect_equal(f_ill$p.value, f_cen$p.value, tolerance = 1e-8)

  sing <- rep(0, nrow(d$design))
  sing[match(colnames(d$y)[1], rownames(d$design))] <- 1
  x_h1 <- cbind(d$design, singleton = sing)
  f_h1 <- pred_limma(d$y, d$predictions, x_h1, coef = "disease", predictability = z)
  expect_true(all(is.finite(f_h1$estimate)))
  expect_true(all(is.finite(f_h1$std.error)))
  expect_true(all(is.finite(f_h1$p.value)))
})
