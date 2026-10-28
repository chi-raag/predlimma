test_that("matches the Python implementation with the trend fitted", {
  d <- read_fixture()
  fit <- pred_limma(d$y, d$predictions, d$design,
    coef = "disease", predictability = read_z("z_trend.csv")
  )
  expect_true(attr(fit, "trend_fitted"))
  expect_matches_python(fit, read_expected("expected_trend.csv"))
})

test_that("matches the Python implementation when the guard drops the trend", {
  d <- read_fixture()
  fit <- pred_limma(d$y, d$predictions, d$design,
    coef = 2, predictability = read_z("z_guard.csv")
  )
  expect_false(attr(fit, "trend_fitted"))
  expect_equal(sum(fit$assisted), 5)
  expect_matches_python(fit, read_expected("expected_guard.csv"))
})

test_that("matches the Python implementation with every feature assisted", {
  d <- read_fixture()
  fit <- pred_limma(d$y, d$predictions, d$design, coef = "disease", select = FALSE)
  expect_matches_python(fit, read_expected("expected_all_assisted.csv"))
})

test_that("predictability is required unless selection is switched off", {
  d <- read_fixture()
  expect_error(pred_limma(d$y, d$predictions, d$design), "predictability")
})

test_that("with no feature assisted it reproduces limma's moderated t", {
  d <- read_fixture()
  zero <- stats::setNames(rep(0, nrow(d$y)), rownames(d$y))
  fit <- pred_limma(d$y, d$predictions, d$design,
    coef = 2, predictability = zero, trend = FALSE
  )
  x <- d$design[colnames(d$y), ]
  reference <- limma::eBayes(limma::lmFit(d$y, x))
  expect_equal(fit$estimate, unname(reference$coefficients[, 2]),
    tolerance = 1e-10
  )
  expect_equal(fit$p.value, unname(reference$p.value[, 2]), tolerance = 1e-8)
  expect_equal(fit$df, unname(reference$df.total), tolerance = 1e-8)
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

test_that("with every prediction degenerate it reproduces limma's moderated t", {
  d <- read_fixture()
  constant <- d$predictions
  constant[] <- rep(seq_len(nrow(constant)) / 7, ncol(constant))
  fit <- suppressMessages(pred_limma(d$y, constant, d$design,
    coef = 2, predictability = rep(0.5, nrow(d$y))
  ))
  expect_false(any(fit$assisted))
  x <- d$design[colnames(d$y), ]
  reference <- limma::eBayes(limma::lmFit(d$y, x))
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
})
