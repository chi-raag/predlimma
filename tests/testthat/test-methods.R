test_that("predlimma_example dataset is valid and works end-to-end", {
  expect_type(predlimma_example, "list")
  expect_named(
    predlimma_example,
    c("y", "predictions", "design", "predictability", "truth")
  )
  expect_equal(dim(predlimma_example$y), c(150L, 30L))
  expect_equal(dim(predlimma_example$predictions), c(150L, 200L))
  expect_equal(dim(predlimma_example$design), c(200L, 3L))
  expect_equal(sum(predlimma_example$truth), 20L)

  diag <- variance_ratio_diagnostic(
    predlimma_example$y,
    predlimma_example$design[colnames(predlimma_example$y), ],
    coef = "disease"
  )
  expect_equal(diag$n_case, 15L)
  expect_equal(diag$n_control, 15L)
  expect_equal(diag$understatement, 1.0, tolerance = 1e-12)
  expect_false(diag$warning)

  fit <- pred_limma(
    y = predlimma_example$y,
    predictions = predlimma_example$predictions,
    design = predlimma_example$design,
    coef = "disease",
    predictability = predlimma_example$predictability
  )
  expect_s3_class(fit, c("pred_limma_result", "data.frame"))
  expect_true(is.data.frame(fit))
  expect_true(attr(fit, "trend_fitted"))
  expect_true(attr(fit, "abundance_trend_fitted"))
  expect_gt(sum(fit$adj.p.value <= 0.10 & predlimma_example$truth), 0L)
})

test_that("print and summary methods work cleanly on pred_limma_result", {
  fit <- pred_limma(
    y = predlimma_example$y,
    predictions = predlimma_example$predictions,
    design = predlimma_example$design,
    coef = "disease",
    predictability = predlimma_example$predictability
  )

  out_print <- capture.output(ret <- print(fit, n = 5L))
  expect_identical(ret, fit)
  expect_true(any(grepl("pred_limma_result: 150 features", out_print, fixed = TRUE)))
  expect_true(any(grepl("145 more rows", out_print, fixed = TRUE)))

  s <- summary(fit, alpha = c(0.05, 0.10))
  expect_s3_class(s, "summary.pred_limma_result")
  expect_equal(s$n_features, 150L)
  expect_equal(s$n_measured, 30L)
  expect_equal(s$n_unmeasured, 170L)
  expect_equal(nrow(s$discoveries), 2L)
  expect_equal(
    s$discoveries$significant,
    s$discoveries$assisted + s$discoveries$measured_only
  )

  out_sum <- capture.output(ret_s <- print(s))
  expect_identical(ret_s, s)
  expect_true(any(grepl("predlimma moderated test summary", out_sum, fixed = TRUE)))

  # Subsetting drops pred_limma_result class cleanly (panel metadata no longer applies)
  sub_df <- fit[order(fit$p.value), c("feature", "estimate", "p.value", "assisted")]
  expect_identical(class(sub_df), "data.frame")
  expect_null(attr(sub_df, "df_prior"))
  expect_true(is.numeric(fit[, "p.value"]))
  expect_false(inherits(fit[, "p.value"], "pred_limma_result"))

  expect_error(summary(fit, alpha = c(0, 0.05)), "between 0 and 1")
})
