test_that("the diagnostic matches the Python implementation", {
  y <- read_matrix("het_y.csv")
  design <- read_matrix("het_design.csv")
  expected <- read_expected("expected_diagnostic.csv")
  result <- variance_ratio_diagnostic(y, design[colnames(y), ], coef = "disease")
  expect_equal(result$n_case, 12)
  expect_equal(result$n_control, 28)
  expect_equal(result$variance_ratio, expected$variance_ratio_case_over_control, tolerance = 1e-8)
  expect_equal(result$understatement, expected$pooled_variance_understatement, tolerance = 1e-8)
  expect_true(result$warning)
})

test_that("the understatement factor behaves as theory says", {
  expect_equal(understatement_factor(1, 6, 14), 1)
  expect_equal(understatement_factor(4, 10, 10), 1)
  expect_gt(understatement_factor(4, 6, 14), 1.6)
  expect_lt(understatement_factor(0.25, 6, 14), 1)
})
