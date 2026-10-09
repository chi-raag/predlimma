# Fixtures and expected outputs come from the Python reference implementation:
# scripts/make_predlimma_fixtures.py in the pred-metab-ppi repository.

read_matrix <- function(name) {
  path <- test_path("fixtures", name)
  as.matrix(utils::read.csv(path, row.names = 1, check.names = FALSE))
}

read_fixture <- function() {
  list(
    design = read_matrix("design.csv"),
    y = read_matrix("y.csv"),
    predictions = read_matrix("predictions.csv")
  )
}

read_expected <- function(name) {
  utils::read.csv(test_path("fixtures", name))
}

read_z <- function(name) {
  z <- utils::read.csv(test_path("fixtures", name))
  stats::setNames(z$z, z$feature)
}

expect_matches_python <- function(fit, expected) {
  expect_equal(fit$feature, expected$feature)
  expect_equal(fit$estimate, expected$estimate, tolerance = 1e-8)
  expect_equal(fit$std.error, expected$std_error, tolerance = 1e-8)
  expect_equal(fit$p.value, expected$p_value, tolerance = 1e-8)
  expect_equal(fit$conf.low, expected$conf_low, tolerance = 1e-8)
  expect_equal(fit$conf.high, expected$conf_high, tolerance = 1e-8)
  expect_equal(fit$assisted, as.logical(expected$assisted))
}
