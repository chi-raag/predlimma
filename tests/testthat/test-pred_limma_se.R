make_inputs <- function() {
  fx <- read_fixture()
  features <- rownames(fx$y)
  samples <- colnames(fx$predictions)
  list(
    y = fx$y,
    predictions = fx$predictions[features, samples],
    design = fx$design[samples, ],
    z = read_z("z_trend.csv")[features]
  )
}

make_se <- function(inputs = make_inputs()) {
  measured <- matrix(NA_real_, nrow(inputs$predictions), ncol(inputs$predictions),
    dimnames = dimnames(inputs$predictions)
  )
  measured[, colnames(inputs$y)] <- inputs$y
  SummarizedExperiment::SummarizedExperiment(
    assays = list(measured = measured, predicted = inputs$predictions),
    colData = S4Vectors::DataFrame(inputs$design[, -1, drop = FALSE]),
    rowData = S4Vectors::DataFrame(predictability = unname(inputs$z))
  )
}

test_that("the SummarizedExperiment interface matches the matrix interface", {
  inputs <- make_inputs()
  se <- make_se(inputs)
  expected <- pred_limma(inputs$y, inputs$predictions, inputs$design,
    coef = 2, predictability = inputs$z
  )
  expect_equal(pred_limma_se(se, inputs$design, coef = 2), expected)
  terms <- paste(colnames(inputs$design)[-1], collapse = " + ")
  formula <- stats::as.formula(paste("~", terms))
  expect_equal(pred_limma_se(se, formula, coef = 2), expected)
})

test_that("predictability can be given as a vector or omitted", {
  inputs <- make_inputs()
  se <- make_se(inputs)
  expect_equal(
    pred_limma_se(se, inputs$design, predictability = inputs$z),
    pred_limma_se(se, inputs$design)
  )
  unselected <- pred_limma_se(se, inputs$design,
    predictability = NULL, select = FALSE
  )
  expect_true(all(unselected$selected))
})

test_that("bad inputs are reported", {
  inputs <- make_inputs()
  se <- make_se(inputs)
  design <- inputs$design
  expect_error(pred_limma_se(design, design), "SummarizedExperiment")
  expect_error(pred_limma_se(se, design, measured = "nope"), "no assay")
  expect_error(pred_limma_se(se, design, predictability = "nope"), "no column")
  expect_error(pred_limma_se(se, design[-1, ]), "one row per column")
  partly <- se
  values <- SummarizedExperiment::assay(partly, "measured")
  values[1, colnames(inputs$y)[1]] <- NA
  SummarizedExperiment::assay(partly, "measured") <- values
  expect_error(pred_limma_se(partly, design), "partly missing")
})
