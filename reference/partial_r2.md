# Squared partial correlation of outcomes and predictions

Computes each feature's predictability score for
[`pred_limma()`](https://omicseye.github.io/predlimma/reference/pred_limma.md)
in a source cohort. Use out-of-fold predictions so that the score is not
inflated by overfitting.

## Usage

``` r
partial_r2(y, predictions, design)
```

## Arguments

- y:

  Numeric matrix of outcomes, features in rows and samples in columns.

- predictions:

  Numeric matrix of predictions with the same dimensions.

- design:

  Design matrix with one row per sample (column of `y`).

## Value

A named numeric vector of squared partial correlations given `design`.

## Examples

``` r
set.seed(2)
design <- cbind(1, rep(0:1, 50))
y <- matrix(rnorm(500), 5)
predictions <- y + matrix(rnorm(500), 5)
partial_r2(y, predictions, design)
#> [1] 0.4903917 0.5105836 0.5690560 0.4709792 0.4495315
```
