# Break-even predictability for prediction assistance

Under the working linear model, the double-sampling regression estimator
has lower variance than measured-only OLS exactly when the squared
partial correlation of outcome and prediction exceeds `1 / (n - p - 1)`.
This holds whatever the measured fraction.

## Usage

``` r
selection_threshold(n, p)
```

## Arguments

- n:

  Number of measured samples.

- p:

  Number of design columns, including the intercept.

## Value

The threshold, a single number.

## Examples

``` r
selection_threshold(20, 3)
#> [1] 0.0625
```
