# Print and summarize `pred_limma()` results

Compact display and summary methods for the `pred_limma_result` data
frame returned by
[`pred_limma()`](https://chi-raag.github.io/predlimma/reference/pred_limma.md).
Because `pred_limma_result` inherits directly from
[base::data.frame](https://rdrr.io/r/base/data.frame.html), all standard
data-frame operations and tidyverse verbs work seamlessly while printing
surfaces key empirical Bayes and assistance metadata without flooding
the console.

## Usage

``` r
# S3 method for class 'pred_limma_result'
print(x, n = 10L, ...)

# S3 method for class 'pred_limma_result'
summary(object, alpha = c(0.05, 0.1), ...)

# S3 method for class 'summary.pred_limma_result'
print(x, ...)

# S3 method for class 'pred_limma_result'
x[...]
```

## Arguments

- x, object:

  A `pred_limma_result` object returned by
  [`pred_limma()`](https://chi-raag.github.io/predlimma/reference/pred_limma.md).

- n:

  Maximum number of rows to print (defaults to `10`). Set to `Inf` or
  use `as.data.frame(x)` to print every row.

- ...:

  Additional arguments passed to
  [`base::print.data.frame()`](https://rdrr.io/r/base/print.dataframe.html).

- alpha:

  Numeric vector of Benjamini–Hochberg adjusted `p`-value thresholds to
  tabulate in [`summary()`](https://rdrr.io/r/base/summary.html).

## Value

[`print()`](https://rdrr.io/r/base/print.html) returns `x` invisibly.
[`summary()`](https://rdrr.io/r/base/summary.html) returns an object of
class `"summary.pred_limma_result"` containing sample counts, assistance
counts, empirical Bayes prior details, and a `discoveries` data frame.

## See also

[`pred_limma()`](https://chi-raag.github.io/predlimma/reference/pred_limma.md)

## Examples

``` r
fit <- pred_limma(
  y = predlimma_example$y,
  predictions = predlimma_example$predictions,
  design = predlimma_example$design,
  coef = "disease",
  predictability = predlimma_example$predictability
)
print(fit, n = 5)
#> # A pred_limma_result: 150 features | 30 measured, 170 unmeasured
#> # Assisted: 101/150 (threshold = 0.0385) | prior df = 118.02 (abundance + predictability trend)
#>  feature  estimate std.error statistic      df      p.value adj.p.value
#>  feat001 1.2982841 0.6953310  1.867145 145.023 6.389991e-02 0.383399461
#>  feat002 2.5113114 0.7571114  3.316964 144.023 1.152032e-03 0.019200529
#>  feat003 0.8725021 0.6192162  1.409043 144.023 1.609779e-01 0.646426290
#>  feat004 1.8176733 0.4398228  4.132740 144.023 6.056297e-05 0.001514074
#>  feat005 1.4860228 0.6461576  2.299784 145.023 2.288759e-02 0.218025260
#>     conf.low conf.high selected assisted     slope
#>  -0.07600769  2.672576    FALSE    FALSE 0.0000000
#>   1.01482587  4.007797     TRUE     TRUE 0.4613785
#>  -0.35142354  2.096428     TRUE     TRUE 0.2536731
#>   0.94833173  2.687015     TRUE     TRUE 0.6859995
#>   0.20892013  2.763125    FALSE    FALSE 0.0000000
#> # i 145 more rows (use `print(x, n = ...)` or `as.data.frame(x)` to see more)
summary(fit)
#> predlimma moderated test summary
#>   Samples:      30 measured, 170 unmeasured (200 total)
#>   Features:     150 total, 150 estimable
#>   Assistance:   101 selected, 101 assisted, 0 fallback (threshold = 0.0385)
#>   EB prior:     df_prior = 118.02 (abundance + predictability trend)
#>   BH discoveries:
#>  q_threshold significant assisted measured_only
#>         0.05          10        7             3
#>         0.10          12        9             3
```
