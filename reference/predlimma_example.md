# Simulated partially profiled multi-omics example dataset

A lightweight synthetic cohort with 150 molecular features and 200
participants (100 cases, 100 controls), where target outcomes `y` are
measured on a balanced subset of 30 participants (15 cases, 15 controls)
and externally trained `predictions` are available for all 200
participants. Features span four predictability tiers (partial \\\rho
\in \\0, 0.25, 0.50, 0.75\\\\) with a negative mean–variance trend
across baseline abundance; the first 20 features (`feat001`–`feat020`)
are truly differentially abundant.

## Usage

``` r
predlimma_example
```

## Format

A named list with five elements:

- y:

  Numeric matrix (`150 x 30`) of measured target outcomes (features in
  rows, measured samples in columns).

- predictions:

  Numeric matrix (`150 x 200`) of externally generated predictions for
  the same features across all 200 participants.

- design:

  Numeric design matrix (`200 x 3`) with columns `intercept`, `disease`
  (0/1), and `age`, with row names matching `colnames(predictions)`.

- predictability:

  Named numeric vector (length 150) of out-of-fold partial \\R^2\\
  scores estimated on a disjoint 150-participant source cohort via
  [`partial_r2()`](https://chi-raag.github.io/predlimma/reference/partial_r2.md).

- truth:

  Named logical vector (length 150) marking the 20 simulated
  differentially abundant features (`TRUE` for `feat001`–`feat020`).

## Source

Simulated in `data-raw/predlimma_example.R`.

## Examples

``` r
str(predlimma_example, max.level = 1)
#> List of 5
#>  $ y             : num [1:150, 1:30] 1.24 4.08 0.92 3.9 1.76 ...
#>   ..- attr(*, "dimnames")=List of 2
#>  $ predictions   : num [1:150, 1:200] -0.706 1.018 -2.919 0.254 3.838 ...
#>   ..- attr(*, "dimnames")=List of 2
#>  $ design        : num [1:200, 1:3] 1 1 1 1 1 1 1 1 1 1 ...
#>   ..- attr(*, "dimnames")=List of 2
#>  $ predictability: Named num [1:150] 0.0046 0.0639 0.3331 0.6791 0.0133 ...
#>   ..- attr(*, "names")= chr [1:150] "feat001" "feat002" "feat003" "feat004" ...
#>  $ truth         : Named logi [1:150] TRUE TRUE TRUE TRUE TRUE TRUE ...
#>   ..- attr(*, "names")= chr [1:150] "feat001" "feat002" "feat003" "feat004" ...
fit <- pred_limma(
  y = predlimma_example$y,
  predictions = predlimma_example$predictions,
  design = predlimma_example$design,
  coef = "disease",
  predictability = predlimma_example$predictability
)
fit
#> # A pred_limma_result: 150 features | 30 measured, 170 unmeasured
#> # Assisted: 101/150 (threshold = 0.0385) | prior df = 118.02 (abundance + predictability trend)
#>  feature  estimate std.error statistic      df      p.value  adj.p.value
#>  feat001 1.2982841 0.6953310  1.867145 145.023 6.389991e-02 3.833995e-01
#>  feat002 2.5113114 0.7571114  3.316964 144.023 1.152032e-03 1.920053e-02
#>  feat003 0.8725021 0.6192162  1.409043 144.023 1.609779e-01 6.464263e-01
#>  feat004 1.8176733 0.4398228  4.132740 144.023 6.056297e-05 1.514074e-03
#>  feat005 1.4860228 0.6461576  2.299784 145.023 2.288759e-02 2.180253e-01
#>  feat006 0.6685003 0.6381987  1.047480 145.023 2.966209e-01 7.817361e-01
#>  feat007 3.4511140 0.6503279  5.306729 144.023 4.127748e-07 3.095811e-05
#>  feat008 2.5100080 0.4387237  5.721159 144.023 5.906166e-08 8.859249e-06
#>  feat009 2.3024595 0.6035105  3.815111 145.023 2.008859e-04 4.304699e-03
#>  feat010 1.3585913 0.5692336  2.386702 144.023 1.829911e-02 1.960619e-01
#>     conf.low conf.high selected assisted     slope
#>  -0.07600769  2.672576    FALSE    FALSE 0.0000000
#>   1.01482587  4.007797     TRUE     TRUE 0.4613785
#>  -0.35142354  2.096428     TRUE     TRUE 0.2536731
#>   0.94833173  2.687015     TRUE     TRUE 0.6859995
#>   0.20892013  2.763125    FALSE    FALSE 0.0000000
#>  -0.59287187  1.929872    FALSE    FALSE 0.0000000
#>   2.16569392  4.736534     TRUE     TRUE 0.6960283
#>   1.64283887  3.377177     TRUE     TRUE 0.6714774
#>   1.10964704  3.495272    FALSE    FALSE 0.0000000
#>   0.23345980  2.483723     TRUE     TRUE 0.2419235
#> # i 140 more rows (use `print(x, n = ...)` or `as.data.frame(x)` to see more)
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
