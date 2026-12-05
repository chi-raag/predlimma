# Prediction-assisted moderated tests for partially measured features

Tests one coefficient or linear contrast of a linear model (usually
disease status or a group comparison) for every feature when the feature
is measured for only some participants and an externally trained
prediction of it is available for everyone.

Each estimate is the double-sampling regression estimator: regress the
measured outcome on the design and the prediction, then add back the
prediction's contrast estimated in all participants. Residual variances
are moderated across features with limma's empirical Bayes prior (fitted
via inverse-trigamma weighted least squares to accommodate
feature-varying degrees of freedom), and a full-cohort HC2 term covers
the population target.

Predictions are used only for features whose source-cohort
predictability exceeds the feature's variance break-even
`1 / (n_j - p - 1)`
([`selection_threshold()`](https://chi-raag.github.io/predlimma/reference/selection_threshold.md)).
Other features get limma's measured-only model. So does a selected
feature whose prediction is constant, or collinear with the design, in
the measured samples: such a prediction carries no information there.
This uses the rank rule of
[`stats::lm()`](https://rdrr.io/r/stats/lm.html), and a message reports
how many features fall back. When at least `min_assisted` estimable
features are assisted, the prior's log scale trends linearly in
`log(1 - predictability)`. By default (`abundance_trend = TRUE`), the
prior's log scale also includes a natural cubic spline trend in each
feature's measured mean abundance (as in
`limma::eBayes(..., trend = TRUE)`).

Per-feature missing values (`NA`) are allowed in `y`: complete features
run on the vectorized QR/BLAS path, while features with partial
missingness are fitted on their observed measured samples with
feature-specific degrees of freedom (features with too few observations
or rank-deficient observed designs return `NA` and receive `p = 1` in BH
adjustment).

## Usage

``` r
pred_limma(
  y,
  predictions,
  design,
  coef = 2,
  predictability = NULL,
  select = TRUE,
  trend = TRUE,
  abundance_trend = TRUE,
  min_assisted = 20,
  z_cap = 0.95,
  conf_level = 0.95,
  contrast = NULL
)
```

## Arguments

- y:

  Numeric matrix of measured outcomes: features in rows, measured
  samples in columns. Row and column names are required. Per-feature
  `NA` values are supported; infinite values are not allowed.

- predictions:

  Numeric matrix of predictions for the same features (rows, matched by
  name) and all samples (columns, named), without missing values. The
  model that made them must never have seen these samples' outcomes.

- design:

  Numeric design matrix for all samples, without missing values. Its
  rows are named as the columns of `predictions`, and its column space
  must span the constant vector (either an intercept column or a
  cell-means parameterization such as `~ 0 + group`).

- coef:

  Column of `design` to test, by name or position. Ignored when
  `contrast` is supplied.

- predictability:

  Numeric vector of each feature's predictability in \[0, 1\], named by
  feature or in the row order of `y`. Use the squared partial
  correlation of outcome and out-of-fold prediction given the design in
  the source cohort where the predictor was trained
  ([`partial_r2()`](https://chi-raag.github.io/predlimma/reference/partial_r2.md)).
  Required unless `select = FALSE`.

- select:

  Use predictions only for features above the break-even threshold. With
  `select = FALSE` and no `predictability`, every estimable feature with
  `n_j > p + 1` is assisted and no predictability trend is fitted; this
  loses power for features whose predictions are uninformative.

- trend:

  Fit the predictability trend in the prior, subject to `min_assisted`.

- abundance_trend:

  Fit a natural cubic spline trend in each feature's measured mean
  abundance (`rowMeans(y, na.rm = TRUE)`) in the variance prior,
  mirroring `limma::eBayes(..., trend = TRUE)`. Set to `FALSE` to omit
  the abundance trend.

- min_assisted:

  Minimum number of assisted features for fitting the predictability
  trend.

- z_cap:

  Cap on predictability in the trend covariate.

- conf_level:

  Confidence level of the intervals.

- contrast:

  Optional numeric contrast vector specifying an arbitrary linear
  combination `c^T beta` of columns of `design` (overrides `coef`). May
  be an unnamed vector of length `ncol(design)` or a named vector whose
  names match columns of `design` (unmentioned columns default to `0`).

## Value

A data frame of class `c("pred_limma_result", "data.frame")` with one
row per feature and these columns:

- `feature`, `estimate`, `std.error`, `statistic`, `df`, `p.value`;

- `adj.p.value`: Benjamini-Hochberg, with failed or unestimable tests
  counted as `p = 1`;

- `conf.low`, `conf.high`;

- `selected`: predictability above the feature's threshold (and
  `n_j > p + 1`), or `TRUE` for estimable features with `n_j > p + 1`
  when `select = FALSE`;

- `assisted`: the prediction was used, that is, the feature was selected
  and its prediction is not constant or collinear with the design in the
  observed measured samples;

- `slope`: the fitted prediction coefficient, 0 when not assisted.

Attributes record the prior df, the nominal selection threshold, whether
the predictability trend (`trend_fitted`) and abundance trend
(`abundance_trend_fitted`) were fitted, the sample sizes, and the
selected features that fell back to the measured-only test (`fallback`).
See
[pred_limma_result-methods](https://chi-raag.github.io/predlimma/reference/pred_limma_result-methods.md)
for compact [`print()`](https://rdrr.io/r/base/print.html) and
[`summary()`](https://rdrr.io/r/base/summary.html) methods.

## See also

[`variance_ratio_diagnostic()`](https://chi-raag.github.io/predlimma/reference/variance_ratio_diagnostic.md)
checks for unequal case/control variances, which make every
pooled-variance test (limma included) liberal when the smaller group is
the more variable one.
[pred_limma_result-methods](https://chi-raag.github.io/predlimma/reference/pred_limma_result-methods.md)
documents [`print()`](https://rdrr.io/r/base/print.html) and
[`summary()`](https://rdrr.io/r/base/summary.html).

## Examples

``` r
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
head(fit[order(fit$p.value), c("feature", "estimate", "p.value", "adj.p.value", "assisted")])
#>    feature estimate      p.value  adj.p.value assisted
#> 8  feat008 2.510008 5.906166e-08 8.859249e-06     TRUE
#> 7  feat007 3.451114 4.127748e-07 3.095811e-05     TRUE
#> 13 feat013 3.264691 1.372446e-06 6.862232e-05    FALSE
#> 20 feat020 2.126290 8.256292e-06 3.096109e-04     TRUE
#> 15 feat015 2.345893 1.673159e-05 5.019477e-04     TRUE
#> 4  feat004 1.817673 6.056297e-05 1.514074e-03     TRUE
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
