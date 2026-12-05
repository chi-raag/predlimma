# Check for unequal case/control variances before testing

Pooled-variance tests
([`pred_limma()`](https://chi-raag.github.io/predlimma/reference/pred_limma.md)
and limma) are anti-conservative when the smaller measured group is the
more variable one. This diagnostic estimates one case/control variance
ratio across features with
[`limma::arrayWeights()`](https://rdrr.io/pkg/limma/man/arrayWeights.html)
(`var.group` set to the disease column). It then reports the factor by
which a pooled analysis understates the variance of the disease
contrast; see
[`understatement_factor()`](https://chi-raag.github.io/predlimma/reference/understatement_factor.md).

## Usage

``` r
variance_ratio_diagnostic(y, design, coef = 2, threshold = 1.1)
```

## Arguments

- y:

  Numeric matrix of measured outcomes, features in rows and measured
  samples in columns.

- design:

  Design matrix for the measured samples, one row per column of `y`,
  including a 0/1 disease column.

- coef:

  The disease column of `design`, by name or position.

- threshold:

  Understatement factor above which `warning` is `TRUE`.

## Value

A one-row data frame with these columns:

- `n_case` and `n_control`;

- `variance_ratio`: case over control;

- `understatement`: the factor;

- `warning`.

## Examples

``` r
set.seed(3)
disease <- rep(c(1, 0), c(12, 28))
design <- cbind(1, disease)
y <- matrix(rnorm(200 * 40), 200) %*% diag(ifelse(disease == 1, 2, 1))
variance_ratio_diagnostic(y, design, coef = 2)
#>   n_case n_control variance_ratio understatement warning
#> 1     12        28        3.69924       1.622058    TRUE
```
