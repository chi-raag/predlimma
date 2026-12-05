# Changelog

## predlimma 1.0.0

- Release formatted for GitHub and R-universe accompanying the
  multi-omics methods manuscript (transcriptomics, proteomics bridging
  and metabolomics).
- [`pred_limma()`](https://chi-raag.github.io/predlimma/reference/pred_limma.md)
  now defaults to `abundance_trend = TRUE`, adding a natural cubic
  spline trend in measured mean abundance (`Amean`, mirroring
  `limma::eBayes(..., trend = TRUE)`) alongside the predictability
  trend, with a scale-relative guard for zero-inflated or mean-centered
  features. Set `abundance_trend = FALSE` to omit the abundance trend.
- Upgraded linear algebra, memory scaling, missing-value handling, and
  contrast support:
  - Replaced normal equations with pivoted QR factorization throughout,
    with a high-leverage guard (`1 - h_i <= 1e-12`) in the all-cohort
    HC2 covariance.
  - Added column-contiguous chunked BLAS projection across `N` samples
    for bounded memory at biobank scale (`N = 50,000, m = 3,000` in ~2.1
    s single-threaded) and zero-allocation finiteness checks.
  - Added native per-feature `NA` handling in `y` (fitting each feature
    on its observed measured samples `L_j` with feature-specific `n_j`,
    `d_j`, and threshold `1 / (n_j - p - 1)`) paired with exact
    inverse-trigamma weighted least-squares prior moments
    (`w_j = 1 / trigamma(d_j / 2)` and exact unbiased excess-variance
    denominator `sum(w_j * (1 - h_w,jj))`).
  - Added `contrast` argument accepting arbitrary unnamed length-`p` or
    named sparse linear contrasts (e.g., `c(grp2 = 1, grp1 = -1)`), and
    generalized the intercept check to any full-rank design whose column
    space spans the constant vector (including cell-means designs such
    as `~ 0 + group`).
- Added the built-in `predlimma_example` multi-omics dataset for
  runnable examples and vignettes, and compact S3
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) methods for
  `pred_limma_result` objects (subclassing `data.frame`).
- Streamlined dependencies for fast installation: removed
  Bioconductor-specific packaging metadata (`biocViews`, `BiocStyle`)
  and the `SummarizedExperiment` wrapper (`pred_limma_se()`), leaving
  only `limma`, `cli`, `splines` and `stats` as package imports.

## predlimma 0.0.0.9001

- [`pred_limma()`](https://chi-raag.github.io/predlimma/reference/pred_limma.md)
  no longer uses predictions that are constant, or collinear with the
  design, in the measured samples. The earlier guard let exact constants
  through on rounding error, which produced arbitrary slopes and could
  change the shared prior. Such features now get the measured-only test
  instead of `NA`, and a message reports how many fell back. Results are
  unchanged for all other inputs.
- [`pred_limma()`](https://chi-raag.github.io/predlimma/reference/pred_limma.md)
  gains a `selected` column and a `fallback` attribute; `assisted` now
  means the prediction was used.

## predlimma 0.0.0.9000

- [`pred_limma()`](https://chi-raag.github.io/predlimma/reference/pred_limma.md)
  now requires `predictability` unless `select = FALSE`, so features are
  no longer assisted silently when scores are missing.
- New
  [`pred_limma()`](https://chi-raag.github.io/predlimma/reference/pred_limma.md):
  prediction-assisted, limma-moderated tests with selective assistance
  and a predictability trend prior. Results match the Python reference
  implementation to 1e-8.
- New
  [`variance_ratio_diagnostic()`](https://chi-raag.github.io/predlimma/reference/variance_ratio_diagnostic.md)
  and
  [`understatement_factor()`](https://chi-raag.github.io/predlimma/reference/understatement_factor.md)
  check for unequal group variances before testing.
- New helpers
  [`selection_threshold()`](https://chi-raag.github.io/predlimma/reference/selection_threshold.md)
  and
  [`partial_r2()`](https://chi-raag.github.io/predlimma/reference/partial_r2.md).
