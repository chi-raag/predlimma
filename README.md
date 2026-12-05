# predlimma

[![R-CMD-check](https://github.com/chi-raag/predlimma/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/chi-raag/predlimma/actions/workflows/R-CMD-check.yaml)

predlimma runs prediction-assisted, limma-moderated differential testing for
partially measured multi-omics cohorts.

Use it when an expensive molecular assay—such as bulk RNA-seq, mass-spectrometry
proteomics or untargeted metabolomics—is measured for only some participants,
while an externally trained prediction or bridging assay (e.g., a targeted
landmark panel, legacy microarray, RPPA, cognate RNA-seq or microbiome profile)
exists for everyone. `pred_limma()` tests a design coefficient, usually disease
status, for every feature:

- **Estimator.** The double-sampling regression estimator: regress the
  measured outcome on the design and the prediction, then add back the
  prediction's coefficient estimated in all participants.
- **Variance moderation.** limma's empirical Bayes moderation of the residual
  variances, plus a full-cohort term for the population target.
- **Selective assistance.** Predictions are used only for features whose
  source-cohort predictability exceeds the variance break-even
  `1 / (n - p - 1)`, and whose predictions are not constant or collinear with
  the design in the measured samples. Other features get limma's
  measured-only test.
- **Trended variance prior.** The prior's log scale trends with measured
  mean abundance by default (like `limma-trend`) and with predictability when
  enough features are assisted.

- **Missing values and general contrasts.** Measured outcomes `y` may contain
  per-feature `NA`s (common in mass spectrometry), handled on each feature's
  observed subset with exact inverse-trigamma weighted empirical Bayes prior
  moments. Arbitrary linear contrasts (including cell-means designs such as
  `~ 0 + group`) are supported via the `contrast` argument.

`variance_ratio_diagnostic()` checks, before testing, whether unequal
case/control variances threaten pooled-variance tests (limma included).

## Installation

Install from GitHub (resolving the `limma` dependency automatically):

``` r
# install.packages("pak")
pak::pak("chi-raag/predlimma")

# or with remotes (requires limma installed):
# remotes::install_github("chi-raag/predlimma")
```

Or install precompiled binaries from R-universe:

``` r
install.packages(
  "predlimma",
  repos = c(
    "https://chi-raag.r-universe.dev",
    "https://bioc.r-universe.dev",
    "https://cloud.r-project.org"
  )
)
```

## Example

``` r
library(predlimma)
fit <- pred_limma(
  y,                  # features x measured samples (named)
  predictions,        # features x all samples (named)
  design,             # all samples x design columns (named rows)
  coef = "disease",
  predictability = z  # required: source-cohort partial R^2, see partial_r2()
)
head(fit[order(fit$p.value), ])
variance_ratio_diagnostic(y, design[colnames(y), ], coef = "disease")
```

See `vignette("predlimma")` for a worked example, including how to compute
out-of-fold predictability scores in the external cohort where the predictor
was trained.

## Performance

A call with 15,000 features and 500 samples (`n = 40` measured) takes about
0.079 s on a single thread (6 ms for 1,000 features), and a biobank-scale
call with 50,000 samples, 100 measured, and 3,000 features takes about 2.1 s
with 3.3 GB peak R heap (R 4.6.2, limma 3.68.5, Apple silicon).
