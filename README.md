# predlimma

predlimma runs prediction-assisted, limma-moderated tests for partially
measured omics cohorts.

Use it when a feature, such as a metabolite, is measured for only some
participants but an externally trained prediction of it exists for everyone.
`pred_limma()` tests a design coefficient, usually disease status, for every
feature:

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
- **Predictability-aware prior.** The prior's log scale trends with
  predictability when enough features are assisted.

`variance_ratio_diagnostic()` checks, before testing, whether unequal
case/control variances threaten pooled-variance tests (limma included).

The package is under development, alongside a methods paper.

## Installation

predlimma has been submitted to Bioconductor. Until it is accepted, install it
from R-universe, which serves binaries, or from GitHub:

``` r
install.packages("predlimma",
  repos = c("https://chi-raag.r-universe.dev", BiocManager::repositories())
)
# or
# install.packages("pak")
pak::pak("chi-raag/predlimma")
```

Both routes install limma and SummarizedExperiment from Bioconductor.

## Example

``` r
library(predlimma)
fit <- pred_limma(
  y,              # features x measured samples (named)
  predictions,    # features x all samples (named)
  design,         # all samples x design columns (named rows)
  coef = "disease",
  predictability = z  # required: source-cohort partial R^2, see partial_r2()
)
head(fit[order(fit$p.value), ])
variance_ratio_diagnostic(y, design[colnames(y), ], coef = "disease")
```

The same tests run on a `SummarizedExperiment` holding every participant,
with a `measured` assay (missing for participants who were not measured), a
`predicted` assay, the design variables in `colData()` and predictability in
`rowData()`:

``` r
fit <- pred_limma_se(se, ~ disease + age, coef = "disease")
```

See `vignette("predlimma")` for a worked example, including how to compute
predictability scores in the cohort where the predictor was trained.

A call with 1,000 features and 200 samples (20 to 100 measured) takes about
5–7 ms (R 4.6.1, limma 3.68.5, Apple M2).
