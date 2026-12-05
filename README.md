# predlimma

<!-- badges: start -->
[![R-CMD-check](https://github.com/chi-raag/predlimma/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/chi-raag/predlimma/actions/workflows/R-CMD-check.yaml)
[![pkgdown](https://github.com/chi-raag/predlimma/actions/workflows/pkgdown.yaml/badge.svg)](https://chi-raag.github.io/predlimma/)
<!-- badges: end -->

`predlimma` runs prediction-assisted, `limma`-moderated differential testing for
partially profiled multi-omics cohorts.

Use it when an expensive molecular assay — such as bulk RNA-seq,
mass-spectrometry proteomics, or untargeted metabolomics — is measured on a
subset of participants ($n$), while an externally trained prediction or bridging
assay (e.g., a targeted landmark gene panel, legacy microarray, RPPA, cognate
RNA-seq, or microbiome profile) is available for the full cohort ($N > n$).
`pred_limma()` tests a design coefficient or arbitrary linear contrast for every
feature:

- **Double-sampling regression estimator.** Regresses each measured outcome on
  the design matrix and the prediction, then adds back the prediction contrast
  estimated across all $N$ participants (invariant to cross-platform scale and
  intercept offsets, and native to balanced case--control subsampling).
- **Joint empirical Bayes variance moderation.** Moderates residual variances
  across features with a prior log-scale trended jointly on measured mean
  abundance (matching `limma-trend`) and source predictability, plus an
  all-cohort HC2 variance component for the population target.
- **Selective assistance.** Uses predictions only when source-cohort
  predictability exceeds the exact finite-sample break-even `1 / (n - p - 1)`
  and measured predictions are non-constant and non-collinear with the design;
  other features revert automatically to `limma-trend`.
- **Missing values and general contrasts.** Supports per-feature `NA`s in `y`
  with exact inverse-trigamma weighted prior moments, and arbitrary linear
  contrasts (including cell-means designs such as `~ 0 + group`) via `contrast`.
- **Pre-analysis diagnostic.** `variance_ratio_diagnostic()` checks before
  testing whether unequal group variances threaten pooled-variance tests
  (`limma` included).

Full documentation and tutorials are hosted at
<https://chi-raag.github.io/predlimma/>.

## Installation

Install from GitHub (resolving the `limma` Bioconductor dependency
automatically):

```r
# install.packages("pak")
pak::pak("chi-raag/predlimma")

# or with remotes (requires limma installed):
# remotes::install_github("chi-raag/predlimma")
```

Or install precompiled binaries from R-universe:

```r
install.packages(
  "predlimma",
  repos = c(
    "https://chi-raag.r-universe.dev",
    "https://bioc.r-universe.dev",
    "https://cloud.r-project.org"
  )
)
```

## Quick start

`predlimma` ships with a small simulated multi-omics dataset
(`predlimma_example`: 150 features, 30 measured and 170 unmeasured participants,
20 truly differential features) so you can run a complete workflow immediately:

```r
library(predlimma)

# 1. Check whether unequal group variances threaten pooled-variance testing
variance_ratio_diagnostic(
  y = predlimma_example$y,
  design = predlimma_example$design[colnames(predlimma_example$y), ],
  coef = "disease"
)
#>   n_case n_control variance_ratio understatement warning
#> 1     15        15       0.979929              1   FALSE

# 2. Run prediction-assisted moderated testing
fit <- pred_limma(
  y = predlimma_example$y,
  predictions = predlimma_example$predictions,
  design = predlimma_example$design,
  coef = "disease",
  predictability = predlimma_example$predictability
)

# Compact print surfaces assistance and empirical Bayes metadata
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

# Top differentially abundant features (standard data.frame subsetting)
head(fit[order(fit$p.value), c(
  "feature", "estimate", "std.error", "p.value", "adj.p.value", "assisted"
)])
#>    feature estimate std.error      p.value  adj.p.value assisted
#> 8  feat008 2.510008 0.4387237 5.906166e-08 8.859249e-06     TRUE
#> 7  feat007 3.451114 0.6503279 4.127748e-07 3.095811e-05     TRUE
#> 13 feat013 3.264691 0.6478828 1.372446e-06 6.862232e-05    FALSE
#> 20 feat020 2.126290 0.4597117 8.256292e-06 3.096109e-04     TRUE
#> 15 feat015 2.345893 0.5265821 1.673159e-05 5.019477e-04     TRUE
#> 4  feat004 1.817673 0.4398228 6.056297e-05 1.514074e-03     TRUE

# 3. Summarize assistance, empirical Bayes prior, and BH discoveries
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

Because `fit` inherits directly from `data.frame`, it plugs straight into base
R, `dplyr`, and `ggplot2` pipelines. See `vignette("predlimma")` for worked
examples covering out-of-fold predictability estimation (`partial_r2()`),
cell-means multi-group contrasts, and per-feature `NA` handling.

## Performance

A single-threaded call with 15,000 features and 500 samples (`n = 40` measured)
runs in ~0.079 s (6 ms for 1,000 features), and a biobank-scale call with
50,000 samples, 100 measured, and 3,000 features runs in ~2.1 s with 3.3 GB
peak R heap (R 4.6.2, limma 3.68.5, Apple silicon).

## Citation

If you use `predlimma` in published work, please cite it via:

```r
citation("predlimma")
```
