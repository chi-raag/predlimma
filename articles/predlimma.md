# Getting started with predlimma

In many multi-omics cohorts an expensive measurement (such as bulk
RNA-seq, mass-spectrometry proteomics or untargeted metabolomics) is
available for only some participants, while a cheaper or bridging assay
(such as a targeted landmark gene panel, legacy microarray, RPPA,
cognate RNA-seq or microbiome profile) is available for everyone. A
model trained in another cohort can predict the expensive measurement
from the cheaper one.
[`pred_limma()`](https://chi-raag.github.io/predlimma/reference/pred_limma.md)
uses those predictions to test differences between groups more
efficiently. In our evaluations across transcriptomics, proteomics and
metabolomics, its false discovery rate was not inflated where an
ordinary `limma-trend` analysis of the measured participants was not. It
shares limma’s assumptions, listed at the end.

``` r

library(predlimma)
```

## Simulated example

The simulation has 200 participants (half cases), an age covariate and
150 molecular features. A prediction is available for everyone; it
captures part of each feature’s variation, more for some features than
others. Twenty features differ between groups. Only 30 participants have
measured target profiles.

``` r

set.seed(2026)
n_total <- 200
n_features <- 150
ids <- sprintf("p%03d", seq_len(n_total))
features <- sprintf("feat%03d", seq_len(n_features))
disease <- rep(0:1, length.out = n_total)
age <- rnorm(n_total)
design <- cbind(intercept = 1, disease = disease, age = age)
rownames(design) <- ids

rho <- rep(c(0, 0.25, 0.5, 0.75), length.out = n_features)
effect <- ifelse(seq_len(n_features) <= 20, 1, 0)
simulate <- function(n, disease, age) {
  latent <- matrix(rnorm(n_features * n), n_features)
  noise <- matrix(rnorm(n_features * n), n_features)
  outcome <- outer(effect, disease) + outer(rep(0.3, n_features), age) +
    rho * latent + sqrt(1 - rho^2) * noise
  prediction <- outer(rep(0.6, n_features), disease) + latent
  list(outcome = outcome, prediction = prediction)
}
target <- simulate(n_total, disease, age)
dimnames(target$outcome) <- dimnames(target$prediction) <- list(features, ids)

measured <- c(sample(ids[disease == 1], 15), sample(ids[disease == 0], 15))
y <- target$outcome[, measured]
```

## Predictability from the source cohort

Prediction assistance pays off only for features that the predictor
actually predicts, once disease and covariates are accounted for.
Measure this in the cohort where the predictor was trained, using
out-of-fold predictions, with
[`partial_r2()`](https://chi-raag.github.io/predlimma/reference/partial_r2.md).
A source cohort of 150 participants is simulated here.

``` r

source_disease <- rep(0:1, length.out = 150)
source_age <- rnorm(150)
source <- simulate(150, source_disease, source_age)
z <- partial_r2(
  source$outcome, source$prediction,
  cbind(1, source_disease, source_age)
)
names(z) <- features
summary(z)
#>      Min.   1st Qu.    Median      Mean   3rd Qu.      Max. 
#> 3.580e-06 1.850e-02 1.507e-01 2.148e-01 3.313e-01 6.563e-01
```

## Testing

``` r

fit <- pred_limma(y, target$prediction, design,
  coef = "disease", predictability = z
)
head(fit[order(fit$p.value), c(
  "feature", "estimate", "std.error", "p.value",
  "adj.p.value", "assisted"
)])
#>    feature estimate std.error      p.value  adj.p.value assisted
#> 12 feat012 1.543321 0.2800731 1.401864e-07 2.102796e-05     TRUE
#> 1  feat001 1.854448 0.3712659 1.517096e-06 8.124010e-05    FALSE
#> 4  feat004 1.399031 0.2808839 1.624802e-06 8.124010e-05     TRUE
#> 3  feat003 1.325400 0.3507233 2.216824e-04 8.313091e-03     TRUE
#> 10 feat010 1.465009 0.4263771 7.521738e-04 2.256521e-02     TRUE
#> 14 feat014 1.222859 0.3655879 1.025200e-03 2.563000e-02     TRUE
```

Predictions are used only where predictability exceeds the variance
break-even `1 / (n - p - 1)`; other features get the measured-only limma
model. By default (`abundance_trend = TRUE`), the empirical Bayes
variance prior also includes a natural cubic spline trend in each
feature’s measured mean abundance (mirroring
`limma::eBayes(..., trend = TRUE)`), alongside the predictability trend
when at least `min_assisted` features are assisted.

A selected feature also gets the measured-only model when its prediction
is constant, or collinear with the design, in the measured participants.
Sparse learners often produce such predictions: a penalized model that
selects no predictors returns a constant.
[`pred_limma()`](https://chi-raag.github.io/predlimma/reference/pred_limma.md)
reports how many features fell back, and `selected` but not `assisted`
identifies them in the result.

## Where predictability scores come from

`predictability` is required: it decides which features use their
predictions. Compute it once, in the cohort where the predictor was
trained, and never from the cohort being tested.

1.  Obtain out-of-fold predictions for the training cohort. Use
    cross-validation with the same learner and preprocessing, so that no
    sample’s prediction comes from a model that saw its outcome.
2.  Pass the outcomes, these out-of-fold predictions and the training
    cohort’s design to
    [`partial_r2()`](https://chi-raag.github.io/predlimma/reference/partial_r2.md).
    The design should include its own disease and covariate columns.

Scores computed this way describe the source cohort. When predictions
carry over poorly to a new cohort, the gain shrinks. Different
populations, sample processing or assay platforms can cause this. Under
the working model below, the test’s error rate does not depend on how
good the predictions are. `select = FALSE` assists every feature without
scores, which costs power where predictions are uninformative.

``` r

c(threshold = attr(fit, "threshold"), assisted = sum(fit$assisted))
#>    threshold     assisted 
#>   0.03846154 103.00000000
```

Compare discoveries with ordinary limma on the same 30 participants, at
a false discovery rate of 10%:

``` r

limma_fit <- limma::eBayes(limma::lmFit(y, design[measured, ]))
limma_q <- stats::p.adjust(limma_fit$p.value[, "disease"], "BH")
truth <- effect != 0
c(
  limma_true = sum(limma_q <= 0.1 & truth),
  limma_false = sum(limma_q <= 0.1 & !truth),
  predlimma_true = sum(fit$adj.p.value <= 0.1 & truth),
  predlimma_false = sum(fit$adj.p.value <= 0.1 & !truth)
)
#>      limma_true     limma_false  predlimma_true predlimma_false 
#>              11               1              14               0
```

## Checking for unequal group variances

Every pooled-variance test, limma included, understates uncertainty when
the smaller measured group is the more variable one. Check this before
testing:

``` r

variance_ratio_diagnostic(y, design[measured, ], coef = "disease")
#>   n_case n_control variance_ratio understatement warning
#> 1     15        15       1.022448              1   FALSE
```

The `understatement` column is the factor by which a pooled analysis
understates the variance of the disease contrast. It equals 1 when the
measured groups have equal sizes, so measuring equal numbers of cases
and controls protects pooled tests. Values above about 1.1 call for
caution.

## Multi-group contrasts and missing measurements

[`pred_limma()`](https://chi-raag.github.io/predlimma/reference/pred_limma.md)
supports any full-rank design matrix whose column space spans the
intercept (including cell-means parameterizations such as
`~ 0 + group + age`) and handles per-feature missing values (`NA`) in
`y`, which are common in mass-spectrometry proteomics and metabolomics.

### Testing a linear contrast on a cell-means design

Here we simulate a three-group cohort (`grp0`, `grp1`, `grp2`) adjusted
for `age`, where the first 20 features differ between `grp2` and `grp1`.
Passing a named sparse `contrast` vector tests `grp2 - grp1` directly
(unspecified columns default to `0`):

``` r

set.seed(2027)
n_tot3 <- 240
n_feat3 <- 120
ids3 <- sprintf("s%03d", seq_len(n_tot3))
feats3 <- sprintf("prot%03d", seq_len(n_feat3))
group <- factor(rep(c("grp0", "grp1", "grp2"), each = n_tot3 / 3))
age3 <- rnorm(n_tot3)
design3 <- model.matrix(~ 0 + group + age3)
colnames(design3) <- c("grp0", "grp1", "grp2", "age")
rownames(design3) <- ids3

rho3 <- rep(c(0, 0.3, 0.6, 0.8), length.out = n_feat3)
eff21 <- ifelse(seq_len(n_feat3) <= 20, 1.0, 0)
sim3 <- function(g, a) {
  n <- length(g)
  u <- matrix(rnorm(n_feat3 * n), n_feat3, n)
  e <- matrix(rnorm(n_feat3 * n), n_feat3, n)
  y <- outer(rep(0.5, n_feat3), as.numeric(g == "grp0")) +
    outer(eff21, as.numeric(g == "grp2")) +
    outer(rep(0.3, n_feat3), a) +
    rho3 * u + sqrt(1 - rho3^2) * e
  f <- outer(rep(0.5, n_feat3), as.numeric(g == "grp0")) +
    outer(rep(0.4, n_feat3), as.numeric(g == "grp2")) +
    u
  list(y = y, f = f)
}

src_g <- factor(rep(c("grp0", "grp1", "grp2"), each = 50))
src_a <- rnorm(150)
src3 <- sim3(src_g, src_a)
z3 <- partial_r2(src3$y, src3$f, model.matrix(~ 0 + src_g + src_a))
names(z3) <- feats3

tgt3 <- sim3(group, age3)
dimnames(tgt3$y) <- dimnames(tgt3$f) <- list(feats3, ids3)
meas3 <- unlist(lapply(levels(group), function(lv) sample(ids3[group == lv], 15)))
y3 <- tgt3$y[, meas3]

fit_con <- pred_limma(
  y3, tgt3$f, design3,
  contrast = c(grp2 = 1, grp1 = -1),
  predictability = z3
)
head(fit_con[order(fit_con$p.value), c(
  "feature", "estimate", "std.error", "df", "p.value", "adj.p.value", "assisted"
)])
#>    feature estimate std.error       df      p.value  adj.p.value assisted
#> 19 prot019 1.474196 0.3199227 2452.945 4.274200e-06 0.0005129039     TRUE
#> 16 prot016 1.257037 0.2819653 2452.945 8.639831e-06 0.0005183898     TRUE
#> 7  prot007 1.389126 0.3221504 2452.945 1.681481e-05 0.0006725922     TRUE
#> 15 prot015 1.294147 0.3050100 2452.945 2.287751e-05 0.0006863254     TRUE
#> 3  prot003 1.196249 0.2951515 2452.945 5.213842e-05 0.0012513221     TRUE
#> 12 prot012 1.010134 0.2682410 2452.945 1.699379e-04 0.0033987588     TRUE
```

### Native per-feature `NA` handling in `y`

When measured outcomes contain per-feature missing values (`NA`), each
feature with missing entries is fitted on its observed measured samples
while retaining the full-cohort prediction contrast and exact
inverse-trigamma weighted prior moments across feature-varying degrees
of freedom. Complete features continue to use the vectorized QR path:

``` r

y3_na <- y3
miss_rows <- (seq_len(nrow(y3_na)) %% 2L) == 0L
na_mat <- matrix(runif(sum(miss_rows) * ncol(y3_na)) < 0.20, sum(miss_rows), ncol(y3_na))
y3_na[miss_rows, ][na_mat] <- NA

fit_na <- pred_limma(
  y3_na, tgt3$f, design3,
  contrast = c(grp2 = 1, grp1 = -1),
  predictability = z3
)
c(
  complete_features = sum(rowSums(is.na(y3_na)) == 0),
  partial_features = sum(rowSums(is.na(y3_na)) > 0),
  assisted = sum(fit_na$assisted),
  df_min = round(min(fit_na$df, na.rm = TRUE), 1),
  df_max = round(max(fit_na$df, na.rm = TRUE), 1)
)
#> complete_features  partial_features          assisted            df_min 
#>                60                60                87              1632 
#>            df_max 
#>              1648
head(fit_na[order(fit_na$p.value), c(
  "feature", "estimate", "std.error", "df", "p.value", "adj.p.value", "assisted"
)])
#>    feature estimate std.error       df      p.value  adj.p.value assisted
#> 19 prot019 1.474196 0.3266257 1646.955 6.831706e-06 0.0008198047     TRUE
#> 16 prot016 1.350514 0.3116476 1637.955 1.557034e-05 0.0008708932     TRUE
#> 15 prot015 1.294147 0.3039195 1646.955 2.177233e-05 0.0008708932     TRUE
#> 7  prot007 1.389126 0.3319036 1646.955 2.997828e-05 0.0008993483     TRUE
#> 3  prot003 1.196249 0.2935623 1646.955 4.821597e-05 0.0011571832     TRUE
#> 11 prot011 1.054661 0.3094798 1646.955 6.705390e-04 0.0134107804     TRUE
```

## Assumptions

- The predictor was trained on other samples and never saw these
  outcomes.
- Measured participants are a simple random subset of the cohort. If
  inclusion depends on disease group or covariates, as in the example
  above, the linear model must also be correctly specified; inclusion
  must never depend on the unmeasured outcome.
- Like limma, the test assumes equal residual variances across samples,
  given the design and the prediction.

## Session information

``` r

sessionInfo()
#> R version 4.6.2 (2026-10-29)
#> Platform: x86_64-pc-linux-gnu
#> Running under: Ubuntu 26.04.1 LTS
#> 
#> Matrix products: default
#> BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
#> LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0
#> 
#> locale:
#>  [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
#>  [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
#>  [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
#> [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   
#> 
#> time zone: UTC
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats     graphics  grDevices utils     datasets  methods   base     
#> 
#> other attached packages:
#> [1] predlimma_1.0.0
#> 
#> loaded via a namespace (and not attached):
#>  [1] cli_3.6.6         knitr_1.52        rlang_1.3.0       xfun_0.63        
#>  [5] otel_0.3.0        textshaping_1.1.0 jsonlite_2.0.0    statmod_1.5.2    
#>  [9] htmltools_0.5.9   ragg_1.5.2        sass_0.5.0        rmarkdown_2.32   
#> [13] evaluate_1.0.5    jquerylib_0.1.4   fastmap_1.2.0     yaml_2.3.12      
#> [17] lifecycle_1.0.5   compiler_4.6.2    fs_2.1.0          limma_3.68.5     
#> [21] systemfonts_1.3.5 digest_0.6.39     R6_2.6.1          splines_4.6.2    
#> [25] bslib_0.12.0      tools_4.6.2       pkgdown_2.2.1     cachem_1.1.0     
#> [29] desc_1.4.3
```
