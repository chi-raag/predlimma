# predlimma 0.99.0

* Prepared for submission to Bioconductor.
* New `pred_limma_se()`: the same tests from a `SummarizedExperiment` holding
  every participant, with a measured assay (missing for participants who were
  not measured), a predicted assay, the design variables in `colData()` and
  predictability scores in `rowData()`. It returns exactly what `pred_limma()`
  returns for the same data.
* The vignette uses BiocStyle and shows the `SummarizedExperiment` interface.

# predlimma 0.0.0.9001

* `pred_limma()` no longer uses predictions that are constant, or collinear
  with the design, in the measured samples. The earlier guard let exact
  constants through on rounding error, which produced arbitrary slopes and
  could change the shared prior. Such features now get the measured-only test
  instead of `NA`, and a message reports how many fell back. Results are
  unchanged for all other inputs.
* `pred_limma()` gains a `selected` column and a `fallback` attribute;
  `assisted` now means the prediction was used.

# predlimma 0.0.0.9000

* `pred_limma()` now requires `predictability` unless `select = FALSE`, so
  features are no longer assisted silently when scores are missing.
* New `pred_limma()`: prediction-assisted, limma-moderated tests with
  selective assistance and a predictability trend prior. Results match the
  Python reference implementation to 1e-8.
* New `variance_ratio_diagnostic()` and `understatement_factor()` check for
  unequal group variances before testing.
* New helpers `selection_threshold()` and `partial_r2()`.
