# predlimma 0.0.0.9000

* `pred_limma()` now requires `predictability` unless `select = FALSE`, so
  features are no longer assisted silently when scores are missing.
* New `pred_limma()`: prediction-assisted, limma-moderated tests with
  selective assistance and a predictability trend prior. Results match the
  Python reference implementation to 1e-8.
* New `variance_ratio_diagnostic()` and `understatement_factor()` check for
  unequal group variances before testing.
* New helpers `selection_threshold()` and `partial_r2()`.
