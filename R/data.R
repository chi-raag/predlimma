#' Simulated partially profiled multi-omics example dataset
#'
#' A lightweight synthetic cohort with 150 molecular features and 200
#' participants (100 cases, 100 controls), where target outcomes `y` are
#' measured on a balanced subset of 30 participants (15 cases, 15 controls) and
#' externally trained `predictions` are available for all 200 participants.
#' Features span four predictability tiers (partial \eqn{\rho \in \{0, 0.25, 0.50, 0.75\}})
#' with a negative mean--variance trend across baseline abundance; the first 20
#' features (`feat001`--`feat020`) are truly differentially abundant.
#'
#' @format A named list with five elements:
#' \describe{
#'   \item{y}{Numeric matrix (`150 x 30`) of measured target outcomes
#'     (features in rows, measured samples in columns).}
#'   \item{predictions}{Numeric matrix (`150 x 200`) of externally generated
#'     predictions for the same features across all 200 participants.}
#'   \item{design}{Numeric design matrix (`200 x 3`) with columns `intercept`,
#'     `disease` (0/1), and `age`, with row names matching `colnames(predictions)`.}
#'   \item{predictability}{Named numeric vector (length 150) of out-of-fold
#'     partial \eqn{R^2} scores estimated on a disjoint 150-participant source
#'     cohort via [partial_r2()].}
#'   \item{truth}{Named logical vector (length 150) marking the 20 simulated
#'     differentially abundant features (`TRUE` for `feat001`--`feat020`).}
#' }
#'
#' @source Simulated in `data-raw/predlimma_example.R`.
#' @examples
#' str(predlimma_example, max.level = 1)
#' fit <- pred_limma(
#'   y = predlimma_example$y,
#'   predictions = predlimma_example$predictions,
#'   design = predlimma_example$design,
#'   coef = "disease",
#'   predictability = predlimma_example$predictability
#' )
#' fit
#' summary(fit)
"predlimma_example"
