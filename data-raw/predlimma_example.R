# Generates the built-in `predlimma_example` dataset shipped in data/.
# Run from the rpkg/predlimma package root:
#   Rscript data-raw/predlimma_example.R

set.seed(2026)

n_total <- 200L
n_features <- 150L
ids <- sprintf("s%03d", seq_len(n_total))
features <- sprintf("feat%03d", seq_len(n_features))

disease <- rep(0:1, length.out = n_total)
age <- round(rnorm(n_total), 4)
design <- cbind(intercept = 1, disease = disease, age = age)
rownames(design) <- ids

rho <- rep(c(0, 0.25, 0.50, 0.75), length.out = n_features)
# Smooth baseline abundance & negative mean-variance trend (as in expression/MS assays)
base_mean <- seq(2, 10, length.out = n_features)
feat_sd <- exp(0.6 - 0.14 * (base_mean - 2))
effect <- ifelse(seq_len(n_features) <= 20L, 0.9 * feat_sd, 0)

simulate_cohort <- function(n, dis, ag) {
  latent <- matrix(rnorm(n_features * n), n_features, n)
  noise <- matrix(rnorm(n_features * n), n_features, n)
  resid_part <- feat_sd * (rho * latent + sqrt(1 - rho^2) * noise)
  outcome <- base_mean + outer(effect, dis) + outer(0.25 * feat_sd, ag) + resid_part
  prediction <- base_mean + outer(0.5 * feat_sd, dis) + feat_sd * latent
  list(outcome = round(outcome, 4), prediction = round(prediction, 4))
}

# Disjoint external source cohort for out-of-fold predictability scores
src_n <- 150L
src_disease <- rep(0:1, length.out = src_n)
src_age <- round(rnorm(src_n), 4)
src <- simulate_cohort(src_n, src_disease, src_age)
src_design <- cbind(intercept = 1, disease = src_disease, age = src_age)

# Compute partial R^2 using package formula directly so script is standalone
qr_src <- qr(src_design)
q_src <- qr.Q(qr_src)
y_res <- src$outcome - tcrossprod(src$outcome %*% q_src, q_src)
f_res <- src$prediction - tcrossprod(src$prediction %*% q_src, q_src)
num <- rowSums(y_res * f_res)^2
den <- rowSums(y_res * y_res) * rowSums(f_res * f_res)
predictability <- ifelse(den > 0, round(pmin(pmax(num / den, 0), 1), 4), 0)
names(predictability) <- features

# Target cohort: balanced 15 cases + 15 controls measured out of 200 total
tgt <- simulate_cohort(n_total, disease, age)
dimnames(tgt$outcome) <- dimnames(tgt$prediction) <- list(features, ids)
measured <- c(sample(ids[disease == 1], 15L), sample(ids[disease == 0], 15L))
y <- tgt$outcome[, measured, drop = FALSE]

truth <- effect != 0
names(truth) <- features

predlimma_example <- list(
  y = y,
  predictions = tgt$prediction,
  design = design,
  predictability = predictability,
  truth = truth
)

dir.create("data", showWarnings = FALSE)
save(predlimma_example, file = "data/predlimma_example.rda", compress = "xz")
message("Saved data/predlimma_example.rda (", file.size("data/predlimma_example.rda"), " bytes)")
