# ============================================================
# METHOD 3: OUTCOME-GUIDED PRINCIPAL COMPONENT REGRESSION (CORRECTED)
# ============================================================
# Append after the original preprocessing and basic PCA or after
# Methods 1 and 2. uses only the original PCA objects,
# does not modify them, and writes to its own results directory.
#
# Question: which nutritional PCA patterns are informative about
# hs-CRP, irrespective of how much biomarker variance they explain?
#
# Required original objects:
# final_scaled, pca, pca_scores, complete_log, crp_var,
# carotenoid_vars, final_nutrient_vars.
#
# Primary: cross-validated subset selection from PC1-PC8.
# Sensitivity: LASSO with cross-validated penalty.
# Compare against dominant PCs, secondary PCs and all PCs.
# No selected PC labels or results are hard-coded.
# This file replaces the earlier Method3_complete.R appendix.
# No demographic covariates or survey weights are used.
# ============================================================

# 1. INPUTS AND PARAMETERS
# Install: install.packages("glmnet")
if (!requireNamespace("glmnet", quietly = TRUE)) {
  stop("Install glmnet before running Method 3: install.packages('glmnet')")
}
m3_required <- c("final_scaled", "pca", "pca_scores", "complete_log",
                 "crp_var", "carotenoid_vars", "final_nutrient_vars")
m3_missing <- m3_required[!vapply(m3_required, exists, logical(1), inherits = TRUE)]
if (length(m3_missing)) stop("Run basic PCA first. Missing: ", paste(m3_missing, collapse = ", "))

#### Setting directory

m3_dir <- if (restrict_crp) "method3_outputs_restricted" else "method3_outputs"
dir.create(m3_dir, showWarnings = FALSE)


m3_X <- as.matrix(final_scaled)

stopifnot(
  nrow(m3_X) == nrow(complete),
  nrow(m3_X) == nrow(complete_log)
)

if (restrict_crp) {
  stopifnot(all(complete$LBXHSCRP <= 10))
} else {
  stopifnot(any(complete$LBXHSCRP > 10))
}


m3_T <- as.matrix(pca_scores)
m3_y <- complete_log[[crp_var]] 
m3_n <- nrow(m3_X)
m3_p <- ncol(m3_T)
m3_names <- colnames(m3_T)
stopifnot(m3_p == 8L, m3_n >= 100L,
          nrow(m3_T) == m3_n, length(m3_y) == m3_n,
          identical(rownames(final_scaled), rownames(complete_log)),
          identical(rownames(pca_scores), rownames(complete_log)),
          identical(colnames(m3_X), rownames(pca$rotation)),
          identical(m3_names, colnames(pca$rotation)),
          all(is.finite(m3_X)), all(is.finite(m3_T)), all(is.finite(m3_y)))

m3_seed <- 123L
m3_train_fraction <- 0.70
m3_K <- 10L # inner CV folds, training cohort only
set.seed(m3_seed)
m3_train <- sort(sample.int(m3_n, floor(m3_train_fraction * m3_n)))
m3_test <- setdiff(seq_len(m3_n), m3_train)
m3_fold <- sample(rep(seq_len(m3_K), length.out = length(m3_train)))
write.csv(data.frame(Row = seq_len(m3_n),
                     Original_row = rownames(complete_log),
                     Split = ifelse(seq_len(m3_n) %in% m3_train, "Training", "Test")),
          file.path(m3_dir, "train_test_split.csv"), row.names = FALSE)
write.csv(data.frame(Row = m3_train, Fold = m3_fold),
          file.path(m3_dir, "cv_fold_assignments.csv"), row.names = FALSE)

# 2. PREPROCESSING AND PCA
# Input is the original log-complete biomarker data, not full-cohort
# standardized data. Re-estimate carotenoid scaling, the combined
# carotenoid score, nutrient scaling, PCA and PC score standardization
# using only the fitting observations. Apply their transformations
# to held-out observations without re-estimating any parameters.
m3_pipeline <- function(train, test) {
  car_tr <- as.matrix(complete_log[train, carotenoid_vars, drop = FALSE])
  car_mu <- colMeans(car_tr)
  car_sd <- apply(car_tr, 2, sd)
  if (any(!is.finite(car_sd) | car_sd <= 0)) stop("Invalid carotenoid SD.")
  transform <- function(rows) {
    car <- scale(as.matrix(complete_log[rows, carotenoid_vars, drop = FALSE]),
                 center = car_mu, scale = car_sd)
    x <- cbind(as.matrix(complete_log[rows, final_nutrient_vars, drop = FALSE]),
               Carotenoid_score = rowMeans(car))
    x[, colnames(m3_X), drop = FALSE]
  }
  x_tr <- transform(train)
  x_te <- transform(test)
  x_mu <- colMeans(x_tr)
  x_sd <- apply(x_tr, 2, sd)
  if (any(!is.finite(x_sd) | x_sd <= 0)) stop("Invalid nutrient SD.")
  x_tr <- scale(x_tr, center = x_mu, scale = x_sd)
  x_te <- scale(x_te, center = x_mu, scale = x_sd)

  # Important: scale() adds scaled:center and scaled:scale attributes.
  # prcomp() may retain these even when center=FALSE, scale.=FALSE.
  # Consequently predict.prcomp() can apply scaling a second time.
  # Remove these metadata attributes and project directly, since both
  # matrices have ALREADY been standardized using training parameters.
  attr(x_tr, "scaled:center") <- NULL
  attr(x_tr, "scaled:scale") <- NULL
  attr(x_te, "scaled:center") <- NULL
  attr(x_te, "scaled:scale") <- NULL
  fit <- prcomp(x_tr, center = FALSE, scale. = FALSE)
  stopifnot(isFALSE(fit$center), isFALSE(fit$scale),
            max(abs(colMeans(x_tr))) < 1e-7,
            max(abs(apply(x_tr, 2, sd) - 1)) < 1e-7)
  t_tr <- x_tr %*% fit$rotation
  t_te <- x_te %*% fit$rotation
  stopifnot(max(abs(t_tr - fit$x)) < 1e-7,
            all(is.finite(t_te)))
  t_mu <- colMeans(t_tr)
  t_sd <- apply(t_tr, 2, sd)
  if (any(!is.finite(t_sd) | t_sd <= 1e-8)) stop("Near-zero PC variance.")
  list(fit = fit,
       Z_train = scale(t_tr, center = t_mu, scale = t_sd),
       Z_test = scale(t_te, center = t_mu, scale = t_sd),
       X_train = x_tr, X_test = x_te, pc_sd = t_sd, pc_center = t_mu,
       nutrient_center = x_mu, nutrient_sd = x_sd,
       carotenoid_center = car_mu, carotenoid_sd = car_sd)
}

# Independent preprocessing/prediction check. Full-rank PCR with
# all eight PCs must reproduce direct linear regression on the eight
# standardized biomarkers, on BOTH training and held-out observations.
# This check uses no validation/test outcomes and catches the previous
# double-standardization error before any model selection takes place.
m3_check_projection <- function(pipe, y_training, partition) {
  A_x <- cbind(Intercept = 1, pipe$X_train)
  B_x <- cbind(Intercept = 1, pipe$X_test)
  A_pc <- cbind(Intercept = 1, pipe$Z_train)
  B_pc <- cbind(Intercept = 1, pipe$Z_test)
  b_x <- lm.fit(A_x, y_training)$coefficients
  b_pc <- lm.fit(A_pc, y_training)$coefficients
  d_train <- max(abs(as.numeric(A_x %*% b_x - A_pc %*% b_pc)))
  d_heldout <- max(abs(as.numeric(B_x %*% b_x - B_pc %*% b_pc)))
  stopifnot(is.finite(d_train), is.finite(d_heldout),
            d_train < 1e-7, d_heldout < 1e-7)
  data.frame(Partition = partition,
             Max_train_prediction_difference = d_train,
             Max_heldout_prediction_difference = d_heldout,
             Max_abs_heldout_PC_mean = max(abs(colMeans(pipe$Z_test))),
             Check_passed = TRUE)
}

# Helpers: prediction from a fixed subset, including intercept-only.
m3_fit_ols <- function(z, y, ids) {
  d <- data.frame(log_hsCRP = y)
  if (length(ids)) d <- cbind(d, as.data.frame(z[, ids, drop = FALSE]))
  f <- if (length(ids)) reformulate(colnames(z)[ids], response = "log_hsCRP") else log_hsCRP ~ 1
  lm(f, data = d)
}
m3_predict_ols <- function(fit, z) {
  as.numeric(predict(fit, newdata = as.data.frame(z)))
}

# 3. CROSS-VALIDATED OUTCOME-GUIDED COMPONENT SELECTION
# Evaluate every possible subset of the eight PC ranks (256,
# including the null model). Refit the entire PCA pipeline in each
# fold. This allows informative low-variance PCs to be selected
# even when higher-variance PCs are excluded.
m3_subsets <- c(list(integer(0)),
                 unlist(lapply(seq_len(m3_p), function(k) {
                   combn(seq_len(m3_p), k, simplify = FALSE)
                 }), recursive = FALSE))
stopifnot(length(m3_subsets) == 2^m3_p)
m3_subset_table <- data.frame(
  Subset_ID = seq_along(m3_subsets),
  PCs = vapply(m3_subsets, function(ids) {
    if (length(ids)) paste(m3_names[ids], collapse = ",") else "(Intercept only)"
  }, character(1)),
  N_PCs = lengths(m3_subsets)
)
m3_subset_rmse <- matrix(NA_real_, nrow = length(m3_subsets), ncol = m3_K)

# LASSO sensitivity on the same folds; standardize PC scores in
# training only. Cross-validate the fraction of the training-specific
# lambda_max to avoid using validation outcomes to define penalties.
# A fraction of 1 corresponds to an intercept-only LASSO solution.
m3_lambda_fraction <- exp(seq(log(1), log(0.001), length.out = 100L))
m3_lambda_fraction[1] <- 1
m3_lasso_rmse <- matrix(NA_real_, nrow = length(m3_lambda_fraction), ncol = m3_K)
m3_lasso_fold_coef <- vector("list", m3_K)
m3_fold_rotations <- vector("list", m3_K)
m3_projection_checks <- vector("list", m3_K + 1L)

m3_lasso_fit <- function(z, y) {
  lambda_max <- max(abs(crossprod(z, y - mean(y)))) / length(y)
  if (!is.finite(lambda_max) || lambda_max <= 1e-12) lambda_max <- 1e-12
  lambda <- lambda_max * m3_lambda_fraction
  fit <- glmnet::glmnet(z, y, family = "gaussian", alpha = 1,
                        lambda = lambda, standardize = FALSE,
                        intercept = TRUE, thresh = 1e-10)
  list(fit = fit, lambda = lambda, lambda_max = lambda_max)
}

for (m3_f in seq_len(m3_K)) {
  m3_tr <- m3_train[m3_fold != m3_f]
  m3_va <- m3_train[m3_fold == m3_f]
  m3_cv <- m3_pipeline(m3_tr, m3_va)
  m3_projection_checks[[m3_f]] <- m3_check_projection(
    m3_cv, m3_y[m3_tr], paste0("CV_fold_", m3_f))
  m3_fold_rotations[[m3_f]] <- m3_cv$fit$rotation

  # Fast OLS fitting using the fold-specific standardized PC matrix.
  for (m3_j in seq_along(m3_subsets)) {
    m3_ids <- m3_subsets[[m3_j]]
    m3_A <- cbind(Intercept = rep(1, nrow(m3_cv$Z_train)),
                 m3_cv$Z_train[, m3_ids, drop = FALSE])
    m3_B <- cbind(Intercept = rep(1, nrow(m3_cv$Z_test)),
                 m3_cv$Z_test[, m3_ids, drop = FALSE])
    m3_b <- lm.fit(m3_A, m3_y[m3_tr])$coefficients
    m3_pred <- as.numeric(m3_B %*% m3_b)
    m3_subset_rmse[m3_j, m3_f] <- sqrt(mean((m3_y[m3_va] - m3_pred)^2))
  }

  m3_lf <- m3_lasso_fit(m3_cv$Z_train, m3_y[m3_tr])
  m3_pred <- as.matrix(predict(m3_lf$fit, newx = m3_cv$Z_test,
                               s = m3_lf$lambda, type = "response"))
  m3_lasso_rmse[, m3_f] <- sqrt(colMeans((m3_y[m3_va] - m3_pred)^2))
  m3_lasso_fold_coef[[m3_f]] <- as.matrix(coef(m3_lf$fit, s = m3_lf$lambda))[-1, , drop = FALSE]
  cat("CV fold", m3_f, "of", m3_K, "completed.\n")
}
stopifnot(all(is.finite(m3_subset_rmse)), all(is.finite(m3_lasso_rmse)))

# Primary selection: simplest subset within one standard error of
# the minimum CV RMSE; among equally small subsets, lower RMSE.
m3_subset_table$CV_RMSE <- rowMeans(m3_subset_rmse)
m3_subset_table$CV_SE <- apply(m3_subset_rmse, 1, sd) / sqrt(m3_K)
m3_best <- which.min(m3_subset_table$CV_RMSE)
m3_cutoff <- m3_subset_table$CV_RMSE[m3_best] + m3_subset_table$CV_SE[m3_best]
m3_eligible <- which(m3_subset_table$CV_RMSE <= m3_cutoff)
m3_choice <- m3_eligible[order(m3_subset_table$N_PCs[m3_eligible],
                               m3_subset_table$CV_RMSE[m3_eligible])[1]]
m3_selected_ids <- m3_subsets[[m3_choice]]
m3_subset_table$Minimum_RMSE <- seq_len(nrow(m3_subset_table)) == m3_best
m3_subset_table$Selected_1SE <- seq_len(nrow(m3_subset_table)) == m3_choice
write.csv(m3_subset_table[order(m3_subset_table$CV_RMSE), ],
          file.path(m3_dir, "cv_subset_selection.csv"), row.names = FALSE)
write.csv(m3_subset_table[m3_choice, , drop = FALSE],
          file.path(m3_dir, "selected_PC_subset.csv"), row.names = FALSE)
write.csv(data.frame(m3_subset_table[, c("Subset_ID", "PCs")], m3_subset_rmse),
          file.path(m3_dir, "cv_subset_fold_RMSE.csv"), row.names = FALSE)

# LASSO one-SE rule: choose the largest penalty within the cutoff.
m3_lasso_table <- data.frame(
  Lambda_fraction = m3_lambda_fraction,
  CV_RMSE = rowMeans(m3_lasso_rmse),
  CV_SE = apply(m3_lasso_rmse, 1, sd) / sqrt(m3_K)
)
m3_lasso_best <- which.min(m3_lasso_table$CV_RMSE)
m3_lasso_cutoff <- m3_lasso_table$CV_RMSE[m3_lasso_best] + m3_lasso_table$CV_SE[m3_lasso_best]
m3_lasso_choice <- which(m3_lasso_table$CV_RMSE <= m3_lasso_cutoff)[1]
m3_lasso_table$Minimum_RMSE <- seq_len(nrow(m3_lasso_table)) == m3_lasso_best
m3_lasso_table$Selected_1SE <- seq_len(nrow(m3_lasso_table)) == m3_lasso_choice
write.csv(m3_lasso_table, file.path(m3_dir, "lasso_cv.csv"), row.names = FALSE)
write.csv(m3_lasso_table[m3_lasso_choice, , drop = FALSE],
          file.path(m3_dir, "lasso_selected_penalty.csv"), row.names = FALSE)

# CV plots. Both use the training cohort only.
png(file.path(m3_dir, "cv_subset_RMSE.png"), width = 1000, height = 650)
plot(m3_subset_table$N_PCs, m3_subset_table$CV_RMSE,
     pch = 19, col = "grey65", xlab = "Number of selected PCs",
     ylab = "Cross-validated RMSE", main = "Outcome-guided PC subset selection")
abline(h = m3_cutoff, lty = 2)
points(m3_subset_table$N_PCs[m3_choice], m3_subset_table$CV_RMSE[m3_choice],
       pch = 19, col = "steelblue", cex = 1.6)
legend("topright", c("All subsets", "Selected (one-SE)", "One-SE cutoff"),
       pch = c(19, 19, NA), lty = c(NA, NA, 2),
       col = c("grey65", "steelblue", "black"), bty = "n")
dev.off()
png(file.path(m3_dir, "lasso_cv_RMSE.png"), width = 1000, height = 650)
plot(log(m3_lasso_table$Lambda_fraction), m3_lasso_table$CV_RMSE, type = "b", pch = 16,
     xlab = "log(lambda / lambda_max)", ylab = "Cross-validated RMSE",
     main = "LASSO penalty selection")
abline(v = log(m3_lambda_fraction[m3_lasso_choice]), lty = 2, col = "steelblue")
abline(h = m3_lasso_cutoff, lty = 3)
dev.off()

# 4. FINAL TRAINING FIT AND INDEPENDENT HOLDOUT PREDICTIONS
# The model specification and penalty were fixed using inner CV
# before accessing the test outcomes. Train PCA is applied to test.
m3_final <- m3_pipeline(m3_train, m3_test)
m3_projection_checks[[m3_K + 1L]] <- m3_check_projection(
  m3_final, m3_y[m3_train], "Final_holdout")
write.csv(do.call(rbind, m3_projection_checks),
          file.path(m3_dir, "preprocessing_checks.csv"), row.names = FALSE)
m3_sets <- list(
  Intercept_only = integer(0),
  Dominant_PC1_2 = 1:2,
  Secondary_PC3_8 = 3:8,
  All_PCs = 1:8,
  CV_selected = m3_selected_ids,
  CV_min_RMSE = m3_subsets[[m3_best]] # sensitivity to one-SE rule
)
m3_models <- lapply(m3_sets, function(ids) m3_fit_ols(m3_final$Z_train, m3_y[m3_train], ids))
m3_lasso <- m3_lasso_fit(m3_final$Z_train, m3_y[m3_train])
m3_lambda <- m3_lasso$lambda[m3_lasso_choice]
m3_lasso_coef <- as.numeric(coef(m3_lasso$fit, s = m3_lambda))[-1]
names(m3_lasso_coef) <- m3_names
m3_lasso_ids <- which(abs(m3_lasso_coef) > 1e-8)
m3_fold_selection_frequency <- rowMeans(sapply(m3_lasso_fold_coef, function(b) {
  abs(b[, m3_lasso_choice]) > 1e-8
}))
write.csv(data.frame(PC = m3_names,
                     Beta_per_PC_SD = m3_lasso_coef,
                     Retained = seq_len(m3_p) %in% m3_lasso_ids,
                     Fold_selection_frequency = m3_fold_selection_frequency,
                     Lambda = m3_lambda),
          file.path(m3_dir, "lasso_selected_PCs.csv"), row.names = FALSE)

# Compare predictive performance on the same untouched 30% test
# sample. Do not select or tune a model based on these test metrics.
m3_train_pred <- as.data.frame(lapply(m3_models, m3_predict_ols, z = m3_final$Z_train))
m3_test_pred <- as.data.frame(lapply(m3_models, m3_predict_ols, z = m3_final$Z_test))
m3_train_pred$LASSO <- as.numeric(predict(m3_lasso$fit, newx = m3_final$Z_train, s = m3_lambda))
m3_test_pred$LASSO <- as.numeric(predict(m3_lasso$fit, newx = m3_final$Z_test, s = m3_lambda))
m3_metrics <- function(y, pred) {
  c(RMSE = sqrt(mean((y - pred)^2)),
    MAE = mean(abs(y - pred)),
    R2 = 1 - sum((y - pred)^2) / sum((y - mean(y))^2))
}
m3_model_comparison <- do.call(rbind, lapply(names(m3_test_pred), function(name) {
  ids <- if (name == "LASSO") m3_lasso_ids else m3_sets[[name]]
  tr <- m3_metrics(m3_y[m3_train], m3_train_pred[[name]])
  te <- m3_metrics(m3_y[m3_test], m3_test_pred[[name]])
  data.frame(Model = name, N_PCs = length(ids),
             PCs = if (length(ids)) paste(m3_names[ids], collapse = ",") else "(Intercept only)",
             N_train = length(m3_train), N_test = length(m3_test),
             Train_RMSE = tr["RMSE"], Train_R2 = tr["R2"],
             Test_RMSE = te["RMSE"], Test_MAE = te["MAE"], Test_R2 = te["R2"],
             row.names = NULL)
}))
print(m3_model_comparison)
write.csv(m3_model_comparison, file.path(m3_dir, "test_model_comparison.csv"), row.names = FALSE)
write.csv(data.frame(Row = m3_test, Observed_log_hsCRP = m3_y[m3_test], m3_test_pred),
          file.path(m3_dir, "test_predictions.csv"), row.names = FALSE)

png(file.path(m3_dir, "test_model_R2.png"), width = 1200, height = 700)
par(mar = c(11, 5, 4, 2))
barplot(m3_model_comparison$Test_R2, names.arg = m3_model_comparison$Model,
        las = 2, col = ifelse(m3_model_comparison$Model == "CV_selected", "steelblue", "grey70"),
        ylab = "Held-out test R-squared", main = "Principal component regression: test performance")
abline(h = 0)
dev.off()

# 5. PATTERN-LEVEL INTERPRETATION
# Use loading signs from the SAME training PCA as the regression.
# Scores are standardized to training SDs; exp(beta)-1 describes
# relative geometric mean hs-CRP per one training SD higher PC score.
# PCA loadings are rotation coefficients, not correlations.
# Both are exported. No new sparse patterns are created here.
m3_coef_table <- function(fit, label, ci_allowed = TRUE) {
  ct <- coef(summary(fit))
  terms <- setdiff(rownames(ct), "(Intercept)")
  if (!length(terms)) return(data.frame(
    Model = character(), PC = character(), Beta_per_PC_SD = numeric(),
    Percent_difference = numeric(), CI_low_pct = numeric(), CI_high_pct = numeric(),
    P_value = numeric()))
  ci <- if (ci_allowed) confint(fit)[terms, , drop = FALSE] else matrix(NA_real_, length(terms), 2)
  data.frame(Model = label, PC = terms, Beta_per_PC_SD = ct[terms, 1],
             Percent_difference = 100 * expm1(ct[terms, 1]),
             CI_low_pct = 100 * expm1(ci[, 1]), CI_high_pct = 100 * expm1(ci[, 2]),
             P_value = if (ci_allowed) ct[terms, 4] else NA_real_,
             row.names = NULL)
}

# Descriptive full training PC associations (pre-specified full model).
m3_train_all_effects <- m3_coef_table(m3_models$All_PCs, "Training_all_PCs")
# Selected training coefficients are exploratory/post-selection;
# ordinary p-values and CIs are intentionally not reported for them.
m3_selected_train_effects <- m3_coef_table(m3_models$CV_selected, "Training_CV_selected", FALSE)
# Secondary independent assessment of selected pattern associations:
# fit an OLS model on test data using the fixed training PCA basis and
# the PC subset fixed before seeing test outcomes. This is separate
# from test predictions above and does not tune the primary model.
m3_test_association <- m3_fit_ols(m3_final$Z_test, m3_y[m3_test], m3_selected_ids)
m3_selected_test_effects <- m3_coef_table(m3_test_association, "Test_CV_selected")
m3_selected_effects <- rbind(m3_selected_train_effects, m3_selected_test_effects)
write.csv(m3_selected_effects, file.path(m3_dir, "selected_PC_regression.csv"), row.names = FALSE)
write.csv(m3_train_all_effects, file.path(m3_dir, "training_all_PC_regression.csv"), row.names = FALSE)

# Create a single integrated table identifying and interpreting the
# selected PCs, as opposed to exporting only nutrient-level betas.
m3_train_var_pct <- 100 * m3_final$fit$sdev^2 / sum(m3_final$fit$sdev^2)
m3_all_cor <- cor(m3_final$X_train, m3_final$Z_train)
m3_pattern <- data.frame(
  PC = m3_names,
  Biomarker_variance_pct = m3_train_var_pct,
  Selected_CV = seq_len(m3_p) %in% m3_selected_ids,
  Selected_LASSO = seq_len(m3_p) %in% m3_lasso_ids,
  Beta_all_PC_per_SD = m3_train_all_effects$Beta_per_PC_SD[match(m3_names, m3_train_all_effects$PC)],
  Beta_CV_train = m3_selected_train_effects$Beta_per_PC_SD[match(m3_names, m3_selected_train_effects$PC)],
  Beta_CV_test = m3_selected_test_effects$Beta_per_PC_SD[match(m3_names, m3_selected_test_effects$PC)],
  Test_CI_low_pct = m3_selected_test_effects$CI_low_pct[match(m3_names, m3_selected_test_effects$PC)],
  Test_CI_high_pct = m3_selected_test_effects$CI_high_pct[match(m3_names, m3_selected_test_effects$PC)],
  Test_P_value = m3_selected_test_effects$P_value[match(m3_names, m3_selected_test_effects$PC)],
  Beta_LASSO = m3_lasso_coef,
  # Biggest positive/negative original biomarker correlations.
  # These are descriptive pattern summaries, not causal effects.
  Higher_biomarkers = vapply(seq_len(m3_p), function(i) {
    r <- m3_all_cor[, i]; ord <- order(r, decreasing = TRUE)
    paste(rownames(m3_all_cor)[head(ord[r[ord] >= 0.25], 3)], collapse = "; ")
  }, character(1)),
  Lower_biomarkers = vapply(seq_len(m3_p), function(i) {
    r <- m3_all_cor[, i]; ord <- order(r)
    paste(rownames(m3_all_cor)[head(ord[r[ord] <= -0.25], 3)], collapse = "; ")
  }, character(1)),
  row.names = NULL
)

m3_pattern$Percent_all_PCs <- 
  100 * expm1(m3_pattern$Beta_all_PC_per_SD)

m3_pattern$Train_percent_difference <- 
  100 * expm1(m3_pattern$Beta_CV_train)

m3_pattern$Test_percent_difference <- 
  100 * expm1(m3_pattern$Beta_CV_test)

write.csv(m3_pattern, file.path(m3_dir, "PC_pattern_summary.csv"), row.names = FALSE)
write.csv(data.frame(Variable = rownames(m3_final$fit$rotation), m3_final$fit$rotation),
          file.path(m3_dir, "training_PCA_loadings.csv"), row.names = FALSE)
write.csv(data.frame(Variable = rownames(m3_all_cor), m3_all_cor),
          file.path(m3_dir, "training_biomarker_PC_correlations.csv"), row.names = FALSE)
m3_interpret_ids <- sort(unique(c(m3_selected_ids, m3_lasso_ids)))
write.csv(data.frame(Variable = rownames(m3_all_cor), m3_all_cor[, m3_interpret_ids, drop = FALSE]),
          file.path(m3_dir, "selected_PC_biomarker_correlations.csv"), row.names = FALSE)
print(m3_pattern)

# Check whether numbered PC directions were similar across the
# training CV folds. Absolute cosine accounts for arbitrary signs.
# A low value suggests that the PC rank may not have a stable meaning.
m3_concordance <- sapply(m3_fold_rotations, function(P) {
  abs(diag(crossprod(m3_final$fit$rotation, P)))
})
write.csv(data.frame(PC = m3_names, Mean_abs_cosine = rowMeans(m3_concordance),
                     Min_abs_cosine = apply(m3_concordance, 1, min)),
          file.path(m3_dir, "PC_loading_stability.csv"), row.names = FALSE)

if (length(m3_interpret_ids)) {
  m3_mat <- m3_all_cor[, m3_interpret_ids, drop = FALSE]
  png(file.path(m3_dir, "selected_PC_pattern_heatmap.png"), width = 1200, height = 800)
  par(mar = c(6, 11, 4, 2))
  # image() needs at least two coordinates or explicit boundaries.
  image(seq(0.5, ncol(m3_mat) + 0.5, by = 1),
        seq(0.5, nrow(m3_mat) + 0.5, by = 1),
        t(m3_mat[nrow(m3_mat):1, , drop = FALSE]),
        col = colorRampPalette(c("steelblue3", "white", "firebrick3"))(101),
        zlim = c(-1, 1), axes = FALSE, xlab = "Selected PCA pattern", ylab = "",
        main = "Original biomarker correlations with selected PCs")
  axis(1, at = seq_len(ncol(m3_mat)), labels = colnames(m3_mat))
  axis(2, at = seq_len(nrow(m3_mat)), labels = rev(rownames(m3_mat)), las = 2)
  for (i in seq_len(ncol(m3_mat))) for (j in seq_len(nrow(m3_mat))) {
    text(i, nrow(m3_mat) - j + 1L, sprintf("%.2f", m3_mat[j, i]), cex = 0.8)
  }
  box()
  dev.off()
}

# 6. BACK-TRANSFORM TO ORIGINAL STANDARDIZED BIOMARKERS
# With standardized PC scores Z = (X %*% P - mean)/PC_SD,
# nutrient beta = P_selected %*% (PC_beta / PC_SD).
# Coefficients describe changes per 1 SD of each log-transformed
# biomarker (and standardized composite carotenoid score).
# These are combined model coefficients, not new PCA patterns.
m3_backtransform_ols <- function(fit, ids, P, pc_sd, label, ci_allowed = FALSE) {
  beta <- setNames(rep(0, nrow(P)), rownames(P))
  lo <- hi <- rep(NA_real_, nrow(P))
  if (length(ids)) {
    terms <- colnames(P)[ids]
    W <- sweep(P[, ids, drop = FALSE], 2, pc_sd[ids], "/")
    beta <- as.numeric(W %*% coef(fit)[terms])
    if (ci_allowed) {
      V <- vcov(fit)[terms, terms, drop = FALSE]
      se <- sqrt(pmax(0, diag(W %*% V %*% t(W))))
      crit <- qt(0.975, df.residual(fit))
      lo <- beta - crit * se
      hi <- beta + crit * se
    }
  }
  data.frame(Model = label, Variable = rownames(P), Beta_per_nutrient_SD = beta,
             Percent_difference = 100 * expm1(beta),
             CI_low_pct = 100 * expm1(lo), CI_high_pct = 100 * expm1(hi),
             row.names = NULL)
}

m3_nutrient_betas <- rbind(
  m3_backtransform_ols(m3_models$All_PCs, 1:8, m3_final$fit$rotation,
                       m3_final$pc_sd, "Training_all_PCs", TRUE),
  m3_backtransform_ols(m3_models$CV_selected, m3_selected_ids, m3_final$fit$rotation,
                       m3_final$pc_sd, "Training_CV_selected", FALSE),
  m3_backtransform_ols(m3_test_association, m3_selected_ids, m3_final$fit$rotation,
                       m3_final$pc_sd, "Test_CV_selected", TRUE)
)
m3_nutrient_lasso <- as.numeric(m3_final$fit$rotation %*% (m3_lasso_coef / m3_final$pc_sd))
m3_nutrient_betas <- rbind(m3_nutrient_betas, data.frame(
  Model = "Training_LASSO", Variable = rownames(m3_final$fit$rotation),
  Beta_per_nutrient_SD = m3_nutrient_lasso,
  Percent_difference = 100 * expm1(m3_nutrient_lasso),
  CI_low_pct = NA_real_, CI_high_pct = NA_real_))
write.csv(m3_nutrient_betas, file.path(m3_dir, "backtransformed_nutrient_betas.csv"), row.names = FALSE)
# The test-refit intervals are conditional on training-fixed loadings
# and selection; no naive P-values/CIs are assigned to selected training
# model or penalized LASSO coefficients.
# Confirm the OLS back-transformation preserves model predictions.
m3_train_beta <- m3_nutrient_betas$Beta_per_nutrient_SD[
  m3_nutrient_betas$Model == "Training_CV_selected"]
m3_intercept <- unname(coef(m3_models$CV_selected)[1])
if (length(m3_selected_ids)) {
  m3_intercept <- m3_intercept - sum(
    coef(m3_models$CV_selected)[m3_names[m3_selected_ids]] *
    m3_final$pc_center[m3_selected_ids] / m3_final$pc_sd[m3_selected_ids])
}
m3_prediction_check <- max(abs(m3_intercept + as.numeric(m3_final$X_test %*% m3_train_beta) -
                                m3_test_pred$CV_selected))
write.csv(data.frame(Max_absolute_prediction_difference = m3_prediction_check),
          file.path(m3_dir, "backtransformation_check.csv"), row.names = FALSE)
stopifnot(m3_prediction_check < 1e-7)

# Plot the selected model's nutrient coefficients (point estimates
# only for training-selected model; intervals reported for test refit).
m3_plot_beta <- m3_nutrient_betas[m3_nutrient_betas$Model == "Training_CV_selected", ]
png(file.path(m3_dir, "selected_model_nutrient_betas.png"), width = 1050, height = 700)
par(mar = c(5, 11, 4, 2))
plot(m3_plot_beta$Beta_per_nutrient_SD, seq_len(nrow(m3_plot_beta)),
     pch = 19, yaxt = "n", xlab = "Change in log(hs-CRP) per nutrient SD",
     ylab = "", main = "Back-transformed selected PCR model")
axis(2, at = seq_len(nrow(m3_plot_beta)), labels = m3_plot_beta$Variable, las = 2)
abline(v = 0, lty = 2)
dev.off()

# 7. FULL-COHORT DESCRIPTIVE COMPARATIVE PCR (AFTER HOLDOUT EVALUATION)
# These pre-defined, non-selected PC blocks reuse the original PCA
# for direct comparison with Methods 1 and 2. They are descriptive
# in-sample models, NOT part of predictive model selection.
m3_full_Z <- scale(m3_T)
m3_full_sets <- list(
  Dominant_PC1_2 = 1:2,
  Secondary_PC3_8 = 3:8,
  All_PCs = 1:8)

m3_full_models <- lapply(m3_full_sets, function(ids) m3_fit_ols(m3_full_Z, m3_y, ids))
m3_full_comparison <- do.call(rbind, lapply(names(m3_full_models), function(name) {
  fit <- m3_full_models[[name]]
  data.frame(Model = name, N = nobs(fit), N_PCs = length(m3_full_sets[[name]]),
             R2 = summary(fit)$r.squared, Adjusted_R2 = summary(fit)$adj.r.squared)
}))
write.csv(m3_full_comparison, file.path(m3_dir, "full_cohort_block_comparison.csv"), row.names = FALSE)
m3_anova_secondary <- anova(m3_full_models$Dominant_PC1_2, m3_full_models$All_PCs)
m3_anova_dominant <- anova(m3_full_models$Secondary_PC3_8, m3_full_models$All_PCs)
capture.output("Secondary PCs beyond PC1-2:", m3_anova_secondary,
               "Dominant PCs beyond PC3-8:", m3_anova_dominant,
               file = file.path(m3_dir, "full_cohort_nested_model_tests.txt"))
m3_block_tests <- data.frame(
  Contrast = c("PC3-8 added to PC1-2", "PC1-2 added to PC3-8"),
  F = c(m3_anova_secondary$F[2], m3_anova_dominant$F[2]),
  P_value = c(m3_anova_secondary$"Pr(>F)"[2], m3_anova_dominant$"Pr(>F)"[2]))
write.csv(m3_block_tests, file.path(m3_dir, "full_cohort_nested_tests.csv"), row.names = FALSE)
m3_full_effects <- m3_coef_table(m3_full_models$All_PCs, "Full_cohort_all_PCs")
m3_full_effects$Biomarker_variance_pct <- 100 * pca$sdev^2 / sum(pca$sdev^2)
write.csv(m3_full_effects, file.path(m3_dir, "full_cohort_PC_regression.csv"), row.names = FALSE)
write.csv(m3_backtransform_ols(m3_full_models$All_PCs, 1:8, pca$rotation,
                              apply(m3_T, 2, sd), "Full_cohort_all_PCs", TRUE),
          file.path(m3_dir, "full_cohort_nutrient_betas.csv"), row.names = FALSE)

capture.output(sessionInfo(), file = file.path(m3_dir, "session_info.txt"))
print(m3_full_comparison)
print(m3_block_tests)
cat("Method 3 completed. Results saved in:", m3_dir, "\n")

