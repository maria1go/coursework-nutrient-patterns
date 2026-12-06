# ============================================================
# METHOD 2 - RESIDUAL SPARSE PCA
# ============================================================
# Run this complete script after the existing basic PCA.
# Reuses the original preprocessing and leaves its objects unchanged.
#
# Stages: tuning; eight clustering sensitivity scenarios; 30
# matched resamples; fixed four-SPC configuration; association
# models and PC2 overlap; holdout validation and loading stability.
#
# Exploratory, unweighted, complete-case analysis; no covariate
# adjustment or causal inference. Cluster partitions are exploratory.

m2_required <- c("final_scaled", "pca", "pca_scores", "complete_log",
                 "crp_var", "carotenoid_vars", "final_nutrient_vars")
m2_missing <- m2_required[!vapply(m2_required, exists, logical(1), inherits = TRUE)]
if (length(m2_missing)) {
  stop("Run the original basic PCA first. Missing: ", paste(m2_missing, collapse = ", "))
}

# Install once if needed: install.packages(c("sparsepca", "cluster"))
stopifnot(requireNamespace("sparsepca", quietly = TRUE),
          requireNamespace("cluster", quietly = TRUE))
library("sparsepca")


#### Setting directory


m2_final_dir <- if (restrict_crp) "method2_outputs_restricted" else "method2_outputs"
dir.create(m2_final_dir, showWarnings = FALSE)

# 1. Use the existing basic PCA inputs; leave them unchanged.
m2_final_X <- as.matrix(final_scaled)
m2_final_T <- as.matrix(pca_scores)
m2_final_P <- pca$rotation

stopifnot(identical(rownames(final_scaled), rownames(complete_log)),
          identical(rownames(pca_scores), rownames(complete_log)),
          identical(colnames(m2_final_X), rownames(m2_final_P)),
          nrow(m2_final_X) == nrow(m2_final_T),
          all(is.finite(m2_final_X)), all(is.finite(m2_final_T)))

stopifnot(nrow(m2_final_X) >= 10L,
          all(paste0("PC", 1:5) %in% colnames(m2_final_T)),
          all(c(carotenoid_vars, final_nutrient_vars, crp_var) %in% names(complete_log)))



# CSV exports omit row names unless a matrix needs its row labels.
m2_save_csv <- function(x, file, row.names = FALSE) {
  write.csv(x, file, row.names = row.names)
}

# Learn all transformations on training rows only; apply them to
# optional held-out rows. The column order matches the original PCA.
m2_refit_nutrients <- function(train_rows, test_rows = NULL) {
  car_train <- as.matrix(complete_log[train_rows, carotenoid_vars, drop = FALSE])
  car_mu <- colMeans(car_train)
  car_sd <- apply(car_train, 2, sd)
  if (any(!is.finite(car_sd) | car_sd <= 0)) stop("Constant carotenoid.")

  transform <- function(rows) {
    car <- scale(as.matrix(complete_log[rows, carotenoid_vars, drop = FALSE]),
                 center = car_mu, scale = car_sd)
    x <- cbind(as.matrix(complete_log[rows, final_nutrient_vars, drop = FALSE]),
               Carotenoid_score = rowMeans(car))
    x[, colnames(m2_final_X), drop = FALSE]
  }

  x_train <- transform(train_rows)
  mu <- colMeans(x_train)
  sd_x <- apply(x_train, 2, sd)
  if (any(!is.finite(sd_x) | sd_x <= 0)) stop("Constant nutrient.")

  x_train <- scale(x_train, center = mu, scale = sd_x)
  x_test <- if (!is.null(test_rows)) {
    scale(transform(test_rows), center = mu, scale = sd_x)
  } else NULL

  list(train = x_train, test = x_test)
}

m2s_refit_pca <- function(train_rows) {
  x <- m2_refit_nutrients(train_rows)$train
  fit <- prcomp(x, center = FALSE, scale. = FALSE)
  list(X = x, fit = fit)
}

# Shared sparse PCA call; caller-specific validity checks are retained.
m2_fit_spca <- function(x, n_components, alpha, beta = 0.0001) {
  sparsepca::spca(x, k = n_components, alpha = alpha, beta = beta,
                  center = TRUE, scale = FALSE, verbose = FALSE)
}

m2_residual_matrix <- function(x, scores, rotation, ids) {
  x - scores[, ids, drop = FALSE] %*% t(rotation[, ids, drop = FALSE])
}

m2_residual_energy <- function(centered, scores) {
  100 * sum(qr.fitted(qr(scores), centered)^2) / sum(centered^2)
}

m2_cluster_profile <- function(x, cl) {
  aggregate(as.data.frame(x), by = list(Cluster = cl), FUN = mean)
}

# Convert linear-model log effects to geometric-mean percent differences.
m2_lm_effects <- function(fit, terms = rownames(coef(summary(fit)))[-1L]) {
  ct <- coef(summary(fit))[terms, , drop = FALSE]
  ci <- confint(fit)[terms, , drop = FALSE]
  data.frame(Term = rownames(ct), Beta = ct[, 1],
             Percent_difference = 100 * expm1(ct[, 1]),
             CI_low_pct = 100 * expm1(ci[, 1]),
             CI_high_pct = 100 * expm1(ci[, 2]),
             P_value = ct[, 4], row.names = NULL)
}

m2s_fit_spca <- function(x, n_components, alpha) {
  fit <- m2_fit_spca(x, n_components, alpha)
  fit$scores <- as.matrix(fit$scores)
  fit$loadings <- as.matrix(fit$loadings)
  if (ncol(fit$scores) != n_components ||
      any(!is.finite(fit$scores)) || any(!is.finite(fit$loadings)) ||
      any(apply(fit$scores, 2, sd) < 1e-8) ||
      qr(fit$scores, tol = 1e-7)$rank < n_components) {
    stop("Degenerate sparse PCA fit.")
  }
  colnames(fit$scores) <- colnames(fit$loadings) <- paste0("SPC", seq_len(n_components))
  rownames(fit$loadings) <- colnames(x)
  fit
}

m2s_ari <- function(a, b) {
  tab <- table(a, b)
  n <- sum(tab)
  denom <- choose(n, 2)
  if (denom == 0) return(NA_real_)
  s <- sum(choose(tab, 2))
  u <- sum(choose(rowSums(tab), 2))
  v <- sum(choose(colSums(tab), 2))
  expected <- u * v / denom
  top <- (u + v) / 2
  if (abs(top - expected) < 1e-12) return(NA_real_)
  (s - expected) / (top - expected)}

# ============================================================
# 2. INITIAL RESIDUALIZATION AND SPARSE PCA TUNING
# ============================================================
# First remove PC1 and PC2; do not re-standardize residual biomarkers.
m2_tuning_dir <- file.path(m2_final_dir, "tuning")
dir.create(m2_tuning_dir, showWarnings = FALSE)
m2_tuning_removed <- c(1L, 2L)
m2_tuning_X <- m2_residual_matrix(m2_final_X, m2_final_T,
                                  m2_final_P, m2_tuning_removed)
m2_tuning_rank <- qr(m2_tuning_X, tol = 1e-7)$rank
stopifnot(m2_tuning_rank >= 4L)
m2_save_csv(data.frame(Removed_PCs = "1,2",
                     Remaining_variance_percent = 100 * sum(m2_tuning_X^2) / sum(m2_final_X^2),
                     Residual_rank = m2_tuning_rank),
          file.path(m2_tuning_dir, "residual_variance.csv"))

# Compare the original 12 sparse PCA fits without using hs-CRP.
m2_tuning_grid <- expand.grid(Components = 2:4,
                              Alpha = c(0.001, 0.01, 0.05, 0.1))
m2_tuning_grid$Energy_pct <- NA_real_
m2_tuning_grid$Nonzero_weights <- NA_integer_
m2_tuning_grid$All_interpretable <- FALSE
m2_tuning_grid$Error <- ""
m2_tuning_centered <- scale(m2_tuning_X, center = TRUE, scale = FALSE)

for (m2_j in seq_len(nrow(m2_tuning_grid))) {
  set.seed(123)
  m2_fit <- tryCatch(
    m2s_fit_spca(m2_tuning_X, m2_tuning_grid$Components[m2_j],
                 m2_tuning_grid$Alpha[m2_j]),
    error = function(e) list(error = conditionMessage(e))
  )
  if (!is.null(m2_fit$error)) {
    m2_tuning_grid$Error[m2_j] <- m2_fit$error
    next
  }
  m2_nz <- colSums(abs(m2_fit$loadings) > 1e-8)
  m2_tuning_grid$Energy_pct[m2_j] <-
    m2_residual_energy(m2_tuning_centered, m2_fit$scores)
  m2_tuning_grid$Nonzero_weights[m2_j] <- sum(m2_nz)
  m2_tuning_grid$All_interpretable[m2_j] <-
    all(m2_nz >= 2L) && any(m2_nz < ncol(m2_tuning_X))
}
print(m2_tuning_grid)
m2_save_csv(m2_tuning_grid, file.path(m2_tuning_dir, "sparse_PCA_tuning_grid.csv"))

# Same original selection rule: favor sparse multi-biomarker fits
# with at least 90% of maximum eligible energy; then fewer SPCs,
# fewer nonzero weights and higher energy.
m2_candidates <- which(is.finite(m2_tuning_grid$Energy_pct))
if (!length(m2_candidates)) stop("All sparse PCA tuning fits failed.")
m2_interpretable <- m2_candidates[m2_tuning_grid$All_interpretable[m2_candidates]]
if (length(m2_interpretable)) m2_candidates <- m2_interpretable
m2_candidates <- m2_candidates[m2_tuning_grid$Energy_pct[m2_candidates] >=
                                 0.9 * max(m2_tuning_grid$Energy_pct[m2_candidates])]
m2_tuned <- m2_candidates[order(m2_tuning_grid$Components[m2_candidates],
                                m2_tuning_grid$Nonzero_weights[m2_candidates],
                                -m2_tuning_grid$Energy_pct[m2_candidates])[1]]
m2_selected_tuning <- m2_tuning_grid[m2_tuned, , drop = FALSE]
print(m2_selected_tuning)
m2_save_csv(m2_selected_tuning, file.path(m2_tuning_dir, "selected_sparse_PCA.csv"))
m2s_alpha <- m2_selected_tuning$Alpha[1]
# For the reported cohort, alpha = 0.01. Fix the selected alpha
# across all eight sensitivity scenarios to isolate their effects.
if (m2s_alpha != 0.01) warning("Tuning selected an alpha different from the reported 0.01.")

# ============================================================
# 3. SENSITIVITY ANALYSIS AND CLUSTER VALIDATION
# ============================================================
# 2 removal strategies x 2 component counts x 2 score scales.
# Ward.D2; k=2:8; maximize silhouette with a 3% minimum size.
# Stability: matched 80% subsamples, refitting preprocessing/PCA/SPCA.
# No inflammation outcome is used.
m2s_dir <- file.path(m2_final_dir, "sensitivity")
dir.create(m2s_dir, showWarnings = FALSE)
m2s_B <- 100L
m2s_fraction <- 0.80
m2s_n <- nrow(m2_final_X)
m2s_min_size <- max(5L, ceiling(0.03 * m2s_n))
stopifnot(m2s_n >= 10L, nrow(m2_final_T) == m2s_n)

m2s_scenarios <- expand.grid(
  Remove = c("PC1_PC2", "PC1"),
  Components = c(4L, 3L),
  Scale_scores = c(FALSE, TRUE),
  stringsAsFactors = FALSE
)
m2s_scenarios$Scenario <- with(m2s_scenarios,
  paste(Remove, paste0(Components, "SPC"),
        ifelse(Scale_scores, "standardized", "raw"), sep = "_"))
m2s_scenarios$Pair <- with(m2s_scenarios, paste(Remove, Components, sep = "_"))

m2s_summary <- m2s_scenarios
m2s_summary$Residual_variance_pct <- NA_real_
m2s_summary$Residual_energy_pct <- NA_real_
m2s_summary$Nonzero_weights <- NA_integer_
m2s_summary$Best_k <- NA_integer_
m2s_summary$Silhouette <- NA_real_
m2s_summary$Smallest_cluster <- NA_integer_
m2s_summary$Min_size_met <- NA
m2s_summary$Successful_resamples <- NA_integer_
m2s_summary$Mean_ARI <- NA_real_
m2s_summary$Median_ARI <- NA_real_
m2s_summary$ARI_Q25 <- NA_real_
m2s_summary$ARI_Q75 <- NA_real_
m2s_summary$Error <- ""

m2s_remove_ids <- function(remove) {
  if (remove == "PC1") 1L else c(1L, 2L)
}

# Reconstruct residual matrix and refit sparse PCA.
m2s_sparse_fit <- function(x, scores, rotation, remove, components) {
  ids <- m2s_remove_ids(remove)
  xr <- m2_residual_matrix(x, scores, rotation, ids)
  if (qr(xr, tol = 1e-7)$rank < components) {
    stop("Not enough residual dimensions for the requested components.")
  }
  fit <- m2s_fit_spca(xr, components, m2s_alpha)
  xc <- scale(xr, center = TRUE, scale = FALSE)
  list(
    residual = xr,
    scores = fit$scores,
    weights = fit$loadings,
    residual_pct = 100 * sum(xr^2) / sum(x^2),
    energy_pct = m2_residual_energy(xc, fit$scores),
    nonzero = sum(abs(fit$loadings) > 1e-8)
  )
}

# Fit Ward clustering, comparing k = 2,...,8 using silhouette.
# Same minimum cluster-size rule as in the original Method 2.
m2s_ward <- function(scores, standardize) {
  z <- if (standardize) scale(scores) else scores
  d <- dist(z, method = "euclidean")
  hc <- hclust(d, method = "ward.D2")
  ks <- seq.int(2L, min(8L, nrow(z) - 1L))

  tab <- do.call(rbind, lapply(ks, function(k) {
    cl <- cutree(hc, k = k)
    data.frame(
      K = k,
      Silhouette = mean(cluster::silhouette(cl, d)[, 3]),
      Smallest_cluster = min(table(cl))
    )
  }))
  eligible <- which(tab$Smallest_cluster >= m2s_min_size)
  size_met <- length(eligible) > 0L
  if (!size_met) eligible <- seq_len(nrow(tab))
  chosen <- eligible[which.max(tab$Silhouette[eligible])]

  list(
    k = tab$K[chosen],
    silhouette = tab$Silhouette[chosen],
    smallest = tab$Smallest_cluster[chosen],
    size_met = size_met,
    cluster = cutree(hc, k = tab$K[chosen]),
    silhouette_table = tab
  )
}

# ------------------------------------------------------------
# A. FULL-SAMPLE SCENARIOS
# ------------------------------------------------------------
m2s_fits <- list()
m2s_full <- list()
m2s_silhouette_all <- list()
m2s_pairs <- unique(m2s_scenarios$Pair)

for (m2s_pair in m2s_pairs) {
  m2s_idx <- which(m2s_scenarios$Pair == m2s_pair)
  m2s_par <- m2s_scenarios[m2s_idx[1], ]
  set.seed(123)

  # The same sparse fit is used for both raw and standardized scores.
  m2s_fit <- tryCatch(
    m2s_sparse_fit(m2_final_X, m2_final_T, m2_final_P, m2s_par$Remove, m2s_par$Components),
    error = function(e) list(error = conditionMessage(e))
  )
  if (!is.null(m2s_fit$error)) {
    m2s_summary$Error[m2s_idx] <- m2s_fit$error
    next
  }

  m2s_fits[[m2s_pair]] <- m2s_fit
  for (m2s_i in m2s_idx) {
    m2s_id <- m2s_scenarios$Scenario[m2s_i]
    m2s_summary$Residual_variance_pct[m2s_i] <- m2s_fit$residual_pct
    m2s_summary$Residual_energy_pct[m2s_i] <- m2s_fit$energy_pct
    m2s_summary$Nonzero_weights[m2s_i] <- m2s_fit$nonzero

    m2s_cl <- tryCatch(
      m2s_ward(m2s_fit$scores, m2s_scenarios$Scale_scores[m2s_i]),
      error = function(e) list(error = conditionMessage(e))
    )
    if (!is.null(m2s_cl$error)) {
      m2s_summary$Error[m2s_i] <- m2s_cl$error
      next
    }

    m2s_full[[m2s_id]] <- m2s_cl
    m2s_silhouette_all[[m2s_id]] <- data.frame(Scenario = m2s_id, m2s_cl$silhouette_table)
    m2s_summary$Best_k[m2s_i] <- m2s_cl$k
    m2s_summary$Silhouette[m2s_i] <- m2s_cl$silhouette
    m2s_summary$Smallest_cluster[m2s_i] <- m2s_cl$smallest
    m2s_summary$Min_size_met[m2s_i] <- m2s_cl$size_met

    cat("Completed full-sample:", m2s_id, " | K =", m2s_cl$k,
        " | silhouette =", round(m2s_cl$silhouette, 3), "\n")
  }
}

m2_save_csv(m2s_summary, file.path(m2s_dir, "scenario_comparison.csv"))
if (!length(m2s_full)) stop("All sensitivity scenarios failed. Check scenario_comparison.csv.")
m2_save_csv(do.call(rbind, m2s_silhouette_all),
          file.path(m2s_dir, "silhouette_all_k.csv"))

# ------------------------------------------------------------
# B. MATCHED SUBSAMPLE STABILITY
# ------------------------------------------------------------
# Refit preprocessing and sparse PCA on the same matched subsamples.
# Hold each scenario's chosen k fixed. ARI is label-invariant.
m2s_stability <- expand.grid(
  Iteration = seq_len(m2s_B),
  Scenario = m2s_scenarios$Scenario,
  stringsAsFactors = FALSE
)
m2s_stability$ARI <- NA_real_
m2s_stability$Error <- ifelse(m2s_stability$Scenario %in% names(m2s_full), "",
                              "Full-sample scenario failed.")

for (m2s_b in seq_len(m2s_B)) {
  set.seed(1000L + m2s_b)
  m2s_sub_idx <- sort(sample.int(m2s_n, floor(m2s_fraction * m2s_n)))
  m2s_sub_pca <- tryCatch(
    m2s_refit_pca(m2s_sub_idx),
    error = function(e) list(error = conditionMessage(e))
  )
  if (!is.null(m2s_sub_pca$error)) {
    m2s_stability$Error[m2s_stability$Iteration == m2s_b] <- m2s_sub_pca$error
    next
  }

  for (m2s_pair in m2s_pairs) {
    m2s_idx <- which(m2s_scenarios$Pair == m2s_pair &
                     m2s_scenarios$Scenario %in% names(m2s_full))
    if (!length(m2s_idx)) next
    m2s_par <- m2s_scenarios[m2s_idx[1], ]
    set.seed(1000L + m2s_b)

    # Refit sparse components only once per removal/component combination.
    m2s_sub_fit <- tryCatch(
      m2s_sparse_fit(m2s_sub_pca$X, m2s_sub_pca$fit$x,
                     m2s_sub_pca$fit$rotation, m2s_par$Remove, m2s_par$Components),
      error = function(e) list(error = conditionMessage(e))
    )
    for (m2s_i in m2s_idx) {
      m2s_id <- m2s_scenarios$Scenario[m2s_i]
      m2s_row <- which(m2s_stability$Iteration == m2s_b &
                       m2s_stability$Scenario == m2s_id)
      if (!is.null(m2s_sub_fit$error)) {
        m2s_stability$Error[m2s_row] <- m2s_sub_fit$error
        next
      }

      m2s_ari_result <- tryCatch({
        m2s_sub_scores <- if (m2s_scenarios$Scale_scores[m2s_i]) {
          scale(m2s_sub_fit$scores)
        } else {
          m2s_sub_fit$scores
        }
        m2s_sub_cluster <- cutree(
          hclust(dist(m2s_sub_scores), method = "ward.D2"),
          k = m2s_full[[m2s_id]]$k
        )
        list(ari = m2s_ari(m2s_full[[m2s_id]]$cluster[m2s_sub_idx], m2s_sub_cluster))
      }, error = function(e) list(error = conditionMessage(e)))

      if (!is.null(m2s_ari_result$error)) {
        m2s_stability$Error[m2s_row] <- m2s_ari_result$error
      } else {
        m2s_stability$ARI[m2s_row] <- m2s_ari_result$ari
      }
    }
  }
  # Write progress after each resample, as hierarchical clustering
  # on the NHANES cohort can take some time.
  m2_save_csv(m2s_stability, file.path(m2s_dir, "stability_all_resamples.csv"))
  cat("Stability resample", m2s_b, "of", m2s_B, "completed.\n")
}

# ------------------------------------------------------------
# C. COMPARE ALL SCENARIOS, WITHOUT USING hs-CRP
# ------------------------------------------------------------
for (m2s_i in seq_len(nrow(m2s_summary))) {
  m2s_id <- m2s_summary$Scenario[m2s_i]
  if (!m2s_id %in% names(m2s_full)) next
  m2s_vals <- m2s_stability$ARI[m2s_stability$Scenario == m2s_id]
  m2s_vals <- m2s_vals[is.finite(m2s_vals)]
  m2s_summary$Successful_resamples[m2s_i] <- length(m2s_vals)
  if (!length(m2s_vals)) next
  m2s_summary$Mean_ARI[m2s_i] <- mean(m2s_vals)
  m2s_summary$Median_ARI[m2s_i] <- median(m2s_vals)
  m2s_summary$ARI_Q25[m2s_i] <- unname(quantile(m2s_vals, 0.25))
  m2s_summary$ARI_Q75[m2s_i] <- unname(quantile(m2s_vals, 0.75))
}

m2s_order <- order(-m2s_summary$Median_ARI, -m2s_summary$Silhouette,
                   na.last = TRUE)
m2s_comparison <- m2s_summary[m2s_order, ]
print(m2s_comparison[, c("Scenario", "Best_k", "Silhouette",
                         "Smallest_cluster", "Successful_resamples",
                         "Mean_ARI", "Median_ARI")], row.names = FALSE)
m2_save_csv(m2s_comparison, file.path(m2s_dir, "scenario_comparison.csv"))
m2_save_csv(m2s_stability, file.path(m2s_dir, "stability_all_resamples.csv"))

m2s_plot_data <- m2s_comparison[is.finite(m2s_comparison$Silhouette) &
                               is.finite(m2s_comparison$Median_ARI), ]
if (nrow(m2s_plot_data)) {
  png(file.path(m2s_dir, "silhouette_vs_stability.png"), width = 1250, height = 750)
  par(mar = c(5, 5, 4, 2))
  plot(m2s_plot_data$Silhouette, m2s_plot_data$Median_ARI,
       xlab = "Mean silhouette width",
       ylab = "Median adjusted Rand index",
       main = "Sensitivity of residual sparse PCA clustering",
       xlim = range(c(0, m2s_plot_data$Silhouette)) + c(-0.02, 0.08),
       ylim = range(c(0, m2s_plot_data$Median_ARI)) + c(-0.04, 0.08),
       pch = 19, col = ifelse(m2s_plot_data$Remove == "PC1", "steelblue", "darkorange"))
  text(m2s_plot_data$Silhouette, m2s_plot_data$Median_ARI,
       labels = paste0(m2s_plot_data$Components, " SPC / ",
                       ifelse(m2s_plot_data$Scale_scores, "z", "raw")),
       pos = 3, cex = 0.8)
  legend("topleft", c("Remove PC1", "Remove PC1 and PC2"),
         col = c("steelblue", "darkorange"), pch = 19, bty = "n")
  dev.off()
}

cat("Sensitivity analysis completed. Review scenario_comparison.csv.\n")
cat("Do not automatically choose the top-ranked solution if separation/stability remain weak.\n")

# ============================================================
# 4. RETAIN THE REPORTED CONFIGURATION FOR INTERPRETATION
# ============================================================
# Retain the reported configuration for reproducibility, not because
# its top rank establishes well-separated or stable clusters.
m2_final_scenario <- "PC1_4SPC_standardized"
if (!m2_final_scenario %in% names(m2s_full)) stop("Reported scenario failed.")
m2_final_quality <- m2s_comparison[m2s_comparison$Scenario == m2_final_scenario, , drop = FALSE]
if (m2_final_quality$Successful_resamples != m2s_B ||
    !is.finite(m2_final_quality$Median_ARI)) {
  warning("Incomplete stability assessment for the reported configuration.")
}
if (m2s_comparison$Scenario[1] != m2_final_scenario) {
  warning("Reported configuration no longer ranks first by median ARI; review the grid.")
}
print(m2_final_quality)

# Reuse the already fitted sparse PCA and Ward partition to avoid
# fitting the selected solution twice.
m2_final_selected <- m2s_fits[["PC1_4"]]
m2_final_residual <- m2_final_selected$residual
m2_final_weights <- m2_final_selected$weights
m2_final_raw_scores <- m2_final_selected$scores
m2_final_scores <- as.data.frame(scale(m2_final_raw_scores))
m2_final_cluster <- factor(m2s_full[[m2_final_scenario]]$cluster)
m2_final_variance <- data.frame(
  Removed_PCs = "1",
  Residual_rank = qr(m2_final_residual, tol = 1e-7)$rank,
  Alpha = m2s_alpha,
  Residual_variance_pct = m2_final_selected$residual_pct,
  Residual_energy_pct = m2_final_selected$energy_pct,
  Nonzero_weights = m2_final_selected$nonzero
)
print(m2_final_variance)
m2_save_csv(m2_final_variance, file.path(m2_final_dir, "variance.csv"))
m2_final_sizes <- as.data.frame(table(Cluster = m2_final_cluster))
names(m2_final_sizes) <- c("Cluster", "N")
m2_save_csv(m2_final_sizes, file.path(m2_final_dir, "cluster_sizes.csv"))

# 5. Interpret the sparse patterns and clusters.
# Use correlations with the original standardized biomarkers as
# well as sparse weights: zero weights do not imply zero correlation.
m2_final_correlations <- cor(m2_final_X, m2_final_raw_scores)
print(round(m2_final_weights, 3))
print(round(m2_final_correlations, 3))
m2_save_csv(data.frame(Variable = rownames(m2_final_weights), m2_final_weights),
          file.path(m2_final_dir, "sparse_weights.csv"))
m2_save_csv(data.frame(Variable = rownames(m2_final_correlations), m2_final_correlations),
          file.path(m2_final_dir, "biomarker_score_correlations.csv"))

m2_final_profiles <- m2_cluster_profile(m2_final_X, m2_final_cluster)
m2_final_res_profiles <- m2_cluster_profile(m2_final_residual, m2_final_cluster)
print(m2_final_profiles)
m2_save_csv(m2_final_profiles, file.path(m2_final_dir, "original_profiles.csv"))
m2_save_csv(m2_final_res_profiles, file.path(m2_final_dir, "residual_profiles.csv"))

# ============================================================
# 6. ASSOCIATIONS WITH hs-CRP (UNADJUSTED)
# ============================================================
# Introduce the outcome only AFTER pattern discovery and cluster
# validation. complete_log already contains ln(hs-CRP).
m2_final_log_crp <- complete_log[[crp_var]]
stopifnot(length(m2_final_log_crp) == nrow(m2_final_X),
          all(is.finite(m2_final_log_crp)))
m2_final_reference <- names(which.max(table(m2_final_cluster)))
m2_final_pc_scores <- as.data.frame(scale(m2_final_T[, paste0("PC", 2:5), drop = FALSE]))
m2_final_data <- data.frame(
  log_hsCRP = m2_final_log_crp,
  hsCRP = exp(m2_final_log_crp),
  Cluster = relevel(m2_final_cluster, ref = m2_final_reference),
  m2_final_pc_scores,
  m2_final_scores
)
m2_final_cluster_medians <- aggregate(hsCRP ~ Cluster, m2_final_data, median)
print(m2_final_cluster_medians)
m2_save_csv(m2_final_cluster_medians, file.path(m2_final_dir, "cluster_CRP_medians.csv"))

# Compare continuous SPCs, PC2, four ordinary PCs, and exploratory clusters.
m2_final_models <- list(
  Sparse_PCA = lm(log_hsCRP ~ SPC1 + SPC2 + SPC3 + SPC4, data = m2_final_data),
  PC2_PC5 = lm(log_hsCRP ~ PC2 + PC3 + PC4 + PC5, data = m2_final_data),
  Cluster = lm(log_hsCRP ~ Cluster, data = m2_final_data)
)
m2_final_comparison <- data.frame(
  Model = names(m2_final_models),
  Purpose = c("Primary association",
              "Equal-dimension PCA comparator",
              "Exploratory clustering"),
  N = vapply(m2_final_models, nobs, numeric(1)),
  R2 = vapply(m2_final_models, function(fit) summary(fit)$r.squared, numeric(1)),
  Adjusted_R2 = vapply(m2_final_models, function(fit) summary(fit)$adj.r.squared, numeric(1))
)
print(m2_final_comparison)

# Convert log-scale effects to percent differences in geometric mean hs-CRP.
m2_final_effects <- do.call(rbind, lapply(names(m2_final_models), function(name) {
  effects <- m2_lm_effects(m2_final_models[[name]])
  data.frame(Model = name, Term = effects$Term,
             Reference = if (name == "Cluster") m2_final_reference else NA_character_,
             effects[, -1L, drop = FALSE], row.names = NULL)
}))
print(m2_final_effects)
m2_save_csv(m2_final_effects, file.path(m2_final_dir, "regression_effects.csv"))

m2_save_csv(m2_final_comparison, file.path(m2_final_dir, "model_comparison.csv"))

# ============================================================
# INTERPRETATION
# ============================================================
# Poor silhouette and resampling ARI imply weak separation and
# reproducibility.
# Interpret continuous SPC regression and the original-biomarker
# correlations. The model comparison above is in-sample.
capture.output(sessionInfo(), file = file.path(m2_final_dir, "session_info.txt"))
cat("Method 2 discovery and association analyses completed.\n")

# ============================================================
# 8. INTERNAL VALIDATION OF CONTINUOUS SPARSE PCA PATTERNS
# ============================================================
# Fixed reported setting: PC1 removed, four SPCs, alpha=0.01,
# beta=0.0001, standardized scores. Retrospective internal validation
# of a configuration previously explored on the full cohort.
# Run after the shared setup (before tuning) or after stages 1-7.
# This block does not repeat clustering.

m2v_dir <- file.path(m2_final_dir, "validation")
dir.create(m2v_dir, recursive = TRUE, showWarnings = FALSE)

m2v_X <- m2_final_X
m2v_y <- complete_log[[crp_var]]
m2v_n <- nrow(m2v_X)
m2v_k <- 4L
m2v_alpha <- 0.01
m2v_beta <- 0.0001
m2v_names <- paste0("SPC", seq_len(m2v_k))
stopifnot(ncol(m2v_X) == 8L, m2v_n >= 100L,
          length(m2v_y) == m2v_n, all(is.finite(m2v_y)))

#
# 7A. Same train/test split and folds as Method3.
#
m2v_K <- 10L

set.seed(123L)

m2v_train <- sort(sample.int(
  m2v_n, floor(0.70 * m2v_n)))

m2v_test <- setdiff(seq_len(m2v_n), m2v_train)

m2v_fold <- sample(rep(
  seq_len(m2v_K),
  length.out = length(m2v_train)))

m2_save_csv(
  data.frame(
    Row = seq_len(m2v_n),
    Original_row = rownames(complete_log),
    Split = ifelse(seq_len(m2v_n) %in% m2v_train,
                   "Training", "Test")),
  file.path(m2v_dir, "train_test_split.csv"))

m2_save_csv(
  data.frame(Row = m2v_train, Fold = m2v_fold),
  file.path(m2v_dir, "cv_fold_assignments.csv"))

# 7B. Leakage-free pipeline.
# Preprocessing is identical to corrected Method 3. Apply the
# training means, SDs, PCA rotation and sparse weights to new rows.
m2v_pipeline <- function(train, heldout) {
  x <- m2_refit_nutrients(train, heldout)
  x_tr <- x$train
  x_te <- x$test

  # Strip scale() metadata before prcomp(). Project by matrix
  # multiplication to avoid the double-scaling bug in predict.prcomp.
  attr(x_tr, "scaled:center") <- NULL
  attr(x_tr, "scaled:scale") <- NULL
  attr(x_te, "scaled:center") <- NULL
  attr(x_te, "scaled:scale") <- NULL
  pc <- prcomp(x_tr, center = FALSE, scale. = FALSE)
  stopifnot(isFALSE(pc$center), isFALSE(pc$scale),
            max(abs(colMeans(x_tr))) < 1e-7,
            max(abs(apply(x_tr, 2, sd) - 1)) < 1e-7)
  t_tr <- x_tr %*% pc$rotation
  t_te <- x_te %*% pc$rotation
  stopifnot(max(abs(t_tr - pc$x)) < 1e-7)
  pc_mu <- colMeans(t_tr)
  pc_sd <- apply(t_tr, 2, sd)
  stopifnot(all(is.finite(pc_sd) & pc_sd > 1e-8))
  zpc_tr <- scale(t_tr, center = pc_mu, scale = pc_sd)
  zpc_te <- scale(t_te, center = pc_mu, scale = pc_sd)

  # Remove only PC1, using the TRAINING direction on both sets.
  # Residualize in standardized nutrient space. No new scaling of
  # the residual biomarkers is performed.
  v1 <- pc$rotation[, 1, drop = FALSE]
  projection <- diag(ncol(x_tr)) - v1 %*% t(v1)
  r_tr <- x_tr %*% projection
  r_te <- x_te %*% projection
  colnames(r_tr) <- colnames(r_te) <- colnames(x_tr)
  stopifnot(max(abs(r_tr %*% v1)) < 1e-7,
            max(abs(r_te %*% v1)) < 1e-7)

  # Fit SPCA on training residuals only (same parameters as Method 2).
  set.seed(123)
  sp <- m2_fit_spca(r_tr, m2v_k, m2v_alpha, m2v_beta)
  W <- as.matrix(sp$loadings)
  fitted_scores <- as.matrix(sp$scores)
  colnames(W) <- colnames(fitted_scores) <- m2v_names
  rownames(W) <- colnames(x_tr)
  stopifnot(ncol(W) == m2v_k, all(is.finite(W)),
            all(is.finite(fitted_scores)), qr(fitted_scores, tol = 1e-7)$rank == m2v_k)

  # For sparsepca's documented score map Z = X_centered %*% W,
  # use the training residual means for both matrices.
  # Explicitly verify that this map reproduces the package's
  # stored fitted scores, including for older package versions.
  r_mu <- colMeans(r_tr)
  s_tr <- sweep(r_tr, 2, r_mu, "-") %*% W
  s_te <- sweep(r_te, 2, r_mu, "-") %*% W
  score_error <- max(abs(s_tr - fitted_scores))
  if (!is.finite(score_error) ||
      score_error > 1e-6 * max(1, max(abs(fitted_scores)))) {
    stop("SPCA score projection does not reproduce the fitted scores. Check sparsepca version and score convention.")
  }
  s_mu <- colMeans(s_tr)
  s_sd <- apply(s_tr, 2, sd)
  stopifnot(all(is.finite(s_sd) & s_sd > 1e-8))
  zsp_tr <- scale(s_tr, center = s_mu, scale = s_sd)
  zsp_te <- scale(s_te, center = s_mu, scale = s_sd)
  stopifnot(all(is.finite(zsp_te)), all(is.finite(zpc_te)))

  list(X_train = x_tr, X_test = x_te, PC_train = zpc_tr, PC_test = zpc_te,
       SPC_train = zsp_tr, SPC_test = zsp_te, weights = W,
       projection = projection, residual_mean = r_mu, score_mean = s_mu,
       score_sd = s_sd, score_error = score_error)
}

# Models and predictions (all on log-hs-CRP).
# The additional all-PC fit checks the original PCA representation
# and allows direct comparison with Method 3.
m2v_fit_models <- function(pipe, y_training) {
  d <- data.frame(log_hsCRP = y_training, pipe$PC_train, pipe$SPC_train)
  list(Intercept_only = lm(log_hsCRP ~ 1, data = d),
       PC2_PC5 = lm(log_hsCRP ~ PC2 + PC3 + PC4 + PC5, data = d),
       All_PCs = lm(reformulate(colnames(pipe$PC_train), response = "log_hsCRP"), data = d),
       Sparse_PCA = lm(log_hsCRP ~ SPC1 + SPC2 + SPC3 + SPC4, data = d))
}
m2v_predict <- function(models, PC, SPC) {
  d <- data.frame(PC, SPC)
  as.data.frame(lapply(models, function(fit) as.numeric(predict(fit, newdata = d))))
}
m2v_metrics <- function(y, pred) {
  c(RMSE = sqrt(mean((y - pred)^2)), MAE = mean(abs(y - pred)),
    R2 = 1 - sum((y - pred)^2) / sum((y - mean(y))^2))
}
m2v_checks <- function(pipe, models, y_training, pred) {
  # All-PC OLS must reproduce direct regression on the standardized
  # original biomarkers, even for validation/test participants.
  b <- lm.fit(cbind(Intercept = 1, pipe$X_train), y_training)$coefficients
  raw_pred <- as.numeric(cbind(Intercept = 1, pipe$X_test) %*% b)
  pc_error <- max(abs(raw_pred - pred$All_PCs))

  # Independently back-transform SPC coefficients to original space
  # and verify the resulting predictions on held-out participants.
  beta <- coef(models$Sparse_PCA)[m2v_names] / pipe$score_sd
  beta_x <- as.numeric(pipe$projection %*% pipe$weights %*% beta)
  intercept <- unname(coef(models$Sparse_PCA)[1]) -
    sum((as.numeric(pipe$residual_mean %*% pipe$weights) + pipe$score_mean) * beta)
  sparse_error <- max(abs(intercept + as.numeric(pipe$X_test %*% beta_x) - pred$Sparse_PCA))
  stopifnot(is.finite(pc_error), is.finite(sparse_error),
            pc_error < 1e-7, sparse_error < 1e-7)
  invisible(TRUE)
}

# 7C. Main training reference and held-out predictions.
# Test outcomes are not used in fitting the transformation/model.
m2v_final <- m2v_pipeline(m2v_train, m2v_test)
m2v_models <- m2v_fit_models(m2v_final, m2v_y[m2v_train])
m2v_train_pred <- m2v_predict(m2v_models, m2v_final$PC_train, m2v_final$SPC_train)
m2v_test_pred <- m2v_predict(m2v_models, m2v_final$PC_test, m2v_final$SPC_test)
m2v_checks(m2v_final, m2v_models, m2v_y[m2v_train], m2v_test_pred)

m2v_model_comparison <- do.call(rbind, lapply(names(m2v_models), function(name) {
  tr <- m2v_metrics(m2v_y[m2v_train], m2v_train_pred[[name]])
  te <- m2v_metrics(m2v_y[m2v_test], m2v_test_pred[[name]])
  data.frame(Model = name, N_Predictors = length(coef(m2v_models[[name]])) - 1L,
             N_train = length(m2v_train), N_test = length(m2v_test),
             Train_RMSE = tr["RMSE"], Train_R2 = tr["R2"],
             Test_RMSE = te["RMSE"], Test_MAE = te["MAE"], Test_R2 = te["R2"],
             row.names = NULL)
}))
print(m2v_model_comparison)
m2_save_csv(m2v_model_comparison, file.path(m2v_dir, "test_model_comparison.csv"))

# 7D. Sparse pattern stability across ten training resamples.
# Refit on nine of the ten training folds at a time; compare loadings
# after aligning order/sign by maximum absolute cosine.
# These refits do not use hs-CRP or evaluate predictive performance.
m2v_unit_columns <- function(W) {
  norms <- sqrt(colSums(W^2))
  stopifnot(all(is.finite(norms) & norms > 1e-8))
  sweep(W, 2, norms, "/")
}

m2v_align <- function(reference, candidate) {
  sim <- crossprod(m2v_unit_columns(reference), m2v_unit_columns(candidate))
  p <- ncol(reference)
  stopifnot(ncol(candidate) == p)
  perms <- as.matrix(expand.grid(rep(list(seq_len(p)), p)))
  perms <- perms[apply(perms, 1, function(x) length(unique(x)) == p), , drop = FALSE]
  merit <- apply(perms, 1, function(x) sum(abs(sim[cbind(seq_len(p), x)])))
  order <- as.integer(perms[which.max(merit), ])
  cos <- sim[cbind(seq_len(p), order)]
  list(order = order, sign = ifelse(cos < 0, -1, 1), abs_cosine = abs(cos))
}

m2v_stability <- list()
for (m2v_f in seq_len(m2v_K)) {
  m2v_tr <- m2v_train[m2v_fold != m2v_f]
  m2v_va <- m2v_train[m2v_fold == m2v_f]
  m2v_cv <- m2v_pipeline(m2v_tr, m2v_va)
  m2v_alignment <- m2v_align(m2v_final$weights, m2v_cv$weights)
  m2v_stability[[m2v_f]] <- data.frame(
    Fold = m2v_f, Reference_SPC = m2v_names,
    Matched_SPC = m2v_names[m2v_alignment$order],
    Sign_alignment = m2v_alignment$sign,
    Abs_loading_cosine = m2v_alignment$abs_cosine)
  cat("Method 2 validation fold", m2v_f, "of", m2v_K, "completed.\n")
}
m2v_stability_long <- do.call(rbind, m2v_stability)
m2v_stability_summary <- do.call(rbind, lapply(m2v_names, function(name) {
  d <- m2v_stability_long[m2v_stability_long$Reference_SPC == name, ]
  data.frame(SPC = name,
             Successful_folds = nrow(d),
             Mean_abs_loading_cosine = mean(d$Abs_loading_cosine),
             Median_abs_loading_cosine = median(d$Abs_loading_cosine),
             Min_abs_loading_cosine = min(d$Abs_loading_cosine))
}))
m2_save_csv(m2v_stability_summary, file.path(m2v_dir, "SPC_stability_summary.csv"))
print(m2v_stability_summary)

# 7E. Pattern interpretation and associations in validation data.
# Refit test associations on fixed training-defined scores; this refit
# is not used to calculate held-out prediction metrics.
m2v_train_assoc <- m2v_models$Sparse_PCA
m2v_test_assoc <- lm(log_hsCRP ~ SPC1 + SPC2 + SPC3 + SPC4,
                     data = data.frame(log_hsCRP = m2v_y[m2v_test], m2v_final$SPC_test))
m2v_effects <- function(fit, label) {
  effects <- m2_lm_effects(fit, m2v_names)
  data.frame(Sample = label, SPC = m2v_names, Beta_per_SD = effects$Beta,
             effects[, -(1:2), drop = FALSE], row.names = NULL)
}
m2v_train_effects <- m2v_effects(m2v_train_assoc, "Training")
m2v_test_effects <- m2v_effects(m2v_test_assoc, "Test")

m2v_cor_train <- cor(m2v_final$X_train, m2v_final$SPC_train)

m2_save_csv(data.frame(Variable = rownames(m2v_final$weights), m2v_final$weights),
          file.path(m2v_dir, "training_SPC_weights.csv"))
m2_save_csv(data.frame(Variable = rownames(m2v_cor_train), m2v_cor_train),
          file.path(m2v_dir, "training_biomarker_SPC_correlations.csv"))

# A single table linking each pattern to stability and associations.
# Pattern names reflect the training fit, not the original full-cohort fit.
m2v_pattern_summary <- data.frame(
  SPC = m2v_names,
  Higher_biomarkers = vapply(seq_len(m2v_k), function(i) {
    r <- m2v_cor_train[, i]; o <- order(r, decreasing = TRUE)
    paste(rownames(m2v_cor_train)[head(o[r[o] >= 0.25], 3)], collapse = "; ")
  }, character(1)),
  Lower_biomarkers = vapply(seq_len(m2v_k), function(i) {
    r <- m2v_cor_train[, i]; o <- order(r)
    paste(rownames(m2v_cor_train)[head(o[r[o] <= -0.25], 3)], collapse = "; ")
  }, character(1)),
  Train_beta = m2v_train_effects$Beta_per_SD,
  Test_beta = m2v_test_effects$Beta_per_SD,
  Train_percent_difference = m2v_train_effects$Percent_difference,
  Train_CI_low_pct = m2v_train_effects$CI_low_pct,
  Train_CI_high_pct = m2v_train_effects$CI_high_pct,
  Train_P_value = m2v_train_effects$P_value,
  Test_percent_difference = m2v_test_effects$Percent_difference,
  Test_CI_low_pct = m2v_test_effects$CI_low_pct,
  Test_CI_high_pct = m2v_test_effects$CI_high_pct,
  Test_P_value = m2v_test_effects$P_value,
  Median_loading_cosine = m2v_stability_summary$Median_abs_loading_cosine,
  Min_loading_cosine = m2v_stability_summary$Min_abs_loading_cosine
)

# 7F. Align full-cohort/training components for interpretation only.
# Low cosine similarity means labels should not be equated.
m2v_full_weight_path <- file.path(m2_final_dir, "sparse_weights.csv")
if (file.exists(m2v_full_weight_path)) {
  m2v_saved_weights <- read.csv(m2v_full_weight_path, stringsAsFactors = FALSE)
  stopifnot(all(c("Variable", m2v_names) %in% names(m2v_saved_weights)),
            identical(m2v_saved_weights$Variable, rownames(m2v_final$weights)))
  m2v_full_W <- as.matrix(m2v_saved_weights[, m2v_names, drop = FALSE])
  rownames(m2v_full_W) <- m2v_saved_weights$Variable
  m2v_full_alignment <- m2v_align(m2v_full_W, m2v_final$weights)
  m2v_match <- data.frame(Full_cohort_SPC = m2v_names,
                          Training_SPC = m2v_names[m2v_full_alignment$order],
                          Full_cohort_sign_alignment = m2v_full_alignment$sign,
                          Full_cohort_loading_cosine = m2v_full_alignment$abs_cosine,
                          Train_percent_difference_aligned =
                            100 * expm1(m2v_train_effects$Beta_per_SD[m2v_full_alignment$order] * m2v_full_alignment$sign),
                          Test_percent_difference_aligned =
                            100 * expm1(m2v_test_effects$Beta_per_SD[m2v_full_alignment$order] * m2v_full_alignment$sign))
  # Match rows by the training labels, not by component number.
  m2v_match_order <- match(m2v_pattern_summary$SPC, m2v_match$Training_SPC)
  stopifnot(!anyNA(m2v_match_order))
  m2v_pattern_summary <- cbind(
    m2v_pattern_summary,
    m2v_match[m2v_match_order, setdiff(names(m2v_match), "Training_SPC"), drop = FALSE]
  )
}
m2_save_csv(m2v_pattern_summary, file.path(m2v_dir, "SPC_pattern_summary.csv"))
print(m2v_pattern_summary)


# Visualize individual pattern stability.
png(file.path(m2v_dir, "SPC_stability.png"), width = 850, height = 650)
par(mar = c(5, 5, 4, 2))
boxplot(Abs_loading_cosine ~ Reference_SPC, data = m2v_stability_long,
        ylim = c(0, 1), xlab = "Training SPC", ylab = "Absolute loading cosine",
        main = "Sparse weight stability")
dev.off()
cat("Method 2 internal validation completed. Outputs:", m2v_dir, "\n")
cat("Method 2 completed. Results saved in:", m2_final_dir, "\n")
