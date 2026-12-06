# ============================================================
# METHOD 1: BASIC PCA -> SECONDARY PC CLUSTERING -> hs-CRP
# ============================================================
#
# Question: can secondary nutrient variation identify reproducible
# participant subgroups, and are they associated with inflammation?
#
# Required original objects:
# final_scaled, pca, pca_scores, complete_log, crp_var,
# carotenoid_vars, final_nutrient_vars.
#
# Pattern discovery and cluster selection are outcome-blind.
# ============================================================

# 1. INPUTS AND SETTINGS
# Install once if necessary: install.packages("cluster")
if (!requireNamespace("cluster", quietly = TRUE)) {
  stop("Install the cluster package before running Method 1.")
}

m1_required <- c("final_scaled", "pca", "pca_scores", "complete_log",
                 "crp_var", "carotenoid_vars", "final_nutrient_vars")
m1_missing <- m1_required[!vapply(m1_required, exists, logical(1), inherits = TRUE)]
if (length(m1_missing)) stop("Run basic PCA first. Missing: ", paste(m1_missing, collapse = ", "))


### Setting directory for outputs
m1_dir <- if (restrict_crp) "method1_outputs_restricted" else "method1_outputs"
dir.create(m1_dir, showWarnings = FALSE)


m1_X <- as.matrix(final_scaled)
m1_T <- as.matrix(pca_scores)
m1_P <- pca$rotation
m1_n <- nrow(m1_X)
m1_p <- ncol(m1_T)
stopifnot(m1_n >= 10L, m1_p >= 6L,
          nrow(m1_T) == m1_n, nrow(complete_log) == m1_n,
          identical(rownames(final_scaled), rownames(complete_log)),
          identical(rownames(pca_scores), rownames(complete_log)),
          identical(colnames(m1_X), rownames(m1_P)),
          identical(colnames(m1_T), colnames(m1_P)),
          all(is.finite(m1_X)), all(is.finite(m1_T)),
          all(c(carotenoid_vars, final_nutrient_vars, crp_var) %in% names(complete_log)))

# Same settings as Method 2.
m1_B <- 100L
m1_fraction <- 0.80
m1_min_size <- max(5L, ceiling(0.03 * m1_n))
m1_include_all_remaining <- TRUE # FALSE = only 8 Method 2-matched scenarios



# ============================================================
# 2. SELECT SECONDARY PC SUBSETS
# ============================================================

# Test all possible consecutive component counts after removing
# PC1 or PC1 and PC2, using raw and standardized PC scores.
# No hs-CRP information is used in this selection.

m1_scenarios <- expand.grid(
  Remove = c("PC1_PC2", "PC1"),
  Components = seq_len(m1_p - 1L),
  Scale_scores = c(FALSE, TRUE),
  stringsAsFactors = FALSE
)

# Exclude impossible component counts
m1_scenarios <- subset(
  m1_scenarios,
  Components <= m1_p - ifelse(Remove == "PC1", 1L, 2L)
)

# Remove redundant standardization of single-component solutions
m1_scenarios <- subset(
  m1_scenarios,
  !(Components == 1L & Scale_scores)
)

rownames(m1_scenarios) <- NULL

# Identify retained PCs
m1_pc_ids <- function(remove, components) {
  first <- if (remove == "PC1") 2L else 3L
  seq.int(from = first, length.out = components)
}

# Generate scenario names
m1_scenarios$Scenario <- with(
  m1_scenarios,
  paste(
    Remove,
    paste0(Components, "PC"),
    ifelse(Scale_scores, "standardized", "raw"),
    sep = "_"
  )
)

# List selected PCs in each scenario
m1_scenarios$Selected_PCs <- vapply(
  seq_len(nrow(m1_scenarios)),
  function(i) {
    paste(
      colnames(m1_T)[m1_pc_ids(
        m1_scenarios$Remove[i],
        m1_scenarios$Components[i]
      )],
      collapse = ","
    )
  },
  character(1)
)

# Raw scores preserve differences in explained variance.
# Standardization gives equal variance to each retained PC.
m1_scores <- function(scores, ids, standardize) {
  z <- scores[, ids, drop = FALSE]

  if (any(apply(z, 2, sd) < 1e-8)) {
    stop("A selected PC has near-zero variance.")
  }

  if (standardize) z <- scale(z)

  z
}

print(m1_scenarios)




# 3. HIERARCHICAL CLUSTERING AND NUMBER OF CLUSTERS
# Euclidean distance + agglomerative Ward.D2 clustering.
# Evaluate k = 2,...,8. Choose maximum mean silhouette among
# solutions with all clusters at least 3% of the cohort.
# If none meets minimum size, retain best silhouette for diagnosis,
# but flag it as ineligible for the primary exploratory choice.
m1_ward <- function(z) {
  d <- dist(z, method = "euclidean")
  hc <- hclust(d, method = "ward.D2")
  tab <- do.call(rbind, lapply(seq.int(2L, min(8L, nrow(z) - 1L)), function(k) {
    cl <- cutree(hc, k = k)
    data.frame(K = k,
               Silhouette = mean(cluster::silhouette(cl, d)[, 3]),
               Smallest_cluster = min(table(cl)))
  }))
  eligible <- which(tab$Smallest_cluster >= m1_min_size)
  size_met <- length(eligible) > 0L
  if (!size_met) eligible <- seq_len(nrow(tab))
  chosen <- eligible[which.max(tab$Silhouette[eligible])]
  list(k = tab$K[chosen], silhouette = tab$Silhouette[chosen],
       smallest = tab$Smallest_cluster[chosen], size_met = size_met,
       cluster = cutree(hc, k = tab$K[chosen]), silhouette_table = tab)
}

# Full-cohort clustering for each PC subset.
m1_summary <- m1_scenarios
m1_summary$Residual_variance_pct <- NA_real_
m1_summary$Retained_PC_variance_pct <- NA_real_
m1_summary$Residual_energy_pct <- NA_real_
m1_summary$Best_k <- NA_integer_
m1_summary$Silhouette <- NA_real_
m1_summary$Smallest_cluster <- NA_integer_
m1_summary$Min_size_met <- NA
m1_summary$Successful_resamples <- 0L
m1_summary$Mean_ARI <- NA_real_
m1_summary$Median_ARI <- NA_real_
m1_summary$ARI_Q25 <- NA_real_
m1_summary$ARI_Q75 <- NA_real_
m1_summary$Error <- ""
m1_full <- list()
m1_silhouette_all <- list()
m1_variances <- pca$sdev^2
stopifnot(length(m1_variances) == m1_p)

for (m1_i in seq_len(nrow(m1_scenarios))) {
  m1_id <- m1_scenarios$Scenario[m1_i]
  m1_ids <- m1_pc_ids(m1_scenarios$Remove[m1_i], m1_scenarios$Components[m1_i])
  m1_remaining <- seq.int(min(m1_ids), m1_p)
  # Ordinary PC scores are orthogonal; their variance contributions
  # can therefore be summed without double-counting.
  m1_summary$Residual_variance_pct[m1_i] <-
    100 * sum(m1_variances[m1_remaining]) / sum(m1_variances)
  m1_summary$Retained_PC_variance_pct[m1_i] <-
    100 * sum(m1_variances[m1_ids]) / sum(m1_variances)
  m1_summary$Residual_energy_pct[m1_i] <-
    100 * sum(m1_variances[m1_ids]) / sum(m1_variances[m1_remaining])
  m1_fit <- tryCatch(
    m1_ward(m1_scores(m1_T, m1_ids, m1_scenarios$Scale_scores[m1_i])),
    error = function(e) list(error = conditionMessage(e))
  )
  if (!is.null(m1_fit$error)) {
    m1_summary$Error[m1_i] <- m1_fit$error
    next
  }
  m1_full[[m1_id]] <- m1_fit
  m1_silhouette_all[[m1_id]] <- data.frame(Scenario = m1_id, m1_fit$silhouette_table)
  m1_summary$Best_k[m1_i] <- m1_fit$k
  m1_summary$Silhouette[m1_i] <- m1_fit$silhouette
  m1_summary$Smallest_cluster[m1_i] <- m1_fit$smallest
  m1_summary$Min_size_met[m1_i] <- m1_fit$size_met
  cat("Completed:", m1_id, "| k =", m1_fit$k,
      "| silhouette =", round(m1_fit$silhouette, 3), "\n")
}
write.csv(m1_summary, file.path(m1_dir, "scenario_comparison.csv"), row.names = FALSE)
if (!length(m1_full)) stop("All clustering scenarios failed; inspect scenario_comparison.csv.")
write.csv(do.call(rbind, m1_silhouette_all),
          file.path(m1_dir, "silhouette_all_k.csv"), row.names = FALSE)

# 4. STABILITY: REFIT THE ENTIRE UNSUPERVISED PIPELINE
# Refit carotenoid grouping, nutrient standardization and PCA on
# each 80% subsample, then cluster the same selected PC ranks.
# Keep the scenario's full-sample k fixed. Use the same subsample
# seeds as Method 2 so stability results are directly comparable.
m1_refit_pca <- function(rows) {
  car <- scale(as.matrix(complete_log[rows, carotenoid_vars, drop = FALSE]))
  x <- cbind(as.matrix(complete_log[rows, final_nutrient_vars, drop = FALSE]),
             Carotenoid_score = rowMeans(car))
  x <- x[, colnames(m1_X), drop = FALSE]
  x <- scale(x)
  if (any(!is.finite(x))) stop("Constant or invalid biomarker in subsample.")
  prcomp(x, center = FALSE, scale. = FALSE)
}

# Adjusted Rand index (label-invariant partition agreement).
m1_ari <- function(a, b) {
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
  (s - expected) / (top - expected)
}

m1_stability <- expand.grid(Iteration = seq_len(m1_B),
                            Scenario = m1_scenarios$Scenario,
                            stringsAsFactors = FALSE)
m1_stability$ARI <- NA_real_
m1_stability$Error <- ifelse(m1_stability$Scenario %in% names(m1_full),
                              "", "Full-sample scenario failed.")

for (m1_b in seq_len(m1_B)) {
  set.seed(1000L + m1_b)
  m1_idx <- sort(sample.int(m1_n, floor(m1_fraction * m1_n)))
  m1_sub <- tryCatch(m1_refit_pca(m1_idx),
                     error = function(e) list(error = conditionMessage(e)))
  if (!is.null(m1_sub$error)) {
    m1_stability$Error[m1_stability$Iteration == m1_b] <- m1_sub$error
    next
  }
  for (m1_i in seq_len(nrow(m1_scenarios))) {
    m1_id <- m1_scenarios$Scenario[m1_i]
    if (!m1_id %in% names(m1_full)) next
    m1_row <- which(m1_stability$Iteration == m1_b & m1_stability$Scenario == m1_id)
    m1_ids <- m1_pc_ids(m1_scenarios$Remove[m1_i], m1_scenarios$Components[m1_i])
    m1_res <- tryCatch({
      z <- m1_scores(m1_sub$x, m1_ids, m1_scenarios$Scale_scores[m1_i])
      cl <- cutree(hclust(dist(z), method = "ward.D2"), k = m1_full[[m1_id]]$k)
      list(ari = m1_ari(m1_full[[m1_id]]$cluster[m1_idx], cl))
    }, error = function(e) list(error = conditionMessage(e)))
    if (!is.null(m1_res$error)) {
      m1_stability$Error[m1_row] <- m1_res$error
    } else {
      m1_stability$ARI[m1_row] <- m1_res$ari
    }
  }
  write.csv(m1_stability, file.path(m1_dir, "stability_all_resamples.csv"), row.names = FALSE)
  cat("Stability resample", m1_b, "of", m1_B, "completed.\n")
}

for (m1_i in seq_len(nrow(m1_summary))) {
  m1_vals <- m1_stability$ARI[m1_stability$Scenario == m1_summary$Scenario[m1_i]]
  m1_vals <- m1_vals[is.finite(m1_vals)]
  m1_summary$Successful_resamples[m1_i] <- length(m1_vals)
  if (!length(m1_vals)) next
  m1_summary$Mean_ARI[m1_i] <- mean(m1_vals)
  m1_summary$Median_ARI[m1_i] <- median(m1_vals)
  m1_summary$ARI_Q25[m1_i] <- unname(quantile(m1_vals, 0.25))
  m1_summary$ARI_Q75[m1_i] <- unname(quantile(m1_vals, 0.75))
}
m1_comparison <- m1_summary[order(-m1_summary$Median_ARI,
                                  -m1_summary$Silhouette, na.last = TRUE), ]
write.csv(m1_comparison, file.path(m1_dir, "scenario_comparison.csv"), row.names = FALSE)
write.csv(m1_stability, file.path(m1_dir, "stability_all_resamples.csv"), row.names = FALSE)
print(m1_comparison[, c("Scenario", "Selected_PCs", "Best_k", "Silhouette",
                         "Smallest_cluster", "Successful_resamples", "Median_ARI")],
      row.names = FALSE)

# Plot the trade-off between separation and stability.
m1_plot <- m1_comparison[is.finite(m1_comparison$Silhouette) &
                           is.finite(m1_comparison$Median_ARI), ]
if (nrow(m1_plot)) {
  png(file.path(m1_dir, "silhouette_vs_stability.png"), width = 1250, height = 750)
  plot(m1_plot$Silhouette, m1_plot$Median_ARI,
       xlab = "Mean silhouette width", ylab = "Median adjusted Rand index",
       main = "Secondary PC clustering: separation versus stability",
       xlim = range(c(0, m1_plot$Silhouette)) + c(-0.02, 0.10),
       ylim = range(c(0, m1_plot$Median_ARI)) + c(-0.04, 0.08),
       pch = 19, col = ifelse(m1_plot$Remove == "PC1", "steelblue", "darkorange"))
  text(m1_plot$Silhouette, m1_plot$Median_ARI,
       labels = paste0(m1_plot$Components, " PC / ",
                       ifelse(m1_plot$Scale_scores, "z", "raw")),
       pos = 3, cex = 0.8)
  legend("topleft", c("Remove PC1", "Remove PC1 and PC2"),
         col = c("steelblue", "darkorange"), pch = 19, bty = "n")
  dev.off()
}

# Select the most stable eligible scenario, with silhouette as a
# tiebreaker. This is only an exploratory partition; being best
# relative to the other scenarios is not proof of good clustering.
m1_eligible <- which(m1_comparison$Min_size_met %in% TRUE &
                       m1_comparison$Successful_resamples == m1_B &
                       is.finite(m1_comparison$Median_ARI))
if (!length(m1_eligible)) {
  stop("No size-eligible scenario has complete stability results. Inspect the saved grid.")
}
m1_selected <- m1_comparison[m1_eligible[1], , drop = FALSE]
m1_id <- m1_selected$Scenario[1]
m1_ids <- m1_pc_ids(m1_selected$Remove[1], m1_selected$Components[1])
m1_cluster <- factor(m1_full[[m1_id]]$cluster)
m1_k <- m1_selected$Best_k[1]
write.csv(m1_selected, file.path(m1_dir, "cluster_quality.csv"), row.names = FALSE)
print(m1_selected)

# 5. CHARACTERIZE THE SELECTED PARTITION
# Report original standardized biomarker means and means in the
# reconstructed retained-PC subspace. This reconstruction is for
# interpretation only: all clustering was performed on PC scores.
m1_profile <- aggregate(as.data.frame(m1_X),
                         by = list(Cluster = m1_cluster), FUN = mean)
m1_projection <- m1_T[, m1_ids, drop = FALSE] %*% t(m1_P[, m1_ids, drop = FALSE])
colnames(m1_projection) <- colnames(m1_X)
m1_projected_profile <- aggregate(as.data.frame(m1_projection),
                                   by = list(Cluster = m1_cluster), FUN = mean)
m1_sizes <- as.data.frame(table(m1_cluster))
names(m1_sizes) <- c("Cluster", "N")
write.csv(m1_sizes, file.path(m1_dir, "cluster_sizes.csv"), row.names = FALSE)
write.csv(m1_profile, file.path(m1_dir, "original_profiles.csv"), row.names = FALSE)
write.csv(m1_projected_profile, file.path(m1_dir, "selected_PC_profiles.csv"), row.names = FALSE)
write.csv(data.frame(Variable = rownames(m1_P), m1_P[, m1_ids, drop = FALSE]),
          file.path(m1_dir, "selected_PC_loadings.csv"), row.names = FALSE)
print(m1_profile)



m1_limit <- max(abs(as.matrix(m1_profile[, -1, drop = FALSE])),
                abs(as.matrix(m1_projected_profile[, -1, drop = FALSE])), 1e-8)
m1_heatmap <- function(profile, filename, main) {
  mat <- as.matrix(profile[, -1, drop = FALSE])
  p <- ncol(mat)
  k <- nrow(mat)
  png(filename, width = 1100, height = 800)
  par(mar = c(6, 11, 5, 2))
  image(seq_len(k), seq_len(p), mat[, p:1, drop = FALSE],
        col = colorRampPalette(c("steelblue3", "white", "firebrick3"))(101),
        zlim = c(-m1_limit, m1_limit), axes = FALSE,
        xlab = "Cluster", ylab = "", main = main)
  axis(1, at = seq_len(k), labels = profile$Cluster)
  axis(2, at = seq_len(p), labels = rev(colnames(mat)), las = 2)
  for (i in seq_len(k)) for (j in seq_len(p)) {
    text(i, p - j + 1L, sprintf("%.2f", mat[i, j]), cex = 0.85)
  }
  box()
  mtext(sprintf("Blue = lower; red = higher (range: +/-%.2f)", m1_limit),
        side = 1, line = 4, cex = 0.8)
  dev.off()
}
m1_heatmap(m1_profile, file.path(m1_dir, "original_profiles_heatmap.png"),
           "Mean original standardized nutrient biomarkers")
m1_heatmap(m1_projected_profile, file.path(m1_dir, "selected_PC_profiles_heatmap.png"),
           "Mean nutrients reconstructed from selected PCs")

# Selected Ward dendrogram and silhouette plot.
m1_z <- m1_scores(m1_T, m1_ids, m1_selected$Scale_scores[1])
m1_d <- dist(m1_z)
m1_hc <- hclust(m1_d, method = "ward.D2")
png(file.path(m1_dir, "hierarchical_dendrogram.png"), width = 1100, height = 650)
plot(m1_hc, labels = FALSE, hang = -1, main = paste("Ward.D2:", m1_id))
rect.hclust(m1_hc, k = m1_k, border = seq_len(m1_k) + 1L)
dev.off()
png(file.path(m1_dir, "hierarchical_silhouette.png"), width = 850, height = 600)
plot(m1_full[[m1_id]]$silhouette_table$K,
     m1_full[[m1_id]]$silhouette_table$Silhouette, type = "b",
     xlab = "Number of clusters", ylab = "Average silhouette width")
abline(v = m1_k, lty = 2)
dev.off()
rm(m1_d, m1_hc)

# 6. OUTCOME ASSOCIATIONS: AFTER CLUSTER SELECTION
# hs-CRP was log-transformed in the original preprocessing.
# Cluster membership as the
# only predictor is an unadjusted linear regression, not MVA.
# Use the largest cluster as reference, not the one with lowest CRP.
m1_log_crp <- complete_log[[crp_var]]
stopifnot(length(m1_log_crp) == m1_n, all(is.finite(m1_log_crp)))
m1_reference <- names(which.max(table(m1_cluster)))

# Use all secondary PCs independently of clustering selection
m1_reg_ids <- seq.int(2L, ncol(m1_T))

m1_data <- data.frame(
  log_hsCRP = m1_log_crp,
  hsCRP = exp(m1_log_crp),
  Cluster = relevel(m1_cluster, ref = m1_reference),
  as.data.frame(scale(m1_T[, m1_reg_ids, drop = FALSE]))
)

m1_models <- list(
  Cluster = lm(log_hsCRP ~ Cluster, data = m1_data),
  
  Continuous_PC = lm(
    reformulate(colnames(m1_T)[m1_reg_ids],
                response = "log_hsCRP"),
    data = m1_data
  )
)


m1_model_comparison <- data.frame(
  Model = names(m1_models),
  N = vapply(m1_models, nobs, numeric(1)),
  R2 = vapply(m1_models, function(fit) summary(fit)$r.squared, numeric(1)),
  Adjusted_R2 = vapply(m1_models, function(fit) summary(fit)$adj.r.squared, numeric(1))
)
m1_effects <- do.call(rbind, lapply(names(m1_models), function(name) {
  fit <- m1_models[[name]]
  ct <- coef(summary(fit))[-1, , drop = FALSE]
  ci <- confint(fit)[rownames(ct), , drop = FALSE]
  data.frame(Model = name, Term = rownames(ct),
             Reference = if (name == "Cluster") m1_reference else NA_character_,
             Beta = ct[, 1], Percent_difference = 100 * expm1(ct[, 1]),
             CI_low_pct = 100 * expm1(ci[, 1]),
             CI_high_pct = 100 * expm1(ci[, 2]), P_value = ct[, 4],
             row.names = NULL)
}))
write.csv(m1_model_comparison, file.path(m1_dir, "model_comparison.csv"), row.names = FALSE)
write.csv(m1_effects, file.path(m1_dir, "regression_effects.csv"), row.names = FALSE)
write.csv(aggregate(hsCRP ~ Cluster, m1_data, median),
          file.path(m1_dir, "cluster_CRP_medians.csv"), row.names = FALSE)
capture.output(lapply(m1_models, summary),
               file = file.path(m1_dir, "regression_summaries.txt"))
print(m1_model_comparison)
print(m1_effects)
png(file.path(m1_dir, "cluster_CRP_boxplot.png"), width = 850, height = 600)
boxplot(log_hsCRP ~ Cluster, data = m1_data,
        xlab = "Cluster", ylab = "ln(hs-CRP)", main = "Inflammation by exploratory nutrient cluster")
dev.off()


capture.output(sessionInfo(), file = file.path(m1_dir, "session_info.txt"))
cat("Method 1 completed. Results saved in:", m1_dir, "\n")
# Interpretation: weak silhouette/ARI = no robust evidence of distinct
# participant groups under these configurations. Even significant CRP
# differences do not validate poorly separated clusters.
# All regression R2 values are in-sample, not predictive validation.
# The findings are unadjusted and exploratory, not causal.
