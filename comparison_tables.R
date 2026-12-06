# APPENDIX: unrestricted vs restricted (hs-CRP <10) comparison
# Run once after generating BOTH sets of output folders. 


cmp_full_root <- "."
cmp_restricted_root <- "."
cmp_dirs <- list(
  PCA = c("Preprocessing_PCA", "Preprocessing_PCA_restricted"),
  M1  = c("method1_outputs", "method1_outputs_restricted"),
  M2  = c("method2_outputs", "method2_outputs_restricted"),
  M3  = c("method3_outputs", "method3_outputs_restricted"))
cmp_outdir <- "restricted_comparison"

# Read paired results and named loading/correlation matrices.
cmp_read <- function(method, filename) {
  paths <- file.path(c(cmp_full_root, cmp_restricted_root), cmp_dirs[[method]], filename)
  if (!all(file.exists(paths))) stop("Missing comparison input: ", paste(paths[!file.exists(paths)], collapse = ", "))
  lapply(paths, read.csv, check.names = FALSE, stringsAsFactors = FALSE)
}
cmp_matrix <- function(method, filename) {
  lapply(cmp_read(method, filename), function(d) {
    M <- as.matrix(d[, -1, drop = FALSE]); rownames(M) <- d[[1]]
    stopifnot(is.numeric(M), all(is.finite(M)), !anyDuplicated(rownames(M)))
    M
  })
}
cmp_get <- function(d, key, column, ids) {
  stopifnot(all(c(key, column) %in% names(d)))
  d[[column]][match(ids, d[[key]])]
}

# Match each component exactly once by maximum absolute loading cosine.
# With 8 PCs or 4 SPCs, all possible assignments are small enough to evaluate.
cmp_permutations <- function(x) {
  if (length(x) == 1) return(matrix(x, nrow = 1))
  do.call(rbind, lapply(seq_along(x), function(i) cbind(x[i], cmp_permutations(x[-i]))))
}
cmp_align <- function(A, B) {
  stopifnot(setequal(rownames(A), rownames(B)), ncol(A) == ncol(B))
  B <- B[rownames(A), , drop = FALSE]
  unit <- function(W) {
    norm <- sqrt(colSums(W^2)); stopifnot(all(norm > 0))
    sweep(W, 2, norm, "/")
  }
  S <- crossprod(unit(A), unit(B))
  p <- cmp_permutations(seq_len(ncol(A)))
  merit <- apply(p, 1, function(i) sum(abs(S[cbind(seq_len(ncol(A)), i)])))
  j <- p[which.max(merit), ]
  s <- S[cbind(seq_len(ncol(A)), j)]
  list(full = colnames(A), restricted = colnames(B)[j],
       sign = ifelse(s < 0, -1, 1), cosine = abs(s))
}

# Descriptions use the same |loading/correlation| >= .25 rule throughout.
cmp_labels <- c(LBXVIDMS="vitamin D", LBXFER="ferritin", LBXVIC="vitamin C", LBXVIA="vitamin A",
                LBXVIE="alpha-tocopherol", LBXGTC="gamma-tocopherol", LBXBSE="selenium", Carotenoid_score="carotenoids")
cmp_description <- function(x) {
  name <- unname(cmp_labels[names(x)])
  name[is.na(name)] <- names(x)[is.na(name)]
  hi <- name[x >= .25]; lo <- name[x <= -.25]
  paste(c(if (length(hi)) paste("Higher", paste(hi, collapse = ", ")),
          if (length(lo)) paste("Lower", paste(lo, collapse = ", "))), collapse = "; ")
}
cmp_regression <- function(method, model) {
  lapply(cmp_read(method, "regression_effects.csv"), function(d) {
    d <- d[d$Model == model, , drop = FALSE]
    data.frame(Component = d$Term, Beta = d$Beta, P = d$P_value)
  })
}
cmp_components <- function(weights, composition, effects) {
  a <- cmp_align(weights[[1]], weights[[2]])
  C1 <- composition[[1]][, a$full, drop = FALSE]
  C2 <- sweep(composition[[2]][rownames(C1), a$restricted, drop = FALSE], 2, a$sign, "*")
  b1 <- cmp_get(effects[[1]], "Component", "Beta", a$full)
  b2 <- cmp_get(effects[[2]], "Component", "Beta", a$restricted) * a$sign
  data.frame(Unrestricted_component = a$full, Restricted_component = a$restricted,
             Abs_loading_cosine = round(a$cosine, 4),
             Unrestricted_pattern = apply(C1, 2, cmp_description),
             Restricted_pattern = apply(C2, 2, cmp_description),
             Unrestricted_CRP_pct = 100 * expm1(b1), Restricted_CRP_pct = 100 * expm1(b2),
             Unrestricted_P = cmp_get(effects[[1]], "Component", "P", a$full),
             Restricted_P = cmp_get(effects[[2]], "Component", "P", a$restricted),
             row.names = NULL)
}
cmp_extra <- function(table, data, key, column) {
  table[[paste0("Unrestricted_", column)]] <- cmp_get(data[[1]], key, column, table$Unrestricted_component)
  table[[paste0("Restricted_", column)]] <- cmp_get(data[[2]], key, column, table$Restricted_component)
  table
}

# 1. Basic PCA and Method 1: the same underlying PC basis.
cmp_pca_W <- cmp_matrix("PCA", "PCA_loadings.csv")
cmp_m1_effects <- cmp_regression("M1", "Continuous_PC")
# Both continuous models must include every secondary PC, regardless
# of the clustering scenario. Do not compare old subset-based regressions.
for (i in 1:2) {
  expected <- setdiff(colnames(cmp_pca_W[[i]]), "PC1")
  observed <- cmp_m1_effects[[i]]$Component
  if (!setequal(expected, observed) || anyDuplicated(observed)) {
    stop("Method 1 (", c("unrestricted", "restricted")[i],
         "): Continuous_PC must contain all secondary PCs. ",
         "Rerun the corrected Method 1 before comparing results.")
  }
}
cmp_pca_m1 <- cmp_components(cmp_pca_W, cmp_pca_W, cmp_m1_effects)
cmp_pca_m1 <- cmp_extra(cmp_pca_m1, cmp_read("PCA", "PCA_variance.csv"), "PC", "Variance_percent")
# PC1 has NA regression effects because it is intentionally excluded.
# All secondary PCs are compared using the same regression specification.

# 2. Method 2: full-cohort sparse patterns AND held-out associations.
cmp_m2_full <- cmp_components(cmp_matrix("M2", "sparse_weights.csv"),
                             cmp_matrix("M2", "biomarker_score_correlations.csv"),
                             cmp_regression("M2", "Sparse_PCA"))
cmp_m2_v <- cmp_read("M2", "validation/SPC_pattern_summary.csv")
cmp_m2_test <- cmp_components(cmp_matrix("M2", "validation/training_SPC_weights.csv"),
                             cmp_matrix("M2", "validation/training_biomarker_SPC_correlations.csv"),
                             lapply(cmp_m2_v, function(d) data.frame(Component=d$SPC, Beta=d$Test_beta, P=d$Test_P_value)))
cmp_m2_full$Unrestricted_Min_loading_cosine <- NA_real_
cmp_m2_full$Restricted_Min_loading_cosine <- NA_real_
cmp_m2_test <- cmp_extra(cmp_m2_test, cmp_m2_v, "SPC", "Min_loading_cosine")
cmp_m2 <- rbind(data.frame(Analysis="Full cohort", cmp_m2_full),
                data.frame(Analysis="Held-out", cmp_m2_test))

# 3. Method 3: training-fitted PC definitions and held-out associations.
cmp_m3_p <- cmp_read("M3", "PC_pattern_summary.csv")
cmp_m3 <- cmp_components(cmp_matrix("M3", "training_PCA_loadings.csv"),
                         cmp_matrix("M3", "training_biomarker_PC_correlations.csv"),
                         lapply(cmp_m3_p, function(d) data.frame(Component=d$PC, Beta=d$Beta_CV_test, P=d$Test_P_value)))
cmp_m3 <- cmp_extra(cmp_m3, cmp_m3_p, "PC", "Selected_CV")
cmp_m3 <- cmp_extra(cmp_m3, cmp_read("M3", "PC_loading_stability.csv"), "PC", "Min_abs_cosine")
# A missing test effect means not tested in the selected model, not nonsignificant.

# 4. Cohort size and performance summary for Methods 1-3.
# Method 1 uses continuous regression on every secondary PC.
# Clustering metrics are excluded from this sensitivity comparison.
cmp_metric <- function(method, metric, pair, column, model = NULL) {
  v <- lapply(pair, function(d) {
    stopifnot(column %in% names(d))
    if (!is.null(model)) {
      stopifnot(model %in% d$Model)
      cmp_get(d, "Model", column, model)
    } else d[[column]][1]
  })
  stopifnot(all(lengths(v) == 1))
  data.frame(Method = method, Metric = metric, Unrestricted = as.character(v[[1]]), Restricted = as.character(v[[2]]))
}
cmp_m1_models <- cmp_read("M1", "model_comparison.csv")
cmp_m2_models <- cmp_read("M2", "model_comparison.csv")
cmp_m2_test_models <- cmp_read("M2", "validation/test_model_comparison.csv")
cmp_m3_models <- cmp_read("M3", "test_model_comparison.csv")
cmp_m3_blocks <- cmp_read("M3", "full_cohort_block_comparison.csv")

# Catch accidental comparisons of files from different preprocessing runs.
for (i in 1:2) {
  n <- cmp_get(cmp_m1_models[[i]], "Model", "N", "Continuous_PC")
  stopifnot(all(cmp_m2_models[[i]]$N == n),
            all(cmp_m2_test_models[[i]]$N_train + cmp_m2_test_models[[i]]$N_test == n),
            all(cmp_m3_models[[i]]$N_train + cmp_m3_models[[i]]$N_test == n))
}

cmp_summary <- do.call(rbind, list(
  cmp_metric("Cohort", "Participants",
             cmp_m1_models, "N", "Continuous_PC"),
  
  cmp_metric("Method 1", "PC2-PC8 R2 (in-sample)",
             cmp_m1_models, "R2", "Continuous_PC"),
  
  cmp_metric("Method 2", "Sparse PCA R2",
             cmp_m2_models, "R2", "Sparse_PCA"),
  cmp_metric("Method 2", "Sparse PCA test R2",
             cmp_m2_test_models, "Test_R2", "Sparse_PCA"),
  
  cmp_metric("Method 3", "Selected PCs",
             cmp_m3_models, "PCs", "CV_selected"),
  cmp_metric("Method 3", "PC1-PC2 adjusted R2",
             cmp_m3_blocks, "Adjusted_R2", "Dominant_PC1_2"),
  cmp_metric("Method 3", "PC3-PC8 adjusted R2",
             cmp_m3_blocks, "Adjusted_R2", "Secondary_PC3_8"),
  cmp_metric("Method 3", "Selected model test R2",
             cmp_m3_models, "Test_R2", "CV_selected"),
  cmp_metric("Method 3", "All PCs test R2",
             cmp_m3_models, "Test_R2", "All_PCs")
))

# Check that the restricted dataset actually contains fewer participants.
stopifnot(as.numeric(cmp_summary$Restricted[1]) < as.numeric(cmp_summary$Unrestricted[1]))
dir.create(cmp_outdir, showWarnings = FALSE, recursive = TRUE)
write.csv(cmp_summary, file.path(cmp_outdir, "method_comparison.csv"), row.names = FALSE)
write.csv(cmp_pca_m1, file.path(cmp_outdir, "PCA_Method1_comparison.csv"), row.names = FALSE)
write.csv(cmp_m2, file.path(cmp_outdir, "Method2_comparison.csv"), row.names = FALSE)
write.csv(cmp_m3, file.path(cmp_outdir, "Method3_comparison.csv"), row.names = FALSE)
cat("Comparison tables saved in:", cmp_outdir, "\n")
