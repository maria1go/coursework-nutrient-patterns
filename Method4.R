# ============================================================
# METHOD 4 - NUTRIENT PROFILES ACROSS INFLAMMATION LEVELS
# ============================================================
# Run after the full-cohort preprocessing, Method 1 and Method 2.
# The same participant order is required in m1_data,
# m2_final_data and m2_final_X.
#
# All analyses are exploratory and unadjusted. The GAMs describe
# biomarker/component scores as functions of log(hs-CRP).
# The restricted sensitivity analysis retains the full-cohort
# standardization and component definitions.

library(mgcv)

m4_outdir <- "method4_results"
dir.create(m4_outdir, showWarnings = FALSE)

# ------------------------------------------------------------
# PREPARATION: hs-CRP groups and nutrient biomarker matrix
# ------------------------------------------------------------

m4_crp <- m2_final_data$hsCRP

# Check the original hs-CRP concentrations and log transformation.
stopifnot(
  length(m4_crp) > 0L,
  all(is.finite(m4_crp)),
  all(m4_crp > 0),
  isTRUE(all.equal(log(m4_crp), m2_final_data$log_hsCRP))
)

# Method 4 starts with the full cohort; restriction occurs in F.
if (!any(m4_crp > 10)) {
  stop("Run Method 4 on the full cohort, including hs-CRP above 10 mg/L.")
}

m4_breaks <- quantile(m4_crp, probs = seq(0, 1, 0.2))

# Retain the original quintile boundaries and split Q5 at 10 mg/L.
stopifnot(all(diff(m4_breaks) > 0), m4_breaks[5] < 10)

m4_groups_alt <- cut(
  m4_crp,
  breaks = c(m4_breaks[1:5], 10, Inf),
  include.lowest = TRUE,
  labels = c("Very low", "Lower", "Middle", "Higher", "High", "Very high")
)

stopifnot(all(table(m4_groups_alt) > 1L))

m4_summary <- data.frame(
  Group = levels(m4_groups_alt),
  N = as.integer(table(m4_groups_alt)),
  Min_hsCRP = as.numeric(tapply(m4_crp, m4_groups_alt, min)),
  Median_hsCRP = as.numeric(tapply(m4_crp, m4_groups_alt, median)),
  Max_hsCRP = as.numeric(tapply(m4_crp, m4_groups_alt, max))
)

print(m4_summary)
write.csv(m4_summary,
          file.path(m4_outdir, "hsCRP_group_summary.csv"),
          row.names = FALSE)

m4_vars <- c(
  "LBXVIDMS", "LBXFER", "LBXVIC", "LBXVIA",
  "LBXVIE", "LBXGTC", "LBXBSE", "Carotenoid_score"
)

# Reuse the eight original biomarker variables from Method 2.
stopifnot(
  all(m4_vars %in% colnames(m2_final_X)),
  nrow(m2_final_X) == length(m4_crp)
)

m4_X <- scale(m2_final_X[, m4_vars, drop = FALSE])
stopifnot(all(is.finite(m4_X)))

m4_profiles <- aggregate(
  as.data.frame(m4_X),
  by = list(Group = m4_groups_alt),
  FUN = mean
)

print(m4_profiles, digits = 3)

m4_labels <- c(
  LBXVIDMS = "Vitamin D",
  LBXFER = "Ferritin",
  LBXVIC = "Vitamin C",
  LBXVIA = "Vitamin A",
  LBXVIE = "Alpha-tocopherol",
  LBXGTC = "Gamma-tocopherol",
  LBXBSE = "Selenium",
  Carotenoid_score = "Carotenoids"
)

write.csv(m4_profiles,
          file.path(m4_outdir, "biomarker_profiles.csv"),
          row.names = FALSE)

# ============================================================
# A. VISUALIZATION
# ============================================================

# A1. Heatmap

m4_heat <- t(as.matrix(m4_profiles[, m4_vars]))

rownames(m4_heat) <- m4_labels[m4_vars]
colnames(m4_heat) <- m4_profiles$Group

m4_limit <- max(abs(m4_heat))

png(file.path(m4_outdir, "biomarker_heatmap.png"),
    width = 1400, height = 1000, res = 130)

heatmap(
  m4_heat,
  Rowv = NA,
  Colv = NA,
  scale = "none",
  col = colorRampPalette(
    c("#2166AC", "white", "#B2182B")
  )(100),
  breaks = seq(-m4_limit, m4_limit, length.out = 101),
  margins = c(9, 12),
  main = "Nutrient profiles across hs-CRP groups"
)

dev.off()

# A2. Calculate group means and 95% confidence intervals

m4_levels <- levels(m4_groups_alt)

m4_stats <- do.call(rbind, lapply(m4_levels, function(g) {
  do.call(rbind, lapply(m4_vars, function(v) {

    x <- m4_X[m4_groups_alt == g, v]
    n <- length(x)
    se <- sd(x) / sqrt(n)
    margin <- qt(0.975, df = n - 1) * se

    data.frame(
      Group = g,
      Variable = v,
      N = n,
      Mean = mean(x),
      CI_low = mean(x) - margin,
      CI_high = mean(x) + margin
    )
  }))
}))

write.csv(m4_stats,
          file.path(m4_outdir, "biomarker_group_CIs.csv"),
          row.names = FALSE)

# A3. Individual nutrient trend plots

m4_ylim <- range(m4_stats$CI_low, m4_stats$CI_high, 0)

png(file.path(m4_outdir, "biomarker_trends.png"),
    width = 2000, height = 1100, res = 150)

par(mfrow = c(2, 4), mar = c(5, 4, 3, 1))

for (v in m4_vars) {

  d <- m4_stats[m4_stats$Variable == v, ]
  x <- seq_len(nrow(d))

  plot(
    x, d$Mean,
    type = "b", pch = 19,
    col = "#2166AC", lwd = 2,
    ylim = m4_ylim,
    xaxt = "n",
    xlab = "hs-CRP group",
    ylab = "Mean standardized biomarker",
    main = m4_labels[v]
  )

  axis(1, at = x,
       labels = c("Q1", "Q2", "Q3", "Q4", "Q5a", "Q5b"))

  abline(h = 0, lty = 2, col = "grey")

  arrows(
    x, d$CI_low, x, d$CI_high,
    angle = 90, code = 3, length = 0.04
  )
}

dev.off()

# ============================================================
# B. INTERMEDIATE GROUP COMPARISONS AND COMPONENT PROFILES
# ============================================================

# B1. Compare the Lower (Q2) and Higher (Q4) groups.
# Welch tests and Holm correction across the eight biomarkers.

m4_comparison <- do.call(rbind, lapply(m4_vars, function(v) {

  lower <- m4_X[m4_groups_alt == "Lower", v]
  higher <- m4_X[m4_groups_alt == "Higher", v]

  test <- t.test(higher, lower)

  data.frame(
    Variable = v,
    Biomarker = m4_labels[v],
    Mean_lower = mean(lower),
    Mean_higher = mean(higher),
    Difference_SD = mean(higher) - mean(lower),
    CI_low = test$conf.int[1],
    CI_high = test$conf.int[2],
    P_value = test$p.value
  )
}))

# Correct for multiple comparisons
m4_comparison$P_adjusted <- p.adjust(
  m4_comparison$P_value, method = "holm"
)

write.csv(
  m4_comparison,
  file.path(m4_outdir, "intermediate_group_comparison.csv"),
  row.names = FALSE
)

print(m4_comparison, digits = 4)

# B2. Profiles of the existing PC and sparse PC scores

# Verify matching hs-CRP observations.
stopifnot(isTRUE(all.equal(
  m1_data$log_hsCRP,
  m2_final_data$log_hsCRP
)))

# Identify existing PC and SPC scores
m4_pc_names <- intersect(
  paste0("PC", 1:8), names(m1_data)
)

m4_spc_names <- intersect(
  paste0("SPC", 1:4), names(m2_final_data)
)

stopifnot(
  all(paste0("PC", 2:8) %in% m4_pc_names),
  all(paste0("SPC", 1:4) %in% m4_spc_names),
  nrow(m1_data) == length(m4_crp),
  nrow(m2_final_data) == length(m4_crp)
)

# Standardize existing component scores
m4_pc_scores <- scale(m1_data[, m4_pc_names, drop = FALSE])

m4_spc_scores <- scale(
  m2_final_data[, m4_spc_names, drop = FALSE]
)

stopifnot(all(is.finite(m4_pc_scores)),
          all(is.finite(m4_spc_scores)))

# Component profiles across inflammation groups
m4_pc_profiles <- aggregate(
  as.data.frame(m4_pc_scores),
  by = list(Group = m4_groups_alt),
  FUN = mean
)

m4_spc_profiles <- aggregate(
  as.data.frame(m4_spc_scores),
  by = list(Group = m4_groups_alt),
  FUN = mean
)

write.csv(m4_pc_profiles,
          file.path(m4_outdir, "PC_profiles.csv"),
          row.names = FALSE)

write.csv(m4_spc_profiles,
          file.path(m4_outdir, "SPC_profiles.csv"),
          row.names = FALSE)

print(m4_pc_profiles, digits = 3)
print(m4_spc_profiles, digits = 3)

# ============================================================
# C. NONLINEAR ANALYSIS — GAM
# ============================================================

m4_gam_data <- data.frame(
  log_hsCRP = log(m4_crp),
  m4_X,
  m4_pc_scores,
  m4_spc_scores
)

m4_gam_vars <- setdiff(names(m4_gam_data), "log_hsCRP")

# Common model-fitting function: identical settings for the
# full cohort, cross-validation and restricted sensitivity analysis.
m4_fit_models <- function(v, model_data) {
  linear <- gam(
    reformulate("log_hsCRP", response = v),
    data = model_data,
    method = "ML"
  )

  nonlinear <- gam(
    as.formula(paste(v, "~ s(log_hsCRP, k = 5)")),
    data = model_data,
    method = "ML"
  )

  list(linear = linear, nonlinear = nonlinear)
}

m4_gam_models <- setNames(
  lapply(m4_gam_vars, m4_fit_models, model_data = m4_gam_data),
  m4_gam_vars
)

# Compare in-sample fit: summary(gam)$r.sq is adjusted R-squared.
m4_gam_comparison <- do.call(
  rbind, lapply(m4_gam_vars, function(v) {

    linear <- m4_gam_models[[v]]$linear
    nonlinear <- m4_gam_models[[v]]$nonlinear

    data.frame(
      Variable = v,
      EDF = summary(nonlinear)$s.table[1, "edf"],
      R2_linear = summary(linear)$r.sq,
      R2_GAM = summary(nonlinear)$r.sq,
      AIC_linear = AIC(linear),
      AIC_GAM = AIC(nonlinear),
      AIC_gain = AIC(linear) - AIC(nonlinear)
    )
  })
)

write.csv(
  m4_gam_comparison,
  file.path(m4_outdir, "GAM_comparison.csv"),
  row.names = FALSE
)

print(m4_gam_comparison, digits = 4)

# ============================================================
# D. VISUALIZATION OF GAM CURVES
# ============================================================

m4_grid <- data.frame(
  log_hsCRP = seq(
    min(log(m4_crp)),
    max(log(m4_crp)),
    length.out = 300
  )
)

m4_plot_gam <- function(vars, filename, rows, cols) {

  png(file.path(m4_outdir, filename),
      width = 2000, height = 1200, res = 150)
  on.exit(dev.off(), add = TRUE)

  par(mfrow = c(rows, cols), mar = c(4, 4, 3, 1))

  for (v in vars) {

    x <- exp(m4_grid$log_hsCRP)

    g <- predict(
      m4_gam_models[[v]]$nonlinear,
      newdata = m4_grid,
      se.fit = TRUE
    )

    l <- predict(
      m4_gam_models[[v]]$linear,
      newdata = m4_grid
    )

    lo <- g$fit - 1.96 * g$se.fit
    hi <- g$fit + 1.96 * g$se.fit

    plot(x, g$fit,
         log = "x", type = "n",
         ylim = range(lo, hi, l),
         xlab = "hs-CRP (mg/L)",
         ylab = "Standardized score",
         main = if (v %in% names(m4_labels))
           m4_labels[v] else v)

    polygon(c(x, rev(x)), c(lo, rev(hi)),
            col = "#2166AC30", border = NA)

    lines(x, g$fit, col = "#2166AC", lwd = 2)
    lines(x, l, lty = 2, col = "red")
    abline(h = 0, col = "grey")
    abline(v = 10, lty = 3)
  }

}

m4_plot_gam(
  m4_vars,
  "GAM_biomarker_curves.png",
  2, 4
)

m4_plot_gam(
  c(m4_pc_names, m4_spc_names),
  "GAM_component_curves.png",
  3, 4
)

# ============================================================
# E. 10-FOLD CROSS-VALIDATION OF BIOMARKER MODELS
# ============================================================

set.seed(123)

m4_fold <- integer(nrow(m4_gam_data))

# Balance inflammation groups across folds.
# Internal validation of biomarker models, conditional on preprocessing.
for (g in levels(m4_groups_alt)) {
  idx <- which(m4_groups_alt == g)
  m4_fold[idx] <- sample(
    rep(1:10, length.out = length(idx))
  )
}

m4_gam_cv <- do.call(rbind, lapply(m4_vars, function(v) {

  pred_linear <- pred_gam <- rep(NA_real_, nrow(m4_gam_data))

  for (f in 1:10) {

    train <- m4_gam_data[m4_fold != f, ]
    test <- m4_gam_data[m4_fold == f, ]

    models <- m4_fit_models(v, train)

    pred_linear[m4_fold == f] <- predict(models$linear, newdata = test)
    pred_gam[m4_fold == f] <- predict(models$nonlinear, newdata = test)
  }

  observed <- m4_gam_data[[v]]

  rmse_linear <- sqrt(mean((observed - pred_linear)^2))
  rmse_gam <- sqrt(mean((observed - pred_gam)^2))

  data.frame(
    Variable = v,
    CV_RMSE_linear = rmse_linear,
    CV_RMSE_GAM = rmse_gam,
    RMSE_improvement_pct =
      100 * (1 - rmse_gam / rmse_linear)
  )
}))

write.csv(
  m4_gam_cv,
  file.path(m4_outdir, "GAM_cross_validation.csv"),
  row.names = FALSE
)

print(m4_gam_cv, digits = 4)

# ============================================================
# F. SENSITIVITY ANALYSIS — hs-CRP <= 10 mg/L
# ============================================================

m4_restricted <- m4_gam_data[m4_crp <= 10, ]

cat("Remaining participants:", nrow(m4_restricted), "\n")

# Use representative hs-CRP levels from intermediate groups
m4_mid_crp <- c(
  median(m4_crp[m4_groups_alt == "Lower"]),
  median(m4_crp[m4_groups_alt == "Higher"])
)

m4_mid_grid <- data.frame(
  log_hsCRP = log(m4_mid_crp)
)

print(m4_mid_crp)

# Fit the same models in the restricted sample.
m4_sens_models <- setNames(
  lapply(m4_gam_vars, m4_fit_models, model_data = m4_restricted),
  m4_gam_vars
)

# Calculate fitted change between intermediate hs-CRP levels.
# Approximate pointwise confidence interval conditional on the fitted model.
m4_delta <- function(model) {

  L <- predict(
    model, newdata = m4_mid_grid,
    type = "lpmatrix"
  )

  D <- L[2, ] - L[1, ]

  estimate <- drop(D %*% coef(model))
  se <- sqrt(drop(D %*% vcov(model) %*% D))

  c(
    Estimate = estimate,
    CI_low = estimate - 1.96 * se,
    CI_high = estimate + 1.96 * se
  )
}

# Compare full and restricted models
m4_sensitivity <- do.call(
  rbind, lapply(m4_gam_vars, function(v) {

    full <- m4_gam_models[[v]]$nonlinear
    linear <- m4_sens_models[[v]]$linear
    nonlinear <- m4_sens_models[[v]]$nonlinear

    delta_full <- m4_delta(full)
    delta_restricted <- m4_delta(nonlinear)

    data.frame(
      Variable = v,
      EDF_full = summary(full)$s.table[1, "edf"],
      EDF_restricted = summary(nonlinear)$s.table[1, "edf"],
      R2_linear = summary(linear)$r.sq,
      R2_GAM = summary(nonlinear)$r.sq,
      AIC_gain = AIC(linear) - AIC(nonlinear),
      Difference_full = unname(delta_full["Estimate"]),
      Difference_restricted = unname(delta_restricted["Estimate"]),
      CI_low = unname(delta_restricted["CI_low"]),
      CI_high = unname(delta_restricted["CI_high"])
    )
  })
)

write.csv(
  m4_sensitivity,
  file.path(m4_outdir, "GAM_sensitivity_le10.csv"),
  row.names = FALSE
)

print(m4_sensitivity, digits = 4)
