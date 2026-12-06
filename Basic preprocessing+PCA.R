# ============================================================
# NHANES INITIAL DATA ANALYSIS
# Folate excluded from primary analysis
# ============================================================
# ------------------------------------------------------------
# 1. SET WORKING DIRECTORY
# ------------------------------------------------------------

# Check working directory
getwd()


#### ARE hs-CRP > 10 mg/L excluded? 
restrict_crp <- FALSE  # TRUE = restricted to CRP < 10 

basic_outdir <- if (restrict_crp) {
  "Preprocessing_PCA_restricted"
} else {
  "Preprocessing_PCA"
}

dir.create(basic_outdir, showWarnings = FALSE)

# ------------------------------------------------------------
# 2. LOAD RAW MERGED CSV FILE
# ------------------------------------------------------------
data <- read.csv("NHANES_all_merged.csv")
# Total number of respondents
cat("Total respondents:", nrow(data), "\n")
# ------------------------------------------------------------
# 3. SELECT VARIABLES
# ------------------------------------------------------------
# Outcome
crp_var <- "LBXHSCRP"
# Micronutrients
# Folate (LBDFOT) excluded because of high missingness
nutrient_vars <- c(
  "LBXVIDMS",   # Vitamin D
  "LBXFER",     # Ferritin
  "LBXVIC",     # Vitamin C
  "LBXVIA",     # Vitamin A
  "LBXVIE",     # Alpha-tocopherol
  "LBXALC",     # Alpha-carotene
  "LBXBEC",     # Trans-beta-carotene
  "LBXCBC",     # Cis-beta-carotene
  "LBXGTC",     # Gamma-tocopherol
  "LBXLUZ",     # Lutein + zeaxanthin
  "LBXLCC",     # Lycopene
  "LBXBSE"      # Selenium
)
variables <- c(crp_var, nutrient_vars)


# ============================================================
# OPTIONAL RESTRICTION OF hs-CRP
# ============================================================

# DEPENDS ON restrict_crp in the beginning! 

if (restrict_crp) {
  data <- data[
    is.na(data[[crp_var]]) | data[[crp_var]] <= 10,
    , drop = FALSE
  ]
}


# ------------------------------------------------------------
# 4. COMPLETE-CASE SAMPLE SIZE
# ------------------------------------------------------------
complete <- data[complete.cases(data[, variables]), variables]
cat("Complete respondents:", nrow(complete), "\n")

# Create complete-case dataset
complete <- data[complete.cases(data[, variables]), variables]

cat("Restricted analysis:", restrict_crp, "\n")
cat("Complete respondents:", nrow(complete), "\n")


# ------------------------------------------------------------
# 5. MISSING DATA
# ------------------------------------------------------------
missing_n <- sapply(data[, variables], function(x) sum(is.na(x)))
missing_percent <- sapply(
  data[, variables],
  function(x) mean(is.na(x)) * 100
)
missing_table <- data.frame(
  Variable = variables,
  Missing_n = missing_n,
  Missing_percent = round(missing_percent, 2)
)
print(missing_table)
write.csv(
  missing_table,
  file.path(basic_outdir, "initial_missing_data.csv"),
  row.names = FALSE
)
# ------------------------------------------------------------
# 6. DESCRIPTIVE STATISTICS
# ------------------------------------------------------------
descriptive_table <- data.frame(
  Variable = variables,
  N = sapply(data[, variables],
             function(x) sum(!is.na(x))),
  Mean = sapply(data[, variables],
                function(x) mean(x, na.rm = TRUE)),
  SD = sapply(data[, variables],
              function(x) sd(x, na.rm = TRUE)),
  Median = sapply(data[, variables],
                  function(x) median(x, na.rm = TRUE)),
  Minimum = sapply(data[, variables],
                   function(x) min(x, na.rm = TRUE)),
  Maximum = sapply(data[, variables],
                   function(x) max(x, na.rm = TRUE))
)
# Round numerical results
descriptive_table[, 3:7] <-
  round(descriptive_table[, 3:7], 3)
print(descriptive_table)
write.csv(
  descriptive_table,
  file.path(basic_outdir,"initial_descriptive_statistics.csv"),
  row.names = FALSE
)
# ------------------------------------------------------------
# 7. SKEWNESS
# ------------------------------------------------------------
# Basic moment-based skewness:
# third central moment / SD^3
skewness <- function(x) {
  x <- x[!is.na(x)]
  mean((x - mean(x))^3) / sd(x)^3
}
original_skewness <- sapply(
  data[, variables],
  skewness
)
skewness_table <- data.frame(
  Variable = variables,
  Skewness = round(original_skewness, 3)
)
print(skewness_table)
write.csv(
  skewness_table,
  file.path(basic_outdir,"initial_skewness.csv"),
  row.names = FALSE
)
# ------------------------------------------------------------
# 8. ORIGINAL HISTOGRAMS
# ------------------------------------------------------------
dir.create(file.path(basic_outdir, "initial_histograms"),
           showWarnings = FALSE, recursive = TRUE)

for (v in variables) {
  png(
    filename = file.path(basic_outdir, "initial_histograms",
                         paste0(v, "_histogram.png")),
    width = 800,
    height = 600
  )
  
  hist(
    data[[v]],
    breaks = 30,
    main = paste("Distribution of", v),
    xlab = v
  )
  
  dev.off()
}

# ============================================================
# LOG TRANSFORMATION
# ============================================================
# ------------------------------------------------------------
# 9. CHECK THAT VALUES ARE POSITIVE
# ------------------------------------------------------------
# Natural logarithm requires values > 0
minimum_values <- sapply(
  data[, variables],
  function(x) min(x, na.rm = TRUE)
)
print(minimum_values)
if (any(minimum_values <= 0)) {
  warning(
    "At least one variable contains zero or negative values."
  )
}
# ------------------------------------------------------------
# 10. CREATE LOG-TRANSFORMED DATA
# ------------------------------------------------------------
# Keep original dataset unchanged
log_data <- data
for (v in variables) {
  log_data[[v]] <- log(data[[v]])
}
# ------------------------------------------------------------
# 11. CALCULATE SKEWNESS AFTER LOG TRANSFORMATION
# ------------------------------------------------------------
log_skewness <- sapply(
  log_data[, variables],
  skewness
)
log_skewness_table <- data.frame(
  Variable = variables,
  Original_skewness = round(original_skewness, 3),
  Log_skewness = round(log_skewness, 3)
)
print(log_skewness_table)
write.csv(
  log_skewness_table,
  file.path(basic_outdir, "skewness_before_after_log.csv"),
  row.names = FALSE
)
# ------------------------------------------------------------
# 12. HISTOGRAMS AFTER LOG TRANSFORMATION
# ------------------------------------------------------------
dir.create(
  file.path(basic_outdir, "log_histograms"),
  showWarnings = FALSE,
  recursive = TRUE
)

for (v in variables) {
  png(
    filename = file.path(basic_outdir, "log_histograms",
                         paste0(v, "_log_histogram.png")),
    width = 800,
    height = 600
  )
  
  hist(
    log_data[[v]],
    breaks = 30,
    main = paste("Log-transformed distribution of", v),
    xlab = paste("ln(", v, ")")
  )
  
  dev.off()
}
# ------------------------------------------------------------
# 13. CREATE COMPLETE LOG-TRANSFORMED ANALYSIS DATASET
# ------------------------------------------------------------
complete_log <- log_data[
  complete.cases(log_data[, variables]),
  variables
]
cat(
  "Complete respondents after log transformation:",
  nrow(complete_log),
  "\n"
)
# ------------------------------------------------------------
# 14. SAVE LOG-TRANSFORMED COMPLETE DATA
# ------------------------------------------------------------
write.csv(
  complete_log,
  file.path(basic_outdir, "NHANES_complete_log_transformed.csv"),
  row.names = FALSE
)
# ------------------------------------------------------------
# DONE
# ------------------------------------------------------------
cat("Initial analysis completed.\n")
View(missing_table)
# ============================================================
# STANDARDIZATION BEFORE PCA
# ============================================================

# ============================================================
# CAROTENOID GROUPING AND STANDARDIZATION BEFORE PCA
# ============================================================

## 5 are grouped
# ------------------------------------------------------------
# 15. CREATE COMBINED CAROTENOID SCORE
# ------------------------------------------------------------

carotenoid_vars <- c(
  "LBXALC",   # Alpha-carotene
  "LBXBEC",   # Trans-beta-carotene
  "LBXCBC",   # Cis-beta-carotene
  "LBXLUZ",   # Lutein + zeaxanthin
  "LBXLCC"    # Lycopene
)

# Standardize the log-transformed carotenoids
carotenoids_scaled <- scale(
  complete_log[, carotenoid_vars]
)

# Average the standardized carotenoids
carotenoid_score <- rowMeans(carotenoids_scaled)

######---------------------------------------------------- 
##### CHECKING CAROTENOID CORRELATION
####------------------------------------------------------


carotenoid_vars <- c("LBXALC", "LBXBEC", "LBXCBC", "LBXLUZ", "LBXLCC")

carotenoid_cor <- cor(
  complete[, carotenoid_vars],
  method = "spearman"
)

print(round(carotenoid_cor, 3))

write.csv(
  round(carotenoid_cor, 3),
  file.path(basic_outdir, "carotenoid_correlation_matrix.csv"))



# ------------------------------------------------------------
# 16. CREATE FINAL NUTRIENT DATASET
# ------------------------------------------------------------
############! "LBXLCC" ADDED if 4 CAR COMBINED
# Individual nutrients retained alongside the carotenoid score
final_nutrient_vars <- c(
  "LBXVIDMS",   # Vitamin D
  "LBXFER",     # Ferritin
  "LBXVIC",     # Vitamin C
  "LBXVIA",     # Vitamin A
  "LBXVIE",     # Alpha-tocopherol
  "LBXGTC",     # Gamma-tocopherol
  "LBXBSE")     # Selenium

final_nutrients <- complete_log[, final_nutrient_vars]

# Add carotenoids as one combined variable
final_nutrients$Carotenoid_score <- carotenoid_score


# ------------------------------------------------------------
# 17. STANDARDIZE FINAL VARIABLES BEFORE PCA
# ------------------------------------------------------------

final_scaled <- scale(final_nutrients)
final_scaled <- as.data.frame(final_scaled)


# Check standardization
print(round(
  sapply(final_scaled, mean),
  3
))

print(round(
  sapply(final_scaled, sd),
  3
))


# ------------------------------------------------------------
# 18. SAVE FINAL PCA-READY DATA
# ------------------------------------------------------------

write.csv(
  final_scaled,
  file.path(basic_outdir, "NHANES_final_standardized_nutrients.csv"),
  row.names = FALSE
)

cat("Final nutrient data with combined carotenoid score are ready for PCA.\n")


###### PCA


# PCA on already standardized nutrient variables
pca <- prcomp(final_scaled, center = FALSE, scale. = FALSE)

# variance explained
pca_variance <- pca$sdev^2
pca_percent <- pca_variance / sum(pca_variance) * 100
pca_cumulative <- cumsum(pca_percent)

pca_variance_table <- data.frame(
  PC = paste0("PC", 1:length(pca_percent)),
  Variance_percent = round(pca_percent, 2),
  Cumulative_percent = round(pca_cumulative, 2)
)

print(pca_variance_table)
write.csv(pca_variance_table, file.path(basic_outdir, "PCA_variance.csv"), row.names = FALSE)


# PCA loadings
pca_loadings <- as.data.frame(pca$rotation)
pca_loadings$Variable <- rownames(pca_loadings)
pca_loadings <- pca_loadings[, c("Variable", paste0("PC", 1:ncol(final_scaled)))]

print(pca_loadings)
write.csv(pca_loadings, file.path(basic_outdir, "PCA_loadings.csv"), row.names = FALSE)


# scree plot
png(file.path(basic_outdir, "PCA_scree_plot.png"),
    width = 800, height = 600)

plot(
  pca_percent,
  type = "b",
  xlab = "Principal component",
  ylab = "Variance explained (%)",
  main = "PCA scree plot"
)

dev.off()


# PCA scores for each participant
pca_scores <- as.data.frame(pca$x)

write.csv(pca_scores, file.path(basic_outdir, "PCA_scores.csv"), row.names = FALSE)


# ============================================================
# ASSOCIATION BETWEEN PCA AND hs-CRP
# ============================================================

# use raw CRP values for easier interpretation
crp <- complete$LBXHSCRP

# correlate first PCs with hs-CRP
pc_crp_results <- data.frame()

for (i in 1:ncol(pca_scores)) {
  test <- cor.test(
    pca_scores[[i]],
    crp,
    method = "spearman",
    exact = FALSE
  )
  
  pc_crp_results <- rbind(
    pc_crp_results,
    data.frame(
      PC = paste0("PC", i),
      Spearman_rho = round(unname(test$estimate), 3),
      P_value = test$p.value
    )
  )
}

print(pc_crp_results)
write.csv(pc_crp_results, file.path(basic_outdir, "PCA_CRP_correlations.csv"), row.names = FALSE)


# ============================================================
# SELECT PCA COMPONENTS FOR CLUSTERING
# ============================================================

# retain enough PCs to explain at least 70% of the variance
n_pcs <- which(pca_cumulative >= 70)[1]

cat("Number of PCs retained for clustering:", n_pcs, "\n")

cluster_data <- pca_scores[, 1:n_pcs, drop = FALSE]


# ============================================================
# CHOOSE NUMBER OF CLUSTERS
# ============================================================

# elbow method
set.seed(123)

wss <- numeric(8)

for (k in 1:8) {
  km_test <- kmeans(cluster_data, centers = k, nstart = 25)
  wss[k] <- km_test$tot.withinss
}

png(file.path(basic_outdir, "cluster_elbow_plot.png"), width = 800, height = 600)
plot(
  1:8,
  wss,
  type = "b",
  xlab = "Number of clusters",
  ylab = "Within-cluster sum of squares",
  main = "Elbow method"
)

dev.off()


# optional silhouette method
library(cluster)

distance_matrix <- dist(cluster_data)

k_values <- 2:8
silhouette_width <- numeric(length(k_values))

for (i in seq_along(k_values)) {
  set.seed(123)
  
  km_test <- kmeans(
    cluster_data,
    centers = k_values[i],
    nstart = 25
  )
  
  sil <- silhouette(km_test$cluster, distance_matrix)
  silhouette_width[i] <- mean(sil[, 3])
}

silhouette_table <- data.frame(
  Clusters = k_values,
  Average_silhouette = round(silhouette_width, 3)
)

print(silhouette_table)
write.csv(silhouette_table, file.path(basic_outdir, "cluster_silhouette.csv"), row.names = FALSE)

png(file.path(basic_outdir, "cluster_silhouette_plot.png"), width = 800, height = 600)

plot(
  k_values,
  silhouette_width,
  type = "b",
  xlab = "Number of clusters",
  ylab = "Average silhouette width",
  main = "Silhouette analysis"
)

dev.off()


# choose k with highest silhouette value
best_k <- k_values[which.max(silhouette_width)]

cat("Suggested number of clusters:", best_k, "\n")


# ============================================================
# FINAL K-MEANS CLUSTERING
# ============================================================

set.seed(123)

km <- kmeans(
  cluster_data,
  centers = best_k,
  nstart = 50
)

cluster <- factor(km$cluster)


# cluster sizes
cluster_sizes <- as.data.frame(table(cluster))
names(cluster_sizes) <- c("Cluster", "N")

print(cluster_sizes)
write.csv(cluster_sizes, file.path(basic_outdir, "cluster_sizes.csv"), row.names = FALSE)


# ============================================================
# DESCRIBE NUTRIENT PROFILES OF CLUSTERS
# ============================================================

cluster_profiles <- aggregate(
  final_scaled,
  by = list(Cluster = cluster),
  FUN = mean
)

print(cluster_profiles)
write.csv(cluster_profiles, file.path(basic_outdir, "cluster_nutrient_profiles.csv"), row.names = FALSE)

####################
# ============================================================
# COMPARE hs-CRP BETWEEN CLUSTERS
# ============================================================

results <- data.frame(
  Cluster = cluster,
  hsCRP = crp
)

crp_medians <- aggregate(
  hsCRP ~ Cluster,
  data = results,
  FUN = median
)

print(crp_medians)
write.csv(crp_medians, file.path(basic_outdir, "cluster_CRP_medians.csv"), row.names = FALSE)


# Kruskal-Wallis test
kw_test <- kruskal.test(hsCRP ~ Cluster, data = results)

print(kw_test)

capture.output(
  kw_test,
  file = file.path(basic_outdir, "cluster_CRP_Kruskal_Wallis.txt")
)


# pairwise comparisons
pairwise_test <- pairwise.wilcox.test(
  results$hsCRP,
  results$Cluster,
  p.adjust.method = "holm"
)

print(pairwise_test)

capture.output(
  pairwise_test,
  file = file.path(basic_outdir, "cluster_CRP_pairwise_Wilcoxon.txt")
)


# CRP boxplot by cluster
png(file.path(basic_outdir, "cluster_CRP_boxplot.png"), width = 800, height = 600)

boxplot(
  hsCRP ~ Cluster,
  data = results,
  xlab = "Cluster",
  ylab = "hs-CRP",
  main = "hs-CRP distribution by nutrient cluster"
)

dev.off()


# PCA cluster plot
png(file.path(basic_outdir, "PCA_cluster_plot.png"), width = 800, height = 600)

plot(
  pca_scores$PC1,
  pca_scores$PC2,
  col = cluster,
  pch = 19,
  xlab = "PC1",
  ylab = "PC2",
  main = "Participant clusters in PCA space"
)

legend(
  "topright",
  legend = levels(cluster),
  col = 1:length(levels(cluster)),
  pch = 19,
  title = "Cluster"
)

dev.off()


# save participant-level results
final_results <- data.frame(
  complete,
  pca_scores,
  Cluster = cluster)

write.csv(
  final_results,
  file.path(basic_outdir, "NHANES_final_PCA_cluster_results.csv"),
  row.names = FALSE)

cat("PCA and clustering analysis completed.\n")


