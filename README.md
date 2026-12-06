# Nutrient Biomarker Patterns and Inflammation

This repository supports a coursework project investigating associations between nutrient biomarker patterns and systemic inflammation, measured by high-sensitivity C-reactive protein (hs-CRP).

## Data

Laboratory data from the 2017–2018 National Health and Nutrition Examination Survey (NHANES) were analyzed using an unweighted complete-case sample of 4,381 participants. A sensitivity analysis excluded participants with hs-CRP above 10 mg/L (n = 4,071).

## Analysis workflow

1. **Preprocessing and initial PCA:** missing data assessment, log transformation, standardization, PCA and k-means clustering.
2. **Method 1:** hierarchical clustering of secondary PC scores and regression analysis.
3. **Method 2:** residual sparse PCA, cluster assessment and internal validation.
4. **Method 3:** principal component regression with supervised component selection and LASSO.
5. **Method 4:** nonlinear association analysis using generalized additive models (GAMs).

Sensitivity analysis was performed by rerunning preprocessing and Methods 1–3 on the restricted dataset, rather than as a separate analytical method.

## Repository contents

The analytical output folders are organized by method, with separate restricted analyses and comparison tables. R scripts should be run in the workflow order above.

The analysis is exploratory and examines associations, not causal relationships.
