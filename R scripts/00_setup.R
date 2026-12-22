pkgs <- c(
  "dplyr", "readr", "tidyr",             # 01, 06: data handling
  "sf", "terra", "exactextractr",        # 02-03: spatial data and raster extraction
  "psych", "car",                        # 04: KMO/Bartlett, VIF, PCA
  "spdep", "ggplot2",                    # 05: Moran's I, Getis-Ord Gi*, maps
  "ranger", "xgboost", "caret", "shapviz", # 06: Random Forest, XGBoost, CV, SHAP
  "lme4"                                 # 07: multilevel logistic regression
)

missing <- setdiff(pkgs, rownames(installed.packages()))
if (length(missing)) install.packages(missing, dependencies = TRUE)

ok <- sapply(pkgs, requireNamespace, quietly = TRUE)
print(ok)
if (all(ok)) cat("\nAll packages installed. You only need to run this file once.\n") else
  cat("\nThese failed to install:", names(ok)[!ok], "\n")
