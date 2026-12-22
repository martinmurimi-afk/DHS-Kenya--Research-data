library(dplyr)
library(readr)
library(tidyr)
library(ranger)
library(xgboost)
library(caret)
library(ggplot2)

args <- commandArgs(TRUE)
root <- if (length(args)) args[1] else "C:/Users/hp/Downloads/DHS Kenya, Research data"
out <- file.path(root, "Results")
dir.create(out, showWarnings = FALSE)
set.seed(2022)

d <- read_csv(file.path(root, "DHS trimmed", "cluster_civs.csv"), show_col_types = FALSE) %>%
  mutate(urban = as.integer(urban_rural == "U"), log_pop_density = log1p(UN_Population_Density_2020))

env <- c("Elevation", "Rainfall_2020", "Mean_Temperature_2020", "Aridity_2020",
         "Enhanced_Vegetation_Index_2020", "log_pop_density", "Travel_Times",
         "Nightlights_Composite", "urban", "camp_dist_km")
marginal <- grep("^m_", names(d), value = TRUE)
intersectional <- grep("^i_", names(d), value = TRUE)
specs <- list(
  "1 Baseline" = env,
  "2 Additive" = c(env, marginal),
  "3 Intersectional" = c(env, marginal, intersectional),
  "4a Score (additive CIVS)" = c(env, "civs_additive"),
  "4b Score (intersectional CIVS)" = c(env, "civs_intersectional"))

train_id <- createDataPartition(d$zone, p = 0.7, list = FALSE)[, 1]
train <- d[train_id, ]
test <- d[-train_id, ]
folds <- createFolds(train$zone, k = 5)
y_tr <- train$pfpr_2022
y_te <- test$pfpr_2022
cutoff <- quantile(y_tr, 0.75)

fit_rf <- function(v) {
  grid <- unique(pmax(1, round(length(v) * c(1/6, 1/3, 1/2))))
  cv <- sapply(grid, function(m) sqrt(mean(unlist(lapply(folds, function(f) {
    fit <- ranger(x = train[-f, v], y = y_tr[-f], mtry = m, num.trees = 500, min.node.size = 5)
    (predict(fit, train[f, v])$predictions - y_tr[f])^2
  })))))
  fit <- ranger(x = train[, v], y = y_tr, mtry = grid[which.min(cv)], num.trees = 500,
                min.node.size = 5, importance = "permutation")
  list(model = fit, cv_rmse = min(cv), pred = predict(fit, test[, v])$predictions)
}

fit_xgb <- function(v) {
  dtr <- xgb.DMatrix(as.matrix(train[, v]), label = y_tr)
  grid <- expand.grid(max_depth = c(3, 5), min_child_weight = c(1, 5))
  runs <- lapply(seq_len(nrow(grid)), function(i) {
    p <- list(objective = "reg:squarederror", eta = 0.05, subsample = 0.8, colsample_bytree = 0.8,
              max_depth = grid$max_depth[i], min_child_weight = grid$min_child_weight[i], nthread = 2)
    cv <- xgb.cv(params = p, data = dtr, nrounds = 1000, folds = folds,
                 early_stopping_rounds = 30, verbose = 0)
    list(params = p, rounds = cv$early_stop$best_iteration,
         rmse = min(cv$evaluation_log$test_rmse_mean))
  })
  best <- runs[[which.min(sapply(runs, `[[`, "rmse"))]]
  fit <- xgb.train(params = best$params, data = dtr, nrounds = best$rounds, verbose = 0)
  list(model = fit, cv_rmse = best$rmse, pred = predict(fit, as.matrix(test[, v])))
}

auc <- function(score, cls) {
  r <- rank(score)
  (sum(r[cls]) - sum(cls) * (sum(cls) + 1) / 2) / (sum(cls) * sum(!cls))
}

evaluate <- function(spec, algo, fit) {
  p <- fit$pred
  obs <- factor(y_te >= cutoff, c(TRUE, FALSE), c("High", "Not high"))
  prd <- factor(p >= cutoff, c(TRUE, FALSE), c("High", "Not high"))
  cm <- confusionMatrix(prd, obs, positive = "High")
  tibble(specification = spec, algorithm = algo, n_predictors = length(specs[[spec]]),
         cv_rmse = fit$cv_rmse, test_rmse = sqrt(mean((p - y_te)^2)),
         test_mae = mean(abs(p - y_te)), test_r2 = 1 - sum((y_te - p)^2) / sum((y_te - mean(y_te))^2),
         accuracy = cm$overall[["Accuracy"]], sensitivity = cm$byClass[["Sensitivity"]],
         specificity = cm$byClass[["Specificity"]], kappa = cm$overall[["Kappa"]],
         auc = auc(p, y_te >= cutoff),
         r2_vs_2023 = cor(p, test$pfpr_2023)^2, r2_vs_2024 = cor(p, test$pfpr_2024)^2)
}

fits <- list()
results <- bind_rows(lapply(names(specs), function(s) {
  message("Fitting ", s)
  fits[[s]] <<- list(rf = fit_rf(specs[[s]]), xgb = fit_xgb(specs[[s]]))
  bind_rows(evaluate(s, "Random Forest", fits[[s]]$rf), evaluate(s, "XGBoost", fits[[s]]$xgb))
}))
write_csv(results, file.path(out, "06_model_performance.csv"))

v3 <- specs[["3 Intersectional"]]
X3 <- as.matrix(train[, v3])
shap <- predict(fits[["3 Intersectional"]]$xgb$model, X3, predcontrib = TRUE)[, v3]
group_of <- function(f) ifelse(f %in% env, "Environment", ifelse(f %in% marginal, "Marginal social", "Intersectional"))
importance <- tibble(feature = v3, mean_abs_shap = colMeans(abs(shap)), group = group_of(v3)) %>%
  arrange(desc(mean_abs_shap)) %>% mutate(share = mean_abs_shap / sum(mean_abs_shap))
write_csv(importance, file.path(out, "06_shap_importance.csv"))

inter <- predict(fits[["3 Intersectional"]]$xgb$model, X3, predinteraction = TRUE)[, v3, v3]
mi <- apply(abs(inter), c(2, 3), mean)
pairs <- as.data.frame(as.table(mi)) %>% rename(feature_1 = Var1, feature_2 = Var2, mean_abs_interaction = Freq) %>%
  filter(as.integer(feature_1) < as.integer(feature_2)) %>% arrange(desc(mean_abs_interaction)) %>% head(15)
write_csv(pairs, file.path(out, "06_shap_interactions_top15.csv"))

g1 <- ggplot(head(importance, 15), aes(reorder(feature, mean_abs_shap), mean_abs_shap * 100, fill = group)) +
  geom_col() + coord_flip() + scale_fill_manual(values = c(Environment = "grey60",
  "Marginal social" = "#6c83b5", Intersectional = "#5a2a5c")) +
  labs(x = NULL, y = "Mean |SHAP| (percentage points of PfPR)", fill = NULL,
       title = "Top 15 predictors, intersectional model (XGBoost)") + theme_minimal()
ggsave(file.path(out, "06_shap_importance.png"), g1, width = 8, height = 5.5, dpi = 300, bg = "white")

top <- head(importance$feature, 12)
bee <- as_tibble(shap[, top]) %>% mutate(row = row_number()) %>%
  pivot_longer(-row, names_to = "feature", values_to = "shap") %>%
  left_join(as_tibble(X3[, top]) %>% mutate(row = row_number()) %>%
              pivot_longer(-row, names_to = "feature", values_to = "value") %>%
              group_by(feature) %>% mutate(value = percent_rank(value)), by = c("row", "feature"))
g2 <- ggplot(bee, aes(shap * 100, factor(feature, rev(top)), colour = value)) +
  geom_jitter(height = 0.2, size = 0.6, alpha = 0.7) + scale_colour_viridis_c(option = "plasma") +
  geom_vline(xintercept = 0, colour = "grey50") +
  labs(x = "SHAP value (percentage points of PfPR)", y = NULL, colour = "Feature value\n(percentile)",
       title = "How each predictor pushes predicted prevalence up or down") + theme_minimal()
ggsave(file.path(out, "06_shap_beeswarm.png"), g2, width = 8, height = 5.5, dpi = 300, bg = "white")

g3 <- ggplot(results, aes(specification, test_r2, fill = algorithm)) +
  geom_col(position = "dodge") + coord_flip() + scale_fill_manual(values = c("grey60", "#6c83b5")) +
  labs(x = NULL, y = "Test R-squared", fill = NULL, title = "Predictive performance by specification") +
  theme_minimal()
ggsave(file.path(out, "06_performance.png"), g3, width = 8, height = 4, dpi = 300, bg = "white")

print(as.data.frame(results %>% select(specification, algorithm, cv_rmse, test_rmse, test_r2, auc) %>%
  mutate(across(where(is.numeric), ~ round(.x, 4)))))
cat("\nShare of mean |SHAP| by group (intersectional XGBoost):\n")
print(importance %>% group_by(group) %>% summarise(share = round(sum(share), 3)))
