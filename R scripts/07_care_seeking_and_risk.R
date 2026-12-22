library(dplyr)
library(readr)
library(lme4)
library(xgboost)
library(caret)
library(ggplot2)
library(sf)

args <- commandArgs(TRUE)
root <- if (length(args)) args[1] else "C:/Users/hp/Downloads/DHS Kenya, Research data"
out <- file.path(root, "Results")
dir.create(out, showWarnings = FALSE)
set.seed(2022)

clusters <- read_csv(file.path(root, "DHS trimmed", "cluster_civs.csv"), show_col_types = FALSE)
marginal <- grep("^m_", names(clusters), value = TRUE)
intersectional <- grep("^i_", names(clusters), value = TRUE)

kids <- read_csv(file.path(root, "DHS trimmed", "kr_children.csv"), show_col_types = FALSE) %>%
  filter(b5 == "yes", h22 == "yes") %>%
  transmute(cluster = v001, no_treatment = as.integer(h32z != "yes"),
            age_years = as.numeric(b8), male = as.integer(b4 == "male")) %>%
  inner_join(clusters, by = "cluster") %>%
  mutate(urban = as.integer(urban_rural == "U"),
         civs_add_10 = civs_additive / 10, civs_int_10 = civs_intersectional / 10)

base <- "no_treatment ~ age_years + male + urban + zone + (1 | cluster)"
forms <- list(
  "1 Baseline (child, zone, urban)" = base,
  "2 + Additive CIVS" = paste(base, "+ civs_add_10"),
  "3 + Intersectional CIVS" = paste(base, "+ civs_int_10"),
  "4 + Marginal indicators" = paste(base, "+", paste(marginal, collapse = " + ")),
  "5 + Marginal and intersectional indicators" =
    paste(base, "+", paste(c(marginal, intersectional), collapse = " + ")))

fit_glmer <- function(f) glmer(as.formula(f), data = kids, family = binomial,
                               control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e5)))
mods <- lapply(forms, fit_glmer)

or_row <- function(m, term) {
  b <- fixef(m)[[term]]; se <- sqrt(diag(vcov(m)))[[term]]
  tibble(odds_ratio_per_10 = exp(b), ci_low = exp(b - 1.96 * se), ci_high = exp(b + 1.96 * se),
         p_value = 2 * pnorm(-abs(b / se)))
}
multilevel <- tibble(model = names(forms), aic = sapply(mods, AIC), bic = sapply(mods, BIC)) %>%
  left_join(bind_rows(tibble(model = names(forms)[2], or_row(mods[[2]], "civs_add_10")),
                      tibble(model = names(forms)[3], or_row(mods[[3]], "civs_int_10"))), by = "model")
lrt <- tibble(comparison = c("Additive CIVS vs baseline", "Intersectional CIVS vs baseline",
                             "Intersectional indicators added to marginal"),
              p_value = c(anova(mods[[1]], mods[[2]])$`Pr(>Chisq)`[2],
                          anova(mods[[1]], mods[[3]])$`Pr(>Chisq)`[2],
                          anova(mods[[4]], mods[[5]])$`Pr(>Chisq)`[2]))
write_csv(multilevel, file.path(out, "07_care_seeking_multilevel.csv"))
write_csv(lrt, file.path(out, "07_care_seeking_lr_tests.csv"))

zone_dummies <- model.matrix(~ zone - 1, kids)
child_vars <- cbind(as.matrix(kids[, c("age_years", "male", "urban")]), zone_dummies)
specs <- list("1 Baseline" = child_vars,
              "2 + Additive CIVS" = cbind(child_vars, civs = kids$civs_additive),
              "3 + Intersectional CIVS" = cbind(child_vars, civs = kids$civs_intersectional),
              "4 + Marginal indicators" = cbind(child_vars, as.matrix(kids[, marginal])),
              "5 + Marginal and intersectional" = cbind(child_vars, as.matrix(kids[, c(marginal, intersectional)])))
auc <- function(score, y) { r <- rank(score); (sum(r[y == 1]) - sum(y) * (sum(y) + 1) / 2) / (sum(y) * sum(y == 0)) }
cluster_ids <- unique(kids$cluster)
xgb_cv <- bind_rows(lapply(1:3, function(rep) {
  fold_of <- setNames(sample(rep(1:5, length.out = length(cluster_ids))), cluster_ids)[as.character(kids$cluster)]
  bind_rows(lapply(names(specs), function(s) {
    pred <- numeric(nrow(kids))
    for (f in 1:5) {
      tr <- fold_of != f
      m <- xgb.train(params = list(objective = "binary:logistic", eta = 0.05, max_depth = 3,
                                   subsample = 0.8, colsample_bytree = 0.8, nthread = 2),
                     data = xgb.DMatrix(specs[[s]][tr, ], label = kids$no_treatment[tr]),
                     nrounds = 200, verbose = 0)
      pred[!tr] <- predict(m, specs[[s]][!tr, , drop = FALSE])
    }
    tibble(repeat_no = rep, specification = s, cv_auc = auc(pred, kids$no_treatment))
  }))
})) %>% group_by(specification) %>% summarise(mean_cv_auc = mean(cv_auc), sd_cv_auc = sd(cv_auc))
write_csv(xgb_cv, file.path(out, "07_care_seeking_xgboost_cv.csv"))

by_county <- kids %>% group_by(county) %>%
  summarise(children_with_fever = n(), no_treatment = mean(no_treatment),
            civs = mean(civs_intersectional), .groups = "drop")
g <- ggplot(by_county, aes(civs, no_treatment * 100)) +
  geom_smooth(aes(weight = children_with_fever), method = "lm", formula = y ~ x, se = TRUE,
              colour = "#5a2a5c", fill = "grey85") +
  geom_point(aes(size = children_with_fever), colour = "grey40", alpha = 0.7) +
  geom_text(data = slice_max(by_county, civs, n = 6), aes(label = county), size = 3, vjust = -1) +
  labs(x = "Mean intersectional CIVS of the county's children with fever", size = "Children with fever",
       y = "Children with fever given no treatment (%)",
       title = "Untreated child fever by county vulnerability",
       subtitle = "Line weighted by number of children; the county pattern is weak, the child-level model is the main test") + theme_minimal()
ggsave(file.path(out, "07_county_care_seeking.png"), g, width = 8, height = 5.5, dpi = 300, bg = "white")
write_csv(by_county, file.path(out, "07_county_care_seeking.csv"))

subcounties <- st_read(file.path(root, "Boundaries", "ken_admin2.shp"), quiet = TRUE) %>%
  st_make_valid() %>% select(subcounty_code = adm2_pcode, subcounty_name = adm2_name, county_name = adm1_name)
risk <- clusters %>% group_by(subcounty_code) %>%
  summarise(n_clusters = n(), hazard_pfpr = mean(pfpr_2022), vulnerability_civs = mean(civs_intersectional),
            .groups = "drop") %>%
  mutate(risk_index = percent_rank(hazard_pfpr) * percent_rank(vulnerability_civs),
         risk_rank = min_rank(desc(risk_index))) %>%
  left_join(st_drop_geometry(subcounties), by = "subcounty_code") %>% arrange(risk_rank)
write_csv(risk, file.path(out, "07_subcounty_risk_index.csv"))
rmap <- ggplot(left_join(subcounties, risk, by = c("subcounty_code", "subcounty_name", "county_name"))) +
  geom_sf(aes(fill = risk_index), colour = "grey70", linewidth = 0.1) +
  scale_fill_viridis_c(option = "magma", direction = -1, na.value = "white") +
  labs(title = "Malaria risk index: hazard x vulnerability", fill = "Risk index (0-1)",
       caption = "Product of sub-county percentile ranks of mean PfPR 2022 and mean CIVS; white: no data") +
  theme_void()
ggsave(file.path(out, "07_map_risk_index.png"), rmap, width = 7, height = 7.5, dpi = 300, bg = "white")

cat("Children with fever:", nrow(kids), "in", n_distinct(kids$cluster), "clusters; untreated:",
    round(mean(kids$no_treatment) * 100, 1), "%\n")
print(as.data.frame(mutate(multilevel, across(where(is.numeric), ~ round(.x, 4)))))
print(as.data.frame(lrt))
print(as.data.frame(xgb_cv))
cat("\nTop 10 sub-counties by risk index:\n")
print(as.data.frame(head(select(risk, risk_rank, subcounty_name, county_name, hazard_pfpr, vulnerability_civs, risk_index), 10)))
