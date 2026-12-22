library(dplyr)
library(readr)
library(psych)
library(car)
library(ggplot2)

args <- commandArgs(TRUE)
root <- if (length(args)) args[1] else "C:/Users/hp/Downloads/DHS Kenya, Research data"
out <- file.path(root, "Results")
dir.create(out, showWarnings = FALSE)

d <- read_csv(file.path(root, "DHS trimmed", "cluster_analysis.csv"), show_col_types = FALSE) %>%
  filter(!pfpr_masked)

marginal <- paste0("m_", c("female", "poor", "noedu", "dis", "nowater", "nosan", "nonet"))
pairs_cum <- paste0("i_", c("f_poor", "f_noedu", "f_dis", "poor_dis", "poor_noedu", "cum2", "cum3", "cum4"))
triples <- paste0("i_", c("f_poor_dis", "noedu_nowater_nonet", "poor_nowater_nosan"))
sets <- list(additive = marginal, intersectional = c(marginal, pairs_cum))

sparsity <- tibble(indicator = c(pairs_cum, triples),
                   share_zero = sapply(d[c(pairs_cum, triples)], function(x) mean(x == 0)),
                   in_pca = indicator %in% pairs_cum)

kmo_screen <- function(v) {
  dropped <- character()
  repeat {
    k <- KMO(cor(d[v]))
    if (min(k$MSAi) >= 0.5) break
    worst <- names(which.min(k$MSAi))
    dropped <- c(dropped, worst)
    v <- setdiff(v, worst)
  }
  list(kept = v, dropped = dropped, msa = k$MSAi, kmo = k$MSA)
}

rescale <- function(x) 100 * (x - min(x)) / (max(x) - min(x))

build <- function(name, v) {
  s <- kmo_screen(v)
  p <- prcomp(d[s$kept], scale. = TRUE)
  flip <- sign(p$rotation["m_poor", 1])
  pc1 <- p$x[, 1] * flip
  eq <- rowMeans(scale(d[s$kept]))
  loo <- sapply(s$kept, function(x) {
    q <- prcomp(d[setdiff(s$kept, x)], scale. = TRUE)
    abs(cor(q$x[, 1], pc1))
  })
  bart <- cortest.bartlett(cor(d[s$kept]), n = nrow(d))
  list(
    score = rescale(pc1), equal = rescale(eq),
    diag = tibble(version = name, n_clusters = nrow(d), indicators_in = length(v),
                  indicators_kept = length(s$kept), dropped = paste(s$dropped, collapse = "; "),
                  kmo = s$kmo, bartlett_chisq = bart$chisq, bartlett_df = bart$df,
                  bartlett_p = bart$p.value, pc1_variance = summary(p)$importance[2, 1],
                  components_eigen_gt1 = sum(p$sdev^2 > 1), r_pca_vs_equal = cor(pc1, eq)),
    msa = tibble(version = name, indicator = names(s$msa), msa = s$msa),
    loadings = tibble(version = name, indicator = s$kept, pc1_loading = p$rotation[, 1] * flip),
    variance = tibble(version = name, component = seq_along(p$sdev), eigenvalue = p$sdev^2,
                      proportion = p$sdev^2 / sum(p$sdev^2)),
    loo = tibble(version = name, indicator_left_out = names(loo), r_with_full = loo)
  )
}

res <- Map(build, names(sets), sets)
pick <- function(part) bind_rows(lapply(res, `[[`, part))

vif_tab <- bind_rows(lapply(names(sets), function(n)
  tibble(version = n, indicator = sets[[n]],
         vif = vif(lm(reformulate(sets[[n]], "pfpr_2022"), d)))))

d <- d %>% mutate(civs_additive = res$additive$score, civs_intersectional = res$intersectional$score,
                  civs_additive_equal = res$additive$equal,
                  civs_intersectional_equal = res$intersectional$equal)

write_csv(d, file.path(root, "DHS trimmed", "cluster_civs.csv"))
write_csv(pick("diag"), file.path(out, "04_pca_diagnostics.csv"))
write_csv(pick("msa"), file.path(out, "04_kmo_msa.csv"))
write_csv(pick("loadings"), file.path(out, "04_pc1_loadings.csv"))
write_csv(pick("variance"), file.path(out, "04_pca_variance.csv"))
write_csv(pick("loo"), file.path(out, "04_leave_one_out.csv"))
write_csv(vif_tab, file.path(out, "04_vif.csv"))
write_csv(sparsity, file.path(out, "04_sparsity.csv"))

scree <- ggplot(pick("variance"), aes(component, eigenvalue, colour = version)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_line() + geom_point() +
  labs(x = "Principal component", y = "Eigenvalue", colour = "CIVS version",
       title = "Scree plot of the two CIVS versions",
       subtitle = "The first component dominates in both; dashed line marks eigenvalue 1") +
  theme_minimal()
ggsave(file.path(out, "04_scree_plot.png"), scree, width = 7, height = 4.5, dpi = 300)

print(as.data.frame(pick("diag")[, c("version", "indicators_kept", "dropped", "kmo", "pc1_variance", "r_pca_vs_equal")]))
cat("\nCorrelation of CIVS with 2022 PfPR, overall and by endemicity zone:\n")
print(round(sapply(split(d, d$zone), function(z) cor(z$civs_intersectional, z$pfpr_2022)), 3))
cat("Overall:", round(cor(d$civs_intersectional, d$pfpr_2022), 3), "\n")
