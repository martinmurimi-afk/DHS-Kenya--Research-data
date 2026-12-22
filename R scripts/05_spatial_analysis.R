library(dplyr)
library(readr)
library(sf)
library(spdep)
library(ggplot2)

args <- commandArgs(TRUE)
root <- if (length(args)) args[1] else "C:/Users/hp/Downloads/DHS Kenya, Research data"
out <- file.path(root, "Results")
dir.create(out, showWarnings = FALSE)
set.seed(2022)
k_neighbours <- 8

d <- read_csv(file.path(root, "DHS trimmed", "cluster_civs.csv"), show_col_types = FALSE)
subcounties <- st_read(file.path(root, "Boundaries", "ken_admin2.shp"), quiet = TRUE) %>%
  st_make_valid() %>% select(subcounty_code = adm2_pcode, subcounty_name = adm2_name)

nb <- knn2nb(knearneigh(cbind(d$LONGNUM, d$LATNUM), k = k_neighbours, longlat = TRUE))
lw <- nb2listw(nb, style = "W")
lw_star <- nb2listw(include.self(nb), style = "B")

vars <- c(pfpr_2022 = "Malaria prevalence (PfPR 2022)",
          civs_intersectional = "Intersectional CIVS",
          civs_additive = "Additive CIVS")

morans <- bind_rows(lapply(names(vars), function(v) {
  m <- moran.mc(d[[v]], lw, nsim = 999)
  tibble(variable = v, label = vars[[v]], morans_i = unname(m$statistic), p_value = m$p.value)
}))

gi_class <- function(z) cut(z, c(-Inf, -2.576, -1.96, -1.645, 1.645, 1.96, 2.576, Inf),
  labels = c("Cold spot 99%", "Cold spot 95%", "Cold spot 90%", "Not significant",
             "Hot spot 90%", "Hot spot 95%", "Hot spot 99%"))

d <- d %>% mutate(
  gi_civs = as.numeric(localG(civs_intersectional, lw_star)),
  gi_pfpr = as.numeric(localG(pfpr_2022, lw_star)),
  gi_civs_class = gi_class(gi_civs),
  gi_pfpr_class = gi_class(gi_pfpr))

tertile <- function(x) cut(x, quantile(x, c(0, 1/3, 2/3, 1)), labels = c("Low", "Medium", "High"),
                           include.lowest = TRUE)

by_subcounty <- d %>%
  group_by(subcounty_code) %>%
  summarise(n_clusters = n(), civs_mean = mean(civs_intersectional), pfpr_mean = mean(pfpr_2022),
            share_civs_hotspot = mean(gi_civs > 1.96), .groups = "drop") %>%
  mutate(hazard = tertile(pfpr_mean), vulnerability = tertile(civs_mean),
         risk_class = factor(paste(hazard, "hazard /", vulnerability, "vulnerability"),
                             levels = paste(rep(c("High", "Medium", "Low"), each = 3), "hazard /",
                                            rep(c("High", "Medium", "Low"), 3), "vulnerability")),
         priority = hazard == "High" & vulnerability == "High")

map_data <- subcounties %>% left_join(by_subcounty, by = "subcounty_code")

write_csv(morans, file.path(out, "05_morans_i.csv"))
write_csv(select(d, cluster, county, subcounty, zone, civs_intersectional, pfpr_2022,
                 gi_civs, gi_civs_class, gi_pfpr, gi_pfpr_class),
          file.path(out, "05_cluster_hotspots.csv"))
write_csv(left_join(by_subcounty, st_drop_geometry(subcounties), by = "subcounty_code"),
          file.path(out, "05_subcounty_summary.csv"))

base_map <- function(fill, title, legend) {
  ggplot(map_data) + geom_sf(aes(fill = {{ fill }}), colour = "grey70", linewidth = 0.1) +
    labs(title = title, fill = legend, caption = "White: no clusters with a malaria value (outside MAP transmission surface)") +
    theme_void() + theme(legend.position = "right")
}
save_map <- function(p, file) ggsave(file.path(out, file), p, width = 7, height = 7.5, dpi = 300, bg = "white")

save_map(base_map(civs_mean, "Mean intersectional CIVS by sub-county", "CIVS (0-100)") +
           scale_fill_viridis_c(option = "magma", direction = -1, na.value = "white"),
         "05_map_subcounty_civs.png")
save_map(base_map(pfpr_mean * 100, "Mean malaria prevalence (PfPR 2022) by sub-county", "PfPR (%)") +
           scale_fill_viridis_c(option = "rocket", direction = -1, na.value = "white"),
         "05_map_subcounty_pfpr.png")

bivar <- c("Low hazard / Low vulnerability" = "#e8e8e8", "Low hazard / Medium vulnerability" = "#b5c0da",
           "Low hazard / High vulnerability" = "#6c83b5", "Medium hazard / Low vulnerability" = "#dbb4b4",
           "Medium hazard / Medium vulnerability" = "#a9a2c4", "Medium hazard / High vulnerability" = "#6a6aa8",
           "High hazard / Low vulnerability" = "#c97b7b", "High hazard / Medium vulnerability" = "#a3627f",
           "High hazard / High vulnerability" = "#5a2a5c")
save_map(base_map(risk_class, "Where malaria hazard meets social vulnerability",
                  "Sub-county tertiles") + scale_fill_manual(values = bivar, na.value = "white"),
         "05_map_risk_overlay.png")

hot_cols <- c("Cold spot 99%" = "#2166ac", "Cold spot 95%" = "#67a9cf", "Cold spot 90%" = "#d1e5f0",
              "Not significant" = "grey80", "Hot spot 90%" = "#fddbc7", "Hot spot 95%" = "#ef8a62",
              "Hot spot 99%" = "#b2182b")
pts <- st_as_sf(d, coords = c("LONGNUM", "LATNUM"), crs = 4326)
hot_map <- function(col, title) {
  ggplot() + geom_sf(data = subcounties, fill = "white", colour = "grey75", linewidth = 0.1) +
    geom_sf(data = pts, aes(colour = .data[[col]]), size = 0.7) +
    scale_colour_manual(values = hot_cols, drop = FALSE) +
    labs(title = title, colour = "Getis-Ord Gi*") + theme_void()
}
save_map(hot_map("gi_civs_class", "Hot and cold spots of intersectional vulnerability"),
         "05_map_hotspots_civs.png")
save_map(hot_map("gi_pfpr_class", "Hot and cold spots of malaria prevalence"),
         "05_map_hotspots_pfpr.png")

print(as.data.frame(morans))
cat("\nCIVS hot/cold spots:\n"); print(table(d$gi_civs_class))
cat("\nPriority sub-counties (high hazard and high vulnerability):", sum(by_subcounty$priority), "\n")
print(as.data.frame(by_subcounty %>% filter(priority) %>%
  left_join(st_drop_geometry(subcounties), by = "subcounty_code") %>%
  arrange(desc(civs_mean)) %>% select(subcounty_name, n_clusters, civs_mean, pfpr_mean) %>% head(15)))
