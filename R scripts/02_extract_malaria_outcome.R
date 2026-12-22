library(dplyr)
library(readr)
library(sf)
library(terra)
library(exactextractr)

args <- commandArgs(TRUE)
root <- if (length(args)) args[1] else "C:/Users/hp/Downloads/DHS Kenya, Research data"
years <- 2022:2024

clusters <- read_csv(file.path(root, "DHS trimmed", "cluster_indicators.csv"), show_col_types = FALSE)

buffers <- clusters %>%
  select(cluster, urban_rural, LONGNUM, LATNUM) %>%
  st_as_sf(coords = c("LONGNUM", "LATNUM"), crs = 4326) %>%
  st_transform(32737) %>%
  mutate(radius_m = if_else(urban_rural == "U", 2000, 5000)) %>%
  st_buffer(dist = .$radius_m) %>%
  st_transform(4326)

extract_year <- function(y) {
  f <- file.path(root, "Clipped layers", sprintf("202508_Global_Pf_Parasite_Rate_KEN_%d.tiff", y))
  r <- rast(f, lyrs = 1)
  r <- classify(r, cbind(-Inf, 0, NA), right = FALSE)
  exact_extract(r, buffers, "mean", progress = FALSE)
}

outcome <- tibble(cluster = buffers$cluster, buffer_m = buffers$radius_m)
for (y in years) outcome[[paste0("pfpr_", y)]] <- extract_year(y)
outcome$pfpr_masked <- is.na(outcome$pfpr_2022)

dataset <- left_join(clusters, outcome, by = "cluster")
write_csv(dataset, file.path(root, "DHS trimmed", "cluster_dataset.csv"))

print(summary(select(outcome, starts_with("pfpr_"))))
cat("Clusters with no PfPR value (2022):", sum(is.na(outcome$pfpr_2022)), "\n")
cat("Correlation 2022 vs 2023:", round(cor(outcome$pfpr_2022, outcome$pfpr_2023, use = "complete.obs"), 3),
    "| 2022 vs DHS covariate (2020):",
    round(cor(dataset$pfpr_2022, dataset$Malaria_Prevalence_2020, use = "complete.obs"), 3), "\n")
print(round(tapply(dataset$pfpr_2022, dataset$zone, median, na.rm = TRUE), 3))
