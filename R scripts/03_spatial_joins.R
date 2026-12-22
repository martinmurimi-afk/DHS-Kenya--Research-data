library(dplyr)
library(readr)
library(sf)

args <- commandArgs(TRUE)
root <- if (length(args)) args[1] else "C:/Users/hp/Downloads/DHS Kenya, Research data"

dataset <- read_csv(file.path(root, "DHS trimmed", "cluster_dataset.csv"), show_col_types = FALSE)

subcounties <- st_read(file.path(root, "Boundaries", "ken_admin2.shp"), quiet = TRUE) %>%
  st_make_valid() %>%
  select(subcounty = adm2_name, subcounty_code = adm2_pcode, county_shp = adm1_name)

# Camp complex locations (Wikipedia infobox coordinates; see Chapter 3 data sources)
camps <- tibble(
  camp = c("Dadaab", "Kakuma"),
  lat  = c(0.05306, 3.717),
  lon  = c(40.30861, 34.867)
) %>% st_as_sf(coords = c("lon", "lat"), crs = 4326)

points <- dataset %>%
  select(cluster, LONGNUM, LATNUM) %>%
  st_as_sf(coords = c("LONGNUM", "LATNUM"), crs = 4326, remove = FALSE)

joined <- st_join(points, subcounties, join = st_within)
outside <- is.na(joined$subcounty)
if (any(outside)) {
  nearest <- st_nearest_feature(joined[outside, ], subcounties)
  joined[outside, c("subcounty", "subcounty_code", "county_shp")] <-
    st_drop_geometry(subcounties)[nearest, ]
}

dist_m <- st_distance(joined, camps)
joined$camp_dist_km <- as.numeric(apply(dist_m, 1, min)) / 1000
joined$nearest_camp <- camps$camp[apply(dist_m, 1, which.min)]

final <- dataset %>%
  left_join(st_drop_geometry(select(joined, cluster, subcounty, subcounty_code, county_shp,
                                    camp_dist_km, nearest_camp)), by = "cluster")

write_csv(final, file.path(root, "DHS trimmed", "cluster_analysis.csv"))

cat("Clusters snapped to nearest sub-county (point fell outside a polygon):", sum(outside), "\n")
cat("Sub-counties with at least one cluster:", n_distinct(final$subcounty), "of", nrow(subcounties), "\n")
cat("County name mismatches (DHS vs boundary file):",
    sum(tolower(final$county) != tolower(final$county_shp)), "\n")
print(summary(final$camp_dist_km))
print(summary(as.vector(table(final$subcounty))))
