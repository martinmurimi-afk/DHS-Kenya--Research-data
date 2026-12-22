library(dplyr)
library(readr)

args <- commandArgs(TRUE)
base <- if (length(args)) args[1] else "C:/Users/hp/Downloads/DHS Kenya, Research data/DHS trimmed"
adult_age <- 15
child_ages <- 6:14

pr <- read_csv(file.path(base, "pr_persons.csv.gz"), show_col_types = FALSE)
hr <- read_csv(file.path(base, "hr_households.csv"), show_col_types = FALSE)
ge <- read_csv(file.path(base, "ge_clusters.csv"), show_col_types = FALSE)
gc <- read_csv(file.path(base, "gc_covariates.csv"), show_col_types = FALSE)

improved_water <- c("piped into dwelling", "piped to yard/plot", "piped to neighbor",
                    "public tap/standpipe", "tube well or borehole", "protected well",
                    "protected spring", "rainwater", "bottled water", "tanker truck",
                    "cart with small tank")
improved_san <- c("flush to piped sewer system", "flush to septic tank", "flush to pit latrine",
                  "ventilated improved pit latrine (vip)", "pit latrine with slab",
                  "composting toilet")

hh_itn <- hr %>%
  mutate(has_itn = if_any(starts_with("hml10_"), ~ .x %in% "yes")) %>%
  select(hv001, hv002, has_itn)

persons <- pr %>%
  left_join(hh_itn, by = c("hv001", "hv002")) %>%
  mutate(age = suppressWarnings(as.numeric(hv105)), w = hv005 / 1e6) %>%
  mutate(child = age %in% child_ages) %>%
  filter(hv103 == "yes", age >= adult_age | child,
         if_else(child, !is.na(hv121), !is.na(hv106)),
         hdis9 %in% c("no difficulty", "some difficulty", "a lot of difficulty", "cannot do at all")) %>%
  transmute(
    hv001, w, child,
    female  = hv104 == "female",
    poor    = hv270 %in% c("poorest", "poorer"),
    noedu   = if_else(child, hv121 == "no", startsWith(hv106, "no education")),
    dis     = hdis9 %in% c("a lot of difficulty", "cannot do at all"),
    nowater = !hv201 %in% improved_water,
    nosan   = !hv205 %in% improved_san,
    nonet   = !has_itn
  ) %>%
  mutate(n_dis = female + poor + noedu + dis + nowater + nosan + nonet,
         f_poor = female & poor, f_noedu = female & noedu, f_dis = female & dis,
         poor_dis = poor & dis, f_poor_dis = female & poor & dis,
         poor_noedu = poor & noedu, noedu_nowater_nonet = noedu & nowater & nonet,
         poor_nowater_nosan = poor & nowater & nosan,
         cum2 = n_dis >= 2, cum3 = n_dis >= 3, cum4 = n_dis >= 4)

marginal <- c("female", "poor", "noedu", "dis", "nowater", "nosan", "nonet")
intersectional <- c("f_poor", "f_noedu", "f_dis", "poor_dis", "f_poor_dis", "poor_noedu",
                    "noedu_nowater_nonet", "poor_nowater_nosan", "cum2", "cum3", "cum4")

clusters <- persons %>%
  group_by(hv001) %>%
  summarise(n_persons = n(), n_children = sum(child),
            across(all_of(marginal), ~ weighted.mean(.x, w), .names = "m_{.col}"),
            across(all_of(intersectional), ~ weighted.mean(.x, w), .names = "i_{.col}"),
            .groups = "drop") %>%
  left_join(ge, by = c("hv001" = "DHSCLUST")) %>%
  left_join(select(gc, -DHSID), by = c("hv001" = "DHSCLUST")) %>%
  rename(cluster = hv001, county = ADM1NAME, zone = DHSREGNA, urban_rural = URBAN_RURA)

write_csv(clusters, file.path(base, "cluster_indicators.csv"))
cat(nrow(persons), "persons (", sum(persons$child), "children aged 6-14 ) in", nrow(clusters),
    "clusters; median n per cluster:", median(clusters$n_persons), "\n")
