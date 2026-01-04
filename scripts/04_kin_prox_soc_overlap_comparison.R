library(tidyverse)
library(muxViz)
source("./functions/functions_analysis.R")

library(glmmTMB)
library(modelbased)
library(performance)
library(DHARMa)

# Load data ----
## Kinship data ----
kin_net <- read.csv("./data/temp/edgelist_kinship.csv") %>%
    group_by(Group) %>%
    # Normalise weight to lie between 0 and 1
    mutate(
        weight = (kinship - min(kinship)) / (max(kinship) - min(kinship))
    ) %>%
    ungroup() %>%
    filter(weight > 0) # Remove 0 weights
table(kin_net$weight)

## Proximity data ----
prox_1m <- read.csv("./data/temp/edgelist_proximity_1m.csv") %>%
    rename("weight" = "prop_sum")
range(prox_1m$weight)

# Verify that IDs are unique to groups
prox_1m %>%
    select(Group, ID1, ID2) %>%
    pivot_longer(cols = c(ID1, ID2), names_to = "source", values_to = "ID") %>%
    group_by(ID) %>%
    summarise(
        n_groups = n_distinct(Group)
    ) %>%
    ungroup() %>%
    filter(n_groups > 1)
# No IDs are shared between groups

# prox_5m <- read.csv("./data/temp/edgelist_proximity_5m.csv") %>%
#     rename("weight" = "prop_sum")
# range(prox_5m$weight)

## Social data ----
soc <- read.csv("./data/temp/edgelist_social.csv") %>%
    rename("weight" = "prop_sum")
# allogrooming <- read.csv("./data/temp/edgelist_grooming_groomed.csv") %>%
#     rename("weight" = "prop_sum")
# affiliative <- read.csv("./data/temp/edgelist_affiliative.csv") %>%
#     rename("weight" = "prop_sum")

## Identify focal ----
focal_ind <- read.csv("./data/temp/node_attributes.csv") %>%
    filter(Type == "Focal") %>%
    select(-c(Season, Type)) %>%
    distinct()
table(focal_ind$Group, focal_ind$AgeR)

## Ensure focal IDs are ID1 in all networks ----
prox_1m <- prox_1m %>%
    mutate(
        ID1_temp = ifelse(ID1 %in% focal_ind$ID, ID1, ID2),
        ID2_temp = ifelse(ID1 %in% focal_ind$ID, ID2, ID1)
    ) %>%
    select(-c(ID1, ID2)) %>%
    rename(ID1 = ID1_temp, ID2 = ID2_temp)

soc <- soc %>%
    mutate(
        ID1_temp = ifelse(ID1 %in% focal_ind$ID, ID1, ID2),
        ID2_temp = ifelse(ID1 %in% focal_ind$ID, ID2, ID1)
    ) %>%
    select(-c(ID1, ID2)) %>%
    rename(ID1 = ID1_temp, ID2 = ID2_temp)

kin_net <- kin_net %>%
    mutate(
        ID1_temp = ifelse(ID1 %in% focal_ind$ID, ID1, ID2),
        ID2_temp = ifelse(ID1 %in% focal_ind$ID, ID2, ID1)
    ) %>%
    select(-c(ID1, ID2)) %>%
    rename(ID1 = ID1_temp, ID2 = ID2_temp)

## Combine datasets ----
behavioural_data <- bind_rows(
    prox_1m %>% mutate(net_type = "proximity"),
    soc %>% mutate(net_type = "social")
)

behavioural_age_dfs <- filter_age_dfs(behavioural_data, focal_ind)
kin_age_dfs <- filter_age_dfs(kin_net, focal_ind)

# Extract edge overlap ----
results_list <- list()
ages <- c("<1yo", "1yo", "2yo")
multiplex_type <- "3layer"

for (i in 1:3) {
    age_name <- ages[i]
    age_key <- paste0("age", i)

    # Get age-specific data
    kin_age_data <- kin_age_dfs[[age_key]]
    behav_age_data <- behavioural_age_dfs[[age_key]]

    # Calculate overlaps for this age class
    age_overlaps <- calculate_seasonal_multiplex_overlap(
        kin_age_data, behav_age_data,
        seasons = c("Summer", "Winter_1", "Winter_2"),
        multiplex_type = multiplex_type,
        directed = FALSE
    )

    age_overlaps$age <- age_name
    results_list[[age_name]] <- age_overlaps
}

edge_ov_df <- bind_rows(results_list) %>%
    mutate(
        age = factor(age, levels = c("<1yo", "1yo", "2yo"))
    )

# Group summary
edge_ov_summary <- edge_ov_df %>%
    group_by(Group, age, layers) %>%
    summarise(
        mean_overlap = mean(overlap),
        sd_overlap = sd(overlap)
    )

# Statistics ----
## Kinship - Proximity ----
kin_prox_eo_mod1 <- glmmTMB(
    overlap ~ age + (1 | Group / season),
    data = edge_ov_df %>% filter(layers == "K-P"),
    family = beta_family()
)

check_model(kin_prox_eo_mod1)
sim_out <- simulateResiduals(kin_prox_eo_mod1, n = 1000)
plot(sim_out)

estimate_means(kin_prox_eo_mod1, by = "age")
estimate_contrasts(kin_prox_eo_mod1, contrast = "age")

## Kinship - Social ----
kin_soc_eo_mod1 <- glmmTMB(
    overlap ~ age + (1 | Group / season),
    data = edge_ov_df %>% filter(layers == "K-S"),
    family = beta_family()
)
check_model(kin_soc_eo_mod1)
sim_out <- simulateResiduals(kin_soc_eo_mod1, n = 1000)
plot(sim_out)

estimate_means(kin_soc_eo_mod1, by = "age")
estimate_contrasts(kin_soc_eo_mod1, contrast = "age")

## Proximity - Social ----
prox_soc_eo_mod1 <- glmmTMB(
    overlap ~ age + (1 | Group / season),
    data = edge_ov_df %>% filter(layers == "P-S"),
    family = beta_family()
)
check_model(prox_soc_eo_mod1)
sim_out <- simulateResiduals(prox_soc_eo_mod1, n = 1000)
plot(sim_out)

estimate_means(prox_soc_eo_mod1, by = "age")
estimate_contrasts(prox_soc_eo_mod1, contrast = "age")

# Output CSVs ----
write.csv(
    edge_ov_df,
    "./data/output/kin_proximity_social_multiplex/kin_prox_social_edge_overlap.csv",
    row.names = FALSE
)

eo_mm <- bind_rows(
    estimate_means(kin_prox_eo_mod1, by = "age") %>%
        mutate(layers = "K-P"),
    estimate_means(kin_soc_eo_mod1, by = "age") %>%
        mutate(layers = "K-S"),
    estimate_means(prox_soc_eo_mod1, by = "age") %>%
        mutate(layers = "P-S")
) %>%
    select(layers, age, everything())

write.csv(
    eo_mm,
    "./data/output/kin_proximity_social_multiplex/kin_prox_social_edge_overlap_marginal_means.csv",
    row.names = FALSE
)

eo_contrasts <- bind_rows(
    estimate_contrasts(kin_prox_eo_mod1, contrast = "age") %>%
        mutate(layers = "K-P"),
    estimate_contrasts(kin_soc_eo_mod1, contrast = "age") %>%
        mutate(layers = "K-S"),
    estimate_contrasts(prox_soc_eo_mod1, contrast = "age") %>%
        mutate(layers = "P-S")
) %>%
    select(layers, everything())

write.csv(
    eo_contrasts,
    "./data/output/kin_proximity_social_multiplex/kin_prox_social_edge_overlap_contrasts.csv",
    row.names = FALSE
)
