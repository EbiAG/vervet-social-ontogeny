library(tidyverse)
library(muxViz)
source("./functions/functions_analysis.R")

library(glmmTMB)
library(modelbased)
library(performance)
library(DHARMa)

# Load data ----
## Identify focal ----
focal_ind <- read.csv("./data/temp/node_attributes.csv") %>%
    filter(Type == "Focal") %>%
    select(-c(Season, Type)) %>%
    distinct()

## Kinship data ----
# Load Kin data
kin_net <- read.csv("./data/temp/edgelist_kinship.csv") %>%
    # Only select maternal and sibling relationships
    # mutate(kinship = ifelse(kinship == 1, 0, kinship)) %>%
    group_by(Group) %>%
    # Normalise weight to lie between 0 and 1
    mutate(
        weight = (kinship - min(kinship)) / (max(kinship) - min(kinship))
    ) %>%
    ungroup() %>%
    filter(weight > 0) # Remove 0 weights

# Ensure ID1 is focal
kin_net <- kin_net %>%
    mutate(
        ID1_temp = ifelse(ID1 %in% focal_ind$ID, ID1, ID2),
        ID2_temp = ifelse(ID1 %in% focal_ind$ID, ID2, ID1)
    ) %>%
    select(-c(ID1, ID2)) %>%
    rename(ID1 = ID1_temp, ID2 = ID2_temp)

# Select rows were both are focal and reverse the order of the IDs
kin_net_focal <- kin_net %>%
    mutate(
        ID1_focal = ifelse(ID1 %in% focal_ind$ID, "Focal", "Kin"),
        ID2_focal = ifelse(ID2 %in% focal_ind$ID, "Focal", "Kin")
    ) %>%
    filter(ID1_focal == "Focal" & ID2_focal == "Focal") %>%
    rename("ID1" = "ID2", "ID2" = "ID1")

# Combine with original
kin_net_full <- bind_rows(kin_net, kin_net_focal) %>%
    select(Group, ID1, ID2, weight)

# This combination ensures that when both ID1 and ID2 are focal, there are edges in both directions

## Grooming data ----
grooming <- read.csv("./data/temp/edgelist_grooming.csv") %>%
    rename("weight" = "prop_sum")

groomed <- read.csv("./data/temp/edgelist_groomed.csv") %>%
    rename("weight" = "prop_sum")

# Ensure focalIDs are ID1 in all networks
grooming <- grooming %>%
    mutate(
        ID1_temp = ifelse(ID1 %in% focal_ind$ID, ID1, ID2),
        ID2_temp = ifelse(ID1 %in% focal_ind$ID, ID2, ID1)
    ) %>%
    select(-c(ID1, ID2)) %>%
    rename(ID1 = ID1_temp, ID2 = ID2_temp)

groomed <- groomed %>%
    mutate(
        ID1_temp = ifelse(ID1 %in% focal_ind$ID, ID1, ID2),
        ID2_temp = ifelse(ID1 %in% focal_ind$ID, ID2, ID1)
    ) %>%
    select(-c(ID1, ID2)) %>%
    rename(ID1 = ID1_temp, ID2 = ID2_temp)

## Proximity data ----
# Since these are directed networks, we need to ensure that focal-focal links are present in both directions in the proximity networks, similar to kin networks
prox_1m <- read.csv("./data/temp/edgelist_proximity_1m.csv") %>%
    rename("weight" = "prop_sum")

# Ensure focalIDs are ID1 in all networks
prox_1m <- prox_1m %>%
    mutate(
        ID1_temp = ifelse(ID1 %in% focal_ind$ID, ID1, ID2),
        ID2_temp = ifelse(ID1 %in% focal_ind$ID, ID2, ID1)
    ) %>%
    select(-c(ID1, ID2)) %>%
    rename(ID1 = ID1_temp, ID2 = ID2_temp)

# Select rows were both are focal and reverse the order of the IDs
prox_1m_focal <- prox_1m %>%
    mutate(
        ID1_focal = ifelse(ID1 %in% focal_ind$ID, "Focal", "NonFocal"),
        ID2_focal = ifelse(ID2 %in% focal_ind$ID, "Focal", "NonFocal")
    ) %>%
    filter(ID1_focal == "Focal" & ID2_focal == "Focal") %>%
    rename("ID1" = "ID2", "ID2" = "ID1")

# Combine with original
prox_1m_full <- bind_rows(prox_1m, prox_1m_focal) %>%
    select(Group, Season, ID1, ID2, weight)

## Combine datasets ----
behavioural_data <- bind_rows(
    prox_1m_full %>% mutate(net_type = "proximity"),
    grooming %>% mutate(net_type = "grooming"),
    groomed %>% mutate(net_type = "groomed")
)

behavioural_age_dfs <- filter_age_dfs(behavioural_data, focal_ind)
kin_age_dfs <- filter_age_dfs(kin_net_full, focal_ind)

# Extract overlap ----
results_list <- list()
ages <- c("<1yo", "1yo", "2yo")
multiplex_type <- "4layer"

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
        directed = TRUE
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
## Kinship - Grooming ----
kin_grooming_eo_mod1 <- glmmTMB(
    overlap ~ age + (1 | Group / season),
    data = edge_ov_df %>% filter(layers == "K-Gr"),
    family = beta_family()
)
check_model(kin_grooming_eo_mod1)
sim_out <- simulateResiduals(kin_grooming_eo_mod1, n = 1000)
plot(sim_out)

estimate_means(kin_grooming_eo_mod1, by = "age")
estimate_contrasts(kin_grooming_eo_mod1, contrast = "age")

## Kinship - Groomed ----
kin_groomed_eo_mod1 <- glmmTMB(
    overlap ~ age + (1 | Group / season),
    data = edge_ov_df %>% filter(layers == "K-Gd"),
    family = beta_family()
)
check_model(kin_groomed_eo_mod1)
sim_out <- simulateResiduals(kin_groomed_eo_mod1, n = 1000)
plot(sim_out)

estimate_means(kin_groomed_eo_mod1, by = "age")
estimate_contrasts(kin_groomed_eo_mod1, contrast = "age")

## Proximity - Grooming ----
prox_grooming_eo_mod1 <- glmmTMB(
    overlap ~ age + (1 | Group / season),
    data = edge_ov_df %>% filter(layers == "P-Gr"),
    family = beta_family()
)
check_model(prox_grooming_eo_mod1)
sim_out <- simulateResiduals(prox_grooming_eo_mod1, n = 1000)
plot(sim_out)

estimate_means(prox_grooming_eo_mod1, by = "age")
estimate_contrasts(prox_grooming_eo_mod1, contrast = "age")

## Proximity - Groomed ----
prox_groomed_eo_mod1 <- glmmTMB(
    overlap ~ age + (1 | Group / season),
    data = edge_ov_df %>% filter(layers == "P-Gd"),
    family = beta_family()
)
check_model(prox_groomed_eo_mod1)
sim_out <- simulateResiduals(prox_groomed_eo_mod1, n = 1000)
plot(sim_out)

estimate_means(prox_groomed_eo_mod1, by = "age")
estimate_contrasts(prox_groomed_eo_mod1, contrast = "age")

## Grooming and Groomed ----
groom_groomed_eo_mod1 <- glmmTMB(
    overlap ~ age + (1 | Group / season),
    data = edge_ov_df %>% filter(layers == "Gr-Gd"),
    family = beta_family()
)
check_model(groom_groomed_eo_mod1)
sim_out <- simulateResiduals(groom_groomed_eo_mod1, n = 1000)
plot(sim_out)

estimate_means(groom_groomed_eo_mod1, by = "age")
estimate_contrasts(groom_groomed_eo_mod1, contrast = "age")

# Output CSVs ----
write.csv(
    edge_ov_df,
    "./data/output/groom_multiplex/groom_kin_prox_edge_overlap.csv",
    row.names = FALSE
)

eo_mm <- bind_rows(
    estimate_means(kin_grooming_eo_mod1, by = "age") %>%
        mutate(layers = "K-Gr"),
    estimate_means(kin_groomed_eo_mod1, by = "age") %>%
        mutate(layers = "K-Gd"),
    estimate_means(prox_grooming_eo_mod1, by = "age") %>%
        mutate(layers = "P-Gr"),
    estimate_means(prox_groomed_eo_mod1, by = "age") %>%
        mutate(layers = "P-Gd"),
    estimate_means(groom_groomed_eo_mod1, by = "age") %>%
        mutate(layers = "Gr-Gd")
) %>%
    select(layers, age, everything())

write.csv(
    eo_mm,
    "./data/output/groom_multiplex/groom_kin_prox_edge_overlap_marginal_means.csv",
    row.names = FALSE
)

eo_contrasts <- bind_rows(
    estimate_contrasts(kin_grooming_eo_mod1, contrast = "age") %>%
        mutate(layers = "K-Gr"),
    estimate_contrasts(kin_groomed_eo_mod1, contrast = "age") %>%
        mutate(layers = "K-Gd"),
    estimate_contrasts(prox_grooming_eo_mod1, contrast = "age") %>%
        mutate(layers = "P-Gr"),
    estimate_contrasts(prox_groomed_eo_mod1, contrast = "age") %>%
        mutate(layers = "P-Gd"),
    estimate_contrasts(groom_groomed_eo_mod1, contrast = "age") %>%
        mutate(layers = "Gr-Gd")
) %>%
    select(layers, everything())

write.csv(
    eo_contrasts,
    "./data/output/groom_multiplex/groom_kin_prox_edge_overlap_contrasts.csv",
    row.names = FALSE
)
