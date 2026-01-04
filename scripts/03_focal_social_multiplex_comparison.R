library(tidyverse)
library(muxViz)
source("./functions/functions_analysis.R")

library(glmmTMB)
library(modelbased)
library(performance)
library(DHARMa)

# Load data ----
## All social behaviours ----
social_edgelist <- read.csv("./data/temp/edgelist_social.csv") %>%
    rename("weight" = "prop_sum") %>%
    mutate(
        layer = case_when(
            Season == "Summer" ~ 1,
            Season == "Winter_1" ~ 2,
            Season == "Winter_2" ~ 3
        )
    )

## Node attributes ----
node_attr <- read.csv("./data/temp/node_attributes.csv") %>%
    mutate(
        layer = case_when(
            Season == "Summer" ~ 1,
            Season == "Winter_1" ~ 2,
            Season == "Winter_2" ~ 3
        ),
        AgeR = factor(AgeR, levels = c(
            "<1yo", "1yo", "2yo", "3yo", "4yo", ">4yo"
        )),
        Sex = factor(Sex, levels = c("Female", "Male"))
    )

## Node attributes of focal ----
focal_ind <- node_attr %>%
    filter(Type == "Focal") %>%
    select(Group, ID, Sex, AgeR, MothR) %>%
    distinct()

# Calculate metrics ----
social_metrics <- calculate_metrics_from_edgelist(
    social_edgelist,
    n_layers = 3, directed = FALSE
)

## Obtain metrics for only focal individuals ----
social_metrics_focal <- focal_ind %>%
    left_join(social_metrics, by = c("Group", "ID"))

# Statistics ----
## Social ----
social_metrics_focal <- social_metrics_focal %>%
    mutate(
        eigenvector_mod = ((eigenvector * (n() - 1) + 0.5) / n())
    )

### Degree ----
mdeg_social_mod1 <- glmmTMB(
    degree ~ AgeR + Sex + MothR +  Group,
    data = social_metrics_focal,
    family = poisson
)
check_model(mdeg_social_mod1)
sim_out <- simulateResiduals(mdeg_social_mod1, n = 1000)
testDispersion(sim_out) # 0.52, p = 0.116
plot(sim_out) # Some skew

output_marginal_means(mdeg_social_mod1) %>%
    select(Predictor, Level, Mean = rate, SE, CI_low, CI_high)
output_contrasts(mdeg_social_mod1)

### Strength ----
mstr_social_mod1 <- glmmTMB(
    strength ~ AgeR + Sex + MothR + Group,
    data = social_metrics_focal,
    family = gaussian
)
check_model(mstr_social_mod1)
sim_out <- simulateResiduals(mstr_social_mod1, n = 1000)
plot(sim_out) # Some skew

output_marginal_means(mstr_social_mod1) %>%
    select(Predictor, Level, Mean, SE, CI_low, CI_high)
output_contrasts(mstr_social_mod1)

### Eigenvector centrality ----
meig_social_mod1 <- glmmTMB(
    eigenvector_mod ~ AgeR + Sex + MothR + Group,
    data = social_metrics_focal,
    family = beta_family()
)
check_model(meig_social_mod1)
sim_out <- simulateResiduals(meig_social_mod1, n = 1000)
plot(sim_out) # Some skew

output_marginal_means(meig_social_mod1) %>%
    select(Predictor, Level, Mean, SE, CI_low, CI_high)
output_contrasts(meig_social_mod1)

# Output CSVs ----
write.csv(
    bind_rows(
        social_metrics_focal %>% mutate(Behaviour = "Social")
    ),
    "./data/output/focal_multiplex_metrics/focal_social_multiplex_metrics.csv",
    row.names = FALSE
)

# Marginal means
focal_mm <- bind_rows(
    output_marginal_means(mdeg_social_mod1) %>%
        rename(Mean = rate) %>%
        mutate(Behaviour = "Social", property = "MultiDegree"),
    output_marginal_means(mstr_social_mod1) %>%
        mutate(Behaviour = "Social", property = "MultiStrength"),
    output_marginal_means(meig_social_mod1) %>%
        mutate(Behaviour = "Social", property = "MultiEigenvector")
) %>%
    mutate(Level = coalesce(AgeR, Sex, MothR, Group)) %>%
    dplyr::select(
        Behaviour, property, Predictor, Level, Mean, SE, CI_low, CI_high
    )

write.csv(
    focal_mm,
    "./data/output/focal_multiplex_metrics/focal_social_multiplex_marginal_means.csv",
    row.names = FALSE
)

# Contrasts
focal_contrasts <- bind_rows(
    output_contrasts(mdeg_social_mod1) %>%
        mutate(Behaviour = "Social", property = "MultiDegree"),
    output_contrasts(mstr_social_mod1) %>%
        mutate(Behaviour = "Social", property = "MultiStrength"),
    output_contrasts(meig_social_mod1) %>%
        mutate(Behaviour = "Social", property = "MultiEigenvector")
) %>%
    select(
        Behaviour, property, Predictor, Level1, Level2,
        Difference, CI_low, CI_high, SE, df,
        t, z, p
    )

write.csv(
    focal_contrasts,
    "./data/output/focal_multiplex_metrics/focal_social_multiplex_contrasts.csv",
    row.names = FALSE
)
