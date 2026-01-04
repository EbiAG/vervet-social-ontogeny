library(tidyverse)
library(muxViz)
source("./functions/functions_analysis.R")

library(glmmTMB)
library(modelbased)
library(performance)
library(DHARMa)

# Load data ----
## 1m proximity ----
prox_1m <- read.csv("./data/temp/edgelist_proximity_1m.csv") %>%
    rename("weight" = "prop_sum") %>%
    mutate(
        layer = case_when(
            Season == "Summer" ~ 1,
            Season == "Winter_1" ~ 2,
            Season == "Winter_2" ~ 3
        )
    )
table(prox_1m$layer)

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

# Obtain node level properties ----
prox1m_metrics <- calculate_metrics_from_edgelist(
    prox_1m,
    n_layers = 3, directed = FALSE
)

# Obtain metrics for only focal individuals
focal_metrics_1m <- focal_ind %>%
    left_join(prox1m_metrics, by = c("Group", "ID"))

# Summary stats per AgeR
focal_metrics_1m %>%
    group_by(Group, AgeR) %>%
    summarise(
        n = n(),
        mean_degree = mean(degree),
        mean_strength = mean(strength),
        mean_eigenvector = mean(eigenvector)
    )

# Statistics ----
## Proximity - 1m ----
focal_metrics_1m <- focal_metrics_1m %>%
    mutate(
        eigenvector_mod = ((eigenvector * (n() - 1) + 0.5) / n())
    )
# Modify eigenvector for beta family (0,1)

### Degree ----
mdeg_1m_mod1 <- glmmTMB(
    degree ~ AgeR + Sex + MothR +  Group,
    data = focal_metrics_1m,
    family = poisson
)
check_model(mdeg_1m_mod1)
sim_out <- simulateResiduals(mdeg_1m_mod1, n = 1000)
testDispersion(sim_out)
plot(sim_out)

output_marginal_means(mdeg_1m_mod1) %>%
    select(Predictor, Level, Mean = rate, SE, CI_low, CI_high)
output_contrasts(mdeg_1m_mod1)

### Strength ----
mstr_1m_mod1 <- glmmTMB(
    strength ~ AgeR + Sex + MothR + Group,
    data = focal_metrics_1m,
    family = gaussian
)
check_model(mstr_1m_mod1)
sim_out <- simulateResiduals(mstr_1m_mod1, n = 1000)
plot(sim_out)

output_marginal_means(mstr_1m_mod1) %>%
    select(Predictor, Level, Mean, SE, CI_low, CI_high)
output_contrasts(mstr_1m_mod1)

### Eigenvector Centrality ----
meig_1m_mod1 <- glmmTMB(
    eigenvector_mod ~ AgeR + Sex + MothR + Group,
    data = focal_metrics_1m,
    family = beta_family()
)
check_model(meig_1m_mod1)
sim_out <- simulateResiduals(meig_1m_mod1, n = 1000)
plot(sim_out)

output_marginal_means(meig_1m_mod1) %>%
    select(Predictor, Level, Mean, SE, CI_low, CI_high)
output_contrasts(meig_1m_mod1)

# Output CSVs ----
write.csv(
    bind_rows(
        focal_metrics_1m %>% mutate(proximity = "1m"),
        focal_metrics_5m %>% mutate(proximity = "5m")
    ),
    "./data/output/focal_multiplex_metrics/focal_proximity_multiplex_metrics.csv",
    row.names = FALSE
)

# Marginal means
focal_mm <- bind_rows(
    output_marginal_means(mdeg_1m_mod1) %>%
        rename(Mean = rate) %>%
        mutate(proximity = "1m", property = "MultiDegree"),
    output_marginal_means(mstr_1m_mod1) %>%
        mutate(proximity = "1m", property = "MultiStrength"),
    output_marginal_means(meig_1m_mod1) %>%
        mutate(proximity = "1m", property = "MultiEigenvector"),
    output_marginal_means(mdeg_5m_mod1) %>%
        rename(Mean = rate) %>%
        mutate(proximity = "5m", property = "MultiDegree"),
    output_marginal_means(mstr_5m_mod1) %>%
        mutate(proximity = "5m", property = "MultiStrength"),
    output_marginal_means(meig_5m_mod1) %>%
        mutate(proximity = "5m", property = "MultiEigenvector")
) %>%
    mutate(Level = coalesce(AgeR, Sex, MothR, Group)) %>%
    select(proximity, property, Predictor, Level, Mean, SE, CI_low, CI_high)

write.csv(
    focal_mm,
    "./data/output/focal_multiplex_metrics/focal_proximity_multiplex_metrics_marginalmeans.csv",
    row.names = FALSE
)

# Contrasts
focal_contr <- bind_rows(
    output_contrasts(mdeg_1m_mod1) %>%
        mutate(proximity = "1m", property = "MultiDegree"),
    output_contrasts(mstr_1m_mod1) %>%
        mutate(proximity = "1m", property = "MultiStrength"),
    output_contrasts(meig_1m_mod1) %>%
        mutate(proximity = "1m", property = "MultiEigenvector"),
    output_contrasts(mdeg_5m_mod1) %>%
        mutate(proximity = "5m", property = "MultiDegree"),
    output_contrasts(mstr_5m_mod1) %>%
        mutate(proximity = "5m", property = "MultiStrength"),
    output_contrasts(meig_5m_mod1) %>%
        mutate(proximity = "5m", property = "MultiEigenvector")
) %>%
    select(
        proximity, property, Predictor, Level1, Level2,
        Difference, CI_low, CI_high, SE, df,
        t, z, p
    )

write.csv(
    focal_contr,
    "./data/output/focal_multiplex_metrics/focal_proximity_multiplex_metrics_contrasts.csv",
    row.names = FALSE
)
