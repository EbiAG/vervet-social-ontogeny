library(tidyverse)
library(glmmTMB)
library(modelbased)
library(performance)
library(DHARMa)
library(emmeans)

# Load data ----
## Proxiimity data ----
prox_1m <- read.csv("./data/raw/data_proximity_full.csv") %>%
    mutate(
        Date = ymd_hms(Date.aaaa.mm.jj),
        Time.at.start = case_when(
            Time.at.start == "13:00am" ~ "1pm",
            Time.at.start == "13:05am" ~ "1:05pm",
            Time.at.start == "13:15am" ~ "1:15pm",
            Time.at.start == "13:20am" ~ "1:20pm",
            Time.at.start == "13:30am" ~ "1:30pm",
            Time.at.start == "10:00a" ~ "10am",
            Time.at.start == "12:15am0" ~ "12:15pm",
            TRUE ~ Time.at.start
        ),
        Time = parse_date_time(Time.at.start, orders = c("I:M p", "I p")),
        Time = format(Time, format = "%H:%M")
    ) %>%
    select(
        Group, Season, Order, Date, Time, ID.code,
        Partner, Partner_1m, Partner_5m, Partner_RAD5m
    ) %>%
    filter(Partner_1m != 0)

## Social behaviour data ----
beh_data <- read.csv("./data/raw/data_behaviour_full.csv", na.strings = "")

# Filter only social interactions
beh_data_sub <- beh_data %>%
    filter(Global.activity == "Social") %>%
    filter(!is.na(Social.type))

# Filter specific subsets of data
gg_beh <- beh_data_sub %>%
    filter(Social.type == "Grooming-Groomed")

gfed_beh <- beh_data_sub %>%
    filter(Social.type == "Groomed+Breastfeeding")

# Convert to long form
beh_data_long <- beh_data_sub %>%
    # Pivot all partner-related columns
    pivot_longer(
        # Match all partner columns with regex patterns
        cols = c(
            matches("^Partner$|^Partner_[2-3]$"), # Partner columns
            matches("^Partner_Sex$|^Partner_Sex_[2-3]$"), # Age columns
            matches("^Partner_AgeR$|^Partner_AgeR_[2-3]$"), # Age columns
            matches("^Kin_Code$|^Kin_Code_[2-3]$") # Kin code columns
        ),
        # Extract partner number from column name
        names_to = c(".value", "Partner_No"),
        # Pattern to match: capture the base name, then optionally capture the partner number
        names_pattern = "(Partner|Partner_AgeR|Partner_Sex|Kin_Code)(?:_?([2-3]))?$",
    ) %>%
    # Now remove rows where Partner is NA
    # filter(!is.na(Partner)) %>%
    # Add 1 to Partner_No if it is blank
    mutate(
        Partner_No = ifelse(Partner_No == "", 1, Partner_No)
    )

## Specific behaviour dataframes ----
groomed_beh <- bind_rows(
    beh_data_long %>%
        filter(Social.type == "Groomed") %>%
        filter(!is.na(Partner)),
    beh_data_long %>%
        filter(Social.type == "Grooming-Groomed") %>%
        filter(!is.na(Partner)) %>%
        filter(Partner_No == 2),
    beh_data_long %>%
        filter(Social.type == "Groomed+Breastfeeding") %>%
        filter(!is.na(Partner))
)

grooming_beh <- bind_rows(
    beh_data_long %>%
        filter(Social.type == "Grooming") %>%
        filter(!is.na(Partner)),
    beh_data_long %>%
        filter(Social.type == "Grooming-Groomed") %>%
        filter(!is.na(Partner)) %>%
        filter(Partner_No == 1)
)

affiliative_beh_list <- c(
    "Sitting in contact", "Prompt signal", "Play behaviours", "Carried"
)

affiliative_beh <- beh_data_long %>%
    filter(Social.type %in% affiliative_beh_list) %>%
    filter(!is.na(Partner))

all_social_beh <- bind_rows(
    groomed_beh,
    grooming_beh,
    affiliative_beh
)

## Maternal and node properties ----
# Mother IDs
mother_ids <- read.csv(
    "./data/temp/edgelist_kinship.csv"
) %>%
    filter(kinship == 3)
# 17 mothers in total

# Node attributes
node_attributes <- read.csv(
    "./data/temp/node_attributes.csv"
)

focalIDs <- node_attributes %>%
    filter(Type == "Focal") %>%
    distinct(ID) %>%
    arrange(ID) %>%
    pull(ID)

# Make sure mother_ids has focal as ID1 and mother as ID2
mother_ids <- mother_ids %>%
    mutate(
        focalID = ifelse(
            ID1 %in% focalIDs, ID1, ID2
        ),
        motherID = ifelse(
            ID1 == focalID, ID2, ID1
        )
    ) %>%
    select(
        Group, focalID, motherID, kinship
    )

# Proportion of interactions per individual ----
## Data ----
# Function to extract maternal and other interaction proportion
extract_prop_ind <- function(data, mother_ids, node_attributes) {
    # observed partner-level counts and prop_scans
    obs_df <- data %>%
        group_by(Group, Season, ID.code, Partner) %>%
        summarise(count = n(), .groups = "drop") %>%
        group_by(Group, Season, ID.code) %>%
        mutate(
            n_scans_all = sum(count),
            prop_scans = count / n_scans_all
        ) %>%
        ungroup()

    # all focal x season combinations
    focal_seasons <- node_attributes %>%
        distinct(Group, Season, ID) %>%
        rename(ID.code = ID)

    # expand mothers into every season for their focal
    maternal_grid <- mother_ids %>%
        # join seasons where the focal is present
        left_join(focal_seasons, by = c("Group", "focalID" = "ID.code")) %>%
        # produce the same column names as obs_df for joining
        rename(ID.code = focalID, Partner = motherID) %>%
        select(Group, Season, ID.code, Partner, kinship)

    # create maternal rows (fill missing with zeros)
    maternal_rows <- maternal_grid %>%
        left_join(obs_df, by = c("Group", "Season", "ID.code", "Partner")) %>%
        mutate(
            count = coalesce(count, 0L),
            n_scans_all = coalesce(n_scans_all, 0L),
            prop_scans = if_else(n_scans_all > 0, count / n_scans_all, 0),
            maternal_int = "maternal"
        )

    # keep observed non-maternal partner rows
    non_maternal_obs <- obs_df %>%
        anti_join(
            maternal_grid,
            by = c(
                "Group", "Season", "ID.code", "Partner"
            )) %>%
        mutate(maternal_int = "others")

    # combine and attach node attributes
    mat_prop_df <- bind_rows(maternal_rows, non_maternal_obs) %>%
        # bring kinship into combined frame
        left_join(
            mother_ids,
            by = c(
                "Group",
                "ID.code" = "focalID", "Partner" = "motherID"
            )
        ) %>%
        left_join(
            node_attributes,
            by = c("Group", "Season", "ID.code" = "ID")
        ) %>%
        mutate(
            prop_mod = (prop_scans * (n() - 1) + 0.5) / n(),
            AgeR = factor(AgeR, levels = c("<1yo", "1yo", "2yo")),
            maternal_int = factor(
                maternal_int,
                levels = c("maternal", "others")
            )
        )

    return(mat_prop_df)
}

# Proximity maternal interactions
prox1m_prop <- extract_prop_ind(
    prox_1m,
    mother_ids,
    node_attributes
)
# Verify that there are 3 maternal rows per individual per Group, Season
# prox1m_prop %>%
#     filter(maternal_int == "maternal") %>%
#     group_by(Group, ID.code) %>%
#     summarise(n_maternal = n(), .groups = "drop") %>%
#     filter(n_maternal != 3)

# Social maternal interactions
social_prop <- extract_prop_ind(
    all_social_beh,
    mother_ids,
    node_attributes
)

# Grooming maternal interactions
grooming_prop <- extract_prop_ind(
    grooming_beh,
    mother_ids,
    node_attributes
)

# Groomed maternal interactions
groomed_prop <- extract_prop_ind(
    groomed_beh,
    mother_ids,
    node_attributes
)

## Statistics ----
### Proximity ----
prox1m_prop_mod1 <- glmmTMB(
    prop_mod ~
        maternal_int * AgeR +
        (1 | Group / Season),
    data = prox1m_prop,
    family = beta_family()
)

prox1m_prop_mod2 <- glmmTMB(
    prop_mod ~
        maternal_int + AgeR +
        (1 | Group / Season),
    data = prox1m_prop,
    family = beta_family()
)

anova(prox1m_prop_mod1, prox1m_prop_mod2)

check_model(prox1m_prop_mod1)
sim_out <- simulateResiduals(prox1m_prop_mod1, n = 1000)
plot(sim_out)

estimate_means(
    prox1m_prop_mod1,
    by = c("maternal_int", "AgeR")
)
estimate_contrasts(
    prox1m_prop_mod1, contrast = "maternal_int", by = "AgeR"
)
estimate_contrasts(
    prox1m_prop_mod1, contrast = "AgeR", by = "maternal_int"
)

emmip(
    prox1m_prop_mod1,
    maternal_int ~ AgeR,
    CIs = TRUE,
    type = "response"
)

### Social ----
soc_prop_mod1 <- glmmTMB(
    prop_mod ~
        maternal_int * AgeR +
        (1 | Group / Season),
    data = social_prop,
    family = beta_family()
)

soc_prop_mod2 <- glmmTMB(
    prop_mod ~
        maternal_int + AgeR +
        (1 | Group / Season),
    data = social_prop,
    family = beta_family()
)

anova(soc_prop_mod1, soc_prop_mod2)

check_model(soc_prop_mod1)
sim_out <- simulateResiduals(soc_prop_mod1, n = 1000)
plot(sim_out)

estimate_means(
    soc_prop_mod1,
    by = c("maternal_int", "AgeR")
)
estimate_contrasts(
    soc_prop_mod1, contrast = "maternal_int", by = "AgeR"
)
estimate_contrasts(
    soc_prop_mod1, contrast = "AgeR", by = "maternal_int"
)

emmip(
    soc_prop_mod1,
    maternal_int ~ AgeR,
    CIs = TRUE,
    type = "response"
)

### Grooming ----
grooming_prop_mod1 <- glmmTMB(
    prop_mod ~
        maternal_int * AgeR +
        (1 | Group / Season),
    data = grooming_prop,
    family = beta_family()
)

grooming_prop_mod2 <- glmmTMB(
    prop_mod ~
        maternal_int + AgeR +
        (1 | Group / Season),
    data = grooming_prop,
    family = beta_family()
)

anova(grooming_prop_mod1, grooming_prop_mod2)

check_model(grooming_prop_mod2)
sim_out <- simulateResiduals(grooming_prop_mod2, n = 1000)
plot(sim_out)

estimate_means(
    grooming_prop_mod2,
    by = c("maternal_int", "AgeR")
)
estimate_contrasts(
    grooming_prop_mod2, contrast = "maternal_int", by = "AgeR"
)
estimate_contrasts(
    grooming_prop_mod2, contrast = "AgeR", by = "maternal_int"
)

emmip(
    grooming_prop_mod2,
    maternal_int ~ AgeR,
    CIs = TRUE,
    type = "response"
)

### Groomed ----
groomed_prop_mod1 <- glmmTMB(
    prop_mod ~
        maternal_int * AgeR +
        (1 | Group / Season),
    data = groomed_prop,
    family = beta_family()
)

groomed_prop_mod2 <- glmmTMB(
    prop_mod ~
        maternal_int + AgeR +
        (1 | Group / Season),
    data = groomed_prop,
    family = beta_family()
)

anova(groomed_prop_mod1, groomed_prop_mod2)

check_model(groomed_prop_mod1)
sim_out <- simulateResiduals(groomed_prop_mod1, n = 1000)
plot(sim_out)

estimate_means(
    groomed_prop_mod1,
    by = c("maternal_int", "AgeR")
)
estimate_contrasts(
    groomed_prop_mod1, contrast = "maternal_int", by = "AgeR"
)
estimate_contrasts(
    groomed_prop_mod1, contrast = "AgeR", by = "maternal_int"
)

emmip(
    groomed_prop_mod1,
    maternal_int ~ AgeR,
    CIs = TRUE,
    type = "response"
)

## Output CSVs ----
all_prop <- bind_rows(
    prox1m_prop %>%
        mutate(Behaviour = "Proximity"),
    social_prop %>%
        mutate(Behaviour = "Social"),
    grooming_prop %>%
        mutate(Behaviour = "Grooming"),
    groomed_prop %>%
        mutate(Behaviour = "Groomed")
) %>%
    select(
        Behaviour, Group, Season, ID.code, Partner,
        AgeR, MothR,
        Int_type = maternal_int, prop_scans, prop_mod
    )

### Marginal means ----
prop_mm <- bind_rows(
    estimate_means(prox1m_prop_mod1, by = c("maternal_int", "AgeR")) %>%
        mutate(Behaviour = "Proximity"),
    estimate_means(soc_prop_mod1, by = c("maternal_int", "AgeR")) %>%
        mutate(Behaviour = "Social"),
    estimate_means(grooming_prop_mod2, by = c("maternal_int", "AgeR")) %>%
        mutate(Behaviour = "Grooming"),
    estimate_means(groomed_prop_mod1, by = c("maternal_int", "AgeR")) %>%
        mutate(Behaviour = "Groomed")
)

### Contrasts ----
prop_contr <- bind_rows(
    estimate_contrasts(
        prox1m_prop_mod1, contrast = "maternal_int", by = "AgeR"
    ) %>% mutate(Behaviour = "Proximity", Predictor = "AgeR"),
    estimate_contrasts(
        soc_prop_mod1, contrast = "maternal_int", by = "AgeR"
    ) %>% mutate(Behaviour = "Social", Predictor = "AgeR"),
    estimate_contrasts(
        grooming_prop_mod2, contrast = "maternal_int", by = "AgeR"
    ) %>% mutate(Behaviour = "Grooming", Predictor = "AgeR"),
    estimate_contrasts(
        groomed_prop_mod1, contrast = "maternal_int", by = "AgeR"
    ) %>% mutate(Behaviour = "Groomed", Predictor = "AgeR"),
    estimate_contrasts(
        prox1m_prop_mod1, contrast = "AgeR", by = "maternal_int"
    ) %>% mutate(Behaviour = "Proximity", Predictor = "maternal_int"),
    estimate_contrasts(
        soc_prop_mod1, contrast = "AgeR", by = "maternal_int"
    ) %>% mutate(Behaviour = "Social", Predictor = "maternal_int"),
    estimate_contrasts(
        grooming_prop_mod2, contrast = "AgeR", by = "maternal_int"
    ) %>% mutate(Behaviour = "Grooming", Predictor = "maternal_int"),
    estimate_contrasts(
        groomed_prop_mod1, contrast = "AgeR", by = "maternal_int"
    ) %>% mutate(Behaviour = "Groomed", Predictor = "maternal_int")
)

write.csv(
    all_prop,
    "./data/output/maternal_interactions/proportion_interactions_per_individual.csv",
    row.names = FALSE
)

write.csv(
    prop_mm,
    "./data/output/maternal_interactions/proportion_interactions_per_individual_marginal_means.csv",
    row.names = FALSE
)

write.csv(
    prop_contr,
    "./data/output/maternal_interactions/proportion_interactions_per_individual_contrasts.csv",
    row.names = FALSE
)


# Comparison of proportion of interactions with mothers based on rank ----
## Data ----
all_prop <- read.csv(
    "./data/output/maternal_interactions/proportion_interactions_per_individual.csv"
) %>% filter(Int_type == "maternal")

## Statistics ----
### Proximity ----
prox1m_rank_mod1 <- glmmTMB(
    prop_mod ~
        MothR * AgeR +
        (1 | Group / Season),
    data = all_prop %>%
        filter(Behaviour == "Proximity"),
    family = beta_family()
)

prox1m_rank_mod2 <- glmmTMB(
    prop_mod ~
        MothR + AgeR +
        (1 | Group / Season),
    data = all_prop %>%
        filter(Behaviour == "Proximity"),
    family = beta_family()
)

anova(prox1m_rank_mod1, prox1m_rank_mod2)

check_model(prox1m_rank_mod2)
sim_out <- simulateResiduals(prox1m_rank_mod2, n = 1000)
plot(sim_out)

summary(prox1m_rank_mod2)

estimate_means(
    prox1m_rank_mod2,
    by = c("MothR", "AgeR")
)

estimate_contrasts(
    prox1m_rank_mod2,
    contrast = "MothR"
)

emmip(
    prox1m_rank_mod2,
    MothR ~ AgeR,
    CIs = TRUE,
    type = "response"
)

### Social interactions ----
soc_rank_mod1 <- glmmTMB(
    prop_mod ~
        MothR * AgeR +
        (1 | Group / Season),
    data = all_prop %>%
        filter(Behaviour == "Social"),
    family = beta_family()
)
soc_rank_mod2 <- glmmTMB(
    prop_mod ~
        MothR + AgeR +
        (1 | Group / Season),
    data = all_prop %>%
        filter(Behaviour == "Social"),
    family = beta_family()
)

anova(soc_rank_mod1, soc_rank_mod2)

check_model(soc_rank_mod2)
sim_out <- simulateResiduals(soc_rank_mod2, n = 1000)
plot(sim_out)

summary(soc_rank_mod2)

estimate_means(
    soc_rank_mod2,
    by = c("MothR", "AgeR")
)
estimate_contrasts(
    soc_rank_mod2,
    contrast = "MothR"
)

emmip(
    soc_rank_mod2,
    MothR ~ AgeR,
    CIs = TRUE,
    type = "response"
)

### Grooming interactions ----
grooming_rank_mod1 <- glmmTMB(
    prop_mod ~
        MothR * AgeR +
        (1 | Group / Season),
    data = all_prop %>%
        filter(Behaviour == "Grooming"),
    family = beta_family()
)
grooming_rank_mod2 <- glmmTMB(
    prop_mod ~
        MothR + AgeR +
        (1 | Group / Season),
    data = all_prop %>%
        filter(Behaviour == "Grooming"),
    family = beta_family()
)

anova(grooming_rank_mod1, grooming_rank_mod2)

check_model(grooming_rank_mod2)
sim_out <- simulateResiduals(grooming_rank_mod2, n = 1000)
plot(sim_out)

summary(grooming_rank_mod2)

estimate_means(
    grooming_rank_mod2,
    by = c("MothR", "AgeR")
)

estimate_contrasts(
    grooming_rank_mod2,
    contrast = "MothR"
)

emmip(
    grooming_rank_mod2,
    MothR ~ AgeR,
    CIs = TRUE,
    type = "response"
)

### Groomed interactions ----
groomed_rank_mod1 <- glmmTMB(
    prop_mod ~
        MothR * AgeR +
        (1 | Group / Season),
    data = all_prop %>%
        filter(Behaviour == "Groomed"),
    family = beta_family()
)
groomed_rank_mod2 <- glmmTMB(
    prop_mod ~
        MothR + AgeR +
        (1 | Group / Season),
    data = all_prop %>%
        filter(Behaviour == "Groomed"),
    family = beta_family()
)

anova(groomed_rank_mod1, groomed_rank_mod2)

check_model(groomed_rank_mod2)
sim_out <- simulateResiduals(groomed_rank_mod2, n = 1000)
plot(sim_out)

summary(groomed_rank_mod2)

estimate_means(
    groomed_rank_mod2,
    by = c("MothR", "AgeR")
)

estimate_contrasts(
    groomed_rank_mod2,
    contrast = "MothR"
)

emmip(
    groomed_rank_mod2,
    MothR ~ AgeR,
    CIs = TRUE,
    type = "response"
)

## Output CSVs ----
### Marginal means ----
rank_mm <- bind_rows(
    estimate_means(prox1m_rank_mod2, by = c("MothR", "AgeR")) %>%
        mutate(Behaviour = "Proximity"),
    estimate_means(soc_rank_mod2, by = c("MothR", "AgeR")) %>%
        mutate(Behaviour = "Social"),
    estimate_means(grooming_rank_mod2, by = c("MothR", "AgeR")) %>%
        mutate(Behaviour = "Grooming"),
    estimate_means(groomed_rank_mod2, by = c("MothR", "AgeR")) %>%
        mutate(Behaviour = "Groomed")
) %>%
    select(
        Behaviour, AgeR, MothR,
        Proportion, SE, CI_low, CI_high
    )

write.csv(
    rank_mm,
    "./data/output/maternal_interactions/proportion_maternal_interactions_per_rank_marginal_means.csv",
    row.names = FALSE
)

### Contrasts ----
rank_contr <- bind_rows(
    estimate_contrasts(
        prox1m_rank_mod2, contrast = "MothR"
    ) %>% mutate(Behaviour = "Proximity", Predictor = "MothR"),
    estimate_contrasts(
        soc_rank_mod2, contrast = "MothR"
    ) %>% mutate(Behaviour = "Social", Predictor = "MothR"),
    estimate_contrasts(
        grooming_rank_mod2, contrast = "MothR"
    ) %>% mutate(Behaviour = "Grooming", Predictor = "MothR"),
    estimate_contrasts(
        groomed_rank_mod2, contrast = "MothR"
    ) %>% mutate(Behaviour = "Groomed", Predictor = "MothR")
) %>%
    select(
        Behaviour, Predictor, Level1,
        Level2, Difference, CI_low, CI_high, SE,
        z, p
    )

write.csv(
    rank_contr,
    "./data/output/maternal_interactions/proportion_maternal_interactions_per_rank_contrasts.csv",
    row.names = FALSE
)
