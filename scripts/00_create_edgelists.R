library(tidyverse)

# Proximity ----
## Load data ----
all_data <- read.csv("./data/raw/data_proximity_full.csv")

# From this the important info is to extract date, time, Focal ID and interacting individuals to create the raw edgelist.
# This can then be combined based on the analysis

all_interactions <- all_data %>%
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
        Group, Season, Order, Date, Time, ID.code, Name.of.video,
        Partner, Partner_1m, Partner_5m, Partner_RAD5m
    )

# Summary statistics
all_interactions %>%
    group_by(Group) %>%
    summarise(
        n_dates = n_distinct(Date),
        n = n_distinct(Order),
        n_focals = n_distinct(ID.code),
        n_partners = n_distinct(Partner),
    )
# AK: 42 different dates, 401 different focal samples, 8 focals and 20 partners
# KB: 50 dates, 424 samples, 10 focals, 24 partners

# Obtain unique months and years
all_interactions %>%
    mutate(
        Month = month(Date, label = TRUE)
    ) %>%
    group_by(Group) %>%
    summarise(
        months = list(unique(Month))
    ) %>%
    unnest(cols = months)
# 6 months: Mar, Apr, Jul, Aug, Sep, Oct
# Each pair of two months represent one season

# Obtain focal samples per focal ID
all_interactions %>%
    group_by(Group, ID.code, Season) %>%
    summarise(
        n = n_distinct(Order)
    ) %>%
    ungroup() %>%
    pivot_wider(names_from = Season, values_from = n) %>%
    mutate(
        n = rowSums(select(., -c(Group, ID.code)))
    )
# Lowest is 8 focal samples for Nkomo in Winter_2, Yentna and Yubb in Summer
# Highest is 20 samples for Nciphisa and Ndlovu in Winter_1 and Gijima in Winter_2, Yugi in Winter_2
# Total focal samples, lowest is 39 for Angara, Yampa, Yentna and highest is 55 for Nciphisa

## Create seasonal networks ----
# Obtain number of focal samples per season per ID.code
focal_prox_n <- all_interactions %>%
    group_by(Group, ID.code, Season) %>%
    summarise(
        n = n_distinct(Order),
        n_vid = n_distinct(Name.of.video)
    ) %>%
    ungroup() %>%
    group_by(Group, ID.code) %>%
    mutate(tot_ind = sum(n)) %>%
    ungroup()

### Proximity - 1m ----
prox_1m <- all_interactions %>%
    filter(Partner_1m != 0) %>%
    group_by(Group, Season, ID.code, Partner) %>%
    summarise(
        count = sum(Partner_1m)
    ) %>%
    ungroup() %>%
    left_join(
        focal_n,
        by = c("Group", "Season", "ID.code")
    ) %>%
    # Create consistently ordered ID pairs (alphabetically)
    mutate(
        prop = count / n,
        smaller_ID = pmin(ID.code, Partner),
        larger_ID = pmax(ID.code, Partner)
    ) %>%
    # Group by Group, Season, and ordered IDs
    group_by(Group, Season, smaller_ID, larger_ID) %>%
    # Sum the counts
    summarise(
        count = sum(count),
        focal_n_sum = sum(n),
        prop_avg = mean(prop),
        prop_sum = count/focal_n_sum,
        n = n(),
        .groups = "drop"
    ) %>%
    # Rename back to ID1 and ID2
    rename(
        ID1 = smaller_ID,
        ID2 = larger_ID
    )

# Select only the relevant columns
prox_1m_norm = prox_1m %>%
    select(Group, Season, ID1, ID2, count, prop_sum, prop_avg)

# Count is the raw summed count. Prop average is the average proportion
# Prop sum is the summed proportion
# We use prop sum for now but the results should be similar as the correlation between prop sum and prop avg is very high

### Save edgelists ----
write.csv(
    prox_1m_norm, "./data/temp/edgelist_proximity_1m.csv",
    row.names = FALSE
)

# Create node attributes ----
# Load full data
all_data <- read.csv("./data/raw/data_proximity_full.csv")

# Extract specific columns
node_attributes <- all_data %>%
    dplyr::select(
        Group, Season, ID.code, Partner, Age_Range,
        Focal_sex, Partner_Sex, Partner_AgeR
    ) %>%
    # Pivot longer to create columns for Sex and AgeR for each ID
    pivot_longer(
        cols = c(ID.code, Partner),
        names_to = "source",
        values_to = "ID"
    ) %>%
    mutate(
        Sex = case_when(
            source == "ID.code" ~ Focal_sex,
            source == "Partner" ~ Partner_Sex
        ),
        AgeR = case_when(
            source == "ID.code" ~ Age_Range,
            source == "Partner" ~ Partner_AgeR
        )
    ) %>%
    select(Group, Season, ID, Sex, AgeR) %>%
    distinct()

# Select Focals and add Mothers rank info
focal_attr <- all_data %>%
    dplyr::select(
        Group, ID.code, Quart_moth_Ranks2
    ) %>%
    distinct() %>%
    rename(MothR = Quart_moth_Ranks2) %>%
    mutate(
        Type = "Focal"
    )

node_attributes <- node_attributes %>%
    left_join(
        focal_attr,
        by = c("Group", "ID" = "ID.code")
    ) %>%
    mutate(
        Type = ifelse(is.na(MothR), "Non-focal", "Focal")
    )

# Identify if individuals change values in between season
node_attributes %>%
    group_by(Group, ID) %>%
    summarise(
        n_seasons = n_distinct(Season),
        n_age = n_distinct(AgeR)
    ) %>%
    ungroup() %>%
    filter(n_age > 1)
# 0 values in this filter

## Output CSV ----
write.csv(
    node_attributes, "./data/temp/node_attributes.csv",
    row.names = FALSE
)

# Create focal kinship network ----
# Load data
all_data <- read.csv("./data/raw/data_proximity_full.csv")

kin_net <- all_data %>%
    dplyr::select(
        Group, ID.code, Partner, Kin_Code
    ) %>%
    distinct() %>%
    rename(
        ID1 = ID.code,
        ID2 = Partner,
        kinship = Kin_Code
    ) %>%
    mutate(
        kinship = case_when(
            kinship == 1 ~ 3,
            kinship == 3 ~ 1,
            TRUE ~ kinship
        )
    ) # Correct kincode to have mother-child as highest value

# Ensure that only focal relationships are included
# Get list of focal individuals
focal_list <- all_data %>%
    dplyr::select(
        ID.code
    ) %>%
    distinct() %>%
    pull(ID.code)

# Filter kin edgelist to include only rows where either ID1 or ID2 is in the focal list
kin_net_sub <- kin_net %>%
    filter(ID1 %in% focal_list | ID2 %in% focal_list) %>%
    filter(ID1 != ID2) # Remove self-edges.

kin_net_sub <- kin_net_sub %>%
    mutate(
        smaller_ID = pmin(ID1, ID2),
        larger_ID = pmax(ID1, ID2)
    ) %>%
    group_by(Group, smaller_ID, larger_ID) %>%
    summarise(
        kinship = mean(kinship),
        .groups = "drop"
    ) %>%
    # Rename back to ID1 and ID2
    rename(
        ID1 = smaller_ID,
        ID2 = larger_ID
    )

## Output edgelist ----
write.csv(
    kin_net_sub, "./data/temp/edgelist_kinship.csv",
    row.names = FALSE
)

# Behavioural networks ----
# Load data
beh_data <- read.csv("./data/raw/data_behaviour_full.csv", na.strings = "")

table(beh_data$Global.activity)
# Filter only social interactions
beh_data_sub <- beh_data %>%
    filter(Global.activity == "Social") %>%
    filter(!is.na(Social.type))

# Type of social
beh_data_sub %>%
    group_by(Social.type) %>%
    summarise(
        n = n()
    ) %>%
    ungroup() %>%
    arrange(desc(n))
# 33 blanks which need to be checked.
# Apart from this the most common are Grooming and Groomed
# There are 8 instances of Grooming-Groomed which need to be checked

gg_beh <- beh_data_sub %>%
    filter(Social.type == "Grooming-Groomed")
# These involve 2 partners. Partner_1 is the focal which is grooming
# Partner_2 is the one that the focal is groomed by
# We should include them in the respective edgelists

gfed_beh <- beh_data_sub %>%
    filter(Social.type == "Groomed+Breastfeeding")
# In this most of the instances are by the mother.
# We will add this to the groomed dataset

# In some instances there are more than 1 partner. Comnvert to long form data
# Identify instances of multiple partners
beh_data_sub %>%
    mutate(
        partner1_na = is.na(Partner),
        partner2_na = is.na(Partner_2),
        partner3_na = is.na(Partner_3),
        # Count of non-NA partners
        n_partners = rowSums(!is.na(cbind(Partner, Partner_2, Partner_3)))
    ) %>%
    group_by(n_partners) %>%
    summarise(
        n = n(),
    )
# 764 instances with no Partner_1, 3119 with 1 Partner 118 with 2 and 14 with 3

beh_data_sub %>%
    filter(is.na(Partner)) %>%
    group_by(Social.type) %>%
    summarise(
        n = n()
    )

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

# Focal samples per ID
colnames(beh_data)
beh_focal_n <- beh_data %>%
    group_by(Group, Season, ID.code) %>%
    summarise(
        n_scans = n_distinct(interaction(Video_ID, Begin.Time...msec))
    )

beh_focal_social_n <- beh_data %>%
    filter(Global.activity == "Social") %>%
    filter(!is.na(Social.type)) %>%
    group_by(Group, Season, ID.code) %>%
    summarise(
        n_scans = n_distinct(interaction(Video_ID, Begin.Time...msec))
    )

beh_all_n <- beh_focal_n %>%
    left_join(
        beh_focal_social_n,
        by = c("Group", "Season", "ID.code"),
        suffix = c("_all", "_social")
    )

ggplot(beh_all_n, aes(x = n_scans_all, y = n_scans_social)) +
    geom_point() +
    facet_grid(Season ~ Group) +
    theme_bw()

## Behaviour dataframes ----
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

focal_social_n <- all_social_beh %>%
    group_by(Group, Season, ID.code) %>%
    summarise(
        n_scans_social = n_distinct(interaction(Video_ID, Begin.Time...msec))
    )

## All social behaviour edgelist ----
# Create edgelist of all social behaviours
# This is normalised with all focal scans
all_social_edgelist <- all_social_beh %>%
    group_by(Group, Season, ID.code, Partner) %>%
    summarise(
        count = n()
    ) %>%
    ungroup() %>%
    left_join(
        beh_all_n,
        by = c("Group", "Season", "ID.code")
    ) %>%
    # Create consistently ordered ID pairs (alphabetically)
    mutate(
        prop = count / n_scans_all,
        smaller_ID = pmin(ID.code, Partner),
        larger_ID = pmax(ID.code, Partner)
    ) %>%
    # Group by Group, Season, and ordered IDs
    group_by(Group, Season, smaller_ID, larger_ID) %>%
    # Sum the counts
    summarise(
        count = sum(count),
        focal_n_sum = sum(n_scans_all),
        prop_avg = mean(prop),
        prop_sum = count / focal_n_sum,
        n = n(),
        .groups = "drop"
    ) %>%
    # Rename back to ID1 and ID2
    rename(
        ID1 = smaller_ID,
        ID2 = larger_ID
    )

## Affiliative edgelists ----
# For the 4 affiliative behaviours we normalise to number of scans with social behaviours
# We also don't include directionality - The majority is sitting in contact which is mutual.
# Carried and prompt signal implies directionality but we can ignore for now
affiliative_edgelist <- affiliative_beh %>%
    group_by(Group, Season, ID.code, Partner) %>%
    summarise(
        count = n()
    ) %>%
    ungroup() %>%
    left_join(
        beh_all_n,
        by = c("Group", "Season", "ID.code")
    ) %>%
    # Create consistently ordered ID pairs (alphabetically)
    mutate(
        prop = count / n_scans_social,
        smaller_ID = pmin(ID.code, Partner),
        larger_ID = pmax(ID.code, Partner)
    ) %>%
    # Group by Group, Season, and ordered IDs
    group_by(Group, Season, smaller_ID, larger_ID) %>%
    # Sum the counts
    summarise(
        count = sum(count),
        focal_n_sum = sum(n_scans_social),
        prop_avg = mean(prop),
        prop_sum = count / focal_n_sum,
        n = n(),
        .groups = "drop"
    ) %>%
    # Rename back to ID1 and ID2
    rename(
        ID1 = smaller_ID,
        ID2 = larger_ID
    )

## Groomed edgelist ----
# For grooming behaviour we normalise to number of scans with social behaviours
# However in this case there is directionality from ID.code to Partner.
# So we can't combine IndA-IndB and IndB-IndA
# We will also have to deal with these in the analysis separately
groomed_edgelist <- groomed_beh %>%
    group_by(Group, Season, ID.code, Partner) %>%
    summarise(
        count = n()
    ) %>%
    ungroup() %>%
    left_join(
        beh_all_n,
        by = c("Group", "Season", "ID.code")
    ) %>%
    # Create consistently ordered ID pairs (alphabetically)
    mutate(
        prop = count / n_scans_social,
        ID1 = ID.code,
        ID2 = Partner
    ) %>%
    # Group by Group, Season, and ordered IDs
    group_by(Group, Season, ID1, ID2) %>%
    # Sum the counts
    summarise(
        count = sum(count),
        focal_n_sum = sum(n_scans_social),
        prop_avg = mean(prop),
        prop_sum = count / focal_n_sum,
        n = n(),
        .groups = "drop"
    )

## Grooming edgelist ----
grooming_edgelist <- grooming_beh %>%
    group_by(Group, Season, ID.code, Partner) %>%
    summarise(
        count = n()
    ) %>%
    ungroup() %>%
    left_join(
        beh_all_n,
        by = c("Group", "Season", "ID.code")
    ) %>%
    # Create consistently ordered ID pairs (alphabetically)
    mutate(
        prop = count / n_scans_social,
        ID1 = ID.code,
        ID2 = Partner
    ) %>%
    # Group by Group, Season, and ordered IDs
    group_by(Group, Season, ID1, ID2) %>%
    # Sum the counts
    summarise(
        count = sum(count),
        focal_n_sum = sum(n_scans_social),
        prop_avg = mean(prop),
        prop_sum = count / focal_n_sum,
        n = n(),
        .groups = "drop"
    )

## Grooming and Groomed combined ----
# An edgelist which combines grooming and groomed
# So it quantifies how many times these individuals engaged in grooming interactions
# This is normalised to the number of scans with social behaviours
# This can be used as an undirected edgelist to compare if needed
grooming_groomed_edgelist <- bind_rows(
    grooming_beh,
    groomed_beh
) %>%
    group_by(Group, Season, ID.code, Partner) %>%
    summarise(
        count = n()
    ) %>%
    ungroup() %>%
    left_join(
        beh_all_n,
        by = c("Group", "Season", "ID.code")
    ) %>%
    # Create consistently ordered ID pairs (alphabetically)
    mutate(
        prop = count / n_scans_social,
        smaller_ID = pmin(ID.code, Partner),
        larger_ID = pmax(ID.code, Partner)
    ) %>%
    # Group by Group, Season, and ordered IDs
    group_by(Group, Season, smaller_ID, larger_ID) %>%
    # Sum the counts
    summarise(
        count = sum(count),
        focal_n_sum = sum(n_scans_social),
        prop_avg = mean(prop),
        prop_sum = count / focal_n_sum,
        n = n(),
        .groups = "drop"
    ) %>%
    # Rename back to ID1 and ID2
    rename(
        ID1 = smaller_ID,
        ID2 = larger_ID
    )

## Total sample size ----
total_sample_size <- beh_focal_n %>%
    rename(n_scans_all = n_scans) %>%
    left_join(
        focal_social_n,
        by = c("Group", "Season", "ID.code")
    ) %>%
    left_join(
        focal_prox_n %>% select(Group, Season, ID.code, n) %>%
            rename(n_prox_vid = n),
        by = c("Group", "ID.code", "Season")
    ) %>%
    filter(!is.na(n_scans_social)) %>%
    group_by(Group, ID.code) %>%
    mutate(
        tot_ind_scans = sum(n_scans_all),
        tot_ind_social_scans = sum(n_scans_social),
        tot_ind_prox_vid = sum(n_prox_vid)
    ) %>%
    left_join(
        node_attributes %>%
            select(Group, Season, ID, AgeR),
        by = c("Group", "Season", "ID.code" = "ID")
    ) %>%
    select(Group, ID.code, AgeR, Season,
        everything()
    ) %>%
    arrange(Group, ID.code, Season)

## Save edgelists ----
write.csv(
    all_social_edgelist, "./data/temp/edgelist_social.csv",
    row.names = FALSE
)
write.csv(
    grooming_edgelist, "./data/temp/edgelist_grooming.csv",
    row.names = FALSE
)
write.csv(
    groomed_edgelist, "./data/temp/edgelist_groomed.csv",
    row.names = FALSE
)
write.csv(
    affiliative_edgelist, "./data/temp/edgelist_affiliative.csv",
    row.names = FALSE
)
write.csv(
    grooming_groomed_edgelist, "./data/temp/edgelist_grooming_groomed.csv",
    row.names = FALSE
)
write.csv(
    total_sample_size, "./data/output/total_sample_size_proximity_behaviour.csv",
    row.names = FALSE
)

# Kin relationship from behavioural data ----
beh_kin <- beh_data_long %>%
    filter(!is.na(Partner)) %>%
    select(Group, ID.code, Partner, Kin_Code) %>%
    distinct() %>%
    rename(
        ID1 = ID.code,
        ID2 = Partner,
        kinship = Kin_Code
    ) %>%
    mutate(
        kinship = case_when(
            kinship == 1 ~ 3,
            kinship == 3 ~ 1,
            TRUE ~ kinship
        )
    ) # Correct kincode to have mother-child as highest value

beh_kin_sub <- beh_kin %>%
    filter(ID1 != ID2) %>% # Remove self-edges if any
    mutate(
        smaller_ID = pmin(ID1, ID2),
        larger_ID = pmax(ID1, ID2)
    ) %>%
    group_by(Group, smaller_ID, larger_ID) %>%
    summarise(
        kinship = mean(kinship),
        .groups = "drop"
    ) %>%
    # Rename back to ID1 and ID2
    rename(
        ID1 = smaller_ID,
        ID2 = larger_ID
    )

## Save edgelist ----
write.csv(
    beh_kin_sub, "./data/temp/edgelist_kinship_behaviour.csv",
    row.names = FALSE
)