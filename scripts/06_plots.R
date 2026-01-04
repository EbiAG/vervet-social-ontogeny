library(tidyverse)
library(ggh4x)
library(ggtext)
library(cowplot)
library(multcompView)
source("./functions/functions_analysis.R")
source("./functions/functions_plots.R")

# Colour code ----
col_season <- c("#FF9800", "#F48FB1", "#CE93D8") # Summer, Winter_1, Winter_2
col_age <- c("#4FC3F7", "#3F51B5", "#7B1FA2") # <1yo, 1yo, 2yo
col_mothR <- c("#33691E", "#AED581") # High, Low
col_sex <- c("#E65100", "#827717") # Female, Male
col_group <- c("#009688", "#80CBC4") # AK, KB

# Plot 1: Maternal interaction proportion ----
## Maternal vs other ----
### Load data ----
all_prop <- read.csv(
    "./data/output/maternal_interactions/proportion_interactions_per_individual.csv"
) %>%
    mutate(
        Behaviour = factor(
            Behaviour,
            levels = c("Proximity", "Social", "Grooming", "Groomed")
        ),
        Int_type = factor(
            Int_type,
            levels = c("maternal", "others")
        ),
        AgeR = factor(
            AgeR,
            levels = c("<1yo", "1yo", "2yo")
        )
    )

prop_mm <- read.csv(
    "./data/output/maternal_interactions/proportion_interactions_per_individual_marginal_means.csv"
) %>%
    rename(Int_type = maternal_int) %>%
    mutate(
        Behaviour = factor(
            Behaviour,
            levels = c("Proximity", "Social", "Grooming", "Groomed")
        ),
        Int_type = factor(
            Int_type,
            levels = c("maternal", "others")
        ),
        AgeR = factor(
            AgeR,
            levels = c("<1yo", "1yo", "2yo")
        )
    )

prop_contr <- read.csv(
    "./data/output/maternal_interactions/proportion_interactions_per_individual_contrasts.csv"
) %>%
    filter(!is.na(AgeR)) %>%
    select(
        Behaviour, Predictor,
        AgeR, p
    ) %>%
    mutate(
        sig = case_when(
            p < 0.001 ~ "***",
            p < 0.01 ~ "**",
            p < 0.05 ~ "*",
            TRUE ~ "ns"
        ),
        Behaviour = factor(
            Behaviour,
            levels = c("Proximity", "Social", "Grooming", "Groomed")
        ),
        AgeR = factor(
            AgeR,
            levels = c("<1yo", "1yo", "2yo")
        )
    )

### Plot ----
prop_int_plot <- ggplot() +
    geom_point(
        data = all_prop %>% filter(Behaviour %in% c("Proximity", "Social")),
        aes(
            x = AgeR, y = prop_scans,
            colour = Int_type, group = interaction(Int_type, AgeR)
        ),
        size = 2, alpha = 0.2,
        position = position_jitterdodge(dodge.width = 0.75, jitter.width = 0.5)
    ) +
    geom_point(
        data = prop_mm %>% filter(Behaviour %in% c("Proximity", "Social")),
        aes(
            x = AgeR, y = Proportion,
            colour = Int_type, group = interaction(Int_type, AgeR)
        ),
        size = 5, alpha = 1,
        position = position_dodge(width = 0.75)
    ) +
    geom_errorbar(
        data = prop_mm %>% filter(Behaviour %in% c("Proximity", "Social")),
        aes(
            x = AgeR, ymin = CI_low, ymax = CI_high,
            colour = Int_type, group = interaction(Int_type, AgeR)
        ),
        width = 0, linewidth = 1, lineend = "round",
        position = position_dodge(width = 0.75)
    ) +
    geom_text(
        data = prop_contr %>% filter(Behaviour %in% c("Proximity", "Social")),
        aes(
            x = AgeR, y = 0.95, label = sig
        ),
        size = 6,
        colour = "black",
        show.legend = FALSE
    ) +
    scale_y_continuous(
        name = "Proportion of\nFocal scans",
        limits = c(0, 1),
        breaks = seq(0, 1, 0.5),
        expand = expansion(mult = c(0.05, 0.05))
    ) +
    scale_colour_manual(
        name = "Interaction Partner",
        values = c("maternal" = "#F06292", "others" = "#78909C"),
        labels = c("maternal" = "Mother", "others" = "Others"),
    ) +
    scale_x_discrete(
        labels = c(
            "<1yo" = "<span style='color:#4FC3F7;'>**<1yo**</span>",
            "1yo" = "<span style='color:#3F51B5;'>**1yo**</span>",
            "2yo" = "<span style='color:#7B1FA2;'>**2yo**</span>"
        )
    ) +
    facet_wrap(
        Behaviour ~ .,
        nrow = 3, ncol = 2,
        strip.position = "top",
        labeller = labeller(
            Behaviour = c(
                "Proximity" = "Proximity",
                "Social" = "Social interaction",
                "Grooming" = "Grooming",
                "Groomed" = "Groomed"
            )
        )
    ) +
    theme_bw() +
    theme(
        axis.text = element_text(size = 20, colour = "black"),
        axis.title = element_text(size = 24, colour = "black"),
        strip.text = element_text(size = 20, colour = "black"),
        axis.text.x = element_markdown(size = 24),
        axis.title.x = element_blank(),
        strip.placement = "outside",
        strip.background = element_blank(),
        legend.position = "bottom",
        legend.text = element_text(size = 20),
        legend.title = element_text(size = 20),
        # legend.position.inside = c(0.8, 0.2),
        # legend.justification = c(1, 1),
        panel.grid = element_blank()
    )
prop_int_plot

## High vs Low rank ----
### Load data ----
moth_prop <- read.csv(
    "./data/output/maternal_interactions/proportion_interactions_per_individual.csv"
) %>%
    filter(Int_type == "maternal") %>%
    mutate(
        Behaviour = factor(
            Behaviour,
            levels = c("Proximity", "Social", "Grooming", "Groomed")
        ),
        AgeR = factor(
            AgeR,
            levels = c("<1yo", "1yo", "2yo")
        ),
        MothR = factor(
            MothR,
            levels = c("High", "Low")
        )
    )

moth_prop_mm <- read.csv(
    "./data/output/maternal_interactions/proportion_maternal_interactions_per_rank_marginal_means.csv"
) %>%
    mutate(
        Behaviour = factor(
            Behaviour,
            levels = c("Proximity", "Social", "Grooming", "Groomed")
        ),
        AgeR = factor(
            AgeR,
            levels = c("<1yo", "1yo", "2yo")
        ),
        MothR = factor(
            MothR,
            levels = c("High", "Low")
        )
    )

moth_prop_contr <- read.csv(
    "./data/output/maternal_interactions/proportion_maternal_interactions_per_rank_contrasts.csv"
) %>%
    select(
        Behaviour, Predictor, p
    ) %>%
    mutate(
        sig = case_when(
            p < 0.001 ~ "***",
            p < 0.01 ~ "**",
            p < 0.05 ~ "*",
            TRUE ~ "ns"
        ),
        Behaviour = factor(
            Behaviour,
            levels = c("Proximity", "Social", "Grooming", "Groomed")
        )
    )

### Plot ----
moth_rank_plot <- ggplot() +
    geom_point(
        data = moth_prop %>% filter(Behaviour %in% c("Proximity", "Social")),
        aes(
            x = AgeR, y = prop_scans,
            colour = MothR, group = interaction(MothR, AgeR)
        ),
        size = 2, alpha = 0.2,
        position = position_jitterdodge(dodge.width = 0.75, jitter.width = 0.5)
    ) +
    geom_point(
        data = moth_prop_mm %>% filter(Behaviour %in% c("Proximity", "Social")),
        aes(
            x = AgeR, y = Proportion,
            colour = MothR, group = interaction(MothR, AgeR)
        ),
        size = 5, alpha = 1,
        position = position_dodge(width = 0.75)
    ) +
    geom_errorbar(
        data = moth_prop_mm %>% filter(Behaviour %in% c("Proximity", "Social")),
        aes(
            x = AgeR, ymin = CI_low, ymax = CI_high,
            colour = MothR, group = interaction(MothR, AgeR)
        ),
        width = 0, linewidth = 1, lineend = "round",
        position = position_dodge(width = 0.75)
    ) +
    geom_text(
        data = moth_prop_contr %>% filter(Behaviour %in% c("Proximity", "Social")),
        aes(
            x = 2, y = 0.95, label = sig
        ),
        size = 6,
        colour = "black",
        show.legend = FALSE
    ) +
    scale_y_continuous(
        name = "Proportion of\nFocal scans",
        limits = c(0, 1),
        breaks = seq(0, 1, by = 0.5),
    ) +
    scale_colour_manual(
        name = "Maternal Rank",
        values = c("High" = "#33691E", "Low" = "#AED581")
    ) +
    scale_x_discrete(
        labels = c(
            "<1yo" = "<span style='color:#4FC3F7;'>**<1yo**</span>",
            "1yo" = "<span style='color:#3F51B5;'>**1yo**</span>",
            "2yo" = "<span style='color:#7B1FA2;'>**2yo**</span>"
        )
    ) +
    facet_wrap(
        Behaviour ~ .,
        nrow = 3, ncol = 2,
        strip.position = "top",
        labeller = labeller(
            Behaviour = c(
                "Proximity" = "Proximity",
                "Social" = "Social interaction",
                "Grooming" = "Grooming",
                "Groomed" = "Groomed"
            )
        )
    ) +
    theme_bw() +
    theme(
        axis.text = element_text(size = 20, colour = "black"),
        axis.title = element_text(size = 24, colour = "black"),
        strip.text = element_text(size = 20, colour = "black"),
        axis.text.x = element_markdown(size = 24),
        axis.title.x = element_blank(),
        strip.placement = "outside",
        strip.background = element_blank(),
        legend.position = "bottom",
        legend.text = element_text(size = 20),
        legend.title = element_text(size = 20),
        # legend.position.inside = c(0.8, 0.2),
        # legend.justification = c(1, 1),
        panel.grid = element_blank()
    )
moth_rank_plot

## Combine plots ----
mat_int_plot <- plot_grid(
    prop_int_plot,
    moth_rank_plot,
    ncol = 1, rel_heights = c(1, 1),
    labels = c("A", "B"),
    # label_x = c(0, 0.02),
    label_size = 20
) + theme(plot.background = element_rect(fill = "white", colour = "white"))
mat_int_plot

ggsave(
    "./plots/publication/05_maternal_interactions_proportions.png",
    plot = mat_int_plot,
    width = 8, height = 8, dpi = 300
)

# Plot 2a: Proximity multiplex focal properties ----
## Load data ----
### Proximity ----
focal_metrics_prox <- read.csv(
    "./data/output/focal_multiplex_metrics/focal_proximity_multiplex_metrics.csv"
) %>%
    mutate(Sex = ifelse(Sex == "Female", "F", "M")) %>%
    select(-contains("_mod"), -katz, -pagerank) %>%
    pivot_longer(
        cols = c(degree, strength, eigenvector),
        names_to = "property",
        values_to = "value"
    ) %>%
    pivot_longer(
        cols = c(AgeR, Sex, MothR, Group),
        names_to = "Predictor",
        values_to = "Level"
    ) %>%
    mutate(
        property = str_to_title(property),
        property = paste0("Multi", property),
        property = factor(property, levels = c(
            "MultiDegree", "MultiStrength",
            "MultiEigenvector"
        )),
        Predictor = factor(Predictor, levels = c(
            "AgeR", "Sex", "MothR", "Group"
        )),
        Level = factor(Level, levels = c(
            "<1yo", "1yo", "2yo", "High", "Low", "F", "M", "AK", "KB"
        ))
    ) %>%
    filter(proximity == "1m")

### Contrasts ----
focal_metrics_contrasts <- bind_rows(
    read.csv(
        "./data/output/focal_multiplex_metrics/focal_proximity_multiplex_metrics_contrasts.csv"
    ) %>%
        mutate(network = "Proximity"),
    read.csv(
        "./data/output/focal_multiplex_metrics/focal_social_multiplex_contrasts.csv"
    ) %>%
        mutate(network = "Social") %>%
        select(!Behaviour)
) %>%
    mutate(
        property = factor(property, levels = c(
            "MultiDegree", "MultiStrength",
            "MultiEigenvector"
        )),
        Predictor = factor(Predictor, levels = c(
            "AgeR", "Sex", "MothR", "Group"
        )),
        Level1 = case_when(
            Level1 == "Female" ~ "F",
            Level1 == "Male" ~ "M",
            .default = Level1
        ),
        Level2 = case_when(
            Level2 == "Female" ~ "F",
            Level2 == "Male" ~ "M",
            .default = Level2
        )
    )

focal_sig_letters <- focal_metrics_contrasts %>%
    group_by(network, property, Predictor) %>%
    group_modify(~ {
        # For each group, extract unique levels (all Level1 and Level2)
        levels <- sort(unique(c(.x$Level1, .x$Level2)))
        # Create an empty matrix
        p_matrix <- matrix(NA, nrow = length(levels), ncol = length(levels))
        rownames(p_matrix) <- colnames(p_matrix) <- levels
        diag(p_matrix) <- 1.0 # Diagonal (self-comparison) has p=1
        # Fill in p-values for each comparison
        for (i in 1:nrow(.x)) {
            lvl1 <- .x$Level1[i]
            lvl2 <- .x$Level2[i]
            p_val <- .x$p[i]
            p_matrix[lvl1, lvl2] <- p_matrix[lvl2, lvl1] <- p_val
        }
        # Use multcompLetters to generate letter display
        # (setting threshold at 0.05 for significance)
        letter_obj <- multcompLetters(p_matrix, threshold = 0.05)
        # Convert to data frame
        tibble(
            Level = names(letter_obj$Letters),
            sig_diff_letter = unname(letter_obj$Letters),
            sig = ifelse(
                length(unique(letter_obj$Letters)) > 1, "sig", "not_sig"
            )
        )
    }) %>%
    ungroup() %>%
    mutate(
        property = factor(property, levels = c(
            "MultiDegree", "MultiStrength",
            "MultiEigenvector"
        )),
        Predictor = factor(Predictor, levels = c(
            "AgeR", "Sex", "MothR", "Group"
        )),
        Level = factor(Level, levels = c(
            "<1yo", "1yo", "2yo", "High", "Low", "F", "M", "AK", "KB"
        ))
    ) %>%
    mutate(
        sig_colour = ifelse(sig == "sig", "#F44336", "#000000"),
        sig_face = ifelse(sig == "sig", 2, 1),
        sig_size = ifelse(sig == "sig", 6, 4)
    )

## Plot ----
### Plot function ----
plot_marginal_effects <- function(
    focal_metrics_df, focal_metrics_mm, sig_letters_df
) {
    focal_prop_plot <- ggplot() +
        geom_point(
            data = focal_metrics_df,
            aes(x = Level, y = value, colour = Level),
            size = 3, alpha = 0.75,
            position = position_jitter(width = 0.2)
        ) +
        geom_boxplot(
            data = focal_metrics_df,
            aes(x = Level, y = value, colour = Level),
            alpha = 0.75, outlier.shape = NA, fill = NA,
            width = 0.5
        ) +
        geom_text(
            data = sig_letters_df,
            aes(
                x = Level, y = I(0.1),
                label = sig_diff_letter,
                colour = I(sig_colour),
                size = I(sig_size),
                fontface = I(sig_face)
            ),
        ) +
        scale_colour_manual(
            values = c(col_age, col_mothR, col_sex, col_group),
        ) +
        facet_grid(
            property ~ Predictor,
            scales = "free",
            switch = "y",
            space = "free_x",
            # Assign different names to the labels
            labeller = labeller(
                property = c(
                    "MultiDegree" = "Multiplex\nDegree",
                    "MultiStrength" = "Multiplex\nStrength",
                    "MultiEigenvector" = "Multiplex\nEigenvector"
                ),
                Predictor = c(
                    "AgeR" = "Age Class",
                    "MothR" = "Maternal\nRank",
                    "Sex" = "Sex",
                    "Group" = "Group"
            ))
        ) +
        scale_x_discrete(
            labels = c(
                "<1yo" = "<span style='color:#4FC3F7;'>**<1yo**</span>",
                "1yo" = "<span style='color:#3F51B5;'>**1yo**</span>",
                "2yo" = "<span style='color:#7B1FA2;'>**2yo**</span>",
                "High" = "<span style='color:#33691E;'>**High**</span>",
                "Low" = "<span style='color:#AED581;'>**Low**</span>",
                "F" = "<span style='color:#E65100;'>**F**</span>",
                "M" = "<span style='color:#827717;'>**M**</span>",
                "AK" = "<span style='color:#009688;'>**AK**</span>",
                "KB" = "<span style='color:#80CBC4;'>**KB**</span>"
            )
        ) +
        theme_bw() +
        theme(
            axis.text = element_text(size = 18, colour = "black"),
            axis.title = element_blank(),
            axis.text.x = element_markdown(size = 18),
            strip.text = element_text(size = 18, colour = "black"),
            strip.placement = "outside",
            strip.background = element_blank(),
            legend.position = "none",
            panel.grid = element_blank()
        )
    return(focal_prop_plot)
}

## Plot for proximity interactions ----
focal_metrics_prox1m_plot <- plot_marginal_effects(
    focal_metrics_df = focal_metrics_prox,
    sig_letters_df = focal_sig_letters %>%
        filter(network == "Proximity")
) +
    facetted_pos_scales(
        y = list(
            property == "MultiDegree" ~ scale_y_continuous(
                limits = c(0, 40),
                breaks = c(0, 20, 40)
            ),
            property == "MultiStrength" ~ scale_y_continuous(
                limits = c(0, 2.5),
                breaks = c(0, 1, 2)
            ),
            property == "MultiEigenvector" ~ scale_y_continuous(
                limits = c(-0.2, 1),
                breaks = c(0, 0.5, 1)
            )
        )
    )
focal_metrics_prox1m_plot

# Plot 2b: Social multiplex focal properties ----
## Load data ----
### Social ----
focal_metrics_social <- read.csv(
    "./data/output/focal_multiplex_metrics/focal_social_multiplex_metrics.csv"
) %>%
    mutate(Sex = ifelse(Sex == "Female", "F", "M")) %>%
    filter(Behaviour == "Social") %>%
    select(-contains("_mod"), -katz, -pagerank) %>%
    pivot_longer(
        cols = c(degree, strength, eigenvector),
        names_to = "property",
        values_to = "value"
    ) %>%
    pivot_longer(
        cols = c(AgeR, Sex, MothR, Group),
        names_to = "Predictor",
        values_to = "Level"
    ) %>%
    mutate(
        property = str_to_title(property),
        property = paste0("Multi", property),
        property = factor(property, levels = c(
            "MultiDegree", "MultiStrength",
            "MultiEigenvector"
        )),
        Predictor = factor(Predictor, levels = c(
            "AgeR",  "Sex", "MothR", "Group"
        )),
        Level = factor(Level, levels = c(
            "<1yo", "1yo", "2yo", "High", "Low", "F", "M", "AK", "KB"
        ))
    )

## Plot ----
focal_metrics_social_plot <- plot_marginal_effects(
    focal_metrics_df = focal_metrics_social,
    sig_letters_df = focal_sig_letters %>%
        filter(network == "Social")
) +
    facetted_pos_scales(
        y = list(
            property == "MultiDegree" ~ scale_y_continuous(
                limits = c(0, 40),
                breaks = c(0, 20, 40)
            ),
            property == "MultiStrength" ~ scale_y_continuous(
                limits = c(0, 0.8),
                breaks = c(0, 0.4, 0.8)
            ),
            property == "MultiEigenvector" ~ scale_y_continuous(
                limits = c(-0.2, 1),
                breaks = c(0, 0.5, 1)
            )
        )
    ) +
    # Add left margin space using plot.margin
    theme(
        plot.margin = margin(t = 5, r = 20, b = 5, l = 5, unit = "pt")
    )
focal_metrics_social_plot

### Combine plot ----
focal_metrics_plot <- plot_grid(
    focal_metrics_prox1m_plot +
        labs(title = "Proximity") +
        theme(
            plot.title = element_text(
                size = 24, hjust = 0.5,
                margin = margin(b = 30)
            )
        ),
    focal_metrics_social_plot +
        labs(title = "Social Interaction") +
        theme(
            plot.title = element_text(
                size = 24, hjust = 0.5,
                margin = margin(b = 30)
            ),
            strip.text.y = element_text(colour = "white")
        ),
    ncol = 2, rel_widths = c(1, 1),
    labels = c("A", "B"),
    label_x = c(0, 0.05),
    label_size = 20
) + theme(plot.background = element_rect(fill = "white", colour = "white"))
focal_metrics_plot
ggsave(
    "./plots/publication/02_focal_metrics_plot.png",
    plot = focal_metrics_plot,
    width = 16, height = 8, dpi = 300
)

# Plot 3a: Kinship, proximity, social networks ----
## Load data ----
# Get focal ID list
node_attr <- read.csv("./data/temp/node_attributes.csv") %>%
    mutate(
        AgeR = factor(AgeR, levels = c(
            "<1yo", "1yo", "2yo", "3yo", "4yo", ">4yo"
        )),
        Sex = factor(Sex, levels = c("Female", "Male")),
        Type = factor(Type, levels = c("Focal", "Non-focal"))
    ) %>%
    select(Group, ID, Sex, AgeR, MothR, Type) %>%
    distinct()

focal_ind <- node_attr %>%
    filter(Type == "Focal") %>%
    distinct()

# Separate into season and age data frames
soc_prox_df <- bind_rows(
    read.csv(
        "./data/temp/edgelist_kinship.csv"
    ) %>%
        mutate(
            weight = (kinship - min(kinship)) / (max(kinship) - min(kinship))
        ) %>%
        mutate(network = "Kinship") %>%
        filter(Group == "AK" & weight != 0),
    read.csv(
        "./data/temp/edgelist_proximity_1m.csv"
    ) %>%
        rename("weight" = "prop_sum") %>% 
        mutate(network = "Proximity") %>%
        filter(Group == "AK" & Season == "Summer"),
    read.csv(
        "./data/temp/edgelist_social.csv"
    ) %>%
        rename("weight" = "prop_sum") %>% 
        mutate(network = "Social") %>%
        filter(Group == "AK" & Season == "Summer"),
) %>%
    select(network, ID1, ID2, weight) %>%
    mutate(
        layer = case_when(
            network == "Kinship" ~ 1,
            network == "Proximity" ~ 2,
            network == "Social" ~ 3
        )
    )

## Plot ----
### Representative multiplexes ----
soc_prox_plot <- plot_triangular_network(
    edgelist_df = soc_prox_df,
    id_cols = c("ID1", "ID2"),
    weight_col = "weight",
    layer_col = "layer",
    node_attr_df = node_attr %>% filter(Group == "AK"),
    layer_colors = c("#9E9E9E", "#9E9E9E", "#9E9E9E", "#9E9E9E"),
    node_color_col = NULL,
    node_shape_col = "Sex",
    node_fill_col = "AgeR",
    node_size_col = "Type",
    inter_layer_alpha = 0.2,
    intra_layer_alpha = 1,
    intra_layer_weighted = TRUE,
    intra_layer_edges_coloured = FALSE
) +
    scale_shape_manual(values = c(21, 22)) +
    scale_fill_manual(values = c(
        "#4FC3F7", "#3F51B5", "#7B1FA2",
        "#FFB300", "#E91E63"
    )) + # <1yo, 1yo, 2yo, 3yo, >4yo
    scale_size_manual(values = c(5, 3)) +
    scale_y_continuous(
        expand = c(0.1, 0)
    )
soc_prox_plot
soc_prox_plot_legend <- plot_grid(
    soc_prox_plot,
    multiplex_legend,
    ncol = 1,
    rel_heights = c(1, 0.1)
)
ggsave(
    "./plots/publication/03_kin_prox_soc_network.svg",
    plot = soc_prox_plot_legend,
    width = 12, height = 12, dpi = 300
)

# Plot 3b: Overlap between kinship, proximity, social ----
## Load Data ----
### Edge overlap ----
kin_prox_soc_eo <- read.csv(
    "./data/output/kin_proximity_social_multiplex/kin_prox_social_edge_overlap.csv"
) %>%
    select(
        layers, Group, season, age, overlap
    ) %>%
    mutate(
        eo_type = case_when(
            layers == "K-P" ~ "Kinship - Proximity",
            layers == "K-S" ~ "Kinship - Social",
            layers == "P-S" ~ "Proximity - Social"
        ),
        eo_type = factor(eo_type, levels = c(
            "Proximity - Social", "Kinship - Proximity", "Kinship - Social"
        ))
    )

### Contrasts ----
kin_prox_soc_contrasts <- read.csv(
    "./data/output/kin_proximity_social_multiplex/kin_prox_social_edge_overlap_contrasts.csv"
) %>%
    mutate(
        eo_type = case_when(
            layers == "K-P" ~ "Kinship - Proximity",
            layers == "K-S" ~ "Kinship - Social",
            layers == "P-S" ~ "Proximity - Social"
        ),
        eo_type = factor(eo_type, levels = c(
            "Proximity - Social", "Kinship - Proximity", "Kinship - Social"
        ))
    )

kin_prox_soc_sig_letters <- kin_prox_soc_contrasts %>%
    group_by(eo_type) %>%
    group_modify(~ {
        # For each group, extract unique levels (all Level1 and Level2)
        levels <- sort(unique(c(.x$Level1, .x$Level2)))
        # Create an empty matrix
        p_matrix <- matrix(NA, nrow = length(levels), ncol = length(levels))
        rownames(p_matrix) <- colnames(p_matrix) <- levels
        diag(p_matrix) <- 1.0 # Diagonal (self-comparison) has p=1
        # Fill in p-values for each comparison
        for (i in 1:nrow(.x)) {
            lvl1 <- .x$Level1[i]
            lvl2 <- .x$Level2[i]
            p_val <- .x$p[i]
            p_matrix[lvl1, lvl2] <- p_matrix[lvl2, lvl1] <- p_val
        }
        # Use multcompLetters to generate letter display
        # (setting threshold at 0.05 for significance)
        letter_obj <- multcompLetters(p_matrix, threshold = 0.05)
        # Convert to data frame
        tibble(
            Level = names(letter_obj$Letters),
            sig_diff_letter = unname(letter_obj$Letters),
            sig = ifelse(
                length(unique(letter_obj$Letters)) > 1, "sig", "not_sig"
            )
        )
    }) %>%
    ungroup() %>%
    mutate(
        sig_colour = ifelse(sig == "sig", "#F44336", "#000000"),
        sig_face = ifelse(sig == "sig", 2, 1),
        sig_size = ifelse(sig == "sig", 6, 4)
    )

## Plot ----
kin_prox_soc_eo_plot <- ggplot() +
    geom_point(
        data = kin_prox_soc_eo,
        aes(x = age, y = overlap, colour = age),
        size = 3, alpha = 0.75,
        position = position_jitter(width = 0.2)
    ) +
    geom_boxplot(
        data = kin_prox_soc_eo,
        aes(x = age, y = overlap, colour = age),
        alpha = 0.75, outlier.shape = NA, fill = NA,
    ) +
    geom_text(
        data = kin_prox_soc_sig_letters,
        aes(
            x = Level, y = I(0.05),
            label = sig_diff_letter,
            colour = I(sig_colour),
            size = I(sig_size),
            fontface = I(sig_face)
        )
    ) +
    facet_wrap2(
        ~eo_type,
        ncol = 3,
        axes = "all",
        strip.position = "left",
        labeller = labeller(
            eo_type = c(
                "Proximity - Social" = "Proximity - Social\noverlap",
                "Kinship - Proximity" = "Kinship - Proximity\noverlap",
                "Kinship - Social" = "Kinship - Social\noverlap"
            )
        )
    ) +
    scale_colour_manual(
        values = col_age,
    ) +
    scale_y_continuous(
        name = "Overlap between networks",
        limits = c(0, 0.5),
        breaks = c(0, 0.2, 0.4)
    ) +
    scale_x_discrete(
        name = "Age class",
        labels = c(
            "<1yo" = "<span style='color:#4FC3F7;'>**<1yo**</span>",
            "1yo" = "<span style='color:#3F51B5;'>**1yo**</span>",
            "2yo" = "<span style='color:#7B1FA2;'>**2yo**</span>"
        )
    ) +
    theme_bw() +
    theme(
        axis.text = element_text(size = 20, colour = "black"),
        # axis.title = element_text(size = 18, colour = "black"),
        axis.title = element_blank(),
        axis.text.x = element_markdown(size = 24),
        strip.text = element_text(size = 20, colour = "black"),
        strip.placement = "outside",
        strip.background = element_blank(),
        legend.position = "none",
        panel.grid = element_blank()
    )
kin_prox_soc_eo_plot
ggsave(
    "./plots/publication/03_kin_prox_soc_edge_overlap.svg",
    plot = kin_prox_soc_eo_plot,
    width = 12, height = 4, dpi = 300
)

# Plot 4: Grooming and kinship, proximity overlap ----
## Load data ----
### Network data ----
grooming_groomed_df <- bind_rows(
    # Grooming: keep original direction (ID1 grooms ID2)
    read.csv("./data/temp/edgelist_grooming.csv") %>%
        rename("weight" = "prop_sum") %>%
        mutate(network = "Grooming"),

    # Groomed: swap ID1 and ID2 (ID1 receives grooming from ID2)
    read.csv("./data/temp/edgelist_groomed.csv") %>%
        rename("weight" = "prop_sum") %>%
        # Swap the columns so ID1 is always the receiver
        rename(ID1_orig = ID1, ID2_orig = ID2) %>%
        mutate(
            ID1 = ID2_orig,
            ID2 = ID1_orig,
            network = "Groomed"
        ) %>%
        select(-ID1_orig, -ID2_orig) # Remove temporary columns
) %>%
    mutate(
        layer = case_when(
            network == "Grooming" ~ 1,
            network == "Groomed" ~ 2
        )
    ) %>%
    filter(Group == "AK" & Season == "Summer")

### Edge overlap ----
groom_eo <- read.csv(
    "./data/output/groom_multiplex/groom_kin_prox_edge_overlap.csv"
) %>%
    filter(layers != "K-P") %>%
    mutate(
        age = factor(age, levels = c("<1yo", "1yo", "2yo")),
        eo_type = case_when(
            layers == "K-Gr" ~ "Grooming - Kinship",
            layers == "K-Gd" ~ "Groomed - Kinship",
            layers == "P-Gr" ~ "Grooming - Proximity",
            layers == "P-Gd" ~ "Groomed - Proximity",
            layers == "Gr-Gd" ~ "Grooming - Groomed"
        ),
        eo_type = factor(eo_type, levels = c(
            "Grooming - Kinship", "Groomed - Kinship",
            "Grooming - Proximity", "Groomed - Proximity",
            "Grooming - Groomed"
        )),
    ) %>%
    select(eo_type, age, Group, overlap, layers, season)

groom_contrasts <- read.csv(
    "./data/output/groom_multiplex/groom_kin_prox_edge_overlap_contrasts.csv"
) %>%
    mutate(
        eo_type = case_when(
            layers == "K-Gr" ~ "Grooming - Kinship",
            layers == "K-Gd" ~ "Groomed - Kinship",
            layers == "P-Gr" ~ "Grooming - Proximity",
            layers == "P-Gd" ~ "Groomed - Proximity",
            layers == "Gr-Gd" ~ "Grooming - Groomed"
        ),
        eo_type = factor(eo_type, levels = c(
            "Grooming - Kinship", "Groomed - Kinship",
            "Grooming - Proximity", "Groomed - Proximity",
            "Grooming - Groomed"
        ))
    )

# Significant letters
groom_sig_letters <- groom_contrasts %>%
    group_by(eo_type) %>%
    group_modify(~ {
        # For each group, extract unique levels (all Level1 and Level2)
        levels <- sort(unique(c(.x$Level1, .x$Level2)))
        # Create an empty matrix
        p_matrix <- matrix(NA, nrow = length(levels), ncol = length(levels))
        rownames(p_matrix) <- colnames(p_matrix) <- levels
        diag(p_matrix) <- 1.0 # Diagonal (self-comparison) has p=1
        # Fill in p-values for each comparison
        for (i in 1:nrow(.x)) {
            lvl1 <- .x$Level1[i]
            lvl2 <- .x$Level2[i]
            p_val <- .x$p[i]
            p_matrix[lvl1, lvl2] <- p_matrix[lvl2, lvl1] <- p_val
        }
        # Use multcompLetters to generate letter display
        # (setting threshold at 0.05 for significance)
        letter_obj <- multcompLetters(p_matrix, threshold = 0.05)
        # Convert to data frame
        tibble(
            Level = names(letter_obj$Letters),
            sig_diff_letter = unname(letter_obj$Letters),
            sig = ifelse(
                length(unique(letter_obj$Letters)) > 1, "sig", "not_sig"
            )
        )
    }) %>%
    ungroup() %>%
    mutate(
        sig_colour = ifelse(sig == "sig", "#F44336", "#000000"),
        sig_face = ifelse(sig == "sig", 2, 1),
        sig_size = ifelse(sig == "sig", 6, 4)
    )

## Plot ----
### Representative multiplex ----
grooming_groomed_plot <- plot_multilayer_network(
    edgelist_df = grooming_groomed_df,
    id_cols = c("ID1", "ID2"),
    weight_col = "weight",
    layer_col = "layer",
    node_attr_df = node_attr %>% filter(Group == "AK"),
    layer_colors = c("#9E9E9E", "#9E9E9E"), # Grooming, Groomed
    node_color_col = NULL,
    node_shape_col = "Sex",
    node_fill_col = "AgeR",
    node_size_col = "Type",
    inter_layer_alpha = 0.2,
    intra_layer_alpha = 1,
    intra_layer_weighted = TRUE,
    intra_layer_edges_coloured = FALSE,
    directed = TRUE
) +
    scale_shape_manual(values = c(21, 22)) +
    scale_fill_manual(values = c(
        "#4FC3F7", "#3F51B5", "#7B1FA2",
        "#FFB300", "#E91E63"
    )) + # <1yo, 1yo, 2yo, 3yo, >4yo
    scale_size_manual(values = c(5, 3)) +
    scale_y_continuous(
        expand = c(0.1, 0)
    )
grooming_groomed_plot

### Edge overlap between grooming, groomed and kinship proximity ----
gg_kin_prox_plot <- ggplot() +
    geom_point(
        data = groom_eo %>% filter(eo_type != "Grooming - Groomed"),
        aes(x = age, y = overlap, colour = age),
        size = 3, alpha = 0.75,
        position = position_jitter(width = 0.2)
    ) +
    geom_boxplot(
        data = groom_eo %>% filter(eo_type != "Grooming - Groomed"),
        aes(x = age, y = overlap, colour = age),
        alpha = 0.75, outlier.shape = NA, fill = NA,
    ) +
    geom_text(
        data = groom_sig_letters %>% filter(eo_type != "Grooming - Groomed"),
        aes(
            x = Level, y = I(0.05),
            label = sig_diff_letter,
            colour = I(sig_colour),
            size = I(sig_size),
            fontface = I(sig_face)
        )
    ) +
    facet_wrap(
        ~eo_type,
        ncol = 2
    ) +
    scale_colour_manual(
        values = col_age,
    ) +
    scale_y_continuous(
        name = "Edge overlap between networks",
        limits = c(-0.05, 0.5),
        breaks = c(0, 0.2, 0.4)
    ) +
    scale_x_discrete(
        labels = c(
            "<1yo" = "<span style='color:#4FC3F7;'>**<1yo**</span>",
            "1yo" = "<span style='color:#3F51B5;'>**1yo**</span>",
            "2yo" = "<span style='color:#7B1FA2;'>**2yo**</span>"
        )
    ) +
    theme_bw() +
    theme(
        axis.text = element_text(size = 16, colour = "black"),
        axis.title = element_text(size = 16, colour = "black"),
        axis.title.x = element_blank(),
        axis.text.x = element_markdown(size = 18),
        strip.text = element_text(size = 16, colour = "black"),
        strip.placement = "outside",
        strip.background = element_blank(),
        legend.position = "none",
        panel.grid = element_blank()
    )
gg_kin_prox_plot

### Edge overlap bw grooming and groomed ----
gg_eo_plot <- ggplot() +
    geom_point(
        data = groom_eo %>% filter(eo_type == "Grooming - Groomed"),
        aes(x = age, y = overlap, colour = age),
        size = 3, alpha = 0.75,
        position = position_jitter(width = 0.2)
    ) +
    geom_boxplot(
        data = groom_eo %>% filter(eo_type == "Grooming - Groomed"),
        aes(x = age, y = overlap, colour = age),
        alpha = 0.75, outlier.shape = NA, fill = NA,
    ) +
    geom_text(
        data = groom_sig_letters %>% filter(eo_type == "Grooming - Groomed"),
        aes(
            x = Level, y = I(0.05),
            label = sig_diff_letter,
            colour = I(sig_colour),
            size = I(sig_size),
            fontface = I(sig_face)
        )
    ) +
    scale_colour_manual(
        values = col_age,
    ) +
    scale_y_continuous(
        name = "Edge overlap between\nGrooming - Groomed",
        limits = c(-0.05, 0.7),
        breaks = c(0, 0.3, 0.6)
    ) +
    scale_x_discrete(
        labels = c(
            "<1yo" = "<span style='color:#4FC3F7;'>**<1yo**</span>",
            "1yo" = "<span style='color:#3F51B5;'>**1yo**</span>",
            "2yo" = "<span style='color:#7B1FA2;'>**2yo**</span>"
        )
    ) +
    theme_bw() +
    theme(
        axis.text = element_text(size = 16, colour = "black"),
        axis.title = element_text(size = 16, colour = "black"),
        axis.title.x = element_blank(),
        axis.text.x = element_markdown(size = 18),
        strip.text = element_text(size = 16, colour = "black"),
        strip.placement = "outside",
        strip.background = element_blank(),
        legend.position = "none",
        panel.grid = element_blank()
    )
gg_eo_plot

### Combine plots ----
groom_combined_b <- plot_grid(
    grooming_groomed_plot,
    gg_eo_plot,
    ncol = 2, rel_widths = c(1, 1),
    labels = c("B", "C"),
    label_size = 20
) +
    theme(plot.background = element_rect(fill = "white", colour = "white")) +
    annotate(
        "text",
        x = I(0.115), y = I(0.95), label = "Grooming network",
        size = 5, color = "black",
        hjust = 0.5, vjust = 1
    ) +
    annotate(
        "text",
        x = I(0.39), y = I(0.78), label = "Groomed network",
        size = 5, color = "black",
        hjust = 0.5, vjust = 1
    )
groom_combined_b

groom_combined_plot <- plot_grid(
    gg_kin_prox_plot,
    NULL,
    groom_combined_b,
    nrow = 3, rel_heights = c(1.5, 0.05, 1),
    labels = c("A", "", ""),
    label_size = 20
) + theme(plot.background = element_rect(fill = "white", colour = "white"))
groom_combined_plot
ggsave(
    "./plots/publication/04_grooming_groomed_edge_overlap.png",
    plot = groom_combined_plot,
    width = 10, height = 10, dpi = 300
)

# Plot S1: Maternal interaction - grooming ----
## Maternal vs other ----
prop_int_grooming_plot <- ggplot() +
    geom_point(
        data = all_prop %>% filter(Behaviour %in% c("Grooming", "Groomed")),
        aes(
            x = AgeR, y = prop_scans,
            colour = Int_type, group = interaction(Int_type, AgeR)
        ),
        size = 2, alpha = 0.2,
        position = position_jitterdodge(dodge.width = 0.75, jitter.width = 0.5)
    ) +
    geom_point(
        data = prop_mm %>% filter(Behaviour %in% c("Grooming", "Groomed")),
        aes(
            x = AgeR, y = Proportion,
            colour = Int_type, group = interaction(Int_type, AgeR)
        ),
        size = 5, alpha = 1,
        position = position_dodge(width = 0.75)
    ) +
    geom_errorbar(
        data = prop_mm %>% filter(Behaviour %in% c("Grooming", "Groomed")),
        aes(
            x = AgeR, ymin = CI_low, ymax = CI_high,
            colour = Int_type, group = interaction(Int_type, AgeR)
        ),
        width = 0, linewidth = 1, lineend = "round",
        position = position_dodge(width = 0.75)
    ) +
    geom_text(
        data = prop_contr %>% filter(Behaviour %in% c("Grooming", "Groomed")),
        aes(
            x = AgeR, y = 0.95, label = sig
        ),
        size = 6,
        colour = "black",
        show.legend = FALSE
    ) +
    scale_y_continuous(
        name = "Proportion of\nFocal scans",
        limits = c(0, 1),
        breaks = seq(0, 1, 0.5),
        expand = expansion(mult = c(0.05, 0.05))
    ) +
    scale_colour_manual(
        name = "Interaction Partner",
        values = c("maternal" = "#F06292", "others" = "#78909C"),
        labels = c("maternal" = "Mother", "others" = "Others"),
    ) +
    scale_x_discrete(
        labels = c(
            "<1yo" = "<span style='color:#4FC3F7;'>**<1yo**</span>",
            "1yo" = "<span style='color:#3F51B5;'>**1yo**</span>",
            "2yo" = "<span style='color:#7B1FA2;'>**2yo**</span>"
        )
    ) +
    facet_wrap(
        Behaviour ~ .,
        nrow = 1, ncol = 2,
        strip.position = "top",
        labeller = labeller(
            Behaviour = c(
                "Proximity" = "Proximity",
                "Social" = "Social interaction",
                "Grooming" = "Grooming",
                "Groomed" = "Groomed"
            )
        )
    ) +
    theme_bw() +
    theme(
        axis.text = element_text(size = 20, colour = "black"),
        axis.title = element_text(size = 24, colour = "black"),
        strip.text = element_text(size = 20, colour = "black"),
        axis.text.x = element_markdown(size = 24),
        axis.title.x = element_blank(),
        strip.placement = "outside",
        strip.background = element_blank(),
        legend.position = "bottom",
        legend.text = element_text(size = 20),
        legend.title = element_text(size = 20),
        # legend.position.inside = c(0.8, 0.2),
        # legend.justification = c(1, 1),
        panel.grid = element_blank()
    )
prop_int_grooming_plot

## High vs Low rank ----
moth_rank_grooming_plot <- ggplot() +
    geom_point(
        data = moth_prop %>% filter(Behaviour %in% c("Grooming", "Groomed")),
        aes(
            x = AgeR, y = prop_scans,
            colour = MothR, group = interaction(MothR, AgeR)
        ),
        size = 2, alpha = 0.2,
        position = position_jitterdodge(dodge.width = 0.75, jitter.width = 0.5)
    ) +
    geom_point(
        data = moth_prop_mm %>% filter(Behaviour %in% c("Grooming", "Groomed")),
        aes(
            x = AgeR, y = Proportion,
            colour = MothR, group = interaction(MothR, AgeR)
        ),
        size = 5, alpha = 1,
        position = position_dodge(width = 0.75)
    ) +
    geom_errorbar(
        data = moth_prop_mm %>% filter(Behaviour %in% c("Grooming", "Groomed")),
        aes(
            x = AgeR, ymin = CI_low, ymax = CI_high,
            colour = MothR, group = interaction(MothR, AgeR)
        ),
        width = 0, linewidth = 1, lineend = "round",
        position = position_dodge(width = 0.75)
    ) +
    geom_text(
        data = moth_prop_contr %>% filter(Behaviour %in% c("Grooming", "Groomed")),
        aes(
            x = 2, y = 0.95, label = sig
        ),
        size = 6,
        colour = "black",
        show.legend = FALSE
    ) +
    scale_y_continuous(
        name = "Proportion of\nFocal scans",
        limits = c(0, 1),
        breaks = seq(0, 1, by = 0.5),
    ) +
    scale_colour_manual(
        name = "Maternal Rank",
        values = c("High" = "#33691E", "Low" = "#AED581")
    ) +
    scale_x_discrete(
        labels = c(
            "<1yo" = "<span style='color:#4FC3F7;'>**<1yo**</span>",
            "1yo" = "<span style='color:#3F51B5;'>**1yo**</span>",
            "2yo" = "<span style='color:#7B1FA2;'>**2yo**</span>"
        )
    ) +
    facet_wrap(
        Behaviour ~ .,
        nrow = 1, ncol = 2,
        strip.position = "top",
        labeller = labeller(
            Behaviour = c(
                "Proximity" = "Proximity",
                "Social" = "Social interaction",
                "Grooming" = "Grooming",
                "Groomed" = "Groomed"
            )
        )
    ) +
    theme_bw() +
    theme(
        axis.text = element_text(size = 20, colour = "black"),
        axis.title = element_text(size = 24, colour = "black"),
        strip.text = element_text(size = 20, colour = "black"),
        axis.text.x = element_markdown(size = 24),
        axis.title.x = element_blank(),
        strip.placement = "outside",
        strip.background = element_blank(),
        legend.position = "bottom",
        legend.text = element_text(size = 20),
        legend.title = element_text(size = 20),
        # legend.position.inside = c(0.8, 0.2),
        # legend.justification = c(1, 1),
        panel.grid = element_blank()
    )
moth_rank_grooming_plot

## Combine plots ----
mat_int_grooming_plot <- plot_grid(
    prop_int_grooming_plot,
    moth_rank_grooming_plot,
    ncol = 1, rel_heights = c(1, 1),
    labels = c("A", "B"),
    # label_x = c(0, 0.02),
    label_size = 20
) + theme(plot.background = element_rect(fill = "white", colour = "white"))
mat_int_grooming_plot

ggsave(
    "./plots/publication/S1_maternal_interactions_proportions_grooming.png",
    plot = mat_int_grooming_plot,
    width = 8, height = 8, dpi = 300
)
