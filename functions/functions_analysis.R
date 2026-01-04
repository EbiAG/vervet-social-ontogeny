library(tidyverse)
library(muxViz)

# Function to create networks ----
## Function to create node ID sequence ----
create_node_seq <- function(extended_edge_df) {
    ee_nodes <- data.frame(
        IDs = c(extended_edge_df$ID1, extended_edge_df$ID2)
    ) %>% # Combine all IDs present in extended edge list
        mutate(newIDs = as.numeric(factor(IDs))) %>% # Create new IDs
        distinct() %>%
        arrange(IDs)
    return(ee_nodes)
}

## Function to replace node IDs with node ID sequence ----
replace_node_ids <- function(extended_edge_df, node_df) {
    extended_edge_df <- extended_edge_df %>%
        left_join(node_df, by = c("ID1" = "IDs")) %>% # Replace antID1 with new ID
        left_join(node_df, by = c("ID2" = "IDs")) %>% # Replace antID2 with new ID
        rename("node.from" = newIDs.x, "node.to" = newIDs.y) %>%
        dplyr::select(node.from, layer.from, node.to, layer.to, weight) %>%
        as.data.frame() # Convert to data frame from tibble for later use
    return(extended_edge_df)
}

## Function to create supra-adjacency matrix ----
# Requires dataframe with Group, layer, ID1, ID2, weight columns
create_sa_df <- function(data, n_layers, directed = FALSE) {
    # Check if data contains all required columns
    if (!all(c("Group", "ID1", "ID2", "layer", "weight") %in% colnames(data))) {
        stop("Data does not contain all required columns")
    }
    data %>%
        mutate(layer.to = layer) %>%
        rename(layer.from = layer) %>%
        dplyr::select(Group, ID1, layer.from, ID2, layer.to, weight) %>%
        group_by(Group) %>%
        nest() %>%
        mutate(
            node_df = map(data, create_node_seq),
            Nodes = map(node_df, nrow),
            extended_edge_df = map2(data, node_df, replace_node_ids),
            supradj = pmap(
                list(
                    mEdges = extended_edge_df, Nodes = Nodes,
                    Layers = n_layers, isDirected = directed
                ), BuildSupraAdjacencyMatrixFromExtendedEdgelist
            )
        )
}

# Function to create seasonal multiplex ----
create_seasonal_multiplex <- function(
    kin_data, behavioural_data, season_name,
    multiplex_type = "3layer") {
    # Filter behavioural data for specific season
    season_data <- behavioural_data %>%
        filter(Season == season_name)

    if (multiplex_type == "3layer") {
        # Kinship + Proximity + Social
        prox_data <- season_data %>% filter(net_type == "proximity")
        social_data <- season_data %>% filter(net_type == "social")

        combined_data <- bind_rows(
            kin_data %>% mutate(layer = 1, layer_name = "kinship"),
            prox_data %>% mutate(layer = 2, layer_name = "proximity"),
            social_data %>% mutate(layer = 3, layer_name = "social")
        )
    } else if (multiplex_type == "4layer") {
        # Kinship + Proximity + Grooming + Groomed
        prox_data <- season_data %>% filter(net_type == "proximity")
        grooming_data <- season_data %>% filter(net_type == "grooming")
        groomed_data <- season_data %>% filter(net_type == "groomed")

        combined_data <- bind_rows(
            kin_data %>% mutate(layer = 1, layer_name = "kinship"),
            prox_data %>% mutate(layer = 2, layer_name = "proximity"),
            grooming_data %>% mutate(layer = 3, layer_name = "grooming"),
            groomed_data %>% mutate(layer = 4, layer_name = "groomed")
        )
    }

    return(combined_data)
}

# Function to create 3-layer overlap df (Kinship-Proximity-Social) ----
create_3layer_edgeov_df <- function(edgeoverlap_mat) {
    overlap_df <- data.frame(
        layers = c("K-P", "K-S", "P-S"),
        overlap = c(
            edgeoverlap_mat[1, 2], # Kinship-Proximity
            edgeoverlap_mat[1, 3], # Kinship-Social
            edgeoverlap_mat[2, 3] # Proximity-Social
        )
    )
    return(overlap_df)
}

# Function to create 4-layer overlap df (Kinship-Proximity-Grooming-Groomed) ----
create_4layer_edgeov_df <- function(edgeoverlap_mat) {
    overlap_df <- data.frame(
        layers = c("K-P", "K-Gr", "K-Gd", "P-Gr", "P-Gd", "Gr-Gd"),
        overlap = c(
            edgeoverlap_mat[1, 2], # Kinship-Proximity
            edgeoverlap_mat[1, 3], # Kinship-Grooming
            edgeoverlap_mat[1, 4], # Kinship-Groomed
            edgeoverlap_mat[2, 3], # Proximity-Grooming
            edgeoverlap_mat[2, 4], # Proximity-Groomed
            edgeoverlap_mat[3, 4] # Grooming-Groomed
        )
    )
    return(overlap_df)
}

# Function to calculate multiplex edge overlap summary ----
calculate_multiplex_edgeov_summary <- function(
    data, n_layers, directed = FALSE, multiplex_type = "3layer") {
    data_sa <- create_sa_df(data, n_layers, directed)

    # Choose the appropriate overlap formatting function based on multiplex type
    overlap_function <- switch(multiplex_type,
        "3layer" = create_3layer_edgeov_df,
        "4layer" = create_4layer_edgeov_df,
        stop("Unsupported multiplex_type. Use '3layer' or '4layer'")
    )

    edge_ov <- data_sa %>%
        mutate(
            edgeoverlap_mat = pmap(
                list(SupraAdjacencyMatrix = supradj, Layers = n_layers, Nodes = Nodes),
                GetAverageGlobalOverlappingMatrix
            ),
            edgeoverlap_df = map(edgeoverlap_mat, overlap_function)
        ) %>%
        dplyr::select(Group, edgeoverlap_df) %>%
        unnest(cols = edgeoverlap_df)

    # Create summary based on layer types rather than seasons
    edgelist_summary <- data %>%
        group_by(Group, layer_name) %>% # Use layer_name instead of Season
        summarise(
            n_edges = n(),
            n_nodes = n_distinct(c(ID1, ID2)),
            .groups = "drop"
        )

    return(list(summary = edgelist_summary, overlap_df = edge_ov))
}

# Wrapper function to run seasonal multiplex overlap calculation ----
calculate_seasonal_multiplex_overlap <- function(
    kin_data, behavioural_data,
    seasons = c("Summer", "Winter_1", "Winter_2"),
    multiplex_type = "3layer", directed = FALSE) {
    # Create list to store results
    seasonal_overlaps <- list()

    for (season in seasons) {
        # Create seasonal multiplex
        season_multiplex <- create_seasonal_multiplex(
            kin_data, behavioural_data, season, multiplex_type
        )

        # Calculate overlaps
        # Calculate overlaps using the new function
        n_layers <- ifelse(multiplex_type == "3layer", 3, 4)
        overlap_result <- calculate_multiplex_edgeov_summary(
            season_multiplex,
            n_layers = n_layers,
            directed = directed,
            multiplex_type = multiplex_type
        )

        # Add season identifier
        overlap_result$overlap_df <- overlap_result$overlap_df %>%
            mutate(season = season)

        seasonal_overlaps[[season]] <- overlap_result$overlap_df
    }

    # Combine all seasons
    combined_overlaps <- bind_rows(seasonal_overlaps)

    return(combined_overlaps)
}

# Functions related to creating data subset lists ----
## Function to filter and create 3 datasets with different age classes ----
filter_age_dfs <- function(edgelist, focal_ind_df) {
    age1 <- edgelist %>%
        filter(
            ID1 %in% focal_ind_df$ID[focal_ind_df$AgeR == "<1yo"] |
                ID2 %in% focal_ind_df$ID[focal_ind_df$AgeR == "<1yo"]
        )
    age2 <- edgelist %>%
        filter(
            ID1 %in% focal_ind_df$ID[focal_ind_df$AgeR == "1yo"] |
                ID2 %in% focal_ind_df$ID[focal_ind_df$AgeR == "1yo"]
        )
    age3 <- edgelist %>%
        filter(
            ID1 %in% focal_ind_df$ID[focal_ind_df$AgeR == "2yo"] |
                ID2 %in% focal_ind_df$ID[focal_ind_df$AgeR == "2yo"]
        )
    return(list("age1" = age1, "age2" = age2, "age3" = age3))
}

## Function to filter season and wrap around age classes function ----
filter_season_age_dfs <- function(edgelist, focal_ind_df) {
    summer_df_list <- filter_age_dfs(
        edgelist %>% filter(Season == "Summer"), focal_ind_df
    )
    winter1_df_list <- filter_age_dfs(
        edgelist %>% filter(Season == "Winter_1"), focal_ind_df
    )
    winter2_df_list <- filter_age_dfs(
        edgelist %>% filter(Season == "Winter_2"), focal_ind_df
    )
    return(list(
        "summer_age1" = summer_df_list$age1,
        "summer_age2" = summer_df_list$age2,
        "summer_age3" = summer_df_list$age3,
        "winter1_age1" = winter1_df_list$age1,
        "winter1_age2" = winter1_df_list$age2,
        "winter1_age3" = winter1_df_list$age3,
        "winter2_age1" = winter2_df_list$age1,
        "winter2_age2" = winter2_df_list$age2,
        "winter2_age3" = winter2_df_list$age3
    ))
}

# Function to combine n dataframes into a multiplex ----
# The layer ID is in the order in which dataframes are given as input arguments
combine_n_dfs <- function(...) {
    # Create a list of all the dataframes passed in
    network_list <- list(...)

    # Process each network with its index as the layer number
    combined_data <- purrr::imap(network_list, ~ {
        .x %>%
            select(Group, ID1, ID2, weight) %>%
            mutate(layer = .y)
    })

    # Combine all processed networks
    bind_rows(combined_data)
}

# Function to calculate multiplex node properties ----
## Function to calculate nodep roperties ----
# Degree and Strength are summed across layers
# Eigenvector Centrality is the multilayer version of Eigencentrality and captures how important/influential the nodes surrounding a node are
# Katz centrality is linked to the weighted paths of all lengths from a node (so direct + indirect connections). Higher values represent nodes with greater ifnluence
# PageRank centrality is linked to transition probabilities between nodes. Higher values indicate that random starts on the network are more likely to pass through that node and hence the node is more important for  (e.g.) in information transfer
calculate_multilayer_metrics <- function(
    supradj, n_nodes, n_layers, node_ids, directed = FALSE) {
    # Calculate metrics
    metrics_df <- data.frame(
        ID = node_ids,
        degree = GetMultiDegree(supradj, n_layers, n_nodes, directed),
        strength = GetMultiStrength(supradj, n_layers, n_nodes, directed),
        eigenvector = GetMultiEigenvectorCentrality(supradj, n_layers, n_nodes),
        katz = GetMultiKatzCentrality(supradj, n_layers, n_nodes),
        pagerank = GetMultiPageRankCentrality(supradj, n_layers, n_nodes)
    )

    return(metrics_df)
}

## Function to take in an edgelist and calculate multiplex node metrics ----
# Wrapper over calculate_multilayer_metrics
# This function calculates multilayer metrics for a given edgelist.
# It first creates the supraadjacency matrix and then calculates the metrics
# for each node in the network.
calculate_metrics_from_edgelist <- function(
    edgelist, n_layers, directed = FALSE
) {
    edgelist_sa <- create_sa_df(edgelist, n_layers = n_layers, directed = FALSE)
    edgelist_metrics <- edgelist_sa %>%
        select(Group, node_df, supradj, Nodes) %>%
        mutate(
            metrics_df = pmap(
                list(
                    supradj = supradj,
                    n_nodes = Nodes,
                    n_layers = 3,
                    node_ids = map(node_df, ~ .x$IDs),
                    directed = FALSE
                ),
                calculate_multilayer_metrics
            )
        ) %>%
        select(Group, metrics_df) %>%
        unnest(metrics_df)
    return(edgelist_metrics)
}

# Functions to obtain model results ----
## Output marginal means over different predictors ----
output_marginal_means <- function(model) {
    bind_rows(
        map(c("AgeR", "Sex", "MothR", "Group"), ~ {
            mutate(estimate_means(model, by = .x), Predictor = .x)
        })
    ) %>%
        mutate(Level = coalesce(AgeR, Sex, MothR, Group))
}

## Output contrasts over different predictors ----
output_contrasts <- function(model) {
    bind_rows(
        map(c("AgeR", "Sex", "MothR", "Group"), ~ {
            mutate(estimate_contrasts(model, contrast = .x), Predictor = .x)
        })
    ) %>%
        select(Predictor, everything())
}


