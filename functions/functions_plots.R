library(tidyverse)
library(ggplot2)
library(igraph)
library(ggraph)
library(cowplot)

# Creeating good multilayer visualisations is not straightforward in R.
# Since there is no good package to do this, we will use a hack to create the visualisation from one supra graph combining multiple graphs

# Process an edgelist dataframe to feed into other functions
preprocess_multilayer_data <- function(
    edgelist_df, id_cols, weight_col, layer_col
) {
    # Extract column names
    id_col1 <- id_cols[1]
    id_col2 <- id_cols[2]

    # Get unique layer values
    layers <- unique(edgelist_df[[layer_col]])

    # Create layer-specific node IDs
    layer_df <- edgelist_df %>%
        mutate(
            layerID1 = paste0(!!sym(layer_col), "_", !!sym(id_col1)),
            layerID2 = paste0(!!sym(layer_col), "_", !!sym(id_col2))
        )

    # Create combined dataset for layout
    combined_df <- edgelist_df %>%
        select(!!sym(id_col1), !!sym(id_col2), !!sym(weight_col)) %>%
        # Sort from a combined list to create one unique pair incl ID1 and ID2
        mutate(
            sorted_IDs = pmap_chr(
                list(!!sym(id_col1), !!sym(id_col2)),
                function(x, y) paste(sort(c(x, y)), collapse = "-")
            )
        ) %>%
        group_by(sorted_IDs) %>%
        summarise(!!sym(weight_col) := sum(!!sym(weight_col))) %>%
        ungroup() %>%
        separate(sorted_IDs, into = c("ID1", "ID2"), sep = "-")

    return(list(
        layer_df = layer_df,
        combined_df = combined_df,
        layers = layers
    ))
}

# Create layout of individual layers by combining into one graph
create_multilayer_layout <- function(
    combined_df, layer_df, layer_positions = NULL, seed = 123
) {
    set.seed(seed)

    # Create base layout using all interactions
    g_combined <- graph_from_data_frame(combined_df, directed = FALSE)
    g_combined_layout <- create_layout(g_combined, layout = "backbone")

    # Get unique layers
    layers <- unique(layer_df$layer)
    num_layers <- length(layers)

    # Calculate layout dimensions
    min_x <- min(g_combined_layout$x)
    min_y <- min(g_combined_layout$y)
    max_x <- max(g_combined_layout$x)
    max_y <- max(g_combined_layout$y)
    x_range <- max_x - min_x
    y_range <- max_y - min_y

    # Generate default layer positions if not provided
    if (is.null(layer_positions)) {
        layer_positions <- data.frame(
            layer = layers,
            x_offset = seq(0, 1.5 * (num_layers - 1), 1.5) * x_range,
            y_offset = seq(0, -0.3 * (num_layers - 1), -0.3) * y_range
        )
    }

    # Create layer-specific layouts
    g_layer_layouts <- list()
    for (i in 1:num_layers) {
        layer <- layers[i]
        x_offset <- layer_positions$x_offset[i]
        y_offset <- layer_positions$y_offset[i]

        layer_layout <- g_combined_layout %>%
            mutate(
                name = paste0(layer, "_", name),
                x = x + x_offset,
                y = y + y_offset
            )

        g_layer_layouts[[i]] <- layer_layout
    }

    g_all_layers <- bind_rows(g_layer_layouts)

    # Calculate rectangle coordinates for each layer
    rect_coords <- layer_positions %>%
        mutate(
            xmin = min_x + x_offset - abs(0.15 * min_x),
            xmax = max_x + x_offset + abs(0.1 * max_x),
            ymin = min_y + y_offset - abs(0.1 * min_y),
            ymax = max_y + y_offset + abs(0.1 * max_y)
        )

    return(list(
        combined_layout = g_combined_layout,
        all_layers_layout = g_all_layers,
        rect_coords = rect_coords,
        layers = layers,
        g_combined = g_combined
    ))
}

# Create coordinates of edges in ggraph format to add to plot
create_edge_coordinates <- function(layout_data, layer_df) {
    # Extract layout data
    g_all_layers <- layout_data$all_layers_layout
    layers <- layout_data$layers
    g_combined <- layout_data$g_combined

    # Create intra-layer edges
    intra_layer_edges <- layer_df %>%
        select(layerID1, layerID2, weight, layer) %>%
        left_join(g_all_layers %>% select(x, y, name), by = c("layerID1" = "name")) %>%
        left_join(g_all_layers %>% select(x, y, name), by = c("layerID2" = "name"), suffix = c("", "end")) %>%
        select(x, y, xend, yend, weight, layer) %>%
        mutate(edge.id = row_number())

    # Create inter-layer edges
    inter_layer_edges <- data.frame()

    if (length(layers) > 1) {
        for (i in 1:(length(layers) - 1)) {
            layer1 <- layers[i]
            layer2 <- layers[i + 1]

            connections <- data.frame(
                ID1 = paste0(layer1, "_", V(g_combined)$name),
                ID2 = paste0(layer2, "_", V(g_combined)$name),
                weight = 0.2
            )

            inter_layer_edges <- bind_rows(inter_layer_edges, connections)
        }

        inter_layer_edges <- inter_layer_edges %>%
            left_join(g_all_layers %>% select(x, y, name), by = c("ID1" = "name")) %>%
            left_join(g_all_layers %>% select(x, y, name), by = c("ID2" = "name"), suffix = c("", "end")) %>%
            select(x, y, xend, yend, weight) %>%
            mutate(edge.id = row_number() + max(intra_layer_edges$edge.id))
    }

    return(list(
        intra_layer_edges = intra_layer_edges,
        inter_layer_edges = inter_layer_edges
    ))
}

# Plot multilayer graph
plot_multilayer_graph <- function(
    layout_data, edge_data, node_attr_df = NULL,
    layer_colors = NULL, node_color_col = NULL,
    node_shape_col = NULL, node_fill_col = NULL,
    node_size_col = NULL, inter_layer_alpha = 0.2,
    intra_layer_alpha = 0.5, intra_layer_weighted = FALSE,
    intra_layer_edges_coloured = TRUE, directed = FALSE
) {
    # Prepare layout and edge data
    g_all_layers <- layout_data$all_layers_layout
    rect_coords <- layout_data$rect_coords
    layers <- layout_data$layers
    intra_layer_edges <- edge_data$intra_layer_edges
    inter_layer_edges <- edge_data$inter_layer_edges

    # Extract nodes from the layout
    layout_nodes <- g_all_layers %>%
        mutate(
            layer = as.numeric(gsub("_.*", "", name)),
            ID = gsub("^[0-9]+_", "", name)
        ) %>%
        select(name, layer, ID)
    
    # If node attributes are provided, process them
    if (!is.null(node_attr_df)) {
        # Create a complete node-layer dataset by duplicating node attributes for each layer
        complete_node_attr_df <- layout_nodes %>%
            select(layer, ID) %>%
            # Join with node attributes (using ID to match)
            left_join(node_attr_df, by = "ID") %>%
            # Create the name column needed for joining
            mutate(name = paste0(layer, "_", ID))

        # Join node attributes to layout data using the complete dataset
        g_all_layers <- g_all_layers %>%
            left_join(complete_node_attr_df, by = "name")

        # Check for missing attributes
        missing_attrs <- g_all_layers %>%
            filter(is.na(Sex) | is.na(AgeR) | is.na(Type)) %>%
            nrow()

        if (missing_attrs > 0) {
            warning(paste(
                "Some nodes (", missing_attrs, ") have missing attributes after joining."
            ))
        }

        # Check that provided aesthetics exist in the joined data
        for (col_name in c(
            "node_color_col", "node_shape_col",
            "node_fill_col", "node_size_col"
        )) {
            col_value <- get(col_name)
            if (!is.null(col_value)) {
                if (!(col_value %in% colnames(g_all_layers))) {
                    stop(paste(col_name, "not found in joined dataset"))
                }
            } else {
                # Create appropriate dummy column name
                dummy_col_name <- paste0(
                    "dummy_", gsub("node_|_col", "", col_name)
                )
                # Default value is 3 for size, "dummy" for others
                default_value <- if (col_name == "node_size_col") 3 else "dummy"
                # Add dummy value to g_all_layers
                g_all_layers[[dummy_col_name]] <- default_value
                # Assign dummy column name to the variable
                assign(col_name, dummy_col_name)
            }
        }
    }

    # Default layer colors if not provided
    if (is.null(layer_colors)) {
        # Use default ggplot2 color palette
        layer_colors <- scales::hue_pal()(length(layers))
        names(layer_colors) <- as.character(layers) # Ensure character type
    }

    # Create supra graph
    g_supra <- graph_from_data_frame(
        bind_rows(
            intra_layer_edges %>% select(x, y, xend, yend, weight),
            if (nrow(inter_layer_edges) > 0) 
                inter_layer_edges %>% select(x, y, xend, yend, weight) 
            else NULL
        ),
        directed = directed
    )

    # Build the plot
    p <- ggraph(g_supra, layout = g_all_layers)

    # Add layer rectangles
    for (i in 1:nrow(rect_coords)) {
        layer <- rect_coords$layer[i]
        p <- p + annotate(
            geom = "rect",
            xmin = rect_coords$xmin[i], xmax = rect_coords$xmax[i],
            ymin = rect_coords$ymin[i], ymax = rect_coords$ymax[i],
            fill = layer_colors[which(layers == layer)],
            alpha = 0.3
        )
    }

    # Make sure layer is properly formatted as factor with correct levels
    intra_layer_edges$layer <- factor(intra_layer_edges$layer,
        levels = as.character(layers)
    )

    # Add intra-layer edges
    # Weight by weight column if specified
    if (intra_layer_weighted) {
        # Ensure weight is numeric
        intra_layer_edges$weight <- as.numeric(intra_layer_edges$weight)
        if (intra_layer_edges_coloured) {
            # Coloured by layer
            p <- p + geom_edge_link(
                data = intra_layer_edges,
                aes(color = layer, edge_alpha = weight, edge_width = weight),
                start_cap = circle(1.5, "mm"),
                end_cap = circle(1.5, "mm"),
                # Add arrow for directed edges
                arrow = if (directed) {
                    arrow(
                        length = unit(3, "mm"), type = "closed", angle = 25
                    )
                } else {
                    NULL
                }
            ) +
                scale_edge_alpha_continuous(range = c(0.5, 1)) +
                scale_edge_width_continuous(range = c(0.2, 1.2))
        } else {
            # Only black edges
            p <- p + geom_edge_link(
                data = intra_layer_edges,
                aes(edge_alpha = weight, edge_width = weight),
                start_cap = circle(1.5, "mm"),
                end_cap = circle(1.5, "mm"),
                color = "black", # Fixed black color
                # Add arrow for directed edges
                arrow = if (directed) {
                    arrow(
                        length = unit(3, "mm"), type = "closed", angle = 25
                    )
                } else {
                    NULL
                }
            ) +
                scale_edge_alpha_continuous(range = c(0.5, 1)) +
                scale_edge_width_continuous(range = c(0.2, 1.2))
        }
    } else {
        if (intra_layer_edges_coloured) {
            p <- p + geom_edge_link(
                data = intra_layer_edges,
                aes(color = layer),
                alpha = intra_layer_alpha,
                start_cap = circle(1.5, "mm"),
                end_cap = circle(1.5, "mm"),
                # Add arrow for directed edges
                arrow = if (directed) {
                    arrow(
                        length = unit(3, "mm"), type = "closed", angle = 25
                    )
                } else {
                    NULL
                }
            )
        } else {
            p <- p + geom_edge_link(
                data = intra_layer_edges,
                alpha = intra_layer_alpha,
                color = "black", # Fixed black color
                start_cap = circle(1.5, "mm"),
                end_cap = circle(1.5, "mm"),
                # Add arrow for directed edges
                arrow = if (directed) {
                    arrow(
                        length = unit(3, "mm"), type = "closed", angle = 25
                    )
                } else {
                    NULL
                }
            )
        }
    }


    # Add color scale - with consistent handling of names
    if (intra_layer_edges_coloured) {
        p <- p + scale_edge_color_manual(
            values = layer_colors,
            name = "Layer"
        )
    }

    # Add inter-layer edges if they exist
    if (nrow(inter_layer_edges) > 0) {
        p <- p + geom_edge_link(
            data = inter_layer_edges,
            alpha = inter_layer_alpha,
            linetype = "dashed",
            start_cap = circle(1.5, "mm"),
            end_cap = circle(1.5, "mm"),
            colour = "black"
        )
    }

    # Add white background nodes
    p <- p + geom_node_point(
        fill = "white",
        alpha = 1,
        aes(
            shape = !!sym(node_shape_col),
            size = !!sym(node_size_col),
        )
    )

    # Add styled nodes
    p <- p + geom_node_point(
        alpha = 0.7,
        aes(
            shape = !!sym(node_shape_col),
            fill = !!sym(node_fill_col),
            color = !!sym(node_color_col),
            size = !!sym(node_size_col)
        )
    )

    # If node_color_col is using the dummy column add black stroke
    if (node_color_col == "dummy_color") {
        p <- p + scale_color_manual(values = c("dummy" = "black"))
    }

    # Add styling
    p <- p +
        scale_y_continuous(expand = c(0.01, 0.01)) +
        scale_x_continuous(expand = c(0.01, 0.01)) +
        theme_bw() +
        theme(
            legend.position = "none",
            panel.grid = element_blank(),
            axis.text = element_blank(),
            axis.title = element_blank(),
            axis.ticks = element_blank(),
            panel.border = element_blank()
        )

    return(p)
}

# main function combining all steps
plot_multilayer_network <- function(
    edgelist_df, node_attr_df = NULL,
    id_cols = c("ID1", "ID2"),
    weight_col = "weight",
    layer_col = "layer",
    layer_positions = NULL,
    layer_colors = NULL,
    node_color_col = NULL,
    node_shape_col = NULL,
    node_fill_col = NULL,
    node_size_col = NULL,
    inter_layer_alpha = 0.2,
    intra_layer_alpha = 0.5,
    intra_layer_weighted = FALSE,
    intra_layer_edges_coloured = TRUE,
    directed = FALSE,
    seed = 123
) {
    # Call preprocessing, layout, edges, and visualization functions
    processed_data <- preprocess_multilayer_data(
        edgelist_df, id_cols, weight_col, layer_col
    )
    layout_data <- create_multilayer_layout(
        processed_data$combined_df,
        processed_data$layer_df,
        layer_positions,
        seed
    )
    edge_data <- create_edge_coordinates(layout_data, processed_data$layer_df)

    # Call visualisation function
    return(plot_multilayer_graph(
        layout_data, edge_data, node_attr_df, layer_colors,
        node_color_col, node_shape_col, node_fill_col, node_size_col,
        inter_layer_alpha, intra_layer_alpha, intra_layer_weighted,
        intra_layer_edges_coloured, directed = directed
    ))
}

# Function to extract legends
get_legend_35 <- function(plot) {
    # return all legend candidates
    legends <- get_plot_component(plot, "guide-box", return_all = TRUE)
    # find non-zero legends
    nonzero <- vapply(legends, \(x) !inherits(x, "zeroGrob"), TRUE)
    idx <- which(nonzero)
    # return first non-zero legend if exists, and otherwise first element (which will be a zeroGrob)
    if (length(idx) > 0) {
        return(legends[[idx[1]]])
    } else {
        return(legends[[1]])
    }
}

# Create generic functions to visualise centered multiplexes
# Function to create layout
create_centered_layout <- function(combined_df, layer_df, central_layer = 1, seed = 123) {
    set.seed(seed)

    # Create base layout
    g_combined <- graph_from_data_frame(combined_df, directed = FALSE)
    g_combined_layout <- create_layout(g_combined, layout = "backbone")

    # Calculate layout dimensions
    min_x <- min(g_combined_layout$x)
    min_y <- min(g_combined_layout$y)
    max_x <- max(g_combined_layout$x)
    max_y <- max(g_combined_layout$y)
    x_range <- max_x - min_x
    y_range <- max_y - min_y

    # Get unique layer values
    layers <- unique(layer_df$layer)

    # For 4-layer setup: reorder layers so central layer is first
    # Assume exactly 4 layers
    other_layers <- layers[layers != central_layer]
    ordered_layers <- c(central_layer, other_layers)

    # Define triangle vertices for surrounding layers
    # Central layer at center (0,0)
    # Other layers at vertices of equilateral triangle
    layer_positions <- data.frame(
        layer = ordered_layers,
        x_offset = c(
            0, # Central layer at center
            -x_range * 1.1, # First surrounding layer at top
            -x_range * 1.5, # Second surrounding layer at bottom left
            x_range * 1.5 # Third surrounding layer at bottom right
        ),
        y_offset = c(
            0, # Central layer at center
            y_range * 1.5, # First surrounding layer at top
            -y_range / 2, # Second surrounding layer at bottom left
            -y_range / 2 # Third surrounding layer at bottom right
        )
    )

    # Create layer-specific layouts
    g_layer_layouts <- list()
    for (i in 1:nrow(layer_positions)) {
        layer <- layer_positions$layer[i]
        x_offset <- layer_positions$x_offset[i]
        y_offset <- layer_positions$y_offset[i]

        layer_layout <- g_combined_layout %>%
            mutate(
                name = paste0(layer, "_", name),
                x = x + x_offset,
                y = y + y_offset
            )

        g_layer_layouts[[i]] <- layer_layout
    }

    g_all_layers <- bind_rows(g_layer_layouts)

    # Calculate rectangle coordinates for each layer
    rect_coords <- layer_positions %>%
        mutate(
            xmin = min_x + x_offset - abs(0.2 * min_x),
            xmax = max_x + x_offset + abs(0.2 * max_x),
            ymin = min_y + y_offset - abs(0.2 * min_y),
            ymax = max_y + y_offset + abs(0.2 * max_y)
        )

    return(list(
        combined_layout = g_combined_layout,
        all_layers_layout = g_all_layers,
        rect_coords = rect_coords,
        layers = layers,
        g_combined = g_combined,
        layer_positions = layer_positions,
        central_layer = central_layer
    ))
}

# Create edge coordinates with central layer connections
create_centered_edges <- function(layout_data, layer_df) {
    # Extract layout data
    g_all_layers <- layout_data$all_layers_layout
    layers <- layout_data$layers
    g_combined <- layout_data$g_combined
    central_layer <- layout_data$central_layer

    # Create intra-layer edges (same as original function)
    intra_layer_edges <- layer_df %>%
        select(layerID1, layerID2, weight, layer) %>%
        left_join(g_all_layers %>% select(x, y, name), by = c("layerID1" = "name")) %>%
        left_join(g_all_layers %>% select(x, y, name), by = c("layerID2" = "name"), suffix = c("", "end")) %>%
        select(x, y, xend, yend, weight, layer) %>%
        mutate(edge.id = row_number())

    # Create inter-layer edges
    # Connect central layer to all other layers directly
    inter_layer_edges <- data.frame()

    # Check if we have more than one layer
    if (length(layers) > 1) {
        # Get all non-central layers
        other_layers <- layers[layers != central_layer]

        # Create connections from central layer to each other layer
        for (other_layer in other_layers) {
            connections <- data.frame(
                ID1 = paste0(central_layer, "_", V(g_combined)$name),
                ID2 = paste0(other_layer, "_", V(g_combined)$name),
                weight = 0.2 # Same default weight as original
            )

            inter_layer_edges <- bind_rows(inter_layer_edges, connections)
        }

        # Process the edges (same as original function)
        if (nrow(inter_layer_edges) > 0) {
            inter_layer_edges <- inter_layer_edges %>%
                left_join(g_all_layers %>% select(x, y, name), by = c("ID1" = "name")) %>%
                left_join(g_all_layers %>% select(x, y, name), by = c("ID2" = "name"), suffix = c("", "end")) %>%
                select(x, y, xend, yend, weight) %>%
                mutate(edge.id = row_number() + max(intra_layer_edges$edge.id))
        }
    }

    return(list(
        intra_layer_edges = intra_layer_edges,
        inter_layer_edges = inter_layer_edges
    ))
}

# Main function for centered multiplex visualization
plot_centered_network <- function(
    edgelist_df, id_cols = c("ID1", "ID2"),
    weight_col = "weight", layer_col = "layer",
    central_layer = 1, node_attr_df = NULL,
    layer_colors = NULL, node_color_col = NULL,
    node_shape_col = NULL, node_fill_col = NULL,
    node_size_col = NULL, inter_layer_alpha = 0.2,
    intra_layer_alpha = 0.5, intra_layer_weighted = FALSE,
    intra_layer_edges_coloured = TRUE, directed = FALSE, seed = 123
) {
    # Call preprocessing function
    processed_data <- preprocess_multilayer_data(
        edgelist_df, id_cols, weight_col, layer_col
    )

    # Check number of layers
    if (length(processed_data$layers) != 4) {
        stop(
            "This function requires exactly 4 layers. Use other functions with fewer layers."
        )
    }

    # Use centered layout
    layout_data <- create_centered_layout(
        processed_data$combined_df,
        processed_data$layer_df,
        central_layer,
        seed
    )

    # Use centered edges
    edge_data <- create_centered_edges(
        layout_data,
        processed_data$layer_df
    )

    # Create and return the plot using existing plot_multilayer_graph function
    plot_multilayer_graph(
        layout_data, edge_data, node_attr_df, layer_colors,
        node_color_col, node_shape_col, node_fill_col, node_size_col,
        inter_layer_alpha, intra_layer_alpha, intra_layer_weighted,
        intra_layer_edges_coloured, directed
    )
}

# Create triangular layout
# Create layout of individual layers arranged in a triangle
create_triangular_layout <- function(
    combined_df, layer_df, layer_positions = NULL, seed = 123
) {
    set.seed(seed)

    # Create base layout using all interactions
    g_combined <- graph_from_data_frame(combined_df, directed = FALSE)
    g_combined_layout <- create_layout(g_combined, layout = "backbone")

    # Get unique layers
    layers <- unique(layer_df$layer)
    num_layers <- length(layers)

    # Calculate layout dimensions
    min_x <- min(g_combined_layout$x)
    min_y <- min(g_combined_layout$y)
    max_x <- max(g_combined_layout$x)
    max_y <- max(g_combined_layout$y)
    x_range <- max_x - min_x
    y_range <- max_y - min_y

    # Generate triangular layer positions if not provided
    if (is.null(layer_positions)) {
        if (num_layers == 3) {
            # Equilateral triangle vertices
            layer_positions <- data.frame(
                layer = layers,
                x_offset = c(
                    0, # Top vertex
                    -x_range * 1.8, # Bottom left
                    x_range * 1.8 # Bottom right
                ),
                y_offset = c(
                    y_range * 1.0, # Top vertex
                    -y_range * 0.9, # Bottom left
                    -y_range * 0.9 # Bottom right
                )
            )
        }
    }

    # Create layer-specific layouts
    g_layer_layouts <- list()
    for (i in 1:num_layers) {
        layer <- layers[i]
        x_offset <- layer_positions$x_offset[i]
        y_offset <- layer_positions$y_offset[i]

        layer_layout <- g_combined_layout %>%
            mutate(
                name = paste0(layer, "_", name),
                x = x + x_offset,
                y = y + y_offset
            )

        g_layer_layouts[[i]] <- layer_layout
    }

    g_all_layers <- bind_rows(g_layer_layouts)

    # Calculate rectangle coordinates for each layer
    rect_coords <- layer_positions %>%
        mutate(
            xmin = min_x + x_offset - abs(0.15 * x_range),
            xmax = max_x + x_offset + abs(0.15 * x_range),
            ymin = min_y + y_offset - abs(0.15 * y_range),
            ymax = max_y + y_offset + abs(0.15 * y_range)
        )

    return(list(
        combined_layout = g_combined_layout,
        all_layers_layout = g_all_layers,
        rect_coords = rect_coords,
        layers = layers,
        g_combined = g_combined,
        layer_positions = layer_positions
    ))
}

# create edge coordinates for triiangular layout
# Create coordinates of edges for triangular layout
create_triangular_edge_coordinates <- function(layout_data, layer_df, connect_all = FALSE) {
    # Extract layout data
    g_all_layers <- layout_data$all_layers_layout
    layers <- layout_data$layers
    g_combined <- layout_data$g_combined

    # Create intra-layer edges
    intra_layer_edges <- layer_df %>%
        select(layerID1, layerID2, weight, layer) %>%
        left_join(g_all_layers %>% select(x, y, name), by = c("layerID1" = "name")) %>%
        left_join(g_all_layers %>% select(x, y, name), by = c("layerID2" = "name"), suffix = c("", "end")) %>%
        select(x, y, xend, yend, weight, layer) %>%
        mutate(edge.id = row_number())

    # Create inter-layer edges
    inter_layer_edges <- data.frame()

    if (length(layers) > 1) {
        if (connect_all) {
            # Connect all layers to all other layers
            for (i in 1:(length(layers) - 1)) {
                for (j in (i + 1):length(layers)) {
                    layer1 <- layers[i]
                    layer2 <- layers[j]

                    connections <- data.frame(
                        ID1 = paste0(layer1, "_", V(g_combined)$name),
                        ID2 = paste0(layer2, "_", V(g_combined)$name),
                        weight = 0.2
                    )

                    inter_layer_edges <- bind_rows(inter_layer_edges, connections)
                }
            }
        } else {
            # Connect layers in sequence (forms triangle edges)
            for (i in 1:length(layers)) {
                layer1 <- layers[i]
                layer2 <- layers[if (i == length(layers)) 1 else i + 1]

                connections <- data.frame(
                    ID1 = paste0(layer1, "_", V(g_combined)$name),
                    ID2 = paste0(layer2, "_", V(g_combined)$name),
                    weight = 0.2
                )

                inter_layer_edges <- bind_rows(inter_layer_edges, connections)
            }
        }

        inter_layer_edges <- inter_layer_edges %>%
            left_join(g_all_layers %>% select(x, y, name), by = c("ID1" = "name")) %>%
            left_join(g_all_layers %>% select(x, y, name), by = c("ID2" = "name"), suffix = c("", "end")) %>%
            select(x, y, xend, yend, weight) %>%
            mutate(edge.id = row_number() + max(intra_layer_edges$edge.id))
    }

    return(list(
        intra_layer_edges = intra_layer_edges,
        inter_layer_edges = inter_layer_edges
    ))
}

# Create wrapper for triangular multiplex
# Main function for triangular multiplex visualization
plot_triangular_network <- function(
    edgelist_df, node_attr_df = NULL,
    id_cols = c("ID1", "ID2"),
    weight_col = "weight",
    layer_col = "layer",
    layer_positions = NULL,
    layer_colors = NULL,
    node_color_col = NULL,
    node_shape_col = NULL,
    node_fill_col = NULL,
    node_size_col = NULL,
    inter_layer_alpha = 0.2,
    intra_layer_alpha = 0.5,
    intra_layer_weighted = FALSE,
    intra_layer_edges_coloured = TRUE,
    connect_all_layers = FALSE,
    directed = FALSE,
    seed = 123) {
    # Call preprocessing, layout, edges, and visualization functions
    processed_data <- preprocess_multilayer_data(
        edgelist_df, id_cols, weight_col, layer_col
    )
    layout_data <- create_triangular_layout(
        processed_data$combined_df,
        processed_data$layer_df,
        layer_positions,
        seed
    )
    edge_data <- create_triangular_edge_coordinates(
        layout_data,
        processed_data$layer_df,
        connect_all = connect_all_layers
    )

    # Call visualisation function (no changes needed)
    return(plot_multilayer_graph(
        layout_data, edge_data, node_attr_df, layer_colors,
        node_color_col, node_shape_col, node_fill_col, node_size_col,
        inter_layer_alpha, intra_layer_alpha, intra_layer_weighted,
        intra_layer_edges_coloured,
        directed = directed
    ))
}