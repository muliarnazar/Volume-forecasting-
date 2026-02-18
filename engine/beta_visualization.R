# beta_visualization.R - Advanced visualization functions for beta matrices

library(ggplot2)
library(reshape2)
library(viridis)
library(plotly)

# Create an enhanced heatmap using ggplot2
create_beta_heatmap_ggplot <- function(beta_matrix, lag = 2, title = NULL) {
  
  n_bins <- 15
  n <- nrow(beta_matrix)
  
  # Create data frame for plotting
  df <- expand.grid(
    Input = 1:n,
    Output = 1:n
  )
  df$Value <- as.vector(t(beta_matrix))
  
  # Add day and bin information
  df$Input_Day <- ((df$Input - 1) %/% n_bins) + 1
  df$Input_Bin <- ((df$Input - 1) %% n_bins) + 1
  df$Output_Day <- ((df$Output - 1) %/% n_bins) + 1
  df$Output_Bin <- ((df$Output - 1) %% n_bins) + 1
  
  # Create labels for better readability
  df$Input_Label <- paste0("D", df$Input_Day, "B", df$Input_Bin)
  df$Output_Label <- paste0("D", df$Output_Day, "B", df$Output_Bin)
  
  # Determine color scale limits
  max_abs <- max(abs(df$Value), na.rm = TRUE)
  
  # Create the plot
  p <- ggplot(df, aes(x = Input, y = Output, fill = Value)) +
    geom_tile() +
    scale_fill_gradient2(
      low = "blue", 
      mid = "white", 
      high = "red",
      midpoint = 0,
      limits = c(-max_abs, max_abs),
      name = "Coefficient"
    ) +
    theme_minimal() +
    theme(
      axis.text = element_text(size = 8),
      axis.title = element_text(size = 10),
      plot.title = element_text(size = 12, hjust = 0.5),
      legend.position = "right",
      panel.grid = element_blank()
    ) +
    labs(
      x = "Input (Lagged Days × Bins)",
      y = "Output (Future Days × Bins)",
      title = if (!is.null(title)) title else paste("Beta Matrix (Lag =", lag, ")")
    )
  
  # Add vertical and horizontal lines to separate days
  for (i in 1:(lag-1)) {
    p <- p + 
      geom_vline(xintercept = i * n_bins + 0.5, color = "gray50", linetype = "dashed", alpha = 0.5) +
      geom_hline(yintercept = i * n_bins + 0.5, color = "gray50", linetype = "dashed", alpha = 0.5)
  }
  
  # Adjust axis breaks and labels
  break_points <- seq(1, n, by = max(1, floor(n/10)))
  p <- p + 
    scale_x_continuous(breaks = break_points, expand = c(0, 0)) +
    scale_y_continuous(breaks = break_points, expand = c(0, 0))
  
  return(p)
}

# Create interactive plotly heatmap
create_beta_heatmap_plotly <- function(beta_matrix, lag = 2, title = NULL) {
  
  n_bins <- 15
  n <- nrow(beta_matrix)
  
  # Create hover text matrix
  hover_text <- matrix(NA, n, n)
  for (i in 1:n) {
    for (j in 1:n) {
      input_day <- ((j - 1) %/% n_bins) + 1
      input_bin <- ((j - 1) %% n_bins) + 1
      output_day <- ((i - 1) %/% n_bins) + 1
      output_bin <- ((i - 1) %% n_bins) + 1
      
      hover_text[i, j] <- paste0(
        "Input: Day ", input_day, " Bin ", input_bin, "<br>",
        "Output: Day ", output_day, " Bin ", output_bin, "<br>",
        "Value: ", round(beta_matrix[i, j], 4)
      )
    }
  }
  
  # Create axis labels (show subset for readability)
  make_axis_labels <- function(n, n_bins, lag, show_every = 3) {
    labels <- character(n)
    for (d in 1:lag) {
      for (b in 1:n_bins) {
        idx <- (d - 1) * n_bins + b
        if (b %% show_every == 1) {
          labels[idx] <- paste0("D", d, "B", b)
        } else {
          labels[idx] <- ""
        }
      }
    }
    labels
  }
  
  x_labels <- make_axis_labels(n, n_bins, lag)
  y_labels <- make_axis_labels(n, n_bins, lag)
  
  # Create plotly heatmap
  p <- plot_ly(
    z = beta_matrix,
    x = 1:n,
    y = 1:n,
    type = "heatmap",
    colorscale = list(
      c(0, "blue"),
      c(0.5, "white"),
      c(1, "red")
    ),
    zmid = 0,
    hovertext = hover_text,
    hovertemplate = "%{hovertext}<extra></extra>",
    colorbar = list(title = "Coefficient")
  ) %>%
    layout(
      title = if (!is.null(title)) title else paste("Interactive Beta Matrix (Lag =", lag, ")"),
      xaxis = list(
        title = "Input (Lagged Days × Bins)",
        ticktext = x_labels,
        tickvals = 1:n,
        tickmode = "array",
        tickangle = -45
      ),
      yaxis = list(
        title = "Output (Future Days × Bins)",
        ticktext = y_labels,
        tickvals = 1:n,
        tickmode = "array"
      ),
      hovermode = "closest"
    )
  
  # Add shapes for day separators
  shapes <- list()
  for (i in 1:(lag-1)) {
    shapes <- c(shapes, 
                list(list(type = "line", x0 = i * n_bins + 0.5, x1 = i * n_bins + 0.5,
                         y0 = 0.5, y1 = n + 0.5, line = list(color = "gray", width = 1, dash = "dot"))),
                list(list(type = "line", y0 = i * n_bins + 0.5, y1 = i * n_bins + 0.5,
                         x0 = 0.5, x1 = n + 0.5, line = list(color = "gray", width = 1, dash = "dot"))))
  }
  
  p <- p %>% layout(shapes = shapes)
  
  return(p)
}

# Create block structure visualization
visualize_beta_blocks <- function(beta_matrix, lag = 2) {
  
  n_bins <- 15
  
  # Calculate block means
  block_means <- matrix(NA, lag, lag)
  
  for (i in 1:lag) {
    for (j in 1:lag) {
      row_start <- (i - 1) * n_bins + 1
      row_end <- i * n_bins
      col_start <- (j - 1) * n_bins + 1
      col_end <- j * n_bins
      
      block <- beta_matrix[row_start:row_end, col_start:col_end]
      block_means[i, j] <- mean(block, na.rm = TRUE)
    }
  }
  
  # Create labels
  day_labels <- paste0("Day ", 1:lag)
  
  # Convert to long format for ggplot
  df <- melt(block_means)
  names(df) <- c("Output_Day", "Input_Day", "Mean_Coefficient")
  df$Output_Label <- paste0("Output Day ", df$Output_Day)
  df$Input_Label <- paste0("Input Day ", df$Input_Day)
  
  # Create plot
  p <- ggplot(df, aes(x = Input_Day, y = Output_Day, fill = Mean_Coefficient)) +
    geom_tile(color = "white", size = 1) +
    geom_text(aes(label = round(Mean_Coefficient, 3)), size = 5) +
    scale_fill_gradient2(
      low = "blue", 
      mid = "white", 
      high = "red",
      midpoint = 0,
      name = "Mean\nCoefficient"
    ) +
    scale_x_continuous(breaks = 1:lag, labels = day_labels, expand = c(0, 0)) +
    scale_y_continuous(breaks = 1:lag, labels = day_labels, expand = c(0, 0)) +
    theme_minimal() +
    theme(
      axis.text = element_text(size = 12),
      axis.title = element_text(size = 14),
      plot.title = element_text(size = 16, hjust = 0.5),
      legend.position = "right",
      panel.grid = element_blank()
    ) +
    labs(
      x = "Input Days",
      y = "Output Days",
      title = paste("Block Structure of Beta Matrix (Lag =", lag, ")")
    )
  
  return(p)
}

# Create a slice visualization showing specific day relationships
visualize_beta_slice <- function(beta_matrix, lag = 2, input_day = 1, output_day = 1) {
  
  n_bins <- 15
  
  # Extract the relevant block
  row_start <- (output_day - 1) * n_bins + 1
  row_end <- output_day * n_bins
  col_start <- (input_day - 1) * n_bins + 1
  col_end <- input_day * n_bins
  
  block <- beta_matrix[row_start:row_end, col_start:col_end]
  
  # Create data frame
  df <- expand.grid(
    Input_Bin = 1:n_bins,
    Output_Bin = 1:n_bins
  )
  df$Coefficient <- as.vector(t(block))
  
  # Create plot
  p <- ggplot(df, aes(x = Input_Bin, y = Output_Bin, fill = Coefficient)) +
    geom_tile() +
    geom_text(aes(label = round(Coefficient, 2)), size = 3) +
    scale_fill_gradient2(
      low = "blue", 
      mid = "white", 
      high = "red",
      midpoint = 0,
      name = "Coefficient"
    ) +
    scale_x_continuous(breaks = 1:n_bins, expand = c(0, 0)) +
    scale_y_continuous(breaks = 1:n_bins, expand = c(0, 0)) +
    theme_minimal() +
    theme(
      axis.text = element_text(size = 10),
      axis.title = element_text(size = 12),
      plot.title = element_text(size = 14, hjust = 0.5),
      legend.position = "right",
      panel.grid = element_blank()
    ) +
    labs(
      x = paste("Input Bins (Day", input_day, ")"),
      y = paste("Output Bins (Day", output_day, ")"),
      title = paste("Beta Coefficients: Input Day", input_day, "→ Output Day", output_day)
    )
  
  return(p)
}

# Function to analyze and summarize beta matrix structure
analyze_beta_structure <- function(beta_matrix, lag = 2) {
  
  n_bins <- 15
  
  # Initialize results
  results <- list()
  
  # 1. Overall statistics
  results$overall_stats <- list(
    mean = mean(beta_matrix, na.rm = TRUE),
    sd = sd(as.vector(beta_matrix), na.rm = TRUE),
    min = min(beta_matrix, na.rm = TRUE),
    max = max(beta_matrix, na.rm = TRUE),
    sparsity = mean(abs(beta_matrix) < 0.01, na.rm = TRUE)  # Proportion near zero
  )
  
  # 2. Block-wise analysis
  block_analysis <- expand.grid(
    Input_Day = 1:lag,
    Output_Day = 1:lag
  )
  
  block_analysis$Mean <- NA
  block_analysis$SD <- NA
  block_analysis$Max_Abs <- NA
  
  for (i in 1:nrow(block_analysis)) {
    in_day <- block_analysis$Input_Day[i]
    out_day <- block_analysis$Output_Day[i]
    
    row_start <- (out_day - 1) * n_bins + 1
    row_end <- out_day * n_bins
    col_start <- (in_day - 1) * n_bins + 1
    col_end <- in_day * n_bins
    
    block <- beta_matrix[row_start:row_end, col_start:col_end]
    
    block_analysis$Mean[i] <- mean(block, na.rm = TRUE)
    block_analysis$SD[i] <- sd(as.vector(block), na.rm = TRUE)
    block_analysis$Max_Abs[i] <- max(abs(block), na.rm = TRUE)
  }
  
  results$block_analysis <- block_analysis
  
  # 3. Diagonal dominance (how much same-day prediction matters)
  diagonal_blocks <- numeric(lag)
  off_diagonal_blocks <- numeric()
  
  for (i in 1:lag) {
    row_start <- (i - 1) * n_bins + 1
    row_end <- i * n_bins
    col_start <- (i - 1) * n_bins + 1
    col_end <- i * n_bins
    
    diagonal_blocks[i] <- mean(abs(beta_matrix[row_start:row_end, col_start:col_end]), na.rm = TRUE)
    
    for (j in 1:lag) {
      if (i != j) {
        col_start_j <- (j - 1) * n_bins + 1
        col_end_j <- j * n_bins
        off_diagonal_blocks <- c(off_diagonal_blocks, 
                                mean(abs(beta_matrix[row_start:row_end, col_start_j:col_end_j]), na.rm = TRUE))
      }
    }
  }
  
  results$diagonal_dominance <- list(
    diagonal_mean = mean(diagonal_blocks),
    off_diagonal_mean = mean(off_diagonal_blocks),
    dominance_ratio = mean(diagonal_blocks) / mean(off_diagonal_blocks)
  )
  
  # 4. Most influential bins
  row_influence <- rowMeans(abs(beta_matrix), na.rm = TRUE)
  col_influence <- colMeans(abs(beta_matrix), na.rm = TRUE)
  
  top_output_bins <- order(row_influence, decreasing = TRUE)[1:5]
  top_input_bins <- order(col_influence, decreasing = TRUE)[1:5]
  
  format_bin <- function(idx, lag, n_bins) {
    day <- ((idx - 1) %/% n_bins) + 1
    bin <- ((idx - 1) %% n_bins) + 1
    paste0("D", day, "B", bin)
  }
  
  results$influential_bins <- list(
    top_output = sapply(top_output_bins, format_bin, lag = lag, n_bins = n_bins),
    top_input = sapply(top_input_bins, format_bin, lag = lag, n_bins = n_bins),
    top_output_influence = row_influence[top_output_bins],
    top_input_influence = col_influence[top_input_bins]
  )
  
  return(results)
}

# Print a nice summary of beta matrix analysis
print_beta_summary <- function(analysis) {
  cat("=" * 60, "\n")
  cat("BETA MATRIX STRUCTURE ANALYSIS\n")
  cat("=" * 60, "\n\n")
  
  cat("Overall Statistics:\n")
  cat("  Mean coefficient:", round(analysis$overall_stats$mean, 4), "\n")
  cat("  SD:", round(analysis$overall_stats$sd, 4), "\n")
  cat("  Range: [", round(analysis$overall_stats$min, 4), ",", 
      round(analysis$overall_stats$max, 4), "]\n")
  cat("  Sparsity (% near zero):", round(analysis$overall_stats$sparsity * 100, 1), "%\n\n")
  
  cat("Diagonal Dominance:\n")
  cat("  Same-day mean influence:", round(analysis$diagonal_dominance$diagonal_mean, 4), "\n")
  cat("  Cross-day mean influence:", round(analysis$diagonal_dominance$off_diagonal_mean, 4), "\n")
  cat("  Dominance ratio:", round(analysis$diagonal_dominance$dominance_ratio, 2), "\n\n")
  
  cat("Most Influential Bins:\n")
  cat("  Top output bins:", paste(analysis$influential_bins$top_output, collapse = ", "), "\n")
  cat("  Top input bins:", paste(analysis$influential_bins$top_input, collapse = ", "), "\n\n")
  
  cat("Block Structure Summary:\n")
  print(analysis$block_analysis)
}