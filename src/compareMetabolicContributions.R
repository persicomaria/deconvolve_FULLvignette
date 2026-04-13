compareMetabolicContributions <- function(csv_hat_path,
                                          csv_ref_path,
                                          metabolites_to_compare = NULL,
                                          top_n_bacteria = 10,
                                          output_prefix = "metabolic_comparison",
                                          use_absolute_values = TRUE,
                                          show_positive_only = FALSE) {
  #' Compare Metabolic Contributions Between Bacterial Groups
  #'
  #' Creates stacked barplots comparing PRMT scores from hat and ref bacterial groups
  #' for selected metabolites. Shows which bacteria contribute most to each metabolite
  #' in each condition.
  #'
  #' @param csv_hat_path Character, path to the CSV file with hat PRMT scores
  #' @param csv_ref_path Character, path to the CSV file with ref PRMT scores
  #' @param metabolites_to_compare Character vector of metabolite IDs to plot. 
  #'   If NULL, uses all common metabolites between hat and ref.
  #' @param top_n_bacteria Integer, number of top contributing bacteria to show per metabolite.
  #'   Others are grouped as "Other". Default = 10.
  #' @param output_prefix Character, prefix for output PDF filename
  #' @param use_absolute_values Logical, if TRUE uses absolute values of PRMT scores
  #'   (total contribution regardless of direction). If FALSE, keeps signed values.
  #' @param show_positive_only Logical, if TRUE only shows positive contributions
  #'   (useful if you want to see production vs consumption separately)
  #'
  #' @return List containing:
  #'   - summary_data: data frame with contribution summaries
  #'   - plots: list of ggplot objects for each metabolite
  #'
  #' @details The function reads PRMT scores from the exported CSV files,
  #'   identifies top contributing bacteria for each metabolite, and creates
  #'   stacked barplots showing the relative contribution of each bacterium.
  #'   Bacteria are ordered by contribution magnitude.
  #'
  #' @examples
  #' result <- compareMetabolicContributions(
  #'   csv_hat_path = "LasagnaPlots2CSVfile_myexp_PRMTscoresForHat.csv",
  #'   csv_ref_path = "LasagnaPlots2CSVfile_myexp_PRMTscoresForRef.csv",
  #'   metabolites_to_compare = c("C00124", "C00021", "C00014"),
  #'   top_n_bacteria = 10
  #' )
  
  library(ggplot2)
  library(reshape2)
  library(dplyr)
  library(tidyr)
  library(RColorBrewer)
  
  # Read the CSV files
  cat("Reading CSV files...\n")
  hat_data <- read.csv(csv_hat_path, row.names = 1, check.names = FALSE)
  ref_data <- read.csv(csv_ref_path, row.names = 1, check.names = FALSE)
  
  cat("HAT data dimensions:", nrow(hat_data), "bacteria x", ncol(hat_data), "metabolites\n")
  cat("REF data dimensions:", nrow(ref_data), "bacteria x", ncol(ref_data), "metabolites\n")
  
  # Get common metabolites
  common_metabolites <- intersect(colnames(hat_data), colnames(ref_data))
  cat("Common metabolites:", length(common_metabolites), "\n")
  
  # If specific metabolites requested, use those
  if (!is.null(metabolites_to_compare)) {
    metabolites_to_use <- intersect(metabolites_to_compare, common_metabolites)
    if (length(metabolites_to_use) == 0) {
      stop("None of the requested metabolites found in both datasets!")
    }
    cat("Using", length(metabolites_to_use), "requested metabolites\n")
  } else {
    metabolites_to_use <- common_metabolites
    cat("Using all", length(metabolites_to_use), "common metabolites\n")
  }
  
  # Function to process data for one metabolite
  process_metabolite <- function(metabolite_id, data, group_name) {
    # Extract column for this metabolite
    scores <- data[, metabolite_id, drop = TRUE]
    
    # Apply transformations
    if (show_positive_only) {
      scores[scores < 0] <- 0
    }
    if (use_absolute_values) {
      scores <- abs(scores)
    }
    
    # Create data frame
    df <- data.frame(
      Bacterium = rownames(data),
      Score = scores,
      Group = group_name,
      Metabolite = metabolite_id,
      stringsAsFactors = FALSE
    )
    
    return(df)
  }
  
  # Process all metabolites for both groups
  all_results <- list()
  plot_list <- list()
  
  for (metab in metabolites_to_use) {
    cat("\nProcessing metabolite:", metab, "\n")
    
    # Get data for this metabolite from both groups
    hat_metab <- process_metabolite(metab, hat_data, "hat")
    ref_metab <- process_metabolite(metab, ref_data, "ref")
    
    # Combine
    combined <- rbind(hat_metab, ref_metab)
    
    # For each group, identify top N bacteria
    top_bacteria_hat <- hat_metab %>%
      arrange(desc(Score)) %>%
      head(top_n_bacteria) %>%
      pull(Bacterium)
    
    top_bacteria_ref <- ref_metab %>%
      arrange(desc(Score)) %>%
      head(top_n_bacteria) %>%
      pull(Bacterium)
    
    # Combine top bacteria from both groups
    top_bacteria_combined <- unique(c(top_bacteria_hat, top_bacteria_ref))
    
    cat("  Top bacteria (hat):", length(top_bacteria_hat), "\n")
    cat("  Top bacteria (ref):", length(top_bacteria_ref), "\n")
    cat("  Total unique top bacteria:", length(top_bacteria_combined), "\n")
    
    # Create category: top bacteria vs other
    combined$BacteriumCategory <- ifelse(
      combined$Bacterium %in% top_bacteria_combined,
      combined$Bacterium,
      "Other"
    )
    
    # Aggregate "Other" category
    combined_agg <- combined %>%
      group_by(Group, Metabolite, BacteriumCategory) %>%
      summarise(Score = sum(Score, na.rm = TRUE), .groups = "drop")
    
    # Calculate proportions within each group
    combined_agg <- combined_agg %>%
      group_by(Group) %>%
      mutate(
        TotalScore = sum(Score, na.rm = TRUE),
        Proportion = Score / TotalScore * 100
      ) %>%
      ungroup()
    
    # Order bacteria by average contribution
    bacteria_order <- combined_agg %>%
      group_by(BacteriumCategory) %>%
      summarise(AvgScore = mean(Score, na.rm = TRUE), .groups = "drop") %>%
      arrange(desc(AvgScore)) %>%
      pull(BacteriumCategory)
    
    combined_agg$BacteriumCategory <- factor(
      combined_agg$BacteriumCategory,
      levels = bacteria_order
    )
    
    # Store results
    all_results[[metab]] <- combined_agg
    
    # Create color palette
    n_bacteria <- length(unique(combined_agg$BacteriumCategory))
    if (n_bacteria <= 12) {
      colors <- brewer.pal(min(n_bacteria, 12), "Set3")
    } else {
      colors <- colorRampPalette(brewer.pal(12, "Set3"))(n_bacteria)
    }
    
    # Make "Other" grey if present
    if ("Other" %in% bacteria_order) {
      names(colors) <- bacteria_order
      colors["Other"] <- "grey80"
    }
    
    # Create stacked barplot
    p <- ggplot(combined_agg, aes(x = Group, y = Score, fill = BacteriumCategory)) +
      geom_bar(stat = "identity", color = "black", size = 0.3) +
      scale_fill_manual(values = colors) +
      labs(
        title = paste("Metabolite:", metab),
        subtitle = paste("Top", top_n_bacteria, "bacteria by contribution"),
        x = "Bacterial Group",
        y = ifelse(use_absolute_values, 
                   "Absolute PRMT Score", 
                   "PRMT Score"),
        fill = "Bacterium"
      ) +
      theme_minimal(base_size = 14) +
      theme(
        plot.title = element_text(face = "bold", size = 16),
        axis.text.x = element_text(size = 12, face = "bold"),
        legend.position = "right",
        legend.text = element_text(size = 8),
        legend.key.size = unit(0.4, "cm"),
        panel.grid.major.x = element_blank()
      )
    
    # Add percentage labels
    p <- p + geom_text(
      aes(label = ifelse(Proportion > 5, 
                        sprintf("%.1f%%", Proportion), 
                        "")),
      position = position_stack(vjust = 0.5),
      size = 3,
      color = "black"
    )
    
    plot_list[[metab]] <- p
  }
  
  # Combine all results
  summary_df <- do.call(rbind, all_results)
  
  # Save plots to PDF
  pdf_filename <- paste0(output_prefix, "_stacked_barplots.pdf")
  pdf(pdf_filename, width = 12, height = 8)
  
  for (metab in names(plot_list)) {
    print(plot_list[[metab]])
  }
  
  dev.off()
  cat("\n✓ Plots saved to:", pdf_filename, "\n")
  
  # Also create a summary comparison plot (all metabolites side by side)
  if (length(metabolites_to_use) > 1 && length(metabolites_to_use) <= 8) {
    library(gridExtra)
    
    pdf_comparison <- paste0(output_prefix, "_comparison_grid.pdf")
    pdf(pdf_comparison, width = 20, height = 12)
    
    n_plots <- length(plot_list)
    n_cols <- ceiling(sqrt(n_plots))
    n_rows <- ceiling(n_plots / n_cols)
    
    do.call(grid.arrange, c(plot_list, ncol = n_cols))
    
    dev.off()
    cat("✓ Comparison grid saved to:", pdf_comparison, "\n")
  }
  
  # Export summary table
  csv_summary <- paste0(output_prefix, "_summary.csv")
  write.csv(summary_df, csv_summary, row.names = FALSE)
  cat("✓ Summary data saved to:", csv_summary, "\n")
  
  # Print summary statistics
  cat("\n=== SUMMARY STATISTICS ===\n")
  for (metab in metabolites_to_use) {
    metab_data <- summary_df[summary_df$Metabolite == metab, ]
    
    total_hat <- sum(metab_data$Score[metab_data$Group == "hat"], na.rm = TRUE)
    total_ref <- sum(metab_data$Score[metab_data$Group == "ref"], na.rm = TRUE)
    
    cat("\nMetabolite:", metab, "\n")
    cat("  Total contribution (hat):", round(total_hat, 2), "\n")
    cat("  Total contribution (ref):", round(total_ref, 2), "\n")
    cat("  Ratio (hat/ref):", round(total_hat / total_ref, 2), "\n")
  }
  
  return(list(
    summary_data = summary_df,
    plots = plot_list
  ))
}


# ========================================
# EXAMPLE USAGE
# ========================================

# Example 1: Compare specific metabolites
# result <- compareMetabolicContributions(
#   csv_hat_path = "LasagnaPlots2CSVfile_myexp_PRMTscoresForHat.csv",
#   csv_ref_path = "LasagnaPlots2CSVfile_myexp_PRMTscoresForRef.csv",
#   metabolites_to_compare = c("C00124", "C00021", "C00014", "C00019"),
#   top_n_bacteria = 10,
#   output_prefix = "hat_vs_ref_comparison"
# )

# Example 2: Compare all metabolites
# result <- compareMetabolicContributions(
#   csv_hat_path = "LasagnaPlots2CSVfile_myexp_PRMTscoresForHat.csv",
#   csv_ref_path = "LasagnaPlots2CSVfile_myexp_PRMTscoresForRef.csv",
#   metabolites_to_compare = NULL,  # Use all
#   top_n_bacteria = 15
# )

# Example 3: Show only positive contributions (production)
# result <- compareMetabolicContributions(
#   csv_hat_path = "LasagnaPlots2CSVfile_myexp_PRMTscoresForHat.csv",
#   csv_ref_path = "LasagnaPlots2CSVfile_myexp_PRMTscoresForRef.csv",
#   metabolites_to_compare = c("C00124", "C00021"),
#   show_positive_only = TRUE,
#   output_prefix = "production_comparison"
# )

# Example 4: Keep signed values (show production vs consumption)
# result <- compareMetabolicContributions(
#   csv_hat_path = "LasagnaPlots2CSVfile_myexp_PRMTscoresForHat.csv",
#   csv_ref_path = "LasagnaPlots2CSVfile_myexp_PRMTscoresForRef.csv",
#   metabolites_to_compare = c("C00124"),
#   use_absolute_values = FALSE,
#   top_n_bacteria = 8,
#   output_prefix = "signed_comparison"
# )
