# Build the canonical filename used by drawLasagna().
lasagna_csv_path <- function(csv_dir, label_text,
                             suffix = c("Start", "Traj", "Hat", "Ref")) {
  suffix <- match.arg(suffix)
  if (!is.character(csv_dir) || length(csv_dir) != 1L ||
      is.na(csv_dir) || !nzchar(trimws(csv_dir))) {
    stop("`csv_dir` must be one non-empty directory path.")
  }
  if (!is.character(label_text) || length(label_text) != 1L ||
      is.na(label_text) || !nzchar(trimws(label_text))) {
    stop("`label_text` must be one non-empty character string.")
  }
  if (grepl("[/\\\\]", label_text)) {
    stop("`label_text` must be a label, not a path.")
  }
  file.path(
    csv_dir,
    sprintf("LasagnaPlots2CSVfile_%s_PRMTscoresFor%s.csv",
            label_text, suffix)
  )
}

.resolve_lasagna_csv <- function(path, csv_dir, label_text, suffix, argument) {
  if (is.null(path)) {
    if (is.null(csv_dir) || is.null(label_text)) {
      stop(argument, " was not supplied. Provide either the exact path, or ",
           "provide both `csv_dir` and `label_text`.")
    }
    path <- lasagna_csv_path(csv_dir, label_text, suffix)
  }
  
  if (!is.character(path) || length(path) != 1L ||
      is.na(path) || !nzchar(trimws(path))) {
    stop("`", argument, "` must be one non-empty file path.")
  }
  
  path <- path.expand(path)
  if (file.exists(path) && !dir.exists(path)) {
    return(normalizePath(path, winslash = "/", mustWork = TRUE))
  }
  
  search_dir <- dirname(path)
  candidates <- if (dir.exists(search_dir)) {
    list.files(search_dir, pattern = "^LasagnaPlots2CSVfile_.*\\.csv$",
               full.names = TRUE, ignore.case = TRUE)
  } else {
    character()
  }
  exact_case_insensitive <- candidates[
    tolower(basename(candidates)) == tolower(basename(path))
  ]
  if (length(exact_case_insensitive) == 1L) {
    warning(argument, " differed only by letter case; using: ",
            exact_case_insensitive)
    return(normalizePath(exact_case_insensitive, winslash = "/",
                         mustWork = TRUE))
  }
  
  hint <- if (length(candidates)) {
    paste0("\nAvailable Lasagna CSV files in ", search_dir, ":\n  ",
           paste(basename(candidates), collapse = "\n  "))
  } else if (!dir.exists(search_dir)) {
    paste0("\nThe directory does not exist: ", search_dir)
  } else {
    paste0("\nNo Lasagna CSV files were found in: ", search_dir)
  }
  stop("Cannot find `", argument, "`: ", path, hint,
       "\nPrefer paths returned by `drawLasagna()$output_files$csv`.")
}

compareMetabolicContributions <- function(csv_hat_path = NULL,
                                          csv_ref_path = NULL,
                                          metabolites_to_compare = NULL,
                                          top_n_bacteria = 10,
                                          output_prefix = "metabolic_comparison",
                                          use_absolute_values = TRUE,
                                          show_positive_only = FALSE,
                                          csv_start_path = NULL,
                                          csv_dir = NULL,
                                          label_text = NULL,
                                          hat_suffix = "Hat",
                                          ref_suffix = "Ref",
                                          output_dir = ".",
                                          render_plots = TRUE,
                                          newNAMS = NULL,
                                          show_bacteria_table = !is.null(newNAMS)) {
  #' Compare Metabolic Contributions Between Bacterial Groups
  #'
  #' Creates stacked barplots comparing PRMT scores from hat and ref bacterial groups
  #' for selected metabolites. Shows which bacteria contribute most to each metabolite
  #' in each condition.
  #'
  #' @param csv_hat_path Optional path to the CSV file with Hat PRMT scores.
  #' @param csv_ref_path Character, path to the CSV file with ref PRMT scores
  #' @param csv_start_path Optional path to the CSV file with Start PRMT
  #'   scores. Supply either csv_start_path or csv_hat_path, never both.
  #' @param metabolites_to_compare Character vector of metabolite IDs to plot. 
  #'   If NULL, uses all common metabolites between hat and ref.
  #' @param top_n_bacteria Integer, number of top contributing bacteria to show per metabolite.
  #'   Others are grouped as "Other". Default = 10.
  #' @param output_prefix Character, prefix for output PDF filename
  #' @param use_absolute_values Logical, if TRUE uses absolute values of PRMT scores
  #'   (total contribution regardless of direction). If FALSE, keeps signed values.
  #' @param show_positive_only Logical, if TRUE only shows positive contributions
  #'   (useful if you want to see production vs consumption separately)
  #' @param csv_dir Optional directory containing CSV exports. Used with
  #'   `label_text` only when one or both exact paths are NULL.
  #' @param label_text Optional label originally supplied to `drawLasagna()`.
  #' @param hat_suffix,ref_suffix Export suffixes used to construct missing
  #'   paths. Each must be one of Start, Traj, Hat, or Ref.
  #' @param output_dir Directory for generated PDF and CSV summaries.
  #' @param render_plots Logical; if TRUE, print every generated plot on the
  #'   active graphics device. This makes plots appear in a Quarto chunk even
  #'   when the returned object is assigned to a variable.
  #' @param newNAMS Optional named character vector mapping bare taxon IDs to
  #'   scientific names, using the same format accepted by drawLasagna().
  #' @param show_bacteria_table Logical; if TRUE, add a taxon/scientific-name
  #'   lookup table below each metabolite plot and in the bottom-right panel
  #'   of the comparison grid. Requires newNAMS.
  #'
  #' @return List containing:
  #'   - summary_data: data frame with contribution summaries
  #'   - plots: list of ggplot objects for each metabolite
  #'   - composed_plots: plots combined with their lookup tables
  #'   - bacteria_lookup: per-metabolite taxon/scientific-name tables
  #'   - consolidated_bacteria_lookup: lookup used in the comparison grid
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
  #'
  #' result_start <- compareMetabolicContributions(
  #'   csv_start_path = "LasagnaPlots2CSVfile_myexp_PRMTscoresForStart.csv",
  #'   csv_ref_path = "LasagnaPlots2CSVfile_myexp_PRMTscoresForRef.csv",
  #'   metabolites_to_compare = c("C00124", "C00021"),
  #'   render_plots = TRUE
  #' )
  
  required_packages <- c("ggplot2", "dplyr", "RColorBrewer")
  if (show_bacteria_table) {
    required_packages <- c(required_packages, "gridExtra")
  }
  missing_packages <- required_packages[
    !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
  ]
  if (length(missing_packages)) {
    stop("Install required package(s): ",
         paste(missing_packages, collapse = ", "))
  }
  hat_suffix <- match.arg(hat_suffix, c("Start", "Traj", "Hat", "Ref"))
  ref_suffix <- match.arg(ref_suffix, c("Start", "Traj", "Hat", "Ref"))
  if (!is.null(csv_start_path) && !is.null(csv_hat_path)) {
    stop("Supply only one of `csv_start_path` and `csv_hat_path`.")
  }
  if (!is.logical(render_plots) || length(render_plots) != 1L ||
      is.na(render_plots)) {
    stop("`render_plots` must be TRUE or FALSE.")
  }
  if (!is.logical(show_bacteria_table) ||
      length(show_bacteria_table) != 1L ||
      is.na(show_bacteria_table)) {
    stop("`show_bacteria_table` must be TRUE or FALSE.")
  }
  if (show_bacteria_table &&
      (is.null(newNAMS) || is.null(names(newNAMS)))) {
    stop("To display bacteria lookup tables, `newNAMS` must be a named ",
         "character vector: names are bare taxon IDs and values are ",
         "scientific names.")
  }
  if (!is.numeric(top_n_bacteria) || length(top_n_bacteria) != 1L ||
      is.na(top_n_bacteria) || top_n_bacteria < 1 ||
      top_n_bacteria != as.integer(top_n_bacteria)) {
    stop("`top_n_bacteria` must be one positive integer.")
  }
  if (!dir.exists(output_dir) &&
      !dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)) {
    stop("Could not create `output_dir`: ", output_dir)
  }
  
  first_is_start <- !is.null(csv_start_path) ||
    (is.null(csv_hat_path) && identical(hat_suffix, "Start"))
  first_suffix <- if (first_is_start) "Start" else hat_suffix
  first_argument <- if (first_is_start) "csv_start_path" else "csv_hat_path"
  first_path <- if (first_is_start) csv_start_path else csv_hat_path
  first_group <- tolower(first_suffix)
  ref_group <- tolower(ref_suffix)
  
  first_path <- .resolve_lasagna_csv(
    first_path, csv_dir, label_text, first_suffix, first_argument
  )
  csv_ref_path <- .resolve_lasagna_csv(
    csv_ref_path, csv_dir, label_text, ref_suffix, "csv_ref_path"
  )
  
  # Read the CSV files
  cat("Reading CSV files...\n")
  first_data <- utils::read.csv(first_path, row.names = 1,
                                check.names = FALSE)
  ref_data <- utils::read.csv(csv_ref_path, row.names = 1,
                              check.names = FALSE)
  if (!nrow(first_data) || !ncol(first_data) ||
      !nrow(ref_data) || !ncol(ref_data)) {
    stop("Both input CSV files must contain row names and at least one ",
         "data row and data column.")
  }
  non_numeric_first <- !vapply(first_data, is.numeric, logical(1))
  non_numeric_ref <- !vapply(ref_data, is.numeric, logical(1))
  if (any(non_numeric_first) || any(non_numeric_ref)) {
    stop("PRMT columns must be numeric. Non-numeric columns: ",
         paste(unique(c(names(first_data)[non_numeric_first],
                        names(ref_data)[non_numeric_ref])),
               collapse = ", "))
  }
  
  cat(toupper(first_group), "data dimensions:", nrow(first_data),
      "bacteria x", ncol(first_data), "metabolites\n")
  cat("REF data dimensions:", nrow(ref_data), "bacteria x", ncol(ref_data), "metabolites\n")
  
  # Get common metabolites
  common_metabolites <- intersect(colnames(first_data), colnames(ref_data))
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
  bacteria_lookup <- list()
  composed_plot_list <- list()
  
  .make_bacteria_lookup <- function(legend_labels) {
    legend_labels <- as.character(legend_labels)
    legend_labels <- legend_labels[
      !is.na(legend_labels) & legend_labels != "Other"
    ]
    legend_labels <- unique(legend_labels)
    taxon_ids <- sub("_(hat|start|ref)$", "", legend_labels,
                     ignore.case = TRUE)
    scientific_names <- unname(as.character(newNAMS[taxon_ids]))
    missing <- is.na(scientific_names) | !nzchar(scientific_names)
    scientific_names[missing] <- "Scientific name unavailable"
    data.frame(
      Legend = legend_labels,
      Taxon_ID = taxon_ids,
      Scientific_name = scientific_names,
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
  }
  
  .make_table_grob <- function(lookup, title = "Bacteria legend lookup") {
    table_body <- gridExtra::tableGrob(
      lookup,
      rows = NULL,
      theme = gridExtra::ttheme_minimal(
        base_size = 8,
        core = list(fg_params = list(hjust = 0, x = 0.02)),
        colhead = list(fg_params = list(fontface = "bold"))
      )
    )
    title_grob <- grid::textGrob(
      title,
      x = 0,
      hjust = 0,
      gp = grid::gpar(fontface = "bold", fontsize = 10)
    )
    gridExtra::arrangeGrob(
      title_grob,
      table_body,
      ncol = 1,
      heights = grid::unit.c(
        grid::unit(0.35, "in"),
        grid::unit(0.28 * (nrow(lookup) + 1), "in")
      )
    )
  }
  
  for (metab in metabolites_to_use) {
    cat("\nProcessing metabolite:", metab, "\n")
    
    # Get data for this metabolite from both groups
    first_metab <- process_metabolite(metab, first_data, first_group)
    ref_metab <- process_metabolite(metab, ref_data, ref_group)
    
    # Combine
    combined <- rbind(first_metab, ref_metab)
    
    # For each group, identify top N bacteria
    top_bacteria_first <- first_metab |>
      dplyr::arrange(dplyr::desc(abs(Score))) |>
      utils::head(top_n_bacteria) |>
      dplyr::pull(Bacterium)
    
    top_bacteria_ref <- ref_metab |>
      dplyr::arrange(dplyr::desc(abs(Score))) |>
      utils::head(top_n_bacteria) |>
      dplyr::pull(Bacterium)
    
    # Combine top bacteria from both groups
    top_bacteria_combined <- unique(c(top_bacteria_first, top_bacteria_ref))
    
    cat("  Top bacteria (", first_group, "): ",
        length(top_bacteria_first), "\n", sep = "")
    cat("  Top bacteria (", ref_group, "): ",
        length(top_bacteria_ref), "\n", sep = "")
    cat("  Total unique top bacteria:", length(top_bacteria_combined), "\n")
    
    # Create category: top bacteria vs other
    combined$BacteriumCategory <- ifelse(
      combined$Bacterium %in% top_bacteria_combined,
      combined$Bacterium,
      "Other"
    )
    
    # Aggregate "Other" category
    combined_agg <- combined |>
      dplyr::group_by(Group, Metabolite, BacteriumCategory) |>
      dplyr::summarise(Score = sum(Score, na.rm = TRUE), .groups = "drop")
    
    # Calculate proportions within each group
    combined_agg <- combined_agg |>
      dplyr::group_by(Group) |>
      dplyr::mutate(
        TotalScore = sum(Score, na.rm = TRUE),
        Proportion = ifelse(TotalScore == 0, 0, Score / TotalScore * 100)
      ) |>
      dplyr::ungroup()
    
    # Order bacteria by average contribution
    bacteria_order <- combined_agg |>
      dplyr::group_by(BacteriumCategory) |>
      dplyr::summarise(AvgScore = mean(abs(Score), na.rm = TRUE),
                       .groups = "drop") |>
      dplyr::arrange(dplyr::desc(AvgScore)) |>
      dplyr::pull(BacteriumCategory)
    
    combined_agg$BacteriumCategory <- factor(
      combined_agg$BacteriumCategory,
      levels = bacteria_order
    )
    
    # Store results
    all_results[[metab]] <- combined_agg
    
    # Create color palette
    n_bacteria <- length(unique(combined_agg$BacteriumCategory))
    if (n_bacteria == 1L) {
      colors <- "#8DD3C7"
    } else if (n_bacteria <= 12) {
      colors <- RColorBrewer::brewer.pal(max(3, n_bacteria), "Set3")[
        seq_len(n_bacteria)
      ]
    } else {
      colors <- grDevices::colorRampPalette(
        RColorBrewer::brewer.pal(12, "Set3")
      )(n_bacteria)
    }
    
    # Make "Other" grey if present
    if ("Other" %in% bacteria_order) {
      names(colors) <- bacteria_order
      colors["Other"] <- "grey80"
    }
    
    # Create stacked barplot
    p <- ggplot2::ggplot(
      combined_agg,
      ggplot2::aes(x = Group, y = Score, fill = BacteriumCategory)
    ) +
      ggplot2::geom_bar(stat = "identity", color = "black", linewidth = 0.3) +
      ggplot2::scale_fill_manual(values = colors) +
      ggplot2::labs(
        title = paste("Metabolite:", metab),
        subtitle = paste("Top", top_n_bacteria, "bacteria by contribution"),
        x = "Bacterial Group",
        y = ifelse(use_absolute_values, 
                   "Absolute PRMT Score", 
                   "PRMT Score"),
        fill = "Bacterium"
      ) +
      ggplot2::theme_minimal(base_size = 14) +
      ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold", size = 16),
        axis.text.x = ggplot2::element_text(size = 12, face = "bold"),
        legend.position = "right",
        legend.text = ggplot2::element_text(size = 8),
        legend.key.size = grid::unit(0.4, "cm"),
        panel.grid.major.x = ggplot2::element_blank()
      )
    
    # Add percentage labels
    p <- p + ggplot2::geom_text(
      ggplot2::aes(label = ifelse(Proportion > 5,
                                  sprintf("%.1f%%", Proportion), 
                                  "")),
      position = ggplot2::position_stack(vjust = 0.5),
      size = 3,
      color = "black"
    )
    
    plot_list[[metab]] <- p
    if (show_bacteria_table) {
      lookup <- .make_bacteria_lookup(bacteria_order)
      bacteria_lookup[[metab]] <- lookup
      table_grob <- .make_table_grob(
        lookup,
        paste("Bacteria legend lookup —", metab)
      )
      composed_plot_list[[metab]] <- gridExtra::arrangeGrob(
        p,
        table_grob,
        ncol = 1,
        heights = grid::unit.c(
          grid::unit(3.5, "in"),
          grid::unit(0.35 + 0.28 * (nrow(lookup) + 1), "in")
        )
      )
    } else {
      composed_plot_list[[metab]] <- p
    }
  }
  
  # Combine all results
  summary_df <- do.call(rbind, all_results)
  
  # Save plots to PDF
  pdf_filename <- file.path(
    output_dir, paste0(output_prefix, "_stacked_barplots.pdf")
  )
  pdf_height <- if (show_bacteria_table) 12 else 8
  grDevices::pdf(pdf_filename, width = 12, height = pdf_height)
  
  for (metab in names(plot_list)) {
    if (show_bacteria_table) {
      grid::grid.newpage()
      grid::grid.draw(composed_plot_list[[metab]])
    } else {
      print(plot_list[[metab]])
    }
  }
  
  grDevices::dev.off()
  cat("\n✓ Plots saved to:", pdf_filename, "\n")
  
  # Also create a summary comparison plot (all metabolites side by side)
  make_grid <- length(metabolites_to_use) > 1 &&
    length(metabolites_to_use) <= 8
  if (make_grid && requireNamespace("gridExtra", quietly = TRUE)) {
    pdf_comparison <- file.path(
      output_dir, paste0(output_prefix, "_comparison_grid.pdf")
    )
    grDevices::pdf(pdf_comparison, width = 20,
                   height = if (show_bacteria_table) 15 else 12)
    
    n_plots <- length(plot_list)
    if (show_bacteria_table) {
      consolidated_lookup <- unique(do.call(rbind, bacteria_lookup))
      rownames(consolidated_lookup) <- NULL
      consolidated_table <- .make_table_grob(
        consolidated_lookup,
        "Bacteria legend lookup — all displayed metabolites"
      )
      n_cols <- if (n_plots == 3L) 2L else ceiling(sqrt(n_plots + 1L))
      n_cells <- ceiling((n_plots + 1L) / n_cols) * n_cols
      padding <- replicate(
        n_cells - n_plots - 1L,
        grid::nullGrob(),
        simplify = FALSE
      )
      grid_items <- c(plot_list, padding, list(consolidated_table))
    } else {
      consolidated_lookup <- NULL
      n_cols <- ceiling(sqrt(n_plots))
      grid_items <- plot_list
    }
    
    do.call(gridExtra::grid.arrange, c(grid_items, ncol = n_cols))
    
    grDevices::dev.off()
    cat("✓ Comparison grid saved to:", pdf_comparison, "\n")
  } else if (make_grid) {
    message("Package 'gridExtra' is unavailable: skipping the optional ",
            "comparison-grid PDF. Individual plots are still produced.")
  }
  
  # Export summary table
  csv_summary <- file.path(
    output_dir, paste0(output_prefix, "_summary.csv")
  )
  utils::write.csv(summary_df, csv_summary, row.names = FALSE)
  cat("✓ Summary data saved to:", csv_summary, "\n")
  
  # Print summary statistics
  cat("\n=== SUMMARY STATISTICS ===\n")
  for (metab in metabolites_to_use) {
    metab_data <- summary_df[summary_df$Metabolite == metab, ]
    
    total_first <- sum(
      metab_data$Score[metab_data$Group == first_group], na.rm = TRUE
    )
    total_ref <- sum(
      metab_data$Score[metab_data$Group == ref_group], na.rm = TRUE
    )
    
    cat("\nMetabolite:", metab, "\n")
    cat("  Total contribution (", first_group, "): ",
        round(total_first, 2), "\n", sep = "")
    cat("  Total contribution (", ref_group, "): ",
        round(total_ref, 2), "\n", sep = "")
    ratio <- if (total_ref == 0) NA_real_ else total_first / total_ref
    cat("  Ratio (", first_group, "/", ref_group, "): ",
        round(ratio, 2), "\n", sep = "")
  }
  
  if (render_plots) {
    for (plot_object in composed_plot_list) {
      if (show_bacteria_table) {
        grid::grid.newpage()
        grid::grid.draw(plot_object)
      } else {
        print(plot_object)
      }
    }
  }
  
  return(list(
    summary_data = summary_df,
    plots = plot_list,
    composed_plots = composed_plot_list,
    bacteria_lookup = bacteria_lookup,
    consolidated_bacteria_lookup =
      if (exists("consolidated_lookup", inherits = FALSE))
        consolidated_lookup
    else NULL,
    input_files = stats::setNames(
      c(first_path, csv_ref_path), c(first_group, ref_group)
    ),
    output_files = c(
      stacked_barplots = normalizePath(pdf_filename, winslash = "/",
                                       mustWork = FALSE),
      comparison_grid = if (exists("pdf_comparison", inherits = FALSE))
        normalizePath(pdf_comparison, winslash = "/", mustWork = FALSE)
      else NA_character_,
      summary = normalizePath(csv_summary, winslash = "/", mustWork = FALSE)
    )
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
