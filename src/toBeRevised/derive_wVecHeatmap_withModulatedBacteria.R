#' Derive Weight Vector Heatmap with Modulated Bacteria
#'
#' This function processes a result object from microbiome analysis to generate
#' a heatmap of relative abundance changes and identify bacteria that undergo
#' significant changes in relative abundance.
#'
#' @param result An R object containing:
#'   - wHat: Estimated weight vector
#'   - wStart: Starting weight vector
#'   - wRef: Reference weight vector
#'   - xtrs: Additional features/taxa
#' @param element_name Character string for naming the output (e.g., "hea7_pat19")
#' @param newNAMS Named vector mapping NCBI taxon IDs to scientific names
#' @param threshold Numeric threshold for detecting modulated bacteria (default: 3.5)
#' @param output_pdf Logical, whether to save PDF output (default: TRUE)
#' @param pdf_width_base Base width for PDF (default: 4)
#' @param pdf_height_base Base height for PDF (default: 6)
#' @param export_distance_table Logical, whether to export distance summary CSV (default: TRUE)
#' @param output_dir Directory for CSV output (default: "./predErrUp20Percent/")
#' @param top_n Number of top bacteria to extract for each comparison (default: 3)
#'
#' @return A list containing:
#'   - modulated_bacteria: Character vector of NCBI taxon IDs showing significant changes
#'   - heatmap_data: Data frame used for heatmap plotting
#'   - heatmap_object: The ComplexHeatmap object (if output_pdf = FALSE)
#'   - distance_table: Data frame with distances and subgroup annotations (if export_distance_table = TRUE)
#'   - top_bacteria: List of top N bacteria for each pairwise comparison (if export_distance_table = TRUE)
#'
#' @import ComplexHeatmap
#' @import circlize
#' @import RColorBrewer
#' @import grid
#'
#' @examples
#' \dontrun{
#' load("path/to/result.RData")
#' output <- derive_wVecHeatmap_withModulatedBacteria(
#'   result = result,
#'   element_name = "hea7_pat19",
#'   newNAMS = scientific_names_vector
#' )
#' modulated_bacteria <- output$modulated_bacteria
#' }
#'
#' @export
derive_wVecHeatmap_withModulatedBacteria <- function(
    result,
    element_name,
    newNAMS,
    threshold = 3.5,
    output_pdf = TRUE,
    pdf_width_base = 4,
    pdf_height_base = 6,
    export_distance_table = TRUE,
    output_dir = "./",
    top_n = 3
) {
  
  # Load required libraries
  require(ComplexHeatmap)
  require(circlize)
  require(RColorBrewer)
  require(grid)
  require(dplyr)
  require(tibble)
  
  # ============================================================================
  # 1. Extract and prepare weight vectors
  # ============================================================================
  
  wHatRevB <- as.vector(result$wHat)
  names(wHatRevB) <- names(result$wHat)
  
  wStart <- result$wStart
  hat_xtrs <- result$xtrs
  
  # Update wStart with additional features
  wstart.updated <- c(as.vector(wStart), rep(0, length(hat_xtrs)))
  names(wstart.updated) <- c(names(wStart), hat_xtrs)
  
  # Create reference data frame
  wRef.df <- data.frame(wRef = result$wRef)
  rownames(wRef.df) <- names(result$wRef)
  
  # Merge all weight vectors
  tmp1 <- merge(
    wRef.df,
    cbind(wstart.updated[names(wHatRevB)], wHatRevB),
    by = "row.names",
    all = TRUE
  )
  
  tmp2 <- tmp1[, -1]
  rownames(tmp2) <- tmp1[, 1]
  tmp2[is.na(tmp2)] <- 0  # Fill missing values with zero
  
  # Rename columns for clarity
  colnames(tmp2) <- c("wRef", "wStart", "wHatRevB")
  
  # ============================================================================
  # 2. Compute differences to identify modulated bacteria
  # ============================================================================
  
  diff1 <- abs(tmp2[, "wHatRevB"] - tmp2[, "wStart"])  # wHatRevB - wStart
  diff2 <- abs(tmp2[, "wHatRevB"] - tmp2[, "wRef"])    # wHatRevB - wRef
  diff3 <- abs(tmp2[, "wRef"] - tmp2[, "wStart"])       # wRef - wStart
  
  diff_matrix <- cbind(diff1, diff2, diff3)
  
  # ============================================================================
  # 3. Define color palette
  # ============================================================================
  
  color.palette <- c(
    colorRampPalette(
      c("#F8F8F8", "snow3", "lightblue1", "yellow", 
        "orange", "firebrick1", "violetred1", "magenta")
    )(n = 12)
  )
  
  f1_global <- colorRamp2(
    c(0, 0.01, 0.1, 1, 10, 20, 30, 40, 50, 60, 80, 100),
    color.palette
  )
  
  # ============================================================================
  # 4. Identify bacteria with changes above threshold
  # ============================================================================
  
  # Bacteria with at least one difference > threshold
  modulated_idx <- which(apply(diff_matrix > threshold, 1, sum) > 0)
  
  # Extract NCBI taxon IDs of modulated bacteria
  modulated_bacteria <- rownames(tmp2)[modulated_idx]
  
  # Subset data for heatmap
  toHeatMap <- tmp2[modulated_idx, , drop = FALSE]
  
  # ============================================================================
  # 5. Prepare heatmap data
  # ============================================================================
  
  # Replace zeros with NA for better visualization
  toHeatMapBis <- toHeatMap
  toHeatMapBis[toHeatMap == 0] <- NA
  
  # Rename columns
  colnames(toHeatMapBis) <- c("wRef", "wStart", "wHat")
  
  # Hierarchical clustering of rows
  if (nrow(toHeatMapBis) > 1) {
    clust_rows <- hclust(dist(toHeatMap))
    row_order <- clust_rows$order
  } else {
    row_order <- 1
  }
  
  # Add scientific names to row names
  rownames(toHeatMapBis) <- paste(
    rownames(toHeatMap),
    "_",
    newNAMS[rownames(toHeatMap)],
    sep = ""
  )
  
  # ============================================================================
  # 6. Create heatmap
  # ============================================================================
  
  # Set heatmap options
  ht_opt(
    heatmap_row_names_gp = gpar(fontface = "italic", fontsize = 5.5),
    heatmap_column_names_gp = gpar(fontsize = 5.0, rot = 45)
  )
  
  # Create heatmap object
  ht <- Heatmap(
    as.matrix(toHeatMapBis[row_order, c("wStart", "wHat", "wRef")]),
    name = "Rel. abu. values",
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    na_col = "white",
    col = f1_global,
    column_title = element_name
  )
  
  # ============================================================================
  # 7. Output heatmap
  # ============================================================================
  
  if (output_pdf) {
    # Calculate dynamic PDF dimensions based on number of bacteria
    pdf_width <- pdf_width_base + nrow(toHeatMapBis) / 100
    pdf_height <- pdf_height_base + nrow(toHeatMapBis) / 200
    
    # Save to PDF
    fn <- paste0("wVecHeatmapScientName_", element_name, ".pdf")
    pdf(fn, width = pdf_width, height = pdf_height)
    draw(ht)
    dev.off()
    
    cat("Heatmap saved:", fn, "\n")
    cat("Number of modulated bacteria:", length(modulated_bacteria), "\n")
  }
  
  # ============================================================================
  # 8. Generate distance summary table with subgroup annotations (optional)
  # ============================================================================
  
  distance_table <- NULL
  top_bacteria <- NULL
  
  if (export_distance_table) {
    
    # Create output directory if it doesn't exist
    if (!dir.exists(output_dir)) {
      dir.create(output_dir, recursive = TRUE)
      cat("Created output directory:", output_dir, "\n")
    }
    
    # USE FULL DATA (tmp2) instead of just modulated bacteria (toHeatMapBis)
    # This includes ALL bacteria, not just those above the threshold
    full_data <- tmp2
    colnames(full_data) <- c("wRef", "wStart", "wHat")
    
    # Add scientific names to rownames
    rownames(full_data) <- paste(
      rownames(tmp2),
      "_",
      newNAMS[rownames(tmp2)],
      sep = ""
    )
    
    # Convert to tibble with bacteria as column
    totbl <- full_data %>%
      tibble::rownames_to_column("bacteria")
    
    # Calculate pairwise distances
    tmp3_df <- data.frame(
      bacteria = totbl$bacteria,
      distance_what_wstart = abs(totbl$wHat - totbl$wStart),
      distance_what_wref   = abs(totbl$wHat - totbl$wRef),
      distance_wref_wstart = abs(totbl$wRef - totbl$wStart)
    )
    
    # Join distances with original data
    dist_Wvec_tbl <- totbl %>%
      left_join(tmp3_df, by = "bacteria")
    
    # ========================================================================
    # Add subgroup annotations from result object
    # ========================================================================
    
    # Extract NCBI taxon IDs from bacteria names (before the "_" separator)
    taxon_ids <- sapply(strsplit(dist_Wvec_tbl$bacteria, "_"), `[`, 1)
    
    # Initialize subgroup column
    dist_Wvec_tbl$subgroup <- NA_character_
    
    # Assign subgroups based on result object slots
    if (!is.null(result$shrd) && length(result$shrd) > 0) {
      dist_Wvec_tbl$subgroup[taxon_ids %in% result$shrd] <- "shared"
    }
    
    if (!is.null(result$case.spcfc) && length(result$case.spcfc) > 0) {
      dist_Wvec_tbl$subgroup[taxon_ids %in% result$case.spcfc] <- "case_specific"
    }
    
    if (!is.null(result$ref.spcfc) && length(result$ref.spcfc) > 0) {
      dist_Wvec_tbl$subgroup[taxon_ids %in% result$ref.spcfc] <- "ref_specific"
    }
    
    if (!is.null(result$xtrs) && length(result$xtrs) > 0) {
      dist_Wvec_tbl$subgroup[taxon_ids %in% result$xtrs] <- "xtrs"
    }
    
    # Reorder columns to put subgroup after bacteria
    col_order <- c("bacteria", "subgroup", setdiff(names(dist_Wvec_tbl), c("bacteria", "subgroup")))
    dist_Wvec_tbl <- dist_Wvec_tbl[, col_order]
    
    # Export to CSV
    dist_Wvec_csv_filename <- paste0(
      output_dir, 
      "relAbu_distanceSummary_allPairs_", 
      element_name, 
      ".csv"
    )
    write.csv(dist_Wvec_tbl, dist_Wvec_csv_filename, row.names = FALSE)
    cat("Distance summary table saved:", dist_Wvec_csv_filename, "\n")
    cat("  Total bacteria in CSV:", nrow(dist_Wvec_tbl), "\n")
    cat("  Modulated bacteria (threshold >", threshold, "):", length(modulated_bacteria), "\n")
    
    # ========================================================================
    # Extract top N bacteria for each pairwise comparison
    # ========================================================================
    
    top_bacteria <- list(
      what_vs_wstart = dist_Wvec_tbl %>%
        arrange(desc(distance_what_wstart)) %>%
        slice_head(n = top_n) %>%
        pull(bacteria),
      
      what_vs_wref = dist_Wvec_tbl %>%
        arrange(desc(distance_what_wref)) %>%
        slice_head(n = top_n) %>%
        pull(bacteria),
      
      wref_vs_wstart = dist_Wvec_tbl %>%
        arrange(desc(distance_wref_wstart)) %>%
        slice_head(n = top_n) %>%
        pull(bacteria)
    )
    
    # Store the table for return
    distance_table <- dist_Wvec_tbl
    
    cat("\nTop", top_n, "bacteria by distance:\n")
    cat("  wHat vs wStart:", paste(top_bacteria$what_vs_wstart, collapse = ", "), "\n")
    cat("  wHat vs wRef:", paste(top_bacteria$what_vs_wref, collapse = ", "), "\n")
    cat("  wRef vs wStart:", paste(top_bacteria$wref_vs_wstart, collapse = ", "), "\n")
  }
  
  # ============================================================================
  # 9. Return results
  # ============================================================================
  
  output_list <- list(
    modulated_bacteria = modulated_bacteria,
    heatmap_data = toHeatMapBis,
    heatmap_object = ht,
    n_modulated = length(modulated_bacteria)
  )
  
  # Add distance-related outputs if generated
  if (!is.null(distance_table)) {
    output_list$distance_table <- distance_table
    output_list$top_bacteria <- top_bacteria
  }
  
  return(output_list)
}
