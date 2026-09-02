#' Derive Weight Vector Heatmap with Modulated Bacteria
#'
#' Processes a single individual's result object from microbiome analysis to
#' generate a heatmap of relative abundance changes (wRef / wStart / wHat),
#' identify bacteria that change significantly (the "modulated" set), and
#' optionally add a second, single-column heatmap showing the weights the
#' algorithm assigned to the extra ("xtrs") features it introduced.
#'
#' This function is designed to be called once per individual. Cohort-level
#' batching (looping this call over many samples) is intentionally left to
#' an external wrapper, since that concern is separate from how a single
#' individual's heatmap is built.
#'
#' @param result An R object containing:
#'   - wHat: Estimated weight vector
#'   - wStart: Starting weight vector
#'   - wRef: Reference weight vector
#'   - xtrs: Character vector of NCBI taxon IDs for extra features the
#'       algorithm was allowed to introduce on top of wStart
#'   - shrd, case.spcfc, ref.spcfc (optional): subgroup taxon ID vectors,
#'       only used when export_distance_table = TRUE
#' @param element_name Character string for naming the output (e.g., "hea7_pat19")
#' @param newNAMS Named vector mapping NCBI taxon IDs to scientific names
#' @param threshold Numeric threshold for detecting modulated bacteria (default: 3.5)
#' @param add_xtrs_panel Logical (default: FALSE). If TRUE, also builds a
#'   second, single-column heatmap (saved as its own PDF file) showing the
#'   wHat weight the algorithm assigned to EVERY taxon in result$xtrs
#'   (unfiltered). This is meant as a diagnostic/exploration view for the
#'   tool's user, not a manuscript figure -- see bottomAnnotationXtras for
#'   a compact, publication-oriented alternative. When TRUE, percentage
#'   labels are also drawn on cells (both heatmaps) for values above
#'   percent_label_min, so the user can read the numbers directly off the plot.
#' @param bottomAnnotationXtras Logical (default: FALSE). If TRUE, appends
#'   the xtrs taxa whose wHat weight exceeds xtrs_threshold as extra rows
#'   at the bottom of the MAIN heatmap (same PDF, same 3 columns), visually
#'   separated from the modulated bacteria by a labeled row split. This is
#'   the compact, figure-count-friendly option: unlike add_xtrs_panel, it
#'   doesn't produce a second file, and it only surfaces the xtrs taxa that
#'   clear xtrs_threshold rather than all of them. add_xtrs_panel and
#'   bottomAnnotationXtras are independent and can both be TRUE at once.
#' @param xtrs_threshold Numeric (default: 0.1). Minimum wHat value for an
#'   xtrs taxon to be appended when bottomAnnotationXtras = TRUE. Deliberately
#'   much lower than `threshold`, since the algorithm rarely assigns a large
#'   weight to a feature it introduced on top of wStart -- using the same
#'   cutoff as `threshold` for these would filter out virtually all of them,
#'   while lowering `threshold` itself for every taxon would balloon the main
#'   heatmap.
#' @param percent_label_min Numeric (default: 1). Minimum cell value (in the
#'   same percentage units as the data) for which a text label is drawn when
#'   add_xtrs_panel or bottomAnnotationXtras is TRUE. Cells at or below this
#'   value are left unlabeled to avoid clutter. When bottomAnnotationXtras =
#'   TRUE, the effective cutoff used is min(percent_label_min, xtrs_threshold),
#'   so that any appended extra row is also labeled (otherwise a row could be
#'   included by xtrs_threshold but shown with no number on it).
#' @param row_height_mm Numeric (default: NULL). If provided, fixes each row's
#'   height at this many millimeters, so the heatmap body's total height is
#'   nrow * row_height_mm regardless of the figure/PDF canvas size -- this is
#'   the direct control for compactness. When NULL (the default), rows simply
#'   stretch or shrink to fill whatever height the canvas (pdf_height_base or
#'   a Quarto chunk's fig-height) provides, divided evenly across all rows.
#'   Applies to both the main heatmap and, when built, the standalone xtrs
#'   panel. A reasonable starting point for a compact figure is 3-4mm; when
#'   set, make sure fig-height/pdf height is generous enough to also fit the
#'   column title and legend (roughly total_row_height_in_inches + 1).
#' @param output_pdf Logical, whether to save PDF output (default: TRUE)
#' @param pdf_width_base Base width for PDF (default: 4)
#' @param pdf_height_base Base height for PDF (default: 6)
#' @param export_distance_table Logical, whether to export distance summary CSV (default: TRUE)
#' @param output_dir Directory for CSV output (default: "./")
#' @param top_n Number of top bacteria to extract for each comparison (default: 3)
#'
#' @return A list containing:
#'   - modulated_bacteria: Character vector of NCBI taxon IDs showing significant changes
#'   - heatmap_data: Data frame used for the main heatmap
#'   - heatmap_object: The ComplexHeatmap object for the main heatmap (includes
#'       the appended xtrs rows when bottomAnnotationXtras = TRUE)
#'   - main_pdf_file: path to the main heatmap's PDF (NULL if output_pdf = FALSE)
#'   - xtrs_bottom_rows: character vector of xtrs taxon IDs appended to the
#'       bottom of the main heatmap (only present when bottomAnnotationXtras = TRUE;
#'       character(0) if none cleared xtrs_threshold)
#'   - xtrs_data / xtrs_heatmap_object / xtrs_pdf_file: the standalone extra
#'       panel's data, ComplexHeatmap object, and PDF path (only present when
#'       add_xtrs_panel = TRUE; written as its own separate PDF file, e.g.
#'       "..._xtrs.pdf")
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
#'   newNAMS = scientific_names_vector,
#'   add_xtrs_panel = TRUE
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
    add_xtrs_panel = FALSE,
    bottomAnnotationXtras = FALSE,
    xtrs_threshold = 0.1,
    percent_label_min = 1,
    row_height_mm = NULL,
    output_pdf = TRUE,
    pdf_width_base = 4,
    pdf_height_base = 6,
    export_distance_table = TRUE,
    output_dir = "./",
    top_n = 3,
    
    #save_png             = TRUE,
    #png_dpi              = 300,
    fig_dir              = "FIGS"
) {
  
  stopifnot(is.list(result))
  require(ComplexHeatmap)
  require(circlize)
  require(RColorBrewer)
  require(grid)
  require(dplyr)
  require(tibble)
  
  # ============================================================================
  # 1. Prepare the merged weight matrix (wRef, wStart, wHat) for every taxon
  # ============================================================================
  
  tmp2 <- .prepare_weight_matrix(result)
  
  # ============================================================================
  # 2. Compute differences and identify modulated bacteria
  # ============================================================================
  
  diff_matrix <- .compute_diff_matrix(tmp2)
  modulated_idx <- which(apply(diff_matrix > threshold, 1, sum) > 0)
  modulated_bacteria <- rownames(tmp2)[modulated_idx]
  toHeatMap <- tmp2[modulated_idx, , drop = FALSE]
  
  # ============================================================================
  # 3. Shared color scale for all panels
  # ============================================================================
  
  f1_global <- .build_color_scale()
  
  # ============================================================================
  # 4. Prepare the main heatmap matrix (wStart, wHat, wRef), and optionally
  #    append a filtered block of xtrs rows at the bottom (bottomAnnotationXtras)
  # ============================================================================
  
  main_prepped <- .prepare_display_matrix(toHeatMap, newNAMS, sort_by = "hclust")
  main_matrix <- main_prepped$matrix[, c("wStart", "wHat", "wRef")]
  
  xtrs_bottom_ids <- NULL
  combined_matrix <- main_matrix
  row_groups <- NULL
  
  if (isTRUE(bottomAnnotationXtras)) {
    xtrs_bottom <- .prepare_xtrs_bottom_rows(result, tmp2, newNAMS, xtrs_threshold)
    xtrs_bottom_ids <- xtrs_bottom$ids
    
    if (!is.null(xtrs_bottom$matrix) && nrow(xtrs_bottom$matrix) > 0) {
      combined_matrix <- rbind(
        main_matrix,
        xtrs_bottom$matrix[, c("wStart", "wHat", "wRef")]
      )
      row_groups <- factor(
        c(rep("Modulated bacteria", nrow(main_matrix)),
          rep(paste0("Selected extras (wHat > ", xtrs_threshold, ")"), nrow(xtrs_bottom$matrix))),
        levels = c("Modulated bacteria", paste0("Selected extras (wHat > ", xtrs_threshold, ")"))
      )
    } else {
      message(
        "bottomAnnotationXtras = TRUE, but no xtrs taxa cleared xtrs_threshold = ",
        xtrs_threshold, "; nothing appended."
      )
    }
  }
  
  # Whenever an appended block exists, the label cutoff should be at least as
  # low as xtrs_threshold, or an included row could end up with no number on it.
  effective_label_min <- if (!is.null(row_groups)) {
    min(percent_label_min, xtrs_threshold)
  } else {
    percent_label_min
  }
  
  ht_opt(
    heatmap_row_names_gp = gpar(fontface = "italic", fontsize = 5.5),
    heatmap_column_names_gp = gpar(fontsize = 5.0, rot = 45)
  )
  
  ht_main <- .build_relabu_heatmap(
    mat = combined_matrix,
    name = "Rel. abu. values",
    column_title = element_name,
    col_fun = f1_global,
    show_labels = add_xtrs_panel || bottomAnnotationXtras,
    label_min = effective_label_min,
    row_split = row_groups,
    row_height_mm = row_height_mm
  )
  
  # ============================================================================
  # 5. Optional: single-column standalone panel showing EVERY xtrs taxon and
  #    its wHat weight, unfiltered -- a diagnostic view, not a paper figure
  # ============================================================================
  
  xtrs_data <- NULL
  ht_xtrs <- NULL
  
  if (isTRUE(add_xtrs_panel)) {
    xtrs_data <- .prepare_xtrs_panel_data(result, tmp2, newNAMS)
    
    ht_xtrs <- .build_relabu_heatmap(
      mat = xtrs_data$matrix,
      name = "wHat (xtrs)",
      column_title = "Selected",
      col_fun = f1_global,
      show_labels = TRUE,
      label_min = percent_label_min,
      show_heatmap_legend = TRUE,  # standalone PDF now, so it needs its own legend
      heatmap_width = unit(2, "cm"),  # fixed cell width so the single column
      # never gets squeezed down to a sliver
      row_height_mm = row_height_mm
    )
  }
  
  # ============================================================================
  # 6. Output heatmap(s) -- one PDF per panel
  # ============================================================================
  
  main_pdf_file <- NULL
  xtrs_pdf_file <- NULL
  
  if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)
  base_fn <- file.path(fig_dir, paste0("wVecHeatmapScientName_", element_name, ".pdf"))
  
  
  
  if (output_pdf) {
    pdf_width <- pdf_width_base + nrow(combined_matrix) / 100
    pdf_height <- pdf_height_base + nrow(combined_matrix) / 200
    
    #main_pdf_file <- paste0("wVecHeatmapScientName_", element_name, ".pdf")
    pdf(base_fn, width = pdf_width, height = pdf_height)
    draw(ht_main)
    dev.off()
    
    cat("Heatmap saved:", main_pdf_file, "\n")
    cat("Number of modulated bacteria:", length(modulated_bacteria), "\n")
    if (!is.null(row_groups)) {
      cat("Number of xtrs rows appended at bottom:", length(xtrs_bottom_ids), "\n")
    }
    
    if (!is.null(ht_xtrs)) {
      # Width must NOT scale with the number of rows -- for a single-column
      # panel, width only needs to fit the row-name labels, the (fixed-width)
      # heatmap column, and the legend. Scaling it by nrow (as the main
      # heatmap does) was squeezing the column down to nothing.
      longest_label <- if (nrow(xtrs_data$matrix) > 0) {
        max(nchar(rownames(xtrs_data$matrix)))
      } else {
        10
      }
      xtrs_pdf_width <- 2.5 + longest_label * 0.045
      xtrs_pdf_height <- pdf_height_base + nrow(xtrs_data$matrix) / 150
      
      xtrs_pdf_file <- paste0("wVecHeatmapScientName_", element_name, "_xtrs.pdf")
      pdf(xtrs_pdf_file, width = xtrs_pdf_width, height = xtrs_pdf_height)
      draw(ht_xtrs)
      dev.off()
      
      cat("xtrs panel saved:", xtrs_pdf_file, "\n")
      cat("Number of xtrs bacteria shown:", nrow(xtrs_data$matrix), "\n")
    }
  }
  
  #out_width  <- 16
  #out_height <- 16
  
  #if (save_png) {
   # ggsave(paste0(base_fn, ".png"), plot = p, width = out_width, height = out_height, units = "in", dpi = png_dpi, device = "png")
  #}
  
  
  # ============================================================================
  # 7. Distance summary table with subgroup annotations (optional)
  # ============================================================================
  
  distance_table <- NULL
  top_bacteria <- NULL
  
  if (export_distance_table) {
    dt <- .build_distance_table(
      tmp2 = tmp2,
      newNAMS = newNAMS,
      result = result,
      element_name = element_name,
      output_dir = output_dir,
      top_n = top_n,
      modulated_bacteria = modulated_bacteria,
      threshold = threshold
    )
    distance_table <- dt$distance_table
    top_bacteria <- dt$top_bacteria
  }
  
  # ============================================================================
  # 8. Return results
  # ============================================================================
  
  output_list <- list(
    modulated_bacteria = modulated_bacteria,
    heatmap_data = combined_matrix,
    heatmap_object = ht_main,
    main_pdf_file = main_pdf_file,  # NULL if output_pdf = FALSE
    n_modulated = length(modulated_bacteria)
  )
  
  if (isTRUE(bottomAnnotationXtras)) {
    output_list$xtrs_bottom_rows <- xtrs_bottom_ids  # character(0) if none cleared xtrs_threshold
  }
  
  if (!is.null(xtrs_data)) {
    output_list$xtrs_data <- xtrs_data$matrix
    output_list$xtrs_heatmap_object <- ht_xtrs
    output_list$xtrs_pdf_file <- xtrs_pdf_file  # NULL if output_pdf = FALSE
  }
  
  if (!is.null(distance_table)) {
    output_list$distance_table <- distance_table
    output_list$top_bacteria <- top_bacteria
  }
  
  return(output_list)
}


# ================================================================================
# Internal helpers (not exported)
# ================================================================================

#' @keywords internal
.prepare_weight_matrix <- function(result) {
  
  wHatRevB <- as.vector(result$wHat)
  names(wHatRevB) <- names(result$wHat)
  
  wStart <- result$wStart
  hat_xtrs <- result$xtrs
  
  # Extend wStart with the extra ("xtrs") features, initialised at 0
  wstart.updated <- c(as.vector(wStart), rep(0, length(hat_xtrs)))
  names(wstart.updated) <- c(names(wStart), hat_xtrs)
  
  wRef.df <- data.frame(wRef = result$wRef)
  rownames(wRef.df) <- names(result$wRef)
  
  tmp1 <- merge(
    wRef.df,
    cbind(wstart.updated[names(wHatRevB)], wHatRevB),
    by = "row.names",
    all = TRUE
  )
  
  tmp2 <- tmp1[, -1]
  rownames(tmp2) <- tmp1[, 1]
  tmp2[is.na(tmp2)] <- 0
  colnames(tmp2) <- c("wRef", "wStart", "wHat")
  
  tmp2
}

#' @keywords internal
.compute_diff_matrix <- function(tmp2) {
  diff1 <- abs(tmp2[, "wHat"] - tmp2[, "wStart"])
  diff2 <- abs(tmp2[, "wHat"] - tmp2[, "wRef"])
  diff3 <- abs(tmp2[, "wRef"] - tmp2[, "wStart"])
  cbind(diff1, diff2, diff3)
}

#' @keywords internal
.build_color_scale <- function() {
  color.palette <- colorRampPalette(
    c("#F8F8F8", "snow3", "lightblue1", "yellow",
      "orange", "firebrick1", "violetred1", "magenta")
  )(n = 12)
  
  colorRamp2(
    c(0, 0.01, 0.1, 1, 10, 20, 30, 40, 50, 60, 80, 100),
    color.palette
  )
}

#' Build the display matrix (0 -> NA, scientific-name rownames) for a set of
#' taxa, optionally ordering rows by hierarchical clustering.
#' @keywords internal
.prepare_display_matrix <- function(mat_raw, newNAMS, sort_by = c("hclust", "none")) {
  sort_by <- match.arg(sort_by)
  
  toHeatMapBis <- mat_raw
  toHeatMapBis[mat_raw == 0] <- NA
  
  if (sort_by == "hclust" && nrow(mat_raw) > 1) {
    row_order <- hclust(dist(mat_raw))$order
  } else {
    row_order <- seq_len(nrow(mat_raw))
  }
  
  toHeatMapBis <- toHeatMapBis[row_order, , drop = FALSE]
  
  rownames(toHeatMapBis) <- paste0(
    rownames(toHeatMapBis), "_", newNAMS[rownames(toHeatMapBis)]
  )
  
  list(matrix = toHeatMapBis, row_order = row_order)
}

#' Build the single-column "xtrs" panel: for each taxon in result$xtrs, look
#' up the wHat weight the algorithm assigned it (0 if it was dropped),
#' ordered by weight (largest first).
#' @keywords internal
.prepare_xtrs_panel_data <- function(result, tmp2, newNAMS) {
  xtrs_ids <- as.character(result$xtrs)
  
  missing_ids <- setdiff(xtrs_ids, rownames(tmp2))
  if (length(missing_ids) > 0) {
    warning(
      length(missing_ids),
      " xtrs taxon ID(s) were not found in the weight matrix and will be shown as 0: ",
      paste(missing_ids, collapse = ", ")
    )
  }
  
  wHat_xtrs <- setNames(rep(0, length(xtrs_ids)), xtrs_ids)
  present <- intersect(xtrs_ids, rownames(tmp2))
  wHat_xtrs[present] <- tmp2[present, "wHat"]
  
  wHat_xtrs <- sort(wHat_xtrs, decreasing = TRUE)
  
  mat_raw <- matrix(wHat_xtrs, ncol = 1, dimnames = list(names(wHat_xtrs), "wHat"))
  
  display <- mat_raw
  display[mat_raw == 0] <- NA
  rownames(display) <- paste0(rownames(display), "_", newNAMS[rownames(display)])
  
  list(matrix = display, raw = mat_raw)
}

#' Build the filtered block of xtrs rows to append at the bottom of the main
#' heatmap: only taxa in result$xtrs whose wHat weight exceeds xtrs_threshold,
#' with the same 3 columns (wRef, wStart, wHat) as the main heatmap so the
#' two blocks can be rbind()-ed together, sorted by weight (largest first).
#' @keywords internal
.prepare_xtrs_bottom_rows <- function(result, tmp2, newNAMS, xtrs_threshold = 0.1) {
  xtrs_ids <- as.character(result$xtrs)
  
  present <- intersect(xtrs_ids, rownames(tmp2))
  missing_ids <- setdiff(xtrs_ids, rownames(tmp2))
  if (length(missing_ids) > 0) {
    warning(
      length(missing_ids),
      " xtrs taxon ID(s) were not found in the weight matrix and are excluded ",
      "from the bottom-annotation block: ",
      paste(missing_ids, collapse = ", ")
    )
  }
  
  if (length(present) == 0) {
    return(list(matrix = NULL, ids = character(0)))
  }
  
  sub <- tmp2[present, , drop = FALSE]
  keep <- present[sub[, "wHat"] > xtrs_threshold]
  
  if (length(keep) == 0) {
    return(list(matrix = NULL, ids = character(0)))
  }
  
  mat_raw <- tmp2[keep, c("wRef", "wStart", "wHat"), drop = FALSE]
  mat_raw <- mat_raw[order(mat_raw[, "wHat"], decreasing = TRUE), , drop = FALSE]
  
  display <- mat_raw
  display[mat_raw == 0] <- NA
  rownames(display) <- paste0(rownames(display), "_", newNAMS[rownames(display)])
  
  list(matrix = display, ids = rownames(mat_raw))
}

#' Build a single Heatmap object, optionally with percentage labels drawn
#' on cells above label_min, optionally split into labeled row blocks
#' (e.g. "Modulated bacteria" vs "Selected extras") via row_split, and
#' optionally with a fixed per-row height (row_height_mm) instead of letting
#' rows stretch to fill whatever canvas height is given.
#' @keywords internal
.build_relabu_heatmap <- function(mat, name, column_title, col_fun,
                                  show_labels = FALSE, label_min = 1,
                                  show_heatmap_legend = TRUE,
                                  heatmap_width = NULL,
                                  row_split = NULL,
                                  row_height_mm = NULL) {
  mat <- as.matrix(mat)
  
  cell_fun <- NULL
  if (isTRUE(show_labels)) {
    cell_fun <- function(j, i, x, y, width, height, fill) {
      val <- mat[i, j]
      if (!is.na(val) && val > label_min) {
        grid.text(sprintf("%.1f%%", val), x, y, gp = gpar(fontsize = 4.5))
      }
    }
  }
  
  heatmap_height <- if (!is.null(row_height_mm)) {
    unit(nrow(mat) * row_height_mm, "mm")
  } else {
    NULL
  }
  
  Heatmap(
    mat,
    name = name,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    na_col = "white",
    col = col_fun,
    column_title = column_title,
    cell_fun = cell_fun,
    show_heatmap_legend = show_heatmap_legend,
    width = heatmap_width,   # NULL lets ComplexHeatmap auto-size; set explicitly to
    # stop a single-column panel being squeezed to a sliver
    height = heatmap_height, # NULL lets rows fill the canvas; set explicitly for a
    # fixed, canvas-independent row height (compactness)
    row_split = row_split,   # NULL = no split; a factor draws a gap + row titles
    # between groups, without re-clustering within them
    row_title_rot = 0,
    row_title_gp = gpar(fontsize = 6, fontface = "bold"),
    row_gap = unit(2, "mm")
  )
}



#' Build the full distance summary table (all taxa, not just modulated ones)
#' plus the top_n bacteria per pairwise comparison, and write the CSV.
#' @keywords internal
.build_distance_table <- function(tmp2, newNAMS, result, element_name,
                                  output_dir, top_n, modulated_bacteria,
                                  threshold) {
  
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
    cat("Created output directory:", output_dir, "\n")
  }
  
  full_data <- tmp2
  rownames(full_data) <- paste0(rownames(tmp2), "_", newNAMS[rownames(tmp2)])
  
  totbl <- full_data %>% tibble::rownames_to_column("bacteria")
  
  tmp3_df <- data.frame(
    bacteria = totbl$bacteria,
    distance_what_wstart = abs(totbl$wHat - totbl$wStart),
    distance_what_wref   = abs(totbl$wHat - totbl$wRef),
    distance_wref_wstart = abs(totbl$wRef - totbl$wStart)
  )
  
  dist_Wvec_tbl <- totbl %>% left_join(tmp3_df, by = "bacteria")
  
  taxon_ids <- sapply(strsplit(dist_Wvec_tbl$bacteria, "_"), `[`, 1)
  dist_Wvec_tbl$subgroup <- NA_character_
  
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
  
  col_order <- c("bacteria", "subgroup", setdiff(names(dist_Wvec_tbl), c("bacteria", "subgroup")))
  dist_Wvec_tbl <- dist_Wvec_tbl[, col_order]
  
  dist_Wvec_csv_filename <- paste0(
    output_dir, "relAbu_distanceSummary_allPairs_", element_name, ".csv"
  )
  write.csv(dist_Wvec_tbl, dist_Wvec_csv_filename, row.names = FALSE)
  
  cat("Distance summary table saved:", dist_Wvec_csv_filename, "\n")
  cat("  Total bacteria in CSV:", nrow(dist_Wvec_tbl), "\n")
  cat("  Modulated bacteria (threshold >", threshold, "):", length(modulated_bacteria), "\n")
  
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
  
  cat("\nTop", top_n, "bacteria by distance:\n")
  cat("  wHat vs wStart:", paste(top_bacteria$what_vs_wstart, collapse = ", "), "\n")
  cat("  wHat vs wRef:", paste(top_bacteria$what_vs_wref, collapse = ", "), "\n")
  cat("  wRef vs wStart:", paste(top_bacteria$wref_vs_wstart, collapse = ", "), "\n")
  
  list(distance_table = dist_Wvec_tbl, top_bacteria = top_bacteria)
}