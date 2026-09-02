#' Batch Process w-Vector Heatmaps for Multiple Elements
#'
#' @param element_names Character vector of element names to process (e.g.
#'   "hea27_pat1", ..., "hea27_pat22")
#' @param file_paths_result Named character vector or list of file paths
#'   containing 'result' objects (the dcvltn_WvecRescaled_*.rda files)
#' @param newNAMS Named vector mapping bacterial taxonomic IDs to scientific
#'   names
#' @param threshold Numeric threshold for identifying modulated bacteria
#' @param add_xtrs_panel,bottomAnnotationXtras,xtrs_threshold,percent_label_min,row_height_mm
#'   Passed through to derive_wVecHeatmap_withModulatedBacteria()
#' @param output_pdf Logical, passed through
#' @param pdf_width_base,pdf_height_base Numeric, passed through
#' @param export_distance_table Logical, passed through
#' @param output_dir Directory for both the per-pair PDFs and the per-pair
#'   distance-summary CSVs. Kept FLAT (no per-element subfolder) by design:
#'   the downstream CLR-transform step (chunck5, step 1.B) re-reads every
#'   relAbu_distanceSummary_allPairs_*.csv from this same directory via a
#'   non-recursive list.files() call, so nesting per-pair subfolders here
#'   would silently break that step. Batch-level summary CSVs written by
#'   this function are prefixed "BATCH_" precisely so they never collide
#'   with that pattern.
#' @param top_n Integer, passed through
#'
#' @return A list containing:
#'   \item{results}{Named list of per-element outputs from
#'     derive_wVecHeatmap_withModulatedBacteria (heatmap object, modulated
#'     bacteria, etc.)}
#'   \item{modulated_summary}{Data frame of all modulated bacteria across
#'     elements}
#'   \item{top_bacteria_summary}{Data frame of the top_n bacteria per element}
#'
#' @details
#' This wraps the same per-pair loop previously written inline in chunck5
#' step 1.A, adding the same kind of per-element error isolation already
#' used in batch_derive_lollipops(): one malformed pair (missing object,
#' name mismatch, etc.) is reported and skipped, rather than killing the
#' entire 22-pair loop and losing every other pair's already-completed
#' output.
#'
#' @export
batch_derive_wVecHeatmaps <- function(
    element_names,
    file_paths_result,
    newNAMS,
    threshold = 3.5,
    add_xtrs_panel = FALSE,
    bottomAnnotationXtras = TRUE,
    xtrs_threshold = 0.1,
    percent_label_min = 1,
    row_height_mm = 4.5,
    output_pdf = TRUE,
    pdf_width_base = 6,
    pdf_height_base = 8,
    export_distance_table = TRUE,
    output_dir = ".",
    top_n = 3
) {
  
  # Ensure the (flat) output directory exists once, up front -- deliberately
  # not nested per-pair; see @param output_dir.
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  
  results_list     <- list()
  modulated_list    <- list()
  top_bacteria_list <- list()
  
  message("\n========================================")
  message("Starting batch w-vector heatmap processing...")
  message("========================================\n")
  
  for (ele in element_names) {
    message("\n--- Processing element: ", ele, " ---")
    
    fpath_result <- file_paths_result[[ele]]
    
    if (is.null(fpath_result) || is.na(fpath_result)) {
      cat("  [", ele, "] File path for 'result' is NULL or NA -- skipping.\n", sep = "")
      next
    }
    if (!file.exists(fpath_result)) {
      cat("  [", ele, "] File does not exist: ", fpath_result, " -- skipping.\n", sep = "")
      next
    }
    
    load_env_result <- new.env()
    load(fpath_result, envir = load_env_result)
    
    if (!exists("result", envir = load_env_result)) {
      cat("  [", ele, "] Object 'result' not found in file -- skipping. Objects found: ",
          paste(ls(load_env_result), collapse = ", "), "\n", sep = "")
      next
    }
    
    # Per-element error isolation: a failure here (e.g. the same class of
    # NA/unmatched-name issue fixed in derive_lollipop_withModulatedMetabolites)
    # is reported and skipped, not fatal to the whole batch.
    tryCatch({
      output <- derive_wVecHeatmap_withModulatedBacteria(
        result                 = load_env_result$result,
        element_name           = ele,
        newNAMS                = newNAMS,
        threshold              = threshold,
        add_xtrs_panel         = add_xtrs_panel,
        bottomAnnotationXtras  = bottomAnnotationXtras,
        xtrs_threshold         = xtrs_threshold,
        percent_label_min      = percent_label_min,
        row_height_mm          = row_height_mm,
        output_pdf             = output_pdf,
        pdf_width_base         = pdf_width_base,
        pdf_height_base        = pdf_height_base,
        export_distance_table  = export_distance_table,
        output_dir             = output_dir,
        top_n                  = top_n
      )
      
      results_list[[ele]] <- output
      
      if (!is.null(output$modulated_bacteria) && length(output$modulated_bacteria) > 0) {
        modulated_list[[ele]] <- data.frame(
          element  = ele,
          bacteria = output$modulated_bacteria,
          stringsAsFactors = FALSE
        )
      }
      
      if (!is.null(output$top_bacteria) && length(output$top_bacteria) > 0) {
        top_bacteria_list[[ele]] <- data.frame(
          element  = ele,
          rank     = seq_along(output$top_bacteria),
          bacteria = output$top_bacteria,
          stringsAsFactors = FALSE
        )
      }
      
      n_mod <- if (!is.null(output$n_modulated)) output$n_modulated else NA
      cat("  [", ele, "] OK -- ", n_mod, " modulated bacteria found.\n", sep = "")
      
    }, error = function(e) {
      # cat(), not warning()/message(): this document sets
      # `warning: false`/`message: false` in its execute options, which
      # would otherwise silently drop the diagnostic entirely (the same
      # issue already fixed in batch_derive_lollipops()).
      cat("\n*** ERROR processing element:", ele, "***\n")
      cat("Message:", conditionMessage(e), "\n\n")
    })
  }
  
  message("\n========================================")
  message("Compiling summary statistics...")
  message("========================================\n")
  
  modulated_summary <- if (length(modulated_list) > 0) {
    do.call(rbind, modulated_list)
  } else {
    data.frame(element = character(), bacteria = character(), stringsAsFactors = FALSE)
  }
  
  top_bacteria_summary <- if (length(top_bacteria_list) > 0) {
    do.call(rbind, top_bacteria_list)
  } else {
    data.frame(element = character(), rank = integer(), bacteria = character(), stringsAsFactors = FALSE)
  }
  
  # "BATCH_" prefix is deliberate -- it must never collide with the
  # "relAbu_distanceSummary_allPairs_*.csv" pattern that Step 1.B's
  # list.files() call searches for in this same (flat) output_dir.
  modulated_file <- file.path(output_dir, "BATCH_modulated_bacteria_summary.csv")
  write.csv(modulated_summary, modulated_file, row.names = FALSE)
  message("✓ Saved modulated bacteria summary: ", modulated_file)
  
  top_bacteria_file <- file.path(output_dir, "BATCH_top_bacteria_summary.csv")
  write.csv(top_bacteria_summary, top_bacteria_file, row.names = FALSE)
  message("✓ Saved top bacteria summary: ", top_bacteria_file)
  
  message("\n========================================")
  message("BATCH PROCESSING COMPLETE")
  message("========================================")
  message("Total elements processed: ", length(results_list), " / ", length(element_names))
  message("Total unique modulated bacteria: ", length(unique(modulated_summary$bacteria)))
  message("\nOutput files saved under: ", output_dir)
  
  return(invisible(list(
    results              = results_list,
    modulated_summary    = modulated_summary,
    top_bacteria_summary = top_bacteria_summary
  )))
}

# Example usage (mirrors the loop previously inlined in chunck5 step 1.A):
#
# heatmap_batch_results <- batch_derive_wVecHeatmaps(
#   element_names     = names(fileNameList_result),
#   file_paths_result = fileNameList_result,
#   newNAMS           = newNAMS,
#   threshold         = 0.5,
#   output_pdf        = TRUE,
#   export_distance_table = TRUE,
#   output_dir        = RAW_FOLDER,
#   top_n             = 3
# )
#
# heatmap_batch_results$modulated_summary
# heatmap_batch_results$top_bacteria_summary
# heatmap_batch_results$results[["hea27_pat6"]]$heatmap_object