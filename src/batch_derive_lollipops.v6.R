#' Batch Process Lollipop Plots for Multiple Elements
#'
#' @param element_names Character vector of element names to process
#' @param file_paths_result Named character vector or list of file paths containing 'result' objects
#' @param file_paths_result2 Named character vector or list of file paths containing 'result2' objects
#' @param chemNAMS Named vector mapping compound IDs to metabolite names
#' @param chemNAMSinv Named vector mapping metabolite names to compound IDs
#' @param threshold Numeric threshold for identifying highly modulated metabolites
#' @param output_pdf Logical indicating whether to save PDF outputs
#' @param pdf_width_base Numeric base width for PDF
#' @param pdf_height_base Numeric base height for PDF
#' @param output_dir Parent directory under which a "lollipop_result" folder is
#'   created, containing one subfolder per element (e.g.
#'   "<output_dir>/lollipop_result/hea27_pat6/"). Default: current directory.
#'
#' @return A list containing:
#'   \item{results}{Named list of results for each element}
#'   \item{top3_summary}{Data frame summarizing top 3 metabolites across all elements}
#'   \item{modulated_summary}{Data frame of all modulated metabolites across elements}
#'
#' @export
#' 
#element_names<-c("hea32_pat8","hea27_pat6")
#file_paths_result<-fileNameList_result#"/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/ReverseB_Smat_18Sept2025/dcvltn_WvecRescaled_Smat18Sept2025_hea32_pat8.rda"
#file_paths_result2<-fileNameList_result2#"/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/ReverseB_Smat_18Sept2025/proc_res_WvecRescaled_ReverseB_smat18Sept2025_hea32_pat8.rda"
#chemNAMS<-CHEMnamsKEGGCMPD
#chemNAMSinv<-CHEMnamsKEGGCMPD_inv
#output_dir = "."
#threshold = 3.5
#output_pdf = FALSE
#pdf_width_base = 4
#pdf_height_base = 6
batch_derive_lollipops <- function(
    element_names,
    file_paths_result,
    file_paths_result2,
    chemNAMS,
    chemNAMSinv,
    threshold = 3.5,
    output_pdf = TRUE,
    pdf_width_base = 4,
    pdf_height_base = 6,
    output_dir = "."
) {
  
  require(dplyr)
  require(tidyr)
  
  # Initialize storage
  results_list <- list()
  top3_list <- list()
  modulated_list <- list()
  
  # FIX: replaced the old setwd()/on.exit(setwd()) approach with explicit
  # paths. Previously this function changed the working directory to
  # output_dir and relied on derive_lollipop_withModulatedMetabolites()'s
  # own default output_dir = "." resolving against that temporarily-changed
  # working directory — but output_dir was never actually passed down to
  # that function call, so the whole mechanism depended entirely on the
  # setwd() side effect. It also never created any per-element structure, so
  # every pair's PDF/CSVs landed flat in the same folder.
  #
  # Now: one "lollipop_result" folder under output_dir, with one real
  # subfolder per element (hea_pat pair), and output_dir is passed to
  # derive_lollipop_withModulatedMetabolites() explicitly every time.
  lollipop_root <- file.path(output_dir, "lollipop_result")
  dir.create(lollipop_root, showWarnings = FALSE, recursive = TRUE)
  
  # Process each element
  message("\n========================================")
  message("Starting batch processing...")
  message("========================================\n")
  
  for (ele in element_names) {
    message("\n--- Processing element: ", ele, " ---")
    
    # Get the file paths for both result and result2
    fpath_result <- file_paths_result[[ele]]
    fpath_result2 <- file_paths_result2[[ele]]
    
    # Debug: print file path info
    message("  File path (result): ", ifelse(is.null(fpath_result), "NULL", fpath_result))
    message("  File path (result2): ", ifelse(is.null(fpath_result2), "NULL", fpath_result2))
    
    # Check result file
    if (is.null(fpath_result) || is.na(fpath_result)) {
      warning("File path for 'result' is NULL or NA for element ", ele)
      next
    }
    
    if (!file.exists(fpath_result)) {
      warning("File does not exist for 'result' for element ", ele, ": ", fpath_result)
      next
    }
    
    # Check result2 file
    if (is.null(fpath_result2) || is.na(fpath_result2)) {
      warning("File path for 'result2' is NULL or NA for element ", ele)
      next
    }
    
    if (!file.exists(fpath_result2)) {
      warning("File does not exist for 'result2' for element ", ele, ": ", fpath_result2)
      next
    }
    
    message("  Loading files...")
    
    # Create environments to load into
    load_env_result <- new.env()
    load_env_result2 <- new.env()
    
    # Load result file
    load(fpath_result, envir = load_env_result)
    
    # Load result2 file
    load(fpath_result2, envir = load_env_result2)
    
    # Check if required objects exist
    if (!exists("result", envir = load_env_result)) {
      warning("Object 'result' not found in file for element ", ele)
      message("  Objects found in result file: ", paste(ls(load_env_result), collapse = ", "))
      next
    }
    
    if (!exists("result2", envir = load_env_result2)) {
      warning("Object 'result2' not found in file for element ", ele)
      message("  Objects found in result2 file: ", paste(ls(load_env_result2), collapse = ", "))
      next
    }
    
    message("  Running lollipop function...")
    
    # FIX: per-element subfolder, created up front and passed explicitly.
    element_dir <- file.path(lollipop_root, ele)
    dir.create(element_dir, showWarnings = FALSE, recursive = TRUE)
    
    # Run the lollipop function using the loaded objects
    tryCatch({
      result_ele <- derive_lollipop_withModulatedMetabolites(
        result = load_env_result$result,
        result2 = load_env_result2$result2,
        element_name = ele,
        chemNAMS = chemNAMS,
        chemNAMSinv = chemNAMSinv,
        threshold = threshold,
        output_pdf = output_pdf,
        pdf_width_base = pdf_width_base,
        pdf_height_base = pdf_height_base,
        output_dir = element_dir
      )
      
      # Store results
      results_list[[ele]] <- result_ele
      top3_list[[ele]] <- result_ele$top3
      
      # Store modulated metabolites info
      if (length(result_ele$modulated_metabolites) > 0) {
        modulated_list[[ele]] <- data.frame(
          element = ele,
          kegg_id = result_ele$modulated_metabolites,
          metabolite_name = result_ele$modulated_names,
          stringsAsFactors = FALSE
        )
      }
      
      message("✓ Successfully processed ", ele)
      
    }, error = function(e) {
      # FIX: this document's YAML sets `warning: false` and `message: false`,
      # which silently drops every warning()/message() call from the
      # rendered output — including the ones below that report *which*
      # element failed and *why*. Only the raw print(sys.calls()) dump
      # used to survive, which is mostly generic knitr/rmarkdown internal
      # frames and doesn't say what actually went wrong. cat() is not
      # affected by either suppression option, so the diagnostic text is
      # now routed through cat() to guarantee it appears in the rendered
      # document regardless of the chunk/document-level warning/message
      # settings.
      cat("\n*** ERROR processing element:", ele, "***\n")
      cat("Message:", conditionMessage(e), "\n")
      
      # Trimmed call stack: keep only frames from inside this function's own
      # call chain (i.e. from the tryCatch() in this loop downward), dropping
      # the generic knitr/rmarkdown/evaluate internals that dominated the
      # untrimmed sys.calls() dump.
      calls <- sys.calls()
      call_strs <- vapply(calls, function(cl) paste(deparse(cl), collapse = " "), character(1))
      relevant <- grep("derive_lollipop_withModulatedMetabolites|batch_derive_lollipops", call_strs)
      if (length(relevant) > 0) {
        cat("Relevant call stack:\n")
        for (cs in call_strs[relevant]) cat(" ", cs, "\n")
      } else {
        cat("(No batch_derive_lollipops/derive_lollipop_withModulatedMetabolites frames found in the call stack.)\n")
      }
      cat("\n")
    })
  }
  
  # --- Compile summary statistics ---
  message("\n========================================")
  message("Compiling summary statistics...")
  message("========================================\n")
  
  # Top3 summary table
  top3_summary <- do.call(rbind, lapply(names(top3_list), function(ele) {
    data.frame(
      element = ele,
      comparison = rep(c("dhat_vs_dstart", "dhat_vs_dref", "dref_vs_dstart"), each = 3),
      rank = rep(1:3, 3),
      metabolite = c(
        top3_list[[ele]]$dhat_vs_dstart,
        top3_list[[ele]]$dhat_vs_dref,
        top3_list[[ele]]$dref_vs_dstart
      ),
      stringsAsFactors = FALSE
    )
  }))
  
  # Modulated metabolites summary
  modulated_summary <- if (length(modulated_list) > 0) {
    do.call(rbind, modulated_list)
  } else {
    data.frame(element = character(), kegg_id = character(), 
               metabolite_name = character(), stringsAsFactors = FALSE)
  }
  
  # FIX: explicit paths under lollipop_root instead of bare filenames that
  # depended on the (now removed) setwd() call.
  top3_file <- file.path(lollipop_root, "BATCH_top3_metabolites_summary.csv")
  write.csv(top3_summary, top3_file, row.names = FALSE)
  message("✓ Saved top3 summary: ", top3_file)
  
  modulated_file <- file.path(lollipop_root, "BATCH_modulated_metabolites_summary.csv")
  write.csv(modulated_summary, modulated_file, row.names = FALSE)
  message("✓ Saved modulated metabolites summary: ", modulated_file)
  
  # Summary statistics
  message("\n========================================")
  message("BATCH PROCESSING COMPLETE")
  message("========================================")
  message("Total elements processed: ", length(results_list))
  message("Total unique modulated metabolites: ", 
          length(unique(modulated_summary$metabolite_name)))
  message("\nOutput files saved under: ", lollipop_root)
  
  # Return compiled results
  return(invisible(list(
    results = results_list,
    top3_summary = top3_summary,
    modulated_summary = modulated_summary
  )))
}

# Example batch usage with TWO separate file lists:
#
# # Create file paths for result (from dcvltn files)
# fileNameList_result <- setNames(
#   paste0("/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/ReverseB_Smat_18Sept2025/dcvltn_WvecRescaled_Smat18Sept2025_", 
#          indiStringPairsFarest, ".rda"),
#   indiStringPairs_highPredErr
# )
#
# # Create file paths for result2 (from proc_res files)
# fileNameList_result2 <- setNames(
#   paste0("/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/ReverseB_Smat_18Sept2025/proc_res_WvecRescaled_ReverseB_smat18Sept2025_",
#          indiStringPairs_highPredErr, ".rda"),
#   indiStringPairs_highPredErr
# )
#
# # Run batch processing
# # NOTE: output_dir is now the PARENT of "lollipop_result/<pair>/" —
# # e.g. pass RAW_FOLDER to get RAW_FOLDER/lollipop_result/hea27_pat6/...
#batch_results <- batch_derive_lollipops(
#   element_names = indiStringPairs_highPredErr,
#   file_paths_result = fileNameList_result,
#   file_paths_result2 = fileNameList_result2,
#   chemNAMS = CHEMnamsKEGGCMPD,
#   chemNAMSinv = CHEMnamsKEGGCMPD_inv,
#   threshold = 3.5,
#   output_pdf = TRUE,
#   output_dir = RAW_FOLDER
# )
#
# # Access results:
# batch_results$top3_summary
# batch_results$modulated_summary
# batch_results$results[["hea27_pat6"]]$distance_csv