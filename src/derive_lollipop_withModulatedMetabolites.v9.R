derive_lollipop_withModulatedMetabolites <- function(
    result,
    result2,
    element_name,
    chemNAMS,
    chemNAMSinv,
    threshold = 3.5,
    output_pdf = TRUE,
    pdf_width_base = 4,
    pdf_height_base = 6,
    output_dir="."
) {
  #' Generate Lollipop Plot for Metabolite Scores with Modulation Analysis
  #'
  #' @param result List containing dRef, dStart, and dHat score vectors
  #' @param result2 List containing final_variables_cmpds with compound selections
  #' @param element_name Character string specifying the element name (e.g., "hea27_pat6")
  #' @param chemNAMS Named vector mapping compound IDs to metabolite names
  #' @param chemNAMSinv Named vector mapping metabolite names to compound IDs (inverse of chemNAMS)
  #' @param threshold Numeric threshold for identifying highly modulated metabolites (default: 3.5)
  #' @param output_pdf Logical indicating whether to save PDF output (default: TRUE)
  #' @param pdf_width_base Numeric base width for PDF (default: 4)
  #' @param pdf_height_base Numeric base height for PDF (default: 6)
  #' @param output_dir Directory where the PDF and both CSVs are written. Created
  #'   (recursively) up front if it doesn't already exist, regardless of
  #'   `output_pdf` — the CSVs are always written, so the directory must always
  #'   be guaranteed to exist before Step 9.
  #'
  #' @return A list containing:
  #'   \item{toplot}{Data frame with long-format plotting data}
  #'   \item{gp}{ggplot object of the lollipop plot}
  #'   \item{summary_csv}{Data frame with dref summary (also saved to CSV)}
  #'   \item{distance_csv}{Data frame with all pairwise distances (also saved to CSV)}
  #'   \item{modulated_metabolites}{Character vector of highly modulated metabolite IDs}
  #'   \item{modulated_names}{Character vector of highly modulated metabolite names}
  #'
  #' @details
  #' This function creates a lollipop plot showing three types of scores (dref, dstart, dhat)
  #' for selected metabolites. Metabolites are ordered by descending dref score.
  #' The function also identifies highly modulated metabolites based on the distance
  #' between dref and dhat scores exceeding the specified threshold.
  #'
  #' @export
  #' 
  #' 
  # debug 17-2-26, problem in getting csv file for "hea20_pat9"
  #you have in R env fileNameList_result and fileNameList_result2
  
  # Define element name
  # element_name <- "hea20_pat9"
  
  # Load the result object from file
  #fpath <- fileNameList_result[ele]
  #load(fpath)  # This loads the 'result' object
  
  # Load the result object from file
  #fpath2 <- fileNameList_result2[ele]
  #load(fpath2)  # This loads the 'result' object
  #load("./DataRR/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
  # solution for the problem: 
  #temp3<-"Reduced [2Fe-2S] ferredoxin"
  #names(temp3)<-"C22150"
  #CHEMnamsKEGGCMPD<-c(CHEMnamsKEGGCMPD,temp3)
  #temp3bis<-"C22150"
  #names(temp3bis)<-"Reduced [2Fe-2S] ferredoxin"
  #CHEMnamsKEGGCMPDinv<-c(CHEMnamsKEGGCMPDinv,temp3bis)
  #save(CHEMnamsKEGGCMPDinv,CHEMnamsKEGGCMPD,file ="./DataRR/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
  #load("./DataRR/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
  #chemNAMS<-CHEMnamsKEGGCMPD
  #chemNAMSinv<-CHEMnamsKEGGCMPDinv
  
  # Load required libraries
  require(ggplot2)
  require(tidyr)
  require(dplyr)
  require(stringr)
  
  # --- Step 0: Ensure the output directory exists ---
  # FIX: this used to only run inside `if (output_pdf)` (old Step 9), but the
  # summary and distance CSVs below (Steps 10-11) are written unconditionally.
  # If output_pdf = FALSE and output_dir didn't already exist, write.csv()
  # would fail with "cannot open the connection". Creating the directory here,
  # before any file is written, makes the function behave the same way
  # regardless of output_pdf.
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
    cat("Created output directory:", output_dir, "\n")
  }
  
  # --- Step 1: Extract compounds for the specified element ---
  cmpds <- result2$final_variables_cmpds
  
  # --- Step 2: Extract score data ---
  f.cmpds.revB <- cmpds
  dref <- result$dRef
  dstart <- result$dStart
  dhat <- result$dHat
  allmet <- names(dhat)
  selcmp.logical <- which(allmet %in% f.cmpds.revB)
  sel_names <- allmet[selcmp.logical]
  
  # --- Step 2b: Guard against NA / unmatched compound names ---
  # FIX (v9): v8 only checked sel_names itself for NA, and checked dRef's
  # row names -- but only in the matrix/data.frame branch. That missed the
  # actual cause of the hea27_pat14/hea27_pat15 failure: indexing a *plain*
  # named atomic vector by a name it doesn't contain (e.g.
  # `dstart[sel_names]`, or `dref[sel_names]` when dRef is itself a plain
  # vector) also returns NA *with an NA name* for that position -- the same
  # underlying mechanism as the matrix/data.frame row-lookup case, just on
  # a different object. That NA-named element then flows into
  # data.frame(dref=..., dstart=..., dhat=...) in Step 3 and still throws
  # "row names contain missing values", regardless of the v8 guard. This
  # version checks name coverage across dRef, dStart, and dHat together
  # (dHat itself is always covered, since sel_names is drawn from
  # names(dhat)) and drops anything missing from any of them.
  if (any(is.na(sel_names))) {
    n_na <- sum(is.na(sel_names))
    cat("  [", element_name, "] ", n_na,
        " selected compound name(s) are NA and will be dropped.\n", sep = "")
    keep <- !is.na(sel_names)
    selcmp.logical <- selcmp.logical[keep]
    sel_names <- sel_names[keep]
  }
  
  ref_names   <- if (is.matrix(dref) || is.data.frame(dref)) rownames(dref) else names(dref)
  start_names <- names(dstart)
  
  missing_in_ref   <- setdiff(sel_names, ref_names)
  missing_in_start <- setdiff(sel_names, start_names)
  missing_any      <- union(missing_in_ref, missing_in_start)
  
  if (length(missing_any) > 0) {
    if (length(missing_in_ref) > 0) {
      cat("  [", element_name, "] ", length(missing_in_ref),
          " selected compound(s) not found in dRef and will be dropped: ",
          paste(missing_in_ref, collapse = ", "), "\n", sep = "")
    }
    if (length(missing_in_start) > 0) {
      cat("  [", element_name, "] ", length(missing_in_start),
          " selected compound(s) not found in dStart and will be dropped: ",
          paste(missing_in_start, collapse = ", "), "\n", sep = "")
    }
    keep <- !(sel_names %in% missing_any)
    selcmp.logical <- selcmp.logical[keep]
    sel_names <- sel_names[keep]
  }
  
  if (length(selcmp.logical) == 0) {
    stop(paste0(
      "derive_lollipop_withModulatedMetabolites [", element_name,
      "]: no valid compounds remain after dropping NA/unmatched names."
    ))
  }
  
  # Filter to selected compounds (now guaranteed present in dRef, dStart,
  # and dHat's own names/row names)
  # Note: dref might be a matrix/data.frame, so use row indexing
  if (is.matrix(dref) || is.data.frame(dref)) {
    dref <- dref[sel_names, , drop = FALSE]
  } else {
    dref <- dref[sel_names]
  }
  dstart <- dstart[sel_names]
  dhat <- dhat[sel_names]
  
  # --- Step 3: Create data frame ---
  dat <- data.frame(
    metabolites = chemNAMS[sel_names],
    dref = dref,
    dstart = dstart,
    dhat = dhat
  )
  
  # --- Step 4: Convert to long format ---
  datLong <- dat %>%
    pivot_longer(
      cols = dref:dhat,
      names_to = "type",
      values_to = "Score"
    )
  
  datLong$Score <- as.numeric(datLong$Score)
  datLong$metabolites <- factor(
    datLong$metabolites,
    levels = dat$metabolites[order(as.numeric(dat$dref))]
  )
  datLong$type <- factor(datLong$type, levels = c("dref", "dstart", "dhat"))
  
  # --- Step 5: Add KEGG IDs ---
  toplot <- datLong
  toplot$kegg_id <- as.vector(chemNAMSinv[as.vector(toplot$metabolites)])
  
  # --- Step 6: Order metabolites by descending dref score ---
  ref_order <- toplot %>%
    filter(type == "dref") %>%
    arrange(desc(Score)) %>%
    distinct(metabolites) %>%
    pull(metabolites)
  
  toplot <- toplot %>%
    mutate(metabolites = factor(metabolites, levels = ref_order)) %>%
    arrange(factor(metabolites, levels = ref_order))
  
  # --- Step 7: Compute ystart/yend values per metabolite ---
  A <- toplot %>%
    group_by(metabolites) %>%
    summarise(yendval = min(Score), .groups = "drop")
  B <- toplot %>%
    group_by(metabolites) %>%
    summarise(ystartval = max(Score), .groups = "drop")
  
  mins <- A$yendval
  names(mins) <- A$metabolites
  maxes <- B$ystartval
  names(maxes) <- B$metabolites
  
  toplot$yendval <- mins[toplot$metabolites]
  toplot$ystartval <- maxes[toplot$metabolites]
  
  # --- Step 8: Create lollipop plot ---
  # Create a separate data frame for segments (one per metabolite, not per type)
  segment_data <- toplot %>%
    group_by(metabolites) %>%
    slice(1) %>%
    ungroup()
  #element_name<-"hea32_pat8"
  gp <- ggplot(toplot, aes(x = metabolites, y = Score, group = type)) +
    geom_segment(data = segment_data,
                 aes(x = metabolites, xend = metabolites, y = ystartval, yend = yendval),
                 color = "gray60", linetype = "dashed", inherit.aes = FALSE) +
    geom_point(aes(color = type, size = type), alpha = 1) +
    geom_hline(yintercept = 0, linetype = "dotted", color = "red") +
    scale_color_manual(
      values = c("dref" = "blue", "dstart" = "black", "dhat" = "green")
    ) +
    scale_size_manual(
      values = c("dref" = 2.8, "dstart" = 1.4, "dhat" = 0.6)
    ) +
    labs(
      x = "Metabolites (ordered by descending reference dref)",
      y = "Raw Score",
      title = element_name
    ) +
    coord_flip() +
    scale_x_discrete(labels = function(x) str_wrap(x, width = 25)) +
    theme_minimal(base_size = 11) +
    theme(
      axis.text.y = element_text(size = 6, lineheight = 1.3),
      axis.text.x = element_text(size = 8),
      axis.title = element_text(size = 10),
      plot.title = element_text(size = 12, face = "bold"),
      axis.ticks.y = element_blank(),
      plot.margin = margin(r = 1)
    )
  
  # --- Step 9: Save PDF (optional) ---
  # FIX: directory creation moved to Step 0 above, so it's guaranteed to exist
  # here regardless of output_pdf.
  if (output_pdf) {
    
    fn <- paste0(output_dir,"/rawScore_lollipop_orderedBy_dref_", element_name, ".pdf")
    pdf(file = fn,
        width = pdf_width_base + nrow(toplot) / 100,
        height = pdf_height_base + nrow(toplot) / 200)
    plot(gp)
    dev.off()
    message("PDF saved as: ", fn)
  }
  
  # --- Step 10: CSV with reference (dref) scores ---
  csv_data <- toplot %>%
    filter(type == "dref") %>%
    arrange(desc(Score)) %>%
    dplyr::select(metabolite = metabolites, kegg_id, Score)
  
  csv_filename <- paste0(output_dir,"/rawScore_summary_by_dref_", element_name, ".csv")
  write.csv(csv_data, csv_filename, row.names = FALSE)
  message("Summary CSV saved as: ", csv_filename)
  
  # --- Step 11: CSV with all 3 pairwise distances ---
  dist_tbl <- toplot %>%
    dplyr::select(metabolites, kegg_id, type, Score) %>%
    pivot_wider(names_from = type, values_from = Score) %>%
    mutate(
      distance_dref_dhat   = abs(dref - dhat),
      distance_dref_dstart = abs(dref - dstart),
      distance_dstart_dhat = abs(dstart - dhat)
    ) %>%
    arrange(desc(dref)) %>%
    dplyr::select(
      metabolite = metabolites,
      kegg_id,
      dref, dstart, dhat,
      distance_dref_dhat,
      distance_dref_dstart,
      distance_dstart_dhat
    )
  
  dist_csv_filename <- paste0(output_dir,"/rawScore_distanceSummary_allPairs_", element_name, ".csv")
  write.csv(dist_tbl, dist_csv_filename, row.names = FALSE)
  message("Distance CSV saved as: ", dist_csv_filename)
  
  # --- Step 12: Identify highly modulated metabolites ---
  zoomInMetabs <- as.vector(dist_tbl$kegg_id)[as.vector(dist_tbl$distance_dref_dhat) > threshold]
  zoomInNames <- chemNAMS[zoomInMetabs]
  
  message("\nHighly modulated metabolites (distance_dref_dhat > ", threshold, "):")
  message(paste(zoomInNames, collapse = ", "))
  
  # --- Step 13: Extract top 3 metabolites by each distance type ---
  top3 <- list(
    dhat_vs_dstart = dist_tbl %>%
      arrange(desc(distance_dstart_dhat)) %>%
      slice_head(n = 3) %>%
      pull(metabolite),
    
    dhat_vs_dref = dist_tbl %>%
      arrange(desc(distance_dref_dhat)) %>%
      slice_head(n = 3) %>%
      pull(metabolite),
    
    dref_vs_dstart = dist_tbl %>%
      arrange(desc(distance_dref_dstart)) %>%
      slice_head(n = 3) %>%
      pull(metabolite)
  )
  
  # --- Step 14: Return results ---
  result_list <- list(
    toplot = toplot,
    gp = gp,
    summary_csv = csv_data,
    distance_csv = dist_tbl,
    modulated_metabolites = zoomInMetabs,
    modulated_names = zoomInNames,
    top3 = top3
  )
  
  return(invisible(result_list))
}

# Example usage:
# output <- derive_lollipop_withModulatedMetabolites(
#   result = result,
#   result2 = result2,
#   element_name = "hea27_pat6",
#   chemNAMS = CHEMnamsKEGGCMPD,
#   chemNAMSinv = CHEMnamsKEGGCMPDinv,
#   threshold = 10,
#   output_pdf = TRUE,
#   pdf_width_base = 8,
#   pdf_height_base = 8
# )