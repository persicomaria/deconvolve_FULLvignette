.internal_select_compounds <- function(cmpdSel, pcaRes, dHat, dStart, cmpdPCAthresh, cmpdThresh) {
  if (cmpdSel == "PCA") {
    # Scale loadings like PCAtools does
    scaled_loadings <- sweep(pcaRes$rotation, 2, pcaRes$sdev, FUN = "*")
    
    # Safely extract loadings by PC (use 0 fallback if not present)
    PC1_loadings <- if ("PC1" %in% colnames(scaled_loadings)) abs(scaled_loadings[, "PC1"]) else rep(0, nrow(scaled_loadings))
    PC2_loadings <- if ("PC2" %in% colnames(scaled_loadings)) abs(scaled_loadings[, "PC2"]) else rep(0, nrow(scaled_loadings))
    PC3_loadings <- if ("PC3" %in% colnames(scaled_loadings)) abs(scaled_loadings[, "PC3"]) else rep(0, nrow(scaled_loadings))
    
    indices_PC1 <- which(PC1_loadings > cmpdPCAthresh)
    indices_PC2 <- which(PC2_loadings > cmpdPCAthresh)
    indices_PC3 <- which(PC3_loadings > cmpdPCAthresh)
    
    combined_indices <- union(indices_PC1, union(indices_PC2, indices_PC3))
    final_variables_cmpds <- rownames(scaled_loadings)[combined_indices]
    
  } else if (cmpdSel == "thresh") {
    final_variables_cmpds <- names(dHat)[which(abs(dHat - dStart) > cmpdThresh)]
  } else {
    stop("Unknown cmpdSel option.")
  }
  
  return(final_variables_cmpds)
}

.internal_select_bacteria <- function(bactSel, wHat, wstart.updated, bactThresh, pcaRes, subgroups, bactPCAthresh) {
  finalBactList <- c()
  
  if (bactSel == "thresh") {
    finalBactList <- names(wHat)[which(abs(wHat - wstart.updated) >= bactThresh)]
  }
  
  if (bactSel == "PCA") {
    pcNum <- 1
    cats <- as.character(stringr::str_split_fixed(subgroups, "_", 2)[, 1])
    names(cats) <- names(subgroups)
    bactN <- stringr::str_split_fixed(rownames(pcaRes$x[names(cats), , drop = FALSE]), "_", 2)[, 1]
    
    sel_start <- which(cats == "start")
    pcX_start <- pcaRes$x[names(cats), , drop = FALSE][sel_start, pcNum, drop = FALSE]
    rownames(pcX_start) <- bactN[sel_start]
    
    sel_hat <- which(cats == "hat")
    pcX_hat <- pcaRes$x[names(cats), , drop = FALSE][sel_hat, pcNum, drop = FALSE]
    rownames(pcX_hat) <- bactN[sel_hat]
    
    sel_ref <- which(cats == "ref")
    pcX_ref <- pcaRes$x[names(cats), , drop = FALSE][sel_ref, pcNum, drop = FALSE]
    rownames(pcX_ref) <- bactN[sel_ref]
    
    all_bact <- union(union(rownames(pcX_ref), rownames(pcX_start)), rownames(pcX_hat))
    
    pcX_start <- pcX_start[match(all_bact, rownames(pcX_start)), , drop = FALSE]
    pcX_hat <- pcX_hat[match(all_bact, rownames(pcX_hat)), , drop = FALSE]
    pcX_ref <- pcX_ref[match(all_bact, rownames(pcX_ref)), , drop = FALSE]
    
    pcX_start[is.na(pcX_start)] <- 0
    pcX_hat[is.na(pcX_hat)] <- 0
    pcX_ref[is.na(pcX_ref)] <- 0
    
    rownames(pcX_start) <- rownames(pcX_hat) <- rownames(pcX_ref) <- all_bact
    pc_all <- data.frame(pcX_start, pcX_hat, pcX_ref)
    
    diff_bact <- pc_all[, 2] - pc_all[, 1]  # hat - start
    names(diff_bact) <- rownames(pc_all)
    finalBactList <- names(which(abs(diff_bact) > bactPCAthresh))
  }
  
  return(finalBactList)
}



.internal_prepare_final_selection <- function(shrd, hat_spcfc, ref_spcfc, hat_xtrs, start_spcfc, finalBactList) {
  hat_shrd_diff <- shrd[shrd %in% finalBactList]
  hat_spcfc_diff <- hat_spcfc[hat_spcfc %in% finalBactList]
  hat_xtrs_diff <- hat_xtrs[hat_xtrs %in% finalBactList]
  
  start_shrd_diff <- shrd[shrd %in% finalBactList]
  start_spcfc_diff <- start_spcfc[start_spcfc %in% finalBactList]
  
  ref_shrd_diff <- shrd[shrd %in% finalBactList]
  ref_spcfc_diff <- ref_spcfc[ref_spcfc %in% finalBactList]
  
  hatString_shrd <- .internal_format_selection(hat_shrd_diff, "hat")
  hatString_spcfc <- .internal_format_selection(hat_spcfc_diff, "hat")
  hatString_xtrs <- .internal_format_selection(hat_xtrs_diff, "hat")
  
  startString_shrd <- .internal_format_selection(start_shrd_diff, "start")
  startString_spcfc <- .internal_format_selection(start_spcfc_diff, "start")
  
  refString_shrd <- .internal_format_selection(ref_shrd_diff, "ref")
  refString_spcfc <- .internal_format_selection(ref_spcfc_diff, "ref")
  
  finalSelectionOfBacteria <- c(hatString_shrd, hatString_spcfc, hatString_xtrs,
                                startString_shrd, startString_spcfc,
                                refString_shrd, refString_spcfc)
  
  return(finalSelectionOfBacteria)
}
