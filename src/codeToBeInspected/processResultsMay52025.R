# Sourcing internal helpers
source("src/processResults/helpers/unpack_helpers.R")
source("src/processResults/helpers/smatrix_helpers.R")
source("src/processResults/helpers/subgroup_helpers.R")
source("src/processResults/helpers/selection_helpers.R")

######################################## PROCESS_RESULTS MAIN FUNCTION ########################################

processResults <- function(deconvoluteRes, Smat, bactNams = NULL, chemNams = NULL, 
                           bactSel = c("PCA", "thresh"), cmpdSel = c("PCA", "thresh"), 
                           bactThresh = 0.1, cmpdThresh = 5, 
                           bactPCAthresh = 5, cmpdPCAthresh = 0.1) { 

 
# ️ Global error protection    
tryCatch({
  # Argument validation
  #bactSel <- tryCatch(
  #  match.arg(bactSel),
  #  error = function(e) {
  #    stop(sprintf("Invalid argument 'bactSel': %s. Must be one of: 'PCA', 'thresh'", bactSel), call. = FALSE)
  #  }
  #)
  
  #cmpdSel <- tryCatch(
  #  match.arg(cmpdSel),
  #  error = function(e) {
  #    stop(sprintf("Invalid argument 'cmpdSel': %s. Must be one of: 'PCA', 'thresh'", cmpdSel), call. = FALSE)
  #  }
  #)
  
  # Argument validation
  #bactSel <- match.arg(bactSel)
  #cmpdSel <- match.arg(cmpdSel)
  
  valid_modes <- c("PCA", "thresh")
  
  if(all(bactSel==valid_modes)){bactSel="PCA"}
  if(all(cmpdSel==valid_modes)){cmpdSel="PCA"}
  
  if (!all(bactSel %in% valid_modes)) {
    stop("❌ Invalid value for 'bactSel': ", bactSel,
         ". Must be one of: 'PCA', 'thresh'")
  }
  
  if (!all(cmpdSel %in% valid_modes)) {
    stop("❌ Invalid value for 'cmpdSel': ", cmpdSel,
         ". Must be one of: 'PCA', 'thresh'")
  }
  
  # Switch logic: if user set a threshold manually, but did not change selector
  if (bactSel == "PCA" && !missing(bactThresh) && !is.null(bactThresh) && bactThresh != 0.1) {
    warning("You set 'bactThresh' but 'bactSel' is still set to 'PCA'. Threshold will be ignored.")
  }
  
  if (cmpdSel == "PCA" && !missing(cmpdThresh) && !is.null(cmpdThresh) && cmpdThresh != 5) {
    warning("You set 'cmpdThresh' but 'cmpdSel' is still set to 'PCA'. Threshold will be ignored.")
  }
  
  
  
  # -- Early validation and user prompts --
  if (bactSel == "PCA" && bactThresh != 0.1) {
    msg <- "You provided 'bactThresh' but 'bactSel = \"PCA\"'. The threshold will be ignored."
    
    if (interactive()) {
      ans <- tolower(readline(paste0("⚠️ ", msg, "\nContinue anyway? [y/n]: ")))
      if (ans != "y") stop("❌ Execution aborted by user.")
    } else {
      warning(msg)
    }
  }
  
  if (cmpdSel == "PCA" && cmpdThresh != 5) {
    msg <- "You provided 'cmpdThresh' but 'cmpdSel = \"PCA\"'. The threshold will be ignored."
    
    if (interactive()) {
      ans <- tolower(readline(paste0("⚠️ ", msg, "\nContinue anyway? [y/n]: ")))
      if (ans != "y") stop("❌ Execution aborted by user.")
    } else {
      warning(msg)
    }
  }
  
    # Required fields validation (hardened)
    .internal_check_required_fields(deconvoluteRes)
    
    # Unpack necessary elements (no list2env!)
    unpacked <- .internal_unpack_deconvolute_res(deconvoluteRes)
    
    rm(deconvoluteRes)
    gc()
    
    if (!is.matrix(Smat)) {
      Smat <- as.matrix(Smat)
    }
    
    # Smatrix checks
    .internal_check_s_matrix(Smat, unpacked$wHat, unpacked$dHat, "deconvolveMAIN wHat")
    .internal_check_s_matrix(Smat, unpacked$wStart, unpacked$dStart, "deconvolveMAIN wStart")
    .internal_check_s_matrix(Smat, unpacked$wRef, unpacked$dRef, "deconvolveMAIN wRef")
    message("check done")
    
    # Weighted Smat matrices
    wSmatHat <- t(t(Smat[, names(unpacked$wHat)]) * as.vector(unpacked$wHat))
    wSmatStart <- t(t(Smat[, names(unpacked$wstart.updated)]) * as.vector(unpacked$wstart.updated))
    wSmatRef <- t(t(Smat[, names(unpacked$wRef)]) * as.vector(unpacked$wRef))
    wSmat <- cbind(wSmatStart, wSmatHat, wSmatRef)
    colnames(wSmat) <- c(paste0(names(unpacked$wHat), "_hat"), 
                         paste0(names(unpacked$wstart.updated), "_start"), 
                         paste0(names(unpacked$wRef), "_ref"))
    
    subgroups <- .internal_prepare_subgroups(unpacked$shrd,
                                             unpacked$hat_spcfc, 
                                             unpacked$ref_spcfc, 
                                             unpacked$hat_xtrs,
                                             unpacked$hat_spcfc)
    wSmat <- wSmat[, names(subgroups)]
    
    wSmatDiffCateg <- .internal_classify_transitions(wSmatStart, wSmatHat)
    
    message("do pca")
    mymetadata <- data.frame('subgroups' = as.vector(subgroups))
    rownames(mymetadata) <- colnames(wSmat)
   # pcatoolsRes <- PCAtools::pca(as.matrix(wSmat), metadata = mymetadata, removeVar = 0.1)
    
    library(matrixStats)
    
    pcadata <- as.matrix(wSmat)
    row_vars <- rowVars(pcadata)
    cutoff <- quantile(row_vars, probs = 0.1)
    filtered_data <- pcadata[row_vars > cutoff, , drop = FALSE]
    
    # Transpose: prcomp expects observations in rows
    pcatoolsRes <- prcomp(t(filtered_data), scale. = TRUE)
    
    final_variables_cmpds <- .internal_select_compounds(cmpdSel, pcatoolsRes, unpacked$dHat, unpacked$dStart, cmpdPCAthresh, cmpdThresh)
    finalBactList <- .internal_select_bacteria(bactSel, unpacked$wHat, unpacked$wstart.updated, bactThresh, pcatoolsRes, subgroups, bactPCAthresh)
    finalSelectionOfBacteria <- .internal_prepare_final_selection(unpacked$shrd, unpacked$hat_spcfc, 
                                                                  unpacked$ref_spcfc, unpacked$hat_xtrs,unpacked$hat_spcfc,finalBactList)
   
    message("✅ processResults completed using:")
    message("   Compound selection: ", cmpdSel, 
            if (cmpdSel == "thresh") paste0(" (cmpdThresh = ", cmpdThresh, ")") else paste0(" (cmpdPCAthresh = ", cmpdPCAthresh, ")"))
    message("   Bacteria selection: ", bactSel, 
            if (bactSel == "thresh") paste0(" (bactThresh = ", bactThresh, ")") else paste0(" (bactPCAthresh = ", bactPCAthresh, ")"))
    
    return(list(
      wSmatStart = wSmatStart,
      wSmatHat = wSmatHat,
      wSmatRef = wSmatRef,
      wSmatDiffCateg = wSmatDiffCateg, 
      wStart = unpacked$wstart.updated,
      wHat = unpacked$wHat,
      wRef = unpacked$wRef,
      subgroups = subgroups,
      finalSelectionOfBacteria = finalSelectionOfBacteria,
      pcatoolsRes = pcatoolsRes,
      final_variables_cmpds = final_variables_cmpds
    ))
    
}, error = function(e) {
  message("❌ processResults failed: ", conditionMessage(e))
  return(invisible(NULL))
})
  
}
