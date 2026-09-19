# ============================================================================
# deconvoluteMAIN.R  (v2 - Patched)
#
# Cohort-oriented wrapper around deconvoluteCORE().
# ============================================================================

deconvoluteMAIN <- function(
    Smat,
    wRef,
    wStart,
    xtrs = NULL,
    feature_weights = NULL,
    ompCall = FALSE,
    omp_ncoef = NULL,
    omp_tol = 0,
    solver = "ECOS",
    zero_threshold = 1e-5,
    renormalize = TRUE
) {
  
  if (!exists("deconvoluteCORE", mode = "function")) {
    stop("Source deconvoluteCORE.R before calling deconvoluteMAIN().")
  }
  
  if (!is.matrix(Smat)) {
    Smat <- as.matrix(Smat)
  }
  
  if (is.null(names(wStart)) || is.null(names(wRef))) {
    stop("wStart and wRef must be named numeric vectors.")
  }
  
  if (any(!is.finite(wStart)) || any(wStart < 0) || sum(wStart) <= 0) {
    stop("wStart must contain finite, non-negative values with positive sum.")
  }
  
  if (any(!is.finite(wRef)) || any(wRef < 0) || sum(wRef) <= 0) {
    stop("wRef must contain finite, non-negative values with positive sum.")
  }
  
  missing_start <- setdiff(names(wStart), colnames(Smat))
  missing_ref   <- setdiff(names(wRef), colnames(Smat))
  missing_xtrs  <- setdiff(xtrs, colnames(Smat))
  
  if (length(missing_start) > 0) {
    stop("Smat is missing wStart bacteria: ",
         paste(missing_start, collapse = ", "))
  }
  
  if (length(missing_ref) > 0) {
    stop("Smat is missing wRef bacteria: ",
         paste(missing_ref, collapse = ", "))
  }
  
  if (length(missing_xtrs) > 0) {
    stop("Smat is missing xtrs bacteria: ",
         paste(missing_xtrs, collapse = ", "))
  }
  
  # Standardize to percentages.
  if (!isTRUE(all.equal(sum(wStart), 100, tolerance = 1e-8))) {
    wStart <- wStart / sum(wStart) * 100
  }
  
  if (!isTRUE(all.equal(sum(wRef), 100, tolerance = 1e-8))) {
    wRef <- wRef / sum(wRef) * 100
  }
  
  all_bacteria <- colnames(Smat)
  
  wStart_full <- setNames(numeric(length(all_bacteria)), all_bacteria)
  wRef_full   <- setNames(numeric(length(all_bacteria)), all_bacteria)
  
  wStart_full[names(wStart)] <- as.numeric(wStart)
  wRef_full[names(wRef)]     <- as.numeric(wRef)
  
  if (isTRUE(all.equal(
    unname(wStart_full),
    unname(wRef_full),
    tolerance = 1e-12
  ))) {
    stop("wStart and wRef describe the same bacterial composition.")
  }
  
  start_present <- names(wStart_full)[wStart_full > 0]
  ref_present   <- names(wRef_full)[wRef_full > 0]
  
  shrd       <- intersect(start_present, ref_present)
  case.spcfc <- setdiff(start_present, shrd)
  ref.spcfc  <- setdiff(ref_present, shrd)
  
  # Extras categorization
  xtrs_overlap   <- intersect(xtrs, start_present)
  xtrs_effective <- setdiff(xtrs, start_present)
  if (length(xtrs_overlap) > 0) {
    message(sprintf(
      "Declared extra taxa already present in the starting community (%s); ",
      paste(xtrs_overlap, collapse = ", ")
    ))
    message("categorized as resident taxa, not as extras.")
  }
  
  admissible_bacteria <- unique(c(start_present, xtrs))
  
  core_res <- deconvoluteCORE(
    Smat = Smat,
    wRef = wRef_full,
    admissible_bacteria = admissible_bacteria,
    feature_weights = feature_weights,
    ompCall = ompCall,
    omp_ncoef = omp_ncoef,
    omp_tol = omp_tol,
    solver = solver,
    zero_threshold = zero_threshold,
    renormalize = renormalize
  )
  
  dStart <- as.numeric(Smat %*% wStart_full)
  names(dStart) <- rownames(Smat)
  
  # Contribution matrices
  C_Start <- sweep(Smat, 2, wStart_full, `*`)
  C_Hat   <- sweep(Smat, 2, core_res$wHat, `*`)
  C_Ref   <- sweep(Smat, 2, wRef_full, `*`)
  
  # Subgroup labels for the combined contribution matrix
  subgroup_vectors <- list(
    hat_shrd    = shrd,
    hat_spcfc   = case.spcfc,
    start_shrd  = shrd,
    start_spcfc = case.spcfc,
    ref_shrd    = shrd,
    ref_spcfc   = ref.spcfc,
    hat_xtrs    = xtrs_effective
  )
  
  # Safe mapply construction guarding against empty (zero-length) taxa vectors
  subgroups_list <- mapply(
    function(taxa, label) {
      if (length(taxa) == 0) {
        return(character(0))
      }
      lab <- rep(label, length(taxa))
      names(lab) <- paste0(taxa, "_", sub("_.*", "", label))
      lab
    },
    subgroup_vectors, names(subgroup_vectors), SIMPLIFY = FALSE, USE.NAMES = FALSE
  )
  
  subgroups <- unlist(subgroups_list)
  
  out <- list(
    wRef = core_res$wRef,
    dRef = core_res$dRef,
    wHat = core_res$wHat,
    wStart = wStart_full,
    shrd = shrd,
    case.spcfc = case.spcfc,
    ref.spcfc = ref.spcfc,
    xtrs = xtrs,
    kHat = core_res$kHat,
    dHat = core_res$dHat,
    dStart = dStart,
    predErr = core_res$predErr,
    estErr = core_res$estErr,
    admissible_bacteria = core_res$admissible_bacteria,
    selected_bacteria = core_res$selected_bacteria,
    solver_info = core_res$solver_info,
    omp_info = core_res$omp_info,
    C_Start = C_Start,
    C_Hat = C_Hat,
    C_Ref = C_Ref,
    xtrs_overlap = xtrs_overlap,
    xtrs_effective = xtrs_effective,
    subgroups = subgroups,
    feature_weights = core_res$feature_weights
  )
  
  out
}