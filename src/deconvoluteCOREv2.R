# ============================================================================
# Core reference-guided microbiome deconvolution
# ============================================================================
#
# This is the optimization core shared by cohort analyses and simulations.
# It contains NO cohort-specific logic (no wStart, shared taxa, case-specific
# taxa, etc.).
#
# INPUT
# -----
# Smat
#   Metabolic feature x bacterium matrix.
#
# wRef
#   Ground-truth/reference bacterial composition. Must be a named numeric
#   vector; it may contain either all Smat taxa or only taxa present in wRef.
#
# admissible_bacteria
#   Character vector specifying which bacterial columns of Smat the optimizer
#   is allowed to use.
#
# ompCall
#   If TRUE, perform OMP dictionary reduction before convex optimization.
#
# OUTPUT
# ------
# Lightweight result list containing aligned wRef/wHat and dRef/dHat vectors,
# prediction and estimation errors, selected/admissible taxa and solver info.
# ============================================================================
deconvoluteCORE <- function(
    Smat,
    wRef,
    admissible_bacteria = colnames(Smat),
    feature_weights = NULL,
    ompCall = FALSE,
    omp_ncoef = NULL,
    omp_tol = 0,
    solver = "ECOS",#"OSQP",
    zero_threshold = 1e-5,
    renormalize = TRUE
) {
  
  if (!requireNamespace("CVXR", quietly = TRUE)) {
    stop("Package 'CVXR' is required.")
  }
  
  if (!is.matrix(Smat)) {
    Smat <- as.matrix(Smat)
  }
  
  if (is.null(rownames(Smat)) || is.null(colnames(Smat))) {
    stop("Smat must have row names and column names.")
  }
  
  if (is.null(names(wRef))) {
    stop("wRef must be a named numeric vector.")
  }
  
  if (any(!is.finite(wRef)) || any(wRef < 0)) {
    stop("wRef must contain finite, non-negative values.")
  }
  
  if (sum(wRef) <= 0) {
    stop("wRef must have positive total abundance.")
  }
  
  missing_ref <- setdiff(names(wRef), colnames(Smat))
  if (length(missing_ref) > 0) {
    stop(
      "Smat does not contain all bacteria present in wRef: ",
      paste(missing_ref, collapse = ", ")
    )
  }
  
  admissible_bacteria <- unique(admissible_bacteria)
  missing_admissible <- setdiff(admissible_bacteria, colnames(Smat))
  
  if (length(missing_admissible) > 0) {
    stop(
      "Unknown bacteria in admissible_bacteria: ",
      paste(missing_admissible, collapse = ", ")
    )
  }
  
  if (length(admissible_bacteria) == 0) {
    stop("admissible_bacteria is empty.")
  }
  
  # --------------------------------------------------------------------------
  # Align and standardize reference composition
  # --------------------------------------------------------------------------
  
  if (renormalize && !isTRUE(all.equal(sum(wRef), 100, tolerance = 1e-8))) {
    wRef <- wRef / sum(wRef) * 100
  }
  
  all_bacteria <- colnames(Smat)
  
  wRef_full <- setNames(
    numeric(length(all_bacteria)),
    all_bacteria
  )
  
  wRef_full[names(wRef)] <- as.numeric(wRef)
  
  dRef <- as.numeric(Smat %*% wRef_full)
  names(dRef) <- rownames(Smat)
  
  Smat_dcv <- Smat[, admissible_bacteria, drop = FALSE]
  
  # --------------------------------------------------------------------------
  # Optional OMP preselection
  # --------------------------------------------------------------------------
  
  if (ompCall) {
    
    if (!exists("omp", mode = "function")) {
      stop(
        "ompCall = TRUE, but omp() is not available. ",
        "Source omp_saveDetails.R before calling deconvoluteCORE()."
      )
    }
    
    if (is.null(omp_ncoef)) {
      omp_ncoef <- ncol(Smat_dcv)
    }
    
    resOMP <- omp(
      Smat_dcv,
      dRef,
      nonneg = TRUE,
      ncoef = omp_ncoef,
      maxit = 200,
      tol = omp_tol,
      ztol = 1e-12,
      verbose = FALSE
    )
    
    selected_idx <- which(resOMP$coef > 0)
    
    if (length(selected_idx) == 0) {
      stop("OMP selected no bacterial predictors.")
    }
    
    selected_bacteria <- colnames(Smat_dcv)[selected_idx]
    
    Smat_opt <- Smat_dcv[, selected_bacteria, drop = FALSE]
    
  } else {
    
    resOMP <- NULL
    selected_bacteria <- colnames(Smat_dcv)
    Smat_opt <- Smat_dcv
  }
  
  if (ompCall) {
    omp_info <- list(
      performed = TRUE,
      n_selected = length(selected_bacteria),
      selected_bacteria = selected_bacteria,
      final_error = if (length(resOMP$err) > 0) tail(resOMP$err, 1) else NA_real_
    )
  } else {
    omp_info <- list(
      performed = FALSE,
      n_selected = length(selected_bacteria),
      selected_bacteria = selected_bacteria,
      final_error = NA_real_
    )
  }
  
  rm(resOMP)
  
  # --------------------------------------------------------------------------
  # Convex optimization
  # --------------------------------------------------------------------------
  
  p_opt <- ncol(Smat_opt)
  
  betahat <- CVXR::Variable(p_opt)
  
  if (!is.null(feature_weights)) {
    weights_vec <- feature_weights[rownames(Smat_opt)]
    loss <- CVXR::norm(diag(weights_vec) %*% (Smat_opt %*% betahat - dRef), "F")
  } else {
    loss <- CVXR::norm(Smat_opt %*% betahat - dRef, "F")
  }
  
  constraints_list <- list(betahat >= 0)
  if (renormalize) {
    constraints_list <- c(constraints_list, list(sum(betahat) == 100))
  }
  
  problem <- CVXR::Problem(
    CVXR::Minimize(loss),
    constraints = constraints_list
  )
  
  opt_value <- CVXR::psolve(problem, solver = solver)
  
  wHat_selected <- suppressWarnings(as.numeric(CVXR::value(betahat)))
  
  if (length(wHat_selected) != p_opt || any(!is.finite(wHat_selected))) {
    wHat_selected <- as.numeric(opt_value$getValue(betahat))
  }
  
  wHat_selected[wHat_selected < zero_threshold] <- 0
  names(wHat_selected) <- selected_bacteria
  
  wHat_full <- setNames(numeric(length(all_bacteria)), all_bacteria)
  wHat_full[selected_bacteria] <- wHat_selected
  
  # --------------------------------------------------------------------------
  # Reconstructed metabolic profile and errors
  # --------------------------------------------------------------------------
  
  dHat <- as.numeric(Smat %*% wHat_full)
  names(dHat) <- rownames(Smat)
  
  norm_dRef <- sqrt(sum(dRef^2))
  predErr <- if (norm_dRef == 0) NA_real_ else sqrt(sum((dRef - dHat)^2)) / norm_dRef
  
  norm_wRef <- sqrt(sum(wRef_full^2))
  estErr <- if (norm_wRef == 0) NA_real_ else sqrt(sum((wRef_full - wHat_full)^2)) / norm_wRef
  
  stats <- CVXR::solver_stats(problem)
  
  solver_info <- list(
    value      = opt_value,
    status     = CVXR::status(problem),
    solver     = stats@solver_name,
    solve_time = stats@solve_time,
    setup_time = stats@setup_time,
    num_iters  = stats@num_iters
  )
  
  return(list(
    wRef = wRef_full,
    dRef = dRef,
    wHat = wHat_full,
    kHat = sum(wHat_full > 0),
    dHat = dHat,
    predErr = predErr,
    estErr = estErr,
    admissible_bacteria = admissible_bacteria,
    selected_bacteria = selected_bacteria,
    solver_info = solver_info,
    omp_info = omp_info,
    feature_weights = feature_weights
  ))
}