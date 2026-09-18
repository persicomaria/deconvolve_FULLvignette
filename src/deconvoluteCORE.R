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
    ompCall = FALSE,
    maxit = 200,
    solver = "ECOS_BB",
    zero_threshold = 1e-5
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

  if (!isTRUE(all.equal(sum(wRef), 100, tolerance = 1e-8))) {
    wRef <- wRef / sum(wRef) * 100
  }

  all_bacteria <- colnames(Smat)

  wRef_full <- setNames(
    numeric(length(all_bacteria)),
    all_bacteria
  )

  wRef_full[names(wRef)] <- as.numeric(wRef)

  # Reference metabolic profile is always generated from the complete Smat.
  dRef <- as.numeric(Smat %*% wRef_full)
  names(dRef) <- rownames(Smat)

  # Dictionary available to the optimizer.
  Smat_dcv <- Smat[
    ,
    admissible_bacteria,
    drop = FALSE
  ]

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

    resOMP <- omp(
      Smat_dcv,
      dRef,
      nonneg = TRUE,
      ncoef = ncol(Smat_dcv),
      maxit = maxit,
      tol = 1e-5,
      ztol = 1e-12,
      verbose = FALSE
    )

    selected_idx <- which(resOMP$coef > 0)

    if (length(selected_idx) == 0) {
      stop("OMP selected no bacterial predictors.")
    }

    selected_bacteria <- colnames(Smat_dcv)[selected_idx]

    Smat_opt <- Smat_dcv[
      ,
      selected_bacteria,
      drop = FALSE
    ]

  } else {

    resOMP <- NULL
    selected_bacteria <- colnames(Smat_dcv)
    Smat_opt <- Smat_dcv
  }

  # Retain only lightweight OMP information. The full R6 object contains
  # matrices and should not be serialized into every simulation result.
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

  loss <- CVXR::norm(
    Smat_opt %*% betahat - dRef,
    "F"
  )

  problem <- CVXR::Problem(
    CVXR::Minimize(loss),
    constraints = list(
      betahat >= 0,
      sum(betahat) == 100
    )
  )

  opt_value <- CVXR::psolve(
    problem,
    solver = solver
  )

  solution <- CVXR::psolve(
    problem,
    solver = solver
  )
  
  # First try newer CVXR API
  wHat_selected <- suppressWarnings(
    as.numeric(CVXR::value(betahat))
  )
  
  # Fallback for older CVXR API or unsuccessful extraction
  if (
    length(wHat_selected) != p_opt ||
    any(!is.finite(wHat_selected))
  ) {
    wHat_selected <- as.numeric(
      solution$getValue(betahat)
    )
  }
  
  if (
    length(wHat_selected) != p_opt ||
    any(!is.finite(wHat_selected))
  ) {
    stop("Solver did not return a finite solution, OR there is a different function of extracting wHat_selected in your version of CVXR.")
  }
  
  
  # Remove tiny numerical residues.
  wHat_selected[wHat_selected < zero_threshold] <- 0
  names(wHat_selected) <- selected_bacteria

  # Return wHat in the complete Smat taxon space.
  wHat_full <- setNames(
    numeric(length(all_bacteria)),
    all_bacteria
  )
  wHat_full[selected_bacteria] <- wHat_selected

  # --------------------------------------------------------------------------
  # Reconstructed metabolic profile and errors
  # --------------------------------------------------------------------------

  dHat <- as.numeric(Smat %*% wHat_full)
  names(dHat) <- rownames(Smat)

  norm_dRef <- sqrt(sum(dRef^2))

  predErr <- if (norm_dRef == 0) {
    NA_real_
  } else {
    sqrt(sum((dRef - dHat)^2)) / norm_dRef
  }

  norm_wRef <- sqrt(sum(wRef_full^2))

  estErr <- if (norm_wRef == 0) {
    NA_real_
  } else {
    sqrt(sum((wRef_full - wHat_full)^2)) / norm_wRef
  }

  # --------------------------------------------------------------------------
  # Lightweight solver diagnostics
  # --------------------------------------------------------------------------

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
    omp_info = omp_info
  ))
}
