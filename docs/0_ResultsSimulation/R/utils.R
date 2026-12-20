# ============================================================================
# Utilities for Euclidean-distance-based simulation scenarios
# ============================================================================


# ----------------------------------------------------------------------------
# Compute pairwise Euclidean distances between bacterial metabolic profiles
# ----------------------------------------------------------------------------
#
# Columns of Smat are bacteria; therefore dist(t(Smat)) computes distances
# between bacteria in metabolic-feature space.
#
# With normalize = TRUE the matrix is divided by its global maximum, so all
# pairwise distances lie in [0, 1]. The original maximum is retained as an
# attribute for reproducibility.
# ----------------------------------------------------------------------------

computeSmatDistance <- function(Smat, normalize = TRUE) {

  if (!is.matrix(Smat)) {
    Smat <- as.matrix(Smat)
  }

  if (is.null(colnames(Smat))) {
    stop("Smat must have bacterial column names.")
  }
  G <- crossprod(Smat)
  
  ss <- diag(G)
  
  D2 <- outer(ss, ss, "+") - 2 * G
  
  # numerical rounding can produce tiny negative values
  D2[D2 < 0] <- 0
  
  D <- sqrt(D2)
  
  # global maximum BEFORE normalization
  raw_max <- max(D)
  
  if (!is.finite(raw_max) || raw_max <= 0) {
    stop("Pairwise Euclidean distances could not be normalized.")
  }
  
  if (normalize) {
    D <- D / raw_max
  }
  
  rownames(D) <- colnames(Smat)
  colnames(D) <- colnames(Smat)
  
  attr(D, "raw_max_distance") <- raw_max
  attr(D, "normalized_0_1") <- normalize
  
  D
}


# ----------------------------------------------------------------------------
# Generate deletion set using distance to active ground-truth taxa
# ----------------------------------------------------------------------------
#
# A bacterium is deleted when it is at distance <= distTHR from at least one
# active ground-truth bacterium.
#
# Because the diagonal distance is 0, all active bacteria are automatically
# included in DelSet.
# ----------------------------------------------------------------------------

generateDistBasedDelSet <- function(SmatDIST, W, distTHR) {

  if (!is.matrix(SmatDIST)) {
    SmatDIST <- as.matrix(SmatDIST)
  }

  if (nrow(SmatDIST) != ncol(SmatDIST)) {
    stop("SmatDIST must be a square matrix.")
  }

  if (length(W) == 0) {
    stop("W contains no active bacteria.")
  }

  if (any(W < 1 | W > nrow(SmatDIST))) {
    stop("W contains indices outside SmatDIST.")
  }

  if (!is.numeric(distTHR) || length(distTHR) != 1 ||
      !is.finite(distTHR) || distTHR < 0) {
    stop("distTHR must be one non-negative finite number.")
  }

  close_to_active <- colSums(
    SmatDIST[W, , drop = FALSE] <= distTHR
  ) > 0

  which(close_to_active)
}


# ----------------------------------------------------------------------------
# Evaluate distance-based difficulty after dictionary deletion
# ----------------------------------------------------------------------------
#
# For every active ground-truth bacterium, find the nearest bacterial profile
# still available to the optimizer.
#
# MINS:
#   vector of nearest remaining distances, one per active ground-truth taxon.
#
# SCORE:
#   abundance-weighted mean nearest distance.
#   0 = an identical profile remains available;
#   larger values = more difficult replacement.
#
# This is the Euclidean-distance analogue of the previous MAXES/correlation
# score, but its direction is intentionally reversed.
# ----------------------------------------------------------------------------

Eval_Difficulties_Distance <- function(
    p,
    SmatDIST,
    delSet,
    wTrue
) {

  if (length(wTrue) != p) {
    stop("Length of wTrue must equal p.")
  }

  W <- which(wTrue > 0)
  retained <- setdiff(seq_len(p), delSet)

  if (length(retained) == 0) {
    return(list(
      numOfSmatReducedCol = 0L,
      fractionDeleted = 1,
      MINS = rep(NA_real_, length(W)),
      SCORE = NA_real_
    ))
  }

  crossDistActivePotential <- SmatDIST[
    W,
    retained,
    drop = FALSE
  ]

  mins <- apply(
    crossDistActivePotential,
    1,
    min
  )

  ww <- wTrue[W]

  score <- sum(mins * ww) / sum(ww)

  list(
    numOfSmatReducedCol = length(retained),
    fractionDeleted = length(delSet) / p,
    MINS = mins,
    SCORE = score
  )
}


# ----------------------------------------------------------------------------
# Align a ground-truth vector to Smat columns
# ----------------------------------------------------------------------------

alignGroundTruthToSmat <- function(w, Smat) {

  p <- ncol(Smat)
  taxa <- colnames(Smat)

  if (is.null(taxa)) {
    stop("Smat must have column names.")
  }

  # Old simulation objects may be unnamed but already in Smat order.
  if (is.null(names(w))) {

    if (length(w) != p) {
      stop(
        "Unnamed ground-truth vector has length ", length(w),
        ", expected ", p, "."
      )
    }

    w <- setNames(as.numeric(w), taxa)

  } else {

    unknown <- setdiff(names(w), taxa)

    if (length(unknown) > 0) {
      stop(
        "Ground-truth contains taxa absent from Smat: ",
        paste(unknown, collapse = ", ")
      )
    }

    w_full <- setNames(numeric(p), taxa)
    w_full[names(w)] <- as.numeric(w)
    w <- w_full
  }

  w
}


# ============================================================================
# General simulation utility functions
# ============================================================================


# ----------------------------------------------------------------------------
# Match simulation output files by abundance distribution
# ----------------------------------------------------------------------------
#
# Returns a regular expression for identifying simulation output files
# corresponding to the specified abundance distribution.
#
# The output filename uses "gamma" instead of "gammamix" for the gammamix
# distribution.
# ----------------------------------------------------------------------------

file_pattern_for <- function(distribution) {

  distribution_label <- if (distribution == "gammamix") {
    "gamma"
  } else {
    distribution
  }

  paste0(
    "^deconvoluteOUTPUT_flag_.*_distr_",
    distribution_label,
    "_iter_.*\\.rda$"
  )
}


# ----------------------------------------------------------------------------
# Extract a scalar value from a result object
# ----------------------------------------------------------------------------
#
# Returns the first element of the specified field in a result object.
# If the field is missing or empty, returns the supplied default value.
# ----------------------------------------------------------------------------

get_scalar <- function(x, name, default = NA_real_) {

  if (is.null(x[[name]]) || length(x[[name]]) == 0) {
    return(default)
  }

  x[[name]][1]
}


# ----------------------------------------------------------------------------
# Extract solver status
# ----------------------------------------------------------------------------
#
# Returns the solver status stored in the solver_info field of a result
# object. Returns NA_character_ if the status is unavailable.
# ----------------------------------------------------------------------------

get_solver_status <- function(x) {

  if (!is.null(x$solver_info) &&
      !is.null(x$solver_info$status) &&
      length(x$solver_info$status) > 0) {
    return(as.character(x$solver_info$status[1]))
  }

  NA_character_
}


# ----------------------------------------------------------------------------
# Classify simulation scenarios
# ----------------------------------------------------------------------------
#
# Assigns each simulation scenario to a broader scenario category:
#
#   true_taxa_only    - only ground-truth taxa are available;
#   full_dictionary   - the complete bacterial dictionary is available;
#   true_taxa_removed - all ground-truth taxa are removed;
#   distance_pruning  - taxa are removed based on Euclidean distance;
#   other             - any remaining scenario.
# ----------------------------------------------------------------------------

classify_scenario <- function(scenario) {

  if (scenario == "potentialIsEqActive") return("true_taxa_only")
  if (scenario == "zero") return("full_dictionary")
  if (scenario == "delSetIsEqActive") return("true_taxa_removed")
  if (grepl("^distbasedDelSet", scenario)) return("distance_pruning")

  "other"
}


# ----------------------------------------------------------------------------
# Define the order of simulation scenarios
# ----------------------------------------------------------------------------
#
# Assigns a numerical order to simulation scenarios for consistent plotting
# and presentation of results.
#
# Distance-based scenarios are ordered according to their distance threshold.
# ----------------------------------------------------------------------------

scenario_order <- function(scenario, distance_threshold) {

  if (scenario == "potentialIsEqActive") return(1)
  if (scenario == "zero") return(2)
  if (scenario == "delSetIsEqActive") return(3)

  if (grepl("^distbasedDelSet", scenario) &&
      is.finite(distance_threshold)) {
    return(3 + distance_threshold * 10)
  }

  NA_real_
}


# ----------------------------------------------------------------------------
# Calculate taxonomic recovery metrics
# ----------------------------------------------------------------------------
#
# Evaluates the taxonomic recovery of the deconvolution algorithm by
# comparing the active taxa in the estimated and ground-truth abundance
# vectors.
#
# Returns:
#   n_true           - number of active ground-truth taxa;
#   n_hat            - number of active estimated taxa;
#   n_shared_hat_true - number of taxa shared by both vectors;
#   taxon_recall     - fraction of ground-truth taxa recovered;
#   taxon_precision  - fraction of estimated taxa matching ground truth.
# ----------------------------------------------------------------------------

calculate_taxonomic_metrics <- function(wRef, wHat) {

  if (is.null(wRef) || is.null(wHat)) {
    return(list(
      n_true = NA_integer_,
      n_hat = NA_integer_,
      n_shared_hat_true = NA_integer_,
      taxon_recall = NA_real_,
      taxon_precision = NA_real_
    ))
  }

  true_taxa <- names(wRef)[wRef > 0]
  hat_taxa  <- names(wHat)[wHat > 0]

  n_true <- length(true_taxa)
  n_hat <- length(hat_taxa)
  n_shared <- length(intersect(true_taxa, hat_taxa))

  list(
    n_true = n_true,
    n_hat = n_hat,
    n_shared_hat_true = n_shared,
    taxon_recall = if (n_true > 0) n_shared / n_true else NA_real_,
    taxon_precision = if (n_hat > 0) n_shared / n_hat else NA_real_
  )
}


# ============================================================================
# Ground-truth community selection and validation
# ============================================================================


# ----------------------------------------------------------------------------
# Load and select valid ground-truth communities
# ----------------------------------------------------------------------------
#
# Loads ground-truth communities from matching simulation files and selects
# communities satisfying the following criteria:
#
#   1. The ground-truth abundance vector can be aligned with Smat columns.
#   2. Abundances are finite, positive in total and normalized to 100%.
#   3. The number of active bacteria equals ExpFlag.
#   4. Pairwise Euclidean distances between active bacterial profiles
#      are strictly greater than the specified threshold.
#
# Returns a list of valid communities, each containing:
#   wvec             - aligned and normalized abundance vector;
#   source_file      - name of the source ground-truth file;
#   source_iteration - identifier of the source iteration.
#
# The default threshold of 0.2 is applied to normalized Euclidean distances.
# ----------------------------------------------------------------------------

load_valid_groundtruths <- function(
    GTRUTHPath,
    distrflag,
    ExpFlag,
    p,
    Smat,
    SmatDIST,
    threshold = 0.2
) {

  pattern <- paste0(
    "^",
    distrflag,
    "_groundTruth_",
    ExpFlag,
    "_NumOfSpeciesIs_",
    p,
    "_NumOfIterationsIs_1000.*\\.rda$"
  )

  gt_files <- list.files(
    GTRUTHPath,
    pattern = pattern,
    full.names = TRUE
  )

  if (length(gt_files) == 0) {
    stop("No matching ground-truth files found.")
  }

  cat("\nGround-truth files found:", length(gt_files), "\n")

  valid_groundtruths <- list()

  for (file in gt_files) {

    cat("Checking:", basename(file), "\n")

    env <- new.env()
    load(file, envir = env)

    if (!exists("groundtruthAsList", envir = env)) {
      stop("groundtruthAsList not found in: ", file)
    }

    gt_list <- env$groundtruthAsList

    for (i in seq_along(gt_list)) {

      wvec <- gt_list[[i]]

      if (is.null(wvec)) {
        next
      }

      wvec <- alignGroundTruthToSmat(wvec, Smat)

      if (!is.finite(sum(wvec)) || sum(wvec) <= 0) {
        next
      }

      if (!isTRUE(all.equal(
        sum(wvec),
        100,
        tolerance = 1e-8
      ))) {
        wvec <- wvec / sum(wvec) * 100
      }

      active_positions <- which(wvec > 0)

      if (length(active_positions) != ExpFlag) {
        next
      }

      if (length(active_positions) >= 2) {

        active_names <- colnames(Smat)[active_positions]

        dist_active <- SmatDIST[
          active_names,
          active_names,
          drop = FALSE
        ]

        distances <- dist_active[upper.tri(dist_active)]

        if (any(distances <= threshold)) {
          next
        }
      }

      source_iteration <- if (!is.null(names(gt_list))) {
        names(gt_list)[i]
      } else {
        paste0(i, "_")
      }

      valid_groundtruths[[length(valid_groundtruths) + 1]] <- list(
        wvec = wvec,
        source_file = basename(file),
        source_iteration = source_iteration
      )
    }

    rm(env, gt_list)
    gc()
  }

  cat("\nValid communities found:", length(valid_groundtruths), "\n")

  valid_groundtruths
}


# ----------------------------------------------------------------------------
# Check pairwise distances between active ground-truth taxa
# ----------------------------------------------------------------------------
#
# Evaluates whether all active bacterial profiles in a ground-truth
# community are separated by distances strictly greater than the specified
# threshold.
#
# Returns:
#   valid             - TRUE if all pairwise distances exceed the threshold;
#   min_distance      - minimum pairwise distance;
#   problematic_pairs - data frame of pairs with distances <= threshold,
#                       or NULL if no problematic pairs are found.
# ----------------------------------------------------------------------------

check_groundtruth_distance <- function(
    wvec.gtruth,
    SmatDIST,
    threshold = 0.2
) {

  active <- names(wvec.gtruth)[wvec.gtruth > 0]

  if (length(active) < 2) {
    return(list(
      valid = TRUE,
      min_distance = NA_real_,
      problematic_pairs = NULL
    ))
  }

  dist_active <- SmatDIST[
    active,
    active,
    drop = FALSE
  ]

  upper_dist <- dist_active[upper.tri(dist_active)]

  problematic_pairs <- which(
    dist_active <= threshold &
      upper.tri(dist_active),
    arr.ind = TRUE
  )

  list(
    valid = all(upper_dist > threshold),
    min_distance = min(upper_dist),
    problematic_pairs = if (nrow(problematic_pairs) > 0) {

      data.frame(
        Bacteria1 = rownames(dist_active)[problematic_pairs[, 1]],
        Bacteria2 = colnames(dist_active)[problematic_pairs[, 2]],
        Distance = dist_active[problematic_pairs]
      )

    } else {
      NULL
    }
  )
}

