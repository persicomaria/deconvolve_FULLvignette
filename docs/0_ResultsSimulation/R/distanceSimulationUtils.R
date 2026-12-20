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
