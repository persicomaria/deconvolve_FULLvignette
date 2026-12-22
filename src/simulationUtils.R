# ============================================================================
# Helper functions for the tidy tables of the simulation study
# ============================================================================


# Class of a dictionary scenario, from its name
classify_scenario <- function(scenario) {
  ifelse(scenario == "zero", "full_dictionary",
  ifelse(scenario == "potentialIsEqActive", "true_taxa_only",
  ifelse(scenario == "delSetIsEqActive", "true_taxa_removed",
  ifelse(grepl("^distbasedDelSet", scenario), "distance_pruning", "other"))))
}


# Taxonomic recovery of one solution
#   wRef, wHat: named vectors with the non-zero abundances of the true and
#               the estimated community
#   recall:     share of the true taxa that the estimate contains
#   precision:  share of the estimated taxa that are true taxa
calculate_taxonomic_metrics <- function(wRef, wHat) {

  true_taxa <- names(wRef)[wRef > 0]
  hat_taxa  <- names(wHat)[wHat > 0]

  n_shared <- length(intersect(true_taxa, hat_taxa))

  list(
    n_true            = length(true_taxa),
    n_hat             = length(hat_taxa),
    n_shared_hat_true = n_shared,
    taxon_recall      = if (length(true_taxa) > 0) n_shared / length(true_taxa) else NA_real_,
    taxon_precision   = if (length(hat_taxa) > 0) n_shared / length(hat_taxa) else NA_real_
  )
}


# Number of taxa that carry a given fraction of the total abundance
#   x:        positive abundances, sorted in decreasing order
#   fraction: cumulative fraction of the total, e.g. 0.9
get_n_for_fraction <- function(x, fraction) {

  if (length(x) == 0 || sum(x) <= 0) {
    return(NA_integer_)
  }

  cumulative <- cumsum(x) / sum(x)
  as.integer(which(cumulative >= fraction - 1e-12)[1])
}
