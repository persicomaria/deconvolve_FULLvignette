
filter_metabolites <- function(cosim_mat, cosine_threshold = 0.7,
                               numOdIndi_threshold = c(10, 20, 30),
                               groundTruth_Metabolites = NULL) {

  # Step 1: binary matrix
  prox_bin <- abs(cosim_mat) > cosine_threshold
  prox_bin01 <- prox_bin + 0

  # Step 2: count individuals per metabolite
  indi_counts <- colSums(prox_bin01)

  # Step 3: filter metabolites per threshold, using sorting like your strategy
  metabolites_by_threshold <- list()
  for (thr in numOdIndi_threshold) {
    sorted_counts <- sort(indi_counts, decreasing = TRUE)
    idx <- which(sorted_counts > thr)
    metabolites_by_threshold[[paste0("threshold_", thr)]] <- names(sorted_counts)[idx]
  }

  # Step 4: find smallest threshold where all ground truth metabolites are included
  threshold_including_groundTruth <- NA
  if (!is.null(groundTruth_Metabolites)) {
    for (thr in numOdIndi_threshold) {
      sorted_counts <- sort(indi_counts, decreasing = TRUE)
      idx <- which(sorted_counts > thr)
      passing_metabolites <- names(sorted_counts)[idx]
      if (all(groundTruth_Metabolites %in% passing_metabolites)) {
        threshold_including_groundTruth <- thr
        break
      }
    }
  }

  return(list(
    metabolites_by_threshold = metabolites_by_threshold,
    threshold_including_groundTruth = threshold_including_groundTruth
  ))
}
