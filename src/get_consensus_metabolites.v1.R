# usage
# consensus_result <- get_consensus_metabolites(cooc_df, selected_hashes, method = "intersect")
get_consensus_metabolites <- function(cooc_df, all_hashes, method = c("intersect", "union")) {
  method <- match.arg(method)
  result <- list()

  for (i in seq_len(nrow(cooc_df))) {
    taxa1 <- cooc_df$taxa1[i]
    taxa2 <- cooc_df$taxa2[i]

    # Parse sample list
    sample_ids <- unlist(strsplit(cooc_df$sample_list[i], ","))

    # Collect metabolites for both taxa across samples
    metabolites_list <- list()

    for (samp in sample_ids) {
      if (!samp %in% names(all_hashes)) next
      h <- all_hashes[[samp]]

      # Only collect if taxa exists in this sample
      if (taxa1 %in% keys(h)) metabolites_list <- c(metabolites_list, list(h[[taxa1]]))
      if (taxa2 %in% keys(h)) metabolites_list <- c(metabolites_list, list(h[[taxa2]]))
    }

    # If nothing collected, store NULL
    if (length(metabolites_list) == 0) {
      result[[paste(taxa1, taxa2, sep = "_")]] <- NULL
      next
    }

    # Compute consensus metabolites
    if (method == "intersect") {
      consensus <- Reduce(intersect, metabolites_list)
    } else {
      consensus <- unique(unlist(metabolites_list))
    }

    result[[paste(taxa1, taxa2, sep = "_")]] <- consensus
  }

  return(result)
}


