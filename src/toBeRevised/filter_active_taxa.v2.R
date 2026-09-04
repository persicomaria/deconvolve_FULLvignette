## ============================================================================
##  filter_active_taxa()
## ============================================================================
library(dplyr)

filter_active_taxa <- function(combined,
                               prevalence_min_traj  = 3,
                               prevalence_threshold = 1e-6,
                               abundance_min_total   = 1e-4,   # 0.01%
                               abundance_agg         = c("sum", "mean")) {
  
  abundance_agg <- match.arg(abundance_agg)
  n_traj <- length(unique(combined$trajectory))
  
  if (prevalence_min_traj > n_traj) {
    warning("prevalence_min_traj (", prevalence_min_traj,
            ") exceeds available trajectories (", n_traj, "); using ", n_traj, ".")
    prevalence_min_traj <- n_traj
  }
  
  taxon_summary <- combined %>%
    mutate(level = pmax(wStart, wHat, na.rm = TRUE)) %>%
    group_by(taxon) %>%
    summarise(
      n_prevalent = sum(level > prevalence_threshold, na.rm = TRUE),
      total_level = sum(level, na.rm = TRUE),
      mean_level  = mean(level, na.rm = TRUE),
      .groups     = "drop"
    )
  
  abundance_value <- if (abundance_agg == "sum") taxon_summary$total_level else taxon_summary$mean_level
  
  keep <- taxon_summary$n_prevalent >= prevalence_min_traj &
    abundance_value           >= abundance_min_total
  
  active_taxa <- taxon_summary$taxon[keep]
  
  message(
    "Prevalence+abundance filter: ", length(active_taxa), " of ", nrow(taxon_summary),
    " taxa retained (prevalence >= ", prevalence_min_traj, " traj @ level > ",
    prevalence_threshold, "; ", abundance_agg, "(level) >= ", abundance_min_total, ")"
  )
  
  active_taxa
}

## ============================================================================
##  cap_top_n_taxa() - FIXED & SAFE RETAIN LOGIC
## ============================================================================
cap_top_n_taxa <- function(combined, active_taxa, top_n = 30,
                           rank_by = c("total_abundance", "abs_delta")) {
  rank_by <- match.arg(rank_by)
  
  if (length(active_taxa) == 0) {
    warning("cap_top_n_taxa: active_taxa is empty; returning empty vector.")
    return(character(0))
  }
  
  sub <- combined %>% filter(taxon %in% active_taxa)
  
  if (rank_by == "total_abundance") {
    ranked <- sub %>%
      mutate(level = pmax(wStart, wHat, na.rm = TRUE)) %>%
      group_by(taxon) %>%
      summarise(score = sum(level, na.rm = TRUE), .groups = "drop")
  } else if (rank_by == "abs_delta") {
    ranked <- sub %>%
      mutate(abs_d = abs(wHat - wStart)) %>%
      group_by(taxon) %>%
      summarise(score = sum(abs_d, na.rm = TRUE), .groups = "drop")
  }
  
  ranked <- ranked %>% arrange(desc(score))
  kept   <- head(ranked$taxon, top_n)
  
  message("cap_top_n_taxa: Capped from ", length(active_taxa), " to ",
          length(kept), " taxa (ranked by ", rank_by, ")")
  
  return(kept)
}