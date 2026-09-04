## ============================================================================
##  filter_active_taxa()
##
##  Decide which taxa are worth showing in Heatmaps A (abundance) and B
##  (delta), given the full `combined` long data frame (output of
##  classify_trajectory_status()).
##
##  A taxon must pass BOTH filters simultaneously:
##
##   1) Prevalence filter   -- present (level > prevalence_threshold) in at
##                              least `prevalence_min_traj` trajectories.
##   2) Abundance filter    -- sum (or mean) of that taxon's abundance across
##                              all trajectories >= abundance_min_total.
##
##  "Level" per taxon x trajectory = max(wStart, wHat). Using the max (not
##  wHat alone) is deliberate: a "removed" taxon (wStart high, wHat ~ 0) would
##  otherwise almost always fail an abundance filter based on wHat alone and
##  vanish from exactly the figure meant to show it disappearing. Likewise an
##  "increased"/"extra" taxon (wStart ~ 0, wHat high) is still correctly
##  captured since max() picks up wHat.
##
##  If `prevalence_min_traj` exceeds the number of trajectories actually
##  available, it is capped to that number (with a warning) rather than
##  silently returning zero taxa.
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
            ") exceeds the number of available trajectories (", n_traj,
            "); using ", n_traj, " instead.")
    prevalence_min_traj <- n_traj
  }

  taxon_summary <- combined %>%
    mutate(level = pmax(wStart, wHat, na.rm = TRUE)) %>%
    group_by(taxon) %>%
    summarise(
      n_prevalent = sum(level > prevalence_threshold),
      total_level = sum(level),
      mean_level  = mean(level),
      .groups = "drop"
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
##  cap_top_n_taxa()
##
##  Second line of defense if the heatmap is still too large after
##  filter_active_taxa(): restrict further to the top_n taxa ranked by total
##  abundance (or by |delta|, i.e. magnitude of change -- useful when the
##  figure's point is "what changed the most" rather than "what's most
##  abundant"). Returns a taxon vector, intended to be intersected with the
##  output of filter_active_taxa().
## ============================================================================
cap_top_n_taxa <- function(combined, active_taxa, top_n = 60,
                           rank_by = c("total_abundance", "abs_delta")) {
  rank_by <- match.arg(rank_by)
  sub <- combined[combined$taxon %in% active_taxa, ]

  if (rank_by == "total_abundance") {
    ranked <- sub %>%
      mutate(level = pmax(wStart, wHat, na.rm = TRUE)) %>%
      group_by(taxon) %>%
      summarise(score = sum(level), .groups = "drop")
  } else {
    ranked <- sub %>%
      group_by(taxon) %>%
      summarise(score = sum(abs(delta), na.rm = TRUE), .groups = "drop")
  }

  ranked <- ranked[order(-ranked$score), ]
  kept   <- head(ranked$taxon, top_n)

  message("cap_top_n_taxa: capped from ", length(active_taxa), " to ",
          length(kept), " taxa (ranked by ", rank_by, ")")
  kept
}
