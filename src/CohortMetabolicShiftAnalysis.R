# ============================================================================
# Cohort-level metabolic-potential transitions
# ============================================================================

library(tidyverse)
setwd("Y:/000020-Shares/999990-rcxag/Projects/1_Internal/1_MethodDevelopment/deconvolve_FULLvignette-main")

load("pairwise_reconstruction_errors_and_distances.rdata")
load("pairwise_reconstruction_metabolic_profiles.rdata")


# ----------------------------------------------------------------------------
# 1. Optimal reference for each healthy sample
# ----------------------------------------------------------------------------

healthy_names   <- rownames(pred_err_matrix)
reference_names <- colnames(pred_err_matrix)

best_reference <- reference_names[
  apply(pred_err_matrix, 1, which.min)
]

pair_names <- paste0(
  healthy_names,
  "_",
  best_reference
)


# ----------------------------------------------------------------------------
# 2. Extract D_hat for the 32 optimal reconstruction trajectories
# ----------------------------------------------------------------------------

D_hat_optimal <- matrix(
  NA_real_,
  nrow = nrow(D_start),
  ncol = length(healthy_names),
  dimnames = list(
    metabolite = rownames(D_start),
    trajectory = pair_names
  )
)

for (i in seq_along(healthy_names)) {
  
  hea <- healthy_names[i]
  pat <- best_reference[i]
  
  D_hat_optimal[, i] <- D_hat[, hea, pat]
}


# ----------------------------------------------------------------------------
# 3. Trajectory metadata
# ----------------------------------------------------------------------------

trajectory_info <- tibble(
  trajectory = colnames(D_hat_optimal),
  healthy = healthy_names,
  attractor = best_reference
)


# ----------------------------------------------------------------------------
# 4. Transition classification
# ----------------------------------------------------------------------------

classify_transition <- function(a, b) {
  
  if (a == b) {
    return("No change")
    
  } else if (a < 0 & b < 0) {
    return(
      ifelse(
        b > a,
        "NeglessNeg",
        "NegmoreNeg"
      )
    )
    
  } else if (a < 0 & b >= 0) {
    return(
      ifelse(
        b > 0,
        "NegPos",
        "Neg0"
      )
    )
    
  } else if (a == 0 & b != 0) {
    return(
      ifelse(
        b > 0,
        "0Pos",
        "0Neg"
      )
    )
    
  } else if (a > 0 & b <= 0) {
    return(
      ifelse(
        b < 0,
        "PosNeg",
        "Pos0"
      )
    )
    
  } else if (a > 0 & b > 0) {
    return(
      ifelse(
        b >= a,
        "PosmorePos",
        "PoslessPos"
      )
    )
    
  } else {
    return("Unknown")
  }
}

transition_matrix <- matrix(
  mapply(
    classify_transition,
    D_start[, healthy_names],
    D_hat_optimal
  ),
  nrow = nrow(D_start),
  ncol = length(healthy_names),
  dimnames = list(
    rownames(D_start),
    pair_names
  )
)

# -------------------------------------------------------------------------
# Distribution of transition categories across all metabolite × trajectory
# combinations
# -------------------------------------------------------------------------

table(c(transition_matrix))


# -------------------------------------------------------------------------
# Metabolite-level transition counts
# -------------------------------------------------------------------------

transition_summary <- as.data.frame(transition_matrix) %>%
  rownames_to_column("metabolite") %>%
  pivot_longer(
    -metabolite,
    names_to = "trajectory",
    values_to = "transition"
  ) %>%
  count(
    metabolite,
    transition,
    name = "n"
  ) %>%
  complete(
    metabolite,
    transition = c(
      "NegmoreNeg",
      "NeglessNeg",
      "NegPos",
      "Neg0",
      "0Neg",
      "0Pos",
      "Pos0",
      "PosNeg",
      "PoslessPos",
      "PosmorePos",
      "No change"
    ),
    fill = list(n = 0)
  )
metabolite_summary <- transition_summary %>%
  group_by(metabolite) %>%
  summarise(
    n_no_change = n[transition == "No change"],
    
    # True sign reversals
    n_sign_reversal =
      n[transition == "NegPos"] +
      n[transition == "PosNeg"],
    
    # Transitions to/from exact zero
    n_zero_transition =
      n[transition == "Neg0"] +
      n[transition == "0Neg"] +
      n[transition == "0Pos"] +
      n[transition == "Pos0"],
    
    # Magnitude-only changes with sign preserved
    n_magnitude_change =
      n[transition == "NegmoreNeg"] +
      n[transition == "NeglessNeg"] +
      n[transition == "PosmorePos"] +
      n[transition == "PoslessPos"],
    
    n_changed = ncol(transition_matrix) - n_no_change,
    
    .groups = "drop"
  )


metabolite_overall_summary <- tibble(
  measure = c(
    "All metabolites",
    "Changed in at least one trajectory",
    "Magnitude change in at least one trajectory",
    "Zero transition in at least one trajectory",
    "Sign reversal in at least one trajectory"
  ),
  n = c(
    nrow(metabolite_summary),
    
    sum(
      metabolite_summary$n_changed > 0
    ),
    
    sum(
      metabolite_summary$n_magnitude_change > 0
    ),
    
    sum(
      metabolite_summary$n_zero_transition > 0
    ),
    
    sum(
      metabolite_summary$n_sign_reversal > 0
    )
  )
) %>%
  mutate(
    percent_all = 100 * n / nrow(metabolite_summary)
  )

metabolite_overall_summary


n_all <- nrow(metabolite_summary)

n_changed <- sum(
  metabolite_summary$n_changed > 0
)

n_magnitude <- sum(
  metabolite_summary$n_magnitude_change > 0
)

n_zero <- sum(
  metabolite_summary$n_zero_transition > 0
)

n_reversal <- sum(
  metabolite_summary$n_sign_reversal > 0
)

cat(
  "All metabolites:", n_all, "\n",
  "Changed in at least one trajectory:", n_changed,
  sprintf("(%.1f%% of all metabolites)\n", 100 * n_changed / n_all),
  
  "Among changed metabolites:\n",
  
  "  Magnitude change:", n_magnitude,
  sprintf("(%.1f%%)\n", 100 * n_magnitude / n_changed),
  
  "  Zero transition:", n_zero,
  sprintf("(%.1f%%)\n", 100 * n_zero / n_changed),
  
  "  Sign reversal:", n_reversal,
  sprintf("(%.1f%%)\n", 100 * n_reversal / n_changed)
)

metabolite_summary %>%
  filter(
    n_no_change == 32 |
      n_magnitude_change == 32 |
      n_zero_transition == 32 |
      n_sign_reversal == 32
  ) %>%
  mutate(
    category_32 = case_when(
      n_no_change == 32 ~ "No change",
      n_magnitude_change == 32 ~ "Magnitude change",
      n_zero_transition == 32 ~ "Zero transition",
      n_sign_reversal == 32 ~ "Sign reversal"
    )
  ) %>%
  select(
    metabolite,
    category_32
  ) %>%
  arrange(category_32, metabolite)


c(
  no_change = sum(metabolite_summary$n_no_change == 32),
  magnitude_change = sum(metabolite_summary$n_magnitude_change == 32),
  zero_transition = sum(metabolite_summary$n_zero_transition == 32),
  sign_reversal = sum(metabolite_summary$n_sign_reversal == 32)
)


consistent_magnitude <- transition_summary %>%
  filter(
    metabolite %in% metabolite_summary$metabolite[
      metabolite_summary$n_magnitude_change == 32
    ],
    transition %in% c(
      "NegmoreNeg",
      "NeglessNeg",
      "PosmorePos",
      "PoslessPos"
    ),
    n > 0
  ) %>%
  group_by(metabolite) %>%
  summarise(
    n_transition_types = n(),
    transition = if (n() == 1) first(transition) else "Mixed",
    .groups = "drop"
  )

table(consistent_magnitude$transition)



# ============================================================================
# Attractor-specific metabolic-potential transitions
# ============================================================================

# ----------------------------------------------------------------------------
# 1. Convert transition matrix to long format and add attractor
# ----------------------------------------------------------------------------

metabolite_trajectory_long <- as.data.frame(transition_matrix) %>%
  rownames_to_column("metabolite") %>%
  pivot_longer(
    -metabolite,
    names_to = "trajectory",
    values_to = "transition"
  ) %>%
  left_join(
    trajectory_info,
    by = "trajectory"
  )

# sanity check
table(
  metabolite_trajectory_long$attractor,
  useNA = "ifany"
)


# ----------------------------------------------------------------------------
# 2. Number of trajectories belonging to each attractor
# ----------------------------------------------------------------------------

attractor_n <- trajectory_info %>%
  count(
    attractor,
    name = "n_trajectories"
  )

attractor_n


# ----------------------------------------------------------------------------
# 3. Count metabolic transitions within each attractor
# ----------------------------------------------------------------------------

metabolite_attractor_long <- metabolite_trajectory_long %>%
  count(
    attractor,
    metabolite,
    transition,
    name = "count"
  ) %>%
  complete(
    attractor,
    metabolite,
    transition = c(
      "NegmoreNeg",
      "NeglessNeg",
      "NegPos",
      "Neg0",
      "0Neg",
      "0Pos",
      "Pos0",
      "PosNeg",
      "PoslessPos",
      "PosmorePos",
      "No change"
    ),
    fill = list(count = 0)
  ) %>%
  left_join(
    attractor_n,
    by = "attractor"
  ) %>%
  mutate(
    proportion = count / n_trajectories
  )


attractor_consistency <- metabolite_attractor_long %>%
  filter(count > 0) %>%
  group_by(
    attractor,
    metabolite
  ) %>%
  summarise(
    n_transition_types = n(),
    max_proportion = max(proportion),
    dominant_transition = transition[which.max(proportion)],
    .groups = "drop"
  )

attractor_consistency %>%
  group_by(attractor) %>%
  summarise(
    n_trajectories = first(
      attractor_n$n_trajectories[
        match(attractor, attractor_n$attractor)
      ]
    ),
    n_metabolites = n(),
    n_fully_consistent = sum(max_proportion == 1),
    pct_fully_consistent = 100 * mean(max_proportion == 1),
    .groups = "drop"
  )


# only on main attractors


main_attractors <- c(
  "pat1",
  "pat8",
  "pat9",
  "pat10"
)

table(
  attractor_consistency$dominant_transition[
    attractor_consistency$attractor %in% main_attractors &
      attractor_consistency$max_proportion == 1
  ],
  attractor_consistency$attractor[
    attractor_consistency$attractor %in% main_attractors &
      attractor_consistency$max_proportion == 1
  ]
)



consistent_by_attractor <- attractor_consistency %>%
  filter(
    attractor %in% main_attractors,
    max_proportion == 1
  ) %>%
  select(
    metabolite,
    attractor,
    transition = dominant_transition
  ) %>%
  pivot_wider(
    names_from = attractor,
    values_from = transition
  )

consistent_by_attractor

consistent_all4 <- consistent_by_attractor %>%
  filter(
    if_all(
      all_of(main_attractors),
      ~ !is.na(.x)
    )
  )

nrow(consistent_all4)


attractor_dependent_all4 <- consistent_all4 %>%
  rowwise() %>%
  mutate(
    n_transition_types = n_distinct(
      c_across(all_of(main_attractors))
    )
  ) %>%
  ungroup() %>%
  filter(
    n_transition_types > 1
  )

nrow(attractor_dependent_all4)

attractor_dependent_all4

direction_switch_all4 <- attractor_dependent_all4 %>%
  filter(
    (
      if_any(
        all_of(main_attractors),
        ~ .x == "PosmorePos"
      ) &
        if_any(
          all_of(main_attractors),
          ~ .x == "PoslessPos"
        )
    ) |
      (
        if_any(
          all_of(main_attractors),
          ~ .x == "NegmoreNeg"
        ) &
          if_any(
            all_of(main_attractors),
            ~ .x == "NeglessNeg"
          )
      )
  )

nrow(direction_switch_all4)

direction_switch_all4


pat10_zero_transitions <- metabolite_attractor_long %>%
  filter(
    attractor == "pat10",
    proportion == 1,
    transition %in% c(
      "0Neg",
      "0Pos",
      "Neg0",
      "Pos0"
    )
  ) %>%
  select(
    metabolite,
    transition,
    count,
    n_trajectories
  ) %>%
  arrange(
    transition,
    metabolite
  )

pat10_zero_transitions

pat10_zero_metabolites <- pat10_zero_transitions$metabolite

metabolite_attractor_long %>%
  filter(
    metabolite %in% pat10_zero_metabolites,
    attractor %in% main_attractors,
    count > 0
  ) %>%
  select(
    metabolite,
    attractor,
    transition,
    count,
    n_trajectories,
    proportion
  ) %>%
  arrange(
    metabolite,
    factor(attractor, levels = main_attractors),
    desc(proportion)
  )

main_attractors <- c(
  "pat1",
  "pat8",
  "pat9",
  "pat10"
)

zero_attractor_specific <- metabolite_attractor_long %>%
  filter(
    attractor %in% main_attractors,
    transition %in% c("0Neg", "0Pos")
  ) %>%
  
  # one row = metabolite × transition,
  # columns = counts in individual attractors
  select(
    metabolite,
    transition,
    attractor,
    count,
    proportion
  ) %>%
  pivot_wider(
    names_from = attractor,
    values_from = c(count, proportion),
    values_fill = 0
  ) %>%
  
  rowwise() %>%
  mutate(
    
    # In how many attractors does this transition occur in 100% trajectories?
    n_attractors_100 = sum(
      c_across(
        all_of(
          paste0("proportion_", main_attractors)
        )
      ) >0.8
    ),
    
    # Counts in attractors where the transition is NOT 100%
    max_count_other = max(
      c_across(
        all_of(
          paste0("count_", main_attractors)
        )
      )[
        c_across(
          all_of(
            paste0("proportion_", main_attractors)
          )
        ) < 1
      ],
      na.rm = TRUE
    )
  ) %>%
  ungroup() %>%
  
  filter(
    n_attractors_100 >= 1,
    n_attractors_100 <= 2,
    max_count_other <= 1
  )

zero_attractor_specific %>%
  select(
    metabolite,
    transition,
    starts_with("count_"),
    starts_with("proportion_"),
    n_attractors_100,
    max_count_other
  )

zero_attractor_specific_to_show <- unique(
  zero_attractor_specific$metabolite
)

min_events <- 20

metabolites_to_show <- metabolite_summary %>%
  filter(
    n_sign_reversal >= min_events |
      n_zero_transition >= min_events
  ) %>%
  pull(metabolite)

length(metabolites_to_show)
# 35

selected_metabolites <- metabolite_summary %>%
  filter(
    n_sign_reversal >= min_events |
      n_zero_transition >= min_events
  ) %>%
  mutate(
    selection_type = case_when(
      n_sign_reversal >= min_events &
        n_zero_transition >= min_events ~
        "Sign reversal + zero transition",
      
      n_sign_reversal >= min_events ~
        "Sign reversal",
      
      n_zero_transition >= min_events ~
        "Zero transition"
    )
  ) %>%
  arrange(
    selection_type,
    desc(pmax(n_sign_reversal, n_zero_transition))
  )

selected_metabolites
table(selected_metabolites$selection_type)


magnitude_attractor_specific <- consistent_by_attractor %>%
  filter(
    if_all(
      all_of(main_attractors),
      ~ !is.na(.x)
    )
  ) %>%
  rowwise() %>%
  mutate(
    
    has_pos_increase = any(
      c_across(all_of(main_attractors)) == "PosmorePos"
    ),
    
    has_pos_decrease = any(
      c_across(all_of(main_attractors)) == "PoslessPos"
    ),
    
    has_neg_increase = any(
      c_across(all_of(main_attractors)) == "NegmoreNeg"
    ),
    
    has_neg_decrease = any(
      c_across(all_of(main_attractors)) == "NeglessNeg"
    ),
    
    attractor_specific_magnitude =
      (has_pos_increase & has_pos_decrease) |
      (has_neg_increase & has_neg_decrease)
    
  ) %>%
  ungroup() %>%
  filter(
    attractor_specific_magnitude
  )

nrow(magnitude_attractor_specific)

magnitude_attractor_specific

# ============================================================================
# Final metabolite selection for transition heatmap
# ============================================================================

# ----------------------------------------------------------------------------
# 1. Metabolites selected from cohort-level patterns
# ----------------------------------------------------------------------------

# Recurrent sign reversals in at least 20/32 trajectories
sign_reversal_to_show <- metabolite_summary %>%
  filter(
    n_sign_reversal >= 20
  ) %>%
  pull(metabolite)


# Recurrent transitions to/from zero in at least 20/32 trajectories
zero_transition_to_show <- metabolite_summary %>%
  filter(
    n_zero_transition >= 20
  ) %>%
  pull(metabolite)


# Representative subset of attractor-specific magnitude changes
set.seed(123)

magnitude_to_show_15 <- sample(
  magnitude_attractor_specific$metabolite,
  size = 15
)


# ----------------------------------------------------------------------------
# 2. Add metabolites highlighted in the individual hea27 -> pat6 analysis
# ----------------------------------------------------------------------------

# Replace by the KEGG compound IDs highlighted in the triplet analysis
triplet_hea27_pat6_metabolites <- c(
  "C00133",
  "C00882",
  "C00094",
  "C19706",
  "C01050",
  "C00083",
  "C22178",
  "C00342",
  "C03345",
  "C00199",
  "C00894",
  "C02232",
  "C02133"
)

# ----------------------------------------------------------------------------
# 3. Combine all metabolites selected for visualization
# ----------------------------------------------------------------------------

metabolites_to_show <- unique(c(
  sign_reversal_to_show,
  zero_transition_to_show,
  zero_attractor_specific_to_show,
  magnitude_to_show_15,
  triplet_hea27_pat6_metabolites
))

cat(
  "Metabolites before label-length filtering:",
  length(metabolites_to_show),
  "\n"
)


# ----------------------------------------------------------------------------
# 4. Add KEGG metabolite names
#
# KEGG_metabolite_names:
# data frame with columns ID and name
# containing both COMPOUND and GLYCAN entries
# ----------------------------------------------------------------------------
load("DataRR/KEGG_metabolite_names.rda")

metabolite_names_selected <- KEGG_metabolite_names$name[
  match(
    metabolites_to_show,
    KEGG_metabolite_names$ID
  )
]

metabolite_labels_selected <- ifelse(
  is.na(metabolite_names_selected) |
    metabolite_names_selected == "",
  metabolites_to_show,
  paste0(
    metabolite_names_selected,
    " (",
    metabolites_to_show,
    ")"
  )
)


# ----------------------------------------------------------------------------
# 5. Remove metabolites with excessively long display names
#
# This filtering is applied only for visualization.
# ----------------------------------------------------------------------------

max_label_length <- 65

label_info <- tibble(
  metabolite = metabolites_to_show,
  name = metabolite_names_selected,
  label = metabolite_labels_selected,
  label_length = nchar(metabolite_labels_selected)
)

removed_long_labels <- label_info %>%
  filter(
    label_length > max_label_length
  ) %>%
  arrange(
    desc(label_length)
  )

print(removed_long_labels)


metabolites_to_show <- label_info %>%
  filter(
    label_length <= max_label_length
  ) %>%
  pull(metabolite)

cat(
  "Metabolites retained for transition heatmap:",
  length(metabolites_to_show),
  "\n"
)


# ----------------------------------------------------------------------------
# 6. Prepare transition matrix for visualization
# ----------------------------------------------------------------------------

transition_matrix_plot <- transition_matrix[
  metabolites_to_show,
  ,
  drop = FALSE
]


# ----------------------------------------------------------------------------
# 7. Order trajectories by reconstruction attractor
# ----------------------------------------------------------------------------

#main_attractors <- c(
#  "pat1",
#  "pat8",
#  "pat9",
#  "pat10"
#)
main_attractors <- attractor_order

main_trajectory_info <- trajectory_info %>%
  filter(
    attractor %in% main_attractors
  ) %>%
  mutate(
    attractor = factor(
      attractor,
      levels = main_attractors
    )
  ) %>%
  arrange(
    attractor,
    healthy
  )


# ----------------------------------------------------------------------------
# 8. Cluster metabolites using their complete categorical trajectory profiles
#    across the four main attractors
# ----------------------------------------------------------------------------

main_trajectories <- main_trajectory_info$trajectory

cluster_input <- transition_matrix_plot[
  ,
  main_trajectories,
  drop = FALSE
]


# Hamming distance:
# fraction of trajectories in which two metabolites have different
# transition categories

hamming_dist <- function(x) {
  
  n <- nrow(x)
  
  d <- matrix(
    0,
    nrow = n,
    ncol = n
  )
  
  for (i in seq_len(n - 1)) {
    
    for (j in (i + 1):n) {
      
      d[i, j] <- mean(
        x[i, ] != x[j, ]
      )
      
      d[j, i] <- d[i, j]
    }
  }
  
  as.dist(d)
}


row_clustering <- hclust(
  hamming_dist(cluster_input),
  method = "average"
)

metabolite_order <- rownames(cluster_input)[
  row_clustering$order
]


# ----------------------------------------------------------------------------
# 9. Final metabolite labels in clustered order
# ----------------------------------------------------------------------------

metabolite_names <- KEGG_metabolite_names$name[
  match(
    metabolite_order,
    KEGG_metabolite_names$ID
  )
]

metabolite_labels <- ifelse(
  is.na(metabolite_names) |
    metabolite_names == "",
  metabolite_order,
  paste0(
    metabolite_names,
    " (",
    metabolite_order,
    ")"
  )
)

names(metabolite_labels) <- metabolite_order


# ============================================================================
# 10. Multi-panel transition heatmap
# ============================================================================

library(ComplexHeatmap)
library(grid)


# Original transition colours
transition_colors <- c(
  "NegmoreNeg" = "navyblue",
  "NeglessNeg" = "royalblue2",
  "0Neg"       = "turquoise",
  "Neg0"       = "lightblue",
  "PosNeg"     = "violet",
  "Pos0"       = "lightyellow",
  "0Pos"       = "pink",
  "NegPos"     = "yellow",
  "PoslessPos" = "tomato2",
  "PosmorePos" = "darkred",
  "No change"  = "white",
  "Unknown"    = "green"
)


ht_list <- NULL


for (pat in main_attractors) {
  
  trajs <- main_trajectory_info %>%
    filter(
      attractor == pat
    ) %>%
    pull(trajectory)
  
  mat_pat <- transition_matrix_plot[
    metabolite_order,
    trajs,
    drop = FALSE
  ]
  
  n_pat <- length(trajs)
  
  
  ht <- Heatmap(
    mat_pat,
    
    name = if (pat == "pat10") {
      "Transition"
    } else {
      paste0("Transition_", pat)
    },
    
    col = transition_colors,
    
    column_title = paste0(
      pat,
      " (n = ",
      n_pat,
      ")"
    ),
    
    column_title_rot = ifelse(
      n_pat <= 3,
      45,
      0
    ),
    
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    
    show_row_names = pat == "pat1",
    row_names_side = "left",
    row_labels = metabolite_labels[
      rownames(mat_pat)
    ],
    
    row_names_gp = gpar(
      fontsize = 7
    ),
    
    show_column_names = TRUE,
    
    column_names_gp = gpar(
      fontsize = 7
    ),
    
    column_names_rot = 45,
    
    rect_gp = gpar(
      col = "white",
      lwd = 0.4
    ),
    
    border = TRUE,
    
    show_heatmap_legend = FALSE
  )
  
  
  if (is.null(ht_list)) {
    
    ht_list <- ht
    
  } else {
    
    ht_list <- ht_list + ht
  }
}


transition_legend_order <- c(
  "NegmoreNeg",
  "NeglessNeg",
  "Neg0",
  "0Neg",
  "NegPos",
  "No change",
  "PosNeg",
  "0Pos",
  "Pos0",
  "PoslessPos",
  "PosmorePos"
)

transition_legend <- Legend(
  title = "Transition",
  labels = transition_legend_order,
  legend_gp = gpar(
    fill = transition_colors[transition_legend_order]
  )
)

# ----------------------------------------------------------------------------
# 11. Export
# ----------------------------------------------------------------------------

pdf(
  "Figure_metabolic_transition_heatmap.pdf",
  width = 11,
  height = 8,
  bg = "white"
)

draw(
  ht_list,
  heatmap_legend_side = "right",
  heatmap_legend_list = list(
    transition_legend
  ),
  padding = unit(
    c(2, 10, 2, 10),
    "mm"
  )
)

dev.off()
