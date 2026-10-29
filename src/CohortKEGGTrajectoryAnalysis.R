# ============================================================================
# Cohort-level KEGG module trajectory analysis
# ============================================================================

library(dplyr)
library(tidyr)
library(purrr)
library(tibble)

# ----------------------------------------------------------------------------
# 1. Project setup
# ----------------------------------------------------------------------------

setwd(
  "Y:/000020-Shares/999990-rcxag/Projects/1_Internal/1_MethodDevelopment/deconvolve_FULLvignette-main"
)

# KEGG module functions
source("KEGG/kegg_module_activity/kegg_module_structure.R")
source("KEGG/kegg_module_activity/kegg_module_engines.R")
source("KEGG/kegg_module_activity/kegg_module_activity.R")
source("KEGG/kegg_module_triplet/FunctionsTripletAnalysis_corrected.R")


# ----------------------------------------------------------------------------
# 2. Load cohort data
# ----------------------------------------------------------------------------

load("DataRR/reordered.listOfDataFramesBoth.rda")
load("DataRR/kosbyspe_25816_331.rda")
load("DataRR/keggModules_detailed_flat.rda")
load("DataRR/newNAMS_updated-3-9-2026.rda")

load("pairwise_reconstruction_errors_and_distances.rdata")


# ----------------------------------------------------------------------------
# 3. Prepare reusable KEGG module objects
# ----------------------------------------------------------------------------

module_cache <- build_module_cache(
  detailed_flat
)

module_topology_df <- classify_all_modules_topology(
  module_cache
)

# ----------------------------------------------------------------------------
# 4. Identify optimal reference / reconstruction attractor
# ----------------------------------------------------------------------------

healthy_names   <- rownames(pred_err_matrix)
reference_names <- colnames(pred_err_matrix)

best_reference <- reference_names[
  apply(
    pred_err_matrix,
    1,
    which.min
  )
]

trajectory_info <- tibble(
  healthy = healthy_names,
  attractor = best_reference,
  pair_id = paste0(
    healthy_names,
    "_",
    best_reference
  )
)

print(trajectory_info)

cat("\nAttractor sizes:\n")
print(
  table(trajectory_info$attractor)
)


# ----------------------------------------------------------------------------
# 5. Helper: build module activity for a bacterial composition
# ----------------------------------------------------------------------------

evaluate_module_activity_from_bacteria <- function(bacteria_present) {
  
  profile <- build_individual_ko_profile(
    ko_by_spe = kosbyspe,
    bacteria_present = bacteria_present,
    build_support_table = FALSE
  )
  
  module_activity <- evaluate_all_modules_for_individual_basic(
    profile = profile,
    module_cache = module_cache,
    module_topology_df = module_topology_df
  )
  
  module_df <- module_topology_df %>%
    left_join(
      module_activity$summary,
      by = intersect(
        names(module_topology_df),
        names(module_activity$summary)
      )
    )
  
  module_df
}


# ----------------------------------------------------------------------------
# 6. Cache module activity for all 32 healthy starting communities
# ----------------------------------------------------------------------------

cat("\nBuilding healthy module activity cache...\n")

healthy_module_cache <- setNames(
  vector(
    "list",
    length(healthy_names)
  ),
  healthy_names
)

for (hea in healthy_names) {
  
  healthy_id <- as.integer(
    sub(
      "^hea",
      "",
      hea
    )
  )
  
  abundance <- reordered.listOfDataFramesH[[healthy_id]]
  
  bacteria_present <- rownames(abundance)[
    !is.na(abundance$V2) &
      abundance$V2 > 0
  ]
  
  healthy_module_cache[[hea]] <-
    evaluate_module_activity_from_bacteria(
      bacteria_present
    )
  
  cat(
    "  ",
    hea,
    " done\n"
  )
}


# ----------------------------------------------------------------------------
# 7. Cache module activity for all reference communities that are actually used
# ----------------------------------------------------------------------------

used_attractors <- unique(
  trajectory_info$attractor
)

cat("\nBuilding reference module activity cache...\n")

reference_module_cache <- setNames(
  vector(
    "list",
    length(used_attractors)
  ),
  used_attractors
)

for (pat in used_attractors) {
  
  reference_id <- as.integer(
    sub(
      "^pat",
      "",
      pat
    )
  )
  
  abundance <- reordered.listOfDataFramesCRC[[reference_id]]
  
  bacteria_present <- rownames(abundance)[
    !is.na(abundance$V2) &
      abundance$V2 > 0
  ]
  
  reference_module_cache[[pat]] <-
    evaluate_module_activity_from_bacteria(
      bacteria_present
    )
  
  cat(
    "  ",
    pat,
    " done\n"
  )
}


# ----------------------------------------------------------------------------
# 8. Run reconstructed module activity and triplet analysis for all
#    32 optimal trajectories
# ----------------------------------------------------------------------------

RESULT_DIR <- file.path(
  "PairwiseWirbellCohortDeconvolutionSeptember2025",
  "resultsRevB"
)

cat("\nRunning cohort triplet analysis...\n")

module_trajectory_list <- vector(
  "list",
  nrow(trajectory_info)
)

for (i in seq_len(nrow(trajectory_info))) {
  
  hea <- trajectory_info$healthy[i]
  pat <- trajectory_info$attractor[i]
  pair_id <- trajectory_info$pair_id[i]
  
  cat(
    "[",
    i,
    "/",
    nrow(trajectory_info),
    "] ",
    pair_id,
    "\n",
    sep = ""
  )
  
  # --------------------------------------------------------------------------
  # Start and reference module activity from cache
  # --------------------------------------------------------------------------
  
  start_module_df <- healthy_module_cache[[hea]]
  ref_module_df   <- reference_module_cache[[pat]]
  
  
  # --------------------------------------------------------------------------
  # Load pair-specific reconstructed bacterial composition
  # --------------------------------------------------------------------------
  
  deconvolution_file <- file.path(
    RESULT_DIR,
    paste0(
      "proc_res_WvecRescaled_ReverseB_smat18Sept2025_",
      pair_id,
      ".rda"
    )
  )
  
  if (!file.exists(deconvolution_file)) {
    
    warning(
      "Missing reconstruction file: ",
      deconvolution_file
    )
    
    next
  }
  
  tmp_env <- new.env(
    parent = emptyenv()
  )
  
  load(
    deconvolution_file,
    envir = tmp_env
  )
  
  if (!exists(
    "result2",
    envir = tmp_env
  )) {
    
    warning(
      "Object result2 missing in: ",
      deconvolution_file
    )
    
    next
  }
  
  reconstructed_abundance <-
    tmp_env$result2$wHat
  
  
  # --------------------------------------------------------------------------
  # Reconstructed bacteria
  # --------------------------------------------------------------------------
  
  reconstructed_bacteria <- names(
    reconstructed_abundance
  )[
    !is.na(reconstructed_abundance) &
      reconstructed_abundance > 0
  ]
  
  
  # --------------------------------------------------------------------------
  # Reconstructed module activity
  # --------------------------------------------------------------------------
  
  rec_module_df <-
    evaluate_module_activity_from_bacteria(
      reconstructed_bacteria
    )
  
  
  # --------------------------------------------------------------------------
  # Triplet analysis
  # --------------------------------------------------------------------------
  
  triplet_df <- triplet_module_analysis(
    pair_id = pair_id,
    start_module_df = start_module_df,
    rec_module_df = rec_module_df,
    ref_module_df = ref_module_df
  )
  
  
  # --------------------------------------------------------------------------
  # Add cohort metadata
  # --------------------------------------------------------------------------
  
  triplet_df <- triplet_df %>%
    mutate(
      healthy = hea,
      attractor = pat,
      .before = 1
    )
  
  
  module_trajectory_list[[i]] <-
    triplet_df
}


# ----------------------------------------------------------------------------
# 9. Combine all trajectories into one cohort-level table
# ----------------------------------------------------------------------------

module_trajectory_cohort <- bind_rows(
  module_trajectory_list
)

cat(
  "\nDimensions of module_trajectory_cohort:\n"
)

print(
  dim(module_trajectory_cohort)
)

cat(
  "\nNumber of unique trajectories:\n"
)

print(
  n_distinct(
    module_trajectory_cohort$pair_id
  )
)

cat(
  "\nNumber of unique KEGG modules:\n"
)

print(
  n_distinct(
    module_trajectory_cohort$module_id
  )
)


# ----------------------------------------------------------------------------
# 10. Basic sanity checks
# ----------------------------------------------------------------------------

# Number of modules per trajectory
modules_per_trajectory <- module_trajectory_cohort %>%
  count(
    pair_id,
    name = "n_modules"
  )

print(
  modules_per_trajectory
)

# All trajectories should contain the same number of evaluated modules
stopifnot(
  length(
    unique(
      modules_per_trajectory$n_modules
    )
  ) == 1
)


# ----------------------------------------------------------------------------
# 11. Overall cohort distribution of module trajectory categories
# ----------------------------------------------------------------------------

module_trajectory_summary <- module_trajectory_cohort %>%
  count(
    trajectory,
    name = "n"
  ) %>%
  mutate(
    proportion = n / sum(n)
  ) %>%
  arrange(
    desc(n)
  )

print(
  module_trajectory_summary
)


# ----------------------------------------------------------------------------
# 12. Module-specific trajectory counts across the cohort
# ----------------------------------------------------------------------------

module_cohort_summary <- module_trajectory_cohort %>%
  count(
    module_id,
    module_name,
    trajectory,
    name = "n_trajectories"
  ) %>%
  arrange(
    module_id,
    desc(n_trajectories)
  )

print(
  module_cohort_summary
)


# ----------------------------------------------------------------------------
# 13. Attractor-specific module trajectory counts
# ----------------------------------------------------------------------------

attractor_n <- trajectory_info %>%
  count(
    attractor,
    name = "n_trajectories_attractor"
  )

module_attractor_summary <- module_trajectory_cohort %>%
  count(
    attractor,
    module_id,
    module_name,
    trajectory,
    name = "count"
  ) %>%
  left_join(
    attractor_n,
    by = "attractor"
  ) %>%
  mutate(
    proportion = count /
      n_trajectories_attractor
  ) %>%
  arrange(
    attractor,
    module_id,
    desc(proportion)
  )

print(
  module_attractor_summary
)


# ----------------------------------------------------------------------------
# 14. Reconstruction-oriented trajectory groups
# ----------------------------------------------------------------------------

module_trajectory_cohort <- module_trajectory_cohort %>%
  mutate(
    trajectory_group = case_when(
      
      trajectory %in% c(
        "gained_toward_ref",
        "lost_toward_ref"
      ) ~
        "Successful convergence",
      
      trajectory %in% c(
        "ref_exclusive",
        "healthy_specific_stable"
      ) ~
        "Unresolved start-reference difference",
      
      trajectory %in% c(
        "gained_only_in_reconstructed",
        "lost_only_in_reconstructed"
      ) ~
        "Reconstruction-specific deviation",
      
      trajectory %in% c(
        "active_all",
        "inactive_all"
      ) ~
        "Stable",
      
      TRUE ~
        "Other"
    )
  )


# ----------------------------------------------------------------------------
# 15. Overall distribution of reconstruction-oriented groups
# ----------------------------------------------------------------------------

module_group_summary <- module_trajectory_cohort %>%
  count(
    trajectory_group,
    name = "n"
  ) %>%
  mutate(
    proportion = n / sum(n)
  ) %>%
  arrange(
    desc(n)
  )

print(
  module_group_summary
)


# ----------------------------------------------------------------------------
# 16. Successful gain/loss toward reference
# ----------------------------------------------------------------------------

successful_module_changes <- module_trajectory_cohort %>%
  filter(
    trajectory %in% c(
      "gained_toward_ref",
      "lost_toward_ref"
    )
  ) %>%
  count(
    module_id,
    module_name,
    trajectory,
    name = "n_trajectories"
  ) %>%
  arrange(
    desc(n_trajectories)
  )

print(
  successful_module_changes
)


# ----------------------------------------------------------------------------
# 17. Unresolved functional differences
# ----------------------------------------------------------------------------

unresolved_module_changes <- module_trajectory_cohort %>%
  filter(
    trajectory %in% c(
      "ref_exclusive",
      "healthy_specific_stable"
    )
  ) %>%
  count(
    module_id,
    module_name,
    trajectory,
    name = "n_trajectories"
  ) %>%
  arrange(
    desc(n_trajectories)
  )

print(
  unresolved_module_changes
)


# ----------------------------------------------------------------------------
# 18. Reconstruction-specific module activity
# ----------------------------------------------------------------------------

reconstruction_specific_modules <- module_trajectory_cohort %>%
  filter(
    trajectory %in% c(
      "gained_only_in_reconstructed",
      "lost_only_in_reconstructed"
    )
  ) %>%
  count(
    module_id,
    module_name,
    trajectory,
    name = "n_trajectories"
  ) %>%
  arrange(
    desc(n_trajectories)
  )

print(
  reconstruction_specific_modules
)


# ----------------------------------------------------------------------------
# 19. Save cohort-level objects
# ----------------------------------------------------------------------------

OUTPUT_DIR <- file.path(
  "results",
  "cohort_module_trajectory"
)

dir.create(
  OUTPUT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

saveRDS(
  module_trajectory_cohort,
  file.path(
    OUTPUT_DIR,
    "module_trajectory_cohort.rds"
  )
)

saveRDS(
  module_attractor_summary,
  file.path(
    OUTPUT_DIR,
    "module_attractor_summary.rds"
  )
)

readr::write_tsv(
  module_trajectory_summary,
  file.path(
    OUTPUT_DIR,
    "module_trajectory_summary.tsv"
  )
)

readr::write_tsv(
  module_cohort_summary,
  file.path(
    OUTPUT_DIR,
    "module_cohort_summary.tsv"
  )
)

readr::write_tsv(
  module_attractor_summary,
  file.path(
    OUTPUT_DIR,
    "module_attractor_summary.tsv"
  )
)

readr::write_tsv(
  module_group_summary,
  file.path(
    OUTPUT_DIR,
    "module_group_summary.tsv"
  )
)

readr::write_tsv(
  successful_module_changes,
  file.path(
    OUTPUT_DIR,
    "successful_module_changes.tsv"
  )
)

readr::write_tsv(
  unresolved_module_changes,
  file.path(
    OUTPUT_DIR,
    "unresolved_module_changes.tsv"
  )
)

readr::write_tsv(
  reconstruction_specific_modules,
  file.path(
    OUTPUT_DIR,
    "reconstruction_specific_modules.tsv"
  )
)


cat(
  "\nCohort KEGG module trajectory analysis completed.\n"
)


module_trajectory_summary


module_transition_matrix <- module_trajectory_cohort %>%
  select(
    module_id,
    pair_id,
    trajectory
  ) %>%
  pivot_wider(
    names_from = pair_id,
    values_from = trajectory
  ) %>%
  column_to_rownames("module_id") %>%
  as.matrix()
module_transition_matrix


# ============================================================================
# KEGG module transition matrix – all modules × all optimal trajectories
# ============================================================================

library(dplyr)
library(tidyr)
library(tibble)
library(ComplexHeatmap)
library(grid)


# ----------------------------------------------------------------------------
# 1. Build categorical module transition matrix
#
# rows    = KEGG modules
# columns = optimal healthy -> attractor trajectories
# values  = module trajectory category
# ----------------------------------------------------------------------------

module_transition_matrix <- module_trajectory_cohort %>%
  select(
    module_id,
    pair_id,
    trajectory
  ) %>%
  pivot_wider(
    names_from = pair_id,
    values_from = trajectory
  ) %>%
  column_to_rownames("module_id") %>%
  as.matrix()


dim(module_transition_matrix)
# expected: 494 × 32

# ----------------------------------------------------------------------------
# Remove modules that are inactive or activ in all 32 trajectories
# ----------------------------------------------------------------------------

keep_modules <- apply(
  module_transition_matrix,
  1,
  function(x) {
    !(all(x == "inactive_all") ||
        all(x == "active_all"))
  }
)


module_transition_matrix <- module_transition_matrix[
  keep_modules,
  ,
  drop = FALSE
]

cat(
  "Modules retained:",
  nrow(module_transition_matrix),
  "\n"
)

cat(
  "Modules removed as consistently inactive:",
  sum(!keep_modules),
  "\n"
)

max_label_length <- 110

keep_modules_length <- nchar(
  module_label_vector[rownames(module_transition_matrix)]
) <= max_label_length

module_transition_matrix <- module_transition_matrix[
  keep_modules_length,
  ,
  drop = FALSE
]

cat(
  "Modules removed due to long names:",
  sum(!keep_modules_length),
  "\n"
)

cat(
  "Modules retained:",
  nrow(module_transition_matrix),
  "\n"
)


# ----------------------------------------------------------------------------
# 2. Sanity check
# ----------------------------------------------------------------------------

table(module_transition_matrix, useNA = "ifany")


# ----------------------------------------------------------------------------
# 3. Module labels
# ----------------------------------------------------------------------------

module_labels <- module_trajectory_cohort %>%
  distinct(
    module_id,
    module_name
  )

module_name_vector <- setNames(
  module_labels$module_name,
  module_labels$module_id
)

# ----------------------------------------------------------------------------
# Module labels
# ----------------------------------------------------------------------------

module_label_vector <- module_trajectory_cohort %>%
  distinct(
    module_id,
    module_name
  ) %>%
  mutate(
    module_label = if_else(
      is.na(module_name) | module_name == "",
      module_id,
      paste0(
        module_name,
        " (",
        module_id,
        ")"
      )
    )
  ) %>%
  select(
    module_id,
    module_label
  ) %>%
  deframe()
# ----------------------------------------------------------------------------
# 4. Trajectory metadata
# ----------------------------------------------------------------------------

trajectory_annotation <- module_trajectory_cohort %>%
  distinct(
    pair_id,
    healthy,
    attractor
  ) %>%
  slice(
    match(
      colnames(module_transition_matrix),
      pair_id
    )
  )

stopifnot(
  all(
    trajectory_annotation$pair_id ==
      colnames(module_transition_matrix)
  )
)


# ----------------------------------------------------------------------------
# 5. Colours for module trajectory categories
# ----------------------------------------------------------------------------

module_transition_colors <- c(
  "active_all"                    = "#4D4D4D",
  "inactive_all"                  = "#F2F2F2",
  
  "gained_toward_ref"            = "#0072B2",
  "lost_toward_ref"              = "#D55E00",
  
  "ref_exclusive"                = "#56B4E9",
  "healthy_specific_stable"      = "#E69F00",
  
  "gained_only_in_reconstructed" = "#CC79A7",
  "lost_only_in_reconstructed"   = "#009E73"
)


# ----------------------------------------------------------------------------
# 6. Hamming distance for categorical profiles
#
# Distance = fraction of positions in which two profiles have
# different module trajectory categories.
# ----------------------------------------------------------------------------

hamming_dist <- function(x) {
  
  n <- nrow(x)
  
  d <- matrix(
    0,
    nrow = n,
    ncol = n
  )
  
  if (n > 1) {
    
    for (i in seq_len(n - 1)) {
      
      for (j in (i + 1):n) {
        
        d[i, j] <- mean(
          x[i, ] != x[j, ],
          na.rm = TRUE
        )
        
        d[j, i] <- d[i, j]
      }
    }
  }
  
  as.dist(d)
}


# ----------------------------------------------------------------------------
# 7. Cluster modules
# ----------------------------------------------------------------------------

# ----------------------------------------------------------------------------
# Common module order for all attractor panels
# ----------------------------------------------------------------------------

row_clustering <- hclust(
  hamming_dist(
    module_transition_matrix
  ),
  method = "average"
)

module_order <- rownames(module_transition_matrix)[
  row_clustering$order
]

# ----------------------------------------------------------------------------
# 8. Cluster trajectories
#
# Transpose matrix: trajectories become rows for Hamming distance.
# ----------------------------------------------------------------------------

column_clustering <- hclust(
  hamming_dist(
    t(module_transition_matrix)
  ),
  method = "average"
)


# ----------------------------------------------------------------------------
# 9. Attractor annotation
# ----------------------------------------------------------------------------

attractors <- trajectory_annotation$attractor

attractor_levels <- unique(attractors)

attractor_colors <- setNames(
  grDevices::hcl.colors(
    length(attractor_levels),
    palette = "Set 2"
  ),
  attractor_levels
)

top_annotation <- HeatmapAnnotation(
  Attractor = attractors,
  col = list(
    Attractor = attractor_colors
  )
)

# ----------------------------------------------------------------------------
# Attractor-specific module transition heatmaps
# ----------------------------------------------------------------------------

attractor_order <- c(
  "pat1",
  "pat8",
  "pat9",
  "pat10",
  "pat6",
  "pat11",
  "pat13",
  "pat17",
  "pat18"
)

trajectory_annotation <- module_trajectory_cohort %>%
  distinct(
    pair_id,
    healthy,
    attractor
  )

ht_list <- NULL

for (pat in attractor_order) {
  
  trajs <- trajectory_annotation %>%
    filter(
      attractor == pat
    ) %>%
    arrange(
      healthy
    ) %>%
    pull(pair_id)
  
  mat_pat <- module_transition_matrix[
    module_order,
    trajs,
    drop = FALSE
  ]
  
  n_pat <- length(trajs)
  
 ht <- Heatmap(
  mat_pat,

  name = paste0("Transition_", pat),
  col = module_transition_colors,

  width = unit(max(6, n_pat * 3), "mm"),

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
  column_title_gp = gpar(fontsize = 9),

  cluster_rows = FALSE,
  cluster_columns = FALSE,

  show_row_names = pat == attractor_order[1],
  row_names_side = "left",
  row_labels = module_label_vector[
    rownames(mat_pat)
  ],

  row_names_gp = gpar(
    fontsize = 6
  ),

  show_column_names = TRUE,

  column_names_gp = gpar(
    fontsize = 6
  ),

  column_names_rot = 45,

  rect_gp = gpar(
    col = "white",
    lwd = 0.2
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

module_transition_legend <- Legend(
  title = "Module transition",
  labels = names(module_transition_colors),
  legend_gp = gpar(
    fill = module_transition_colors
  ),
  labels_gp = gpar(fontsize = 7),
  title_gp = gpar(fontsize = 8)
)

draw(
  ht_list,
  heatmap_legend_side = "right",
  heatmap_legend_list = list(
    module_transition_legend
  ),
  padding = unit(
    c(2, 80, 2, 2),
    "mm"
  )
)


pdf(
  "Figure_KEGG_module_transition_by_attractor.pdf",
  width = 11,
  height = 9
)

draw(
  ht_list,
  heatmap_legend_side = "right",
  heatmap_legend_list = list(
    module_transition_legend
  ),
  padding = unit(
    c(2,80, 2, 30),
    "mm"
  )
)

dev.off()
