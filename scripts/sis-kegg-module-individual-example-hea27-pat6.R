# Individual KEGG module activity and triplet analysis: hea27-pat6
# Extracted from the Quarto reproducibility document.
# Quarto/Mermaid/Markdown content and chunk options have been removed.


# ==============================================================================
# Setup
# ==============================================================================

library(dplyr)
library(knitr)

# Replace with the final package name.
# library(deconvolve)

# Temporary option during development:
source("KEGG/kegg_module_activity/kegg_module_structure.R")
source("KEGG/kegg_module_activity/kegg_module_engines.R")
source("KEGG/kegg_module_activity/kegg_module_activity.R")
source("KEGG/kegg_module_activity/kegg_module_visualization.R")
source("KEGG/kegg_module_triplet/FunctionsTripletAnalysis_corrected.R")

# Map taxonomic IDs to readable scientific names for reporting only.
# Taxonomic IDs remain unchanged in all KEGG computations.
map_tax_ids <- function(tax_ids, name_map) {
  tax_ids <- as.character(tax_ids)
  scientific_name <- unname(name_map[tax_ids])
  scientific_name[is.na(scientific_name) | scientific_name == ""] <-
    paste0("TaxID_", tax_ids[is.na(scientific_name) | scientific_name == ""])

  gsub("_", " ", scientific_name, fixed = TRUE)
}


# ==============================================================================
# Select the individual pair
# ==============================================================================

healthy_id <- 27
reference_id <- 6

pair_id <- paste0(
  "hea", healthy_id,
  "_pat", reference_id
)

pair_id


# ==============================================================================
# Load study data
# ==============================================================================

load("/home/eva/shares/hakat/000020-Shares/999990-rcxag/Projects/1_Internal/1_MethodDevelopment/deconvolve_FULLvignette-main/DataRR/reordered.listOfDataFramesBoth.rda")
load("/home/eva/shares/hakat/000020-Shares/999990-rcxag/Projects/1_Internal/1_MethodDevelopment/deconvolve_FULLvignette-main/DataRR/kosbyspe_25816_331.rda")
load("/home/eva/shares/hakat/000020-Shares/999990-rcxag/Projects/1_Internal/1_MethodDevelopment/deconvolve_FULLvignette-main/DataRR/keggModules_detailed_flat.rda")
load("/home/eva/shares/hakat/000020-Shares/999990-rcxag/Projects/1_Internal/1_MethodDevelopment/deconvolve_FULLvignette-main/DataRR/newNAMS_updated-3-9-2026.rda")

stopifnot(exists("newNAMS_updated"), !is.null(names(newNAMS_updated)))


# ==============================================================================
# Prepare reusable KEGG module objects
# ==============================================================================

module_cache <- build_module_cache(
  detailed_flat
)

module_topology_df <- classify_all_modules_topology(
  module_cache
)


# ==============================================================================
# Inspect module topology
# ==============================================================================

topology_summary <- module_topology_df |>
  count(
    module_category,
    route_engine_class,
    name = "n_modules"
  ) |>
  arrange(desc(n_modules))

kable(topology_summary)


# ==============================================================================
# Extract present bacteria
# ==============================================================================

healthy_abundance <- reordered.listOfDataFramesH[[healthy_id]]

healthy_bacteria <- rownames(healthy_abundance)[
  !is.na(healthy_abundance$V2) &
    healthy_abundance$V2 > 0
]
healthy_species_table <- tibble::tibble(
  tax_id = healthy_bacteria,
  species = map_tax_ids(healthy_bacteria, newNAMS_updated),
  abundance = as.numeric(
    healthy_abundance[healthy_bacteria, "V2"]
  )
) |>
  dplyr::arrange(
    dplyr::desc(abundance)
  )

knitr::kable(
  head(healthy_species_table, 15),
  digits = 4,
  caption = paste0(
    "Most abundant bacterial species in the healthy starting profile (n = ",
    nrow(healthy_species_table),
    ")."
  )
)


# ==============================================================================
# Build KO profile and evaluate module activity
# ==============================================================================

healthy_profile <- build_individual_ko_profile(
  ko_by_spe = kosbyspe,
  bacteria_present = healthy_bacteria,
  build_support_table = TRUE
)

healthy_module_activity <- evaluate_all_modules_for_individual_basic(
  profile = healthy_profile,
  module_cache = module_cache,
  module_topology_df = module_topology_df
)

start_module_df <- module_topology_df |>
  left_join(
    healthy_module_activity$summary,
    by = intersect(
      names(module_topology_df),
      names(healthy_module_activity$summary)
    )
  )


# ==============================================================================
# Extract present bacteria
# ==============================================================================

reference_abundance <- reordered.listOfDataFramesCRC[[reference_id]]

reference_bacteria <- rownames(reference_abundance)[
  !is.na(reference_abundance$V2) &
    reference_abundance$V2 > 0
]

reference_species_table <- tibble::tibble(
  tax_id = reference_bacteria,
  species = map_tax_ids(reference_bacteria, newNAMS_updated),
  abundance = reference_abundance[reference_bacteria, "V2"]
) |>
  arrange(desc(abundance))

knitr::kable(
  head(reference_species_table, 15),
  digits = 4,
  caption = paste0(
    "Most abundant bacterial species in the CRC reference profile (n = ",
    nrow(reference_species_table), ")."
  )
)


# ==============================================================================
# Build KO profile and evaluate module activity
# ==============================================================================

reference_profile <- build_individual_ko_profile(
  ko_by_spe = kosbyspe,
  bacteria_present = reference_bacteria,
  build_support_table = TRUE
)

reference_module_activity <- evaluate_all_modules_for_individual_basic(
  profile = reference_profile,
  module_cache = module_cache,
  module_topology_df = module_topology_df
)

ref_module_df <- module_topology_df |>
  left_join(
    reference_module_activity$summary,
    by = intersect(
      names(module_topology_df),
      names(reference_module_activity$summary)
    )
  )


# ==============================================================================
# Load the pair-specific deconvolution result
# ==============================================================================

deconvolution_file <- file.path("/home/eva/shares/hakat/000020-Shares/999990-rcxag/Projects/1_Internal/1_MethodDevelopment/deconvolve_FULLvignette-main",
  "PairwiseWirbellCohortDeconvolutionSeptember2025",
  "resultsRevB",
  paste0(
    "proc_res_WvecRescaled_ReverseB_smat18Sept2025_",
    "hea", healthy_id,
    "_pat", reference_id,
    ".rda"
  )
)

load(deconvolution_file)

reconstructed_abundance <- result2$wHat


# ==============================================================================
# Extract present bacteria
# ==============================================================================

reconstructed_bacteria <- names(reconstructed_abundance)[
  !is.na(reconstructed_abundance) &
    reconstructed_abundance > 0
]

reconstructed_species_table <- tibble::tibble(
  tax_id = reconstructed_bacteria,
  species = map_tax_ids(reconstructed_bacteria, newNAMS_updated),
  abundance = as.numeric(reconstructed_abundance[reconstructed_bacteria])
) |>
  arrange(desc(abundance))

knitr::kable(
  head(reconstructed_species_table, 15),
  digits = 4,
  caption = paste0(
    "Most abundant bacterial species in the reconstructed profile (n = ",
    nrow(reconstructed_species_table), ")."
  )
)


# ==============================================================================
# Build KO profile and evaluate module activity
# ==============================================================================

reconstructed_profile <- build_individual_ko_profile(
  ko_by_spe = kosbyspe,
  bacteria_present = reconstructed_bacteria,
  build_support_table = TRUE
)

reconstructed_module_activity <- evaluate_all_modules_for_individual_basic(
  profile = reconstructed_profile,
  module_cache = module_cache,
  module_topology_df = module_topology_df
)

rec_module_df <- module_topology_df |>
  left_join(
    reconstructed_module_activity$summary,
    by = intersect(
      names(module_topology_df),
      names(reconstructed_module_activity$summary)
    )
  )


# ==============================================================================
# Compare bacterial composition across the triplet
# ==============================================================================

triplet_species_table <- dplyr::full_join(
  healthy_species_table |>
    select(tax_id, species, abundance_start = abundance),
  reconstructed_species_table |>
    select(tax_id, abundance_reconstructed = abundance),
  by = "tax_id"
) |>
  dplyr::full_join(
    reference_species_table |>
      select(tax_id, abundance_reference = abundance),
    by = "tax_id"
  ) |>
  mutate(
    species = dplyr::coalesce(
      species,
      map_tax_ids(tax_id, newNAMS_updated)
    ),
    across(
      c(abundance_start, abundance_reconstructed, abundance_reference),
      ~ tidyr::replace_na(.x, 0)
    ),
    present_start = abundance_start > 0,
    present_reconstructed = abundance_reconstructed > 0,
    present_reference = abundance_reference > 0,
    maximum_abundance = pmax(
      abundance_start,
      abundance_reconstructed,
      abundance_reference,
      na.rm = TRUE
    )
  ) |>
  arrange(desc(maximum_abundance), species) |>
  select(
    tax_id, species,
    abundance_start, abundance_reconstructed, abundance_reference,
    present_start, present_reconstructed, present_reference
  )

knitr::kable(
  head(triplet_species_table, 25),
  digits = 4,
  caption = "Bacterial composition across the selected healthy–reconstructed–reference triplet."
)


# ==============================================================================
# Overall activity counts
# ==============================================================================

module_activity_overview <- tibble::tibble(
  profile = c(
    "Healthy start: hea27",
    "Reconstructed: hea27 to pat6",
    "CRC reference: pat6"
  ),
  n_modules = c(
    nrow(start_module_df),
    nrow(rec_module_df),
    nrow(ref_module_df)
  ),
  n_active = c(
    sum(start_module_df$is_active, na.rm = TRUE),
    sum(rec_module_df$is_active, na.rm = TRUE),
    sum(ref_module_df$is_active, na.rm = TRUE)
  )
) |>
  mutate(
    n_inactive = n_modules - n_active,
    fraction_active = n_active / n_modules
  )

kable(
  module_activity_overview,
  digits = 3
)


# ==============================================================================
# Example of the detailed module activity table
# ==============================================================================

display_columns <- c(
  "module_id",
  "module_name",
  "module_category",
  "route_engine_class",
  "is_active",
  "fraction_KOs_present",
  "fraction_reactions_executed"
)

diagnostic_columns <- c(
  "module_id",
  "module_name",
  "is_active",
  "failure_due_to",
  "missing_KOs",
  "terminal_outputs"
)

display_table <- start_module_df |>
  dplyr::select(dplyr::any_of(display_columns))

diagnostic_table <- start_module_df |>
  dplyr::select(dplyr::any_of(diagnostic_columns))


cat("### Display table\n\n")

if (knitr::is_html_output()) {
  
  display_table |>
    head(15) |>
    kableExtra::kbl(
      digits = 3,
      format = "html",
      escape = TRUE
    ) |>
    kableExtra::kable_styling(
      full_width = TRUE,
      bootstrap_options = c(
        "striped",
        "hover",
        "condensed",
        "responsive"
      ),
      font_size = 11
    ) |>
    kableExtra::scroll_box(
      width = "100%"
    ) |>
    print()
  
} else {
  
  display_table |>
    head(15) |>
    knitr::kable(
      digits = 3,
      format = "pipe"
    ) |>
    print()
}


cat("\n\n### Diagnostic table\n\n")

if (knitr::is_html_output()) {
  
  diagnostic_table |>
    head(15) |>
    kableExtra::kbl(
      format = "html",
      escape = TRUE
    ) |>
    kableExtra::kable_styling(
      full_width = TRUE,
      bootstrap_options = c(
        "striped",
        "hover",
        "condensed",
        "responsive"
      ),
      font_size = 10
    ) |>
    kableExtra::scroll_box(
      width = "100%"
    ) |>
    print()
  
} else {
  
  diagnostic_table |>
    head(15) |>
    knitr::kable(
      format = "pipe"
    ) |>
    print()
}


# ==============================================================================
# Triplet trajectory analysis
# ==============================================================================

triplet_df <- triplet_module_analysis(
  pair_id = pair_id,
  start_module_df = start_module_df,
  rec_module_df = rec_module_df,
  ref_module_df = ref_module_df
)


# ==============================================================================
# Trajectory counts
# ==============================================================================

trajectory_summary <- triplet_df |>
  count(
    trajectory,
    .drop = FALSE,
    name = "n_modules"
  ) |>
  mutate(
    fraction_modules = n_modules / sum(n_modules)
  ) |>
  arrange(desc(n_modules))

kable(
  trajectory_summary,
  digits = 3
)


# ==============================================================================
# Extract biologically relevant trajectory groups
# ==============================================================================

gained_toward_reference <- triplet_df |>
  filter(trajectory == "gained_toward_ref") |>
  select(module_id, module_name)

lost_toward_reference <- triplet_df |>
  filter(trajectory == "lost_toward_ref") |>
  select(module_id, module_name)

unrecovered_gains <- triplet_df |>
  filter(trajectory == "ref_exclusive") |>
  select(module_id, module_name)

unrecovered_losses <- triplet_df |>
  filter(trajectory == "healthy_specific_stable") |>
  select(module_id, module_name)


# ==============================================================================
# Modules gained toward the reference
# ==============================================================================

kable(gained_toward_reference)


# ==============================================================================
# Modules lost toward the reference
# ==============================================================================

kable(lost_toward_reference)


# ==============================================================================
# Reference gains not recovered in the reconstruction
# ==============================================================================

kable(unrecovered_gains)


# ==============================================================================
# Reference losses not recovered in the reconstruction
# ==============================================================================

kable(unrecovered_losses)

library(dplyr)

# ------------------------------------------------------------
# Table 5
# Classification of KEGG modules according to their activity
# across the Start–Reconstructed–Reference trajectory
# ------------------------------------------------------------
library(dplyr)

table5 <- triplet_df %>%
  mutate(
    Start = as.integer(is_active_start),
    Reconstructed = as.integer(is_active_rec),
    Reference = as.integer(is_active_ref)
  ) %>%
  group_by(trajectory, Start, Reconstructed, Reference) %>%
  summarise(
    n = n(),
    `Example KEGG modules` = paste0(
      head(module_id, 5),
      " (", head(module_name, 5), ")",
      collapse = "; "
    ),
    .groups = "drop"
  ) %>%
  mutate(
    `Trajectory category` = recode(
      trajectory,
      active_all = "Stable active",
      inactive_all = "Stable inactive",
      gained_toward_ref = "Gained toward reference",
      ref_exclusive = "Reference exclusive",
      healthy_specific_stable = "Healthy-specific stable",
      gained_only_in_reconstructed = "Gained only in reconstructed",
      lost_only_in_reconstructed = "Lost only in reconstructed"
    )
  ) %>%
  mutate(
    `Trajectory category` = factor(
      `Trajectory category`,
      levels = c(
        "Stable active",
        "Stable inactive",
        "Gained toward reference",
        "Reference exclusive",
        "Healthy-specific stable",
        "Gained only in reconstructed",
        "Lost only in reconstructed"
      )
    )
  ) %>%
  arrange(`Trajectory category`) %>%
  select(
    `Trajectory category`,
    Start,
    Reconstructed,
    Reference,
    n,
    `Example KEGG modules`
  )

table5 <- bind_rows(
  table5,
  tibble(
    `Trajectory category` = factor(
      "Total",
      levels = c(levels(table5$`Trajectory category`), "Total")
    ),
    Start = NA_integer_,
    Reconstructed = NA_integer_,
    Reference = NA_integer_,
    n = sum(table5$n),
    `Example KEGG modules` = NA_character_
  )
)
# ==============================================================================
# Module activity heatmap
# ==============================================================================

output_dir <- file.path(
  "results",
  "individual_triplet",
  pair_id
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

plot_heatmap_triplet(
  triplet_df = triplet_df,
  path_to_plot = output_dir,
  name_to_plot = paste0(
    pair_id,
    "_modules_activity_heatmap"
  )
)


# ==============================================================================
# Alluvial plot
# ==============================================================================

alluvial_plot <- plot_alluvial_triplets(
  triplet_df
)

alluvial_plot


# ==============================================================================
# Save the alluvial plot
# ==============================================================================

ggplot2::ggsave(
  filename = file.path(
    output_dir,
    paste0(pair_id, "_module_trajectory_alluvial.pdf")
  ),
  plot = alluvial_plot,
  width = 9,
  height = 6
)


# ==============================================================================
# Visualisation of one selected KEGG module
# ==============================================================================

module_id_to_plot <- triplet_df |>
  dplyr::filter(trajectory == "gained_toward_ref") |>
  dplyr::slice(4) |>
  dplyr::pull(module_id)

mc_plot <- module_cache[[module_id_to_plot]]

healthy_res <- healthy_module_activity$module_results[[module_id_to_plot]]
reconstructed_res <- reconstructed_module_activity$module_results[[module_id_to_plot]]
reference_res <- reference_module_activity$module_results[[module_id_to_plot]]

rename_support_matrix <- function(profile, newNAMS_updated) {

  if (is.null(profile$support_mat)) {
    stop(
      "The profile does not contain support_mat. ",
      "Use build_support_table = TRUE."
    )
  }

  tax_ids <- colnames(profile$support_mat)
  species_names <- unname(newNAMS_updated[tax_ids])

  species_names[is.na(species_names)] <-
    tax_ids[is.na(species_names)]

  species_names <- gsub("_", " ", species_names)

  colnames(profile$support_mat) <- species_names

  profile
}

healthy_profile_plot <- rename_support_matrix(
  healthy_profile,
  newNAMS_updated
)

reconstructed_profile_plot <- rename_support_matrix(
  reconstructed_profile,
  newNAMS_updated
)

reference_profile_plot <- rename_support_matrix(
  reference_profile,
  newNAMS_updated
)

g_plot <- build_bipartite_from_module_entry(
  mc_plot$mod
)$graph

shared_layout <- prep_fixed_layout(
  g_plot,
  seed = 42,
  x_scale = 1,
  y_scale = 1,
  jitter_sd = 0
)


# ==============================================================================
# Healthy start: hea27
# ==============================================================================

pdf("KEGG_module_hea27.pdf", width=10, height=14.24)
plot_module_overlay(
  mc = mc_plot,
  res_reach = healthy_res,
  layout_mat = shared_layout,
  compound_size = 25,
  reaction_size = 25,
  reaction_height = 20,
  compound_label_cex = 1.2,
  reaction_label_cex = 1.2,
  reaction_label_dist = 0,
  curved = 0,
  show_ko_labels = TRUE,
  show_bacteria_lines = TRUE,
  profile = healthy_profile_plot,
  ko_list = names(healthy_profile_plot$ko_present),
  max_bacteria_shown = 3,
  show_legends = TRUE
)
dev.off()

plot_module_overlay(
  mc = mc_plot,
  res_reach = healthy_res,
  layout_mat = shared_layout,
  compound_size = 25,
  reaction_size = 25,
  reaction_height = 20,
  compound_label_cex = 1.2,
  reaction_label_cex = 1.2,
  reaction_label_dist = 0,
  curved = 0,
  show_ko_labels = TRUE,
  show_bacteria_lines = TRUE,
  profile = healthy_profile_plot,
  ko_list = names(healthy_profile_plot$ko_present),
  max_bacteria_shown = 3,
  show_legends = TRUE
)

title(
  main = paste0(
    module_id_to_plot,
    " — Healthy start: hea27"
  ),
  cex.main = 1.5
)


# ==============================================================================
# Reconstructed profile: hea27 → pat6
# ==============================================================================

pdf("KEGG_module_hea27_pat6.pdf", width=10, height=14.24)
plot_module_overlay(
  mc = mc_plot,
  res_reach = reconstructed_res,
  layout_mat = shared_layout,
  compound_size = 25,
  reaction_size = 25,
  reaction_height = 20,
  compound_label_cex = 1.2,
  reaction_label_cex = 1.2,
  reaction_label_dist = 0,
  curved = 0,
  show_ko_labels = TRUE,
  show_bacteria_lines = TRUE,
  profile = reconstructed_profile_plot,
  ko_list = names(reconstructed_profile_plot$ko_present),
  max_bacteria_shown = 3,
  show_legends = TRUE
)
dev.off()

plot_module_overlay(
  mc = mc_plot,
  res_reach = reconstructed_res,
  layout_mat = shared_layout,
  compound_size = 25,
  reaction_size = 25,
  reaction_height = 20,
  compound_label_cex = 1.2,
  reaction_label_cex = 1.2,
  reaction_label_dist = 0,
  curved = 0,
  show_ko_labels = TRUE,
  show_bacteria_lines = TRUE,
  profile = reconstructed_profile_plot,
  ko_list = names(reconstructed_profile_plot$ko_present),
  max_bacteria_shown = 3,
  show_legends = TRUE
)
title(
  main = paste0(
    module_id_to_plot,
    " — Reconstructed profile: hea27 to pat6"
  ),
  cex.main = 1.5
)


# ==============================================================================
# CRC reference: pat6
# ==============================================================================

pdf("KEGG_module_pat6.pdf", width=10, height=14.24)
plot_module_overlay(
  mc = mc_plot,
  res_reach = reference_res,
  layout_mat = shared_layout,
  compound_size = 25,
  reaction_size = 25,
  reaction_height = 20,
  compound_label_cex = 1.2,
  reaction_label_cex = 1.2,
  reaction_label_dist = 0,
  curved = 0,
  show_ko_labels = TRUE,
  show_bacteria_lines = TRUE,
  profile = reference_profile_plot,
  ko_list = names(reference_profile_plot$ko_present),
  max_bacteria_shown = 3,
  show_legends = TRUE
)
dev.off()

plot_module_overlay(
  mc = mc_plot,
  res_reach = reference_res,
  layout_mat = shared_layout,
  compound_size = 25,
  reaction_size = 25,
  reaction_height = 20,
  compound_label_cex = 1.2,
  reaction_label_cex = 1.2,
  reaction_label_dist = 0,
  curved = 0,
  show_ko_labels = TRUE,
  show_bacteria_lines = TRUE,
  profile = reference_profile_plot,
  ko_list = names(reference_profile_plot$ko_present),
  max_bacteria_shown = 3,
  show_legends = TRUE
)
title(
  main = paste0(
    module_id_to_plot,
    " — CRC reference: pat6"
  ),
  cex.main = 1.5
)


# ==============================================================================
# Reaction-level interpretation of the selected module
# ==============================================================================

transition_table <- build_module_transition_table(
  mc = mc_plot,
  start_result = healthy_res,
  reconstructed_result = reconstructed_res,
  reference_result = reference_res,
  start_profile = healthy_profile_plot,
  reconstructed_profile = reconstructed_profile_plot,
  reference_profile = reference_profile_plot,
  max_bacteria_per_ko = 5,
  changed_only = TRUE
)


# ==============================================================================
# Compact interpretation table
# ==============================================================================

transition_display <- transition_table |>
  dplyr::select(
    reaction,
    ko_status_change,
    route_status_change,
    enabling_gained_KOs,
    additional_gained_KOs,
    bacteria_supporting_enabling_gains,
    bacteria_supporting_additional_gains,
    upstream_enabling_gain_reactions,
    interpretation
  )
 names(transition_display)[9]<-"interpretation_of_the_reason_for_changes_in_module_activity"
table_text <- capture.output(
  pander::pandoc.table(
    transition_display,
    style = "grid",
    split.table = Inf,
    split.cells = c(
      10,  # reaction
      20,  # KO change
      24,  # route change
      16,  # enabling KOs
      16,  # additional KOs
      38,  # supporting bacteria
      38,  # supporting bacteria2
      22,  # upstream reactions
      80   # interpretation
    ),
    justify = c(
      "left", "left", "left", "left",
      "left", "left", "left", "left", "left"
    )
  )
)

cat("```text\n")
cat(table_text, sep = "\n")
cat("\n```\n")


# ==============================================================================
# Save reproducibility outputs
# ==============================================================================

saveRDS(
  start_module_df,
  file.path(output_dir, "start_module_df.rds")
)

saveRDS(
  rec_module_df,
  file.path(output_dir, "rec_module_df.rds")
)

saveRDS(
  ref_module_df,
  file.path(output_dir, "ref_module_df.rds")
)

saveRDS(
  triplet_df,
  file.path(output_dir, "triplet_df.rds")
)

readr::write_tsv(
  trajectory_summary,
  file.path(output_dir, "trajectory_summary.tsv")
)

readr::write_tsv(
  triplet_df,
  file.path(output_dir, "triplet_module_trajectories.tsv")
)


# ==============================================================================
# Session information
# ==============================================================================

sessionInfo()
