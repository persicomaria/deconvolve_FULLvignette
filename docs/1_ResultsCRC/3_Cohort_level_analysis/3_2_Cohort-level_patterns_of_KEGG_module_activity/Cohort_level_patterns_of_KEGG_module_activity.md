# KEGG module trajectories reveal recurrent functional changes across the cohort


- [Workflow overview](#workflow-overview)
- [Inputs](#inputs)
- [Outputs](#outputs)
- [Assumptions](#assumptions)
- [Methodological decisions](#methodological-decisions)
- [Main functions](#main-functions)
- [Analysis](#analysis)
  - [Packages and settings](#packages-and-settings)
  - [Load reusable inputs](#load-reusable-inputs)
  - [Prepare KEGG modules and optimal
    trajectories](#prepare-kegg-modules-and-optimal-trajectories)
  - [Repeated module evaluation](#repeated-module-evaluation)
  - [Evaluate each starting community
    once](#evaluate-each-starting-community-once)
  - [Evaluate each selected reference
    once](#evaluate-each-selected-reference-once)
  - [Evaluate reconstructions and classify the optimal
    triplets](#evaluate-reconstructions-and-classify-the-optimal-triplets)
  - [Cohort and attractor summaries](#cohort-and-attractor-summaries)
  - [Module-oriented recurrence and
    recovery](#module-oriented-recurrence-and-recovery)
  - [Functional activations and cohort-wide repertoire
    expansion](#functional-activations-and-cohort-wide-repertoire-expansion)
  - [Build the complete categorical matrix and module
    labels](#build-the-complete-categorical-matrix-and-module-labels)
  - [Select modules for display only](#select-modules-for-display-only)
  - [Common module order: Hamming distance and average
    linkage](#common-module-order-hamming-distance-and-average-linkage)
  - [Attractor panels and original category
    colours](#attractor-panels-and-original-category-colours)
  - [Save results](#save-results)

This workflow evaluates KEGG module activity along one optimal
starting–reconstructed–reference trajectory per healthy individual. It
uses the reusable composition profiles and approximation errors produced
by the reference-selection workflow.

Save this document in
`docs/1_ResultsCRC/3_Cohort_level_analysis/3_2_Cohort-level_patterns_of_KEGG_module_activity/`.
The default `work_dir: "../../.."` resolves the repository root relative
to this document; an absolute repository path can also be supplied. All
other path parameters are relative to `work_dir`. Tables and R objects
are exported to `output_dir`; PNG figures are exported to
`chapter_dir/figures/`. Upload the rendered `.md` and `figures/`
together with the `.qmd`, preserving their relative locations.

# Workflow overview

```mermaid
flowchart TD
    A["Composition profiles 
    and errors"] --> B["Select optimal triplets"]
    C["KO mapping and 
    KEGG definitions"] --> D["Prepare module cache"]
    B --> E["Evaluate module activity"]
    D --> E
    E --> F["Classify module trajectories"]
    F --> G["Summarise cohort and 
    references"]
    F --> H["Build transition matrix"]
    H --> I["Filter display and 
    cluster rows"]
    I --> J["Export PNG heatmap"]
    G --> K["Export tables and R objects"]
    H --> K
```

# Inputs

No analysis objects need to be present in the R environment before
execution.

| Input | File / object | Description |
|----|----|----|
| Bacterial compositions | `data/pairwise_reconstruction_composition_profiles.rdata`: `W_start`, `W_ref`, `W_hat` | Taxa × healthy and taxa × reference matrices; taxa × healthy × reference reconstruction array. |
| Approximation errors | `data/pairwise_reconstruction_errors_and_distances.rdata`: `pred_err_matrix` | Healthy × CRC-reference errors used to select the minimum-error reference. `Ddist` and `Wdist` are loaded but not used here. |
| Taxon-to-KO mapping | `data/kosbyspe_25816_331.rda`: `kosbyspe` | Input to the existing individual KO-profile builder. |
| KEGG module definitions | `data/keggModules_detailed_flat.rda`: `detailed_flat` | Input to module-cache construction and topology classification. |
| Module structure and engines | `src/kegg_module_structure.R`, `src/kegg_module_engines.R`, `src/kegg_module_activity.R` | Existing module definitions, KO-profile construction and activity evaluation. |
| Triplet classification | `src/FunctionsTripletAnalysis.R` | Existing classification of activity in the starting, reconstructed and reference states. |

# Outputs

| Output | Type | Description |
|----|----|----|
| `module_trajectory_cohort.rds` | RDS | Complete module-level trajectory table with healthy, reference and reconstruction-oriented group metadata. |
| `module_attractor_summary.rds` | RDS | Module-category counts and proportions within each selected reference group. |
| `module_transition_matrix.rds` | RDS | Complete categorical module × optimal-trajectory matrix. |
| `module_transition_display.rds` | RDS | Matrix after the heatmap-only display filters, before clustering order is applied. |
| `trajectory_info.tsv` | TSV | Selected reference and pair identifier for each healthy individual. |
| `modules_per_trajectory.tsv` | TSV | Number of evaluated modules in each trajectory. |
| `module_trajectory_summary.tsv` | TSV | Overall category counts and proportions across module–trajectory observations. |
| `module_cohort_summary.tsv` | TSV | Module-specific category counts across the cohort. |
| `module_activation_summary.tsv` | TSV | Counts of within-trajectory module activation events by reference-matching versus reconstruction-only category. |
| `module_repertoire_overview.tsv` | TSV | Counts of unique modules active in starting, selected optimal-reference, and reconstructed communities. |
| `new_cohort_modules.tsv` | TSV | Modules active in at least one reconstruction but absent from all starting communities and selected optimal references in the 32 trajectories. |
| `module_recurrence_summary.tsv` | TSV | One row per module: stable, successful, unresolved and reconstruction-specific counts, conditional gain/loss recovery rates and recurrence across references. |
| `module_recurrence_overview.tsv` | TSV | Number of modules showing each type of cohort-level behaviour. |
| `module_gain_ranking.tsv`, `module_loss_ranking.tsv` | TSV | Modules ranked by number of successful gains or losses, including opportunity denominators. |
| `module_attractor_summary.tsv` | TSV | Module-specific counts and proportions by selected reference. |
| `module_group_summary.tsv` | TSV | Counts and proportions for reconstruction-oriented category groups. |
| `successful_module_changes.tsv` | TSV | Gains and losses towards the reference. |
| `unresolved_module_changes.tsv` | TSV | Start–reference differences remaining after reconstruction. |
| `reconstruction_specific_modules.tsv` | TSV | Activity changes exclusive to the reconstructed state. |
| `heatmap_module_selection.tsv` | TSV | Display inclusion and reasons for module exclusion. |
| `Figure_KEGG_module_transition_by_attractor.png` | PNG | Reference-specific panels with a common clustered module order and categorical colours. |
| `sessionInfo.txt` | Text | R version, platform and package information. |

# Assumptions

- The reference-selection workflow has already generated the two
  reusable `.rdata` files.
- Profile matrices and the reconstruction array have consistent named
  taxon and sample dimensions. Every selected healthy–reference pair has
  a reconstructed profile.
- Taxon identifiers are compatible with `kosbyspe`, and the sourced
  functions retain the interfaces used below.
- Module evaluation and triplet classification return compatible module
  identifiers, module names and trajectory categories for every
  trajectory.
- Required packages (`dplyr`, `tidyr`, `tibble`, `ComplexHeatmap`,
  `grid` and `knitr`) and the dependencies of the sourced KEGG functions
  are installed.
- At least one module remains after the display filters for heatmap
  construction.

# Methodological decisions

| Decision | Rationale / interpretation |
|----|----|
| Minimum-error reference | One optimal trajectory is selected per healthy individual. Ties use the first reference in the error-matrix column order. “Attractor” denotes this selected reference; no dynamical attraction is inferred. |
| Presence-based activity | Taxa with non-missing abundance strictly greater than `bacterial_presence_threshold` contribute to the KO profile. The default of zero preserves the original criterion, including small positive solver values. This is functional potential from taxon presence, rather than abundance-weighted activity or measured expression. |
| Existing KEGG logic | Module topology, activity evaluation and triplet categories are computed by the existing sourced functions without changing their rules. |
| Cached starts and references | Each starting community and each selected reference is evaluated once; reconstructed profiles are evaluated for their corresponding optimal pair. |
| Summary denominators | Overall proportions use all module–trajectory observations. Reference-specific proportions divide category counts by the number of trajectories assigned to that reference. |
| Display-only filtering | Uniformly active or inactive modules and labels exceeding the configured length are omitted from the heatmap only. Complete results remain in the cohort summaries and full transition matrix. Set `remove_uniform_stable_modules: false` to retain stable modules; `.inf` for `max_label_length` disables the label-length filter. |
| Hamming distance and average linkage | Modules are compared by the fraction of trajectories with different categories. One hierarchical row order is shared across all panels. |
| Reference panels | The original preferred reference order is retained for selected references, with additional selected references appended. Healthy identifiers are sorted alphabetically within each panel; columns are not clustered. |
| Categorical colours | The original eight category colours are preserved; colour encodes trajectory type, not an ordered numerical scale. |
| PNG export | The heatmap is saved at 11 × 9 inches and the configured resolution (300 dpi by default). Its relative image link is suitable for the rendered GitHub Markdown. |

# Main functions

| Function / source | Role |
|----|----|
| `build_module_cache()` | Prepare reusable KEGG module structures from `detailed_flat`. |
| `classify_all_modules_topology()` | Classify the topology of cached modules. |
| `build_individual_ko_profile()` | Build a KO profile from the bacteria present in a community. |
| `evaluate_all_modules_for_individual_basic()` | Evaluate module activity using the KO profile and cached topology. |
| `evaluate_module_activity_from_bacteria()` | Local helper for the repeated KO-profile, module-evaluation and topology-join operation. |
| `triplet_module_analysis()` | Classify the starting–reconstructed–reference activity pattern for each module. |
| `stats::hclust()` | Cluster displayed module profiles using Hamming distance and average linkage. |
| `ComplexHeatmap::Heatmap()`, `Legend()`, `draw()` | Assemble reference panels and draw the categorical heatmap. |
| `grDevices::png()`, `knitr::include_graphics()` | Export and display the PNG heatmap. |
| `saveRDS()`, `write.table()`, `sessionInfo()` | Export reusable results, summary tables and the execution environment. |

# Analysis

## Packages and settings

``` r
library(dplyr)
```

    Attaching package: 'dplyr'

    The following objects are masked from 'package:stats':

        filter, lag

    The following objects are masked from 'package:base':

        intersect, setdiff, setequal, union

``` r
library(tidyr)
library(tibble)
library(ComplexHeatmap)
```

    Loading required package: grid

    ========================================
    ComplexHeatmap version 2.28.0
    Bioconductor page: http://bioconductor.org/packages/ComplexHeatmap/
    Github page: https://github.com/jokergoo/ComplexHeatmap
    Documentation: http://jokergoo.github.io/ComplexHeatmap-reference

    If you use it in published research, please cite either one:
    - Gu, Z. Complex Heatmap Visualization. iMeta 2022.
    - Gu, Z. Complex heatmaps reveal patterns and correlations in multidimensional 
        genomic data. Bioinformatics 2016.


    The new InteractiveComplexHeatmap package can directly export static 
    complex heatmaps into an interactive Shiny app with zero effort. Have a try!

    This message can be suppressed by:
      suppressPackageStartupMessages(library(ComplexHeatmap))
    ========================================

``` r
library(grid)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

bacterial_presence_threshold <- params$bacterial_presence_threshold
png_dpi <- params$png_dpi
remove_uniform_stable_modules <- params$remove_uniform_stable_modules
max_label_length <- params$max_label_length

source(file.path(src_dir, "kegg_module_structure.R"))
source(file.path(src_dir, "kegg_module_engines.R"))
source(file.path(src_dir, "kegg_module_activity.R"))
source(file.path(src_dir, "FunctionsTripletAnalysis.R"))
```

## Load reusable inputs

``` r
# W_start: taxa x healthy individuals; W_ref: taxa x CRC references.
# W_hat: taxa x healthy individuals x CRC references.
load(file.path(data_dir, "pairwise_reconstruction_composition_profiles.rdata"))
load(file.path(data_dir, "pairwise_reconstruction_errors_and_distances.rdata"))
load(file.path(data_dir, "kosbyspe_25816_331.rda"))
load(file.path(data_dir, "keggModules_detailed_flat.rda"))
```

## Prepare KEGG modules and optimal trajectories

``` r
module_cache <- build_module_cache(detailed_flat)
module_topology_df <- classify_all_modules_topology(module_cache)

healthy_names <- rownames(pred_err_matrix)
reference_names <- colnames(pred_err_matrix)
best_reference <- reference_names[apply(pred_err_matrix, 1, which.min)]

# Ties use the first reference in pred_err_matrix column order, as in the QMD.
trajectory_info <- tibble(
  healthy = healthy_names,
  attractor = best_reference,
  pair_id = paste(healthy_names, best_reference, sep = "_")
)
print(trajectory_info)
```

    # A tibble: 32 × 3
       healthy attractor pair_id    
       <chr>   <chr>     <chr>      
     1 hea1    pat17     hea1_pat17 
     2 hea2    pat1      hea2_pat1  
     3 hea3    pat9      hea3_pat9  
     4 hea4    pat8      hea4_pat8  
     5 hea5    pat9      hea5_pat9  
     6 hea6    pat1      hea6_pat1  
     7 hea7    pat6      hea7_pat6  
     8 hea8    pat10     hea8_pat10 
     9 hea9    pat1      hea9_pat1  
    10 hea10   pat13     hea10_pat13
    # ℹ 22 more rows

``` r
cat("\nAttractor sizes:\n")
```

    Attractor sizes:

``` r
print(table(trajectory_info$attractor))
```

     pat1 pat10 pat11 pat13 pat17 pat18  pat6  pat8  pat9 
        8     5     2     1     1     1     3     6     5 

## Repeated module evaluation

``` r
# This longer operation is shared by starts, references and reconstructions.
# Keep the original topology/activity join and the existing KEGG engine logic.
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
  module_topology_df %>%
    left_join(
      module_activity$summary,
      by = intersect(names(module_topology_df), names(module_activity$summary))
    )
}
```

## Evaluate each starting community once

``` r
healthy_module_cache <- setNames(vector("list", length(healthy_names)),
                                 healthy_names)
for (hea in healthy_names) {
  abundance <- W_start[, hea]
  bacteria_present <- rownames(W_start)[
    !is.na(abundance) & abundance > bacterial_presence_threshold
  ]
  healthy_module_cache[[hea]] <-
    evaluate_module_activity_from_bacteria(bacteria_present)
  cat("Starting community:", hea, "done\n")
}
```

    Starting community: hea1 done
    Starting community: hea2 done
    Starting community: hea3 done
    Starting community: hea4 done
    Starting community: hea5 done
    Starting community: hea6 done
    Starting community: hea7 done
    Starting community: hea8 done
    Starting community: hea9 done
    Starting community: hea10 done
    Starting community: hea11 done
    Starting community: hea12 done
    Starting community: hea13 done
    Starting community: hea14 done
    Starting community: hea15 done
    Starting community: hea16 done
    Starting community: hea17 done
    Starting community: hea18 done
    Starting community: hea19 done
    Starting community: hea20 done
    Starting community: hea21 done
    Starting community: hea22 done
    Starting community: hea23 done
    Starting community: hea24 done
    Starting community: hea25 done
    Starting community: hea26 done
    Starting community: hea27 done
    Starting community: hea28 done
    Starting community: hea29 done
    Starting community: hea30 done
    Starting community: hea31 done
    Starting community: hea32 done

## Evaluate each selected reference once

``` r
used_attractors <- unique(trajectory_info$attractor)
reference_module_cache <- setNames(vector("list", length(used_attractors)),
                                   used_attractors)
for (pat in used_attractors) {
  abundance <- W_ref[, pat]
  bacteria_present <- rownames(W_ref)[
    !is.na(abundance) & abundance > bacterial_presence_threshold
  ]
  reference_module_cache[[pat]] <-
    evaluate_module_activity_from_bacteria(bacteria_present)
  cat("Reference community:", pat, "done\n")
}
```

    Reference community: pat17 done
    Reference community: pat1 done
    Reference community: pat9 done
    Reference community: pat8 done
    Reference community: pat6 done
    Reference community: pat10 done
    Reference community: pat13 done
    Reference community: pat18 done
    Reference community: pat11 done

## Evaluate reconstructions and classify the optimal triplets

``` r
module_trajectory_list <- vector("list", nrow(trajectory_info))
for (i in seq_len(nrow(trajectory_info))) {
  hea <- trajectory_info$healthy[i]
  pat <- trajectory_info$attractor[i]
  pair_id <- trajectory_info$pair_id[i]
  cat("[", i, "/", nrow(trajectory_info), "] ", pair_id, "\n", sep = "")

  # Read the selected reconstruction directly from the shared array.
  abundance <- W_hat[, hea, pat]
  reconstructed_bacteria <- dimnames(W_hat)[[1]][
    !is.na(abundance) & abundance > bacterial_presence_threshold
  ]
  rec_module_df <- evaluate_module_activity_from_bacteria(reconstructed_bacteria)

  module_trajectory_list[[i]] <- triplet_module_analysis(
    pair_id = pair_id,
    start_module_df = healthy_module_cache[[hea]],
    rec_module_df = rec_module_df,
    ref_module_df = reference_module_cache[[pat]]
  ) %>%
    mutate(healthy = hea, attractor = pat, .before = 1)
}
```

    [1/32] hea1_pat17

    === Triplet analysis: hea1_pat17 ===

      Active  — start: 79 | reconstructed: 86 | reference: 77

    [2/32] hea2_pat1

    === Triplet analysis: hea2_pat1 ===

      Active  — start: 83 | reconstructed: 68 | reference: 91

    [3/32] hea3_pat9

    === Triplet analysis: hea3_pat9 ===

      Active  — start: 85 | reconstructed: 86 | reference: 82

    [4/32] hea4_pat8

    === Triplet analysis: hea4_pat8 ===

      Active  — start: 87 | reconstructed: 102 | reference: 92

    [5/32] hea5_pat9

    === Triplet analysis: hea5_pat9 ===

      Active  — start: 78 | reconstructed: 91 | reference: 82

    [6/32] hea6_pat1

    === Triplet analysis: hea6_pat1 ===

      Active  — start: 78 | reconstructed: 87 | reference: 91

    [7/32] hea7_pat6

    === Triplet analysis: hea7_pat6 ===

      Active  — start: 65 | reconstructed: 80 | reference: 83

    [8/32] hea8_pat10

    === Triplet analysis: hea8_pat10 ===

      Active  — start: 85 | reconstructed: 85 | reference: 75

    [9/32] hea9_pat1

    === Triplet analysis: hea9_pat1 ===

      Active  — start: 84 | reconstructed: 83 | reference: 91

    [10/32] hea10_pat13

    === Triplet analysis: hea10_pat13 ===

      Active  — start: 84 | reconstructed: 72 | reference: 75

    [11/32] hea11_pat18

    === Triplet analysis: hea11_pat18 ===

      Active  — start: 72 | reconstructed: 84 | reference: 76

    [12/32] hea12_pat10

    === Triplet analysis: hea12_pat10 ===

      Active  — start: 82 | reconstructed: 81 | reference: 75

    [13/32] hea13_pat1

    === Triplet analysis: hea13_pat1 ===

      Active  — start: 97 | reconstructed: 67 | reference: 91

    [14/32] hea14_pat1

    === Triplet analysis: hea14_pat1 ===

      Active  — start: 87 | reconstructed: 85 | reference: 91

    [15/32] hea15_pat9

    === Triplet analysis: hea15_pat9 ===

      Active  — start: 79 | reconstructed: 85 | reference: 82

    [16/32] hea16_pat10

    === Triplet analysis: hea16_pat10 ===

      Active  — start: 81 | reconstructed: 95 | reference: 75

    [17/32] hea17_pat1

    === Triplet analysis: hea17_pat1 ===

      Active  — start: 79 | reconstructed: 84 | reference: 91

    [18/32] hea18_pat9

    === Triplet analysis: hea18_pat9 ===

      Active  — start: 83 | reconstructed: 83 | reference: 82

    [19/32] hea19_pat1

    === Triplet analysis: hea19_pat1 ===

      Active  — start: 81 | reconstructed: 85 | reference: 91

    [20/32] hea20_pat9

    === Triplet analysis: hea20_pat9 ===

      Active  — start: 71 | reconstructed: 89 | reference: 82

    [21/32] hea21_pat11

    === Triplet analysis: hea21_pat11 ===

      Active  — start: 87 | reconstructed: 77 | reference: 81

    [22/32] hea22_pat10

    === Triplet analysis: hea22_pat10 ===

      Active  — start: 86 | reconstructed: 78 | reference: 75

    [23/32] hea23_pat11

    === Triplet analysis: hea23_pat11 ===

      Active  — start: 78 | reconstructed: 71 | reference: 81

    [24/32] hea24_pat6

    === Triplet analysis: hea24_pat6 ===

      Active  — start: 75 | reconstructed: 82 | reference: 83

    [25/32] hea25_pat1

    === Triplet analysis: hea25_pat1 ===

      Active  — start: 79 | reconstructed: 86 | reference: 91

    [26/32] hea26_pat8

    === Triplet analysis: hea26_pat8 ===

      Active  — start: 79 | reconstructed: 92 | reference: 92

    [27/32] hea27_pat6

    === Triplet analysis: hea27_pat6 ===

      Active  — start: 65 | reconstructed: 80 | reference: 83

    [28/32] hea28_pat8

    === Triplet analysis: hea28_pat8 ===

      Active  — start: 83 | reconstructed: 91 | reference: 92

    [29/32] hea29_pat8

    === Triplet analysis: hea29_pat8 ===

      Active  — start: 85 | reconstructed: 84 | reference: 92

    [30/32] hea30_pat10

    === Triplet analysis: hea30_pat10 ===

      Active  — start: 78 | reconstructed: 86 | reference: 75

    [31/32] hea31_pat8

    === Triplet analysis: hea31_pat8 ===

      Active  — start: 92 | reconstructed: 83 | reference: 92

    [32/32] hea32_pat8

    === Triplet analysis: hea32_pat8 ===

      Active  — start: 83 | reconstructed: 83 | reference: 92

``` r
module_trajectory_cohort <- bind_rows(module_trajectory_list) %>%
  mutate(
    trajectory_group = case_when(
      trajectory %in% c("successful_activation", "successful_deactivation") ~
        "Successful convergence",
      trajectory %in% c("failed_activation", "failed_deactivation") ~
        "Unresolved start-reference difference",
      trajectory %in% c("lost_inactivity",
                        "lost_activity") ~
        "Reconstruction-specific deviation",
      trajectory %in% c("retained_activity", "retained_inactivity") ~ "Stable",
      TRUE ~ "Other"
    )
  )

cat("\nCohort table dimensions:", dim(module_trajectory_cohort), "\n")
```

    Cohort table dimensions: 16000 10 

``` r
cat("Trajectories:", n_distinct(module_trajectory_cohort$pair_id), "\n")
```

    Trajectories: 32 

``` r
cat("Modules:", n_distinct(module_trajectory_cohort$module_id), "\n")
```

    Modules: 500 

``` r
modules_per_trajectory <- module_trajectory_cohort %>%
  count(pair_id, name = "n_modules")
print(modules_per_trajectory)
```

           pair_id n_modules
    1  hea10_pat13       500
    2  hea11_pat18       500
    3  hea12_pat10       500
    4   hea13_pat1       500
    5   hea14_pat1       500
    6   hea15_pat9       500
    7  hea16_pat10       500
    8   hea17_pat1       500
    9   hea18_pat9       500
    10  hea19_pat1       500
    11  hea1_pat17       500
    12  hea20_pat9       500
    13 hea21_pat11       500
    14 hea22_pat10       500
    15 hea23_pat11       500
    16  hea24_pat6       500
    17  hea25_pat1       500
    18  hea26_pat8       500
    19  hea27_pat6       500
    20  hea28_pat8       500
    21  hea29_pat8       500
    22   hea2_pat1       500
    23 hea30_pat10       500
    24  hea31_pat8       500
    25  hea32_pat8       500
    26   hea3_pat9       500
    27   hea4_pat8       500
    28   hea5_pat9       500
    29   hea6_pat1       500
    30   hea7_pat6       500
    31  hea8_pat10       500
    32   hea9_pat1       500

## Cohort and attractor summaries

``` r
module_trajectory_summary <- module_trajectory_cohort %>%
  count(trajectory, name = "n") %>%
  mutate(proportion = n / sum(n)) %>%
  arrange(desc(n))

module_cohort_summary <- module_trajectory_cohort %>%
  count(module_id, module_name, trajectory, name = "n_trajectories") %>%
  arrange(module_id, desc(n_trajectories))

attractor_n <- trajectory_info %>%
  count(attractor, name = "n_trajectories_attractor")
module_attractor_summary <- module_trajectory_cohort %>%
  count(attractor, module_id, module_name, trajectory, name = "count") %>%
  left_join(attractor_n, by = "attractor") %>%
  mutate(proportion = count / n_trajectories_attractor) %>%
  arrange(attractor, module_id, desc(proportion))

module_group_summary <- module_trajectory_cohort %>%
  count(trajectory_group, name = "n") %>%
  mutate(proportion = n / sum(n)) %>%
  arrange(desc(n))

successful_module_changes <- module_trajectory_cohort %>%
  filter(trajectory %in% c("successful_activation", "successful_deactivation")) %>%
  count(module_id, module_name, trajectory, name = "n_trajectories") %>%
  arrange(desc(n_trajectories))

unresolved_module_changes <- module_trajectory_cohort %>%
  filter(trajectory %in% c("failed_activation", "failed_deactivation")) %>%
  count(module_id, module_name, trajectory, name = "n_trajectories") %>%
  arrange(desc(n_trajectories))

reconstruction_specific_modules <- module_trajectory_cohort %>%
  filter(trajectory %in% c("lost_inactivity",
                          "lost_activity")) %>%
  count(module_id, module_name, trajectory, name = "n_trajectories") %>%
  arrange(desc(n_trajectories))

print(module_trajectory_summary)
```

                   trajectory     n proportion
    1     retained_inactivity 12732  0.7957500
    2       retained_activity  2124  0.1327500
    3       failed_activation   322  0.0201250
    4         lost_inactivity   264  0.0165000
    5     failed_deactivation   191  0.0119375
    6           lost_activity   166  0.0103750
    7 successful_deactivation   109  0.0068125
    8   successful_activation    92  0.0057500

``` r
print(module_group_summary)
```

                           trajectory_group     n proportion
    1                                Stable 14856  0.9285000
    2 Unresolved start-reference difference   513  0.0320625
    3     Reconstruction-specific deviation   430  0.0268750
    4                Successful convergence   201  0.0125625

## Module-oriented recurrence and recovery

The preceding summaries count module–trajectory observations. Here each
KEGG module is instead represented by **one row**, summarising its
behaviour across all optimal reconstruction trajectories. Stable means
`retained_activity` or `retained_inactivity` within a triplet; it does
not require identical activity across different triplets.

Recovery rates are conditional on a start–reference difference in the
relevant direction. A missing opportunity yields `NA`, not zero. Counts
across trajectories are descriptive and are not independent biological
replicates. The analysis uses predicted module activity from KO
presence, not measured pathway flux.

``` r
# One observation per module and optimal healthy–reference pair is expected.
stopifnot(!anyDuplicated(module_trajectory_cohort[c("module_id", "pair_id")]))

module_recurrence_summary <- module_cohort_summary %>%
  group_by(module_id) %>%
  summarise(
    module_name = first(module_name),
    retained_activity = sum(n_trajectories[trajectory == "retained_activity"]),
    retained_inactivity = sum(n_trajectories[trajectory == "retained_inactivity"]),
    successful_activation = sum(n_trajectories[trajectory == "successful_activation"]),
    successful_deactivation = sum(n_trajectories[trajectory == "successful_deactivation"]),
    failed_activation = sum(n_trajectories[trajectory == "failed_activation"]),
    failed_deactivation = sum(n_trajectories[trajectory == "failed_deactivation"]),
    lost_inactivity = sum(n_trajectories[trajectory == "lost_inactivity"]),
    lost_activity = sum(n_trajectories[trajectory == "lost_activity"]),
    n_trajectories = sum(n_trajectories),
    .groups = "drop"
  ) %>%
  mutate(
    n_stable = retained_activity + retained_inactivity,
    n_successful_gain = successful_activation,
    n_successful_loss = successful_deactivation,
    n_successful_total = n_successful_gain + n_successful_loss,
    n_unresolved_gain = failed_activation,
    n_unresolved_loss = failed_deactivation,
    n_unresolved_total = n_unresolved_gain + n_unresolved_loss,
    n_reconstruction_specific = lost_inactivity +
      lost_activity,
    n_gain_opportunities = n_successful_gain + n_unresolved_gain,
    n_loss_opportunities = n_successful_loss + n_unresolved_loss,
    n_change_opportunities = n_gain_opportunities + n_loss_opportunities,
    gain_recovery_rate = if_else(n_gain_opportunities > 0,
                                 n_successful_gain / n_gain_opportunities,
                                 NA_real_),
    loss_recovery_rate = if_else(n_loss_opportunities > 0,
                                 n_successful_loss / n_loss_opportunities,
                                 NA_real_),
    overall_recovery_rate = if_else(n_change_opportunities > 0,
                                    n_successful_total / n_change_opportunities,
                                    NA_real_),
    stable_in_all_trajectories = n_stable == n_trajectories,
    any_successful_change = n_successful_total > 0
  )

# How many distinct selected CRC references support successful module changes?
module_reference_recurrence <- module_trajectory_cohort %>%
  group_by(module_id) %>%
  summarise(
    n_references_successful_gain = n_distinct(
      attractor[trajectory == "successful_activation"]),
    n_references_successful_loss = n_distinct(
      attractor[trajectory == "successful_deactivation"]),
    n_references_successful_any = n_distinct(
      attractor[trajectory %in% c("successful_activation", "successful_deactivation")]),
    .groups = "drop"
  )
module_recurrence_summary <- module_recurrence_summary %>%
  left_join(module_reference_recurrence, by = "module_id") %>%
  arrange(desc(n_successful_total), desc(n_change_opportunities), module_id)

stopifnot(
  all(module_recurrence_summary$n_trajectories == nrow(trajectory_info)),
  sum(module_recurrence_summary$n_trajectories) == nrow(module_trajectory_cohort)
)

module_recurrence_overview <- module_recurrence_summary %>%
  summarise(
    n_modules = n(),
    n_stable_all_trajectories = sum(stable_in_all_trajectories),
    n_any_successful_gain = sum(n_successful_gain > 0),
    n_any_successful_loss = sum(n_successful_loss > 0),
    n_any_successful_change = sum(any_successful_change),
    n_any_unresolved_difference = sum(n_unresolved_total > 0),
    n_any_reconstruction_specific_change = sum(n_reconstruction_specific > 0),
    n_any_gain_opportunity = sum(n_gain_opportunities > 0),
    n_any_loss_opportunity = sum(n_loss_opportunities > 0),
    n_any_change_opportunity = sum(n_change_opportunities > 0)
  )

# Rank gains and losses separately, retaining denominators for interpretation.
module_gain_ranking <- module_recurrence_summary %>%
  filter(n_successful_gain > 0) %>%
  arrange(desc(n_successful_gain), desc(gain_recovery_rate), module_id)
module_loss_ranking <- module_recurrence_summary %>%
  filter(n_successful_loss > 0) %>%
  arrange(desc(n_successful_loss), desc(loss_recovery_rate), module_id)

print(module_recurrence_overview)
```

    # A tibble: 1 × 10
      n_modules n_stable_all_trajector…¹ n_any_successful_gain n_any_successful_loss
          <int>                    <int>                 <int>                 <int>
    1       500                      417                    29                    47
    # ℹ abbreviated name: ¹​n_stable_all_trajectories
    # ℹ 6 more variables: n_any_successful_change <int>,
    #   n_any_unresolved_difference <int>,
    #   n_any_reconstruction_specific_change <int>, n_any_gain_opportunity <int>,
    #   n_any_loss_opportunity <int>, n_any_change_opportunity <int>

``` r
cat("\nMost frequent successful module gains:\n")
```

    Most frequent successful module gains:

``` r
print(module_gain_ranking %>%
        select(module_id, module_name, n_successful_gain,
               n_gain_opportunities, gain_recovery_rate,
               n_references_successful_gain) %>% head(15))
```

    # A tibble: 15 × 6
       module_id module_name                  n_successful_gain n_gain_opportunities
       <chr>     <chr>                                    <int>                <int>
     1 M01019    GDP-6-deoxy-Tal biosynthesi…                 9                   11
     2 M00001    Glycolysis (Embden-Meyerhof…                 8                   10
     3 M00549    UDP-Glc biosynthesis, Glc =…                 8                   10
     4 M00063    CMP-KDO biosynthesis, ribul…                 7                   11
     5 M00985    Sulfide oxidation, sulfide …                 6                    6
     6 M00982    Methylcitrate cycle                          6                    9
     7 M01025    dTDP-D-Fuc4NAc biosynthesis…                 6                    9
     8 M00555    Betaine biosynthesis, choli…                 5                    8
     9 M00620    Incomplete reductive citrat…                 5                    9
    10 M00923    UDP-L-FucNAc biosynthesis, …                 4                    4
    11 M01044    Astaxanthin biosynthesis, b…                 3                    9
    12 M01015    GDP-Man biosynthesis, Man =…                 3                   10
    13 M00924    Cobalamin biosynthesis, ana…                 2                    2
    14 M00082    Fatty acid biosynthesis, in…                 2                    3
    15 M00083    Fatty acid biosynthesis, el…                 2                    3
    # ℹ 2 more variables: gain_recovery_rate <dbl>,
    #   n_references_successful_gain <int>

``` r
cat("\nMost frequent successful module losses:\n")
```

    Most frequent successful module losses:

``` r
print(module_loss_ranking %>%
        select(module_id, module_name, n_successful_loss,
               n_loss_opportunities, loss_recovery_rate,
               n_references_successful_loss) %>% head(15))
```

    # A tibble: 15 × 6
       module_id module_name                  n_successful_loss n_loss_opportunities
       <chr>     <chr>                                    <int>                <int>
     1 M00985    Sulfide oxidation, sulfide …                 8                   12
     2 M00846    Siroheme biosynthesis, glut…                 7                    7
     3 M00972    Proline metabolism                           5                   10
     4 M00136    GABA biosynthesis, prokaryo…                 5                   11
     5 M00803    dTDP-D-angolosamine biosynt…                 4                    6
     6 M00900    Crocin biosynthesis, crocet…                 4                    8
     7 M00345    Formaldehyde assimilation, …                 4                    9
     8 M00775    Oleandomycin biosynthesis, …                 4                    9
     9 M00848    Aurachin biosynthesis, anth…                 4                   10
    10 M00903    Fosfomycin biosynthesis, ph…                 4                   15
    11 M00893    Lovastatin biosynthesis, ma…                 3                    4
    12 M01044    Astaxanthin biosynthesis, b…                 3                    4
    13 M00925    Cobalamin biosynthesis, aer…                 3                    7
    14 M00555    Betaine biosynthesis, choli…                 2                    2
    15 M00637    Anthranilate degradation, a…                 2                    2
    # ℹ 2 more variables: loss_recovery_rate <dbl>,
    #   n_references_successful_loss <int>

## Functional activations and cohort-wide repertoire expansion

Two complementary levels are distinguished: **activation events** within
an optimal triplet (start inactive, reconstruction active), and **unique
modules** active in at least one reconstruction but absent from *all*
starting and selected optimal-reference communities represented in the
32 trajectories. These are descriptive, presence-based module calls;
neither quantity is a directly optimized objective.

The three binary states are derived from the eight triplet categories.
Only the **optimal references selected in the 32 trajectories** are
included in the reference repertoire (nine distinct CRC reference
profiles); the other CRC reference profiles are outside the scope of
this analysis.

``` r
trajectory_binary <- c(
  retained_inactivity = "000", retained_activity = "111",
  successful_activation = "011", successful_deactivation = "100",
  failed_activation = "001", failed_deactivation = "110",
  lost_inactivity = "010",
  lost_activity = "101"
)

module_states <- module_trajectory_cohort %>%
  mutate(
    triplet_binary = unname(trajectory_binary[as.character(trajectory)]),
    start_active = substr(triplet_binary, 1, 1) == "1",
    reconstructed_active = substr(triplet_binary, 2, 2) == "1",
    reference_active = substr(triplet_binary, 3, 3) == "1"
  )

# Within-trajectory activations: reference-matching versus reconstruction-only.
module_activation_events <- module_states %>%
  filter(!start_active, reconstructed_active) %>%
  mutate(
    activation_type = if_else(reference_active,
                              "successful_activation",
                              "lost_inactivity")
  ) %>%
  select(healthy, attractor, pair_id, module_id, module_name,
         activation_type)

module_activation_summary <- module_activation_events %>%
  count(activation_type, name = "n_events") %>%
  tidyr::complete(
    activation_type = c("successful_activation",
                        "lost_inactivity"),
    fill = list(n_events = 0L)
  )

module_activation_by_module <- module_activation_events %>%
  group_by(module_id, module_name) %>%
  summarise(
    successful_activation = sum(activation_type == "successful_activation"),
    lost_inactivity = sum(activation_type == "lost_inactivity"),
    .groups = "drop"
  ) %>%
  mutate(total_activations = successful_activation + lost_inactivity) %>%
  arrange(desc(total_activations), module_id)

# The start repertoire is already exhaustive across the 32 trajectories.
start_repertoire <- module_states %>%
  group_by(module_id) %>%
  summarise(active_in_any_start = any(start_active), .groups = "drop")
reconstructed_repertoire <- module_states %>%
  group_by(module_id) %>%
  summarise(active_in_any_reconstruction = any(reconstructed_active),
            n_active_reconstructions = sum(reconstructed_active),
            .groups = "drop")

# The reference repertoire is restricted to optimal references in the
# 32 evaluated trajectories; no unselected CRC references are included.
reference_repertoire <- module_states %>%
  group_by(module_id) %>%
  summarise(active_in_any_reference = any(reference_active),
            .groups = "drop")

module_repertoire_summary <- module_states %>%
  distinct(module_id, module_name) %>%
  left_join(start_repertoire, by = "module_id") %>%
  left_join(reconstructed_repertoire, by = "module_id") %>%
  left_join(reference_repertoire, by = "module_id") %>%
  mutate(
    newly_active_at_cohort_level = active_in_any_reconstruction &
      !active_in_any_start & !active_in_any_reference
  ) %>%
  arrange(desc(newly_active_at_cohort_level), module_id)

new_cohort_modules <- module_repertoire_summary %>%
  filter(newly_active_at_cohort_level) %>%
  arrange(desc(n_active_reconstructions), module_id)

module_repertoire_overview <- tibble(
  metric = c("modules_total", "active_in_any_start",
             "active_in_any_reference", "active_in_any_reconstruction",
             "newly_active_in_reconstructions_only"),
  n_modules = c(nrow(module_repertoire_summary),
    sum(module_repertoire_summary$active_in_any_start),
    sum(module_repertoire_summary$active_in_any_reference),
    sum(module_repertoire_summary$active_in_any_reconstruction),
    nrow(new_cohort_modules))
)

print(module_activation_summary)
```

    # A tibble: 2 × 2
      activation_type       n_events
      <chr>                    <int>
    1 lost_inactivity            264
    2 successful_activation       92

``` r
print(module_repertoire_overview)
```

    # A tibble: 5 × 2
      metric                               n_modules
      <chr>                                    <int>
    1 modules_total                              500
    2 active_in_any_start                        113
    3 active_in_any_reference                    112
    4 active_in_any_reconstruction               125
    5 newly_active_in_reconstructions_only        12

``` r
print(new_cohort_modules)
```

       module_id
    1     M00140
    2     M00122
    3     M01004
    4     M01017
    5     M00064
    6     M00888
    7     M00931
    8     M01028
    9     M00988
    10    M01018
    11    M00949
    12    M00550
                                                                                        module_name
    1                                                          C1-unit interconversion, prokaryotes
    2                                   Cobalamin biosynthesis, cobyrinate a,c-diamide => cobalamin
    3                                                    UDP-Galf biosynthesis, UDP-Glc => UDP-Galf
    4                                                  GDP-L-Col biosynthesis, GDP-Man => GDP-L-Col
    5                                   ADP-LDmanHep biosynthesis, sedoheptulose-7P => ADP-LDmanHep
    6  Galactofuranan biosynthesis, decaprenyl phosphate + UDP-GlcNAc (+ dTDP-Rha/UDP-Galf) => GL-5
    7                                         Menaquinone biosynthesis, modified futalosine pathway
    8                                   GDP-DDmanHep biosynthesis, sedoheptulose-7P => GDP-DDmanHep
    9                                       PreQ1 biosynthesis, GTP => 7-Aminomethyl-7-deazaguanine
    10                                                 GDP-D-Rha biosynthesis, GDP-Man => GDP-D-Rha
    11                                       Staphylopine biosynthesis, L-histidine => staphylopine
    12                                            Ascorbate degradation, ascorbate => D-xylulose-5P
       active_in_any_start active_in_any_reconstruction n_active_reconstructions
    1                FALSE                         TRUE                       28
    2                FALSE                         TRUE                       20
    3                FALSE                         TRUE                       17
    4                FALSE                         TRUE                       12
    5                FALSE                         TRUE                       11
    6                FALSE                         TRUE                        9
    7                FALSE                         TRUE                        9
    8                FALSE                         TRUE                        5
    9                FALSE                         TRUE                        4
    10               FALSE                         TRUE                        4
    11               FALSE                         TRUE                        2
    12               FALSE                         TRUE                        1
       active_in_any_reference newly_active_at_cohort_level
    1                    FALSE                         TRUE
    2                    FALSE                         TRUE
    3                    FALSE                         TRUE
    4                    FALSE                         TRUE
    5                    FALSE                         TRUE
    6                    FALSE                         TRUE
    7                    FALSE                         TRUE
    8                    FALSE                         TRUE
    9                    FALSE                         TRUE
    10                   FALSE                         TRUE
    11                   FALSE                         TRUE
    12                   FALSE                         TRUE

## Build the complete categorical matrix and module labels

``` r
# Keep the full matrix separate from the filtered display matrix.
module_transition_matrix <- module_trajectory_cohort %>%
  select(module_id, pair_id, trajectory) %>%
  pivot_wider(names_from = pair_id, values_from = trajectory) %>%
  column_to_rownames("module_id") %>%
  as.matrix()
module_transition_matrix <- module_transition_matrix[
  , trajectory_info$pair_id, drop = FALSE
]

# Define labels before using them in the optional long-name display filter.
module_labels <- module_trajectory_cohort %>%
  distinct(module_id, module_name) %>%
  mutate(
    module_label = if_else(
      is.na(module_name) | module_name == "",
      module_id,
      paste0(module_name, " (", module_id, ")")
    )
  )
module_label_vector <- setNames(module_labels$module_label,
                                module_labels$module_id)
```

## Select modules for display only

``` r
keep_modules <- rep(TRUE, nrow(module_transition_matrix))
if (remove_uniform_stable_modules) {
  keep_modules <- apply(module_transition_matrix, 1, function(x) {
    !(all(x == "retained_inactivity") || all(x == "retained_activity"))
  })
}
keep_modules_length <- nchar(
  module_label_vector[rownames(module_transition_matrix)]
) <= max_label_length

heatmap_module_selection <- tibble(
  module_id = rownames(module_transition_matrix),
  uniform_stable = !keep_modules,
  label_too_long = !keep_modules_length,
  included_in_heatmap = keep_modules & keep_modules_length
)
module_transition_display <- module_transition_matrix[
  heatmap_module_selection$included_in_heatmap, , drop = FALSE
]
cat("\nModules omitted as uniformly stable:", sum(!keep_modules), "\n")
```

    Modules omitted as uniformly stable: 417 

``` r
cat("Further modules omitted due to long names:",
    sum(keep_modules & !keep_modules_length), "\n")
```

    Further modules omitted due to long names: 2 

``` r
cat("Modules displayed:", nrow(module_transition_display), "\n")
```

    Modules displayed: 81 

## Common module order: Hamming distance and average linkage

``` r
# Hamming distance is the fraction of trajectories with different categories.
# This distance is needed once, so calculate it directly without another helper.
n_modules <- nrow(module_transition_display)
hamming_matrix <- matrix(0, n_modules, n_modules,
                         dimnames = list(rownames(module_transition_display),
                                         rownames(module_transition_display)))
if (n_modules > 1) {
  for (i in seq_len(n_modules - 1)) {
    for (j in (i + 1):n_modules) {
      hamming_matrix[i, j] <- mean(
        module_transition_display[i, ] != module_transition_display[j, ]
      )
      hamming_matrix[j, i] <- hamming_matrix[i, j]
    }
  }
  row_clustering <- hclust(as.dist(hamming_matrix), method = "average")
  module_order <- rownames(module_transition_display)[row_clustering$order]
} else {
  module_order <- rownames(module_transition_display)
}
```

## Attractor panels and original category colours

``` r
module_transition_colors <- c(
  retained_activity = "#4D4D4D",
  retained_inactivity = "#F2F2F2",
  successful_activation = "#0072B2",
  successful_deactivation = "#D55E00",
  failed_activation = "#56B4E9",
  failed_deactivation = "#E69F00",
  lost_inactivity = "#CC79A7",
  lost_activity = "#009E73"
)

# Preserve the original preferred panel order; include any newly selected refs.
attractor_order <- c("pat1", "pat8", "pat9", "pat10", "pat6",
                     "pat11", "pat13", "pat17", "pat18")
attractor_order <- c(
  attractor_order[attractor_order %in% used_attractors],
  setdiff(used_attractors, attractor_order)
)

ht_list <- NULL
for (pat in attractor_order) {
  # Preserve the original alphabetical healthy-ID order within each panel.
  trajs <- trajectory_info %>%
    filter(attractor == pat) %>%
    arrange(healthy) %>%
    pull(pair_id)
  mat_pat <- module_transition_display[module_order, trajs, drop = FALSE]
  n_pat <- length(trajs)

  ht <- Heatmap(
    mat_pat,
    name = paste0("Transition_", pat),
    col = module_transition_colors,
    width = unit(max(3, n_pat * 3), "mm"),
    column_title = paste0(pat, " (n = ", n_pat, ")"),
    column_title_rot = ifelse(n_pat <= 3, 45, 0),
    column_title_gp = gpar(fontsize = 9),
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    show_row_names = pat == attractor_order[1],
    row_names_side = "left",
    row_labels = module_label_vector[rownames(mat_pat)],
    row_names_gp = gpar(fontsize = 6),
    show_column_names = TRUE,
    column_names_gp = gpar(fontsize = 6),
    column_names_rot = 45,
    rect_gp = gpar(col = "white", lwd = 0.2),
    border = TRUE,
    show_heatmap_legend = FALSE
  )
  ht_list <- if (is.null(ht_list)) ht else ht_list + ht
}

module_transition_legend <- Legend(
  title = "Module transition",
  labels = names(module_transition_colors),
  legend_gp = gpar(fill = module_transition_colors),
  labels_gp = gpar(fontsize = 7),
  title_gp = gpar(fontsize = 8)
)

png(
  file.path(figure_dir, "Figure_KEGG_module_transition_by_attractor.png"),
  width = 11, height = 9, units = "in", res = png_dpi, bg = "white"
)
draw(
  ht_list,
  heatmap_legend_side = "right",
  heatmap_legend_list = list(module_transition_legend),
  padding = unit(c(2, 80, 2, 30), "mm")
)
invisible(dev.off())
```

<div id="fig-module-transitions">

<img src="figures/Figure_KEGG_module_transition_by_attractor.png"
style="width:100.0%" />

Figure 1: KEGG module trajectories across optimal reconstructions,
grouped by the selected CRC reference. Panels share the same module
order obtained using Hamming distance and average linkage. Uniformly
stable modules and long labels are omitted according to the display
settings; complete tables retain all evaluated modules.

</div>

## Save results

``` r
# Individual save calls stay explicit; repetitive table exports share a loop.
saveRDS(module_trajectory_cohort,
        file.path(output_dir, "module_trajectory_cohort.rds"))
saveRDS(module_attractor_summary,
        file.path(output_dir, "module_attractor_summary.rds"))
saveRDS(module_transition_matrix,
        file.path(output_dir, "module_transition_matrix.rds"))
saveRDS(module_transition_display,
        file.path(output_dir, "module_transition_display.rds"))

export_tables <- list(
  trajectory_info = trajectory_info,
  modules_per_trajectory = modules_per_trajectory,
  module_trajectory_summary = module_trajectory_summary,
  module_cohort_summary = module_cohort_summary,
  module_recurrence_summary = module_recurrence_summary,
  module_recurrence_overview = module_recurrence_overview,
  module_gain_ranking = module_gain_ranking,
  module_loss_ranking = module_loss_ranking,
  module_attractor_summary = module_attractor_summary,
  module_group_summary = module_group_summary,
  module_activation_events = module_activation_events,
  module_activation_summary = module_activation_summary,
  module_activation_by_module = module_activation_by_module,
  module_repertoire_summary = module_repertoire_summary,
  module_repertoire_overview = module_repertoire_overview,
  new_cohort_modules = new_cohort_modules,
  successful_module_changes = successful_module_changes,
  unresolved_module_changes = unresolved_module_changes,
  reconstruction_specific_modules = reconstruction_specific_modules,
  heatmap_module_selection = heatmap_module_selection
)
for (table_name in names(export_tables)) {
  write.table(
    export_tables[[table_name]],
    file.path(output_dir, paste0(table_name, ".tsv")),
    sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
  )
}
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
cat("\nCohort KEGG module trajectory analysis completed.\n")
```

    Cohort KEGG module trajectory analysis completed.

``` r
cat("Tables:", output_dir, "\nFigures:", figure_dir, "\n")
```

    Tables: C:/deconvolve_FULLvignette-main/docs//1_ResultsCRC/3_Cohort_level_analysis/3_2_Cohort-level_patterns_of_KEGG_module_activity/results 
    Figures: C:/deconvolve_FULLvignette-main/docs/1_ResultsCRC/3_Cohort_level_analysis/3_2_Cohort-level_patterns_of_KEGG_module_activity/figures 
