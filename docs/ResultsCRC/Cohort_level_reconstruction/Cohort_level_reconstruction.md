# Cohort-level properties of reconstruction trajectories


- [Workflow overview](#workflow-overview)
- [Inputs](#inputs)
- [Outputs](#outputs)
- [Assumptions](#assumptions)
- [Methodological decisions](#methodological-decisions)
- [Main functions](#main-functions)
- [Analysis](#analysis)
  - [Packages and settings](#packages-and-settings)
  - [Helper functions](#helper-functions)
  - [Load reusable inputs](#load-reusable-inputs)
  - [Optional check of the metabolic potential against
    Smat2026](#optional-check-of-the-metabolic-potential-against-smat2026)
  - [Reconstruction attractors and most distant
    references](#reconstruction-attractors-and-most-distant-references)
  - [Taxonomic reconstruction
    patterns](#taxonomic-reconstruction-patterns)
    - [Attractor-specific bacterial
      changes](#attractor-specific-bacterial-changes)
    - [Recruitment of extra taxa](#recruitment-of-extra-taxa)
  - [Metabolic transitions along the optimal
    trajectories](#metabolic-transitions-along-the-optimal-trajectories)
    - [Attractor-specific metabolic
      transitions](#attractor-specific-metabolic-transitions)
    - [Metabolic heatmap: metabolite selection for
      display](#metabolic-heatmap-metabolite-selection-for-display)
    - [Metabolic transition heatmap](#metabolic-transition-heatmap)
- [Values for the chapter text](#values-for-the-chapter-text)
  - [Summary values](#summary-values)
  - [Taxa discussed in the chapter](#taxa-discussed-in-the-chapter)
  - [Plot legends](#plot-legends)
  - [Save session information](#save-session-information)
- [Bibliography](#bibliography)

This workflow reproduces the manuscript chapter *Cohort-level properties
of reconstruction trajectories*, including its subsections *Integrated
patterns of taxonomic and metabolic reconstruction* and *Recurrent
metabolic changes across reconstructed communities*, and the three plots
that belong to it:

| Plot | File in `figures/` | Content |
|----|----|----|
| Attractor-specific bacterial changes | `Figure_attractor_specific_bacterial_changes.png` / `.pdf` | Increased, removed and decreased taxa for the four main reconstruction attractors. |
| Recruitment of extra taxa | `Figure_attractor_specific_extras.png` / `.pdf` | Taxa introduced as extras, per attractor, with the total count across the cohort. |
| Metabolic transition heatmap | `Figure_metabolic_transition_heatmap.png` / `.pdf` | Metabolite-level transition categories for all 32 optimal trajectories, grouped by attractor. |

The analysis moves from single reconstructions to the cohort of 32
optimal reconstruction trajectories, one per healthy starting community
(the CRC reference with the minimal approximation error). It asks
whether optimal references are used uniformly or whether *reconstruction
attractors* emerge; which bacterial rearrangements recur across
trajectories and which are attractor-specific; and how
metabolic-potential scores change along the trajectories.

Save this document in `docs/ResultsCRC/Cohort_level_reconstruction/`.
The default `work_dir: "../../.."` resolves the repository root relative
to this document; an absolute repository path can also be supplied. All
other path parameters are relative to `work_dir`. Inputs are read from
`data/`. Tables are exported to `results/` and figures to `figures/`
inside the chapter directory; no other folders are created. Upload the
rendered `.md`, `results/` and `figures/` together with the `.qmd`,
preserving their relative locations.

Taxon names come directly from `newNAMS`, which already contains the
updated taxonomy; no separate taxonomy-update table is used.

# Workflow overview

```mermaid
---
config:
  flowchart:
    wrappingWidth: 300
---
flowchart TD
    A["`pairwise_reconstruction_errors_and_distances.rdata
pred_err_matrix`"] --> B["`Optimal (minimum-error) and most
distant (maximum-error) reference
per healthy community`"]
    B --> C["`Reconstruction attractors
and their usage`"]
    D["`pairwise_reconstruction_composition_profiles.rdata
W_start, W_hat`"] --> E["`Classify taxon changes in the
32 optimal trajectories`"]
    N1["`Taxon names
newNAMS`"] --> E
    B --> E
    E --> PB["`Bacterial changes: increased,
removed and decreased taxa`"]
    E --> PE["`Recruitment of extra taxa`"]
    M["`pairwise_reconstruction_metabolic_profiles.rdata
D_start, D_hat`"] --> G["`classify_transition()
metabolite × trajectory`"]
    B --> G
    S["`Smat2026.rda (optional check)`"] -.-> M
    G --> H["`Cohort summaries and
attractor-specific transitions`"]
    N2["`Metabolite names
CHEMnamsKEGGCMPD`"] --> I
    H --> I["`Selection for display, Hamming
distance + average linkage`"]
    I --> PH["`Metabolic transition
heatmap`"]
    C --> T["`TSV tables in results/
and values for the chapter text`"]
    E --> T
    H --> T
```

# Inputs

All input paths are relative to the repository root. The three `.rdata`
files are written by
`docs/ResultsCRC/ReferenceSelectionAndVariabilityInReconstructionPerformance/01_reference_selection_reconstruction_v4.qmd`.

| Input | File / object | Description |
|----|----|----|
| Approximation errors | `data/pairwise_reconstruction_errors_and_distances.rdata`: `pred_err_matrix` | 32 healthy × 22 CRC-reference matrix of approximation errors. `Ddist` and `Wdist` are loaded but not used. |
| Bacterial compositions | `data/pairwise_reconstruction_composition_profiles.rdata`: `W_start`, `W_hat` | Taxa × healthy matrix and taxa × healthy × reference reconstruction array. `W_ref` is not used. |
| Metabolic potential | `data/pairwise_reconstruction_metabolic_profiles.rdata`: `D_start`, `D_hat` | Metabolite × healthy matrix and metabolite × healthy × reference array of PRMT-based metabolic-potential scores. `D_ref` is not used. |
| Taxon names | `data/newNAMS.rda` (`taxon_names_file`): `newNAMS` | Named character vector, taxon ID → current name. |
| Metabolite names | `data/CHEMnamsKEGGCMPD.rda` (`metabolite_names_file`): `CHEMnamsKEGGCMPD_new` | Named character vector, KEGG ID → compound name (the same dictionary as in the latent-factor chapter). A data frame with columns `ID` and `name` is also accepted. |
| PRMT matrix (optional) | `data/Smat2026.rda` (`smat_file`) | Used only to check that `D_start` equals `S W_start`; the analysis itself uses the stored `D_start` and `D_hat`. |

# Outputs

Tables are saved in `results/`; figures in `figures/`.

| Output | Type | Description |
|----|----|----|
| `attractor_assignment.tsv` | TSV | Optimal and most distant reference, with errors, for each healthy community. |
| `attractor_usage.tsv` | TSV | Number of times each CRC reference is optimal or most distant. |
| `taxon_changes_per_trajectory.tsv` | TSV | Every taxon change event (increased, decreased, removed, extra) in the 32 optimal trajectories. |
| `taxon_changes_cohort.tsv` | TSV | Cohort-level frequency of each change type per taxon. |
| `taxon_changes_by_attractor.tsv` | TSV | Count and proportion of each change type per taxon and attractor. |
| `bacterial_changes_selected_taxa.tsv` | TSV | Taxa shown in the bacterial-changes plot and the attractor/change type that selected them. |
| `extras_by_attractor.tsv` | TSV | Data behind the extras plot. |
| `metabolite_transition_matrix.tsv` | TSV | Metabolite × trajectory matrix of transition categories. |
| `metabolite_transition_distribution.tsv` | TSV | Frequency of each category across all metabolite–trajectory combinations. |
| `metabolite_summary.tsv` | TSV | Per metabolite: no change, sign reversals, zero transitions, magnitude changes. |
| `metabolite_overall_summary.tsv` | TSV | Cohort-level counts used in the text. |
| `metabolite_transitions_by_attractor.tsv` | TSV | Count and proportion of each category per metabolite and attractor. |
| `metabolite_magnitude_attractor_specific.tsv` | TSV | Metabolites with fully consistent but direction-switching magnitude changes across the main attractors. |
| `metabolite_zero_attractor_specific.tsv` | TSV | Metabolites with attractor-specific transitions from zero. |
| `metabolic_heatmap_metabolite_selection.tsv` | TSV | Every candidate metabolite, the criteria that selected it and whether it was displayed. |
| `smat_consistency_check.tsv` | TSV | Agreement of `D_start` with `S W_start` (only if `smat_file` exists). |
| `key_numbers.tsv` | TSV | Cohort-level values quoted in the chapter text, all computed in this document. |
| `highlighted_taxa_by_attractor.tsv` | TSV | Counts of increased, removed and decreased trajectories toward the main attractors for the taxa discussed in the text. |
| `highlighted_taxa_pooled.tsv` | TSV | The same counts pooled over the other three main attractors, over the distinct attractor and over all four. |
| `taxon_dominant_by_attractor.tsv` | TSV | For each taxon shown in the bacterial-changes plot and each main attractor, the change type reaching `min_attractor_prop` (or none). |
| `Figure_attractor_specific_bacterial_changes.png` / `.pdf` | Figure | Attractor-specific bacterial changes. |
| `Figure_attractor_specific_extras.png` / `.pdf` | Figure | Recruitment of extra taxa. |
| `Figure_metabolic_transition_heatmap.png` / `.pdf` | Figure | Metabolic transition heatmap. |
| `sessionInfo.txt` | Text | R version, platform and package information. |

# Assumptions

- The reference-selection workflow has already generated the three
  reusable `.rdata` files in `data/`.
- `W_start`, `W_hat`, `D_start` and `D_hat` have named, mutually
  consistent dimensions (`hea1`–`hea32`, `pat1`–`pat22`), and every
  healthy–reference pair has a reconstructed profile.
- Taxon IDs in `W_start` match the names of `newNAMS`; metabolite IDs in
  `D_start` are KEGG identifiers matching the names of
  `CHEMnamsKEGGCMPD`.
- `D_start` and `D_hat` contain no missing values, so the scalar
  `classify_transition()` never meets `NA`.
- At least `n_magnitude_subset` metabolites fulfil the magnitude-change
  criterion (otherwise all of them are shown).
- Required packages: `dplyr`, `tidyr`, `tibble`, `purrr`, `ggplot2`,
  `ggtext`, `patchwork`, `ComplexHeatmap`, `grid` and `knitr`.

# Methodological decisions

| Decision | Rationale / interpretation |
|----|----|
| Minimum-error reference | One optimal trajectory per healthy community, `which.min(pred_err_matrix)` row-wise, as in Methods (*Selection of reference profiles*). Ties use the first reference in column order and are reported. “Attractor” denotes this selected reference; no dynamical attraction is inferred. The most distant reference is the row-wise maximum error. |
| Main attractors | pat1, pat8, pat9 and pat10, the four most frequently selected references (trajectory counts in the summary values below). They are used for the taxon selection of the bacterial-changes plot and for the attractor-specific metabolic criteria. |
| Attractor order | pat1, pat8, pat9, pat10, pat6, pat11, pat13, pat17, pat18 in all plots (the order of the KEGG-module chapter); any other selected reference is appended. |
| Taxon change classes | With tolerance `taxon_tol` (1e-6) for both zero and equality: *Increased* (present, higher), *Decreased* (present, lower, still \> 0), *Removed* (present → 0), *Extra* (absent → present), otherwise unchanged. |
| Selection for the bacterial-changes plot | A taxon is shown when *Increased*, *Removed* or *Decreased* occurs in ≥ `min_attractor_prop` (80%) of the trajectories toward at least one main attractor (for pat10, n = 5: ≥ 4/5). Rows are ordered by Ward clustering (`ward.D2`, Euclidean distance) of the attractor × change-type proportion profiles; the clustered order is applied to the plotted labels. |
| Selection for the extras plot | All taxa introduced as an extra in at least one optimal trajectory, for all attractors. Row order as in the bacterial-changes plot, applied to the attractor proportion profiles. |
| Stored metabolic potential | `D_start` and `D_hat` are used as stored by the reference-selection workflow (metabolic potential `d = S w`, with `S` from `Smat2026.rda`); they are not recomputed. An optional check confirms `D_start = S W_start`. |
| Transition categories | The original scalar `classify_transition(a, b)` with exact comparisons, so any non-zero difference counts as a change and only exact zeros count as zero. |
| Fully consistent transition | Within an attractor, a metabolite is consistent when one category occurs in 100% of its trajectories (`max_proportion == 1`). |
| Recurrent sign reversals / zero transitions | `n_sign_reversal` (NegPos + PosNeg) or `n_zero_transition` (Neg0 + 0Neg + 0Pos + Pos0) in ≥ `min_recurrent_traj` (20) of the 32 trajectories. |
| Attractor-specific magnitude changes | Fully consistent in all four main attractors, with opposite magnitude directions within the same sign (PosmorePos and PoslessPos, or NegmoreNeg and NeglessNeg). |
| Representative subset of 15 | `n_magnitude_subset` metabolites drawn at random from the magnitude-change set with `set.seed(magnitude_seed)` (123), exactly as in the source script. The draw depends on the row order of that set, so the pipeline is kept unchanged. |
| Attractor-specific transitions from zero | Among main attractors, 0Neg or 0Pos with proportion \> 0.8 in one or two attractors, and at most one such trajectory in every main attractor where the proportion is below 1. |
| hea27–pat6 triplet metabolites | The 13 KEGG IDs highlighted in the individual triplet analysis are always added. |
| Display-only label filter | Metabolites whose display label `name (ID)` is longer than `max_label_length` (65) characters are omitted from the metabolic heatmap only; all tables keep them. Labels use `CHEMnamsKEGGCMPD`. |
| Hamming distance and average linkage | Metabolites are compared by the fraction of trajectories with different categories, using all 32 trajectories (all attractors shown in the heatmap). One row order is shared by all panels; columns are not clustered. |
| Categorical colours | The original transition colours; colour encodes category, not an ordered numerical scale. |
| Layout of the taxonomic plots | Drawn at the journal full-page width (`figure_width_in`, 7.4 in), so fonts keep their size on the page; the height follows the number of rows. Taxon labels show the name in italics and the taxon ID in parentheses. Both plots use the same attractor order. |
| Figure export | PNG at `png_dpi` (300 dpi) for the rendered Markdown and PDF for the manuscript. |

# Main functions

| Function / source | Role |
|----|----|
| `classify_transition()` | Original scalar classifier of the transition of a metabolite score from the starting to the reconstructed community. |
| `classify_taxon_change()` | Classifies taxon abundance changes (increased, decreased, removed, extra). |
| `ward_order()` | Row order from Ward clustering of proportion profiles. |
| `hamming_dist()` | Fraction of trajectories in which two metabolites differ in category. |
| `read_metabolite_names()` | Reads metabolite names from a data frame (`ID`, `name`) or a named vector. |
| `ggplot2`, `ggtext`, `patchwork` | Bacterial-changes and extras plots. |
| `ComplexHeatmap::Heatmap()`, `Legend()`, `draw()` | Attractor panels of the metabolic heatmap. |
| `write_tsv_result()`, `sessionInfo()` | Export tables and the execution environment. |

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
library(purrr)
library(ggplot2)
library(ggtext)
library(patchwork)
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

taxon_tol <- params$taxon_tol
min_attractor_prop <- params$min_attractor_prop
min_recurrent_traj <- params$min_recurrent_traj
n_magnitude_subset <- params$n_magnitude_subset
magnitude_seed <- params$magnitude_seed
max_label_length <- params$max_label_length
png_dpi <- params$png_dpi

main_attractors <- c("pat1", "pat8", "pat9", "pat10")
preferred_attractor_order <- c("pat1", "pat8", "pat9", "pat10", "pat6",
                               "pat11", "pat13", "pat17", "pat18")

# KEGG IDs highlighted in the individual hea27 -> pat6 triplet analysis.
triplet_hea27_pat6_metabolites <- c(
  "C00133", "C00882", "C00094", "C19706", "C01050", "C00083", "C22178",
  "C00342", "C03345", "C00199", "C00894", "C02232", "C02133"
)

taxon_change_levels <- c("Increased", "Decreased", "Removed", "Extra")
bacterial_categories <- c("Increased", "Removed", "Decreased")

transition_levels <- c("NegmoreNeg", "NeglessNeg", "NegPos", "Neg0", "0Neg",
                       "0Pos", "Pos0", "PosNeg", "PoslessPos", "PosmorePos",
                       "No change")

# Original transition colours.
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
transition_legend_order <- c("NegmoreNeg", "NeglessNeg", "Neg0", "0Neg",
                             "NegPos", "No change", "PosNeg", "0Pos", "Pos0",
                             "PoslessPos", "PosmorePos")
```

## Helper functions

``` r
write_tsv_result <- function(x, file) {
  write.table(x, file.path(output_dir, file), sep = "\t", quote = FALSE,
              row.names = FALSE, na = "")
}

frac <- function(k, n) sprintf("%d/%d (%.1f%%)", as.integer(k), as.integer(n), 100 * k / n)

save_figure <- function(plot, name, width, height) {
  ggsave(file.path(figure_dir, paste0(name, ".png")), plot,
         width = width, height = height, dpi = png_dpi, bg = "white")
  ggsave(file.path(figure_dir, paste0(name, ".pdf")), plot,
         width = width, height = height, bg = "white")
  invisible(name)
}

# Original scalar transition classifier (exact comparisons).
classify_transition <- function(a, b) {
  if (a == b) {
    return("No change")
  } else if (a < 0 & b < 0) {
    return(ifelse(b > a, "NeglessNeg", "NegmoreNeg"))
  } else if (a < 0 & b >= 0) {
    return(ifelse(b > 0, "NegPos", "Neg0"))
  } else if (a == 0 & b != 0) {
    return(ifelse(b > 0, "0Pos", "0Neg"))
  } else if (a > 0 & b <= 0) {
    return(ifelse(b < 0, "PosNeg", "Pos0"))
  } else if (a > 0 & b > 0) {
    return(ifelse(b >= a, "PosmorePos", "PoslessPos"))
  } else {
    return("Unknown")
  }
}

classify_taxon_change <- function(w_start, w_hat, tol) {
  case_when(
    w_start <= tol & w_hat > tol           ~ "Extra",
    w_start >  tol & w_hat <= tol          ~ "Removed",
    w_start >  tol & w_hat > w_start + tol ~ "Increased",
    w_start >  tol & w_hat < w_start - tol ~ "Decreased",
    TRUE                                   ~ "Unchanged"
  )
}

ward_order <- function(m) {
  if (nrow(m) > 2) rownames(m)[hclust(dist(m), method = "ward.D2")$order] else rownames(m)
}

# Fraction of trajectories in which two metabolites have different categories.
hamming_dist <- function(x) {
  n <- nrow(x)
  d <- matrix(0, nrow = n, ncol = n)
  for (i in seq_len(n - 1)) {
    for (j in (i + 1):n) {
      d[i, j] <- mean(x[i, ] != x[j, ])
      d[j, i] <- d[i, j]
    }
  }
  as.dist(d)
}

# Accepts a data frame with columns ID and name, or a named character vector.
read_metabolite_names <- function(file) {
  env <- new.env()
  load(file, envir = env)
  obj <- mget(ls(env), envir = env)
  df <- Filter(function(x) is.data.frame(x) && all(c("ID", "name") %in% names(x)), obj)
  if (length(df) > 0) {
    x <- df[[1]]
    return(setNames(as.character(x$name), as.character(x$ID)))
  }
  vec <- Filter(function(x) is.character(x) && !is.null(names(x)), obj)
  if (length(vec) > 0) return(vec[[1]])
  stop("No metabolite-name table (ID, name) or named character vector in ", file)
}

load_single_object <- function(file, predicate) {
  env <- new.env()
  load(file, envir = env)
  obj <- Filter(predicate, mget(ls(env), envir = env))
  if (length(obj) != 1) stop("Expected exactly one matching object in ", file)
  obj[[1]]
}
```

## Load reusable inputs

``` r
load(file.path(data_dir, "pairwise_reconstruction_errors_and_distances.rdata"))
load(file.path(data_dir, "pairwise_reconstruction_composition_profiles.rdata"))
load(file.path(data_dir, "pairwise_reconstruction_metabolic_profiles.rdata"))
load(file.path(data_dir, params$taxon_names_file))
stopifnot(exists("newNAMS"))

metabolite_name_map <- read_metabolite_names(
  file.path(data_dir, params$metabolite_names_file)
)

healthy_names <- rownames(pred_err_matrix)
reference_names <- colnames(pred_err_matrix)
n_traj <- length(healthy_names)
n_ref <- length(reference_names)

stopifnot(
  all(healthy_names %in% colnames(W_start)),
  all(healthy_names %in% dimnames(W_hat)[[2]]),
  all(reference_names %in% dimnames(W_hat)[[3]]),
  identical(rownames(W_start), dimnames(W_hat)[[1]]),
  all(healthy_names %in% colnames(D_start)),
  identical(rownames(D_start), dimnames(D_hat)[[1]]),
  !anyNA(D_start), !anyNA(D_hat)
)

cat("Healthy communities:", n_traj, "| CRC references:", n_ref,
    "| taxa:", nrow(W_start), "| metabolites:", nrow(D_start), "\n")
```

    Healthy communities: 32 | CRC references: 22 | taxa: 320 | metabolites: 4195 

## Optional check of the metabolic potential against Smat2026

``` r
smat_path <- file.path(data_dir, params$smat_file)
if (file.exists(smat_path)) {
  S <- load_single_object(smat_path, function(x) is.matrix(x) && is.numeric(x))
  if (!all(rownames(W_start) %in% colnames(S)) && all(rownames(W_start) %in% rownames(S))) {
    S <- t(S)
  }
  shared_taxa <- intersect(colnames(S), rownames(W_start))
  shared_met <- intersect(rownames(S), rownames(D_start))
  D_check <- S[shared_met, shared_taxa, drop = FALSE] %*%
    W_start[shared_taxa, healthy_names, drop = FALSE]
  smat_check <- tibble(
    metabolites_in_S = nrow(S),
    metabolites_in_D_start = nrow(D_start),
    shared_metabolites = length(shared_met),
    taxa_in_S = ncol(S),
    taxa_in_W_start = nrow(W_start),
    shared_taxa = length(shared_taxa),
    max_abs_difference = max(abs(D_check - D_start[shared_met, healthy_names])),
    correlation = cor(c(D_check), c(D_start[shared_met, healthy_names]))
  )
  write_tsv_result(smat_check, "smat_consistency_check.tsv")
  knitr::kable(smat_check)
} else {
  cat("Smat file not found; check skipped.\n")
}
```

| metabolites_in_S | metabolites_in_D_start | shared_metabolites | taxa_in_S | taxa_in_W_start | shared_taxa | max_abs_difference | correlation |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4195 | 4195 | 4195 | 314 | 320 | 313 | 0 | 1 |

## Reconstruction attractors and most distant references

``` r
best_reference <- reference_names[apply(pred_err_matrix, 1, which.min)]
pair_names <- paste0(healthy_names, "_", best_reference)

trajectory_info <- tibble(
  trajectory = pair_names,
  healthy = healthy_names,
  attractor = best_reference,
  best_error = apply(pred_err_matrix, 1, min),
  most_distant = reference_names[apply(pred_err_matrix, 1, which.max)],
  worst_error = apply(pred_err_matrix, 1, max)
)

n_ties <- sum(apply(pred_err_matrix, 1, function(x) sum(x == min(x)) > 1))
cat("Healthy communities with tied optimal references:", n_ties, "\n")
```

    Healthy communities with tied optimal references: 0 

``` r
attractor_n <- trajectory_info %>% count(attractor, name = "n_trajectories")

attractor_usage <- tibble(reference = reference_names) %>%
  left_join(count(trajectory_info, attractor, name = "n_optimal"),
            by = c("reference" = "attractor")) %>%
  left_join(count(trajectory_info, most_distant, name = "n_most_distant"),
            by = c("reference" = "most_distant")) %>%
  mutate(across(c(n_optimal, n_most_distant), ~ replace_na(.x, 0L)),
         percent_optimal = 100 * n_optimal / n_traj,
         percent_most_distant = 100 * n_most_distant / n_traj) %>%
  arrange(desc(n_optimal), desc(n_most_distant))

used_attractors <- attractor_n$attractor
attractor_order <- c(
  preferred_attractor_order[preferred_attractor_order %in% used_attractors],
  setdiff(used_attractors, preferred_attractor_order)
)
attractor_labels <- setNames(
  paste0(attractor_n$attractor, "\n(n = ", attractor_n$n_trajectories, ")"),
  attractor_n$attractor
)

n_of <- function(ref, column = "n_optimal") {
  attractor_usage[[column]][attractor_usage$reference == ref]
}
n_selected <- sum(attractor_usage$n_optimal > 0)
n_most_distant_refs <- sum(attractor_usage$n_most_distant > 0)
n_main_traj <- sum(trajectory_info$attractor %in% main_attractors)

write_tsv_result(trajectory_info, "attractor_assignment.tsv")
write_tsv_result(attractor_usage, "attractor_usage.tsv")

attractor_usage %>%
  filter(n_optimal > 0 | n_most_distant > 0) %>%
  knitr::kable(digits = 1)
```

| reference | n_optimal | n_most_distant | percent_optimal | percent_most_distant |
|:----------|----------:|---------------:|----------------:|---------------------:|
| pat1      |         8 |              3 |            25.0 |                  9.4 |
| pat8      |         6 |              0 |            18.8 |                  0.0 |
| pat9      |         5 |              0 |            15.6 |                  0.0 |
| pat10     |         5 |              0 |            15.6 |                  0.0 |
| pat6      |         3 |             14 |             9.4 |                 43.8 |
| pat11     |         2 |              0 |             6.2 |                  0.0 |
| pat13     |         1 |              0 |             3.1 |                  0.0 |
| pat17     |         1 |              0 |             3.1 |                  0.0 |
| pat18     |         1 |              0 |             3.1 |                  0.0 |
| pat15     |         0 |              6 |             0.0 |                 18.8 |
| pat19     |         0 |              6 |             0.0 |                 18.8 |
| pat14     |         0 |              3 |             0.0 |                  9.4 |

## Taxonomic reconstruction patterns

``` r
taxon_lookup <- tibble(taxon = rownames(W_start)) %>%
  mutate(
    taxon_name = gsub("_", " ", unname(newNAMS[taxon])),
    has_name = !is.na(taxon_name) & taxon_name != "",
    label_plain = if_else(has_name, taxon_name, taxon),
    label_md = if_else(has_name, paste0("<i>", taxon_name, "</i>"), taxon)
  )
cat("Taxa without a name in newNAMS:", sum(!taxon_lookup$has_name), "\n")
```

    Taxa without a name in newNAMS: 0 

``` r
taxon_long <- pmap_dfr(
  trajectory_info %>% select(trajectory, healthy, attractor),
  function(trajectory, healthy, attractor) {
    # Extract before tibble(): inside tibble() `healthy` would mean the new column.
    w_start <- as.numeric(W_start[, healthy])
    w_hat <- as.numeric(W_hat[, healthy, attractor])
    tibble(taxon = rownames(W_start), trajectory = trajectory,
           healthy = healthy, attractor = attractor,
           w_start = w_start, w_hat = w_hat)
  }
) %>%
  mutate(category = classify_taxon_change(w_start, w_hat, taxon_tol))

taxon_events <- taxon_long %>% filter(category != "Unchanged")

taxon_cohort <- taxon_events %>%
  count(taxon, category, name = "n_trajectories") %>%
  mutate(percent_trajectories = 100 * n_trajectories / n_traj) %>%
  left_join(taxon_lookup %>% select(taxon, label_plain), by = "taxon") %>%
  arrange(category, desc(n_trajectories))

taxon_by_attractor <- taxon_events %>%
  count(attractor, taxon, category, name = "count") %>%
  complete(attractor = used_attractors, taxon, category = taxon_change_levels,
           fill = list(count = 0L)) %>%
  left_join(attractor_n, by = "attractor") %>%
  mutate(proportion = count / n_trajectories) %>%
  left_join(taxon_lookup %>% select(taxon, label_plain, label_md), by = "taxon")

write_tsv_result(
  taxon_events %>% left_join(taxon_lookup %>% select(taxon, label_plain), by = "taxon"),
  "taxon_changes_per_trajectory.tsv"
)
write_tsv_result(taxon_cohort, "taxon_changes_cohort.tsv")
write_tsv_result(taxon_by_attractor %>% filter(count > 0) %>% select(-label_md),
                 "taxon_changes_by_attractor.tsv")

taxon_events %>% count(category) %>% knitr::kable()
```

| category  |   n |
|:----------|----:|
| Decreased | 607 |
| Extra     | 196 |
| Increased | 953 |
| Removed   | 716 |

### Attractor-specific bacterial changes

``` r
bacterial_base <- taxon_by_attractor %>%
  filter(attractor %in% main_attractors, category %in% bacterial_categories)

bacterial_taxa <- bacterial_base %>%
  group_by(taxon) %>%
  summarise(max_proportion = max(proportion), .groups = "drop") %>%
  filter(max_proportion >= min_attractor_prop) %>%
  pull(taxon)
cat("Taxa in the bacterial-changes plot:", length(bacterial_taxa), "\n")
```

    Taxa in the bacterial-changes plot: 49 

``` r
write_tsv_result(
  bacterial_base %>%
    filter(taxon %in% bacterial_taxa, proportion >= min_attractor_prop) %>%
    select(taxon, label_plain, attractor, category, count, n_trajectories, proportion) %>%
    arrange(taxon, desc(proportion)),
  "bacterial_changes_selected_taxa.tsv"
)

bacterial_matrix <- bacterial_base %>%
  filter(taxon %in% bacterial_taxa) %>%
  transmute(taxon, feature = paste(attractor, category, sep = "__"), proportion) %>%
  pivot_wider(names_from = feature, values_from = proportion, values_fill = 0) %>%
  column_to_rownames("taxon") %>%
  as.matrix()
bacterial_order <- ward_order(bacterial_matrix)

bacterial_data <- bacterial_base %>%
  filter(taxon %in% bacterial_taxa) %>%
  mutate(
    attractor = factor(attractor, levels = main_attractors),
    category = factor(category, levels = bacterial_categories),
    taxon = factor(taxon, levels = rev(bacterial_order))
  )

# Row labels: italic taxon name, upright taxon ID in parentheses.
id_tag <- paste0("(", taxon_lookup$taxon, ")")
plain_name <- trimws(if_else(
  endsWith(taxon_lookup$label_plain, id_tag),   # do not print the ID twice
  substr(taxon_lookup$label_plain, 1, nchar(taxon_lookup$label_plain) - nchar(id_tag)),
  taxon_lookup$label_plain
))
taxon_axis_labels <- setNames(
  if_else(taxon_lookup$has_name,
          paste0("<i>", plain_name, "</i> ", id_tag), taxon_lookup$taxon),
  taxon_lookup$taxon
)

proportion_fill <- scale_fill_gradientn(
  colours = c("white", "#D9EEF7", "#79BDD8", "#0072A8"),
  limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1),
  labels = c("0", "25", "50", "75", "100"), name = "% trajectories"
)

# Shared look of both taxonomic plots.
tile_theme <- theme_bw() +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1),
        axis.text.y = element_markdown(size = 7),
        legend.title = element_text(size = 9))

bacterial_plot <- ggplot(bacterial_data, aes(x = attractor, y = taxon, fill = proportion)) +
  geom_tile(colour = "white", linewidth = 0.25) +
  geom_text(aes(label = ifelse(count > 0, count, "")), size = 2.8) +
  facet_wrap(~ category, nrow = 1) +
  scale_x_discrete(labels = attractor_labels) +
  scale_y_discrete(labels = taxon_axis_labels) +
  proportion_fill +
  labs(x = "Reconstruction attractor", y = NULL) +
  tile_theme +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 11),
        axis.text.x = element_text(size = 7, angle = 45, hjust = 1, lineheight = 0.85))

# Drawn at the journal full-page width (figure_width_in), so fonts keep their size on the page.
# The height follows the number of rows.
save_figure(bacterial_plot, "Figure_attractor_specific_bacterial_changes",
            width = params$figure_width_in,
            height = max(4, 1.15 + 0.135 * length(bacterial_taxa)))
```

<img src="figures/Figure_attractor_specific_bacterial_changes.png"
style="width:100.0%"
alt="Attractor-specific bacterial compositional changes across reconstruction trajectories toward the four main attractors." />

### Recruitment of extra taxa

``` r
extra_total <- taxon_cohort %>%
  filter(category == "Extra") %>%
  select(taxon, total = n_trajectories)
extras_taxa <- extra_total$taxon
cat("Taxa introduced as an extra in at least one trajectory:", length(extras_taxa), "\n")
```

    Taxa introduced as an extra in at least one trajectory: 31 

``` r
extras_base <- taxon_by_attractor %>%
  filter(category == "Extra", taxon %in% extras_taxa)

write_tsv_result(
  extras_base %>% select(-label_md) %>% left_join(extra_total, by = "taxon"),
  "extras_by_attractor.tsv"
)

extras_matrix <- extras_base %>%
  select(taxon, attractor, proportion) %>%
  pivot_wider(names_from = attractor, values_from = proportion, values_fill = 0) %>%
  column_to_rownames("taxon") %>%
  as.matrix()
extras_order <- ward_order(extras_matrix)

extras_heat <- extras_base %>%
  mutate(attractor = factor(attractor, levels = attractor_order),
         taxon = factor(taxon, levels = rev(extras_order))) %>%
  ggplot(aes(x = attractor, y = taxon, fill = proportion)) +
  geom_tile(colour = "white", linewidth = 0.25) +
  geom_text(aes(label = ifelse(count > 0, count, "")), size = 2.8) +
  scale_x_discrete(labels = attractor_labels) +
  scale_y_discrete(labels = taxon_axis_labels) +
  proportion_fill +
  labs(x = "Reconstruction attractor", y = NULL) +
  tile_theme +
  theme(axis.text.x = element_text(size = 6.5, angle = 45, hjust = 1, lineheight = 0.85),
        axis.title = element_text(size = 10),
        plot.margin = margin(5.5, 0, 5.5, 5.5))

extras_bar <- extra_total %>%
  mutate(taxon = factor(taxon, levels = rev(extras_order))) %>%
  ggplot(aes(x = total, y = taxon)) +
  geom_col(fill = "grey35", width = 0.8) +
  geom_text(aes(label = total), hjust = -0.2, size = 2.8) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = "Total Extra count", y = NULL) +
  theme_void() +
  theme(axis.title.x = element_text(size = 10, margin = margin(t = 0)),
        plot.margin = margin(0, 5.5, 0, 0))

extras_plot <- extras_heat + extras_bar +
  plot_layout(widths = c(length(attractor_order), 4.5), guides = "collect")

# The height follows the number of rows.
save_figure(extras_plot, "Figure_attractor_specific_extras",
            width = params$figure_width_in,
            height = max(4, 0.95 + 0.157 * length(extras_taxa)))
```

<img src="figures/Figure_attractor_specific_extras.png"
style="width:100.0%"
alt="Recruitment of extra bacterial taxa across reconstruction attractors." />

## Metabolic transitions along the optimal trajectories

``` r
D_hat_optimal <- matrix(
  NA_real_, nrow = nrow(D_start), ncol = n_traj,
  dimnames = list(metabolite = rownames(D_start), trajectory = pair_names)
)
for (i in seq_along(healthy_names)) {
  D_hat_optimal[, i] <- D_hat[, healthy_names[i], best_reference[i]]
}

transition_matrix <- matrix(
  mapply(classify_transition, D_start[, healthy_names], D_hat_optimal),
  nrow = nrow(D_start), ncol = n_traj,
  dimnames = list(rownames(D_start), pair_names)
)

transition_distribution <- as.data.frame(table(transition = c(transition_matrix))) %>%
  mutate(percent = 100 * Freq / sum(Freq))

transition_summary <- as.data.frame(transition_matrix) %>%
  rownames_to_column("metabolite") %>%
  pivot_longer(-metabolite, names_to = "trajectory", values_to = "transition") %>%
  count(metabolite, transition, name = "n") %>%
  complete(metabolite, transition = transition_levels, fill = list(n = 0))

metabolite_summary <- transition_summary %>%
  group_by(metabolite) %>%
  summarise(
    n_no_change = n[transition == "No change"],
    n_sign_reversal = n[transition == "NegPos"] + n[transition == "PosNeg"],
    n_zero_transition = n[transition == "Neg0"] + n[transition == "0Neg"] +
      n[transition == "0Pos"] + n[transition == "Pos0"],
    n_magnitude_change = n[transition == "NegmoreNeg"] + n[transition == "NeglessNeg"] +
      n[transition == "PosmorePos"] + n[transition == "PoslessPos"],
    n_changed = ncol(transition_matrix) - n_no_change,
    .groups = "drop"
  )

n_all_metabolites <- nrow(metabolite_summary)
n_changed <- sum(metabolite_summary$n_changed > 0)
n_magnitude <- sum(metabolite_summary$n_magnitude_change > 0)
n_zero <- sum(metabolite_summary$n_zero_transition > 0)
n_reversal <- sum(metabolite_summary$n_sign_reversal > 0)

# Share of change events (metabolite x trajectory) that preserve the sign.
change_events <- sum(metabolite_summary$n_changed)
share_magnitude_events <- sum(metabolite_summary$n_magnitude_change) / change_events

metabolite_overall_summary <- tibble(
  measure = c("All metabolites",
              "Changed in at least one trajectory",
              "Magnitude change in at least one trajectory",
              "Zero transition in at least one trajectory",
              "Sign reversal in at least one trajectory",
              "Unchanged in all trajectories",
              "Magnitude change in all trajectories",
              "Zero transition in all trajectories",
              "Sign reversal in all trajectories"),
  n = c(n_all_metabolites, n_changed, n_magnitude, n_zero, n_reversal,
        sum(metabolite_summary$n_no_change == n_traj),
        sum(metabolite_summary$n_magnitude_change == n_traj),
        sum(metabolite_summary$n_zero_transition == n_traj),
        sum(metabolite_summary$n_sign_reversal == n_traj))
) %>%
  mutate(percent_all = 100 * n / n_all_metabolites,
         percent_changed = if_else(measure == "All metabolites", NA_real_, 100 * n / n_changed))

write_tsv_result(
  as.data.frame(transition_matrix) %>% rownames_to_column("metabolite"),
  "metabolite_transition_matrix.tsv"
)
write_tsv_result(transition_distribution, "metabolite_transition_distribution.tsv")
write_tsv_result(metabolite_summary, "metabolite_summary.tsv")
write_tsv_result(metabolite_overall_summary, "metabolite_overall_summary.tsv")

knitr::kable(metabolite_overall_summary, digits = 1)
```

| measure | n | percent_all | percent_changed |
|:---|---:|---:|---:|
| All metabolites | 4195 | 100.0 | NA |
| Changed in at least one trajectory | 4128 | 98.4 | 100.0 |
| Magnitude change in at least one trajectory | 3965 | 94.5 | 96.1 |
| Zero transition in at least one trajectory | 1522 | 36.3 | 36.9 |
| Sign reversal in at least one trajectory | 522 | 12.4 | 12.6 |
| Unchanged in all trajectories | 67 | 1.6 | 1.6 |
| Magnitude change in all trajectories | 2134 | 50.9 | 51.7 |
| Zero transition in all trajectories | 0 | 0.0 | 0.0 |
| Sign reversal in all trajectories | 0 | 0.0 | 0.0 |

### Attractor-specific metabolic transitions

The pipeline below is kept identical to
`src/CohortMetabolicShiftAnalysis.R`, because the row order of
`magnitude_attractor_specific` determines the seeded random draw of the
representative subset.

``` r
metabolite_trajectory_long <- as.data.frame(transition_matrix) %>%
  rownames_to_column("metabolite") %>%
  pivot_longer(-metabolite, names_to = "trajectory", values_to = "transition") %>%
  left_join(trajectory_info %>% select(trajectory, healthy, attractor),
            by = "trajectory")

metabolite_attractor_long <- metabolite_trajectory_long %>%
  count(attractor, metabolite, transition, name = "count") %>%
  complete(attractor, metabolite, transition = transition_levels,
           fill = list(count = 0)) %>%
  left_join(attractor_n, by = "attractor") %>%
  mutate(proportion = count / n_trajectories)

attractor_consistency <- metabolite_attractor_long %>%
  filter(count > 0) %>%
  group_by(attractor, metabolite) %>%
  summarise(
    n_transition_types = n(),
    max_proportion = max(proportion),
    dominant_transition = transition[which.max(proportion)],
    .groups = "drop"
  )

consistent_by_attractor <- attractor_consistency %>%
  filter(attractor %in% main_attractors, max_proportion == 1) %>%
  select(metabolite, attractor, transition = dominant_transition) %>%
  pivot_wider(names_from = attractor, values_from = transition)

# Fully consistent in all four main attractors, with opposite magnitude
# directions within the same sign.
magnitude_attractor_specific <- consistent_by_attractor %>%
  filter(if_all(all_of(main_attractors), ~ !is.na(.x))) %>%
  rowwise() %>%
  mutate(
    has_pos_increase = any(c_across(all_of(main_attractors)) == "PosmorePos"),
    has_pos_decrease = any(c_across(all_of(main_attractors)) == "PoslessPos"),
    has_neg_increase = any(c_across(all_of(main_attractors)) == "NegmoreNeg"),
    has_neg_decrease = any(c_across(all_of(main_attractors)) == "NeglessNeg"),
    attractor_specific_magnitude =
      (has_pos_increase & has_pos_decrease) | (has_neg_increase & has_neg_decrease)
  ) %>%
  ungroup() %>%
  filter(attractor_specific_magnitude)

# Transitions from zero that are (almost) confined to one or two main attractors.
zero_attractor_specific <- metabolite_attractor_long %>%
  filter(attractor %in% main_attractors, transition %in% c("0Neg", "0Pos")) %>%
  select(metabolite, transition, attractor, count, proportion) %>%
  pivot_wider(names_from = attractor, values_from = c(count, proportion),
              values_fill = 0) %>%
  rowwise() %>%
  mutate(
    n_attractors_above_0.8 = sum(
      c_across(all_of(paste0("proportion_", main_attractors))) > 0.8
    ),
    max_count_other = suppressWarnings(max(
      c_across(all_of(paste0("count_", main_attractors)))[
        c_across(all_of(paste0("proportion_", main_attractors))) < 1
      ],
      na.rm = TRUE
    ))
  ) %>%
  ungroup() %>%
  filter(n_attractors_above_0.8 >= 1, n_attractors_above_0.8 <= 2,
         max_count_other <= 1)

zero_specific_attractors <- zero_attractor_specific %>%
  pivot_longer(starts_with("proportion_"), names_to = "attractor",
               names_prefix = "proportion_", values_to = "p") %>%
  filter(p > 0.8) %>%
  distinct(attractor) %>%
  pull(attractor)

write_tsv_result(metabolite_attractor_long %>% filter(count > 0),
                 "metabolite_transitions_by_attractor.tsv")
write_tsv_result(magnitude_attractor_specific, "metabolite_magnitude_attractor_specific.tsv")
write_tsv_result(zero_attractor_specific, "metabolite_zero_attractor_specific.tsv")

cat("Fully consistent in all four main attractors:",
    sum(stats::complete.cases(consistent_by_attractor[, main_attractors])), "\n",
    "Attractor-specific magnitude changes:", nrow(magnitude_attractor_specific), "\n",
    "Attractor-specific transitions from zero:", nrow(zero_attractor_specific),
    "in", paste(zero_specific_attractors, collapse = ", "), "\n")
```

    Fully consistent in all four main attractors: 189 
     Attractor-specific magnitude changes: 116 
     Attractor-specific transitions from zero: 1 in pat10 

### Metabolic heatmap: metabolite selection for display

``` r
sign_reversal_to_show <- metabolite_summary %>%
  filter(n_sign_reversal >= min_recurrent_traj) %>% pull(metabolite)
zero_transition_to_show <- metabolite_summary %>%
  filter(n_zero_transition >= min_recurrent_traj) %>% pull(metabolite)
zero_attractor_specific_to_show <- unique(zero_attractor_specific$metabolite)

# "Representative subset": seeded random draw, as in the source script.
set.seed(magnitude_seed)
magnitude_to_show <- sample(
  magnitude_attractor_specific$metabolite,
  size = min(n_magnitude_subset, nrow(magnitude_attractor_specific))
)

triplet_present <- intersect(triplet_hea27_pat6_metabolites, rownames(transition_matrix))
if (length(triplet_present) < length(triplet_hea27_pat6_metabolites)) {
  warning("Triplet metabolites missing from D_start: ",
          paste(setdiff(triplet_hea27_pat6_metabolites, triplet_present), collapse = ", "))
}

candidate_metabolites <- unique(c(
  sign_reversal_to_show, zero_transition_to_show, zero_attractor_specific_to_show,
  magnitude_to_show, triplet_present
))

metabolite_label <- function(id) {
  nm <- unname(metabolite_name_map[id])
  ifelse(is.na(nm) | nm == "", id, paste0(nm, " (", id, ")"))
}

heatmap_selection <- tibble(metabolite = candidate_metabolites) %>%
  mutate(
    recurrent_sign_reversal = metabolite %in% sign_reversal_to_show,
    recurrent_zero_transition = metabolite %in% zero_transition_to_show,
    attractor_specific_from_zero = metabolite %in% zero_attractor_specific_to_show,
    magnitude_subset = metabolite %in% magnitude_to_show,
    hea27_pat6_triplet = metabolite %in% triplet_present,
    label = metabolite_label(metabolite),
    label_length = nchar(label),
    displayed = label_length <= max_label_length
  ) %>%
  left_join(metabolite_summary, by = "metabolite")

metabolites_to_show <- heatmap_selection$metabolite[heatmap_selection$displayed]
write_tsv_result(heatmap_selection, "metabolic_heatmap_metabolite_selection.tsv")

heatmap_selection %>%
  summarise(across(c(recurrent_sign_reversal, recurrent_zero_transition,
                     attractor_specific_from_zero, magnitude_subset,
                     hea27_pat6_triplet, displayed), sum),
            candidates = n()) %>%
  knitr::kable()
```

| recurrent_sign_reversal | recurrent_zero_transition | attractor_specific_from_zero | magnitude_subset | hea27_pat6_triplet | displayed | candidates |
|---:|---:|---:|---:|---:|---:|---:|
| 9 | 38 | 1 | 15 | 13 | 70 | 76 |

### Metabolic transition heatmap

``` r
transition_matrix_plot <- transition_matrix[metabolites_to_show, , drop = FALSE]

trajectory_plot_info <- trajectory_info %>%
  mutate(attractor = factor(attractor, levels = attractor_order)) %>%
  arrange(attractor, healthy)

# One row order from all 32 trajectories (all panels of the figure).
cluster_input <- transition_matrix_plot[, trajectory_plot_info$trajectory, drop = FALSE]
row_clustering <- hclust(hamming_dist(cluster_input), method = "average")
metabolite_order <- rownames(cluster_input)[row_clustering$order]
metabolite_labels <- setNames(metabolite_label(metabolite_order), metabolite_order)

ht_list <- NULL
for (pat in attractor_order) {
  trajs <- trajectory_plot_info %>%
    filter(attractor == pat) %>%
    pull(trajectory)
  mat_pat <- transition_matrix_plot[metabolite_order, trajs, drop = FALSE]
  n_pat <- length(trajs)

  ht <- Heatmap(
    mat_pat,
    name = paste0("Transition_", pat),
    col = transition_colors,
    column_title = paste0(pat, " (n = ", n_pat, ")"),
    column_title_rot = ifelse(n_pat <= 3, 45, 0),
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    show_row_names = pat == attractor_order[1],
    row_names_side = "left",
    row_labels = metabolite_labels[rownames(mat_pat)],
    row_names_gp = gpar(fontsize = 7),
    show_column_names = TRUE,
    column_names_gp = gpar(fontsize = 7),
    column_names_rot = 45,
    rect_gp = gpar(col = "white", lwd = 0.4),
    border = TRUE,
    show_heatmap_legend = FALSE
  )
  ht_list <- if (is.null(ht_list)) ht else ht_list + ht
}

transition_legend <- Legend(
  title = "Transition",
  labels = transition_legend_order,
  legend_gp = gpar(fill = transition_colors[transition_legend_order])
)

heatmap_height <- max(8, 0.11 * length(metabolite_order) + 2)
draw_heatmap <- function() {
  draw(ht_list, heatmap_legend_side = "right",
       heatmap_legend_list = list(transition_legend),
       padding = unit(c(2, 10, 2, 10), "mm"))
}

png(file.path(figure_dir, "Figure_metabolic_transition_heatmap.png"),
    width = 11, height = heatmap_height, units = "in", res = png_dpi, bg = "white")
draw_heatmap()
invisible(dev.off())

pdf(file.path(figure_dir, "Figure_metabolic_transition_heatmap.pdf"),
    width = 11, height = heatmap_height, bg = "white")
draw_heatmap()
invisible(dev.off())

cat("Metabolites in the metabolic heatmap:", length(metabolite_order), "\n")
```

    Metabolites in the metabolic heatmap: 70 

<img src="figures/Figure_metabolic_transition_heatmap.png"
style="width:100.0%"
alt="Metabolite-level transition patterns across optimal reconstruction trajectories, grouped by reconstruction attractor. Panels share one metabolite order obtained using Hamming distance and average linkage." />

# Values for the chapter text

All values below are computed from the data in this document; nothing is
compared with an earlier version of the text.

## Summary values

``` r
find_taxon <- function(pattern) {
  taxon_lookup$taxon[grepl(pattern, taxon_lookup$label_plain, ignore.case = TRUE)]
}

pct <- function(x) sprintf("%.1f%%", x)

# "pat6 14/32 (43.8%), pat15 6/32 (18.8%), ..." for a table with the columns used below.
list_references <- function(df, count_col, pct_col) {
  paste0(df$reference, " ", df[[count_col]], "/", n_traj, " (", pct(df[[pct_col]]), ")",
         collapse = ", ")
}

most_distant_refs <- attractor_usage %>%
  filter(n_most_distant > 0) %>%
  arrange(desc(n_most_distant), reference)

# Most frequently recruited extras (ties at the cut-off are kept).
extras_n_attractors <- extras_base %>%
  group_by(taxon) %>%
  summarise(n_attractors = sum(count > 0), .groups = "drop")

top_extras <- extra_total %>%
  slice_max(total, n = 4, with_ties = TRUE) %>%
  left_join(extras_n_attractors, by = "taxon") %>%
  left_join(taxon_lookup %>% select(taxon, label_plain), by = "taxon") %>%
  mutate(label_plain = sub("\\s*\\([^()]*\\)$", "", label_plain)) %>%   # drop a trailing ID
  arrange(desc(total))
top_extras_text <- paste0(top_extras$label_plain, " (", top_extras$total, "/", n_traj,
                          " trajectories; ", top_extras$n_attractors, " of ", length(used_attractors),
                          " attractors)", collapse = "; ")

zero_specific_labels <- zero_attractor_specific %>%
  mutate(label = metabolite_label(metabolite)) %>%
  transmute(text = paste0(label, ", ", transition)) %>%
  pull(text)
```

**Reconstruction attractors.** 9 of 22 CRC profiles were selected as
optimal references. Usage by the four most frequently selected
references: pat1 8/32 (25.0%), pat8 6/32 (18.8%), pat9 5/32 (15.6%) and
pat10 5/32 (15.6%); together, the four main attractors account for 24/32
(75.0%) of the trajectories. 5 references occurred as the most distant
reference: pat6 14/32 (43.8%), pat15 6/32 (18.8%), pat19 6/32 (18.8%),
pat1 3/32 (9.4%), pat14 3/32 (9.4%). pat6 is the optimal reference for 3
trajectories.

**Taxonomic patterns.** The bacterial-changes plot shows 49 taxa and the
extras plot 31 taxa. The most frequently recruited extras were: Gemella
morbillorum M424 (18/32 trajectories; 8 of 9 attractors);
Peptostreptococcus stomatis DSM 17678 (14/32 trajectories; 7 of 9
attractors); Fusobacterium russii ATCC 25533 (13/32 trajectories; 7 of 9
attractors); Lactococcus lactis subsp. lactis bv. diacetylactis LD61
(13/32 trajectories; 7 of 9 attractors). Counts for the taxa discussed
in the chapter are listed in the table below and in
`highlighted_taxa_by_attractor.tsv`.

**Metabolic transitions.** 4195 metabolites are represented; 4128/4195
(98.4%) changed in at least one optimal trajectory. Among the changed
metabolites, 3965/4128 (96.1%) showed a magnitude change, 1522/4128
(36.9%) a transition to or from zero and 522/4128 (12.6%) at least one
sign reversal. 88.9% of all change events preserved the sign.
Attractor-specific transitions from zero: 1 (attractor(s): pat10;
metabolite(s): (+)-cis-Isopulegone (C11951), 0Neg). The metabolic
heatmap shows 70 of 76 selected metabolites; the others were omitted
because their display label is longer than 65 characters.

``` r
key_numbers <- tribble(
  ~section, ~measure, ~value,
  "Attractors", "CRC profiles selected as optimal reference", frac(n_selected, n_ref),
  "Attractors", "pat1 optimal", frac(n_of("pat1"), n_traj),
  "Attractors", "pat8 optimal", frac(n_of("pat8"), n_traj),
  "Attractors", "pat9 optimal", frac(n_of("pat9"), n_traj),
  "Attractors", "pat10 optimal", frac(n_of("pat10"), n_traj),
  "Attractors", "Trajectories toward the four main attractors", frac(n_main_traj, n_traj),
  "Attractors", "References occurring as most distant", as.character(n_most_distant_refs),
  "Attractors", "Most distant references", list_references(most_distant_refs, "n_most_distant", "percent_most_distant"),
  "Taxa", "Taxa in the bacterial-changes plot", as.character(length(bacterial_taxa)),
  "Taxa", "Taxa in the extras plot", as.character(length(extras_taxa)),
  "Taxa", "Most frequently recruited extras", top_extras_text,
  "Metabolic", "Metabolites in metabolic-potential profiles", as.character(n_all_metabolites),
  "Metabolic", "Changed in at least one trajectory", frac(n_changed, n_all_metabolites),
  "Metabolic", "Magnitude change in at least one trajectory (of changed)", frac(n_magnitude, n_changed),
  "Metabolic", "Zero transition in at least one trajectory (of changed)", frac(n_zero, n_changed),
  "Metabolic", "Sign reversal in at least one trajectory (of changed)", frac(n_reversal, n_changed),
  "Metabolic", "Change events preserving the sign", pct(100 * share_magnitude_events),
  "Metabolic", "Attractor-specific magnitude-change metabolites", as.character(nrow(magnitude_attractor_specific)),
  "Metabolic", "Attractor-specific transitions from zero", as.character(nrow(zero_attractor_specific)),
  "Metabolic", "Attractors with specific transitions from zero", paste(zero_specific_attractors, collapse = ", "),
  "Heatmap", "Selected candidate metabolites", as.character(nrow(heatmap_selection)),
  "Heatmap", "Metabolites shown", as.character(length(metabolite_order))
)

write_tsv_result(key_numbers, "key_numbers.tsv")
knitr::kable(key_numbers)
```

| section | measure | value |
|:---|:---|:---|
| Attractors | CRC profiles selected as optimal reference | 9/22 (40.9%) |
| Attractors | pat1 optimal | 8/32 (25.0%) |
| Attractors | pat8 optimal | 6/32 (18.8%) |
| Attractors | pat9 optimal | 5/32 (15.6%) |
| Attractors | pat10 optimal | 5/32 (15.6%) |
| Attractors | Trajectories toward the four main attractors | 24/32 (75.0%) |
| Attractors | References occurring as most distant | 5 |
| Attractors | Most distant references | pat6 14/32 (43.8%), pat15 6/32 (18.8%), pat19 6/32 (18.8%), pat1 3/32 (9.4%), pat14 3/32 (9.4%) |
| Taxa | Taxa in the bacterial-changes plot | 49 |
| Taxa | Taxa in the extras plot | 31 |
| Taxa | Most frequently recruited extras | Gemella morbillorum M424 (18/32 trajectories; 8 of 9 attractors); Peptostreptococcus stomatis DSM 17678 (14/32 trajectories; 7 of 9 attractors); Fusobacterium russii ATCC 25533 (13/32 trajectories; 7 of 9 attractors); Lactococcus lactis subsp. lactis bv. diacetylactis LD61 (13/32 trajectories; 7 of 9 attractors) |
| Metabolic | Metabolites in metabolic-potential profiles | 4195 |
| Metabolic | Changed in at least one trajectory | 4128/4195 (98.4%) |
| Metabolic | Magnitude change in at least one trajectory (of changed) | 3965/4128 (96.1%) |
| Metabolic | Zero transition in at least one trajectory (of changed) | 1522/4128 (36.9%) |
| Metabolic | Sign reversal in at least one trajectory (of changed) | 522/4128 (12.6%) |
| Metabolic | Change events preserving the sign | 88.9% |
| Metabolic | Attractor-specific magnitude-change metabolites | 116 |
| Metabolic | Attractor-specific transitions from zero | 1 |
| Metabolic | Attractors with specific transitions from zero | pat10 |
| Heatmap | Selected candidate metabolites | 76 |
| Heatmap | Metabolites shown | 70 |

## Taxa discussed in the chapter

“Consistently” and “recurrently” are evaluated as ≥ 80% of the
trajectories toward each named attractor. The first table lists, for
each taxon discussed in the text, the number of trajectories with each
change toward the main attractors; the second gives the change type
reaching this threshold for every taxon in the bacterial-changes plot.

``` r
highlighted_patterns <- c(
  "Phocaeicola vulgatus.*8482", "torques.*27756", "Bacteroides uniformis.*8492",
  "Alistipes shahii.*8301", "xylanisolvens.*CC.*1b"
)

highlighted_taxa <- map_dfr(highlighted_patterns, function(pattern) {
  id <- find_taxon(pattern)
  if (length(id) != 1) {
    warning(length(id), " taxa match '", pattern, "'; skipped")
    return(NULL)
  }
  taxon_by_attractor %>%
    filter(taxon == id, attractor %in% main_attractors, category %in% bacterial_categories) %>%
    mutate(cell = paste0(count, "/", n_trajectories))
})

highlighted_wide <- highlighted_taxa %>%
  mutate(taxon_name = label_plain,
         attractor = factor(attractor, levels = main_attractors),
         category = factor(category, levels = bacterial_categories)) %>%
  arrange(taxon_name, category, attractor) %>%
  select(taxon_name, category, attractor, cell) %>%
  pivot_wider(names_from = attractor, values_from = cell)

write_tsv_result(
  highlighted_taxa %>% select(taxon, label_plain, attractor, category, count, n_trajectories, proportion),
  "highlighted_taxa_by_attractor.tsv"
)
knitr::kable(highlighted_wide)
```

| taxon_name                          | category  | pat1 | pat8 | pat9 | pat10 |
|:------------------------------------|:----------|:-----|:-----|:-----|:------|
| Alistipes shahii WAL 8301           | Increased | 4/8  | 2/6  | 5/5  | 0/5   |
| Alistipes shahii WAL 8301           | Removed   | 0/8  | 0/6  | 0/5  | 5/5   |
| Alistipes shahii WAL 8301           | Decreased | 4/8  | 2/6  | 0/5  | 0/5   |
| Bacteroides uniformis ATCC 8492     | Increased | 8/8  | 6/6  | 5/5  | 0/5   |
| Bacteroides uniformis ATCC 8492     | Removed   | 0/8  | 0/6  | 0/5  | 0/5   |
| Bacteroides uniformis ATCC 8492     | Decreased | 0/8  | 0/6  | 0/5  | 5/5   |
| Bacteroides xylanisolvens SD CC 1b  | Increased | 5/8  | 3/6  | 2/5  | 0/5   |
| Bacteroides xylanisolvens SD CC 1b  | Removed   | 0/8  | 0/6  | 0/5  | 5/5   |
| Bacteroides xylanisolvens SD CC 1b  | Decreased | 1/8  | 1/6  | 0/5  | 0/5   |
| Phocaeicola vulgatus ATCC 8482      | Increased | 7/8  | 6/6  | 5/5  | 5/5   |
| Phocaeicola vulgatus ATCC 8482      | Removed   | 0/8  | 0/6  | 0/5  | 0/5   |
| Phocaeicola vulgatus ATCC 8482      | Decreased | 1/8  | 0/6  | 0/5  | 0/5   |
| \[Ruminococcus\] torques ATCC 27756 | Increased | 7/8  | 6/6  | 5/5  | 3/5   |
| \[Ruminococcus\] torques ATCC 27756 | Removed   | 0/8  | 0/6  | 0/5  | 0/5   |
| \[Ruminococcus\] torques ATCC 27756 | Decreased | 1/8  | 0/6  | 0/5  | 2/5   |

The same counts pooled over groups of main attractors, as quoted in the
text: the three attractors other than `distinct_attractor`,
`distinct_attractor` alone, and all four main attractors.

``` r
distinct_attractor <- "pat10"   # the main attractor whose taxon responses are contrasted with the others
other_attractors <- setdiff(main_attractors, distinct_attractor)
pool_labels <- c(paste(other_attractors, collapse = " + "), distinct_attractor, "all four")

pool <- function(df, label) {
  df %>%
    group_by(taxon, label_plain, category) %>%
    summarise(count = sum(count), n_trajectories = sum(n_trajectories), .groups = "drop") %>%
    mutate(group = label)
}
highlighted_pooled <- bind_rows(
  pool(highlighted_taxa %>% filter(attractor %in% other_attractors), pool_labels[1]),
  pool(highlighted_taxa %>% filter(attractor == distinct_attractor), pool_labels[2]),
  pool(highlighted_taxa, pool_labels[3])
) %>%
  mutate(proportion = count / n_trajectories,
         group = factor(group, levels = pool_labels),
         category = factor(category, levels = bacterial_categories))

write_tsv_result(highlighted_pooled, "highlighted_taxa_pooled.tsv")

highlighted_pooled %>%
  mutate(cell = paste0(count, "/", n_trajectories)) %>%
  arrange(label_plain, category, group) %>%
  select(label_plain, category, group, cell) %>%
  pivot_wider(names_from = group, values_from = cell) %>%
  knitr::kable()
```

| label_plain | category | pat1 + pat8 + pat9 | pat10 | all four |
|:---|:---|:---|:---|:---|
| Alistipes shahii WAL 8301 | Increased | 11/19 | 0/5 | 11/24 |
| Alistipes shahii WAL 8301 | Removed | 0/19 | 5/5 | 5/24 |
| Alistipes shahii WAL 8301 | Decreased | 6/19 | 0/5 | 6/24 |
| Bacteroides uniformis ATCC 8492 | Increased | 19/19 | 0/5 | 19/24 |
| Bacteroides uniformis ATCC 8492 | Removed | 0/19 | 0/5 | 0/24 |
| Bacteroides uniformis ATCC 8492 | Decreased | 0/19 | 5/5 | 5/24 |
| Bacteroides xylanisolvens SD CC 1b | Increased | 10/19 | 0/5 | 10/24 |
| Bacteroides xylanisolvens SD CC 1b | Removed | 0/19 | 5/5 | 5/24 |
| Bacteroides xylanisolvens SD CC 1b | Decreased | 2/19 | 0/5 | 2/24 |
| Phocaeicola vulgatus ATCC 8482 | Increased | 18/19 | 5/5 | 23/24 |
| Phocaeicola vulgatus ATCC 8482 | Removed | 0/19 | 0/5 | 0/24 |
| Phocaeicola vulgatus ATCC 8482 | Decreased | 1/19 | 0/5 | 1/24 |
| \[Ruminococcus\] torques ATCC 27756 | Increased | 18/19 | 3/5 | 21/24 |
| \[Ruminococcus\] torques ATCC 27756 | Removed | 0/19 | 0/5 | 0/24 |
| \[Ruminococcus\] torques ATCC 27756 | Decreased | 1/19 | 2/5 | 3/24 |

``` r
# Change type reaching min_attractor_prop in each main attractor (or "none").
taxon_dominant <- bacterial_base %>%
  filter(taxon %in% bacterial_taxa) %>%
  group_by(taxon, attractor) %>%
  slice_max(proportion, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(dominant_change = if_else(proportion >= min_attractor_prop, as.character(category), "none"),
         cell = if_else(dominant_change == "none", "none",
                        paste0(dominant_change, " (", count, "/", n_trajectories, ")")),
         attractor = factor(attractor, levels = main_attractors)) %>%
  select(taxon, label_plain, attractor, dominant_change, count, n_trajectories, proportion, cell)

write_tsv_result(taxon_dominant %>% select(-cell), "taxon_dominant_by_attractor.tsv")

# Rows in the order of the bacterial-changes plot (top to bottom), columns in attractor order.
taxon_dominant %>%
  mutate(taxon = factor(taxon, levels = bacterial_order)) %>%
  arrange(taxon, attractor) %>%
  select(label_plain, attractor, cell) %>%
  pivot_wider(names_from = attractor, values_from = cell) %>%
  knitr::kable()
```

| label_plain | pat1 | pat8 | pat9 | pat10 |
|:---|:---|:---|:---|:---|
| \[Clostridium\] leptum DSM 753 | none | none | Increased (5/5) | none |
| Alistipes shahii WAL 8301 | none | none | Increased (5/5) | Removed (5/5) |
| Bacteroides xylanisolvens SD CC 1b | none | none | none | Removed (5/5) |
| Alistipes onderdonkii WAL 8169 | none | Increased (5/6) | none | none |
| Lachnospiraceae bacterium 7 1 58FAA | none | Increased (5/6) | Increased (5/5) | none |
| Parabacteroides distasonis ATCC 8503 | none | none | none | Removed (4/5) |
| Bacteroides fragilis 3 1 12 | none | Increased (5/6) | none | none |
| \[Eubacterium\] siraeum DSM 15702 | none | Increased (6/6) | none | Removed (5/5) |
| Escherichia coli K-12 MG1655 | none | Increased (5/6) | none | none |
| Bacteroides uniformis ATCC 8492 | Increased (8/8) | Increased (6/6) | Increased (5/5) | Decreased (5/5) |
| \[Ruminococcus\] torques ATCC 27756 | Increased (7/8) | Increased (6/6) | Increased (5/5) | none |
| Phocaeicola vulgatus ATCC 8482 | Increased (7/8) | Increased (6/6) | Increased (5/5) | Increased (5/5) |
| Barnesiella intestinihominis YIT 11860 | none | none | Increased (5/5) | none |
| Bacteroides caccae ATCC 43185 | none | none | Increased (5/5) | none |
| Ruminococcus bromii L2-63 | none | none | Increased (5/5) | Increased (4/5) |
| Bacteroides thetaiotaomicron VPI-5482 | none | none | Increased (4/5) | none |
| \[Ruminococcus\] lactaris ATCC 29176 | none | Increased (6/6) | Increased (5/5) | none |
| Odoribacter splanchnicus | none | none | Increased (4/5) | Decreased (4/5) |
| Phocaeicola dorei DSM 17855 | none | none | Increased (4/5) | none |
| Bacteroides cellulosilyticus DSM 14838 | none | none | Increased (4/5) | none |
| Anaerostipes hadrus | none | Increased (5/6) | none | none |
| Alistipes putredinis DSM 17216 | Removed (7/8) | none | Removed (4/5) | none |
| Lachnospiraceae bacterium 5 1 63FAA | none | none | Removed (5/5) | none |
| Alistipes senegalensis JC50 | none | none | none | Removed (4/5) |
| Roseburia hominis A2-183 | none | none | Removed (4/5) | none |
| Streptococcus parasanguinis ATCC 903 | none | none | none | Increased (4/5) |
| Holdemania filiformis | none | none | Removed (4/5) | none |
| Lachnospiraceae bacterium 3 1 46FAA | none | none | Removed (4/5) | none |
| Coprobacter fastidiosus NSB1 | none | none | Increased (4/5) | none |
| Bacteroides eggerthii DSM 20697 | Increased (8/8) | none | none | none |
| Blautia obeum A2-162 | none | Decreased (5/6) | Increased (5/5) | Decreased (4/5) |
| Faecalibacterium prausnitzii SL3/3 | none | Decreased (6/6) | none | none |
| Lachnospira eligens ATCC 27750 | none | none | Increased (4/5) | Decreased (4/5) |
| Pseudocoprococcus catus GD/7 | none | none | none | Decreased (4/5) |
| Eubacterium ventriosum ATCC 27560 | none | Decreased (5/6) | Decreased (4/5) | none |
| Alistipes communis | none | none | Decreased (5/5) | Decreased (4/5) |
| Eubacterium sp. L2-7 | none | none | Decreased (4/5) | none |
| Catenibacterium mitsuokai DSM 15897 | none | none | none | Decreased (4/5) |
| Phocaeicola massiliensis | Removed (7/8) | none | none | none |
| Parabacteroides merdae ATCC 43184 | Removed (7/8) | none | Decreased (4/5) | none |
| Roseburia intestinalis L1-82 | none | Decreased (5/6) | none | Increased (5/5) |
| Agathobacter rectalis M104/1 | none | none | none | Increased (5/5) |
| Coprococcus comes ATCC 27758 | none | Increased (5/6) | none | Increased (5/5) |
| Bacteroides ovatus ATCC 8483 | none | none | none | Increased (5/5) |
| Roseburia inulinivorans DSM 16841 | none | none | Decreased (4/5) | Increased (5/5) |
| Eubacterium ramulus ATCC 29099 | none | none | Decreased (4/5) | Increased (4/5) |
| Dorea formicigenerans ATCC 27755 | Increased (8/8) | none | Decreased (4/5) | Increased (4/5) |
| Collinsella aerofaciens ATCC 25986 | none | none | none | Increased (5/5) |
| Bifidobacterium longum subsp. infantis CCUG 52486 | none | Removed (5/6) | Decreased (4/5) | none |

## Plot legends

Legends for the manuscript, with the parameters of this workflow filled
in.

**Attractor-specific bacterial compositional changes across
reconstruction trajectories.** Taxa are shown for the four most
frequently selected reconstruction attractors (pat1, pat8, pat9 and
pat10), together accounting for 75% of the optimal reconstruction
trajectories. Changes are classified as increased, removed and
decreased. Cell colour represents the proportion of trajectories
assigned to the respective attractor in which the corresponding change
occurred, while numbers indicate the absolute number of trajectories.
Shown are taxa for which at least one type of change occurred in ≥ 80%
of the trajectories toward at least one of these attractors; rows are
ordered by hierarchical clustering (Euclidean distance, Ward’s method)
of the attractor × change-type profiles.

**Recruitment of extra bacterial taxa across reconstruction
attractors.** Cell colour indicates the proportion of trajectories
assigned to each attractor in which the corresponding taxon was
introduced as an extra (absent from the starting community and present
in the reconstructed community), while numbers within cells indicate the
absolute number of trajectories. The number of trajectories assigned to
each attractor (*n*) is shown below the attractor label. Bars on the
right show the total number of trajectories in which each taxon was
recruited as an extra across all attractors. Rows are ordered by
hierarchical clustering (Euclidean distance, Ward’s method) of the
attractor profiles.

**Metabolite-level transition patterns across optimal reconstruction
trajectories, grouped by reconstruction attractor.** Each cell
represents the transition of a metabolite-specific metabolic-potential
score from the starting to the reconstructed community. The number of
trajectories assigned to each attractor is shown in parentheses.
Metabolites were selected for visualization using five complementary
criteria: recurrent sign reversals in at least 20 of 32 optimal
trajectories, recurrent transitions to or from zero in at least 20
trajectories, a random subset (seed 123) of 15 metabolites showing
attractor-specific magnitude-change patterns, metabolites highlighted in
the individual hea27–pat6 triplet analysis, and metabolites showing
attractor-specific transitions from zero. Metabolites with display names
longer than 65 characters were excluded from the figure for readability.
Rows are ordered by hierarchical clustering (Hamming distance, average
linkage) of the transition categories across all 32 trajectories;
colours as defined in the figure key.

## Save session information

``` r
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
```

# Bibliography

Larsen, P. E., Collart, F. R., Field, D., et al. (2011). Predicted
relative metabolomic turnover (PRMT): determining metabolic turnover
from a coastal marine metagenomic dataset. *Microbial Informatics and
Experimentation*, 1(1):4.

Wirbel, J., Pyl, P. T., Kartal, E., et al. (2019). Meta-analysis of
fecal metagenomes reveals global microbial signatures that are specific
for colorectal cancer. *Nature Medicine*, 25(4):679–689.
