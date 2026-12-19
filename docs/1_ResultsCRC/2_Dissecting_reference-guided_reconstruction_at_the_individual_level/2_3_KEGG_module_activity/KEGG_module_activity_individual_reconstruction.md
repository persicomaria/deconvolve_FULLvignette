# Individual KEGG module activity and triplet analysis: hea27–pat6


- [Objective](#objective)
- [Scope](#scope)
- [Workflow overview](#workflow-overview)
- [Outputs](#outputs)
- [Setup](#setup)
- [Select the individual pair](#select-the-individual-pair)
- [Load study data](#load-study-data)
- [Prepare reusable KEGG module
  objects](#prepare-reusable-kegg-module-objects)
  - [Inspect module topology](#inspect-module-topology)
  - [Compound coverage of the KEGG
    modules](#compound-coverage-of-the-kegg-modules)
- [Healthy starting community: hea27](#healthy-starting-community-hea27)
  - [Extract present bacteria](#extract-present-bacteria)
  - [Build KO profile and evaluate module
    activity](#build-ko-profile-and-evaluate-module-activity)
- [CRC reference community: pat6](#crc-reference-community-pat6)
  - [Extract present bacteria](#extract-present-bacteria-1)
  - [Build KO profile and evaluate module
    activity](#build-ko-profile-and-evaluate-module-activity-1)
- [Reconstructed community: wHat for
  hea27–pat6](#reconstructed-community-what-for-hea27pat6)
  - [Extract present bacteria](#extract-present-bacteria-2)
  - [Build KO profile and evaluate module
    activity](#build-ko-profile-and-evaluate-module-activity-2)
- [Compare bacterial composition across the
  triplet](#compare-bacterial-composition-across-the-triplet)
- [Compare the three module activity
  profiles](#compare-the-three-module-activity-profiles)
  - [Overall activity counts](#overall-activity-counts)
  - [Example of the detailed module activity
    table](#example-of-the-detailed-module-activity-table)
- [Triplet trajectory analysis](#triplet-trajectory-analysis)
  - [Trajectory counts](#trajectory-counts)
  - [Extract biologically relevant trajectory
    groups](#extract-biologically-relevant-trajectory-groups)
  - [Summary table for the paper](#summary-table-for-the-paper)
  - [LaTeX table of the trajectory
    categories](#latex-table-of-the-trajectory-categories)
- [Visualisation](#visualisation)
  - [Module activity heatmap](#module-activity-heatmap)
  - [Alluvial plot](#alluvial-plot)
  - [Save the alluvial plot](#save-the-alluvial-plot)
  - [Visualisation of one selected KEGG
    module](#visualisation-of-one-selected-kegg-module)
  - [Reaction-level interpretation of the selected
    module](#reaction-level-interpretation-of-the-selected-module)
- [Interpretation](#interpretation)
- [Session information](#session-information)

# Objective

> Demonstrate the complete KEGG module activity workflow for one
> representative healthy–CRC pair. KEGG module activity is evaluated in
> the healthy starting community (`hea27`), the microbial community
> reconstructed by deconvolution for the pair `hea27–pat6`, and the CRC
> reference community (`pat6`). The three activity profiles are then
> compared using the single-triplet trajectory analysis.

# Scope

This document is an applied reproducibility example for one selected
pair. It assumes that the general KEGG module activity functions and the
triplet analysis functions are already available from the method
repository or R package.

The document does not perform cohort-level aggregation or statistical
testing across multiple triplets.

# Workflow overview

``` mermaid
flowchart TD

    %% -----------------------------
    %% Inputs and shared preparation
    %% -----------------------------
    K["KEGG module<br/>definitions"]
    KS["KO-by-species<br/>matrix"]

    H["Healthy profile<br/>hea27"]
    W["Reconstructed profile<br/>hea27 → pat6"]
    R["CRC reference profile<br/>pat6"]

    F1["build_module_<br/>cache"]
    MC["module_cache"]

    F2["classify_all_modules_<br/>topology"]
    MT["module_topology_df"]

    F3["build_individual_<br/>ko_profile"]
    F4["evaluate_all_modules_for_<br/>individual_basic"]

    %% -----------------------------
    %% Module-level outputs
    %% -----------------------------
    HA["start_module_df"]
    EA["rec_module_df"]
    RA["ref_module_df"]

    HR["Healthy<br/>module results"]
    ER["Reconstructed<br/>module results"]
    RR["Reference<br/>module results"]

    %% -----------------------------
    %% Triplet analysis
    %% -----------------------------
    F5["triplet_module_<br/>analysis"]
    T["triplet_df"]

    F6["summarise_<br/>triplet"]
    F7["plot_heatmap_<br/>triplet"]
    F8["plot_alluvial_<br/>triplets"]

    S["Trajectory<br/>summary"]
    SM["Smat2026"]
    CC["Compound coverage<br/>of the modules"]
    TX["LaTeX table of<br/>trajectory categories"]
    HM["Triplet activity<br/>heatmap"]
    AP["Alluvial<br/>plot"]

    %% -----------------------------
    %% Representative module
    %% -----------------------------
    SEL["Select representative<br/>module"]
    MID["Selected<br/>module ID"]

    F9["plot_module_<br/>overlay"]
    OV["Module topology <br/>overlays<br/>Start · Reconstructed <br/>· Reference"]

    F10["build_module_<br/>transition_table"]
    IT["Reaction-level<br/>interpretation table"]

    %% Shared preparation
    K --> F1 --> MC
    MC --> F2 --> MT

    KS --> F3
    H --> F3
    W --> F3
    R --> F3

    F3 --> F4
    MC --> F4
    MT --> F4

    %% Module evaluation outputs
    F4 --> HA
    F4 --> EA
    F4 --> RA

    F4 --> HR
    F4 --> ER
    F4 --> RR

    %% Triplet branch
    HA --> F5
    EA --> F5
    RA --> F5
    F5 --> T

    T --> F6 --> S
    T --> TX
    SM --> CC
    MC --> CC
    T --> F7 --> HM
    T --> F8 --> AP

    %% Representative-module branch
    T --> SEL --> MID

    MID --> F9
    MC --> F9
    HR --> F9
    ER --> F9
    RR --> F9
    F9 --> OV

    MID --> F10
    MC --> F10
    HR --> F10
    ER --> F10
    RR --> F10
    H --> F10
    W --> F10
    R --> F10
    F10 --> IT

    %% Styling
    classDef functionNode fill:#DBEAFE,stroke:#2563EB,stroke-width:2px,color:#111827
    classDef objectNode fill:#F3F4F6,stroke:#6B7280,stroke-width:2px,color:#111827
    classDef selectionNode fill:#FEF3C7,stroke:#D97706,stroke-width:2px,color:#111827

    class F1,F2,F3,F4,F5,F6,F7,F8,F9,F10 functionNode
    class K,KS,H,W,R,MC,MT,HA,EA,RA,HR,ER,RR,T,S,HM,AP,MID,OV,IT,SM,CC,TX objectNode
    class SEL selectionNode
```

Blue rectangles represent functions. Grey rounded nodes represent input,
intermediate, or output objects. \# Inputs

| Input | File / object | Description |
|----|----|----|
| Starting microbial profiles | `W_start` | Taxon × healthy sample composition matrix |
| CRC microbial profiles | `W_ref` | Taxon × reference sample composition matrix |
| KO annotation matrix | `kosbyspe` | Matrix of KEGG Orthology copy numbers, KOs × bacterial species |
| KEGG module definitions | `detailed_flat` | Parsed KEGG module definitions |
| Reconstructed microbial profiles | `W_hat` | Taxon × healthy × reference composition array |
| Metabolic profiles | `D_start`, `D_ref`, `D_hat` | Saved starting, reference, and reconstructed metabolic potentials |
| Reconstruction diagnostics | `pred_err_matrix`, `Ddist`, `Wdist` | Saved pairwise errors and distances |
| KEGG activity functions | R package or sourced functions | General module cache, topology, profile, and activity functions |
| Triplet functions | `src/FunctionsTripletAnalysis.R` | Single-triplet classification and visualisation functions |
| Taxonomy name mapping | `newNAMS` | Named vector mapping bacterial taxonomic IDs to scientific names |
| Metabolic-potential matrix | `data/Smat2026.rda`: `Smat2026` | Compounds × taxa; its row names are the compounds of the compound-level reconstruction |

# Outputs

| Output | Type | Description |
|----|----|----|
| `start_module_df` | data frame | KEGG module activity in healthy profile `hea27` |
| `rec_module_df` | data frame | KEGG module activity in reconstructed profile `wHat` |
| `ref_module_df` | data frame | KEGG module activity in CRC reference profile `pat6` |
| `triplet_df` | data frame | One row per module with Start–Reconstructed–Reference trajectory |
| `trajectory_summary` | data frame | Number of modules in each trajectory class |
| Triplet heatmap | PDF | Binary module activity across the three profiles |
| Alluvial plot | plot object | Frequencies of activity transitions across the triplet |
| `results/table_module_trajectories_<pair_id>.tex` | LaTeX | Table of the trajectory categories with example modules (booktabs, `fullwidth` environment of the eLife template) |
| `results/module_text_values.tsv` | TSV | Numbers quoted in the Results text: modules per trajectory category, active modules per profile, compound coverage of the KEGG modules |
| `results/module_compound_coverage.tsv` | TSV | Compounds of `Smat2026` and whether they occur in the reactions of the KEGG modules |

# Setup

The analytical chunks are evaluated during rendering. Paths are relative
to this document directory, four levels below the project root.

``` r
library(dplyr)
library(knitr)

project_root <- "../../../.."
data_dir <- file.path(project_root, "data")
figures_dir <- "figures"
results_dir <- "results"

dir.create(figures_dir, showWarnings = FALSE)
dir.create(results_dir, showWarnings = FALSE)

# Keep knitr-generated figures beside this document in figures/.
knitr::opts_chunk$set(fig.path = "figures/")

source(file.path(project_root, "src/kegg_module_structure.R"))
source(file.path(project_root, "src/kegg_module_engines.R"))
source(file.path(project_root, "src/kegg_module_activity.R"))
source(file.path(project_root, "src/kegg_module_visualization.R"))
source(file.path(project_root, "src/FunctionsTripletAnalysis.R"))

# Map taxonomic IDs to readable scientific names for reporting only.
# Taxonomic IDs remain unchanged in all KEGG computations.
map_tax_ids <- function(tax_ids, name_map) {
  tax_ids <- as.character(tax_ids)
  scientific_name <- unname(name_map[tax_ids])
  scientific_name[is.na(scientific_name) | scientific_name == ""] <-
    paste0("TaxID_", tax_ids[is.na(scientific_name) | scientific_name == ""])

  gsub("_", " ", scientific_name, fixed = TRUE)
}
```

# Select the individual pair

``` r
healthy_id <- 27
reference_id <- 6

healthy_name <- paste0("hea", healthy_id)
reference_name <- paste0("pat", reference_id)
pair_id <- paste(healthy_name, reference_name, sep = "_")

pair_id
```

    [1] "hea27_pat6"

# Load study data

All inputs are loaded from `data/` at the project root. The saved
pairwise objects are reused directly; reconstruction is not rerun.
Module activity is computed from taxa present in the composition
profiles and the KO annotation matrix, rather than from the
metabolic-potential vectors.

``` r
load(file.path(project_root, "data/pairwise_reconstruction_composition_profiles.rdata"))
load(file.path(project_root, "data/pairwise_reconstruction_metabolic_profiles.rdata"))
load(file.path(project_root, "data/pairwise_reconstruction_errors_and_distances.rdata"))
load(file.path(project_root, "data/kosbyspe_25816_331.rda"))
load(file.path(project_root, "data/keggModules_detailed_flat.rda"))
load(file.path(project_root, "data/newNAMS.rda"))
load(file.path(project_root, "data/Smat2026.rda"))   # Smat2026: compounds x taxa

healthy_abundance <- W_start[, healthy_name]
reference_abundance <- W_ref[, reference_name]
reconstructed_abundance <- W_hat[, healthy_name, reference_name]

dStart <- D_start[, healthy_name]
dRef <- D_ref[, reference_name]
dHat <- D_hat[, healthy_name, reference_name]

pair_diagnostics <- tibble::tibble(
  pair_id = pair_id,
  reconstruction_error = pred_err_matrix[healthy_name, reference_name],
  metabolic_distance = Ddist[healthy_name, reference_name],
  composition_distance = Wdist[healthy_name, reference_name]
)
kable(pair_diagnostics, digits = 5)
```

| pair_id    | reconstruction_error | metabolic_distance | composition_distance |
|:-----------|---------------------:|-------------------:|---------------------:|
| hea27_pat6 |              0.01574 |           5073.833 |             99.60372 |

``` r
profile_overview <- tibble::tibble(
  profile = c("Start", "Reconstructed", "Reference"),
  n_present_taxa = vapply(list(healthy_abundance, reconstructed_abundance,
                               reference_abundance), function(x) sum(x > 0), integer(1)),
  total_abundance = vapply(list(healthy_abundance, reconstructed_abundance,
                               reference_abundance), sum, numeric(1)),
  n_metabolic_features = c(length(dStart), length(dHat), length(dRef))
)
kable(profile_overview, digits = 5)
```

| profile       | n_present_taxa | total_abundance | n_metabolic_features |
|:--------------|---------------:|----------------:|---------------------:|
| Start         |             39 |             100 |                 4195 |
| Reconstructed |             36 |             100 |                 4195 |
| Reference     |             72 |             100 |                 4195 |

The diagnostic values retain the definitions and scaling used when the
pairwise objects were created. No renormalisation or new reconstruction
threshold is applied here. Taxon presence is defined as abundance `> 0`.

# Prepare reusable KEGG module objects

The KEGG module cache and topological classification depend only on the
module definitions. They can therefore be computed once and reused for
all individual profiles.

``` r
module_cache <- build_module_cache(
  detailed_flat
)

module_topology_df <- classify_all_modules_topology(
  module_cache
)
```

## Inspect module topology

``` r
topology_summary <- module_topology_df |>
  count(
    module_category,
    route_engine_class,
    name = "n_modules"
  ) |>
  arrange(desc(n_modules))

kable(topology_summary)
```

| module_category       | route_engine_class                      | n_modules |
|:----------------------|:----------------------------------------|----------:|
| terminal_acyclic      | routes_terminal_acyclic                 |       460 |
| terminal_cycle_hybrid | routes_terminal_cycle_hybrid_productive |        23 |
| pure_cycle            | cycles_pure_cycle                       |        17 |

## Compound coverage of the KEGG modules

The compound-level reconstruction uses the compounds of the S matrix
(`Smat2026`). A compound is represented in the KEGG modules if it is a
substrate or a product of at least one module reaction.

``` r
module_compounds <- unique(unlist(lapply(module_cache, function(mc) {
  unlist(lapply(mc$parsed, function(r) c(r$substrates, r$products)))
})))

compound_coverage <- tibble::tibble(
  compound_id = rownames(Smat2026),
  in_kegg_modules = rownames(Smat2026) %in% module_compounds
)

n_compounds_S <- nrow(compound_coverage)
n_compounds_in_modules <- sum(compound_coverage$in_kegg_modules)

kable(
  tibble::tibble(
    n_compounds_reconstruction = n_compounds_S,
    n_compounds_in_kegg_modules = n_compounds_in_modules,
    percent = round(100 * n_compounds_in_modules / n_compounds_S, 1)
  )
)
```

| n_compounds_reconstruction | n_compounds_in_kegg_modules | percent |
|---------------------------:|----------------------------:|--------:|
|                       4195 |                        1305 |    31.1 |

# Healthy starting community: hea27

## Extract present bacteria

Bacterial presence is defined by strictly positive abundance in the
selected column of `W_start`.

``` r
healthy_bacteria <- names(healthy_abundance)[healthy_abundance > 0]

healthy_species_table <- tibble::tibble(
  tax_id = healthy_bacteria,
  species = map_tax_ids(healthy_bacteria, newNAMS),
  abundance = as.numeric(
    healthy_abundance[healthy_bacteria]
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
```

| tax_id  | species                                    | abundance |
|:--------|:-------------------------------------------|----------:|
| 411477  | Parabacteroides merdae ATCC 43184          |   48.9284 |
| 411476  | Bacteroides ovatus ATCC 8483               |   25.0040 |
| 411460  | \[Ruminococcus\] torques ATCC 27756        |    6.2249 |
| 536231  | Roseburia intestinalis L1-82               |    4.3154 |
| 622312  | Roseburia inulinivorans DSM 16841          |    2.9865 |
| 1203611 | Alistipes onderdonkii WAL 8169             |    2.7206 |
| 649757  | Anaerostipes hadrus ATCC 29173             |    2.6653 |
| 762966  | Parasutterella excrementihominis YIT 11859 |    1.9685 |
| 1547    | Thomasclavelia ramosa                      |    1.4096 |
| 469610  | Burkholderiales bacterium 1 1 47           |    0.9225 |
| 470146  | Coprococcus comes ATCC 27758               |    0.7823 |
| 411470  | Mediterraneibacter gnavus ATCC 29149       |    0.6679 |
| 411902  | Enterocloster bolteae ATCC BAA-613         |    0.2860 |
| 999410  | \[Clostridium\] clostridioforme CM201      |    0.2664 |
| 563192  | Bilophila wadsworthia 3 1 6                |    0.1570 |

Most abundant bacterial species in the healthy starting profile (n =
39).

## Build KO profile and evaluate module activity

``` r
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
```

# CRC reference community: pat6

## Extract present bacteria

``` r
reference_bacteria <- names(reference_abundance)[reference_abundance > 0]

reference_species_table <- tibble::tibble(
  tax_id = reference_bacteria,
  species = map_tax_ids(reference_bacteria, newNAMS),
  abundance = as.numeric(reference_abundance[reference_bacteria])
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
```

| tax_id | species                                           | abundance |
|:-------|:--------------------------------------------------|----------:|
| 411470 | Mediterraneibacter gnavus ATCC 29149              |   73.6817 |
| 537937 | Bifidobacterium longum subsp. infantis CCUG 52486 |    4.7737 |
| 457424 | Bacteroides fragilis 3 1 12                       |    2.6556 |
| 411903 | Collinsella aerofaciens ATCC 25986                |    2.4609 |
| 264199 | Streptococcus thermophilus LMG 18311              |    2.3588 |
| 500632 | \[Clostridium\] nexile DSM 1787                   |    1.4692 |
| 411461 | Dorea formicigenerans ATCC 27755                  |    1.4533 |
| 469606 | Fusobacterium vincentii 4 1 13                    |    1.0481 |
| 411901 | Bacteroides caccae ATCC 43185                     |    0.9782 |
| 537012 | Bacteroides cellulosilyticus DSM 14838            |    0.8813 |
| 411460 | \[Ruminococcus\] torques ATCC 27756               |    0.7676 |
| 515620 | Lachnospira eligens ATCC 27750                    |    0.7479 |
| 29466  | Veillonella parvula                               |    0.6810 |
| 862965 | Haemophilus parainfluenzae T3T1                   |    0.6423 |
| 511145 | Escherichia coli K-12 MG1655                      |    0.5608 |

Most abundant bacterial species in the CRC reference profile (n = 72).

## Build KO profile and evaluate module activity

``` r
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
```

# Reconstructed community: wHat for hea27–pat6

The reconstructed abundance vector was extracted from
`W_hat[, healthy_name, reference_name]` in the data-loading chunk.

## Extract present bacteria

``` r
reconstructed_bacteria <- names(reconstructed_abundance)[
  !is.na(reconstructed_abundance) &
    reconstructed_abundance > 0
]

reconstructed_species_table <- tibble::tibble(
  tax_id = reconstructed_bacteria,
  species = map_tax_ids(reconstructed_bacteria, newNAMS),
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
```

| tax_id  | species                                           | abundance |
|:--------|:--------------------------------------------------|----------:|
| 411470  | Mediterraneibacter gnavus ATCC 29149              |   73.8253 |
| 537937  | Bifidobacterium longum subsp. infantis CCUG 52486 |    5.1052 |
| 347253  | Streptococcus salivarius JIM8777                  |    2.1754 |
| 411476  | Bacteroides ovatus ATCC 8483                      |    1.9601 |
| 411460  | \[Ruminococcus\] torques ATCC 27756               |    1.4632 |
| 562982  | Gemella morbillorum M424                          |    1.2130 |
| 411477  | Parabacteroides merdae ATCC 43184                 |    1.0747 |
| 657317  | Agathobacter rectalis M104/1                      |    1.0071 |
| 469606  | Fusobacterium vincentii 4 1 13                    |    0.9380 |
| 563192  | Bilophila wadsworthia 3 1 6                       |    0.9053 |
| 1203611 | Alistipes onderdonkii WAL 8169                    |    0.9048 |
| 999410  | \[Clostridium\] clostridioforme CM201             |    0.8320 |
| 411462  | Dorea longicatena DSM 13814                       |    0.8065 |
| 657322  | Faecalibacterium prausnitzii SL3/3                |    0.7960 |
| 658088  | Lachnospiraceae bacterium 9 1 43BFAA              |    0.7075 |

Most abundant bacterial species in the reconstructed profile (n = 36).

## Build KO profile and evaluate module activity

``` r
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
```

# Compare bacterial composition across the triplet

The table below retains taxonomic IDs as stable join keys but displays
the corresponding scientific names for interpretation. Missing species
are assigned an abundance of zero in the respective profile.

``` r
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
      map_tax_ids(tax_id, newNAMS)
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
```

| tax_id | species | abundance_start | abundance_reconstructed | abundance_reference | present_start | present_reconstructed | present_reference |
|:---|:---|---:|---:|---:|:---|:---|:---|
| 411470 | Mediterraneibacter gnavus ATCC 29149 | 0.6679 | 73.8253 | 73.6817 | TRUE | TRUE | TRUE |
| 411477 | Parabacteroides merdae ATCC 43184 | 48.9284 | 1.0747 | 0.0000 | TRUE | TRUE | FALSE |
| 411476 | Bacteroides ovatus ATCC 8483 | 25.0040 | 1.9601 | 0.0000 | TRUE | TRUE | FALSE |
| 411460 | \[Ruminococcus\] torques ATCC 27756 | 6.2249 | 1.4632 | 0.7676 | TRUE | TRUE | TRUE |
| 537937 | Bifidobacterium longum subsp. infantis CCUG 52486 | 0.0211 | 5.1052 | 4.7737 | TRUE | TRUE | TRUE |
| 536231 | Roseburia intestinalis L1-82 | 4.3154 | 0.0000 | 0.0000 | TRUE | FALSE | FALSE |
| 622312 | Roseburia inulinivorans DSM 16841 | 2.9865 | 0.4869 | 0.3281 | TRUE | TRUE | TRUE |
| 1203611 | Alistipes onderdonkii WAL 8169 | 2.7206 | 0.9048 | 0.0000 | TRUE | TRUE | FALSE |
| 649757 | Anaerostipes hadrus ATCC 29173 | 2.6653 | 0.0000 | 0.0000 | TRUE | FALSE | FALSE |
| 457424 | Bacteroides fragilis 3 1 12 | 0.0000 | 0.0000 | 2.6556 | FALSE | FALSE | TRUE |
| 411903 | Collinsella aerofaciens ATCC 25986 | 0.0000 | 0.0000 | 2.4609 | FALSE | FALSE | TRUE |
| 264199 | Streptococcus thermophilus LMG 18311 | 0.0000 | 0.0000 | 2.3588 | FALSE | FALSE | TRUE |
| 347253 | Streptococcus salivarius JIM8777 | 0.0215 | 2.1754 | 0.0000 | TRUE | TRUE | FALSE |
| 762966 | Parasutterella excrementihominis YIT 11859 | 1.9685 | 0.0000 | 0.0000 | TRUE | FALSE | FALSE |
| 500632 | \[Clostridium\] nexile DSM 1787 | 0.0000 | 0.0000 | 1.4692 | FALSE | FALSE | TRUE |
| 411461 | Dorea formicigenerans ATCC 27755 | 0.0000 | 0.0000 | 1.4533 | FALSE | FALSE | TRUE |
| 1547 | Thomasclavelia ramosa | 1.4096 | 0.1463 | 0.0177 | TRUE | TRUE | TRUE |
| 562982 | Gemella morbillorum M424 | 0.0000 | 1.2130 | 0.3474 | FALSE | TRUE | TRUE |
| 469606 | Fusobacterium vincentii 4 1 13 | 0.0000 | 0.9380 | 1.0481 | FALSE | TRUE | TRUE |
| 657317 | Agathobacter rectalis M104/1 | 0.0013 | 1.0071 | 0.0000 | TRUE | TRUE | FALSE |
| 411901 | Bacteroides caccae ATCC 43185 | 0.0000 | 0.0000 | 0.9782 | FALSE | FALSE | TRUE |
| 469610 | Burkholderiales bacterium 1 1 47 | 0.9225 | 0.5566 | 0.0000 | TRUE | TRUE | FALSE |
| 563192 | Bilophila wadsworthia 3 1 6 | 0.1570 | 0.9053 | 0.0000 | TRUE | TRUE | FALSE |
| 537012 | Bacteroides cellulosilyticus DSM 14838 | 0.0000 | 0.0000 | 0.8813 | FALSE | FALSE | TRUE |
| 999410 | \[Clostridium\] clostridioforme CM201 | 0.2664 | 0.8320 | 0.0000 | TRUE | TRUE | FALSE |

Bacterial composition across the selected
healthy–reconstructed–reference triplet.

# Compare the three module activity profiles

## Overall activity counts

``` r
module_activity_overview <- tibble::tibble(
  profile = c(
    paste0("Healthy start: ", healthy_name),
    paste0("Reconstructed: ", healthy_name, " to ", reference_name),
    paste0("CRC reference: ", reference_name)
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
```

| profile                      | n_modules | n_active | n_inactive | fraction_active |
|:-----------------------------|----------:|---------:|-----------:|----------------:|
| Healthy start: hea27         |       500 |       65 |        435 |           0.130 |
| Reconstructed: hea27 to pat6 |       500 |       80 |        420 |           0.160 |
| CRC reference: pat6          |       500 |       83 |        417 |           0.166 |

## Example of the detailed module activity table

``` r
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
```

### Display table

``` r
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
```

| module_id | module_name | module_category | route_engine_class | is_active | fraction_KOs_present | fraction_reactions_executed |
|:---|:---|:---|:---|:---|---:|---:|
| M00001 | Glycolysis (Embden-Meyerhof pathway), glucose =\> pyruvate | terminal_acyclic | routes_terminal_acyclic | FALSE | 0.485 | 0.667 |
| M00002 | Glycolysis, core module involving three-carbon compounds | terminal_acyclic | routes_terminal_acyclic | TRUE | 0.692 | 0.875 |
| M00003 | Gluconeogenesis, oxaloacetate =\> fructose-6P | terminal_acyclic | routes_terminal_acyclic | TRUE | 0.762 | 1.000 |
| M00004 | Pentose phosphate pathway (Pentose phosphate cycle) | pure_cycle | cycles_pure_cycle | TRUE | 0.467 | 0.917 |
| M00005 | PRPP biosynthesis, ribose-5P =\> PRPP | terminal_acyclic | routes_terminal_acyclic | TRUE | 1.000 | 1.000 |
| M00006 | Pentose phosphate pathway, oxidative phase, glucose-6P =\> ribulose-5P | terminal_acyclic | routes_terminal_acyclic | TRUE | 0.500 | 1.000 |
| M00007 | Pentose phosphate pathway, non-oxidative phase, fructose-6P =\> ribose-5P | terminal_cycle_hybrid | routes_terminal_cycle_hybrid_productive | FALSE | 0.500 | 0.000 |
| M00008 | Entner-Doudoroff pathway, glucose-6P =\> glyceraldehyde-3P + pyruvate | terminal_acyclic | routes_terminal_acyclic | FALSE | 0.400 | 0.500 |
| M00009 | Citrate cycle (TCA cycle, Krebs cycle) | pure_cycle | cycles_pure_cycle | TRUE | 0.523 | 0.684 |
| M00010 | Citrate cycle, first carbon oxidation, oxaloacetate =\> 2-oxoglutarate | terminal_acyclic | routes_terminal_acyclic | TRUE | 0.750 | 0.667 |
| M00011 | Citrate cycle, second carbon oxidation, 2-oxoglutarate =\> oxaloacetate | terminal_cycle_hybrid | routes_terminal_cycle_hybrid_productive | FALSE | 0.472 | 0.000 |
| M00012 | Glyoxylate cycle | pure_cycle | cycles_pure_cycle | FALSE | 0.364 | 0.571 |
| M00013 | Malonate semialdehyde pathway, propanoyl-CoA =\> acetyl-CoA | terminal_acyclic | routes_terminal_acyclic | FALSE | 0.429 | 0.286 |
| M00014 | Glucuronate pathway (uronate pathway) | terminal_acyclic | routes_terminal_acyclic | FALSE | 0.583 | 0.636 |
| M00015 | Proline biosynthesis, glutamate =\> proline | terminal_acyclic | routes_terminal_acyclic | FALSE | 0.750 | 0.750 |

``` r
cat("\n\n### Diagnostic table\n\n")
```

### Diagnostic table

``` r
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
```

| module_id | module_name | is_active | failure_due_to | missing_KOs | terminal_outputs |
|:---|:---|:---|:---|:---|:---|
| M00001 | Glycolysis (Embden-Meyerhof pathway), glucose =\> pyruvate | FALSE | KO_missing | K00150,K00844,K00845,K00886,K00918,K01623,K06859,K08074,K11389,K12406,K12407,K15916,K16305,K16370,K24182,K25026,K27394 |  |
| M00002 | Glycolysis, core module involving three-carbon compounds | TRUE | none | K00150,K11389,K12406,K27394 | C00022 |
| M00003 | Gluconeogenesis, oxaloacetate =\> fructose-6P | TRUE | none | K00150,K01622,K01623,K11532,K27394 | C00085 |
| M00004 | Pentose phosphate pathway (Pentose phosphate cycle) | TRUE | none | K00616,K01057,K01807,K01808,K06859,K13937,K15916,K19243 |  |
| M00005 | PRPP biosynthesis, ribose-5P =\> PRPP | TRUE | none |  | C00119 |
| M00006 | Pentose phosphate pathway, oxidative phase, glucose-6P =\> ribulose-5P | TRUE | none | K01057,K13937,K19243 | C00199 |
| M00007 | Pentose phosphate pathway, non-oxidative phase, fructose-6P =\> ribose-5P | FALSE | no_runnable_hybrid_terminal_route | K00616,K01807,K01808 |  |
| M00008 | Entner-Doudoroff pathway, glucose-6P =\> glyceraldehyde-3P + pyruvate | FALSE | KO_missing | K01057,K01625,K01690 |  |
| M00009 | Citrate cycle (TCA cycle, Krebs cycle) | TRUE | none | K00025,K00026,K00116,K00176,K00177,K00234,K00235,K00236,K00237,K00242,K00246,K00247 succinate dehydrogenase \[EC:1.3.5.1\] \[RN:R02164\],K01616,K01659,K01677,K01899,K01900,K18859,K18860 succinate dehydrogenase \[EC:1.3.5.1\] \[RN:R02164\],K25801,K27802 |  |
| M00010 | Citrate cycle, first carbon oxidation, oxaloacetate =\> 2-oxoglutarate | TRUE | none | K01659,K27802 | C00026 |
| M00011 | Citrate cycle, second carbon oxidation, 2-oxoglutarate =\> oxaloacetate | FALSE | no_runnable_hybrid_terminal_route | K00025,K00026,K00116,K00176,K00177,K00234,K00235,K00236,K00237,K00242,K00246,K00247,K01616,K01677,K01899,K01900,K18859,K18860,K25801 |  |
| M00012 | Glyoxylate cycle | FALSE | KO_missing | K00025,K00026,K01637,K01638,K01659,K19282,K27802 |  |
| M00013 | Malonate semialdehyde pathway, propanoyl-CoA =\> acetyl-CoA | FALSE | KO_rule_unmapped | K00232,K07511,K14729,K23146 |  |
| M00014 | Glucuronate pathway (uronate pathway) | FALSE | KO_rule_unmapped | K00002,K00008,K00699,K14756,K16190 |  |
| M00015 | Proline biosynthesis, glutamate =\> proline | FALSE | KO_rule_unmapped | K12657 |  |

# Triplet trajectory analysis

The triplet analysis compares only the binary `is_active` status from
the three module activity tables. Each module is assigned to one of the
eight possible Start–Reconstructed–Reference activity patterns.

``` r
triplet_df <- triplet_module_analysis(
  pair_id = pair_id,
  start_module_df = start_module_df,
  rec_module_df = rec_module_df,
  ref_module_df = ref_module_df
)
```

## Trajectory counts

``` r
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
```

| trajectory              | n_modules | fraction_modules |
|:------------------------|----------:|-----------------:|
| retained_inactivity     |       402 |            0.804 |
| retained_activity       |        59 |            0.118 |
| failed_activation       |        15 |            0.030 |
| lost_inactivity         |        12 |            0.024 |
| successful_activation   |         6 |            0.012 |
| lost_activity           |         3 |            0.006 |
| failed_deactivation     |         3 |            0.006 |
| successful_deactivation |         0 |            0.000 |
| other                   |         0 |            0.000 |

## Extract biologically relevant trajectory groups

``` r
successful_activation <- triplet_df |>
  filter(trajectory == "successful_activation") |>
  select(module_id, module_name)

successful_deactivation <- triplet_df |>
  filter(trajectory == "successful_deactivation") |>
  select(module_id, module_name)

unrecovered_gains <- triplet_df |>
  filter(trajectory == "failed_activation") |>
  select(module_id, module_name)

unrecovered_losses <- triplet_df |>
  filter(trajectory == "failed_deactivation") |>
  select(module_id, module_name)
```

### Modules gained toward the reference

``` r
kable(successful_activation)
```

| module_id | module_name                                                    |
|:----------|:---------------------------------------------------------------|
| M00001    | Glycolysis (Embden-Meyerhof pathway), glucose =\> pyruvate     |
| M00082    | Fatty acid biosynthesis, initiation                            |
| M00083    | Fatty acid biosynthesis, elongation                            |
| M00549    | UDP-Glc biosynthesis, Glc =\> UDP-Glc                          |
| M01015    | GDP-Man biosynthesis, Man =\> GDP-Man                          |
| M01022    | dTDP-6-deoxy-L-Tal biosynthesis, Glc-1P =\> dTDP-6-deoxy-L-Tal |

### Modules lost toward the reference

``` r
kable(successful_deactivation)
```

| module_id | module_name |
|:----------|:------------|

### Reference gains not recovered in the reconstruction

``` r
kable(unrecovered_gains)
```

| module_id | module_name |
|:---|:---|
| M00087 | beta-Oxidation |
| M00136 | GABA biosynthesis, prokaryotes, putrescine =\> GABA |
| M00555 | Betaine biosynthesis, choline =\> betaine |
| M00565 | Trehalose biosynthesis, D-glucose-1P =\> trehalose |
| M00633 | Semi-phosphorylative Entner-Doudoroff pathway, gluconate/galactonate =\> glycerate-3P |
| M00637 | Anthranilate degradation, anthranilate =\> catechol |
| M00638 | Salicylate degradation, salicylate =\> gentisate |
| M00785 | Cycloserine biosynthesis, arginine/serine =\> cycloserine |
| M00794 | dTDP-6-deoxy-D-allose biosynthesis |
| M00900 | Crocin biosynthesis, crocetin =\> crocin |
| M00903 | Fosfomycin biosynthesis, phosphoenolpyruvate =\> fosfomycin |
| M00932 | Phylloquinone biosynthesis, chorismate (+ phytyl-PP) =\> phylloquinol |
| M00982 | Methylcitrate cycle |
| M00993 | Dimethylsulfoniopropionate (DMSP) degradation, cleavage pathway, DMSP =\> propionyl-CoA |
| M01025 | dTDP-D-Fuc4NAc biosynthesis, Glc-1P =\> dTDP-D-Fuc4NAc |

### Reference losses not recovered in the reconstruction

``` r
kable(unrecovered_losses)
```

| module_id | module_name                         |
|:----------|:------------------------------------|
| M00086    | beta-Oxidation, acyl-CoA synthesis  |
| M00141    | C1-unit interconversion, eukaryotes |
| M00972    | Proline metabolism                  |

## Summary table for the paper

``` r
library(dplyr)
library(knitr)

triplet_df$trajectory <- droplevels(factor(triplet_df$trajectory))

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
      head(module_id[order(module_id)], 5),
      " (", head(module_name[order(module_id)], 5), ")",
      collapse = "; "
    ),
    .groups = "drop"
  ) %>%
  mutate(
    `Trajectory category` = recode(
      trajectory,
      retained_activity = "Retained activity",
      retained_inactivity = "Retained inactivity",
      successful_activation = "Successful activation",
      successful_deactivation = "Successful deactivation",
      failed_activation = "Failed activation",
      failed_deactivation = "Failed deactivation",
      lost_inactivity = "Lost inactivity",
      lost_activity = "Lost activity"
    ),
    `Trajectory category` = factor(
      `Trajectory category`,
      levels = c(
      "Retained activity",
      "Retained inactivity",
      "Successful activation",
      "Successful deactivation",
      "Failed activation",
      "Failed deactivation",
      "Lost inactivity",
      "Lost activity"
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

kable(
  table5,
  caption = "Classification of KEGG modules according to their activity across the Start–Reconstructed–Reference trajectory.",
  align = c("l", "c", "c", "c", "c", "l")
)
```

| Trajectory category | Start | Reconstructed | Reference | n | Example KEGG modules |
|:---|:--:|:--:|:--:|:--:|:---|
| Retained activity | 1 | 1 | 1 | 59 | M00002 (Glycolysis, core module involving three-carbon compounds); M00003 (Gluconeogenesis, oxaloacetate =\> fructose-6P); M00004 (Pentose phosphate pathway (Pentose phosphate cycle)); M00005 (PRPP biosynthesis, ribose-5P =\> PRPP); M00006 (Pentose phosphate pathway, oxidative phase, glucose-6P =\> ribulose-5P) |
| Retained inactivity | 0 | 0 | 0 | 402 | M00007 (Pentose phosphate pathway, non-oxidative phase, fructose-6P =\> ribose-5P); M00008 (Entner-Doudoroff pathway, glucose-6P =\> glyceraldehyde-3P + pyruvate); M00011 (Citrate cycle, second carbon oxidation, 2-oxoglutarate =\> oxaloacetate); M00012 (Glyoxylate cycle); M00013 (Malonate semialdehyde pathway, propanoyl-CoA =\> acetyl-CoA) |
| Successful activation | 0 | 1 | 1 | 6 | M00001 (Glycolysis (Embden-Meyerhof pathway), glucose =\> pyruvate); M00082 (Fatty acid biosynthesis, initiation); M00083 (Fatty acid biosynthesis, elongation); M00549 (UDP-Glc biosynthesis, Glc =\> UDP-Glc); M01015 (GDP-Man biosynthesis, Man =\> GDP-Man) |
| Failed activation | 0 | 0 | 1 | 15 | M00087 (beta-Oxidation); M00136 (GABA biosynthesis, prokaryotes, putrescine =\> GABA); M00555 (Betaine biosynthesis, choline =\> betaine); M00565 (Trehalose biosynthesis, D-glucose-1P =\> trehalose); M00633 (Semi-phosphorylative Entner-Doudoroff pathway, gluconate/galactonate =\> glycerate-3P) |
| Failed deactivation | 1 | 1 | 0 | 3 | M00086 (beta-Oxidation, acyl-CoA synthesis); M00141 (C1-unit interconversion, eukaryotes); M00972 (Proline metabolism) |
| Lost inactivity | 0 | 1 | 0 | 12 | M00017 (Methionine biosynthesis, aspartate =\> homoserine =\> methionine); M00034 (Methionine salvage pathway); M00035 (Methionine degradation); M00064 (ADP-LDmanHep biosynthesis, sedoheptulose-7P =\> ADP-LDmanHep); M00072 (N-glycosylation by oligosaccharyltransferase) |
| Lost activity | 1 | 0 | 1 | 3 | M00569 (Catechol meta-cleavage, catechol =\> acetyl-CoA / 4-methylcatechol =\> propanoyl-CoA); M00893 (Lovastatin biosynthesis, malonyl-CoA =\> lovastatin acid); M00986 (Sulfur reduction, sulfur =\> sulfide) |
| Total | NA | NA | NA | 500 | NA |

Classification of KEGG modules according to their activity across the
Start–Reconstructed–Reference trajectory.

## LaTeX table of the trajectory categories

The table lists, for every trajectory category with at least one module,
the activity pattern (Start, Reconstructed, Reference), the number of
modules and up to five example modules (the first five by module ID).
Modules that are inactive in all three profiles are not listed but are
included in the total.

``` r
# LaTeX-safe module names: escape special characters, write "=>" as an arrow and
# join double-barrelled proper names (Embden-Meyerhof) with an en dash
tex_module_name <- function(x) {
  x <- gsub("&", "\\&", x, fixed = TRUE)
  x <- gsub("%", "\\%", x, fixed = TRUE)
  x <- gsub("#", "\\#", x, fixed = TRUE)
  x <- gsub("_", "\\_", x, fixed = TRUE)
  x <- gsub("([A-Z][a-z]+)-([A-Z][a-z]+)", "\\1--\\2", x)
  gsub(" => ", " $\\Rightarrow$ ", x, fixed = TRUE)
}

trajectory_labels <- c(
  retained_activity       = "Retained \\\\ activity",
  successful_activation   = "Successful \\\\ activation",
  successful_deactivation = "Successful \\\\ deactivation",
  failed_activation       = "Failed \\\\ activation",
  failed_deactivation     = "Failed \\\\ deactivation",
  lost_inactivity         = "Lost \\\\ inactivity",
  lost_activity           = "Lost \\\\ activity"
)

trajectory_counts <- table(as.character(triplet_df$trajectory))
listed <- names(trajectory_labels)[
  names(trajectory_labels) %in% names(trajectory_counts)
]
unlisted <- setdiff(names(trajectory_counts), listed)

tex_rows <- character()
for (tr in listed) {
  d <- triplet_df[as.character(triplet_df$trajectory) == tr, ]
  d <- d[order(d$module_id), ]
  ex <- head(d, 5)
  ex_txt <- paste0(ex$module_id, " -- ", tex_module_name(ex$module_name))
  tex_rows <- c(
    tex_rows,
    paste0(
      trajectory_labels[[tr]], "\n& ",
      as.integer(d$is_active_start[1]), " & ",
      as.integer(d$is_active_rec[1]), " & ",
      as.integer(d$is_active_ref[1]), " & ",
      nrow(d), "\n& ", ex_txt[1], " \\\\"
    ),
    if (length(ex_txt) > 1) paste0("&&&&& ", ex_txt[-1], " \\\\"),
    "\\addlinespace",
    ""
  )
}
tex_rows <- head(tex_rows, -2)   # no extra space after the last category

caption_tex <- paste0(
  "Classification of KEGG modules according to their activity across the ",
  "start--reconstructed--reference trajectory. For each trajectory category, ",
  "up to five example KEGG modules are listed.",
  if (length(unlisted)) paste0(
    " Modules classified as ",
    paste(gsub("_", " ", unlisted), collapse = ", "),
    " (n = ", sum(trajectory_counts[unlisted]),
    ") are not listed but are included in the total."
  ) else ""
)

tex_table <- c(
  "\\begin{table}[!p]",
  "\\begin{fullwidth}",
  "\\centering",
  paste0("\\caption{", caption_tex, "}"),
  paste0("\\label{tab:module_trajectories}"),
  "\\small",
  "\\begin{tabular}{p{2.5cm}ccccp{9cm}}",
  "\\toprule",
  "\\textbf{Traj. category} &",
  "\\textbf{Start} &",
  "\\textbf{Rec.} &",
  "\\textbf{Ref.} &",
  "\\textbf{$n$} &",
  "\\textbf{Example KEGG modules} \\\\",
  "\\midrule",
  "",
  tex_rows,
  "",
  "\\midrule",
  paste0("\\textbf{Total} & & & & \\textbf{", nrow(triplet_df), "} & \\\\"),
  "\\bottomrule",
  "",
  "\\end{tabular}",
  "\\end{fullwidth}",
  "\\end{table}"
)

writeLines(
  tex_table,
  file.path(results_dir, paste0("table_module_trajectories_", pair_id, ".tex"))
)

cat(tex_table, sep = "\n")
```

    \begin{table}[!p]
    \begin{fullwidth}
    \centering
    \caption{Classification of KEGG modules according to their activity across the start--reconstructed--reference trajectory. For each trajectory category, up to five example KEGG modules are listed. Modules classified as retained inactivity (n = 402) are not listed but are included in the total.}
    \label{tab:module_trajectories}
    \small
    \begin{tabular}{p{2.5cm}ccccp{9cm}}
    \toprule
    \textbf{Traj. category} &
    \textbf{Start} &
    \textbf{Rec.} &
    \textbf{Ref.} &
    \textbf{$n$} &
    \textbf{Example KEGG modules} \\
    \midrule

    Retained \\ activity
    & 1 & 1 & 1 & 59
    & M00002 -- Glycolysis, core module involving three-carbon compounds \\
    &&&&& M00003 -- Gluconeogenesis, oxaloacetate $\Rightarrow$ fructose-6P \\
    &&&&& M00004 -- Pentose phosphate pathway (Pentose phosphate cycle) \\
    &&&&& M00005 -- PRPP biosynthesis, ribose-5P $\Rightarrow$ PRPP \\
    &&&&& M00006 -- Pentose phosphate pathway, oxidative phase, glucose-6P $\Rightarrow$ ribulose-5P \\
    \addlinespace

    Successful \\ activation
    & 0 & 1 & 1 & 6
    & M00001 -- Glycolysis (Embden--Meyerhof pathway), glucose $\Rightarrow$ pyruvate \\
    &&&&& M00082 -- Fatty acid biosynthesis, initiation \\
    &&&&& M00083 -- Fatty acid biosynthesis, elongation \\
    &&&&& M00549 -- UDP-Glc biosynthesis, Glc $\Rightarrow$ UDP-Glc \\
    &&&&& M01015 -- GDP-Man biosynthesis, Man $\Rightarrow$ GDP-Man \\
    \addlinespace

    Failed \\ activation
    & 0 & 0 & 1 & 15
    & M00087 -- beta-Oxidation \\
    &&&&& M00136 -- GABA biosynthesis, prokaryotes, putrescine $\Rightarrow$ GABA \\
    &&&&& M00555 -- Betaine biosynthesis, choline $\Rightarrow$ betaine \\
    &&&&& M00565 -- Trehalose biosynthesis, D-glucose-1P $\Rightarrow$ trehalose \\
    &&&&& M00633 -- Semi-phosphorylative Entner--Doudoroff pathway, gluconate/galactonate $\Rightarrow$ glycerate-3P \\
    \addlinespace

    Failed \\ deactivation
    & 1 & 1 & 0 & 3
    & M00086 -- beta-Oxidation, acyl-CoA synthesis \\
    &&&&& M00141 -- C1-unit interconversion, eukaryotes \\
    &&&&& M00972 -- Proline metabolism \\
    \addlinespace

    Lost \\ inactivity
    & 0 & 1 & 0 & 12
    & M00017 -- Methionine biosynthesis, aspartate $\Rightarrow$ homoserine $\Rightarrow$ methionine \\
    &&&&& M00034 -- Methionine salvage pathway \\
    &&&&& M00035 -- Methionine degradation \\
    &&&&& M00064 -- ADP-LDmanHep biosynthesis, sedoheptulose-7P $\Rightarrow$ ADP-LDmanHep \\
    &&&&& M00072 -- N-glycosylation by oligosaccharyltransferase \\
    \addlinespace

    Lost \\ activity
    & 1 & 0 & 1 & 3
    & M00569 -- Catechol meta-cleavage, catechol $\Rightarrow$ acetyl-CoA / 4-methylcatechol $\Rightarrow$ propanoyl-CoA \\
    &&&&& M00893 -- Lovastatin biosynthesis, malonyl-CoA $\Rightarrow$ lovastatin acid \\
    &&&&& M00986 -- Sulfur reduction, sulfur $\Rightarrow$ sulfide \\

    \midrule
    \textbf{Total} & & & & \textbf{500} & \\
    \bottomrule

    \end{tabular}
    \end{fullwidth}
    \end{table}

# Visualisation

## Module activity heatmap

The heatmap excludes modules classified as `inactive_all`. Rows are
split by trajectory class and columns represent Start, Reconstructed,
and Reference activity.

``` r
plot_heatmap_triplet(
  triplet_df = triplet_df,
  path_to_plot = figures_dir,
  name_to_plot = paste0(
    pair_id,
    "_modules_activity_heatmap"
  )
)
```

Figures are saved in `figures/` beside this document. Tables and R
objects are saved in `results/` beside this document.

## Alluvial plot

``` r
alluvial_plot <- plot_alluvial_triplets(
  triplet_df
)

alluvial_plot
```

![](figures/alluvial-triplet-1.png)

## Save the alluvial plot

``` r
ggplot2::ggsave(
  filename = file.path(
    figures_dir,
    paste0(pair_id, "_module_trajectory_alluvial.pdf")
  ),
  plot = alluvial_plot,
  width = 9,
  height = 6
)
```

## Visualisation of one selected KEGG module

``` r
# Selected example: GDP-mannose biosynthesis, a module that is inactive in the
# starting community and becomes active after reconstruction.
module_id_to_plot <- "M01015"
stopifnot(
  module_id_to_plot %in%
    triplet_df$module_id[triplet_df$trajectory == "successful_activation"]
)

mc_plot <- module_cache[[module_id_to_plot]]

healthy_res <- healthy_module_activity$module_results[[module_id_to_plot]]
reconstructed_res <- reconstructed_module_activity$module_results[[module_id_to_plot]]
reference_res <- reference_module_activity$module_results[[module_id_to_plot]]

rename_support_matrix <- function(profile, newNAMS) {

  tax_ids <- colnames(profile$support_mat)
  species_names <- unname(newNAMS[tax_ids])

  species_names[is.na(species_names)] <-
    tax_ids[is.na(species_names)]

  species_names <- gsub("_", " ", species_names)

  colnames(profile$support_mat) <- species_names

  profile
}

healthy_profile_plot <- rename_support_matrix(
  healthy_profile,
  newNAMS
)

reconstructed_profile_plot <- rename_support_matrix(
  reconstructed_profile,
  newNAMS
)

reference_profile_plot <- rename_support_matrix(
  reference_profile,
  newNAMS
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
```

### Healthy start: hea27

<div class="column-screen">

``` r
pdf(file.path(figures_dir, paste0(module_id_to_plot, "_", healthy_name, ".pdf")),
    width = 10, height = 14.24)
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
  max_bacteria_shown = 2,
  show_legends = TRUE
)
dev.off()
```

    png 
      2 

``` r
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
  max_bacteria_shown = 2,
  show_legends = TRUE
)

title(
  main = paste0(
    module_id_to_plot,
    paste0(" — Healthy start: ", healthy_name)
  ),
  cex.main = 1.5
)
```

<img src="figures/module-overlay-healthy-1.png" style="width:100.0%"
data-fig-align="center" />

</div>

### Reconstructed profile: hea27 → pat6

<div class="column-screen">

``` r
pdf(file.path(figures_dir, paste0(module_id_to_plot, "_", pair_id, ".pdf")),
    width = 10, height = 14.24)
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
  max_bacteria_shown = 2,
  show_legends = TRUE
)
dev.off()
```

    png 
      2 

``` r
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
    paste0(" — Reconstructed profile: ", healthy_name, " to ", reference_name)
  ),
  cex.main = 1.5
)
```

<img src="figures/module-overlay-reconstructed-1.png"
style="width:100.0%" data-fig-align="center" />

</div>

### CRC reference: pat6

<div class="column-screen">

``` r
pdf(file.path(figures_dir, paste0(module_id_to_plot, "_", reference_name, ".pdf")),
    width = 10, height = 14.24)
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
```

    png 
      2 

``` r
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
    paste0(" — CRC reference: ", reference_name)
  ),
  cex.main = 1.5
)
```

<img src="figures/module-overlay-reference-1.png" style="width:100.0%"
data-fig-align="center" />

</div>

## Reaction-level interpretation of the selected module

The table below summarises how individual reactions changed between the
healthy starting profile and the reconstructed profile. It distinguishes
between KO changes that directly enabled or disabled a reaction,
additional KO support gained or lost in reactions that were already
enabled, and reactions that entered or left a complete route because of
upstream changes.

``` r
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
```

### Compact interpretation table

``` r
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
```

``` text

```{.r .cell-code}
cat(table_text, sep = "\n")
```

| reaction | ko_status_change | route_status_change | enabling_gained_KOs | additional_gained_KOs | bacteria_supporting_enabling_gains | bacteria_supporting_additional_gains | upstream_enabling_gain_reactions | interpretation_of_the_reason_for_changes_in_module_activity |
|----|----|----|----|----|----|----|----|----|
| R01326 | disabled_to_enabled | entered_complete_route | K00844 |  | K00844: Saccharomyces cerevisiae |  |  | The reaction changed from KO-disabled to KO-enabled following gain of K00844. The reaction entered a complete route following upstream changes. |
| R01818 | remained_enabled | entered_complete_route |  | K17497 |  | K17497: Saccharomyces cerevisiae | R01326 | The reaction was already KO-enabled, but Reconstructed gained additional KO support: K17497. The reaction entered a complete route downstream of reaction(s) directly enabled by KO gain: R01326. |
| R00885 | remained_enabled | entered_complete_route |  |  |  |  | R01326 | The reaction entered a complete route downstream of reaction(s) directly enabled by KO gain: R01326. |

``` r
cat("\n```\n")
```

    # Save reproducibility outputs


    ::: {.cell}

    ```{.r .cell-code}
    save(
      start_module_df,
      rec_module_df,
      ref_module_df,
      triplet_df,
      trajectory_summary,
      triplet_species_table,
      pair_diagnostics,
      transition_table,
      file = file.path(results_dir, paste0(pair_id, "_individual_KEGG_module_activity.rdata"))
    )

    readr::write_tsv(
      pair_diagnostics,
      file.path(results_dir, "pair_diagnostics.tsv")
    )

    readr::write_tsv(
      triplet_species_table,
      file.path(results_dir, "triplet_species_composition.tsv")
    )

    readr::write_tsv(
      trajectory_summary,
      file.path(results_dir, "trajectory_summary.tsv")
    )

    readr::write_tsv(
      triplet_df,
      file.path(results_dir, "triplet_module_trajectories.tsv")
    )

    readr::write_tsv(
      compound_coverage,
      file.path(results_dir, "module_compound_coverage.tsv")
    )

    # numbers quoted in the Results text
    module_text_values <- dplyr::bind_rows(
      tibble::tibble(quantity = "n_modules", value = nrow(triplet_df)),
      tibble::tibble(
        quantity = c("n_active_start", "n_active_reconstructed", "n_active_reference"),
        value = c(
          sum(triplet_df$is_active_start, na.rm = TRUE),
          sum(triplet_df$is_active_rec, na.rm = TRUE),
          sum(triplet_df$is_active_ref, na.rm = TRUE)
        )
      ),
      tibble::tibble(
        quantity = paste0("n_", names(trajectory_counts)),
        value = as.integer(trajectory_counts)
      ),
      tibble::tibble(
        quantity = c("n_compounds_reconstruction", "n_compounds_in_kegg_modules",
                     "percent_compounds_in_kegg_modules"),
        value = c(n_compounds_S, n_compounds_in_modules,
                  round(100 * n_compounds_in_modules / n_compounds_S, 1))
      )
    )
    readr::write_tsv(module_text_values, file.path(results_dir, "module_text_values.tsv"))
    kable(module_text_values)

<div class="cell-output-display">

| quantity                          |  value |
|:----------------------------------|-------:|
| n_modules                         |  500.0 |
| n_active_start                    |   65.0 |
| n_active_reconstructed            |   80.0 |
| n_active_reference                |   83.0 |
| n_failed_activation               |   15.0 |
| n_failed_deactivation             |    3.0 |
| n_lost_activity                   |    3.0 |
| n_lost_inactivity                 |   12.0 |
| n_retained_activity               |   59.0 |
| n_retained_inactivity             |  402.0 |
| n_successful_activation           |    6.0 |
| n_compounds_reconstruction        | 4195.0 |
| n_compounds_in_kegg_modules       | 1305.0 |
| percent_compounds_in_kegg_modules |   31.1 |

</div>

:::

# Interpretation

The three module activity profiles describe:

- metabolic capabilities present in the healthy starting community;
- metabolic capabilities predicted for the deconvolved community;
- metabolic capabilities observed in the CRC reference community.

The triplet trajectory classes distinguish between:

- stable module activity shared across profiles;
- module gains or losses that move the reconstruction toward the
  reference;
- transient changes introduced only in the reconstruction;
- biologically expected reference differences that were not recovered.

For this individual example, interpretation should focus primarily on
the identity and biological roles of modules in:

- `successful_activation`;
- `successful_deactivation`;
- `failed_activation`;
- `failed_deactivation`.

# Session information

``` r
sessionInfo()
```

    R version 4.6.1 (2026-06-24 ucrt)
    Platform: x86_64-w64-mingw32/x64
    Running under: Windows 11 x64 (build 26200)

    Matrix products: default
      LAPACK version 3.12.1

    locale:
    [1] LC_COLLATE=Czech_Czechia.utf8  LC_CTYPE=Czech_Czechia.utf8   
    [3] LC_MONETARY=Czech_Czechia.utf8 LC_NUMERIC=C                  
    [5] LC_TIME=Czech_Czechia.utf8    

    time zone: Europe/Prague
    tzcode source: internal

    attached base packages:
    [1] grid      stats     graphics  grDevices utils     datasets  methods  
    [8] base     

    other attached packages:
    [1] ggalluvial_0.12.6     ggplot2_4.0.3         stringr_1.6.0        
    [4] ComplexHeatmap_2.28.0 igraph_2.3.2          knitr_1.51           
    [7] dplyr_1.2.1          

    loaded via a namespace (and not attached):
     [1] gtable_0.3.6        circlize_0.4.18     shape_1.4.6.1      
     [4] rjson_0.2.23        xfun_0.59           GlobalOptions_0.1.4
     [7] tzdb_0.5.0          Cairo_1.7-0         vctrs_0.7.3        
    [10] tools_4.6.1         generics_0.1.4      stats4_4.6.1       
    [13] parallel_4.6.1      tibble_3.3.1        cluster_2.1.8.2    
    [16] pkgconfig_2.0.3     RColorBrewer_1.1-3  S7_0.2.2           
    [19] S4Vectors_0.50.2    lifecycle_1.0.5     compiler_4.6.1     
    [22] farver_2.1.2        textshaping_1.0.5   codetools_0.2-20   
    [25] clue_0.3-68         htmltools_0.5.9     yaml_2.3.12        
    [28] pillar_1.11.1       crayon_1.5.3        tidyr_1.3.2        
    [31] iterators_1.0.14    foreach_1.5.2       tidyselect_1.2.1   
    [34] digest_0.6.39       stringi_1.8.7       purrr_1.2.2        
    [37] pander_0.6.6        labeling_0.4.3      fastmap_1.2.0      
    [40] colorspace_2.1-2    cli_3.6.6           magrittr_2.0.5     
    [43] readr_2.2.0         withr_3.0.2         scales_1.4.0       
    [46] bit64_4.8.2         rmarkdown_2.31      matrixStats_1.5.0  
    [49] bit_4.6.0           otel_0.2.0          ragg_1.5.2         
    [52] png_0.1-9           GetoptLong_1.1.1    hms_1.1.4          
    [55] evaluate_1.0.5      IRanges_2.46.0      doParallel_1.0.17  
    [58] rlang_1.3.0         Rcpp_1.1.1-1.1      glue_1.8.1         
    [61] BiocGenerics_0.58.1 rstudioapi_0.19.0   vroom_1.7.1        
    [64] jsonlite_2.0.0      R6_2.6.1            systemfonts_1.3.2  
