# Individual KEGG module activity and triplet analysis: hea27–pat6


- [Objective](#objective)
- [Scope](#scope)
- [Workflow overview](#workflow-overview)
- [Inputs](#inputs)
- [Outputs](#outputs)
- [Setup](#setup)
- [Select the individual pair](#select-the-individual-pair)
- [Load study data](#load-study-data)
- [Prepare reusable KEGG module
  objects](#prepare-reusable-kegg-module-objects)
  - [Inspect module topology](#inspect-module-topology)
- [Healthy starting community: hea27](#healthy-starting-community-hea27)
  - [Extract present bacteria](#extract-present-bacteria)
  - [Build KO profile and evaluate module
    activity](#build-ko-profile-and-evaluate-module-activity)
- [CRC reference community: pat6](#crc-reference-community-pat6)
  - [Extract present bacteria](#extract-present-bacteria-1)
  - [Build KO profile and evaluate module
    activity](#build-ko-profile-and-evaluate-module-activity-1)
- [Estimated community: wHat for
  hea27–pat6](#estimated-community-what-for-hea27pat6)
  - [Load the pair-specific deconvolution
    result](#load-the-pair-specific-deconvolution-result)
  - [Extract present bacteria](#extract-present-bacteria-2)
  - [Build KO profile and evaluate module
    activity](#build-ko-profile-and-evaluate-module-activity-2)
- [Compare bacterial composition across the
  triplet](#compare-bacterial-composition-across-the-triplet)
  - [Interactive bacterial composition
    table](#interactive-bacterial-composition-table)
- [Compare the three module activity
  profiles](#compare-the-three-module-activity-profiles)
  - [Overall activity counts](#overall-activity-counts)
  - [Example of the detailed module activity
    table](#example-of-the-detailed-module-activity-table)
  - [Interactive full tables](#interactive-full-tables)
- [Triplet trajectory analysis](#triplet-trajectory-analysis)
  - [Trajectory counts](#trajectory-counts)
  - [Extract biologically relevant trajectory
    groups](#extract-biologically-relevant-trajectory-groups)
- [Visualisation](#visualisation)
  - [Module activity heatmap](#module-activity-heatmap)
  - [Alluvial plot](#alluvial-plot)
  - [Save the alluvial plot](#save-the-alluvial-plot)
  - [Visualisation of one selected KEGG
    module](#visualisation-of-one-selected-kegg-module)
  - [Reaction-level interpretation of the selected
    module](#reaction-level-interpretation-of-the-selected-module)
- [Save reproducibility outputs](#save-reproducibility-outputs)
- [Interpretation](#interpretation)
- [Session information](#session-information)

# Objective

> Demonstrate the complete KEGG module activity workflow for one
> representative healthy–CRC pair. KEGG module activity is evaluated in
> the healthy starting community (`hea27`), the microbial community
> estimated by deconvolution for the pair `hea27–pat6`, and the CRC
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
```

``` mermaid
flowchart TD

    K["KEGG module definitions"]
    KS["KO-by-species matrix"]

    H["Healthy profile<br/>hea27"]
    W["Estimated profile<br/>hea27 to pat6"]
    R["CRC reference profile<br/>pat6"]

    F1["build_module_cache"]
    MC["module_cache"]

    F2["classify_all_modules_topology"]
    MT["module_topology_df"]

    F3["build_individual_ko_profile"]
    F4["evaluate_all_modules_for_individual_basic"]

    HA["start_module_df"]
    EA["est_module_df"]
    RA["ref_module_df"]

    HR["Healthy module results"]
    ER["Estimated module results"]
    RR["Reference module results"]

    F5["triplet_module_analysis"]
    T["triplet_df"]

    F6["summarise_triplet"]
    F7["plot_heatmap_triplet"]
    F8["plot_alluvial_triplets"]

    S["Trajectory summary"]
    HM["Triplet activity heatmap"]
    AP["Alluvial plot"]

    SEL["Select one representative module"]
    MID["Selected module ID"]

    F9["plot_module_overlay2"]
    OV["Module topology overlays<br/>Start, Estimated, Reference"]

    F10["build_module_transition_table"]
    IT["Reaction-level interpretation table"]

    K --> F1
    F1 --> MC

    MC --> F2
    F2 --> MT

    KS --> F3
    H --> F3
    W --> F3
    R --> F3

    F3 --> F4
    MC --> F4
    MT --> F4

    F4 --> HA
    F4 --> EA
    F4 --> RA

    F4 --> HR
    F4 --> ER
    F4 --> RR

    HA --> F5
    EA --> F5
    RA --> F5

    F5 --> T

    T --> F6
    F6 --> S

    T --> F7
    F7 --> HM

    T --> F8
    F8 --> AP

    T --> SEL
    SEL --> MID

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

    classDef functionNode fill:#DBEAFE,stroke:#2563EB,stroke-width:2px,color:#111827
    classDef objectNode fill:#F3F4F6,stroke:#6B7280,stroke-width:2px,color:#111827
    classDef selectionNode fill:#FEF3C7,stroke:#D97706,stroke-width:2px,color:#111827

    class F1,F2,F3,F4,F5,F6,F7,F8,F9,F10 functionNode
    class K,KS,H,W,R,MC,MT,HA,EA,RA,HR,ER,RR,T,S,HM,AP,MID,OV,IT objectNode
    class SEL selectionNode
```

Blue rectangles represent functions. Grey rounded nodes represent input,
intermediate, or output objects.

# Inputs

| Input | File / object | Description |
|----|----|----|
| Healthy microbial profiles | `reordered.listOfDataFramesH` | Bacterial composition of healthy individuals |
| CRC microbial profiles | `reordered.listOfDataFramesCRC` | Bacterial composition of CRC patients |
| KO annotation matrix | `kosbyspe` | Matrix of KEGG Orthology copy numbers, KOs × bacterial species |
| KEGG module definitions | `detailed_flat` | Parsed KEGG module definitions |
| Pair-specific deconvolution result | `result2$wHat` | Estimated microbial profile for `hea27–pat6` |
| KEGG activity functions | R package or sourced functions | General module cache, topology, profile, and activity functions |
| Triplet functions | `FunctionsTripletAnalysis_corrected.R` | Single-triplet classification and visualisation functions |
| Taxonomy name mapping | `newNAMS` | Named vector mapping bacterial taxonomic IDs to scientific names |

# Outputs

| Output | Type | Description |
|----|----|----|
| `start_module_df` | data frame | KEGG module activity in healthy profile `hea27` |
| `est_module_df` | data frame | KEGG module activity in estimated profile `wHat` |
| `ref_module_df` | data frame | KEGG module activity in CRC reference profile `pat6` |
| `triplet_df` | data frame | One row per module with Start–Estimated–Reference trajectory |
| `trajectory_summary` | data frame | Number of modules in each trajectory class |
| Triplet heatmap | PDF | Binary module activity across the three profiles |
| Alluvial plot | plot object | Frequencies of activity transitions across the triplet |

# Setup

The analytical chunks are evaluated during rendering. Confirm all data
paths and required packages before rendering the complete document.

``` r
library(dplyr)
library(knitr)

# Replace with the final package name.
# library(deconvolve)

# Temporary option during development:
# source("R/kegg_module_structure.R")
source("kegg_module_activity/kegg_module_structure.R")
# source("R/kegg_module_engines.R")
source("kegg_module_activity/kegg_module_engines.R")
# source("R/kegg_module_activity.R") 
source("kegg_module_activity/kegg_module_activity.R")
# source("R/kegg_module_visualization.R") 
source("kegg_module_activity/kegg_module_visualization.R")

#source("FunctionsTripletAnalysis_corrected.R")
source("kegg_module_triplet/FunctionsTripletAnalysis_corrected.R")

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

pair_id <- paste0(
  "hea", healthy_id,
  "_pat", reference_id
)

pair_id
```

    [1] "hea27_pat6"

# Load study data

Adjust the paths below to the directory structure of the reproducibility
repository.

``` r
load("/home/eva/shares/hakat/000020-Shares/999990-rcxag/Projects/1_Internal/1_MethodDevelopment/deconvolve_FULLvignette-main/DataRR/reordered.listOfDataFramesBoth.rda")
load("/home/eva/shares/hakat/000020-Shares/999990-rcxag/Projects/1_Internal/1_MethodDevelopment/deconvolve_FULLvignette-main/DataRR/kosbyspe_25816_331.rda")
load("/home/eva/shares/hakat/000020-Shares/999990-rcxag/Projects/1_Internal/1_MethodDevelopment/deconvolve_FULLvignette-main/DataRR/keggModules_detailed_flat.rda")
load("/home/eva/shares/hakat/000020-Shares/999990-rcxag/Projects/1_Internal/1_MethodDevelopment/deconvolve_FULLvignette-main/newNAMSjan2025.rda")

stopifnot(exists("newNAMS"), !is.null(names(newNAMS)))
```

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
| terminal_acyclic      | routes_terminal_acyclic                 |       455 |
| terminal_cycle_hybrid | routes_terminal_cycle_hybrid_productive |        23 |
| pure_cycle            | cycles_pure_cycle                       |        16 |

# Healthy starting community: hea27

## Extract present bacteria

The original workflow defines bacterial presence using a strictly
positive value in column `V2`.

``` r
healthy_abundance <- reordered.listOfDataFramesH[[healthy_id]]

healthy_bacteria <- rownames(healthy_abundance)[
  !is.na(healthy_abundance$V2) &
    healthy_abundance$V2 > 0
]
healthy_species_table <- tibble::tibble(
  tax_id = healthy_bacteria,
  species = map_tax_ids(healthy_bacteria, newNAMS),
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
```

| tax_id  | species                             | abundance |
|:--------|:------------------------------------|----------:|
| 411477  | Parabacteroides merdae              |   48.9279 |
| 411476  | Bacteroides ovatus                  |   25.0037 |
| 411460  | Ruminococcus torques                |    6.2248 |
| 536231  | Roseburia intestinalis              |    4.3154 |
| 622312  | Roseburia inulinivorans             |    2.9865 |
| 1203611 | Alistipes onderdonkii               |    2.7206 |
| 649757  | Lachnospiraceae bacterium 8 1 57FAA |    2.6652 |
| 762966  | Parasutterella excrementihominis    |    1.9685 |
| 1547    | Clostridium ramosum                 |    1.4096 |
| 469610  | Burkholderiales bacterium 1 1 47    |    0.9225 |
| 470146  | Coprococcus comes                   |    0.7823 |
| 411470  | Ruminococcus gnavus                 |    0.6679 |
| 411902  | Clostridium bolteae                 |    0.2860 |
| 999410  | Clostridium clostridioforme         |    0.2664 |
| 563192  | Bilophila wadsworthia               |    0.1570 |

Most abundant bacterial species in the healthy starting profile (n =
39).

## Build KO profile and evaluate module activity

``` r
healthy_profile <- build_individual_ko_profile(
  ko_by_spe = kosbyspe,
  bacteria_present = healthy_bacteria,
  build_support_table = FALSE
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
reference_abundance <- reordered.listOfDataFramesCRC[[reference_id]]

reference_bacteria <- rownames(reference_abundance)[
  !is.na(reference_abundance$V2) &
    reference_abundance$V2 > 0
]

reference_species_table <- tibble::tibble(
  tax_id = reference_bacteria,
  species = map_tax_ids(reference_bacteria, newNAMS),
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
```

| tax_id | species                      | abundance |
|:-------|:-----------------------------|----------:|
| 411470 | Ruminococcus gnavus          |   73.4433 |
| 537937 | Bifidobacterium longum       |    4.7582 |
| 457424 | Bacteroides fragilis         |    2.6470 |
| 411903 | Collinsella aerofaciens      |    2.4529 |
| 264199 | Streptococcus thermophilus   |    2.3512 |
| 500632 | Clostridium nexile           |    1.4644 |
| 411461 | Dorea formicigenerans        |    1.4486 |
| 469606 | Fusobacterium nucleatum      |    1.0447 |
| 411901 | Bacteroides caccae           |    0.9751 |
| 537012 | Bacteroides cellulosilyticus |    0.8784 |
| 411460 | Ruminococcus torques         |    0.7651 |
| 515620 | Eubacterium eligens          |    0.7455 |
| 29466  | Veillonella parvula          |    0.6788 |
| 862965 | Haemophilus parainfluenzae   |    0.6403 |
| 511145 | Escherichia coli             |    0.5590 |

Most abundant bacterial species in the CRC reference profile (n = 72).

## Build KO profile and evaluate module activity

``` r
reference_profile <- build_individual_ko_profile(
  ko_by_spe = kosbyspe,
  bacteria_present = reference_bacteria,
  build_support_table = FALSE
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

# Estimated community: wHat for hea27–pat6

## Load the pair-specific deconvolution result

``` r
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

estimated_abundance <- result2$wHat
```

## Extract present bacteria

``` r
estimated_bacteria <- names(estimated_abundance)[
  !is.na(estimated_abundance) &
    estimated_abundance > 0
]

estimated_species_table <- tibble::tibble(
  tax_id = estimated_bacteria,
  species = map_tax_ids(estimated_bacteria, newNAMS),
  abundance = as.numeric(estimated_abundance[estimated_bacteria])
) |>
  arrange(desc(abundance))

knitr::kable(
  head(estimated_species_table, 15),
  digits = 4,
  caption = paste0(
    "Most abundant bacterial species in the estimated profile (n = ",
    nrow(estimated_species_table), ")."
  )
)
```

| tax_id  | species                              | abundance |
|:--------|:-------------------------------------|----------:|
| 411470  | Ruminococcus gnavus                  |   75.0397 |
| 537937  | Bifidobacterium longum               |    5.1990 |
| 347253  | Streptococcus salivarius             |    2.1921 |
| 411476  | Bacteroides ovatus                   |    2.0175 |
| 411460  | Ruminococcus torques                 |    1.4320 |
| 411477  | Parabacteroides merdae               |    1.0752 |
| 657317  | Eubacterium rectale                  |    1.0232 |
| 1203611 | Alistipes onderdonkii                |    0.9319 |
| 563192  | Bilophila wadsworthia                |    0.9092 |
| 999410  | Clostridium clostridioforme          |    0.8760 |
| 562982  | Gemella morbillorum                  |    0.8207 |
| 657322  | Faecalibacterium prausnitzii         |    0.8189 |
| 411462  | Dorea longicatena                    |    0.7797 |
| 658088  | Lachnospiraceae bacterium 9 1 43BFAA |    0.7182 |
| 326425  | Lactobacillus helveticus CNRZ32      |    0.6906 |

Most abundant bacterial species in the estimated profile (n = 32).

## Build KO profile and evaluate module activity

``` r
estimated_profile <- build_individual_ko_profile(
  ko_by_spe = kosbyspe,
  bacteria_present = estimated_bacteria,
  build_support_table = FALSE
)

estimated_module_activity <- evaluate_all_modules_for_individual_basic(
  profile = estimated_profile,
  module_cache = module_cache,
  module_topology_df = module_topology_df
)

est_module_df <- module_topology_df |>
  left_join(
    estimated_module_activity$summary,
    by = intersect(
      names(module_topology_df),
      names(estimated_module_activity$summary)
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
  estimated_species_table |>
    select(tax_id, abundance_estimated = abundance),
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
      c(abundance_start, abundance_estimated, abundance_reference),
      ~ tidyr::replace_na(.x, 0)
    ),
    present_start = abundance_start > 0,
    present_estimated = abundance_estimated > 0,
    present_reference = abundance_reference > 0,
    maximum_abundance = pmax(
      abundance_start,
      abundance_estimated,
      abundance_reference,
      na.rm = TRUE
    )
  ) |>
  arrange(desc(maximum_abundance), species) |>
  select(
    tax_id, species,
    abundance_start, abundance_estimated, abundance_reference,
    present_start, present_estimated, present_reference
  )

knitr::kable(
  head(triplet_species_table, 25),
  digits = 4,
  caption = "Bacterial composition across the selected healthy–estimated–reference triplet."
)
```

| tax_id | species | abundance_start | abundance_estimated | abundance_reference | present_start | present_estimated | present_reference |
|:---|:---|---:|---:|---:|:---|:---|:---|
| 411470 | Ruminococcus gnavus | 0.6679 | 75.0397 | 73.4433 | TRUE | TRUE | TRUE |
| 411477 | Parabacteroides merdae | 48.9279 | 1.0752 | 0.0000 | TRUE | TRUE | FALSE |
| 411476 | Bacteroides ovatus | 25.0037 | 2.0175 | 0.0000 | TRUE | TRUE | FALSE |
| 411460 | Ruminococcus torques | 6.2248 | 1.4320 | 0.7651 | TRUE | TRUE | TRUE |
| 537937 | Bifidobacterium longum | 0.0211 | 5.1990 | 4.7582 | TRUE | TRUE | TRUE |
| 536231 | Roseburia intestinalis | 4.3154 | 0.0000 | 0.0000 | TRUE | FALSE | FALSE |
| 622312 | Roseburia inulinivorans | 2.9865 | 0.5195 | 0.3271 | TRUE | TRUE | TRUE |
| 1203611 | Alistipes onderdonkii | 2.7206 | 0.9319 | 0.0000 | TRUE | TRUE | FALSE |
| 649757 | Lachnospiraceae bacterium 8 1 57FAA | 2.6652 | 0.0000 | 0.0000 | TRUE | FALSE | FALSE |
| 457424 | Bacteroides fragilis | 0.0000 | 0.0000 | 2.6470 | FALSE | FALSE | TRUE |
| 411903 | Collinsella aerofaciens | 0.0000 | 0.0000 | 2.4529 | FALSE | FALSE | TRUE |
| 264199 | Streptococcus thermophilus | 0.0000 | 0.0000 | 2.3512 | FALSE | FALSE | TRUE |
| 347253 | Streptococcus salivarius | 0.0215 | 2.1921 | 0.0000 | TRUE | TRUE | FALSE |
| 762966 | Parasutterella excrementihominis | 1.9685 | 0.0000 | 0.0000 | TRUE | FALSE | FALSE |
| 500632 | Clostridium nexile | 0.0000 | 0.0000 | 1.4644 | FALSE | FALSE | TRUE |
| 411461 | Dorea formicigenerans | 0.0000 | 0.0000 | 1.4486 | FALSE | FALSE | TRUE |
| 1547 | Clostridium ramosum | 1.4096 | 0.1704 | 0.0176 | TRUE | TRUE | TRUE |
| 469606 | Fusobacterium nucleatum | 0.0000 | 0.0000 | 1.0447 | FALSE | FALSE | TRUE |
| 657317 | Eubacterium rectale | 0.0013 | 1.0232 | 0.0000 | TRUE | TRUE | FALSE |
| 411901 | Bacteroides caccae | 0.0000 | 0.0000 | 0.9751 | FALSE | FALSE | TRUE |
| 469610 | Burkholderiales bacterium 1 1 47 | 0.9225 | 0.5600 | 0.0000 | TRUE | TRUE | FALSE |
| 563192 | Bilophila wadsworthia | 0.1570 | 0.9092 | 0.0000 | TRUE | TRUE | FALSE |
| 537012 | Bacteroides cellulosilyticus | 0.0000 | 0.0000 | 0.8784 | FALSE | FALSE | TRUE |
| 999410 | Clostridium clostridioforme | 0.2664 | 0.8760 | 0.0000 | TRUE | TRUE | FALSE |
| 562982 | Gemella morbillorum | 0.0000 | 0.8207 | 0.3463 | FALSE | TRUE | TRUE |

Bacterial composition across the selected healthy–estimated–reference
triplet.

## Interactive bacterial composition table

``` r
if (knitr::is_html_output()) {
  DT::datatable(
    triplet_species_table,
    rownames = FALSE,
    filter = "top",
    extensions = "Buttons",
    options = list(
      scrollX = TRUE,
      pageLength = 20,
      autoWidth = TRUE,
      dom = "Bfrtip",
      buttons = c("copy", "csv")
    ),
    caption = "Bacterial composition across hea27, the estimated profile, and pat6"
  )
}
```

# Compare the three module activity profiles

## Overall activity counts

``` r
module_activity_overview <- tibble::tibble(
  profile = c(
    "Healthy start: hea27",
    "Estimated: hea27 to pat6",
    "CRC reference: pat6"
  ),
  n_modules = c(
    nrow(start_module_df),
    nrow(est_module_df),
    nrow(ref_module_df)
  ),
  n_active = c(
    sum(start_module_df$is_active, na.rm = TRUE),
    sum(est_module_df$is_active, na.rm = TRUE),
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

| profile                  | n_modules | n_active | n_inactive | fraction_active |
|:-------------------------|----------:|---------:|-----------:|----------------:|
| Healthy start: hea27     |       494 |       64 |        430 |           0.130 |
| Estimated: hea27 to pat6 |       494 |       76 |        418 |           0.154 |
| CRC reference: pat6      |       494 |       80 |        414 |           0.162 |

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

## Interactive full tables

The interactive tables below are available only in the HTML version of
the report. The GitHub Markdown version contains the static previews
shown above.

``` r
if (knitr::is_html_output()) {
  
  DT::datatable(
    display_table,
    rownames = FALSE,
    filter = "top",
    extensions = "Buttons",
    options = list(
      scrollX = TRUE,
      pageLength = 15,
      autoWidth = TRUE,
      dom = "Bfrtip",
      buttons = c("copy", "csv")
    ),
    caption = "KEGG module activity: display variables"
  )
  
}
```

``` r
if (knitr::is_html_output()) {
  
  DT::datatable(
    diagnostic_table,
    rownames = FALSE,
    filter = "top",
    extensions = "Buttons",
    options = list(
      scrollX = TRUE,
      pageLength = 15,
      autoWidth = TRUE,
      dom = "Bfrtip",
      buttons = c("copy", "csv")
    ),
    caption = "KEGG module activity: diagnostic variables"
  )
  
}
```

# Triplet trajectory analysis

The triplet analysis compares only the binary `is_active` status from
the three module activity tables. Each module is assigned to one of the
eight possible Start–Estimated–Reference activity patterns.

``` r
triplet_df <- triplet_module_analysis(
  pair_id = pair_id,
  start_module_df = start_module_df,
  est_module_df = est_module_df,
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

| trajectory               | n_modules | fraction_modules |
|:-------------------------|----------:|-----------------:|
| inactive_all             |       400 |            0.810 |
| active_all               |        58 |            0.117 |
| ref_exclusive            |        15 |            0.030 |
| gained_only_in_estimated |        11 |            0.022 |
| gained_toward_ref        |         4 |            0.008 |
| lost_only_in_estimated   |         3 |            0.006 |
| healthy_specific_stable  |         3 |            0.006 |
| lost_toward_ref          |         0 |            0.000 |
| other                    |         0 |            0.000 |

## Extract biologically relevant trajectory groups

``` r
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
```

### Modules gained toward the reference

``` r
kable(gained_toward_reference)
```

| module_id | module_name                                                |
|:----------|:-----------------------------------------------------------|
| M00001    | Glycolysis (Embden-Meyerhof pathway), glucose =\> pyruvate |
| M00082    | Fatty acid biosynthesis, initiation                        |
| M00083    | Fatty acid biosynthesis, elongation                        |
| M01015    | GDP-Man biosynthesis, Man =\> GDP-Man                      |

### Modules lost toward the reference

``` r
kable(lost_toward_reference)
```

| module_id | module_name |
|:----------|:------------|

### Reference gains not recovered in the estimate

``` r
kable(unrecovered_gains)
```

| module_id | module_name |
|:---|:---|
| M00087 | beta-Oxidation |
| M00136 | GABA biosynthesis, prokaryotes, putrescine =\> GABA |
| M00555 | Betaine biosynthesis, choline =\> betaine |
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
| M01022 | dTDP-6-deoxy-L-Tal biosynthesis, Glc-1P =\> dTDP-6-deoxy-L-Tal |
| M01025 | dTDP-D-Fuc4NAc biosynthesis, Glc-1P =\> dTDP-D-Fuc4NAc |

### Reference losses not recovered in the estimate

``` r
kable(unrecovered_losses)
```

| module_id | module_name                         |
|:----------|:------------------------------------|
| M00086    | beta-Oxidation, acyl-CoA synthesis  |
| M00141    | C1-unit interconversion, eukaryotes |
| M00972    | Proline metabolism                  |

# Visualisation

## Module activity heatmap

The heatmap excludes modules classified as `inactive_all`. Rows are
split by trajectory class and columns represent Start, Estimated, and
Reference activity.

``` r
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
```

After the code has been executed, the generated PDF can be linked in the
document if required:

``` markdown
[Open the triplet heatmap](results/individual_triplet/hea27_pat6/hea27_pat6_modules_activity_heatmap.pdf)
```

## Alluvial plot

``` r
alluvial_plot <- plot_alluvial_triplets(
  triplet_df
)

alluvial_plot
```

![](sis-kegg-module-individual-example-hea27-pat6-with-species-names_files/figure-commonmark/alluvial-triplet-1.png)

## Save the alluvial plot

``` r
ggplot2::ggsave(
  filename = file.path(
    output_dir,
    paste0(pair_id, "_module_trajectory_alluvial.pdf")
  ),
  plot = alluvial_plot,
  width = 9,
  height = 6
)
```

## Visualisation of one selected KEGG module

``` r
module_id_to_plot <- triplet_df |>
  dplyr::filter(trajectory == "gained_toward_ref") |>
  dplyr::slice(4) |>
  dplyr::pull(module_id)

mc_plot <- module_cache[[module_id_to_plot]]

healthy_res <- healthy_module_activity$module_results[[module_id_to_plot]]
estimated_res <- estimated_module_activity$module_results[[module_id_to_plot]]
reference_res <- reference_module_activity$module_results[[module_id_to_plot]]

rename_support_matrix <- function(profile, newNAMS) {

  if (is.null(profile$support_mat)) {
    stop(
      "The profile does not contain support_mat. ",
      "Use build_support_table = TRUE."
    )
  }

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

estimated_profile_plot <- rename_support_matrix(
  estimated_profile,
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
  x_scale = 1.15,
  y_scale = 1.40
)
```

### Healthy start: hea27

<div class="column-screen">

``` r
plot_module_overlay(
  mc = mc_plot,
  res_reach = healthy_res,
  layout_mat = shared_layout,
  compound_size = 22,
  reaction_size = 16,
  compound_label_cex = 1.05,
  reaction_label_cex = 0.90,
  reaction_label_dist = 1.30,
  curved = 0.12,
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
```

<img
src="sis-kegg-module-individual-example-hea27-pat6-with-species-names_files/figure-commonmark/module-overlay-healthy-1.png"
style="width:100.0%" data-fig-align="center" />

</div>

### Estimated profile: hea27 → pat6

<div class="column-screen">

``` r
plot_module_overlay(
  mc = mc_plot,
  res_reach = estimated_res,
  layout_mat = shared_layout,
  compound_size = 22,
  reaction_size = 16,
  compound_label_cex = 1.05,
  reaction_label_cex = 0.90,
  reaction_label_dist = 1.30,
  curved = 0.12,
  show_ko_labels = TRUE,
  show_bacteria_lines = TRUE,
  profile = estimated_profile_plot,
  ko_list = names(estimated_profile_plot$ko_present),
  max_bacteria_shown = 3,
  show_legends = TRUE
)

title(
  main = paste0(
    module_id_to_plot,
    " — Estimated profile: hea27 to pat6"
  ),
  cex.main = 1.5
)
```

<img
src="sis-kegg-module-individual-example-hea27-pat6-with-species-names_files/figure-commonmark/module-overlay-estimated-1.png"
style="width:100.0%" data-fig-align="center" />

</div>

### CRC reference: pat6

<div class="column-screen">

``` r
plot_module_overlay(
  mc = mc_plot,
  res_reach = reference_res,
  layout_mat = shared_layout,
  compound_size = 22,
  reaction_size = 16,
  compound_label_cex = 1.05,
  reaction_label_cex = 0.90,
  reaction_label_dist = 1.30,
  curved = 0.12,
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
```

<img
src="sis-kegg-module-individual-example-hea27-pat6-with-species-names_files/figure-commonmark/module-overlay-reference-1.png"
style="width:100.0%" data-fig-align="center" />

</div>

## Reaction-level interpretation of the selected module

The table below summarises how individual reactions changed between the
healthy starting profile and the estimated profile. It distinguishes
between KO changes that directly enabled or disabled a reaction,
additional KO support gained or lost in reactions that were already
enabled, and reactions that entered or left a complete route because of
upstream changes.

``` r
transition_table <- build_module_transition_table(
  mc = mc_plot,
  start_result = healthy_res,
  estimated_result = estimated_res,
  reference_result = reference_res,
  start_profile = healthy_profile_plot,
  estimated_profile = estimated_profile_plot,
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
| R01326 | disabled_to_enabled | entered_complete_route | K00844 |  | K00844: Saccharomyces boulardii (nom. Inval.) |  |  | The reaction changed from KO-disabled to KO-enabled following gain of K00844. The reaction entered a complete route following upstream changes. |
| R01818 | remained_enabled | entered_complete_route |  | K17497 |  | K17497: Saccharomyces boulardii (nom. Inval.) | R01326 | The reaction was already KO-enabled, but Estimated gained additional KO support: K17497. The reaction entered a complete route downstream of reaction(s) directly enabled by KO gain: R01326. |
| R00885 | remained_enabled | entered_complete_route |  |  |  |  | R01326 | The reaction entered a complete route downstream of reaction(s) directly enabled by KO gain: R01326. |

``` r
cat("\n```\n")
```

    }

### Interactive full table

The interactive version is available in the HTML report.

``` r
if (knitr::is_html_output()) {

  DT::datatable(
    transition_table,
    rownames = FALSE,
    filter = "top",
    extensions = "Buttons",
    options = list(
      scrollX = TRUE,
      pageLength = 20,
      autoWidth = TRUE,
      dom = "Bfrtip",
      buttons = c(
        "copy",
        "csv"
      )
    ),
    caption = paste0(
      "Complete reaction-level transition table for ",
      module_id_to_plot
    )
  )
}
```

# Save reproducibility outputs

``` r
saveRDS(
  start_module_df,
  file.path(output_dir, "start_module_df.rds")
)

saveRDS(
  est_module_df,
  file.path(output_dir, "est_module_df.rds")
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
```

# Interpretation

The three module activity profiles describe:

- metabolic capabilities present in the healthy starting community;
- metabolic capabilities predicted for the deconvolved community;
- metabolic capabilities observed in the CRC reference community.

The triplet trajectory classes distinguish between:

- stable module activity shared across profiles;
- module gains or losses that move the estimate toward the reference;
- transient changes introduced only in the estimate;
- biologically expected reference differences that were not recovered.

For this individual example, interpretation should focus primarily on
the identity and biological roles of modules in:

- `gained_toward_ref`;
- `lost_toward_ref`;
- `ref_exclusive`;
- `healthy_specific_stable`.

# Session information

``` r
sessionInfo()
```

    R version 4.5.2 (2025-10-31)
    Platform: x86_64-pc-linux-gnu
    Running under: Manjaro Linux

    Matrix products: default
    BLAS/LAPACK: /usr/lib/libopenblas.so.0.3;  LAPACK version 3.12.0

    locale:
     [1] LC_CTYPE=en_US.UTF-8       LC_NUMERIC=C              
     [3] LC_TIME=en_US.UTF-8        LC_COLLATE=en_US.UTF-8    
     [5] LC_MONETARY=en_US.UTF-8    LC_MESSAGES=en_US.UTF-8   
     [7] LC_PAPER=en_US.UTF-8       LC_NAME=C                 
     [9] LC_ADDRESS=C               LC_TELEPHONE=C            
    [11] LC_MEASUREMENT=en_US.UTF-8 LC_IDENTIFICATION=C       

    time zone: Europe/Prague
    tzcode source: system (glibc)

    attached base packages:
    [1] grid      stats     graphics  grDevices utils     datasets  methods  
    [8] base     

    other attached packages:
    [1] ggalluvial_0.12.6     ggplot2_4.0.3         stringr_1.6.0        
    [4] ComplexHeatmap_2.26.0 igraph_2.2.1          knitr_1.51           
    [7] dplyr_1.2.1          

    loaded via a namespace (and not attached):
     [1] gtable_0.3.6        circlize_0.4.17     shape_1.4.6.1      
     [4] rjson_0.2.23        xfun_0.56           GlobalOptions_0.1.3
     [7] tzdb_0.5.0          vctrs_0.7.1         tools_4.5.2        
    [10] generics_0.1.4      stats4_4.5.2        parallel_4.5.2     
    [13] tibble_3.3.1        cluster_2.1.8.1     pkgconfig_2.0.3    
    [16] RColorBrewer_1.1-3  S7_0.2.1            S4Vectors_0.48.0   
    [19] lifecycle_1.0.5     compiler_4.5.2      farver_2.1.2       
    [22] textshaping_1.0.4   codetools_0.2-20    clue_0.3-66        
    [25] htmltools_0.5.9     yaml_2.3.12         pillar_1.11.1      
    [28] crayon_1.5.3        tidyr_1.3.2         magick_2.9.1       
    [31] iterators_1.0.14    foreach_1.5.2       tidyselect_1.2.1   
    [34] digest_0.6.39       stringi_1.8.7       purrr_1.2.1        
    [37] pander_0.6.6        labeling_0.4.3      fastmap_1.2.0      
    [40] colorspace_2.1-2    cli_3.6.6           magrittr_2.0.4     
    [43] readr_2.1.6         withr_3.0.2         scales_1.4.0       
    [46] bit64_4.6.0-1       rmarkdown_2.30      matrixStats_1.5.0  
    [49] bit_4.6.0           otel_0.2.0          ragg_1.5.0         
    [52] png_0.1-8           GetoptLong_1.1.0    hms_1.1.4          
    [55] evaluate_1.0.5      IRanges_2.44.0      doParallel_1.0.17  
    [58] rlang_1.2.0         Rcpp_1.1.1          glue_1.8.0         
    [61] BiocGenerics_0.56.0 rstudioapi_0.18.0   vroom_1.7.0        
    [64] jsonlite_2.0.0      R6_2.6.1            systemfonts_1.3.1  
