# Cohort level: multi-omics factor analysis (2/2) — results and figures


- [Purpose](#purpose)
- [Workflow overview](#workflow-overview)
- [Inputs](#inputs)
- [Outputs](#outputs)
- [Assumptions](#assumptions)
- [Methodological decisions](#methodological-decisions)
- [Analysis](#analysis)
  - [Setup](#setup)
  - [The locked model](#the-locked-model)
  - [Name dictionaries](#name-dictionaries)
  - [Metadata](#metadata)
  - [Variance explained](#variance-explained)
  - [Drivers: metabolite–bacterium
    features](#drivers-metabolitebacterium-features)
  - [Routes: clustering of
    trajectories](#routes-clustering-of-trajectories)
  - [Multi-panel figure](#multi-panel-figure)
  - [Factors and metadata](#factors-and-metadata)
- [Interpretation](#interpretation)
- [Session information](#session-information)
- [References](#references)

# Purpose

> **Objective.** Interpret the MOFA model locked by `01_mofa_model.qmd`:
> how much variation each factor explains in the trajectory and
> convergence views, which metabolite–bacterium combinations drive each
> factor, how the trajectories group into routes, and how factors relate
> to the characteristics of the attractor patients and of the healthy
> individuals.
>
> This document trains nothing: it only reads the locked bundle, so it
> renders in seconds and does not need the Python MOFA backend.

# Workflow overview

``` mermaid
flowchart TD
    A["Locked bundle<br>mofa_lock_RUN_TAG.rds"]
    B["Metadata of attractors<br>and healthy origins"]
    C["Variance explained<br>factor classes"]
    D["Drivers: weights of<br>metabolite–bacterium features"]
    E["Routes: clustering of<br>trajectories on factor scores"]
    F["Multi-panel figure<br>heatmaps + UMAP + driver matrix"]
    G["Factor–metadata associations"]

    A --> C --> D --> F
    A --> B --> E --> F
    B --> G
    A --> E
```

# Inputs

| Input | File / object | Description |
|----|----|----|
| Locked bundle | `data/mofa_lock_<RUN_TAG>.rds` | Final model, scaled views, pairs (`best_per_hea`), Δw, manifest |
| Cohort metadata | `data/wirbel_meta.csv` | One row per individual (`hea*`, `pat*`) |
| Name dictionaries | taxon id → species, KEGG id → compound | Human-readable labels |
| Metadata builder | `src/mofa_dGRNLR_build_metadata_optimal.v2.R` | One row per pair, describing the attractor patient |

# Outputs

| Output | Type | Description |
|----|----|----|
| `*_variance_explained.csv` | table | Variance explained per factor and view (%) |
| `*_drivers_features.csv` | table | Top features per factor and view, with names and weights |
| `*_drivers_bacteria.csv` | table | Same drivers aggregated per bacterium |
| `*_factor_scores.csv` | table | Factor score of each trajectory, with route and metadata |
| `*_loadings_<view>.pdf` | figure | Top weights per factor |
| `*_multipanel_k<HC_K>.pdf` | figure | Heatmaps, UMAP and metabolite × bacterium matrix |

# Assumptions

> [!NOTE]
>
> - `01_mofa_model.qmd` has been rendered and the bundle exists for
>   `RUN_TAG`.
> - The name dictionaries map **id → name** (not the inverse).

# Methodological decisions

- **Views.** *Trajectory* = hat − start; *convergence* = hat − ref (the
  deconvolution residual). Both were scaled to unit standard deviation
  before training, so weights are comparable between views.
- **Drivers.** The drivers of a factor are the features with the largest
  absolute weights. Within one bacterium, the compound features are
  scaled copies of each other (they differ by a stoichiometric
  constant), so drivers are also reported per bacterium.
- **Factor classes.** A factor is *trajectory-driven* or
  *convergence-driven* when more than 65 % of its variance explained
  comes from that view, *mixed* otherwise, and *weak* when it explains
  less than 1 % in both views.
- **Routes.** Trajectories are clustered on their factor scores (Ward
  linkage on correlation distance, 1 − Pearson).
- **Associations.** Attractor characteristics take one value per
  attractor patient, repeated over its trajectories, so their effective
  sample size is the number of attractors, not the number of
  trajectories. All tests are descriptive.

# Analysis

## Setup

``` r
# ── Paths ────────────────────────────────────────────────────────────────────
PROJECT_ROOT <- path.expand("~/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project")
SRC_DIR      <- file.path(PROJECT_ROOT, "src")
DATA_DIR     <- file.path(PROJECT_ROOT, "data")
FIG_DIR      <- file.path(PROJECT_ROOT, "figures")
METADATA     <- file.path(DATA_DIR, "wirbel_meta.csv")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

# Name dictionaries (id -> name). Adjust the file names to yours.
DICT_TAXA_FILE <- file.path(DATA_DIR, "newNAMS_updated_inv.rda")        # contains newNAMS_updated
DICT_CHEM_FILE <- file.path(DATA_DIR, "CHEMnamsKEGGCMPD_inv_new.rda")   # contains CHEMnamsKEGGCMPD_new

# ── Run to load ──────────────────────────────────────────────────────────────
RUN_TAG <- "5Oct2026"

# ── Parameters ───────────────────────────────────────────────────────────────
VIEW_TRAJ    <- "hat_minus_start"   # trajectory: start -> estimate
VIEW_CNVRGNZ <- "hat_minus_ref"     # convergence: estimate vs reference
HC_K         <- 7                   # number of routes
N_TOP        <- 55                  # drivers kept per factor and view
N_SHOW       <- 10                  # drivers shown in the printed tables
N_PLOT       <- 15                  # drivers shown in the loading plots
WEAK_R2      <- 1                   # % variance below which a factor is weak

library(MOFA2)
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(ggrepel)
library(RColorBrewer)
library(ComplexHeatmap)
library(circlize)
library(grid)
library(umap)
library(knitr)

source(file.path(SRC_DIR, "mofa_dGRNLR_build_metadata_optimal.v2.R"))

OUT_PREFIX <- file.path(FIG_DIR, paste0("mofa_dgrnlr_", RUN_TAG))
```

## The locked model

``` r
lock <- readRDS(file.path(DATA_DIR, sprintf("mofa_lock_%s.rds", RUN_TAG)))

mofa_model <- lock$final_model
manifest   <- lock$manifest

# The views used here must be the views of the locked model
stopifnot(all(c(VIEW_TRAJ, VIEW_CNVRGNZ) %in% views_names(mofa_model)))

factors_matrix <- get_factors(mofa_model)[[1]]   # trajectories × factors
samples        <- rownames(factors_matrix)       # the order every panel follows
FACTOR_NAMES   <- colnames(factors_matrix)
N_FACT         <- length(FACTOR_NAMES)

stopifnot(identical(samples, manifest$samples),
          identical(rownames(lock$delta_w), samples))

cat(sprintf("Run %s | configuration: %s | %d factors | %d trajectories | created %s\n",
            manifest$run_tag, names(manifest$configuration), N_FACT,
            length(samples), format(manifest$created, "%Y-%m-%d")))
```

    Run 5Oct2026 | configuration: hat-ref + hat-start | 5 factors | 32 trajectories | created 2026-10-05

## Name dictionaries

``` r
load(DICT_TAXA_FILE)
load(DICT_CHEM_FILE)
newNAMS          <- newNAMS_updated        # taxon id -> species
CHEMnamsKEGGCMPD <- CHEMnamsKEGGCMPD_new   # KEGG id  -> compound

# Feature names are dGRNLR_<KEGG>_<taxon>. MOFA appends _<view> to features
# present in both views; this suffix is removed before parsing.
SUFFIX_RX  <- "_(hat_minus_start|ref_minus_start|hat_minus_ref)$"
feat_clean <- sub(SUFFIX_RX, "", unlist(features_names(mofa_model)))
kegg_all   <- unique(sub("^dGRNLR_([^_]+)_.*$", "\\1", feat_clean))
taxa_all   <- unique(sub("^dGRNLR_[^_]+_(.+)$", "\\1", feat_clean))

# Share of the model's ids that get a readable name (should be close to 1)
round(c(taxa_named = mean(taxa_all %in% names(newNAMS)),
        kegg_named = mean(kegg_all %in% names(CHEMnamsKEGGCMPD))), 3)
```

    taxa_named kegg_named 
         1.000      0.962 

## Metadata

Each trajectory is described by its **attractor** patient (age, sex,
BMI, tumour stage) and, with the prefix `hea_`, by its healthy origin.

``` r
metadata <- build_mofa_metadata_optimal_trajectories(
  indiStringPairs = samples,
  wirbel_csv_path = METADATA,
  attractor       = "pat",
  pred_err_table  = lock$best_per_hea,
  extra_cols      = NULL
)
```

    Direction: hea -> pat (attractor = pat)
    Pairs: 32   distinct origins: 32   distinct attractors: 9
    Prediction error range: 0.000872 -- 0.015743

    === Metadata summary ===
    Rows (pairs): 32   Columns: 15
    Attractor (pat) columns: age, age_category, gender, BMI

    CRC stage of the patient of each pair:

      i  ii iii  iv 
      2  20   5   5 

    Attractor reuse (trajectories landing on the same attractor):

     pat1  pat8 pat10  pat9  pat6 pat11 pat13 pat17 pat18 
        8     6     5     5     3     2     1     1     1 

    Prediction error summary:
         Min.   1st Qu.    Median      Mean   3rd Qu.      Max. 
    0.0008724 0.0030581 0.0046795 0.0052544 0.0069535 0.0157430 

    No NAs detected.

``` r
# Characteristics of the healthy origin of each trajectory
wb <- readr::read_csv(METADATA, col_types = readr::cols(.default = "c"),
                      show_col_types = FALSE, name_repair = "minimal")
names(wb)[1] <- "healthy_id"
wb_hea <- wb %>%
  filter(grepl("^hea", healthy_id)) %>%
  mutate(age = as.numeric(age), BMI = as.numeric(BMI)) %>%
  select(healthy_id, hea_age = age, hea_gender = gender, hea_BMI = BMI)

metadata <- left_join(metadata, wb_hea, by = "healthy_id")
stopifnot(identical(metadata$sample, samples))

kable(head(metadata[, c("sample", "attractor_id", "pred_err", "CRC_stage",
                        "age", "gender", "BMI", "hea_age", "hea_gender", "hea_BMI")]),
      digits = 4)
```

| sample | attractor_id | pred_err | CRC_stage | age | gender | BMI | hea_age | hea_gender | hea_BMI |
|:---|:---|---:|:---|---:|:---|---:|---:|:---|---:|
| hea29_pat8 | pat8 | 0.0009 | ii | 79 | male | 22.4 | 28 | male | 24.6 |
| hea31_pat8 | pat8 | 0.0011 | ii | 79 | male | 22.4 | 37 | male | 24.5 |
| hea4_pat8 | pat8 | 0.0022 | ii | 79 | male | 22.4 | 50 | female | 23.4 |
| hea14_pat1 | pat1 | 0.0022 | ii | 63 | female | 25.8 | 41 | male | 23.8 |
| hea10_pat13 | pat13 | 0.0024 | i | 56 | female | 30.0 | 57 | female | 22.2 |
| hea1_pat17 | pat17 | 0.0025 | i | 60 | female | 21.9 | 74 | male | 22.9 |

## Variance explained

Variance explained is reported in percent, per factor and per view.

``` r
ve        <- get_variance_explained(mofa_model)
var_exp   <- ve$r2_per_factor[[1]][FACTOR_NAMES, , drop = FALSE]   # factors × views, %
total_var <- ve$r2_total[[1]]                                      # per view, %

classify_factor <- function(r2_row) {
  traj <- r2_row[[VIEW_TRAJ]]; conv <- r2_row[[VIEW_CNVRGNZ]]
  if (max(traj, conv) < WEAK_R2) return("weak")
  ratio <- traj / (traj + conv)
  if (ratio > 0.65) return("trajectory_driven")
  if (ratio < 0.35) return("convergence_driven")
  "mixed"
}
factor_classes      <- apply(var_exp, 1, classify_factor)
total_r2_per_factor <- rowSums(var_exp)

ve_table <- data.frame(factor = FACTOR_NAMES,
                       trajectory  = var_exp[, VIEW_TRAJ],
                       convergence = var_exp[, VIEW_CNVRGNZ],
                       total       = total_r2_per_factor,
                       class       = factor_classes)
kable(ve_table, digits = 2, row.names = FALSE,
      caption = "Variance explained (%) per factor and view")
```

| factor  | trajectory | convergence | total | class             |
|:--------|-----------:|------------:|------:|:------------------|
| Factor1 |      10.16 |       14.27 | 24.43 | mixed             |
| Factor2 |       6.49 |        1.18 |  7.66 | trajectory_driven |
| Factor3 |       2.03 |        3.72 |  5.75 | mixed             |
| Factor4 |       1.56 |        2.60 |  4.16 | mixed             |
| Factor5 |       2.07 |        1.75 |  3.82 | mixed             |

Variance explained (%) per factor and view

``` r
cat(sprintf("Total variance explained: trajectory %.1f %%, convergence %.1f %%\n",
            total_var[[VIEW_TRAJ]], total_var[[VIEW_CNVRGNZ]]))
```

    Total variance explained: trajectory 22.2 %, convergence 23.6 %

``` r
write.csv(ve_table, paste0(OUT_PREFIX, "_variance_explained.csv"), row.names = FALSE)

plot_variance_explained(mofa_model, x = "view", y = "factor")
```

![](cole_mofa_results_plots_dgrnlr_files/figure-commonmark/variance-explained-1.png)

## Drivers: metabolite–bacterium features

Each feature is one metabolite–bacterium combination. Its weight on a
factor says how strongly, and in which direction, the feature follows
that factor across trajectories.

``` r
weights_df <- get_weights(mofa_model, as.data.frame = TRUE) %>%
  as_tibble() %>%
  transmute(feature = sub(SUFFIX_RX, "", as.character(feature)),
            factor  = as.character(factor),
            view    = as.character(view),
            weight  = value) %>%
  mutate(kegg_id  = sub("^dGRNLR_([^_]+)_.*$", "\\1", feature),
         taxon_id = sub("^dGRNLR_[^_]+_(.+)$", "\\1", feature),
         compound = unname(CHEMnamsKEGGCMPD[kegg_id]),
         species  = unname(newNAMS[taxon_id]),
         label    = paste0(coalesce(species, taxon_id), " | ", coalesce(compound, kegg_id)))

# Parsing check: KEGG compound (C#####) or glycan (G#####) ids expected
stopifnot(all(grepl("^[CG][0-9]{5}$", weights_df$kegg_id)))

drivers <- weights_df %>%
  group_by(factor, view) %>%
  slice_max(abs(weight), n = N_TOP, with_ties = FALSE) %>%
  mutate(rank = row_number(), direction = ifelse(weight > 0, "+", "−")) %>%
  ungroup()

write.csv(drivers, paste0(OUT_PREFIX, "_drivers_features.csv"), row.names = FALSE)

# Top drivers of each factor in the trajectory view
for (fc in FACTOR_NAMES) {
  tab <- drivers %>%
    filter(factor == fc, view == VIEW_TRAJ, rank <= N_SHOW) %>%
    select(rank, species, compound, kegg_id, taxon_id, weight)
  print(kable(tab, digits = 3,
              caption = sprintf("%s (%s) — top %d trajectory drivers",
                                fc, factor_classes[[fc]], N_SHOW)))
}
```

    Table: Factor1 (mixed) — top 10 trajectory drivers

    | rank|species                              |compound                     |kegg_id |taxon_id | weight|
    |----:|:------------------------------------|:----------------------------|:-------|:--------|------:|
    |    1|Mediterraneibacter_gnavus_ATCC_29149 |Acetyl-CoA                   |C00024  |411470   |  -1.44|
    |    2|Mediterraneibacter_gnavus_ATCC_29149 |L-Aspartate                  |C00049  |411470   |  -1.44|
    |    3|Mediterraneibacter_gnavus_ATCC_29149 |CTP                          |C00063  |411470   |  -1.44|
    |    4|Mediterraneibacter_gnavus_ATCC_29149 |L-Cysteine                   |C00097  |411470   |  -1.44|
    |    5|Mediterraneibacter_gnavus_ATCC_29149 |D-Glyceraldehyde 3-phosphate |C00118  |411470   |  -1.44|
    |    6|Mediterraneibacter_gnavus_ATCC_29149 |dATP                         |C00131  |411470   |  -1.44|
    |    7|Mediterraneibacter_gnavus_ATCC_29149 |Chorismate                   |C00251  |411470   |  -1.44|
    |    8|Mediterraneibacter_gnavus_ATCC_29149 |dGTP                         |C00286  |411470   |  -1.44|
    |    9|Mediterraneibacter_gnavus_ATCC_29149 |dTTP                         |C00459  |411470   |  -1.44|
    |   10|Mediterraneibacter_gnavus_ATCC_29149 |Triphosphate                 |C00536  |411470   |   1.44|


    Table: Factor2 (trajectory_driven) — top 10 trajectory drivers

    | rank|species                         |compound                         |kegg_id |taxon_id | weight|
    |----:|:-------------------------------|:--------------------------------|:-------|:--------|------:|
    |    1|Bacteroides_eggerthii_DSM_20697 |Acetyl-CoA                       |C00024  |483216   | -1.834|
    |    2|Bacteroides_eggerthii_DSM_20697 |CMP                              |C00055  |483216   |  1.834|
    |    3|Bacteroides_eggerthii_DSM_20697 |Carboxylate                      |C00060  |483216   |  1.834|
    |    4|Bacteroides_eggerthii_DSM_20697 |Acyl-carrier protein             |C00229  |483216   |  1.834|
    |    5|Bacteroides_eggerthii_DSM_20697 |Guanine                          |C00242  |483216   |  1.834|
    |    6|Bacteroides_eggerthii_DSM_20697 |UDP-N-acetyl-alpha-D-glucosamine |C00043  |483216   | -1.572|
    |    7|Bacteroides_eggerthii_DSM_20697 |Succinyl-CoA                     |C00091  |483216   |  1.572|
    |    8|Bacteroides_eggerthii_DSM_20697 |sn-Glycerol 3-phosphate          |C00093  |483216   | -1.572|
    |    9|Bacteroides_eggerthii_DSM_20697 |Nicotinamide                     |C00153  |483216   |  1.572|
    |   10|Bacteroides_eggerthii_DSM_20697 |Fatty acid                       |C00162  |483216   |  1.572|


    Table: Factor3 (mixed) — top 10 trajectory drivers

    | rank|species                         |compound                         |kegg_id |taxon_id | weight|
    |----:|:-------------------------------|:--------------------------------|:-------|:--------|------:|
    |    1|Bacteroides_eggerthii_DSM_20697 |Acetyl-CoA                       |C00024  |483216   | -1.055|
    |    2|Bacteroides_eggerthii_DSM_20697 |CMP                              |C00055  |483216   |  1.055|
    |    3|Bacteroides_eggerthii_DSM_20697 |Carboxylate                      |C00060  |483216   |  1.055|
    |    4|Bacteroides_eggerthii_DSM_20697 |Acyl-carrier protein             |C00229  |483216   |  1.055|
    |    5|Bacteroides_eggerthii_DSM_20697 |Guanine                          |C00242  |483216   |  1.055|
    |    6|Bacteroides_eggerthii_DSM_20697 |UDP-N-acetyl-alpha-D-glucosamine |C00043  |483216   | -0.904|
    |    7|Bacteroides_eggerthii_DSM_20697 |Succinyl-CoA                     |C00091  |483216   |  0.904|
    |    8|Bacteroides_eggerthii_DSM_20697 |sn-Glycerol 3-phosphate          |C00093  |483216   | -0.904|
    |    9|Bacteroides_eggerthii_DSM_20697 |Nicotinamide                     |C00153  |483216   |  0.904|
    |   10|Bacteroides_eggerthii_DSM_20697 |Fatty acid                       |C00162  |483216   |  0.904|


    Table: Factor4 (mixed) — top 10 trajectory drivers

    | rank|species                      |compound                    |kegg_id |taxon_id | weight|
    |----:|:----------------------------|:---------------------------|:-------|:--------|------:|
    |    1|Agathobacter_rectalis_M104/1 |Anthranilate                |C00108  |657317   |  1.335|
    |    2|Agathobacter_rectalis_M104/1 |dATP                        |C00131  |657317   | -1.335|
    |    3|Agathobacter_rectalis_M104/1 |myo-Inositol                |C00137  |657317   |  1.335|
    |    4|Agathobacter_rectalis_M104/1 |Adenosine                   |C00212  |657317   | -1.335|
    |    5|Agathobacter_rectalis_M104/1 |Acyl-carrier protein        |C00229  |657317   |  1.335|
    |    6|Agathobacter_rectalis_M104/1 |10-Formyltetrahydrofolate   |C00234  |657317   | -1.335|
    |    7|Agathobacter_rectalis_M104/1 |dGTP                        |C00286  |657317   | -1.335|
    |    8|Agathobacter_rectalis_M104/1 |dTTP                        |C00459  |657317   | -1.335|
    |    9|Agathobacter_rectalis_M104/1 |sn-Glycero-3-phosphocholine |C00670  |657317   |  1.335|
    |   10|Agathobacter_rectalis_M104/1 |(S)-Methylmalonyl-CoA       |C00683  |657317   | -1.335|


    Table: Factor5 (mixed) — top 10 trajectory drivers

    | rank|species                           |compound                         |kegg_id |taxon_id | weight|
    |----:|:---------------------------------|:--------------------------------|:-------|:--------|------:|
    |    1|Parabacteroides_merdae_ATCC_43184 |Acetyl-CoA                       |C00024  |411477   |  2.161|
    |    2|Parabacteroides_merdae_ATCC_43184 |UDP-glucose                      |C00029  |411477   |  2.161|
    |    3|Parabacteroides_merdae_ATCC_43184 |2-Deoxy-D-ribose 1-phosphate     |C00672  |411477   | -2.161|
    |    4|Parabacteroides_merdae_ATCC_43184 |Oxidized [2Fe-2S] ferredoxin     |C22151  |411477   | -1.981|
    |    5|Parabacteroides_merdae_ATCC_43184 |UDP-N-acetyl-alpha-D-glucosamine |C00043  |411477   |  1.800|
    |    6|Parabacteroides_merdae_ATCC_43184 |Isopentenyl diphosphate          |C00129  |411477   |  1.800|
    |    7|Parabacteroides_merdae_ATCC_43184 |Glutathione                      |C00051  |411477   | -1.620|
    |    8|Parabacteroides_merdae_ATCC_43184 |CMP                              |C00055  |411477   | -1.620|
    |    9|Parabacteroides_merdae_ATCC_43184 |L-Serine                         |C00065  |411477   |  1.620|
    |   10|Parabacteroides_merdae_ATCC_43184 |D-Glucose 1-phosphate            |C00103  |411477   | -1.620|

### Drivers per bacterium

Because the compound features of one bacterium move together, the
bacterium is the natural unit of a driver; the compounds listed are its
metabolic partners among the top features.

``` r
drivers_bact <- drivers %>%
  group_by(factor, view, taxon_id) %>%
  summarise(species        = coalesce(first(species), first(taxon_id)),
            n_features     = n(),
            max_abs_weight = max(abs(weight)),
            best_rank      = min(rank),
            compounds      = paste(head(coalesce(compound, kegg_id), 6), collapse = "; "),
            .groups = "drop") %>%
  arrange(factor, view, best_rank)

write.csv(drivers_bact, paste0(OUT_PREFIX, "_drivers_bacteria.csv"), row.names = FALSE)

for (fc in FACTOR_NAMES) {
  tab <- drivers_bact %>%
    filter(factor == fc, view == VIEW_TRAJ) %>%
    select(species, n_features, max_abs_weight, best_rank, compounds)
  print(kable(tab, digits = 3,
              caption = sprintf("%s — bacteria among the top %d trajectory drivers", fc, N_TOP)))
}
```

    Table: Factor1 — bacteria among the top 55 trajectory drivers

    |species                              | n_features| max_abs_weight| best_rank|compounds                                                                    |
    |:------------------------------------|----------:|--------------:|---------:|:----------------------------------------------------------------------------|
    |Mediterraneibacter_gnavus_ATCC_29149 |         55|           1.44|         1|Acetyl-CoA; L-Aspartate; CTP; L-Cysteine; D-Glyceraldehyde 3-phosphate; dATP |


    Table: Factor2 — bacteria among the top 55 trajectory drivers

    |species                         | n_features| max_abs_weight| best_rank|compounds                                                                                     |
    |:-------------------------------|----------:|--------------:|---------:|:---------------------------------------------------------------------------------------------|
    |Bacteroides_eggerthii_DSM_20697 |         55|          1.834|         1|Acetyl-CoA; CMP; Carboxylate; Acyl-carrier protein; Guanine; UDP-N-acetyl-alpha-D-glucosamine |


    Table: Factor3 — bacteria among the top 55 trajectory drivers

    |species                         | n_features| max_abs_weight| best_rank|compounds                                                                                     |
    |:-------------------------------|----------:|--------------:|---------:|:---------------------------------------------------------------------------------------------|
    |Bacteroides_eggerthii_DSM_20697 |         37|          1.055|         1|Acetyl-CoA; CMP; Carboxylate; Acyl-carrier protein; Guanine; UDP-N-acetyl-alpha-D-glucosamine |
    |Agathobacter_rectalis_M104/1    |         18|          0.788|        22|Anthranilate; dATP; myo-Inositol; Adenosine; Acyl-carrier protein; 10-Formyltetrahydrofolate  |


    Table: Factor4 — bacteria among the top 55 trajectory drivers

    |species                      | n_features| max_abs_weight| best_rank|compounds                                                                                    |
    |:----------------------------|----------:|--------------:|---------:|:--------------------------------------------------------------------------------------------|
    |Agathobacter_rectalis_M104/1 |         55|          1.335|         1|Anthranilate; dATP; myo-Inositol; Adenosine; Acyl-carrier protein; 10-Formyltetrahydrofolate |


    Table: Factor5 — bacteria among the top 55 trajectory drivers

    |species                              | n_features| max_abs_weight| best_rank|compounds                                                                                                                                      |
    |:------------------------------------|----------:|--------------:|---------:|:----------------------------------------------------------------------------------------------------------------------------------------------|
    |Parabacteroides_merdae_ATCC_43184    |         28|          2.161|         1|Acetyl-CoA; UDP-glucose; 2-Deoxy-D-ribose 1-phosphate; Oxidized [2Fe-2S] ferredoxin; UDP-N-acetyl-alpha-D-glucosamine; Isopentenyl diphosphate |
    |Mediterraneibacter_gnavus_ATCC_29149 |         23|          1.312|        23|Acetyl-CoA; L-Aspartate; CTP; L-Cysteine; D-Glyceraldehyde 3-phosphate; dATP                                                                   |
    |Bacteroides_ovatus_ATCC_8483         |          4|          1.195|        40|S-Adenosyl-L-methionine; alpha-D-Ribose 1-phosphate; Oxidized ferredoxin; N-Acetyl-D-glucosamine                                               |

### Loading plots

``` r
plot_loadings <- function(view_name) {
  d <- drivers %>%
    filter(view == view_name, rank <= N_PLOT) %>%
    mutate(key = paste(factor, label, sep = "___"))
  d$key <- factor(d$key, levels = unique(d$key[order(d$factor, d$weight)]))
  ggplot(d, aes(weight, key, fill = weight > 0)) +
    geom_col() +
    facet_wrap(~ factor, scales = "free_y", ncol = 3) +
    scale_y_discrete(labels = function(x) sub("^.*___", "", x)) +
    scale_fill_manual(values = c(`TRUE` = "#B2182B", `FALSE` = "#2166AC"), guide = "none") +
    labs(title = sprintf("Top %d weights per factor — %s view", N_PLOT, view_name),
         x = "Weight", y = NULL) +
    theme_bw(base_size = 10)
}

p_traj <- plot_loadings(VIEW_TRAJ)
p_conv <- plot_loadings(VIEW_CNVRGNZ)
p_traj
```

![](cole_mofa_results_plots_dgrnlr_files/figure-commonmark/loadings-plot-1.png)

``` r
p_conv
```

![](cole_mofa_results_plots_dgrnlr_files/figure-commonmark/loadings-plot-2.png)

``` r
ggsave(paste0(OUT_PREFIX, "_loadings_", VIEW_TRAJ, ".pdf"),    p_traj, width = 16, height = 12)
ggsave(paste0(OUT_PREFIX, "_loadings_", VIEW_CNVRGNZ, ".pdf"), p_conv, width = 16, height = 12)
```

## Routes: clustering of trajectories

``` r
d_corr      <- as.dist(1 - cor(t(factors_matrix), method = "pearson"))
hc_final    <- hclust(d_corr, method = "ward.D2")
hc_clusters <- cutree(hc_final, k = HC_K)          # named by trajectory

# Routes are assigned by trajectory name, never by position
metadata$route <- factor(paste0("Route_", hc_clusters[metadata$sample]),
                         levels = paste0("Route_", seq_len(HC_K)))

kable(table(Route = metadata$route, Attractor = metadata$attractor_id),
      caption = "Trajectories per route and attractor")
```

|         | pat1 | pat10 | pat11 | pat13 | pat17 | pat18 | pat6 | pat8 | pat9 |
|:--------|-----:|------:|------:|------:|------:|------:|-----:|-----:|-----:|
| Route_1 |    0 |     0 |     2 |     0 |     0 |     0 |    0 |    2 |    2 |
| Route_2 |    0 |     0 |     0 |     0 |     0 |     0 |    0 |    1 |    0 |
| Route_3 |    0 |     5 |     0 |     1 |     0 |     1 |    0 |    1 |    2 |
| Route_4 |    8 |     0 |     0 |     0 |     1 |     0 |    0 |    0 |    0 |
| Route_5 |    0 |     0 |     0 |     0 |     0 |     0 |    0 |    2 |    0 |
| Route_6 |    0 |     0 |     0 |     0 |     0 |     0 |    3 |    0 |    0 |
| Route_7 |    0 |     0 |     0 |     0 |     0 |     0 |    0 |    0 |    1 |

Trajectories per route and attractor

``` r
scores_out <- data.frame(sample = samples, factors_matrix) %>%
  left_join(metadata, by = "sample")
write.csv(scores_out, paste0(OUT_PREFIX, "_factor_scores.csv"), row.names = FALSE)
```

## Multi-panel figure

The figure combines: (top left) factor scores of each trajectory with
routes, attractor stage and prediction error; (top right) the change in
weight of the driver bacteria for each trajectory; (bottom left) a UMAP
of the factor space; (bottom right) the metabolite × bacterium pairs
selected as top drivers, coloured by factor.

``` r
display_colnames <- sprintf("%s\n(%s)\nR²=%.1f%%",
                            FACTOR_NAMES, factor_classes, total_r2_per_factor)

score_matrix_scaled <- scale(factors_matrix)        # rows in `samples` order
colnames(score_matrix_scaled) <- display_colnames

route_cols <- setNames(c("#E41A1C", "#377EB8", "gold3", "#4DAF4A",
                         "#6666CC", "magenta", "brown")[seq_len(HC_K)],
                       paste0("Route_", seq_len(HC_K)))
stage_cols <- c("0" = "#B3B3B3", "i" = "#66C2A5", "ii" = "#FC8D62",
                "iii" = "#8DA0CB", "iv" = "#E78AC3")
classes_present <- sort(unique(factor_classes))
class_palette   <- setNames(brewer.pal(max(3, length(classes_present)), "Set2")[seq_along(classes_present)],
                            classes_present)

meta_aligned <- metadata[match(samples, metadata$sample), ]

row_ha_left <- rowAnnotation(
  Route     = as.character(meta_aligned$route),
  CRC_stage = as.character(meta_aligned$CRC_stage),
  Pred_err  = meta_aligned$pred_err,
  spacer    = anno_empty(width = unit(3, "mm"), border = FALSE),
  col = list(Route     = route_cols,
             CRC_stage = stage_cols,
             Pred_err  = colorRamp2(range(meta_aligned$pred_err, na.rm = TRUE),
                                    c("white", "black"))),
  annotation_name_side = "bottom"
)

R2_traj <- var_exp[, VIEW_TRAJ]
R2_conv <- var_exp[, VIEW_CNVRGNZ]
top_ha_left <- HeatmapAnnotation(
  Factor_class   = factor_classes,
  R2_trajectory  = R2_traj,
  R2_convergence = R2_conv,
  spacer         = anno_empty(width = unit(1, "mm"), border = FALSE),
  col = list(Factor_class   = class_palette,
             R2_trajectory  = colorRamp2(range(R2_traj), c("white", "#1b9e77")),
             R2_convergence = colorRamp2(range(R2_conv), c("white", "#E6AB02"))),
  annotation_name_side = "left"
)
col_labels_left <- HeatmapAnnotation(
  labels = anno_text(display_colnames, rot = 0, just = "center",
                     gp = gpar(fontsize = 9), location = 0.8),
  annotation_height = unit(2.8, "cm"), which = "column"
)

ht_left <- Heatmap(
  score_matrix_scaled, name = "z-score",
  col = colorRamp2(seq(-3, 3, length.out = 100),
                   colorRampPalette(rev(brewer.pal(11, "RdBu")))(100)),
  left_annotation = row_ha_left, top_annotation = top_ha_left,
  bottom_annotation = col_labels_left,
  cluster_rows = as.dendrogram(hc_final), cluster_columns = TRUE,
  show_row_names = TRUE, show_column_names = FALSE, border = FALSE
)
```

``` r
# Driver bacteria of each factor: trajectory view first, filled up with
# convergence-view drivers if fewer than N_TOP features
top_taxa_df <- bind_rows(lapply(FACTOR_NAMES, function(fc) {
  tr <- drivers %>% filter(factor == fc, view == VIEW_TRAJ)
  if (nrow(tr) < N_TOP) {
    extra <- drivers %>%
      filter(factor == fc, view == VIEW_CNVRGNZ, !taxon_id %in% tr$taxon_id) %>%
      slice_max(abs(weight), n = N_TOP - nrow(tr), with_ties = FALSE)
    tr <- bind_rows(tr, extra)
  }
  tr %>% mutate(source_factor = fc)
}))

delta_w     <- lock$delta_w                         # trajectories × taxa, model order
taxa_shown  <- intersect(unique(top_taxa_df$taxon_id), colnames(delta_w))
delta_w_sub <- delta_w[, taxa_shown, drop = FALSE]
stopifnot(identical(rownames(delta_w_sub), samples))  # rows align with the left heatmap

indicator_mat <- sapply(FACTOR_NAMES, function(fc)
  as.integer(taxa_shown %in% top_taxa_df$taxon_id[top_taxa_df$source_factor == fc]))
indicator_mat <- matrix(indicator_mat, nrow = length(taxa_shown),
                        dimnames = list(taxa_shown, FACTOR_NAMES))

ha_indicator <- HeatmapAnnotation(
  df  = as.data.frame(indicator_mat),
  col = setNames(rep(list(c("0" = "white", "1" = "brown")), N_FACT), FACTOR_NAMES),
  annotation_name_side = "right", show_legend = FALSE
)

# Symmetric log: keeps the sign, compresses large changes
a      <- 0.01
symlog <- function(x) sign(x) * log10(1 + abs(x) / a)
breaks_vec <- c(-100, -10, -1, 0, 1, 10, 100)
col_delta  <- colorRamp2(symlog(breaks_vec),
                         colorRampPalette(c("blue", "aquamarine", "grey", "white",
                                            "yellow", "violetred1", "magenta"))(length(breaks_vec)))

taxon_labels <- ifelse(is.na(newNAMS[taxa_shown]), taxa_shown, newNAMS[taxa_shown])

ht_right <- Heatmap(
  symlog(delta_w_sub), name = "symlog Δw", col = col_delta,
  top_annotation = ha_indicator,
  cluster_rows = FALSE, cluster_columns = FALSE,
  show_row_names = TRUE, row_names_side = "right",
  column_labels = taxon_labels, column_names_rot = 45, border = FALSE
)

ht_combined <- ht_left + ht_right   # rows follow the left heatmap's dendrogram
```

``` r
# Five strongest drivers per factor; each cell lists the factor(s) selecting it
df_top5 <- top_taxa_df %>%
  group_by(source_factor) %>%
  slice_max(abs(weight), n = 5, with_ties = FALSE) %>%
  ungroup()

kegg_ids  <- sort(unique(df_top5$kegg_id))
taxon_ids <- sort(unique(df_top5$taxon_id))
metab_bact_mat <- matrix(NA_character_, length(kegg_ids), length(taxon_ids),
                         dimnames = list(kegg_ids, taxon_ids))
for (i in seq_len(nrow(df_top5))) {
  k <- df_top5$kegg_id[i]; tx <- df_top5$taxon_id[i]; f <- df_top5$source_factor[i]
  cur <- metab_bact_mat[k, tx]
  if (is.na(cur)) {
    metab_bact_mat[k, tx] <- f
  } else if (!f %in% strsplit(cur, "/")[[1]]) {
    metab_bact_mat[k, tx] <- paste(cur, f, sep = "/")
  }
}

single_cols <- setNames(brewer.pal(max(3, N_FACT), "Set2")[seq_len(N_FACT)], FACTOR_NAMES)
combos      <- setdiff(sort(unique(na.omit(as.vector(metab_bact_mat)))), FACTOR_NAMES)
combo_cols  <- setNames(colorRampPalette(brewer.pal(8, "Dark2"))(max(1, length(combos)))[seq_along(combos)],
                        combos)
col_bottom  <- c(single_cols, combo_cols)

lab_or_id <- function(ids, dict) {
  nm <- dict[ids]
  ifelse(is.na(nm) | nm == "", ids, paste0(ids, "_", nm))
}

ht_metab_bact <- Heatmap(
  metab_bact_mat, name = "Factor(s)", col = col_bottom, na_col = "white",
  row_labels = lab_or_id(kegg_ids, CHEMnamsKEGGCMPD),
  column_labels = lab_or_id(taxon_ids, newNAMS),
  width  = unit(ncol(metab_bact_mat) * 5, "mm"),
  height = unit(nrow(metab_bact_mat) * 5, "mm"),
  cluster_rows = FALSE, cluster_columns = FALSE,
  row_names_gp = gpar(fontsize = 8), column_names_gp = gpar(fontsize = 8),
  column_names_rot = 45, border = FALSE,
  rect_gp = gpar(col = "gray90", lwd = 0.5)
)
```

``` r
umap_config <- umap.defaults
umap_config$n_neighbors  <- min(10, length(samples) - 1)
umap_config$random_state <- 42
umap_res <- umap(factors_matrix, config = umap_config)

umap_df <- data.frame(sample = samples,
                      UMAP1  = umap_res$layout[samples, 1],
                      UMAP2  = umap_res$layout[samples, 2]) %>%
  left_join(metadata, by = "sample")

STAGE_SHAPES <- c("i" = 16, "ii" = 17, "iii" = 15, "iv" = 18, "0" = 21)
p_umap <- ggplot(umap_df, aes(UMAP1, UMAP2)) +
  geom_point(aes(color = route, shape = CRC_stage), size = 4, alpha = 0.85) +
  geom_text_repel(aes(label = sample), size = 2.2, max.overlaps = 20) +
  scale_color_manual(values = route_cols) +
  scale_shape_manual(values = STAGE_SHAPES) +
  labs(title = "Factor space (UMAP)", color = "Route", shape = "Attractor stage") +
  theme_classic(base_size = 12)
```

``` r
# The same drawing code is used for the document and for the PDF file
draw_multipanel <- function() {
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(2, 2, heights = unit(c(2, 1), "null"))))

  pushViewport(viewport(layout.pos.row = 1))
  draw(ht_combined, newpage = FALSE, heatmap_legend_side = "right",
       annotation_legend_side = "right", gap = unit(10, "mm"))
  popViewport()

  pushViewport(viewport(layout.pos.row = 2, layout.pos.col = 1))
  grid.draw(ggplotGrob(p_umap))
  popViewport()

  pushViewport(viewport(layout.pos.row = 2, layout.pos.col = 2))
  draw(ht_metab_bact, newpage = FALSE)
  popViewport()
}

draw_multipanel()                                    # shown in the document
```

![](cole_mofa_results_plots_dgrnlr_files/figure-commonmark/multipanel-1.png)

``` r
pdf(paste0(OUT_PREFIX, "_multipanel_k", HC_K, ".pdf"), width = 18.66, height = 20)
draw_multipanel()                                    # saved to file
invisible(dev.off())
```

## Factors and metadata

For each factor: association with the attractor (one-way ANOVA on
attractor identity) and correlation with the healthy origin’s age and
BMI. P-values are descriptive (32 trajectories, few attractors).

``` r
d <- data.frame(sample = samples, factors_matrix) %>% left_join(metadata, by = "sample")

assoc <- t(sapply(FACTOR_NAMES, function(f) c(
  attractor_p  = summary(aov(d[[f]] ~ d$attractor_id))[[1]][["Pr(>F)"]][1],
  stage_p      = summary(aov(d[[f]] ~ d$CRC_stage))[[1]][["Pr(>F)"]][1],
  hea_age_r    = cor(d[[f]], d$hea_age, use = "complete.obs"),
  hea_age_p    = cor.test(d[[f]], d$hea_age)$p.value,
  hea_BMI_r    = cor(d[[f]], d$hea_BMI, use = "complete.obs"),
  hea_BMI_p    = cor.test(d[[f]], d$hea_BMI)$p.value
)))
kable(assoc, digits = 3, caption = "Factor associations (descriptive)")
```

|         | attractor_p | stage_p | hea_age_r | hea_age_p | hea_BMI_r | hea_BMI_p |
|:--------|------------:|--------:|----------:|----------:|----------:|----------:|
| Factor1 |       0.000 |   0.802 |     0.042 |     0.821 |     0.184 |     0.314 |
| Factor2 |       0.000 |   0.001 |     0.089 |     0.627 |    -0.135 |     0.462 |
| Factor3 |       0.002 |   0.169 |     0.481 |     0.005 |    -0.168 |     0.359 |
| Factor4 |       0.395 |   0.088 |     0.123 |     0.504 |     0.193 |     0.290 |
| Factor5 |       0.892 |   0.573 |    -0.157 |     0.391 |    -0.113 |     0.539 |

Factor associations (descriptive)

# Interpretation

- **Variance explained.** The table of variance explained shows, for
  each factor, whether it describes the trajectory (start → estimate),
  the convergence residual (estimate vs reference), or both.
- **Drivers.** The feature tables list the metabolite–bacterium
  combinations with the largest weights; the bacterium tables group
  them, since the compounds of one bacterium move together. These are
  candidate combinations associated with each axis of variation across
  trajectories, not causal effects.
- **Routes.** Trajectories in the same route have similar factor
  profiles. Comparing routes with attractors shows whether a route
  mostly reflects where trajectories land.
- **Metadata.** A small `attractor_p` means the factor separates
  trajectories by their attractor patient; associations with the healthy
  origin’s characteristics point to possible confounding by who the
  trajectory starts from.

# Session information

``` r
sessionInfo()
```

    R version 4.6.1 (2026-06-24)
    Platform: x86_64-pc-linux-gnu
    Running under: Ubuntu 24.04.5 LTS

    Matrix products: default
    BLAS:   /usr/lib/x86_64-linux-gnu/blas/libblas.so.3.12.0 
    LAPACK: /usr/lib/x86_64-linux-gnu/lapack/liblapack.so.3.12.0  LAPACK version 3.12.0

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
     [1] readr_2.2.0           knitr_1.51            umap_0.2.10.0        
     [4] circlize_0.4.18       ComplexHeatmap_2.29.0 RColorBrewer_1.1-3   
     [7] ggrepel_0.9.8         ggplot2_4.0.3         tibble_3.3.1         
    [10] tidyr_1.3.2           dplyr_1.2.1           MOFA2_1.23.1         

    loaded via a namespace (and not attached):
     [1] tidyselect_1.2.1      farver_2.1.2          filelock_1.0.3       
     [4] S7_0.2.2              fastmap_1.2.0         digest_0.6.39        
     [7] lifecycle_1.0.5       cluster_2.1.8.3       Cairo_1.7-0          
    [10] magrittr_2.0.5        compiler_4.6.1        rlang_1.3.0          
    [13] tools_4.6.1           yaml_2.3.12           corrplot_0.95        
    [16] labeling_0.4.3        askpass_1.2.1         S4Arrays_1.13.0      
    [19] bit_4.6.0             reticulate_1.46.0     DelayedArray_0.39.3  
    [22] plyr_1.8.9            abind_1.4-8           HDF5Array_1.41.0     
    [25] Rtsne_0.17            withr_3.0.3           purrr_1.2.2          
    [28] BiocGenerics_0.59.10  stats4_4.6.1          colorspace_2.1-3     
    [31] Rhdf5lib_2.1.0        scales_1.4.0          iterators_1.0.14     
    [34] cli_3.6.6             rmarkdown_2.31        crayon_1.5.3         
    [37] ragg_1.5.2            generics_0.1.4        otel_0.2.0           
    [40] rstudioapi_0.19.0     RSpectra_0.16-2       tzdb_0.5.0           
    [43] reshape2_1.4.5        rjson_0.2.23          rhdf5_2.57.3         
    [46] stringr_1.6.0         parallel_4.6.1        XVector_0.53.0       
    [49] matrixStats_1.5.0     basilisk_1.25.0       vctrs_0.7.3          
    [52] Matrix_1.7-6          jsonlite_2.0.0        dir.expiry_1.21.0    
    [55] hms_1.1.4             IRanges_2.47.2        GetoptLong_1.1.1     
    [58] S4Vectors_0.51.6      bit64_4.8.2           clue_0.3-68          
    [61] systemfonts_1.3.2     h5mread_1.5.0         foreach_1.5.2        
    [64] glue_1.8.1            codetools_0.2-20      cowplot_1.2.0        
    [67] uwot_0.2.4            stringi_1.8.7         gtable_0.3.6         
    [70] shape_1.4.6.1         pillar_1.11.1         htmltools_0.5.9      
    [73] rhdf5filters_1.25.3   openssl_2.4.2         R6_2.6.1             
    [76] textshaping_1.0.5     doParallel_1.0.17     vroom_1.7.1          
    [79] evaluate_1.0.5        lattice_0.22-9        png_0.1-9            
    [82] pheatmap_1.0.13       Rcpp_1.1.2            SparseArray_1.13.2   
    [85] xfun_0.60             MatrixGenerics_1.25.0 forcats_1.0.1        
    [88] pkgconfig_2.0.3       GlobalOptions_0.1.4  

# References

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-argelaguet2018" class="csl-entry">

<span class="nocase">Argelaguet, Ricard et al.</span> 2018. “Multi-Omics
Factor Analysis.” *Molecular Systems Biology* 14 (8): e8124.

</div>

</div>
