# Cohort level: multi-omics factor analysis (2/4) — factors, routes and equifinality


- [Purpose](#purpose)
- [Workflow overview](#workflow-overview)
- [Inputs](#inputs)
- [Outputs](#outputs)
- [Assumptions](#assumptions)
- [Analysis](#analysis)
  - [Setup](#setup)
  - [Helpers and fixed palettes](#helpers-and-fixed-palettes)
  - [The locked model](#the-locked-model)
  - [Name dictionaries](#name-dictionaries)
  - [Metadata](#metadata)
  - [Variance explained](#variance-explained)
  - [Drivers: metabolite–bacterium
    features](#drivers-metabolitebacterium-features)
  - [Routes: clustering of
    trajectories](#routes-clustering-of-trajectories)
  - [Factors and metadata](#factors-and-metadata)
  - [What each factor represents](#what-each-factor-represents)
  - [Equifinality: contributions per
    trajectory](#equifinality-contributions-per-trajectory)
  - [Discriminant features per grouping
    (plotLoadings)](#discriminant-features-per-grouping-plotloadings)
  - [DIABLO on three blocks: trajectory, convergence and
    clinical](#diablo-on-three-blocks-trajectory-convergence-and-clinical)
  - [Inputs of the driver figures (document
    03)](#inputs-of-the-driver-figures-document-03)
  - [Equifinality and discriminant features: a systematic
    view](#equifinality-and-discriminant-features-a-systematic-view)
- [Reading the summary table for
  equifinality](#reading-the-summary-table-for-equifinality)
  - [Equifinality by example: tables for the
    manuscript](#equifinality-by-example-tables-for-the-manuscript)
- [Interpretation](#interpretation)
- [Session information](#session-information)
- [References](#references)

# Purpose

> **Objective.** Interpret the MOFA model locked by `01_mofa_model.qmd`:
> how much variation each factor explains in the trajectory and
> convergence views, which metabolite–bacterium combinations drive each
> factor, how the trajectories group into routes, what each factor
> represents in terms of bacteria and attractors, how routes are
> discriminated (DIABLO), and how the same position in the factor space
> is reached through different bacteria (equifinality).
>
> It also writes the inputs of the driver figures, drawn by
> `03_draw_multipanel_figure.qmd`.
>
> This document trains nothing: it only reads the locked bundle, so it
> does not need the Python MOFA backend.

# Workflow overview

``` mermaid
flowchart TD
    A["Locked bundle<br>mofa_lock_RUN_TAG_lockMod.rds"]
    B["Metadata of attractors<br>and healthy origins"]
    C["Variance explained<br>factor classes"]
    D["Drivers: weights of<br>metabolite–bacterium features"]
    E["Routes: clustering of<br>trajectories on factor scores"]
    F["Figure inputs<br>for document 03"]
    G["Factor–metadata associations<br>what each factor represents"]
    H["Discriminant features per grouping<br>DIABLO + plotLoadings"]
    I["Equifinality<br>tables and examples"]

    A --> C --> D --> F
    A --> B --> E --> F
    B --> G
    A --> E
    D --> H
    E --> H --> F
    E --> I
    D --> I
```

# Inputs

All in `data/`:

- `mofa_lock_<RUN_TAG_lockMod>.rds`: the locked model bundle written by
  `01_mofa_model.qmd`;
- `wirbel_meta.csv`: metadata of the healthy individuals and patients;
- the name dictionaries of taxa and KEGG compounds.

# Outputs

- `data/mofa_dgrnlr_<RUN_TAG_current>_figure_inputs_k<HC_K>.rds`: the
  only input of `03_draw_multipanel_figure.qmd` (also read by `04_*`);
- in `figures/`: tables (CSV and LaTeX) of variance explained, routes,
  drivers, factor characterisation and equifinality; loading plots and
  DIABLO figures.

# Assumptions

See 01\_ \# Methodological decisions See 01\_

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
RUN_TAG_lockMod <- "5Oct2026"
RUN_TAG_current <- "22Oct2026"
# ── Parameters ───────────────────────────────────────────────────────────────
VIEW_TRAJ    <- "hat_minus_start"   # trajectory: start -> estimate
VIEW_CNVRGNZ <- "hat_minus_ref"     # convergence: estimate vs reference
HC_K         <- 7                   # routes: 7 for the manuscript; 6 (highest silhouette) for the appendix
N_TOP        <- 55                  # drivers kept per factor and view
N_SHOW       <- 10                  # drivers shown in the printed tables
N_PLOT       <- 15                  # drivers shown in the loading plots
WEAK_R2      <- 1                   # % variance below which a factor is weak

library(MOFA2)
library(mixOmics)        # before dplyr: mixOmics attaches MASS, whose select() would mask dplyr's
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

# Outputs carry the number of routes, so the 7- and 6-route renders do not overwrite each other
OUT_PREFIX <- file.path(FIG_DIR, paste0("mofa_dgrnlr_", RUN_TAG_current, "_k", HC_K))
```

## Helpers and fixed palettes

Small functions and colours used throughout. Route colours depend on the
routes, and are set in the routes section.

``` r
FIG_W_MM <- 180          # \textwidth of the Overleaf template, in mm
FIG_H_MM <- 250          # A4 page minus margins and room for the caption

short_name <- function(x) sub("^([A-Z])[a-z]+ ", "\\1. ", gsub("_", " ", x))
trunc_lab  <- function(x, n = 28) ifelse(nchar(x) > n, paste0(substr(x, 1, n - 1), "\u2026"), x)
name_or_id <- function(ids, dict) {
  nm <- unname(dict[ids])
  ifelse(is.na(nm) | nm == "", ids, nm)
}
fshort <- function(f) sub("^Factor", "F", f)

stage_cols <- c("0" = "#FEE5D9", "i" = "#FCAE91", "ii" = "#FB6A4A",   # one hue, light to dark
                "iii" = "#CB181D", "iv" = "#67000D")

# Roles of a bacterium in a pair (defined in document 1, Step 6)
role_cols <- c(extra_used            = "#D95F02",
               extra_used_in_patient = "#E7298A",
               start_only_kept       = "#7570B3",
               shared_kept           = "#1B9E77",
               shared_dropped        = "#A6DBA0",
               start_only_dropped    = "#CBC9E2",
               patient_only_missed   = "#666666",
               absent                = "#F0F0F0")
role_labels <- c(extra_used            = "Extra, used",
                 extra_used_in_patient = "Extra, used, also in patient",
                 start_only_kept       = "Start only, kept",
                 shared_kept           = "Shared, kept",
                 shared_dropped        = "Shared, dropped",
                 start_only_dropped    = "Start only, dropped",
                 patient_only_missed   = "Patient only, missed",
                 absent                = "Absent")
```

## The locked model

``` r
lock <- readRDS(file.path(DATA_DIR, sprintf("mofa_lock_%s.rds", RUN_TAG_lockMod)))

mofa_model <- lock$final_model
manifest   <- lock$manifest

# The views used here must be the views of the locked model
stopifnot(all(c(VIEW_TRAJ, VIEW_CNVRGNZ) %in% views_names(mofa_model)))

factors_matrix <- get_factors(mofa_model)[[1]]   # trajectories × factors
samples        <- rownames(factors_matrix)       # the order every panel follows
FACTOR_NAMES   <- colnames(factors_matrix)
N_FACT         <- length(FACTOR_NAMES)

# The bundle must contain the outputs of Step 6 of document 1 (current version)
needed_in_lock <- c("delta_w_traj", "delta_w_conv", "delta_w_base", "taxon_role")
missing_in_lock <- setdiff(needed_in_lock, names(lock))
if (length(missing_in_lock) > 0)
  stop(sprintf(paste0("The bundle mofa_lock_%s.rds was written by an older version of ",
                      "document 1 and lacks: %s. Re-render 01_mofa_model.qmd ",
                      "(RUN_TAG = \"%s\"): only Step 6 and the lock will run."),
               RUN_TAG_lockMod, paste(missing_in_lock, collapse = ", "), RUN_TAG_lockMod))

stopifnot(identical(samples, manifest$samples),
          all(vapply(lock[needed_in_lock], function(m) identical(rownames(m), samples), logical(1))))

stopifnot(setequal(names(role_cols), manifest$roles))      # roles as defined in document 1

cat(sprintf("Run %s | configuration: %s | %d factors | %d trajectories | created %s\n",
            manifest$run_tag, names(manifest$configuration), N_FACT,
            length(samples), format(manifest$created, "%Y-%m-%d")))
```

    Run 5Oct2026 | configuration: hat-ref + hat-start | 5 factors | 32 trajectories | created 2026-10-22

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

![](02_factors_routes_DIABLO_equifinality_files/figure-commonmark/variance-explained-1.png)

The same table in LaTeX, for the manuscript. The share column is
$s_k = R^2_{k,\mathrm{traj}} / (R^2_{k,\mathrm{traj}} + R^2_{k,\mathrm{conv}})$,
the quantity used by the 65 % classification rule.

``` r
ve_latex <- ve_table %>%
  mutate(share_traj = 100 * trajectory / total,
         class      = recode(class,
                             trajectory_driven  = "traj.-driven",
                             convergence_driven = "conv.-driven",
                             mixed = "mixed", weak = "weak")) %>%
  transmute(Factor = factor,
            `Trajectory (\\%)`  = trajectory,
            `Convergence (\\%)` = convergence,
            `Total (\\%)`       = total,
            `$s_k$ (\\%)`       = share_traj,
            Class = class)

tex_ve <- knitr::kable(ve_latex, format = "latex", booktabs = TRUE, digits = 1,
                 row.names = FALSE, escape = FALSE, align = "lrrrrl",
                 caption = paste("Variance explained (\\%) by each factor $k$ of the MOFA model in the",
                                 "trajectory and convergence views. Factors are classified by the share",
                                 "of their explained variance coming from the trajectory view,",
                                 "$s_k = R^2_{k,\\mathrm{traj}} / (R^2_{k,\\mathrm{traj}} + R^2_{k,\\mathrm{conv}})$:",
                                 "trajectory-driven if $s_k > 0.65$, convergence-driven if $s_k < 0.35$,",
                                 "mixed otherwise."),
                 label = "factor-variance")
writeLines(tex_ve, paste0(OUT_PREFIX, "_table_factor_variance.tex"))   # also saved as a file
cat(tex_ve)
```

    \begin{table}

    \caption{\label{tab:factor-variance}Variance explained (\%) by each factor $k$ of the MOFA model in the trajectory and convergence views. Factors are classified by the share of their explained variance coming from the trajectory view, $s_k = R^2_{k,\mathrm{traj}} / (R^2_{k,\mathrm{traj}} + R^2_{k,\mathrm{conv}})$: trajectory-driven if $s_k > 0.65$, convergence-driven if $s_k < 0.35$, mixed otherwise.}
    \centering
    \begin{tabular}[t]{lrrrrl}
    \toprule
    Factor & Trajectory (\%) & Convergence (\%) & Total (\%) & $s_k$ (\%) & Class\\
    \midrule
    Factor1 & 10.2 & 14.3 & 24.4 & 41.6 & mixed\\
    Factor2 & 6.5 & 1.2 & 7.7 & 84.6 & traj.-driven\\
    Factor3 & 2.0 & 3.7 & 5.7 & 35.4 & mixed\\
    Factor4 & 1.6 & 2.6 & 4.2 & 37.5 & mixed\\
    Factor5 & 2.1 & 1.8 & 3.8 & 54.1 & mixed\\
    \bottomrule
    \end{tabular}
    \end{table}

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
view_labels <- setNames(c("Trajectory (hat − start)", "Convergence (hat − ref)"),
                        c(VIEW_TRAJ, VIEW_CNVRGNZ))

plot_loadings_factor <- function(fc, n = N_PLOT) {
  top <- drivers %>% filter(factor == fc, rank <= n)          # top n in each view
  top_feats <- unique(top$feature)

  d <- tidyr::expand_grid(feature = top_feats, view = c(VIEW_TRAJ, VIEW_CNVRGNZ)) %>%
    left_join(weights_df %>% filter(factor == fc) %>% select(feature, view, weight),
              by = c("feature", "view")) %>%
    left_join(weights_df %>% distinct(feature, label), by = "feature") %>%
    mutate(is_top = paste(feature, view) %in% paste(top$feature, top$view),
           view   = factor(view, levels = names(view_labels), labels = view_labels))

  # Row order, from bottom to top:
  #   1. top trajectory features with a negative trajectory weight (blue, left panel)
  #   2. features top only in the convergence view, ordered by their convergence
  #      weight, so the middle of the right panel reads blue then red
  #   3. top trajectory features with a positive trajectory weight (red, left panel)
  w_wide <- d %>%
    select(feature, view, weight, is_top) %>%
    mutate(view = ifelse(view == view_labels[[VIEW_TRAJ]], "traj", "conv")) %>%
    tidyr::pivot_wider(names_from = view, values_from = c(weight, is_top))
  ord <- w_wide %>%
    mutate(block = case_when(is_top_traj & coalesce(weight_traj, 0) < 0 ~ 1L,
                             !is_top_traj                               ~ 2L,
                             TRUE                                       ~ 3L),
           key   = ifelse(block == 2L, coalesce(weight_conv, 0), coalesce(weight_traj, 0))) %>%
    arrange(block, key) %>%
    pull(feature)
  d$feature <- factor(d$feature, levels = ord)
  labs_y <- setNames(d$label, d$feature)

  ggplot(d, aes(weight, feature)) +
    geom_vline(xintercept = 0, colour = "grey60") +
    geom_col(aes(fill = weight > 0, alpha = is_top), na.rm = TRUE) +
    geom_point(data = filter(d, is.na(weight)), aes(x = 0), shape = 4, colour = "grey40") +
    facet_grid(. ~ view) +
    scale_y_discrete(labels = labs_y) +
    scale_fill_manual(values = c(`TRUE` = "#B2182B", `FALSE` = "#2166AC"), guide = "none") +
    scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.35),
                       labels = c(`TRUE` = sprintf("top %d in this view", n),
                                  `FALSE` = "outside top in this view"),
                       name = NULL) +
    labs(title = sprintf("%s (%s) — R² trajectory %.1f %%, convergence %.1f %%",
                         fc, factor_classes[[fc]],
                         var_exp[fc, VIEW_TRAJ], var_exp[fc, VIEW_CNVRGNZ]),
         subtitle = "× = feature not among the 10,000 kept in that view",
         x = "Weight (views scaled to unit SD)", y = NULL) +
    theme_bw(base_size = 10) +
    theme(legend.position = "bottom")
}

loading_plots <- setNames(lapply(FACTOR_NAMES, plot_loadings_factor), FACTOR_NAMES)
for (p in loading_plots) print(p)
```

![](02_factors_routes_DIABLO_equifinality_files/figure-commonmark/loadings-plot-1.png)

![](02_factors_routes_DIABLO_equifinality_files/figure-commonmark/loadings-plot-2.png)

![](02_factors_routes_DIABLO_equifinality_files/figure-commonmark/loadings-plot-3.png)

![](02_factors_routes_DIABLO_equifinality_files/figure-commonmark/loadings-plot-4.png)

![](02_factors_routes_DIABLO_equifinality_files/figure-commonmark/loadings-plot-5.png)

``` r
pdf(paste0(OUT_PREFIX, "_loadings_by_factor_both_views.pdf"), width = 13, height = 8)
for (p in loading_plots) print(p)
invisible(dev.off())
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

# Metadata in the row order of every panel
meta_aligned <- metadata[match(samples, metadata$sample), ]
stopifnot(identical(meta_aligned$sample, samples))

# Route colours. Routes are nested in the dendrogram, so each route of the
# current cut is a union of routes of the previous cut (HC_K_PREVIOUS). Each
# route keeps the colour of the previous route it shares most trajectories
# with, so routes that did not change keep their colour across versions.
ROUTE_PALETTE <- c("#E41A1C", "#377EB8", "gold3", "#4DAF4A", "#6666CC", "magenta", "brown")
HC_K_PREVIOUS <- 7

routes_prev <- cutree(hc_final, k = HC_K_PREVIOUS)
routes_now  <- cutree(hc_final, k = HC_K)
carry <- table(now = routes_now, previous = routes_prev[names(routes_now)])
colour_from <- apply(carry, 1, function(r) as.integer(names(r)[which.max(r)]))
route_cols  <- setNames(ROUTE_PALETTE[colour_from], paste0("Route_", seq_len(HC_K)))
stopifnot(!anyDuplicated(route_cols))
```

### Factor space (UMAP)

A two-dimensional projection of the factor scores, for visualization
only (panel B of the driver figures).

``` r
umap_config <- umap.defaults
umap_config$n_neighbors  <- min(10, length(samples) - 1)
umap_config$random_state <- 42
umap_res <- umap(factors_matrix, config = umap_config)

umap_df <- data.frame(sample = samples,
                      UMAP1  = umap_res$layout[samples, 1],
                      UMAP2  = umap_res$layout[samples, 2]) %>%
  left_join(metadata, by = "sample")

ggplot(umap_df, aes(UMAP1, UMAP2, colour = route, shape = CRC_stage)) +
  geom_point(size = 2) +
  geom_text_repel(aes(label = sample), size = 2.5, max.overlaps = 20, show.legend = FALSE) +
  scale_colour_manual(values = route_cols) +
  labs(colour = "Route", shape = "Attractor stage") +
  theme_classic(base_size = 9)
```

![](02_factors_routes_DIABLO_equifinality_files/figure-commonmark/umap-1.png)

### Choice of the number of routes

Average silhouette, size of the smallest route and dendrogram merge
heights for 2 to 10 routes. `merge_height` is the height at which the k
routes merge into k − 1: a large drop to the next row means the k-th
split is well separated.

``` r
library(cluster)
k_range <- 2:10
k_check <- data.frame(
  k               = k_range,
  mean_silhouette = sapply(k_range, function(k)
                      mean(silhouette(cutree(hc_final, k), d_corr)[, "sil_width"])),
  smallest_route  = sapply(k_range, function(k) min(table(cutree(hc_final, k)))),
  single_routes   = sapply(k_range, function(k) sum(table(cutree(hc_final, k)) == 1)),
  merge_height    = rev(hc_final$height)[k_range - 1]
)
kable(k_check, digits = 3, row.names = FALSE,
      caption = "Number of routes: average silhouette, smallest route and dendrogram merge heights")
```

|   k | mean_silhouette | smallest_route | single_routes | merge_height |
|----:|----------------:|---------------:|--------------:|-------------:|
|   2 |           0.547 |             11 |             0 |        4.218 |
|   3 |           0.630 |              3 |             0 |        2.668 |
|   4 |           0.650 |              3 |             0 |        2.265 |
|   5 |           0.720 |              2 |             0 |        1.590 |
|   6 |           0.735 |              2 |             0 |        1.065 |
|   7 |           0.710 |              1 |             2 |        0.574 |
|   8 |           0.663 |              1 |             3 |        0.538 |
|   9 |           0.618 |              1 |             3 |        0.310 |
|  10 |           0.660 |              1 |             3 |        0.299 |

Number of routes: average silhouette, smallest route and dendrogram
merge heights

Six routes give the highest average silhouette and the clearest gap in
the dendrogram; a seventh route only separates two single trajectories.
The manuscript reports seven routes (`HC_K <- 7`); the six-route results
are given in the appendix (the same document rendered with `HC_K <- 6`).

### Routes and attractors (LaTeX)

``` r
meta_rt    <- metadata[match(samples, metadata$sample), ]
attr_order <- unique(meta_rt$attractor_id[order(as.integer(sub("^pat", "", meta_rt$attractor_id)))])

rt <- table(Route = factor(meta_rt$route), Attractor = factor(meta_rt$attractor_id, levels = attr_order))
rt_df <- as.data.frame.matrix(rt)
rt_df[rt_df == 0] <- NA                                     # empty cells shown as blank
rt_df$Total <- rowSums(rt)
rt_df <- rbind(rt_df, Total = c(colSums(rt), sum(rt)))
rownames(rt_df) <- sub("^Route_", "Route ", rownames(rt_df))

# Column headers: attractor and its AJCC stage, e.g. "pat1 (ii)"
stage_of <- setNames(meta_rt$CRC_stage, meta_rt$attractor_id)
colnames(rt_df) <- c(sprintf("%s (%s)", attr_order, stage_of[attr_order]), "Total")

options(knitr.kable.NA = "")
tex_rt <- knitr::kable(rt_df, format = "latex", booktabs = TRUE, align = "c",
                 caption = paste("Composition of the routes in terms of attractors. Each cell gives",
                                 "the number of trajectories of a route (rows) landing on an attractor",
                                 "patient (columns, with its AJCC stage). Routes group trajectories,",
                                 "not patients: an attractor can receive trajectories from several",
                                 "healthy individuals and can appear in more than one route."),
                 label = "routes-attractors")
writeLines(tex_rt, paste0(OUT_PREFIX, "_table_routes_attractors.tex"))  # also saved as a file
cat(tex_rt)
```

    \begin{table}

    \caption{\label{tab:routes-attractors}Composition of the routes in terms of attractors. Each cell gives the number of trajectories of a route (rows) landing on an attractor patient (columns, with its AJCC stage). Routes group trajectories, not patients: an attractor can receive trajectories from several healthy individuals and can appear in more than one route.}
    \centering
    \begin{tabular}[t]{lcccccccccc}
    \toprule
      & pat1 (ii) & pat6 (ii) & pat8 (ii) & pat9 (iii) & pat10 (iv) & pat11 (ii) & pat13 (i) & pat17 (i) & pat18 (ii) & Total\\
    \midrule
    Route 1 &  &  & 2 & 2 &  & 2 &  &  &  & 6\\
    Route 2 &  &  & 1 &  &  &  &  &  &  & 1\\
    Route 3 &  &  & 1 & 2 & 5 &  & 1 &  & 1 & 10\\
    Route 4 & 8 &  &  &  &  &  &  & 1 &  & 9\\
    Route 5 &  &  & 2 &  &  &  &  &  &  & 2\\
    \addlinespace
    Route 6 &  & 3 &  &  &  &  &  &  &  & 3\\
    Route 7 &  &  &  & 1 &  &  &  &  &  & 1\\
    Total & 8 & 3 & 6 & 5 & 5 & 2 & 1 & 1 & 1 & 32\\
    \bottomrule
    \end{tabular}
    \end{table}

``` r
options(knitr.kable.NA = NA)                                # back to the default for later tables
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

## What each factor represents

Each factor’s scores are correlated, over the 32 trajectories, with each
bacterium’s weight change in three comparisons:

- **baseline:** reference − start, the gap between the healthy start and
  the attractor;
- **trajectory:** estimate − start;
- **convergence:** estimate − reference.

The share of each factor explained by the attractor is given too, as R²
and adjusted R² (with 9 attractors and 32 trajectories, chance alone
gives an R² of about 0.26, so the adjusted value is the one to read).
With 32 trajectories and many bacteria, these are descriptive rankings,
not tests.

``` r
bact_assoc <- function(delta, comparison) {
  d    <- delta[samples, , drop = FALSE]
  keep <- colnames(d)[apply(d, 2, function(x) sd(x, na.rm = TRUE) > 0)]
  bind_rows(lapply(FACTOR_NAMES, function(k) {
    rho <- suppressWarnings(cor(factors_matrix[samples, k], d[, keep], method = "spearman"))[1, ]
    data.frame(factor = fshort(k), comparison = comparison, taxon_id = keep, rho = rho)
  }))
}
fac_bact <- bind_rows(bact_assoc(lock$delta_w_base, "baseline (ref - start)"),
                      bact_assoc(lock$delta_w_traj, "trajectory (hat - start)"),
                      bact_assoc(lock$delta_w_conv, "convergence (hat - ref)")) %>%
  mutate(bacterium = name_or_id(taxon_id, newNAMS))

# Top 5 bacteria per factor and comparison
tab_fac_bact <- fac_bact %>%
  group_by(factor, comparison) %>%
  slice_max(abs(rho), n = 5, with_ties = FALSE) %>%
  ungroup() %>%
  arrange(factor, comparison, desc(abs(rho)))
knitr::kable(tab_fac_bact %>% select(factor, comparison, bacterium, rho), digits = 2,
             caption = "Bacteria whose weight change is most correlated with each factor (Spearman, 32 trajectories).")
```

| factor | comparison | bacterium | rho |
|:---|:---|:---|---:|
| F1 | baseline (ref - start) | Veillonella_atypica_ACS-049-V-Sch6 | 0.62 |
| F1 | baseline (ref - start) | Eubacterium_ramulus_ATCC_29099 | -0.62 |
| F1 | baseline (ref - start) | Fusobacterium_vincentii_4_1_13 | 0.60 |
| F1 | baseline (ref - start) | Solobacterium_moorei_DSM_22971 | -0.59 |
| F1 | baseline (ref - start) | Haemophilus_sputorum_CCUG_13788 | 0.57 |
| F1 | convergence (hat - ref) | Fusobacterium_vincentii_4_1_13 | -0.60 |
| F1 | convergence (hat - ref) | Leuconostoc_mesenteroides_subsp.\_cremoris_ATCC_19254 | 0.55 |
| F1 | convergence (hat - ref) | Fructilactobacillus_sanfranciscensis_TMW_1.1304 | 0.55 |
| F1 | convergence (hat - ref) | Stomatobaculum_longum | 0.55 |
| F1 | convergence (hat - ref) | Lachnoanaerobaculum_sp.\_ICM7 | 0.55 |
| F1 | trajectory (hat - start) | Streptococcus_salivarius_JIM8777 | 0.60 |
| F1 | trajectory (hat - start) | Eubacterium_ramulus_ATCC_29099 | -0.54 |
| F1 | trajectory (hat - start) | Bacteroides_eggerthii_DSM_20697 | -0.53 |
| F1 | trajectory (hat - start) | Phocaeicola_vulgatus_ATCC_8482 | -0.49 |
| F1 | trajectory (hat - start) | Coprococcus_comes_ATCC_27758 | -0.49 |
| F2 | baseline (ref - start) | Streptococcus_gordonii_Challis_CH1 | 0.82 |
| F2 | baseline (ref - start) | \[Clostridium\]\_nexile_DSM_1787 | 0.80 |
| F2 | baseline (ref - start) | Streptococcus_infantis_ATCC_700779 | 0.80 |
| F2 | baseline (ref - start) | Rothia_dentocariosa_ATCC_17931 | 0.79 |
| F2 | baseline (ref - start) | Schaalia_dentiphila_ATCC_17982 | 0.77 |
| F2 | convergence (hat - ref) | Streptococcus_infantis_ATCC_700779 | -0.86 |
| F2 | convergence (hat - ref) | Streptococcus_gordonii_Challis_CH1 | -0.82 |
| F2 | convergence (hat - ref) | \[Clostridium\]\_nexile_DSM_1787 | -0.81 |
| F2 | convergence (hat - ref) | Veillonella_dispar_ATCC_17748 | -0.79 |
| F2 | convergence (hat - ref) | Rothia_dentocariosa_ATCC_17931 | -0.79 |
| F2 | trajectory (hat - start) | Roseburia_intestinalis_L1-82 | -0.71 |
| F2 | trajectory (hat - start) | Bacteroides_eggerthii_DSM_20697 | 0.69 |
| F2 | trajectory (hat - start) | Agathobacter_rectalis_M104/1 | -0.62 |
| F2 | trajectory (hat - start) | Bacteroides_uniformis_ATCC_8492 | 0.55 |
| F2 | trajectory (hat - start) | Bacteroides_ovatus_ATCC_8483 | -0.55 |
| F3 | baseline (ref - start) | Streptococcus_sanguinis_SK36 | 0.66 |
| F3 | baseline (ref - start) | Veillonella_parvula | 0.63 |
| F3 | baseline (ref - start) | Bacteroides_fragilis_3_1_12 | -0.60 |
| F3 | baseline (ref - start) | Lachnospiraceae_bacterium_1_1_57FAA | 0.59 |
| F3 | baseline (ref - start) | Streptococcus_pneumoniae_ST556 | 0.58 |
| F3 | convergence (hat - ref) | Ruminococcus_bromii_L2-63 | 0.70 |
| F3 | convergence (hat - ref) | Solobacterium_moorei_DSM_22971 | -0.67 |
| F3 | convergence (hat - ref) | Streptococcus_constellatus_subsp.\_pharyngis_SK1060 | 0.58 |
| F3 | convergence (hat - ref) | Pseudomonas_aeruginosa_NCGM2.S1 | 0.58 |
| F3 | convergence (hat - ref) | Alloscardovia_omnicolens_DSM_21503 | 0.58 |
| F3 | trajectory (hat - start) | Dorea_formicigenerans_ATCC_27755 | 0.69 |
| F3 | trajectory (hat - start) | \[Eubacterium\]\_siraeum_DSM_15702 | -0.61 |
| F3 | trajectory (hat - start) | Agathobacter_rectalis_M104/1 | 0.56 |
| F3 | trajectory (hat - start) | Eubacterium_ramulus_ATCC_29099 | 0.54 |
| F3 | trajectory (hat - start) | Solobacterium_moorei_F0204 | 0.52 |
| F4 | baseline (ref - start) | Agathobacter_rectalis_M104/1 | 0.64 |
| F4 | baseline (ref - start) | Phocaeicola_massiliensis | 0.51 |
| F4 | baseline (ref - start) | Roseburia_inulinivorans_DSM_16841 | 0.49 |
| F4 | baseline (ref - start) | Granulicatella_adiacens_ATCC_49175 | 0.45 |
| F4 | baseline (ref - start) | Peptostreptococcus_anaerobius_VPI_4330 | 0.44 |
| F4 | convergence (hat - ref) | Agathobacter_rectalis_M104/1 | -0.55 |
| F4 | convergence (hat - ref) | Alistipes_shahii_WAL_8301 | -0.52 |
| F4 | convergence (hat - ref) | Roseburia_intestinalis_L1-82 | 0.51 |
| F4 | convergence (hat - ref) | Bacteroides_fragilis_3_1_12 | 0.49 |
| F4 | convergence (hat - ref) | Streptococcus_oralis_Uo5 | -0.49 |
| F4 | trajectory (hat - start) | Agathobacter_rectalis_M104/1 | 0.63 |
| F4 | trajectory (hat - start) | Alistipes_communis | -0.53 |
| F4 | trajectory (hat - start) | Roseburia_inulinivorans_DSM_16841 | 0.49 |
| F4 | trajectory (hat - start) | Lachnospiraceae_bacterium_9_1_43BFAA | -0.46 |
| F4 | trajectory (hat - start) | Segatella_copri_DSM_18205 | -0.46 |
| F5 | baseline (ref - start) | Agathobacter_rectalis_M104/1 | 0.75 |
| F5 | baseline (ref - start) | Parabacteroides_merdae_ATCC_43184 | -0.60 |
| F5 | baseline (ref - start) | Bifidobacterium_bifidum_PRL2010 | 0.54 |
| F5 | baseline (ref - start) | Phocaeicola_coprocola | 0.53 |
| F5 | baseline (ref - start) | Peptostreptococcus_anaerobius_VPI_4330 | 0.52 |
| F5 | convergence (hat - ref) | Solobacterium_moorei_F0204 | 0.54 |
| F5 | convergence (hat - ref) | Catenibacterium_mitsuokai_DSM_15897 | 0.53 |
| F5 | convergence (hat - ref) | Peptostreptococcus_anaerobius_VPI_4330 | -0.52 |
| F5 | convergence (hat - ref) | Phocaeicola_coprocola | -0.52 |
| F5 | convergence (hat - ref) | Thomasclavelia_ramosa | 0.51 |
| F5 | trajectory (hat - start) | Agathobacter_rectalis_M104/1 | 0.75 |
| F5 | trajectory (hat - start) | Parabacteroides_merdae_ATCC_43184 | -0.56 |
| F5 | trajectory (hat - start) | Solobacterium_moorei_F0204 | 0.54 |
| F5 | trajectory (hat - start) | Hungatella_hathewayi_12489931 | -0.53 |
| F5 | trajectory (hat - start) | Eggerthella_lenta_DSM_2243 | -0.51 |

Bacteria whose weight change is most correlated with each factor
(Spearman, 32 trajectories).

``` r
# Agathobacter rectalis on every factor
ar_id <- names(newNAMS)[grepl("rectalis", newNAMS)]
if (!length(ar_id)) ar_id <- colnames(lock$delta_w_traj)[grepl("rectalis", colnames(lock$delta_w_traj))]
tab_fac_ar <- fac_bact %>% filter(taxon_id %in% ar_id) %>%
  tidyr::pivot_wider(id_cols = comparison, names_from = factor, values_from = rho)
knitr::kable(tab_fac_ar, digits = 2, caption = "Correlation of each factor with the weight change of A. rectalis.")
```

| comparison               |   F1 |    F2 |    F3 |    F4 |    F5 |
|:-------------------------|-----:|------:|------:|------:|------:|
| baseline (ref - start)   | 0.06 | -0.62 |  0.55 |  0.64 |  0.75 |
| trajectory (hat - start) | 0.06 | -0.62 |  0.56 |  0.63 |  0.75 |
| convergence (hat - ref)  | 0.40 |  0.12 | -0.12 | -0.55 | -0.26 |

Correlation of each factor with the weight change of A. rectalis.

``` r
# How much of each factor is explained by the attractor
attractor <- factor(metadata$attractor_id[match(samples, metadata$sample)])
tab_fac_attr <- data.frame(
  factor = fshort(FACTOR_NAMES),
  R2_attractor = sapply(FACTOR_NAMES, function(k)
    summary(lm(factors_matrix[samples, k] ~ attractor))$r.squared),
  R2_adj_attractor = sapply(FACTOR_NAMES, function(k)
    summary(lm(factors_matrix[samples, k] ~ attractor))$adj.r.squared),
  row.names = NULL)
knitr::kable(tab_fac_attr, digits = 2,
             caption = "Share of each factor's variance explained by the attractor (R² and adjusted R² of a linear model).")
```

| factor | R2_attractor | R2_adj_attractor |
|:-------|-------------:|-----------------:|
| F1     |         0.92 |             0.89 |
| F2     |         0.85 |             0.79 |
| F3     |         0.62 |             0.49 |
| F4     |         0.28 |             0.03 |
| F5     |         0.13 |            -0.17 |

Share of each factor’s variance explained by the attractor (R² and
adjusted R² of a linear model).

``` r
for (nm in c("tab_fac_bact", "tab_fac_ar", "tab_fac_attr"))
  write.csv(get(nm), paste0(OUT_PREFIX, "_factorChar_", sub("tab_fac_", "", nm), ".csv"), row.names = FALSE)
```

The bacteria of the two driver figures (same selection rule as document
03: 15 pairs per factor, at most 3 metabolites per bacterium), with
their correlation with each factor.

``` r
fig_taxa <- function(view) weights_df %>% filter(view == !!view) %>%
  group_by(factor, taxon_id) %>% slice_max(abs(weight), n = 3, with_ties = FALSE) %>%
  group_by(factor) %>% slice_max(abs(weight), n = 15, with_ties = FALSE) %>%
  ungroup() %>% pull(taxon_id) %>% unique()

fig_rho <- function(view, comp_pattern) fac_bact %>%
  filter(taxon_id %in% fig_taxa(view), grepl(comp_pattern, comparison)) %>%
  mutate(cell = sprintf("%.2f%s", rho, ifelse(abs(rho) >= 0.6, " *", ""))) %>%
  tidyr::pivot_wider(id_cols = c(bacterium, comparison), names_from = factor, values_from = cell) %>%
  arrange(bacterium)

tab_fig_traj <- fig_rho(VIEW_TRAJ,    "^trajectory|^baseline")
tab_fig_conv <- fig_rho(VIEW_CNVRGNZ, "^convergence|^baseline")
knitr::kable(tab_fig_traj, caption = "Bacteria of the trajectory-view figure: Spearman correlation with each factor (* |rho| >= 0.6).")
```

| bacterium | comparison | F1 | F2 | F3 | F4 | F5 |
|:---|:---|:---|:---|:---|:---|:---|
| Agathobacter_rectalis_M104/1 | baseline (ref - start) | 0.06 | -0.62 \* | 0.55 | 0.64 \* | 0.75 \* |
| Agathobacter_rectalis_M104/1 | trajectory (hat - start) | 0.06 | -0.62 \* | 0.56 | 0.63 \* | 0.75 \* |
| Alistipes_onderdonkii_WAL_8169 | baseline (ref - start) | -0.12 | 0.10 | -0.42 | -0.13 | -0.14 |
| Alistipes_onderdonkii_WAL_8169 | trajectory (hat - start) | -0.02 | 0.09 | -0.42 | -0.10 | -0.21 |
| Anaerostipes_hadrus_ATCC_29173 | baseline (ref - start) | -0.19 | -0.09 | -0.36 | 0.02 | -0.09 |
| Anaerostipes_hadrus_ATCC_29173 | trajectory (hat - start) | -0.13 | -0.06 | -0.09 | -0.04 | -0.12 |
| Bacteroides_eggerthii_DSM_20697 | baseline (ref - start) | -0.55 | 0.68 \* | 0.39 | 0.05 | 0.01 |
| Bacteroides_eggerthii_DSM_20697 | trajectory (hat - start) | -0.53 | 0.69 \* | 0.36 | -0.06 | -0.10 |
| Bacteroides_intestinalis_DSM_17393 | baseline (ref - start) | 0.16 | 0.07 | 0.04 | -0.12 | -0.15 |
| Bacteroides_intestinalis_DSM_17393 | trajectory (hat - start) | 0.22 | 0.11 | -0.06 | -0.30 | -0.36 |
| Bacteroides_ovatus_ATCC_8483 | baseline (ref - start) | 0.01 | -0.57 | 0.11 | -0.00 | 0.03 |
| Bacteroides_ovatus_ATCC_8483 | trajectory (hat - start) | 0.07 | -0.55 | 0.18 | 0.09 | 0.04 |
| Bacteroides_uniformis_ATCC_8492 | baseline (ref - start) | -0.46 | 0.54 | -0.12 | -0.15 | -0.18 |
| Bacteroides_uniformis_ATCC_8492 | trajectory (hat - start) | -0.46 | 0.55 | -0.13 | -0.14 | -0.18 |
| Bacteroides_xylanisolvens_SD_CC_1b | baseline (ref - start) | -0.27 | 0.58 | 0.16 | -0.18 | -0.01 |
| Bacteroides_xylanisolvens_SD_CC_1b | trajectory (hat - start) | -0.10 | 0.44 | 0.02 | -0.21 | -0.24 |
| Dorea_formicigenerans_ATCC_27755 | baseline (ref - start) | -0.08 | 0.25 | 0.55 | 0.08 | 0.21 |
| Dorea_formicigenerans_ATCC_27755 | trajectory (hat - start) | -0.27 | 0.27 | 0.69 \* | 0.26 | 0.17 |
| Mediterraneibacter_gnavus_ATCC_29149 | baseline (ref - start) | 0.19 | 0.41 | 0.33 | -0.00 | -0.13 |
| Mediterraneibacter_gnavus_ATCC_29149 | trajectory (hat - start) | 0.45 | 0.22 | 0.18 | -0.17 | -0.21 |
| Parabacteroides_merdae_ATCC_43184 | baseline (ref - start) | -0.25 | 0.08 | -0.13 | 0.02 | -0.60 |
| Parabacteroides_merdae_ATCC_43184 | trajectory (hat - start) | -0.28 | 0.06 | -0.07 | 0.09 | -0.56 |
| Phocaeicola_vulgatus_ATCC_8482 | baseline (ref - start) | -0.48 | 0.20 | -0.12 | 0.10 | 0.19 |
| Phocaeicola_vulgatus_ATCC_8482 | trajectory (hat - start) | -0.49 | 0.20 | -0.12 | 0.11 | 0.17 |
| Roseburia_intestinalis_L1-82 | baseline (ref - start) | 0.22 | -0.68 \* | 0.36 | 0.16 | 0.23 |
| Roseburia_intestinalis_L1-82 | trajectory (hat - start) | 0.27 | -0.71 \* | 0.36 | 0.18 | 0.21 |
| Ruminococcus_sp.\_5_1_39BFAA | baseline (ref - start) | -0.51 | 0.45 | 0.49 | 0.06 | 0.14 |
| Ruminococcus_sp.\_5_1_39BFAA | trajectory (hat - start) | -0.40 | 0.45 | 0.29 | -0.08 | 0.04 |
| \[Ruminococcus\]\_torques_ATCC_27756 | baseline (ref - start) | -0.36 | 0.44 | -0.00 | -0.12 | -0.32 |
| \[Ruminococcus\]\_torques_ATCC_27756 | trajectory (hat - start) | -0.29 | 0.39 | 0.13 | -0.03 | -0.26 |

Bacteria of the trajectory-view figure: Spearman correlation with each
factor (\* \|rho\| \>= 0.6).

``` r
knitr::kable(tab_fig_conv, caption = "Bacteria of the convergence-view figure: Spearman correlation with each factor (* |rho| >= 0.6).")
```

| bacterium | comparison | F1 | F2 | F3 | F4 | F5 |
|:---|:---|:---|:---|:---|:---|:---|
| Anaerostipes_hadrus | baseline (ref - start) | -0.00 | 0.04 | 0.10 | -0.07 | 0.11 |
| Anaerostipes_hadrus | convergence (hat - ref) | -0.23 | -0.19 | -0.23 | 0.11 | 0.21 |
| Bacteroides_cellulosilyticus_DSM_14838 | baseline (ref - start) | 0.35 | -0.04 | -0.10 | 0.02 | -0.06 |
| Bacteroides_cellulosilyticus_DSM_14838 | convergence (hat - ref) | -0.49 | 0.10 | -0.07 | -0.03 | -0.04 |
| Escherichia_coli_K-12_MG1655 | baseline (ref - start) | -0.01 | 0.39 | -0.25 | 0.14 | -0.18 |
| Escherichia_coli_K-12_MG1655 | convergence (hat - ref) | 0.07 | -0.42 | -0.02 | -0.33 | -0.08 |
| Escherichia_coli_Nissle_1917 | convergence (hat - ref) | -0.17 | 0.44 | 0.03 | 0.42 | -0.06 |
| Fructilactobacillus_sanfranciscensis_TMW_1.1304 | baseline (ref - start) | -0.55 | 0.73 \* | 0.44 | -0.05 | -0.02 |
| Fructilactobacillus_sanfranciscensis_TMW_1.1304 | convergence (hat - ref) | 0.55 | -0.73 \* | -0.44 | 0.05 | 0.02 |
| Fusobacterium_necrophorum_D12 | convergence (hat - ref) | 0.30 | -0.38 | 0.35 | 0.42 | -0.04 |
| Fusobacterium_vincentii_4_1_13 | baseline (ref - start) | 0.60 | 0.06 | -0.11 | -0.02 | -0.16 |
| Fusobacterium_vincentii_4_1_13 | convergence (hat - ref) | -0.60 | -0.06 | 0.11 | 0.01 | 0.18 |
| Gemella_morbillorum_M424 | baseline (ref - start) | 0.51 | 0.18 | 0.03 | 0.15 | -0.17 |
| Gemella_morbillorum_M424 | convergence (hat - ref) | 0.35 | -0.02 | 0.31 | 0.08 | 0.07 |
| Gordonibacter_pamelaeae | baseline (ref - start) | 0.31 | -0.39 | 0.03 | -0.19 | 0.10 |
| Gordonibacter_pamelaeae | convergence (hat - ref) | -0.37 | 0.30 | -0.08 | 0.37 | 0.24 |
| Lactobacillus_helveticus_CNRZ32 | convergence (hat - ref) | 0.16 | 0.25 | 0.15 | -0.02 | 0.01 |
| Oscillibacter_sp.\_KLE_1745 | baseline (ref - start) | -0.35 | 0.57 | 0.27 | -0.28 | -0.15 |
| Oscillibacter_sp.\_KLE_1745 | convergence (hat - ref) | 0.35 | -0.57 | -0.27 | 0.28 | 0.15 |
| Phocaeicola_dorei_DSM_17855 | baseline (ref - start) | -0.01 | -0.09 | -0.42 | -0.00 | -0.12 |
| Phocaeicola_dorei_DSM_17855 | convergence (hat - ref) | 0.20 | -0.25 | 0.56 | 0.00 | 0.10 |
| Phocaeicola_vulgatus_ATCC_8482 | baseline (ref - start) | -0.48 | 0.20 | -0.12 | 0.10 | 0.19 |
| Phocaeicola_vulgatus_ATCC_8482 | convergence (hat - ref) | -0.25 | -0.29 | -0.22 | 0.22 | 0.19 |
| Ruminococcus_bromii_L2-63 | baseline (ref - start) | 0.37 | -0.48 | -0.10 | -0.16 | 0.05 |
| Ruminococcus_bromii_L2-63 | convergence (hat - ref) | -0.05 | -0.04 | 0.70 \* | 0.30 | 0.18 |
| Streptococcus_gordonii_Challis_CH1 | baseline (ref - start) | -0.45 | 0.82 \* | 0.08 | -0.02 | -0.15 |
| Streptococcus_gordonii_Challis_CH1 | convergence (hat - ref) | 0.48 | -0.82 \* | -0.11 | -0.01 | 0.12 |
| Streptococcus_salivarius_JIM8777 | baseline (ref - start) | 0.27 | -0.19 | -0.03 | -0.06 | -0.02 |
| Streptococcus_salivarius_JIM8777 | convergence (hat - ref) | 0.50 | 0.03 | 0.01 | -0.18 | -0.23 |
| Thomasclavelia_ramosa | baseline (ref - start) | 0.26 | -0.16 | 0.05 | 0.40 | -0.33 |
| Thomasclavelia_ramosa | convergence (hat - ref) | -0.15 | -0.01 | -0.17 | -0.44 | 0.51 |
| \[Clostridium\]\_clostridioforme_CM201 | baseline (ref - start) | -0.51 | 0.52 | 0.12 | 0.04 | 0.04 |
| \[Clostridium\]\_clostridioforme_CM201 | convergence (hat - ref) | 0.53 | -0.45 | -0.06 | -0.02 | 0.00 |
| \[Clostridium\]\_nexile_DSM_1787 | baseline (ref - start) | -0.14 | 0.80 \* | 0.08 | 0.04 | -0.23 |
| \[Clostridium\]\_nexile_DSM_1787 | convergence (hat - ref) | 0.12 | -0.81 \* | -0.08 | -0.03 | 0.22 |

Bacteria of the convergence-view figure: Spearman correlation with each
factor (\* \|rho\| \>= 0.6).

``` r
write.csv(tab_fig_traj, paste0(OUT_PREFIX, "_factorChar_figTraj.csv"), row.names = FALSE)
write.csv(tab_fig_conv, paste0(OUT_PREFIX, "_factorChar_figConv.csv"), row.names = FALSE)
```

Check of one reading of Factor 2: do the trajectories at its positive
end gain *Bacteroides eggerthii*?

``` r
# B. eggerthii: change along the trajectory vs position on Factor 2, all 32 trajectories
be_id <- colnames(lock$delta_w_traj)[grepl("eggerthii", name_or_id(colnames(lock$delta_w_traj), newNAMS))]
stopifnot(length(be_id) == 1)

check_be <- data.frame(
  trajectory = samples,
  attractor  = metadata$attractor_id[match(samples, metadata$sample)],
  route      = metadata$route[match(samples, metadata$sample)],
  F2         = factors_matrix[samples, "Factor2"],
  dw_base    = lock$delta_w_base[samples, be_id],   # wRef − wStart
  dw_traj    = lock$delta_w_traj[samples, be_id],   # wHat − wStart
  dw_conv    = lock$delta_w_conv[samples, be_id],   # wHat − wRef
  row.names  = NULL) %>%
  arrange(desc(F2))
knitr::kable(check_be, digits = 3,
             caption = "B. eggerthii weight change per trajectory, sorted by Factor 2 (highest first).")
```

| trajectory  | attractor | route   |     F2 | dw_base | dw_traj | dw_conv |
|:------------|:----------|:--------|-------:|--------:|--------:|--------:|
| hea2_pat1   | pat1      | Route_4 |  2.088 |  42.366 |  42.662 |   0.296 |
| hea25_pat1  | pat1      | Route_4 |  1.854 |  40.942 |  41.118 |   0.176 |
| hea19_pat1  | pat1      | Route_4 |  1.587 |  42.398 |  42.061 |  -0.336 |
| hea14_pat1  | pat1      | Route_4 |  1.578 |  41.896 |  41.959 |   0.063 |
| hea17_pat1  | pat1      | Route_4 |  1.534 |  42.309 |  42.015 |  -0.293 |
| hea9_pat1   | pat1      | Route_4 |  1.497 |  42.163 |  42.223 |   0.060 |
| hea26_pat8  | pat8      | Route_5 |  0.738 |   0.000 |   0.000 |   0.000 |
| hea6_pat1   | pat1      | Route_4 |  0.622 |  18.447 |  18.259 |  -0.188 |
| hea27_pat6  | pat6      | Route_6 |  0.618 |   0.000 |   0.000 |   0.000 |
| hea13_pat1  | pat1      | Route_4 |  0.459 |  19.387 |  19.583 |   0.196 |
| hea32_pat8  | pat8      | Route_5 |  0.450 |   0.000 |   0.000 |   0.000 |
| hea7_pat6   | pat6      | Route_6 | -0.032 |   0.000 |   0.000 |   0.000 |
| hea24_pat6  | pat6      | Route_6 | -0.113 |   0.000 |   0.000 |   0.000 |
| hea31_pat8  | pat8      | Route_2 | -0.148 |  -0.001 |   0.069 |   0.070 |
| hea1_pat17  | pat17     | Route_4 | -0.272 |   4.376 |   4.510 |   0.134 |
| hea23_pat11 | pat11     | Route_1 | -0.421 |   0.000 |   0.000 |   0.000 |
| hea28_pat8  | pat8      | Route_1 | -0.435 |  -0.322 |  -0.105 |   0.217 |
| hea18_pat9  | pat9      | Route_1 | -0.482 |   0.000 |   0.000 |   0.000 |
| hea3_pat9   | pat9      | Route_1 | -0.508 |   0.000 |   0.000 |   0.000 |
| hea21_pat11 | pat11     | Route_1 | -0.520 |   0.000 |   0.000 |   0.000 |
| hea5_pat9   | pat9      | Route_7 | -0.523 |   0.000 |   0.000 |   0.000 |
| hea11_pat18 | pat18     | Route_3 | -0.619 |   0.459 |   0.481 |   0.022 |
| hea29_pat8  | pat8      | Route_1 | -0.641 |  -3.994 |  -3.966 |   0.029 |
| hea4_pat8   | pat8      | Route_3 | -0.670 |  -0.009 |  -0.009 |   0.000 |
| hea10_pat13 | pat13     | Route_3 | -0.682 |   0.002 |   0.000 |  -0.002 |
| hea15_pat9  | pat9      | Route_3 | -0.779 |  -0.011 |   0.268 |   0.279 |
| hea20_pat9  | pat9      | Route_3 | -0.886 |  -2.815 |  -2.716 |   0.099 |
| hea16_pat10 | pat10     | Route_3 | -0.907 |   0.000 |   0.000 |   0.000 |
| hea30_pat10 | pat10     | Route_3 | -1.011 |   0.000 |   0.000 |   0.000 |
| hea22_pat10 | pat10     | Route_3 | -1.097 |   0.000 |   0.000 |   0.000 |
| hea8_pat10  | pat10     | Route_3 | -1.110 |   0.000 |   0.000 |   0.000 |
| hea12_pat10 | pat10     | Route_3 | -1.168 |  -2.311 |  -2.311 |   0.000 |

B. eggerthii weight change per trajectory, sorted by Factor 2 (highest
first).

``` r
# Summary per attractor: mean F2 and how many trajectories gain B. eggerthii
knitr::kable(check_be %>% group_by(attractor) %>%
               summarise(n = n(), mean_F2 = mean(F2), mean_dw_traj = mean(dw_traj),
                         n_gain = sum(dw_traj > 0), .groups = "drop") %>%
               arrange(desc(mean_F2)),
             digits = 3, caption = "Per attractor: mean F2 and B. eggerthii change.")
```

| attractor |   n | mean_F2 | mean_dw_traj | n_gain |
|:----------|----:|--------:|-------------:|-------:|
| pat1      |   8 |   1.402 |       36.235 |      8 |
| pat6      |   3 |   0.158 |        0.000 |      0 |
| pat8      |   6 |  -0.118 |       -0.669 |      1 |
| pat17     |   1 |  -0.272 |        4.510 |      1 |
| pat11     |   2 |  -0.471 |        0.000 |      0 |
| pat18     |   1 |  -0.619 |        0.481 |      1 |
| pat9      |   5 |  -0.636 |       -0.489 |      1 |
| pat13     |   1 |  -0.682 |        0.000 |      0 |
| pat10     |   5 |  -1.059 |       -0.462 |      0 |

Per attractor: mean F2 and B. eggerthii change.

## Equifinality: contributions per trajectory

Everything above is at the cohort level: weights, drivers and
discriminant features say which features matter for a factor across all
32 trajectories. The contribution $C_{ij} = (Y_{ij} - \bar{Y}_j)\,W_j$
works at the level of a single trajectory: it splits a trajectory’s
position on a factor into the contributions of its features, summed here
per bacterium. It answers *why is trajectory i high on this factor?*,
and shows whether two trajectories with the same score got there through
different bacteria, which is equifinality. Weights alone cannot show it,
since a weight is the same for every trajectory.

Reading the summary table:

- **decomposition_cor**: correlation between the summed contributions
  and the factor scores. Above about 0.8 the contributions are a
  faithful decomposition of the scores; below, interpret that factor’s
  table with care.
- **overlap_high_end / overlap_low_end**: mean overlap (Jaccard) of the
  top bacteria between trajectories at the same end of a factor. A low
  value means the same end is reached through different bacteria.
- **role**: the bacterium’s role in that trajectory (an extra used by
  the estimate, a kept bacterium of the healthy start, and so on).

``` r
EQ_N_TRAJ <- 6   # trajectories at each end of a factor
EQ_TOP_N  <- 10   # top contributing bacteria per trajectory

views_scaled <- lock$views_scaled                         # features × trajectories, per view
W_all <- get_weights(mofa_model, views = "all", factors = "all")

# Contribution of each bacterium to each trajectory's score on factor fc:
# C_ij = (Y_ij - mean_j) * W_j, summed over the compound features of the bacterium
contrib_by_bacterium <- function(fc) {
  #bind_rows(lapply(names(views_scaled), function(v) {
    bind_rows(lapply(views_names(mofa_model), function(v) {   # only the views the model was trained on
    Y  <- views_scaled[[v]][, samples, drop = FALSE]
    Yc <- Y - rowMeans(Y)                                 # MOFA centres each feature
    w  <- W_all[[v]][, fc]
    names(w) <- sub(SUFFIX_RX, "", names(w))              # suffix only on shared features
    w  <- w[rownames(Yc)]
    stopifnot(!anyNA(w))                                  # every training feature has a weight
    Cb <- rowsum(Yc * w, sub("^dGRNLR_[^_]+_(.+)$", "\\1", rownames(Yc)))   # bacterium × trajectory
    data.frame(view = v, taxon = rep(rownames(Cb), ncol(Cb)),
               sample = rep(colnames(Cb), each = nrow(Cb)), contrib = as.vector(Cb))
  }))
}

equifinality_table <- function(fc) {
  z  <- factors_matrix[, fc]
  cb <- contrib_by_bacterium(fc)
  check <- cor(tapply(cb$contrib, cb$sample, sum)[samples], z)
  ends  <- c(names(sort(z, decreasing = TRUE))[1:EQ_N_TRAJ], names(sort(z))[1:EQ_N_TRAJ])

  tab <- cb %>%
    filter(sample %in% ends) %>%
    mutate(score = z[sample], aligned = contrib * sign(score)) %>%   # push in the direction of the score
    group_by(sample) %>%
    slice_max(aligned, n = EQ_TOP_N, with_ties = FALSE) %>%
    mutate(rank = row_number()) %>%
    ungroup() %>%
    mutate(end     = ifelse(score > 0, "high", "low"),
           species = short_name(name_or_id(taxon, newNAMS)),
           role    = lock$taxon_role[cbind(sample, taxon)],
           route   = as.character(metadata$route[match(sample, metadata$sample)])) %>%
    arrange(desc(score), rank) %>%
    select(end, sample, route, score, rank, species, view, role, contrib)

  # Equifinality index: mean overlap (Jaccard) of the top bacteria between
  # trajectories at the same end; low overlap = same end point, different bacteria
  jac <- sapply(c("high", "low"), function(e) {
    sets <- split(tab$species[tab$end == e], tab$sample[tab$end == e])
    pr <- combn(names(sets), 2)
    mean(apply(pr, 2, function(p) length(intersect(sets[[p[1]]], sets[[p[2]]])) /
                                  length(union(sets[[p[1]]], sets[[p[2]]]))))
  })
  list(table = tab, check = check, jaccard = jac)
}

eq <- setNames(lapply(FACTOR_NAMES, equifinality_table), FACTOR_NAMES)

kable(data.frame(factor = FACTOR_NAMES,
                 decomposition_cor = sapply(eq, `[[`, "check"),
                 overlap_high_end  = sapply(eq, function(e) e$jaccard[["high"]]),
                 overlap_low_end   = sapply(eq, function(e) e$jaccard[["low"]])),
      digits = 2, row.names = FALSE,
      caption = "Decomposition check and overlap of top bacteria between trajectories at each end")
```

| factor  | decomposition_cor | overlap_high_end | overlap_low_end |
|:--------|------------------:|-----------------:|----------------:|
| Factor1 |              0.99 |             0.39 |            0.44 |
| Factor2 |              0.97 |             0.37 |            0.49 |
| Factor3 |              0.97 |             0.33 |            0.38 |
| Factor4 |              0.95 |             0.18 |            0.33 |
| Factor5 |              0.97 |             0.27 |            0.28 |

Decomposition check and overlap of top bacteria between trajectories at
each end

``` r
for (fc in FACTOR_NAMES)
  print(kable(eq[[fc]]$table, digits = 3, row.names = FALSE,
              caption = sprintf("%s — top %d contributing bacteria per trajectory", fc, EQ_TOP_N)))
```

    Table: Factor1 — top 10 contributing bacteria per trajectory

    |end  |sample      |route   |  score| rank|species                       |view            |role                |  contrib|
    |:----|:-----------|:-------|------:|----:|:-----------------------------|:---------------|:-------------------|--------:|
    |high |hea27_pat6  |Route_6 |  7.234|    1|M. gnavus ATCC 29149          |hat_minus_start |shared_kept         | 1079.187|
    |high |hea27_pat6  |Route_6 |  7.234|    2|P. merdae ATCC 43184          |hat_minus_start |start_only_kept     |  343.210|
    |high |hea27_pat6  |Route_6 |  7.234|    3|S. salivarius JIM8777         |hat_minus_ref   |start_only_kept     |  320.645|
    |high |hea27_pat6  |Route_6 |  7.234|    4|B. ovatus ATCC 8483           |hat_minus_ref   |start_only_kept     |  313.702|
    |high |hea27_pat6  |Route_6 |  7.234|    5|B. fragilis 3 1 12            |hat_minus_ref   |patient_only_missed |  294.691|
    |high |hea27_pat6  |Route_6 |  7.234|    6|[Clostridium] nexile DSM 1787 |hat_minus_ref   |patient_only_missed |  290.981|
    |high |hea27_pat6  |Route_6 |  7.234|    7|S. thermophilus LMG 18311     |hat_minus_ref   |patient_only_missed |  266.046|
    |high |hea27_pat6  |Route_6 |  7.234|    8|C. aerofaciens ATCC 25986     |hat_minus_ref   |patient_only_missed |  208.358|
    |high |hea27_pat6  |Route_6 |  7.234|    9|B. ovatus ATCC 8483           |hat_minus_start |start_only_kept     |  144.663|
    |high |hea27_pat6  |Route_6 |  7.234|   10|B. cellulosilyticus DSM 14838 |hat_minus_ref   |patient_only_missed |  135.497|
    |high |hea24_pat6  |Route_6 |  3.953|    1|M. gnavus ATCC 29149          |hat_minus_start |shared_kept         | 1089.664|
    |high |hea24_pat6  |Route_6 |  3.953|    2|[Clostridium] nexile DSM 1787 |hat_minus_ref   |patient_only_missed |  290.981|
    |high |hea24_pat6  |Route_6 |  3.953|    3|B. cellulosilyticus DSM 14838 |hat_minus_ref   |patient_only_missed |  135.497|
    |high |hea24_pat6  |Route_6 |  3.953|    4|B. stercoris ATCC 43183       |hat_minus_start |shared_kept         |   83.814|
    |high |hea24_pat6  |Route_6 |  3.953|    5|E. coli K-12 MG1655           |hat_minus_ref   |patient_only_missed |   74.017|
    |high |hea24_pat6  |Route_6 |  3.953|    6|V. parvula                    |hat_minus_ref   |patient_only_missed |   50.889|
    |high |hea24_pat6  |Route_6 |  3.953|    7|L. eligens ATCC 27750         |hat_minus_ref   |patient_only_missed |   45.577|
    |high |hea24_pat6  |Route_6 |  3.953|    8|P. vulgatus ATCC 8482         |hat_minus_ref   |shared_kept         |   42.451|
    |high |hea24_pat6  |Route_6 |  3.953|    9|S. salivarius JIM8777         |hat_minus_ref   |start_only_kept     |   40.657|
    |high |hea24_pat6  |Route_6 |  3.953|   10|B. adolescentis ATCC 15703    |hat_minus_start |start_only_dropped  |   40.495|
    |high |hea7_pat6   |Route_6 |  3.937|    1|M. gnavus ATCC 29149          |hat_minus_start |shared_kept         | 1083.031|
    |high |hea7_pat6   |Route_6 |  3.937|    2|[Clostridium] nexile DSM 1787 |hat_minus_ref   |patient_only_missed |  290.981|
    |high |hea7_pat6   |Route_6 |  3.937|    3|S. thermophilus LMG 18311     |hat_minus_ref   |patient_only_missed |  266.046|
    |high |hea7_pat6   |Route_6 |  3.937|    4|P. vulgatus ATCC 8482         |hat_minus_start |shared_kept         |  175.663|
    |high |hea7_pat6   |Route_6 |  3.937|    5|S. salivarius JIM8777         |hat_minus_ref   |start_only_kept     |  170.546|
    |high |hea7_pat6   |Route_6 |  3.937|    6|B. ovatus ATCC 8483           |hat_minus_ref   |start_only_kept     |  168.002|
    |high |hea7_pat6   |Route_6 |  3.937|    7|B. cellulosilyticus DSM 14838 |hat_minus_ref   |patient_only_missed |  135.497|
    |high |hea7_pat6   |Route_6 |  3.937|    8|B. caccae ATCC 43185          |hat_minus_ref   |patient_only_missed |  111.373|
    |high |hea7_pat6   |Route_6 |  3.937|    9|E. coli K-12 MG1655           |hat_minus_ref   |patient_only_missed |   74.017|
    |high |hea7_pat6   |Route_6 |  3.937|   10|F. vincentii 4 1 13           |hat_minus_ref   |patient_only_missed |   32.070|
    |low  |hea10_pat13 |Route_3 | -0.150|    1|M. gnavus ATCC 29149          |hat_minus_start |shared_kept         | -108.732|
    |low  |hea10_pat13 |Route_3 | -0.150|    2|[Clostridium] nexile DSM 1787 |hat_minus_ref   |start_only_dropped  |  -32.763|
    |low  |hea10_pat13 |Route_3 | -0.150|    3|B. fragilis 3 1 12            |hat_minus_ref   |absent              |  -29.222|
    |low  |hea10_pat13 |Route_3 | -0.150|    4|S. salivarius JIM8777         |hat_minus_ref   |absent              |  -28.726|
    |low  |hea10_pat13 |Route_3 | -0.150|    5|S. thermophilus LMG 18311     |hat_minus_ref   |shared_kept         |  -17.444|
    |low  |hea10_pat13 |Route_3 | -0.150|    6|B. thetaiotaomicron VPI-5482  |hat_minus_ref   |shared_kept         |  -16.912|
    |low  |hea10_pat13 |Route_3 | -0.150|    7|C. aerofaciens ATCC 25986     |hat_minus_ref   |absent              |  -14.085|
    |low  |hea10_pat13 |Route_3 | -0.150|    8|E. coli K-12 MG1655           |hat_minus_ref   |start_only_dropped  |  -13.327|
    |low  |hea10_pat13 |Route_3 | -0.150|    9|B. cellulosilyticus DSM 14838 |hat_minus_ref   |absent              |  -12.768|
    |low  |hea10_pat13 |Route_3 | -0.150|   10|B. ovatus ATCC 8483           |hat_minus_ref   |shared_kept         |   -9.071|
    |low  |hea20_pat9  |Route_3 | -0.276|    1|M. gnavus ATCC 29149          |hat_minus_start |start_only_kept     | -112.407|
    |low  |hea20_pat9  |Route_3 | -0.276|    2|B. ovatus ATCC 8483           |hat_minus_ref   |shared_kept         |  -39.597|
    |low  |hea20_pat9  |Route_3 | -0.276|    3|[Clostridium] nexile DSM 1787 |hat_minus_ref   |absent              |  -32.763|
    |low  |hea20_pat9  |Route_3 | -0.276|    4|S. thermophilus LMG 18311     |hat_minus_ref   |shared_kept         |  -23.825|
    |low  |hea20_pat9  |Route_3 | -0.276|    5|L. eligens ATCC 27750         |hat_minus_ref   |shared_kept         |  -20.039|
    |low  |hea20_pat9  |Route_3 | -0.276|    6|B. fragilis 3 1 12            |hat_minus_ref   |shared_kept         |  -16.418|
    |low  |hea20_pat9  |Route_3 | -0.276|    7|E. coli K-12 MG1655           |hat_minus_ref   |patient_only_missed |  -12.358|
    |low  |hea20_pat9  |Route_3 | -0.276|    8|B. caccae ATCC 43185          |hat_minus_ref   |shared_kept         |   -9.928|
    |low  |hea20_pat9  |Route_3 | -0.276|    9|B. bacterium 1 1 47           |hat_minus_ref   |patient_only_missed |   -8.714|
    |low  |hea20_pat9  |Route_3 | -0.276|   10|C. aerofaciens ATCC 25986     |hat_minus_ref   |shared_kept         |   -7.478|
    |low  |hea31_pat8  |Route_2 | -0.276|    1|M. gnavus ATCC 29149          |hat_minus_start |patient_only_missed | -112.657|
    |low  |hea31_pat8  |Route_2 | -0.276|    2|B. uniformis ATCC 8492        |hat_minus_start |shared_kept         |  -40.091|
    |low  |hea31_pat8  |Route_2 | -0.276|    3|B. ovatus ATCC 8483           |hat_minus_ref   |shared_kept         |  -37.283|
    |low  |hea31_pat8  |Route_2 | -0.276|    4|P. vulgatus ATCC 8482         |hat_minus_start |shared_kept         |  -33.947|
    |low  |hea31_pat8  |Route_2 | -0.276|    5|[Clostridium] nexile DSM 1787 |hat_minus_ref   |patient_only_missed |  -28.943|
    |low  |hea31_pat8  |Route_2 | -0.276|    6|B. fragilis 3 1 12            |hat_minus_ref   |shared_kept         |  -22.467|
    |low  |hea31_pat8  |Route_2 | -0.276|    7|B. cellulosilyticus DSM 14838 |hat_minus_ref   |start_only_kept     |  -17.102|
    |low  |hea31_pat8  |Route_2 | -0.276|    8|S. salivarius JIM8777         |hat_minus_ref   |start_only_kept     |  -15.410|
    |low  |hea31_pat8  |Route_2 | -0.276|    9|E. coli K-12 MG1655           |hat_minus_ref   |shared_kept         |  -14.777|
    |low  |hea31_pat8  |Route_2 | -0.276|   10|C. aerofaciens ATCC 25986     |hat_minus_ref   |start_only_dropped  |  -14.085|
    |low  |hea2_pat1   |Route_4 | -0.790|    1|B. eggerthii DSM 20697        |hat_minus_start |shared_kept         | -114.241|
    |low  |hea2_pat1   |Route_4 | -0.790|    2|M. gnavus ATCC 29149          |hat_minus_start |shared_kept         | -112.389|
    |low  |hea2_pat1   |Route_4 | -0.790|    3|B. ovatus ATCC 8483           |hat_minus_ref   |shared_dropped      |  -33.666|
    |low  |hea2_pat1   |Route_4 | -0.790|    4|B. uniformis ATCC 8492        |hat_minus_start |shared_kept         |  -29.988|
    |low  |hea2_pat1   |Route_4 | -0.790|    5|B. fragilis 3 1 12            |hat_minus_ref   |start_only_dropped  |  -29.222|
    |low  |hea2_pat1   |Route_4 | -0.790|    6|S. salivarius JIM8777         |hat_minus_ref   |start_only_dropped  |  -28.726|
    |low  |hea2_pat1   |Route_4 | -0.790|    7|[Clostridium] nexile DSM 1787 |hat_minus_ref   |patient_only_missed |  -26.814|
    |low  |hea2_pat1   |Route_4 | -0.790|    8|P. merdae ATCC 43184          |hat_minus_start |absent              |  -16.460|
    |low  |hea2_pat1   |Route_4 | -0.790|    9|C. aerofaciens ATCC 25986     |hat_minus_ref   |start_only_dropped  |  -14.085|
    |low  |hea2_pat1   |Route_4 | -0.790|   10|E. coli K-12 MG1655           |hat_minus_ref   |shared_kept         |  -13.124|
    |low  |hea17_pat1  |Route_4 | -0.819|    1|B. eggerthii DSM 20697        |hat_minus_start |shared_kept         | -112.049|
    |low  |hea17_pat1  |Route_4 | -0.819|    2|M. gnavus ATCC 29149          |hat_minus_start |shared_kept         | -103.797|
    |low  |hea17_pat1  |Route_4 | -0.819|    3|B. cellulosilyticus DSM 14838 |hat_minus_ref   |start_only_kept     |  -45.485|
    |low  |hea17_pat1  |Route_4 | -0.819|    4|B. uniformis ATCC 8492        |hat_minus_start |shared_kept         |  -34.522|
    |low  |hea17_pat1  |Route_4 | -0.819|    5|B. ovatus ATCC 8483           |hat_minus_ref   |patient_only_missed |  -33.666|
    |low  |hea17_pat1  |Route_4 | -0.819|    6|P. vulgatus ATCC 8482         |hat_minus_start |shared_kept         |  -29.772|
    |low  |hea17_pat1  |Route_4 | -0.819|    7|B. fragilis 3 1 12            |hat_minus_ref   |absent              |  -29.222|
    |low  |hea17_pat1  |Route_4 | -0.819|    8|S. salivarius JIM8777         |hat_minus_ref   |start_only_dropped  |  -28.726|
    |low  |hea17_pat1  |Route_4 | -0.819|    9|R. sp. 5 1 39BFAA             |hat_minus_ref   |patient_only_missed |  -28.630|
    |low  |hea17_pat1  |Route_4 | -0.819|   10|[Clostridium] nexile DSM 1787 |hat_minus_ref   |patient_only_missed |  -26.814|
    |low  |hea9_pat1   |Route_4 | -0.832|    1|B. eggerthii DSM 20697        |hat_minus_start |shared_kept         | -112.755|
    |low  |hea9_pat1   |Route_4 | -0.832|    2|M. gnavus ATCC 29149          |hat_minus_start |patient_only_missed | -112.657|
    |low  |hea9_pat1   |Route_4 | -0.832|    3|S. thermophilus LMG 18311     |hat_minus_ref   |shared_kept         |  -42.634|
    |low  |hea9_pat1   |Route_4 | -0.832|    4|S. copri DSM 18205            |hat_minus_start |start_only_dropped  |  -37.528|
    |low  |hea9_pat1   |Route_4 | -0.832|    5|B. uniformis ATCC 8492        |hat_minus_start |shared_kept         |  -34.999|
    |low  |hea9_pat1   |Route_4 | -0.832|    6|B. ovatus ATCC 8483           |hat_minus_ref   |patient_only_missed |  -33.666|
    |low  |hea9_pat1   |Route_4 | -0.832|    7|P. vulgatus ATCC 8482         |hat_minus_start |shared_kept         |  -29.508|
    |low  |hea9_pat1   |Route_4 | -0.832|    8|B. fragilis 3 1 12            |hat_minus_ref   |absent              |  -29.222|
    |low  |hea9_pat1   |Route_4 | -0.832|    9|S. salivarius JIM8777         |hat_minus_ref   |start_only_dropped  |  -28.726|
    |low  |hea9_pat1   |Route_4 | -0.832|   10|[Clostridium] nexile DSM 1787 |hat_minus_ref   |patient_only_missed |  -26.814|
    |low  |hea19_pat1  |Route_4 | -0.864|    1|M. gnavus ATCC 29149          |hat_minus_start |patient_only_missed | -112.657|
    |low  |hea19_pat1  |Route_4 | -0.864|    2|B. eggerthii DSM 20697        |hat_minus_start |shared_kept         | -112.206|
    |low  |hea19_pat1  |Route_4 | -0.864|    3|B. xylanisolvens SD CC 1b     |hat_minus_ref   |patient_only_missed |  -43.051|
    |low  |hea19_pat1  |Route_4 | -0.864|    4|B. caccae ATCC 43185          |hat_minus_ref   |start_only_kept     |  -40.845|
    |low  |hea19_pat1  |Route_4 | -0.864|    5|B. uniformis ATCC 8492        |hat_minus_start |shared_kept         |  -32.133|
    |low  |hea19_pat1  |Route_4 | -0.864|    6|B. fragilis 3 1 12            |hat_minus_ref   |absent              |  -29.222|
    |low  |hea19_pat1  |Route_4 | -0.864|    7|R. sp. 5 1 39BFAA             |hat_minus_ref   |patient_only_missed |  -28.630|
    |low  |hea19_pat1  |Route_4 | -0.864|    8|D. formicigenerans ATCC 27755 |hat_minus_ref   |shared_kept         |  -28.209|
    |low  |hea19_pat1  |Route_4 | -0.864|    9|[Clostridium] nexile DSM 1787 |hat_minus_ref   |patient_only_missed |  -26.814|
    |low  |hea19_pat1  |Route_4 | -0.864|   10|B. cellulosilyticus DSM 14838 |hat_minus_ref   |start_only_kept     |  -24.440|
    |low  |hea32_pat8  |Route_5 | -0.870|    1|M. gnavus ATCC 29149          |hat_minus_start |shared_dropped      | -125.135|
    |low  |hea32_pat8  |Route_5 | -0.870|    2|P. vulgatus ATCC 8482         |hat_minus_ref   |shared_kept         | -118.112|
    |low  |hea32_pat8  |Route_5 | -0.870|    3|P. dorei DSM 17855            |hat_minus_ref   |patient_only_missed |  -63.646|
    |low  |hea32_pat8  |Route_5 | -0.870|    4|P. vulgatus ATCC 8482         |hat_minus_start |shared_kept         |  -58.252|
    |low  |hea32_pat8  |Route_5 | -0.870|    5|B. fragilis 3 1 12            |hat_minus_ref   |shared_kept         |  -51.528|
    |low  |hea32_pat8  |Route_5 | -0.870|    6|S. thermophilus LMG 18311     |hat_minus_ref   |shared_kept         |  -41.969|
    |low  |hea32_pat8  |Route_5 | -0.870|    7|B. uniformis ATCC 8492        |hat_minus_start |shared_kept         |  -29.694|
    |low  |hea32_pat8  |Route_5 | -0.870|    8|[Clostridium] nexile DSM 1787 |hat_minus_ref   |patient_only_missed |  -28.943|
    |low  |hea32_pat8  |Route_5 | -0.870|    9|S. salivarius JIM8777         |hat_minus_ref   |start_only_dropped  |  -28.726|
    |low  |hea32_pat8  |Route_5 | -0.870|   10|R. bromii L2-63               |hat_minus_ref   |patient_only_missed |  -28.386|
    |low  |hea26_pat8  |Route_5 | -0.911|    1|P. vulgatus ATCC 8482         |hat_minus_ref   |shared_kept         | -140.892|
    |low  |hea26_pat8  |Route_5 | -0.911|    2|M. gnavus ATCC 29149          |hat_minus_start |shared_kept         | -114.749|
    |low  |hea26_pat8  |Route_5 | -0.911|    3|P. dorei DSM 17855            |hat_minus_ref   |patient_only_missed |  -63.646|
    |low  |hea26_pat8  |Route_5 | -0.911|    4|B. ovatus ATCC 8483           |hat_minus_ref   |shared_kept         |  -55.459|
    |low  |hea26_pat8  |Route_5 | -0.911|    5|P. vulgatus ATCC 8482         |hat_minus_start |shared_kept         |  -52.458|
    |low  |hea26_pat8  |Route_5 | -0.911|    6|B. cellulosilyticus DSM 14838 |hat_minus_ref   |start_only_kept     |  -49.363|
    |low  |hea26_pat8  |Route_5 | -0.911|    7|B. uniformis ATCC 8492        |hat_minus_start |shared_kept         |  -34.567|
    |low  |hea26_pat8  |Route_5 | -0.911|    8|[Clostridium] nexile DSM 1787 |hat_minus_ref   |patient_only_missed |  -28.943|
    |low  |hea26_pat8  |Route_5 | -0.911|    9|S. salivarius JIM8777         |hat_minus_ref   |start_only_dropped  |  -28.726|
    |low  |hea26_pat8  |Route_5 | -0.911|   10|A. rectalis M104/1            |hat_minus_ref   |shared_kept         |  -23.093|


    Table: Factor2 — top 10 contributing bacteria per trajectory

    |end  |sample      |route   |  score| rank|species                              |view            |role                |  contrib|
    |:----|:-----------|:-------|------:|----:|:------------------------------------|:---------------|:-------------------|--------:|
    |high |hea2_pat1   |Route_4 |  2.088|    1|B. eggerthii DSM 20697               |hat_minus_start |shared_kept         |  690.517|
    |high |hea2_pat1   |Route_4 |  2.088|    2|A. rectalis M104/1                   |hat_minus_start |start_only_kept     |  329.096|
    |high |hea2_pat1   |Route_4 |  2.088|    3|B. uniformis ATCC 8492               |hat_minus_start |shared_kept         |   88.619|
    |high |hea2_pat1   |Route_4 |  2.088|    4|R. intestinalis L1-82                |hat_minus_start |start_only_kept     |   60.805|
    |high |hea2_pat1   |Route_4 |  2.088|    5|O. sp. KLE 1745                      |hat_minus_ref   |patient_only_missed |   10.335|
    |high |hea2_pat1   |Route_4 |  2.088|    6|S. gordonii Challis CH1              |hat_minus_ref   |patient_only_missed |    7.698|
    |high |hea2_pat1   |Route_4 |  2.088|    7|P. vulgatus ATCC 8482                |hat_minus_start |shared_kept         |    7.475|
    |high |hea2_pat1   |Route_4 |  2.088|    8|P. massiliensis                      |hat_minus_start |start_only_dropped  |    4.946|
    |high |hea2_pat1   |Route_4 |  2.088|    9|B. finegoldii DSM 17565              |hat_minus_ref   |start_only_kept     |    4.903|
    |high |hea2_pat1   |Route_4 |  2.088|   10|E. coli K-12 MG1655                  |hat_minus_start |shared_kept         |    4.827|
    |high |hea25_pat1  |Route_4 |  1.854|    1|B. eggerthii DSM 20697               |hat_minus_start |shared_kept         |  658.897|
    |high |hea25_pat1  |Route_4 |  1.854|    2|A. rectalis M104/1                   |hat_minus_start |start_only_kept     |  206.475|
    |high |hea25_pat1  |Route_4 |  1.854|    3|B. uniformis ATCC 8492               |hat_minus_start |shared_kept         |   50.917|
    |high |hea25_pat1  |Route_4 |  1.854|    4|C. comes ATCC 27758                  |hat_minus_ref   |patient_only_missed |   16.175|
    |high |hea25_pat1  |Route_4 |  1.854|    5|A. muciniphila ATCC BAA-835          |hat_minus_start |start_only_dropped  |   13.478|
    |high |hea25_pat1  |Route_4 |  1.854|    6|R. intestinalis L1-82                |hat_minus_start |start_only_dropped  |   12.303|
    |high |hea25_pat1  |Route_4 |  1.854|    7|O. sp. KLE 1745                      |hat_minus_ref   |patient_only_missed |   10.335|
    |high |hea25_pat1  |Route_4 |  1.854|    8|B. xylanisolvens SD CC 1b            |hat_minus_ref   |shared_kept         |    8.914|
    |high |hea25_pat1  |Route_4 |  1.854|    9|A. putredinis DSM 17216              |hat_minus_start |start_only_dropped  |    8.387|
    |high |hea25_pat1  |Route_4 |  1.854|   10|S. gordonii Challis CH1              |hat_minus_ref   |patient_only_missed |    7.698|
    |high |hea19_pat1  |Route_4 |  1.587|    1|B. eggerthii DSM 20697               |hat_minus_start |shared_kept         |  678.215|
    |high |hea19_pat1  |Route_4 |  1.587|    2|B. uniformis ATCC 8492               |hat_minus_start |shared_kept         |   94.956|
    |high |hea19_pat1  |Route_4 |  1.587|    3|B. xylanisolvens SD CC 1b            |hat_minus_ref   |patient_only_missed |   77.407|
    |high |hea19_pat1  |Route_4 |  1.587|    4|R. sp. 5 1 39BFAA                    |hat_minus_ref   |patient_only_missed |   41.102|
    |high |hea19_pat1  |Route_4 |  1.587|    5|R. intestinalis L1-82                |hat_minus_start |start_only_kept     |   33.504|
    |high |hea19_pat1  |Route_4 |  1.587|    6|B. ovatus ATCC 8483                  |hat_minus_ref   |shared_kept         |   21.534|
    |high |hea19_pat1  |Route_4 |  1.587|    7|P. vulgatus ATCC 8482                |hat_minus_start |shared_kept         |   13.627|
    |high |hea19_pat1  |Route_4 |  1.587|    8|O. sp. KLE 1745                      |hat_minus_ref   |patient_only_missed |   10.335|
    |high |hea19_pat1  |Route_4 |  1.587|    9|A. rectalis M104/1                   |hat_minus_start |start_only_kept     |    8.176|
    |high |hea19_pat1  |Route_4 |  1.587|   10|L. eligens ATCC 27750                |hat_minus_start |start_only_dropped  |    8.021|
    |high |hea14_pat1  |Route_4 |  1.578|    1|B. eggerthii DSM 20697               |hat_minus_start |shared_kept         |  676.117|
    |high |hea14_pat1  |Route_4 |  1.578|    2|B. uniformis ATCC 8492               |hat_minus_start |shared_kept         |  112.928|
    |high |hea14_pat1  |Route_4 |  1.578|    3|A. putredinis DSM 17216              |hat_minus_start |start_only_dropped  |   29.335|
    |high |hea14_pat1  |Route_4 |  1.578|    4|R. bromii L2-63                      |hat_minus_start |start_only_kept     |   23.220|
    |high |hea14_pat1  |Route_4 |  1.578|    5|C. aerofaciens ATCC 25986            |hat_minus_start |start_only_dropped  |   23.134|
    |high |hea14_pat1  |Route_4 |  1.578|    6|B. intestinihominis YIT 11860        |hat_minus_start |start_only_kept     |   12.446|
    |high |hea14_pat1  |Route_4 |  1.578|    7|O. sp. KLE 1745                      |hat_minus_ref   |patient_only_missed |   10.335|
    |high |hea14_pat1  |Route_4 |  1.578|    8|P. vulgatus ATCC 8482                |hat_minus_start |shared_kept         |   10.211|
    |high |hea14_pat1  |Route_4 |  1.578|    9|S. gordonii Challis CH1              |hat_minus_ref   |patient_only_missed |    7.698|
    |high |hea14_pat1  |Route_4 |  1.578|   10|S. sanguinis SK36                    |hat_minus_ref   |patient_only_missed |    6.176|
    |high |hea17_pat1  |Route_4 |  1.534|    1|B. eggerthii DSM 20697               |hat_minus_start |shared_kept         |  677.269|
    |high |hea17_pat1  |Route_4 |  1.534|    2|B. uniformis ATCC 8492               |hat_minus_start |shared_kept         |  102.017|
    |high |hea17_pat1  |Route_4 |  1.534|    3|F. prausnitzii SL3/3                 |hat_minus_start |shared_kept         |   90.920|
    |high |hea17_pat1  |Route_4 |  1.534|    4|R. sp. 5 1 39BFAA                    |hat_minus_ref   |patient_only_missed |   41.102|
    |high |hea17_pat1  |Route_4 |  1.534|    5|P. vulgatus ATCC 8482                |hat_minus_start |shared_kept         |   18.354|
    |high |hea17_pat1  |Route_4 |  1.534|    6|O. sp. KLE 1745                      |hat_minus_ref   |patient_only_missed |   10.335|
    |high |hea17_pat1  |Route_4 |  1.534|    7|S. gordonii Challis CH1              |hat_minus_ref   |patient_only_missed |    7.698|
    |high |hea17_pat1  |Route_4 |  1.534|    8|B. obeum A2-162                      |hat_minus_ref   |shared_kept         |    7.097|
    |high |hea17_pat1  |Route_4 |  1.534|    9|B. xylanisolvens SD CC 1b            |hat_minus_ref   |shared_kept         |    7.057|
    |high |hea17_pat1  |Route_4 |  1.534|   10|S. sanguinis SK36                    |hat_minus_ref   |patient_only_missed |    6.176|
    |high |hea9_pat1   |Route_4 |  1.497|    1|B. eggerthii DSM 20697               |hat_minus_start |shared_kept         |  681.531|
    |high |hea9_pat1   |Route_4 |  1.497|    2|B. uniformis ATCC 8492               |hat_minus_start |shared_kept         |  103.425|
    |high |hea9_pat1   |Route_4 |  1.497|    3|B. cellulosilyticus DSM 14838        |hat_minus_start |start_only_dropped  |   20.404|
    |high |hea9_pat1   |Route_4 |  1.497|    4|P. vulgatus ATCC 8482                |hat_minus_start |shared_kept         |   18.192|
    |high |hea9_pat1   |Route_4 |  1.497|    5|R. bromii L2-63                      |hat_minus_start |start_only_kept     |   13.081|
    |high |hea9_pat1   |Route_4 |  1.497|    6|S. copri DSM 18205                   |hat_minus_start |start_only_dropped  |   12.597|
    |high |hea9_pat1   |Route_4 |  1.497|    7|O. sp. KLE 1745                      |hat_minus_ref   |patient_only_missed |   10.335|
    |high |hea9_pat1   |Route_4 |  1.497|    8|S. gordonii Challis CH1              |hat_minus_ref   |patient_only_missed |    7.698|
    |high |hea9_pat1   |Route_4 |  1.497|    9|A. muciniphila ATCC BAA-835          |hat_minus_start |start_only_dropped  |    7.184|
    |high |hea9_pat1   |Route_4 |  1.497|   10|S. sanguinis SK36                    |hat_minus_ref   |patient_only_missed |    6.176|
    |low  |hea20_pat9  |Route_3 | -0.886|    1|B. eggerthii DSM 20697               |hat_minus_start |start_only_kept     | -238.685|
    |low  |hea20_pat9  |Route_3 | -0.886|    2|A. rectalis M104/1                   |hat_minus_start |shared_kept         |  -85.170|
    |low  |hea20_pat9  |Route_3 | -0.886|    3|B. uniformis ATCC 8492               |hat_minus_start |shared_kept         |  -34.515|
    |low  |hea20_pat9  |Route_3 | -0.886|    4|R. bromii L2-63                      |hat_minus_start |shared_kept         |  -28.959|
    |low  |hea20_pat9  |Route_3 | -0.886|    5|[Eubacterium] siraeum DSM 15702      |hat_minus_start |shared_kept         |  -15.374|
    |low  |hea20_pat9  |Route_3 | -0.886|    6|P. dorei DSM 17855                   |hat_minus_ref   |shared_kept         |  -13.484|
    |low  |hea20_pat9  |Route_3 | -0.886|    7|M. gnavus ATCC 29149                 |hat_minus_start |start_only_kept     |  -12.950|
    |low  |hea20_pat9  |Route_3 | -0.886|    8|C. eutactus ATCC 27759               |hat_minus_ref   |patient_only_missed |  -10.882|
    |low  |hea20_pat9  |Route_3 | -0.886|    9|B. stercoris ATCC 43183              |hat_minus_start |start_only_kept     |  -10.826|
    |low  |hea20_pat9  |Route_3 | -0.886|   10|P. vulgatus ATCC 8482                |hat_minus_start |shared_kept         |   -9.967|
    |low  |hea16_pat10 |Route_3 | -0.907|    1|A. rectalis M104/1                   |hat_minus_start |shared_kept         | -228.216|
    |low  |hea16_pat10 |Route_3 | -0.907|    2|B. eggerthii DSM 20697               |hat_minus_start |absent              | -183.079|
    |low  |hea16_pat10 |Route_3 | -0.907|    3|B. uniformis ATCC 8492               |hat_minus_start |shared_kept         |  -92.336|
    |low  |hea16_pat10 |Route_3 | -0.907|    4|H. biformis DSM 3989                 |hat_minus_ref   |patient_only_missed |  -32.882|
    |low  |hea16_pat10 |Route_3 | -0.907|    5|R. intestinalis L1-82                |hat_minus_start |shared_kept         |  -25.342|
    |low  |hea16_pat10 |Route_3 | -0.907|    6|P. coprocola                         |hat_minus_ref   |patient_only_missed |  -15.733|
    |low  |hea16_pat10 |Route_3 | -0.907|    7|M. gnavus ATCC 29149                 |hat_minus_start |absent              |  -12.979|
    |low  |hea16_pat10 |Route_3 | -0.907|    8|[Ruminococcus] lactaris ATCC 29176   |hat_minus_ref   |patient_only_missed |   -7.167|
    |low  |hea16_pat10 |Route_3 | -0.907|    9|C. mitsuokai DSM 15897               |hat_minus_ref   |start_only_kept     |   -6.426|
    |low  |hea16_pat10 |Route_3 | -0.907|   10|B. xylanisolvens SD CC 1b            |hat_minus_ref   |start_only_dropped  |   -6.423|
    |low  |hea30_pat10 |Route_3 | -1.011|    1|A. rectalis M104/1                   |hat_minus_start |shared_kept         | -291.920|
    |low  |hea30_pat10 |Route_3 | -1.011|    2|B. eggerthii DSM 20697               |hat_minus_start |absent              | -183.079|
    |low  |hea30_pat10 |Route_3 | -1.011|    3|B. uniformis ATCC 8492               |hat_minus_start |shared_kept         |  -79.084|
    |low  |hea30_pat10 |Route_3 | -1.011|    4|B. bifidum PRL2010                   |hat_minus_ref   |patient_only_missed |  -19.365|
    |low  |hea30_pat10 |Route_3 | -1.011|    5|R. intestinalis L1-82                |hat_minus_start |shared_kept         |  -19.037|
    |low  |hea30_pat10 |Route_3 | -1.011|    6|P. coprocola                         |hat_minus_ref   |patient_only_missed |  -15.733|
    |low  |hea30_pat10 |Route_3 | -1.011|    7|B. longum subsp. infantis CCUG 52486 |hat_minus_ref   |shared_kept         |  -13.140|
    |low  |hea30_pat10 |Route_3 | -1.011|    8|M. gnavus ATCC 29149                 |hat_minus_start |absent              |  -12.979|
    |low  |hea30_pat10 |Route_3 | -1.011|    9|B. ovatus ATCC 8483                  |hat_minus_ref   |shared_kept         |   -7.044|
    |low  |hea30_pat10 |Route_3 | -1.011|   10|B. xylanisolvens SD CC 1b            |hat_minus_ref   |start_only_dropped  |   -6.423|
    |low  |hea22_pat10 |Route_3 | -1.097|    1|A. rectalis M104/1                   |hat_minus_start |shared_kept         | -300.174|
    |low  |hea22_pat10 |Route_3 | -1.097|    2|B. eggerthii DSM 20697               |hat_minus_start |absent              | -183.079|
    |low  |hea22_pat10 |Route_3 | -1.097|    3|B. uniformis ATCC 8492               |hat_minus_start |shared_kept         |  -67.972|
    |low  |hea22_pat10 |Route_3 | -1.097|    4|[Eubacterium] siraeum DSM 15702      |hat_minus_start |shared_dropped      |  -37.125|
    |low  |hea22_pat10 |Route_3 | -1.097|    5|R. intestinalis L1-82                |hat_minus_start |shared_kept         |  -36.245|
    |low  |hea22_pat10 |Route_3 | -1.097|    6|F. prausnitzii SL3/3                 |hat_minus_start |shared_kept         |  -27.483|
    |low  |hea22_pat10 |Route_3 | -1.097|    7|P. coprocola                         |hat_minus_ref   |patient_only_missed |  -15.733|
    |low  |hea22_pat10 |Route_3 | -1.097|    8|P. dorei DSM 17855                   |hat_minus_ref   |shared_kept         |  -14.108|
    |low  |hea22_pat10 |Route_3 | -1.097|    9|M. gnavus ATCC 29149                 |hat_minus_start |absent              |  -12.979|
    |low  |hea22_pat10 |Route_3 | -1.097|   10|R. bromii L2-63                      |hat_minus_start |shared_kept         |  -10.801|
    |low  |hea8_pat10  |Route_3 | -1.110|    1|A. rectalis M104/1                   |hat_minus_start |shared_kept         | -299.621|
    |low  |hea8_pat10  |Route_3 | -1.110|    2|B. eggerthii DSM 20697               |hat_minus_start |absent              | -183.079|
    |low  |hea8_pat10  |Route_3 | -1.110|    3|B. uniformis ATCC 8492               |hat_minus_start |shared_kept         |  -70.654|
    |low  |hea8_pat10  |Route_3 | -1.110|    4|R. intestinalis L1-82                |hat_minus_start |shared_kept         |  -41.382|
    |low  |hea8_pat10  |Route_3 | -1.110|    5|F. prausnitzii SL3/3                 |hat_minus_start |shared_kept         |  -24.842|
    |low  |hea8_pat10  |Route_3 | -1.110|    6|B. bifidum PRL2010                   |hat_minus_ref   |patient_only_missed |  -19.365|
    |low  |hea8_pat10  |Route_3 | -1.110|    7|P. dorei DSM 17855                   |hat_minus_ref   |shared_kept         |  -17.847|
    |low  |hea8_pat10  |Route_3 | -1.110|    8|P. coprocola                         |hat_minus_ref   |patient_only_missed |  -15.733|
    |low  |hea8_pat10  |Route_3 | -1.110|    9|M. gnavus ATCC 29149                 |hat_minus_start |absent              |  -12.979|
    |low  |hea8_pat10  |Route_3 | -1.110|   10|B. longum subsp. infantis CCUG 52486 |hat_minus_ref   |shared_kept         |  -11.946|
    |low  |hea12_pat10 |Route_3 | -1.168|    1|A. rectalis M104/1                   |hat_minus_start |shared_kept         | -239.342|
    |low  |hea12_pat10 |Route_3 | -1.168|    2|B. eggerthii DSM 20697               |hat_minus_start |start_only_dropped  | -230.404|
    |low  |hea12_pat10 |Route_3 | -1.168|    3|B. uniformis ATCC 8492               |hat_minus_start |shared_kept         |  -94.022|
    |low  |hea12_pat10 |Route_3 | -1.168|    4|R. intestinalis L1-82                |hat_minus_start |shared_kept         |  -29.328|
    |low  |hea12_pat10 |Route_3 | -1.168|    5|B. bifidum PRL2010                   |hat_minus_ref   |patient_only_missed |  -19.365|
    |low  |hea12_pat10 |Route_3 | -1.168|    6|P. dorei DSM 17855                   |hat_minus_ref   |shared_kept         |  -18.963|
    |low  |hea12_pat10 |Route_3 | -1.168|    7|P. coprocola                         |hat_minus_ref   |patient_only_missed |  -15.733|
    |low  |hea12_pat10 |Route_3 | -1.168|    8|M. gnavus ATCC 29149                 |hat_minus_start |absent              |  -12.979|
    |low  |hea12_pat10 |Route_3 | -1.168|    9|P. vulgatus ATCC 8482                |hat_minus_start |shared_kept         |   -8.184|
    |low  |hea12_pat10 |Route_3 | -1.168|   10|R. bromii L2-63                      |hat_minus_start |shared_kept         |   -8.168|


    Table: Factor3 — top 10 contributing bacteria per trajectory

    |end  |sample      |route   |  score| rank|species                              |view            |role                |  contrib|
    |:----|:-----------|:-------|------:|----:|:------------------------------------|:---------------|:-------------------|--------:|
    |high |hea9_pat1   |Route_4 |  0.996|    1|B. eggerthii DSM 20697               |hat_minus_start |shared_kept         |  353.504|
    |high |hea9_pat1   |Route_4 |  0.996|    2|P. dorei DSM 17855                   |hat_minus_ref   |start_only_kept     |   96.362|
    |high |hea9_pat1   |Route_4 |  0.996|    3|P. vulgatus ATCC 8482                |hat_minus_ref   |shared_kept         |   86.692|
    |high |hea9_pat1   |Route_4 |  0.996|    4|S. copri DSM 18205                   |hat_minus_start |start_only_dropped  |   79.116|
    |high |hea9_pat1   |Route_4 |  0.996|    5|B. cellulosilyticus DSM 14838        |hat_minus_start |start_only_dropped  |   15.763|
    |high |hea9_pat1   |Route_4 |  0.996|    6|F. prausnitzii SL3/3                 |hat_minus_start |shared_kept         |   15.610|
    |high |hea9_pat1   |Route_4 |  0.996|    7|R. bromii L2-63                      |hat_minus_ref   |start_only_kept     |   14.541|
    |high |hea9_pat1   |Route_4 |  0.996|    8|L. bacterium 1 1 57FAA               |hat_minus_ref   |patient_only_missed |   13.914|
    |high |hea9_pat1   |Route_4 |  0.996|    9|B. fragilis 3 1 12                   |hat_minus_ref   |absent              |   13.218|
    |high |hea9_pat1   |Route_4 |  0.996|   10|O. sp. KLE 1745                      |hat_minus_ref   |patient_only_missed |   11.836|
    |high |hea17_pat1  |Route_4 |  0.916|    1|B. eggerthii DSM 20697               |hat_minus_start |shared_kept         |  351.293|
    |high |hea17_pat1  |Route_4 |  0.916|    2|R. sp. 5 1 39BFAA                    |hat_minus_ref   |patient_only_missed |   92.292|
    |high |hea17_pat1  |Route_4 |  0.916|    3|P. dorei DSM 17855                   |hat_minus_ref   |start_only_kept     |   72.679|
    |high |hea17_pat1  |Route_4 |  0.916|    4|P. vulgatus ATCC 8482                |hat_minus_ref   |shared_kept         |   33.588|
    |high |hea17_pat1  |Route_4 |  0.916|    5|[Ruminococcus] torques ATCC 27756    |hat_minus_ref   |shared_kept         |   26.460|
    |high |hea17_pat1  |Route_4 |  0.916|    6|L. bacterium 1 1 57FAA               |hat_minus_ref   |patient_only_missed |   13.914|
    |high |hea17_pat1  |Route_4 |  0.916|    7|B. fragilis 3 1 12                   |hat_minus_ref   |absent              |   13.218|
    |high |hea17_pat1  |Route_4 |  0.916|    8|O. sp. KLE 1745                      |hat_minus_ref   |patient_only_missed |   11.836|
    |high |hea17_pat1  |Route_4 |  0.916|    9|B. xylanisolvens SD CC 1b            |hat_minus_ref   |shared_kept         |   10.844|
    |high |hea17_pat1  |Route_4 |  0.916|   10|A. communis                          |hat_minus_ref   |start_only_kept     |   10.389|
    |high |hea8_pat10  |Route_3 |  0.851|    1|A. rectalis M104/1                   |hat_minus_start |shared_kept         |  251.353|
    |high |hea8_pat10  |Route_3 |  0.851|    2|P. dorei DSM 17855                   |hat_minus_ref   |shared_kept         |  109.650|
    |high |hea8_pat10  |Route_3 |  0.851|    3|B. bifidum PRL2010                   |hat_minus_ref   |patient_only_missed |   43.618|
    |high |hea8_pat10  |Route_3 |  0.851|    4|R. intestinalis L1-82                |hat_minus_start |shared_kept         |   38.951|
    |high |hea8_pat10  |Route_3 |  0.851|    5|S. copri DSM 18205                   |hat_minus_start |start_only_kept     |   31.104|
    |high |hea8_pat10  |Route_3 |  0.851|    6|[Ruminococcus] torques ATCC 27756    |hat_minus_ref   |shared_kept         |   30.969|
    |high |hea8_pat10  |Route_3 |  0.851|    7|P. coprocola                         |hat_minus_ref   |patient_only_missed |   30.869|
    |high |hea8_pat10  |Route_3 |  0.851|    8|R. bromii L2-63                      |hat_minus_ref   |shared_kept         |   22.006|
    |high |hea8_pat10  |Route_3 |  0.851|    9|B. longum subsp. infantis CCUG 52486 |hat_minus_ref   |shared_kept         |   21.960|
    |high |hea8_pat10  |Route_3 |  0.851|   10|F. prausnitzii SL3/3                 |hat_minus_start |shared_kept         |   21.299|
    |high |hea14_pat1  |Route_4 |  0.849|    1|B. eggerthii DSM 20697               |hat_minus_start |shared_kept         |  350.695|
    |high |hea14_pat1  |Route_4 |  0.849|    2|P. vulgatus ATCC 8482                |hat_minus_ref   |shared_kept         |   55.236|
    |high |hea14_pat1  |Route_4 |  0.849|    3|P. dorei DSM 17855                   |hat_minus_ref   |start_only_kept     |   54.479|
    |high |hea14_pat1  |Route_4 |  0.849|    4|A. putredinis DSM 17216              |hat_minus_start |start_only_dropped  |   27.654|
    |high |hea14_pat1  |Route_4 |  0.849|    5|R. bromii L2-63                      |hat_minus_ref   |start_only_kept     |   16.012|
    |high |hea14_pat1  |Route_4 |  0.849|    6|F. prausnitzii SL3/3                 |hat_minus_start |shared_kept         |   13.758|
    |high |hea14_pat1  |Route_4 |  0.849|    7|B. fragilis 3 1 12                   |hat_minus_ref   |absent              |   13.218|
    |high |hea14_pat1  |Route_4 |  0.849|    8|O. sp. KLE 1745                      |hat_minus_ref   |patient_only_missed |   11.836|
    |high |hea14_pat1  |Route_4 |  0.849|    9|R. intestinalis L1-82                |hat_minus_start |start_only_dropped  |    8.112|
    |high |hea14_pat1  |Route_4 |  0.849|   10|B. intestinihominis YIT 11860        |hat_minus_start |start_only_kept     |    8.098|
    |high |hea19_pat1  |Route_4 |  0.822|    1|B. eggerthii DSM 20697               |hat_minus_start |shared_kept         |  351.784|
    |high |hea19_pat1  |Route_4 |  0.822|    2|B. xylanisolvens SD CC 1b            |hat_minus_ref   |patient_only_missed |  118.944|
    |high |hea19_pat1  |Route_4 |  0.822|    3|R. sp. 5 1 39BFAA                    |hat_minus_ref   |patient_only_missed |   92.292|
    |high |hea19_pat1  |Route_4 |  0.822|    4|S. copri DSM 18205                   |hat_minus_start |start_only_dropped  |   49.750|
    |high |hea19_pat1  |Route_4 |  0.822|    5|P. dorei DSM 17855                   |hat_minus_ref   |start_only_dropped  |   35.710|
    |high |hea19_pat1  |Route_4 |  0.822|    6|[Ruminococcus] torques ATCC 27756    |hat_minus_ref   |shared_kept         |   30.426|
    |high |hea19_pat1  |Route_4 |  0.822|    7|D. formicigenerans ATCC 27755        |hat_minus_ref   |shared_kept         |   17.635|
    |high |hea19_pat1  |Route_4 |  0.822|    8|P. vulgatus ATCC 8482                |hat_minus_ref   |shared_kept         |   15.527|
    |high |hea19_pat1  |Route_4 |  0.822|    9|L. bacterium 1 1 57FAA               |hat_minus_ref   |patient_only_missed |   13.914|
    |high |hea19_pat1  |Route_4 |  0.822|   10|B. fragilis 3 1 12                   |hat_minus_ref   |absent              |   13.218|
    |high |hea22_pat10 |Route_3 |  0.813|    1|A. rectalis M104/1                   |hat_minus_start |shared_kept         |  251.817|
    |high |hea22_pat10 |Route_3 |  0.813|    2|[Eubacterium] siraeum DSM 15702      |hat_minus_start |shared_dropped      |  113.889|
    |high |hea22_pat10 |Route_3 |  0.813|    3|P. dorei DSM 17855                   |hat_minus_ref   |shared_kept         |   86.680|
    |high |hea22_pat10 |Route_3 |  0.813|    4|R. intestinalis L1-82                |hat_minus_start |shared_kept         |   34.116|
    |high |hea22_pat10 |Route_3 |  0.813|    5|P. coprocola                         |hat_minus_ref   |patient_only_missed |   30.869|
    |high |hea22_pat10 |Route_3 |  0.813|    6|S. copri DSM 18205                   |hat_minus_start |start_only_kept     |   25.382|
    |high |hea22_pat10 |Route_3 |  0.813|    7|F. prausnitzii SL3/3                 |hat_minus_start |shared_kept         |   23.564|
    |high |hea22_pat10 |Route_3 |  0.813|    8|B. uniformis ATCC 8492               |hat_minus_start |shared_kept         |   19.484|
    |high |hea22_pat10 |Route_3 |  0.813|    9|P. vulgatus ATCC 8482                |hat_minus_ref   |shared_kept         |   16.685|
    |high |hea22_pat10 |Route_3 |  0.813|   10|R. bromii L2-63                      |hat_minus_ref   |shared_kept         |   14.170|
    |low  |hea28_pat8  |Route_1 | -0.428|    1|B. eggerthii DSM 20697               |hat_minus_start |start_only_kept     |  -96.077|
    |low  |hea28_pat8  |Route_1 | -0.428|    2|B. fragilis 3 1 12                   |hat_minus_ref   |patient_only_missed |  -62.980|
    |low  |hea28_pat8  |Route_1 | -0.428|    3|A. rectalis M104/1                   |hat_minus_start |shared_kept         |  -56.407|
    |low  |hea28_pat8  |Route_1 | -0.428|    4|[Eubacterium] siraeum DSM 15702      |hat_minus_start |shared_kept         |  -30.726|
    |low  |hea28_pat8  |Route_1 | -0.428|    5|B. uniformis ATCC 8492               |hat_minus_start |shared_kept         |  -28.505|
    |low  |hea28_pat8  |Route_1 | -0.428|    6|P. vulgatus ATCC 8482                |hat_minus_start |shared_kept         |  -20.540|
    |low  |hea28_pat8  |Route_1 | -0.428|    7|[Ruminococcus] torques ATCC 27756    |hat_minus_ref   |shared_kept         |  -16.120|
    |low  |hea28_pat8  |Route_1 | -0.428|    8|B. xylanisolvens SD CC 1b            |hat_minus_ref   |shared_kept         |  -13.503|
    |low  |hea28_pat8  |Route_1 | -0.428|    9|S. copri DSM 18205                   |hat_minus_start |absent              |  -12.423|
    |low  |hea28_pat8  |Route_1 | -0.428|   10|R. sp. 5 1 39BFAA                    |hat_minus_ref   |absent              |   -8.871|
    |low  |hea23_pat11 |Route_1 | -0.443|    1|B. eggerthii DSM 20697               |hat_minus_start |absent              |  -94.961|
    |low  |hea23_pat11 |Route_1 | -0.443|    2|A. rectalis M104/1                   |hat_minus_start |shared_kept         |  -78.005|
    |low  |hea23_pat11 |Route_1 | -0.443|    3|P. vulgatus ATCC 8482                |hat_minus_ref   |shared_kept         |  -56.201|
    |low  |hea23_pat11 |Route_1 | -0.443|    4|C. sp. ART55/1                       |hat_minus_ref   |patient_only_missed |  -51.730|
    |low  |hea23_pat11 |Route_1 | -0.443|    5|A. putredinis DSM 17216              |hat_minus_start |shared_kept         |  -21.376|
    |low  |hea23_pat11 |Route_1 | -0.443|    6|A. muciniphila ATCC BAA-835          |hat_minus_start |shared_kept         |  -20.393|
    |low  |hea23_pat11 |Route_1 | -0.443|    7|R. sp. 5 1 39BFAA                    |hat_minus_ref   |start_only_kept     |  -13.543|
    |low  |hea23_pat11 |Route_1 | -0.443|    8|R. bromii L2-63                      |hat_minus_ref   |patient_only_missed |  -12.690|
    |low  |hea23_pat11 |Route_1 | -0.443|    9|B. faecis MAJ27                      |hat_minus_ref   |patient_only_missed |  -12.332|
    |low  |hea23_pat11 |Route_1 | -0.443|   10|B. finegoldii DSM 17565              |hat_minus_ref   |shared_kept         |   -6.952|
    |low  |hea29_pat8  |Route_1 | -0.497|    1|B. eggerthii DSM 20697               |hat_minus_start |start_only_kept     | -137.084|
    |low  |hea29_pat8  |Route_1 | -0.497|    2|A. rectalis M104/1                   |hat_minus_start |shared_kept         |  -73.158|
    |low  |hea29_pat8  |Route_1 | -0.497|    3|[Eubacterium] siraeum DSM 15702      |hat_minus_start |shared_kept         |  -34.159|
    |low  |hea29_pat8  |Route_1 | -0.497|    4|B. uniformis ATCC 8492               |hat_minus_start |shared_kept         |  -29.421|
    |low  |hea29_pat8  |Route_1 | -0.497|    5|R. intestinalis L1-82                |hat_minus_start |shared_kept         |  -23.425|
    |low  |hea29_pat8  |Route_1 | -0.497|    6|P. vulgatus ATCC 8482                |hat_minus_start |shared_kept         |  -18.682|
    |low  |hea29_pat8  |Route_1 | -0.497|    7|F. prausnitzii SL3/3                 |hat_minus_start |shared_kept         |  -16.625|
    |low  |hea29_pat8  |Route_1 | -0.497|    8|A. hadrus ATCC 29173                 |hat_minus_ref   |patient_only_missed |  -14.499|
    |low  |hea29_pat8  |Route_1 | -0.497|    9|S. copri DSM 18205                   |hat_minus_start |start_only_dropped  |  -11.883|
    |low  |hea29_pat8  |Route_1 | -0.497|   10|[Ruminococcus] torques ATCC 27756    |hat_minus_ref   |shared_kept         |  -11.281|
    |low  |hea31_pat8  |Route_2 | -0.939|    1|A. rectalis M104/1                   |hat_minus_start |shared_kept         | -233.306|
    |low  |hea31_pat8  |Route_2 | -0.939|    2|B. eggerthii DSM 20697               |hat_minus_start |start_only_kept     |  -94.232|
    |low  |hea31_pat8  |Route_2 | -0.939|    3|B. uniformis ATCC 8492               |hat_minus_start |shared_kept         |  -33.960|
    |low  |hea31_pat8  |Route_2 | -0.939|    4|[Eubacterium] siraeum DSM 15702      |hat_minus_start |shared_kept         |  -33.949|
    |low  |hea31_pat8  |Route_2 | -0.939|    5|P. vulgatus ATCC 8482                |hat_minus_start |shared_kept         |  -19.064|
    |low  |hea31_pat8  |Route_2 | -0.939|    6|A. hadrus ATCC 29173                 |hat_minus_ref   |patient_only_missed |  -14.499|
    |low  |hea31_pat8  |Route_2 | -0.939|    7|B. xylanisolvens SD CC 1b            |hat_minus_ref   |shared_kept         |  -13.188|
    |low  |hea31_pat8  |Route_2 | -0.939|    8|S. copri DSM 18205                   |hat_minus_start |absent              |  -12.423|
    |low  |hea31_pat8  |Route_2 | -0.939|    9|[Ruminococcus] torques ATCC 27756    |hat_minus_ref   |shared_kept         |   -9.636|
    |low  |hea31_pat8  |Route_2 | -0.939|   10|R. sp. 5 1 39BFAA                    |hat_minus_ref   |absent              |   -8.871|
    |low  |hea32_pat8  |Route_5 | -1.880|    1|P. dorei DSM 17855                   |hat_minus_ref   |patient_only_missed | -806.187|
    |low  |hea32_pat8  |Route_5 | -1.880|    2|P. vulgatus ATCC 8482                |hat_minus_ref   |shared_kept         | -328.393|
    |low  |hea32_pat8  |Route_5 | -1.880|    3|R. bromii L2-63                      |hat_minus_ref   |patient_only_missed | -243.417|
    |low  |hea32_pat8  |Route_5 | -1.880|    4|B. eggerthii DSM 20697               |hat_minus_start |absent              |  -94.961|
    |low  |hea32_pat8  |Route_5 | -1.880|    5|R. intestinalis L1-82                |hat_minus_start |shared_kept         |  -49.208|
    |low  |hea32_pat8  |Route_5 | -1.880|    6|P. vulgatus ATCC 8482                |hat_minus_start |shared_kept         |  -32.714|
    |low  |hea32_pat8  |Route_5 | -1.880|    7|F. prausnitzii SL3/3                 |hat_minus_start |shared_kept         |  -29.573|
    |low  |hea32_pat8  |Route_5 | -1.880|    8|B. uniformis ATCC 8492               |hat_minus_start |shared_kept         |  -25.152|
    |low  |hea32_pat8  |Route_5 | -1.880|    9|E. coli K-12 MG1655                  |hat_minus_ref   |patient_only_missed |  -21.887|
    |low  |hea32_pat8  |Route_5 | -1.880|   10|B. uniformis ATCC 8492               |hat_minus_ref   |shared_kept         |  -17.705|
    |low  |hea26_pat8  |Route_5 | -2.445|    1|P. dorei DSM 17855                   |hat_minus_ref   |patient_only_missed | -806.187|
    |low  |hea26_pat8  |Route_5 | -2.445|    2|P. vulgatus ATCC 8482                |hat_minus_ref   |shared_kept         | -391.728|
    |low  |hea26_pat8  |Route_5 | -2.445|    3|A. rectalis M104/1                   |hat_minus_start |shared_kept         | -107.633|
    |low  |hea26_pat8  |Route_5 | -2.445|    4|B. eggerthii DSM 20697               |hat_minus_start |absent              |  -94.961|
    |low  |hea26_pat8  |Route_5 | -2.445|    5|R. intestinalis L1-82                |hat_minus_start |shared_kept         |  -61.267|
    |low  |hea26_pat8  |Route_5 | -2.445|    6|[Eubacterium] siraeum DSM 15702      |hat_minus_start |shared_kept         |  -33.607|
    |low  |hea26_pat8  |Route_5 | -2.445|    7|A. communis                          |hat_minus_ref   |patient_only_missed |  -31.670|
    |low  |hea26_pat8  |Route_5 | -2.445|    8|P. vulgatus ATCC 8482                |hat_minus_start |shared_kept         |  -29.460|
    |low  |hea26_pat8  |Route_5 | -2.445|    9|B. uniformis ATCC 8492               |hat_minus_start |shared_kept         |  -29.280|
    |low  |hea26_pat8  |Route_5 | -2.445|   10|F. prausnitzii SL3/3                 |hat_minus_start |shared_kept         |  -27.891|


    Table: Factor4 — top 10 contributing bacteria per trajectory

    |end  |sample      |route   |  score| rank|species                              |view            |role                  |  contrib|
    |:----|:-----------|:-------|------:|----:|:------------------------------------|:---------------|:---------------------|--------:|
    |high |hea32_pat8  |Route_5 |  1.527|    1|P. dorei DSM 17855                   |hat_minus_ref   |patient_only_missed   |  678.428|
    |high |hea32_pat8  |Route_5 |  1.527|    2|P. vulgatus ATCC 8482                |hat_minus_ref   |shared_kept           |  277.246|
    |high |hea32_pat8  |Route_5 |  1.527|    3|R. bromii L2-63                      |hat_minus_ref   |patient_only_missed   |  190.651|
    |high |hea32_pat8  |Route_5 |  1.527|    4|A. rectalis M104/1                   |hat_minus_start |shared_kept           |  117.092|
    |high |hea32_pat8  |Route_5 |  1.527|    5|E. coli K-12 MG1655                  |hat_minus_ref   |patient_only_missed   |   77.590|
    |high |hea32_pat8  |Route_5 |  1.527|    6|B. fragilis 3 1 12                   |hat_minus_ref   |shared_kept           |   57.703|
    |high |hea32_pat8  |Route_5 |  1.527|    7|F. prausnitzii SL3/3                 |hat_minus_start |shared_kept           |   45.190|
    |high |hea32_pat8  |Route_5 |  1.527|    8|E. coli Nissle 1917                  |hat_minus_ref   |extra_used            |   24.386|
    |high |hea32_pat8  |Route_5 |  1.527|    9|A. rectalis M104/1                   |hat_minus_ref   |shared_kept           |   21.921|
    |high |hea32_pat8  |Route_5 |  1.527|   10|C. comes ATCC 27758                  |hat_minus_ref   |shared_kept           |   15.589|
    |high |hea26_pat8  |Route_5 |  0.960|    1|P. dorei DSM 17855                   |hat_minus_ref   |patient_only_missed   |  678.428|
    |high |hea26_pat8  |Route_5 |  0.960|    2|P. vulgatus ATCC 8482                |hat_minus_ref   |shared_kept           |  330.717|
    |high |hea26_pat8  |Route_5 |  0.960|    3|F. prausnitzii SL3/3                 |hat_minus_start |shared_kept           |   42.619|
    |high |hea26_pat8  |Route_5 |  0.960|    4|A. rectalis M104/1                   |hat_minus_ref   |shared_kept           |   29.460|
    |high |hea26_pat8  |Route_5 |  0.960|    5|A. finegoldii DSM 17242              |hat_minus_ref   |shared_kept           |   21.990|
    |high |hea26_pat8  |Route_5 |  0.960|    6|R. bromii L2-63                      |hat_minus_start |shared_kept           |   14.421|
    |high |hea26_pat8  |Route_5 |  0.960|    7|R. bromii L2-63                      |hat_minus_ref   |shared_kept           |   12.635|
    |high |hea26_pat8  |Route_5 |  0.960|    8|C. aerofaciens ATCC 25986            |hat_minus_ref   |absent                |   12.346|
    |high |hea26_pat8  |Route_5 |  0.960|    9|B. uniformis ATCC 8492               |hat_minus_ref   |shared_kept           |   11.077|
    |high |hea26_pat8  |Route_5 |  0.960|   10|E. coli K-12 MG1655                  |hat_minus_start |shared_kept           |   10.650|
    |high |hea24_pat6  |Route_6 |  0.881|    1|M. gnavus ATCC 29149                 |hat_minus_start |shared_kept           |  471.702|
    |high |hea24_pat6  |Route_6 |  0.881|    2|[Clostridium] nexile DSM 1787        |hat_minus_ref   |patient_only_missed   |  134.247|
    |high |hea24_pat6  |Route_6 |  0.881|    3|E. coli K-12 MG1655                  |hat_minus_ref   |patient_only_missed   |   85.285|
    |high |hea24_pat6  |Route_6 |  0.881|    4|B. stercoris ATCC 43183              |hat_minus_start |shared_kept           |   49.784|
    |high |hea24_pat6  |Route_6 |  0.881|    5|B. adolescentis ATCC 15703           |hat_minus_start |start_only_dropped    |   41.410|
    |high |hea24_pat6  |Route_6 |  0.881|    6|F. vincentii 4 1 13                  |hat_minus_ref   |extra_used_in_patient |   30.456|
    |high |hea24_pat6  |Route_6 |  0.881|    7|B. cellulosilyticus DSM 14838        |hat_minus_ref   |patient_only_missed   |   28.650|
    |high |hea24_pat6  |Route_6 |  0.881|    8|E. coli Nissle 1917                  |hat_minus_ref   |extra_used            |   21.140|
    |high |hea24_pat6  |Route_6 |  0.881|    9|C. aerofaciens ATCC 25986            |hat_minus_ref   |shared_kept           |   20.281|
    |high |hea24_pat6  |Route_6 |  0.881|   10|L. eligens ATCC 27750                |hat_minus_ref   |patient_only_missed   |   19.514|
    |high |hea7_pat6   |Route_6 |  0.772|    1|M. gnavus ATCC 29149                 |hat_minus_start |shared_kept           |  468.831|
    |high |hea7_pat6   |Route_6 |  0.772|    2|[Clostridium] nexile DSM 1787        |hat_minus_ref   |patient_only_missed   |  134.247|
    |high |hea7_pat6   |Route_6 |  0.772|    3|E. coli K-12 MG1655                  |hat_minus_ref   |patient_only_missed   |   85.285|
    |high |hea7_pat6   |Route_6 |  0.772|    4|B. fragilis 3 1 12                   |hat_minus_ref   |shared_kept           |   72.459|
    |high |hea7_pat6   |Route_6 |  0.772|    5|F. vincentii 4 1 13                  |hat_minus_ref   |patient_only_missed   |   33.827|
    |high |hea7_pat6   |Route_6 |  0.772|    6|B. cellulosilyticus DSM 14838        |hat_minus_ref   |patient_only_missed   |   28.650|
    |high |hea7_pat6   |Route_6 |  0.772|    7|[Clostridium] symbiosum WAL-14673    |hat_minus_ref   |start_only_kept       |   19.345|
    |high |hea7_pat6   |Route_6 |  0.772|    8|F. prausnitzii SL3/3                 |hat_minus_start |shared_kept           |   19.052|
    |high |hea7_pat6   |Route_6 |  0.772|    9|S. vestibularis F0396                |hat_minus_ref   |shared_kept           |   15.735|
    |high |hea7_pat6   |Route_6 |  0.772|   10|B. thetaiotaomicron VPI-5482         |hat_minus_ref   |patient_only_missed   |   13.764|
    |high |hea30_pat10 |Route_3 |  0.662|    1|A. rectalis M104/1                   |hat_minus_start |shared_kept           |  405.176|
    |high |hea30_pat10 |Route_3 |  0.662|    2|B. bifidum PRL2010                   |hat_minus_ref   |patient_only_missed   |   36.375|
    |high |hea30_pat10 |Route_3 |  0.662|    3|B. fragilis 3 1 12                   |hat_minus_ref   |start_only_dropped    |   32.724|
    |high |hea30_pat10 |Route_3 |  0.662|    4|P. coprocola                         |hat_minus_ref   |patient_only_missed   |   32.285|
    |high |hea30_pat10 |Route_3 |  0.662|    5|B. longum subsp. infantis CCUG 52486 |hat_minus_ref   |shared_kept           |   25.342|
    |high |hea30_pat10 |Route_3 |  0.662|    6|P. vulgatus ATCC 8482                |hat_minus_ref   |shared_kept           |   24.498|
    |high |hea30_pat10 |Route_3 |  0.662|    7|B. adolescentis ATCC 15703           |hat_minus_start |shared_kept           |   19.807|
    |high |hea30_pat10 |Route_3 |  0.662|    8|A. rectalis M104/1                   |hat_minus_ref   |shared_kept           |   15.637|
    |high |hea30_pat10 |Route_3 |  0.662|    9|D. formicigenerans ATCC 27755        |hat_minus_ref   |shared_kept           |   12.393|
    |high |hea30_pat10 |Route_3 |  0.662|   10|B. intestinihominis YIT 11860        |hat_minus_ref   |patient_only_missed   |   11.409|
    |high |hea22_pat10 |Route_3 |  0.584|    1|A. rectalis M104/1                   |hat_minus_start |shared_kept           |  416.632|
    |high |hea22_pat10 |Route_3 |  0.584|    2|[Eubacterium] siraeum DSM 15702      |hat_minus_start |shared_dropped        |   54.088|
    |high |hea22_pat10 |Route_3 |  0.584|    3|B. fragilis 3 1 12                   |hat_minus_ref   |absent                |   32.724|
    |high |hea22_pat10 |Route_3 |  0.584|    4|P. coprocola                         |hat_minus_ref   |patient_only_missed   |   32.285|
    |high |hea22_pat10 |Route_3 |  0.584|    5|C. aerofaciens ATCC 25986            |hat_minus_ref   |shared_kept           |   13.579|
    |high |hea22_pat10 |Route_3 |  0.584|    6|A. rectalis M104/1                   |hat_minus_ref   |shared_kept           |   13.292|
    |high |hea22_pat10 |Route_3 |  0.584|    7|S. copri DSM 18205                   |hat_minus_start |start_only_kept       |   10.186|
    |high |hea22_pat10 |Route_3 |  0.584|    8|B. eggerthii DSM 20697               |hat_minus_start |absent                |    9.942|
    |high |hea22_pat10 |Route_3 |  0.584|    9|E. coli K-12 MG1655                  |hat_minus_start |shared_dropped        |    8.717|
    |high |hea22_pat10 |Route_3 |  0.584|   10|P. merdae ATCC 43184                 |hat_minus_start |start_only_kept       |    8.307|
    |low  |hea6_pat1   |Route_4 | -0.522|    1|A. rectalis M104/1                   |hat_minus_start |start_only_kept       | -255.205|
    |low  |hea6_pat1   |Route_4 | -0.522|    2|M. gnavus ATCC 29149                 |hat_minus_start |shared_kept           |  -47.699|
    |low  |hea6_pat1   |Route_4 | -0.522|    3|F. prausnitzii SL3/3                 |hat_minus_start |shared_kept           |  -33.341|
    |low  |hea6_pat1   |Route_4 | -0.522|    4|P. dorei DSM 17855                   |hat_minus_ref   |start_only_dropped    |  -30.051|
    |low  |hea6_pat1   |Route_4 | -0.522|    5|E. coli K-12 MG1655                  |hat_minus_ref   |shared_kept           |  -15.027|
    |low  |hea6_pat1   |Route_4 | -0.522|    6|P. massiliensis                      |hat_minus_start |start_only_dropped    |  -13.854|
    |low  |hea6_pat1   |Route_4 | -0.522|    7|P. vulgatus ATCC 8482                |hat_minus_ref   |shared_kept           |  -13.536|
    |low  |hea6_pat1   |Route_4 | -0.522|    8|[Clostridium] nexile DSM 1787        |hat_minus_ref   |patient_only_missed   |  -12.371|
    |low  |hea6_pat1   |Route_4 | -0.522|    9|B. eggerthii DSM 20697               |hat_minus_start |shared_kept           |  -10.362|
    |low  |hea6_pat1   |Route_4 | -0.522|   10|O. sp. KLE 1745                      |hat_minus_ref   |patient_only_missed   |   -8.736|
    |low  |hea29_pat8  |Route_1 | -0.555|    1|A. rectalis M104/1                   |hat_minus_start |shared_kept           | -121.040|
    |low  |hea29_pat8  |Route_1 | -0.555|    2|M. gnavus ATCC 29149                 |hat_minus_start |shared_kept           |  -48.333|
    |low  |hea29_pat8  |Route_1 | -0.555|    3|P. vulgatus ATCC 8482                |hat_minus_ref   |shared_kept           |  -44.521|
    |low  |hea29_pat8  |Route_1 | -0.555|    4|P. dorei DSM 17855                   |hat_minus_ref   |shared_kept           |  -26.578|
    |low  |hea29_pat8  |Route_1 | -0.555|    5|[Eubacterium] siraeum DSM 15702      |hat_minus_start |shared_kept           |  -16.223|
    |low  |hea29_pat8  |Route_1 | -0.555|    6|E. coli K-12 MG1655                  |hat_minus_ref   |shared_kept           |  -13.979|
    |low  |hea29_pat8  |Route_1 | -0.555|    7|[Clostridium] nexile DSM 1787        |hat_minus_ref   |patient_only_missed   |  -13.353|
    |low  |hea29_pat8  |Route_1 | -0.555|    8|[Ruminococcus] torques ATCC 27756    |hat_minus_ref   |shared_kept           |   -6.664|
    |low  |hea29_pat8  |Route_1 | -0.555|    9|P. coprocola                         |hat_minus_ref   |absent                |   -5.979|
    |low  |hea29_pat8  |Route_1 | -0.555|   10|H. biformis DSM 3989                 |hat_minus_ref   |absent                |   -5.823|
    |low  |hea2_pat1   |Route_4 | -0.638|    1|A. rectalis M104/1                   |hat_minus_start |start_only_kept       | -456.776|
    |low  |hea2_pat1   |Route_4 | -0.638|    2|M. gnavus ATCC 29149                 |hat_minus_start |shared_kept           |  -48.652|
    |low  |hea2_pat1   |Route_4 | -0.638|    3|B. eggerthii DSM 20697               |hat_minus_start |shared_kept           |  -37.500|
    |low  |hea2_pat1   |Route_4 | -0.638|    4|P. vulgatus ATCC 8482                |hat_minus_ref   |shared_kept           |  -34.397|
    |low  |hea2_pat1   |Route_4 | -0.638|    5|P. dorei DSM 17855                   |hat_minus_ref   |absent                |  -30.051|
    |low  |hea2_pat1   |Route_4 | -0.638|    6|E. ramulus ATCC 29099                |hat_minus_ref   |patient_only_missed   |  -15.280|
    |low  |hea2_pat1   |Route_4 | -0.638|    7|E. coli K-12 MG1655                  |hat_minus_ref   |shared_kept           |  -15.122|
    |low  |hea2_pat1   |Route_4 | -0.638|    8|[Clostridium] nexile DSM 1787        |hat_minus_ref   |patient_only_missed   |  -12.371|
    |low  |hea2_pat1   |Route_4 | -0.638|    9|[Ruminococcus] torques ATCC 27756    |hat_minus_ref   |shared_kept           |   -9.877|
    |low  |hea2_pat1   |Route_4 | -0.638|   10|O. sp. KLE 1745                      |hat_minus_ref   |patient_only_missed   |   -8.736|
    |low  |hea27_pat6  |Route_6 | -0.663|    1|B. fragilis 3 1 12                   |hat_minus_ref   |patient_only_missed   | -330.007|
    |low  |hea27_pat6  |Route_6 | -0.663|    2|P. merdae ATCC 43184                 |hat_minus_start |start_only_kept       | -198.726|
    |low  |hea27_pat6  |Route_6 | -0.663|    3|C. aerofaciens ATCC 25986            |hat_minus_ref   |patient_only_missed   | -182.638|
    |low  |hea27_pat6  |Route_6 | -0.663|    4|P. vulgatus ATCC 8482                |hat_minus_ref   |patient_only_missed   | -153.922|
    |low  |hea27_pat6  |Route_6 | -0.663|    5|D. formicigenerans ATCC 27755        |hat_minus_ref   |patient_only_missed   | -121.408|
    |low  |hea27_pat6  |Route_6 | -0.663|    6|S. salivarius JIM8777                |hat_minus_ref   |start_only_kept       |  -74.307|
    |low  |hea27_pat6  |Route_6 | -0.663|    7|A. rectalis M104/1                   |hat_minus_ref   |start_only_kept       |  -66.753|
    |low  |hea27_pat6  |Route_6 | -0.663|    8|B. ovatus ATCC 8483                  |hat_minus_start |start_only_kept       |  -62.386|
    |low  |hea27_pat6  |Route_6 | -0.663|    9|B. wadsworthia 3 1 6                 |hat_minus_ref   |start_only_kept       |  -45.281|
    |low  |hea27_pat6  |Route_6 | -0.663|   10|A. onderdonkii WAL 8169              |hat_minus_ref   |start_only_kept       |  -42.858|
    |low  |hea5_pat9   |Route_7 | -0.784|    1|A. rectalis M104/1                   |hat_minus_start |shared_kept           | -181.206|
    |low  |hea5_pat9   |Route_7 | -0.784|    2|P. dorei DSM 17855                   |hat_minus_ref   |shared_kept           | -110.356|
    |low  |hea5_pat9   |Route_7 | -0.784|    3|C. aerofaciens ATCC 25986            |hat_minus_ref   |patient_only_missed   | -109.796|
    |low  |hea5_pat9   |Route_7 | -0.784|    4|B. fragilis 3 1 12                   |hat_minus_ref   |patient_only_missed   | -104.261|
    |low  |hea5_pat9   |Route_7 | -0.784|    5|E. coli K-12 MG1655                  |hat_minus_start |shared_kept           |  -88.963|
    |low  |hea5_pat9   |Route_7 | -0.784|    6|M. gnavus ATCC 29149                 |hat_minus_start |start_only_kept       |  -47.219|
    |low  |hea5_pat9   |Route_7 | -0.784|    7|E. coli K-12 MG1655                  |hat_minus_ref   |shared_kept           |  -44.740|
    |low  |hea5_pat9   |Route_7 | -0.784|    8|F. prausnitzii SL3/3                 |hat_minus_start |shared_kept           |  -44.295|
    |low  |hea5_pat9   |Route_7 | -0.784|    9|O. splanchnicus                      |hat_minus_ref   |patient_only_missed   |  -43.735|
    |low  |hea5_pat9   |Route_7 | -0.784|   10|C. eutactus ATCC 27759               |hat_minus_ref   |patient_only_missed   |  -33.206|
    |low  |hea31_pat8  |Route_2 | -1.089|    1|A. rectalis M104/1                   |hat_minus_start |shared_kept           | -386.006|
    |low  |hea31_pat8  |Route_2 | -1.089|    2|M. gnavus ATCC 29149                 |hat_minus_start |patient_only_missed   |  -48.768|
    |low  |hea31_pat8  |Route_2 | -1.089|    3|P. vulgatus ATCC 8482                |hat_minus_ref   |shared_kept           |  -39.617|
    |low  |hea31_pat8  |Route_2 | -1.089|    4|P. dorei DSM 17855                   |hat_minus_ref   |shared_kept           |  -26.933|
    |low  |hea31_pat8  |Route_2 | -1.089|    5|E. coli K-12 MG1655                  |hat_minus_ref   |shared_kept           |  -17.027|
    |low  |hea31_pat8  |Route_2 | -1.089|    6|[Eubacterium] siraeum DSM 15702      |hat_minus_start |shared_kept           |  -16.123|
    |low  |hea31_pat8  |Route_2 | -1.089|    7|[Clostridium] nexile DSM 1787        |hat_minus_ref   |patient_only_missed   |  -13.353|
    |low  |hea31_pat8  |Route_2 | -1.089|    8|A. finegoldii DSM 17242              |hat_minus_ref   |patient_only_missed   |   -8.040|
    |low  |hea31_pat8  |Route_2 | -1.089|    9|P. coprocola                         |hat_minus_ref   |absent                |   -5.979|
    |low  |hea31_pat8  |Route_2 | -1.089|   10|A. shahii WAL 8301                   |hat_minus_ref   |shared_kept           |   -5.935|


    Table: Factor5 — top 10 contributing bacteria per trajectory

    |end  |sample      |route   |  score| rank|species                             |view            |role                  |  contrib|
    |:----|:-----------|:-------|------:|----:|:-----------------------------------|:---------------|:---------------------|--------:|
    |high |hea27_pat6  |Route_6 |  1.581|    1|P. merdae ATCC 43184                |hat_minus_start |start_only_kept       |  788.199|
    |high |hea27_pat6  |Route_6 |  1.581|    2|B. fragilis 3 1 12                  |hat_minus_ref   |patient_only_missed   |  309.236|
    |high |hea27_pat6  |Route_6 |  1.581|    3|C. aerofaciens ATCC 25986           |hat_minus_ref   |patient_only_missed   |  274.244|
    |high |hea27_pat6  |Route_6 |  1.581|    4|B. ovatus ATCC 8483                 |hat_minus_start |start_only_kept       |  251.061|
    |high |hea27_pat6  |Route_6 |  1.581|    5|P. merdae ATCC 43184                |hat_minus_ref   |start_only_kept       |  166.739|
    |high |hea27_pat6  |Route_6 |  1.581|    6|D. formicigenerans ATCC 27755       |hat_minus_ref   |patient_only_missed   |  160.870|
    |high |hea27_pat6  |Route_6 |  1.581|    7|B. ovatus ATCC 8483                 |hat_minus_ref   |start_only_kept       |  160.366|
    |high |hea27_pat6  |Route_6 |  1.581|    8|[Clostridium] clostridioforme CM201 |hat_minus_ref   |start_only_kept       |  115.032|
    |high |hea27_pat6  |Route_6 |  1.581|    9|S. salivarius JIM8777               |hat_minus_ref   |start_only_kept       |  108.059|
    |high |hea27_pat6  |Route_6 |  1.581|   10|B. wadsworthia 3 1 6                |hat_minus_ref   |start_only_kept       |   82.154|
    |high |hea32_pat8  |Route_5 |  0.494|    1|P. dorei DSM 17855                  |hat_minus_ref   |patient_only_missed   |  218.086|
    |high |hea32_pat8  |Route_5 |  0.494|    2|M. gnavus ATCC 29149                |hat_minus_start |shared_dropped        |  104.203|
    |high |hea32_pat8  |Route_5 |  0.494|    3|A. rectalis M104/1                  |hat_minus_start |shared_kept           |   97.721|
    |high |hea32_pat8  |Route_5 |  0.494|    4|P. vulgatus ATCC 8482               |hat_minus_start |shared_kept           |   97.397|
    |high |hea32_pat8  |Route_5 |  0.494|    5|R. bromii L2-63                     |hat_minus_ref   |patient_only_missed   |   82.983|
    |high |hea32_pat8  |Route_5 |  0.494|    6|P. vulgatus ATCC 8482               |hat_minus_ref   |shared_kept           |   54.868|
    |high |hea32_pat8  |Route_5 |  0.494|    7|[Clostridium] nexile DSM 1787       |hat_minus_ref   |patient_only_missed   |   24.829|
    |high |hea32_pat8  |Route_5 |  0.494|    8|B. stercoris ATCC 43183             |hat_minus_start |absent                |   14.875|
    |high |hea32_pat8  |Route_5 |  0.494|    9|F. prausnitzii SL3/3                |hat_minus_ref   |shared_kept           |   14.844|
    |high |hea32_pat8  |Route_5 |  0.494|   10|B. uniformis ATCC 8492              |hat_minus_ref   |shared_kept           |    8.150|
    |high |hea8_pat10  |Route_3 |  0.359|    1|A. rectalis M104/1                  |hat_minus_start |shared_kept           |  347.067|
    |high |hea8_pat10  |Route_3 |  0.359|    2|M. gnavus ATCC 29149                |hat_minus_start |absent                |   93.813|
    |high |hea8_pat10  |Route_3 |  0.359|    3|B. bifidum PRL2010                  |hat_minus_ref   |patient_only_missed   |   35.417|
    |high |hea8_pat10  |Route_3 |  0.359|    4|B. adolescentis ATCC 15703          |hat_minus_start |shared_kept           |   34.704|
    |high |hea8_pat10  |Route_3 |  0.359|    5|[Clostridium] nexile DSM 1787       |hat_minus_ref   |absent                |   28.106|
    |high |hea8_pat10  |Route_3 |  0.359|    6|P. coprocola                        |hat_minus_ref   |patient_only_missed   |   23.385|
    |high |hea8_pat10  |Route_3 |  0.359|    7|S. copri DSM 18205                  |hat_minus_start |start_only_kept       |   15.308|
    |high |hea8_pat10  |Route_3 |  0.359|    8|[Ruminococcus] torques ATCC 27756   |hat_minus_ref   |shared_kept           |   15.019|
    |high |hea8_pat10  |Route_3 |  0.359|    9|B. stercoris ATCC 43183             |hat_minus_start |absent                |   14.875|
    |high |hea8_pat10  |Route_3 |  0.359|   10|D. invisus DSM 15470                |hat_minus_ref   |patient_only_missed   |   12.732|
    |high |hea30_pat10 |Route_3 |  0.310|    1|A. rectalis M104/1                  |hat_minus_start |shared_kept           |  338.147|
    |high |hea30_pat10 |Route_3 |  0.310|    2|M. gnavus ATCC 29149                |hat_minus_start |absent                |   93.813|
    |high |hea30_pat10 |Route_3 |  0.310|    3|B. bifidum PRL2010                  |hat_minus_ref   |patient_only_missed   |   35.417|
    |high |hea30_pat10 |Route_3 |  0.310|    4|[Clostridium] nexile DSM 1787       |hat_minus_ref   |absent                |   28.106|
    |high |hea30_pat10 |Route_3 |  0.310|    5|P. coprocola                        |hat_minus_ref   |patient_only_missed   |   23.385|
    |high |hea30_pat10 |Route_3 |  0.310|    6|B. intestinihominis YIT 11860       |hat_minus_ref   |patient_only_missed   |   16.924|
    |high |hea30_pat10 |Route_3 |  0.310|    7|P. merdae ATCC 43184                |hat_minus_ref   |start_only_kept       |    8.299|
    |high |hea30_pat10 |Route_3 |  0.310|    8|B. cellulosilyticus DSM 14838       |hat_minus_ref   |absent                |    6.143|
    |high |hea30_pat10 |Route_3 |  0.310|    9|F. vincentii 4 1 13                 |hat_minus_ref   |absent                |    5.393|
    |high |hea30_pat10 |Route_3 |  0.310|   10|B. bacterium 1 1 47                 |hat_minus_ref   |shared_kept           |    5.360|
    |high |hea22_pat10 |Route_3 |  0.302|    1|A. rectalis M104/1                  |hat_minus_start |shared_kept           |  347.708|
    |high |hea22_pat10 |Route_3 |  0.302|    2|M. gnavus ATCC 29149                |hat_minus_start |absent                |   93.813|
    |high |hea22_pat10 |Route_3 |  0.302|    3|[Eubacterium] siraeum DSM 15702     |hat_minus_start |shared_dropped        |   50.017|
    |high |hea22_pat10 |Route_3 |  0.302|    4|B. adolescentis ATCC 15703          |hat_minus_start |shared_kept           |   38.980|
    |high |hea22_pat10 |Route_3 |  0.302|    5|[Clostridium] nexile DSM 1787       |hat_minus_ref   |absent                |   28.106|
    |high |hea22_pat10 |Route_3 |  0.302|    6|P. coprocola                        |hat_minus_ref   |patient_only_missed   |   23.385|
    |high |hea22_pat10 |Route_3 |  0.302|    7|B. stercoris ATCC 43183             |hat_minus_start |absent                |   14.875|
    |high |hea22_pat10 |Route_3 |  0.302|    8|D. invisus DSM 15470                |hat_minus_ref   |patient_only_missed   |   12.732|
    |high |hea22_pat10 |Route_3 |  0.302|    9|S. copri DSM 18205                  |hat_minus_start |start_only_kept       |   12.492|
    |high |hea22_pat10 |Route_3 |  0.302|   10|B. cellulosilyticus DSM 14838       |hat_minus_ref   |start_only_kept       |   10.585|
    |high |hea16_pat10 |Route_3 |  0.274|    1|A. rectalis M104/1                  |hat_minus_start |shared_kept           |  264.355|
    |high |hea16_pat10 |Route_3 |  0.274|    2|M. gnavus ATCC 29149                |hat_minus_start |absent                |   93.813|
    |high |hea16_pat10 |Route_3 |  0.274|    3|H. biformis DSM 3989                |hat_minus_ref   |patient_only_missed   |   30.330|
    |high |hea16_pat10 |Route_3 |  0.274|    4|[Clostridium] nexile DSM 1787       |hat_minus_ref   |absent                |   28.106|
    |high |hea16_pat10 |Route_3 |  0.274|    5|P. merdae ATCC 43184                |hat_minus_ref   |start_only_kept       |   26.137|
    |high |hea16_pat10 |Route_3 |  0.274|    6|P. coprocola                        |hat_minus_ref   |patient_only_missed   |   23.385|
    |high |hea16_pat10 |Route_3 |  0.274|    7|S. copri DSM 18205                  |hat_minus_ref   |start_only_kept       |   15.208|
    |high |hea16_pat10 |Route_3 |  0.274|    8|B. stercoris ATCC 43183             |hat_minus_start |absent                |   14.875|
    |high |hea16_pat10 |Route_3 |  0.274|    9|B. adolescentis ATCC 15703          |hat_minus_start |shared_kept           |   14.521|
    |high |hea16_pat10 |Route_3 |  0.274|   10|[Ruminococcus] torques ATCC 27756   |hat_minus_ref   |shared_kept           |   14.153|
    |low  |hea6_pat1   |Route_4 | -0.215|    1|A. rectalis M104/1                  |hat_minus_start |start_only_kept       | -212.986|
    |low  |hea6_pat1   |Route_4 | -0.215|    2|P. merdae ATCC 43184                |hat_minus_start |start_only_dropped    |  -37.754|
    |low  |hea6_pat1   |Route_4 | -0.215|    3|B. fragilis 3 1 12                  |hat_minus_ref   |absent                |  -30.664|
    |low  |hea6_pat1   |Route_4 | -0.215|    4|A. onderdonkii WAL 8169             |hat_minus_ref   |shared_kept           |  -20.355|
    |low  |hea6_pat1   |Route_4 | -0.215|    5|C. aerofaciens ATCC 25986           |hat_minus_ref   |absent                |  -18.538|
    |low  |hea6_pat1   |Route_4 | -0.215|    6|P. massiliensis                     |hat_minus_start |start_only_dropped    |  -10.078|
    |low  |hea6_pat1   |Route_4 | -0.215|    7|P. dorei DSM 17855                  |hat_minus_ref   |start_only_dropped    |   -9.660|
    |low  |hea6_pat1   |Route_4 | -0.215|    8|[Clostridium] clostridioforme CM201 |hat_minus_ref   |shared_dropped        |   -7.424|
    |low  |hea6_pat1   |Route_4 | -0.215|    9|L. bacterium 1 4 56FAA              |hat_minus_ref   |start_only_kept       |   -6.628|
    |low  |hea6_pat1   |Route_4 | -0.215|   10|B. ovatus ATCC 8483                 |hat_minus_ref   |shared_kept           |   -6.570|
    |low  |hea5_pat9   |Route_7 | -0.257|    1|A. rectalis M104/1                  |hat_minus_start |shared_kept           | -151.229|
    |low  |hea5_pat9   |Route_7 | -0.257|    2|P. merdae ATCC 43184                |hat_minus_ref   |shared_kept           |  -51.172|
    |low  |hea5_pat9   |Route_7 | -0.257|    3|E. coli K-12 MG1655                 |hat_minus_start |shared_kept           |  -45.902|
    |low  |hea5_pat9   |Route_7 | -0.257|    4|P. merdae ATCC 43184                |hat_minus_start |shared_kept           |  -37.099|
    |low  |hea5_pat9   |Route_7 | -0.257|    5|P. dorei DSM 17855                  |hat_minus_ref   |shared_kept           |  -35.475|
    |low  |hea5_pat9   |Route_7 | -0.257|    6|O. splanchnicus                     |hat_minus_ref   |patient_only_missed   |  -26.309|
    |low  |hea5_pat9   |Route_7 | -0.257|    7|B. ovatus ATCC 8483                 |hat_minus_ref   |patient_only_missed   |  -24.991|
    |low  |hea5_pat9   |Route_7 | -0.257|    8|D. longicatena DSM 13814            |hat_minus_ref   |patient_only_missed   |  -21.441|
    |low  |hea5_pat9   |Route_7 | -0.257|    9|P. vulgatus ATCC 8482               |hat_minus_start |shared_kept           |  -15.366|
    |low  |hea5_pat9   |Route_7 | -0.257|   10|F. prausnitzii SL3/3                |hat_minus_ref   |shared_kept           |  -14.899|
    |low  |hea2_pat1   |Route_4 | -0.291|    1|A. rectalis M104/1                  |hat_minus_start |start_only_kept       | -381.210|
    |low  |hea2_pat1   |Route_4 | -0.291|    2|P. merdae ATCC 43184                |hat_minus_start |absent                |  -37.800|
    |low  |hea2_pat1   |Route_4 | -0.291|    3|B. fragilis 3 1 12                  |hat_minus_ref   |start_only_dropped    |  -30.664|
    |low  |hea2_pat1   |Route_4 | -0.291|    4|C. aerofaciens ATCC 25986           |hat_minus_ref   |start_only_dropped    |  -18.538|
    |low  |hea2_pat1   |Route_4 | -0.291|    5|B. ovatus ATCC 8483                 |hat_minus_ref   |shared_dropped        |  -17.210|
    |low  |hea2_pat1   |Route_4 | -0.291|    6|E. ramulus ATCC 29099               |hat_minus_ref   |patient_only_missed   |  -12.875|
    |low  |hea2_pat1   |Route_4 | -0.291|    7|S. salivarius JIM8777               |hat_minus_ref   |start_only_dropped    |   -9.681|
    |low  |hea2_pat1   |Route_4 | -0.291|    8|P. dorei DSM 17855                  |hat_minus_ref   |absent                |   -9.660|
    |low  |hea2_pat1   |Route_4 | -0.291|    9|B. ovatus ATCC 8483                 |hat_minus_start |shared_dropped        |   -8.799|
    |low  |hea2_pat1   |Route_4 | -0.291|   10|[Ruminococcus] torques ATCC 27756   |hat_minus_ref   |shared_kept           |   -8.109|
    |low  |hea31_pat8  |Route_2 | -0.315|    1|A. rectalis M104/1                  |hat_minus_start |shared_kept           | -322.148|
    |low  |hea31_pat8  |Route_2 | -0.315|    2|B. stercoris ATCC 43183             |hat_minus_start |start_only_dropped    |  -52.763|
    |low  |hea31_pat8  |Route_2 | -0.315|    3|B. fragilis 3 1 12                  |hat_minus_ref   |shared_kept           |  -23.576|
    |low  |hea31_pat8  |Route_2 | -0.315|    4|B. ovatus ATCC 8483                 |hat_minus_start |shared_kept           |  -20.155|
    |low  |hea31_pat8  |Route_2 | -0.315|    5|B. ovatus ATCC 8483                 |hat_minus_ref   |shared_kept           |  -19.059|
    |low  |hea31_pat8  |Route_2 | -0.315|    6|C. aerofaciens ATCC 25986           |hat_minus_ref   |start_only_dropped    |  -18.538|
    |low  |hea31_pat8  |Route_2 | -0.315|    7|[Eubacterium] siraeum DSM 15702     |hat_minus_start |shared_kept           |  -14.910|
    |low  |hea31_pat8  |Route_2 | -0.315|    8|P. merdae ATCC 43184                |hat_minus_start |shared_kept           |  -13.188|
    |low  |hea31_pat8  |Route_2 | -0.315|    9|P. dorei DSM 17855                  |hat_minus_ref   |shared_kept           |   -8.658|
    |low  |hea31_pat8  |Route_2 | -0.315|   10|P. vulgatus ATCC 8482               |hat_minus_ref   |shared_kept           |   -7.840|
    |low  |hea24_pat6  |Route_6 | -1.333|    1|M. gnavus ATCC 29149                |hat_minus_start |shared_kept           | -907.391|
    |low  |hea24_pat6  |Route_6 | -1.333|    2|[Clostridium] nexile DSM 1787       |hat_minus_ref   |patient_only_missed   | -249.621|
    |low  |hea24_pat6  |Route_6 | -1.333|    3|B. stercoris ATCC 43183             |hat_minus_start |shared_kept           | -222.734|
    |low  |hea24_pat6  |Route_6 | -1.333|    4|B. adolescentis ATCC 15703          |hat_minus_start |start_only_dropped    | -114.528|
    |low  |hea24_pat6  |Route_6 | -1.333|    5|F. vincentii 4 1 13                 |hat_minus_ref   |extra_used_in_patient |  -71.314|
    |low  |hea24_pat6  |Route_6 | -1.333|    6|B. cellulosilyticus DSM 14838       |hat_minus_ref   |patient_only_missed   |  -65.185|
    |low  |hea24_pat6  |Route_6 | -1.333|    7|P. vulgatus ATCC 8482               |hat_minus_start |shared_kept           |  -39.345|
    |low  |hea24_pat6  |Route_6 | -1.333|    8|P. merdae ATCC 43184                |hat_minus_start |absent                |  -37.800|
    |low  |hea24_pat6  |Route_6 | -1.333|    9|C. aerofaciens ATCC 25986           |hat_minus_ref   |shared_kept           |  -30.453|
    |low  |hea24_pat6  |Route_6 | -1.333|   10|F. animalis 4 8                     |hat_minus_ref   |extra_used            |  -28.730|
    |low  |hea7_pat6   |Route_6 | -1.371|    1|M. gnavus ATCC 29149                |hat_minus_start |shared_kept           | -901.868|
    |low  |hea7_pat6   |Route_6 | -1.371|    2|P. vulgatus ATCC 8482               |hat_minus_start |shared_kept           | -293.711|
    |low  |hea7_pat6   |Route_6 | -1.371|    3|[Clostridium] nexile DSM 1787       |hat_minus_ref   |patient_only_missed   | -249.621|
    |low  |hea7_pat6   |Route_6 | -1.371|    4|F. vincentii 4 1 13                 |hat_minus_ref   |patient_only_missed   |  -79.207|
    |low  |hea7_pat6   |Route_6 | -1.371|    5|B. fragilis 3 1 12                  |hat_minus_ref   |shared_kept           |  -67.899|
    |low  |hea7_pat6   |Route_6 | -1.371|    6|B. cellulosilyticus DSM 14838       |hat_minus_ref   |patient_only_missed   |  -65.185|
    |low  |hea7_pat6   |Route_6 | -1.371|    7|P. merdae ATCC 43184                |hat_minus_start |absent                |  -37.800|
    |low  |hea7_pat6   |Route_6 | -1.371|    8|A. rectalis M104/1                  |hat_minus_start |start_only_dropped    |  -35.776|
    |low  |hea7_pat6   |Route_6 | -1.371|    9|[Clostridium] symbiosum WAL-14673   |hat_minus_ref   |start_only_kept       |  -35.386|
    |low  |hea7_pat6   |Route_6 | -1.371|   10|S. vestibularis F0396               |hat_minus_ref   |shared_kept           |  -28.405|

``` r
write.csv(bind_rows(lapply(names(eq), function(fc) cbind(factor = fc, eq[[fc]]$table))),
          paste0(OUT_PREFIX, "_equifinality_tables.csv"), row.names = FALSE)
```

``` r
roles <- lock$taxon_role[samples, , drop = FALSE]
is_extra <- roles %in% c("extra_used", "extra_used_in_patient")
dim(is_extra) <- dim(roles); dimnames(is_extra) <- dimnames(roles)

# 1. Roles found in the equifinality tables (all NA = lookup bug)
table(unlist(lapply(eq, function(e) e$table$role)), useNA = "ifany")
```

                   absent            extra_used extra_used_in_patient 
                       56                     3                     2 
      patient_only_missed        shared_dropped           shared_kept 
                      147                    11                   266 
       start_only_dropped       start_only_kept 
                       46                    69 

``` r
# 2. Do the extras reach the model? Bacteria used as an extra in at least
#    one trajectory, and how many of them survived the filtering in each view
extra_taxa  <- colnames(is_extra)[colSums(is_extra) > 0]
model_taxa  <- lapply(setNames(views_names(mofa_model), views_names(mofa_model)), function(v)
  unique(sub("^dGRNLR_[^_]+_(.+)$", "\\1", rownames(views_scaled[[v]]))))
kable(data.frame(
  extras_used_somewhere  = length(extra_taxa),
  used_in_3plus_traj     = sum(colSums(is_extra) >= 3),
  in_trajectory_view     = sum(extra_taxa %in% model_taxa[[VIEW_TRAJ]]),
  in_convergence_view    = sum(extra_taxa %in% model_taxa[[VIEW_CNVRGNZ]])),
  caption = "Extras used by the estimate, and how many are in the model")
```

| extras_used_somewhere | used_in_3plus_traj | in_trajectory_view | in_convergence_view |
|---:|---:|---:|---:|
| 31 | 23 | 0 | 21 |

Extras used by the estimate, and how many are in the model

``` r
# 3. Where do the extras rank? For each factor and trajectory, the rank of the
#    best-ranked extra it uses, among all bacteria (1 = top contributor)
extra_rank <- bind_rows(lapply(FACTOR_NAMES, function(fc) {
  cb <- contrib_by_bacterium(fc)
  z  <- factors_matrix[, fc]
  cb %>%
    mutate(aligned = contrib * sign(z[sample])) %>%
    group_by(sample) %>%
    mutate(rank = rank(-aligned, ties.method = "first")) %>%
    filter(is_extra[cbind(sample, taxon)]) %>%
    summarise(best_extra_rank = min(rank), .groups = "drop") %>%
    mutate(factor = fc)
}))
extra_rank %>% group_by(factor) %>%
  summarise(trajectories_with_extra_in_model = n(),
            median_best_rank = median(best_extra_rank),
            best_rank_overall = min(best_extra_rank)) %>%
  kable(caption = "Rank of the best extra among contributing bacteria, per factor")
```

| factor  | trajectories_with_extra_in_model | median_best_rank | best_rank_overall |
|:--------|---------------------------------:|-----------------:|------------------:|
| Factor1 |                               32 |             43.5 |                12 |
| Factor2 |                               32 |             53.5 |                 9 |
| Factor3 |                               32 |             58.0 |                18 |
| Factor4 |                               32 |             55.5 |                 6 |
| Factor5 |                               32 |             42.5 |                 5 |

Rank of the best extra among contributing bacteria, per factor

## Discriminant features per grouping (plotLoadings)

For a grouping of the trajectories (route, stage of the attractor,
attractor patient), a sparse multiblock discriminant analysis (DIABLO,
`block.splsda()` in mixOmics) is fitted on the two views, and
`plotLoadings()` shows, for one view and one component, the features
selected by the model:

- **bar length and sign**: the loading of the feature on the component,
  i.e. how strongly and in which direction the feature drives the
  separation of the groups along that component;
- **bar colour**: the group in which the feature has its **highest**
  median value (`contrib = "max"`), so each bar says which group the
  feature characterizes.

Groups with a single trajectory are removed before fitting (a group of
one cannot be characterized). Two caveats for interpretation: routes are
clusters of the MOFA factor scores, so their discriminant features
overlap the MOFA drivers by construction; and attractor characteristics
repeat over the trajectories of an attractor, so stage and attractor
groupings rest on few independent patients.

``` r
LOAD_NCOMP  <- 2          # components per model
LOAD_KEEPX  <- 20         # features selected per view and component
LOAD_NDISP  <- 20         # features displayed per plot
LOAD_METHOD <- "median"   # group summary used to colour the bars (robust with few trajectories)
MIN_GROUP_N <- 2          # groups with fewer trajectories are removed

views_scaled <- lock$views_scaled                     # features × trajectories, per view

# Readable, unique feature names: "B. ovatus | S-Adenosyl-L-methionine"
lab_map  <- weights_df %>% distinct(feature, species, compound, taxon_id, kegg_id)
readable <- function(f) {
  i <- match(f, lab_map$feature)
  paste0(short_name(coalesce(lab_map$species[i], lab_map$taxon_id[i])), " | ",
         trunc_lab(coalesce(lab_map$compound[i], lab_map$kegg_id[i]), 30))
}

# Blocks: trajectories × features, one per view
X_all <- list(trajectory  = t(views_scaled[[VIEW_TRAJ]])[samples, ],
              convergence = t(views_scaled[[VIEW_CNVRGNZ]])[samples, ])
X_all <- lapply(X_all, function(m) { colnames(m) <- make.unique(readable(colnames(m))); m })

# Groupings of the trajectories and their colours
attr_ids <- sort(unique(meta_aligned$attractor_id))
groupings <- list(
  route = list(y = meta_aligned$route, cols = route_cols, title = "Route"),
  stage = list(y = meta_aligned$CRC_stage, cols = stage_cols, title = "Attractor stage (AJCC)"),
  attractor = list(y = meta_aligned$attractor_id,
                   cols = setNames(colorRampPalette(brewer.pal(8, "Dark2"))(length(attr_ids)), attr_ids),
                   title = "Attractor patient")
)
```

``` r
fit_grouping <- function(g) {
  y    <- factor(g$y)
  n    <- table(y)
  keep <- y %in% names(n)[n >= MIN_GROUP_N]           # remove groups of one trajectory
  y    <- droplevels(y[keep])

  # Rows of the kept trajectories; drop features constant among them
  X <- lapply(X_all, function(m) {
    m <- m[keep, , drop = FALSE]
    m[, apply(m, 2, sd) > 0, drop = FALSE]
  })

  design <- matrix(0.1, 2, 2, dimnames = list(names(X), names(X))); diag(design) <- 0
  fit <- block.splsda(X, y, ncomp = LOAD_NCOMP, design = design, max.iter = 1000,
                      keepX = lapply(X, function(.) rep(LOAD_KEEPX, LOAD_NCOMP)))

  list(fit = fit, X = X, y = y, title = g$title,
       cols = g$cols[levels(y)],
       removed = names(n)[n < MIN_GROUP_N])
}

fits <- lapply(groupings, fit_grouping)

kable(data.frame(
  grouping   = names(fits),
  groups     = vapply(fits, function(f) nlevels(f$y), integer(1)),
  trajectories_used = vapply(fits, function(f) length(f$y), integer(1)),
  removed_groups    = vapply(fits, function(f) paste(f$removed, collapse = ", "), character(1))
), row.names = FALSE, caption = "Groupings used for the discriminant analysis")
```

| grouping  | groups | trajectories_used | removed_groups      |
|:----------|-------:|------------------:|:--------------------|
| route     |      5 |                30 | Route_2, Route_7    |
| stage     |      4 |                32 |                     |
| attractor |      6 |                29 | pat13, pat17, pat18 |

Groupings used for the discriminant analysis

One plot per grouping, view and component. The same plots are saved in
one PDF per grouping.

``` r
plot_loadings_one <- function(res, block, comp) {
  plotLoadings(res$fit, comp = comp, block = block,
               contrib = "max", method = LOAD_METHOD,
               ndisplay = LOAD_NDISP,
               legend.color = unname(res$cols),
               size.name = 0.6, size.legend = 0.7,
               size.title = 1,                                 # default (2) cuts long titles
               title = sprintf("Component %d · %s view\n%s", comp, block, res$title))
}

for (g in names(fits)) {
  for (block in names(X_all)) for (comp in seq_len(LOAD_NCOMP))
    plot_loadings_one(fits[[g]], block, comp)               # shown in the document

  pdf(paste0(OUT_PREFIX, "_plotLoadings_", g, ".pdf"), width = 10, height = 7)
  for (block in names(X_all)) for (comp in seq_len(LOAD_NCOMP))
    plot_loadings_one(fits[[g]], block, comp)               # saved to file
  invisible(dev.off())
}
```

![](02_factors_routes_DIABLO_equifinality_files/figure-commonmark/loadings-plots-1.png)

![](02_factors_routes_DIABLO_equifinality_files/figure-commonmark/loadings-plots-2.png)

![](02_factors_routes_DIABLO_equifinality_files/figure-commonmark/loadings-plots-3.png)

![](02_factors_routes_DIABLO_equifinality_files/figure-commonmark/loadings-plots-4.png)

![](02_factors_routes_DIABLO_equifinality_files/figure-commonmark/loadings-plots-5.png)

![](02_factors_routes_DIABLO_equifinality_files/figure-commonmark/loadings-plots-6.png)

![](02_factors_routes_DIABLO_equifinality_files/figure-commonmark/loadings-plots-7.png)

![](02_factors_routes_DIABLO_equifinality_files/figure-commonmark/loadings-plots-8.png)

![](02_factors_routes_DIABLO_equifinality_files/figure-commonmark/loadings-plots-9.png)

![](02_factors_routes_DIABLO_equifinality_files/figure-commonmark/loadings-plots-10.png)

![](02_factors_routes_DIABLO_equifinality_files/figure-commonmark/loadings-plots-11.png)

![](02_factors_routes_DIABLO_equifinality_files/figure-commonmark/loadings-plots-12.png)

The same information as a table: for each selected feature, its loading
and the group in which its median is highest.

``` r
contrib_table <- function(res, g) {
  bind_rows(lapply(names(res$X), function(block) bind_rows(lapply(seq_len(LOAD_NCOMP), function(comp) {
    sv  <- selectVar(res$fit, comp = comp)[[block]]$value
    Xb  <- res$X[[block]][, rownames(sv), drop = FALSE]
    med <- apply(Xb, 2, function(x) tapply(x, res$y, median))
    data.frame(grouping = g, view = block, component = comp,
               feature = rownames(sv), loading = sv$value.var,
               top_group = rownames(med)[apply(med, 2, which.max)])
  }))))
}
loadings_tab <- bind_rows(lapply(names(fits), function(g) contrib_table(fits[[g]], g)))
write.csv(loadings_tab, paste0(OUT_PREFIX, "_plotLoadings_selected_features.csv"), row.names = FALSE)

kable(loadings_tab %>% filter(grouping == "route", component == 1) %>%
        arrange(view, desc(abs(loading))),
      digits = 3, row.names = FALSE,
      caption = "Route, component 1: selected features, loadings and characterized route")
```

| grouping | view | component | feature | loading | top_group |
|:---|:---|---:|:---|---:|:---|
| route | convergence | 1 | F. sanfranciscensis TMW 1.1304 \| S-Adenosyl-L-homocysteine | 0.500 | Route_1 |
| route | convergence | 1 | F. sanfranciscensis TMW 1.1304 \| Ammonia | 0.500 | Route_1 |
| route | convergence | 1 | F. sanfranciscensis TMW 1.1304 \| Thioredoxin | 0.500 | Route_1 |
| route | convergence | 1 | F. sanfranciscensis TMW 1.1304 \| Thioredoxin disulfide | -0.500 | Route_4 |
| route | convergence | 1 | S. gordonii Challis CH1 \| beta-D-Glucose | 0.000 | Route_1 |
| route | convergence | 1 | S. gordonii Challis CH1 \| Acetate | 0.000 | Route_1 |
| route | convergence | 1 | S. gordonii Challis CH1 \| D-Glucose 1-phosphate | 0.000 | Route_1 |
| route | convergence | 1 | S. gordonii Challis CH1 \| Thioredoxin | 0.000 | Route_1 |
| route | convergence | 1 | S. gordonii Challis CH1 \| N-Acetyl-D-galactosamine | 0.000 | Route_1 |
| route | convergence | 1 | S. gordonii Challis CH1 \| L-Glutamate | 0.000 | Route_1 |
| route | convergence | 1 | S. gordonii Challis CH1 \| 5’-Deoxyadenosine | 0.000 | Route_1 |
| route | convergence | 1 | S. gordonii Challis CH1 \| Fe2+ | 0.000 | Route_1 |
| route | convergence | 1 | S. gordonii Challis CH1 \| S-Adenosyl-L-homocysteine | 0.000 | Route_1 |
| route | convergence | 1 | S. gordonii Challis CH1 \| Ammonia | 0.000 | Route_1 |
| route | convergence | 1 | S. gordonii Challis CH1 \| 2-Oxoglutarate | 0.000 | Route_4 |
| route | convergence | 1 | S. gordonii Challis CH1 \| L-Glutamine | 0.000 | Route_4 |
| route | convergence | 1 | S. gordonii Challis CH1 \| alpha-D-Ribose 1-phosphate | 0.000 | Route_1 |
| route | convergence | 1 | S. gordonii Challis CH1 \| L-Methionine | 0.000 | Route_1 |
| route | convergence | 1 | S. gordonii Challis CH1 \| Protein N(pi)-phospho-L-histi… | 0.000 | Route_4 |
| route | convergence | 1 | S. gordonii Challis CH1 \| D-Glucose | 0.000 | Route_1 |
| route | convergence | 1 | S. gordonii Challis CH1 \| Malonyl-CoA | 0.000 | Route_4 |
| route | convergence | 1 | S. gordonii Challis CH1 \| D-Fructose | 0.000 | Route_1 |
| route | convergence | 1 | S. gordonii Challis CH1 \| Isopentenyl diphosphate | 0.000 | Route_4 |
| route | convergence | 1 | S. gordonii Challis CH1 \| 2-Deoxy-D-ribose 1-phosphate | 0.000 | Route_1 |
| route | convergence | 1 | S. gordonii Challis CH1 \| Oxidized \[2Fe-2S\] ferredoxin | 0.000 | Route_1 |
| route | convergence | 1 | S. gordonii Challis CH1 \| Pyruvate | 0.000 | Route_4 |
| route | convergence | 1 | S. gordonii Challis CH1 \| D-Galactose | 0.000 | Route_1 |
| route | convergence | 1 | S. gordonii Challis CH1 \| N-Acetyl-D-glucosamine | 0.000 | Route_1 |
| route | convergence | 1 | S. gordonii Challis CH1 \| (S)-Methylmalonyl-CoA | 0.000 | Route_4 |
| route | convergence | 1 | S. gordonii Challis CH1 \| Acetyl-CoA | 0.000 | Route_4 |
| route | convergence | 1 | S. gordonii Challis CH1 \| Phosphoenolpyruvate | 0.000 | Route_1 |
| route | convergence | 1 | S. gordonii Challis CH1 \| Nucleoside triphosphate | 0.000 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| Reduced ferredoxin | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| beta-D-Glucose | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| Ubiquinol | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| N-Acetyl-D-galactosamine | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| 2-Oxoglutarate | 0.107 | Route_1 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| L-Aspartate | 0.107 | Route_1 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| L-Methionine | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| 2-Deoxy-D-ribose 1-phosphate | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| Oxidized azurin | 0.107 | Route_1 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| Reduced azurin | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| Acetyl-CoA | 0.107 | Route_1 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| CMP | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| Carboxylate | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| Acyl-carrier protein | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| Guanine | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| UDP-N-acetyl-alpha-D-glucosam… | 0.107 | Route_1 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| Succinyl-CoA | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| sn-Glycerol 3-phosphate | 0.107 | Route_1 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| Nicotinamide | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| Fatty acid | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| Hypoxanthine | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| Thioredoxin | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| Thioredoxin disulfide | 0.107 | Route_1 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| (S)-Methylmalonyl-CoA | 0.107 | Route_1 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| D-Glucono-1,5-lactone 6-phosp… | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| Lactate | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| CMP-3-deoxy-D-manno-octuloson… | 0.107 | Route_1 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| Purine | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| Quinone | 0.107 | Route_1 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| Hydroquinone | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| Reduced \[2Fe-2S\] ferredoxin | 0.107 | Route_1 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| Hydrogen peroxide | 0.107 | Route_1 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| L-Alanine | 0.107 | Route_1 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| UDP-alpha-D-galactose | 0.107 | Route_1 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| Phosphoenolpyruvate | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| L-Tryptophan | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| D-Fructose 6-phosphate | 0.107 | Route_1 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| Tetrahydrofolate | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| CDP | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| Glycerol | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| D-Glyceraldehyde 3-phosphate | 0.107 | Route_1 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| 5-Phospho-alpha-D-ribose 1-di… | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| 3-Methyl-2-oxobutanoic acid | 0.107 | Route_1 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| (S)-Malate | 0.107 | Route_1 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| Thymine | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| D-Glutamate | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| dCMP | 0.107 | Route_1 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| Amide | 0.107 | Route_1 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| Phosphatidylglycerol | 0.107 | Route_1 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| dUMP | 0.107 | Route_1 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| Starch | 0.107 | Route_1 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| Xanthine | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| Dihydrofolate | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| L-Aspartate 4-semialdehyde | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| trans,trans-Farnesyl diphosph… | 0.107 | Route_1 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| NDP | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| dCTP | 0.107 | Route_1 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| Dextrin | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| Deamino-NAD+ | 0.107 | Route_1 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| 2-Acetolactate | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| O-Acetyl-L-serine | 0.107 | Route_1 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| L-Histidinol phosphate | 0.107 | Route_1 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| Pantetheine 4’-phosphate | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| beta-D-Glucose 6-phosphate | 0.107 | Route_1 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| (R)-Methylmalonyl-CoA | 0.107 | Route_1 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| GDP-4-dehydro-6-deoxy-D-manno… | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| tRNA guanine | 0.107 | Route_1 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| Protein lysine | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| D-Galactono-1,5-lactone | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| \[Protein\]-L-cysteine | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| 4-Hydroxybenzoyl-CoA | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| dTDP-L-rhamnose | 0.107 | Route_1 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| D-Galactono-1,4-lactone | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| Folinic acid | 0.107 | Route_1 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| Ribonucleoside diphosphate | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| 2’-Deoxyribonucleoside diphos… | 0.107 | Route_1 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| (R)-2,3-Dihydroxy-3-methylbut… | 0.107 | Route_1 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| 4-Deoxy-beta-D-gluc-4-enurono… | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| Selenate | 0.107 | Route_1 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| Undecaprenyl-diphospho-N-acet… | 0.107 | Route_1 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| 2-C-Methyl-D-erythritol 2,4-c… | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| N-D-Ribosylpurine | 0.107 | Route_1 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| Purine deoxyribonucleoside | 0.107 | Route_1 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| \[Fe-S\] cluster scaffold prote… | 0.107 | Route_1 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| \[Fe-S\] cluster scaffold prote….1 | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| G10495 | -0.107 | Route_4 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| G10614 | 0.107 | Route_1 |
| route | trajectory | 1 | B. eggerthii DSM 20697 \| G10620 | -0.107 | Route_4 |

Route, component 1: selected features, loadings and characterized route

## DIABLO on three blocks: trajectory, convergence and clinical

The routes are discriminated using three blocks at once: the two MOFA
views (trajectory and convergence) and a **clinical** block describing
each trajectory: the attractor’s stage, age, sex and BMI, the healthy
individual’s age, sex and BMI, the approximation error, and the
attractor itself (one indicator column per attractor patient). The
outcome is the route; routes with a single trajectory are removed, as
above.

The figure shows, for each block and component, the selected variables:
bar length and sign give the loading, bar colour the route in which the
variable is highest (median for the omics blocks, mean for the clinical
block, whose indicator and sex columns are 0/1, so medians would mostly
tie at 0). The clinical block shows which characteristics of the
trajectories go with each route; since attractor characteristics repeat
over the trajectories of an attractor, they rest on few independent
patients.

``` r
KEEP_CLIN     <- 10   # clinical variables selected per component (at most)
DIABLO3_NDISP <- 15   # variables displayed per block and component

# Clinical block: trajectories × variables
clin <- data.frame(
  `Attractor stage`  = meta_aligned$stage_num,
  `Attractor age`    = meta_aligned$age,
  `Attractor male`   = as.integer(meta_aligned$gender == "male"),
  `Attractor BMI`    = meta_aligned$BMI,
  `Healthy age`      = meta_aligned$hea_age,
  `Healthy male`     = as.integer(meta_aligned$hea_gender == "male"),
  `Healthy BMI`      = meta_aligned$hea_BMI,
  `Approximation error` = meta_aligned$pred_err,
  check.names = FALSE
)
attr_dummies <- model.matrix(~ 0 + attractor_id, data = meta_aligned)
colnames(attr_dummies) <- sub("^attractor_id", "Attractor ", colnames(attr_dummies))
X_clin <- cbind(as.matrix(clin), attr_dummies)
rownames(X_clin) <- samples
stopifnot(!anyNA(X_clin))

# Outcome: routes, without single-trajectory routes
y_all <- factor(meta_aligned$route)
n_rt  <- table(y_all)
keep3 <- y_all %in% names(n_rt)[n_rt >= MIN_GROUP_N]
y3    <- droplevels(y_all[keep3])

X3 <- list(trajectory  = X_all$trajectory[keep3, , drop = FALSE],
           convergence = X_all$convergence[keep3, , drop = FALSE],
           clinical    = X_clin[keep3, , drop = FALSE])
X3 <- lapply(X3, function(m) m[, apply(m, 2, sd) > 0, drop = FALSE])   # drop constant columns

design3 <- matrix(0.1, 3, 3, dimnames = list(names(X3), names(X3))); diag(design3) <- 0
fit3 <- block.splsda(X3, y3, ncomp = LOAD_NCOMP, design = design3, max.iter = 1000,
                     keepX = list(trajectory  = rep(LOAD_KEEPX, LOAD_NCOMP),
                                  convergence = rep(LOAD_KEEPX, LOAD_NCOMP),
                                  clinical    = rep(min(KEEP_CLIN, ncol(X3$clinical)), LOAD_NCOMP)))

# Selected variables, loadings and the route in which each is highest
diablo3_tab <- bind_rows(lapply(names(X3), function(block) bind_rows(lapply(seq_len(LOAD_NCOMP), function(comp) {
  sv  <- selectVar(fit3, comp = comp)[[block]]$value
  Xb  <- X3[[block]][, rownames(sv), drop = FALSE]
  fun <- if (block == "clinical") mean else median
  smr <- apply(Xb, 2, function(x) tapply(x, y3, fun))
  smr <- matrix(smr, nrow = nlevels(y3), dimnames = list(levels(y3), colnames(Xb)))
  data.frame(block = block, component = comp, feature = rownames(sv),
             loading = sv$value.var, top_group = rownames(smr)[apply(smr, 2, which.max)])
}))))
write.csv(diablo3_tab, paste0(OUT_PREFIX, "_diablo3_routes_selected.csv"), row.names = FALSE)

cat(sprintf("Routes used: %s (removed: %s); clinical variables: %d\n",
            paste(levels(y3), collapse = ", "),
            paste(names(n_rt)[n_rt < MIN_GROUP_N], collapse = ", "), ncol(X3$clinical)))
```

    Routes used: Route_1, Route_3, Route_4, Route_5, Route_6 (removed: Route_2, Route_7); clinical variables: 17

``` r
kable(diablo3_tab %>% filter(block == "clinical") %>% arrange(component, desc(abs(loading))),
      digits = 3, row.names = FALSE,
      caption = "Clinical variables selected by the three-block DIABLO, with the route in which each is highest")
```

| block    | component | feature             | loading | top_group |
|:---------|----------:|:--------------------|--------:|:----------|
| clinical |         1 | Attractor pat6      |   0.787 | Route_6   |
| clinical |         1 | Attractor BMI       |   0.420 | Route_6   |
| clinical |         1 | Approximation error |   0.411 | Route_6   |
| clinical |         1 | Healthy BMI         |   0.111 | Route_5   |
| clinical |         1 | Attractor male      |  -0.105 | Route_5   |
| clinical |         1 | Attractor pat1      |  -0.080 | Route_4   |
| clinical |         1 | Attractor stage     |  -0.050 | Route_3   |
| clinical |         1 | Attractor pat10     |  -0.044 | Route_3   |
| clinical |         1 | Attractor pat8      |  -0.025 | Route_5   |
| clinical |         1 | Attractor pat9      |  -0.017 | Route_1   |
| clinical |         2 | Attractor pat1      |   0.808 | Route_4   |
| clinical |         2 | Attractor male      |  -0.361 | Route_5   |
| clinical |         2 | Attractor stage     |  -0.266 | Route_3   |
| clinical |         2 | Attractor age       |  -0.205 | Route_5   |
| clinical |         2 | Attractor pat10     |  -0.195 | Route_3   |
| clinical |         2 | Attractor pat8      |  -0.169 | Route_5   |
| clinical |         2 | Attractor pat9      |  -0.145 | Route_1   |
| clinical |         2 | Healthy age         |   0.114 | Route_4   |
| clinical |         2 | Attractor pat11     |  -0.048 | Route_1   |
| clinical |         2 | Healthy BMI         |  -0.024 | Route_5   |

Clinical variables selected by the three-block DIABLO, with the route in
which each is highest

``` r
block_title <- c(trajectory  = "Trajectory view",
                 convergence = "Convergence view",
                 clinical    = "Clinical")

d3 <- diablo3_tab %>%
  group_by(block, component) %>%
  slice_max(abs(loading), n = DIABLO3_NDISP, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(panel = sprintf("%s · component %d", block_title[block], component),
         panel = factor(panel, levels = unique(panel[order(match(block, names(X3)), component)])),
         key   = paste(panel, feature, sep = "___"))
d3$key <- factor(d3$key, levels = d3$key[order(d3$panel, abs(d3$loading))])   # largest bar on top

p_diablo3 <- ggplot(d3, aes(loading, key, fill = top_group)) +
  geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.2) +
  geom_col(width = 0.8) +
  facet_wrap(~ panel, ncol = LOAD_NCOMP, scales = "free_y") +          # rows: blocks; columns: components
  scale_y_discrete(labels = function(x) sub("^.*___", "", x)) +
  scale_fill_manual(values = route_cols, name = "Route in which the variable is highest") +
  labs(x = "Loading", y = NULL,
       title = "DIABLO with routes as outcome: trajectory, convergence and clinical blocks") +
  theme_bw(base_size = 6) +
  theme(axis.text.y     = element_text(size = 4.5),
        strip.text      = element_text(size = 6, face = "bold"),
        legend.position = "bottom",
        legend.key.size = unit(2.5, "mm"),
        plot.title      = element_text(size = 7, face = "bold"))
p_diablo3
```

![](02_factors_routes_DIABLO_equifinality_files/figure-commonmark/diablo3-figure-1.png)

``` r
f3 <- paste0(OUT_PREFIX, "_diablo3_routes_", FIG_W_MM, "x", FIG_H_MM, "mm")
ggsave(paste0(f3, ".pdf"), p_diablo3, width = FIG_W_MM / 25.4, height = FIG_H_MM / 25.4)
ggsave(paste0(f3, ".svg"), p_diablo3, width = FIG_W_MM / 25.4, height = FIG_H_MM / 25.4)
```

### Data of the DIABLO strips (panel C of the driver figures)

To show the three blocks and both components in a single barplot,
variables must be on a common scale. DIABLO loadings are normalized
**within each block**, so a block with few selected variables (the
clinical block) gets larger loadings for that reason alone, and raw
loadings cannot be compared across blocks. Instead, each variable is
shown by its **correlation with the consensus DIABLO component** (the
average of the block components), which is on the same −1 to 1 scale for
every block. This is the quantity of DIABLO’s correlation circle plots.

For each block and component the `N_STRIP` variables with the largest
absolute loading are shown, with their correlation on **both**
components: full colour where the variable was selected on that
component, faded where it was not. Colour gives the route in which the
variable is highest. The strips themselves are drawn by document 03
(panel C of each driver figure: the block of that figure’s view on top,
the clinical block below); this chunk computes their data, `strip_df`.

``` r
N_STRIP           <- 10     # variables per block and component

# ── Data: correlation of each variable with the consensus DIABLO component ──────
block_variates <- lapply(fit3$variates[names(X3)], function(v) scale(v[, seq_len(LOAD_NCOMP), drop = FALSE]))
consensus <- Reduce(`+`, block_variates) / length(block_variates)

sel_strip <- diablo3_tab %>%
  group_by(block, component) %>%
  slice_max(abs(loading), n = N_STRIP, with_ties = FALSE) %>%
  ungroup()
vars_strip <- sel_strip %>% distinct(block, feature)

strip_df <- bind_rows(lapply(seq_len(nrow(vars_strip)), function(i) {
  b <- vars_strip$block[i]; f <- vars_strip$feature[i]
  data.frame(block = b, feature = f, component = seq_len(LOAD_NCOMP),
             r = as.vector(cor(X3[[b]][, f], consensus)))
})) %>%
  left_join(sel_strip %>% transmute(block, feature, component, selected = TRUE),
            by = c("block", "feature", "component")) %>%
  mutate(selected = coalesce(selected, FALSE)) %>%
  left_join(diablo3_tab %>% distinct(block, feature, top_group), by = c("block", "feature"))

ord <- strip_df %>% filter(component == 1) %>%
  arrange(match(block, names(X3)), r) %>%
  transmute(key = paste(block, feature, sep = "___"))
strip_df <- strip_df %>%
  mutate(key   = factor(paste(block, feature, sep = "___"), levels = ord$key),
         block = factor(block, levels = names(X3)))

kable(strip_df %>% count(block, component, selected),
      caption = "Variables in the DIABLO strips, per block and component")
```

| block       | component | selected |   n |
|:------------|----------:|:---------|----:|
| trajectory  |         1 | FALSE    |  10 |
| trajectory  |         1 | TRUE     |  10 |
| trajectory  |         2 | FALSE    |  10 |
| trajectory  |         2 | TRUE     |  10 |
| convergence |         1 | FALSE    |  10 |
| convergence |         1 | TRUE     |  10 |
| convergence |         2 | FALSE    |  10 |
| convergence |         2 | TRUE     |  10 |
| clinical    |         1 | FALSE    |   3 |
| clinical    |         1 | TRUE     |  10 |
| clinical    |         2 | FALSE    |   3 |
| clinical    |         2 | TRUE     |  10 |

Variables in the DIABLO strips, per block and component

## Inputs of the driver figures (document 03)

Everything the driver figures need, in one file in `data/`. Document 03
reads only this file, and document 04 reads it for the routes and factor
scores. Render this document with the `HC_K` wanted (7 for the
manuscript, 6 for the appendix), then document 03 with the same `HC_K`.

``` r
fig_inputs <- list(
  HC_K = HC_K, samples = samples, metadata = metadata,
  factors_matrix = factors_matrix, FACTOR_NAMES = FACTOR_NAMES,
  VIEW_TRAJ = VIEW_TRAJ, VIEW_CNVRGNZ = VIEW_CNVRGNZ,
  var_exp = var_exp, total_var = total_var, factor_classes = factor_classes,
  total_r2_per_factor = total_r2_per_factor, hc_final = hc_final,
  route_cols = route_cols, role_cols = role_cols, role_labels = role_labels,
  delta_w_traj = lock$delta_w_traj, delta_w_conv = lock$delta_w_conv,
  taxon_role = lock$taxon_role, umap_df = umap_df,
  weights_df = weights_df %>% select(view, factor, taxon_id, kegg_id, weight),
  strip_df = strip_df,                            # DIABLO correlations, all three blocks
  newNAMS = newNAMS, CHEMnamsKEGGCMPD = CHEMnamsKEGGCMPD)
f_inputs <- file.path(DATA_DIR, sprintf("mofa_dgrnlr_%s_figure_inputs_k%d.rds", RUN_TAG_current, HC_K))
saveRDS(fig_inputs, f_inputs)
cat("Figure inputs saved to", f_inputs, "\n")
```

    Figure inputs saved to /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/mofa_dgrnlr_22Oct2026_figure_inputs_k7.rds 

## Equifinality and discriminant features: a systematic view

The equifinality tables describe single trajectories; the discriminant
analysis describes routes. This section combines them, at two levels.

**Bacterium level.** Within each route, a bacterium (in one view) is
said to *drive* a trajectory when it ranks among that trajectory’s top
`EQ_RANK_STRONG` contributors on a factor, in the direction of the
trajectory’s score. Comparing the trajectories of a route:

- a **route-core** bacterium drives most trajectories of the route (at
  least `CORE_SHARE` of them);
- a **trajectory-specific** bacterium drives at least one trajectory but
  fewer than half of them, and is not selected by the discriminant
  analysis of routes: trajectories of the same route reach their
  position with or without it. These are the bacteria behind
  within-route equifinality;
- the others are **intermediate**.

**Metabolite level.** Each feature is a metabolite supplied by a
bacterium. For each factor, route and metabolite, the bacteria supplying
that metabolite among the top contributing features of the route’s
trajectories are listed. A metabolite is **supplied by alternative
bacteria** when it drives several trajectories of the route but no
single bacterium supplies it in all of them: the same metabolic
contribution is reached through different bacteria. Across routes, the
same comparison shows metabolites reached through different bacteria in
different routes. Only features with a non-zero value in the trajectory
are counted as supplied (contributions of absent bacteria come only from
the cohort mean).

Routes with a single trajectory are skipped. All results are descriptive
and model-based (metabolic potential estimated by the deconvolution, 32
trajectories).

``` r
EQ_RANK_STRONG <- 10      # a bacterium drives a trajectory if it ranks in its top 10
EQ_TOP_FEAT    <- 30      # top contributing features per trajectory (metabolite level)
EQ_MIN_ROUTE_N <- 2       # routes with fewer trajectories are skipped
CORE_SHARE     <- 2/3     # drives at least this share of a route's trajectories -> route core

route_of   <- setNames(as.character(metadata$route), metadata$sample)
route_n    <- table(route_of[samples])
routes_ok  <- names(route_n)[route_n >= EQ_MIN_ROUTE_N]
species_of <- function(taxon) short_name(name_or_id(taxon, newNAMS))

# Bacteria selected by the discriminant analysis of routes (any view, component)
diablo_route <- loadings_tab %>%
  filter(grouping == "route") %>%
  transmute(species = sub(" \\| .*$", "", feature), top_group) %>%
  distinct()

# ── Bacterium level ──────────────────────────────────────────────────────────
bact_ranks <- bind_rows(lapply(FACTOR_NAMES, function(fc) {
  z <- factors_matrix[, fc]
  contrib_by_bacterium(fc) %>%
    mutate(aligned = contrib * sign(z[sample])) %>%
    group_by(sample) %>%
    mutate(rank = rank(-aligned, ties.method = "first")) %>%
    ungroup() %>%
    mutate(factor = fc, route = route_of[sample])
})) %>% filter(route %in% routes_ok)

bact_patterns <- bact_ranks %>%
  group_by(factor, route, view, taxon) %>%
  summarise(n_traj    = n(),
            n_drives  = sum(rank <= EQ_RANK_STRONG),
            n_opposes = sum(aligned < 0),
            best_rank = min(rank),
            .groups = "drop") %>%
  filter(n_drives > 0) %>%
  mutate(share_drives    = n_drives / n_traj,
         species         = species_of(taxon),
         diablo_selected = species %in% diablo_route$species,
         pattern = case_when(
           share_drives >= CORE_SHARE                       ~ "route core",
           share_drives < 0.5 & !diablo_selected            ~ "trajectory-specific",
           TRUE                                             ~ "intermediate")) %>%
  arrange(factor, route, pattern, desc(n_drives))

kable(bact_patterns %>% count(factor, pattern) %>%
        tidyr::pivot_wider(names_from = pattern, values_from = n, values_fill = 0),
      caption = "Driving bacteria per factor, by pattern (summed over routes)")
```

| factor  | intermediate | route core | trajectory-specific |
|:--------|-------------:|-----------:|--------------------:|
| Factor1 |           16 |         33 |                  50 |
| Factor2 |           18 |         30 |                  69 |
| Factor3 |           20 |         25 |                  88 |
| Factor4 |           26 |         17 |                  97 |
| Factor5 |           19 |         25 |                  92 |

Driving bacteria per factor, by pattern (summed over routes)

``` r
write.csv(bact_patterns, paste0(OUT_PREFIX, "_equifinality_bacterium_patterns.csv"), row.names = FALSE)

# ── Metabolite level ─────────────────────────────────────────────────────────
# Feature-level contributions C_ij = (Y_ij - mean_j) * W_j, with the raw value Y_ij
contrib_by_feature <- function(fc) {
  bind_rows(lapply(views_names(mofa_model), function(v) {
    Y  <- views_scaled[[v]][, samples, drop = FALSE]
    w  <- W_all[[v]][, fc]
    names(w) <- sub(SUFFIX_RX, "", names(w))
    C  <- (Y - rowMeans(Y)) * w[rownames(Y)]
    data.frame(view = v,
               feature = rep(rownames(C), ncol(C)),
               sample  = rep(colnames(C), each = nrow(C)),
               value   = as.vector(Y),
               contrib = as.vector(C))
  }))
}

metab_supply <- bind_rows(lapply(FACTOR_NAMES, function(fc) {
  z <- factors_matrix[, fc]
  contrib_by_feature(fc) %>%
    filter(value != 0) %>%                                   # supplied, not just absent
    mutate(aligned = contrib * sign(z[sample])) %>%
    group_by(sample) %>%
    slice_max(aligned, n = EQ_TOP_FEAT, with_ties = FALSE) %>%
    ungroup() %>%
    mutate(factor  = fc, route = route_of[sample],
           kegg_id = sub("^dGRNLR_([^_]+)_.*$", "\\1", feature),
           taxon   = sub("^dGRNLR_[^_]+_(.+)$", "\\1", feature))
})) %>% filter(route %in% routes_ok)

# Within routes: metabolites reaching several trajectories through different bacteria
metab_within <- metab_supply %>%
  group_by(factor, route, view, kegg_id) %>%
  summarise(n_traj      = n_distinct(sample),
            n_bacteria  = n_distinct(taxon),
            max_cover   = max(table(taxon)),                  # trajectories covered by the commonest supplier
            suppliers   = paste(sprintf("%s (%d)", species_of(names(sort(table(taxon), decreasing = TRUE))),
                                        sort(table(taxon), decreasing = TRUE)), collapse = "; "),
            .groups = "drop") %>%
  mutate(metabolite      = name_or_id(kegg_id, CHEMnamsKEGGCMPD),
         route_size      = as.integer(route_n[route]),
         alternative_sup = n_traj >= 2 & n_bacteria >= 2 & max_cover < n_traj) %>%
  arrange(factor, route, desc(alternative_sup), desc(n_traj))

# Across routes: metabolites driving trajectories in several routes, through different bacteria
metab_across <- metab_supply %>%
  group_by(factor, view, kegg_id, route) %>%
  summarise(sup = paste(sort(unique(species_of(taxon))), collapse = ", "), .groups = "drop") %>%
  group_by(factor, view, kegg_id) %>%
  summarise(n_routes          = n(),
            distinct_supplies = n_distinct(sup),
            suppliers_by_route = paste(sprintf("%s: %s", route, sup), collapse = " | "),
            .groups = "drop") %>%
  filter(n_routes >= 2) %>%
  mutate(metabolite = name_or_id(kegg_id, CHEMnamsKEGGCMPD),
         different_suppliers = distinct_supplies > 1) %>%
  arrange(factor, desc(different_suppliers), desc(n_routes))

kable(metab_within %>% group_by(factor) %>%
        summarise(metabolites = n(), with_alternative_suppliers = sum(alternative_sup)),
      caption = "Metabolites driving trajectories within routes, and how many have alternative bacterial suppliers")
```

| factor  | metabolites | with_alternative_suppliers |
|:--------|------------:|---------------------------:|
| Factor1 |         229 |                         53 |
| Factor2 |         244 |                         67 |
| Factor3 |         344 |                         56 |
| Factor4 |         350 |                         79 |
| Factor5 |         355 |                         63 |

Metabolites driving trajectories within routes, and how many have
alternative bacterial suppliers

``` r
kable(metab_within %>% filter(alternative_sup) %>%
        select(factor, route, view, metabolite, n_traj, route_size, suppliers) %>%
        group_by(factor) %>% slice_head(n = 5) %>% ungroup(),
      row.names = FALSE,
      caption = "Examples: metabolites supplied by alternative bacteria within a route (first 5 per factor)")
```

| factor | route | view | metabolite | n_traj | route_size | suppliers |
|:---|:---|:---|:---|---:|---:|:---|
| Factor1 | Route_1 | hat_minus_ref | Ammonia | 6 | 6 | \[Clostridium\] nexile DSM 1787 (4); P. merdae ATCC 43184 (3); V. parvula (2); B. caccae ATCC 43185 (2); A. onderdonkii WAL 8169 (1); E. coli K-12 MG1655 (1); L. eligens ATCC 27750 (1); B. cellulosilyticus DSM 14838 (1); B. wadsworthia 3 1 6 (1) |
| Factor1 | Route_1 | hat_minus_ref | D-Glucose | 6 | 6 | \[Clostridium\] nexile DSM 1787 (4); A. onderdonkii WAL 8169 (1); B. ovatus ATCC 8483 (1); P. merdae ATCC 43184 (1); E. coli K-12 MG1655 (1); B. cellulosilyticus DSM 14838 (1) |
| Factor1 | Route_1 | hat_minus_ref | alpha-D-Ribose 1-phosphate | 6 | 6 | \[Clostridium\] nexile DSM 1787 (4); B. ovatus ATCC 8483 (1); P. merdae ATCC 43184 (1); L. eligens ATCC 27750 (1); B. cellulosilyticus DSM 14838 (1) |
| Factor1 | Route_1 | hat_minus_ref | S-Adenosyl-L-methionine | 5 | 6 | P. merdae ATCC 43184 (3); V. parvula (2); B. ovatus ATCC 8483 (1); E. coli K-12 MG1655 (1); L. eligens ATCC 27750 (1); B. cellulosilyticus DSM 14838 (1); B. wadsworthia 3 1 6 (1) |
| Factor1 | Route_1 | hat_minus_ref | S-Adenosyl-L-homocysteine | 5 | 6 | P. merdae ATCC 43184 (3); V. parvula (2); B. caccae ATCC 43185 (2); A. onderdonkii WAL 8169 (1); B. ovatus ATCC 8483 (1); B. uniformis ATCC 8492 (1); E. coli K-12 MG1655 (1); L. eligens ATCC 27750 (1); B. cellulosilyticus DSM 14838 (1); B. wadsworthia 3 1 6 (1) |
| Factor2 | Route_1 | hat_minus_start | Fatty acid | 6 | 6 | B. uniformis ATCC 8492 (2); B. eggerthii DSM 20697 (2); R. bromii L2-63 (2) |
| Factor2 | Route_1 | hat_minus_start | Ammonia | 4 | 6 | B. uniformis ATCC 8492 (2); \[Ruminococcus\] lactaris ATCC 29176 (2); R. bromii L2-63 (2); B. intestinihominis YIT 11860 (2); A. putredinis DSM 17216 (1) |
| Factor2 | Route_1 | hat_minus_start | S-Adenosyl-L-methionine | 4 | 6 | B. uniformis ATCC 8492 (2); \[Ruminococcus\] lactaris ATCC 29176 (2); R. bromii L2-63 (2) |
| Factor2 | Route_1 | hat_minus_start | S-Adenosyl-L-homocysteine | 4 | 6 | B. uniformis ATCC 8492 (2); \[Ruminococcus\] lactaris ATCC 29176 (2); R. bromii L2-63 (2); B. intestinihominis YIT 11860 (2); R. intestinalis L1-82 (1); L. bacterium 1 1 57FAA (1) |
| Factor2 | Route_1 | hat_minus_start | Acetyl-CoA | 4 | 6 | B. uniformis ATCC 8492 (2); B. eggerthii DSM 20697 (2) |
| Factor3 | Route_1 | hat_minus_ref | S-Adenosyl-L-homocysteine | 5 | 6 | D. desulfuricans DSM 642 (1); A. muciniphila ATCC BAA-835 (1); G. pamelaeae (1); A. hadrus ATCC 29173 (1); R. mucilaginosa DY-18 (1); A. indistinctus YIT 12060 (1); C. sp. ART55/1 (1) |
| Factor3 | Route_1 | hat_minus_start | Anthranilate | 5 | 6 | A. rectalis M104/1 (3); B. eggerthii DSM 20697 (2) |
| Factor3 | Route_1 | hat_minus_start | Acyl-carrier protein | 5 | 6 | A. rectalis M104/1 (3); B. eggerthii DSM 20697 (2) |
| Factor3 | Route_1 | hat_minus_start | (S)-Methylmalonyl-CoA | 5 | 6 | A. rectalis M104/1 (3); B. eggerthii DSM 20697 (2) |
| Factor3 | Route_1 | hat_minus_ref | S-Adenosyl-L-methionine | 4 | 6 | A. muciniphila ATCC BAA-835 (1); G. pamelaeae (1); A. hadrus ATCC 29173 (1); A. indistinctus YIT 12060 (1); C. sp. ART55/1 (1) |
| Factor4 | Route_1 | hat_minus_ref | Ammonia | 4 | 6 | A. shahii WAL 8301 (2); D. desulfuricans DSM 642 (1); A. muciniphila ATCC BAA-835 (1); \[Clostridium\] nexile DSM 1787 (1); A. rectalis M104/1 (1); C. sp. ART55/1 (1) |
| Factor4 | Route_1 | hat_minus_ref | S-Adenosyl-L-methionine | 4 | 6 | A. muciniphila ATCC BAA-835 (1); C. eutactus ATCC 27759 (1); A. rectalis M104/1 (1); A. shahii WAL 8301 (1); C. sp. ART55/1 (1) |
| Factor4 | Route_1 | hat_minus_ref | S-Adenosyl-L-homocysteine | 4 | 6 | D. desulfuricans DSM 642 (1); A. muciniphila ATCC BAA-835 (1); C. eutactus ATCC 27759 (1); A. shahii WAL 8301 (1); C. sp. ART55/1 (1) |
| Factor4 | Route_1 | hat_minus_ref | L-Glutamate | 4 | 6 | C. eutactus ATCC 27759 (1); B. fragilis 3 1 12 (1); A. rectalis M104/1 (1); C. sp. ART55/1 (1) |
| Factor4 | Route_1 | hat_minus_ref | D-Glucose | 4 | 6 | A. muciniphila ATCC BAA-835 (1); C. eutactus ATCC 27759 (1); \[Clostridium\] nexile DSM 1787 (1); A. rectalis M104/1 (1); A. shahii WAL 8301 (1); C. sp. ART55/1 (1) |
| Factor5 | Route_1 | hat_minus_start | Acyl-carrier protein | 6 | 6 | A. rectalis M104/1 (5); P. vulgatus ATCC 8482 (1) |
| Factor5 | Route_1 | hat_minus_ref | 5’-Deoxyadenosine | 4 | 6 | P. merdae ATCC 43184 (3); \[Clostridium\] clostridioforme CM201 (1) |
| Factor5 | Route_1 | hat_minus_start | UDP-glucose | 4 | 6 | P. merdae ATCC 43184 (3); B. ovatus ATCC 8483 (1); P. vulgatus ATCC 8482 (1) |
| Factor5 | Route_1 | hat_minus_start | UDP-N-acetyl-alpha-D-glucosamine | 3 | 6 | A. rectalis M104/1 (2); P. merdae ATCC 43184 (1) |
| Factor5 | Route_1 | hat_minus_start | Oxidized \[2Fe-2S\] ferredoxin | 3 | 6 | P. merdae ATCC 43184 (2); P. vulgatus ATCC 8482 (1) |

Examples: metabolites supplied by alternative bacteria within a route
(first 5 per factor)

``` r
# if error then head(metab_across %>% filter(different_suppliers))

write.csv(metab_within, paste0(OUT_PREFIX, "_equifinality_metabolite_within_routes.csv"), row.names = FALSE)
write.csv(metab_across, paste0(OUT_PREFIX, "_equifinality_metabolite_across_routes.csv"), row.names = FALSE)
```

# Reading the summary table for equifinality

- **decomposition_cor.** says how faithfully the bacterium contributions
  reconstruct the factor scores; above about 0.8 the tables are reliable
  for that factor.
- \*\*overlap_top_bact_high / \_low.\*\* is the share of top bacteria
  shared by trajectories at the same end of a factor. Low values mean
  the same end point is reached through different bacteria
- **route core / trajectory-specific.** counts the bacteria that drive
  most trajectories of a route versus only some of them, the second
  being the within-route equifinality.
- **metabolites_alt_suppliers.** counts metabolites that drive several
  trajectories of a route but are supplied by different bacteria in
  different trajectories.

Trajectories that land in the same place on a factor share only part of
their main bacteria: the overlap columns quantify it. Within each route,
some bacteria drive every trajectory (route core) and others only a few
(trajectory-specific). B. thetaiotaomicron in route \[check number\] is
an example of the second kind, and it isn’t selected by the discriminant
analysis. At the metabolite level, the same metabolic contribution is
supplied by different bacteria in different trajectories (the example
printed above). For a clinical microbiologist, that means monitoring the
function with a panel of alternative bacteria, rather than a single
taxon.

``` r
# ── Equifinality at a glance ─────────────────────────────────────────────────
summary_eq <- data.frame(
  factor                 = FACTOR_NAMES,
  decomposition_cor      = sapply(eq[FACTOR_NAMES], `[[`, "check"),
  overlap_top_bact_high  = sapply(eq[FACTOR_NAMES], function(e) e$jaccard[["high"]]),
  overlap_top_bact_low   = sapply(eq[FACTOR_NAMES], function(e) e$jaccard[["low"]])
) %>%
  left_join(bact_patterns %>% count(factor, pattern) %>%
              tidyr::pivot_wider(names_from = pattern, values_from = n, values_fill = 0),
            by = "factor") %>%
  left_join(metab_within %>% group_by(factor) %>%
              summarise(metabolites_alt_suppliers = sum(alternative_sup)), by = "factor")
knitr::kable(summary_eq, digits = 2, row.names = FALSE,
             caption = "Equifinality per factor")
```

| factor | decomposition_cor | overlap_top_bact_high | overlap_top_bact_low | intermediate | route core | trajectory-specific | metabolites_alt_suppliers |
|:---|---:|---:|---:|---:|---:|---:|---:|
| Factor1 | 0.99 | 0.39 | 0.44 | 16 | 33 | 50 | 53 |
| Factor2 | 0.97 | 0.37 | 0.49 | 18 | 30 | 69 | 67 |
| Factor3 | 0.97 | 0.33 | 0.38 | 20 | 25 | 88 | 56 |
| Factor4 | 0.95 | 0.18 | 0.33 | 26 | 17 | 97 | 79 |
| Factor5 | 0.97 | 0.27 | 0.28 | 19 | 25 | 92 | 63 |

Equifinality per factor

``` r
# ── One concrete example: the most widespread metabolite with alternative suppliers ──
ex <- metab_within %>% filter(alternative_sup) %>% arrange(desc(n_traj)) %>% slice(1)
cat(sprintf(paste0("Example — %s, %s, %s view:\n",
                   "  %s drives %d of the %d trajectories of this route,\n",
                   "  supplied by different bacteria: %s\n"),
            ex$factor, ex$route, ex$view, ex$metabolite, ex$n_traj, ex$route_size, ex$suppliers))
```

    Example — Factor1, Route_3, hat_minus_ref view:
      Ammonia drives 10 of the 10 trajectories of this route,
      supplied by different bacteria: B. bacterium 1 1 47 (4); D. formicigenerans ATCC 27755 (3); B. ovatus ATCC 8483 (3); V. parvula (2); S. salivarius JIM8777 (2); B. catenulatum DSM 16992 (2); A. onderdonkii WAL 8169 (1); B. thetaiotaomicron VPI-5482 (1); S. thermophilus LMG 18311 (1); B. uniformis ATCC 8492 (1); B. caccae ATCC 43185 (1); P. vulgatus ATCC 8482 (1); [Clostridium] nexile DSM 1787 (1); E. coli K-12 MG1655 (1); L. eligens ATCC 27750 (1); B. cellulosilyticus DSM 14838 (1)

``` r
# ── LaTeX table ──────────────────────────────────────────────────────────────
tab_tex <- summary_eq
names(tab_tex) <- c("Factor", "Decomp.\\ $r$", "Overlap (high)", "Overlap (low)",
                    setdiff(names(summary_eq), c("factor", "decomposition_cor",
                                                 "overlap_top_bact_high", "overlap_top_bact_low")))
cat(knitr::kable(tab_tex, format = "latex", booktabs = TRUE, digits = 2,
                 row.names = FALSE, escape = FALSE,
                 caption = "Equifinality per factor: reconstruction of the factor scores by the bacterial contributions, overlap of the top contributing bacteria between trajectories at the same end of the factor, route-core and trajectory-specific bacteria, and metabolites supplied by alternative bacteria within a route.",
                 label = "equifinality-summary"))
```

    \begin{table}

    \caption{\label{tab:equifinality-summary}Equifinality per factor: reconstruction of the factor scores by the bacterial contributions, overlap of the top contributing bacteria between trajectories at the same end of the factor, route-core and trajectory-specific bacteria, and metabolites supplied by alternative bacteria within a route.}
    \centering
    \begin{tabular}[t]{lrrrrrrr}
    \toprule
    Factor & Decomp.\ $r$ & Overlap (high) & Overlap (low) & intermediate & route core & trajectory-specific & metabolites_alt_suppliers\\
    \midrule
    Factor1 & 0.99 & 0.39 & 0.44 & 16 & 33 & 50 & 53\\
    Factor2 & 0.97 & 0.37 & 0.49 & 18 & 30 & 69 & 67\\
    Factor3 & 0.97 & 0.33 & 0.38 & 20 & 25 & 88 & 56\\
    Factor4 & 0.95 & 0.18 & 0.33 & 26 & 17 & 97 & 79\\
    Factor5 & 0.97 & 0.27 & 0.28 & 19 & 25 & 92 & 63\\
    \bottomrule
    \end{tabular}
    \end{table}

``` r
# ── LaTeX example sentence ───────────────────────────────────────────────────
tex_escape <- function(x) gsub("([_&%#$])", "\\\\\\1", x)
ex <- metab_within %>% filter(alternative_sup) %>% arrange(desc(n_traj)) %>% slice(1)
cat(sprintf(paste0("For instance, on %s in %s (%s view), %s drives %d of the %d trajectories ",
                   "of the route, but is supplied by different bacteria: %s.\n"),
            ex$factor, tex_escape(ex$route), ifelse(grepl("start", ex$view), "trajectory", "convergence"),
            tex_escape(ex$metabolite), ex$n_traj, ex$route_size, tex_escape(ex$suppliers)))
```

    For instance, on Factor1 in Route\_3 (convergence view), Ammonia drives 10 of the 10 trajectories of the route, but is supplied by different bacteria: B. bacterium 1 1 47 (4); D. formicigenerans ATCC 27755 (3); B. ovatus ATCC 8483 (3); V. parvula (2); S. salivarius JIM8777 (2); B. catenulatum DSM 16992 (2); A. onderdonkii WAL 8169 (1); B. thetaiotaomicron VPI-5482 (1); S. thermophilus LMG 18311 (1); B. uniformis ATCC 8492 (1); B. caccae ATCC 43185 (1); P. vulgatus ATCC 8482 (1); [Clostridium] nexile DSM 1787 (1); E. coli K-12 MG1655 (1); L. eligens ATCC 27750 (1); B. cellulosilyticus DSM 14838 (1).

## Equifinality by example: tables for the manuscript

The summary table above counts equifinality but does not show it. The
tables below show it directly: for a factor, they pick **three
trajectories at the same end of the factor** whose main contributing
bacteria differ the most, and list for each one its strongest drivers.
The reader sees three trajectories in the same position, reached through
different bacteria.

How the example is chosen, per factor:

1.  candidates: the `EX_POOL` trajectories furthest along the chosen end
    of the factor (all with scores of the same sign);
2.  for each candidate, its `EX_TOP_K` strongest contributing bacteria
    (bacterium and view, contribution in the direction of its score);
3.  the `EX_N_TRAJ` candidates whose sets of top bacteria overlap least
    (lowest mean pairwise Jaccard index).

For each selected trajectory the table gives its route and score, and
for its `EX_SHOW` strongest bacteria: the view, the bacterium’s role in
that trajectory, the metabolite through which it contributes most, and
its share of the trajectory’s positive contributions. Bacteria in
**bold** are not among the top `EX_TOP_K` contributors of the other
trajectories shown: they are specific to that trajectory.

``` r
EX_N_TRAJ  <- 3            # trajectories per example
EX_POOL    <- 12           # candidates: the trajectories furthest along that end
EX_DISTINCT_ATTR <- TRUE   # the trajectories land on different attractors
EX_MIN_RATIO     <- 0.6    # lowest score at least 60 % of the highest
EX_SAME_ROUTE    <- FALSE  # TRUE: all trajectories from the same route (within-route equifinality)
EX_TOP_K   <- 5            # top bacteria compared between trajectories
EX_SHOW    <- 3            # bacteria shown per trajectory
EX_END     <- "high"       # end of the factor: "high" or "low"
EX_FACTORS <- FACTOR_NAMES

tex_escape <- function(x) gsub("([_&%#$])", "\\\\\\1", x)
jaccard    <- function(a, b) length(intersect(a, b)) / length(union(a, b))

# Bacterium contributions, aligned with each trajectory's score, ranked, as shares.
# Only bacteria with a non-zero value in that trajectory and view are kept: for a
# bacterium whose value is 0 (e.g. absent, or dropped in the convergence view), the
# contribution comes only from the cohort mean (centring), i.e. from what other
# trajectories have, and cannot be read as that bacterium acting in this trajectory.
present_in <- function(fc) {
  contrib_by_feature(fc) %>%
    mutate(taxon = sub("^dGRNLR_[^_]+_(.+)$", "\\1", feature)) %>%
    group_by(sample, view, taxon) %>%
    summarise(nonzero = any(value != 0), .groups = "drop")
}

rank_drivers <- function(fc) {
  z <- factors_matrix[, fc]
  contrib_by_bacterium(fc) %>%
    left_join(present_in(fc), by = c("sample", "view", "taxon")) %>%
    filter(nonzero %in% TRUE) %>%
    mutate(aligned = contrib * sign(z[sample])) %>%
    group_by(sample) %>%
    mutate(rank  = rank(-aligned, ties.method = "first"),
           share = 100 * aligned / sum(pmax(aligned, 0))) %>%
    ungroup() %>%
    mutate(id = paste(taxon, view))
}

# Metabolite through which each bacterium contributes most, per trajectory and view
main_metabolite <- function(fc, sel) {
  z <- factors_matrix[, fc]
  contrib_by_feature(fc) %>%
    filter(sample %in% sel, value != 0) %>%                  # metabolites actually changing
    mutate(aligned = contrib * sign(z[sample]),
           taxon   = sub("^dGRNLR_[^_]+_(.+)$", "\\1", feature),
           kegg_id = sub("^dGRNLR_([^_]+)_.*$", "\\1", feature)) %>%
    group_by(sample, view, taxon) %>%
    slice_max(aligned, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    transmute(sample, view, taxon, metabolite = name_or_id(kegg_id, CHEMnamsKEGGCMPD))
}

# The EX_N_TRAJ trajectories at one end whose top bacteria overlap least, among
# triples with different attractors and comparable scores (and, if EX_SAME_ROUTE,
# from a single route). Returns NULL when no triple meets the constraints.
pick_example <- function(fc, rd, end) {
  z  <- factors_matrix[, fc]
  zs <- if (end == "high") z[z > 0] else -z[z < 0]
  if (EX_SAME_ROUTE) {
    members <- split(names(zs), route_of[names(zs)])
    combos  <- unlist(lapply(members, function(m)
      if (length(m) >= EX_N_TRAJ) combn(m, EX_N_TRAJ, simplify = FALSE)), recursive = FALSE)
  } else {
    pool   <- names(sort(zs, decreasing = TRUE))[seq_len(min(EX_POOL, length(zs)))]
    combos <- if (length(pool) >= EX_N_TRAJ) combn(pool, EX_N_TRAJ, simplify = FALSE) else list()
  }
  ok <- vapply(combos, function(cc) {
    attractors <- sub("^hea\\d+_", "", cc)
    (!EX_DISTINCT_ATTR || !anyDuplicated(attractors)) && min(zs[cc]) / max(zs[cc]) >= EX_MIN_RATIO
  }, logical(1))
  combos <- combos[ok]
  if (!length(combos)) return(NULL)

  ids  <- unique(unlist(combos))
  sets <- lapply(setNames(ids, ids), function(p) rd$id[rd$sample == p & rd$rank <= EX_TOP_K])
  overlap <- sapply(combos, function(cc) mean(combn(cc, 2, function(p) jaccard(sets[[p[1]]], sets[[p[2]]]))))
  list(samples = combos[[which.min(overlap)]], overlap = min(overlap))
}

example_table <- function(fc, end = EX_END) {
  rd  <- rank_drivers(fc)
  pk  <- pick_example(fc, rd, end)
  if (is.null(pk)) return(NULL)
  sel <- pk$samples
  top_k <- rd %>% filter(sample %in% sel, rank <= EX_TOP_K)

  tab <- rd %>%
    filter(sample %in% sel, rank <= EX_SHOW) %>%
    left_join(main_metabolite(fc, sel), by = c("sample", "view", "taxon")) %>%
    mutate(specific  = mapply(function(s, i) !i %in% top_k$id[top_k$sample != s], sample, id),
           score     = factors_matrix[cbind(sample, fc)],
           route     = sub("^Route_", "", route_of[sample]),
           species   = species_of(taxon),
           role      = unname(role_labels[lock$taxon_role[cbind(sample, taxon)]]),
           view      = ifelse(view == VIEW_TRAJ, "traj.", "conv.")) %>%
    arrange(match(sample, sel), rank)
  list(table = tab, samples = sel, overlap = pk$overlap)
}

example_latex <- function(ex, fc, end = EX_END) {
  tab <- ex$table
  rows <- character(0)
  for (smp in ex$samples) {
    t <- tab[tab$sample == smp, ]
    for (i in seq_len(nrow(t))) {
      lead <- if (i == 1) sprintf("%s & %s & %.2f", tex_escape(smp), t$route[i], t$score[i]) else " & & "
      sp   <- sprintf("\\textit{%s}", tex_escape(t$species[i]))
      if (t$specific[i]) sp <- sprintf("\\textbf{%s}", sp)
      rows <- c(rows, sprintf("%s & %d & %s & %s & %s & %s & %.0f \\\\",
                              lead, t$rank[i], sp, tex_escape(t$metabolite[i]),
                              t$view[i], tex_escape(t$role[i]), t$share[i]))
    }
    if (smp != tail(ex$samples, 1)) rows <- c(rows, "\\midrule")
  }
  scores <- paste(sprintf("%.2f", tapply(tab$score, tab$sample, unique)[ex$samples]), collapse = ", ")
  fc_lab <- sub("^Factor", "Factor~", fc)                    # "Factor~4" in the text
  att_txt <- paste0(
    if (EX_SAME_ROUTE) sprintf(", all in route %s", tab$route[1]) else "",
    if (anyDuplicated(sub("^hea\\d+_", "", ex$samples))) "" else ", landing on different attractors",
    if (EX_SAME_ROUTE || !anyDuplicated(sub("^hea\\d+_", "", ex$samples))) "," else "")
  caption <- sprintf(paste0(
    "\\textbf{Equifinality on %s.} Three trajectories at the %s end of %s (scores %s)%s ",
    "reach this position through different bacteria. For each trajectory: its route, its score, ",
    "and its %d strongest contributing bacteria, with the view, the bacterium's role in that ",
    "trajectory, the metabolite through which it contributes most, and its share of the ",
    "trajectory's positive contributions. Bold: bacteria not among the top %d contributors of ",
    "the other trajectories shown (mean overlap of their top bacteria: %.2f). In the convergence ",
    "view, contributions reflect differences between the estimated and the attractor community, ",
    "including attractor bacteria that the estimate does not use (\\emph{patient only, missed})."),
    fc_lab, end, fc_lab, scores, att_txt, EX_SHOW, EX_TOP_K, ex$overlap)
  c("\\begin{table*}[ht]", "\\centering", "\\footnotesize",
    sprintf("\\caption{%s}", caption),
    sprintf("\\label{tab:equifinality-example-%s}", tolower(fc)),
    "\\begin{tabular}{llrrlllll}", "\\toprule",
    "Trajectory & Route & Score & Rank & Bacterium & Main metabolite & View & Role & Share (\\%) \\\\",
    "\\midrule", rows, "\\bottomrule", "\\end{tabular}", "\\end{table*}")
}

for (fc in EX_FACTORS) {
  ex  <- example_table(fc)
  if (is.null(ex)) {
    message(fc, ": no example meets the constraints (try EX_MIN_RATIO lower or EX_SAME_ROUTE = FALSE)")
    next
  }
  tex <- example_latex(ex, fc)
  writeLines(tex, paste0(OUT_PREFIX, "_table_equifinality_example_", fc, ".tex"))
  cat("\n%% ──", fc, "────────────────────────────────────────────\n")
  cat(tex, sep = "\n")
}
```

    %% ── Factor2 ────────────────────────────────────────────
    \begin{table*}[ht]
    \centering
    \footnotesize
    \caption{\textbf{Equifinality on Factor~2.} Three trajectories at the high end of Factor~2 (scores 0.74, 0.62, 0.46), landing on different attractors, reach this position through different bacteria. For each trajectory: its route, its score, and its 3 strongest contributing bacteria, with the view, the bacterium's role in that trajectory, the metabolite through which it contributes most, and its share of the trajectory's positive contributions. Bold: bacteria not among the top 5 contributors of the other trajectories shown (mean overlap of their top bacteria: 0.04). In the convergence view, contributions reflect differences between the estimated and the attractor community, including attractor bacteria that the estimate does not use (\emph{patient only, missed}).}
    \label{tab:equifinality-example-factor2}
    \begin{tabular}{llrrlllll}
    \toprule
    Trajectory & Route & Score & Rank & Bacterium & Main metabolite & View & Role & Share (\%) \\
    \midrule
    hea26\_pat8 & 5 & 0.74 & 1 & \textbf{\textit{P. dorei DSM 17855}} & CMP & conv. & Patient only, missed & 23 \\
     & &  & 2 & \textbf{\textit{A. rectalis M104/1}} & Anthranilate & traj. & Shared, kept & 23 \\
     & &  & 3 & \textbf{\textit{B. uniformis ATCC 8492}} & S-Adenosyl-L-homocysteine & traj. & Shared, kept & 18 \\
    \midrule
    hea27\_pat6 & 6 & 0.62 & 1 & \textbf{\textit{M. gnavus ATCC 29149}} & Acetyl-CoA & traj. & Shared, kept & 22 \\
     & &  & 2 & \textbf{\textit{P. merdae ATCC 43184}} & Acetyl-CoA & traj. & Start only, kept & 14 \\
     & &  & 3 & \textit{B. ovatus ATCC 8483} & Fumarate & conv. & Start only, kept & 10 \\
    \midrule
    hea13\_pat1 & 4 & 0.46 & 1 & \textbf{\textit{B. eggerthii DSM 20697}} & Acetyl-CoA & traj. & Shared, kept & 48 \\
     & &  & 2 & \textbf{\textit{B. xylanisolvens SD CC 1b}} & Ammonia & conv. & Patient only, missed & 17 \\
     & &  & 3 & \textbf{\textit{P. vulgatus ATCC 8482}} & S-Adenosyl-L-homocysteine & traj. & Shared, kept & 4 \\
    \bottomrule
    \end{tabular}
    \end{table*}

    %% ── Factor3 ────────────────────────────────────────────
    \begin{table*}[ht]
    \centering
    \footnotesize
    \caption{\textbf{Equifinality on Factor~3.} Three trajectories at the high end of Factor~3 (scores 0.48, 0.35, 0.29), landing on different attractors, reach this position through different bacteria. For each trajectory: its route, its score, and its 3 strongest contributing bacteria, with the view, the bacterium's role in that trajectory, the metabolite through which it contributes most, and its share of the trajectory's positive contributions. Bold: bacteria not among the top 5 contributors of the other trajectories shown (mean overlap of their top bacteria: 0.04). In the convergence view, contributions reflect differences between the estimated and the attractor community, including attractor bacteria that the estimate does not use (\emph{patient only, missed}).}
    \label{tab:equifinality-example-factor3}
    \begin{tabular}{llrrlllll}
    \toprule
    Trajectory & Route & Score & Rank & Bacterium & Main metabolite & View & Role & Share (\%) \\
    \midrule
    hea16\_pat10 & 3 & 0.48 & 1 & \textbf{\textit{A. rectalis M104/1}} & Anthranilate & traj. & Shared, kept & 30 \\
     & &  & 2 & \textbf{\textit{H. biformis DSM 3989}} & Ammonia & conv. & Patient only, missed & 11 \\
     & &  & 3 & \textbf{\textit{R. bromii L2-63}} & S-Adenosyl-L-homocysteine & conv. & Shared, kept & 9 \\
    \midrule
    hea24\_pat6 & 6 & 0.35 & 1 & \textbf{\textit{P. vulgatus ATCC 8482}} & Glutathione & conv. & Shared, kept & 24 \\
     & &  & 2 & \textbf{\textit{M. gnavus ATCC 29149}} & Acetyl-CoA & traj. & Shared, kept & 11 \\
     & &  & 3 & \textit{P. dorei DSM 17855} & CMP & conv. & Start only, kept & 10 \\
    \midrule
    hea13\_pat1 & 4 & 0.29 & 1 & \textbf{\textit{B. xylanisolvens SD CC 1b}} & Ammonia & conv. & Patient only, missed & 26 \\
     & &  & 2 & \textbf{\textit{B. eggerthii DSM 20697}} & Acetyl-CoA & traj. & Shared, kept & 24 \\
     & &  & 3 & \textbf{\textit{[Eubacterium] siraeum DSM 15702}} & Reduced ferredoxin & traj. & Shared, kept & 8 \\
    \bottomrule
    \end{tabular}
    \end{table*}

    %% ── Factor4 ────────────────────────────────────────────
    \begin{table*}[ht]
    \centering
    \footnotesize
    \caption{\textbf{Equifinality on Factor~4.} Three trajectories at the high end of Factor~4 (scores 0.96, 0.88, 0.66), landing on different attractors, reach this position through different bacteria. For each trajectory: its route, its score, and its 3 strongest contributing bacteria, with the view, the bacterium's role in that trajectory, the metabolite through which it contributes most, and its share of the trajectory's positive contributions. Bold: bacteria not among the top 5 contributors of the other trajectories shown (mean overlap of their top bacteria: 0.04). In the convergence view, contributions reflect differences between the estimated and the attractor community, including attractor bacteria that the estimate does not use (\emph{patient only, missed}).}
    \label{tab:equifinality-example-factor4}
    \begin{tabular}{llrrlllll}
    \toprule
    Trajectory & Route & Score & Rank & Bacterium & Main metabolite & View & Role & Share (\%) \\
    \midrule
    hea26\_pat8 & 5 & 0.96 & 1 & \textbf{\textit{P. dorei DSM 17855}} & CMP & conv. & Patient only, missed & 54 \\
     & &  & 2 & \textit{P. vulgatus ATCC 8482} & Glutathione & conv. & Shared, kept & 26 \\
     & &  & 3 & \textbf{\textit{F. prausnitzii SL3/3}} & S-Adenosyl-L-homocysteine & traj. & Shared, kept & 3 \\
    \midrule
    hea24\_pat6 & 6 & 0.88 & 1 & \textbf{\textit{M. gnavus ATCC 29149}} & Acetyl-CoA & traj. & Shared, kept & 44 \\
     & &  & 2 & \textbf{\textit{[Clostridium] nexile DSM 1787}} & alpha-D-Ribose 1-phosphate & conv. & Patient only, missed & 12 \\
     & &  & 3 & \textbf{\textit{E. coli K-12 MG1655}} & 2-Oxoglutarate & conv. & Patient only, missed & 8 \\
    \midrule
    hea30\_pat10 & 3 & 0.66 & 1 & \textbf{\textit{A. rectalis M104/1}} & Anthranilate & traj. & Shared, kept & 61 \\
     & &  & 2 & \textbf{\textit{B. bifidum PRL2010}} & D-Galactose & conv. & Patient only, missed & 5 \\
     & &  & 3 & \textbf{\textit{P. coprocola}} & S-Adenosyl-L-homocysteine & conv. & Patient only, missed & 5 \\
    \bottomrule
    \end{tabular}
    \end{table*}

    %% ── Factor5 ────────────────────────────────────────────
    \begin{table*}[ht]
    \centering
    \footnotesize
    \caption{\textbf{Equifinality on Factor~5.} Three trajectories at the high end of Factor~5 (scores 0.22, 0.20, 0.20), landing on different attractors, reach this position through different bacteria. For each trajectory: its route, its score, and its 3 strongest contributing bacteria, with the view, the bacterium's role in that trajectory, the metabolite through which it contributes most, and its share of the trajectory's positive contributions. Bold: bacteria not among the top 5 contributors of the other trajectories shown (mean overlap of their top bacteria: 0.07). In the convergence view, contributions reflect differences between the estimated and the attractor community, including attractor bacteria that the estimate does not use (\emph{patient only, missed}).}
    \label{tab:equifinality-example-factor5}
    \begin{tabular}{llrrlllll}
    \toprule
    Trajectory & Route & Score & Rank & Bacterium & Main metabolite & View & Role & Share (\%) \\
    \midrule
    hea10\_pat13 & 3 & 0.22 & 1 & \textit{M. gnavus ATCC 29149} & Acetyl-CoA & traj. & Shared, kept & 29 \\
     & &  & 2 & \textit{A. rectalis M104/1} & Anthranilate & traj. & Shared, kept & 21 \\
     & &  & 3 & \textbf{\textit{P. merdae ATCC 43184}} & Acetyl-CoA & traj. & Shared, kept & 10 \\
    \midrule
    hea14\_pat1 & 4 & 0.20 & 1 & \textit{M. gnavus ATCC 29149} & Acetyl-CoA & traj. & Shared, kept & 41 \\
     & &  & 2 & \textbf{\textit{P. vulgatus ATCC 8482}} & 2-Deoxy-D-ribose 1-phosphate & traj. & Shared, kept & 12 \\
     & &  & 3 & \textbf{\textit{[Clostridium] nexile DSM 1787}} & alpha-D-Ribose 1-phosphate & conv. & Patient only, missed & 10 \\
    \midrule
    hea12\_pat10 & 3 & 0.20 & 1 & \textit{A. rectalis M104/1} & Anthranilate & traj. & Shared, kept & 65 \\
     & &  & 2 & \textbf{\textit{B. bifidum PRL2010}} & D-Galactose & conv. & Patient only, missed & 8 \\
     & &  & 3 & \textbf{\textit{P. coprocola}} & Ammonia & conv. & Patient only, missed & 5 \\
    \bottomrule
    \end{tabular}
    \end{table*}

# Interpretation

- **Variance explained.** The table of variance explained shows, for
  each factor, whether it describes the trajectory (start → estimate),
  the convergence residual (estimate vs reference), or both.
- **Drivers.** The feature tables list the metabolite–bacterium
  combinations with the largest weights; the bacterium tables group
  them, since the compounds of one bacterium move together. These are
  candidate combinations associated with each axis of variation across
  trajectories, not causal effects.
- **Driver figures** (document 03). In each figure, panel A shows the
  weight difference that matches the view: the move made by the
  algorithm (wHat − wStart) for the trajectory view, the gap to the
  attractor (wHat − wRef) for the convergence view, with the role of
  each driver bacterium across trajectories.
- **Routes.** Trajectories in the same route have similar factor
  profiles. Comparing routes with attractors shows whether a route
  mostly reflects where trajectories land.
- **Metadata.** A small `attractor_p` means the factor separates
  trajectories by their attractor patient; associations with the healthy
  origin’s characteristics point to possible confounding by who the
  trajectory starts from.
- **What each factor represents.** Factors with a high adjusted R² on
  the attractor describe where trajectories go; factors with a low one
  describe how individual trajectories move, whatever their destination.
- **Equifinality.** Low overlaps and trajectory-specific bacteria mean
  that the same position in the factor space is reached through
  different bacteria.

# Session information

``` r
sessionInfo()
```

    R version 4.6.2 (2026-10-29)
    Platform: x86_64-pc-linux-gnu
    Running under: Ubuntu 26.04.1 LTS

    Matrix products: default
    BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
    LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0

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
     [1] cluster_2.1.8.3       readr_2.2.0           knitr_1.51           
     [4] umap_0.2.10.0         circlize_0.4.18       ComplexHeatmap_2.29.0
     [7] RColorBrewer_1.1-3    ggrepel_0.9.8         tibble_3.3.1         
    [10] tidyr_1.3.2           dplyr_1.2.1           mixOmics_6.37.0      
    [13] ggplot2_4.0.3         lattice_0.22-9        MASS_7.3-66          
    [16] MOFA2_1.23.1         

    loaded via a namespace (and not attached):
     [1] gridExtra_2.3.1       rlang_1.3.0           magrittr_2.0.5       
     [4] clue_0.3-68           GetoptLong_1.1.1      otel_0.2.0           
     [7] matrixStats_1.5.0     compiler_4.6.2        dir.expiry_1.21.0    
    [10] png_0.1-9             systemfonts_1.3.2     vctrs_0.7.3          
    [13] reshape2_1.4.5        stringr_1.6.0         pkgconfig_2.0.3      
    [16] shape_1.4.6.1         crayon_1.5.3          fastmap_1.2.0        
    [19] XVector_0.53.0        labeling_0.4.3        rmarkdown_2.31       
    [22] tzdb_0.5.0            ragg_1.5.2            purrr_1.2.2          
    [25] bit_4.6.0             xfun_0.60             jsonlite_2.0.0       
    [28] rhdf5filters_1.25.3   DelayedArray_0.39.3   Rhdf5lib_2.1.0       
    [31] BiocParallel_1.47.0   parallel_4.6.2        R6_2.6.1             
    [34] stringi_1.8.7         reticulate_1.46.0     Rcpp_1.1.2           
    [37] iterators_1.0.14      IRanges_2.47.2        Matrix_1.7-6         
    [40] igraph_2.3.3          tidyselect_1.2.1      rstudioapi_0.19.0    
    [43] abind_1.4-8           yaml_2.3.12           doParallel_1.0.17    
    [46] codetools_0.2-20      plyr_1.8.9            withr_3.0.3          
    [49] rARPACK_0.11-0        S7_0.2.2              askpass_1.2.1        
    [52] evaluate_1.0.5        Rtsne_0.17            pillar_1.11.1        
    [55] filelock_1.0.3        MatrixGenerics_1.25.0 corrplot_0.95        
    [58] foreach_1.5.2         stats4_4.6.2          ellipse_0.5.0        
    [61] generics_0.1.4        vroom_1.7.1           S4Vectors_0.51.6     
    [64] hms_1.1.4             scales_1.4.0          glue_1.8.1           
    [67] pheatmap_1.0.13       tools_4.6.2           RSpectra_0.16-2      
    [70] forcats_1.0.1         cowplot_1.2.0         rhdf5_2.57.3         
    [73] colorspace_2.1-3      basilisk_1.25.0       HDF5Array_1.41.0     
    [76] cli_3.6.6             textshaping_1.0.5     S4Arrays_1.13.0      
    [79] svglite_2.2.2         corpcor_1.6.10        uwot_0.2.4           
    [82] gtable_0.3.6          digest_0.6.39         BiocGenerics_0.59.10 
    [85] SparseArray_1.13.2    rjson_0.2.23          farver_2.1.2         
    [88] htmltools_0.5.9       lifecycle_1.0.5       h5mread_1.5.0        
    [91] GlobalOptions_0.1.4   openssl_2.4.2         bit64_4.8.2          

# References

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-argelaguet2018" class="csl-entry">

<span class="nocase">Argelaguet, Ricard et al.</span> 2018. “Multi-Omics
Factor Analysis.” *Molecular Systems Biology* 14 (8): e8124.

</div>

</div>
