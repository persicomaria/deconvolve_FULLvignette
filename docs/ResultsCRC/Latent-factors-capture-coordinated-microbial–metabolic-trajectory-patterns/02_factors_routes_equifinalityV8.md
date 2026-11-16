# Cohort level: multi-omics factor analysis (2/4) — factors, routes and equifinality


- [Purpose](#purpose)
- [Workflow overview](#workflow-overview)
- [Manuscript map](#manuscript-map)
- [Inputs](#inputs)
- [Outputs](#outputs)
- [Analysis](#analysis)
  - [Setup](#setup)
  - [Helpers and fixed palettes](#helpers-and-fixed-palettes)
  - [The locked model](#the-locked-model)
  - [Name dictionaries](#name-dictionaries)
  - [Metadata](#metadata)
  - [Variance explained](#variance-explained)
  - [Drivers](#drivers)
  - [Routes](#routes)
  - [What each factor represents](#what-each-factor-represents)
  - [Discriminant analysis of routes](#discriminant-analysis-of-routes)
  - [Inputs of the driver figures (document
    03)](#inputs-of-the-driver-figures-document-03)
- [Equifinality](#equifinality)
  - [Contributions per trajectory](#contributions-per-trajectory)
  - [Metabolites supplied by alternative
    bacteria](#metabolites-supplied-by-alternative-bacteria)
  - [Within-route equifinality (strict
    comparison)](#within-route-equifinality-strict-comparison)
  - [Summary table](#summary-table)
  - [Example across routes: Factor 4](#example-across-routes-factor-4)
  - [Examples within a route](#examples-within-a-route)
- [Interpretation](#interpretation)
- [Session information](#session-information)
- [References](#references)

# Purpose

> **Objective.** Interpret the MOFA model locked by `01_mofa_model.qmd`
> and produce the results of the manuscript on factors, routes and
> equifinality: variance explained and factor classes, drivers, routes,
> what each factor represents, the discriminant analysis of routes
> (DIABLO), and equifinality (the same position in the factor space
> reached through different bacteria). It also writes the inputs of the
> driver figures, drawn by `03_draw_multipanel_figure.qmd`.
>
> This document trains nothing: it reads the locked bundle, so it does
> not need the Python MOFA backend.

# Workflow overview

``` mermaid
flowchart TD
    A["Locked bundle<br>mofa_lock_RUN_TAG_lockMod.rds"]
    B["Metadata of attractors<br>and healthy origins"]
    C["Variance explained<br>factor classes"]
    D["Drivers"]
    E["Routes<br>clustering of factor scores"]
    G["What each factor represents"]
    H["DIABLO<br>routes as outcome"]
    F["Figure inputs<br>for document 03"]
    I["Equifinality"]

    A --> C --> D
    A --> E
    B --> E --> H --> F
    B --> G
    D --> F
    E --> I
    H --> I
```

# Manuscript map

| Manuscript item | Chunk |
|----|----|
| Table: variance explained (`tab:factor-variance`) | `variance-explained-latex` |
| Text: share of weight carried by the ten strongest bacteria | `drivers-bacteria` |
| Loading plots per factor, both views (PDF) | `loadings-plot` |
| Table: routes and attractors (`tab:routes-attractors`) | `routes-latex` |
| Text and table: bacteria associated with each factor (`tab:factor-bacteria`) | `factor-characterisation` |
| Figure panel C (DIABLO strips) and all driver-figure inputs | `diablo3-strip`, `export-figure-inputs` |
| Table: equifinality per factor (`tab:equifinality-summary`) | `equifinality-summary` |
| Table: equifinality on Factor 4 (`tab:equifinality-example-factor4`) | `equifinality-examples-contrib` |
| Supplementary table: bacteria of Factor 1, Route 4, low end | `equifinality-bacteria-examples` |
| Text: own-bacteria share (median, IQR) | `equifinality-weight` |
| Table: hea9_pat1 vs hea19_pat1 (`tab:equifinality-hea19`) | `equifinality-pair-table` |

# Inputs

All in `data/`: the locked bundle `mofa_lock_<RUN_TAG_lockMod>.rds`
written by `01_mofa_model.qmd`, `wirbel_meta.csv`, and the name
dictionaries of taxa and KEGG compounds.

# Outputs

- `data/mofa_dgrnlr_<RUN_TAG_current>_figure_inputs_k<HC_K>.rds`: the
  only input of `03_draw_multipanel_figure.qmd` (also read by `04_*`);
- in `figures/`: the LaTeX tables of the manuscript and their CSV
  versions.

Assumptions and methodological decisions are described in
`01_mofa_model.qmd`.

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

Per factor and per view, in percent. A factor is trajectory-driven or
convergence-driven when more than 65 % of its explained variance comes
from one view, mixed otherwise.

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

![](02_factors_routes_equifinalityV8_files/figure-commonmark/variance-explained-1.png)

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

## Drivers

Each feature is one metabolite–bacterium combination; its weight says
how strongly, and in which direction, it follows a factor. Because the
compound features of one bacterium move together (C = S·w), the
bacterium is the natural unit of a driver.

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
```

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

# Share of each factor's absolute weight (trajectory view) carried by its ten strongest bacteria
top10_share <- weights_df %>%
  filter(view == VIEW_TRAJ) %>%
  group_by(factor, taxon_id) %>%
  summarise(w = sum(abs(weight)), .groups = "drop") %>%
  group_by(factor) %>%
  summarise(n_bacteria  = n(),
            top10_share = 100 * sum(sort(w, decreasing = TRUE)[1:10]) / sum(w),
            .groups = "drop")
kable(top10_share, digits = 1, row.names = FALSE,
      caption = "Share (%) of each factor's absolute weight (trajectory view) carried by its ten strongest bacteria")
```

| factor  | n_bacteria | top10_share |
|:--------|-----------:|------------:|
| Factor1 |         76 |        92.0 |
| Factor2 |         76 |        84.2 |
| Factor3 |         76 |        83.2 |
| Factor4 |         76 |        82.3 |
| Factor5 |         76 |        89.8 |

Share (%) of each factor’s absolute weight (trajectory view) carried by
its ten strongest bacteria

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

![](02_factors_routes_equifinalityV8_files/figure-commonmark/loadings-plot-1.png)

![](02_factors_routes_equifinalityV8_files/figure-commonmark/loadings-plot-2.png)

![](02_factors_routes_equifinalityV8_files/figure-commonmark/loadings-plot-3.png)

![](02_factors_routes_equifinalityV8_files/figure-commonmark/loadings-plot-4.png)

![](02_factors_routes_equifinalityV8_files/figure-commonmark/loadings-plot-5.png)

``` r
pdf(paste0(OUT_PREFIX, "_loadings_by_factor_both_views.pdf"), width = 13, height = 8)
for (p in loading_plots) print(p)
invisible(dev.off())
```

## Routes

Trajectories are clustered on their factor scores (Ward linkage on
correlation distance). The manuscript reports seven routes
(`HC_K <- 7`); six routes give the highest average silhouette and are
reported in the appendix (this document rendered with `HC_K <- 6`).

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

For visualization only (panel B of the driver figures).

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

![](02_factors_routes_equifinalityV8_files/figure-commonmark/umap-1.png)

### Choice of the number of routes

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

## What each factor represents

Each factor’s scores are correlated (Spearman, 32 trajectories) with
each bacterium’s weight change between start and attractor (ref −
start), along the trajectory (estimate − start) and between estimate and
attractor (estimate − ref). The share of each factor explained by the
attractor is given as R² and adjusted R² (with 9 attractors, chance
alone gives an R² of about 0.26). Descriptive rankings, not tests.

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

## Discriminant analysis of routes

Sparse multiblock discriminant analyses (`block.splsda()`, mixOmics)
with routes as outcome; routes with a single trajectory are removed. The
two-block model (trajectory and convergence views) gives the bacteria
“selected by the discriminant analysis of routes” used in the
equifinality section; the three-block model adds a clinical block and
gives panel C of the driver figures. Routes are clusters of the factor
scores, so these analyses are descriptive.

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

# Grouping of the trajectories: routes
groupings <- list(route = list(y = meta_aligned$route, cols = route_cols, title = "Route"))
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

| grouping | groups | trajectories_used | removed_groups   |
|:---------|-------:|------------------:|:-----------------|
| route    |      5 |                30 | Route_2, Route_7 |

Groupings used for the discriminant analysis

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
```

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

### Data of the DIABLO strips (panel C of the driver figures)

Each variable is shown by its correlation with the consensus DIABLO
component, on the same −1 to 1 scale for every block.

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

# Equifinality

## Contributions per trajectory

A trajectory’s score on a factor is split into the contributions of its
features, $C_{ij} = (Y_{ij} - \bar{Y}_j)\,W_j$, summed per bacterium.
`decomposition_cor` checks how well the summed contributions reproduce
the scores; the overlaps are the mean Jaccard index of the top ten
bacteria between trajectories at the same end of a factor.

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
write.csv(bind_rows(lapply(names(eq), function(fc) cbind(factor = fc, eq[[fc]]$table))),
          paste0(OUT_PREFIX, "_equifinality_tables.csv"), row.names = FALSE)
```

## Metabolites supplied by alternative bacteria

Within a route, a metabolite is supplied by alternative bacteria when it
drives several trajectories of the route but no single bacterium
supplies it in all of them.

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
write.csv(metab_within, paste0(OUT_PREFIX, "_equifinality_metabolite_within_routes.csv"), row.names = FALSE)
```

## Within-route equifinality (strict comparison)

Only trajectories in the same route **and** clearly at the same end of a
factor (absolute score above the median) are compared, in groups of at
least three; only bacteria present in a trajectory are ranked. Route
core: among the top 10 contributors of at least two thirds of the
group’s trajectories; trajectory-specific: of fewer than half, and not
selected by the discriminant analysis of routes. Tested with top 5, 10
and 20.

``` r
STRICT_QUANT <- 0.5           # |score| above this quantile of the factor's |scores|
STRICT_MIN_N <- 3             # trajectories per (route, end) group, at least
STRICT_TOP   <- c(5, 10, 20)  # "drives" = among the top 5, 10 or 20 contributors

# Bacteria present in each trajectory and view (any non-zero feature)
presence <- bind_rows(lapply(views_names(mofa_model), function(v) {
  Y <- views_scaled[[v]][, samples, drop = FALSE]
  P <- rowsum((Y != 0) * 1, sub("^dGRNLR_[^_]+_(.+)$", "\\1", rownames(Y))) > 0
  data.frame(view = v, taxon = rep(rownames(P), ncol(P)),
             sample = rep(colnames(P), each = nrow(P)), present = as.vector(P))
}))

# Ranks of the present bacteria in each trajectory, for trajectories clearly at one end
strict_ranks <- bind_rows(lapply(FACTOR_NAMES, function(fc) {
  z      <- factors_matrix[, fc]
  thr    <- quantile(abs(z), STRICT_QUANT)
  at_end <- ifelse(z > thr, "high", ifelse(z < -thr, "low", NA))
  contrib_by_bacterium(fc) %>%
    left_join(presence, by = c("view", "taxon", "sample")) %>%
    filter(present %in% TRUE) %>%
    mutate(aligned = contrib * sign(z[sample])) %>%
    group_by(sample) %>%
    mutate(rank = rank(-aligned, ties.method = "first")) %>%
    ungroup() %>%
    mutate(factor = fc, route = route_of[sample], end = at_end[sample]) %>%
    filter(!is.na(end))
}))

# Groups of trajectories in the same route and at the same end of a factor
strict_groups <- strict_ranks %>%
  distinct(factor, route, end, sample) %>%
  group_by(factor, route, end) %>%
  summarise(n_traj = n(), trajectories = paste(sort(sample), collapse = ", "), .groups = "drop") %>%
  filter(n_traj >= STRICT_MIN_N)

kable(strict_groups, row.names = FALSE,
      caption = sprintf("Groups compared: same route, same end of the factor, at least %d trajectories", STRICT_MIN_N))
```

| factor | route | end | n_traj | trajectories |
|:---|:---|:---|---:|:---|
| Factor1 | Route_3 | low | 3 | hea11_pat18, hea22_pat10, hea30_pat10 |
| Factor1 | Route_4 | low | 8 | hea1_pat17, hea14_pat1, hea17_pat1, hea19_pat1, hea2_pat1, hea25_pat1, hea6_pat1, hea9_pat1 |
| Factor1 | Route_6 | high | 3 | hea24_pat6, hea27_pat6, hea7_pat6 |
| Factor2 | Route_3 | low | 9 | hea10_pat13, hea12_pat10, hea15_pat9, hea16_pat10, hea20_pat9, hea22_pat10, hea30_pat10, hea4_pat8, hea8_pat10 |
| Factor2 | Route_4 | high | 6 | hea14_pat1, hea17_pat1, hea19_pat1, hea2_pat1, hea25_pat1, hea9_pat1 |
| Factor3 | Route_1 | low | 4 | hea18_pat9, hea23_pat11, hea28_pat8, hea29_pat8 |
| Factor3 | Route_3 | high | 5 | hea12_pat10, hea16_pat10, hea22_pat10, hea30_pat10, hea8_pat10 |
| Factor3 | Route_4 | high | 4 | hea14_pat1, hea17_pat1, hea19_pat1, hea9_pat1 |
| Factor4 | Route_1 | low | 3 | hea18_pat9, hea23_pat11, hea29_pat8 |
| Factor4 | Route_3 | high | 4 | hea16_pat10, hea22_pat10, hea30_pat10, hea8_pat10 |
| Factor5 | Route_3 | high | 6 | hea10_pat13, hea12_pat10, hea16_pat10, hea22_pat10, hea30_pat10, hea8_pat10 |
| Factor5 | Route_4 | low | 3 | hea1_pat17, hea2_pat1, hea6_pat1 |

Groups compared: same route, same end of the factor, at least 3
trajectories

``` r
strict_patterns <- function(top) {
  strict_ranks %>%
    inner_join(strict_groups %>% select(factor, route, end, n_traj), by = c("factor", "route", "end")) %>%
    group_by(factor, route, end, view, taxon, n_traj) %>%
    summarise(n_drives = sum(rank <= top), .groups = "drop") %>%
    filter(n_drives > 0) %>%
    mutate(share_drives    = n_drives / n_traj,
           species         = species_of(taxon),
           diablo_selected = species %in% diablo_route$species,
           pattern = case_when(
             share_drives >= CORE_SHARE              ~ "route core",
             share_drives < 0.5 & !diablo_selected   ~ "trajectory-specific",
             TRUE                                    ~ "intermediate"),
           top = top)
}
strict_all <- bind_rows(lapply(STRICT_TOP, strict_patterns))

# Main table (top 10): groups, trajectories, combinations and distinct bacteria per pattern
tab_strict <- strict_all %>%
  filter(top == EQ_RANK_STRONG) %>%
  group_by(factor) %>%
  summarise(core          = sum(pattern == "route core"),
            specific      = sum(pattern == "trajectory-specific"),
            intermediate  = sum(pattern == "intermediate"),
            core_bact     = n_distinct(taxon[pattern == "route core"]),
            specific_bact = n_distinct(taxon[pattern == "trajectory-specific"]),
            .groups = "drop") %>%
  right_join(strict_groups %>% group_by(factor) %>%
               summarise(groups = n(), trajectories = sum(n_traj), .groups = "drop"),
             by = "factor") %>%
  relocate(groups, trajectories, .after = factor) %>%
  arrange(factor)
kable(tab_strict, row.names = FALSE,
      caption = paste("Within-route equifinality, strict: same route and same end of the factor.",
                      "core / specific / intermediate count bacterium-group-view combinations;",
                      "core_bact / specific_bact count distinct bacteria."))
```

| factor  | groups | trajectories | core | specific | intermediate | core_bact | specific_bact |
|:--------|-------:|-------------:|-----:|---------:|-------------:|----------:|--------------:|
| Factor1 |      3 |           14 |   22 |       38 |            4 |        14 |            26 |
| Factor2 |      2 |           15 |    9 |       38 |            8 |         8 |            29 |
| Factor3 |      3 |           13 |   12 |       28 |           22 |        10 |            23 |
| Factor4 |      2 |            7 |   10 |       27 |            8 |         7 |            21 |
| Factor5 |      2 |            9 |   10 |       41 |            4 |         7 |            32 |

Within-route equifinality, strict: same route and same end of the
factor. core / specific / intermediate count bacterium-group-view
combinations; core_bact / specific_bact count distinct bacteria.

``` r
# Robustness: does the pattern hold with top 5 and top 20?
tab_strict_top <- strict_all %>%
  group_by(factor, top) %>%
  summarise(core = sum(pattern == "route core"),
            specific = sum(pattern == "trajectory-specific"), .groups = "drop") %>%
  mutate(cell = sprintf("%d / %d", specific, core)) %>%
  tidyr::pivot_wider(id_cols = factor, names_from = top, values_from = cell,
                     names_prefix = "top ")
kable(tab_strict_top, row.names = FALSE,
      caption = "Trajectory-specific / route-core combinations, for 'drives' = top 5, 10 and 20")
```

| factor  | top 5  | top 10  | top 20  |
|:--------|:-------|:--------|:--------|
| Factor1 | 29 / 7 | 38 / 22 | 74 / 45 |
| Factor2 | 25 / 4 | 38 / 9  | 78 / 18 |
| Factor3 | 19 / 7 | 28 / 12 | 69 / 27 |
| Factor4 | 16 / 5 | 27 / 10 | 45 / 26 |
| Factor5 | 16 / 5 | 41 / 10 | 68 / 26 |

Trajectory-specific / route-core combinations, for ‘drives’ = top 5, 10
and 20

``` r
write.csv(strict_groups, paste0(OUT_PREFIX, "_equifinality_strict_groups.csv"), row.names = FALSE)
write.csv(strict_all,    paste0(OUT_PREFIX, "_equifinality_strict_patterns.csv"), row.names = FALSE)
```

## Summary table

``` r
eq_summary <- data.frame(
  factor       = FACTOR_NAMES,
  decomp_r     = sapply(eq[FACTOR_NAMES], `[[`, "check"),
  overlap_high = sapply(eq[FACTOR_NAMES], function(e) e$jaccard[["high"]]),
  overlap_low  = sapply(eq[FACTOR_NAMES], function(e) e$jaccard[["low"]]),
  row.names = NULL) %>%
  left_join(tab_strict %>% select(factor, groups, trajectories, core_bact, specific_bact), by = "factor") %>%
  left_join(metab_within %>% group_by(factor) %>%
              summarise(alt_suppliers = sum(alternative_sup), .groups = "drop"), by = "factor") %>%
  mutate(across(c(groups, trajectories, core_bact, specific_bact, alt_suppliers), ~ coalesce(as.integer(.x), 0L)))
kable(eq_summary, digits = 2, row.names = FALSE, caption = "Equifinality per factor (table of the manuscript)")
```

| factor | decomp_r | overlap_high | overlap_low | groups | trajectories | core_bact | specific_bact | alt_suppliers |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| Factor1 | 0.99 | 0.39 | 0.44 | 3 | 14 | 14 | 26 | 53 |
| Factor2 | 0.97 | 0.37 | 0.49 | 2 | 15 | 8 | 29 | 67 |
| Factor3 | 0.97 | 0.33 | 0.38 | 3 | 13 | 10 | 23 | 56 |
| Factor4 | 0.95 | 0.18 | 0.33 | 2 | 7 | 7 | 21 | 79 |
| Factor5 | 0.97 | 0.27 | 0.28 | 2 | 9 | 7 | 32 | 63 |

Equifinality per factor (table of the manuscript)

``` r
rows <- sprintf("%s & %.2f & %.2f & %.2f & %d (%d) & %d & %d & %d \\\\",
                eq_summary$factor, eq_summary$decomp_r, eq_summary$overlap_high, eq_summary$overlap_low,
                eq_summary$groups, eq_summary$trajectories, eq_summary$core_bact,
                eq_summary$specific_bact, eq_summary$alt_suppliers)
tex_summary <- c(
  "\\begin{table}",
  paste0("\\caption{\\label{tab:equifinality-summary}Equifinality per factor. Decomp.\\ $r$: ",
         "correlation between the factor scores and the sum of the bacterial contributions over the ",
         "32 trajectories. Overlap: mean overlap (Jaccard index) of the top ten contributing bacteria ",
         "between trajectories at the same end (high, low) of the factor. Groups: sets of at least ",
         "three trajectories in the same route and at the same end of the factor (absolute score ",
         "above the median), with their number of trajectories. Core, specific: distinct bacteria ",
         "among the ten strongest contributors of at least two thirds (route core) or of fewer than ",
         "half (trajectory-specific, not selected by the discriminant analysis of routes) of a ",
         "group's trajectories. Alt.\\ suppl.: metabolites contributing to several trajectories of a ",
         "route while supplied by different bacteria.}"),
  "\\centering", "\\footnotesize", "\\setlength{\\tabcolsep}{4pt}",
  "\\begin{tabular}[t]{lrrrrrrr}", "\\toprule",
  " & & \\multicolumn{2}{c}{Overlap} & & \\multicolumn{2}{c}{Bacteria} & \\\\",
  "\\cmidrule(lr){3-4}\\cmidrule(lr){6-7}",
  "Factor & Decomp.\\ $r$ & high & low & Groups (traj.) & core & specific & Alt.\\ suppl.\\\\",
  "\\midrule", rows, "\\bottomrule", "\\end{tabular}", "\\end{table}")
writeLines(tex_summary, paste0(OUT_PREFIX, "_table_equifinality_summary.tex"))
cat(tex_summary, sep = "\n")
```

    \begin{table}
    \caption{\label{tab:equifinality-summary}Equifinality per factor. Decomp.\ $r$: correlation between the factor scores and the sum of the bacterial contributions over the 32 trajectories. Overlap: mean overlap (Jaccard index) of the top ten contributing bacteria between trajectories at the same end (high, low) of the factor. Groups: sets of at least three trajectories in the same route and at the same end of the factor (absolute score above the median), with their number of trajectories. Core, specific: distinct bacteria among the ten strongest contributors of at least two thirds (route core) or of fewer than half (trajectory-specific, not selected by the discriminant analysis of routes) of a group's trajectories. Alt.\ suppl.: metabolites contributing to several trajectories of a route while supplied by different bacteria.}
    \centering
    \footnotesize
    \setlength{\tabcolsep}{4pt}
    \begin{tabular}[t]{lrrrrrrr}
    \toprule
     & & \multicolumn{2}{c}{Overlap} & & \multicolumn{2}{c}{Bacteria} & \\
    \cmidrule(lr){3-4}\cmidrule(lr){6-7}
    Factor & Decomp.\ $r$ & high & low & Groups (traj.) & core & specific & Alt.\ suppl.\\
    \midrule
    Factor1 & 0.99 & 0.39 & 0.44 & 3 (14) & 14 & 26 & 53 \\
    Factor2 & 0.97 & 0.37 & 0.49 & 2 (15) & 8 & 29 & 67 \\
    Factor3 & 0.97 & 0.33 & 0.38 & 3 (13) & 10 & 23 & 56 \\
    Factor4 & 0.95 & 0.18 & 0.33 & 2 (7) & 7 & 21 & 79 \\
    Factor5 & 0.97 & 0.27 & 0.28 & 2 (9) & 7 & 32 & 63 \\
    \bottomrule
    \end{tabular}
    \end{table}

## Example across routes: Factor 4

For each factor, the three trajectories at its high end, landing on
different attractors and with comparable scores, whose top bacteria
overlap least. Contributions are given in units of the score: for each
factor, one constant $b_k$ is fitted over the 32 trajectories
($z_{ik} \approx b_k \sum C_i$), so that the contributions of all
bacteria add up to a reconstructed score that can be compared with the
score. The manuscript shows Factor 4.

``` r
EX_N_TRAJ  <- 3            # trajectories per example
EX_POOL    <- 12           # candidates: the trajectories furthest along that end
EX_DISTINCT_ATTR <- TRUE   # the trajectories land on different attractors
EX_MIN_RATIO     <- 0.6    # lowest score at least 60 % of the highest
EX_SAME_ROUTE    <- FALSE  # TRUE: all trajectories from the same route (no clean example in these data)
EX_TOP_K   <- 5            # top bacteria compared between trajectories
EX_SHOW    <- 3            # bacteria shown per trajectory
EX_END     <- "high"       # end of the factor: "high" or "low"
EX_FACTORS <- FACTOR_NAMES
EX_MAX_GAP <- NA           # e.g. 0.25: reconstructed score within 25 % of the actual score (NA: no filter)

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

# Constant linking the bacterial contributions to the scores of factor fc:
# score ≈ b × (sum of the contributions of all bacteria, both views)
contrib_scale <- function(fc) {
  cb  <- contrib_by_bacterium(fc)
  tot <- tapply(cb$contrib, cb$sample, sum)[samples]
  z   <- factors_matrix[samples, fc]
  b   <- unname(coef(lm(z ~ 0 + tot))[1])
  list(b = b, total = setNames(b * tot, samples), r = cor(z, tot),
       max_gap = max(abs(z - b * tot)))
}

# The EX_N_TRAJ trajectories at one end whose top bacteria overlap least, among
# triples with different attractors and comparable scores (and, if EX_SAME_ROUTE,
# from a single route). Returns NULL when no triple meets the constraints.
pick_example <- function(fc, rd, end) {
  z  <- factors_matrix[, fc]
  zs <- if (end == "high") z[z > 0] else -z[z < 0]
  if (!is.na(EX_MAX_GAP)) {                                  # decomposition faithful for that trajectory
    sc   <- contrib_scale(fc)
    good <- abs(sc$total[names(zs)] - z[names(zs)]) <= EX_MAX_GAP * abs(z[names(zs)])
    zs   <- zs[good]
  }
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
```

``` r
EX_SHARE_COL <- FALSE   # TRUE: also show the share (%) of the positive contributions
# The tables use tabularx (\usepackage{tabularx} in the LaTeX preamble): the
# bacterium, metabolite and role columns wrap, and the table fits \textwidth.
signed2 <- function(x) ifelse(x < 0, sprintf("$-$%.2f", abs(x)), sprintf("+%.2f", x))

# contrib_scale() is defined in the equifinality-examples chunk

example_latex_contrib <- function(ex, fc, sc, end = EX_END) {
  tab  <- ex$table
  rows <- character(0)
  for (smp in ex$samples) {
    t <- tab[tab$sample == smp, ]
    shown <- sc$b * t$contrib
    for (i in seq_len(nrow(t))) {
      lead <- if (i == 1) sprintf("%s & %s & %.2f", tex_escape(smp), t$route[i], t$score[i]) else " & & "
      sp   <- sprintf("\\textit{%s}", tex_escape(t$species[i]))
      if (t$specific[i]) sp <- sprintf("\\textbf{%s}", sp)
      share <- if (EX_SHARE_COL) sprintf(" & %.0f", t$share[i]) else ""
      rows <- c(rows, sprintf("%s & %d & %s & %s & %s & %s & %s%s \\\\",
                              lead, t$rank[i], sp, tex_escape(t$metabolite[i]),
                              t$view[i], tex_escape(t$role[i]), signed2(shown[i]), share))
    }
    rest  <- sc$total[[smp]] - sum(shown)
    blank <- if (EX_SHARE_COL) " &" else ""
    rows <- c(rows,
              sprintf(" & & & & \\emph{All other bacteria} & & & & %s%s \\\\", signed2(rest), blank),
              sprintf(" & & & & \\emph{Sum (reconstructed score)} & & & & %s%s \\\\",
                      signed2(sc$total[[smp]]), blank))
    if (smp != tail(ex$samples, 1)) rows <- c(rows, "\\midrule")
  }
  scores <- paste(sprintf("%.2f", tapply(tab$score, tab$sample, unique)[ex$samples]), collapse = ", ")
  fc_lab <- sub("^Factor", "Factor~", fc)
  att_txt <- paste0(
    if (EX_SAME_ROUTE) sprintf(", all in route %s", tab$route[1]) else "",
    if (anyDuplicated(sub("^hea\\d+_", "", ex$samples))) "" else ", landing on different attractors",
    if (EX_SAME_ROUTE || !anyDuplicated(sub("^hea\\d+_", "", ex$samples))) "," else "")
  caption <- sprintf(paste0(
    "\\textbf{Equifinality on %s.} Three trajectories at the %s end of %s (scores %s)%s ",
    "reach this position through different bacteria. For each trajectory: its route, its score, ",
    "and its %d strongest contributing bacteria, with the view, the bacterium's role in that ",
    "trajectory, the metabolite through which it contributes most, and its contribution to the score",
    if (EX_SHARE_COL) " (and its share of the trajectory's positive contributions)" else "",
    ". Contributions are centred feature ",
    "values multiplied by the factor weights, summed over the bacterium's metabolites and expressed ",
    "in units of the score (one constant per factor); the last two rows of each trajectory give the ",
    "contribution of all other bacteria, positive and negative, and the sum over all bacteria, which ",
    "approximates the score (correlation between reconstructed and actual scores over the 32 ",
    "trajectories: %.2f%s). Bold: bacteria not among the top %d contributors of the other trajectories ",
    "shown (mean overlap of their top bacteria: %.2f). In the convergence view, contributions reflect ",
    "differences between the estimated and the attractor community, including attractor bacteria ",
    "that the estimate does not use (\\emph{patient only, missed})."),
    fc_lab, end, fc_lab, scores, att_txt, EX_SHOW, sc$r,
    if (is.na(EX_MAX_GAP)) "" else sprintf("; trajectories were chosen among those whose reconstructed score is within %d\\%% of the actual score", round(100 * EX_MAX_GAP)),
    EX_TOP_K, ex$overlap)
  c("\\begin{table*}[ht]", "\\centering", "\\footnotesize", "\\setlength{\\tabcolsep}{3pt}",
    sprintf("\\caption{%s}", caption),
    sprintf("\\label{tab:equifinality-example-%s}", tolower(fc)),
    paste0("\\begin{tabularx}{\\textwidth}{@{}l c r r ",
           ">{\\raggedright\\arraybackslash}X ",                  # bacterium: wraps
           ">{\\raggedright\\arraybackslash}X ",                  # metabolite: wraps
           "l >{\\raggedright\\arraybackslash}p{2.0cm} r",        # view, role (wraps), contribution
           if (EX_SHARE_COL) " r" else "", "@{}}"),
    "\\toprule",
    paste0("Trajectory & Route & Score & Rank & Bacterium & Main metabolite & View & Role & Contrib.",
           if (EX_SHARE_COL) " & Share (\\%)" else "", " \\\\"),
    "\\midrule", rows, "\\bottomrule", "\\end{tabularx}", "\\end{table*}")
}

scale_check <- list()
for (fc in EX_FACTORS) {
  ex <- example_table(fc)
  if (is.null(ex)) next
  sc <- contrib_scale(fc)
  scale_check[[fc]] <- data.frame(factor = fc, b = sc$b, r = sc$r, max_gap = sc$max_gap)
  tex <- example_latex_contrib(ex, fc, sc)
  writeLines(tex, paste0(OUT_PREFIX, "_table_equifinality_example_", fc, "_ColumnContribsIncluded.tex"))
  cat("\n%% ──", fc, "────────────────────────────────────────────\n")
  cat(tex, sep = "\n")
}
```

    %% ── Factor2 ────────────────────────────────────────────
    \begin{table*}[ht]
    \centering
    \footnotesize
    \setlength{\tabcolsep}{3pt}
    \caption{\textbf{Equifinality on Factor~2.} Three trajectories at the high end of Factor~2 (scores 0.74, 0.62, 0.46), landing on different attractors, reach this position through different bacteria. For each trajectory: its route, its score, and its 3 strongest contributing bacteria, with the view, the bacterium's role in that trajectory, the metabolite through which it contributes most, and its contribution to the score. Contributions are centred feature values multiplied by the factor weights, summed over the bacterium's metabolites and expressed in units of the score (one constant per factor); the last two rows of each trajectory give the contribution of all other bacteria, positive and negative, and the sum over all bacteria, which approximates the score (correlation between reconstructed and actual scores over the 32 trajectories: 0.97). Bold: bacteria not among the top 5 contributors of the other trajectories shown (mean overlap of their top bacteria: 0.04). In the convergence view, contributions reflect differences between the estimated and the attractor community, including attractor bacteria that the estimate does not use (\emph{patient only, missed}).}
    \label{tab:equifinality-example-factor2}
    \begin{tabularx}{\textwidth}{@{}l c r r >{\raggedright\arraybackslash}X >{\raggedright\arraybackslash}X l >{\raggedright\arraybackslash}p{2.0cm} r@{}}
    \toprule
    Trajectory & Route & Score & Rank & Bacterium & Main metabolite & View & Role & Contrib. \\
    \midrule
    hea26\_pat8 & 5 & 0.74 & 1 & \textbf{\textit{P. dorei DSM 17855}} & CMP & conv. & Patient only, missed & +0.21 \\
     & &  & 2 & \textbf{\textit{A. rectalis M104/1}} & Anthranilate & traj. & Shared, kept & +0.20 \\
     & &  & 3 & \textbf{\textit{B. uniformis ATCC 8492}} & S-Adenosyl-L-homocysteine & traj. & Shared, kept & +0.16 \\
     & & & & \emph{All other bacteria} & & & & $-$0.10 \\
     & & & & \emph{Sum (reconstructed score)} & & & & +0.47 \\
    \midrule
    hea27\_pat6 & 6 & 0.62 & 1 & \textbf{\textit{M. gnavus ATCC 29149}} & Acetyl-CoA & traj. & Shared, kept & +0.20 \\
     & &  & 2 & \textbf{\textit{P. merdae ATCC 43184}} & Acetyl-CoA & traj. & Start only, kept & +0.13 \\
     & &  & 3 & \textit{B. ovatus ATCC 8483} & Fumarate & conv. & Start only, kept & +0.09 \\
     & & & & \emph{All other bacteria} & & & & $-$0.05 \\
     & & & & \emph{Sum (reconstructed score)} & & & & +0.36 \\
    \midrule
    hea13\_pat1 & 4 & 0.46 & 1 & \textbf{\textit{B. eggerthii DSM 20697}} & Acetyl-CoA & traj. & Shared, kept & +0.34 \\
     & &  & 2 & \textbf{\textit{B. xylanisolvens SD CC 1b}} & Ammonia & conv. & Patient only, missed & +0.12 \\
     & &  & 3 & \textbf{\textit{P. vulgatus ATCC 8482}} & S-Adenosyl-L-homocysteine & traj. & Shared, kept & +0.03 \\
     & & & & \emph{All other bacteria} & & & & +0.10 \\
     & & & & \emph{Sum (reconstructed score)} & & & & +0.59 \\
    \bottomrule
    \end{tabularx}
    \end{table*}

    %% ── Factor3 ────────────────────────────────────────────
    \begin{table*}[ht]
    \centering
    \footnotesize
    \setlength{\tabcolsep}{3pt}
    \caption{\textbf{Equifinality on Factor~3.} Three trajectories at the high end of Factor~3 (scores 0.48, 0.35, 0.29), landing on different attractors, reach this position through different bacteria. For each trajectory: its route, its score, and its 3 strongest contributing bacteria, with the view, the bacterium's role in that trajectory, the metabolite through which it contributes most, and its contribution to the score. Contributions are centred feature values multiplied by the factor weights, summed over the bacterium's metabolites and expressed in units of the score (one constant per factor); the last two rows of each trajectory give the contribution of all other bacteria, positive and negative, and the sum over all bacteria, which approximates the score (correlation between reconstructed and actual scores over the 32 trajectories: 0.97). Bold: bacteria not among the top 5 contributors of the other trajectories shown (mean overlap of their top bacteria: 0.04). In the convergence view, contributions reflect differences between the estimated and the attractor community, including attractor bacteria that the estimate does not use (\emph{patient only, missed}).}
    \label{tab:equifinality-example-factor3}
    \begin{tabularx}{\textwidth}{@{}l c r r >{\raggedright\arraybackslash}X >{\raggedright\arraybackslash}X l >{\raggedright\arraybackslash}p{2.0cm} r@{}}
    \toprule
    Trajectory & Route & Score & Rank & Bacterium & Main metabolite & View & Role & Contrib. \\
    \midrule
    hea16\_pat10 & 3 & 0.48 & 1 & \textbf{\textit{A. rectalis M104/1}} & Anthranilate & traj. & Shared, kept & +0.24 \\
     & &  & 2 & \textbf{\textit{H. biformis DSM 3989}} & Ammonia & conv. & Patient only, missed & +0.09 \\
     & &  & 3 & \textbf{\textit{R. bromii L2-63}} & S-Adenosyl-L-homocysteine & conv. & Shared, kept & +0.07 \\
     & & & & \emph{All other bacteria} & & & & +0.18 \\
     & & & & \emph{Sum (reconstructed score)} & & & & +0.57 \\
    \midrule
    hea24\_pat6 & 6 & 0.35 & 1 & \textbf{\textit{P. vulgatus ATCC 8482}} & Glutathione & conv. & Shared, kept & +0.15 \\
     & &  & 2 & \textbf{\textit{M. gnavus ATCC 29149}} & Acetyl-CoA & traj. & Shared, kept & +0.07 \\
     & &  & 3 & \textit{P. dorei DSM 17855} & CMP & conv. & Start only, kept & +0.06 \\
     & & & & \emph{All other bacteria} & & & & +0.05 \\
     & & & & \emph{Sum (reconstructed score)} & & & & +0.32 \\
    \midrule
    hea13\_pat1 & 4 & 0.29 & 1 & \textbf{\textit{B. xylanisolvens SD CC 1b}} & Ammonia & conv. & Patient only, missed & +0.15 \\
     & &  & 2 & \textbf{\textit{B. eggerthii DSM 20697}} & Acetyl-CoA & traj. & Shared, kept & +0.14 \\
     & &  & 3 & \textbf{\textit{[Eubacterium] siraeum DSM 15702}} & Reduced ferredoxin & traj. & Shared, kept & +0.05 \\
     & & & & \emph{All other bacteria} & & & & +0.18 \\
     & & & & \emph{Sum (reconstructed score)} & & & & +0.51 \\
    \bottomrule
    \end{tabularx}
    \end{table*}

    %% ── Factor4 ────────────────────────────────────────────
    \begin{table*}[ht]
    \centering
    \footnotesize
    \setlength{\tabcolsep}{3pt}
    \caption{\textbf{Equifinality on Factor~4.} Three trajectories at the high end of Factor~4 (scores 0.96, 0.88, 0.66), landing on different attractors, reach this position through different bacteria. For each trajectory: its route, its score, and its 3 strongest contributing bacteria, with the view, the bacterium's role in that trajectory, the metabolite through which it contributes most, and its contribution to the score. Contributions are centred feature values multiplied by the factor weights, summed over the bacterium's metabolites and expressed in units of the score (one constant per factor); the last two rows of each trajectory give the contribution of all other bacteria, positive and negative, and the sum over all bacteria, which approximates the score (correlation between reconstructed and actual scores over the 32 trajectories: 0.95). Bold: bacteria not among the top 5 contributors of the other trajectories shown (mean overlap of their top bacteria: 0.04). In the convergence view, contributions reflect differences between the estimated and the attractor community, including attractor bacteria that the estimate does not use (\emph{patient only, missed}).}
    \label{tab:equifinality-example-factor4}
    \begin{tabularx}{\textwidth}{@{}l c r r >{\raggedright\arraybackslash}X >{\raggedright\arraybackslash}X l >{\raggedright\arraybackslash}p{2.0cm} r@{}}
    \toprule
    Trajectory & Route & Score & Rank & Bacterium & Main metabolite & View & Role & Contrib. \\
    \midrule
    hea26\_pat8 & 5 & 0.96 & 1 & \textbf{\textit{P. dorei DSM 17855}} & CMP & conv. & Patient only, missed & +0.68 \\
     & &  & 2 & \textit{P. vulgatus ATCC 8482} & Glutathione & conv. & Shared, kept & +0.33 \\
     & &  & 3 & \textbf{\textit{F. prausnitzii SL3/3}} & S-Adenosyl-L-homocysteine & traj. & Shared, kept & +0.04 \\
     & & & & \emph{All other bacteria} & & & & $-$0.11 \\
     & & & & \emph{Sum (reconstructed score)} & & & & +0.95 \\
    \midrule
    hea24\_pat6 & 6 & 0.88 & 1 & \textbf{\textit{M. gnavus ATCC 29149}} & Acetyl-CoA & traj. & Shared, kept & +0.47 \\
     & &  & 2 & \textbf{\textit{[Clostridium] nexile DSM 1787}} & alpha-D-Ribose 1-phosphate & conv. & Patient only, missed & +0.13 \\
     & &  & 3 & \textbf{\textit{E. coli K-12 MG1655}} & 2-Oxoglutarate & conv. & Patient only, missed & +0.09 \\
     & & & & \emph{All other bacteria} & & & & +0.17 \\
     & & & & \emph{Sum (reconstructed score)} & & & & +0.87 \\
    \midrule
    hea30\_pat10 & 3 & 0.66 & 1 & \textbf{\textit{A. rectalis M104/1}} & Anthranilate & traj. & Shared, kept & +0.41 \\
     & &  & 2 & \textbf{\textit{B. bifidum PRL2010}} & D-Galactose & conv. & Patient only, missed & +0.04 \\
     & &  & 3 & \textbf{\textit{P. coprocola}} & S-Adenosyl-L-homocysteine & conv. & Patient only, missed & +0.03 \\
     & & & & \emph{All other bacteria} & & & & +0.11 \\
     & & & & \emph{Sum (reconstructed score)} & & & & +0.58 \\
    \bottomrule
    \end{tabularx}
    \end{table*}

    %% ── Factor5 ────────────────────────────────────────────
    \begin{table*}[ht]
    \centering
    \footnotesize
    \setlength{\tabcolsep}{3pt}
    \caption{\textbf{Equifinality on Factor~5.} Three trajectories at the high end of Factor~5 (scores 0.22, 0.20, 0.20), landing on different attractors, reach this position through different bacteria. For each trajectory: its route, its score, and its 3 strongest contributing bacteria, with the view, the bacterium's role in that trajectory, the metabolite through which it contributes most, and its contribution to the score. Contributions are centred feature values multiplied by the factor weights, summed over the bacterium's metabolites and expressed in units of the score (one constant per factor); the last two rows of each trajectory give the contribution of all other bacteria, positive and negative, and the sum over all bacteria, which approximates the score (correlation between reconstructed and actual scores over the 32 trajectories: 0.97). Bold: bacteria not among the top 5 contributors of the other trajectories shown (mean overlap of their top bacteria: 0.07). In the convergence view, contributions reflect differences between the estimated and the attractor community, including attractor bacteria that the estimate does not use (\emph{patient only, missed}).}
    \label{tab:equifinality-example-factor5}
    \begin{tabularx}{\textwidth}{@{}l c r r >{\raggedright\arraybackslash}X >{\raggedright\arraybackslash}X l >{\raggedright\arraybackslash}p{2.0cm} r@{}}
    \toprule
    Trajectory & Route & Score & Rank & Bacterium & Main metabolite & View & Role & Contrib. \\
    \midrule
    hea10\_pat13 & 3 & 0.22 & 1 & \textit{M. gnavus ATCC 29149} & Acetyl-CoA & traj. & Shared, kept & +0.07 \\
     & &  & 2 & \textit{A. rectalis M104/1} & Anthranilate & traj. & Shared, kept & +0.05 \\
     & &  & 3 & \textbf{\textit{P. merdae ATCC 43184}} & Acetyl-CoA & traj. & Shared, kept & +0.02 \\
     & & & & \emph{All other bacteria} & & & & $-$0.07 \\
     & & & & \emph{Sum (reconstructed score)} & & & & +0.08 \\
    \midrule
    hea14\_pat1 & 4 & 0.20 & 1 & \textit{M. gnavus ATCC 29149} & Acetyl-CoA & traj. & Shared, kept & +0.07 \\
     & &  & 2 & \textbf{\textit{P. vulgatus ATCC 8482}} & 2-Deoxy-D-ribose 1-phosphate & traj. & Shared, kept & +0.02 \\
     & &  & 3 & \textbf{\textit{[Clostridium] nexile DSM 1787}} & alpha-D-Ribose 1-phosphate & conv. & Patient only, missed & +0.02 \\
     & & & & \emph{All other bacteria} & & & & $-$0.07 \\
     & & & & \emph{Sum (reconstructed score)} & & & & +0.04 \\
    \midrule
    hea12\_pat10 & 3 & 0.20 & 1 & \textit{A. rectalis M104/1} & Anthranilate & traj. & Shared, kept & +0.22 \\
     & &  & 2 & \textbf{\textit{B. bifidum PRL2010}} & D-Galactose & conv. & Patient only, missed & +0.03 \\
     & &  & 3 & \textbf{\textit{P. coprocola}} & Ammonia & conv. & Patient only, missed & +0.02 \\
     & & & & \emph{All other bacteria} & & & & $-$0.03 \\
     & & & & \emph{Sum (reconstructed score)} & & & & +0.24 \\
    \bottomrule
    \end{tabularx}
    \end{table*}

``` r
# The constant per factor, how well the sum reconstructs the scores, and the
# largest gap between reconstructed and actual score over the 32 trajectories
kable(bind_rows(scale_check), digits = 4, row.names = FALSE,
      caption = "Scale of the contributions per factor")
```

| factor  |      b |      r | max_gap |
|:--------|-------:|-------:|--------:|
| Factor2 | 0.0016 | 0.9729 |  0.5616 |
| Factor3 | 0.0012 | 0.9713 |  0.4321 |
| Factor4 | 0.0010 | 0.9476 |  0.5793 |
| Factor5 | 0.0008 | 0.9710 |  0.3141 |

Scale of the contributions per factor

## Examples within a route

For the strict groups: the route-core and trajectory-specific bacteria
of each trajectory (supplementary table: Factor 1, Route 4, low end),
then how much of each reconstructed score comes from the route-core
bacteria, from the trajectory’s own bacteria, and from everything else.
`specific_share` is the part of the core + own contribution that comes
from the trajectory’s own bacteria.

``` r
EQB_TOP    <- EQ_RANK_STRONG   # "drives" = among the top 10 contributors (as in the strict table)
EQB_FACTOR <- "Factor1"        # group written as a LaTeX table (see the list printed first)
EQB_ROUTE  <- "Route_4"
EQB_END    <- "low"
EQB_SHOW   <- 5                # trajectory-specific bacteria shown per trajectory in the LaTeX table

# Contributions in units of the score (one constant per factor)
b_fac <- sapply(FACTOR_NAMES, function(fc) contrib_scale(fc)$b)

# Every driving bacterium of every trajectory in a strict group, with its label
eq_bact <- strict_ranks %>%
  filter(rank <= EQB_TOP) %>%
  inner_join(strict_all %>% filter(top == EQB_TOP) %>%
               select(factor, route, end, view, taxon, pattern, n_drives, n_traj),
             by = c("factor", "route", "end", "view", "taxon")) %>%
  mutate(species   = species_of(taxon),
         attractor = sub("^hea\\d+_", "", sample),
         score     = factors_matrix[cbind(sample, factor)],
         contrib_score = contrib * b_fac[factor],
         view_s    = ifelse(view == VIEW_TRAJ, "traj.", "conv."),
         role      = unname(role_labels[lock$taxon_role[cbind(sample, taxon)]]))

# Main metabolite of each bacterium in each trajectory
eq_bact <- eq_bact %>%
  left_join(bind_rows(lapply(unique(eq_bact$factor), function(fc)
              main_metabolite(fc, unique(eq_bact$sample[eq_bact$factor == fc])) %>%
                mutate(factor = fc))),
            by = c("factor", "sample", "view", "taxon"))

# 1. Per group and trajectory: shared (route core) and own (trajectory-specific) bacteria
fmt <- function(d) if (!nrow(d)) "" else
  paste(sprintf("%s (%s, %d)", d$species, d$view_s, d$rank), collapse = "; ")
tab_eqb <- eq_bact %>%
  arrange(factor, route, end, desc(abs(score)), rank) %>%
  group_by(factor, route, end, sample, attractor, score) %>%
  summarise(route_core          = fmt(pick(everything()) %>% filter(pattern == "route core")),
            trajectory_specific = fmt(pick(everything()) %>% filter(pattern == "trajectory-specific")),
            .groups = "drop") %>%
  arrange(factor, route, end, desc(abs(score)))
kable(tab_eqb, digits = 2, row.names = FALSE,
      caption = "Route-core and trajectory-specific bacteria (view, rank) of each trajectory, per strict group")
```

| factor | route | end | sample | attractor | score | route_core | trajectory_specific |
|:---|:---|:---|:---|:---|---:|:---|:---|
| Factor1 | Route_3 | low | hea30_pat10 | pat10 | -0.52 | B. ovatus ATCC 8483 (conv., 1); P. merdae ATCC 43184 (traj., 3); E. coli K-12 MG1655 (conv., 6); S. thermophilus LMG 18311 (conv., 7); A. rectalis M104/1 (conv., 8); \[Ruminococcus\] torques ATCC 27756 (conv., 10) | B. caccae ATCC 43185 (conv., 2); B. bifidum PRL2010 (conv., 4); D. formicigenerans ATCC 27755 (conv., 5); B. ovatus ATCC 8483 (traj., 9) |
| Factor1 | Route_3 | low | hea22_pat10 | pat10 | -0.49 | B. ovatus ATCC 8483 (conv., 1); S. salivarius JIM8777 (conv., 2); B. cellulosilyticus DSM 14838 (conv., 3); S. thermophilus LMG 18311 (conv., 4); P. merdae ATCC 43184 (traj., 6); B. adolescentis ATCC 15703 (traj., 7); E. coli K-12 MG1655 (conv., 8); A. rectalis M104/1 (conv., 10) | C. aerofaciens ATCC 25986 (conv., 5); S. copri DSM 18205 (traj., 9) |
| Factor1 | Route_3 | low | hea11_pat18 | pat18 | -0.48 | B. ovatus ATCC 8483 (conv., 2); S. salivarius JIM8777 (conv., 4); A. rectalis M104/1 (conv., 5); B. adolescentis ATCC 15703 (traj., 6); \[Ruminococcus\] torques ATCC 27756 (conv., 7); B. cellulosilyticus DSM 14838 (conv., 8) | P. vulgatus ATCC 8482 (conv., 1); V. parvula (conv., 3); B. catenulatum DSM 16992 (conv., 9); B. longum subsp. infantis CCUG 52486 (conv., 10) |
| Factor1 | Route_4 | low | hea19_pat1 | pat1 | -0.86 | B. eggerthii DSM 20697 (traj., 1); B. uniformis ATCC 8492 (traj., 4); \[Clostridium\] nexile DSM 1787 (conv., 7); P. vulgatus ATCC 8482 (traj., 10) | B. xylanisolvens SD CC 1b (conv., 2); B. caccae ATCC 43185 (conv., 3); R. sp. 5 1 39BFAA (conv., 5); S. copri DSM 18205 (traj., 9) |
| Factor1 | Route_4 | low | hea9_pat1 | pat1 | -0.83 | B. eggerthii DSM 20697 (traj., 1); S. thermophilus LMG 18311 (conv., 2); B. uniformis ATCC 8492 (traj., 4); B. ovatus ATCC 8483 (conv., 5); P. vulgatus ATCC 8482 (traj., 6); \[Clostridium\] nexile DSM 1787 (conv., 7) | S. copri DSM 18205 (traj., 3); P. merdae ATCC 43184 (traj., 8); E. coli K-12 MG1655 (conv., 9) |
| Factor1 | Route_4 | low | hea17_pat1 | pat1 | -0.82 | B. eggerthii DSM 20697 (traj., 1); B. uniformis ATCC 8492 (traj., 4); B. ovatus ATCC 8483 (conv., 5); P. vulgatus ATCC 8482 (traj., 6); \[Clostridium\] nexile DSM 1787 (conv., 8); S. thermophilus LMG 18311 (conv., 9) | R. sp. 5 1 39BFAA (conv., 7); F. prausnitzii SL3/3 (traj., 10) |
| Factor1 | Route_4 | low | hea2_pat1 | pat1 | -0.79 | B. eggerthii DSM 20697 (traj., 1); B. ovatus ATCC 8483 (conv., 3); B. uniformis ATCC 8492 (traj., 4); \[Clostridium\] nexile DSM 1787 (conv., 5); P. vulgatus ATCC 8482 (traj., 7); S. thermophilus LMG 18311 (conv., 8) | E. coli K-12 MG1655 (conv., 6); \[Ruminococcus\] torques ATCC 27756 (conv., 9); B. uniformis ATCC 8492 (conv., 10) |
| Factor1 | Route_4 | low | hea14_pat1 | pat1 | -0.74 | B. eggerthii DSM 20697 (traj., 1); B. uniformis ATCC 8492 (traj., 3); B. ovatus ATCC 8483 (conv., 4); \[Clostridium\] nexile DSM 1787 (conv., 5); S. thermophilus LMG 18311 (conv., 6); P. vulgatus ATCC 8482 (traj., 7) | O. sp. KLE 1745 (conv., 8); E. coli K-12 MG1655 (conv., 9) |
| Factor1 | Route_4 | low | hea25_pat1 | pat1 | -0.69 | B. eggerthii DSM 20697 (traj., 1); S. thermophilus LMG 18311 (conv., 2); B. ovatus ATCC 8483 (conv., 3); \[Clostridium\] nexile DSM 1787 (conv., 4); B. uniformis ATCC 8492 (traj., 6) | S. salivarius JIM8777 (conv., 7); O. sp. KLE 1745 (conv., 8); \[Ruminococcus\] torques ATCC 27756 (conv., 9) |
| Factor1 | Route_4 | low | hea6_pat1 | pat1 | -0.57 | B. eggerthii DSM 20697 (traj., 3); P. vulgatus ATCC 8482 (traj., 4); \[Clostridium\] nexile DSM 1787 (conv., 6); B. uniformis ATCC 8492 (traj., 8) | R. sp. 5 1 39BFAA (conv., 5); A. onderdonkii WAL 8169 (conv., 7); P. merdae ATCC 43184 (traj., 9); S. salivarius JIM8777 (conv., 10) |
| Factor1 | Route_4 | low | hea1_pat17 | pat17 | -0.55 | B. ovatus ATCC 8483 (conv., 1); S. thermophilus LMG 18311 (conv., 6) | E. coli K-12 MG1655 (traj., 2); P. merdae ATCC 43184 (traj., 4); S. salivarius JIM8777 (conv., 5); C. aerofaciens ATCC 25986 (conv., 7); B. stercoris ATCC 43183 (traj., 8); B. uniformis ATCC 8492 (conv., 9); A. rectalis M104/1 (conv., 10) |
| Factor1 | Route_6 | high | hea27_pat6 | pat6 | 7.23 | M. gnavus ATCC 29149 (traj., 1); S. salivarius JIM8777 (conv., 3); B. ovatus ATCC 8483 (conv., 4); \[Clostridium\] nexile DSM 1787 (conv., 6); S. thermophilus LMG 18311 (conv., 7); B. cellulosilyticus DSM 14838 (conv., 10) | P. merdae ATCC 43184 (traj., 2); B. fragilis 3 1 12 (conv., 5); C. aerofaciens ATCC 25986 (conv., 8); B. ovatus ATCC 8483 (traj., 9) |
| Factor1 | Route_6 | high | hea24_pat6 | pat6 | 3.95 | M. gnavus ATCC 29149 (traj., 1); \[Clostridium\] nexile DSM 1787 (conv., 2); B. cellulosilyticus DSM 14838 (conv., 3); E. coli K-12 MG1655 (conv., 5); S. salivarius JIM8777 (conv., 9) | B. stercoris ATCC 43183 (traj., 4); V. parvula (conv., 6); L. eligens ATCC 27750 (conv., 7); P. vulgatus ATCC 8482 (conv., 8); B. adolescentis ATCC 15703 (traj., 10) |
| Factor1 | Route_6 | high | hea7_pat6 | pat6 | 3.94 | M. gnavus ATCC 29149 (traj., 1); \[Clostridium\] nexile DSM 1787 (conv., 2); S. thermophilus LMG 18311 (conv., 3); S. salivarius JIM8777 (conv., 5); B. ovatus ATCC 8483 (conv., 6); B. cellulosilyticus DSM 14838 (conv., 7); E. coli K-12 MG1655 (conv., 9) | P. vulgatus ATCC 8482 (traj., 4); B. caccae ATCC 43185 (conv., 8); F. vincentii 4 1 13 (conv., 10) |
| Factor2 | Route_3 | low | hea12_pat10 | pat10 | -1.17 | A. rectalis M104/1 (traj., 1); B. uniformis ATCC 8492 (traj., 3); R. intestinalis L1-82 (traj., 4); P. dorei DSM 17855 (conv., 6) | B. bifidum PRL2010 (conv., 5); P. vulgatus ATCC 8482 (traj., 8); B. longum subsp. infantis CCUG 52486 (conv., 10) |
| Factor2 | Route_3 | low | hea8_pat10 | pat10 | -1.11 | A. rectalis M104/1 (traj., 1); B. uniformis ATCC 8492 (traj., 2); R. intestinalis L1-82 (traj., 3); P. dorei DSM 17855 (conv., 6) | F. prausnitzii SL3/3 (traj., 4); B. bifidum PRL2010 (conv., 5); B. longum subsp. infantis CCUG 52486 (conv., 8); P. succinatutens YIT 12067 (traj., 10) |
| Factor2 | Route_3 | low | hea22_pat10 | pat10 | -1.10 | A. rectalis M104/1 (traj., 1); B. uniformis ATCC 8492 (traj., 2); R. intestinalis L1-82 (traj., 4); P. dorei DSM 17855 (conv., 7) | \[Eubacterium\] siraeum DSM 15702 (traj., 3); F. prausnitzii SL3/3 (traj., 5); B. ovatus ATCC 8483 (conv., 9); C. aerofaciens ATCC 25986 (traj., 10) |
| Factor2 | Route_3 | low | hea30_pat10 | pat10 | -1.01 | A. rectalis M104/1 (traj., 1); B. uniformis ATCC 8492 (traj., 2); R. intestinalis L1-82 (traj., 4); P. dorei DSM 17855 (conv., 8) | B. bifidum PRL2010 (conv., 3); B. longum subsp. infantis CCUG 52486 (conv., 6); B. ovatus ATCC 8483 (conv., 7); B. ovatus ATCC 8483 (traj., 9); E. coli K-12 MG1655 (conv., 10) |
| Factor2 | Route_3 | low | hea16_pat10 | pat10 | -0.91 | A. rectalis M104/1 (traj., 1); B. uniformis ATCC 8492 (traj., 2); R. intestinalis L1-82 (traj., 4); P. dorei DSM 17855 (conv., 9) | H. biformis DSM 3989 (conv., 3); \[Ruminococcus\] lactaris ATCC 29176 (conv., 6); C. mitsuokai DSM 15897 (conv., 7); L. bacterium 3 1 46FAA (conv., 8); B. ovatus ATCC 8483 (traj., 10) |
| Factor2 | Route_3 | low | hea20_pat9 | pat9 | -0.89 | A. rectalis M104/1 (traj., 2); B. uniformis ATCC 8492 (traj., 3); P. dorei DSM 17855 (conv., 6) | \[Eubacterium\] siraeum DSM 15702 (traj., 5); C. eutactus ATCC 27759 (conv., 8); B. stercoris ATCC 43183 (traj., 9); P. vulgatus ATCC 8482 (traj., 10) |
| Factor2 | Route_3 | low | hea15_pat9 | pat9 | -0.78 | A. rectalis M104/1 (traj., 2); P. dorei DSM 17855 (conv., 4); R. intestinalis L1-82 (traj., 7) | C. eutactus ATCC 27759 (conv., 6); B. intestinihominis YIT 11860 (traj., 8); \[Ruminococcus\] lactaris ATCC 29176 (traj., 9); E. coli K-12 MG1655 (conv., 10) |
| Factor2 | Route_3 | low | hea10_pat13 | pat13 | -0.68 | B. uniformis ATCC 8492 (traj., 1); A. rectalis M104/1 (traj., 2); P. dorei DSM 17855 (conv., 6); R. intestinalis L1-82 (traj., 9) | B. xylanisolvens SD CC 1b (conv., 3); F. prausnitzii SL3/3 (traj., 4); E. coli K-12 MG1655 (traj., 5); P. vulgatus ATCC 8482 (traj., 8); P. massiliensis (traj., 10) |
| Factor2 | Route_3 | low | hea4_pat8 | pat8 | -0.67 | A. rectalis M104/1 (traj., 2); R. intestinalis L1-82 (traj., 6); P. dorei DSM 17855 (conv., 9) | A. communis (traj., 3); B. ovatus ATCC 8483 (conv., 4); B. stercoris ATCC 43183 (traj., 5); B. xylanisolvens SD CC 1b (conv., 7); E. coli K-12 MG1655 (conv., 8); B. ovatus ATCC 8483 (traj., 10) |
| Factor2 | Route_4 | high | hea2_pat1 | pat1 | 2.09 | B. eggerthii DSM 20697 (traj., 1); B. uniformis ATCC 8492 (traj., 3); O. sp. KLE 1745 (conv., 5); S. gordonii Challis CH1 (conv., 6); P. vulgatus ATCC 8482 (traj., 7) | P. massiliensis (traj., 8); B. finegoldii DSM 17565 (conv., 9); E. coli K-12 MG1655 (traj., 10) |
| Factor2 | Route_4 | high | hea25_pat1 | pat1 | 1.85 | B. eggerthii DSM 20697 (traj., 1); B. uniformis ATCC 8492 (traj., 3); O. sp. KLE 1745 (conv., 7); S. gordonii Challis CH1 (conv., 10) | C. comes ATCC 27758 (conv., 4); A. muciniphila ATCC BAA-835 (traj., 5); A. putredinis DSM 17216 (traj., 9) |
| Factor2 | Route_4 | high | hea19_pat1 | pat1 | 1.59 | B. eggerthii DSM 20697 (traj., 1); B. uniformis ATCC 8492 (traj., 2); P. vulgatus ATCC 8482 (traj., 7); O. sp. KLE 1745 (conv., 8) | R. sp. 5 1 39BFAA (conv., 4); B. ovatus ATCC 8483 (conv., 6); L. eligens ATCC 27750 (traj., 10) |
| Factor2 | Route_4 | high | hea14_pat1 | pat1 | 1.58 | B. eggerthii DSM 20697 (traj., 1); B. uniformis ATCC 8492 (traj., 2); O. sp. KLE 1745 (conv., 7); P. vulgatus ATCC 8482 (traj., 8); S. gordonii Challis CH1 (conv., 9) | A. putredinis DSM 17216 (traj., 3); R. bromii L2-63 (traj., 4); C. aerofaciens ATCC 25986 (traj., 5); B. intestinihominis YIT 11860 (traj., 6) |
| Factor2 | Route_4 | high | hea17_pat1 | pat1 | 1.53 | B. eggerthii DSM 20697 (traj., 1); B. uniformis ATCC 8492 (traj., 2); P. vulgatus ATCC 8482 (traj., 5); O. sp. KLE 1745 (conv., 6); S. gordonii Challis CH1 (conv., 7) | F. prausnitzii SL3/3 (traj., 3); R. sp. 5 1 39BFAA (conv., 4); B. obeum A2-162 (conv., 8) |
| Factor2 | Route_4 | high | hea9_pat1 | pat1 | 1.50 | B. eggerthii DSM 20697 (traj., 1); B. uniformis ATCC 8492 (traj., 2); P. vulgatus ATCC 8482 (traj., 4); O. sp. KLE 1745 (conv., 7); S. gordonii Challis CH1 (conv., 8) | B. cellulosilyticus DSM 14838 (traj., 3); R. bromii L2-63 (traj., 5); S. copri DSM 18205 (traj., 6); A. muciniphila ATCC BAA-835 (traj., 9) |
| Factor3 | Route_1 | low | hea29_pat8 | pat8 | -0.50 | A. rectalis M104/1 (traj., 2) | R. intestinalis L1-82 (traj., 5); A. hadrus ATCC 29173 (conv., 8) |
| Factor3 | Route_1 | low | hea23_pat11 | pat11 | -0.44 | A. rectalis M104/1 (traj., 1) | A. muciniphila ATCC BAA-835 (traj., 5); R. bromii L2-63 (conv., 7); B. faecis MAJ27 (conv., 8); B. finegoldii DSM 17565 (conv., 9); D. formicigenerans ATCC 27755 (conv., 10) |
| Factor3 | Route_1 | low | hea28_pat8 | pat8 | -0.43 | A. rectalis M104/1 (traj., 3) | P. dorei DSM 17855 (conv., 10) |
| Factor3 | Route_1 | low | hea18_pat9 | pat9 | -0.35 | A. rectalis M104/1 (traj., 1) | B. bifidum PRL2010 (conv., 7); A. muciniphila ATCC BAA-835 (conv., 8) |
| Factor3 | Route_3 | high | hea8_pat10 | pat10 | 0.85 | A. rectalis M104/1 (traj., 1); P. dorei DSM 17855 (conv., 2); R. intestinalis L1-82 (traj., 4); P. coprocola (conv., 7); R. bromii L2-63 (conv., 8) | S. copri DSM 18205 (traj., 5); \[Ruminococcus\] torques ATCC 27756 (conv., 6); F. prausnitzii SL3/3 (traj., 10) |
| Factor3 | Route_3 | high | hea22_pat10 | pat10 | 0.81 | A. rectalis M104/1 (traj., 1); P. dorei DSM 17855 (conv., 3); R. intestinalis L1-82 (traj., 4); P. coprocola (conv., 5); B. uniformis ATCC 8492 (traj., 8); R. bromii L2-63 (conv., 10) | \[Eubacterium\] siraeum DSM 15702 (traj., 2); S. copri DSM 18205 (traj., 6); F. prausnitzii SL3/3 (traj., 7); P. vulgatus ATCC 8482 (conv., 9) |
| Factor3 | Route_3 | high | hea30_pat10 | pat10 | 0.66 | A. rectalis M104/1 (traj., 1); P. dorei DSM 17855 (conv., 3); P. coprocola (conv., 4); B. uniformis ATCC 8492 (traj., 6); R. intestinalis L1-82 (traj., 7); R. bromii L2-63 (conv., 10) | O. splanchnicus (conv., 9) |
| Factor3 | Route_3 | high | hea12_pat10 | pat10 | 0.66 | A. rectalis M104/1 (traj., 1); P. dorei DSM 17855 (conv., 2); P. coprocola (conv., 5); R. intestinalis L1-82 (traj., 6); B. uniformis ATCC 8492 (traj., 7); R. bromii L2-63 (conv., 8) | P. vulgatus ATCC 8482 (conv., 4) |
| Factor3 | Route_3 | high | hea16_pat10 | pat10 | 0.48 | A. rectalis M104/1 (traj., 1); R. bromii L2-63 (conv., 3); P. dorei DSM 17855 (conv., 4); P. coprocola (conv., 5); B. uniformis ATCC 8492 (traj., 7); R. intestinalis L1-82 (traj., 8) | H. biformis DSM 3989 (conv., 2); \[Ruminococcus\] torques ATCC 27756 (conv., 6); L. bacterium 3 1 46FAA (conv., 10) |
| Factor3 | Route_4 | high | hea9_pat1 | pat1 | 1.00 | B. eggerthii DSM 20697 (traj., 1); P. dorei DSM 17855 (conv., 2); P. vulgatus ATCC 8482 (conv., 3); L. bacterium 1 1 57FAA (conv., 8); O. sp. KLE 1745 (conv., 9) | B. cellulosilyticus DSM 14838 (traj., 5); \[Eubacterium\] siraeum DSM 15702 (traj., 10) |
| Factor3 | Route_4 | high | hea17_pat1 | pat1 | 0.92 | B. eggerthii DSM 20697 (traj., 1); P. dorei DSM 17855 (conv., 3); P. vulgatus ATCC 8482 (conv., 4); L. bacterium 1 1 57FAA (conv., 6); O. sp. KLE 1745 (conv., 7) | A. communis (conv., 9); A. indistinctus YIT 12060 (conv., 10) |
| Factor3 | Route_4 | high | hea14_pat1 | pat1 | 0.85 | B. eggerthii DSM 20697 (traj., 1); P. vulgatus ATCC 8482 (conv., 2); P. dorei DSM 17855 (conv., 3); O. sp. KLE 1745 (conv., 7) | A. putredinis DSM 17216 (traj., 4); R. intestinalis L1-82 (traj., 8); B. intestinihominis YIT 11860 (traj., 9); S. sanguinis SK36 (conv., 10) |
| Factor3 | Route_4 | high | hea19_pat1 | pat1 | 0.82 | B. eggerthii DSM 20697 (traj., 1); P. vulgatus ATCC 8482 (conv., 7); L. bacterium 1 1 57FAA (conv., 8); O. sp. KLE 1745 (conv., 9) | D. formicigenerans ATCC 27755 (conv., 6); O. splanchnicus (conv., 10) |
| Factor4 | Route_1 | low | hea29_pat8 | pat8 | -0.56 | A. rectalis M104/1 (traj., 1); M. gnavus ATCC 29149 (traj., 2); P. dorei DSM 17855 (conv., 4) | P. vulgatus ATCC 8482 (conv., 3); \[Eubacterium\] siraeum DSM 15702 (traj., 5); E. coli K-12 MG1655 (conv., 6); \[Ruminococcus\] torques ATCC 27756 (conv., 8); P. massiliensis (traj., 9); S. copri DSM 18205 (traj., 10) |
| Factor4 | Route_1 | low | hea18_pat9 | pat9 | -0.49 | A. rectalis M104/1 (traj., 1); M. gnavus ATCC 29149 (traj., 3); P. dorei DSM 17855 (conv., 4); A. rectalis M104/1 (conv., 6); C. sp. ART55/1 (conv., 8); C. comes ATCC 27758 (conv., 9) | B. fragilis 3 1 12 (conv., 2); C. eutactus ATCC 27759 (conv., 5); A. muciniphila ATCC BAA-835 (conv., 7); R. bromii L2-63 (traj., 10) |
| Factor4 | Route_1 | low | hea23_pat11 | pat11 | -0.48 | A. rectalis M104/1 (traj., 1); C. sp. ART55/1 (conv., 2); A. rectalis M104/1 (conv., 4); P. dorei DSM 17855 (conv., 6); C. comes ATCC 27758 (conv., 9) | A. muciniphila ATCC BAA-835 (traj., 3); F. prausnitzii SL3/3 (traj., 5); L. eligens ATCC 27750 (conv., 7); A. finegoldii DSM 17242 (conv., 8); A. putredinis DSM 17216 (traj., 10) |
| Factor4 | Route_3 | high | hea30_pat10 | pat10 | 0.66 | A. rectalis M104/1 (traj., 1); P. coprocola (conv., 3); A. rectalis M104/1 (conv., 7); D. formicigenerans ATCC 27755 (conv., 8) | P. vulgatus ATCC 8482 (conv., 5); B. adolescentis ATCC 15703 (traj., 6); B. intestinihominis YIT 11860 (conv., 9) |
| Factor4 | Route_3 | high | hea22_pat10 | pat10 | 0.58 | A. rectalis M104/1 (traj., 1); P. coprocola (conv., 3); A. rectalis M104/1 (conv., 5) | \[Eubacterium\] siraeum DSM 15702 (traj., 2); E. coli K-12 MG1655 (traj., 7); C. eutactus ATCC 27759 (conv., 9); S. salivarius JIM8777 (conv., 10) |
| Factor4 | Route_3 | high | hea8_pat10 | pat10 | 0.50 | A. rectalis M104/1 (traj., 1); P. coprocola (conv., 3); D. formicigenerans ATCC 27755 (conv., 6); A. rectalis M104/1 (conv., 9) | P. succinatutens YIT 12067 (traj., 10) |
| Factor4 | Route_3 | high | hea16_pat10 | pat10 | 0.45 | A. rectalis M104/1 (traj., 1); D. formicigenerans ATCC 27755 (conv., 4); P. coprocola (conv., 5) | H. biformis DSM 3989 (conv., 2); F. prausnitzii SL3/3 (traj., 3); C. mitsuokai DSM 15897 (conv., 8); B. thetaiotaomicron VPI-5482 (conv., 10) |
| Factor5 | Route_3 | high | hea8_pat10 | pat10 | 0.36 | A. rectalis M104/1 (traj., 1); B. adolescentis ATCC 15703 (traj., 3); P. coprocola (conv., 4); D. invisus DSM 15470 (conv., 7) | S. copri DSM 18205 (traj., 5); \[Ruminococcus\] torques ATCC 27756 (conv., 6); P. succinatutens YIT 12067 (traj., 8); L. bacterium 3 1 46FAA (conv., 9); P. plebeius (traj., 10) |
| Factor5 | Route_3 | high | hea30_pat10 | pat10 | 0.31 | A. rectalis M104/1 (traj., 1); P. coprocola (conv., 3); P. merdae ATCC 43184 (conv., 5) | B. intestinihominis YIT 11860 (conv., 4); B. bacterium 1 1 47 (conv., 6); B. stercoris ATCC 43183 (traj., 7); P. vulgatus ATCC 8482 (conv., 8); C. aerofaciens ATCC 25986 (conv., 10) |
| Factor5 | Route_3 | high | hea22_pat10 | pat10 | 0.30 | A. rectalis M104/1 (traj., 1); B. adolescentis ATCC 15703 (traj., 3); P. coprocola (conv., 4); D. invisus DSM 15470 (conv., 5); P. merdae ATCC 43184 (conv., 9) | \[Eubacterium\] siraeum DSM 15702 (traj., 2); S. copri DSM 18205 (traj., 6); B. cellulosilyticus DSM 14838 (conv., 7); E. coli K-12 MG1655 (traj., 8); F. prausnitzii SL3/3 (traj., 10) |
| Factor5 | Route_3 | high | hea16_pat10 | pat10 | 0.27 | A. rectalis M104/1 (traj., 1); P. merdae ATCC 43184 (conv., 3); P. coprocola (conv., 4); B. adolescentis ATCC 15703 (traj., 6); D. invisus DSM 15470 (conv., 8) | H. biformis DSM 3989 (conv., 2); S. copri DSM 18205 (conv., 5); \[Ruminococcus\] torques ATCC 27756 (conv., 7); B. intestinihominis YIT 11860 (conv., 9); L. helveticus DPC 4571 (conv., 10) |
| Factor5 | Route_3 | high | hea10_pat13 | pat13 | 0.22 | A. rectalis M104/1 (traj., 2); B. adolescentis ATCC 15703 (traj., 4); P. merdae ATCC 43184 (conv., 5) | P. merdae ATCC 43184 (traj., 3); B. caccae ATCC 43185 (conv., 7); D. formicigenerans ATCC 27755 (conv., 8); B. intestinalis DSM 17393 (conv., 9); P. massiliensis (traj., 10) |
| Factor5 | Route_3 | high | hea12_pat10 | pat10 | 0.20 | A. rectalis M104/1 (traj., 1); P. coprocola (conv., 3); D. invisus DSM 15470 (conv., 4) | L. eligens ATCC 27750 (traj., 5); B. cellulosilyticus DSM 14838 (conv., 6); E. coli K-12 MG1655 (traj., 8); B. thetaiotaomicron VPI-5482 (conv., 9); \[Eubacterium\] siraeum DSM 15702 (traj., 10) |
| Factor5 | Route_4 | low | hea2_pat1 | pat1 | -0.29 | A. rectalis M104/1 (traj., 1); B. ovatus ATCC 8483 (conv., 2); B. ovatus ATCC 8483 (traj., 4); \[Clostridium\] clostridioforme CM201 (conv., 6) | E. ramulus ATCC 29099 (conv., 3); \[Ruminococcus\] torques ATCC 27756 (conv., 5); P. vulgatus ATCC 8482 (conv., 7); B. uniformis ATCC 8492 (conv., 8); S. copri DSM 18205 (traj., 10) |
| Factor5 | Route_4 | low | hea6_pat1 | pat1 | -0.22 | A. rectalis M104/1 (traj., 1); P. merdae ATCC 43184 (traj., 2); \[Clostridium\] clostridioforme CM201 (conv., 5); B. ovatus ATCC 8483 (conv., 7) | A. onderdonkii WAL 8169 (conv., 3); P. massiliensis (traj., 4); L. bacterium 1 4 56FAA (conv., 6); S. parasanguinis ATCC 903 (conv., 8); H. parainfluenzae T3T1 (conv., 9); C. fastidiosus NSB1 (conv., 10) |
| Factor5 | Route_4 | low | hea1_pat17 | pat17 | -0.19 | A. rectalis M104/1 (traj., 1); P. merdae ATCC 43184 (traj., 3); B. ovatus ATCC 8483 (conv., 5); B. ovatus ATCC 8483 (traj., 10) | E. coli K-12 MG1655 (traj., 2); P. vulgatus ATCC 8482 (traj., 4); C. aerofaciens ATCC 25986 (conv., 6); H. hathewayi 12489931 (conv., 7); P. dorei DSM 17855 (conv., 8); \[Eubacterium\] siraeum DSM 15702 (traj., 9) |

Route-core and trajectory-specific bacteria (view, rank) of each
trajectory, per strict group

``` r
write.csv(tab_eqb, paste0(OUT_PREFIX, "_equifinality_strict_bacteria_by_trajectory.csv"), row.names = FALSE)

# 2. Bacteria acting most often as trajectory-specific drivers
tab_eqb_recurrent <- eq_bact %>%
  filter(pattern == "trajectory-specific") %>%
  group_by(species, view_s) %>%
  summarise(groups       = n_distinct(paste(factor, route, end)),
            trajectories = n_distinct(sample),
            factors      = paste(sort(unique(fshort(factor))), collapse = ", "),
            best_rank    = min(rank),
            .groups = "drop") %>%
  arrange(desc(groups), best_rank)
kable(head(tab_eqb_recurrent, 15), row.names = FALSE,
      caption = "Bacteria most often trajectory-specific (number of strict groups and trajectories)")
```

| species | view_s | groups | trajectories | factors | best_rank |
|:---|:---|---:|---:|:---|---:|
| P. vulgatus ATCC 8482 | conv. | 7 | 7 | F1, F3, F4, F5 | 1 |
| \[Eubacterium\] siraeum DSM 15702 | traj. | 7 | 6 | F2, F3, F4, F5 | 2 |
| F. prausnitzii SL3/3 | traj. | 7 | 6 | F1, F2, F3, F4, F5 | 3 |
| S. copri DSM 18205 | traj. | 7 | 6 | F1, F2, F3, F4, F5 | 3 |
| E. coli K-12 MG1655 | traj. | 6 | 5 | F1, F2, F4, F5 | 2 |
| P. massiliensis | traj. | 5 | 4 | F2, F4, F5 | 4 |
| C. aerofaciens ATCC 25986 | conv. | 5 | 4 | F1, F5 | 5 |
| \[Ruminococcus\] torques ATCC 27756 | conv. | 5 | 5 | F1, F3, F4, F5 | 5 |
| B. caccae ATCC 43185 | conv. | 4 | 4 | F1, F5 | 2 |
| H. biformis DSM 3989 | conv. | 4 | 1 | F2, F3, F4, F5 | 2 |
| B. stercoris ATCC 43183 | traj. | 4 | 5 | F1, F2, F5 | 4 |
| D. formicigenerans ATCC 27755 | conv. | 4 | 4 | F1, F3, F5 | 5 |
| P. merdae ATCC 43184 | traj. | 3 | 5 | F1, F5 | 2 |
| A. muciniphila ATCC BAA-835 | traj. | 3 | 3 | F2, F3, F4 | 3 |
| A. putredinis DSM 17216 | traj. | 3 | 3 | F2, F3, F4 | 3 |

Bacteria most often trajectory-specific (number of strict groups and
trajectories)

``` r
# 3. One group as a LaTeX table
eqb_latex <- function(fc, rt, en) {
  d <- eq_bact %>% filter(factor == fc, route == rt, end == en)
  if (!nrow(d)) stop("No strict group ", fc, " / ", rt, " / ", en, ": see the list above.")
  core <- d %>% filter(pattern == "route core") %>% distinct(species, view_s)
  core_txt <- if (nrow(core)) paste(sprintf("\\textit{%s} (%s)", tex_escape(core$species), core$view_s),
                                    collapse = ", ") else "none"
  rows <- d %>%
    filter(pattern == "trajectory-specific") %>%
    group_by(sample) %>%
    slice_min(rank, n = EQB_SHOW, with_ties = FALSE) %>%   # the strongest ones
    ungroup() %>%
    arrange(desc(abs(score)), rank) %>%
    group_by(sample, attractor, score) %>%
    summarise(txt = paste(sprintf("\\textit{%s} (%s, %s; %d; %s)", tex_escape(species), view_s,
                                  tex_escape(coalesce(metabolite, "")), rank,
                                  ifelse(contrib_score < 0, sprintf("$-$%.2f", abs(contrib_score)),
                                         sprintf("+%.2f", contrib_score))),
                          collapse = "; "), .groups = "drop") %>%
    arrange(desc(abs(score)))
  # trajectories of the group without a specific bacterium still appear
  all_s <- d %>% distinct(sample, attractor, score) %>% arrange(desc(abs(score)))
  rows  <- all_s %>% left_join(rows %>% select(sample, txt), by = "sample") %>%
    mutate(txt = coalesce(txt, "--"))
  body <- sprintf("%s & %s & %.2f & %s \\\\", tex_escape(rows$sample), rows$attractor, rows$score, rows$txt)
  fc_lab <- sub("^Factor", "Factor~", fc)
  caption <- sprintf(paste0(
    "\\textbf{Bacteria behind within-route equifinality: %s, %s, %s end.} The %d trajectories of ",
    "%s at the %s end of %s (absolute score above the median). Route-core bacteria, among the ",
    "%d strongest contributors of at least two thirds of these trajectories: %s. For each ",
    "trajectory, its (at most %d strongest) trajectory-specific bacteria: among its %d strongest contributors but among ",
    "those of fewer than half of the group's trajectories, and not selected by the discriminant ",
    "analysis of routes, with the view, the metabolite through which each contributes most, its ",
    "rank among the trajectory's contributors, and its contribution in units of the score."),
    fc_lab, sub("_", "~", rt), en, nrow(rows), sub("_", "~", rt), en, fc_lab,
    EQB_TOP, core_txt, EQB_SHOW, EQB_TOP)
  c("\\begin{table*}[ht]", "\\centering", "\\footnotesize",
    sprintf("\\caption{%s}", caption),
    sprintf("\\label{tab:equifinality-bacteria-%s-%s-%s}", tolower(fc), tolower(sub("_", "", rt)), en),
    "\\begin{tabularx}{\\textwidth}{@{}l l r >{\\raggedright\\arraybackslash}X@{}}", "\\toprule",
    "Trajectory & Attractor & Score & Trajectory-specific bacteria (view, metabolite; rank; contribution) \\\\",
    "\\midrule", body, "\\bottomrule", "\\end{tabularx}", "\\end{table*}")
}

tex_eqb <- eqb_latex(EQB_FACTOR, EQB_ROUTE, EQB_END)
writeLines(tex_eqb, paste0(OUT_PREFIX, "_table_equifinality_bacteria_", EQB_FACTOR, "_", EQB_ROUTE, "_", EQB_END, ".tex"))
cat(tex_eqb, sep = "\n")
```

    \begin{table*}[ht]
    \centering
    \footnotesize
    \caption{\textbf{Bacteria behind within-route equifinality: Factor~1, Route~4, low end.} The 8 trajectories of Route~4 at the low end of Factor~1 (absolute score above the median). Route-core bacteria, among the 10 strongest contributors of at least two thirds of these trajectories: \textit{S. thermophilus LMG 18311} (conv.), \textit{B. ovatus ATCC 8483} (conv.), \textit{[Clostridium] nexile DSM 1787} (conv.), \textit{B. uniformis ATCC 8492} (traj.), \textit{P. vulgatus ATCC 8482} (traj.), \textit{B. eggerthii DSM 20697} (traj.). For each trajectory, its (at most 5 strongest) trajectory-specific bacteria: among its 10 strongest contributors but among those of fewer than half of the group's trajectories, and not selected by the discriminant analysis of routes, with the view, the metabolite through which each contributes most, its rank among the trajectory's contributors, and its contribution in units of the score.}
    \label{tab:equifinality-bacteria-factor1-route4-low}
    \begin{tabularx}{\textwidth}{@{}l l r >{\raggedright\arraybackslash}X@{}}
    \toprule
    Trajectory & Attractor & Score & Trajectory-specific bacteria (view, metabolite; rank; contribution) \\
    \midrule
    hea19\_pat1 & pat1 & -0.86 & \textit{B. xylanisolvens SD CC 1b} (conv., Ammonia; 2; $-$0.07); \textit{B. caccae ATCC 43185} (conv., D-Galactose; 3; $-$0.06); \textit{R. sp. 5 1 39BFAA} (conv., S-Adenosyl-L-homocysteine; 5; $-$0.04); \textit{S. copri DSM 18205} (traj., Ammonia; 9; $-$0.04) \\
    hea9\_pat1 & pat1 & -0.83 & \textit{S. copri DSM 18205} (traj., Ammonia; 3; $-$0.06); \textit{P. merdae ATCC 43184} (traj., Acetyl-CoA; 8; $-$0.02); \textit{E. coli K-12 MG1655} (conv., Ammonia; 9; $-$0.02) \\
    hea17\_pat1 & pat1 & -0.82 & \textit{R. sp. 5 1 39BFAA} (conv., S-Adenosyl-L-homocysteine; 7; $-$0.04); \textit{F. prausnitzii SL3/3} (traj., S-Adenosyl-L-homocysteine; 10; $-$0.03) \\
    hea2\_pat1 & pat1 & -0.79 & \textit{E. coli K-12 MG1655} (conv., Ammonia; 6; $-$0.02); \textit{[Ruminococcus] torques ATCC 27756} (conv., S-Adenosyl-L-homocysteine; 9; $-$0.02); \textit{B. uniformis ATCC 8492} (conv., S-Adenosyl-L-homocysteine; 10; $-$0.02) \\
    hea14\_pat1 & pat1 & -0.74 & \textit{O. sp. KLE 1745} (conv., S-Adenosyl-L-homocysteine; 8; $-$0.01); \textit{E. coli K-12 MG1655} (conv., Ammonia; 9; $-$0.01) \\
    hea25\_pat1 & pat1 & -0.69 & \textit{S. salivarius JIM8777} (conv., L-Glutamine; 7; $-$0.02); \textit{O. sp. KLE 1745} (conv., S-Adenosyl-L-homocysteine; 8; $-$0.01); \textit{[Ruminococcus] torques ATCC 27756} (conv., S-Adenosyl-L-homocysteine; 9; $-$0.01) \\
    hea6\_pat1 & pat1 & -0.57 & \textit{R. sp. 5 1 39BFAA} (conv., S-Adenosyl-L-homocysteine; 5; $-$0.04); \textit{A. onderdonkii WAL 8169} (conv., Reduced ferredoxin; 7; $-$0.03); \textit{P. merdae ATCC 43184} (traj., Acetyl-CoA; 9; $-$0.03); \textit{S. salivarius JIM8777} (conv., L-Glutamine; 10; $-$0.02) \\
    hea1\_pat17 & pat17 & -0.55 & \textit{E. coli K-12 MG1655} (traj., S-Adenosyl-L-homocysteine; 2; $-$0.04); \textit{P. merdae ATCC 43184} (traj., Acetyl-CoA; 4; $-$0.04); \textit{S. salivarius JIM8777} (conv., L-Glutamine; 5; $-$0.04); \textit{C. aerofaciens ATCC 25986} (conv., S-Adenosyl-L-homocysteine; 7; $-$0.02); \textit{B. stercoris ATCC 43183} (traj., S-Adenosyl-L-homocysteine; 8; $-$0.01) \\
    \bottomrule
    \end{tabularx}
    \end{table*}

``` r
EQW_TOP <- EQ_RANK_STRONG

labels_w <- strict_all %>% filter(top == EQW_TOP) %>%
  select(factor, route, end, view, taxon, pattern)
total_w  <- lapply(setNames(FACTOR_NAMES, FACTOR_NAMES), function(fc) contrib_scale(fc)$total)

eq_weight <- strict_ranks %>%
  inner_join(strict_groups %>% select(factor, route, end), by = c("factor", "route", "end")) %>%
  left_join(labels_w, by = c("factor", "route", "end", "view", "taxon")) %>%
  mutate(contrib_score = contrib * b_fac[factor],
         part = case_when(pattern == "route core"                          ~ "core",
                          pattern == "trajectory-specific" & rank <= EQW_TOP ~ "specific",
                          TRUE                                              ~ "other")) %>%
  group_by(factor, route, end, sample) %>%
  summarise(core     = sum(contrib_score[part == "core"]),
            specific = sum(contrib_score[part == "specific"]),
            .groups = "drop") %>%
  mutate(score         = factors_matrix[cbind(sample, factor)],
         reconstructed = mapply(function(f, s) total_w[[f]][[s]], factor, sample),
         other         = reconstructed - core - specific,
         dir           = sign(score),
         specific_share = pmax(dir * specific, 0) /
                          (pmax(dir * core, 0) + pmax(dir * specific, 0))) %>%
  select(factor, route, end, sample, score, reconstructed, core, specific, other, specific_share) %>%
  arrange(factor, route, end, desc(abs(score)))

kable(eq_weight, digits = 2, row.names = FALSE,
      caption = "Reconstructed score of each trajectory split into route-core, trajectory-specific and other contributions (units of the score)")
```

| factor | route | end | sample | score | reconstructed | core | specific | other | specific_share |
|:---|:---|:---|:---|---:|---:|---:|---:|---:|---:|
| Factor1 | Route_3 | low | hea30_pat10 | -0.52 | -0.46 | -0.13 | -0.09 | -0.24 | 0.42 |
| Factor1 | Route_3 | low | hea22_pat10 | -0.49 | -0.51 | -0.24 | -0.04 | -0.23 | 0.15 |
| Factor1 | Route_3 | low | hea11_pat18 | -0.48 | -0.52 | -0.18 | -0.12 | -0.22 | 0.41 |
| Factor1 | Route_4 | low | hea19_pat1 | -0.86 | -0.68 | -0.04 | -0.21 | -0.43 | 0.85 |
| Factor1 | Route_4 | low | hea9_pat1 | -0.83 | -0.89 | -0.44 | -0.10 | -0.35 | 0.19 |
| Factor1 | Route_4 | low | hea17_pat1 | -0.82 | -0.84 | -0.41 | -0.07 | -0.36 | 0.15 |
| Factor1 | Route_4 | low | hea2_pat1 | -0.79 | -0.78 | -0.36 | -0.05 | -0.37 | 0.13 |
| Factor1 | Route_4 | low | hea14_pat1 | -0.74 | -0.69 | -0.39 | -0.02 | -0.27 | 0.05 |
| Factor1 | Route_4 | low | hea25_pat1 | -0.69 | -0.62 | -0.33 | -0.04 | -0.24 | 0.11 |
| Factor1 | Route_4 | low | hea6_pat1 | -0.57 | -0.64 | -0.18 | -0.12 | -0.34 | 0.40 |
| Factor1 | Route_4 | low | hea1_pat17 | -0.55 | -0.42 | 0.01 | -0.16 | -0.26 | 1.00 |
| Factor1 | Route_6 | high | hea27_pat6 | 7.23 | 7.30 | 3.87 | 1.54 | 1.89 | 0.29 |
| Factor1 | Route_6 | high | hea24_pat6 | 3.95 | 3.32 | 2.50 | 0.41 | 0.41 | 0.14 |
| Factor1 | Route_6 | high | hea7_pat6 | 3.94 | 4.25 | 3.41 | 0.50 | 0.34 | 0.13 |
| Factor2 | Route_3 | low | hea12_pat10 | -1.17 | -1.15 | -0.60 | -0.06 | -0.49 | 0.09 |
| Factor2 | Route_3 | low | hea8_pat10 | -1.11 | -1.23 | -0.68 | -0.10 | -0.45 | 0.13 |
| Factor2 | Route_3 | low | hea22_pat10 | -1.10 | -1.20 | -0.66 | -0.12 | -0.42 | 0.15 |
| Factor2 | Route_3 | low | hea30_pat10 | -1.01 | -1.08 | -0.62 | -0.08 | -0.38 | 0.11 |
| Factor2 | Route_3 | low | hea16_pat10 | -0.91 | -0.99 | -0.55 | -0.09 | -0.34 | 0.14 |
| Factor2 | Route_3 | low | hea20_pat9 | -0.89 | -0.87 | -0.23 | -0.07 | -0.57 | 0.25 |
| Factor2 | Route_3 | low | hea15_pat9 | -0.78 | -0.64 | -0.15 | -0.05 | -0.44 | 0.27 |
| Factor2 | Route_3 | low | hea10_pat13 | -0.68 | -0.86 | -0.42 | -0.11 | -0.32 | 0.21 |
| Factor2 | Route_3 | low | hea4_pat8 | -0.67 | -0.25 | 0.06 | -0.09 | -0.22 | 1.00 |
| Factor2 | Route_4 | high | hea2_pat1 | 2.09 | 1.91 | 1.27 | 0.02 | 0.61 | 0.02 |
| Factor2 | Route_4 | high | hea25_pat1 | 1.85 | 1.60 | 1.13 | 0.06 | 0.41 | 0.05 |
| Factor2 | Route_4 | high | hea19_pat1 | 1.59 | 1.73 | 1.27 | 0.11 | 0.35 | 0.08 |
| Factor2 | Route_4 | high | hea14_pat1 | 1.58 | 1.41 | 1.29 | 0.14 | -0.02 | 0.10 |
| Factor2 | Route_4 | high | hea17_pat1 | 1.53 | 1.59 | 1.29 | 0.22 | 0.08 | 0.15 |
| Factor2 | Route_4 | high | hea9_pat1 | 1.50 | 1.35 | 1.30 | 0.08 | -0.03 | 0.06 |
| Factor3 | Route_1 | low | hea29_pat8 | -0.50 | -0.44 | -0.09 | -0.05 | -0.30 | 0.34 |
| Factor3 | Route_1 | low | hea23_pat11 | -0.44 | -0.21 | -0.10 | -0.07 | -0.04 | 0.43 |
| Factor3 | Route_1 | low | hea28_pat8 | -0.43 | -0.44 | -0.07 | -0.01 | -0.36 | 0.12 |
| Factor3 | Route_1 | low | hea18_pat9 | -0.35 | -0.45 | -0.09 | -0.04 | -0.33 | 0.28 |
| Factor3 | Route_3 | high | hea8_pat10 | 0.85 | 0.82 | 0.59 | 0.10 | 0.13 | 0.15 |
| Factor3 | Route_3 | high | hea22_pat10 | 0.81 | 0.67 | 0.55 | 0.22 | -0.10 | 0.29 |
| Factor3 | Route_3 | high | hea30_pat10 | 0.66 | 0.35 | 0.44 | 0.01 | -0.09 | 0.02 |
| Factor3 | Route_3 | high | hea12_pat10 | 0.66 | 0.54 | 0.53 | 0.04 | -0.03 | 0.07 |
| Factor3 | Route_3 | high | hea16_pat10 | 0.48 | 0.57 | 0.45 | 0.14 | -0.02 | 0.24 |
| Factor3 | Route_4 | high | hea9_pat1 | 1.00 | 0.89 | 0.70 | 0.03 | 0.15 | 0.04 |
| Factor3 | Route_4 | high | hea17_pat1 | 0.92 | 0.72 | 0.60 | 0.02 | 0.09 | 0.04 |
| Factor3 | Route_4 | high | hea14_pat1 | 0.85 | 0.63 | 0.59 | 0.06 | -0.02 | 0.10 |
| Factor3 | Route_4 | high | hea19_pat1 | 0.82 | 0.95 | 0.49 | 0.04 | 0.42 | 0.07 |
| Factor4 | Route_1 | low | hea29_pat8 | -0.56 | -0.20 | -0.18 | -0.09 | 0.07 | 0.33 |
| Factor4 | Route_1 | low | hea18_pat9 | -0.49 | -0.57 | -0.28 | -0.18 | -0.10 | 0.40 |
| Factor4 | Route_1 | low | hea23_pat11 | -0.48 | -0.45 | -0.29 | -0.09 | -0.07 | 0.25 |
| Factor4 | Route_3 | high | hea30_pat10 | 0.66 | 0.58 | 0.47 | 0.06 | 0.06 | 0.11 |
| Factor4 | Route_3 | high | hea22_pat10 | 0.58 | 0.43 | 0.47 | 0.08 | -0.12 | 0.14 |
| Factor4 | Route_3 | high | hea8_pat10 | 0.50 | 0.47 | 0.47 | 0.01 | -0.01 | 0.02 |
| Factor4 | Route_3 | high | hea16_pat10 | 0.45 | 0.52 | 0.36 | 0.17 | -0.01 | 0.32 |
| Factor5 | Route_3 | high | hea8_pat10 | 0.36 | 0.42 | 0.33 | 0.05 | 0.04 | 0.12 |
| Factor5 | Route_3 | high | hea30_pat10 | 0.31 | 0.29 | 0.25 | 0.03 | 0.01 | 0.10 |
| Factor5 | Route_3 | high | hea22_pat10 | 0.30 | 0.39 | 0.34 | 0.06 | -0.01 | 0.16 |
| Factor5 | Route_3 | high | hea16_pat10 | 0.27 | 0.33 | 0.27 | 0.07 | -0.01 | 0.20 |
| Factor5 | Route_3 | high | hea10_pat13 | 0.22 | 0.08 | 0.08 | 0.05 | -0.05 | 0.37 |
| Factor5 | Route_3 | high | hea12_pat10 | 0.20 | 0.24 | 0.24 | 0.03 | -0.03 | 0.10 |
| Factor5 | Route_4 | low | hea2_pat1 | -0.29 | -0.36 | -0.33 | -0.03 | 0.00 | 0.09 |
| Factor5 | Route_4 | low | hea6_pat1 | -0.22 | -0.12 | -0.21 | -0.04 | 0.13 | 0.16 |
| Factor5 | Route_4 | low | hea1_pat17 | -0.19 | -0.17 | -0.13 | -0.13 | 0.09 | 0.50 |

Reconstructed score of each trajectory split into route-core,
trajectory-specific and other contributions (units of the score)

``` r
# Per group: how much of the shared + specific contribution is the trajectories' own
tab_weight_group <- eq_weight %>%
  group_by(factor, route, end) %>%
  summarise(n_traj               = n(),
            median_specific_share = median(specific_share, na.rm = TRUE),
            min_specific_share    = min(specific_share, na.rm = TRUE),
            max_specific_share    = max(specific_share, na.rm = TRUE),
            .groups = "drop") %>%
  arrange(desc(median_specific_share))
kable(tab_weight_group, digits = 2, row.names = FALSE,
      caption = "Share of the trajectories' own (trajectory-specific) bacteria in the shared + specific contribution, per strict group (highest first)")
```

| factor | route | end | n_traj | median_specific_share | min_specific_share | max_specific_share |
|:---|:---|:---|---:|---:|---:|---:|
| Factor1 | Route_3 | low | 3 | 0.41 | 0.15 | 0.42 |
| Factor4 | Route_1 | low | 3 | 0.33 | 0.25 | 0.40 |
| Factor3 | Route_1 | low | 4 | 0.31 | 0.12 | 0.43 |
| Factor1 | Route_4 | low | 8 | 0.17 | 0.05 | 1.00 |
| Factor5 | Route_4 | low | 3 | 0.16 | 0.09 | 0.50 |
| Factor2 | Route_3 | low | 9 | 0.15 | 0.09 | 1.00 |
| Factor3 | Route_3 | high | 5 | 0.15 | 0.02 | 0.29 |
| Factor1 | Route_6 | high | 3 | 0.14 | 0.13 | 0.29 |
| Factor5 | Route_3 | high | 6 | 0.14 | 0.10 | 0.37 |
| Factor4 | Route_3 | high | 4 | 0.12 | 0.02 | 0.32 |
| Factor2 | Route_4 | high | 6 | 0.07 | 0.02 | 0.15 |
| Factor3 | Route_4 | high | 4 | 0.06 | 0.04 | 0.10 |

Share of the trajectories’ own (trajectory-specific) bacteria in the
shared + specific contribution, per strict group (highest first)

``` r
write.csv(eq_weight, paste0(OUT_PREFIX, "_equifinality_strict_weight.csv"), row.names = FALSE)

# Across all strict groups: the own-bacteria share (reported in the manuscript)
own <- eq_weight$specific_share
cat(sprintf("Own-bacteria share over %d trajectory x factor cases: median %.2f (IQR %.2f-%.2f); %d cases >= 0.40\n",
            sum(!is.na(own)), median(own, na.rm = TRUE), quantile(own, 0.25, na.rm = TRUE),
            quantile(own, 0.75, na.rm = TRUE), sum(own >= 0.4, na.rm = TRUE)))
```

    Own-bacteria share over 58 trajectory x factor cases: median 0.15 (IQR 0.10-0.28); 7 cases >= 0.40

The pair shown in the manuscript: a typical pat1 trajectory of Route 4
and hea19_pat1, which reaches the same position on Factor 1 almost
without the route’s core bacteria.

``` r
EQP_FACTOR <- "Factor1"; EQP_ROUTE <- "Route_4"; EQP_END <- "low"
EQP_TYPICAL   <- "hea9_pat1"     # a typical member of the group
EQP_EXCEPTION <- "hea19_pat1"    # same position, without the route's core

pair <- eq_weight %>%
  filter(factor == EQP_FACTOR, route == EQP_ROUTE, end == EQP_END,
         sample %in% c(EQP_TYPICAL, EQP_EXCEPTION))
stopifnot(nrow(pair) == 2)
pair <- pair[match(c(EQP_TYPICAL, EQP_EXCEPTION), pair$sample), ]

core <- eq_bact %>%
  filter(factor == EQP_FACTOR, route == EQP_ROUTE, end == EQP_END, pattern == "route core") %>%
  distinct(species, view_s)
own3 <- eq_bact %>%
  filter(factor == EQP_FACTOR, route == EQP_ROUTE, end == EQP_END, sample == EQP_EXCEPTION,
         pattern == "trajectory-specific") %>%
  slice_min(rank, n = 3, with_ties = FALSE)
it  <- function(x) paste(sprintf("\\textit{%s}", tex_escape(x)), collapse = ", ")
num <- function(x) ifelse(x < 0, sprintf("$-%.2f$", abs(x)), sprintf("$%.2f$", x))
attr_of <- sub("^hea\\d+_", "", EQP_TYPICAL)

tex_pair <- c(
  "\\begin{table}",
  sprintf(paste0("\\caption{\\label{tab:equifinality-hea19}\\textbf{Same position, different bacteria within a ",
                 "route.} Two trajectories of %s landing on attractor %s, at the %s end of %s: their ",
                 "reconstructed scores split into the contribution of the route-core bacteria of the group ",
                 "(%s), of each trajectory's own (trajectory-specific) bacteria, and of all other bacteria, ",
                 "in units of the score. %s's own bacteria are mainly %s.}"),
          sub("_", "~", EQP_ROUTE), attr_of, EQP_END, sub("^Factor", "Factor~", EQP_FACTOR),
          paste(sprintf("%s, %s", it(core$species), core$view_s), collapse = "; "),
          tex_escape(EQP_EXCEPTION), it(own3$species)),
  "\\centering", "\\footnotesize", "\\begin{tabular}{lrr}", "\\toprule",
  sprintf(" & %s (typical) & %s \\\\", tex_escape(EQP_TYPICAL), tex_escape(EQP_EXCEPTION)),
  "\\midrule",
  sprintf("Route-core bacteria & %s & %s \\\\", num(pair$core[1]), num(pair$core[2])),
  sprintf("Own bacteria & %s & %s \\\\", num(pair$specific[1]), num(pair$specific[2])),
  sprintf("All other bacteria & %s & %s \\\\", num(pair$other[1]), num(pair$other[2])),
  "\\midrule",
  sprintf("Sum (reconstructed score) & %s & %s \\\\", num(pair$reconstructed[1]), num(pair$reconstructed[2])),
  sprintf("%s score & %s & %s \\\\", sub("^Factor", "Factor~", EQP_FACTOR), num(pair$score[1]), num(pair$score[2])),
  "\\bottomrule", "\\end{tabular}", "\\end{table}")
writeLines(tex_pair, paste0(OUT_PREFIX, "_table_equifinality_", EQP_EXCEPTION, ".tex"))
cat(tex_pair, sep = "\n")
```

    \begin{table}
    \caption{\label{tab:equifinality-hea19}\textbf{Same position, different bacteria within a route.} Two trajectories of Route~4 landing on attractor pat1, at the low end of Factor~1: their reconstructed scores split into the contribution of the route-core bacteria of the group (\textit{S. thermophilus LMG 18311}, \textit{B. ovatus ATCC 8483}, \textit{[Clostridium] nexile DSM 1787}, \textit{B. uniformis ATCC 8492}, \textit{P. vulgatus ATCC 8482}, \textit{B. eggerthii DSM 20697}, conv.; \textit{S. thermophilus LMG 18311}, \textit{B. ovatus ATCC 8483}, \textit{[Clostridium] nexile DSM 1787}, \textit{B. uniformis ATCC 8492}, \textit{P. vulgatus ATCC 8482}, \textit{B. eggerthii DSM 20697}, conv.; \textit{S. thermophilus LMG 18311}, \textit{B. ovatus ATCC 8483}, \textit{[Clostridium] nexile DSM 1787}, \textit{B. uniformis ATCC 8492}, \textit{P. vulgatus ATCC 8482}, \textit{B. eggerthii DSM 20697}, conv.; \textit{S. thermophilus LMG 18311}, \textit{B. ovatus ATCC 8483}, \textit{[Clostridium] nexile DSM 1787}, \textit{B. uniformis ATCC 8492}, \textit{P. vulgatus ATCC 8482}, \textit{B. eggerthii DSM 20697}, traj.; \textit{S. thermophilus LMG 18311}, \textit{B. ovatus ATCC 8483}, \textit{[Clostridium] nexile DSM 1787}, \textit{B. uniformis ATCC 8492}, \textit{P. vulgatus ATCC 8482}, \textit{B. eggerthii DSM 20697}, traj.; \textit{S. thermophilus LMG 18311}, \textit{B. ovatus ATCC 8483}, \textit{[Clostridium] nexile DSM 1787}, \textit{B. uniformis ATCC 8492}, \textit{P. vulgatus ATCC 8482}, \textit{B. eggerthii DSM 20697}, traj.), of each trajectory's own (trajectory-specific) bacteria, and of all other bacteria, in units of the score. hea19\_pat1's own bacteria are mainly \textit{B. xylanisolvens SD CC 1b}, \textit{B. caccae ATCC 43185}, \textit{R. sp. 5 1 39BFAA}.}
    \centering
    \footnotesize
    \begin{tabular}{lrr}
    \toprule
     & hea9\_pat1 (typical) & hea19\_pat1 \\
    \midrule
    Route-core bacteria & $-0.44$ & $-0.04$ \\
    Own bacteria & $-0.10$ & $-0.21$ \\
    All other bacteria & $-0.35$ & $-0.43$ \\
    \midrule
    Sum (reconstructed score) & $-0.89$ & $-0.68$ \\
    Factor~1 score & $-0.83$ & $-0.86$ \\
    \bottomrule
    \end{tabular}
    \end{table}

# Interpretation

- **Factors.** Factors 1 and 2 are largely determined by the attractor
  (adjusted R² ≈ 0.8–0.9): they describe where a trajectory goes.
  Factors 4 and 5 are not explained by the attractor beyond chance and
  are led by *A. rectalis*: they describe how far each healthy
  individual starts from its attractor.
- **Routes** group trajectories with similar factor profiles; their
  composition in attractors shows how far a route reflects a
  destination.
- **Equifinality across routes** is strong: trajectories at the same end
  of a factor share a minority of their top bacteria (Factor 4: three
  trajectories, three attractors, almost no shared bacteria).
- **Within routes**, trajectories at the same position mostly share a
  core of bacteria (own bacteria: median about 15 % of the core + own
  contribution). Equifinality appears in specific trajectories, such as
  hea19_pat1, or trajectories landing on another attractor than the rest
  of their route.
- All results are model-based (metabolic potential estimated by the
  deconvolution, 32 trajectories) and descriptive.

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
     [1] tidyselect_1.2.1      farver_2.1.2          filelock_1.0.3       
     [4] S7_0.2.2              fastmap_1.2.0         digest_0.6.39        
     [7] lifecycle_1.0.5       magrittr_2.0.5        compiler_4.6.2       
    [10] rlang_1.3.0           tools_4.6.2           igraph_2.3.3         
    [13] yaml_2.3.12           corrplot_0.95         labeling_0.4.3       
    [16] askpass_1.2.1         S4Arrays_1.13.0       rARPACK_0.11-0       
    [19] bit_4.6.0             reticulate_1.46.0     DelayedArray_0.39.3  
    [22] plyr_1.8.9            abind_1.4-8           BiocParallel_1.47.0  
    [25] HDF5Array_1.41.0      Rtsne_0.17            withr_3.0.3          
    [28] purrr_1.2.2           BiocGenerics_0.59.10  stats4_4.6.2         
    [31] colorspace_2.1-3      Rhdf5lib_2.1.0        scales_1.4.0         
    [34] iterators_1.0.14      cli_3.6.6             ellipse_0.5.0        
    [37] rmarkdown_2.31        crayon_1.5.3          generics_0.1.4       
    [40] otel_0.2.0            rstudioapi_0.19.0     RSpectra_0.16-2      
    [43] tzdb_0.5.0            reshape2_1.4.5        rjson_0.2.23         
    [46] rhdf5_2.57.3          stringr_1.6.0         parallel_4.6.2       
    [49] XVector_0.53.0        matrixStats_1.5.0     basilisk_1.25.0      
    [52] vctrs_0.7.3           Matrix_1.7-6          jsonlite_2.0.0       
    [55] dir.expiry_1.21.0     hms_1.1.4             IRanges_2.47.2       
    [58] GetoptLong_1.1.1      S4Vectors_0.51.6      bit64_4.8.2          
    [61] clue_0.3-68           h5mread_1.5.0         foreach_1.5.2        
    [64] glue_1.8.1            codetools_0.2-20      cowplot_1.2.0        
    [67] uwot_0.2.4            shape_1.4.6.1         stringi_1.8.7        
    [70] gtable_0.3.6          pillar_1.11.1         htmltools_0.5.9      
    [73] rhdf5filters_1.25.3   openssl_2.4.2         R6_2.6.1             
    [76] doParallel_1.0.17     vroom_1.7.1           evaluate_1.0.5       
    [79] png_0.1-9             pheatmap_1.0.13       corpcor_1.6.10       
    [82] Rcpp_1.1.2            gridExtra_2.3.1       SparseArray_1.13.2   
    [85] xfun_0.60             MatrixGenerics_1.25.0 forcats_1.0.1        
    [88] pkgconfig_2.0.3       GlobalOptions_0.1.4  

# References

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-argelaguet2018" class="csl-entry">

<span class="nocase">Argelaguet, Ricard et al.</span> 2018. “Multi-Omics
Factor Analysis.” *Molecular Systems Biology* 14 (8): e8124.

</div>

</div>
