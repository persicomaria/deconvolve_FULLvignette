# Cohort Level: multi omics factors analysis


- [Purpose](#purpose)
- [Workflow overview](#workflow-overview)
- [Inputs](#inputs)
- [Outputs](#outputs)
- [Assumptions](#assumptions)
- [Methodological decisions](#methodological-decisions)
  - [From three trajectory snapshots to four non-redundant “delta”
    views](#from-three-trajectory-snapshots-to-four-non-redundant-delta-views)
  - [Why the raw `Ref` view is never modelled
    directly](#why-the-raw-ref-view-is-never-modelled-directly)
  - [Option A vs. Option B: two candidate delta schemes, and how the
    choice is
    validated](#option-a-vs-option-b-two-candidate-delta-schemes-and-how-the-choice-is-validated)
  - [Number of factors, seed, and
    reproducibility](#number-of-factors-seed-and-reproducibility)
  - [Combining continuous and categorical variables in one association
    heatmap](#combining-continuous-and-categorical-variables-in-one-association-heatmap)
  - [UMAP neighbourhood size tuned for a small
    cohort](#umap-neighbourhood-size-tuned-for-a-small-cohort)
  - [Manual selection of the “top drivers”
    factor](#manual-selection-of-the-top-drivers-factor)
- [Main functions](#main-functions)
- [Example](#example)
- [Interpretation](#interpretation)
- [Appendix](#appendix)
- [References](#references)

# Purpose

> **Objective.**
>
> This workflow operates at cohort level; it has been developed with the
> aim to integrate the trajectory information produced by the
> deconvolution pipeline (`dcvltn`) for the microbiome and the estimated
> metabolome into a single joint latent-factor model, using Multi-Omics
> Factor Analysis (MOFA2, Argelaguet et al. 2018). Rather than analysing
> one healthy/CRC pair at a time, it treats the full cohort of 32
> healthy–patient pairs as samples and asks which latent axes of joint
> variation are shared across the microbiome and metabolome, and whether
> those axes align with clinically meaningful metadata (age, gender, CRC
> stage, prediction error).
>
> The core methodological move is to turn the three trajectory snapshots
> available for each omic (microbiome and metabolome `Start`,microbiome
> and metabolome `Hat`,microbiome and metabolome `Ref`) into two
> non-redundant deltas per omic — a *Prediction* delta (`Start` vs
> `Hat`: how far the algorithm moved the community from its starting
> point) and an *Error* delta (`Hat` vs `Ref`: how far the estimate
> still is from the true reference) — and feed these four resulting
> views into MOFA2. Some of the questions this workflow can address
> within the deconvolution pipeline are:
>
> - Which latent factors are driven mainly by prediction error rather
>   than by patient demographics (clinical metadata publicly available)?
> - Do the microbiome and metabolome error deltas share a common latent
>   factor (a cross-omics “error bridge”), or do they vary independently
>   of one another?
> - Which individual bacterial/metabolite features load most strongly on
>   an error-associated factor, and in which direction (protective
>   vs. counteracting)?

# Workflow overview

``` mermaid
flowchart TD
    A["Collect trajectory data from dcvltn result"]
    B["Feature engineering (optional)"]
    C["View construction"]
    D["MOFA model selection\nNumber of factors"]
    E["Post-hoc analyses"]
    F["Visualization"]
    G["PDF and/or PNG files"]

    A --> B
    B --> C
    C --> D
    D --> E
    E --> F
    F --> G

    G --> H{"Biological interpretation"}

    H --> I["Latent factors interpretable?"]
    H --> L["Correlations with metadata?"]
    H --> M["Loadings support a biological narrative?"]
```

# Inputs

| Input | File / object | Description |
|----|----|----|
| `indiStringPairs` | `indiStringPairs.rda` | Character vector of healthy–patient pair IDs, format `"heaN_patM"` (e.g. `"hea1_pat17"`); defines the 32 cohort samples and their column order across all matrices and metadata. |
| `pred_err_df_closest` | `pred_err_df_closest.rda` | Per-pair “closest match” prediction-error table underlying `pred_err_matrix`; loaded upstream of the metadata-building step. |
| `wirbel_meta_public` | `wirbel_meta_public.rda` | Publicly-shared Wirbel et al. cohort metadata (clinical/demographic variables) — the same information later re-read from `wirbel_meta.csv` by `build_mofa_metadata_optimal_trajectories()`. |
| `mfa_input` | `mfa_input.rda` | Samples × features matrix combining the Microbiome (951 features) and Metabolites (258 features) blocks, produced by an upstream MFA step; the direct input to `reshape_mfa_to_mofa2()`. |
| `pred_err_matrix` | `pred_err_matrix.rda` | 54×54 numeric matrix of prediction errors (healthy individual × CRC patient); passed to `build_mofa_metadata_optimal_trajectories()` to derive `pred_err`/`high_pred_err` per pair. |
| `wirbel_meta.csv` | CSV file | Wirbel cohort metadata (`ajcc`, `tnm`, `age`, `age_category`, `gender`, `BMI`, …), read directly by `build_mofa_metadata_optimal_trajectories()`. |
| `semantic_integrated_model` | `semantic_integrated_model.rda` | The trained MOFA2 model (`run_mofa()` output), saved once after training and reloaded in the post-hoc analysis chunks. |
| `mofa_OptionA_4vDeltaDiffMat_5fctrs` | `mofa_OptionA_4vDeltaDiffMat_5fctrs.rda` | Pre-trained MOFA2 model (4 views, 5 factors) for the case-centric “Option A” delta scheme (`Start − Ref` + `Hat − Ref`); one of the two models compared by `compare_and_decide()`. |
| `mofa_OptionB_4vDeltaDiffMat_5fctrs` | `mofa_OptionB_4vDeltaDiffMat_5fctrs.rda` | Pre-trained MOFA2 model (4 views, 5 factors) for the algorithm-centric “Option B” delta scheme (`Start − Hat` + `Hat − Ref`); the other model compared by `compare_and_decide()`. |
| `mofa2_data_semantic_6viewsPairOfMatDiff` | `DeltaOfOmics_6matDiff2MOFA_cole_ClosestPairs.rda` | A saved snapshot of the 6 pairwise-difference matrices (same object produced earlier in this workflow by taking all pairwise differences within the microbiome and metabolite triplets), reloaded here so the Option A/B comparison chunk is runnable independently of the earlier chunks in the same session. |
| `PROJECT_ROOT`, `SRC_DIR`, `DATA_DIR`, `DOCS_DIR`, `FIG_DIR` | R character scalars (paths) | Repository root, `src/`, `DataRR/`, Quarto staging and figures directories used to resolve all file paths in this workflow. |

# Outputs

| Output | Type | Description |
|----|----|----|
| `mofa2_data` | list of 2 matrices (features × samples) | `Microbiome`/`Metabolites` views produced by `reshape_mfa_to_mofa2()` from `mfa_input`. |
| `mofa2_data_semantic_6views` | list of 6 matrices | `Microbiome_{Start,Hat,Ref}` and `Metabolites_{dstart,dhat,dref}` sub-views produced by `split_by_meaning()`, via feature-name prefix matching. |
| `mofa2_data_semantic_6viewsPairOfMatDiff` | list of 6 matrices | All pairwise differences within the microbiome triplet and within the metabolite triplet (`wstart_what`, `wstart_wref`, `what_wref`, `dstart_dhat`, `dstart_dref`, `dhat_dref`). |
| `semantic_4viewsOptionB` | list of 4 matrices | The 4 non-redundant “delta” views (`Microbiome_Prediction`, `Microbiome_Error`, `Metabolite_Prediction`, `Metabolite_Error`) selected from the 6 pairwise differences; the direct input to `create_mofa()`. |
| `semantic_integrated_model` | MOFA object (`.rda`/`.hdf5`) | Trained MOFA2 model (5 factors), from `run_mofa()`. |
| `metadata` / `metadata_aligned` | data.frame (32 rows) | Per-pair metadata from `build_mofa_metadata_optimal_trajectories()`, aligned to the row order of the MOFA factor matrix (`Z_matrix`). |
| `assoc_matrix` | numeric matrix (factors × 6 metadata variables) | Factor–metadata association matrix (Pearson *r* for continuous variables, a signed Kruskal–Wallis-based proxy for categorical ones), rendered as a `ComplexHeatmap`. |
| UMAP stratification plots | figure (PNG) | 2-D UMAP projection of `Z_matrix`, coloured/sized/shaped by CRC stage, prediction error, and gender. |
| `df_drivers` bar plot | figure (PNG) | Top-15 loading features (by absolute weight) for a chosen factor, split by view (e.g. Microbiome Trajectory vs. Metabolite Error). |
| `get_variance_explained(semantic_integrated_model)` | list (`r2_total`, `r2_per_factor`) | Per-view and per-factor variance-explained decomposition, used to interpret which omics/deltas each factor captures. |
| `semantic_4viewsOptionA`, `semantic_4viewsOptionB` | list of 4 matrices each | The case-centric (Option A) and algorithm-centric (Option B) 4-view constructions, built from the reloaded 6 pairwise-difference matrices; direct inputs to `create_mofa()`. |
| `mofa_OptionA_4vDeltaDiffMat_5fctrs`, `mofa_OptionB_4vDeltaDiffMat_5fctrs` | MOFA objects (`.hdf5`) | Freshly trained (5-factor) MOFA2 models for Option A and Option B, trained with identical hyperparameters (seed 42, 1000 iterations) for a fair head-to-head comparison. |
| `final_verdict` | list (`comparison`, `recommendation`, `primary_recommendation`, `explanation`, …) | Output of `compare_and_decide()`: a 2-row diagnostic data.frame plus the primary and composite-score recommendations (Option A vs. B) and a human-readable explanation string. |

# Assumptions

> [!NOTE]
>
> > \[!NOTE\]
> >
> > - `indiStringPairs`, `pred_err_df_closest`/`pred_err_matrix`, and
> >   `wirbel_meta_public`/`wirbel_meta.csv` are already available as
> >   `.rda`/`.csv` files under `DATA_DIR`, consistent with the 32-pair
> >   cohort.
> > - `mfa_input` has already been computed by an upstream MFA step,
> >   with `ncol(mfa_input) == 951 + 258` and row/column naming
> >   consistent with `group_sizes`/`group_names` as passed to
> >   `reshape_mfa_to_mofa2()`.
> > - Feature names in `mofa2_data$Microbiome`/`$Metabolites` carry the
> >   `Start_`/`Hat_`/`Ref_` and `dstart_`/`dhat_`/`dref_` prefixes
> >   expected by `split_by_meaning()`.
> > - Sample IDs follow the `"heaN_patM"` convention consistently across
> >   `mfa_input`, `indiStringPairs`, and the Wirbel metadata, so that
> >   `metadata_aligned <- metadata[rownames(Z_matrix), ]` performs a
> >   valid alignment.
> > - The required packages (`MOFA2`, `ggplot2`, `dplyr`,
> >   `ComplexHeatmap`, `circlize`, `RColorBrewer`, `tibble`, `tidyr`,
> >   `purrr`, `readr`, `stringr`, `umap`, `cluster`, `conflicted`) are
> >   installed.
> > - `mofa_OptionA_4vDeltaDiffMat_5fctrs.rda`,
> >   `mofa_OptionB_4vDeltaDiffMat_5fctrs.rda`, and
> >   `DeltaOfOmics_6matDiff2MOFA_cole_ClosestPairs.rda` already exist
> >   under `DATA_DIR` before the Option A/B comparison chunk runs (the
> >   models are trained inline in that chunk, but the reloaded 6
> >   pairwise-difference matrices are not recomputed from scratch
> >   there).
> > - `conflicts_prefer(stats::cor)` assumes some other attached package
> >   in the user’s session also defines a `cor()`; this line is a no-op
> >   if not, but is kept so the workflow behaves consistently
> >   regardless of what else is loaded.

# Methodological decisions

## From three trajectory snapshots to four non-redundant “delta” views

For each omic, `split_by_meaning()` yields three raw snapshots (`Start`,
`Hat`, `Ref` for the microbiome; `dstart`, `dhat`, `dref` for the
metabolome). Taking all pairwise differences within each triplet
(`combn(., 2)`) produces 6 candidate views, but only 4 are kept for
`create_mofa()`:

- **`Microbiome_Prediction`** = `Start − Hat` — how far the algorithm
  moved the microbial community away from its starting point.
- **`Microbiome_Error`** = `Hat − Ref` — how far the estimated community
  still is from the true reference community.
- **`Metabolite_Prediction`** = `dstart − dhat` — the analogous
  prediction delta on the metabolite side.
- **`Metabolite_Error`** = `dhat − dref` — the analogous error delta on
  the metabolite side.

The remaining two pairwise differences (`Start − Ref` / `dstart − dref`)
are deliberately dropped: since
`Start − Ref = (Start − Hat) + (Hat − Ref)`, this third delta is a
linear combination of the two that are kept, and would only add
redundant variance for MOFA2 to reconcile across views rather than any
new information — hence “OptionB” (4 non-redundant semantic views)
rather than the full 6.

## Why the raw `Ref` view is never modelled directly

The `Ref` (and `dref`) snapshots are never passed to `create_mofa()` on
their own, only inside differences. The reference community/metabolic
state is a large, largely sample-invariant target profile; used as a
standalone view it would dominate the variance decomposition and absorb
factors that should instead be capturing the more subtle,
sample-specific prediction and error signal that this workflow is
actually interested in. Restricting `Ref`/`dref` to appear only inside
deltas keeps the model focused on *how each sample’s trajectory
differs*, not on the shared endpoint itself.

## Option A vs. Option B: two candidate delta schemes, and how the choice is validated

The `Microbiome_Prediction`/`Metabolite_Prediction` views described
above are only one of two plausible ways to pair a “prediction” delta
with the `Error` delta (`Hat − Ref`), since any two of the three
pairwise differences among `{Start, Hat, Ref}` determine the third:

- **Option A** pairs `Start − Ref` (“how far the community had to travel
  in total, regardless of what the algorithm actually did — a proxy for
  case difficulty”) with `Hat − Ref` (“how far short of the reference
  the estimate landed”).
- **Option B** (used throughout the rest of this workflow) instead pairs
  `Start − Hat` (“how far the algorithm actually moved the community”)
  with the same `Hat − Ref` error term.

This is not a stylistic choice: Option A’s prediction view is
case-centric (what MOFA sees is the intrinsic gap between a patient’s
starting point and the reference, independent of the algorithm’s
behaviour), while Option B’s is algorithm-centric (what MOFA sees is the
algorithm’s own trajectory). Choosing between them changes what a factor
loading on the “prediction” view would mean biologically, so the
decision is validated quantitatively rather than by intuition alone,
using `compare_and_decide()` (`src/compare_and_decide_v3.R`) to train
both schemes as separately trained 4-view, 5-factor MOFA models and run
them through a shared diagnostic battery: total variance explained,
off-diagonal factor–factor correlation (a penalty for non-orthogonal,
redundant factors), the largest pairwise correlation between per-factor
R² across all view pairs (a penalty for any two views being so aligned
that MOFA cannot meaningfully separate them), a hierarchical-clustering
silhouette score on the factor matrix, and the fraction of factors that
are “weak” (R² \< 0.01) in every view. These are combined two ways: a
primary verdict from R² and factor-correlation rank alone, and a
weighted composite score (R² 40%, max factor-correlation 30%, view
redundancy 15%, silhouette 10%, weak-factor fraction 5%).

Only two schemes are ever compared (Option A vs. Option B) — a third
“Option C” scheme was deliberately not introduced, to keep the
comparison simple for downstream users of this workflow, who are free to
name their own two candidate `.rda` objects “Option A” and “Option B” as
they see fit; the labels are not tied to a fixed formula.

## Number of factors, seed, and reproducibility

`model_opts$num_factors <- 5` is a deliberate, fixed choice for this
cohort size (32 samples); `train_opts$seed <- 42` and
`train_opts$maxiter <- 1000` are set explicitly so that the reported
factor structure and downstream interpretation are reproducible run to
run, rather than depending on MOFA2’s default stochastic initialization.
We have explored systematically other factor number and seeds but we
have decided to not include these preliminary experiments to avoid to
inflate this document. The script used to sistematically explore seeds
and factor number combinations is part of the Appendix to this workflow.

## Combining continuous and categorical variables in one association heatmap

`assoc_matrix` mixes two different statistics on a single colour scale
so that continuous and categorical metadata can be read off the same
heatmap:

- For continuous variables (`pred_err`, `stage_num`, `age`, `BMI`), each
  cell is a Pearson correlation between the factor’s sample scores and
  the variable.
- For categorical variables (`gender`, `high_pred_err`), a
  Kruskal–Wallis test is run instead (since Pearson correlation is not
  defined for a factor), and its test statistic is converted into a
  Kruskal–Wallis-based effect-size proxy on the same (\[-1, 1\]) scale.
  Because the Kruskal–Wallis statistic itself is non-directional, the
  sign is added manually from the direction of the group-mean
  difference, so that the heatmap’s diverging colour scale (blue/red)
  remains meaningful for categorical variables too, not just continuous
  ones.

## UMAP neighbourhood size tuned for a small cohort

`umap_config$n_neighbors` is lowered from the package default to `10`
specifically because the cohort has only 32 samples; a larger
neighbourhood size would force UMAP to treat most of the cohort as
“local” to every point, collapsing the very stratification (by CRC stage
/ prediction error) this plot is meant to reveal.

## Manual selection of the “top drivers” factor

`target_factor` (used for the loadings bar plot) is set by hand after
visually inspecting `assoc_matrix` and `get_variance_explained()` for
the factor most associated with prediction error — it is not chosen
programmatically. This is a deliberate, human-in-the-loop step: the
association heatmap and variance-explained tables are diagnostic, and
the analyst picks which factor’s biology is worth drilling into for a
given research question, rather than the pipeline auto-selecting “the
most significant” factor by some single statistic.

# Main functions

| Function / source | Role |
|----|----|
| `reshape_mfa_to_mofa2()` — `src/reshape_mfa_to_mofa2.R` | Splits a single samples × (951+258) MFA matrix into a named list of `[features × samples]` view matrices (`Microbiome`, `Metabolites`), according to `group_sizes`/`group_names`, in the shape MOFA2 expects (features as rows, samples as columns). |
| `split_by_meaning()` — `src/split_by_meaning.R` | Further splits the `Microbiome`/`Metabolites` matrices into finer sub-views by matching feature-name prefixes (`Start`/`Hat`/`Ref` for microbiome, `dstart`/`dhat`/`dref` for metabolites), producing the 6 semantic views from which the pairwise “delta” views are later derived. |
| `build_mofa_metadata_optimal_trajectories()` — `src/mofa_dGRNLR_build_metadata_optimal.R` | Builds the per-pair metadata data.frame (one row per healthy individual, paired with its best-matching CRC patient): `sample`/`healthy_id`/`patient` IDs, `pred_err`/`high_pred_err` from `pred_err_matrix`, AJCC stage and other mandatory/optional Wirbel clinical columns. Generalises `build_mofa_metadata_hea27()` (22-patient single-individual setup) to the full 32-pair cohort. |
| `evaluate_mofa_robust()` — `src/compare_and_decide_v3.R` | Computes a robustness/quality profile for one trained MOFA model: total variance explained, view-redundancy correlation (largest \|correlation\| of per-factor R² across every pair of views), max/mean off-diagonal factor–factor correlation, a hierarchical-clustering silhouette score on the factor matrix, the fraction of “weak” factors (R² \< 0.01 in every view), and the number of factors dropped/any training warnings. |
| `compare_and_decide()` — `src/compare_and_decide_v3.R` | Runs `evaluate_mofa_robust()` on two candidate models (Option A vs. Option B view schemes) and returns a head-to-head verdict: a “primary” recommendation from R² + factor-correlation rank alone, and a weighted composite-score recommendation (R² 40%, max factor-correlation 30%, view redundancy 15%, silhouette 10%, weak-factor fraction 5%). Used to justify the choice of view-construction scheme documented under Methodological decisions; evaluated live in the Example section, using `v3`, which fixes two bugs found in the earlier `v2` (a view-redundancy check blind to all but the first two views, and a crash on any `NA` metric). |

> Core MOFA2 pipeline calls (`create_mofa()`, `prepare_mofa()`,
> `run_mofa()`, `get_factors()`, `get_weights()`,
> `get_variance_explained()`, `plot_variance_explained()`,
> `plot_factor_cor()`) are used directly from the `MOFA2` package and
> are intentionally not listed above, following the same convention as
> the other vignettes in this repository, which list only project-local
> / sourced functions here.

# Example

``` r
PROJECT_ROOT <- "/home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks"
SRC_DIR <- file.path(PROJECT_ROOT, "src")
DATA_DIR <- file.path(PROJECT_ROOT, "DataRR")
METADATA<-"/home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/DataRR/wirbel_meta.csv"
# Quarto staging environment
DOCS_DIR <- "/home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/docs"

FIG_DIR <- file.path(DOCS_DIR, "../figures")

# Load code

library(MOFA2)


# Load input workflow data
load(file.path(DATA_DIR, "indiStringPairs.rda"))
load(file.path(DATA_DIR, "pred_err_df_closest.rda"))
load(file.path(DATA_DIR, "wirbel_meta_public.rda"))
```

Describe one representative use case. Non-executed code illustrating the
calling pattern:

``` r
load(file.path(DATA_DIR, "mfa_input.rda"))
source(file.path(SRC_DIR, "reshape_mfa_to_mofa2.R"))

group_sizes<-c(951, 258)
group_names<-c("Microbiome", "Metabolites")


# Reshape
mofa2_data <- reshape_mfa_to_mofa2(
  mfa_input    = mfa_input,
  group_sizes  = group_sizes,   # c(951, 258)
  group_names  = group_names    # c("Microbiome", "Metabolites")
)

lapply(mofa2_data, dim)
```

    $Microbiome
    [1] 951  32

    $Metabolites
    [1] 258  32

``` r
mofa2_data$Microbiome[1:5,1:5]
```

                                                 hea1_pat17 hea10_pat13 hea11_pat18
    Start_1002367_Prevotella_stercorea            -2.702567   -2.692165   10.329885
    Start_1006003_Citrobacter_freundii            -2.702567    6.230769   -2.046647
    Start_1032069_Campylobacter_ureolyticus       -2.702567   -2.692165   -2.046647
    Start_1034346_Clostridiaceae_bacterium_JC118  -2.702567   -2.692165   -2.046647
    Start_1035184_Streptococcus_constellatus      -2.702567   -2.692165   -2.046647
                                                 hea12_pat10 hea13_pat1
    Start_1002367_Prevotella_stercorea              5.621072  -2.672034
    Start_1006003_Citrobacter_freundii             -2.671349   4.832254
    Start_1032069_Campylobacter_ureolyticus        -2.671349  -2.672034
    Start_1034346_Clostridiaceae_bacterium_JC118   -2.671349  -2.672034
    Start_1035184_Streptococcus_constellatus       -2.671349  -2.672034

``` r
mofa2_data$Metabolites[1:5,1:5]
```

                                                   hea1_pat17 hea10_pat13
    dref_(S)-Methylmalonyl-CoA_C00683                0.000000    0.000000
    dref_1,2-Diacyl-sn-glycerol_C00641               0.000000    0.000000
    dref_2-Deoxy-D-ribose 1-phosphate_C00672         3.019133    0.000000
    dref_2-Oxoglutarate_C00026                      -3.051126   -3.013625
    dref_2'-Deoxyribonucleoside diphosphate_C04232   0.000000    0.000000
                                                   hea11_pat18 hea12_pat10
    dref_(S)-Methylmalonyl-CoA_C00683                 0.000000    0.000000
    dref_1,2-Diacyl-sn-glycerol_C00641                0.000000    2.218078
    dref_2-Deoxy-D-ribose 1-phosphate_C00672          3.011334    3.023846
    dref_2-Oxoglutarate_C00026                       -2.750347   -2.933268
    dref_2'-Deoxyribonucleoside diphosphate_C04232   -2.764637    0.000000
                                                   hea13_pat1
    dref_(S)-Methylmalonyl-CoA_C00683                 0.00000
    dref_1,2-Diacyl-sn-glycerol_C00641                0.00000
    dref_2-Deoxy-D-ribose 1-phosphate_C00672          0.00000
    dref_2-Oxoglutarate_C00026                       -3.10655
    dref_2'-Deoxyribonucleoside diphosphate_C04232    0.00000

``` r
source(file.path(SRC_DIR, "split_by_meaning.R"))


# 6 views input for deriving diff mat 

mofa2_data_semantic_6views <- split_by_meaning(
  mofa2_data     = mofa2_data,
  prefixes_micro = c("Start", "Hat","Ref"),          # Ref we do not include otherwise dominate
  prefixes_meta  = c("dstart", "dhat","dref")   # for the same reason we include only 2 metabolomes
)
```

    View: Microbiome_ Start — features: 317 
    View: Microbiome_ Hat — features: 317 
    View: Microbiome_ Ref — features: 317 
    View: Metabolites_ dstart — features: 86 
    View: Metabolites_ dhat — features: 86 
    View: Metabolites_ dref — features: 86 

``` r
lapply(mofa2_data_semantic_6views, dim)
```

    $Microbiome_Start
    [1] 317  32

    $Microbiome_Hat
    [1] 317  32

    $Microbiome_Ref
    [1] 317  32

    $Metabolites_dstart
    [1] 86 32

    $Metabolites_dhat
    [1] 86 32

    $Metabolites_dref
    [1] 86 32

``` r
#@

# Define prefixes
prefixes_micro <- c("Start", "Hat", "Ref")
prefixes_meta  <- c("dstart", "dhat", "dref")

# Initialise empty 6-slot list
mofa2_data_semantic_6viewsPairOfMatDiff <- list()

# --- Within-micro pairs (slot names: wstart_what, wstart_wref, what_wref) ---
micro_pairs <- combn(prefixes_micro, 2, simplify = FALSE)

for (pair in micro_pairs) {
  slot_name <- paste0("w", tolower(pair[1]), "_w", tolower(pair[2]))
  key1      <- paste0("Microbiome_", pair[1])
  key2      <- paste0("Microbiome_", pair[2])
  mofa2_data_semantic_6viewsPairOfMatDiff[[slot_name]] <-
    mofa2_data_semantic_6views[[key1]] - mofa2_data_semantic_6views[[key2]]
}

# --- Within-meta pairs (slot names: dstart_dhat, dstart_dref, dhat_dref) ---
meta_pairs <- combn(prefixes_meta, 2, simplify = FALSE)

for (pair in meta_pairs) {
  slot_name <- paste0(pair[1], "_", pair[2])
  key1      <- paste0("Metabolites_", pair[1])
  key2      <- paste0("Metabolites_", pair[2])
  mofa2_data_semantic_6viewsPairOfMatDiff[[slot_name]] <-
    mofa2_data_semantic_6views[[key1]] - mofa2_data_semantic_6views[[key2]]
}

# Verify
names(mofa2_data_semantic_6viewsPairOfMatDiff)
```

    [1] "wstart_what" "wstart_wref" "what_wref"   "dstart_dhat" "dstart_dref"
    [6] "dhat_dref"  

``` r
#[1] "wstart_what" "wstart_wref" "what_wref"   "dstart_dhat" "dstart_dref" "dhat_dref"  
#save(mofa2_data_semantic_6viewsPairOfMatDiff,file="mofa2_data_allHea2Closest_6viewsPairOfMatDiff.rda")
```

``` r
load(file.path(DATA_DIR, "DeltaOfOmics_6matDiff2MOFA_cole_ClosestPairs.rda"))

semantic_4viewsOptionA <- list(
  Microbiome_Prediction = as.matrix(mofa2_data_semantic_6viewsPairOfMatDiff$wstart_wref),
  Microbiome_Error      = as.matrix(mofa2_data_semantic_6viewsPairOfMatDiff$what_wref),
  Metabolite_Prediction = as.matrix(mofa2_data_semantic_6viewsPairOfMatDiff$dstart_dref),
  Metabolite_Error      = as.matrix(mofa2_data_semantic_6viewsPairOfMatDiff$dhat_dref)
)
# 2. Create the untrained MOFA object
mofa_obj_4vOptionA <- create_mofa(semantic_4viewsOptionA)

data_opts  <- get_default_data_options(mofa_obj_4vOptionA)
model_opts <- get_default_model_options(mofa_obj_4vOptionA)
train_opts <- get_default_training_options(mofa_obj_4vOptionA)

# Set execution parameters safely
model_opts$num_factors <- 5
train_opts$seed        <- 42
train_opts$maxiter     <- 1000
train_opts$verbose     <- FALSE

# 4. Prepare the model structure
mofa_obj_4vOptionA <- prepare_mofa(
  object           = mofa_obj_4vOptionA,
  data_options     = data_opts,
  model_options    = model_opts,
  training_options = train_opts
)

# 5. Run the model and save the HDF5 output
mofa_OptionA_4vDeltaDiffMat_5fctrs <- run_mofa(
  object  = mofa_obj_4vOptionA, 
  outfile = "mofa_4views_OptionA_nf5.hdf5"
)
```


            #########################################################
            ###           __  __  ____  ______                    ### 
            ###          |  \/  |/ __ \|  ____/\    _             ### 
            ###          | \  / | |  | | |__ /  \ _| |_           ### 
            ###          | |\/| | |  | |  __/ /\ \_   _|          ###
            ###          | |  | | |__| | | / ____ \|_|            ###
            ###          |_|  |_|\____/|_|/_/    \_\              ###
            ###                                                   ### 
            ######################################################### 
             


    use_float32 set to True: replacing float64 arrays by float32 arrays to speed up computations...

    Successfully loaded view='Microbiome_Prediction' group='group1' with N=32 samples and D=317 features...
    Successfully loaded view='Microbiome_Error' group='group1' with N=32 samples and D=317 features...
    Successfully loaded view='Metabolite_Prediction' group='group1' with N=32 samples and D=86 features...
    Successfully loaded view='Metabolite_Error' group='group1' with N=32 samples and D=86 features...


    Model options:
    - Automatic Relevance Determination prior on the factors: False
    - Automatic Relevance Determination prior on the weights: True
    - Spike-and-slab prior on the factors: False
    - Spike-and-slab prior on the weights: False
    Likelihoods:
    - View 0 (Microbiome_Prediction): gaussian
    - View 1 (Microbiome_Error): gaussian
    - View 2 (Metabolite_Prediction): gaussian
    - View 3 (Metabolite_Error): gaussian




    ######################################
    ## Training the model with seed 42 ##
    ######################################


    ELBO before training: -303721.35 

    Iteration 1: time=0.00, ELBO=-61706.83, deltaELBO=242014.523 (79.68307875%), Factors=5
    Iteration 2: time=0.00, Factors=5
    Iteration 3: time=0.00, Factors=5
    Iteration 4: time=0.00, Factors=5
    Iteration 5: time=0.00, Factors=5
    Iteration 6: time=0.00, ELBO=-32330.38, deltaELBO=29376.445 (9.67216998%), Factors=5
    Iteration 7: time=0.00, Factors=5
    Iteration 8: time=0.00, Factors=5
    Iteration 9: time=0.00, Factors=5
    Iteration 10: time=0.00, Factors=5
    Iteration 11: time=0.00, ELBO=-28276.31, deltaELBO=4054.069 (1.33479878%), Factors=5
    Iteration 12: time=0.00, Factors=5
    Iteration 13: time=0.00, Factors=5
    Iteration 14: time=0.00, Factors=5
    Iteration 15: time=0.00, Factors=5
    Iteration 16: time=0.00, ELBO=-27966.97, deltaELBO=309.347 (0.10185236%), Factors=5
    Iteration 17: time=0.00, Factors=5
    Iteration 18: time=0.00, Factors=5
    Iteration 19: time=0.00, Factors=5
    Iteration 20: time=0.00, Factors=5
    Iteration 21: time=0.00, ELBO=-27866.44, deltaELBO=100.525 (0.03309777%), Factors=5
    Iteration 22: time=0.00, Factors=5
    Iteration 23: time=0.00, Factors=5
    Iteration 24: time=0.00, Factors=5
    Iteration 25: time=0.00, Factors=5
    Iteration 26: time=0.00, ELBO=-27766.67, deltaELBO=99.769 (0.03284896%), Factors=5
    Iteration 27: time=0.00, Factors=5
    Iteration 28: time=0.00, Factors=5
    Iteration 29: time=0.00, Factors=5
    Iteration 30: time=0.00, Factors=5
    Iteration 31: time=0.00, ELBO=-27659.18, deltaELBO=107.495 (0.03539259%), Factors=5
    Iteration 32: time=0.00, Factors=5
    Iteration 33: time=0.00, Factors=5
    Iteration 34: time=0.00, Factors=5
    Iteration 35: time=0.00, Factors=5
    Iteration 36: time=0.00, ELBO=-27539.39, deltaELBO=119.785 (0.03943902%), Factors=5
    Iteration 37: time=0.00, Factors=5
    Iteration 38: time=0.00, Factors=5
    Iteration 39: time=0.00, Factors=5
    Iteration 40: time=0.00, Factors=5
    Iteration 41: time=0.00, ELBO=-27406.52, deltaELBO=132.875 (0.04374914%), Factors=5
    Iteration 42: time=0.00, Factors=5
    Iteration 43: time=0.00, Factors=5
    Iteration 44: time=0.00, Factors=5
    Iteration 45: time=0.00, Factors=5
    Iteration 46: time=0.00, ELBO=-27254.73, deltaELBO=151.790 (0.04997663%), Factors=5
    Iteration 47: time=0.00, Factors=5
    Iteration 48: time=0.00, Factors=5
    Iteration 49: time=0.00, Factors=5
    Iteration 50: time=0.00, Factors=5
    Iteration 51: time=0.00, ELBO=-27081.20, deltaELBO=173.523 (0.05713237%), Factors=5
    Iteration 52: time=0.00, Factors=5
    Iteration 53: time=0.00, Factors=5
    Iteration 54: time=0.00, Factors=5
    Iteration 55: time=0.00, Factors=5
    Iteration 56: time=0.00, ELBO=-26876.46, deltaELBO=204.746 (0.06741257%), Factors=5
    Iteration 57: time=0.00, Factors=5
    Iteration 58: time=0.00, Factors=5
    Iteration 59: time=0.00, Factors=5
    Iteration 60: time=0.00, Factors=5
    Iteration 61: time=0.00, ELBO=-26630.19, deltaELBO=246.268 (0.08108357%), Factors=5
    Iteration 62: time=0.00, Factors=5
    Iteration 63: time=0.00, Factors=5
    Iteration 64: time=0.00, Factors=5
    Iteration 65: time=0.00, Factors=5
    Iteration 66: time=0.00, ELBO=-26322.41, deltaELBO=307.784 (0.10133753%), Factors=5
    Iteration 67: time=0.00, Factors=5
    Iteration 68: time=0.00, Factors=5
    Iteration 69: time=0.00, Factors=5
    Iteration 70: time=0.00, Factors=5
    Iteration 71: time=0.00, ELBO=-25919.47, deltaELBO=402.931 (0.13266472%), Factors=5
    Iteration 72: time=0.00, Factors=5
    Iteration 73: time=0.00, Factors=5
    Iteration 74: time=0.00, Factors=5
    Iteration 75: time=0.00, Factors=5
    Iteration 76: time=0.00, ELBO=-25349.21, deltaELBO=570.262 (0.18775814%), Factors=5
    Iteration 77: time=0.00, Factors=5
    Iteration 78: time=0.00, Factors=5
    Iteration 79: time=0.00, Factors=5
    Iteration 80: time=0.00, Factors=5
    Iteration 81: time=0.00, ELBO=-24442.47, deltaELBO=906.742 (0.29854411%), Factors=5
    Iteration 82: time=0.00, Factors=5
    Iteration 83: time=0.00, Factors=5
    Iteration 84: time=0.00, Factors=5
    Iteration 85: time=0.00, Factors=5
    Iteration 86: time=0.00, ELBO=-22933.41, deltaELBO=1509.059 (0.49685627%), Factors=5
    Iteration 87: time=0.00, Factors=5
    Iteration 88: time=0.00, Factors=5
    Iteration 89: time=0.00, Factors=5
    Iteration 90: time=0.00, Factors=5
    Iteration 91: time=0.00, ELBO=-21957.77, deltaELBO=975.640 (0.32122850%), Factors=5
    Iteration 92: time=0.00, Factors=5
    Iteration 93: time=0.00, Factors=5
    Iteration 94: time=0.00, Factors=5
    Iteration 95: time=0.00, Factors=5
    Iteration 96: time=0.00, ELBO=-21873.14, deltaELBO=84.635 (0.02786601%), Factors=5
    Iteration 97: time=0.00, Factors=5
    Iteration 98: time=0.00, Factors=5
    Iteration 99: time=0.00, Factors=5
    Iteration 100: time=0.00, Factors=5
    Iteration 101: time=0.00, ELBO=-21867.85, deltaELBO=5.284 (0.00173985%), Factors=5
    Iteration 102: time=0.00, Factors=5
    Iteration 103: time=0.00, Factors=5
    Iteration 104: time=0.00, Factors=5
    Iteration 105: time=0.00, Factors=5
    Iteration 106: time=0.00, ELBO=-21867.79, deltaELBO=0.066 (0.00002167%), Factors=5
    Iteration 107: time=0.00, Factors=5
    Iteration 108: time=0.00, Factors=5
    Iteration 109: time=0.00, Factors=5
    Iteration 110: time=0.00, Factors=5
    Iteration 111: time=0.00, ELBO=-21867.50, deltaELBO=0.288 (0.00009471%), Factors=5

    Converged!



    #######################
    ## Training finished ##
    #######################


    Warning: Output file mofa_4views_OptionA_nf5.hdf5 already exists, it will be replaced
    Saving model in mofa_4views_OptionA_nf5.hdf5...

``` r
############# option B ################## (derived 16-7-26)

semantic_4viewsOptionB <- list(
  Microbiome_Prediction = as.matrix(mofa2_data_semantic_6viewsPairOfMatDiff$wstart_what),
  Microbiome_Error      = as.matrix(mofa2_data_semantic_6viewsPairOfMatDiff$what_wref),
  Metabolite_Prediction = as.matrix(mofa2_data_semantic_6viewsPairOfMatDiff$dstart_dhat),
  Metabolite_Error      = as.matrix(mofa2_data_semantic_6viewsPairOfMatDiff$dhat_dref)
)
# 2. Create the untrained MOFA object
mofa_obj_4vOptionB <- create_mofa(semantic_4viewsOptionB)

data_opts  <- get_default_data_options(mofa_obj_4vOptionB)
model_opts <- get_default_model_options(mofa_obj_4vOptionB)
train_opts <- get_default_training_options(mofa_obj_4vOptionB)

# Set execution parameters safely
model_opts$num_factors <- 5
train_opts$seed        <- 42
train_opts$maxiter     <- 1000
train_opts$verbose     <- FALSE

# 4. Prepare the model structure
mofa_obj_4vOptionB <- prepare_mofa(
  object           = mofa_obj_4vOptionB,
  data_options     = data_opts,
  model_options    = model_opts,
  training_options = train_opts
)

# 5. Run the model and save the HDF5 output
mofa_OptionB_4vDeltaDiffMat_5fctrs <- run_mofa(
  object  = mofa_obj_4vOptionB, 
  outfile = "mofa_4views_OptionB_nf5.hdf5"
)
```


            #########################################################
            ###           __  __  ____  ______                    ### 
            ###          |  \/  |/ __ \|  ____/\    _             ### 
            ###          | \  / | |  | | |__ /  \ _| |_           ### 
            ###          | |\/| | |  | |  __/ /\ \_   _|          ###
            ###          | |  | | |__| | | / ____ \|_|            ###
            ###          |_|  |_|\____/|_|/_/    \_\              ###
            ###                                                   ### 
            ######################################################### 
             


    use_float32 set to True: replacing float64 arrays by float32 arrays to speed up computations...

    Successfully loaded view='Microbiome_Prediction' group='group1' with N=32 samples and D=317 features...
    Successfully loaded view='Microbiome_Error' group='group1' with N=32 samples and D=317 features...
    Successfully loaded view='Metabolite_Prediction' group='group1' with N=32 samples and D=86 features...
    Successfully loaded view='Metabolite_Error' group='group1' with N=32 samples and D=86 features...


    Model options:
    - Automatic Relevance Determination prior on the factors: False
    - Automatic Relevance Determination prior on the weights: True
    - Spike-and-slab prior on the factors: False
    - Spike-and-slab prior on the weights: False
    Likelihoods:
    - View 0 (Microbiome_Prediction): gaussian
    - View 1 (Microbiome_Error): gaussian
    - View 2 (Metabolite_Prediction): gaussian
    - View 3 (Metabolite_Error): gaussian




    ######################################
    ## Training the model with seed 42 ##
    ######################################


    ELBO before training: -258227.18 

    Iteration 1: time=0.00, ELBO=-59180.27, deltaELBO=199046.910 (77.08208990%), Factors=5
    Iteration 2: time=0.00, Factors=5
    Iteration 3: time=0.00, Factors=5
    Iteration 4: time=0.00, Factors=5
    Iteration 5: time=0.00, Factors=5
    Iteration 6: time=0.00, ELBO=-26428.28, deltaELBO=32751.995 (12.68340337%), Factors=5
    Iteration 7: time=0.00, Factors=5
    Iteration 8: time=0.00, Factors=5
    Iteration 9: time=0.00, Factors=5
    Iteration 10: time=0.00, Factors=5
    Iteration 11: time=0.00, ELBO=-22531.55, deltaELBO=3896.727 (1.50903067%), Factors=5
    Iteration 12: time=0.00, Factors=5
    Iteration 13: time=0.00, Factors=5
    Iteration 14: time=0.00, Factors=5
    Iteration 15: time=0.00, Factors=5
    Iteration 16: time=0.00, ELBO=-22184.32, deltaELBO=347.228 (0.13446597%), Factors=5
    Iteration 17: time=0.00, Factors=5
    Iteration 18: time=0.00, Factors=5
    Iteration 19: time=0.00, Factors=5
    Iteration 20: time=0.00, Factors=5
    Iteration 21: time=0.00, ELBO=-22020.26, deltaELBO=164.059 (0.06353293%), Factors=5
    Iteration 22: time=0.00, Factors=5
    Iteration 23: time=0.00, Factors=5
    Iteration 24: time=0.00, Factors=5
    Iteration 25: time=0.00, Factors=5
    Iteration 26: time=0.00, ELBO=-21935.04, deltaELBO=85.229 (0.03300527%), Factors=5
    Iteration 27: time=0.00, Factors=5
    Iteration 28: time=0.00, Factors=5
    Iteration 29: time=0.00, Factors=5
    Iteration 30: time=0.00, Factors=5
    Iteration 31: time=0.00, ELBO=-21881.00, deltaELBO=54.037 (0.02092630%), Factors=5
    Iteration 32: time=0.00, Factors=5
    Iteration 33: time=0.00, Factors=5
    Iteration 34: time=0.00, Factors=5
    Iteration 35: time=0.00, Factors=5
    Iteration 36: time=0.00, ELBO=-21851.80, deltaELBO=29.200 (0.01130780%), Factors=5
    Iteration 37: time=0.00, Factors=5
    Iteration 38: time=0.00, Factors=5
    Iteration 39: time=0.00, Factors=5
    Iteration 40: time=0.00, Factors=5
    Iteration 41: time=0.00, ELBO=-21829.56, deltaELBO=22.234 (0.00861042%), Factors=5
    Iteration 42: time=0.00, Factors=5
    Iteration 43: time=0.00, Factors=5
    Iteration 44: time=0.00, Factors=5
    Iteration 45: time=0.00, Factors=5
    Iteration 46: time=0.00, ELBO=-21804.12, deltaELBO=25.447 (0.00985449%), Factors=5
    Iteration 47: time=0.00, Factors=5
    Iteration 48: time=0.00, Factors=5
    Iteration 49: time=0.00, Factors=5
    Iteration 50: time=0.00, Factors=5
    Iteration 51: time=0.00, ELBO=-21772.52, deltaELBO=31.594 (0.01223508%), Factors=5
    Iteration 52: time=0.00, Factors=5
    Iteration 53: time=0.00, Factors=5
    Iteration 54: time=0.00, Factors=5
    Iteration 55: time=0.00, Factors=5
    Iteration 56: time=0.00, ELBO=-21733.64, deltaELBO=38.887 (0.01505923%), Factors=5
    Iteration 57: time=0.00, Factors=5
    Iteration 58: time=0.00, Factors=5
    Iteration 59: time=0.00, Factors=5
    Iteration 60: time=0.00, Factors=5
    Iteration 61: time=0.00, ELBO=-21689.64, deltaELBO=43.999 (0.01703886%), Factors=5
    Iteration 62: time=0.00, Factors=5
    Iteration 63: time=0.00, Factors=5
    Iteration 64: time=0.00, Factors=5
    Iteration 65: time=0.00, Factors=5
    Iteration 66: time=0.00, ELBO=-21648.91, deltaELBO=40.731 (0.01577334%), Factors=5
    Iteration 67: time=0.00, Factors=5
    Iteration 68: time=0.00, Factors=5
    Iteration 69: time=0.00, Factors=5
    Iteration 70: time=0.00, Factors=5
    Iteration 71: time=0.00, ELBO=-21613.05, deltaELBO=35.852 (0.01388372%), Factors=5
    Iteration 72: time=0.00, Factors=5
    Iteration 73: time=0.00, Factors=5
    Iteration 74: time=0.00, Factors=5
    Iteration 75: time=0.00, Factors=5
    Iteration 76: time=0.00, ELBO=-21586.92, deltaELBO=26.138 (0.01012206%), Factors=5
    Iteration 77: time=0.00, Factors=5
    Iteration 78: time=0.00, Factors=5
    Iteration 79: time=0.00, Factors=5
    Iteration 80: time=0.00, Factors=5
    Iteration 81: time=0.00, ELBO=-21572.45, deltaELBO=14.471 (0.00560400%), Factors=5
    Iteration 82: time=0.00, Factors=5
    Iteration 83: time=0.00, Factors=5
    Iteration 84: time=0.00, Factors=5
    Iteration 85: time=0.00, Factors=5
    Iteration 86: time=0.00, ELBO=-21564.73, deltaELBO=7.717 (0.00298828%), Factors=5
    Iteration 87: time=0.00, Factors=5
    Iteration 88: time=0.00, Factors=5
    Iteration 89: time=0.00, Factors=5
    Iteration 90: time=0.00, Factors=5
    Iteration 91: time=0.00, ELBO=-21559.35, deltaELBO=5.376 (0.00208191%), Factors=5
    Iteration 92: time=0.00, Factors=5
    Iteration 93: time=0.00, Factors=5
    Iteration 94: time=0.00, Factors=5
    Iteration 95: time=0.00, Factors=5
    Iteration 96: time=0.00, ELBO=-21555.47, deltaELBO=3.884 (0.00150397%), Factors=5
    Iteration 97: time=0.00, Factors=5
    Iteration 98: time=0.00, Factors=5
    Iteration 99: time=0.00, Factors=5
    Iteration 100: time=0.00, Factors=5
    Iteration 101: time=0.00, ELBO=-21552.45, deltaELBO=3.020 (0.00116967%), Factors=5
    Iteration 102: time=0.00, Factors=5
    Iteration 103: time=0.00, Factors=5
    Iteration 104: time=0.00, Factors=5
    Iteration 105: time=0.00, Factors=5
    Iteration 106: time=0.00, ELBO=-21550.08, deltaELBO=2.364 (0.00091559%), Factors=5
    Iteration 107: time=0.00, Factors=5
    Iteration 108: time=0.00, Factors=5
    Iteration 109: time=0.00, Factors=5
    Iteration 110: time=0.00, Factors=5
    Iteration 111: time=0.00, ELBO=-21548.56, deltaELBO=1.527 (0.00059131%), Factors=5
    Iteration 112: time=0.00, Factors=5
    Iteration 113: time=0.00, Factors=5
    Iteration 114: time=0.00, Factors=5
    Iteration 115: time=0.00, Factors=5
    Iteration 116: time=0.00, ELBO=-21546.58, deltaELBO=1.976 (0.00076534%), Factors=5
    Iteration 117: time=0.00, Factors=5
    Iteration 118: time=0.00, Factors=5
    Iteration 119: time=0.00, Factors=5
    Iteration 120: time=0.00, Factors=5
    Iteration 121: time=0.00, ELBO=-21545.01, deltaELBO=1.568 (0.00060714%), Factors=5
    Iteration 122: time=0.00, Factors=5
    Iteration 123: time=0.00, Factors=5
    Iteration 124: time=0.00, Factors=5
    Iteration 125: time=0.00, Factors=5
    Iteration 126: time=0.00, ELBO=-21543.79, deltaELBO=1.225 (0.00047424%), Factors=5
    Iteration 127: time=0.00, Factors=5
    Iteration 128: time=0.00, Factors=5
    Iteration 129: time=0.00, Factors=5
    Iteration 130: time=0.00, Factors=5
    Iteration 131: time=0.00, ELBO=-21542.10, deltaELBO=1.685 (0.00065263%), Factors=5
    Iteration 132: time=0.00, Factors=5
    Iteration 133: time=0.00, Factors=5
    Iteration 134: time=0.00, Factors=5
    Iteration 135: time=0.00, Factors=5
    Iteration 136: time=0.00, ELBO=-21541.30, deltaELBO=0.807 (0.00031246%), Factors=5
    Iteration 137: time=0.00, Factors=5
    Iteration 138: time=0.00, Factors=5
    Iteration 139: time=0.00, Factors=5
    Iteration 140: time=0.00, Factors=5
    Iteration 141: time=0.00, ELBO=-21540.12, deltaELBO=1.177 (0.00045578%), Factors=5

    Converged!



    #######################
    ## Training finished ##
    #######################


    Warning: Output file mofa_4views_OptionB_nf5.hdf5 already exists, it will be replaced
    Saving model in mofa_4views_OptionB_nf5.hdf5...

``` r
source(file.path(SRC_DIR, "compare_and_decide_v5.R"))
library(conflicted)
conflicts_prefer(stats::cor)

load(file.path(DATA_DIR, "mofa_OptionA_4vDeltaDiffMat_5fctrs.rda"))
load(file.path(DATA_DIR, "mofa_OptionB_4vDeltaDiffMat_5fctrs.rda"))

# Compare the files directly
final_verdict <- compare_and_decide(
  model_A_input = mofa_OptionA_4vDeltaDiffMat_5fctrs,
  label_A       = "Option A (ref-start + hat-ref)",
  model_B_input = mofa_OptionB_4vDeltaDiffMat_5fctrs,
  label_B       = "Option B (hat-start + hat-ref)",
  HC_K          = 7
)
```


      [Option A (ref-start + hat-ref)]
        Total R²                : 67.4139
        View redundancy corr    : 0.9809
        Max factor-factor corr  : 0.1392
        Mean factor-factor corr : 0.0372
        Silhouette (k=7)        : 0.6608
        Weak factor fraction    : 0.0000
        Factors requested/kept  : 5 / 5 (dropped 0)

      [Option B (hat-start + hat-ref)]
        Total R²                : 36.6875
        View redundancy corr    : 0.6977
        Max factor-factor corr  : 0.0899
        Mean factor-factor corr : 0.0388
        Silhouette (k=7)        : 0.7354
        Weak factor fraction    : 0.0000
        Factors requested/kept  : 5 / 5 (dropped 0)

    === RECOMMENDATION ===
    Primary recommendation (R2 + factor-correlation only): Option A
    Composite-score recommendation (reference only): Option B

      Total R2: A=67.4139 vs B=36.6875  (higher=better)
      Max factor-factor corr: A=0.1392 vs B=0.0899  (lower=better)
      Mean factor-factor corr: A=0.0372 vs B=0.0388
      View redundancy corr: A=0.9809 vs B=0.6977  (structurally inflated for A — interpret cautiously)
      Silhouette (k=7, arbitrary): A=0.6608 vs B=0.7354
      Weak factor fraction: A=0.0000 vs B=0.0000
      Factors dropped: A=0 vs B=0
      Training warnings present: A=FALSE vs B=FALSE
     

``` r
#library(MOFA2)
library(ggplot2)
library(dplyr)
library(ComplexHeatmap) # Perfect for beautiful metadata heatmaps
load(file.path(DATA_DIR, "mofa_OptionB_4vDeltaDiffMat_5fctrs.rda"))
load(file.path(DATA_DIR, "pred_err_matrix.rda"))
load(file.path(DATA_DIR, "indiStringPairs.rda"))
 #load(file.path(DATA_DIR, "semantic_integrated_model.rda"))


source(file.path(SRC_DIR, "mofa_dGRNLR_build_metadata_optimal.R"))

#library(MOFA2)
library(ggplot2)
library(dplyr)
library(ComplexHeatmap) # Perfect for beautiful metadata heatmaps
library(circlize)
library(RColorBrewer)
library(dplyr)
library(tibble)
library(tidyr)
library(purrr)
library(readr)
library(stringr)
library(ggplot2)


# 1. Load your verified Option B model

mofa_model<-mofa_OptionB_4vDeltaDiffMat_5fctrs
# 2. CLASSIC DIAGNOSTIC 1: Variance Explained
# Generates a tile plot showing R2 per view per factor
plot_variance_explained(mofa_model, max_r2 = 15) 
```

![](cole-multi-omics-factors-analysis_4vdeltav9_files/figure-commonmark/chunck7-1.png)

``` r
# 3. CLASSIC DIAGNOSTIC 2: Factor Correlation
# Confirms that your factors are highly orthogonal (no redundant dimensions)
plot_factor_cor(mofa_model)
```

![](cole-multi-omics-factors-analysis_4vdeltav9_files/figure-commonmark/chunck7-2.png)

``` r
metadata <- build_mofa_metadata_optimal_trajectories(
  indiStringPairs  = indiStringPairs,
  wirbel_csv_path  = METADATA, #"./DataRR/wirbel_meta.csv",
  pred_err_matrix  = pred_err_matrix,   # already loaded matrix
  extra_cols       = NULL               # or "all" or c("country", ...)
)
```

    Pairs parsed: 32
    Healthy individuals: hea1, hea2, hea3, hea4, hea5, hea6, hea7, hea8, hea9, hea10, hea11, hea12, hea13, hea14, hea15, hea16, hea17, hea18, hea19, hea20, hea21, hea22, hea23, hea24, hea25, hea26, hea27, hea28, hea29, hea30, hea31, hea32
    CRC patients (best match): pat17, pat1, pat9, pat8, pat9, pat1, pat6, pat10, pat1, pat13, pat18, pat10, pat1, pat1, pat9, pat10, pat1, pat9, pat1, pat9, pat11, pat10, pat11, pat6, pat1, pat8, pat6, pat8, pat8, pat10, pat8, pat8

    Prediction error range: 0.000874 -- 0.015871

    Wirbel metadata loaded: 54 rows x 28 columns
    Wirbel columns included: ajcc, tnm, age, age_category, gender, BMI
    Available but not requested: antibiotics_current_use, country

    === Metadata summary ===
    Rows (healthy-patient pairs) : 32
    Columns                      : 13

    AJCC stage distribution across pairs:

      i  ii iii  iv 
      2  20   5   5 

    Patient reuse (how many healthy individuals share the same best patient):

     pat1  pat8 pat10  pat9  pat6 pat11 pat13 pat17 pat18 
        8     6     5     5     3     2     1     1     1 
      NOTE: 6 patient(s) appear in more than one pair.
       This is expected -- multiple healthy individuals may share
       the same best-match CRC patient.
       Each row is still a UNIQUE healthy individual.

    Prediction error summary:
         Min.   1st Qu.    Median      Mean   3rd Qu.      Max. 
    0.0008736 0.0030750 0.0046880 0.0052849 0.0070605 0.0158711 
    High pred_err (>Q90): 4 samples

    No NAs detected.

``` r
is.matrix(metadata)
```

    [1] FALSE

``` r
# Extract and align MOFA Factors (Z matrix)
Z_matrix <- get_factors(mofa_model, factors = "all")[[1]]
#metadata_aligned <- metadata[rownames(Z_matrix), ]

# 1. Set the row names of your metadata to match the actual sample IDs
rownames(metadata) <- metadata$sample

# 2. Now run the alignment again
metadata_aligned <- metadata[rownames(Z_matrix), ]

# 3. Sanity check (should print your clean metadata, no NAs!)
head(metadata_aligned)
```

                     sample healthy_id patient    pred_err ajcc    tnm age
    hea1_pat17   hea1_pat17       hea1   pat17 0.002472464    i t1n0m0  60
    hea10_pat13 hea10_pat13      hea10   pat13 0.002425522    i t2n0m0  56
    hea11_pat18 hea11_pat18      hea11   pat18 0.007041312   ii t3n0m0  52
    hea12_pat10 hea12_pat10      hea12   pat10 0.003744635   iv t2n1m0  61
    hea13_pat1   hea13_pat1      hea13    pat1 0.004821804   ii t3n0m0  63
    hea14_pat1   hea14_pat1      hea14    pat1 0.002225631   ii t3n0m0  63
                age_category gender  BMI CRC_stage stage_num high_pred_err
    hea1_pat17         adult female 21.9         i         1         FALSE
    hea10_pat13        adult female 30.0         i         1         FALSE
    hea11_pat18        adult   male 29.9        ii         2         FALSE
    hea12_pat10        adult female 24.1        iv         4         FALSE
    hea13_pat1         adult female 25.8        ii         2         FALSE
    hea14_pat1         adult female 25.8        ii         2         FALSE

``` r
############ creative plot 1
# Setup empty matrix for associations
num_factors <- ncol(Z_matrix)
meta_cols <- c("pred_err", "stage_num", "age", "BMI", "gender", "high_pred_err")
assoc_matrix <- matrix(NA, nrow = num_factors, ncol = length(meta_cols), 
                       dimnames = list(colnames(Z_matrix), meta_cols))

for (f in 1:num_factors) {
  factor_vals <- Z_matrix[, f]
  
  # Continuous variables (Pearson correlation r)
  for (var in c("pred_err", "stage_num", "age", "BMI")) {
    assoc_matrix[f, var] <- stats::cor(factor_vals, metadata_aligned[[var]], method = "pearson")
  }
  
  # Categorical variables (Kruskal-Wallis effect size estimate / R value proxy)
  for (var in c("gender", "high_pred_err")) {
    fit <- kruskal.test(factor_vals ~ as.factor(metadata_aligned[[var]]))
    # Convert p-value to a visual direction sign based on group means
    means <- tapply(factor_vals, metadata_aligned[[var]], mean)
    sign_direction <- if (means[2] > means[1]) 1 else -1
    assoc_matrix[f, var] <- sign_direction * sqrt(1 - (fit$parameter / (fit$statistic + fit$parameter + 1e-9)))
  }
}

# Plot with ComplexHeatmap
col_fun = colorRamp2(c(-1, 0, 1), c("#2166ac", "#f7f7f7", "#b2182b"))
Heatmap(assoc_matrix, 
        name = "Association", 
        col = col_fun,
        cluster_rows = FALSE, 
        cluster_columns = FALSE,
        column_title = "MOFA Factor Associations with Trajectory Metadata",
        rect_gp = gpar(col = "white", lwd = 1.5))
```

![](cole-multi-omics-factors-analysis_4vdeltav9_files/figure-commonmark/chunck7-3.png)

``` r
# creative plot 2
library(umap)
set.seed(42)
umap_config <- umap.defaults
umap_config$n_neighbors <- 10 # Adjusted for small sample size (N=32)

umap_results <- umap(Z_matrix, config = umap_config)
umap_df <- data.frame(
  UMAP1         = umap_results$layout[, 1],
  UMAP2         = umap_results$layout[, 2],
  CRC_Stage     = as.factor(metadata_aligned$stage_num),
  PredictionErr = metadata_aligned$pred_err,
  HighErr       = metadata_aligned$high_pred_err
)

# Plot Patient Stratification colored by Prediction Error
ggplot(umap_df, aes(x = UMAP1, y = UMAP2, color = PredictionErr, shape = HighErr)) +
  geom_point(size = 4, alpha = 0.85) +
  scale_color_gradientn(colors = brewer.pal(9, "YlOrRd")) +
  labs(title = "Patient Stratification via Factor Space (UMAP)",
       subtitle = "Grouping based on latent multi-view trajectory coordinates",
       x = "UMAP Dimension 1", y = "UMAP Dimension 2",
       color = "Prediction Error", shape = "High Error Flag") +
  theme_minimal() +
  theme(plot.title = element_text(face = "bold", size = 14))
```

![](cole-multi-omics-factors-analysis_4vdeltav9_files/figure-commonmark/chunck7-4.png)

``` r
############# creative plot 2

library(umap)
library(ggplot2)
library(RColorBrewer)

# 1. Set seed for reproducible UMAP projections
set.seed(42)
umap_config <- umap.defaults
umap_config$n_neighbors <- 10 # Adjusted for small cohort size (N = 32)

# 2. Run UMAP directly on the latent factors (Z-matrix)
umap_results <- umap(Z_matrix, config = umap_config)

# 3. Build a clean plotting dataframe with ordered factor levels
umap_df <- data.frame(
  UMAP1         = umap_results$layout[, 1],
  UMAP2         = umap_results$layout[, 2],
  # Convert to ordered factor so the legend displays Stage I -> Stage IV sequentially
  CRC_Stage     = factor(metadata_aligned$ajcc, 
                         levels = c("i", "ii", "iii", "iv"), 
                         labels = c("Stage I", "Stage II", "Stage III", "Stage IV")),
  PredictionErr = metadata_aligned$pred_err,
  Gender        = as.factor(metadata_aligned$gender)
)

# 4. Generate the Plot
ggplot(umap_df, aes(x = UMAP1, y = UMAP2, color = CRC_Stage, size = PredictionErr, shape = Gender)) +
  # Use a solid, slightly transparent point to handle overlaps beautifully
  geom_point(alpha = 0.85) +
  
  # Map custom colors representing clinical progression
  scale_color_manual(values = c(
    "Stage I"   = "#4caf50",  # Green
    "Stage II"  = "#ff9800",  # Orange
    "Stage III" = "#f44336",  # Red
    "Stage IV"  = "#9c27b0"   # Deep Purple
  )) +
  
  # Control point sizing dynamically based on modeling error
  scale_size_continuous(range = c(3, 8)) + 
  
  # Theme and labels
  labs(
    title = "Patient Stratification via Factor Space (UMAP)",
    subtitle = "Latent coordinates group patients by CRC Stage & reveal prediction error hotspots",
    x = "UMAP Dimension 1", 
    y = "UMAP Dimension 2",
    color = "CRC Stage", 
    size = "Prediction Error",
    shape = "Gender"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(color = "grey35", size = 10),
    legend.title = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    legend.background = element_rect(fill = "white", color = NA)
  )
```

![](cole-multi-omics-factors-analysis_4vdeltav9_files/figure-commonmark/chunck7-5.png)

``` r
################# creative plot 3

# Replace "Factor1" with whichever factor correlated most with error in your heatmap
target_factor <- "Factor1" 

# Get weights
weights_microbiome <- get_weights(mofa_model, views = "Microbiome_Prediction", factors = target_factor)[[1]]
weights_metabolites <- get_weights(mofa_model, views = "Metabolite_Error", factors = target_factor)[[1]]

# Extract Top 15 features for each view
top_micro <- head(sort(abs(weights_microbiome[,1]), decreasing = TRUE), 15)
top_metab <- head(sort(abs(weights_metabolites[,1]), decreasing = TRUE), 15)

# Plot top drivers
df_drivers <- data.frame(
  Feature = c(names(top_micro), names(top_metab)),
  Weight  = c(weights_microbiome[names(top_micro), 1], weights_metabolites[names(top_metab), 1]),
  View    = rep(c("Microbiome Trajectory", "Metabolite Error"), c(15, 15))
)

ggplot(df_drivers, aes(x = reorder(Feature, Weight), y = Weight, fill = View)) +
  geom_bar(stat = "identity") +
  coord_flip() +
  facet_wrap(~View, scales = "free") +
  theme_minimal() +
  labs(title = paste("Top Drivers of", target_factor),
       subtitle = "Linking bacterial trajectory dynamics directly with metabolic error",
       x = "Feature Name", y = "Loading Weight") +
  scale_fill_manual(values = c("#2ca02c", "#d62728"))
```

![](cole-multi-omics-factors-analysis_4vdeltav9_files/figure-commonmark/chunck7-6.png)

``` r
#knitr::include_graphics(
    #file.path(FIG_DIR, "figure1.png")
#)
```

``` r
library(dplyr)
library(ggplot2)
library(purrr)

# all factors in the MOFA model
all_factors <- factors_names(mofa_model)

# store results
drivers_list <- list()

for (target_factor in all_factors) {

  # weights
  weights_microbiome <- get_weights(
    mofa_model,
    views = "Microbiome_Prediction",
    factors = target_factor
  )[[1]]

  weights_metabolites <- get_weights(
    mofa_model,
    views = "Metabolite_Error",
    factors = target_factor
  )[[1]]

  # top features
  top_micro <- head(sort(abs(weights_microbiome[,1]), decreasing = TRUE), 15)
  top_metab <- head(sort(abs(weights_metabolites[,1]), decreasing = TRUE), 15)

  # dataframe
  df_drivers <- bind_rows(

    data.frame(
      Factor = target_factor,
      Feature = names(top_micro),
      Weight = weights_microbiome[names(top_micro),1],
      AbsWeight = abs(weights_microbiome[names(top_micro),1]),
      View = "Microbiome Trajectory"
    ),

    data.frame(
      Factor = target_factor,
      Feature = names(top_metab),
      Weight = weights_metabolites[names(top_metab),1],
      AbsWeight = abs(weights_metabolites[names(top_metab),1]),
      View = "Metabolite Error"
    )
  )

  drivers_list[[target_factor]] <- df_drivers

  p <- ggplot(df_drivers,
              aes(x = reorder(Feature, Weight),
                  y = Weight,
                  fill = View)) +
    geom_col() +
    coord_flip() +
    facet_wrap(~View, scales = "free") +
    theme_minimal(base_size = 12) +
    labs(
      title = paste("Top Drivers of", target_factor),
      x = "Feature",
      y = "Loading"
    ) +
    scale_fill_manual(values = c(
      "Microbiome Trajectory" = "#2ca02c",
      "Metabolite Error" = "#d62728"
    ))

  print(p)      ## <-- REQUIRED inside loops
  
  ggsave(
  filename = file.path(FIG_DIR,
                       paste(target_factor,"_drivers.png",sep="")),
  
  p,
  
  width = 20,
  height = 8,
  dpi = 600
)
  
}
```

![](cole-multi-omics-factors-analysis_4vdeltav9_files/figure-commonmark/chunck8-1.png)

![](cole-multi-omics-factors-analysis_4vdeltav9_files/figure-commonmark/chunck8-2.png)

![](cole-multi-omics-factors-analysis_4vdeltav9_files/figure-commonmark/chunck8-3.png)

![](cole-multi-omics-factors-analysis_4vdeltav9_files/figure-commonmark/chunck8-4.png)

![](cole-multi-omics-factors-analysis_4vdeltav9_files/figure-commonmark/chunck8-5.png)

``` r
fn<-paste(PROJECT_ROOT,"/drivers_list.rda",sep="")

save(drivers_list,file=fn)
# Display every plot
#purrr::walk(plots, print)
```

``` r
drivers_all <- bind_rows(drivers_list)
ggplot(drivers_all,
       aes(reorder(Feature, Weight), Weight, fill = View)) +
    geom_col() +
    coord_flip() +
    facet_grid(Factor ~ View, scales = "free_y") +
    theme_bw()
```

![](cole-multi-omics-factors-analysis_4vdeltav9_files/figure-commonmark/chunck9-1.png)

``` r
drivers_all <- bind_rows(drivers_list)

saveRDS(drivers_all, paste(PROJECT_ROOT,"/df_drivers_all.rds",sep=""))
write.csv(drivers_all,
          paste(PROJECT_ROOT,"/df_drivers_all.csv",sep=""),
          row.names = FALSE)
```

# Interpretation

Let’s consider first the so called `association matrix`.Factor 2 is the
Demographics Axis: It has massive ties to gender (0.96) and age (0.64),
but practically no relation to actual prediction errors. Factors 3 and 5
are related with the “Error Signature” of the deconvolution algorithm:
\> -Factor 3 has a strong positive correlation with continuous pred_err
(0.56) and a massive association with categorical high_pred_err (0.81).
\> -Factor 5 is very similar, matching high_pred_err at 0.86. Let’s
consider now the so called `factor_cor_mat matrix`:the off-diagonal
numbers are all close to zero (e.g., the correlation between Factor 2
and Factor 3 is a tiny $-0.029$). We succeeded in finding and successful
uncoupled view design that forces the factors to be entirely orthogonal.
Factor 2 and Factor 3 are capturing completely independent, clean
dimensions of variation.

Let’s consider now how the variance is distributed across our 4 separate
views: \> -Factor 3 explains 0% of the modeled Microbiome Trajectory
(Prediction). It doesn’t care about what the algorithm thinks the
microbiome is doing. \> -Instead, it heavily captures Microbiome Error
(7.14%) and Metabolite Trajectory/Prediction (2.48%).

``` text
get_variance_explained(semantic_integrated_model)$r2_total
$group1
Microbiome_Prediction      Microbiome_Error Metabolite_Prediction      Metabolite_Error 
1.01190805           30.76336980            4.87698913            0.03345013 

get_variance_explained(semantic_integrated_model)$r2_per_factor
$group1
Microbiome_Prediction Microbiome_Error Metabolite_Prediction Metabolite_Error
Factor1             0.5820632       10.8611524            0.27788877      0.002360344
Factor2             0.0000000        8.8064373            2.03277469      0.001925230
Factor3             0.0000000        7.1454465            2.48012543      0.023907423
Factor4             0.3241718        3.1568050            0.03640652      0.004011393
Factor5             0.1122892        0.7698238            0.09371638      0.001245737
```

Specific errors made in modeling the microbiome directly co-vary with
the actual predictions generated for the metabolome. Factor 3 is the
direct cross-omics mathematical bridge capturing the cascade of errors
from the microbiome into the metabolome. Looking back at the
`association matrix` we observe that Factor 3 has a very strong positive
relationship with pred_err ($0.566$) and high_pred_err ($0.818$).
Because this factor represents the “High Error State,” any feature with
a positive weight actively drives up the error, while any feature with a
negative weight suppresses the error. Consequently we can infer which
are the bacteria (with high loadings ) that are protective in the
trajectory towards the disease. the algorithm cannot adjust them to make
the error in trajectory lower. To understand the exact relationship
between any microbiome feature and any metabolite error feature on
Factor 3, the reader has to use these rules: \> -Same Signs (Both $+$ or
Both $-$) = Positive Relationship: they increase together. \> -Opposing
Signs (One $+$, One $-$) = Inverse Relationship: as one increases, the
other decreases. Example of a pair of features that pull the patient
away from the high-error Factor 3 state (putative drivers towards CRC).
\> -Start_518635_Bifidobacterium_angulatum: $-1.07 \times 10^{-5}$
(Negative) \> -dhat_N-Acetyl-D-glucosamine_C00140:
$-3.32 \times 10^{-5}$ (Negative) Example of a pair of features that
push the patient toward the high-error Factor 3 state (putative
counteracting )

``` text
 df_drivers
                                                                                                Feature        Weight
Start_518635_Bifidobacterium_angulatum                           Start_518635_Bifidobacterium_angulatum -1.073460e-05
Start_457392_Bacteroides_sp_3_2_5                                     Start_457392_Bacteroides_sp_3_2_5 -4.950597e-06
Start_1123488_Varibaculum_cambriense                               Start_1123488_Varibaculum_cambriense -2.797967e-06
Start_525328_Lactobacillus_iners                                       Start_525328_Lactobacillus_iners  2.035730e-06
Start_766163_Shigella_sonnei                                               Start_766163_Shigella_sonnei  1.212110e-06
Start_742742_Collinsella_tanakaei                                     Start_742742_Collinsella_tanakaei  1.049233e-06
Start_525362_Lactobacillus_ruminis                                   Start_525362_Lactobacillus_ruminis -6.364550e-07
Start_469613_Enterobacteriaceae_bacterium_9_2_54FAA Start_469613_Enterobacteriaceae_bacterium_9_2_54FAA  6.290186e-07
Start_658083_Lachnospiraceae_bacterium_6_1_63FAA       Start_658083_Lachnospiraceae_bacterium_6_1_63FAA  6.131394e-07
Start_1035188_Haemophilus_pittmaniae                               Start_1035188_Haemophilus_pittmaniae  6.114062e-07
Start_428127_Eubacterium_dolichum                                     Start_428127_Eubacterium_dolichum  6.102403e-07
Start_762983_Succinatimonas_hippei                                   Start_762983_Succinatimonas_hippei  6.024714e-07
Start_553184_Atopobium_rimae                                               Start_553184_Atopobium_rimae  5.871422e-07
Start_575595_Lactobacillus_crispatus                               Start_575595_Lactobacillus_crispatus  5.259298e-07
Start_888066_Enterococcus_casseliflavus                         Start_888066_Enterococcus_casseliflavus  5.146034e-07
dhat_N-Acetyl-D-glucosamine_C00140                                   dhat_N-Acetyl-D-glucosamine_C00140 -3.327557e-05
dhat_D-Glucose 1-phosphate_C00103                                     dhat_D-Glucose 1-phosphate_C00103  2.618777e-05
dhat_Ubiquinol_C00390                                                             dhat_Ubiquinol_C00390 -2.479153e-05
dhat_Iron(III) oxide-hydroxide_NA                                     dhat_Iron(III) oxide-hydroxide_NA -2.212852e-05
dhat_Enzyme N6-(lipoyl)lysine_C15972                               dhat_Enzyme N6-(lipoyl)lysine_C15972  2.194497e-05
dhat_GMP_C00144                                                                         dhat_GMP_C00144  2.063456e-05
dhat_Ubiquinone_C00399                                                           dhat_Ubiquinone_C00399  1.918028e-05
dhat_Coenzyme M_C03576                                                           dhat_Coenzyme M_C03576 -1.680090e-05
dhat_Hydrogen sulfide_C00283                                               dhat_Hydrogen sulfide_C00283  1.656441e-05
dhat_Malonyl-[acyl-carrier protein]_C01209                   dhat_Malonyl-[acyl-carrier protein]_C01209 -1.466718e-05
dhat_N-Acetyl-D-galactosamine_C01132                               dhat_N-Acetyl-D-galactosamine_C01132 -1.437596e-05
dhat_Acetate_C00033                                                                 dhat_Acetate_C00033 -1.318522e-05
dhat_Ferricytochrome c_C00125                                             dhat_Ferricytochrome c_C00125  1.200703e-05
dhat_Ferrocytochrome c_C00126                                             dhat_Ferrocytochrome c_C00126 -1.200703e-05
dhat_UDP-glucose_C00029                                                         dhat_UDP-glucose_C00029  1.088442e-05
 
```

``` text
                                                                   View
Start_518635_Bifidobacterium_angulatum              Microbiome Trajectory
Start_457392_Bacteroides_sp_3_2_5                   Microbiome Trajectory
Start_1123488_Varibaculum_cambriense                Microbiome Trajectory
Start_525328_Lactobacillus_iners                    Microbiome Trajectory
Start_766163_Shigella_sonnei                        Microbiome Trajectory
Start_742742_Collinsella_tanakaei                   Microbiome Trajectory
Start_525362_Lactobacillus_ruminis                  Microbiome Trajectory
Start_469613_Enterobacteriaceae_bacterium_9_2_54FAA Microbiome Trajectory
Start_658083_Lachnospiraceae_bacterium_6_1_63FAA    Microbiome Trajectory
Start_1035188_Haemophilus_pittmaniae                Microbiome Trajectory
Start_428127_Eubacterium_dolichum                   Microbiome Trajectory
Start_762983_Succinatimonas_hippei                  Microbiome Trajectory
Start_553184_Atopobium_rimae                        Microbiome Trajectory
Start_575595_Lactobacillus_crispatus                Microbiome Trajectory
Start_888066_Enterococcus_casseliflavus             Microbiome Trajectory
dhat_N-Acetyl-D-glucosamine_C00140                       Metabolite Error
dhat_D-Glucose 1-phosphate_C00103                        Metabolite Error
dhat_Ubiquinol_C00390                                    Metabolite Error
dhat_Iron(III) oxide-hydroxide_NA                        Metabolite Error
dhat_Enzyme N6-(lipoyl)lysine_C15972                     Metabolite Error
dhat_GMP_C00144                                          Metabolite Error
dhat_Ubiquinone_C00399                                   Metabolite Error
dhat_Coenzyme M_C03576                                   Metabolite Error
dhat_Hydrogen sulfide_C00283                             Metabolite Error
dhat_Malonyl-[acyl-carrier protein]_C01209               Metabolite Error
dhat_N-Acetyl-D-galactosamine_C01132                     Metabolite Error
dhat_Acetate_C00033                                      Metabolite Error
dhat_Ferricytochrome c_C00125                            Metabolite Error
dhat_Ferrocytochrome c_C00126                            Metabolite Error
dhat_UDP-glucose_C00029                                  Metabolite Error

```

# Appendix

# References

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-argelaguet2018" class="csl-entry">

<span class="nocase">Argelaguet, Ricard et al.</span> 2018. “Multi-Omics
Factor Analysis.” *Molecular Systems Biology* 14 (8): e8124.

</div>

</div>
