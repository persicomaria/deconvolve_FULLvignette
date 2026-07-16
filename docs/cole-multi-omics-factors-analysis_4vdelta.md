# Cohort Level: multi omics factors analysis


- [Purpose](#purpose)
- [Workflow overview](#workflow-overview)
- [Inputs](#inputs)
- [Outputs](#outputs)
- [Assumptions](#assumptions)
- [Methodological decisions](#methodological-decisions)
- [Main functions](#main-functions)
- [Example](#example)
- [Interpretation](#interpretation)
- [Appendix](#appendix)
- [References](#references)

# Purpose

> **Objective.** Describe the scientific objective of this workflow and
> the question it addresses within the deconvolution pipeline.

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
|-------|---------------|-------------|
|       |               |             |

# Outputs

| Output | Type | Description |
|--------|------|-------------|
|        |      |             |

# Assumptions

> [!NOTE]
>
> List the assumptions that must hold before executing this workflow
> (e.g. upstream objects that must be in the R environment,
> pre-processing steps that must have completed).

# Methodological decisions

Explain the principal methodological choices adopted in this workflow
and their rationale (e.g. distance metric, clustering algorithm, colour
scale).

# Main functions

| Function / source | Role |
|-------------------|------|
|                   |      |

# Example

``` r
PROJECT_ROOT <- "/home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks"
SRC_DIR <- file.path(PROJECT_ROOT, "src")
DATA_DIR <- file.path(PROJECT_ROOT, "DataRR")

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
str(mofa2_data)
```

    List of 2
     $ Microbiome : num [1:951, 1:32] -2.7 -2.7 -2.7 -2.7 -2.7 ...
      ..- attr(*, "dimnames")=List of 2
      .. ..$ : chr [1:951] "Start_1002367_Prevotella_stercorea" "Start_1006003_Citrobacter_freundii" "Start_1032069_Campylobacter_ureolyticus" "Start_1034346_Clostridiaceae_bacterium_JC118" ...
      .. ..$ : chr [1:32] "hea1_pat17" "hea10_pat13" "hea11_pat18" "hea12_pat10" ...
     $ Metabolites: num [1:258, 1:32] 0 0 3.02 -3.05 0 ...
      ..- attr(*, "dimnames")=List of 2
      .. ..$ : chr [1:258] "dref_(S)-Methylmalonyl-CoA_C00683" "dref_1,2-Diacyl-sn-glycerol_C00641" "dref_2-Deoxy-D-ribose 1-phosphate_C00672" "dref_2-Oxoglutarate_C00026" ...
      .. ..$ : chr [1:32] "hea1_pat17" "hea10_pat13" "hea11_pat18" "hea12_pat10" ...

``` r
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
# 1. Extract and explicitly name the 4 non-redundant semantic views
semantic_4viewsOptionB <- list(
  Microbiome_Prediction = as.matrix(mofa2_data_semantic_6viewsPairOfMatDiff$wstart_what),
  Microbiome_Error      = as.matrix(mofa2_data_semantic_6viewsPairOfMatDiff$what_wref),
  Metabolite_Prediction = as.matrix(mofa2_data_semantic_6viewsPairOfMatDiff$dstart_dhat),
  Metabolite_Error      = as.matrix(mofa2_data_semantic_6viewsPairOfMatDiff$dhat_dref)
)

# 2. Create the untrained MOFA object
semantic_mofa_obj <- create_mofa(semantic_4viewsOptionB)

data_opts  <- get_default_data_options(semantic_mofa_obj)
model_opts <- get_default_model_options(semantic_mofa_obj)
train_opts <- get_default_training_options(semantic_mofa_obj)

# Set execution parameters safely
model_opts$num_factors <- 5
train_opts$seed        <- 42
train_opts$maxiter     <- 1000
train_opts$verbose     <- TRUE

# 4. Prepare the model structure
semantic_mofa_obj <- prepare_mofa(
  object           = semantic_mofa_obj,
  data_options     = data_opts,
  model_options    = model_opts,
  training_options = train_opts
)

# 5. Run the model and save the HDF5 output
semantic_integrated_model <- run_mofa(
  object  = semantic_mofa_obj, 
  outfile = "mofa_semantic_4views_OptionB_nf5.hdf5"
)
save(semantic_integrated_model,file="/home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/semantic_integrated_model.rda")

#save(semantic_mofa_obj,file="/home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/DataRR/semantic_mofa_obj_4viewsOptionB.rda")
```

``` r
load(file.path(DATA_DIR, "semantic_mofa_obj_4viewsDeltaOptionB.rda"))
# 3. Fetch and customize options
```

``` r
#library(MOFA2)
library(ggplot2)
library(dplyr)
library(ComplexHeatmap) # Perfect for beautiful metadata heatmaps
load(file.path(PROJECT_ROOT, "semantic_integrated_model.rda"))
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

load(file.path(PROJECT_ROOT, "semantic_integrated_model.rda"))
load(file.path(DATA_DIR, "pred_err_matrix.rda"))
load(file.path(DATA_DIR, "indiStringPairs.rda"))
 #load(file.path(DATA_DIR, "semantic_integrated_model.rda"))


source(file.path(SRC_DIR, "mofa_dGRNLR_build_metadata_optimal.R"))

# 1. Load your verified Option B model
#mofa_model <- load_model("mofa_semantic_4views_OptionB_nf6.hdf5")
mofa_model<-semantic_integrated_model
# 2. CLASSIC DIAGNOSTIC 1: Variance Explained
# Generates a tile plot showing R2 per view per factor
plot_variance_explained(mofa_model, max_r2 = 15) 
```

![](cole-multi-omics-factors-analysis_4vdelta_files/figure-commonmark/chunck7-1.png)

``` r
# 3. CLASSIC DIAGNOSTIC 2: Factor Correlation
# Confirms that your factors are highly orthogonal (no redundant dimensions)
plot_factor_cor(mofa_model)
```

![](cole-multi-omics-factors-analysis_4vdelta_files/figure-commonmark/chunck7-2.png)

``` r
metadata <- build_mofa_metadata_optimal_trajectories(
  indiStringPairs  = indiStringPairs,
  wirbel_csv_path  = "/home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/DataRR/wirbel_meta.csv", #"./DataRR/wirbel_meta.csv",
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

![](cole-multi-omics-factors-analysis_4vdelta_files/figure-commonmark/chunck7-3.png)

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

![](cole-multi-omics-factors-analysis_4vdelta_files/figure-commonmark/chunck7-4.png)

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

![](cole-multi-omics-factors-analysis_4vdelta_files/figure-commonmark/chunck7-5.png)

``` r
################# creative plot 3

# Replace "Factor1" with whichever factor correlated most with error in your heatmap
target_factor <- "Factor1" 
target_factor <- "Factor2"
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

![](cole-multi-omics-factors-analysis_4vdelta_files/figure-commonmark/chunck7-6.png)

``` r
#knitr::include_graphics(
    #file.path(FIG_DIR, "figure1.png")
#)
```

# Interpretation

Explain how the outputs should be read — computationally (what the
numbers mean) and biologically (what they imply for the CRC cohort).

# Appendix

# References

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-argelaguet2018" class="csl-entry">

<span class="nocase">Argelaguet, Ricard et al.</span> 2018. “Multi-Omics
Factor Analysis.” *Molecular Systems Biology* 14 (8): e8124.

</div>

</div>
