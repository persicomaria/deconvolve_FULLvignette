# Single Individual Story: wVec heatmap and lollipop, basic visualization functions for a single trajectory toward a selected CRC attractor individual


- [Purpose](#purpose)
- [Workflow overview](#workflow-overview)
- [Inputs](#inputs)
- [Outputs](#outputs)
- [Assumptions](#assumptions)
- [Methodological decisions](#methodological-decisions)
- [Main functions](#main-functions)
- [Example](#example)
- [Interpretation](#interpretation)

# Purpose

> **Objective.** Describe the scientific objective of this workflow and
> the question it addresses within the deconvolution pipeline.

# Workflow overview

``` mermaid
flowchart TD
    A[Input data] --> B[Processing]
    B --> C[Results]
    C --> D[Biological interpretation]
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

Describe one representative use case. Non-executed code illustrating the
calling pattern:

``` r
# Base & Project paths
BASE_DIR     <- "/home/maria/deconvolve_github_persicomaria/FULL/codechuncks"
RDATA_DIR    <- file.path(BASE_DIR, "ReverseB_Smat_18Sept2025")

# Safely expand tilde for home directory
ROOT_PROJECT <- path.expand("~/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project")

DATA_DIR     <- file.path(ROOT_PROJECT, "data")
SRC_DIR      <- file.path(ROOT_PROJECT, "src")
#FIG_DIR      <- file.path(ROOT_PROJECT, "..", "figures2")
FIG_DIR      <- file.path(ROOT_PROJECT, "figures")

RAW_FOLDER   <- file.path(DATA_DIR, "sis_raw_relAbu_3distances")
CLR_FOLDER   <- file.path(DATA_DIR, "sis_clr_transf_relAbu_5distances")

# ── 2. Source R Scripts ──────────────────────────────────────────────────────
#source(file.path(SRC_DIR, "helpers_pcabiplot.v4.R"))
#source(file.path(SRC_DIR, "load_vector_inclusive.v9.R"))

#source(file.path(SRC_DIR, "wVec2Mat_dVec2Mat.R"))
#source(file.path(SRC_DIR, "make_pca_biplot_v9.R"))
#source(file.path(SRC_DIR, "make_pca_biplot_microbiome.v5.R"))

source(file.path(SRC_DIR, "derive_wVecHeatmap_withModulatedBacteria.R"))

# ── 3. Load Data ─────────────────────────────────────────────────────────────
load(file.path(DATA_DIR, "newNAMSnewNAMSinv.rda"))
load(file.path(DATA_DIR, "CHEMnamsKEGGCMPDwithGlycansWithInv.rda"))
load(file.path(DATA_DIR, "indiStringPairs.rda"))
load(file.path(DATA_DIR, "newSmatrix18Sept2025YesFilterForLowCurrencyMetabNoDupl.rda"))

#load(file.path(DATA_DIR, "indiStringPairs.rda"))

indiStringPairs<-paste0("hea27_",paste0("pat",1:22))
# FIX 3: absolute /home/maria/ paths replaced with here()-based constants
fileNameList_result <- setNames(
  file.path(RDATA_DIR,
            paste0("dcvltn_WvecRescaled_Smat18Sept2025_", indiStringPairs, ".rda")),
  indiStringPairs
)

fileNameList_result2 <- setNames(
  file.path(RDATA_DIR,
            paste0("proc_res_WvecRescaled_ReverseB_smat18Sept2025_",
                   indiStringPairs, ".rda")),
  indiStringPairs
)

#fileNameList_result
```

The new way, the new function dealing with the extras:

``` r
#load(file.path(DATA_DIR, "indiStringPairs.rda"))
source(file.path(SRC_DIR, "derive_wVecHeatmap_withModulatedBacteria.v5.R"))

load("/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/ReverseB_Smat_18Sept2025/dcvltn_WvecRescaled_Smat18Sept2025_hea27_pat19.rda")
 output_hea27_pat19 <- derive_wVecHeatmap_withModulatedBacteria(
   result = result,
   element_name = "hea7_pat19",
   newNAMS = newNAMS,
   add_xtrs_panel = TRUE
 )
```

    Heatmap saved: wVecHeatmapScientName_hea7_pat19.pdf 
    Number of modulated bacteria: 17 

    xtrs panel saved: wVecHeatmapScientName_hea7_pat19_xtrs.pdf 
    Number of xtrs bacteria shown: 32 
    Distance summary table saved: ./relAbu_distanceSummary_allPairs_hea7_pat19.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 3.5 ): 17 

    Top 3 bacteria by distance:
      wHat vs wStart: 411477_Parabacteroides_merdae, 1203611_Alistipes_onderdonkii, 411476_Bacteroides_ovatus 
      wHat vs wRef: 349741_Akkermansia_muciniphila, 411476_Bacteroides_ovatus, 861450_Anaeroglobus_geminatus 
      wRef vs wStart: 411477_Parabacteroides_merdae, 349741_Akkermansia_muciniphila, 411476_Bacteroides_ovatus 

``` r
 modulated_bacteria <- output_hea27_pat19$modulated_bacteria
```

``` r
draw(output_hea27_pat19$heatmap_object)
```

<img
src="sis-basic-visualization-deconvolution-v1_files/figure-commonmark/chunck1a-1.png"
data-fig-align="center" />

``` r
#| echo: true
#| fig-width: !expr 2.5 + max(nchar(rownames(output_hea27_pat19$xtrs_data))) * 0.045
#| fig-height: !expr 6 + nrow(output$xtrs_data) / 150
#| fig-dpi: 300

draw(output_hea27_pat19$xtrs_heatmap_object)
```

![](sis-basic-visualization-deconvolution-v1_files/figure-commonmark/chunck1b-1.png)

``` r
#load(file.path(DATA_DIR, "indiStringPairs.rda"))
source(file.path(SRC_DIR, "derive_wVecHeatmap_withModulatedBacteria.v5.R"))

load("/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/ReverseB_Smat_18Sept2025/dcvltn_WvecRescaled_Smat18Sept2025_hea27_pat6.rda")

output <- derive_wVecHeatmap_withModulatedBacteria(
  result = result,
  element_name = "hea7_pat6",
  newNAMS = newNAMS,
  add_xtrs_panel = TRUE,
  output_pdf = FALSE   # don't write side files; let Quarto capture the plots instead
)
```

    Distance summary table saved: ./relAbu_distanceSummary_allPairs_hea7_pat6.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 3.5 ): 6 

    Top 3 bacteria by distance:
      wHat vs wStart: 411470_Ruminococcus_gnavus, 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus 
      wHat vs wRef: 457424_Bacteroides_fragilis, 411903_Collinsella_aerofaciens, 264199_Streptococcus_thermophilus 
      wRef vs wStart: 411470_Ruminococcus_gnavus, 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus 

``` r
modulated_bacteria <- output$modulated_bacteria
```

``` r
draw(output$heatmap_object)
```

<img
src="sis-basic-visualization-deconvolution-v1_files/figure-commonmark/chunck2a-1.png"
data-fig-align="center" />

``` r
#draw(output$heatmap_object)
```

``` r
#| echo: true
#| fig-width: 3.5
#| fig-height: 8
#| fig-dpi: 300
#| fig-align: center

draw(output$xtrs_heatmap_object)
```

![](sis-basic-visualization-deconvolution-v1_files/figure-commonmark/chunck2b-1.png)

The old way, the old function not dealing with the extras: to see also
the extras in the heatmaps, the user should set the parameter threshold
around 0.5.

``` r
# =============================================================================
# STEP 1.A — Build per-individual raw trajectory CSVs
# =============================================================================
# FIX 4: RAW_FOLDER already defined in chunk0_setup 
dir.create(RAW_FOLDER, showWarnings = FALSE, recursive = TRUE)

all_modulated_bacteria <- list()
all_heatmap_data       <- list()
all_top_bacteria       <- list()

elements <- names(fileNameList_result)

for (ele in elements) {

  cat("\n========================================\n")
  cat("Processing:", ele, "\n")
  cat("========================================\n")

  fpath <- fileNameList_result[ele]
  load(fpath)

  output <- derive_wVecHeatmap_withModulatedBacteria(
    result       = result,
    element_name = ele,
    newNAMS      = newNAMS,
    threshold    = 0.5,
    output_pdf   = TRUE,
    export_distance_table = TRUE,
    output_dir    = paste0(RAW_FOLDER, "/"),   # 
    top_n        = 3
  )

  all_modulated_bacteria[[ele]] <- output$modulated_bacteria
  all_heatmap_data[[ele]]       <- output$heatmap_data
  all_top_bacteria[[ele]]       <- output$top_bacteria

  cat("Found", output$n_modulated, "modulated bacteria\n")
}
```


    ========================================
    Processing: hea27_pat1 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea27_pat1.pdf 
    Number of modulated bacteria: 30 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat1.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 30 

    Top 3 bacteria by distance:
      wHat vs wStart: 411477_Parabacteroides_merdae, 411479_Bacteroides_uniformis, 679935_Alistipes_finegoldii 
      wHat vs wRef: 483216_Bacteroides_eggerthii, 411476_Bacteroides_ovatus, 679935_Alistipes_finegoldii 
      wRef vs wStart: 411477_Parabacteroides_merdae, 483216_Bacteroides_eggerthii, 411476_Bacteroides_ovatus 
    Found 30 modulated bacteria

    ========================================
    Processing: hea27_pat2 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea27_pat2.pdf 
    Number of modulated bacteria: 48 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat2.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 48 

    Top 3 bacteria by distance:
      wHat vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 411462_Dorea_longicatena 
      wHat vs wRef: 997352_Prevotella_nigrescens, 411476_Bacteroides_ovatus, 457424_Bacteroides_fragilis 
      wRef vs wStart: 411477_Parabacteroides_merdae, 997352_Prevotella_nigrescens, 411476_Bacteroides_ovatus 
    Found 48 modulated bacteria

    ========================================
    Processing: hea27_pat3 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea27_pat3.pdf 
    Number of modulated bacteria: 54 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat3.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 54 

    Top 3 bacteria by distance:
      wHat vs wStart: 411477_Parabacteroides_merdae, 1203611_Alistipes_onderdonkii, 537011_Prevotella_copri 
      wHat vs wRef: 411476_Bacteroides_ovatus, 1203611_Alistipes_onderdonkii, 349741_Akkermansia_muciniphila 
      wRef vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 349741_Akkermansia_muciniphila 
    Found 54 modulated bacteria

    ========================================
    Processing: hea27_pat4 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea27_pat4.pdf 
    Number of modulated bacteria: 51 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat4.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 51 

    Top 3 bacteria by distance:
      wHat vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 411479_Bacteroides_uniformis 
      wHat vs wRef: 742726_Barnesiella_intestinihominis, 411477_Parabacteroides_merdae, 445970_Alistipes_putredinis 
      wRef vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 742726_Barnesiella_intestinihominis 
    Found 51 modulated bacteria

    ========================================
    Processing: hea27_pat5 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea27_pat5.pdf 
    Number of modulated bacteria: 48 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat5.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 48 

    Top 3 bacteria by distance:
      wHat vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 657322_Faecalibacterium_prausnitzii 
      wHat vs wRef: 349741_Akkermansia_muciniphila, 515620_Eubacterium_eligens, 411476_Bacteroides_ovatus 
      wRef vs wStart: 411477_Parabacteroides_merdae, 349741_Akkermansia_muciniphila, 411476_Bacteroides_ovatus 
    Found 48 modulated bacteria

    ========================================
    Processing: hea27_pat6 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea27_pat6.pdf 
    Number of modulated bacteria: 37 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat6.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 37 

    Top 3 bacteria by distance:
      wHat vs wStart: 411470_Ruminococcus_gnavus, 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus 
      wHat vs wRef: 457424_Bacteroides_fragilis, 411903_Collinsella_aerofaciens, 264199_Streptococcus_thermophilus 
      wRef vs wStart: 411470_Ruminococcus_gnavus, 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus 
    Found 37 modulated bacteria

    ========================================
    Processing: hea27_pat7 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea27_pat7.pdf 
    Number of modulated bacteria: 39 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat7.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 39 

    Top 3 bacteria by distance:
      wHat vs wStart: 411477_Parabacteroides_merdae, 657322_Faecalibacterium_prausnitzii, 411476_Bacteroides_ovatus 
      wHat vs wRef: 483217_Bacteroides_dorei, 411477_Parabacteroides_merdae, 411903_Collinsella_aerofaciens 
      wRef vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 657322_Faecalibacterium_prausnitzii 
    Found 39 modulated bacteria

    ========================================
    Processing: hea27_pat8 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea27_pat8.pdf 
    Number of modulated bacteria: 38 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat8.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 38 

    Top 3 bacteria by distance:
      wHat vs wStart: 411477_Parabacteroides_merdae, 411479_Bacteroides_uniformis, 411476_Bacteroides_ovatus 
      wHat vs wRef: 435590_Bacteroides_vulgatus, 428128_Eubacterium_siraeum, 411477_Parabacteroides_merdae 
      wRef vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 411479_Bacteroides_uniformis 
    Found 38 modulated bacteria

    ========================================
    Processing: hea27_pat9 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea27_pat9.pdf 
    Number of modulated bacteria: 47 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat9.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 47 

    Top 3 bacteria by distance:
      wHat vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 657322_Faecalibacterium_prausnitzii 
      wHat vs wRef: 657321_Ruminococcus_bromii, 471875_Ruminococcus_lactaris, 742726_Barnesiella_intestinihominis 
      wRef vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 657322_Faecalibacterium_prausnitzii 
    Found 47 modulated bacteria

    ========================================
    Processing: hea27_pat10 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea27_pat10.pdf 
    Number of modulated bacteria: 40 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat10.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 40 

    Top 3 bacteria by distance:
      wHat vs wStart: 411477_Parabacteroides_merdae, 657317_Eubacterium_rectale, 411476_Bacteroides_ovatus 
      wHat vs wRef: 367928_Bifidobacterium_adolescentis, 537937_Bifidobacterium_longum, 657321_Ruminococcus_bromii 
      wRef vs wStart: 411477_Parabacteroides_merdae, 657317_Eubacterium_rectale, 411476_Bacteroides_ovatus 
    Found 40 modulated bacteria

    ========================================
    Processing: hea27_pat11 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea27_pat11.pdf 
    Number of modulated bacteria: 46 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat11.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 46 

    Top 3 bacteria by distance:
      wHat vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 657322_Faecalibacterium_prausnitzii 
      wHat vs wRef: 349741_Akkermansia_muciniphila, 445970_Alistipes_putredinis, 1203611_Alistipes_onderdonkii 
      wRef vs wStart: 411477_Parabacteroides_merdae, 349741_Akkermansia_muciniphila, 411476_Bacteroides_ovatus 
    Found 46 modulated bacteria

    ========================================
    Processing: hea27_pat12 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea27_pat12.pdf 
    Number of modulated bacteria: 52 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat12.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 52 

    Top 3 bacteria by distance:
      wHat vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 411470_Ruminococcus_gnavus 
      wHat vs wRef: 658086_Lachnospiraceae_bacterium_3_1_57FAA_CT1, 657321_Ruminococcus_bromii, 483216_Bacteroides_eggerthii 
      wRef vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 658086_Lachnospiraceae_bacterium_3_1_57FAA_CT1 
    Found 52 modulated bacteria

    ========================================
    Processing: hea27_pat13 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea27_pat13.pdf 
    Number of modulated bacteria: 36 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat13.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 36 

    Top 3 bacteria by distance:
      wHat vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 657322_Faecalibacterium_prausnitzii 
      wHat vs wRef: 428128_Eubacterium_siraeum, 536231_Roseburia_intestinalis, 411463_Eubacterium_ventriosum 
      wRef vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 428128_Eubacterium_siraeum 
    Found 36 modulated bacteria

    ========================================
    Processing: hea27_pat14 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea27_pat14.pdf 
    Number of modulated bacteria: 42 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat14.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 42 

    Top 3 bacteria by distance:
      wHat vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 1203611_Alistipes_onderdonkii 
      wHat vs wRef: 1122976_Porphyromonas_uenonis, 411477_Parabacteroides_merdae, 483217_Bacteroides_dorei 
      wRef vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 1122976_Porphyromonas_uenonis 
    Found 42 modulated bacteria

    ========================================
    Processing: hea27_pat15 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea27_pat15.pdf 
    Number of modulated bacteria: 39 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat15.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 39 

    Top 3 bacteria by distance:
      wHat vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 1123263_Solobacterium_moorei 
      wHat vs wRef: 511680_Butyrivibrio_crossotus, 428128_Eubacterium_siraeum, 626939_Phascolarctobacterium_succinatutens 
      wRef vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 511680_Butyrivibrio_crossotus 
    Found 39 modulated bacteria

    ========================================
    Processing: hea27_pat16 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea27_pat16.pdf 
    Number of modulated bacteria: 42 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat16.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 42 

    Top 3 bacteria by distance:
      wHat vs wStart: 411477_Parabacteroides_merdae, 657322_Faecalibacterium_prausnitzii, 411476_Bacteroides_ovatus 
      wHat vs wRef: 192222_Campylobacter_jejuni, 451640_Catenibacterium_mitsuokai, 411477_Parabacteroides_merdae 
      wRef vs wStart: 411477_Parabacteroides_merdae, 657322_Faecalibacterium_prausnitzii, 411476_Bacteroides_ovatus 
    Found 42 modulated bacteria

    ========================================
    Processing: hea27_pat17 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea27_pat17.pdf 
    Number of modulated bacteria: 45 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat17.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 45 

    Top 3 bacteria by distance:
      wHat vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 657322_Faecalibacterium_prausnitzii 
      wHat vs wRef: 751585_Coprococcus_sp_ART55_1, 483217_Bacteroides_dorei, 411477_Parabacteroides_merdae 
      wRef vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 751585_Coprococcus_sp_ART55_1 
    Found 45 modulated bacteria

    ========================================
    Processing: hea27_pat18 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea27_pat18.pdf 
    Number of modulated bacteria: 39 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat18.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 39 

    Top 3 bacteria by distance:
      wHat vs wStart: 657322_Faecalibacterium_prausnitzii, 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus 
      wHat vs wRef: 367928_Bifidobacterium_adolescentis, 537937_Bifidobacterium_longum, 626939_Phascolarctobacterium_succinatutens 
      wRef vs wStart: 657322_Faecalibacterium_prausnitzii, 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus 
    Found 39 modulated bacteria

    ========================================
    Processing: hea27_pat19 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea27_pat19.pdf 
    Number of modulated bacteria: 35 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat19.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 35 

    Top 3 bacteria by distance:
      wHat vs wStart: 411477_Parabacteroides_merdae, 1203611_Alistipes_onderdonkii, 411476_Bacteroides_ovatus 
      wHat vs wRef: 349741_Akkermansia_muciniphila, 411476_Bacteroides_ovatus, 861450_Anaeroglobus_geminatus 
      wRef vs wStart: 411477_Parabacteroides_merdae, 349741_Akkermansia_muciniphila, 411476_Bacteroides_ovatus 
    Found 35 modulated bacteria

    ========================================
    Processing: hea27_pat20 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea27_pat20.pdf 
    Number of modulated bacteria: 43 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat20.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 43 

    Top 3 bacteria by distance:
      wHat vs wStart: 411477_Parabacteroides_merdae, 657322_Faecalibacterium_prausnitzii, 411476_Bacteroides_ovatus 
      wHat vs wRef: 349741_Akkermansia_muciniphila, 1203611_Alistipes_onderdonkii, 411477_Parabacteroides_merdae 
      wRef vs wStart: 411477_Parabacteroides_merdae, 657322_Faecalibacterium_prausnitzii, 411476_Bacteroides_ovatus 
    Found 43 modulated bacteria

    ========================================
    Processing: hea27_pat21 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea27_pat21.pdf 
    Number of modulated bacteria: 47 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat21.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 47 

    Top 3 bacteria by distance:
      wHat vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 657322_Faecalibacterium_prausnitzii 
      wHat vs wRef: 367928_Bifidobacterium_adolescentis, 445970_Alistipes_putredinis, 879243_Porphyromonas_asaccharolytica 
      wRef vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 367928_Bifidobacterium_adolescentis 
    Found 47 modulated bacteria

    ========================================
    Processing: hea27_pat22 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea27_pat22.pdf 
    Number of modulated bacteria: 51 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat22.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 51 

    Top 3 bacteria by distance:
      wHat vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 537937_Bifidobacterium_longum 
      wHat vs wRef: 657321_Ruminococcus_bromii, 367928_Bifidobacterium_adolescentis, 445970_Alistipes_putredinis 
      wRef vs wStart: 411477_Parabacteroides_merdae, 657321_Ruminococcus_bromii, 411476_Bacteroides_ovatus 
    Found 51 modulated bacteria

``` r
# =============================================================================
# STEP 1.B — CLR transformation of raw trajectory CSVs
# =============================================================================


dir.create(CLR_FOLDER, showWarnings = FALSE, recursive = TRUE)

files <- list.files(
  path       = RAW_FOLDER,
  pattern    = "relAbu_distanceSummary_allPairs_.*\\.csv",
  full.names = TRUE
)

# Build global bacteria set
all_bacteria <- c()
for (f in files) {
  df           <- read.csv(f, stringsAsFactors = FALSE)
  all_bacteria <- union(all_bacteria, df$bacteria)
}
all_bacteria <- sort(all_bacteria)
cat("Total bacteria across cohort:", length(all_bacteria), "\n")
```

    Total bacteria across cohort: 317 

``` r
# Cohort-level pseudocount
all_nonzero_vals <- c()
for (f in files) {
  df       <- read.csv(f, stringsAsFactors = FALSE)
  obs_vals <- c(df$wStart, df$wRef)
  obs_vals <- obs_vals[obs_vals > 0]
  all_nonzero_vals <- c(all_nonzero_vals, obs_vals)
}
cohort_min  <- min(all_nonzero_vals)
pseudocount <- min(cohort_min / 10, 1e-6)
cat("Cohort minimum non-zero value:", cohort_min, "\n")
```

    Cohort minimum non-zero value: 0.001008226 

``` r
cat("Pseudocount used for zero replacement:", pseudocount, "\n")
```

    Pseudocount used for zero replacement: 1e-06 

``` r
# ── Helper functions ─────────────────────────────────────────────────────────
aitchison_distance <- function(clr1, clr2) sqrt(sum((clr1 - clr2)^2))

safe_transform <- function(comp_vector, comp_name = "unknown", pc = pseudocount) {
  comp_vector[comp_vector < 0] <- 0
  if (sum(comp_vector) == 0) {
    cat("    Warning:", comp_name, "is all zeros, using uniform distribution\n")
    comp_vector <- rep(1, length(comp_vector))
  }
  comp_vector[comp_vector == 0] <- pc
  comp_closed <- comp_vector / sum(comp_vector)
  if (any(comp_closed <= 0)) stop(paste("Cannot proceed with log transformation:", comp_name))
  log_comp <- log(comp_closed)
  if (any(is.nan(log_comp)) || any(is.infinite(log_comp)))
    stop(paste("Log transformation failed:", comp_name))
  clr_comp <- log_comp - mean(log_comp)
  as.vector(clr_comp)
}

safe_transform_estimated <- function(comp_vector, comp_name = "wHat", pc = pseudocount) {
  comp_vector[comp_vector < 0] <- 0
  if (sum(comp_vector) == 0) {
    cat("    Warning:", comp_name, "is all zeros, using uniform distribution\n")
    comp_vector <- rep(1, length(comp_vector))
  }
  comp_vector[comp_vector < pc] <- pc
  comp_closed <- comp_vector / sum(comp_vector)
  if (any(comp_closed <= 0)) stop(paste("Cannot proceed with log transformation:", comp_name))
  log_comp <- log(comp_closed)
  if (any(is.nan(log_comp)) || any(is.infinite(log_comp)))
    stop(paste("Log transformation failed:", comp_name))
  clr_comp <- log_comp - mean(log_comp)
  as.vector(clr_comp)
}

process_individual <- function(file_path, bacteria_universe, pc = pseudocount) {
  df <- read.csv(file_path, stringsAsFactors = FALSE)
  individual_id <- gsub(
    "relAbu_distanceSummary_allPairs_|\\.csv", "",
    basename(file_path)
  )
  wStart <- rep(0, length(bacteria_universe)); names(wStart) <- bacteria_universe
  wHat   <- rep(0, length(bacteria_universe)); names(wHat)   <- bacteria_universe
  wRef   <- rep(0, length(bacteria_universe)); names(wRef)   <- bacteria_universe

  match_idx        <- match(df$bacteria, bacteria_universe)
  wStart[match_idx] <- df$wStart
  wHat[match_idx]   <- df$wHat
  wRef[match_idx]   <- df$wRef

  wStart_clr <- safe_transform(wStart,          "wStart", pc)
  wRef_clr   <- safe_transform(wRef,            "wRef",   pc)
  wHat_clr   <- safe_transform_estimated(wHat,  "wHat",   pc)

  dist_wHat_wStart <- aitchison_distance(wHat_clr, wStart_clr)
  dist_wHat_wRef   <- aitchison_distance(wHat_clr, wRef_clr)
  dist_wRef_wStart <- aitchison_distance(wRef_clr, wStart_clr)

  E_micro   <- 1 - (dist_wHat_wRef   / dist_wRef_wStart)
  eta_micro <-      dist_wRef_wStart  / dist_wHat_wStart
  if (!is.finite(E_micro))   E_micro   <- NA
  if (!is.finite(eta_micro)) eta_micro <- NA

  feature_names <- c(paste0("Start_", bacteria_universe),
                     paste0("Hat_",   bacteria_universe),
                     paste0("Ref_",   bacteria_universe))
  final_vector  <- c(wStart_clr, wHat_clr, wRef_clr)

  output_df <- data.frame(
    individual                 = individual_id,
    E_micro                    = E_micro,
    eta_micro                  = eta_micro,
    aitchison_dist_wHat_wStart = dist_wHat_wStart,
    aitchison_dist_wHat_wRef   = dist_wHat_wRef,
    aitchison_dist_wRef_wStart = dist_wRef_wStart,
    t(final_vector)
  )
  colnames(output_df)[-(1:6)] <- feature_names
  output_df
}

# Process all individuals
for (f in files) {
  cat("Processing:", f, "\n")
  individual_id <- gsub(
    "relAbu_distanceSummary_allPairs_|\\.csv", "",
    basename(f)
  )
  processed_df <- process_individual(f, all_bacteria)
  output_file  <- file.path(
    CLR_FOLDER,
    paste0("clr_transformed_zerosRplcmnt_", individual_id, ".csv")
  )
  write.csv(processed_df, output_file, row.names = FALSE)
  cat("  → Saved:", output_file, "\n")
  cat("     E_micro   (effectiveness):", round(processed_df$E_micro,   4), "\n")
  cat("     eta_micro (efficiency)    :", round(processed_df$eta_micro, 4), "\n")
}
```

    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat1.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat1.csv 
         E_micro   (effectiveness): 0.0154 
         eta_micro (efficiency)    : 1.5081 
    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat10.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat10.csv 
         E_micro   (effectiveness): -0.0358 
         eta_micro (efficiency)    : 1.4452 
    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat11.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat11.csv 
         E_micro   (effectiveness): -0.0552 
         eta_micro (efficiency)    : 1.3724 
    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat12.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat12.csv 
         E_micro   (effectiveness): -0.0685 
         eta_micro (efficiency)    : 1.8253 
    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat13.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat13.csv 
         E_micro   (effectiveness): -0.0279 
         eta_micro (efficiency)    : 1.3655 
    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat14.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat14.csv 
         E_micro   (effectiveness): -0.1388 
         eta_micro (efficiency)    : 1.2564 
    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat15.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat15.csv 
         E_micro   (effectiveness): -0.002 
         eta_micro (efficiency)    : 1.5053 
    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat16.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat16.csv 
         E_micro   (effectiveness): -0.06 
         eta_micro (efficiency)    : 1.5686 
    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat17.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat17.csv 
         E_micro   (effectiveness): -0.0339 
         eta_micro (efficiency)    : 1.4374 
    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat18.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat18.csv 
         E_micro   (effectiveness): -0.0293 
         eta_micro (efficiency)    : 1.3392 
    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat19.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat19.csv 
         E_micro   (effectiveness): -0.039 
         eta_micro (efficiency)    : 1.1798 
    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat2.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat2.csv 
         E_micro   (effectiveness): -0.0641 
         eta_micro (efficiency)    : 1.5734 
    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat20.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat20.csv 
         E_micro   (effectiveness): -0.025 
         eta_micro (efficiency)    : 1.4823 
    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat21.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat21.csv 
         E_micro   (effectiveness): -0.1087 
         eta_micro (efficiency)    : 1.4191 
    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat22.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat22.csv 
         E_micro   (effectiveness): -0.059 
         eta_micro (efficiency)    : 1.3647 
    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat3.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat3.csv 
         E_micro   (effectiveness): -0.038 
         eta_micro (efficiency)    : 1.551 
    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat4.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat4.csv 
         E_micro   (effectiveness): -0.0438 
         eta_micro (efficiency)    : 1.7221 
    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat5.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat5.csv 
         E_micro   (effectiveness): -0.0323 
         eta_micro (efficiency)    : 1.5414 
    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat6.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat6.csv 
         E_micro   (effectiveness): -0.009 
         eta_micro (efficiency)    : 1.7418 
    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat7.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat7.csv 
         E_micro   (effectiveness): -0.0572 
         eta_micro (efficiency)    : 1.4238 
    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat8.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat8.csv 
         E_micro   (effectiveness): -0.0632 
         eta_micro (efficiency)    : 1.4152 
    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat9.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat9.csv 
         E_micro   (effectiveness): -0.0437 
         eta_micro (efficiency)    : 1.6221 

``` r
cat("\nAll files processed successfully!\n")
```


    All files processed successfully!

``` r
# =============================================================================
# chunck1 — Data preparation for wVec heatmaps and other workflows (traj HM)
# Depends on: chunk0_setup.R (conflicted, libraries, path constants)
# Produces:
#   RAW_FOLDER/  relAbu_distanceSummary_allPairs_<id>.csv  (one per patient pair)
#   CLR_FOLDER/  clr_transformed_zerosRplcmnt_<id>.csv     (one per patient pair)
#   pdf files with wVec heatmaps in root project dir       (one per patient pair)
# =============================================================================
```

# Interpretation

Explain how the outputs should be read — computationally (what the
numbers mean) and biologically (what they imply for the CRC cohort).

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-argelaguet2018" class="csl-entry">

<span class="nocase">Argelaguet, Ricard et al.</span> 2018. “Multi-Omics
Factor Analysis.” *Molecular Systems Biology* 14 (8): e8124.

</div>

</div>
