# microbiomeDeconvolution: vignettes and analysis documentation

- [Overview](#overview)
- [How to reproduce](#how-to-reproduce)
  - [Get the code](#get-the-code)
  - [Get the data](#get-the-data)
  - [Install the software](#install-the-software)
  - [Render the documents](#render-the-documents)
- [Documents](#documents)
  - [Data preparation (`Preamble/`)](#data-preparation-preamble)
  - [Simulations (`ResultsSimulation/`)](#simulations-resultssimulation)
  - [CRC application (`ResultsCRC/`)](#crc-application-resultscrc)
  - [Schematics](#schematics)

# Overview

Welcome to the documentation for the `microbiomeDeconvolution` project,
application section. This page indexes the companion Quarto notebooks
that reproduce the figures and tables of the Results section of the
publication *microbiomeDeconvolution: reference-guided reconstruction of
microbial communities towards target metabolic potential*.

Readers interested in the core method and its general use can start
here: <https://github.com/persicomaria/testing_dcvltn_project/>.

Readers interested in the application example (colorectal cancer, CRC,
cohort of Wirbel et al.) can follow the links below. They are grouped as
in the manuscript: data preparation, simulations, and the CRC
application at the individual and cohort level.

------------------------------------------------------------------------

# How to reproduce

## Get the code

``` bash
git clone https://github.com/persicomaria/deconvolve_FULLvignette.git
cd deconvolve_FULLvignette
```

## Get the data

- Most inputs are part of the repository, in `data/` and `extdata/`.

- The deconvolution results of the 32 best healthy–CRC pairs (one per
  healthy individual) are in `data/optimal_traj_dcvltn_res/`. To check
  them:

  ``` bash
  cd data/optimal_traj_dcvltn_res && md5sum -c optimal_pairs_md5.txt
  ```

- The deconvolution results of all 704 healthy–CRC pairs (32 healthy ×
  22 CRC individuals) are archived on Zenodo:
  [doi:10.5281/zenodo.XXXXXXX](https://doi.org/10.5281/zenodo.XXXXXXX).
  They are needed only to repeat the selection of the best pair for each
  healthy individual. The documents that need them download them
  automatically; to download them by hand (into
  `data/dcvltn_results_2Oct2026/`), run from anywhere inside the
  repository:

  ``` bash
  Rscript src/download_dcvltn_results.R
  ```

## Install the software

The analyses were run with R 4.6.1 and Quarto \[version\] on Ubuntu
24.04. The exact package versions used by each document are listed in
the `sessionInfo.txt` file of its `results/` folder, or at the end of
the rendered document.

``` r
install.packages(c("dplyr", "tidyr", "tibble", "readr", "ggplot2", "ggrepel",
                   "RColorBrewer", "circlize", "umap", "cluster", "knitr", "rmarkdown"))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("MOFA2", "mixOmics", "ComplexHeatmap"))
```

Python is needed only to retrain the MOFA model (see below), with
`mofapy2` 0.7.3:

``` bash
conda create -n mofa_env python=3.10
conda activate mofa_env
pip install mofapy2==0.7.3
```

A conda environment called `mofa_env` is found automatically; otherwise
set `RETICULATE_PYTHON` (for example in `~/.Renviron`) to its Python.

## Render the documents

Each document is a Quarto notebook. Render it from its own folder, for
example:

``` bash
cd "docs/ResultsCRC/Latent-factors-capture-coordinated-microbial–metabolic-trajectory-patterns"
quarto render 01_mofa_model_22Oct2026.qmd
```

Within a section, render the documents in the order of their number
prefix (01, 02, 03, …). The documents find the project folder by
themselves (the first folder above them that contains `data/` and
`src/`); set the environment variable `MOFA_PROJECT_ROOT` to override.

**Latent factors.** The fitted MOFA model is provided
(`data/mofa_lock_5Oct2026.rds`), so documents 02 and 03 can be rendered
directly, without Python. Document 01 derives that model: it reuses the
cached results in `data/mofa_runs_5Oct2026/` and retrains the models
(Python required) only where a cache is missing. Retraining with the
fixed seeds reproduces the same factors.

------------------------------------------------------------------------

# Documents

## Data preparation (`Preamble/`)

From the raw cohort data to the deconvolution results.

- [Processing of the Gupta and Wirbel CRC
  data](Preamble/1_1_gupta_wirbel_crc_processing_v2.md)
- [Generation of the S matrix](Preamble/1_2_generation_of_s_matrix.md)
- [Preparation of the annotation
  vectors](Preamble/1_3_prepare_annotation_vectorsv2.md)
- [Generation of the deconvolution
  results](Preamble/1_5_generate_deconvolution_resultsv2.md)
- [Taxon metabolic potential
  (PCA)](Preamble/0_4_taxon_metabolic_potential_pca.md)

## Simulations (`ResultsSimulation/`)

- [Simulations](ResultsSimulation/01_Simulations.md)
- [Summary and
  visualisation](ResultsSimulation/02_Summary_and_visualisation.md)

## CRC application (`ResultsCRC/`)

### Reference selection

- [Reference selection and variability in reconstruction
  performance](ResultsCRC/ReferenceSelectionAndVariabilityInReconstructionPerformance/01_reference_selection_reconstruction_v4.md)

### Individual level

*Dissecting reference-guided reconstruction at the individual level.*

- [KEGG module activity provides a functional interpretation of
  individual
  reconstruction](ResultsCRC/Dissecting%20reference-guided%20reconstruction%20at%20the%20individual%20level/KEGG%20module%20activity%20provides%20a%20functional%20interpretation%20of%20individual%20reconstruction/KEGG_module_activity_individual_reconstruction.md)
- Metabolite-level contributions reveal how individual taxa shape the
  reconstructed metabolic profile *(in preparation)*

### Cohort level

- [Cohort-level
  reconstruction](ResultsCRC/Cohort_level_reconstruction/Cohort_level_reconstruction.md)
- [Cohort-level patterns of KEGG module
  activity](ResultsCRC/Cohort-level%20patterns%20of%20KEGG%20module%20activity/Cohort_level_patterns_of_KEGG_module_activity.md)
- [Cohort-level
  equifinality](ResultsCRC/Cohort_level_equifinality/Equifinality_pat12.md)
- **Latent factors capture coordinated microbial–metabolic patterns
  across trajectories**
  1.  [Deriving the MOFA
      model](ResultsCRC/Latent-factors-capture-coordinated-microbial–metabolic-trajectory-patterns/01_mofa_model_22Oct2026.md)
  2.  [Factors and reconstruction
      routes](ResultsCRC/Latent-factors-capture-coordinated-microbial–metabolic-trajectory-patterns/02_factors_routes_mofa_final.md)
  3.  [Multipanel
      figures](ResultsCRC/Latent-factors-capture-coordinated-microbial–metabolic-trajectory-patterns/03_draw_multipanelFig20.md)

## Schematics

- [Schematics](schematics/schematics.md)
