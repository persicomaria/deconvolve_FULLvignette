# microbiomeDeconvolution: reference-guided reconstruction of microbial communities towards a target metabolic potential

Maria Persico<sup>1</sup>, Daniela De Canditiis<sup>2</sup>, Kateřina Šumberová<sup>1</sup>, Eva Budinská<sup>1</sup>

<sup>1</sup> RECETOX, Faculty of Science, Masaryk University, Brno, Czech Republic<br>
<sup>2</sup> Istituto per le Applicazioni del Calcolo (IAC), CNR, Italy

2026-12-14

> Community metabolic potential is an emergent yet decomposable property. microbiomeDeconvolution enables reference-guided inverse design of personalized microbiomes.

<p align="center">
  <img src="schematic/newoverview-highres.png" width="950"/>
</p>


## Navigation

- [Overview](#overview)
- [How to reproduce](#how-to-reproduce)
  - [Get the code](#get-the-code)
  - [Get the data](#get-the-data)
  - [Install the software](#install-the-software)
  - [Render the documents](#render-the-documents)
- [Documents](#documents)
  - [0 · Simulations
    (`0_ResultsSimulation/`)](#0--simulations-0_resultssimulation)
  - [1 · CRC application
    (`1_ResultsCRC/`)](#1--crc-application-1_resultscrc)
  - [Schematics](#schematics)

# Overview

Welcome to the documentation for the `microbiomeDeconvolution` project,
application section. This page indexes the companion Quarto notebooks
that reproduce the figures and tables of the Results section of the
publication *microbiomeDeconvolution: reference-guided reconstruction of
microbial communities towards a target metabolic potential*.

Readers interested in the derivation of microbial program dictionaries
from their own list of taxa can use these two repositories:
<https://github.com/persicomaria/deconvolve_msmp/> and
<https://github.com/sumberovak/SmatGenerating/>.

Readers interested in the simulation design and application example
(colorectal cancer, CRC, cohort of Wirbel et al.) can follow the links
below. They are grouped as in the manuscript: simulations, then the CRC
application, from data preparation to the individual and the cohort
level.

``` mermaid
flowchart LR
    SIM["0 · Simulations"]
    PRE["1.0 · Preamble<br>data preparation"]
    REF["1.1 · Reference selection"]
    IND["1.2 · Individual level"]
    COH["1.3 · Cohort level"]
    PRE --> REF --> IND --> COH
```

Every notebook follows the same structure (purpose, workflow overview,
inputs and outputs, assumptions, methodological decisions, analysis,
interpretation). Tables and R objects it produces are in the `results/`
folder next to it, figures in `figures/`.

------------------------------------------------------------------------

# How to reproduce

## Get the code

The data files are stored with [Git LFS](https://git-lfs.com): install
it and run `git lfs install` **before** cloning, otherwise the `.rda`
files are small text placeholders and R reports *“bad restore file magic
number”* (in an existing clone, run `git lfs pull`).

``` bash
git lfs install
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
  22 CRC individuals) are archived on Zenodo
  ([doi:10.5281/zenodo.25721120](https://doi.org/10.5281/zenodo.25721120)),
  with a copy on Figshare
  ([dataset page](https://figshare.com/articles/dataset/deconvolution_results_for_the_microbiomeDeconvolution_project_CRC_application_section_To_understand_the_method_please_read_i_microbiomeDeconvolution_reference-guided_reconstruction_of_microbial_communities_towards_a_target_metabolic_potenti/35243200),
  [doi:10.6084/m9.figshare.35243200](https://doi.org/10.6084/m9.figshare.35243200)).
  They are needed only to repeat the selection of the best pair for each
  healthy individual. To download them into
  `data/dcvltn_results_2Oct2026/`, run from anywhere inside the
  repository:

  ``` bash
  bash scripts/download_dcvltn_results.sh
  ```

- To check that every notebook finds its inputs:

  ``` bash
  bash scripts/check_repo_files.sh
  ```

## Install the software

The analyses were run with R 4.6.1 and Quarto 1.10.19 on Ubuntu
24.04. The exact package versions used by each document are listed in
the `sessionInfo.txt` file of its `results/` folder, or at the end of
the rendered document.

``` r
install.packages(c("dplyr", "tidyr", "tibble", "readr", "ggplot2", "ggrepel",
                   "RColorBrewer", "circlize", "umap", "cluster", "knitr", "rmarkdown"))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("MOFA2", "mixOmics", "ComplexHeatmap", "KEGGREST"))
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
cd docs/1_ResultsCRC/3_Cohort_level_analysis/3_3_Latent_factors_capture_coordinated_microbial_metabolic_trajectory_patterns
quarto render 6_1_mofa_model.qmd --to gfm
```

Within a section, render the documents in the order of their number
prefix. The documents find the project folder by themselves (the first
folder above them that contains `data/` and `src/`); set the environment
variable `PROJECT_ROOT_OVERRIDE` to override.

**Latent factors.** The fitted MOFA model is provided
(`data/mofa_lock.rds`), so the second and third MOFA documents can be
rendered directly, without Python. The first one derives that model: it
trains the models (Python required), stores the results in
`data/mofa_runs/` and reuses them in later renders. Retraining with the
fixed seeds reproduces the same factors.

**KEGG module definitions.** The module definitions used in the results
are frozen in `data/keggModules_detailed_flat.rda` (557 modules,
downloaded from KEGG on 6 January 2026). Document 0.6 checks them and
can build an updated version from the current KEGG release
(`quarto render 0_6_kegg_module_definitions.qmd -P rebuild:true`)
without overwriting the frozen one.

------------------------------------------------------------------------

# Documents

## 0 · Simulations (`0_ResultsSimulation/`)

- [Ground-truth
  communities](docs/0_ResultsSimulation/00_Ground_truth.md)
- [Simulations](docs/0_ResultsSimulation/01_Simulations.md)
- [Tidy tables of the
  results](docs/0_ResultsSimulation/02_Tidy_results.md)
- [Figures and abundance
  analysis](docs/0_ResultsSimulation/03_Figures_and_abundance.md)

## 1 · CRC application (`1_ResultsCRC/`)

### 1.0 · Data preparation (`0_Preamble/`)

From the raw cohort data to the deconvolution results.

- 0.1 [Processing and taxonomic curation of the Gupta–Wirbel CRC
  dataset](docs/1_ResultsCRC/0_Preamble/0_1_gupta_wirbel_crc_processing.md)
- 0.2 [Generation of the S
  matrix](docs/1_ResultsCRC/0_Preamble/0_2_generation_of_s_matrix.md)
- 0.3 [Preparation of the annotation
  vectors](docs/1_ResultsCRC/0_Preamble/0_3_prepare_annotation_vectors.md)
- 0.4 [Taxon metabolic potential
  (PCA)](docs/1_ResultsCRC/0_Preamble/0_4_taxon_metabolic_potential_pca.md)
- 0.5 [Generation of the deconvolution
  results](docs/1_ResultsCRC/0_Preamble/0_5_generate_deconvolution_results.md)
- 0.6 [KEGG module
  definitions](docs/1_ResultsCRC/0_Preamble/0_6_kegg_module_definitions.md)
- 0.7 [Cohort
  characteristics](docs/1_ResultsCRC/0_Preamble/0_7_cohort_characteristics.md)

### 1.1 · Reference selection

- [Reference selection and variability in reconstruction
  performance](docs/1_ResultsCRC/1_ReferenceSelectionAndVariabilityInReconstructionPerformance/01_reference_selection_reconstruction.md)

### 1.2 · Individual level

*Dissecting reference-guided reconstruction at the individual level.*

- 2.1 [Metabolite-level contributions reveal how individual taxa shape
  the reconstructed metabolic
  profile](docs/1_ResultsCRC/2_Dissecting_reference-guided_reconstruction_at_the_individual_level/2_1_Metabolite_level_contributions/Metabolite_level_contributions.md)
- 2.2
  [Equifinality](docs/1_ResultsCRC/2_Dissecting_reference-guided_reconstruction_at_the_individual_level/2_2_Equifinality/Equifinality_pat12.md)
- 2.3 [KEGG module activity provides a functional interpretation of
  individual
  reconstruction](docs/1_ResultsCRC/2_Dissecting_reference-guided_reconstruction_at_the_individual_level/2_3_KEGG_module_activity/KEGG_module_activity_individual_reconstruction.md)

### 1.3 · Cohort level

- 3.1 [Cohort-level
  reconstruction](docs/1_ResultsCRC/3_Cohort_level_analysis/3_1_Cohort_level_reconstruction/Cohort_level_reconstruction.md)
- 3.2 [Cohort-level patterns of KEGG module
  activity](docs/1_ResultsCRC/3_Cohort_level_analysis/3_2_Cohort-level_patterns_of_KEGG_module_activity/Cohort_level_patterns_of_KEGG_module_activity.md)
- 3.3 **Latent factors capture coordinated microbial–metabolic patterns
  across trajectories**
  1.  [Deriving the MOFA
      model](docs/1_ResultsCRC/3_Cohort_level_analysis/3_3_Latent_factors_capture_coordinated_microbial_metabolic_trajectory_patterns/6_1_mofa_model.md)
  2.  [Factors and reconstruction
      routes](docs/1_ResultsCRC/3_Cohort_level_analysis/3_3_Latent_factors_capture_coordinated_microbial_metabolic_trajectory_patterns/6_2_factors_routes_mofa.md)
  3.  [Multipanel
      figures](docs/1_ResultsCRC/3_Cohort_level_analysis/3_3_Latent_factors_capture_coordinated_microbial_metabolic_trajectory_patterns/6_3_draw_multipanel_figure.md)

## Schematics

The three figures below show how `microbiomeDeconvolution` works, from
the definition of the communities to the analysis of the results. Click
on a figure to enlarge it.

### Figure 1 · Concept of the microbiomeDeconvolution framework

The framework can be applied to controlled communities, such as those
established in bioreactors, and to microbiome data from cohort studies.
Each reconstruction needs a *reference community*, whose predicted
metabolic potential is the target, and a set of *admissible taxa* from
which the new community can be assembled. In cohort studies, a *starting
community* is also specified: its taxa can increase, decrease or be
eliminated, and an optional set of additional taxa (*extras*) can be
introduced.

![Figure 1: scheme of the concept of the microbiomeDeconvolution framework](schematic/Figure1_microbiomeDeconvolve_framework_v6.png)

### Figure 2 · Overview of the microbiome reconstruction framework

The reference community defines the target metabolic profile, and the
admissible dictionary defines the microorganisms available. Simplex-constrained
least squares estimates the relative abundances whose
metabolic potential best approximates the target. Only the metabolic
profile of the reference is used, not its taxonomic composition, so the
reconstructed community can contain different taxa.

![Figure 2: overview of the microbiome reconstruction framework](schematic/Figure3Framework-deconvolution_v2.png)

### Figure 3 · Generation of taxon- and community-specific metabolic potential profiles

How the taxon profiles (matrix *S*) and the community profile (*d = Sw*)
used above are derived. These preparatory steps are described in the
Materials and methods of the manuscript and in the
[`deconvolve_msmp`](https://github.com/persicomaria/deconvolve_msmp)
repository.

![Figure 3: generation of taxon- and community-specific metabolic potential profiles](schematic/Figure_2_v2.png)

---

# Citation

If you use this repository, please cite:

Maria Persico, Daniela De Canditiis, Kateřina Šumberová, Eva Budinská
<https://zenodo.org/records/25198835>

Paper reference: (paper reference)

# Acknowledgements

ONCOBIOME project
<https://www.oncobiome.eu>

---
