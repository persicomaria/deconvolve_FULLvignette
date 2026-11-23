# microbiomeDeconvolution Vignettes & Analysis Documentation


- [Overview](#overview)
  - [Preamble to post deconvolution
    analysis](#preamble-to-post-deconvolution-analysis)
  - [Single Individual Story
    (`SingleIndividualStory/`)](#single-individual-story-singleindividualstory)
  - [Cohort Level Analysis
    (`CohortLevelAnalysis/`)](#cohort-level-analysis-cohortlevelanalysis)

# Overview

Welcome to the documentation for the `microbiomeDeconvolution` project,
application section. This page indexes the companion vignettes aimed at
reproducibility of figures in the Result section of the publication
`microbiomeDeconvolution: reference-guided reconstruction of microbial communities towards target metabolic potential`.
The reader interested in understanding the main core function and
general usability of `microbiomeDeconvolution` method might want to have
a look here: <https://github.com/persicomaria/testing_dcvltn_project/>.

The reader interested in the application example (CRC study with cohort
`Wirbel`) will follow the links provided in this index pointing to a set
of quarto R notebooks reporting the proposed analysis across
single-individual and cohort-level workflows.

------------------------------------------------------------------------

## Preamble to post deconvolution analysis

Relationships between starting, reference, and reconstructed microbiome
profiles in compositional and metabolic-potential space.

- **Microbiome & Metabolomics Integration:**
  - [Microbiome & Metabolomes PCA Biplot
    v4](CohortLevelAnalysis/cl-microbiome-metabolomes-pca-biplot-v4.md)

------------------------------------------------------------------------

## Single Individual Story (`SingleIndividualStory/`)

Analysis pipeline and visualizations for individual-level deconvolution
workflows.

- **Reference selection and variability in reconstruction performance**
  - [Reference selection
    ](ResultsCRC/ReferenceSelectionAndVariabilityInReconstructionPerformance/01_reference_selection_reconstruction_v3.md)

- **KEGG Module & Species Level Analysis:**
  - [Classify KEGG Modules Activity in
    Triplets](SingleIndividualStory/sis-classify-keggModules-activity-in-triplets.md)
  - [KEGG Module Activity Individual Reconstruction](ResultsCRC/Dissecting%20reference-guided%20reconstruction%20at%20the%20individual%20level/KEGG%20module%20activity%20provides%20a%20functional%20interpretation%20of%20individual%20reconstruction/KEGG_module_activity_individual_reconstruction.md))

------------------------------------------------------------------------

## Cohort Level Analysis (`CohortLevelAnalysis/`)

Multi-sample analyses, factor analyses, across cohorts.

- **Cohort-level patterns of KEGG module activity:**
  - [Cohort_level_patterns_of_KEGG_module_activity](ResultsCRC/Cohort-level patterns of KEGG module activity/Cohort_level_patterns_of_KEGG_module_activity.md)
- **Latent multi-omics factors capture coordinated microbial–metabolic trajectory patterns:**
  - [Model construction
    ](ResultsCRC/Latent-factors-capture-coordinated-microbial–metabolic-trajectory-patterns/1_mofa_model_22Oct2026.md)
  - [Input generation for plots](ResultsCRC/Latent-factors-capture-coordinated-microbial–metabolic-trajectory-patterns/03_draw_multipanelFig20.md)
