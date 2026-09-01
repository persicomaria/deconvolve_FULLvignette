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

- **Prediction Error & Principal Components Overview:**
  - [Overview Prediction Error & PCs (indi27 allCRC
    v5)](SingleIndividualStory/sis-overview-prederr-pcs-indi27_allCRCv5.md)
- **Basic Visualization:**
  - [Basic Visualization
    v1](SingleIndividualStory/sis-basic-visualization-deconvolution-v1.md)
- **Integrated Lasagna Heatmaps:**
  - [Integrated View Lasagna Heatmap
    v11](SingleIndividualStory/sis-integrated-view-deconvolution-lasagna-heatmapv11.md)
- **KEGG Module & Species Level Analysis:**
  - [Classify KEGG Modules Activity in
    Triplets](SingleIndividualStory/sis-classify-keggModules-activity-in-triplets.md)
  - [KEGG Module Example with Species Names (hea27 /
    pat6)](SingleIndividualStory/sis-kegg-module-individual-example-hea27-pat6-with-species-names.md)

------------------------------------------------------------------------

## Cohort Level Analysis (`CohortLevelAnalysis/`)

Multi-sample analyses, factor analyses, and compositional shift
classification across cohorts.

- **Categorization of Shifts & Heatmaps:**
  - [Classify Compositional Shifts Heatmaps
    v7](CohortLevelAnalysis/cl-classify-compositional-shifts-heatmapsv7.md)
  - [Classify D-Vectors Shifts
    v5](CohortLevelAnalysis/cl-classify-Dvectors-shiftsv5.md)
- **Multi-Omics Factor Analysis:**
  - [Multi-Omics Factors Analysis (4v delta
    v11)](CohortLevelAnalysis/cole-multi-omics-factors-analysis_4vdeltav11.md)
  - [Multi-Omics Factors Analysis (dgrnlr
    v4)](CohortLevelAnalysis/cole-multi-omics-factors-analysis_dgrnlr_v4.md)
