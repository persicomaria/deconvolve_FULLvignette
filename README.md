# POST HOC MICROBIOME DECONVOLUTION
Maria Persico, Eva Budinska, Katerina Sumberova
2026-07-07
> A comprehensive R workflow for patient-level and cohort-level analysis of microbiome metabolic embeddings in colorectal cancer.

<p align="center">
  <!-- Main paper figure goes here -->
  <img src="figures/overview.png" width="950"/>
</p>

This repository applies the **microbiomeDeconvolution** framework to the **Wirbel colorectal cancer cohort** to investigate patient-specific metabolic programs encoded by the gut microbiome.

The repository combines computational workflows and Quarto reports to characterize metabolic heterogeneity, identify microbial drivers of metabolic transitions, and interpret patient-specific functional states.

---

# Scientific motivation

Colorectal cancer (CRC) is characterized by substantial inter-patient heterogeneity. While microbial taxonomic composition provides valuable information, microbial communities primarily interact with the host through their metabolic activities.

This project investigates whether microbial communities can be better characterized through their **functional metabolic potential**, inferred from metagenomic sequencing data, rather than taxonomy alone.

Using the **SmatGenerating** framework, microbial gene content is transformed into latent metabolic embeddings representing patient-specific metabolic programs.

These embeddings enable:

- characterization of metabolic heterogeneity across patients;
- comparison of functional microbial states;
- interpretation of disease-associated metabolic programs;
- modelling of transitions between metabolic states.

---
# Repository in a nutshell

# Repository overview

```mermaid
flowchart TD

   A[microbiomeDeconvolution<br/>Computational framework]

    A --> B[FULL<br/>This repository]

    B --> C1["Project overview"]

    B --> C2["Single Individual Story (SIS)"]

    B --> C3["Cohort-Level analyses"]

    C2 --> D1["Basic visualization"]

    C2 --> D2["Integrated metabolic view"]

    C2 --> D3["KEGG module activity"]

    C3 --> E1["Compositional shifts"]

    C3 --> E2["Embedding-space shifts"]

    C3 --> E3["Statistical significance testing"]

    C3 --> E4["Multi-omics factor analysis (v1)"]

    C3 --> E5["Multi-omics factor analysis (v2)"]
```
### Navigation table
| Workflow | Report | Description |
|-----------|--------|-------------|
| **Project overview** | [`docs/overview.qmd`](docs/overview.qmd) | General introduction to the computational framework and the complete analysis pipeline. |
| **Single Individual Story (SIS)** | | Patient-centered analyses designed to interpret the metabolic trajectory of an individual microbiome sample. |
| ↳ Integrated metabolic view | [`docs/SingleIndividualStory/sis-integrated-view-deconvolution-lasagna-heatmapv11.qmd`](docs/SingleIndividualStory/sis-integrated-view-deconvolution-lasagna-heatmapv11.qmd) | Interactive exploration of the deconvolution results through integrated lasagna heatmaps and patient-specific metabolic profiles. |
| ↳ KEGG module activity | [`docs/sis-classify-keggModules-activity-in-triplets.qmd`](docs/sis-classify-keggModules-activity-in-triplets.qmd) | Functional characterization of KEGG module activity for the selected patient. |
| **Cohort-Level analyses** | | Population-scale analyses comparing microbial metabolic programs across the entire cohort. |
| ↳ Compositional shifts | [`docs/CohortLevelAnalysis/cl-classify-compositional-shifts-heatmapsv1.md`](docs/CohortLevelAnalysis/cl-classify-compositional-shifts-heatmapsv1.md) | Heatmap-based characterization of compositional shifts between patient groups. |
| ↳ Embedding-space shifts | [`docs/CohortLevelAnalysis/cl-classify-Dvectors-shiftsv1.md`](docs/CohortLevelAnalysis/cl-classify-Dvectors-shiftsv1.md) | Comparison of patient-specific latent metabolic embeddings (D-vectors). |
| ↳ Multi-omics integration | [`docs/CohortLevelAnalysis/cole-multi-omics-factors-analysis_4vdeltav11.md`](docs/CohortLevelAnalysis/cole-multi-omics-factors-analysis_4vdeltav11.md) | Integration of microbial metabolic embeddings with external multi-omics factors using MOFA. |
| ↳ Alternative multi-omics workflow | [`docs/CohortLevelAnalysis/cole-multi-omics-factors-analysis_dgrnlr_v4.md`](docs/CohortLevelAnalysis/cole-multi-omics-factors-analysis_dgrnlr_v4.md) | Alternative implementation of the multi-omics integration workflow. |
---



# Repository contents

```
docs/

├── overview.qmd

├── Single Individual Story
│   ├── sis-basic-visualization-deconvolution.qmd
│   ├── sis-integrated-view-deconvolution-lasagna-heatmap.qmd
│   └── sis-classify-keggModules-activity-in-triplets.qmd

├── Cohort-level analyses
│   ├── cl-classify-compositional-shifts-heatmaps.qmd
│   ├── cl-classify-Dvectors-shifts.qmd
│   ├── cl-testing-significance-keggModules-activity-shifts-in-triplets.qmd
│   ├── cole-multi-omics-factors-analysis_4vdeltav9.md
│   └── cole-multi-omics-factors-analysis_dgrnlr_v4.md
```

---

# Analysis modules

## Overview

General introduction to the computational framework and the complete analysis pipeline.

---

## Single Individual Story (SIS)

Patient-centered analyses designed to interpret the metabolic trajectory of individual microbiome samples.

The SIS reports include:

- visualization of patient-specific deconvolution;
- integrated metabolic heatmaps;
- KEGG module activity classification;
- individualized interpretation of metabolic programs.

---

## Cohort-level analyses

Population-scale analyses comparing metabolic programs across patients.

These workflows include:

- compositional shift analyses;
- embedding-space comparisons;
- statistical testing of metabolic activity shifts;
- integration with multi-omics factor analyses.

---

# Dataset

This repository analyzes the **Wirbel colorectal cancer cohort** using the microbiomeDeconvolution framework.

The cohort contains metagenomic samples from colorectal cancer patients together with associated clinical annotations.

Detailed preprocessing and data provenance are described in the corresponding Quarto reports.

---

# Relationship with microbiomeDeconvolution

This repository **does not implement the deconvolution algorithm itself**. 

Instead, it applies the framework developed in the companion repository to produce biologically interpretable analyses for a specific colorectal cancer cohort.

Our deconvolution algorithm is presented here: \url{https://github.com/persicomaria/testing_dcvltn_project}

---

# Repository ecosystem for the whole project
The FULL repository is part of a broader ecosystem of repositories dedicated to computational frameworks based on low-rank representation matrices to identify microbial metabolites and bacterial communities involved in colorectal cancer (CRC) initiation and progression.
The foundation of this work is the development of embedding strategies that represent microbial
community programs derived from metagenomic samples. These embeddings are inferred from
cohort studies including both healthy individuals and patients diagnosed with CRC.

```mermaid
flowchart LR

A[Metagenomic sequencing]

A --> B[Functional annotation]

B --> C[Microbial metabolic potential]

C --> D[Latent metabolic embeddings]

D --> E[Patient-specific analyses]

E --> F[Single Individual Story]

E --> G[Cohort-level analyses]

G --> H[Biological interpretation]
```

---

# Citation

If you use this repository, please cite
Maria Persico, Eva Budinska, Katerina Sumberova
2026-07-21
- ONCOBIOME project
- (paper reference)

---

# License
