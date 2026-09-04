# Cohort Level: classify compositional shifts heatmaps


- [Purpose](#purpose)
- [Workflow overview](#workflow-overview)
- [Example](#example)
  - [Chunk 1 — Data preparation](#chunk-1--data-preparation)
  - [Chunk 2 — Heatmap visualisation](#chunk-2--heatmap-visualisation)
- [Interpretation](#interpretation)
- [Chunk 3 — Appendix](#chunk-3--appendix)
- [Inputs](#inputs)
- [Outputs](#outputs)
- [Assumptions](#assumptions)
- [Methodological decisions](#methodological-decisions)
- [Main functions](#main-functions)
- [Appendix](#appendix)

# Purpose

> **Objective.** For each patient trajectory (start →
> estimated/deconvolved → reference microbiome composition), classify
> every taxon into a compositional-shift status — *increased*,
> *decreased*, *removed*, *extra* (algorithm-introduced), or *no_change*
> — by comparing the deconvolution algorithm’s estimated relative
> abundance (`wHat`) against the patient’s true starting composition
> (`wStart`). The workflow then summarises these per-taxon,
> per-trajectory calls at the cohort level (via three heatmaps and a
> manuscript-ready summary table) to answer: *which taxa does the
> deconvolution model consistently expand, deplete, remove, or
> spuriously introduce across the CRC cohort, and how consistent is that
> behaviour across patients?* This underpins the assessment of
> biological plausibility and systematic bias in the deconvolution
> pipeline’s compositional reconstructions.

# Workflow overview

``` mermaid
flowchart TD
    %% -----------------------------
    %% Inputs
    %% -----------------------------
    RAW["Raw per-patient<br/>trajectory files<br/>(RAW_FOLDER)"]
    %% -----------------------------
    %% Load & classify
    %% -----------------------------
    F1["load_trajectory_<br/>folder"]
    CR["combined_raw"]
    F2["classify_trajectory_<br/>status"]
    CB["combined<br/>(+ delta, status, taxon)"]
    %% -----------------------------
    %% Wide matrices
    %% -----------------------------
    F3["long_to_matrix"]
    WW["wHat_wide"]
    DW["delta_wide"]
    %% -----------------------------
    %% Active-taxa filtering
    %% -----------------------------
    F4["filter_active_taxa"]
    AT["ACTIVE_TAXA"]
    F4B["cap_top_n_taxa<br/>(optional, TOP_N_TAXA)"]
    %% -----------------------------
    %% Annotations
    %% -----------------------------
    F5["compute_subgroup_<br/>lookup"]
    SG["sg_lookup"]
    F6["make_row_<br/>annotation"]
    RA["row annotations<br/>(A · B · C)"]
    F7["build_status_<br/>count_matrix"]
    SMC["sm_C"]
    F8["make_status_<br/>annotation"]
    SCA["status_col_anno"]
    %% -----------------------------
    %% Heatmap construction
    %% -----------------------------
    F9["build_abundance_<br/>heatmap"]
    F10["build_delta_<br/>heatmap"]
    F11["build_status_count_<br/>heatmap"]
    HTA["Heatmap A<br/>wHat abundance"]
    HTB["Heatmap B<br/>delta wHat-wStart"]
    HTC["Heatmap C<br/>status counts"]
    %% -----------------------------
    %% CSV export & LaTeX summary
    %% -----------------------------
    EXP["trajHM_A/B/C.csv<br/>(DATA_DIR)"]
    F12["export_latex_table<br/>(Chunk 5)"]
    TEX["LaTeX table<br/>fragments (.tex)"]
    CSVFULL["Integrated_<br/>Metagenomic_<br/>Analysis_Full.csv"]

    %% Load & classify
    RAW --> F1 --> CR
    CR --> F2 --> CB

    %% Wide matrices
    CB --> F3
    F3 --> WW
    F3 --> DW

    %% Active-taxa filtering
    CB --> F4 --> AT
    AT --> F4B
    F4B -.-> WW
    F4B -.-> DW
    AT -.-> WW
    AT -.-> DW

    %% Annotations
    CB --> F5 --> SG
    SG --> F6 --> RA
    CB --> F7 --> SMC
    SMC --> F8 --> SCA

    %% Heatmap construction
    WW --> F9
    RA --> F9 --> HTA
    DW --> F10
    RA --> F10 --> HTB
    SMC --> F11
    SCA --> F11
    RA --> F11 --> HTC

    %% Export & Chunk 5 summary
    WW --> EXP
    DW --> EXP
    SMC --> EXP
    EXP --> F12
    F12 --> TEX
    F12 --> CSVFULL

    %% Styling
    classDef functionNode fill:#DBEAFE,stroke:#2563EB,stroke-width:2px,color:#111827
    classDef objectNode fill:#F3F4F6,stroke:#6B7280,stroke-width:2px,color:#111827
    classDef optionalNode fill:#FEF3C7,stroke:#D97706,stroke-width:2px,color:#111827
    class F1,F2,F3,F4,F5,F6,F7,F8,F9,F10,F11,F12 functionNode
    class RAW,CR,CB,WW,DW,AT,SG,RA,SMC,SCA,HTA,HTB,HTC,EXP,TEX,CSVFULL objectNode
    class F4B optionalNode
```

# Example

## Chunk 1 — Data preparation

Describe one representative use case. Non-executed code illustrating the
calling pattern:

## Chunk 2 — Heatmap visualisation


    decreased     extra increased no_change   removed 
          598       173       949      7721       703 

![](cl-classify-compositional-shifts-heatmapsv10_files/figure-commonmark/chunck2-1.png)

![](cl-classify-compositional-shifts-heatmapsv10_files/figure-commonmark/chunck2-2.png)

# Interpretation

**Computationally.** Heatmap A shows, per taxon (row) and per patient
trajectory (column), the deconvolution algorithm’s estimated relative
abundance `wHat`; darker cells indicate a higher estimated share of that
taxon. Heatmap B shows `delta = wHat - wStart` for the same cells: green
indicates the algorithm estimated *more* of a taxon than the patient
actually started with (expansion), red indicates *less* (contraction),
and white indicates no material shift. Heatmap C aggregates these
per-trajectory calls into taxon-level counts across the whole cohort —
each cell is the number of trajectories (out of `n_traj`) in which a
taxon fell into a given status (*increased* / *decreased* / *extra* /
*removed*); the row/column dendrograms in A and B reflect clustering on
the raw values, not on status labels. The Chunk 5 summary table further
condenses this into cohort-level frequencies (`freq_increased`,
`freq_decreased`, …) and an `inconsistency_idx` flagging taxa the model
pushes in both directions across different patients.

**Biologically.** A taxon with high `freq_increased` (e.g. ≥ 0.70, “core
increased”) is one the model consistently reconstructs as expanded
relative to the patient’s true baseline across most of the CRC cohort —
worth checking against known CRC-associated taxa for plausibility. A
taxon with high `freq_removed` or driving `extras_taxa` (estimated
present when the true starting abundance was ~0) may indicate model
artefacts rather than genuine biology, especially if it recurs across
many, unrelated patients. Taxa flagged in `inconsistent_taxa` (high
counts of *both* increased and decreased across trajectories) suggest
patient-context-dependent behaviour rather than a systematic cohort-wide
effect, while `patient_specific` taxa (touched in only one trajectory)
are candidates for individual, rather than cohort-level, follow-up.

# Chunk 3 — Appendix

![](cl-classify-compositional-shifts-heatmapsv10_files/figure-commonmark/chunck4-1.png)

| species | increased | decreased | extra | removed | mean_wstart_initial | mean_what_estimated | mean_delta_shift | pct_relative_change | max_single_expansion | max_single_contraction | freq_increased | freq_decreased | freq_removed | freq_extra | inconsistency_idx |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Bacteroides vulgatus (435590) | 24 | 5 | 0 | 2 | 3.380 | 7.610 | 4.230 | 125.140 | 17.573 | -35.149 | 0.750 | 0.156 | 0.062 | 0 | 5 |
| Ruminococcus torques (411460) | 24 | 7 | 0 | 1 | 0.961 | 1.689 | 0.728 | 75.691 | 3.374 | -4.793 | 0.750 | 0.219 | 0.031 | 0 | 7 |
| Bacteroides uniformis (411479) | 23 | 9 | 0 | 0 | 3.837 | 10.977 | 7.140 | 186.076 | 19.941 | -13.364 | 0.719 | 0.281 | 0.000 | 0 | 9 |
| Lachnospiraceae bacterium 7 1 58FAA (658087) | 19 | 2 | 0 | 7 | NA | NA | NA | NA | NA | NA | 0.594 | 0.062 | 0.219 | 0 | 2 |
| Coprococcus comes (470146) | 17 | 11 | 0 | 2 | 0.944 | 1.200 | 0.255 | 27.061 | 2.931 | -2.094 | 0.531 | 0.344 | 0.062 | 0 | 11 |
| Alistipes onderdonkii (1203611) | 16 | 7 | 0 | 3 | 0.635 | 1.009 | 0.374 | 58.813 | 2.826 | -2.780 | 0.500 | 0.219 | 0.094 | 0 | 7 |
| Streptococcus thermophilus (264199) | 16 | 4 | 0 | 4 | 0.285 | 0.377 | 0.092 | 32.222 | 2.668 | -2.684 | 0.500 | 0.125 | 0.125 | 0 | 4 |
| Dorea formicigenerans (411461) | 16 | 12 | 0 | 3 | 0.439 | 0.502 | 0.063 | 14.380 | 0.869 | -0.829 | 0.500 | 0.375 | 0.094 | 0 | 12 |
| Ruminococcus obeum (657314) | 15 | 16 | 0 | 1 | 0.599 | 0.744 | 0.145 | 24.148 | 2.415 | -1.454 | 0.469 | 0.500 | 0.031 | 0 | 15 |
| Faecalibacterium prausnitzii (657322) | 15 | 17 | 0 | 0 | 15.372 | 12.357 | -3.015 | -19.614 | 28.606 | -44.363 | 0.469 | 0.531 | 0.000 | 0 | 15 |
| Ruminococcus lactaris (471875) | 14 | 3 | 0 | 5 | 0.776 | 2.622 | 1.846 | 238.010 | 9.104 | -4.794 | 0.438 | 0.094 | 0.156 | 0 | 3 |
| Eubacterium siraeum (428128) | 14 | 8 | 0 | 5 | 3.434 | 3.562 | 0.128 | 3.728 | 23.133 | -40.479 | 0.438 | 0.250 | 0.156 | 0 | 8 |
| Eubacterium ramulus (1256908) | 14 | 7 | 0 | 6 | 0.261 | 0.389 | 0.128 | 48.830 | 1.581 | -1.011 | 0.438 | 0.219 | 0.188 | 0 | 7 |
| Streptococcus parasanguinis (888048) | 14 | 3 | 0 | 5 | NA | NA | NA | NA | NA | NA | 0.438 | 0.094 | 0.156 | 0 | 3 |
| Bacteroides thetaiotaomicron (226186) | 14 | 7 | 0 | 5 | 0.439 | 0.328 | -0.112 | -25.400 | 1.723 | -3.368 | 0.438 | 0.219 | 0.156 | 0 | 7 |
| Roseburia inulinivorans (622312) | 14 | 11 | 0 | 4 | 1.352 | 0.876 | -0.475 | -35.168 | 2.300 | -5.383 | 0.438 | 0.344 | 0.125 | 0 | 11 |
| Bacteroides ovatus (411476) | 14 | 10 | 0 | 4 | 1.581 | 0.803 | -0.779 | -49.232 | 1.657 | -22.987 | 0.438 | 0.312 | 0.125 | 0 | 10 |
| Ruminococcus gnavus (411470) | 13 | 0 | 0 | 4 | 0.096 | 7.122 | 7.026 | 7281.733 | 75.000 | -0.766 | 0.406 | 0.000 | 0.125 | 0 | 0 |
| Ruminococcus bromii (657321) | 13 | 9 | 0 | 2 | 3.039 | 3.565 | 0.526 | 17.295 | 14.367 | -11.114 | 0.406 | 0.281 | 0.062 | 0 | 9 |
| Bacteroides xylanisolvens (702447) | 13 | 3 | 0 | 5 | 0.116 | 0.430 | 0.314 | 269.381 | 2.076 | -0.146 | 0.406 | 0.094 | 0.156 | 0 | 3 |

Top 20 most frequently increased species

| species | increased | decreased | extra | removed | mean_wstart_initial | mean_what_estimated | mean_delta_shift | pct_relative_change | max_single_expansion | max_single_contraction | freq_increased | freq_decreased | freq_removed | freq_extra | inconsistency_idx |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Lachnospiraceae bacterium 5 1 63FAA (658089) | 7 | 3 | 0 | 15 | NA | NA | NA | NA | NA | NA | 0.219 | 0.094 | 0.469 | 0 | 3 |
| Roseburia hominis (585394) | 6 | 5 | 0 | 14 | NA | NA | NA | NA | NA | NA | 0.188 | 0.156 | 0.438 | 0 | 5 |
| UP000008960 Anaerostipes hadrus (NA) | 10 | 3 | 0 | 13 | NA | NA | NA | NA | NA | NA | 0.312 | 0.094 | 0.406 | 0 | 3 |
| Alistipes putredinis (445970) | 7 | 7 | 0 | 12 | 2.877 | 2.307 | -0.570 | -19.816 | 14.979 | -18.959 | 0.219 | 0.219 | 0.375 | 0 | 7 |
| Holdemania filiformis (61171) | 5 | 3 | 0 | 11 | NA | NA | NA | NA | NA | NA | 0.156 | 0.094 | 0.344 | 0 | 3 |
| Lachnospiraceae bacterium 3 1 46FAA (665950) | 9 | 4 | 0 | 11 | NA | NA | NA | NA | NA | NA | 0.281 | 0.125 | 0.344 | 0 | 4 |
| Bacteroides massiliensis (204516) | 2 | 7 | 0 | 10 | 1.131 | 0.255 | -0.876 | -77.444 | 3.511 | -7.621 | 0.062 | 0.219 | 0.312 | 0 | 2 |
| Lactococcus lactis (1295826) | 5 | 1 | 0 | 10 | NA | NA | NA | NA | NA | NA | 0.156 | 0.031 | 0.312 | 0 | 1 |
| Parabacteroides distasonis (435591) | 8 | 7 | 0 | 10 | NA | NA | NA | NA | NA | NA | 0.250 | 0.219 | 0.312 | 0 | 7 |
| Parasutterella excrementihominis (762966) | 3 | 3 | 0 | 10 | NA | NA | NA | NA | NA | NA | 0.094 | 0.094 | 0.312 | 0 | 3 |
| Roseburia intestinalis (536231) | 8 | 12 | 0 | 10 | 2.843 | 1.147 | -1.695 | -59.644 | 5.719 | -13.368 | 0.250 | 0.375 | 0.312 | 0 | 8 |
| Streptococcus salivarius (347253) | 11 | 7 | 0 | 10 | NA | NA | NA | NA | NA | NA | 0.344 | 0.219 | 0.312 | 0 | 7 |
| Bacteroides faecis (1077285) | 0 | 2 | 0 | 9 | NA | NA | NA | NA | NA | NA | 0.000 | 0.062 | 0.281 | 0 | 0 |
| Clostridium bolteae (411902) | 1 | 1 | 0 | 9 | NA | NA | NA | NA | NA | NA | 0.031 | 0.031 | 0.281 | 0 | 1 |
| Clostridium leptum (428125) | 13 | 4 | 0 | 9 | NA | NA | NA | NA | NA | NA | 0.406 | 0.125 | 0.281 | 0 | 4 |
| Collinsella aerofaciens (411903) | 10 | 6 | 0 | 9 | 1.497 | 1.264 | -0.233 | -15.538 | 4.239 | -14.067 | 0.312 | 0.188 | 0.281 | 0 | 6 |
| Dorea longicatena (411462) | 9 | 12 | 0 | 9 | 0.905 | 0.465 | -0.440 | -48.633 | 0.853 | -2.613 | 0.281 | 0.375 | 0.281 | 0 | 9 |
| Flavonifractor plautii (411475) | 6 | 1 | 0 | 9 | NA | NA | NA | NA | NA | NA | 0.188 | 0.031 | 0.281 | 0 | 1 |
| Parabacteroides merdae (411477) | 3 | 14 | 0 | 9 | 2.474 | 0.286 | -2.189 | -88.454 | 1.051 | -47.853 | 0.094 | 0.438 | 0.281 | 0 | 3 |
| Adlercreutzia equolifaciens (1384484) | 7 | 5 | 0 | 8 | NA | NA | NA | NA | NA | NA | 0.219 | 0.156 | 0.250 | 0 | 5 |

Top 20 most frequently removed species

| species | increased | decreased | extra | removed | mean_wstart_initial | mean_what_estimated | mean_delta_shift | pct_relative_change | max_single_expansion | max_single_contraction | freq_increased | freq_decreased | freq_removed | freq_extra | inconsistency_idx |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Bacteroides uniformis (411479) | 23 | 9 | 0 | 0 | 3.837 | 10.977 | 7.140 | 186.076 | 19.941 | -13.364 | 0.719 | 0.281 | 0.000 | 0 | 9 |
| Bacteroides vulgatus (435590) | 24 | 5 | 0 | 2 | 3.380 | 7.610 | 4.230 | 125.140 | 17.573 | -35.149 | 0.750 | 0.156 | 0.062 | 0 | 5 |
| Ruminococcus torques (411460) | 24 | 7 | 0 | 1 | 0.961 | 1.689 | 0.728 | 75.691 | 3.374 | -4.793 | 0.750 | 0.219 | 0.031 | 0 | 7 |

Core increased species (\>=70% trajectories)

| species | increased | decreased | extra | removed | mean_wstart_initial | mean_what_estimated | mean_delta_shift | pct_relative_change | max_single_expansion | max_single_contraction | freq_increased | freq_decreased | freq_removed | freq_extra | inconsistency_idx |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|

Core removed species (\>=70% trajectories)

| species | increased | decreased | extra | removed | mean_wstart_initial | mean_what_estimated | mean_delta_shift | pct_relative_change | max_single_expansion | max_single_contraction | freq_increased | freq_decreased | freq_removed | freq_extra | inconsistency_idx | response_class |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---|
| Bacteroides uniformis (411479) | 23 | 9 | 0 | 0 | 3.837 | 10.977 | 7.140 | 186.076 | 19.941 | -13.364 | 0.719 | 0.281 | 0.000 | 0 | 9 | Conserved Expansion |
| Bacteroides vulgatus (435590) | 24 | 5 | 0 | 2 | 3.380 | 7.610 | 4.230 | 125.140 | 17.573 | -35.149 | 0.750 | 0.156 | 0.062 | 0 | 5 | Conserved Expansion |
| Ruminococcus torques (411460) | 24 | 7 | 0 | 1 | 0.961 | 1.689 | 0.728 | 75.691 | 3.374 | -4.793 | 0.750 | 0.219 | 0.031 | 0 | 7 | Conserved Expansion |

Shared core responders (conserved expansion/contraction)

| species | increased | decreased | extra | removed | mean_wstart_initial | mean_what_estimated | mean_delta_shift | pct_relative_change | max_single_expansion | max_single_contraction | freq_increased | freq_decreased | freq_removed | freq_extra | inconsistency_idx |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Faecalibacterium prausnitzii (657322) | 15 | 17 | 0 | 0 | 15.372 | 12.357 | -3.015 | -19.614 | 28.606 | -44.363 | 0.469 | 0.531 | 0.000 | 0 | 15 |
| Ruminococcus obeum (657314) | 15 | 16 | 0 | 1 | 0.599 | 0.744 | 0.145 | 24.148 | 2.415 | -1.454 | 0.469 | 0.500 | 0.031 | 0 | 15 |
| Eubacterium rectale (657317) | 13 | 16 | 0 | 3 | 9.267 | 8.348 | -0.919 | -9.916 | 29.488 | -34.258 | 0.406 | 0.500 | 0.094 | 0 | 13 |
| Eubacterium hallii (411487) | 13 | 13 | 0 | 4 | 0.711 | 0.387 | -0.324 | -45.596 | 0.879 | -2.350 | 0.406 | 0.406 | 0.125 | 0 | 13 |
| Dorea formicigenerans (411461) | 16 | 12 | 0 | 3 | 0.439 | 0.502 | 0.063 | 14.380 | 0.869 | -0.829 | 0.500 | 0.375 | 0.094 | 0 | 12 |
| Roseburia inulinivorans (622312) | 14 | 11 | 0 | 4 | 1.352 | 0.876 | -0.475 | -35.168 | 2.300 | -5.383 | 0.438 | 0.344 | 0.125 | 0 | 11 |
| Coprococcus comes (470146) | 17 | 11 | 0 | 2 | 0.944 | 1.200 | 0.255 | 27.061 | 2.931 | -2.094 | 0.531 | 0.344 | 0.062 | 0 | 11 |
| Bacteroides ovatus (411476) | 14 | 10 | 0 | 4 | 1.581 | 0.803 | -0.779 | -49.232 | 1.657 | -22.987 | 0.438 | 0.312 | 0.125 | 0 | 10 |
| Bifidobacterium longum (537937) | 10 | 12 | 0 | 6 | 1.723 | 1.158 | -0.565 | -32.776 | 5.178 | -7.812 | 0.312 | 0.375 | 0.188 | 0 | 10 |
| Bacteroides dorei (483217) | 10 | 10 | 0 | 5 | 1.491 | 1.229 | -0.261 | -17.523 | 9.857 | -13.794 | 0.312 | 0.312 | 0.156 | 0 | 10 |

Inconsistent / context-dependent taxa

| species | increased | decreased | extra | removed | mean_wstart_initial | mean_what_estimated | mean_delta_shift | pct_relative_change | max_single_expansion | max_single_contraction | freq_increased | freq_decreased | freq_removed | freq_extra | inconsistency_idx |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Anaerotruncus colihominis (445972) | 8 | 1 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.250 | 0.031 | 0.031 | 0.000 | 1 |
| Bacteroides coprophilus (547042) | 1 | 1 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.031 | 0.031 | 0.031 | 0.000 | 1 |
| Bacteroides pectinophilus (483218) | 0 | 1 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.000 | 0.031 | 0.031 | 0.000 | 0 |
| Bifidobacterium angulatum (518635) | 0 | 1 | 0 | 0 | NA | NA | NA | NA | NA | NA | 0.000 | 0.031 | 0.000 | 0.000 | 0 |
| Bifidobacterium breve (326426) | 0 | 1 | 0 | 2 | NA | NA | NA | NA | NA | NA | 0.000 | 0.031 | 0.062 | 0.000 | 0 |
| Clostridium ramosum (1547) | 0 | 1 | 0 | 2 | NA | NA | NA | NA | NA | NA | 0.000 | 0.031 | 0.062 | 0.000 | 0 |
| Collinsella intestinalis (521003) | 0 | 1 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.000 | 0.031 | 0.031 | 0.000 | 0 |
| Coprobacillus sp 29 1 (469596) | 0 | 1 | 0 | 0 | NA | NA | NA | NA | NA | NA | 0.000 | 0.031 | 0.000 | 0.000 | 0 |
| Coprococcus eutactus (411474) | 1 | 1 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.031 | 0.031 | 0.031 | 0.000 | 1 |
| Corynebacterium variabile (858619) | 1 | 1 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.031 | 0.031 | 0.031 | 0.000 | 1 |
| Lactobacillus casei paracasei (543734) | 0 | 1 | 0 | 2 | NA | NA | NA | NA | NA | NA | 0.000 | 0.031 | 0.062 | 0.000 | 0 |
| Lactobacillus ruminis (525362) | 0 | 1 | 0 | 0 | NA | NA | NA | NA | NA | NA | 0.000 | 0.031 | 0.000 | 0.000 | 0 |
| Oxalobacter formigenes (556269) | 3 | 1 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.094 | 0.031 | 0.031 | 0.000 | 1 |
| Ruminococcaceae bacterium D16 (552398) | 8 | 2 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.250 | 0.062 | 0.031 | 0.000 | 2 |
| Ruminococcus obeum (657314) | 15 | 16 | 0 | 1 | 0.599 | 0.744 | 0.145 | 24.148 | 2.415 | -1.454 | 0.469 | 0.500 | 0.031 | 0.000 | 15 |
| Ruminococcus torques (411460) | 24 | 7 | 0 | 1 | 0.961 | 1.689 | 0.728 | 75.691 | 3.374 | -4.793 | 0.750 | 0.219 | 0.031 | 0.000 | 7 |
| Subdoligranulum sp 4 3 54A2FAA (665956) | 0 | 1 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.000 | 0.031 | 0.031 | 0.000 | 0 |
| Varibaculum cambriense (1123488) | 0 | 1 | 0 | 0 | NA | NA | NA | NA | NA | NA | 0.000 | 0.031 | 0.000 | 0.000 | 0 |
| Fusobacterium nucleatum subsp animalis 3 1 33 (469603) | 0 | 0 | 1 | 0 | NA | NA | NA | NA | NA | NA | 0.000 | 0.000 | 0.000 | 0.031 | 0 |
| Fusobacterium nucleatum subsp animalis D11 (556264) | 0 | 0 | 1 | 0 | NA | NA | NA | NA | NA | NA | 0.000 | 0.000 | 0.000 | 0.031 | 0 |
| Fusobacterium nucleatum subsp vincentii 3 1 27 (469602) | 0 | 0 | 1 | 0 | NA | NA | NA | NA | NA | NA | 0.000 | 0.000 | 0.000 | 0.031 | 0 |
| Fusobacterium nucleatum subsp vincentii 3 1 36A2 (469604) | 0 | 0 | 1 | 0 | NA | NA | NA | NA | NA | NA | 0.000 | 0.000 | 0.000 | 0.031 | 0 |
| Fusobacterium varium (469618) | 0 | 0 | 1 | 0 | NA | NA | NA | NA | NA | NA | 0.000 | 0.000 | 0.000 | 0.031 | 0 |
| Solobacterium moorei (1123263) | 0 | 0 | 1 | 0 | NA | NA | NA | NA | NA | NA | 0.000 | 0.000 | 0.000 | 0.031 | 0 |
| Atopobium parvulum (521095) | 1 | 0 | 0 | 2 | NA | NA | NA | NA | NA | NA | 0.031 | 0.000 | 0.062 | 0.000 | 0 |
| Atopobium rimae (553184) | 1 | 0 | 0 | 0 | NA | NA | NA | NA | NA | NA | 0.031 | 0.000 | 0.000 | 0.000 | 0 |
| Bacteroides clarus (762984) | 1 | 0 | 0 | 5 | NA | NA | NA | NA | NA | NA | 0.031 | 0.000 | 0.156 | 0.000 | 0 |
| Bacteroides nordii (997884) | 2 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.062 | 0.000 | 0.031 | 0.000 | 0 |
| Bacteroides sp 3 2 5 (457392) | 1 | 0 | 0 | 0 | NA | NA | NA | NA | NA | NA | 0.031 | 0.000 | 0.000 | 0.000 | 0 |
| Bifidobacterium animalis (552531) | 1 | 0 | 0 | 2 | NA | NA | NA | NA | NA | NA | 0.031 | 0.000 | 0.062 | 0.000 | 0 |
| Clostridiaceae bacterium JC118 (1034346) | 3 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.094 | 0.000 | 0.031 | 0.000 | 0 |
| Clostridium celatum (545697) | 1 | 0 | 0 | 0 | NA | NA | NA | NA | NA | NA | 0.031 | 0.000 | 0.000 | 0.000 | 0 |
| Collinsella tanakaei (742742) | 1 | 0 | 0 | 0 | NA | NA | NA | NA | NA | NA | 0.031 | 0.000 | 0.000 | 0.000 | 0 |
| Enterobacteriaceae bacterium 9 2 54FAA (469613) | 1 | 0 | 0 | 0 | NA | NA | NA | NA | NA | NA | 0.031 | 0.000 | 0.000 | 0.000 | 0 |
| Enterococcus faecalis (749518) | 1 | 0 | 0 | 2 | NA | NA | NA | NA | NA | NA | 0.031 | 0.000 | 0.062 | 0.000 | 0 |
| Erysipelotrichaceae bacterium 2 2 44A (457422) | 1 | 0 | 0 | 2 | NA | NA | NA | NA | NA | NA | 0.031 | 0.000 | 0.062 | 0.000 | 0 |
| Eubacterium sp 3 1 31 (457402) | 1 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.031 | 0.000 | 0.031 | 0.000 | 0 |
| Granulicatella adiacens (638301) | 1 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.031 | 0.000 | 0.031 | 0.000 | 0 |
| Lachnospiraceae bacterium 3 1 57FAA CT1 (658086) | 6 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.188 | 0.000 | 0.031 | 0.000 | 0 |
| Lachnospiraceae bacterium 5 1 57FAA (658085) | 1 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.031 | 0.000 | 0.031 | 0.000 | 0 |
| Lachnospiraceae bacterium 9 1 43BFAA (658088) | 2 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.062 | 0.000 | 0.031 | 0.000 | 0 |
| Lactobacillus crispatus (575595) | 1 | 0 | 0 | 0 | NA | NA | NA | NA | NA | NA | 0.031 | 0.000 | 0.000 | 0.000 | 0 |
| Lactobacillus iners (525328) | 1 | 0 | 0 | 0 | NA | NA | NA | NA | NA | NA | 0.031 | 0.000 | 0.000 | 0.000 | 0 |
| Lactococcus raffinolactis (1215915) | 1 | 0 | 0 | 0 | NA | NA | NA | NA | NA | NA | 0.031 | 0.000 | 0.000 | 0.000 | 0 |
| Porphyromonas somerae (1122975) | 1 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.031 | 0.000 | 0.031 | 0.000 | 0 |
| Prevotella bivia (868129) | 1 | 0 | 0 | 0 | NA | NA | NA | NA | NA | NA | 0.031 | 0.000 | 0.000 | 0.000 | 0 |
| Saccharomyces cerevisiae (559292) | 1 | 0 | 0 | 2 | NA | NA | NA | NA | NA | NA | 0.031 | 0.000 | 0.062 | 0.000 | 0 |
| Scardovia wiggsiae (857290) | 1 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.031 | 0.000 | 0.031 | 0.000 | 0 |
| Streptococcus anginosus (742820) | 1 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.031 | 0.000 | 0.031 | 0.000 | 0 |
| Streptococcus infantis (889204) | 1 | 0 | 0 | 4 | NA | NA | NA | NA | NA | NA | 0.031 | 0.000 | 0.125 | 0.000 | 0 |
| Subdoligranulum variabile (411471) | 1 | 0 | 0 | 2 | NA | NA | NA | NA | NA | NA | 0.031 | 0.000 | 0.062 | 0.000 | 0 |
| Succinatimonas hippei (762983) | 1 | 0 | 0 | 0 | NA | NA | NA | NA | NA | NA | 0.031 | 0.000 | 0.000 | 0.000 | 0 |
| Veillonella parvula (29466) | 12 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.375 | 0.000 | 0.031 | 0.000 | 0 |
| Actinomyces turicensis (883077) | 0 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.000 | 0.000 | 0.031 | 0.000 | 0 |
| Alloscardovia omnicolens (1120979) | 0 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.000 | 0.000 | 0.031 | 0.000 | 0 |
| Atopobium vaginae (525256) | 0 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.000 | 0.000 | 0.031 | 0.000 | 0 |
| Bacteroides coprocola (310298) | 0 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.000 | 0.000 | 0.031 | 0.000 | 0 |
| Bacteroides fluxus (763034) | 0 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.000 | 0.000 | 0.031 | 0.000 | 0 |
| Bacteroides sp 2 1 22 (469588) | 0 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.000 | 0.000 | 0.031 | 0.000 | 0 |
| Brevibacterium linens (321955) | 0 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.000 | 0.000 | 0.031 | 0.000 | 0 |
| Clostridium hylemonae (553973) | 0 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.000 | 0.000 | 0.031 | 0.000 | 0 |
| Clostridium nexile (500632) | 0 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.000 | 0.000 | 0.031 | 0.000 | 0 |
| Clostridium sp ATCC BAA 442 (649724) | 0 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.000 | 0.000 | 0.031 | 0.000 | 0 |
| Enterococcus casseliflavus (888066) | 0 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.000 | 0.000 | 0.031 | 0.000 | 0 |
| Enterococcus mundtii (1300150) | 0 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.000 | 0.000 | 0.031 | 0.000 | 0 |
| Eubacterium dolichum (428127) | 0 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.000 | 0.000 | 0.031 | 0.000 | 0 |
| Gardnerella vaginalis (585528) | 0 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.000 | 0.000 | 0.031 | 0.000 | 0 |
| Gemella sanguinis (1408440) | 0 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.000 | 0.000 | 0.031 | 0.000 | 0 |
| Haemophilus sputorum (1035839) | 0 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.000 | 0.000 | 0.031 | 0.000 | 0 |
| Lachnospiraceae bacterium 6 1 63FAA (658083) | 0 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.000 | 0.000 | 0.031 | 0.000 | 0 |
| Lactobacillus johnsonii (909954) | 0 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.000 | 0.000 | 0.031 | 0.000 | 0 |
| Lactobacillus mucosae (1130798) | 0 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.000 | 0.000 | 0.031 | 0.000 | 0 |
| Lactobacillus plantarum (525338) | 0 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.000 | 0.000 | 0.031 | 0.000 | 0 |
| Lactobacillus reuteri (585517) | 0 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.000 | 0.000 | 0.031 | 0.000 | 0 |
| Lactobacillus rhamnosus (568703) | 0 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.000 | 0.000 | 0.031 | 0.000 | 0 |
| Lactococcus garvieae (420889) | 0 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.000 | 0.000 | 0.031 | 0.000 | 0 |
| Leuconostoc mesenteroides (586220) | 0 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.000 | 0.000 | 0.031 | 0.000 | 0 |
| Marvinbryantia formatexigens (168384) | 0 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.000 | 0.000 | 0.031 | 0.000 | 0 |
| Parabacteroides sp 20 3 (469591) | 0 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.000 | 0.000 | 0.031 | 0.000 | 0 |
| Slackia piriformis (742818) | 0 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.000 | 0.000 | 0.031 | 0.000 | 0 |
| Streptococcus constellatus (1035184) | 0 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.000 | 0.000 | 0.031 | 0.000 | 0 |
| Streptococcus tigurinus (1282664) | 0 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.000 | 0.000 | 0.031 | 0.000 | 0 |
| Turicibacter sanguinis (702450) | 0 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.000 | 0.000 | 0.031 | 0.000 | 0 |
| UP000500941 candidate division TM7 single cel… (NA) | 0 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.000 | 0.000 | 0.031 | 0.000 | 0 |
| Weissella confusa (1127131) | 0 | 0 | 0 | 1 | NA | NA | NA | NA | NA | NA | 0.000 | 0.000 | 0.031 | 0.000 | 0 |

Patient-specific / niche signatures

    LaTeX table fragments written to: ~/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/tables_latex 

    Full integrated CSV written to:   ~/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/Integrated_Metagenomic_Analysis_Full.csv 

# Inputs

| Input | File / object | Description |
|----|----|----|
| Deconvolution reference tables | `newNAMS_updated_inv.rda`, `CHEMnamsKEGGCMPD_inv_new.rda` (`DATA_DIR`) | Taxon/metabolite name-mapping and reference-compound lookup tables loaded in Chunk 0; used to annotate/resolve taxon identifiers upstream of this workflow. |
| Per-patient trajectory folder | `RAW_FOLDER` (`data/raw_trajHM/relAbu_distanceSummary_allPairs_*.csv`) | One raw file per patient pair, long-format with `bacteria`, `subgroup`, `wRef`, `wStart`, `wHat` (+ distance columns); loaded and normalised by `load_trajectory_folder()`, which tolerates header-casing variants and falls back to loading every CSV/TSV/TXT file in the folder (with a warning) if none match the expected naming pattern. |
| Helper scripts | `SRC_DIR` (`../src/*.R`) — all 9 sourced in the setup chunk | `make_taxon_labels.R`, `long_to_matrix.R`, `load_trajectory_folder.R`, `classify_trajectory_status.R`, `filter_active_taxa.R`, `build_subgroup_annotation.R`, `build_status_count_matrix.R`, `make_status_annotation.R`, `build_trajectory_heatmaps.R` — see Main functions below. |
| Filter configuration | `PREVALENCE_MIN_TRAJ`, `PREVALENCE_THRESHOLD`, `ABUNDANCE_MIN_TOTAL`, `ABUNDANCE_AGG`, `TOP_N_TAXA`, `TOP_N_RANK_BY` | User-overridable thresholds controlling which taxa are considered “active” and, optionally, capped to the top-N for display. |

# Outputs

| Output | Type | Description |
|----|----|----|
| `htA`, `htB`, `htC` | `ComplexHeatmap::Heatmap` objects (rendered in-doc) | Heatmap A (`wHat` abundance), Heatmap B (`delta = wHat - wStart`), Heatmap C (per-taxon status counts across trajectories). |
| `DATA_DIR/trajHM_A.csv`, `trajHM_B.csv`, `trajHM_C.csv` | CSV | Taxon × trajectory wide-format exports of `wHat_wide`, `delta_wide`, and the status count matrix `sm_C`, written in Chunk 2 for downstream reuse. |
| `DATA_DIR/Integrated_Metagenomic_Analysis_Full.csv` | CSV | Full species-level table merging quantitative shift metrics (mean/max abundance and delta, % relative change) with categorical status frequencies, produced in Chunk 5. |
| `DATA_DIR/tables_latex/*.tex` | LaTeX fragments | One `\input{}`-ready `.tex` table per manuscript subset (top-20 increased/removed, core ≥70% increased/removed, shared core responders, inconsistent taxa, patient-specific taxa), produced in Chunk 5. |

# Assumptions

> [!NOTE]
>
> - `RAW_FOLDER` already contains one raw trajectory file per patient
>   pair (named `relAbu_distanceSummary_allPairs_*.csv/tsv/txt`),
>   produced upstream by `derive_wVecHeatmap_withModulatedBacteria()`
>   (Chunk 1 — currently not executed in this document; see the
>   commented legacy code for the generating step).
>   `load_trajectory_folder()` will still attempt to load any
>   CSV/TSV/TXT file in the folder if none match that naming pattern,
>   but each file must resolve `bacteria`, `subgroup`, `wRef`, `wStart`,
>   `wHat` after its built-in header/casing normalisation, or that file
>   is skipped with a warning.
> - All nine helper scripts under `SRC_DIR` (`../src/`) are present and
>   loadable — sourced once, in the setup chunk, via
>   `source(file.path(SRC_DIR, "<script>.R"))` — and
>   `newNAMS_updated_inv.rda` / `CHEMnamsKEGGCMPD_inv_new.rda` exist
>   under `DATA_DIR`.
> - `DATA_DIR`, `RAW_FOLDER`, and `CLR_FOLDER` resolve to writable paths
>   relative to `ROOT_PROJECT`; Chunk 2 creates `DATA_DIR` if missing
>   before exporting `trajHM_A/B/C.csv`.
> - `wStart`, `wHat`, and `wRef` are non-negative relative abundances
>   (or coercible to numeric with blanks/`"NA"` treated as zero, as
>   handled by `classify_trajectory_status()`); `epsilon = 1e-9` is used
>   as the effective-zero threshold throughout, including inside
>   `filter_active_taxa()`’s prevalence test.
> - `combined$subgroup` takes values that include `"xtrs"` for
>   algorithm-introduced taxa (used by both
>   `classify_trajectory_status()`’s *extra* rule and
>   `make_row_annotation()`’s subgroup colour key) and presumably
>   `"shared"` / `"ref_specific"` for the others, per
>   `build_subgroup_annotation.R`’s default colour mapping.
> - Chunk 5 must run after Chunk 2 in the same session (or after
>   re-running Chunk 2’s exports), since it reads `trajHM_A/B/C.csv`
>   from `DATA_DIR` rather than recomputing them.

# Methodological decisions

- **Status classification is rule-based, not distance-based**: each
  taxon × trajectory row is assigned to exactly one of *increased*,
  *decreased*, *removed*, *extra*, or *no_change* by direct comparison
  of `wStart` and `wHat` against `epsilon`, rather than via a clustering
  or distance-threshold approach (see `classify_trajectory_status()`).
  This keeps the classification deterministic and interpretable at the
  cost of not capturing shift *magnitude* within a status (`delta` and
  `pct_relative_change` are retained separately for that purpose).
- **Active-taxa filtering precedes any capping, and filters on
  `max(wStart, wHat)` rather than `wHat` alone**: `filter_active_taxa()`
  applies prevalence (`PREVALENCE_MIN_TRAJ`, `PREVALENCE_THRESHOLD`) and
  total-abundance (`ABUNDANCE_MIN_TOTAL`, `ABUNDANCE_AGG`) thresholds
  first, so that an optional `TOP_N_TAXA` cap (via `cap_top_n_taxa()`,
  ranked by `TOP_N_RANK_BY`) is only ever applied to taxa that already
  passed the primary filters. Deliberately using `pmax(wStart, wHat)`
  rather than `wHat` alone as the per-row “level” avoids a “removed”
  taxon (`wStart` high, `wHat` ~0) failing the abundance filter and
  vanishing from exactly the figure meant to show it disappearing.
- **Heatmap C excludes `no_change` by design**:
  `build_status_count_matrix()` restricts the taxon × status count
  matrix to the four “active” categories (*increased*, *decreased*,
  *extra*, *removed*) and drops all-zero rows, since including
  *no_change* would dominate every row without being informative for
  this particular view.
- **Colour scales are chosen per heatmap semantics**: Heatmap A (raw
  abundance) uses a sequential white→blue scale since values are
  non-negative; Heatmap B (delta) uses a diverging red-white-green scale
  centred at zero since shifts are signed; Heatmap C (counts) uses a
  sequential white→orange scale capped at `n_traj`.
- **Row and column clustering are both enabled** (`cluster_rows = TRUE`,
  `cluster_columns = TRUE`) on Heatmaps A and B so that taxa with
  similar abundance/shift profiles and trajectories with similar taxon
  compositions are each grouped, rather than preserving input order.
- **Taxon label collision safety-net**: `make_taxon_labels()` truncates
  long `Genus_species_...` strings for display;
  `classify_trajectory_status()` checks for label collisions across
  distinct `bacteria` IDs and falls back to the full untruncated string
  cohort-wide if any collision is detected, favouring correctness over
  label brevity.
- **CSV exports are rooted at `DATA_DIR`, not the render working
  directory**: the Chunk 2 exports of `trajHM_A/B/C.csv` and the Chunk 5
  export of `Integrated_Metagenomic_Analysis_Full.csv` all use
  `file.path(DATA_DIR, ...)` explicitly, since Quarto’s working
  directory during render does not reliably match `ROOT_PROJECT` and
  bare filenames had previously caused files to be written to unintended
  locations.
- **LaTeX tables are pre-rendered `.tex` fragments, and the inline
  preview is format-aware**: because this document renders to *both*
  `gfm` and `html`, `kableExtra` LaTeX tables are written to
  `DATA_DIR/tables_latex/*.tex` for direct `\input{}` into the
  manuscript’s own LaTeX source (safe regardless of render target, since
  it’s a plain file write). The *inline* preview, however, uses
  `knitr::is_html_output()` to switch between a styled `kableExtra` HTML
  table (when rendering to `html`) and a plain
  `knitr::kable(..., format = "pipe")` markdown table (when rendering to
  `gfm`/commonmark) — raw HTML output is not valid inside a commonmark
  target and previously halted the `gfm` render with “Functions that
  produce HTML output found in document targeting commonmark output”.

# Main functions

| Function / source | Role |
|----|----|
| `make_taxon_labels()` — `SRC_DIR/make_taxon_labels.R` | Builds short, collision-aware display labels from raw `<ID>_<Genus_species>` bacteria strings. |
| `long_to_matrix()` — `SRC_DIR/long_to_matrix.R` | Base-R long-to-wide reshape used to build `wHat_wide`, `delta_wide`, and (inside `build_status_count_matrix()`) the taxon × status count matrix. |
| `load_trajectory_folder()` — `SRC_DIR/load_trajectory_folder.R` | Reads every `relAbu_distanceSummary_allPairs_*` file in `RAW_FOLDER` (falling back to all CSV/TSV/TXT files if none match), normalises header casing, tags each row with a `trajectory` id parsed from the filename, and row-binds into `combined_raw` via `data.table::rbindlist()`. |
| `classify_trajectory_status()` — `SRC_DIR/classify_trajectory_status.R` | Cleans `wRef`/`wStart`/`wHat`, computes `delta`, assigns each row’s `status`, and builds collision-safe `taxon` labels (falling back cohort-wide to the full `bacteria` string if any label collision is detected). |
| `filter_active_taxa()` / `cap_top_n_taxa()` — `SRC_DIR/filter_active_taxa.R` | Applies the prevalence + total-abundance filter (on `pmax(wStart, wHat)`) to decide which taxa are “active”, then optionally caps further to the top-N by total abundance or `abs(delta)`. |
| `compute_subgroup_lookup()` / `make_row_annotation()` — `SRC_DIR/build_subgroup_annotation.R` | Build a taxon → majority-subgroup lookup and the shared `ComplexHeatmap::rowAnnotation` (colour-coded by `subgroup`: `shared` / `ref_specific` / `xtrs`) used across Heatmaps A/B/C. |
| `build_status_count_matrix()` — `SRC_DIR/build_status_count_matrix.R` | Builds the taxon × status count matrix (`sm_C`) underlying Heatmap C, restricted to the four active statuses and dropping all-zero rows. |
| `make_status_annotation()` — `SRC_DIR/make_status_annotation.R` | Builds Heatmap C’s top column colour-bar (`STATUS_COLOURS`: increased/decreased/extra/removed), silently guarding against any status name not present in the palette. |
| `build_abundance_heatmap()` / `build_delta_heatmap()` / `build_status_count_heatmap()` — `SRC_DIR/build_trajectory_heatmaps.R` | Construct Heatmaps A, B, and C respectively as `ComplexHeatmap::Heatmap` objects, including Heatmap C’s in-cell count labels via `layer_fun`. |
| `export_latex_table()` — Chunk 5 (this document) | Writes a `.tex` fragment per manuscript subset table to `DATA_DIR/tables_latex/` and returns an HTML preview for inline rendering. |

# Appendix

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-argelaguet2018" class="csl-entry">

<span class="nocase">Argelaguet, Ricard et al.</span> 2018. “Multi-Omics
Factor Analysis.” *Molecular Systems Biology* 14 (8): e8124.

</div>

</div>
