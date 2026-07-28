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

> **Objective.** Describe the scientific objective of this workflow and
> the question it addresses within the deconvolution pipeline.

# Workflow overview

``` mermaid
flowchart TD
    A[Input data] --> B[Processing]
    B --> C[Results]
    C --> D[Biological interpretation]
```

# Example

## Chunk 1 — Data preparation

Describe one representative use case. Non-executed code illustrating the
calling pattern:

## Chunk 2 — Heatmap visualisation

``` r
# ── 1. Execute the modular R script ──────────────────────────────────────────
# Uses setup variables (ROOT_PROJECT, RAW_FOLDER) defined in chunck0
# Reads CSVs, cleans zero-rows, and exports standalone PNG files
source(file.path(SRC_DIR, "draw_trajHM_bactCatIncrDecrRemovedExtras_allH2Closest.v9.R"))

# ── 2. Display Heatmaps in the Quarto Output (GFM / HTML) ─────────────────────
# Since the script creates the ComplexHeatmap objects htA, htB, and htC,
# we call draw() directly so Quarto renders them inline in your output.

draw(htA, heatmap_legend_side = "right", annotation_legend_side = "right")
```

![](cl-classify-compositional-shifts-heatmapsv5_files/figure-commonmark/chunck3-1.png)

``` r
draw(htB, heatmap_legend_side = "right", annotation_legend_side = "right")
```

![](cl-classify-compositional-shifts-heatmapsv5_files/figure-commonmark/chunck3-2.png)

``` r
draw(htC, heatmap_legend_side = "right", annotation_legend_side = "right")
```

![](cl-classify-compositional-shifts-heatmapsv5_files/figure-commonmark/chunck3-3.png)

# Interpretation

Explain how the outputs should be read — computationally (what the
numbers mean) and biologically (what they imply for the CRC cohort).

# Chunk 3 — Appendix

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

# Appendix

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-argelaguet2018" class="csl-entry">

<span class="nocase">Argelaguet, Ricard et al.</span> 2018. “Multi-Omics
Factor Analysis.” *Molecular Systems Biology* 14 (8): e8124.

</div>

</div>
