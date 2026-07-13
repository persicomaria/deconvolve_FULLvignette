# Single Individual Story: integrated view deconvolution lasagna heatmap
Maria Persico
Invalid Date

- [<span class="toc-section-number">1</span> Purpose](#purpose)
- [<span class="toc-section-number">2</span> Workflow
  overview](#workflow-overview)
- [<span class="toc-section-number">3</span> Inputs](#inputs)
- [<span class="toc-section-number">4</span> Outputs](#outputs)
- [<span class="toc-section-number">5</span> Assumptions](#assumptions)
- [<span class="toc-section-number">6</span> Methodological
  decisions](#methodological-decisions)
- [<span class="toc-section-number">7</span> Main
  functions](#main-functions)
- [<span class="toc-section-number">8</span> Example](#example)
- [<span class="toc-section-number">9</span>
  Interpretation](#interpretation)

# Purpose

> **Objective.** The objective of this workflow is to enable an
> integrative view of metabolites PRMT scores and associated bacteria
> for a single paired sample (healthy individual paired with a CRC one).
> The bacteria selection to be inspected in the four multi panel output
> figure consists of three types of intestinal flora: the one named
> start microbial consortium, the one named estimated microbial
> community and the one named reference microbial community; start and
> estimated communities refer (in our particular experiment setting) to
> healthy individuals in our chosen proof of concept Wirbel’s cohort
> whereas reference microbial community refers to the bacteria found in
> the intestinal flora of individuals who have been diagnosed with CRC
> as descibed in Wirbel’
> metadata([dcvltnFull](https://github.com/persicomaria/deconvolve_FULLvignette/tree/main/extdata)).
> The core function of this workflow is an extremely flexible
> visualization function: here some possible questions this workflow can
> address within the\> deconvolution pipeline. -Which are the bacteria
> driver for a specific set of metabolites -Which are the metabolites
> contributed by the extra set bacteria I have used in my computational
> experiment -Which are the bacteria that had to be depleted bacause
> contrasting with the objective of the deconvolution algorithm, that is
> recovering the reference metabolic state.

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
# Replace eval=FALSE with eval=TRUE once filled via fill_chunks.sh
```

``` r
# Replace eval=FALSE with eval=TRUE once filled via fill_chunks.sh
```

# Interpretation

Explain how the outputs should be read — computationally (what the
numbers mean) and biologically (what they imply for the CRC cohort).
