# Processing and taxonomic curation of the Gupta–Wirbel CRC microbiome dataset


- [Purpose](#purpose)
- [Workflow overview](#workflow-overview)
- [Inputs](#inputs)
- [Outputs](#outputs)
- [Assumptions](#assumptions)
- [Methodological decisions](#methodological-decisions)
- [Main functions](#main-functions)
- [Analysis](#analysis)
  - [Setup](#setup)
  - [Step 1 — Public compositional
    profiles](#step-1--public-compositional-profiles)
  - [Step 2 — Species occurring in the
    cohort](#step-2--species-occurring-in-the-cohort)
  - [Step 3 — Search against AGORA](#step-3--search-against-agora)
  - [Step 4 — Biocuration-guided resolution of ambiguous
    matches](#step-4--biocuration-guided-resolution-of-ambiguous-matches)
  - [Step 5 — Curated species-to-strain mapping
    table](#step-5--curated-species-to-strain-mapping-table)
  - [Step 6 — Optional: SQLite database and Extra taxa (work in
    progress)](#step-6--optional-sqlite-database-and-extra-taxa-work-in-progress)
  - [Hand-off to the next documents](#hand-off-to-the-next-documents)
- [Interpretation](#interpretation)
- [Session information](#session-information)
- [References](#references)

# Purpose

> **Objective.** The colorectal cancer (CRC) cohort of Wirbel et al.
> (<span class="nocase">Wirbel et al.</span> 2019) is used in its
> species-level form, as distributed with the GMHI 2020 resource (Gupta
> et al. 2020): hence the name *Gupta–Wirbel* dataset. This document
> describes how its CRC and healthy samples are obtained and how **every
> species observed in the cohort is mapped to a single strain-level
> AGORA reconstruction** (<span class="nocase">Magnúsdóttir et
> al.</span> 2017). The resulting curated **species-to-strain mapping
> table** precedes all functional program construction: it supplies the
> strain identifiers used to build the bacterial metabolic-potential
> matrix $S$.
>
> The workflow is implemented in the companion repository
> [`deconvolve_msmp`](https://github.com/persicomaria/deconvolve_msmp)
> (Persico et al. 2026). The construction of $S$ from the curated
> strains is documented in `1.1a`, and the annotation of its columns in
> `1.1b`.

# Workflow overview

The diagram covers the first two blocks of the cohort workflow of the
companion repository. Dashed arrows mark optional steps and the hand-off
to the next documents.

``` mermaid
flowchart TB
    subgraph DATA["1. Public compositional data"]
        direction TB
        A["Public CRC cohort<br>and sample identifiers<br>(Wirbel et al.)"] --> B["Species-level<br>relative-abundance profiles<br>(GMHI 2020)"]
        B --> C["Compile species<br>occurring in the cohort"]
    end

    subgraph MAP["2. Species-to-strain mapping"]
        direction TB
        C --> D["Search species against<br>AGORA models<br>AGORA773.xlsx"]
        D --> E{"Candidate<br>strain models"}
        E -->|None| F["Leave species unmapped"]
        E -->|One| G["Accept available strain"]
        E -->|Multiple| H["Biocuration-guided selection"]
        H --> I["Select intestinally<br>plausible strain"]
        G --> J["Curated species-to-strain mapping"]
        I --> J
        J --> K["Excel mapping table<br>wirbel2agora.xlsx"]
        K -.-> DB["Optional: species and strains<br>in an SQLite database"]
        EX["Optional hypothesis-testing layer:<br>Extra taxa set"] -.-> DB
    end

    K -.-> N1["1.1a Generation of S matrix"]
    K -.-> N2["Association of sample<br>abundances with S"]
```

# Inputs

| Input | File / object | Description |
|----|----|----|
| Wirbel et al. CRC cohort | [doi:10.1038/s41591-019-0406-6](https://doi.org/10.1038/s41591-019-0406-6) | Public fecal metagenomes of CRC patients and healthy controls; defines the cohort and its sample identifiers (<span class="nocase">Wirbel et al.</span> 2019) |
| GMHI 2020 species-level profiles | [jaeyunsung/GMHI_2020](https://github.com/jaeyunsung/GMHI_2020/) | Species-level relative-abundance profiles from which the cohort samples are taken (Gupta et al. 2020). \[TODO: file name and how the Wirbel samples are selected\] |
| AGORA strain reconstructions | [`data/external/AGORA773.xlsx`](https://github.com/persicomaria/deconvolve_msmp/blob/main/data/external/AGORA773.xlsx) | List of the 773 AGORA genome-scale reconstructions of human gut microbes (<span class="nocase">Magnúsdóttir et al.</span> 2017), searched for each cohort species |

# Outputs

| Output | Type | Description |
|----|----|----|
| [`data/raw/wirbel2agora.xlsx`](https://github.com/persicomaria/deconvolve_msmp/blob/main/data/raw/wirbel2agora.xlsx) | Excel table | Curated species-to-strain mapping: for each cohort species, the selected AGORA strain (or none) |
| SQLite database (optional) | database | Species, selected strains and Extra taxa organised in one database. Work in progress |

# Assumptions

> [!NOTE]
>
> - Species names in the GMHI 2020 profiles can be matched to the
>   species of the AGORA strain reconstructions. \[TODO: exact or
>   curated name matching?\]
> - One AGORA strain stands for its species in all downstream steps.
> - A species without any AGORA candidate is left unmapped; its
>   abundance is not represented in any metabolic profile.

# Methodological decisions

- **Cohort.** The CRC and healthy samples of Wirbel et al.
  (<span class="nocase">Wirbel et al.</span> 2019), taken as
  species-level relative-abundance profiles from GMHI 2020 (Gupta et al.
  2020).
- **Reference of microbial programs.** AGORA, the release of 773
  strain-level reconstructions of human gut microbes
  (<span class="nocase">Magnúsdóttir et al.</span> 2017).
- **One strain per species.** Each cohort species is searched against
  AGORA. With no candidate, the species is left unmapped; with one, it
  is accepted; with several, a **biocuration-guided best match** retains
  the strain considered most compatible with the human intestinal
  environment. \[TODO: biocuration criteria\]
- **The Excel mapping table is authoritative.** All later steps
  (proteome acquisition, functional annotation, KO, $M$ and $S$
  matrices, and the association of sample abundances with $S$) take
  their strain identifiers from `wirbel2agora.xlsx`.
- **Optional extensions.** An SQLite database of species and strains,
  with an optional *Extra taxa* set for hypothesis testing, is being
  designed and is not required by the main workflow.

# Main functions

| Function / source | Role |
|----|----|
| \[TODO: script(s) compiling the cohort species, if any\] | Species list from the abundance profiles |
| Biocuration (manual) | Resolution of species with several AGORA candidates |

# Analysis

## Setup

Paths are found from the location of this document, so the repository
can be cloned anywhere. Set the environment variable
`PROJECT_ROOT_OVERRIDE` \[TODO: final name\] to point to the project
folder explicitly.

``` r
# ── Paths: found from the location of this document, no path to edit ─────────
# The folder of this document, however it is run: Quarto/knitr render, RStudio,
# source("...R"), Rscript, or the working directory as a last resort. knitr is
# asked first: under `quarto render`, --file= points to Quarto's own R script.
get_script_dir <- function() {
  inp <- tryCatch(knitr::current_input(dir = TRUE), error = function(e) NULL)   # 1. render
  if (!is.null(inp) && nzchar(inp) && file.exists(inp))
    return(dirname(normalizePath(inp, winslash = "/", mustWork = FALSE)))
  for (i in rev(seq_len(sys.nframe()))) {                                       # 2. source("file.R")
    f <- sys.frame(i)$ofile
    if (!is.null(f) && nzchar(f)) return(dirname(normalizePath(f, winslash = "/", mustWork = FALSE)))
  }
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)   # 3. Rscript file.R
  if (length(file_arg) > 0)
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = FALSE)))
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {   # 4. RStudio, line by line
    path <- rstudioapi::getActiveDocumentContext()$path
    if (!is.null(path) && nzchar(path))
      return(dirname(normalizePath(path, winslash = "/", mustWork = FALSE)))
  }
  normalizePath(getwd(), winslash = "/", mustWork = FALSE)                       # 5. fallback
}

# Project root: the first folder, from the document upwards, that contains both
# data/ and src/ (e.g. .../PROJECT/docs/1_Preamble -> .../PROJECT).
# Set the environment variable PROJECT_ROOT_OVERRIDE to override.
find_project_root <- function(start, max_up = 6) {
  env <- Sys.getenv("PROJECT_ROOT_OVERRIDE")
  if (nzchar(env)) return(normalizePath(env, winslash = "/", mustWork = TRUE))
  d <- normalizePath(start, winslash = "/", mustWork = FALSE)
  for (i in 0:max_up) {
    if (dir.exists(file.path(d, "data")) && dir.exists(file.path(d, "src"))) return(d)
    up <- dirname(d); if (identical(up, d)) break; d <- up
  }
  stop("No folder with data/ and src/ found above ", start,
       ". Set PROJECT_ROOT_OVERRIDE to the project folder.")
}

SCRIPT_DIR   <- get_script_dir()
PROJECT_ROOT <- find_project_root(SCRIPT_DIR)
SRC_DIR      <- file.path(PROJECT_ROOT, "src")
DATA_DIR     <- file.path(PROJECT_ROOT, "data")
FIG_DIR      <- file.path(PROJECT_ROOT, "figures")
```

``` r
# ── Inputs and outputs of this document (companion repository layout) ───────
AGORA_FILE   <- file.path(DATA_DIR, "external", "AGORA773.xlsx")    # AGORA strain list
MAPPING_FILE <- file.path(DATA_DIR, "raw", "wirbel2agora.xlsx")     # curated mapping
```

## Step 1 — Public compositional profiles

The cohort is defined by the CRC and healthy samples of Wirbel et al.
(<span class="nocase">Wirbel et al.</span> 2019). Their species-level
relative-abundance profiles are taken from the GMHI 2020 resource (Gupta
et al. 2020). \[TODO: which GMHI file, how the Wirbel samples are
identified in it, numbers of CRC and healthy samples.\]

``` r
# TODO: read the GMHI 2020 species-level table and keep the Wirbel samples
```

## Step 2 — Species occurring in the cohort

All species with a non-zero abundance in at least one sample of the
cohort are compiled into one list: these are the species to be mapped.
\[TODO: number of species; any abundance or prevalence threshold.\]

``` r
# TODO: species with non-zero abundance in at least one cohort sample
```

## Step 3 — Search against AGORA

Each cohort species is searched among the 773 strain reconstructions of
AGORA (<span class="nocase">Magnúsdóttir et al.</span> 2017), listed in
`AGORA773.xlsx`. The search returns zero, one or several candidate
strains per species.

``` r
agora <- readxl::read_excel(AGORA_FILE)
dim(agora)
head(agora)
```

## Step 4 — Biocuration-guided resolution of ambiguous matches

| Candidates in AGORA | Decision |
|----|----|
| None | Species left unmapped |
| One | Strain accepted |
| Several | Biocuration-guided selection of the strain most compatible with the human intestinal environment |

\[TODO: the biocuration criteria (e.g. isolation source, reference
strain, literature evidence) and how many species fall in each row.\]

## Step 5 — Curated species-to-strain mapping table

The curated mapping is exported as an Excel table, `wirbel2agora.xlsx`.
It is the single source of strain identifiers for every later step.

``` r
mapping <- readxl::read_excel(MAPPING_FILE)
dim(mapping)
head(mapping)
```

**Reading the results.** \[TODO: numbers of mapped and unmapped species;
columns of the table.\]

## Step 6 — Optional: SQLite database and Extra taxa (work in progress)

The selected species and strains can be organised in an SQLite database.
An optional *Extra taxa* set, a hypothesis-testing layer, can be added
to it. This design is being expanded and is not required by the main
workflow.

<img src="figures/sqliteDBoptional.png" style="width:95.0%"
alt="Initial design of the optional SQLite database (work in progress)." />

## Hand-off to the next documents

The strain identifiers of `wirbel2agora.xlsx` are used to acquire
proteomes, annotate them and build the matrices $M$ and $S$ (`1.1a`).

> [!IMPORTANT]
>
> Proteome acquisition or functional annotation can fail for some
> selected strains, so the realised $S$ can contain fewer organisms than
> the mapping table. Each sample $j$ is therefore associated with $S$
> through
> $C_j = \{\text{mapped strains in sample } j\} \cap \{\text{columns of } S\}$
> (`COMMON` in the code), giving the sample metabolic profile
> $\mathbf{d}_j = \mathbf{S}_{[:,C_j]}\,\mathbf{a}_{[C_j,j]}$, where
> $\mathbf{a}_j$ is the relative-abundance vector of sample $j$.

# Interpretation

- **Computationally.** The cohort is reduced to one list of species, and
  each species to at most one AGORA strain. This mapping fixes the set
  of microbial programs that $S$ can contain, and therefore which part
  of each sample’s abundance can be turned into a metabolic profile.
- **Biologically.** Each strain stands for its species. Where several
  strains were available, biocuration favoured the one most plausible in
  the human gut, so the metabolic programs of $S$ reflect intestinal
  rather than arbitrary strains. Species without an AGORA reconstruction
  do not contribute to the metabolic profiles.

# Session information

``` r
sessionInfo()
```

# References

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-gupta2020" class="csl-entry">

Gupta, Vinod K., Minsuk Kim, Utpal Bakshi, et al. 2020. “A Predictive
Index for Health Status Using Species-Level Gut Microbiome Profiling.”
*Nature Communications* 11: 4635.
<https://doi.org/10.1038/s41467-020-18476-8>.

</div>

<div id="ref-magnusdottir2017" class="csl-entry">

<span class="nocase">Magnúsdóttir, Stefanía, Almut Heinken, Laura Kutt,
et al.</span> 2017. “Generation of Genome-Scale Metabolic
Reconstructions for 773 Members of the Human Gut Microbiota.” *Nature
Biotechnology* 35: 81–89. <https://doi.org/10.1038/nbt.3703>.

</div>

<div id="ref-persico2026" class="csl-entry">

Persico, Maria, Daniela De Canditiis, Kateřina Šumberová, and Eva
Budinská. 2026.
*microbiomeDeconvolution: Reference-Guided Reconstruction of Microbial
Communities Towards a Target Metabolic Potential*. Zenodo.
<https://doi.org/10.5281/zenodo.25198835>.

</div>

<div id="ref-wirbel2019" class="csl-entry">

<span class="nocase">Wirbel, Jakob, Paul Theodor Pyl, Ece Kartal, et
al.</span> 2019. “Meta-Analysis of Fecal Metagenomes Reveals Global
Microbial Signatures That Are Specific for Colorectal Cancer.” *Nature
Medicine* 25: 679–89. <https://doi.org/10.1038/s41591-019-0406-6>.

</div>

</div>
