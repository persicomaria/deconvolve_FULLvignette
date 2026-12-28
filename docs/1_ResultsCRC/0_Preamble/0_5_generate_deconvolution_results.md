# Generation of the deconvolution results of the Gupta–Wirbel CRC cohort


- [Purpose](#purpose)
- [Workflow overview](#workflow-overview)
- [Inputs](#inputs)
- [Outputs](#outputs)
- [Assumptions](#assumptions)
- [Methodological decisions](#methodological-decisions)
- [Main functions](#main-functions)
- [Analysis](#analysis)
  - [Setup](#setup)
  - [Step 1 — Cohort data aligned with
    S](#step-1--cohort-data-aligned-with-s)
  - [Step 2 — Candidate extra taxa](#step-2--candidate-extra-taxa)
  - [Step 3 — Directed pairs (design)](#step-3--directed-pairs-design)
  - [Step 4 — Deconvolution of every
    pair](#step-4--deconvolution-of-every-pair)
  - [Step 5 — Optimal trajectories](#step-5--optimal-trajectories)
  - [Step 6 — Full results on Zenodo](#step-6--full-results-on-zenodo)
- [Interpretation](#interpretation)
- [Session information](#session-information)
- [References](#references)

# Purpose

> **Objective.** Each healthy individual of the cohort is deconvolved
> towards each CRC patient. Starting from the healthy community
> (*start*), the algorithm estimates the composition (*hat*) whose
> metabolic profile best reproduces that of the patient (*reference*),
> using the taxa of the healthy individual plus a set of candidate
> *extra* taxa. This experimental design gives one deconvolution per
> directed healthy → CRC pair.
>
> This document records how the full set of deconvolution results was
> generated, and how its reproducibility subset, the **optimal
> trajectories** (one pair per healthy individual), was extracted. The
> optimal trajectories are the input of the cohort-level analyses
> (e.g. `01_mofa_model.qmd`).

# Workflow overview

``` mermaid
flowchart TD
    A["Cohort abundance profiles<br>reordered.listOfDataFramesBoth.rda<br>(32 healthy, 22 CRC)"]
    B["Final S matrix<br>(1.2)"]
    X["Candidate extra taxa<br>extras.33"]
    C["prepareCohortData()<br>pruning, rescaling, pairs"]
    D["704 directed pairs<br>hea1..32 → pat1..22"]
    E["deconvoluteMAIN()<br>one run per pair"]
    F["Full results<br>data/dcvltn_results_2Oct2026<br>(704 files, Zenodo)"]
    G["Optimal trajectory per healthy<br>lowest predErr"]
    H["data/optimal_traj_dcvltn_res<br>(32 files, GitHub)"]
    I["Cohort-level analyses<br>(e.g. MOFA)"]

    A --> C
    B --> C
    C --> D --> E
    X --> E
    E --> F --> G --> H --> I
```

# Inputs

| Input | File / object | Description |
|----|----|----|
| Cohort abundance profiles | `extdata/reordered.listOfDataFramesBoth.rda` (`reordered.listOfDataFramesH`, `reordered.listOfDataFramesCRC`) | Relative abundances of the 32 healthy and 22 CRC samples, on the curated strain identifiers (`1.1`) |
| Metabolic-potential matrix | `data/Smat2026.rda` | Final $S$, 4,195 compounds × 314 taxa (`1.2`) |
| Candidate extras (pathobionts) | `extdata/extras_exp1_b_reverse_23bacteria_segata2019_16fusobactAGORA773.rda` (`extras_exp1_b_reverse`) | 23 candidate pathogenic or pathobiont taxa, from the CRC meta-analysis of Thomas et al. (**thomas2019?**), restricted to taxa with an AGORA773 reconstruction |
| Candidate extras (probiotics) | `extdata/probiotics.10.rda` (`probiotics`) | 10 probiotic taxa, offered to the algorithm alongside the pathobionts |
| Name vectors | `data/newNAMS.rda`, `data/CHEMnamsKEGGCMPD.rda` | Readable taxon and compound names (`1.3`) |

All raw sources used to assemble the cohort and the candidate extras are
in the repository folder `extdata/`.

# Outputs

| Output | Type | Description |
|----|----|----|
| `data/dcvltn_results_2Oct2026/dcvltn_res_heaX_patY.rda` | 704 `.rda` files, ~1.3 GB | Full set of deconvolution results, one object `res` per pair. Deposited on Zenodo (Persico and Budinská 2026): [doi:10.5281/zenodo.25721120](https://doi.org/10.5281/zenodo.25721120) |
| `data/optimal_traj_dcvltn_res/dcvltn_res_heaX_patY.rda` | 32 `.rda` files, ~32 MB (Git LFS) | Optimal trajectories: one pair per healthy individual |
| `data/optimal_traj_dcvltn_res/optimal_pairs_manifest.csv` | table | `hea`, `pat`, `predErr`, `file` of each optimal pair |
| `data/optimal_traj_dcvltn_res/optimal_pairs_md5.txt` | checksums | MD5 of the 32 files, to check them against the Zenodo archive |

# Assumptions

> [!NOTE]
>
> - **Trajectories are *in silico*.** We refer to these reference-guided
>   changes as *in silico trajectories*. A trajectory describes the
>   computational transition from a starting microbial community towards
>   the metabolic potential of a selected reference community and does
>   not imply a longitudinally observed or causal trajectory of disease
>   development. In this scenario, a healthy individual represents the
>   starting community and an individual with CRC the reference
>   community, together forming a healthy–CRC pair.
> - The abundance profiles and $S$ share their taxon identifiers; taxa
>   of a sample absent from $S$ cannot take part in its deconvolution.
> - A healthy community can be moved towards a CRC profile only by
>   re-weighting its own taxa and adding taxa from the candidate extras.
> - Each pair is deconvolved independently of all others.

# Methodological decisions

- **Model.** The metabolic profile of a community is
  $\mathbf d = S\mathbf w$. For each pair, the composition of the
  reconstructed community is

  $$
  \begin{aligned}
  \hat{\mathbf w} &= \underset{\mathbf w}{\operatorname{arg\,min}}
  \left\| A\left(S_{\mathrm{adm}}\mathbf w - \mathbf d_{\mathrm{ref}}\right)\right\|_2^2,\\
  \text{subject to}\qquad w_j &\ge 0,\quad j = 1,\ldots,q,\\
  \sum_{j=1}^{q} w_j &= 100,
  \end{aligned}
  $$

  where $\mathbf d_{\mathrm{ref}} = S\mathbf w_{\mathrm{ref}}$ is the
  metabolic profile of the CRC reference, $S_{\mathrm{adm}}$ the columns
  of $S$ of the $q$ *admissible* taxa (the taxa of the healthy start
  plus the candidate extras), and $A$ a diagonal matrix of feature
  weights that determines the contribution of each metabolic feature to
  the objective. Feature exclusion is a special case, obtained by
  assigning zero weight to a feature. Here no weighting is applied
  (`feature_weights = NULL`): $A = I$, the unweighted formulation based
  on Euclidean distance. The non-negativity constraint keeps the
  abundances biologically meaningful, and the sum constraint preserves
  the compositional nature of the reconstructed community.

- **Reconstruction quality.** The reconstructed metabolic potential
  $\hat{\mathbf d} = S_{\mathrm{adm}}\hat{\mathbf w}$ is compared with
  the target profile by the relative approximation error

  $$
  e_{\mathrm{approx}} =
  \frac{\left\|\mathbf d_{\mathrm{ref}} - \hat{\mathbf d}\right\|_2}
       {\left\|\mathbf d_{\mathrm{ref}}\right\|_2},
  $$

  stored as `predErr` in each result.

- **Design.** Every healthy individual is the *start* and every CRC
  patient the *reference*: $32 \times 22 = 704$ directed pairs.

- **Candidate taxa.** In CRC, one biologically plausible source of
  perturbations of a healthy community is the acquisition of potentially
  pathogenic taxa originating from the oral microbiome. The individual’s
  existing microbial composition is therefore used as the starting
  community, and possible additions are restricted to a predefined set
  of candidate taxa, while taxa already present in the community may
  decrease or be eliminated. The admissible taxa are the taxa of the
  healthy start with non-zero abundance plus `extras.33`, the union of
  23 candidate pathogenic or pathobiont taxa (`extras_exp1_b_reverse`)
  and 10 probiotics (`probiotics`). The probiotics are offered alongside
  the pathobionts on purpose: the algorithm is free to choose between
  them, and which ones it selects is itself a result.

- **Solver settings.** Convex optimisation with `CVXR` and the ECOS
  solver; no OMP pre-selection (`ompCall = FALSE`); no feature weights.
  The sum-to-100 constraint is part of the optimisation
  (`renormalize = TRUE`); afterwards, weights below `1e-5` are set to
  zero.

- **Dictionary.** All deconvolutions use the final $S$, `Smat2026`
  (`1.2`).

- **Optimal trajectory.** For each healthy individual, the pair with the
  lowest prediction error (`predErr`) is kept; its patient is the
  *attractor* of that individual. Ties are broken by order.

- **Data availability.** The full results (~1.3 GB) are deposited on
  Zenodo (Persico and Budinská 2026); only the 32 optimal trajectories are
  kept in the repository.

# Main functions

| Function / source | Role |
|----|----|
| `prepareCohortData()` (`src/flexible_data_ingestion.R`) | Aligns the cohorts with $S$: pruning, rescaling and generation of the pairs |
| `deconvoluteMAIN()` (`src/deconvoluteMAINv3.R`) | Runs one deconvolution: start/reference alignment, extras, contribution matrices |
| `deconvoluteCORE()` (`src/deconvoluteCOREv2.R`) | Constrained convex optimisation with `CVXR` |
| `omp()` (`src/omp_saveDetails.R`) | Orthogonal Matching Pursuit pre-selection (R6 class); not used here (`ompCall = FALSE`) |
| `scripts/make_optimal_traj_subset.sh` | Extracts the optimal trajectories into the repository |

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
library(CVXR)
library(R6)
library(conflicted)
conflicts_prefer(base::`%*%`)
conflicts_prefer(stats::var)

# ── Core deconvolution functions ─────────────────────────────────────────────
source(file.path(SRC_DIR, "omp_saveDetails.R"))
source(file.path(SRC_DIR, "deconvoluteCOREv2.R"))
source(file.path(SRC_DIR, "deconvoluteMAINv3.R"))
source(file.path(SRC_DIR, "flexible_data_ingestion.R"))

EXTDATA_DIR <- file.path(PROJECT_ROOT, "extdata")                 # raw sources
RES_DIR <- file.path(DATA_DIR, "dcvltn_results_2Oct2026")      # full results (Zenodo)
OPT_DIR <- file.path(DATA_DIR, "optimal_traj_dcvltn_res")      # optimal trajectories (GitHub)
```

## Step 1 — Cohort data aligned with S

The abundance profiles of the 32 healthy individuals and 22 CRC patients
are aligned with the columns of $S$ in one step, which also rescales
them and prepares the pairs.

``` r
load(file.path(EXTDATA_DIR, "reordered.listOfDataFramesBoth.rda"))
load(file.path(DATA_DIR, "Smat2026.rda"))                      # final S (1.2)

cohort_data <- prepareCohortData(
  start_cohort  = reordered.listOfDataFramesH,
  target_cohort = reordered.listOfDataFramesCRC,
  smat          = Smat2026,
  exclude_taxa  = NULL,
  start_prefix  = "hea",
  target_prefix = "pat"
)
str(cohort_data, max.level = 1)    # Smat, W_start, W_target, pairs
```

## Step 2 — Candidate extra taxa

The candidate extras are 23 pathogenic or pathobiont taxa and 10
probiotics, read from `extdata/`.

``` r
load(file.path(EXTDATA_DIR,
     "extras_exp1_b_reverse_23bacteria_segata2019_16fusobactAGORA773.rda"))  # extras_exp1_b_reverse (23)
load(file.path(EXTDATA_DIR, "probiotics.10.rda"))                            # probiotics (10)

extras.33 <- unique(c(extras_exp1_b_reverse, probiotics))
length(extras.33)                                               # 33
```

## Step 3 — Directed pairs (design)

``` r
healthy_ids <- paste0("hea", 1:32)
crc_ids     <- paste0("pat", 1:22)

pairs_list <- as.vector(outer(healthy_ids, crc_ids, paste, sep = "_"))
length(pairs_list)                                              # 704
```

## Step 4 — Deconvolution of every pair

Each pair is deconvolved once and saved as its own file, so an
interrupted run restarts where it stopped.

``` r
dir.create(RES_DIR, showWarnings = FALSE, recursive = TRUE)

for (pair in pairs_list) {
  file_path <- file.path(RES_DIR, paste0("dcvltn_res_", pair, ".rda"))
  if (file.exists(file_path)) next                              # already done

  ids    <- strsplit(pair, "_")[[1]]
  w_start_full <- cohort_data$W_start[, ids[1]]                 # healthy start
  w_ref        <- cohort_data$W_target[, ids[2]]                # CRC reference

  res <- deconvoluteMAIN(
    Smat            = cohort_data$Smat,
    wRef            = w_ref,
    wStart          = w_start_full[w_start_full > 0],           # taxa of the start only
    xtrs            = extras.33,
    feature_weights = NULL,
    ompCall         = FALSE,
    solver          = "ECOS",
    zero_threshold  = 1e-5,
    renormalize     = TRUE
  )
  save(res, file = file_path)
}
```

Each file holds one object `res`. The elements used downstream are:

| Element | Content |
|----|----|
| `wStart`, `wRef`, `wHat` | Start, reference and estimated compositions (weights summing to 100) |
| `predErr` | Relative approximation error $e_{\mathrm{approx}}$ between $\hat{\mathbf d}$ and $\mathbf d_{\mathrm{ref}}$ (see Methodological decisions) |
| `C_Start`, `C_Hat`, `C_Ref` | Contribution matrices (compounds × taxa): contribution of each taxon to each compound in the start, estimated and reference communities |
| `xtrs_effective` | Extras used by the estimate and absent from the healthy start |

## Step 5 — Optimal trajectories

For each healthy individual, the pair with the lowest `predErr` is kept.
The 32 selected files are copied into `data/optimal_traj_dcvltn_res` by
`scripts/make_optimal_traj_subset.sh`, together with a manifest and MD5
checksums.

``` r
manifest <- read.csv(file.path(OPT_DIR, "optimal_pairs_manifest.csv"))
nrow(manifest)                         # 32 trajectories
length(unique(manifest$pat))           # number of attractors
head(manifest)

# The repository copy is complete
stopifnot(all(file.exists(file.path(OPT_DIR, manifest$file))))
```

**Reading the results.** All 32 optimal reconstructions reproduce the
metabolic profile of their attractor closely: `predErr` ranges from
0.0009 to 0.0157 (median 0.0047), i.e. a relative approximation error
below 1.6 %. The 32 healthy individuals land on only **9 of the 22 CRC
patients**, and unevenly:

| Attractor           | pat1 | pat8 | pat9 | pat10 | pat6 | pat11 | pat13 | pat17 | pat18 |
|---------------------|:----:|:----:|:----:|:-----:|:----:|:-----:|:-----:|:-----:|:-----:|
| Healthy individuals |  8   |  6   |  5   |   5   |  3   |   2   |   1   |   1   |   1   |

Four attractors (pat1, pat8, pat9, pat10) collect 24 of the 32
trajectories.

## Step 6 — Full results on Zenodo

The 704 files are archived as `28Dec2026dcvltn_results_2Oct2026.tar.gz`
(~1.3 GB) on Zenodo,
[doi:10.5281/zenodo.25721120](https://doi.org/10.5281/zenodo.25721120)
(Persico and Budinská 2026). To download them into
`data/dcvltn_results_2Oct2026/`, run from anywhere inside the repository:

``` bash
bash scripts/download_dcvltn_results.sh
```

The script also checks that the 32 optimal files match the repository copy.

# Interpretation

- **Computationally.** Each result describes how far a healthy
  community, re-weighted and enriched with candidate extras, can
  reproduce the metabolic profile of one CRC patient (`predErr`), and
  through which taxa (`wHat`, `xtrs_effective`, contribution matrices).
  The optimal trajectory keeps, for each healthy individual, the patient
  it can reach best.
- **Biologically.** The optimal trajectory points to the CRC metabolic
  state each healthy community is closest to, and to the taxa whose gain
  or loss would move it there. These are reconstructions of metabolic
  potential, not observed transitions.

# Session information

``` r
sessionInfo()
```

# References

<div id="refs">

Persico, Maria, and Eva Budinská. 2026. *Full Set of Deconvolution
Results for the microbiomeDeconvolution Project, CRC Application
Section*. Zenodo. <https://doi.org/10.5281/zenodo.25721120>.

</div>
