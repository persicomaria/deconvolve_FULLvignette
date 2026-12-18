# Generation of the bacterial metabolic-potential matrix S


- [Purpose](#purpose)
- [Workflow overview](#workflow-overview)
- [Inputs](#inputs)
- [Outputs](#outputs)
- [Assumptions](#assumptions)
- [Methodological decisions](#methodological-decisions)
- [Main functions](#main-functions)
- [Analysis](#analysis)
  - [Setup](#setup)
  - [Step 0 — Taxonomic
    classification](#step-0--taxonomic-classification)
  - [Step 1 — Taxonomic mapping to NCBI
    Taxonomy](#step-1--taxonomic-mapping-to-ncbi-taxonomy)
  - [Step 2 — Proteome retrieval](#step-2--proteome-retrieval)
  - [Step 3 — Functional annotation](#step-3--functional-annotation)
  - [Step 4 — KEGG functional matrix (KO ×
    taxon)](#step-4--kegg-functional-matrix-ko--taxon)
  - [Step 5 — Environmental Metabolome Matrix (compound ×
    KO)](#step-5--environmental-metabolome-matrix-compound--ko)
  - [Step 6 — Bacterial metabolic-potential matrix S
    (PRMT)](#step-6--bacterial-metabolic-potential-matrix-s-prmt)
  - [Step 6c — The final S, `Smat2026` (September
    2026)](#step-6c--the-final-s-smat2026-september-2026)
  - [Step 6d — Columns actually used in the
    reconstructions](#step-6d--columns-actually-used-in-the-reconstructions)
  - [Step 7 — Realised set of microbial
    programs](#step-7--realised-set-of-microbial-programs)
- [Interpretation](#interpretation)
- [Session information](#session-information)
- [References](#references)

# Purpose

> **Objective.** Each strain retained in the curated species-to-strain
> mapping (`1.0`) is turned into a *microbial program*: its predicted
> ability to produce or consume each metabolite. The programs are the
> columns of the bacterial metabolic-potential matrix $S$ (compounds ×
> taxa), the dictionary used by every deconvolution of the cohort.
>
> The workflow is implemented in the [Microbial Metabolic Potential
> Pipeline](https://github.com/sumberovak/SmatGenerating/tree/main)
> (Persico, Budinska & Sumberova), where each step has its own
> documentation. This document gives an overview of the pipeline and
> records the decisions taken for the CRC cohort. The columns of $S$ are
> annotated with readable names in `1.1b`.

# Workflow overview

The pipeline has seven steps (0–6). For this cohort, step 0 is the
species-to-strain curation of `1.0`.

``` mermaid
flowchart TB
    K["Curated mapping table<br>wirbel2agora.xlsx<br>(1.0 = step 0)"]

    subgraph PIPE["Microbial Metabolic Potential Pipeline"]
        direction TB
        S1["1. Taxonomic mapping<br>NCBI Taxonomy identifiers"]
        S2["2. Proteome retrieval<br>NCBI Datasets"]
        S3["3. Functional annotation<br>MicrobeAnnotator → KOs"]
        S4["4. KEGG functional matrix<br>binary KO × taxon"]
        S5["5. Environmental Metabolome<br>Matrix EMM (compound × KO)<br>KEGG + BRENDA"]
        S6["6. S matrix (compound × taxon)<br>PRMT framework"]
        S1 --> S2 --> S3 --> S4 --> S6
        S5 --> S6

        S2 -.-> Q["Record unavailable proteomes"]
        S3 -.-> R["Record failed or<br>incomplete annotations"]
    end

    K --> S1
    S6 --> RS["Realised S<br>(strains with a program)"]
    Q --> RS
    R --> RS
    RS -.-> T["1.1b Annotation vectors"]
    RS -.-> U["1.3 Deconvolution"]
```

# Inputs

| Input | File / object | Description |
|----|----|----|
| Curated species-to-strain mapping | [`data/raw/wirbel2agora.xlsx`](https://github.com/persicomaria/deconvolve_msmp/blob/main/data/raw/wirbel2agora.xlsx) | Strains selected in `1.0` (step 0 of the pipeline) |
| NCBI Taxonomy | NCBI Taxonomy API (**schoch2020?**) | Species and strain names → taxonomy identifiers |
| Proteomes | NCBI Datasets (**oleary2024?**) | One proteome per taxonomy identifier |
| KEGG | KEGG (**kanehisa2016?**) | KO annotation; reaction networks linking KOs to compounds |
| BRENDA | BRENDA (**chang2021?**) | Enzyme data used for reactions, directionality and stoichiometry. \[TODO: release\] |

# Outputs

| Output | Type | Description |
|----|----|----|
| KO × taxon matrix | binary matrix | Presence or absence of each KEGG ortholog in each taxon. \[TODO: file name\] |
| EMM | matrix | Environmental Metabolome Matrix, compound × KO. \[TODO: file name\] |
| [`data/processed/newSmatrix18Sept2025YesFilterForLowCurrencyMetabNoDupl.rda`](https://github.com/persicomaria/deconvolve_msmp/blob/main/data/processed/newSmatrix18Sept2025YesFilterForLowCurrencyMetabNoDupl.rda) | matrix | Intermediate $S$ (compounds × taxa): low-currency metabolites and duplicated columns removed |
| `data/Smat2026.rda` | matrix `Smat2026` | **Final $S$**, 4,195 compounds × 314 taxa; phage columns also removed. The dictionary used for all final results |
| `data/all_id_usage.rdata` | table `all_id_usage` (332 × 10) | For each taxon identifier, how often it is used in the reconstructions and whether it is used at all |
| Logs of unavailable proteomes and failed annotations | tables | Taxa that could not enter $S$. \[TODO: file names\] |

# Assumptions

> [!NOTE]
>
> - Every selected strain can be resolved to an NCBI Taxonomy identifier
>   with a proteome in NCBI Datasets; those that cannot are recorded.
> - The KO repertoire of a proteome, as assigned by MicrobeAnnotator, is
>   a sufficient proxy of the metabolic capabilities of the taxon.
> - The EMM is organism-independent: one compound × KO matrix serves all
>   taxa.
> - $S$ describes metabolic **potential** inferred from genomes, not
>   measured activity.

# Methodological decisions

- **Identifier space.** Species and strain names are mapped to NCBI
  Taxonomy identifiers, resolved locally and validated remotely through
  the NCBI Taxonomy API.
- **Failure-tolerant proteome retrieval.** Proteomes are downloaded from
  NCBI Datasets iteratively; failed downloads are retried and, if still
  failing, recorded rather than stopping the run.
- **Functional annotation.** MicrobeAnnotator (**ruizperez2021?**)
  assigns KEGG Orthology identifiers to the protein sequences.
- **Binary KO profiles.** A taxon is described by the presence or
  absence of each KO, not by gene copy numbers.
- **Biochemical knowledge.** The EMM combines KEGG reaction networks
  (**kanehisa2016?**) and BRENDA enzyme data (**chang2021?**) to link
  enzymes (EC numbers / KOs), reactions and metabolites, including
  reaction directionality and stoichiometry.
- **PRMT framework.** $S$ is the matrix product of the EMM and the KO ×
  taxon matrix, $S = \mathrm{EMM}\,K$, consistent with the Predicted
  Relative Metabolic Turnover framework (**larsen2011?**). Each entry is
  a quantitative estimate of a taxon’s potential to transform a
  compound.
- **Low-currency metabolites removed.** 27 ubiquitous cofactors, energy
  carriers, inorganic species and generic protein/acceptor compounds
  (e.g. H₂O, ATP/ADP/AMP, NAD(P)⁺/NAD(P)H, CoA, CO₂, H⁺, phosphate) are
  removed from the rows of $S$. They take part in a very large number of
  reactions, so they would dominate the profiles without telling taxa
  apart. **All results of this work are derived from the depleted $S$.**
- **Duplicated columns removed.** \[TODO: confirm criterion (identical
  columns?).\]
- **Final $S$ (September 2026).** One taxon (888828) is added, only the
  taxa used in the reconstructions are kept, and three bacteriophages
  are excluded, so that every microbial program is bacterial. The
  resulting matrix, `Smat2026.rda` (4,195 × 314), is the **final $S$:
  all final results are generated with it**.

# Main functions

| Function / source | Role |
|----|----|
| [TODO: `01_…` folder](https://github.com/sumberovak/SmatGenerating/tree/main) | Step 1: taxonomic mapping to NCBI Taxonomy |
| [`02_ProteomesDownload`](https://github.com/sumberovak/SmatGenerating/tree/main/02_ProteomesDownload) | Step 2: proteome retrieval |
| [`03_ProteomesAnnotation`](https://github.com/sumberovak/SmatGenerating/tree/main/03_ProteomesAnnotation) | Step 3: functional annotation |
| [`04_KEGGmatrix`](https://github.com/sumberovak/SmatGenerating/tree/main/04_KEGGmatrix) | Step 4: KO × taxon matrix |
| [`05_EMMmatrix`](https://github.com/sumberovak/SmatGenerating/tree/main/05_EMMmatrix) | Step 5: EMM |
| [`06_DeriveSmatrix`](https://github.com/sumberovak/SmatGenerating/tree/main/06_DeriveSmatrix) | Step 6: S matrix |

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
MAPPING_FILE <- file.path(DATA_DIR, "raw", "wirbel2agora.xlsx")
S_FILE       <- file.path(DATA_DIR, "processed",
                          "newSmatrix18Sept2025YesFilterForLowCurrencyMetabNoDupl.rda")
```

## Step 0 — Taxonomic classification

In general, taxa are classified at a suitable resolution with tools and
reference databases such as MetaPhlAn, StrainPhlAn or AGORA. For the CRC
cohort, this step is the AGORA-based species-to-strain curation of
`1.0`; its output, `wirbel2agora.xlsx`, is the input of the pipeline.

## Step 1 — Taxonomic mapping to NCBI Taxonomy

Each strain name is mapped to an NCBI Taxonomy identifier
(**schoch2020?**), first with a local resolution and then validated
through the NCBI Taxonomy API. \[TODO: number of strains resolved;
unresolved names and how they were handled.\]

## Step 2 — Proteome retrieval

Proteomes are retrieved from NCBI Datasets (**oleary2024?**) with an
iterative, failure-tolerant strategy. \[TODO: assembly selection rule
(reference / representative), number of proteomes obtained and
unavailable.\] See
[`02_ProteomesDownload`](https://github.com/sumberovak/SmatGenerating/tree/main/02_ProteomesDownload).

## Step 3 — Functional annotation

MicrobeAnnotator (**ruizperez2021?**) assigns KO identifiers to the
protein sequences of each proteome. \[TODO: MicrobeAnnotator version,
mode (light / full), databases used.\] See
[`03_ProteomesAnnotation`](https://github.com/sumberovak/SmatGenerating/tree/main/03_ProteomesAnnotation).

## Step 4 — KEGG functional matrix (KO × taxon)

The annotations are assembled into a binary matrix: entry 1 when the KO
is present in the taxon, 0 otherwise. This matrix is the basis for the
estimation of metabolic potential. See
[`04_KEGGmatrix`](https://github.com/sumberovak/SmatGenerating/tree/main/04_KEGGmatrix).

## Step 5 — Environmental Metabolome Matrix (compound × KO)

The EMM links each KO to the compounds of the reactions it catalyses,
combining KEGG reaction networks (**kanehisa2016?**) and BRENDA enzyme
data (**chang2021?**): enzymes (EC numbers / KOs), reactions,
metabolites, and reaction directionality and stoichiometry. \[TODO: sign
convention for substrates and products, handling of reversible
reactions.\] See
[`05_EMMmatrix`](https://github.com/sumberovak/SmatGenerating/tree/main/05_EMMmatrix).

## Step 6 — Bacterial metabolic-potential matrix S (PRMT)

$S$ is computed as the matrix product of the EMM and the binary KEGG
functional matrix $K$:

$$
\underbrace{S}_{\text{compound} \times \text{taxon}}
= \underbrace{\mathrm{EMM}}_{\text{compound} \times \text{KO}}
\;\underbrace{K}_{\text{KO} \times \text{taxon}},
\qquad
S_{ct} = \sum_{k} \mathrm{EMM}_{ck}\,K_{kt}.
$$

Each entry $S_{ct}$ sums, over the KOs present in taxon $t$, their
contributions to the turnover of compound $c$: a quantitative estimate
of the taxon’s potential to transform that compound, consistent with the
PRMT framework (**larsen2011?**). \## Step 6b — Removal of low-currency
metabolites

The following 27 KEGG compounds are removed from the rows of $S$.
Currency metabolites (water, protons, energy carriers, redox cofactors,
inorganic ions and gases, generic protein and acceptor compounds) take
part in a very large number of reactions: kept in $S$, they would
dominate every metabolic profile while carrying almost no information
specific to a taxon. Every result downstream of this document uses the
depleted $S$.

``` r
low_currency_metabolites <- c(
  "C00001", "C00002", "C00008", "C00080", "C00009", "C00007", "C00013",
  "C00003", "C00004", "C00005", "C00006", "C00011", "C00010", "C00017",
  "C00562", "C00020", "C03024", "C03161", "C00585", "C01167", "C00615",
  "C00028", "C00030", "C00015", "C00044", "C00282", "C00035")
length(low_currency_metabolites)    # 27

# Readable names, from the KEGG name vector of 1.1b
load(file.path(DATA_DIR, "CHEMnamsKEGGCMPD.rda"))   # TODO: confirm location
data.frame(KEGG_ID = low_currency_metabolites,
           name    = CHEMnamsKEGGCMPD[low_currency_metabolites])

S <- S[!rownames(S) %in% low_currency_metabolites, , drop = FALSE]
```

\[TODO: script that applied the filter; duplicated-column removal.\]

## Step 6c — The final S, `Smat2026` (September 2026)

The final $S$ is derived from the 2025 matrix
(`SMAT2025lowCurrencyMetabFilteredOut.nodupl`) in three operations,
reconstructed from the R history of the session in which `Smat2026` was
saved:

1.  **One taxon added: *Haemophilus parainfluenzae* ATCC 33392 (taxid
    888828).** It is present in one CRC patient (`n_reference = 1`) and
    had no column in the 2025 $S$. \[TODO: reason for adding it; the
    cohort species is recorded as *Haemophilus influenzae*
    (`original_name`): confirm the mapping to *H. parainfluenzae*.\] Its
    MicrobeAnnotator binary KO profile is multiplied by the same
    KO–compound matrix as all other taxa (Step 6), then aligned to the
    compounds of the 2025 $S$, so the low-currency filter applies to it
    too. The new column is appended to the 2025 $S$.
2.  **Only taxa used in the reconstructions kept.** Columns are
    restricted to the identifiers flagged `used` in `all_id_usage` (Step
    6d). The seven columns of the 2025 $S$ never used (`n_total = 0`)
    are dropped.
3.  **Phages excluded.** Three bacteriophages (Lactococcus phage P680,
    Lactobacillus phages PL-1 and Lc-Nu) are flagged `used` in
    `all_id_usage` but have no column in $S$; they are removed from the
    list of identifiers, so every microbial program of the final $S$ is
    bacterial.

The result, `Smat2026` (4,195 compounds × 314 taxa), is the **final $S$:
all final results are generated with it**.

``` r
# ── Inputs (TODO: locations in the repository) ───────────────────────────────
load(file.path(DATA_DIR, "ko_cmpd_matrix_with_pathways-18-9-2025.rdata"))  # ko_cmpd_matrix (KO × compound)
load(file.path(DATA_DIR, "newSmatrix18Sept2025YesFilterForLowCurrencyMetabNoDupl.rda"))
S_2025 <- SMAT2025lowCurrencyMetabFilteredOut.nodupl
load(file.path(DATA_DIR, "all_id_usage.rdata"))                            # all_id_usage

# ── 1. Program of taxon 888828 from its binary KO profile ───────────────────
annot      <- read.table(file.path(DATA_DIR, "888828.binary.csv"),         # TODO: path
                         header = TRUE, row.names = 1)
common_kos <- intersect(rownames(ko_cmpd_matrix), rownames(annot))
s_888828   <- t(ko_cmpd_matrix[common_kos, ]) %*%
              as.matrix(annot[common_kos, 1, drop = FALSE])                # compound × 1
colnames(s_888828) <- "888828"

common_cmps <- intersect(rownames(S_2025), rownames(s_888828))            # low-currency filter inherited
S_updated   <- cbind(S_2025[common_cmps, , drop = FALSE],
                     s_888828[common_cmps, , drop = FALSE])

# ── 2. Taxa used in the reconstructions, 3. without phages ──────────────────
phages   <- c("1262537", "39103", "146269")
used_IDs <- all_id_usage$ID[all_id_usage$used]
length(used_IDs)                                  # 317
used_IDs <- used_IDs[!used_IDs %in% phages]
length(used_IDs)                                  # 314

Smat2026 <- S_updated[, used_IDs]
dim(Smat2026)                                     # 4195 × 314

# Check against the saved object
S_saved <- local({ load(file.path(DATA_DIR, "Smat2026.rda")); Smat2026 })
stopifnot(identical(dim(Smat2026), dim(S_saved)),
          identical(colnames(Smat2026), colnames(S_saved)))

setdiff(colnames(S_2025), colnames(Smat2026))     # 7 unused columns dropped
```

## Step 6d — Columns actually used in the reconstructions

`all_id_usage` records, for every taxon identifier, how often it is used
across the reconstructions of the cohort:

| Column | Content |
|----|----|
| `ID` | Identifier as in the columns of $S$ (NCBI taxid or UniProt proteome ID) |
| `n_healthy` | Number of healthy individuals (*start* states) containing the taxon \[TODO: confirm\] |
| `n_reference` | Number of CRC patients (*reference* states) containing the taxon \[TODO: confirm\] |
| `n_extras` | Number of reconstructions in which the taxon is proposed as an extra \[TODO: confirm\] |
| `n_total` | `n_healthy + n_reference + n_extras` |
| `used` | `TRUE` if the taxon is used in at least one reconstruction |
| `taxonomy_id` | NCBI taxonomy identifier (for UniProt proteomes, the resolved taxid) |
| `original_name` | Species name before curation |
| `proposed_taxon_name` | Curated name (as in `newNAMS`, `1.1b`) |
| `source` | How the identifier was resolved: `NCBI` or `UniProt_NCBI` |

``` r
load(file.path(DATA_DIR, "all_id_usage.rdata"))   # object: all_id_usage
dim(all_id_usage)                                 # 332 × 10

# all_id_usage has 18 more rows than S_final has columns: which, and why?
table(used = all_id_usage$used,
      in_S = all_id_usage$ID %in% colnames(S_final))
all_id_usage[!all_id_usage$ID %in% colnames(S_final),
             c("ID", "proposed_taxon_name", "source", "n_total", "used")]
stopifnot(all(colnames(S_final) %in% all_id_usage$ID))

# Taxa present under two identifiers (NCBI and UniProt_NCBI)
dup <- all_id_usage$proposed_taxon_name[duplicated(all_id_usage$proposed_taxon_name)]
all_id_usage[all_id_usage$proposed_taxon_name %in% dup,
             c("ID", "taxonomy_id", "proposed_taxon_name", "source", "used")]
```

**Reading the results.**

| Group | IDs | In 2025 $S$ | In `Smat2026` | `used` |
|----|---:|:--:|:--:|:--:|
| Taxa of the final $S$ | 314 | 313 + 888828 added | ✓ | TRUE |
| Phages | 3 | ✗ | ✗ | TRUE |
| Never used, dropped from the 2025 $S$ | 7 | ✓ | ✗ | FALSE |
| Never used, in neither $S$ | 8 | ✗ | ✗ | FALSE |

Four taxa appear under both an NCBI and a UniProt identifier
(*Phocaeicola vulgatus* ATCC 8482, *Phascolarctobacterium succinatutens*
YIT 12067, *Fusobacterium ulcerans* ATCC 49185, *Caproicibacterium
lactatifermentans*); at most one identifier of each pair is used, so no
taxon is counted twice. \[TODO: what `used` and the `n_*` counts are
computed on.\] See
[`06_DeriveSmatrix`](https://github.com/sumberovak/SmatGenerating/tree/main/06_DeriveSmatrix).

``` r
e <- new.env()
load(S_FILE, envir = e)
ls(e)            # name of the S object
S <- e[[ls(e)[1]]]
dim(S)           # compounds × taxa
S[1:5, 1:5]
```

## Step 7 — Realised set of microbial programs

The taxa present as columns of the final $S$ are compared with the
curated mapping: the difference is the strains lost at taxonomic
mapping, proteome retrieval or annotation. Each sample is later
associated with $S$ only through the taxa it shares with the columns of
$S$ (`COMMON`).

``` r
mapping <- readxl::read_excel(MAPPING_FILE)
# TODO: name of the strain-identifier column of the mapping table
# setdiff(mapping$<strain_id>, colnames(S_final))
```

**Reading the results.** \[TODO: numbers of strains in the mapping table
and columns of $S$; strains lost at each step.\]

# Interpretation

- **Computationally.** $S$ is the dictionary of the deconvolution: each
  sample’s metabolic profile is a combination of its columns, so only
  taxa present in $S$ can be used in the reconstruction.
- **Biologically.** Each column describes the metabolic potential of one
  taxon (which compounds it is predicted to produce or consume),
  inferred from its genome. Taxa lost during the pipeline are missing
  from every later analysis.

# Session information

``` r
sessionInfo()
```

# References

<div id="refs">

</div>
