# KEGG module definitions: frozen version and how to rebuild it


- [Purpose](#purpose)
- [Workflow overview](#workflow-overview)
- [Inputs](#inputs)
- [Outputs](#outputs)
- [Assumptions](#assumptions)
- [Methodological decisions](#methodological-decisions)
- [Main functions](#main-functions)
- [Analysis](#analysis)
  - [Setup](#setup)
  - [Step 1 — Frozen module
    definitions](#step-1--frozen-module-definitions)
  - [Step 2 — Summary table of the frozen
    version](#step-2--summary-table-of-the-frozen-version)
  - [Step 3 — Rebuild from the current KEGG release
    (optional)](#step-3--rebuild-from-the-current-kegg-release-optional)
  - [Step 4 — Comparison with the frozen version
    (optional)](#step-4--comparison-with-the-frozen-version-optional)
- [Interpretation](#interpretation)
- [Session information](#session-information)
- [References](#references)

# Purpose

> **Objective.** The module-activity chapters of the results evaluate,
> for every KEGG module (Kanehisa et al. 2016), whether it can be
> complete in a community, from the KO repertoire of its taxa (KO ×
> taxon matrix, `0.2`). They read the module definitions from one frozen
> file, `data/keggModules_detailed_flat.rda`: the full KEGG record of
> each of the 557 modules, downloaded on 6 January 2026.
>
> - **Chapter 2** evaluates module activity for one representative
>   triplet (healthy start `hea27`, reconstruction `hea27 → pat6`, CRC
>   reference `pat6`); the definitions feed `build_module_cache()`.
> - **Chapter 5** evaluates module activity along one optimal trajectory
>   per healthy individual, with the same module cache.
>
> This document (i) checks and summarises the frozen file, so the
> results can be reproduced exactly, and (ii) documents how to build an
> updated version from the current KEGG release, without overwriting the
> frozen one.

# Workflow overview

``` mermaid
flowchart TD
    F["data/keggModules_detailed_flat.rda<br>frozen, 6 Jan 2026<br>557 modules"]
    F --> C["Check structure<br>one record per module"]
    C --> T["results/kegg_module_definitions.tsv<br>ID, name, class, definition, orthologs"]
    F --> MC["build_module_cache()"]
    KO["KO × taxon matrix<br>(0.2)"] --> MC
    MC --> C2["Chapter 2<br>one triplet: hea27 → pat6"]
    MC --> C5["Chapter 5<br>one optimal trajectory<br>per healthy individual"]

    R{{"rebuild: true"}} -.-> L["keggList('module')<br>current KEGG release"]
    L -.-> G["keggGet() in batches of 10"]
    G -.-> N["data/keggModules_detailed_flat_DATE.rda<br>same structure, new file"]
    N -.-> D["Comparison with the frozen version:<br>added, removed, changed modules"]
```

Solid arrows run on every render; dashed arrows only with
`rebuild: true`.

# Inputs

| Input | File / object | Description |
|----|----|----|
| Frozen module definitions | `data/keggModules_detailed_flat.rda` (`detailed_flat`) | Full KEGG record of each module, downloaded on 6 January 2026; used by chapters 2 and 5 |
| KEGG REST API (rebuild only) | `KEGGREST::keggList()`, `keggGet()` (**tenenbaum_keggrest?**) | Current list and records of the KEGG modules |

# Outputs

| Output | Type | Description |
|----|----|----|
| `docs/1_ResultsCRC/0_Preamble/results/kegg_module_definitions.tsv` | table | One row per module of the frozen file: ID, name, class, definition, orthologs |
| `data/keggModules_detailed_flat_<YYYYMMDD>.rda` (rebuild only) | R object | `detailed_flat` from the current KEGG release, same structure as the frozen file |
| `docs/1_ResultsCRC/0_Preamble/results/kegg_module_changes_<YYYYMMDD>.tsv` (rebuild only) | table | Modules added, removed or redefined since the frozen version |

# Assumptions

> [!NOTE]
>
> - **Reproducing the results** needs only the frozen file, which is
>   part of the repository (Git LFS).
> - **Rebuilding** needs internet access to KEGG and the Bioconductor
>   package `KEGGREST` (`BiocManager::install("KEGGREST")`). KEGG
>   revises module definitions over time, so a rebuilt file can give
>   different module activities from the published ones.

# Methodological decisions

- **Every KEGG module.** The analyses use all modules listed by KEGG at
  the time of download, not a selection.
- **Frozen file, never overwritten.** The published results depend on
  the 6 January 2026 file. A rebuild writes a new, dated file; to use
  it, point the chapters to that file explicitly.
- **Structure.** `detailed_flat` is a list with one element per module;
  each element is a list of length 1 holding the KEGG record (`ENTRY`,
  `NAME`, `DEFINITION`, `CLASS`, `ORTHOLOGY`, `REACTION`, `COMPOUND`,
  …). The rebuild reproduces exactly this structure.
- **Batches of 10.** The KEGG `get` operation accepts at most 10 entries
  per request; a short pause between requests keeps the load on the
  public service low.

# Main functions

| Function / source | Role |
|----|----|
| `module_record()` | Returns the KEGG record of one element of `detailed_flat` |
| `summarise_modules()` | One-row-per-module table from `detailed_flat` |
| `fetch_modules_safe()` (rebuild) | Queries one batch of modules; `NULL` and a warning on failure |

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
FROZEN_FILE <- file.path(DATA_DIR, "keggModules_detailed_flat.rda")
RESULTS_DIR <- file.path(SCRIPT_DIR, "results")       # tables: results/ next to this document
dir.create(RESULTS_DIR, showWarnings = FALSE)

cat("Mode:", if (isTRUE(params$rebuild)) "rebuild from the current KEGG release"
             else "reproduce (frozen file only)", "\n")
```

    Mode: reproduce (frozen file only) 

## Step 1 — Frozen module definitions

``` r
e  <- new.env()
nm <- load(FROZEN_FILE, envir = e)
stopifnot("detailed_flat" %in% nm)
frozen <- e$detailed_flat; rm(e)

module_record <- function(x) if (!is.null(x$ENTRY)) x else x[[1]]   # nested or flat element

ids_frozen <- vapply(frozen, function(x) unname(module_record(x)$ENTRY[[1]]), "")

c(modules = length(frozen), one_record_each = all(lengths(frozen) == 1),
  unique_ids = !anyDuplicated(ids_frozen))
```

            modules one_record_each      unique_ids 
                557               1               1 

``` r
stopifnot(all(lengths(frozen) == 1), !anyDuplicated(ids_frozen))
```

## Step 2 — Summary table of the frozen version

``` r
summarise_modules <- function(dflat) {
  one <- function(x) {
    r <- module_record(x)
    get1 <- function(f) if (is.null(r[[f]])) NA_character_ else unname(r[[f]][[1]])
    data.frame(
      module_id   = unname(r$ENTRY[[1]]),
      name        = get1("NAME"),
      class       = get1("CLASS"),
      category    = if (is.null(r$CLASS)) NA_character_
                    else trimws(strsplit(r$CLASS[[1]], ";")[[1]][2]),
      definition  = get1("DEFINITION"),
      n_orthologs = length(r$ORTHOLOGY),
      orthology   = if (is.null(r$ORTHOLOGY)) NA_character_
                    else paste(names(r$ORTHOLOGY), collapse = "; "),
      stringsAsFactors = FALSE)
  }
  do.call(rbind, lapply(dflat, one))
}

modules_frozen <- summarise_modules(frozen)
write.table(modules_frozen, file.path(RESULTS_DIR, "kegg_module_definitions.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

sort(table(modules_frozen$category, useNA = "ifany"), decreasing = TRUE)   # modules per category
```

                              Glycan metabolism 
                                             79 
                              Energy metabolism 
                                             70 
                          Amino acid metabolism 
                                             67 
    Biosynthesis of other secondary metabolites 
                                             67 
     Biosynthesis of terpenoids and polyketides 
                                             57 
           Metabolism of cofactors and vitamins 
                                             55 
                                       Gene set 
                                             41 
                        Carbohydrate metabolism 
                                             40 
                               Lipid metabolism 
                                             38 
                     Xenobiotics biodegradation 
                                             23 
                          Nucleotide metabolism 
                                             12 
                                     Module set 
                                              8 

``` r
summary(modules_frozen$n_orthologs)
```

       Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
          1       3       5       6       7      27 

**Reading the results.** The frozen file holds **557 KEGG modules**, one
record each, with no duplicated identifier. They span the whole of KEGG
metabolism; the largest categories are glycan metabolism (79), energy
metabolism (70), amino acid metabolism (67), biosynthesis of other
secondary metabolites (67), biosynthesis of terpenoids and polyketides
(57) and metabolism of cofactors and vitamins (55), followed by
carbohydrate (40), lipid (38), xenobiotics (23) and nucleotide (12)
metabolism. The remaining 49 are *signature modules*, which KEGG
classifies as gene sets (41) or module sets (8) rather than by metabolic
pathway. Every module has at least one ortholog; a module involves 5
orthologs in median (range 1–27).

## Step 3 — Rebuild from the current KEGG release (optional)

Run only with
`quarto render 0_6_kegg_module_definitions.qmd -P rebuild:true`. Every
module currently listed by KEGG is downloaded in batches of 10, and each
record is wrapped exactly as in the frozen file. The result is saved
under a new, dated name; the frozen file is not touched.

``` r
library(KEGGREST)
cat(keggInfo("module"), sep = "\n")                          # KEGG release used
stamp <- format(Sys.Date(), "%Y%m%d")

all_ids <- sub("^md:", "", names(keggList("module")))
cat(length(all_ids), "modules listed by KEGG\n")

fetch_modules_safe <- function(ids) {
  tryCatch(keggGet(paste0("md:", ids)),
           error = function(e) { warning("KEGG request failed for: ",
                                         paste(ids, collapse = ", ")); NULL })
}

batches <- split(all_ids, ceiling(seq_along(all_ids) / 10))
records <- list()
for (i in seq_along(batches)) {
  records <- c(records, fetch_modules_safe(batches[[i]]))
  if (i < length(batches)) Sys.sleep(params$pause_sec)
}

# Same structure as the frozen file: one element per module, each a list of length 1
detailed_flat <- lapply(records, function(r) list(r))
ids_new <- vapply(detailed_flat, function(x) unname(x[[1]]$ENTRY[[1]]), "")
names(detailed_flat) <- if (is.null(names(frozen))) NULL else ids_new

missing <- setdiff(all_ids, ids_new)
if (length(missing)) stop(length(missing), " module(s) not retrieved: ",
                          paste(head(missing, 20), collapse = ", "), ". Re-run.")

NEW_FILE <- file.path(DATA_DIR, paste0("keggModules_detailed_flat_", stamp, ".rda"))
stopifnot(!identical(normalizePath(NEW_FILE, mustWork = FALSE),
                     normalizePath(FROZEN_FILE)))             # never overwrite the frozen file
save(detailed_flat, file = NEW_FILE)
cat("Saved:", NEW_FILE, "\n")
```

## Step 4 — Comparison with the frozen version (optional)

``` r
modules_new <- summarise_modules(detailed_flat)
common <- intersect(modules_frozen$module_id, modules_new$module_id)
def_old <- setNames(modules_frozen$definition, modules_frozen$module_id)[common]
def_new <- setNames(modules_new$definition,    modules_new$module_id)[common]

changes <- rbind(
  data.frame(module_id = setdiff(modules_new$module_id, modules_frozen$module_id),
             change = "added"),
  data.frame(module_id = setdiff(modules_frozen$module_id, modules_new$module_id),
             change = "removed"),
  data.frame(module_id = common[def_old != def_new], change = "definition changed")
)
table(changes$change)
write.table(changes, file.path(RESULTS_DIR, paste0("kegg_module_changes_", stamp, ".tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
```

To run chapters 2 and 5 on the rebuilt definitions, replace
`keggModules_detailed_flat.rda` by the dated file where they load it.
Differences in module activity with respect to the published results
then come from the KEGG update, listed in
`kegg_module_changes_<date>.tsv`.

# Interpretation

- **Computationally.** `detailed_flat` gives, for each module, the KO
  identifiers whose presence in a taxon (KO × taxon matrix, `0.2`)
  determines whether the module can be complete in that taxon. It is
  read by `build_module_cache()` in chapters 2 and 5, where the
  module-activity functions are documented.
- **Biologically.** Each module is a functional unit (e.g. a pathway
  segment); reading the reconstructions through modules turns changes in
  taxa into changes in metabolic functions.

# Session information

``` r
sessionInfo()
```

    R version 4.6.2 (2026-10-29)
    Platform: x86_64-pc-linux-gnu
    Running under: Ubuntu 26.04.1 LTS

    Matrix products: default
    BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
    LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0

    locale:
     [1] LC_CTYPE=en_US.UTF-8       LC_NUMERIC=C              
     [3] LC_TIME=en_US.UTF-8        LC_COLLATE=en_US.UTF-8    
     [5] LC_MONETARY=en_US.UTF-8    LC_MESSAGES=en_US.UTF-8   
     [7] LC_PAPER=en_US.UTF-8       LC_NAME=C                 
     [9] LC_ADDRESS=C               LC_TELEPHONE=C            
    [11] LC_MEASUREMENT=en_US.UTF-8 LC_IDENTIFICATION=C       

    time zone: Europe/Prague
    tzcode source: system (glibc)

    attached base packages:
    [1] stats     graphics  grDevices utils     datasets  methods   base     

    loaded via a namespace (and not attached):
     [1] compiler_4.6.2    fastmap_1.2.0     cli_3.6.6         tools_4.6.2      
     [5] htmltools_0.5.9   otel_0.2.0        rstudioapi_0.19.0 yaml_2.3.12      
     [9] rmarkdown_2.31    knitr_1.51        jsonlite_2.0.0    xfun_0.60        
    [13] digest_0.6.39     rlang_1.3.0       evaluate_1.0.5   

# References

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-kanehisa2016" class="csl-entry">

Kanehisa, Minoru, Yoko Sato, Masayuki Kawashima, Miho Furumichi, and Mao
Tanabe. 2016. “KEGG as a Reference Resource for Gene and Protein
Annotation.” *Nucleic Acids Research* 44 (D1): D457–62.
<https://doi.org/10.1093/nar/gkv1070>.

</div>

</div>
