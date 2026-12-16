# Preparation of chemical and bacterial name mappings


- [Purpose](#purpose)
- [Workflow overview](#workflow-overview)
- [Inputs](#inputs)
- [Outputs](#outputs)
- [Assumptions](#assumptions)
- [Methodological decisions](#methodological-decisions)
- [Main functions](#main-functions)
- [Analysis](#analysis)
  - [Setup](#setup)
  - [Step 1 — KEGG compound and glycan
    names](#step-1--kegg-compound-and-glycan-names)
  - [Step 2 — Name-cleaning function](#step-2--name-cleaning-function)
  - [Step 3 — Identifiers of the final
    S](#step-3--identifiers-of-the-final-s)
  - [Step 4 — NCBI taxonomy
    annotations](#step-4--ncbi-taxonomy-annotations)
  - [Step 5 — UniProt proteome
    identifiers](#step-5--uniprot-proteome-identifiers)
  - [Step 6 — Combined annotations and manual
    resolutions](#step-6--combined-annotations-and-manual-resolutions)
  - [Step 7 — Cleaned names and duplicate
    check](#step-7--cleaned-names-and-duplicate-check)
  - [Step 8 — Comparison with the previous
    version](#step-8--comparison-with-the-previous-version)
  - [Step 9 — Save the audit table and the named
    vectors](#step-9--save-the-audit-table-and-the-named-vectors)
- [Interpretation](#interpretation)
- [Session information](#session-information)
- [References](#references)

# Purpose

> **Objective.** This workflow creates the human-readable annotation
> vectors used by the **microbiomeDeconvolution** analyses. Chemical
> names are retrieved from KEGG (Kanehisa et al. 2016). Bacterial names
> are derived directly from the columns of the final matrix $S$ (`1.2`),
> so the taxonomic vector contains exactly the organisms represented in
> the model; they are resolved through NCBI Taxonomy
> (<span class="nocase">Schoch et al.</span> 2020) and, for proteome
> identifiers, UniProt (**uniprot2023?**).

# Workflow overview

``` mermaid
flowchart TD
    K["KEGG REST API<br>compounds + glycans"] --> C["CHEMnamsKEGGCMPD<br>(+ _inv)"]
    S["Final S matrix<br>Smat2026.rda (1.2)"] --> I["Column identifiers"]
    I -->|numeric| N["NCBI Taxonomy"]
    I -->|UP…| U["UniProt proteomes<br>→ NCBI taxid"] --> N
    N --> M["Manual resolution of<br>unresolved identifiers"]
    M --> T["Audit table<br>taxonomy_update_table.tsv"]
    T --> V["newNAMS<br>(+ _inv)"]
```

# Inputs

| Input | File / object | Description |
|----|----|----|
| Final $S$ | `data/Smat2026.rda` (`Smat2026`) | Columns are NCBI Taxonomy IDs or UniProt proteome IDs (`1.2`) |
| KEGG REST API | `https://rest.kegg.jp/list/compound`, `…/list/glycan` | Compound and glycan identifiers and names |
| NCBI Taxonomy | Entrez E-utilities (`rentrez`) | Current scientific names and ranks |
| UniProt Proteomes | `https://rest.uniprot.org/proteomes` | NCBI taxid of each proteome |

# Outputs

| Output | Type | Description |
|----|----|----|
| `data/CHEMnamsKEGGCMPD.rda` | named vectors | `CHEMnamsKEGGCMPD` (KEGG ID → name) and `CHEMnamsKEGGCMPD_inv` |
| `data/newNAMS.rda` | named vectors | `newNAMS` (S column ID → taxon name) and `newNAMS_inv` |
| `data/taxonomy_update_table.tsv` | table | Full audit trail of the taxonomic mappings |

# Assumptions

> [!NOTE]
>
> - Internet access to KEGG, NCBI and UniProt. Database contents change
>   over time: the audit table records the mapping obtained by this run,
>   and the date of the run is printed below.
> - Without an NCBI API key, NCBI accepts 3 requests per second; the
>   queries are spaced accordingly. Set `ENTREZ_KEY` to go faster.

# Methodological decisions

- **Taxonomic scope.** The columns of the final $S$ are the sole source
  of taxa to annotate; no taxon is imported from an older annotation
  vector.
- **Identifiers are kept.** NCBI and UniProt identifiers remain
  unchanged as the names of `newNAMS`: they are the keys linking the
  annotations to $S$. UniProt IDs are annotated through NCBI but are not
  replaced by NCBI IDs.
- **Display names.** The first KEGG synonym is kept as the compound
  name. Taxon names are cleaned by `clean_taxon_name()` (first strain
  designation, no brackets or redundant aliases, spaces → underscores).
- **Forward vectors are authoritative.** Display names need not be
  unique, so the inverse vectors (`_inv`) are kept only for
  compatibility.
- **Manual resolutions are explicit.** Identifiers NCBI no longer
  resolves are assigned by hand, with a note in the audit table.

# Main functions

| Function / source | Role |
|----|----|
| `clean_taxon_name()` | Standardises database labels for use in R objects |
| `get_ncbi_taxonomy()` | NCBI scientific name and rank of one taxid (`NA` if unresolved) |
| `get_uniprot_taxonomy()` | NCBI taxid and name of one UniProt proteome |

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
library(rentrez)
library(dplyr)
```

    Attaching package: 'dplyr'

    The following objects are masked from 'package:stats':

        filter, lag

    The following objects are masked from 'package:base':

        intersect, setdiff, setequal, union

``` r
library(purrr)
library(stringr)
library(httr2)
library(jsonlite)
```

    Attaching package: 'jsonlite'

    The following object is masked from 'package:purrr':

        flatten

``` r
# ── Matrix whose columns are annotated ──────────────────────────────────────
S_FILE  <- file.path(DATA_DIR, "Smat2026.rda")
S_OBJ   <- "Smat2026"
OUT_DIR <- DATA_DIR                       # where the .rda and .tsv are written

NCBI_PAUSE <- if (nzchar(Sys.getenv("ENTREZ_KEY"))) 0.12 else 0.35   # seconds
cat("Run date:", format(Sys.time(), "%Y-%m-%d %H:%M %Z"), "\n")
```

    Run date: 2026-12-08 13:42 CET 

## Step 1 — KEGG compound and glycan names

The KEGG REST API returns identifier–name tables. When several synonyms
are separated by semicolons, the first name is retained as the display
name. Compound and glycan mappings are then combined.

``` r
read_kegg_list <- function(url) {
  x <- read.delim(url, header = FALSE, sep = "\t", quote = "",
                  stringsAsFactors = FALSE, col.names = c("KEGG_ID", "name"))
  x$name_short <- sub(";.*$", "", x$name)          # first synonym
  x
}
kegg_cmpd   <- read_kegg_list("https://rest.kegg.jp/list/compound")
kegg_glycan <- read_kegg_list("https://rest.kegg.jp/list/glycan")

CHEMnamsKEGGCMPD <- c(setNames(kegg_cmpd$name_short,   kegg_cmpd$KEGG_ID),
                      setNames(kegg_glycan$name_short, kegg_glycan$KEGG_ID))
CHEMnamsKEGGCMPD_inv <- setNames(names(CHEMnamsKEGGCMPD), CHEMnamsKEGGCMPD)

c(compounds = nrow(kegg_cmpd), glycans = nrow(kegg_glycan))
```

    compounds   glycans 
        19710     11286 

``` r
stopifnot(!anyDuplicated(names(CHEMnamsKEGGCMPD)))
```

## Step 2 — Name-cleaning function

``` r
clean_taxon_name <- function(x) {
  if (is.na(x)) return(NA_character_)
  # 1. UniProt style "Species (strain ATCC 8482 / DSM 1447 / ...)": first strain only
  x <- sub("\\(strain[[:space:]]+([^/\\)]+)(?:[[:space:]]*/.*)?\\)", "\\1", x, perl = TRUE)
  # 2. Equivalent identifiers "DSM 16992 = JCM 1194 = ...": first only
  x <- sub("[[:space:]]+=[[:space:]]+.*$", "", x, perl = TRUE)
  # 3. Textual strain markers removed, identifiers kept
  x <- gsub("\\bstr\\.[[:space:]]*",    "", x, perl = TRUE)
  x <- gsub("\\bsubstr\\.[[:space:]]*", "", x, perl = TRUE)
  # 4. NCBI brackets for uncertain genera: [Clostridium] symbiosum -> Clostridium symbiosum
  x <- gsub("[\\[\\]]", "", x)
  # 5. Remaining parentheses removed, contents kept
  x <- gsub("[()]", "", x)
  # 6. Whitespace, 7. spaces -> underscores
  x <- gsub("[[:space:]]+", " ", trimws(x))
  gsub(" ", "_", x)
}
```

## Step 3 — Identifiers of the final S

Numeric identifiers are NCBI Taxonomy IDs; identifiers beginning with
`UP` are UniProt proteome IDs.

``` r
e <- new.env(); load(S_FILE, envir = e)
ids <- colnames(e[[S_OBJ]]); rm(e)

ncbi_ids    <- ids[grepl("^[0-9]+$",   ids)]
uniprot_ids <- ids[grepl("^UP[0-9]+$", ids)]
c(total = length(ids), ncbi = length(ncbi_ids), uniprot = length(uniprot_ids))
```

      total    ncbi uniprot 
        314     310       4 

``` r
stopifnot(length(ncbi_ids) + length(uniprot_ids) == length(ids))
```

## Step 4 — NCBI taxonomy annotations

For each numeric identifier, NCBI provides the current scientific name
and rank. Failed or obsolete queries return missing values, so they stay
visible and are resolved explicitly (Step 6) rather than silently
discarded.

``` r
get_ncbi_taxonomy <- function(taxid) {
  Sys.sleep(NCBI_PAUSE)
  x <- tryCatch(entrez_summary(db = "taxonomy", id = taxid),
                error = function(e) NULL)
  tibble(ID = taxid,
         current_taxon_name = if (is.null(x)) NA_character_ else x$scientificname,
         rank               = if (is.null(x)) NA_character_ else x$rank)
}

ncbi_taxonomy <- map_dfr(ncbi_ids, get_ncbi_taxonomy)
```

    Warning: ID 252598 produced error 'cannot get document summary'

    Warning: ID 321955 produced error 'cannot get document summary'

``` r
table(ncbi_taxonomy$rank, useNA = "ifany")
```

            species  strain    <NA> 
          3      46     259       2 

``` r
ncbi_taxonomy %>% filter(is.na(current_taxon_name))     # unresolved by NCBI
```

    # A tibble: 2 × 3
      ID     current_taxon_name rank 
      <chr>  <chr>              <chr>
    1 252598 <NA>               <NA> 
    2 321955 <NA>               <NA> 

## Step 5 — UniProt proteome identifiers

UniProt supplies the NCBI taxonomy ID of each proteome, which is then
queried through the same NCBI function. The original `UP…` identifier is
kept as `ID`; the resolved NCBI ID is stored as `taxonomy_id`.

``` r
get_uniprot_taxonomy <- function(proteome_id) {
  url <- paste0("https://rest.uniprot.org/proteomes/search?query=upid:",
                proteome_id, "&format=json")
  res <- tryCatch(httr2::req_perform(httr2::request(url)), error = function(e) NULL)
  z   <- if (is.null(res)) NULL else httr2::resp_body_json(res)$results
  if (length(z) == 0)
    return(tibble(ID = proteome_id, taxonomy_id = NA_character_))
  tibble(ID = proteome_id, taxonomy_id = as.character(z[[1]]$taxonomy$taxonId))
}

if (length(uniprot_ids) > 0) {
  uniprot_part <- map_dfr(uniprot_ids, get_uniprot_taxonomy) %>%
    mutate(ncbi = map(taxonomy_id, get_ncbi_taxonomy)) %>%
    transmute(ID, taxonomy_id,
              current_taxon_name = map_chr(ncbi, "current_taxon_name"),
              rank               = map_chr(ncbi, "rank"),
              source = "UniProt_NCBI")
} else {
  uniprot_part <- tibble(ID = character(), taxonomy_id = character(),
                         current_taxon_name = character(), rank = character(),
                         source = character())
}
uniprot_part
```

    # A tibble: 4 × 5
      ID          taxonomy_id current_taxon_name                        rank  source
      <chr>       <chr>       <chr>                                     <chr> <chr> 
    1 UP000008960 649756      Anaerostipes hadrus                       spec… UniPr…
    2 UP000037484 883119      Klebsiella oxytoca 10-5244                stra… UniPr…
    3 UP000307517 47715       Lacticaseibacillus rhamnosus              spec… UniPr…
    4 UP000500941 713059      Candidatus Saccharibacteria bacterium or… spec… UniPr…

## Step 6 — Combined annotations and manual resolutions

The direct NCBI and UniProt-mediated records share one schema; `source`
records how each identifier was resolved. NCBI no longer resolves two
historical identifiers; when they are columns of $S$, their verified
annotations are assigned explicitly and documented in `note`.

``` r
taxonomy_combined <- bind_rows(
  ncbi_taxonomy %>% transmute(ID, taxonomy_id = ID, current_taxon_name, rank,
                              source = "NCBI"),
  uniprot_part
) %>% mutate(note = NA_character_)

manual <- tribble(
  ~ID,      ~current_taxon_name,                             ~rank,    ~note,
  "321955", "Brevibacterium linens BL2",                     "strain",
            "NCBI Entrez summary unresolved; historical taxid 321955 corresponds to Brevibacterium linens BL2",
  "252598", "Saccharomyces cerevisiae strain:ATCC MYA-797",  "strain",
            "NCBI Entrez summary unresolved; historical taxid 252598 (originally Saccharomyces boulardii, nom. inval.) assigned to Saccharomyces cerevisiae ATCC MYA-797"
)
for (i in seq_len(nrow(manual))) {
  hit <- taxonomy_combined$ID == manual$ID[i]
  if (any(hit))
    taxonomy_combined[hit, c("current_taxon_name", "rank", "note")] <-
      manual[i, c("current_taxon_name", "rank", "note")]
}

# Every identifier must now have a name; anything else is a failed query
unresolved <- taxonomy_combined %>% filter(is.na(current_taxon_name))
if (nrow(unresolved) > 0) {
  print(unresolved)
  stop(nrow(unresolved), " identifier(s) without a name: a network or rate-limit ",
       "failure, or a new obsolete taxid. Re-run, or add it to `manual`.")
}
```

## Step 7 — Cleaned names and duplicate check

The cleaned name is stored in `proposed_taxon_name`. The audit then
checks whether several identifiers of $S$ resolve to the same NCBI
taxonomy ID.

``` r
taxonomy_update_table <- taxonomy_combined %>%
  mutate(proposed_taxon_name = vapply(current_taxon_name, clean_taxon_name,
                                      character(1), USE.NAMES = FALSE))

taxonomy_update_table %>%                   # expected: no rows
  group_by(taxonomy_id) %>% filter(n() > 1) %>% ungroup() %>% arrange(taxonomy_id)
```

    # A tibble: 0 × 7
    # ℹ 7 variables: ID <chr>, taxonomy_id <chr>, current_taxon_name <chr>,
    #   rank <chr>, source <chr>, note <chr>, proposed_taxon_name <chr>

## Step 8 — Comparison with the previous version

When the output files already exist (e.g. in a clone of the repository),
the new vectors are compared with them before they are overwritten, so
every change of name is visible.

``` r
newNAMS <- setNames(taxonomy_update_table$proposed_taxon_name, taxonomy_update_table$ID)

# Same identifiers as the columns of S, one name each, in the column order of S
# (the table lists NCBI identifiers first, UniProt ones after)
stopifnot(setequal(names(newNAMS), ids), !anyDuplicated(names(newNAMS)))
newNAMS <- newNAMS[ids]
stopifnot(identical(names(newNAMS), ids), !anyNA(newNAMS))

compare_vectors <- function(file, obj, new) {
  if (!file.exists(file)) return(cat(basename(file), ": no previous version\n"))
  e <- new.env(); load(file, envir = e)
  if (!exists(obj, envir = e)) return(cat(basename(file), ": no object", obj, "\n"))
  old <- get(obj, envir = e); common <- intersect(names(old), names(new))
  changed <- common[old[common] != new[common]]
  cat(sprintf("%s: %d previous, %d new, %d added, %d removed, %d renamed\n",
              basename(file), length(old), length(new),
              length(setdiff(names(new), names(old))),
              length(setdiff(names(old), names(new))), length(changed)))
  if (length(changed)) print(data.frame(ID = changed, old = old[changed],
                                        new = new[changed], row.names = NULL))
}
compare_vectors(file.path(OUT_DIR, "newNAMS.rda"),          "newNAMS",          newNAMS)
```

    newNAMS.rda : no previous version

``` r
compare_vectors(file.path(OUT_DIR, "CHEMnamsKEGGCMPD.rda"), "CHEMnamsKEGGCMPD", CHEMnamsKEGGCMPD)
```

    CHEMnamsKEGGCMPD.rda : no previous version

## Step 9 — Save the audit table and the named vectors

`newNAMS` keeps the exact column identifiers of $S$ as its names;
`newNAMS_inv` provides the reverse mapping.

``` r
write.table(taxonomy_update_table, file.path(OUT_DIR, "taxonomy_update_table.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

newNAMS_inv <- setNames(names(newNAMS), newNAMS)

save(newNAMS, newNAMS_inv,                     file = file.path(OUT_DIR, "newNAMS.rda"))
save(CHEMnamsKEGGCMPD, CHEMnamsKEGGCMPD_inv,   file = file.path(OUT_DIR, "CHEMnamsKEGGCMPD.rda"))
```

**Reading the results.** \[Filled after the run: number of compounds and
glycans, number of taxa annotated by NCBI and UniProt, manual
resolutions applied, changes with respect to the previous version.\]

# Interpretation

- **Computationally.** `newNAMS` and `CHEMnamsKEGGCMPD` translate the
  identifiers of the rows (KEGG compounds) and columns (taxa) of $S$
  into readable names for tables and figures. They change no analysis
  result.
- **Biologically.** Taxon names follow current NCBI nomenclature (e.g.
  *Blautia obeum* for the former *Ruminococcus obeum*), so names in the
  figures may differ from those in older publications on the same taxa.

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

    other attached packages:
    [1] jsonlite_2.0.0 httr2_1.3.0    stringr_1.6.0  purrr_1.2.2    dplyr_1.2.1   
    [6] rentrez_1.2.4 

    loaded via a namespace (and not attached):
     [1] vctrs_0.7.3       httr_1.4.8        cli_3.6.6         knitr_1.51       
     [5] rlang_1.3.0       xfun_0.60         stringi_1.8.7     otel_0.2.0       
     [9] generics_0.1.4    glue_1.8.1        htmltools_0.5.9   XML_3.99-0.23    
    [13] rmarkdown_2.31    evaluate_1.0.5    tibble_3.3.1      fastmap_1.2.0    
    [17] yaml_2.3.12       lifecycle_1.0.5   compiler_4.6.2    pkgconfig_2.0.3  
    [21] rstudioapi_0.19.0 digest_0.6.39     R6_2.6.1          utf8_1.2.6       
    [25] tidyselect_1.2.1  curl_7.1.0        pillar_1.11.1     magrittr_2.0.5   
    [29] tools_4.6.2      

# References

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-kanehisa2016" class="csl-entry">

Kanehisa, Minoru, Yoko Sato, Masayuki Kawashima, Miho Furumichi, and Mao
Tanabe. 2016. “KEGG as a Reference Resource for Gene and Protein
Annotation.” *Nucleic Acids Research* 44 (D1): D457–62.
<https://doi.org/10.1093/nar/gkv1070>.

</div>

<div id="ref-schoch2020" class="csl-entry">

<span class="nocase">Schoch, Conrad L., Stacy Ciufo, Mikhail Domrachev,
et al.</span> 2020. “NCBI Taxonomy: A Comprehensive Update on Curation,
Resources and Tools.” *Database* 2020: baaa062.
<https://doi.org/10.1093/database/baaa062>.

</div>

</div>
