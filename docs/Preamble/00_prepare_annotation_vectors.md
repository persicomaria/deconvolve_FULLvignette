# Preparation of chemical and bacterial name mappings


- [Purpose](#purpose)
- [Inputs and outputs](#inputs-and-outputs)
- [KEGG compound and glycan names](#kegg-compound-and-glycan-names)
- [Taxonomic names for `S.mat.final`](#taxonomic-names-for-smatfinal)
  - [Packages and name-cleaning
    function](#packages-and-name-cleaning-function)
  - [Load the final S matrix](#load-the-final-s-matrix)
  - [Retrieve NCBI taxonomy
    annotations](#retrieve-ncbi-taxonomy-annotations)
  - [Resolve UniProt proteome
    identifiers](#resolve-uniprot-proteome-identifiers)
  - [Combine annotations](#combine-annotations)
  - [Resolve two historical
    identifiers](#resolve-two-historical-identifiers)
  - [Prepare names and inspect duplicate
    mappings](#prepare-names-and-inspect-duplicate-mappings)
  - [Save the audit table and named
    vectors](#save-the-audit-table-and-named-vectors)
- [Reproducibility notes](#reproducibility-notes)
- [Session information](#session-information)

# Purpose

This workflow creates the human-readable annotation vectors used by the
**microbiomeDeconvolution** analyses. Chemical names are retrieved from
KEGG. Bacterial names are derived directly from the columns of the final
sensing matrix, `S.mat.final`, so the taxonomic vector contains exactly
the organisms represented in the model.

# Inputs and outputs

| Type | File or source | Contents |
|----|----|----|
| Input | `DataRR/S.mat.final.rdata` | `S.mat.final`; columns are NCBI Taxonomy IDs or UniProt proteome IDs |
| Input | KEGG REST API | Compound and glycan identifiers and names |
| Input | NCBI Taxonomy and UniProt Proteomes | Current taxonomic annotations |
| Output | `DataRR/CHEMnamsKEGGCMPD.rda` | `CHEMnamsKEGGCMPD` and `CHEMnamsKEGGCMPDinv` |
| Output | `taxonomy_update_table.tsv` | Full audit trail for taxonomic mappings |
| Output | `DataRR/newNAMS.rda` | `newNAMS` and `newNAMSinv` |

# KEGG compound and glycan names

The KEGG REST API returns identifier–name tables. When several synonyms
are separated by semicolons, the first name is retained as the display
name. Compound and glycan mappings are then combined. The inverse vector
is retained for compatibility, although chemical names are not
guaranteed to be unique; the forward ID-to-name vector is therefore the
authoritative mapping.

``` r
url <- "https://rest.kegg.jp/list/compound"
url2 <- "https://rest.kegg.jp/list/glycan"

kegg_cmpd <- read.delim(
  url,
  header = FALSE,
  sep = "\t",
  quote = "",
  stringsAsFactors = FALSE
)

kegg_glycan <- read.delim(
  url2,
  header = FALSE,
  sep = "\t",
  quote = "",
  stringsAsFactors = FALSE
)

colnames(kegg_cmpd) <- colnames(kegg_glycan) <- c("KEGG_ID", "name")

# takes first name before ;
kegg_cmpd$name_short <- sub(";.*$", "", kegg_cmpd$name)
kegg_glycan$name_short <- sub(";.*$", "", kegg_glycan$name)

CHEMnamsKEGGCMPD <- c(
  setNames(
    kegg_cmpd$name_short,
    kegg_cmpd$KEGG_ID),
  setNames(
    kegg_glycan$name_short,
    kegg_glycan$KEGG_ID)
)

CHEMnamsKEGGCMPDinv<-setNames(names(CHEMnamsKEGGCMPD),CHEMnamsKEGGCMPD)

save(CHEMnamsKEGGCMPD, CHEMnamsKEGGCMPDinv, file="DataRR/CHEMnamsKEGGCMPD.rda")
```

# Taxonomic names for `S.mat.final`

The column identifiers of `S.mat.final` are the sole source of taxa to
be annotated. Numeric identifiers are queried directly in NCBI Taxonomy.
UniProt proteome IDs are first mapped to an NCBI taxonomy ID through
UniProt and are then queried in NCBI. The original identifiers remain
unchanged because they are the keys linking the annotations to the S
matrix.

## Packages and name-cleaning function

`clean_taxon_name()` standardises database labels for use in R objects.
It retains the first strain designation, removes redundant strain
aliases and punctuation, normalises whitespace, and replaces spaces with
underscores.

``` r
############################################################
## Grab taxonomic names from NCBI / UniProt
##
## Input:
##   S.mat = S matrix with colnames of NCBI taxid or UniProt proteome ID
##
## Output:
##   newNAMS.rda
############################################################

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
clean_taxon_name <- function(x) {
  
  if (is.na(x)) return(NA_character_)
  
  # ----------------------------------------------------------
  # 1. UniProt-style:
  #    Species (strain ATCC 8482 / DSM 1447 / ...)
  #
  #    Keep only the first strain designation
  # ----------------------------------------------------------
  
  x <- sub(
    "\\(strain[[:space:]]+([^/\\)]+)(?:[[:space:]]*/.*)?\\)",
    "\\1",
    x,
    perl = TRUE
  )
  
  
  # ----------------------------------------------------------
  # 2. Multiple equivalent strain identifiers:
  #    DSM 16992 = JCM 1194 = LMG 11043
  #
  #    Keep only the first identifier
  # ----------------------------------------------------------
  
  x <- sub(
    "[[:space:]]+=[[:space:]]+.*$",
    "",
    x,
    perl = TRUE
  )
  
  
  # ----------------------------------------------------------
  # 3. Remove textual strain markers but retain identifiers
  # ----------------------------------------------------------
  
  x <- gsub(
    "\\bstr\\.[[:space:]]*",
    "",
    x,
    perl = TRUE
  )
  
  x <- gsub(
    "\\bsubstr\\.[[:space:]]*",
    "",
    x,
    perl = TRUE
  )
  
  
  # ----------------------------------------------------------
  # 4. Remove square brackets used by NCBI for uncertain genera
  #
  #    [Clostridium] symbiosum -> Clostridium symbiosum
  # ----------------------------------------------------------
  
  x <- gsub("[\\[\\]]", "", x)
  
  
  # ----------------------------------------------------------
  # 5. Remove remaining parentheses but retain their contents
  # ----------------------------------------------------------
  
  x <- gsub("[()]", "", x)
  
  
  # ----------------------------------------------------------
  # 6. Clean whitespace
  # ----------------------------------------------------------
  
  x <- trimws(x)
  x <- gsub("[[:space:]]+", " ", x)
  
  
  # ----------------------------------------------------------
  # 7. Convert spaces to underscores
  # ----------------------------------------------------------
  
  x <- gsub(" ", "_", x)
  
  x
}
```

## Load the final S matrix

Only the microbial IDs present in `colnames(S.mat.final)` are processed.
Numeric strings are classified as NCBI Taxonomy IDs and identifiers
beginning with `UP` as UniProt proteome IDs.

``` r
## ---------------------------------------------------------
## 1. Load S matrix
## ---------------------------------------------------------
getwd()
```

    [1] "/run/user/1000/gvfs/smb-share:server=ces-hsm.cerit-sc.cz,share=export/home/40822/000020-Shares/999990-rcxag/Projects/1_Internal/1_MethodDevelopment/deconvolve_FULLvignette-main"

``` r
file.exists("DataRR/S.mat.final.rdata")
```

    [1] TRUE

``` r
load(file="DataRR/S.mat.final.rdata")

ids <- colnames(S.mat.final)

ncbi_ids    <- ids[grepl("^[0-9]+$", ids)]
uniprot_ids <- ids[grepl("^UP[0-9]+$", ids)]
```

## Retrieve NCBI taxonomy annotations

For each numeric identifier, NCBI provides the current scientific name
and rank. Failed or obsolete queries return missing values so they
remain visible and can be resolved explicitly rather than silently
discarded.

``` r
## ---------------------------------------------------------
## 2. NCBI TAXONOMY
## ---------------------------------------------------------

get_ncbi_taxonomy <- function(taxid) {
  
  Sys.sleep(0.1)
  
  x <- tryCatch(
    entrez_summary(
      db = "taxonomy",
      id = taxid
    ),
    error = function(e) NULL
  )
  
  if (is.null(x)) {
    return(
      tibble(
        ID = taxid,
        current_taxon_name = NA_character_,
        rank = NA_character_
      )
    )
  }
  
  tibble(
    ID = taxid,
    current_taxon_name = x$scientificname,
    rank = x$rank
  )
}

ncbi_taxonomy <- map_dfr(
  ncbi_ids,
  get_ncbi_taxonomy
)
```

    Warning: ID 252598 produced error 'cannot get document summary'

    Warning: ID 321955 produced error 'cannot get document summary'

``` r
dim(ncbi_taxonomy)
```

    [1] 309   3

``` r
head(ncbi_taxonomy, 20)
```

    # A tibble: 20 × 3
       ID      current_taxon_name                                              rank 
       <chr>   <chr>                                                           <chr>
     1 1002367 Leyella stercorea DSM 18206                                     stra…
     2 1006003 Citrobacter freundii ATCC 8090 = MTCC 1658 = NBRC 12681         stra…
     3 1032069 Campylobacter ureolyticus RIGS 9880                             stra…
     4 1033732 Alistipes senegalensis JC50                                     stra…
     5 1034346 Dielma fastidiosa                                               spec…
     6 1035184 Streptococcus constellatus subsp. pharyngis SK1060 = CCUG 46377 stra…
     7 1035188 Haemophilus pittmaniae HK 85                                    stra…
     8 1035196 Peptostreptococcus anaerobius VPI 4330 = DSM 2949               stra…
     9 1035839 Haemophilus sputorum CCUG 13788                                 stra…
    10 1042402 Lactococcus lactis subsp. lactis CNCM I-1631                    stra…
    11 1077285 Bacteroides faecis MAJ27                                        stra…
    12 1089456 Pseudomonas aeruginosa NCGM2.S1                                 stra…
    13 1110505 Corynebacterium casei UCMA 3821                                 stra…
    14 1118056 Anaerococcus obesiensis ph10                                    stra…
    15 1118060 Enorma massiliensis phI                                         stra…
    16 1120979 Alloscardovia omnicolens DSM 21503                              stra…
    17 1121094 Phocaeicola barnesiae DSM 18169 = JCM 13652                     stra…
    18 1121101 Bacteroides salyersiae WAL 10018 = DSM 18765 = JCM 12988        stra…
    19 1121114 Blautia producta ATCC 27340 = DSM 2950                          stra…
    20 1121445 Desulfovibrio desulfuricans DSM 642                             stra…

``` r
table(ncbi_taxonomy$rank, useNA = "ifany")
```


            species  strain    <NA> 
          3      46     258       2 

``` r
ncbi_taxonomy %>%
  filter(is.na(current_taxon_name))
```

    # A tibble: 2 × 3
      ID     current_taxon_name rank 
      <chr>  <chr>              <chr>
    1 252598 <NA>               <NA> 
    2 321955 <NA>               <NA> 

``` r
# A tibble: 2 × 3
#   ID     current_taxon_name rank 
#  <chr>  <chr>              <chr>
#1 252598 NA                 NA   
#2 321955 NA                 NA 
```

## Resolve UniProt proteome identifiers

UniProt supplies the NCBI taxonomy ID associated with each proteome.
That ID is then queried through the same NCBI function. The original
`UP...` identifier is retained as `ID`, while the resolved NCBI ID is
stored as `taxonomy_id`.

``` r
## ---------------------------------------------------------
## 3. UNIPROT PROTEOME IDs
##
## Query UniProt proteomes REST API and recover taxonomy ID.
## ---------------------------------------------------------

get_uniprot_taxonomy <- function(proteome_id) {
  
  url <- paste0(
    "https://rest.uniprot.org/proteomes/search?query=upid:",
    proteome_id,
    "&format=json"
  )
  
  res <- tryCatch(
    httr2::request(url) |>
      httr2::req_perform(),
    error = function(e) NULL
  )
  
  if (is.null(res)) {
    return(
      tibble(
        ID = proteome_id,
        current_taxon_name = NA_character_,
        taxonomy_id = NA_character_
      )
    )
  }
  
  x <- httr2::resp_body_json(res)
  
  if (length(x$results) == 0) {
    return(
      tibble(
        ID = proteome_id,
        current_taxon_name = NA_character_,
        taxonomy_id = NA_character_
      )
    )
  }
  
  z <- x$results[[1]]
  
  tibble(
    ID = proteome_id,
    current_taxon_name = z$taxonomy$scientificName,
    taxonomy_id = as.character(z$taxonomy$taxonId)
  )
}

uniprot_taxonomy <- purrr::map_dfr(
  uniprot_ids,
  get_uniprot_taxonomy
)

uniprot_taxonomy
```

    # A tibble: 4 × 3
      ID          current_taxon_name                                   taxonomy_id
      <chr>       <chr>                                                <chr>      
    1 UP000008960 Anaerostipes hadrus                                  649756     
    2 UP000037484 Klebsiella oxytoca 10-5244                           883119     
    3 UP000307517 Lacticaseibacillus rhamnosus                         47715      
    4 UP000500941 Candidatus Saccharibacteria bacterium oral taxon 488 713059     

``` r
ncbi_taxonomy_from_uniprot <- purrr::map2_dfr(
  uniprot_taxonomy$ID,
  uniprot_taxonomy$taxonomy_id,
  function(proteome_id, taxid) {
    
    x <- get_ncbi_taxonomy(taxid)
    
    x %>%
      mutate(
        proteome_id = proteome_id,
        taxonomy_id = taxid
      )
  }
)
```

## Combine annotations

The direct NCBI and UniProt-mediated records are converted to a common
schema. The `source` field records how each S-matrix identifier was
resolved.

``` r
## ---------------------------------------------------------
## 4. Combine taxonomies
## ---------------------------------------------------------
ncbi_part <- ncbi_taxonomy %>%
  transmute(
    ID = ID,
    taxonomy_id = ID,
    current_taxon_name,
    rank,
    source = "NCBI"
  )

uniprot_part <- ncbi_taxonomy_from_uniprot %>%
  transmute(
    ID = proteome_id,
    taxonomy_id = taxonomy_id,
    current_taxon_name,
    rank,
    source = "UniProt_NCBI"
  )

taxonomy_combined <- bind_rows(
  ncbi_part,
  uniprot_part
)
```

## Resolve two historical identifiers

NCBI no longer resolves two identifiers present in the final S matrix.
Their historically verified annotations are assigned explicitly and
therefore remain visible in the audit trail.

``` r
## ---------------------------------------------------------
## 5. Adjust names
## ---------------------------------------------------------

## adding the two NAs
taxonomy_combined$note <- NA_character_

taxonomy_combined[taxonomy_combined$ID == "321955",
                  c("current_taxon_name", "rank","note")] <-
  list(
    "Brevibacterium linens BL2",
    "strain",
    "NCBI Entrez summary unresolved; historical taxid 321955 corresponds to Brevibacterium linens BL2"
  )


# the original ID of 252598 is deprecated it seems
# (very originaly it was Saccharomyces_boulardii_(nom._Inval.))
taxonomy_combined[taxonomy_combined$ID == "252598",
                  c("current_taxon_name", "rank")] <-
  list(
    "Saccharomyces cerevisiae strain:ATCC MYA-797",
    "strain"
  )
```

## Prepare names and inspect duplicate mappings

The cleaned name is stored in `proposed_taxon_name`. The following audit
checks whether several original S-matrix identifiers resolve to the same
NCBI taxonomy ID. No duplicated taxonomy IDs are present in the current
final matrix.

``` r
## ---------------------------------------------------------
## 6. Prepare publication-style species names
##
## Convert spaces to underscores to remain compatible
## with existing code.
## ---------------------------------------------------------

taxonomy_update_table <- taxonomy_combined %>%
  mutate(
    proposed_taxon_name = vapply(
      current_taxon_name,
      clean_taxon_name,
      character(1)
    )
  )

# any duplicates?
taxonomy_update_table %>%
  group_by(taxonomy_id) %>%
  filter(n() > 1) %>%
  ungroup() %>%
  arrange(taxonomy_id)
```

    # A tibble: 0 × 7
    # ℹ 7 variables: ID <chr>, taxonomy_id <chr>, current_taxon_name <chr>,
    #   rank <chr>, source <chr>, note <chr>, proposed_taxon_name <chr>

``` r
# A tibble: 0 × 7
# ℹ 7 variables: ID <chr>, taxonomy_id <chr>, current_taxon_name <chr>, rank <chr>, source <chr>, note <chr>, proposed_taxon_name <chr>
```

## Save the audit table and named vectors

`newNAMS` preserves the exact column identifiers from `S.mat.final` as
its names. `newNAMSinv` provides the reverse mapping required by
existing code.

``` r
## ---------------------------------------------------------
## 7. Save full audit table
## ---------------------------------------------------------

write.table(
  taxonomy_update_table,
  file = "taxonomy_update_table.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

## ---------------------------------------------------------
## 8. Create updated newNAMS vector
##
## IDs remain completely unchanged.
## ---------------------------------------------------------

newNAMS <- taxonomy_update_table$proposed_taxon_name
names(newNAMS) <- taxonomy_update_table$ID
newNAMSinv <-  setNames(object = names(newNAMS), nm = newNAMS)

save(
  newNAMS, newNAMSinv,
  file = "DataRR/newNAMS.rda"
)
```

# Reproducibility notes

- `S.mat.final` defines the taxonomic scope; the workflow does not
  import taxa from an older annotation vector.
- NCBI and UniProt identifiers remain unchanged as the keys of
  `newNAMS`.
- UniProt IDs are annotated through NCBI but are not replaced by NCBI
  IDs.
- Manual resolutions are explicit in `taxonomy_update_table.tsv`.
- Database names may change over time; the audit table records the
  mapping obtained by a particular run.
- Forward ID-to-name mappings are authoritative because display names
  need not be globally unique.

# Session information

``` r
sessionInfo()
```

    R version 4.5.2 (2025-10-31)
    Platform: x86_64-pc-linux-gnu
    Running under: Manjaro Linux

    Matrix products: default
    BLAS/LAPACK: /usr/lib/libopenblas.so.0.3;  LAPACK version 3.12.0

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
    [1] jsonlite_2.0.0 httr2_1.2.2    stringr_1.6.0  purrr_1.2.1    dplyr_1.2.1   
    [6] rentrez_1.2.4 

    loaded via a namespace (and not attached):
     [1] vctrs_0.7.1       httr_1.4.8        cli_3.6.6         knitr_1.51       
     [5] rlang_1.2.0       xfun_0.56         stringi_1.8.7     otel_0.2.0       
     [9] generics_0.1.4    glue_1.8.0        htmltools_0.5.9   XML_3.99-0.23    
    [13] rappdirs_0.3.4    rmarkdown_2.30    evaluate_1.0.5    tibble_3.3.1     
    [17] fastmap_1.2.0     yaml_2.3.12       lifecycle_1.0.5   compiler_4.5.2   
    [21] pkgconfig_2.0.3   rstudioapi_0.18.0 digest_0.6.39     R6_2.6.1         
    [25] utf8_1.2.6        tidyselect_1.2.1  curl_7.0.0        pillar_1.11.1    
    [29] magrittr_2.0.4    tools_4.5.2      
