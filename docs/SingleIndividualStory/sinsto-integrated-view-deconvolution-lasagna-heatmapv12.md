# Single Individual Story: integrated view deconvolution lasagna heatmap


- [Purpose](#purpose)
- [Workflow overview](#workflow-overview)
- [Inputs](#inputs)
- [Outputs](#outputs)
- [Assumptions](#assumptions)
- [Methodological decisions](#methodological-decisions)
  - [Ranking bacteria/metabolites by \|start − hat\|, and handling the
    “extras”](#ranking-bacteriametabolites-by-start--hat-and-handling-the-extras)
  - [`base::union()` over `conflicted`](#baseunion-over-conflicted)
  - [`customizeInput2LasagnaPlot()`: a “default” / `NULL` / custom
    contract](#customizeinput2lasagnaplot-a-default--null--custom-contract)
  - [Three usage modes](#three-usage-modes)
- [Main functions](#main-functions)
- [Example](#example)
- [Interpretation](#interpretation)
  - [What a single heatmap cell actually
    is](#what-a-single-heatmap-cell-actually-is)
  - [Why four panels, and what changes between
    them](#why-four-panels-and-what-changes-between-them)
  - [What the annotation barplot
    adds](#what-the-annotation-barplot-adds)
  - [Reading the “extras”](#reading-the-extras)

# Purpose

> **Objective.**
>
> The objective of this workflow is to enable an integrative view of
> metabolites PRMT scores and associated bacteria for a single paired
> sample (healthy individual paired with a CRC one). The bacteria
> selection to be inspected in the four multi panel output figure
> consists of three types of intestinal flora: the one named
> `start microbial consortium`, the one named
> `estimated microbial community` and the one named
> `reference microbial community`; `start` and `estimated communities`
> refer (in our particular experiment setting) to healthy individuals in
> our chosen `proof of concept` Wirbel’s cohort whereas
> `reference microbial community` refers to the bacteria found in the
> intestinal flora of individuals who have been diagnosed with CRC as
> described in Wirbel’s metadata
> ([dcvltnFull](https://github.com/persicomaria/deconvolve_FULLvignette/tree/main/extdata)).
>
> The core function of this workflow is an extremely flexible
> visualization function. Here are some possible questions this workflow
> can address within the deconvolution pipeline:
>
> - Which are the bacteria driver for a specific set of metabolites?
> - Which are the metabolites contributed by the extra set bacteria I
>   have used in my computational experiment?
> - Which are the bacteria that had to be depleted because they
>   contrasted with the objective of the deconvolution algorithm, that
>   is recovering the reference metabolic state?

# Workflow overview

``` mermaid
flowchart TD
    A["Input objects<br/>result (deconvolution output)<br/>result2 (wSmat matrices + final_variables_cmpds)"] --> B1

    B1["Zoom-in selection<br/>extractTopNbySortedAbsDiff() /<br/>getBactMetabSubsets()"] --> Q{"What do you want to see?<br/>e.g. did the extra bacteria<br/>contribute to some metabolites?"}

    Q -->|"Yes"| B1a["xtrsYesOrNo = TRUE<br/>non-zero xtrs unioned into topN"]
    Q -->|"No"| B1b["xtrsYesOrNo = FALSE<br/>topN by abs(start - hat) only"]

    B1a --> B2
    B1b --> B2

    B2["Build wSmat<br/>cbind wSmatHat/_hat, wSmatStart/_start, wSmatRef/_ref"] --> B3["Subset wSmat to<br/>subsetOfBacteria x subsetOfMetabolites"]

    B3 --> B4["customizeInput2LasagnaPlot()<br/>see Methodological decisions section"]

    B4 --> C["Results<br/>inputData: bacteria x metabolites matrix<br/>+ category labels (shared / case-specific / extras / ref-specific)"]

    C --> D["drawLasagna()<br/>heatmap — rows = bacteria (color-coded by subgroup),<br/>columns = metabolites"]

    D --> E[Biological interpretation]
```

# Inputs

| Input | File / object | Description |
|----|----|----|
| `result` | `dcvltn_WvecRescaled_Smat18Sept2025_<pair>.rda` | Deconvolution output list for one sample pair. Contains `wRef`, `dRef`, `wHat`, `wStart`, `shrd`, `case.spcfc`, `ref.spcfc`, `xtrs`, `kHat`, `dHat`, `dStart`, `predErr`, `estErr`, `result`. Feeds the zoom-in selection step directly, and is passed as `deconvoluteRes` to `customizeInput2LasagnaPlot()`. |
| `result2` | `proc_res_WvecRescaled_ReverseB_smat18Sept2025_<pair>.rda` | Companion object holding the per-bacterium `wSmat` matrices and the curated compound list. Contains `wSmatStart`, `wSmatHat`, `wSmatRef`, `wSmatDiffCateg`, `wStart`, `wHat`, `wRef`, `subgroups`, `finalSelectionOfBacteria`, `pcatoolsRes`, `final_variables_cmpds`. Must be loaded into the same environment/chunk that calls `customizeInput2LasagnaPlot()`, since `cmpds = "default"` auto-discovers `result2$final_variables_cmpds` via `parent.frame()`. |
| `newNAMS` | `newNAMSnewNAMSinv.rda` | Named character vector: bacterium ID → scientific name. Passed as `BACTnam` to `getBactMetabSubsets()` for display labels. |
| `CHEMnamsKEGGCMPD` | `CHEMnamsKEGGCMPDwithGlycansWithInv.rda` | Named character vector: KEGG compound ID → chemical name. Passed as `CHEMnam` to `getBactMetabSubsets()`. |
| `indiStringPairOfInterest` | R character scalar, e.g. `"hea27_pat6"` | Identifies which healthy/CRC sample pair is being analyzed; used to build the `.rda` file paths for `result`/`result2`. |
| `ROOT_PROJECT`, `ROOT_PROJECT2` | R character scalars (paths) | Repository root paths used to resolve all `.rda` and `src/` file locations; `ROOT_PROJECT2` points at the deconvolution run’s own output tree (`ReverseB_Smat_18Sept2025`). |

# Outputs

| Output | Type | Description |
|----|----|----|
| `subsetOfBacteria` | character vector | Bacterium IDs selected by the zoom-in step (top-N by \|start − hat\|, optionally unioned with non-zero extras) — from `out$subsetOfBacteria`. |
| `subsetOfMetabolites` | character vector | KEGG metabolite IDs selected by the equivalent zoom-in logic on the metabolite side — from `out$subsetOfMetabolites`. |
| `wSmat_hea27_pat6_2overleaf` | numeric matrix (metabolites × bacteria-suffixed columns) | `wSmat`, subset down to `subsetOfMetabolites` rows and the bacteria-suffixed columns matching `subsetOfBacteria`; the direct input to `customizeInput2LasagnaPlot()`. |
| `prep_asis$inputData` | numeric matrix (bacteria × metabolites) | Final matrix handed to `drawLasagna()`, after `customizeInput2LasagnaPlot()` has transposed, filtered/curated, and (in Modes B/C) sampled it. |
| `prep_asis$finalSelectionOfBactCategories` | named list of 7 character vectors | Bacterial sub-group membership (`hatString_shrd`, `hatString_spcfc`, `hatString_xtrs`, `startString_shrd`, `startString_spcfc`, `refString_shrd`, `refString_spcfc`), restricted to rows present in `inputData`; drives the row-label color code in the heatmap. |
| Lasagna heatmap | figure (rendered plot) | The final multi-panel visualization from `drawLasagna()`: rows = bacteria (color-coded by subgroup, upper-case where zoomed-in), columns = metabolites (red where requested via `zoomInMetabs` but absent from the final matrix). |

# Assumptions

> [!NOTE]
>
> - `result` and `result2` (for the sample pair being analyzed) are
>   already loaded in the R environment before this workflow is run.

# Methodological decisions

## Ranking bacteria/metabolites by \|start − hat\|, and handling the “extras”

The zoom-in step (`extractTopNbySortedAbsDiff()` /
`getBactMetabSubsets()`) ranks bacteria and metabolites by the absolute
difference between their start and estimated (`hat`) values, and keeps
the top N on each side. This directly answers one of this workflow’s
three headline questions: *which bacteria are driving the recovery of a
specific set of metabolites*.

A separate design question is what to do with the **extras** — bacteria
that were not part of the original start community but were made
available to the deconvolution algorithm as additional candidates
(`result$xtrs`). By definition they start at zero, so before ranking,
the start vector is zero-padded with these `xtrs` names (matched against
`wHat`, which already carries an estimate for them) before computing the
difference. This padding happens **unconditionally** whenever `xtrs`
exists — it is not gated by whether the user wants to see the extras.
What *is* gated by the `xtrsYesOrNo` flag is a second, separate
question: whether the non-zero `xtrs` differences are **force-included**
in the returned set on top of the ordinary top-N ranking, answering the
second headline question — *which metabolites were contributed by the
extra bacteria*. An extras bacterium with a genuinely large difference
can still surface through the ordinary top-N ranking even when
`xtrsYesOrNo = FALSE`; the flag only controls the additional, guaranteed
inclusion of the non-zero extras beyond that ranking.

Bacteria and metabolites use two separate name-translation dictionaries
(`BACTnam` for scientific bacterial names, `CHEMnam` for KEGG chemical
names) rather than one shared lookup, since the two ID spaces do not
overlap and conflating them would risk silently mismatched labels.

## `base::union()` over `conflicted`

`lubridate`, `igraph`, and base R all export a function called
`union()`. With the `conflicted` package active, an unqualified call to
`union()` throws rather than picking one silently. All set-union calls
in this pipeline are explicitly qualified as `base::union()`, since the
object being combined is always a plain character vector of feature
names — never a date interval (`lubridate::union()`) or a graph object
(`igraph::union()`), so `base::union()` is the semantically correct
choice, not an arbitrary tie-break.

## `customizeInput2LasagnaPlot()`: a “default” / `NULL` / custom contract

Four parameters — `cmpds`, `zoomInMetabs`, `thresh`, `bactList` — accept
exactly three kinds of input, so that a repo user who doesn’t know what
to supply is never blocked, but is never silently exposed to an
unfiltered result either:

1.  **`"default"`** — the function’s built-in, pre-defined behavior is
    applied automatically and silently, because this is a deliberate,
    well-understood choice.
2.  **`NULL`** — no filtering is applied on that axis; `wSmat` is used
    as-is with respect to that parameter, and a warning is issued every
    time, because this bypasses a check a naive user might not realize
    they’re bypassing.
3.  **A concrete custom value** — used exactly as provided.

The concrete built-in defaults were deliberately chosen per parameter
rather than being a single generic rule:

- **`cmpds = "default"`** resolves to a curated, validated compound set
  (`result2$final_variables_cmpds`) — *not* “all metabolites in
  `wSmat`”. With 4000+ compounds available, plotting all of them is
  meaningless; a naive “take everything” default would produce an
  unreadable heatmap. To keep the call surface at just
  `cmpds = "default"` — without also requiring the user to type
  `defaultCmpds = result2$final_variables_cmpds` every time — the
  function auto-discovers `result2` from the environment that called it
  (via `parent.frame()`) when no explicit `defaultCmpds` is supplied.
  This works because, in this workflow, `result2` is always loaded into
  the calling script/chunk before `customizeInput2LasagnaPlot()` is
  invoked (see the Example section). The tradeoff: this makes the
  function’s behavior depend on what else is in scope at the call site,
  not solely on its own arguments. If this call were ever wrapped inside
  another function of your own, `parent.frame()` would look one level
  too shallow and might not find `result2` even though it is “obviously”
  available further up the call stack — in that case, pass
  `defaultCmpds` explicitly instead of relying on auto-discovery.
- **`thresh = "default"`** resolves to `2.5`, a cutoff validated
  empirically against this data (`3.5` was also tested and may be
  preferable for page-constrained figure layouts). Unlike `cmpds`,
  `NULL` for `thresh` does **not** fall back to this same value — it
  genuinely contributes no threshold-based filtering at all, relying
  entirely on `bactList` instead. This asymmetry is intentional: for
  `cmpds`, “default” and “NULL” differ only in whether a warning fires
  (both ultimately need *some* compound set); for `thresh`, they differ
  in substance (an active numeric cutoff vs. none), since a filtering
  criterion left empty is a meaningfully different scientific choice,
  not just a stylistic one.
- **`zoomInMetabs`/`bactList` = `"default"`** resolve to “none” — no
  forced metabolites/bacteria beyond what threshold-based or
  curated-matrix selection already yields.

## Three usage modes

`customizeInput2LasagnaPlot()` supports three modes via
`useExactlyProvidedMatrix` and `finalSelectionOfBactSampleOrFull`:

- **Mode A** (`useExactlyProvidedMatrix = TRUE`) — `wSmat` is a
  hand-curated, already-reduced matrix; it is used as-is (only the
  `cmpds`/`zoomInMetabs` union is applied), with `deconvoluteRes` used
  optionally to derive the bacterial sub-group color categories.
  Intended for the polished, publication-facing panel (e.g. Fig. 3A).
- **Mode B** (`useExactlyProvidedMatrix = FALSE`, `"full"`) — the full
  `wSmat` is filtered by `thresh` and/or `bactList`, keeping all passing
  rows. Intended for supplementary figures.
- **Mode C** (`useExactlyProvidedMatrix = FALSE`, `"sample"`,
  `sample_size` set) — same as Mode B, followed by a random sub-sample;
  any `zoomInBacts`/`zoomInMetabs` are always retained in the sample.

In all modes, bacteria in `zoomInBacts` are rendered in upper case;
requested metabolites absent from the final column set are colored red
rather than silently dropped, so a reader can tell the difference
between “not requested” and “requested but unavailable in this matrix”.

# Main functions

| Function / source | Role |
|----|----|
| `extractTopNbySortedAbsDiff()` — `src/extracttopnbysortedabsdiff.R` | Core zoom-in ranking: computes \|start − hat\| per bacterium or metabolite (`type = "bact"` / `"metab"`), zero-pads `xtrs` before ranking, keeps top-*N*, and optionally force-unions non-zero extras (`xtrsYesOrNo`). |
| `getBactMetabSubsets()` — `src/extracttopnbysortedabsdiff.R` | Convenience wrapper: calls `extractTopNbySortedAbsDiff()` once for bacteria and once for metabolites, returning `subsetOfBacteria`/`subsetOfMetabolites` directly. |
| `as_named_vec()` (internal) — `src/extracttopnbysortedabsdiff.R` | Defensive coercion of matrix-shaped `dStart`/`dHat`/`wStart`/`wHat` into plain named vectors, guarding against silent name-loss on indexing. |
| `customizeInput2LasagnaPlot()` — `src/customizeInput2LasagnaPlot.v4.R` | Builds the final bacteria × metabolites matrix and bacterial sub-group category list for plotting; resolves the `cmpds`/`zoomInMetabs`/`thresh`/`bactList` “default”/`NULL`/custom contract; dispatches across Modes A (curated), B (full), C (sampled). |
| `.resolveDefaultOrNull()` (internal) — `src/customizeInput2LasagnaPlot.v4.R` | Shared sentinel-resolution helper implementing the “default” (silent) vs. `NULL` (warns) vs. custom-value contract for `zoomInMetabs`/`thresh`/`bactList`. |
| `.buildBactCategories()` (internal) — `src/customizeInput2LasagnaPlot.v4.R` | Derives the 7 bacterial sub-group category vectors (shared/case-specific/extras/ref-specific, split by `_hat`/`_start`/`_ref` suffix) from `deconvoluteRes`, optionally restricted to a given bacteria list. |
| `drawLasagna()` — `src/lasagnaPlot_sources_v7.R` | Renders the final lasagna heatmap from `customizeInput2LasagnaPlot()`’s output: color-coded bacterial row labels, red-highlighted absent-but-requested metabolite columns. |

# Example

Describe one representative use case. Non-executed code illustrating the
calling pattern:

``` r
library(conflicted)
conflicts_prefer(base::union)

# Base & Project paths
BASE_DIR     <- "/home/maria/deconvolve_github_persicomaria/FULL/codechuncks"
RDATA_DIR    <- file.path(BASE_DIR, "ReverseB_Smat_18Sept2025")

# Safely expand tilde for home directory
ROOT_PROJECT <- path.expand("~/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project")

DATA_DIR     <- file.path(ROOT_PROJECT, "data")
SRC_DIR      <- file.path(ROOT_PROJECT, "src")
FIG_DIR      <- file.path(ROOT_PROJECT, "figures")


load(file.path(ROOT_PROJECT, "data", "newNAMSnewNAMSinv.rda"))
load(file.path(ROOT_PROJECT, "data", "CHEMnamsKEGGCMPDwithGlycansWithInv.rda"))

# Resolve conflicts only after every package has been attached.
conflicts_prefer(base::`%*%`)
conflicts_prefer(stats::var)


# Base & Project paths
BASE_DIR     <- "/home/maria/deconvolve_github_persicomaria/FULL/codechuncks"
RDATA_DIR    <- file.path(BASE_DIR, "ReverseB_Smat_18Sept2025")

# Safely expand tilde for home directory
#ROOT_PROJECT <- path.expand("~/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project")

DATA_DIR     <- file.path(ROOT_PROJECT, "data")
SRC_DIR      <- file.path(ROOT_PROJECT, "src")
FIG_DIR      <- file.path(ROOT_PROJECT, "figures")
# ── 2. Source R Scripts ──────────────────────────────────────────────────────
#source("./src/")
source(file.path(SRC_DIR,"customizeInput2LasagnaPlot.v4.R"))
source(file.path(SRC_DIR, "draw_horizontalHM_Fig3A.v13.R"))
source(file.path(SRC_DIR, "lasagnaPlot_sources_v7.R"))
# ── 3. Load Data ─────────────────────────────────────────────────────────────
load(file.path(DATA_DIR, "newNAMSnewNAMSinv.rda"))
load(file.path(DATA_DIR, "CHEMnamsKEGGCMPDwithGlycansWithInv.rda"))


indiStringPairOfInterest <- "hea27_pat6"# "hea27_pat6"

# ---- file-name lists --------------------------------------------------------
#rda_dir <- file.path(ROOT_PROJECT2, "ReverseB_Smat_18Sept2025")
RDATA_DIR    <- file.path(BASE_DIR, "ReverseB_Smat_18Sept2025")
fileNameList_result <- setNames(
  file.path(RDATA_DIR,
            paste0("dcvltn_WvecRescaled_Smat18Sept2025_", indiStringPairOfInterest, ".rda")),
  indiStringPairOfInterest
)

fileNameList_result2 <- setNames(
  file.path(RDATA_DIR,
            paste0("proc_res_WvecRescaled_ReverseB_smat18Sept2025_",
                   indiStringPairOfInterest, ".rda")),
  indiStringPairOfInterest
)

# ---- select a pair and load -------------------------------------------------
load(fileNameList_result[indiStringPairOfInterest])


names(result)
```

     [1] "wRef"       "dRef"       "wHat"       "wStart"     "shrd"      
     [6] "case.spcfc" "ref.spcfc"  "xtrs"       "kHat"       "dHat"      
    [11] "dStart"     "predErr"    "estErr"     "result"    

``` r
source(file.path(ROOT_PROJECT, "src", "extracttopnbysortedabsdiff.R"))
conflicts_prefer(base::union)
out <- getBactMetabSubsets(
  result           = result,
  sampleID         = "hea27_pat6",
  topNbact_size    = 13,
  topNmetab_size   = 6,
  xtrsYesOrNo      = TRUE,
  BACTnam          = newNAMS,
  CHEMnam          = CHEMnamsKEGGCMPD
)

str(out)
```

    List of 4
     $ bact               :List of 5
      ..$ diffVector : Named num [1:71] 1.78869 0.00273 -0.52817 1.23925 -2.17061 ...
      .. ..- attr(*, "names")= chr [1:71] "1203611" "1256908" "1295826" "1547" ...
      ..$ topN       : Named num [1:13] -74.37 47.85 22.99 -5.18 4.79 ...
      .. ..- attr(*, "names")= chr [1:13] "411470" "411477" "411476" "537937" ...
      ..$ xtrsNonZero: Named num [1:7] -0.0356 -0.0219 -0.8207 -0.3587 -0.6906 ...
      .. ..- attr(*, "names")= chr [1:7] "457405" "469605" "562982" "252598" ...
      ..$ unionNames : chr [1:20] "411470" "411477" "411476" "537937" ...
      ..$ labels     : Named chr [1:20] "Ruminococcus_gnavus" "Parabacteroides_merdae" "Bacteroides_ovatus" "Bifidobacterium_longum" ...
      .. ..- attr(*, "names")= chr [1:20] "411470" "411477" "411476" "537937" ...
      ..- attr(*, "sampleID")= chr "hea27_pat6"
      ..- attr(*, "type")= chr "bact"
     $ metab              :List of 4
      ..$ diffVector: Named num [1:4195] 68 1481.2 -84.9 -301.4 261 ...
      .. ..- attr(*, "names")= chr [1:4195] "C00012" "C00014" "C00016" "C00018" ...
      ..$ topN      : Named num [1:6] 1481 1108 873 866 785 ...
      .. ..- attr(*, "names")= chr [1:6] "C00014" "C00140" "C00022" "C00270" ...
      ..$ unionNames: chr [1:6] "C00014" "C00140" "C00022" "C00270" ...
      ..$ labels    : Named chr [1:6] "Ammonia" "N-Acetyl-D-glucosamine" "Pyruvate" "N-Acetylneuraminate" ...
      .. ..- attr(*, "names")= chr [1:6] "C00014" "C00140" "C00022" "C00270" ...
      ..- attr(*, "sampleID")= chr "hea27_pat6"
      ..- attr(*, "type")= chr "metab"
     $ subsetOfBacteria   : chr [1:20] "411470" "411477" "411476" "537937" ...
     $ subsetOfMetabolites: chr [1:6] "C00014" "C00140" "C00022" "C00270" ...

``` r
subsetOfBacteria    <- out$subsetOfBacteria
subsetOfMetabolites <- out$subsetOfMetabolites

 
load(fileNameList_result2[indiStringPairOfInterest])
 
names(result2)
```

     [1] "wSmatStart"               "wSmatHat"                
     [3] "wSmatRef"                 "wSmatDiffCateg"          
     [5] "wStart"                   "wHat"                    
     [7] "wRef"                     "subgroups"               
     [9] "finalSelectionOfBacteria" "pcatoolsRes"             
    [11] "final_variables_cmpds"   

``` r
colnames(result2$wSmatHat)   <- paste0(colnames(result2$wSmatHat),   "_hat")
colnames(result2$wSmatStart) <- paste0(colnames(result2$wSmatStart), "_start")
colnames(result2$wSmatRef)   <- paste0(colnames(result2$wSmatRef),   "_ref")

wSmat <- cbind(result2$wSmatHat, result2$wSmatStart, result2$wSmatRef)
wSmat_hea27_pat6<-wSmat

library(stringr)
ss.idx<-which(stringr::str_split_fixed(colnames(wSmat_hea27_pat6),pattern = "_", 2)[, 1] %in% subsetOfBacteria)
my.ss.bacts<-colnames(wSmat_hea27_pat6)[ss.idx]
wSmat_hea27_pat6_2overleaf<-wSmat_hea27_pat6[subsetOfMetabolites,my.ss.bacts]
dim(wSmat_hea27_pat6_2overleaf)
```

    [1]  6 53

``` r
# mode A (useExactlyProvidedMatrix= TRUE)

labelText<-"hea27_pat6"

#source("./src/")
#source("./src/lasagnaPlot_sources_v7.R")

deconvoluteRes_hea27_pat6<-result

prep_asis <- customizeInput2LasagnaPlot(
  wSmat                            = wSmat_hea27_pat6_2overleaf,# 
  deconvoluteRes                   = deconvoluteRes_hea27_pat6,
  cmpds                            = "default",
  zoomInMetabs                     = "default",
  thresh                           = "default",
  bactList                         = "default",
  finalSelectionOfBactSampleOrFull  = "sample",
  finalSelectionOfMetabsSampleOrFull = "sample",
  sample_size                       = NULL,
  labelText                         = labelText,
  useExactlyProvidedMatrix          = TRUE
)
```

    customizeInput2LasagnaPlot: using exactly provided matrix.
      Dimensions:  53 bacteria x 6 metabolites
      Bacterial categories derived from deconvoluteRes,  restricted to curated matrix rows:
       hatString_shrd   hatString_spcfc    hatString_xtrs  startString_shrd 
                   13                 0                 7                13 
    startString_spcfc    refString_shrd   refString_spcfc 
                    0                13                 0 

``` r
str(prep_asis$inputData)
```

     num [1:53, 1:6] 30.8 12.4 81.1 15.8 1575.8 ...
     - attr(*, "dimnames")=List of 2
      ..$ : chr [1:53] "1203611_hat" "1547_hat" "347253_hat" "411460_hat" ...
      ..$ : chr [1:6] "C00014" "C00049" "C00270" "C00022" ...
     - attr(*, "suggested_nClBact")= int 5
     - attr(*, "suggested_nClCPDS")= int 2

``` r
sapply(prep_asis$finalSelectionOfBactCategories,length)
```

       hatString_shrd   hatString_spcfc    hatString_xtrs  startString_shrd 
                   13                 0                 7                13 
    startString_spcfc    refString_shrd   refString_spcfc 
                    0                13                 0 

``` r
##| echo: true
##| fig-width: 6
##| fig-height: 8
##| fig-dpi: 300
##| fig-align: center
#setwd(ROOT_PROJECT)
res_full <- drawLasagna(
     inputData                          = prep_asis$inputData,
     whichBranch                        = "useExactlyProvidedMatrix",
     finalSelectionOfBactCategories     = prep_asis$finalSelectionOfBactCategories,
     finalSelectionOfMetabsSampleOrFull = NULL,   
     zoomInMetabs                       = subsetOfMetabolites,
     zoomInBacts                        = subsetOfBacteria,
     deconvoluteRes                     = deconvoluteRes_hea27_pat6,
     nClBact                            = NULL,      
     nClCPDS                            = NULL,   
     labelText                          = "hea27_pat6_fig3A",
     title                              = "hea27_pat6",  
     newNAMS                            = newNAMS,
     CHEMnamsKEGGCMPD                   = CHEMnamsKEGGCMPD,
     width_per_cell                     = 8, # Increase to widen the cells
     height_per_cell                    = 6,  # Increase to taller the cells
     sample_size                        = NULL,
     savePNG=TRUE,
     savePDF=TRUE,
      pngDir= FIG_DIR
)
```

    Total unique bacteria: 20 
    Rows — start: 20  hat: 20  ref: 20 
    Exported Start PRMT scores to: LasagnaPlots2CSVfile_hea27_pat6_fig3A_PRMTscoresForStart.csv 
    Exported Traj PRMT scores to: LasagnaPlots2CSVfile_hea27_pat6_fig3A_PRMTscoresForTraj.csv 
    Exported Hat PRMT scores to: LasagnaPlots2CSVfile_hea27_pat6_fig3A_PRMTscoresForHat.csv 
    Exported Ref PRMT scores to: LasagnaPlots2CSVfile_hea27_pat6_fig3A_PRMTscoresForRef.csv 
    Panel dimensions: 17.7 x 15.4 inches (44.9 x 39.2 cm)

    PDF saved to: hea27_pat6_fig3A_LasagnaPlot_Horizontal.pdf 
    Overleaf LaTeX: \includegraphics[width=\textwidth]{hea27_pat6_fig3A_LasagnaPlot_Horizontal.pdf}

![](sinsto-integrated-view-deconvolution-lasagna-heatmapv12_files/figure-commonmark/chunk2-1.png)

    PNG saved to: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/figures/hea27_pat6_fig3A_LasagnaPlot_Horizontal.png (5303 x 4630 px @ 300 dpi)

<embed src="figures/hea27_pat6_fig3A_LasagnaPlot_Horizontal.pdf"
style="width:100.0%" />

<img src="figures/hea27_pat6_fig3A_LasagnaPlot_Horizontal.png"
style="width:100.0%" alt="Heatmap as lasagna plot for trajectory" />

# Interpretation

## What a single heatmap cell actually is

It is of some worth here to remember that a **post-deconvolution
procedure** enables derivation of the wSmat — a weighted sum matrix with
dimensions (NCBI taxon IDs) — encoding the per-taxon contribution to
each metabolic compound × (KEGG compound IDs). Consequently, the reader
of this workflow documentation should be aware that he might have in his
testing R environment three R objects and that these R objects are easy
to conflate, so it’s worth separating them explicitly before reading any
cell of the outputted lasagna like heatmaps:

- **`Smat`** is a fixed table: rows = metabolites, columns = bacteria.
  Each entry is that bacterium’s *structural* PRMT-score contribution
  toward that metabolite — a property of the functional dictionary, not
  of any particular sample. It does not change depending on which
  community (start/hat/ref) you’re looking at.
- **A community’s abundance vector** (`wStart`, `wHat`, or `wRef`) says
  how much of each bacterium is actually present in that particular
  community — it sums to 100 and has nothing to do with metabolites.
- **\`wSmat\`\`** is a derived table (from the two previously described
  objects) where re-scale each bacterium’s column by its own abundance
  has been done.

From these three, there are genuinely different things you could
compute, and the heatmap deliberately uses the third object, not the
first:

**Possible co-existing views**:

1.  **Collapse across bacteria into one number per metabolite**
    (mathematically, `d = S %*% w`). This throws away *who* contributed
    — you’d be left with just “metabolite X’s total predicted score in
    this community,” with no way to attribute it back to individual
    bacteria. This quantity isn’t discarded, though: it appears as the
    **bottom annotation printed under each heatmap panel**, giving the
    per-metabolite total alongside the bacterium-level detail shown in
    the cells above it.
2.  Visualize as heatmap the **Re-scaled bacterium’s column by its own
    abundance, without collapsing anything** (`wSmat`,
    e.g. `wSmatStart`/`wSmatHat`/`wSmatRef` in `result2`). This keeps
    the full bacteria × metabolites shape intact — cell
    `(bacterium j, metabolite i)` becomes *“how much of metabolite i’s
    score is explained by bacterium j, given how abundant bacterium j
    actually is in this community”*.

The heatmap cells are built from option 2 (`wSmat`), specifically
because the whole point of this workflow is to keep bacterium-level
resolution — option 1 alone would throw away exactly the information the
three headline questions in the Purpose section are asking about. Option
1’s aggregate value is kept too, just relegated to the annotation strip
beneath each panel, so a reader can always check the bacterium-level
detail against the metabolite-level total it collapses into.

**Practical reading of a cell’s color.** Color encodes the *signed*,
weighted contribution of a bacterium to a metabolite, not just its
magnitude:

- **Magenta** cells are large **positive** weighted PRMT scores — the
  bacterium has a non-negligible positive entry in `Smat` for that
  metabolite, and carries a non-negligible weight in that community, so
  it pushes that metabolite’s total (`d`) upward.
- **Blue** cells are large **negative** weighted PRMT scores — the
  bacterium’s weighted contribution to that metabolite is negative,
  pulling the metabolite’s total downward.
- Cells near white/pale indicate the bacterium isn’t meaningfully moving
  that metabolite’s score either way — either its structural link
  (`Smat` entry) is negligible, its weight in this community is
  negligible, or the two combine to something close to zero.

Summing a metabolite’s column of colored cells (each already weighted by
its bacterium’s abundance) is exactly what collapses into the single
`d = S %*% w` value shown in that panel’s bottom annotation.

## Why four panels, and what changes between them

`Smat` itself never changes across panels — a bacterium’s raw structural
capacity toward a metabolite is fixed. Everything visibly different
between panels comes entirely from the abundance vector being
re-weighted. Read left to right, matching the order the lateral weight
barplot displays them in:

- **wStart** — `wSmat` built from the healthy starting community’s
  weights.
- **wtraj** — `wSmat` built from the intermediate trajectory weights,
  partway between the start and the algorithm’s estimate.
- **wHat** — `wSmat` built from `wHat`: the community estimated by the
  deconvolution algorithm.
- **wRef** — `wSmat` built from `wRef`: the reference (CRC) community —
  the target profile the algorithm is moving toward.

Reading left-to-right (wStart → wtraj → wHat → wRef) shows how the
*composition* of the community shifts along the trajectory, one
bacterium’s contribution at a time, while the underlying chemistry
(`Smat`) stays constant throughout.

## What the annotation barplot adds

Each panel’s row-side barplot shows the abundance weight itself
(`wStart`, `wHat`, or `wRef` for that bacterium) — not a metabolite
score. It answers the question a color-intensity change in a row raises
on its own: *did this bacterium’s weight go up or down between panels?*
A row that gets visibly brighter from start to hat, with a
correspondingly taller bar in the hat panel’s annotation, is a bacterium
the algorithm chose to make more abundant in order to move toward the
reference profile — not a bacterium whose underlying chemistry changed.

## Reading the “extras”

Extra bacteria (`xtrs`) have `wStart = 0` by construction, so their
entire `start`-panel row is necessarily zero — they contribute nothing
to the starting community by definition. If the same row lights up in
the `hat` panel, that is a direct, visual answer to the second headline
question from the Purpose section: *the deconvolution algorithm
introduced this bacterium because it helped explain metabolites that the
original start community alone could not account for.* This is exactly
the case `xtrsYesOrNo = TRUE` is designed to surface in the zoom-in
selection, so that a real contribution from an extra bacterium isn’t
missed just because it didn’t rank in the ordinary top-N.

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-argelaguet2018" class="csl-entry">

<span class="nocase">Argelaguet, Ricard et al.</span> 2018. “Multi-Omics
Factor Analysis.” *Molecular Systems Biology* 14 (8): e8124.

</div>

</div>
