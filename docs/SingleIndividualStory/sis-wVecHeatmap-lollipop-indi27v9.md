# Single Individual Story: wVec heatmap and lollipop, basic visualization functions for a single trajectory toward a selected CRC attractor individual


- [Purpose](#purpose)
- [Workflow overview](#workflow-overview)
- [Inputs](#inputs)
- [Outputs](#outputs)
- [Assumptions](#assumptions)
- [Methodological decisions](#methodological-decisions)
- [Main functions](#main-functions)
- [Example](#example)
- [Interpretation](#interpretation)

# Purpose

> **Objective.** For a single healthy-to-CRC-patient trajectory
> (`hea27_pat6`, `hea27_pat19`), visualise which bacterial species and
> which downstream KEGG-module metabolites are most strongly modulated
> between the healthy starting community (`wStart`), the deconvolution
> algorithm’s predicted community (`wHat`), and the selected CRC
> reference community (`wRef`).
>
> Two visualisation styles address this at two biological levels: a
> **heatmap** of rescaled w-vectors annotated with the most modulated
> bacteria (microbiome level,
> `derive_wVecHeatmap_withModulatedBacteria`), and a **lollipop plot**
> of the metabolites most shifted along the same trajectory (metabolome
> level, `derive_lollipop_withModulatedMetabolites`). A batch pipeline
> further aggregates all 22 `hea27_patY` trajectories into
> CLR-transformed distance tables that summarise, per pair, how
> effectively (`E_micro`) and how efficiently (`eta_micro`) the
> deconvolution moved the community toward its target.

# Workflow overview

``` mermaid
flowchart TD
    RDA["Per-pair .rda files<br/>(result / result2)"]
    PAIRS["indiStringPairs<br/>(hea27 vs pat1..22, built locally)"]

    F1["derive_wVecHeatmap_withModulatedBacteria"]
    HM["Heatmap object +<br/>modulated_bacteria"]

    F1B["batch_derive_wVecHeatmaps"]
    BHMSUM["BATCH_modulated_bacteria_summary.csv<br/>BATCH_top_bacteria_summary.csv"]

    F2["derive_lollipop_withModulatedMetabolites"]
    LOLLI["Lollipop plot<br/>(single pair)"]

    F3["batch_derive_lollipops"]
    BLOLLI["lollipop_result/heaX_patY/<br/>(PDF + CSVs, all 22 pairs)"]

    RAWCSV["RAW_FOLDER/<br/>relAbu_distanceSummary_allPairs_*.csv"]
    F4["safe_transform / safe_transform_estimated<br/>+ aitchison_distance"]
    CLRCSV["CLR_FOLDER/<br/>clr_transformed_zerosRplcmnt_*.csv<br/>(E_micro, eta_micro)"]

    RDA --> F1
    PAIRS --> F1
    F1 --> HM

    RDA --> F1B
    PAIRS --> F1B
    F1B -->|batched, chunck5 step 1.A, flat output| RAWCSV
    F1B --> BHMSUM

    RDA --> F2
    PAIRS --> F2
    F2 --> LOLLI

    RDA --> F3
    PAIRS --> F3
    F3 --> BLOLLI

    RAWCSV --> F4
    F4 --> CLRCSV

    classDef functionNode fill:#DBEAFE,stroke:#2563EB,stroke-width:2px,color:#111827
    classDef objectNode fill:#F3F4F6,stroke:#6B7280,stroke-width:2px,color:#111827

    class F1,F1B,F2,F3,F4 functionNode
    class RDA,PAIRS,HM,BHMSUM,LOLLI,BLOLLI,RAWCSV,CLRCSV objectNode
```

Blue rectangles represent functions. Grey rounded nodes represent input,
intermediate, or output objects. The two single-pair diagnostic paths
(heatmap, lollipop) share the same `.rda` inputs and pair list as the
batch path, but the batch path additionally produces the raw and
CLR-transformed distance CSVs used to compute `E_micro`/`eta_micro` for
the full 22-pair sweep.

# Inputs

| Input | File / object | Description |
|----|----|----|
| Rescaled w-vector results | `.rda` files matching `dcvltn_WvecRescaled_Smat18Sept2025_<hea_pat>.rda` under `RDATA_DIR` | Per-pair object `result`, holding the rescaled `wStart`/`wHat`/`wRef` vectors consumed by the heatmap function |
| Companion process results | `.rda` files matching `proc_res_WvecRescaled_ReverseB_smat18Sept2025_<hea_pat>.rda` under `RDATA_DIR` | Per-pair object `result2`, consumed alongside `result` by the lollipop function |
| Local pair list | `indiStringPairs` | The 22 `hea27_patY` trajectory identifiers, built locally in this document (`paste0("hea27_", paste0("pat", 1:22))`) — **not** loaded from `indiStringPairs.rda` as in the cohort-level / all-CRC PCA documents |
| Taxonomic name mapping | `newNAMS` | Named vector mapping bacterial taxonomic IDs to scientific names, used to label heatmap rows |
| Metabolite name mapping | `CHEMnamsKEGGCMPD`, `CHEMnamsKEGGCMPDinv` | Named vectors mapping KEGG compound IDs to/from readable metabolite names, used to label the lollipop plot |
| Deconvolution KO/species matrix | `Smat` (from `newSmatrix18Sept2025YesFilterForLowCurrencyMetabNoDupl.rda`) | Loaded for consistency with the rest of the pipeline; not directly consumed by the heatmap/lollipop functions used here |
| Raw per-pair distance CSVs | `RAW_FOLDER/relAbu_distanceSummary_allPairs_<id>.csv` | Written by the batch heatmap loop (chunck5, step 1.A); re-read as input to the CLR-transformation step later in the same chunk (step 1.B) |

# Outputs

| Output | Type | Description |
|----|----|----|
| `output$heatmap_object` | `ComplexHeatmap` object | w-vector heatmap for a single pair, with modulated bacteria annotated |
| `output$modulated_bacteria` | data frame / vector | Bacteria identified as modulated above `threshold` for a given pair |
| `result_ele$gp` | `ggplot` object | Lollipop plot of modulated metabolites for a single pair |
| `batch_results` | list | Per-pair lollipop outputs (and exported PDFs) for all 22 `hea27_patY` pairs |
| PDF/PNG figures (heatmaps) | files in `FIG_DIR` | Saved heatmaps, one set per processed pair |
| PDF + CSVs (batch lollipops) | files under `DATA_DIR/lollipop_result/<hea_pat>/` | One subfolder per pair, each containing that pair’s lollipop PDF, `rawScore_summary_by_dref_*.csv`, and `rawScore_distanceSummary_allPairs_*.csv`; two cohort-wide summary CSVs (`BATCH_top3_metabolites_summary.csv`, `BATCH_modulated_metabolites_summary.csv`) sit directly under `DATA_DIR/lollipop_result/`. Deliberately a sibling of `RAW_FOLDER`/`CLR_FOLDER`, not nested inside them. |
| `RAW_FOLDER/relAbu_distanceSummary_allPairs_<id>.csv` | CSV | Per-pair, per-bacterium `wStart`/`wHat`/`wRef` table; both the heatmap’s own distance summary and the raw material for the CLR step |
| `RAW_FOLDER/BATCH_modulated_bacteria_summary.csv`, `BATCH_top_bacteria_summary.csv` | CSV | Cohort-wide summaries from `batch_derive_wVecHeatmaps`, sitting flat alongside the per-pair CSVs (prefixed `BATCH_` so they never collide with the per-pair filename pattern) |
| `CLR_FOLDER/clr_transformed_zerosRplcmnt_<id>.csv` | CSV | Per-pair CLR-transformed `wStart`/`wHat`/`wRef` feature vectors plus the derived `E_micro` (effectiveness) and `eta_micro` (efficiency) distance metrics |

# Assumptions

> [!NOTE]
>
> - Each `.rda` file under `RDATA_DIR` contains an object literally
>   named `result` (for the `dcvltn_WvecRescaled_*` files) or `result2`
>   (for the `proc_res_WvecRescaled_*` files).
> - The existence checks in the lollipop chunks
>   (`if (!exists("result", ...)) { ...; next }`) rely on `next`, which
>   is only valid inside a `for` loop. This is safe inside the batch
>   loops of chunck5/chunck6, but chunck3 and chunck4 call the same
>   guard pattern as standalone, non-looped chunks — if
>   `result`/`result2` were ever missing there, the `next` call would
>   error rather than skip gracefully. Worth keeping in mind if either
>   single-pair chunk is later run against a pair whose `.rda` files
>   don’t exist.
> - `RAW_FOLDER` and `CLR_FOLDER` are created with
>   `dir.create(..., recursive = TRUE)` if missing. `FIG_DIR` is *not*
>   created anywhere in this document — it is assumed to already exist
>   from an earlier step in the project.
> - The per-pair CSVs written into `RAW_FOLDER` by
>   `derive_wVecHeatmap_withModulatedBacteria` share a fixed column
>   shape (`bacteria`, `wStart`, `wHat`, `wRef`) across all 22 files, as
>   required by `process_individual()`.
> - Values in `wStart`, `wHat`, `wRef` are non-negative relative
>   abundances (or rescaled proxies thereof); any negative values are
>   clipped to zero before the CLR step.
> - The “old” heatmap function referenced in the text (whose extras only
>   appear once `threshold` is lowered to about `0.5`) and the “new” one
>   explicitly sourced here
>   (`derive_wVecHeatmap_withModulatedBacteria.v9.R`) are assumed
>   compatible enough that the same `threshold` argument carries
>   comparable meaning across versions — though the two are used at very
>   different sensitivities in this document (`3.5` for the single-pair
>   diagnostic chunks, `0.5` for the all-pairs batch export).
> - `newNAMS`, `CHEMnamsKEGGCMPD`, and `CHEMnamsKEGGCMPDinv` cover every
>   taxonomic ID / KEGG compound ID that appears in the per-pair `.rda`
>   files for all 22 `hea27_patY` trajectories.
> - **Fix history (chunck6, `batch_derive_lollipops`).** The original
>   batch wrapper never passed `output_dir` down to
>   `derive_lollipop_withModulatedMetabolites()`; it relied instead on
>   first `setwd()`-ing into `output_dir` and letting the inner
>   function’s own `output_dir = "."` default resolve against that
>   temporarily-changed working directory. This “worked” only by
>   coincidence of timing, produced no per-pair folder structure (every
>   file landed flat in the same directory), and would have silently
>   broken if the inner function was ever called from elsewhere. The
>   current version (`v5`/`v7`) creates a real
>   `output_dir/lollipop_result/<hea_pat>/` subfolder per pair and
>   passes it to the inner function explicitly, with no `setwd()`
>   involved.

# Methodological decisions

- **Threshold controls what counts as “modulated.”** The single-pair
  diagnostic heatmaps (chunck1, chunck2) use `threshold = 3.5` to
  restrict the highlighted set to strongly modulated bacteria. The
  all-pairs batch export (chunck5, step 1.A) instead uses a much lower
  `threshold = 0.5`, so more borderline bacteria are retained in the
  exported raw CSVs — the stricter visual cutoff is applied later, at
  plotting time, rather than baked into the exported data itself.
- **Two heatmap variants (“old” vs. “new” function).** The earlier
  function only surfaces overall modulated bacteria; the version sourced
  here (`derive_wVecHeatmap_withModulatedBacteria.v9.R`) adds an
  optional “extras” panel (`add_xtrs_panel`, `bottomAnnotationXtras`,
  `xtrs_threshold`) that highlights a secondary set of noteworthy
  bacteria at a separate, typically lower, threshold. In this document
  `add_xtrs_panel = FALSE` and `bottomAnnotationXtras = TRUE`, so the
  extras are shown as a bottom annotation on the same heatmap rather
  than as a separate panel.
- **Different zero-handling for measured vs. estimated compositions.**
  `safe_transform()`, applied to the empirically observed `wStart` and
  `wRef`, replaces only exact zeros with a pseudocount before closing
  and log-transforming. `safe_transform_estimated()`, applied to the
  deconvolution-estimated `wHat`, instead floors *any* value below the
  pseudocount — not just exact zeros — since model estimates can produce
  very small, near-zero artifacts that should be treated the same way as
  true absences.
- **Cohort-wide pseudocount.** Rather than choosing a pseudocount per
  file, chunck5 computes a single global pseudocount as one tenth of the
  smallest non-zero value observed anywhere in the cohort’s
  `wStart`/`wRef` columns (capped at `1e-6`), so every pair’s CLR
  transform is anchored to the same, data-driven scale.
- **Aitchison-distance-based effectiveness/efficiency metrics.** For
  each pair, three pairwise Aitchison distances are computed on the
  CLR-transformed vectors: predicted-to-start, predicted-to-reference,
  and reference-to-start.
  - `E_micro = 1 - dist(wHat, wRef) / dist(wRef, wStart)` —
    **effectiveness**: the fraction of the total possible
    healthy-to-reference distance that the predicted community closed. A
    value of `1` means the estimate landed exactly on the reference; `0`
    means it moved no closer than the healthy starting point.
  - `eta_micro = dist(wRef, wStart) / dist(wHat, wStart)` —
    **efficiency**: the ratio of the distance that needed to be
    travelled to the distance actually travelled. Values near `1`
    indicate the deconvolution moved about the right amount; values
    above `1` indicate the estimate overshot; values below `1` indicate
    it undershot relative to how far it needed to go.
  - Both metrics are forced to `NA` whenever the underlying ratio is
    non-finite (e.g. a degenerate `wHat == wStart` case), rather than
    propagating `Inf`/`NaN` into the exported CSVs.

# Main functions

| Function / source | Role |
|----|----|
| `derive_wVecHeatmap_withModulatedBacteria` | Builds the per-pair w-vector heatmap, identifies bacteria modulated above `threshold`, and (when `export_distance_table = TRUE`) writes the raw `wStart`/`wHat`/`wRef` distance-summary CSV consumed later by the CLR step |
| `batch_derive_wVecHeatmaps` | Loops `derive_wVecHeatmap_withModulatedBacteria` over every pair, isolating per-pair errors (a malformed pair is reported and skipped, not fatal to the batch) and writing `BATCH_modulated_bacteria_summary.csv`/`BATCH_top_bacteria_summary.csv` alongside the per-pair CSVs in `RAW_FOLDER` |
| `derive_lollipop_withModulatedMetabolites` | Builds the per-pair lollipop plot of metabolites most shifted between `wStart`, `wHat`, and `wRef`, using `result`/`result2` and the KEGG name maps |
| `batch_derive_lollipops` | Loops `derive_lollipop_withModulatedMetabolites` over every pair in `indiStringPairs`, exporting one lollipop PDF per pair |
| `safe_transform` / `safe_transform_estimated` | Zero-/near-zero handling plus CLR transform, for observed (`wStart`, `wRef`) vs. estimated (`wHat`) composition vectors respectively |
| `aitchison_distance` | Euclidean distance between two CLR-transformed vectors; the building block for `E_micro` and `eta_micro` |
| `process_individual` | Reads one raw distance-summary CSV, aligns it to the cohort-wide bacteria universe, applies the CLR helpers, and returns one row of distances, effectiveness/efficiency metrics, and the full CLR feature vector |

# Example

Describe one representative use case. Non-executed code illustrating the
calling pattern:

``` r
# Base & Project paths
BASE_DIR     <- "/home/maria/deconvolve_github_persicomaria/FULL/codechuncks"
RDATA_DIR    <- file.path(BASE_DIR, "ReverseB_Smat_18Sept2025")

# Safely expand tilde for home directory
ROOT_PROJECT <- path.expand("~/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project")

DATA_DIR     <- file.path(ROOT_PROJECT, "data")
SRC_DIR      <- file.path(ROOT_PROJECT, "src")
#FIG_DIR      <- file.path(ROOT_PROJECT, "..", "figures2")
FIG_DIR      <- file.path(ROOT_PROJECT, "figures")

RAW_FOLDER   <- file.path(DATA_DIR, "sis_raw_relAbu_3distances")
CLR_FOLDER   <- file.path(DATA_DIR, "sis_clr_transf_relAbu_5distances")

# ── 2. Source R Scripts ──────────────────────────────────────────────────────
#source(file.path(SRC_DIR, "helpers_pcabiplot.v4.R"))
#source(file.path(SRC_DIR, "load_vector_inclusive.v9.R"))

#source(file.path(SRC_DIR, "wVec2Mat_dVec2Mat.R"))
#source(file.path(SRC_DIR, "make_pca_biplot_v9.R"))


source(file.path(SRC_DIR, "derive_wVecHeatmap_withModulatedBacteria.R"))
source(file.path(SRC_DIR, "./derive_lollipop_withModulatedMetabolites.v9.R"))

# ── 3. Load Data ─────────────────────────────────────────────────────────────
load(file.path(DATA_DIR, "newNAMSnewNAMSinv.rda"))
load(file.path(DATA_DIR, "CHEMnamsKEGGCMPDwithGlycansWithInv.rda"))

load(file.path(DATA_DIR, "newSmatrix18Sept2025YesFilterForLowCurrencyMetabNoDupl.rda"))

indiStringPairs<-paste0("hea27_",paste0("pat",1:22))

fileNameList_result <- setNames(
  file.path(RDATA_DIR,
            paste0("dcvltn_WvecRescaled_Smat18Sept2025_", indiStringPairs, ".rda")),
  indiStringPairs
)

fileNameList_result2 <- setNames(
  file.path(RDATA_DIR,
            paste0("proc_res_WvecRescaled_ReverseB_smat18Sept2025_",
                   indiStringPairs, ".rda")),
  indiStringPairs
)

#fileNameList_result
```

The next two chunks compare the “new” heatmap function — which can
additionally highlight a secondary set of “extras” bacteria — for two
individual trajectories. `chunck1` draws the w-vector heatmap and
highlighted extras for `hea27_pat6`; `chunck2` repeats the same call for
`hea27_pat19`. With the earlier (“old”) heatmap function, the equivalent
extras only become visible once `threshold` is lowered to around `0.5`.

The modulated bacteria for hea27_pat6; drawing the compositional
trajectory (w vectors) for hea27_pat6:

``` r
source(file.path(SRC_DIR, "derive_wVecHeatmap_withModulatedBacteria.v9.R"))

indiOfInterest<-"hea27_pat6"

load(file.path(RDATA_DIR,
            paste0("dcvltn_WvecRescaled_Smat18Sept2025_", indiOfInterest, ".rda"))
)

output <- derive_wVecHeatmap_withModulatedBacteria(
  result = result,
  element_name = indiOfInterest, #"hea27_pat6",
  newNAMS = newNAMS,
  threshold = 3.5,
    add_xtrs_panel = FALSE,
    bottomAnnotationXtras = TRUE,
    xtrs_threshold = 0.1,
    percent_label_min = 1,
    row_height_mm = 4.5,   
    output_pdf = FALSE,
    pdf_width_base = 6,
    pdf_height_base = 8,
    export_distance_table = TRUE,
    output_dir = FIG_DIR,
    top_n = 3
)
```

    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/figuresrelAbu_distanceSummary_allPairs_hea27_pat6.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 3.5 ): 6 

    Top 3 bacteria by distance:
      wHat vs wStart: 411470_Ruminococcus_gnavus, 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus 
      wHat vs wRef: 457424_Bacteroides_fragilis, 411903_Collinsella_aerofaciens, 264199_Streptococcus_thermophilus 
      wRef vs wStart: 411470_Ruminococcus_gnavus, 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus 

``` r
modulated_bacteria <- output$modulated_bacteria

draw(output$heatmap_object)
```

![](sis-wVecHeatmap-lollipop-indi27v9_files/figure-commonmark/chunck1-1.png)

``` r
#draw(output$xtrs_heatmap_object)
```

Repeating the same heatmap call for the second trajectory,
`hea27_pat19`:

``` r
indiOfInterest<-"hea27_pat19"

load(file.path(RDATA_DIR,
            paste0("dcvltn_WvecRescaled_Smat18Sept2025_", indiOfInterest, ".rda"))
)

output <- derive_wVecHeatmap_withModulatedBacteria(
  result = result,
  element_name = indiOfInterest, #now it is "hea27_pat19",
  newNAMS = newNAMS,
  threshold = 3.5,
    add_xtrs_panel = FALSE,
    bottomAnnotationXtras = TRUE,
    xtrs_threshold = 0.1,
    percent_label_min = 1,
    row_height_mm = 4.5,   
    output_pdf = FALSE,
    pdf_width_base = 6,
    pdf_height_base = 8,
    export_distance_table = TRUE,
    output_dir = FIG_DIR,
    top_n = 3
)
```

    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/figuresrelAbu_distanceSummary_allPairs_hea27_pat19.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 3.5 ): 17 

    Top 3 bacteria by distance:
      wHat vs wStart: 411477_Parabacteroides_merdae, 1203611_Alistipes_onderdonkii, 411476_Bacteroides_ovatus 
      wHat vs wRef: 349741_Akkermansia_muciniphila, 411476_Bacteroides_ovatus, 861450_Anaeroglobus_geminatus 
      wRef vs wStart: 411477_Parabacteroides_merdae, 349741_Akkermansia_muciniphila, 411476_Bacteroides_ovatus 

``` r
modulated_bacteria <- output$modulated_bacteria

draw(output$heatmap_object)
```

![](sis-wVecHeatmap-lollipop-indi27v9_files/figure-commonmark/chunck2-1.png)

``` r
#draw(output$xtrs_heatmap_object)
```

The next two chunks mirror this at the metabolome level: `chunck3` draws
the lollipop plot of modulated metabolites for `hea27_pat6`, and
`chunck4` repeats it for `hea27_pat19`. Each chunk loads `result` and
`result2` into separate environments (so their contents don’t clash with
objects of the same name elsewhere in the document) before passing them
to `derive_lollipop_withModulatedMetabolites`.

``` r
output_pdf = TRUE
pdf_width_base = 4
pdf_height_base = 6
threshold = 3.5
output_dir = FIG_DIR

indiOfInterest<-"hea27_pat6"

# Create environments to load into
    load_env_result <- new.env()
    load_env_result2 <- new.env()
    
    # Load result file
    load(file.path(RDATA_DIR,
            paste0("dcvltn_WvecRescaled_Smat18Sept2025_", indiOfInterest, ".rda")), envir = load_env_result)
    
    # Load result2 file
    load(file.path(RDATA_DIR,
            paste0("proc_res_WvecRescaled_ReverseB_smat18Sept2025_", indiOfInterest, ".rda")), envir = load_env_result2)
    
    # Check if required objects exist
    if (!exists("result", envir = load_env_result)) {
      warning("Object 'result' not found in file for element ", ele)
      message("  Objects found in result file: ", paste(ls(load_env_result), collapse = ", "))
      next
    }
    
    if (!exists("result2", envir = load_env_result2)) {
      warning("Object 'result2' not found in file for element ", ele)
      message("  Objects found in result2 file: ", paste(ls(load_env_result2), collapse = ", "))
      next
    }
    
    message("  Running lollipop function...")


result_ele <- derive_lollipop_withModulatedMetabolites(
        result = load_env_result$result,
        result2 = load_env_result2$result2,
        element_name = indiOfInterest,
        chemNAMS = CHEMnamsKEGGCMPD,
        chemNAMSinv = CHEMnamsKEGGCMPDinv,
        threshold = threshold,
        output_pdf = output_pdf,
        pdf_width_base = pdf_width_base,
        pdf_height_base = pdf_height_base,
        output_dir= output_dir
      )

plot(result_ele$gp)
```

![](sis-wVecHeatmap-lollipop-indi27v9_files/figure-commonmark/chunck3-1.png)

The lollipop for individual sample hea27_pat19.

``` r
output_pdf = TRUE
pdf_width_base = 4
pdf_height_base = 6
threshold = 3.5

indiOfInterest<-"hea27_pat19"

# Create environments to load into
    load_env_result <- new.env()
    load_env_result2 <- new.env()
    
    # Load result file
    load(file.path(RDATA_DIR,
            paste0("dcvltn_WvecRescaled_Smat18Sept2025_", indiOfInterest, ".rda")), envir = load_env_result)
    
    # Load result2 file
    load(file.path(RDATA_DIR,
            paste0("proc_res_WvecRescaled_ReverseB_smat18Sept2025_", indiOfInterest, ".rda")), envir = load_env_result2)
    
    # Check if required objects exist
    if (!exists("result", envir = load_env_result)) {
      warning("Object 'result' not found in file for element ", ele)
      message("  Objects found in result file: ", paste(ls(load_env_result), collapse = ", "))
      next
    }
    
    if (!exists("result2", envir = load_env_result2)) {
      warning("Object 'result2' not found in file for element ", ele)
      message("  Objects found in result2 file: ", paste(ls(load_env_result2), collapse = ", "))
      next
    }
    
    message("  Running lollipop function...")


result_ele <- derive_lollipop_withModulatedMetabolites(
        result = load_env_result$result,
        result2 = load_env_result2$result2,
        element_name = indiOfInterest,
        chemNAMS = CHEMnamsKEGGCMPD,
        chemNAMSinv = CHEMnamsKEGGCMPDinv,
        threshold = threshold,
        output_pdf = output_pdf,
        pdf_width_base = pdf_width_base,
        pdf_height_base = pdf_height_base,
        output_dir= FIG_DIR
      )

plot(result_ele$gp)
```

![](sis-wVecHeatmap-lollipop-indi27v9_files/figure-commonmark/chunck4-1.png)

`chunck5` batches the heatmap-based distance-summary export across all
22 `hea27_patY` pairs (step 1.A), then CLR-transforms every exported
table and derives the per-pair effectiveness/efficiency metrics (step
1.B). Step 1.A is handled by `batch_derive_wVecHeatmaps`, which adds the
same per-pair error isolation as `batch_derive_lollipops` — a single
malformed pair is reported and skipped rather than killing the whole
22-pair loop. Its output directory is deliberately kept flat
(`RAW_FOLDER`, no per-pair subfolder), since step 1.B re-reads every
`relAbu_distanceSummary_allPairs_*.csv` from that same directory with a
non-recursive `list.files()` call.

``` r
source(file.path(SRC_DIR, "batch_derive_wVecHeatmaps.v1.R"))

indiStringPairs<-paste0('hea27_',paste0('pat',1:22))

fileNameList_result <- setNames(
  file.path(RDATA_DIR,
            paste0("dcvltn_WvecRescaled_Smat18Sept2025_", indiStringPairs, ".rda")),
  indiStringPairs
)

fileNameList_result2 <- setNames(
  file.path(RDATA_DIR,
            paste0("proc_res_WvecRescaled_ReverseB_smat18Sept2025_",
                   indiStringPairs, ".rda")),
  indiStringPairs
)


# =============================================================================
# STEP 1.A — Build per-individual raw trajectory CSVs
# =============================================================================
# FIX 4: RAW_FOLDER already defined in chunk0_setup 
dir.create(RAW_FOLDER, showWarnings = FALSE, recursive = TRUE)

# FIX: previously an inline for loop with no error handling -- a single
# malformed pair (e.g. the same class of NA/unmatched-name issue fixed in
# derive_lollipop_withModulatedMetabolites) could kill the whole loop and
# lose every other pair's already-completed output. Refactored into
# batch_derive_wVecHeatmaps(), which isolates per-pair errors the same way
# batch_derive_lollipops() does. output_dir stays flat (RAW_FOLDER, no
# per-pair subfolder) since step 1.B below needs every pair's CSV
# discoverable by a single non-recursive list.files() call.
heatmap_batch_results <- batch_derive_wVecHeatmaps(
  element_names          = names(fileNameList_result),
  file_paths_result      = fileNameList_result,
  newNAMS                = newNAMS,
  threshold              = 0.5,
  output_pdf             = TRUE,
  export_distance_table  = TRUE,
  output_dir             = RAW_FOLDER,
  top_n                  = 3
)
```

    Heatmap saved: 
    Number of modulated bacteria: 30 
    Number of xtrs rows appended at bottom: 3 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distancesrelAbu_distanceSummary_allPairs_hea27_pat1.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 30 

    Top 3 bacteria by distance:
      wHat vs wStart: 411477_Parabacteroides_merdae, 411479_Bacteroides_uniformis, 679935_Alistipes_finegoldii 
      wHat vs wRef: 483216_Bacteroides_eggerthii, 411476_Bacteroides_ovatus, 679935_Alistipes_finegoldii 
      wRef vs wStart: 411477_Parabacteroides_merdae, 483216_Bacteroides_eggerthii, 411476_Bacteroides_ovatus 
      [hea27_pat1] OK -- 30 modulated bacteria found.

    Heatmap saved: 
    Number of modulated bacteria: 48 
    Number of xtrs rows appended at bottom: 5 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distancesrelAbu_distanceSummary_allPairs_hea27_pat2.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 48 

    Top 3 bacteria by distance:
      wHat vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 411462_Dorea_longicatena 
      wHat vs wRef: 997352_Prevotella_nigrescens, 411476_Bacteroides_ovatus, 457424_Bacteroides_fragilis 
      wRef vs wStart: 411477_Parabacteroides_merdae, 997352_Prevotella_nigrescens, 411476_Bacteroides_ovatus 
      [hea27_pat2] OK -- 48 modulated bacteria found.

    Heatmap saved: 
    Number of modulated bacteria: 54 
    Number of xtrs rows appended at bottom: 10 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distancesrelAbu_distanceSummary_allPairs_hea27_pat3.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 54 

    Top 3 bacteria by distance:
      wHat vs wStart: 411477_Parabacteroides_merdae, 1203611_Alistipes_onderdonkii, 537011_Prevotella_copri 
      wHat vs wRef: 411476_Bacteroides_ovatus, 1203611_Alistipes_onderdonkii, 349741_Akkermansia_muciniphila 
      wRef vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 349741_Akkermansia_muciniphila 
      [hea27_pat3] OK -- 54 modulated bacteria found.

    Heatmap saved: 
    Number of modulated bacteria: 51 
    Number of xtrs rows appended at bottom: 6 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distancesrelAbu_distanceSummary_allPairs_hea27_pat4.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 51 

    Top 3 bacteria by distance:
      wHat vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 411479_Bacteroides_uniformis 
      wHat vs wRef: 742726_Barnesiella_intestinihominis, 411477_Parabacteroides_merdae, 445970_Alistipes_putredinis 
      wRef vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 742726_Barnesiella_intestinihominis 
      [hea27_pat4] OK -- 51 modulated bacteria found.

    Heatmap saved: 
    Number of modulated bacteria: 48 
    Number of xtrs rows appended at bottom: 6 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distancesrelAbu_distanceSummary_allPairs_hea27_pat5.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 48 

    Top 3 bacteria by distance:
      wHat vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 657322_Faecalibacterium_prausnitzii 
      wHat vs wRef: 349741_Akkermansia_muciniphila, 515620_Eubacterium_eligens, 411476_Bacteroides_ovatus 
      wRef vs wStart: 411477_Parabacteroides_merdae, 349741_Akkermansia_muciniphila, 411476_Bacteroides_ovatus 
      [hea27_pat5] OK -- 48 modulated bacteria found.

    Heatmap saved: 
    Number of modulated bacteria: 37 
    Number of xtrs rows appended at bottom: 5 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distancesrelAbu_distanceSummary_allPairs_hea27_pat6.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 37 

    Top 3 bacteria by distance:
      wHat vs wStart: 411470_Ruminococcus_gnavus, 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus 
      wHat vs wRef: 457424_Bacteroides_fragilis, 411903_Collinsella_aerofaciens, 264199_Streptococcus_thermophilus 
      wRef vs wStart: 411470_Ruminococcus_gnavus, 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus 
      [hea27_pat6] OK -- 37 modulated bacteria found.

    Heatmap saved: 
    Number of modulated bacteria: 39 
    Number of xtrs rows appended at bottom: 7 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distancesrelAbu_distanceSummary_allPairs_hea27_pat7.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 39 

    Top 3 bacteria by distance:
      wHat vs wStart: 411477_Parabacteroides_merdae, 657322_Faecalibacterium_prausnitzii, 411476_Bacteroides_ovatus 
      wHat vs wRef: 483217_Bacteroides_dorei, 411477_Parabacteroides_merdae, 411903_Collinsella_aerofaciens 
      wRef vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 657322_Faecalibacterium_prausnitzii 
      [hea27_pat7] OK -- 39 modulated bacteria found.

    Heatmap saved: 
    Number of modulated bacteria: 38 
    Number of xtrs rows appended at bottom: 6 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distancesrelAbu_distanceSummary_allPairs_hea27_pat8.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 38 

    Top 3 bacteria by distance:
      wHat vs wStart: 411477_Parabacteroides_merdae, 411479_Bacteroides_uniformis, 411476_Bacteroides_ovatus 
      wHat vs wRef: 435590_Bacteroides_vulgatus, 428128_Eubacterium_siraeum, 411477_Parabacteroides_merdae 
      wRef vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 411479_Bacteroides_uniformis 
      [hea27_pat8] OK -- 38 modulated bacteria found.

    Heatmap saved: 
    Number of modulated bacteria: 47 
    Number of xtrs rows appended at bottom: 6 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distancesrelAbu_distanceSummary_allPairs_hea27_pat9.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 47 

    Top 3 bacteria by distance:
      wHat vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 657322_Faecalibacterium_prausnitzii 
      wHat vs wRef: 657321_Ruminococcus_bromii, 471875_Ruminococcus_lactaris, 742726_Barnesiella_intestinihominis 
      wRef vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 657322_Faecalibacterium_prausnitzii 
      [hea27_pat9] OK -- 47 modulated bacteria found.

    Heatmap saved: 
    Number of modulated bacteria: 40 
    Number of xtrs rows appended at bottom: 6 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distancesrelAbu_distanceSummary_allPairs_hea27_pat10.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 40 

    Top 3 bacteria by distance:
      wHat vs wStart: 411477_Parabacteroides_merdae, 657317_Eubacterium_rectale, 411476_Bacteroides_ovatus 
      wHat vs wRef: 367928_Bifidobacterium_adolescentis, 537937_Bifidobacterium_longum, 657321_Ruminococcus_bromii 
      wRef vs wStart: 411477_Parabacteroides_merdae, 657317_Eubacterium_rectale, 411476_Bacteroides_ovatus 
      [hea27_pat10] OK -- 40 modulated bacteria found.

    Heatmap saved: 
    Number of modulated bacteria: 46 
    Number of xtrs rows appended at bottom: 8 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distancesrelAbu_distanceSummary_allPairs_hea27_pat11.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 46 

    Top 3 bacteria by distance:
      wHat vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 657322_Faecalibacterium_prausnitzii 
      wHat vs wRef: 349741_Akkermansia_muciniphila, 445970_Alistipes_putredinis, 1203611_Alistipes_onderdonkii 
      wRef vs wStart: 411477_Parabacteroides_merdae, 349741_Akkermansia_muciniphila, 411476_Bacteroides_ovatus 
      [hea27_pat11] OK -- 46 modulated bacteria found.

    Heatmap saved: 
    Number of modulated bacteria: 52 
    Number of xtrs rows appended at bottom: 5 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distancesrelAbu_distanceSummary_allPairs_hea27_pat12.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 52 

    Top 3 bacteria by distance:
      wHat vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 411470_Ruminococcus_gnavus 
      wHat vs wRef: 658086_Lachnospiraceae_bacterium_3_1_57FAA_CT1, 657321_Ruminococcus_bromii, 483216_Bacteroides_eggerthii 
      wRef vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 658086_Lachnospiraceae_bacterium_3_1_57FAA_CT1 
      [hea27_pat12] OK -- 52 modulated bacteria found.

    Heatmap saved: 
    Number of modulated bacteria: 36 
    Number of xtrs rows appended at bottom: 4 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distancesrelAbu_distanceSummary_allPairs_hea27_pat13.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 36 

    Top 3 bacteria by distance:
      wHat vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 657322_Faecalibacterium_prausnitzii 
      wHat vs wRef: 428128_Eubacterium_siraeum, 536231_Roseburia_intestinalis, 411463_Eubacterium_ventriosum 
      wRef vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 428128_Eubacterium_siraeum 
      [hea27_pat13] OK -- 36 modulated bacteria found.

    Heatmap saved: 
    Number of modulated bacteria: 42 
    Number of xtrs rows appended at bottom: 9 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distancesrelAbu_distanceSummary_allPairs_hea27_pat14.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 42 

    Top 3 bacteria by distance:
      wHat vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 1203611_Alistipes_onderdonkii 
      wHat vs wRef: 1122976_Porphyromonas_uenonis, 411477_Parabacteroides_merdae, 483217_Bacteroides_dorei 
      wRef vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 1122976_Porphyromonas_uenonis 
      [hea27_pat14] OK -- 42 modulated bacteria found.

    Heatmap saved: 
    Number of modulated bacteria: 39 
    Number of xtrs rows appended at bottom: 5 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distancesrelAbu_distanceSummary_allPairs_hea27_pat15.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 39 

    Top 3 bacteria by distance:
      wHat vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 1123263_Solobacterium_moorei 
      wHat vs wRef: 511680_Butyrivibrio_crossotus, 428128_Eubacterium_siraeum, 626939_Phascolarctobacterium_succinatutens 
      wRef vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 511680_Butyrivibrio_crossotus 
      [hea27_pat15] OK -- 39 modulated bacteria found.

    Heatmap saved: 
    Number of modulated bacteria: 42 
    Number of xtrs rows appended at bottom: 8 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distancesrelAbu_distanceSummary_allPairs_hea27_pat16.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 42 

    Top 3 bacteria by distance:
      wHat vs wStart: 411477_Parabacteroides_merdae, 657322_Faecalibacterium_prausnitzii, 411476_Bacteroides_ovatus 
      wHat vs wRef: 192222_Campylobacter_jejuni, 451640_Catenibacterium_mitsuokai, 411477_Parabacteroides_merdae 
      wRef vs wStart: 411477_Parabacteroides_merdae, 657322_Faecalibacterium_prausnitzii, 411476_Bacteroides_ovatus 
      [hea27_pat16] OK -- 42 modulated bacteria found.

    Heatmap saved: 
    Number of modulated bacteria: 45 
    Number of xtrs rows appended at bottom: 6 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distancesrelAbu_distanceSummary_allPairs_hea27_pat17.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 45 

    Top 3 bacteria by distance:
      wHat vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 657322_Faecalibacterium_prausnitzii 
      wHat vs wRef: 751585_Coprococcus_sp_ART55_1, 483217_Bacteroides_dorei, 411477_Parabacteroides_merdae 
      wRef vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 751585_Coprococcus_sp_ART55_1 
      [hea27_pat17] OK -- 45 modulated bacteria found.

    Heatmap saved: 
    Number of modulated bacteria: 39 
    Number of xtrs rows appended at bottom: 9 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distancesrelAbu_distanceSummary_allPairs_hea27_pat18.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 39 

    Top 3 bacteria by distance:
      wHat vs wStart: 657322_Faecalibacterium_prausnitzii, 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus 
      wHat vs wRef: 367928_Bifidobacterium_adolescentis, 537937_Bifidobacterium_longum, 626939_Phascolarctobacterium_succinatutens 
      wRef vs wStart: 657322_Faecalibacterium_prausnitzii, 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus 
      [hea27_pat18] OK -- 39 modulated bacteria found.

    Heatmap saved: 
    Number of modulated bacteria: 35 
    Number of xtrs rows appended at bottom: 7 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distancesrelAbu_distanceSummary_allPairs_hea27_pat19.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 35 

    Top 3 bacteria by distance:
      wHat vs wStart: 411477_Parabacteroides_merdae, 1203611_Alistipes_onderdonkii, 411476_Bacteroides_ovatus 
      wHat vs wRef: 349741_Akkermansia_muciniphila, 411476_Bacteroides_ovatus, 861450_Anaeroglobus_geminatus 
      wRef vs wStart: 411477_Parabacteroides_merdae, 349741_Akkermansia_muciniphila, 411476_Bacteroides_ovatus 
      [hea27_pat19] OK -- 35 modulated bacteria found.

    Heatmap saved: 
    Number of modulated bacteria: 43 
    Number of xtrs rows appended at bottom: 6 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distancesrelAbu_distanceSummary_allPairs_hea27_pat20.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 43 

    Top 3 bacteria by distance:
      wHat vs wStart: 411477_Parabacteroides_merdae, 657322_Faecalibacterium_prausnitzii, 411476_Bacteroides_ovatus 
      wHat vs wRef: 349741_Akkermansia_muciniphila, 1203611_Alistipes_onderdonkii, 411477_Parabacteroides_merdae 
      wRef vs wStart: 411477_Parabacteroides_merdae, 657322_Faecalibacterium_prausnitzii, 411476_Bacteroides_ovatus 
      [hea27_pat20] OK -- 43 modulated bacteria found.

    Heatmap saved: 
    Number of modulated bacteria: 47 
    Number of xtrs rows appended at bottom: 10 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distancesrelAbu_distanceSummary_allPairs_hea27_pat21.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 47 

    Top 3 bacteria by distance:
      wHat vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 657322_Faecalibacterium_prausnitzii 
      wHat vs wRef: 367928_Bifidobacterium_adolescentis, 445970_Alistipes_putredinis, 879243_Porphyromonas_asaccharolytica 
      wRef vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 367928_Bifidobacterium_adolescentis 
      [hea27_pat21] OK -- 47 modulated bacteria found.

    Heatmap saved: 
    Number of modulated bacteria: 51 
    Number of xtrs rows appended at bottom: 8 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distancesrelAbu_distanceSummary_allPairs_hea27_pat22.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 0.5 ): 51 

    Top 3 bacteria by distance:
      wHat vs wStart: 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus, 537937_Bifidobacterium_longum 
      wHat vs wRef: 657321_Ruminococcus_bromii, 367928_Bifidobacterium_adolescentis, 445970_Alistipes_putredinis 
      wRef vs wStart: 411477_Parabacteroides_merdae, 657321_Ruminococcus_bromii, 411476_Bacteroides_ovatus 
      [hea27_pat22] OK -- 51 modulated bacteria found.

``` r
# =============================================================================
# STEP 1.B — CLR transformation of raw trajectory CSVs
# =============================================================================


dir.create(CLR_FOLDER, showWarnings = FALSE, recursive = TRUE)

files <- list.files(
  path       = RAW_FOLDER,
  pattern    = "relAbu_distanceSummary_allPairs_.*\\.csv",
  full.names = TRUE
)

# Build global bacteria set
all_bacteria <- c()
for (f in files) {
  df           <- read.csv(f, stringsAsFactors = FALSE)
  all_bacteria <- union(all_bacteria, df$bacteria)
}
all_bacteria <- sort(all_bacteria)
cat("Total bacteria across cohort:", length(all_bacteria), "\n")
```

    Total bacteria across cohort: 317 

``` r
# Cohort-level pseudocount
all_nonzero_vals <- c()
for (f in files) {
  df       <- read.csv(f, stringsAsFactors = FALSE)
  obs_vals <- c(df$wStart, df$wRef)
  obs_vals <- obs_vals[obs_vals > 0]
  all_nonzero_vals <- c(all_nonzero_vals, obs_vals)
}
cohort_min  <- min(all_nonzero_vals)
pseudocount <- min(cohort_min / 10, 1e-6)
cat("Cohort minimum non-zero value:", cohort_min, "\n")
```

    Cohort minimum non-zero value: 0.001008226 

``` r
cat("Pseudocount used for zero replacement:", pseudocount, "\n")
```

    Pseudocount used for zero replacement: 1e-06 

``` r
# ── Helper functions ─────────────────────────────────────────────────────────
aitchison_distance <- function(clr1, clr2) sqrt(sum((clr1 - clr2)^2))

safe_transform <- function(comp_vector, comp_name = "unknown", pc = pseudocount) {
  comp_vector[comp_vector < 0] <- 0
  if (sum(comp_vector) == 0) {
    cat("    Warning:", comp_name, "is all zeros, using uniform distribution\n")
    comp_vector <- rep(1, length(comp_vector))
  }
  comp_vector[comp_vector == 0] <- pc
  comp_closed <- comp_vector / sum(comp_vector)
  if (any(comp_closed <= 0)) stop(paste("Cannot proceed with log transformation:", comp_name))
  log_comp <- log(comp_closed)
  if (any(is.nan(log_comp)) || any(is.infinite(log_comp)))
    stop(paste("Log transformation failed:", comp_name))
  clr_comp <- log_comp - mean(log_comp)
  as.vector(clr_comp)
}

safe_transform_estimated <- function(comp_vector, comp_name = "wHat", pc = pseudocount) {
  comp_vector[comp_vector < 0] <- 0
  if (sum(comp_vector) == 0) {
    cat("    Warning:", comp_name, "is all zeros, using uniform distribution\n")
    comp_vector <- rep(1, length(comp_vector))
  }
  comp_vector[comp_vector < pc] <- pc
  comp_closed <- comp_vector / sum(comp_vector)
  if (any(comp_closed <= 0)) stop(paste("Cannot proceed with log transformation:", comp_name))
  log_comp <- log(comp_closed)
  if (any(is.nan(log_comp)) || any(is.infinite(log_comp)))
    stop(paste("Log transformation failed:", comp_name))
  clr_comp <- log_comp - mean(log_comp)
  as.vector(clr_comp)
}

process_individual <- function(file_path, bacteria_universe, pc = pseudocount) {
  df <- read.csv(file_path, stringsAsFactors = FALSE)
  individual_id <- gsub(
    "relAbu_distanceSummary_allPairs_|\\.csv", "",
    basename(file_path)
  )
  wStart <- rep(0, length(bacteria_universe)); names(wStart) <- bacteria_universe
  wHat   <- rep(0, length(bacteria_universe)); names(wHat)   <- bacteria_universe
  wRef   <- rep(0, length(bacteria_universe)); names(wRef)   <- bacteria_universe

  match_idx        <- match(df$bacteria, bacteria_universe)
  wStart[match_idx] <- df$wStart
  wHat[match_idx]   <- df$wHat
  wRef[match_idx]   <- df$wRef

  wStart_clr <- safe_transform(wStart,          "wStart", pc)
  wRef_clr   <- safe_transform(wRef,            "wRef",   pc)
  wHat_clr   <- safe_transform_estimated(wHat,  "wHat",   pc)

  dist_wHat_wStart <- aitchison_distance(wHat_clr, wStart_clr)
  dist_wHat_wRef   <- aitchison_distance(wHat_clr, wRef_clr)
  dist_wRef_wStart <- aitchison_distance(wRef_clr, wStart_clr)

  E_micro   <- 1 - (dist_wHat_wRef   / dist_wRef_wStart)
  eta_micro <-      dist_wRef_wStart  / dist_wHat_wStart
  if (!is.finite(E_micro))   E_micro   <- NA
  if (!is.finite(eta_micro)) eta_micro <- NA

  feature_names <- c(paste0("Start_", bacteria_universe),
                     paste0("Hat_",   bacteria_universe),
                     paste0("Ref_",   bacteria_universe))
  final_vector  <- c(wStart_clr, wHat_clr, wRef_clr)

  output_df <- data.frame(
    individual                 = individual_id,
    E_micro                    = E_micro,
    eta_micro                  = eta_micro,
    aitchison_dist_wHat_wStart = dist_wHat_wStart,
    aitchison_dist_wHat_wRef   = dist_wHat_wRef,
    aitchison_dist_wRef_wStart = dist_wRef_wStart,
    t(final_vector)
  )
  colnames(output_df)[-(1:6)] <- feature_names
  output_df
}

# Process all individuals
for (f in files) {
  cat("Processing:", f, "\n")
  individual_id <- gsub(
    "relAbu_distanceSummary_allPairs_|\\.csv", "",
    basename(f)
  )
  processed_df <- process_individual(f, all_bacteria)
  output_file  <- file.path(
    CLR_FOLDER,
    paste0("clr_transformed_zerosRplcmnt_", individual_id, ".csv")
  )
  write.csv(processed_df, output_file, row.names = FALSE)
  cat("  → Saved:", output_file, "\n")
  cat("     E_micro   (effectiveness):", round(processed_df$E_micro,   4), "\n")
  cat("     eta_micro (efficiency)    :", round(processed_df$eta_micro, 4), "\n")
}
```

    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat1.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat1.csv 
         E_micro   (effectiveness): 0.0154 
         eta_micro (efficiency)    : 1.5081 
    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat10.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat10.csv 
         E_micro   (effectiveness): -0.0358 
         eta_micro (efficiency)    : 1.4452 
    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat11.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat11.csv 
         E_micro   (effectiveness): -0.0552 
         eta_micro (efficiency)    : 1.3724 
    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat12.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat12.csv 
         E_micro   (effectiveness): -0.0685 
         eta_micro (efficiency)    : 1.8253 
    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat13.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat13.csv 
         E_micro   (effectiveness): -0.0279 
         eta_micro (efficiency)    : 1.3655 
    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat14.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat14.csv 
         E_micro   (effectiveness): -0.1388 
         eta_micro (efficiency)    : 1.2564 
    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat15.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat15.csv 
         E_micro   (effectiveness): -0.002 
         eta_micro (efficiency)    : 1.5053 
    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat16.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat16.csv 
         E_micro   (effectiveness): -0.06 
         eta_micro (efficiency)    : 1.5686 
    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat17.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat17.csv 
         E_micro   (effectiveness): -0.0339 
         eta_micro (efficiency)    : 1.4374 
    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat18.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat18.csv 
         E_micro   (effectiveness): -0.0293 
         eta_micro (efficiency)    : 1.3392 
    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat19.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat19.csv 
         E_micro   (effectiveness): -0.039 
         eta_micro (efficiency)    : 1.1798 
    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat2.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat2.csv 
         E_micro   (effectiveness): -0.0641 
         eta_micro (efficiency)    : 1.5734 
    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat20.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat20.csv 
         E_micro   (effectiveness): -0.025 
         eta_micro (efficiency)    : 1.4823 
    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat21.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat21.csv 
         E_micro   (effectiveness): -0.1087 
         eta_micro (efficiency)    : 1.4191 
    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat22.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat22.csv 
         E_micro   (effectiveness): -0.059 
         eta_micro (efficiency)    : 1.3647 
    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat3.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat3.csv 
         E_micro   (effectiveness): -0.038 
         eta_micro (efficiency)    : 1.551 
    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat4.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat4.csv 
         E_micro   (effectiveness): -0.0438 
         eta_micro (efficiency)    : 1.7221 
    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat5.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat5.csv 
         E_micro   (effectiveness): -0.0323 
         eta_micro (efficiency)    : 1.5414 
    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat6.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat6.csv 
         E_micro   (effectiveness): -0.009 
         eta_micro (efficiency)    : 1.7418 
    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat7.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat7.csv 
         E_micro   (effectiveness): -0.0572 
         eta_micro (efficiency)    : 1.4238 
    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat8.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat8.csv 
         E_micro   (effectiveness): -0.0632 
         eta_micro (efficiency)    : 1.4152 
    Processing: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_raw_relAbu_3distances/relAbu_distanceSummary_allPairs_hea27_pat9.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/data/sis_clr_transf_relAbu_5distances/clr_transformed_zerosRplcmnt_hea27_pat9.csv 
         E_micro   (effectiveness): -0.0437 
         eta_micro (efficiency)    : 1.6221 

``` r
cat("\nAll files processed successfully!\n")
```


    All files processed successfully!

``` r
# =============================================================================
# chunck1 — Data preparation for wVec heatmaps and other workflows (traj HM)
# Depends on: chunk0_setup.R (conflicted, libraries, path constants)
# Produces:
#   RAW_FOLDER/  relAbu_distanceSummary_allPairs_<id>.csv  (one per patient pair)
#   CLR_FOLDER/  clr_transformed_zerosRplcmnt_<id>.csv     (one per patient pair)
#   pdf files with wVec heatmaps in root project dir       (one per patient pair)
# =============================================================================
```

`chunck6` batches the lollipop plot across the same 22 pairs using
`batch_derive_lollipops`, which now creates one real subfolder per pair
under `DATA_DIR/lollipop_result/` (e.g.
`DATA_DIR/lollipop_result/hea27_pat6/`) and passes that path down
explicitly to `derive_lollipop_withModulatedMetabolites`, rather than
relying on a working-directory side effect (see Assumptions and
Methodological decisions below for the fix history). `lollipop_result`
is deliberately a sibling of `RAW_FOLDER`/`CLR_FOLDER`, not nested
inside either — it holds a distinct kind of output (metabolome-level
lollipop diagnostics) from the microbiome-level distance CSVs those two
folders hold.

``` r
#old ```{r chunck6,echo=TRUE, eval=TRUE, fig.width=3.5, fig.height=8,output=TRUE} 
# Your ggplot / plot code here
source(file.path(SRC_DIR, "derive_lollipop_withModulatedMetabolites.v9.R"))
source(file.path(SRC_DIR, "batch_derive_lollipops.v6.R"))

batch_results <- batch_derive_lollipops(
  element_names = indiStringPairs,
  file_paths_result = fileNameList_result,
  file_paths_result2 = fileNameList_result2,
  chemNAMS = CHEMnamsKEGGCMPD,
  chemNAMSinv = CHEMnamsKEGGCMPDinv,
  threshold = 3.5,
  output_pdf = TRUE,
  output_dir = DATA_DIR
)
```


    *** ERROR processing element: hea27_pat14 ***
    Message: row names contain missing values 
    Relevant call stack:
      batch_derive_lollipops(element_names = indiStringPairs, file_paths_result = fileNameList_result,      file_paths_result2 = fileNameList_result2, chemNAMS = CHEMnamsKEGGCMPD,      chemNAMSinv = CHEMnamsKEGGCMPDinv, threshold = 3.5, output_pdf = TRUE,      output_dir = DATA_DIR) 
      tryCatch({     result_ele <- derive_lollipop_withModulatedMetabolites(result = load_env_result$result,          result2 = load_env_result2$result2, element_name = ele,          chemNAMS = chemNAMS, chemNAMSinv = chemNAMSinv, threshold = threshold,          output_pdf = output_pdf, pdf_width_base = pdf_width_base,          pdf_height_base = pdf_height_base, output_dir = element_dir)     results_list[[ele]] <- result_ele     top3_list[[ele]] <- result_ele$top3     if (length(result_ele$modulated_metabolites) > 0) {         modulated_list[[ele]] <- data.frame(element = ele, kegg_id = result_ele$modulated_metabolites,              metabolite_name = result_ele$modulated_names, stringsAsFactors = FALSE)     }     message("✓ Successfully processed ", ele) }, error = function(e) {     cat("\n*** ERROR processing element:", ele, "***\n")     cat("Message:", conditionMessage(e), "\n")     calls <- sys.calls()     call_strs <- vapply(calls, function(cl) paste(deparse(cl),          collapse = " "), character(1))     relevant <- grep("derive_lollipop_withModulatedMetabolites|batch_derive_lollipops",          call_strs)     if (length(relevant) > 0) {         cat("Relevant call stack:\n")         for (cs in call_strs[relevant]) cat(" ", cs, "\n")     }     else {         cat("(No batch_derive_lollipops/derive_lollipop_withModulatedMetabolites frames found in the call stack.)\n")     }     cat("\n") }) 


    *** ERROR processing element: hea27_pat15 ***
    Message: row names contain missing values 
    Relevant call stack:
      batch_derive_lollipops(element_names = indiStringPairs, file_paths_result = fileNameList_result,      file_paths_result2 = fileNameList_result2, chemNAMS = CHEMnamsKEGGCMPD,      chemNAMSinv = CHEMnamsKEGGCMPDinv, threshold = 3.5, output_pdf = TRUE,      output_dir = DATA_DIR) 
      tryCatch({     result_ele <- derive_lollipop_withModulatedMetabolites(result = load_env_result$result,          result2 = load_env_result2$result2, element_name = ele,          chemNAMS = chemNAMS, chemNAMSinv = chemNAMSinv, threshold = threshold,          output_pdf = output_pdf, pdf_width_base = pdf_width_base,          pdf_height_base = pdf_height_base, output_dir = element_dir)     results_list[[ele]] <- result_ele     top3_list[[ele]] <- result_ele$top3     if (length(result_ele$modulated_metabolites) > 0) {         modulated_list[[ele]] <- data.frame(element = ele, kegg_id = result_ele$modulated_metabolites,              metabolite_name = result_ele$modulated_names, stringsAsFactors = FALSE)     }     message("✓ Successfully processed ", ele) }, error = function(e) {     cat("\n*** ERROR processing element:", ele, "***\n")     cat("Message:", conditionMessage(e), "\n")     calls <- sys.calls()     call_strs <- vapply(calls, function(cl) paste(deparse(cl),          collapse = " "), character(1))     relevant <- grep("derive_lollipop_withModulatedMetabolites|batch_derive_lollipops",          call_strs)     if (length(relevant) > 0) {         cat("Relevant call stack:\n")         for (cs in call_strs[relevant]) cat(" ", cs, "\n")     }     else {         cat("(No batch_derive_lollipops/derive_lollipop_withModulatedMetabolites frames found in the call stack.)\n")     }     cat("\n") }) 

The following chunks are reserved for future analysis and are not yet
implemented.

``` r
# Reserved for future analysis — not yet implemented.
```

``` r
# Reserved for future analysis — not yet implemented.
```

``` r
#draw(output$heatmap_object)

#draw(output$heatmap_object)
```

# Interpretation

Each pair’s outputs should be read on two levels:

- **Computationally**, the heatmap rows are bacteria whose w-vector
  values change by more than `threshold` between `wStart`, `wHat`, and
  `wRef`; the “extras” annotation adds a secondary, typically
  lower-threshold set of noteworthy bacteria alongside them. The
  lollipop plot shows the analogous picture at the metabolite level —
  stick length and colour indicate the direction and magnitude of the
  shift for each modulated KEGG module. `E_micro` and `eta_micro`
  summarise the same trajectory using the *full* CLR feature space (not
  just the two or three dimensions a heatmap or lollipop can show at
  once): `E_micro` close to `1` means the predicted community landed
  close to its target relative to how far it started; `eta_micro` far
  from `1` flags pairs where the deconvolution had to travel notably
  more, or less, than the direct healthy-to-reference distance to get
  there.
- **Biologically**, comparing the heatmap and lollipop for `hea27_pat6`
  versus `hea27_pat19` shows which specific taxa and metabolites the
  deconvolution algorithm predicts as most changed en route to each CRC
  target. Looking at `E_micro`/`eta_micro` across all 22 pairs (via the
  CLR-transformed CSVs from chunck5) turns this from a per-pair visual
  impression into a comparable, cohort-wide summary of how reliably and
  how efficiently the algorithm approaches its selected reference for
  each candidate patient.

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-argelaguet2018" class="csl-entry">

<span class="nocase">Argelaguet, Ricard et al.</span> 2018. “Multi-Omics
Factor Analysis.” *Molecular Systems Biology* 14 (8): e8124.

</div>

</div>
