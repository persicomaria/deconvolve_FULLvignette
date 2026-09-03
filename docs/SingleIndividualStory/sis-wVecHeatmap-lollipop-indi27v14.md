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
>
> A third, exploratory thread (chunck7–chunck9) drills into two
> individual pairs (`hea27_pat6`, `hea27_pat19`) in more depth: it
> decomposes each metabolite’s shift into per-taxon contributions
> (`compute_taxon_contributions`, `compute_contribution_metrics`),
> isolates the contributions coming specifically from “Extra” bacteria —
> taxa absent from both the healthy start and the CRC reference, but
> present in the predicted community — and flags the specific
> taxon/metabolite combinations where an Extra plausibly drove most of
> the trajectory’s movement toward the reference
> (`get_emergent_metabolites`).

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

    RDA2["result2<br/>(single pair, hea27_pat6 / hea27_pat19)"]
    F5["compute_taxon_contributions"]
    WRES["w_res + extra_taxa_ids<br/>(per-taxon table, 'Extra' taxa flagged)"]
    F6["compute_contribution_metrics"]
    METRICS["contribution_table<br/>(metabolite x taxon, long format)"]
    F7["get_emergent_metabolites"]
    EMERGENT["extra_profiles_*<br/>(per-Extra-taxon emergent metabolites)"]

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

    RDA2 --> F5
    F5 --> WRES
    WRES --> F6
    F6 --> METRICS
    METRICS --> F7
    WRES -->|extra_taxa_ids| F7
    F7 --> EMERGENT

    classDef functionNode fill:#DBEAFE,stroke:#2563EB,stroke-width:2px,color:#111827
    classDef objectNode fill:#F3F4F6,stroke:#6B7280,stroke-width:2px,color:#111827

    class F1,F1B,F2,F3,F4,F5,F6,F7 functionNode
    class RDA,PAIRS,HM,BHMSUM,LOLLI,BLOLLI,RAWCSV,CLRCSV,RDA2,WRES,METRICS,EMERGENT objectNode
```

Blue rectangles represent functions. Grey rounded nodes represent input,
intermediate, or output objects. The two single-pair diagnostic paths
(heatmap, lollipop) share the same `.rda` inputs and pair list as the
batch path, but the batch path additionally produces the raw and
CLR-transformed distance CSVs used to compute `E_micro`/`eta_micro` for
the full 22-pair sweep. The `compute_taxon_contributions` →
`compute_contribution_metrics` → `get_emergent_metabolites` chain
(bottom of the diagram) is a separate, non-batched exploratory thread:
it re-loads `result2` for just `hea27_pat6`/`hea27_pat19` and is not
wired into the 22-pair batch loops above it. Its outputs (contribution
tables, extra-taxon profiles) are also the only ones in this document
not written to disk anywhere — they exist only for the duration of the
render, printed via the `show_top()` display helper.

# Inputs

| Input | File / object | Description |
|----|----|----|
| Rescaled w-vector results | `.rda` files matching `dcvltn_WvecRescaled_Smat18Sept2025_<hea_pat>.rda` under `RDATA_DIR` | Per-pair object `result`, holding the rescaled `wStart`/`wHat`/`wRef` vectors consumed by the heatmap function |
| Companion process results | `.rda` files matching `proc_res_WvecRescaled_ReverseB_smat18Sept2025_<hea_pat>.rda` under `RDATA_DIR` | Per-pair object `result2`, consumed alongside `result` by the lollipop function |
| Local pair list | `indiStringPairs` | The 22 `hea27_patY` trajectory identifiers, built locally in this document (`paste0("hea27_", paste0("pat", 1:22))`) — **not** loaded from `indiStringPairs.rda` as in the cohort-level / all-CRC PCA documents |
| Taxonomic name mapping | `newNAMS_updated` (from `newNAMS_updated-3-9-2026.rda`) | Named vector mapping bacterial taxonomic IDs to scientific names, used to label heatmap rows and taxon contribution tables |
| Metabolite name mapping | `CHEMnamsKEGGCMPD_new`, `CHEMnamsKEGGCMPD_newinv` | Named vectors mapping KEGG compound IDs to/from readable metabolite names. **Worth double-checking:** the direct load of `CHEMnamsKEGGCMPD_new.rda` is commented out, so both objects apparently come from the one active load, `CHEMnamsKEGGCMPD_inv_new.rda` — which must bundle both under names that don’t match its own filename |
| Deconvolution KO/species matrix | `Smat` (from `newSmatrix18Sept2025YesFilterForLowCurrencyMetabNoDupl.rda`) | Loaded for consistency with the rest of the pipeline; not directly consumed by the heatmap/lollipop functions used here |
| Raw per-pair distance CSVs | `RAW_FOLDER/relAbu_distanceSummary_allPairs_<id>.csv` | Written by the batch heatmap loop (chunck5, step 1.A); re-read as input to the CLR-transformation step later in the same chunk (step 1.B) |
| Companion process results (single-pair contribution thread) | `proc_res_WvecRescaled_ReverseB_smat18Sept2025_<hea_pat>.rda` reloaded fresh in chunck7 for `hea27_pat6` and `hea27_pat19` specifically | Feeds `compute_taxon_contributions`, independently of the `fileNameList_result2` batch lookup used by the lollipop chunks |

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
| `w_res_pat6`, `w_res_pat19` | list | From `compute_taxon_contributions`: aligned per-taxon `wStart`/`wRef`/`wHat` table (`w_res`) plus `extra_taxa_ids` — taxa absent from both `wStart` and `wRef` but present in `wHat` |
| `metrics_pat6`, `metrics_pat19` | list | From `compute_contribution_metrics`: long-format `contribution_table` (one row per metabolite × taxon) with `C_change`, `pct_of_ref`, `pct_of_req_shift`, plus the community-level `dStart`/`dHat`/`dRef` and required/achieved/residual shift vectors |
| `contribution_extras_pat6/pat19`, `contribution_mannose_pat6`, `contribution_sulfite_pat19`, and similar per-metabolite subsets | data frame | Filtered slices of `contribution_table`, printed (top-N by `\|C_change\|` or similar) via the `show_top()` display helper |
| `extra_summary_pat19`, `interesting_extras_pat19` | data frame | Per-metabolite aggregation of how much of the achieved shift is attributable to “Extra” taxa specifically, and which of those cases meet the “plausibly drove convergence” criteria |
| `extra_profiles_pat19`, `extra_profiles_pat19_moreLose` | list (one entry per Extra taxon) | From `get_emergent_metabolites`: per-taxon lists of the specific metabolites where that taxon’s contribution looks causally important, under a strict vs. a looser criterion set |

> [!NOTE]
>
> Unlike every other output in this document, none of `w_res_*`,
> `metrics_*`, the `contribution_*`/`extra_*` tables, or
> `extra_profiles_*` are written to disk anywhere (no CSV, no PDF). They
> exist only in the R session for the duration of the render, and only
> their top-N, capped view (via `show_top()`) reaches the rendered
> document. If you want the full, uncapped tables preserved for later
> use, they’d need an explicit `write.csv()` added — happy to help wire
> that up if useful.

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
>   (`derive_wVecHeatmap_withModulatedBacteria.v10.R`) are assumed
>   compatible enough that the same `threshold` argument carries
>   comparable meaning across versions — though the two are used at very
>   different sensitivities in this document (`3.5` for the single-pair
>   diagnostic chunks, `0.5` for the all-pairs batch export).
> - `newNAMS_updated`, `CHEMnamsKEGGCMPD_new`, and
>   `CHEMnamsKEGGCMPD_newinv` cover every taxonomic ID / KEGG compound
>   ID that appears in the per-pair `.rda` files for all 22 `hea27_patY`
>   trajectories.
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
  here (`derive_wVecHeatmap_withModulatedBacteria.v10.R`) adds an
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
- **Heatmap row/column label sizing.**
  `derive_wVecHeatmap_withModulatedBacteria` previously fixed label font
  size via a *global* `ht_opt()` call (5.5pt rows, 5.0pt columns) —
  independent of `row_height_mm` or row count, and leaking into any
  other `ComplexHeatmap` drawn later in the same session (e.g. across
  `batch_derive_wVecHeatmaps`’s 22-pair loop).
  `row_label_fontsize`/`column_label_fontsize` (defaults 8/7) are now
  real, scoped parameters passed directly to `Heatmap()`’s own
  `row_names_gp`/`column_names_gp`.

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
| `compute_taxon_contributions` | For one pair, aligns `wStart`/`wRef`/`wHat` and their metabolic contributions (`wSmat*`) to a common taxon/compound space, and flags “Extra” taxa (absent from start and reference, present in the prediction) |
| `compute_contribution_metrics` | For one pair’s `compute_taxon_contributions` output, builds the long-format `contribution_table` (metabolite x taxon) with percent-of-reference and percent-of-required-shift columns, and joins per-taxon category/abundance-change info |
| `get_emergent_metabolites` | For one taxon, filters `contribution_table` down to metabolites where that taxon’s contribution is large, correctly signed, and accounts for most of the achieved shift — i.e. plausibly “emergent” drivers of convergence toward the reference |

**Display utility (not part of the biological pipeline):**
`show_top(df, n, sort_col)` sorts a table by `|sort_col|` and prints
only the top `n` rows via `kable`, with a note of how many rows were
hidden. Used throughout chunck8/chunck9 to keep the rendered document
readable; doesn’t alter any of the underlying computed objects.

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
library(kableExtra)
source(file.path(SRC_DIR, "./batch_derive_wVecHeatmaps.v2.R"))
source(file.path(SRC_DIR, "./derive_wVecHeatmap_withModulatedBacteria.v10.R"))
source(file.path(SRC_DIR, "./derive_lollipop_withModulatedMetabolites.v9.R"))
source(file.path(SRC_DIR, "./compute_contribution_metrics.R"))
source(file.path(SRC_DIR, "./compute_taxon_contributions.R"))
source(file.path(SRC_DIR, "./get_emergent_metabolites.R"))

# ── 3. Load Data ─────────────────────────────────────────────────────────────
load(file.path(DATA_DIR, "newNAMS_updated-3-9-2026.rda"))
#load(file.path(DATA_DIR, "CHEMnamsKEGGCMPD_new.rda"))
load(file.path(DATA_DIR, "CHEMnamsKEGGCMPD_inv_new.rda"))

load(file.path(DATA_DIR, "newSmatrix18Sept2025YesFilterForLowCurrencyMetabNoDupl.rda"))
S.mat<-SMAT2025lowCurrencyMetabFilteredOut.nodupl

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
source(file.path(SRC_DIR, "derive_wVecHeatmap_withModulatedBacteria.v10.R"))
# after running this, you will have in your R environment the data structure 'result' for individual of interest heaX_patY  : 
indiOfInterest<-"hea27_pat6"
# after running this, you will have data structure result in your R environment: 
load(file.path(RDATA_DIR,
            paste0("dcvltn_WvecRescaled_Smat18Sept2025_", indiOfInterest, ".rda"))
)

output <- derive_wVecHeatmap_withModulatedBacteria(
  result = result,
  element_name = indiOfInterest, #"hea27_pat6",
  newNAMS = newNAMS_updated,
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
      wHat vs wStart: 411470_Mediterraneibacter_gnavus_ATCC_29149, 411477_Parabacteroides_merdae_ATCC_43184, 411476_Bacteroides_ovatus_ATCC_8483 
      wHat vs wRef: 457424_Bacteroides_fragilis_3_1_12, 411903_Collinsella_aerofaciens_ATCC_25986, 264199_Streptococcus_thermophilus_LMG_18311 
      wRef vs wStart: 411470_Mediterraneibacter_gnavus_ATCC_29149, 411477_Parabacteroides_merdae_ATCC_43184, 411476_Bacteroides_ovatus_ATCC_8483 

``` r
modulated_bacteria <- output$modulated_bacteria

draw(output$heatmap_object)
```

![](sis-wVecHeatmap-lollipop-indi27v14_files/figure-commonmark/chunck1-1.png)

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
  newNAMS = newNAMS_updated,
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
      wHat vs wStart: 411477_Parabacteroides_merdae_ATCC_43184, 1203611_Alistipes_onderdonkii_WAL_8169, 411476_Bacteroides_ovatus_ATCC_8483 
      wHat vs wRef: 349741_Akkermansia_muciniphila_ATCC_BAA-835, 411476_Bacteroides_ovatus_ATCC_8483, 861450_Megasphaera_geminata_F0357 
      wRef vs wStart: 411477_Parabacteroides_merdae_ATCC_43184, 349741_Akkermansia_muciniphila_ATCC_BAA-835, 411476_Bacteroides_ovatus_ATCC_8483 

``` r
modulated_bacteria <- output$modulated_bacteria

draw(output$heatmap_object)
```

![](sis-wVecHeatmap-lollipop-indi27v14_files/figure-commonmark/chunck2-1.png)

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
        chemNAMS = CHEMnamsKEGGCMPD_new,
        chemNAMSinv = CHEMnamsKEGGCMPD_newinv,
        threshold = threshold,
        output_pdf = output_pdf,
        pdf_width_base = pdf_width_base,
        pdf_height_base = pdf_height_base,
        output_dir= output_dir
      )

plot(result_ele$gp)
```

![](sis-wVecHeatmap-lollipop-indi27v14_files/figure-commonmark/chunck3-1.png)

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
        chemNAMS = CHEMnamsKEGGCMPD_new,
        chemNAMSinv = CHEMnamsKEGGCMPD_newinv,
        threshold = threshold,
        output_pdf = output_pdf,
        pdf_width_base = pdf_width_base,
        pdf_height_base = pdf_height_base,
        output_dir= FIG_DIR
      )

plot(result_ele$gp)
```

![](sis-wVecHeatmap-lollipop-indi27v14_files/figure-commonmark/chunck4-1.png)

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
##| results: false
source(file.path(SRC_DIR, "batch_derive_wVecHeatmaps.v2.R"))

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
  newNAMS             = newNAMS_updated,
  threshold              = 0.5,
  output_pdf             = TRUE,
  export_distance_table  = TRUE,
  output_dir             = RAW_FOLDER,
  top_n                  = 3
)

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
cat("Pseudocount used for zero replacement:", pseudocount, "\n")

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
cat("\nAll files processed successfully!\n")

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
#| fig-width: 14
#| fig-height: 10
#| fig-dpi: 300
#| results: FALSE
#old ```{r chunck6,echo=TRUE, eval=TRUE, fig.width=3.5, fig.height=8,output=TRUE} 
# Your ggplot / plot code here
source(file.path(SRC_DIR, "derive_lollipop_withModulatedMetabolites.v9.R"))
source(file.path(SRC_DIR, "batch_derive_lollipops.v6.R"))

batch_results <- batch_derive_lollipops(
  element_names = indiStringPairs,
  file_paths_result = fileNameList_result,
  file_paths_result2 = fileNameList_result2,
  chemNAMS = CHEMnamsKEGGCMPD_new,
  chemNAMSinv = CHEMnamsKEGGCMPD_newinv,
  threshold = 3.5,
  output_pdf = TRUE,
  output_dir = DATA_DIR
)
```

Let’s dive into taxon specific contributions for individual-sample
hea27_pat6:

``` r
# after running this, you will have in your R environment the data structure 'result' for individual of interest heaX_patY  : 
indiOfInterest<-"hea27_pat6"
# after running this, you will have data structure result in your R environment: 
load(file.path(RDATA_DIR,
            paste0("proc_res_WvecRescaled_ReverseB_smat18Sept2025_", indiOfInterest, ".rda"))
)


res_hea27_pat6<-result2
rm(result2)

w_res_pat6 <- compute_taxon_contributions(
  result2 = res_hea27_pat6,
  newNAMS = newNAMS_updated,
  CHEMnamsKEGGCMPD = CHEMnamsKEGGCMPD_new,
  diff_threshold = 50
)
 
indiOfInterest<-"hea27_pat19"
# after running this, you will have data structure result in your R environment: 
load(file.path(RDATA_DIR,
            paste0("proc_res_WvecRescaled_ReverseB_smat18Sept2025_", indiOfInterest, ".rda"))
)


res_hea27_pat19<-result2
rm(result2)

w_res_pat19 <- compute_taxon_contributions(
  result2 = res_hea27_pat19,
  newNAMS = newNAMS_updated,
  CHEMnamsKEGGCMPD = CHEMnamsKEGGCMPD_new,
  diff_threshold = 50
)
```

``` r
##| echo: true
##| fig-width: 6
##| fig-height: 8
##| fig-dpi: 300
##| fig-align: center

#C_start  <- w_res_pat6$C_start
 # C_hat    <- w_res_pat6$C_hat
 # C_ref    <- w_res_pat6$C_ref
 # C_change <- w_res_pat6$C_change


# FIX: compute_contribution_metrics() now takes `newNAMS` as an explicit
# parameter (v2), matching the convention already used by
# compute_taxon_contributions() and every other function in this
# pipeline, instead of reading a bare `newNAMS` from the global
# environment. The band-aid alias (`newNAMS <- newNAMS_updated` in
# chunck0) has been removed -- this is the real fix.
# compute_taxon_contributions.R and get_emergent_metabolites.R were
# checked too: the former already took newNAMS as a proper parameter,
# and the latter doesn't reference newNAMS at all (it only filters the
# contribution_table that compute_contribution_metrics() already built).
metrics_pat6  <- compute_contribution_metrics(
  w_res_obj        = w_res_pat6,
  CHEMnamsKEGGCMPD = CHEMnamsKEGGCMPD_new,
  newNAMS          = newNAMS_updated
)
metrics_pat19 <- compute_contribution_metrics(
  w_res_obj        = w_res_pat19,
  CHEMnamsKEGGCMPD = CHEMnamsKEGGCMPD_new,
  newNAMS          = newNAMS_updated
)

contribution_extras_pat6 <- metrics_pat6$contribution_table %>%
  filter(
    taxon %in% w_res_pat6$extra_taxa_ids,
    C_change != 0,
    
    abs(C_change) >= 0 &
      abs(pct_of_ref) >= 0 &
      (
        abs(req_shift) >= 0 &
          abs(pct_of_req_shift) >= 0
      )
  ) %>%
  arrange(taxon, desc(abs(C_change)))

# ── Table display helper ─────────────────────────────────────────────────────
# FIX: several tables below were being printed in full -- some hundreds of
# rows -- because a few of the upstream filters are no-ops as written (e.g.
# `abs(pct_of_ref) >= 0` is always TRUE, since pct_of_ref is already a
# non-negative magnitude after abs()) and several display calls used bare
# `as.data.frame()`/`kable()` with no row cap at all. This does not change
# any of the underlying filtering logic or computed objects -- every full
# table (contribution_extras_pat6, contribution_mannose_pat6, etc.) is still
# built exactly as before and available for further use; only what gets
# PRINTED to the rendered document is capped, sorted by the most relevant
# metric first so the rows shown are the most extreme/interesting ones.
show_top <- function(df, n = 15, sort_col = "C_change", desc_order = TRUE, digits = 2) {
  if (nrow(df) == 0) {
    cat("(no rows)\n")
    return(invisible(NULL))
  }
  if (!sort_col %in% names(df)) {
    stop("show_top(): sort_col '", sort_col, "' not found in data frame")
  }
  ord <- if (desc_order) order(-abs(df[[sort_col]])) else order(df[[sort_col]])
  df_sorted <- df[ord, , drop = FALSE]
  n_shown <- min(n, nrow(df_sorted))
  if (nrow(df_sorted) > n_shown) {
    cat("Showing top", n_shown, "of", nrow(df_sorted),
        "rows, sorted by |", sort_col, "|.\n\n")
  }
  knitr::kable(df_sorted[seq_len(n_shown), , drop = FALSE],
               digits = digits, row.names = FALSE)
}

contribution_mannose_pat6<- metrics_pat6$contribution_table %>%
  filter(
    metabolite %in% "C00096",
    abs(C_change) >= 1 &
      abs(pct_of_ref) >= 0)

show_top(contribution_mannose_pat6, n = 15, sort_col = "C_change")
```

| metabolite | metabolite_name | taxon | taxon_name | dStart | dRef | req_shift | dHat | resid_shift | C_change | pct_of_ref | pct_of_req_shift | start_relative_to_ref | taxnam | wStart | wRef | wHat | w_shift | abundance_change | taxon_category |
|:---|:---|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---|---:|---:|---:|---:|:---|:---|
| C00096 | GDP-mannose | 411470 | Mediterraneibacter_gnavus_ATCC_29149 | -17.72 | -167.32 | -149.6 | -165.7 | -1.62 | -148.74 | -88.90 | 99.43 | 0.11 | Mediterraneibacter_gnavus_ATCC_29149 | 0.67 | 74.92 | 75.04 | 74.37 | increased | Shared |
| C00096 | GDP-mannose | 536231 | Roseburia_intestinalis_L1-82 | -17.72 | -167.32 | -149.6 | -165.7 | -1.62 | 8.63 | 5.16 | -5.77 | 0.11 | Roseburia_intestinalis_L1-82 | 4.32 | 0.00 | 0.00 | -4.32 | decreased | Start-specific |
| C00096 | GDP-mannose | 622312 | Roseburia_inulinivorans_DSM_16841 | -17.72 | -167.32 | -149.6 | -165.7 | -1.62 | 4.93 | 2.95 | -3.30 | 0.11 | Roseburia_inulinivorans_DSM_16841 | 2.99 | 0.33 | 0.52 | -2.47 | decreased | Shared |
| C00096 | GDP-mannose | 1295826 | Lactococcus_cremoris_subsp.\_cremoris_KW2 | -17.72 | -167.32 | -149.6 | -165.7 | -1.62 | -2.11 | -1.26 | 1.41 | 0.11 | Lactococcus_cremoris_subsp.\_cremoris_KW2 | 0.00 | 0.48 | 0.53 | 0.53 | increased | Shared |
| C00096 | GDP-mannose | 657317 | Agathobacter_rectalis_M104/1 | -17.72 | -167.32 | -149.6 | -165.7 | -1.62 | -2.04 | -1.22 | 1.37 | 0.11 | Agathobacter_rectalis_M104/1 | 0.00 | 0.00 | 1.02 | 1.02 | increased | Start-specific |
| C00096 | GDP-mannose | 999410 | \[Clostridium\]\_clostridioforme_CM201 | -17.72 | -167.32 | -149.6 | -165.7 | -1.62 | -1.83 | -1.09 | 1.22 | 0.11 | \[Clostridium\]\_clostridioforme_CM201 | 0.27 | 0.00 | 0.88 | 0.61 | increased | Start-specific |
| C00096 | GDP-mannose | 1203611 | Alistipes_onderdonkii_WAL_8169 | -17.72 | -167.32 | -149.6 | -165.7 | -1.62 | -1.79 | -1.07 | 1.20 | 0.11 | Alistipes_onderdonkii_WAL_8169 | 2.72 | 0.00 | 0.93 | -1.79 | decreased | Start-specific |
| C00096 | GDP-mannose | 411462 | Dorea_longicatena_DSM_13814 | -17.72 | -167.32 | -149.6 | -165.7 | -1.62 | -1.52 | -0.91 | 1.02 | 0.11 | Dorea_longicatena_DSM_13814 | 0.02 | 0.52 | 0.78 | 0.76 | increased | Shared |
| C00096 | GDP-mannose | 470146 | Coprococcus_comes_ATCC_27758 | -17.72 | -167.32 | -149.6 | -165.7 | -1.62 | 1.40 | 0.84 | -0.94 | 0.11 | Coprococcus_comes_ATCC_27758 | 0.78 | 0.00 | 0.08 | -0.70 | decreased | Start-specific |
| C00096 | GDP-mannose | 326425 | Lactobacillus_helveticus_CNRZ32 | -17.72 | -167.32 | -149.6 | -165.7 | -1.62 | -1.38 | -0.83 | 0.92 | 0.11 | Lactobacillus_helveticus_CNRZ32 | 0.00 | 0.00 | 0.69 | 0.69 | increased | Extra |
| C00096 | GDP-mannose | 1547 | Thomasclavelia_ramosa | -17.72 | -167.32 | -149.6 | -165.7 | -1.62 | 1.24 | 0.74 | -0.83 | 0.11 | Thomasclavelia_ramosa | 1.41 | 0.02 | 0.17 | -1.24 | decreased | Shared |
| C00096 | GDP-mannose | 1408260 | Lactococcus_lactis_subsp.\_lactis_bv.\_diacetylactis_LD61 | -17.72 | -167.32 | -149.6 | -165.7 | -1.62 | -1.19 | -0.71 | 0.79 | 0.11 | Lactococcus_lactis_subsp.\_lactis_bv.\_diacetylactis_LD61 | 0.00 | 0.00 | 0.59 | 0.59 | increased | Extra |
| C00096 | GDP-mannose | 252598 | Saccharomyces_cerevisiae | -17.72 | -167.32 | -149.6 | -165.7 | -1.62 | -1.08 | -0.64 | 0.72 | 0.11 | Saccharomyces_cerevisiae | 0.00 | 0.00 | 0.36 | 0.36 | increased | Extra |

``` r
contribution_extras_pat19 <- metrics_pat19$contribution_table %>%
  filter(
    taxon %in% w_res_pat19$extra_taxa_ids,
    C_change != 0,
    
    abs(C_change) >= 0 &
      abs(pct_of_ref) >= 0 &
      (
        abs(req_shift) >= 0 &
          abs(pct_of_req_shift) >= 0
      )
  ) %>%
  arrange(taxon, desc(abs(C_change)))

show_top(contribution_extras_pat19, n = 15, sort_col = "C_change")
```

    Showing top 15 of 4408 rows, sorted by | C_change |.

| metabolite | metabolite_name | taxon | taxon_name | dStart | dRef | req_shift | dHat | resid_shift | C_change | pct_of_ref | pct_of_req_shift | start_relative_to_ref | taxnam | wStart | wRef | wHat | w_shift | abundance_change | taxon_category |
|:---|:---|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---|---:|---:|---:|---:|:---|:---|
| C00014 | Ammonia | 1256225 | Lacticaseibacillus_paracasei_subsp.\_paracasei_Lpp225 | 3881.59 | 3584.43 | -297.16 | 3564.16 | 20.27 | 311.80 | 8.70 | -104.93 | 1.08 | Lacticaseibacillus_paracasei_subsp.\_paracasei_Lpp225 | 0 | 0 | 8.43 | 8.43 | increased | Extra |
| C00031 | D-Glucose | 1256225 | Lacticaseibacillus_paracasei_subsp.\_paracasei_Lpp225 | 2400.58 | 1787.60 | -612.98 | 2022.43 | -234.83 | 227.53 | 12.73 | -37.12 | 1.34 | Lacticaseibacillus_paracasei_subsp.\_paracasei_Lpp225 | 0 | 0 | 8.43 | 8.43 | increased | Extra |
| C00221 | beta-D-Glucose | 1256225 | Lacticaseibacillus_paracasei_subsp.\_paracasei_Lpp225 | 1831.14 | 1710.23 | -120.91 | 1894.67 | -184.44 | 219.10 | 12.81 | -181.21 | 1.07 | Lacticaseibacillus_paracasei_subsp.\_paracasei_Lpp225 | 0 | 0 | 8.43 | 8.43 | increased | Extra |
| C00021 | S-Adenosyl-L-homocysteine | 1256225 | Lacticaseibacillus_paracasei_subsp.\_paracasei_Lpp225 | 4094.65 | 3057.03 | -1037.62 | 3272.24 | -215.22 | 202.25 | 6.62 | -19.49 | 1.34 | Lacticaseibacillus_paracasei_subsp.\_paracasei_Lpp225 | 0 | 0 | 8.43 | 8.43 | increased | Extra |
| C00025 | L-Glutamate | 469603 | Fusobacterium_animalis_3_1_33 | 1739.93 | 948.54 | -791.39 | 1115.92 | -167.38 | 177.63 | 18.73 | -22.45 | 1.83 | Fusobacterium_animalis_3_1_33 | 0 | 0 | 6.13 | 6.13 | increased | Extra |
| C00124 | D-Galactose | 1256225 | Lacticaseibacillus_paracasei_subsp.\_paracasei_Lpp225 | 3654.85 | 2691.36 | -963.49 | 2373.49 | 317.87 | 168.54 | 6.26 | -17.49 | 1.36 | Lacticaseibacillus_paracasei_subsp.\_paracasei_Lpp225 | 0 | 0 | 8.43 | 8.43 | increased | Extra |
| C00342 | Thioredoxin | 1256225 | Lacticaseibacillus_paracasei_subsp.\_paracasei_Lpp225 | 642.55 | 1050.78 | 408.23 | 1038.16 | 12.62 | 168.54 | 16.04 | 41.29 | 0.61 | Lacticaseibacillus_paracasei_subsp.\_paracasei_Lpp225 | 0 | 0 | 8.43 | 8.43 | increased | Extra |
| C00343 | Thioredoxin disulfide | 1256225 | Lacticaseibacillus_paracasei_subsp.\_paracasei_Lpp225 | -415.83 | -651.66 | -235.83 | -806.51 | 154.85 | -168.54 | -25.86 | 71.47 | 0.64 | Lacticaseibacillus_paracasei_subsp.\_paracasei_Lpp225 | 0 | 0 | 8.43 | 8.43 | increased | Extra |
| C15972 | Enzyme N6-(lipoyl)lysine | 1256225 | Lacticaseibacillus_paracasei_subsp.\_paracasei_Lpp225 | -624.64 | -431.00 | 193.64 | -445.09 | 14.09 | -168.54 | -39.10 | -87.04 | 1.45 | Lacticaseibacillus_paracasei_subsp.\_paracasei_Lpp225 | 0 | 0 | 8.43 | 8.43 | increased | Extra |
| C00064 | L-Glutamine | 469603 | Fusobacterium_animalis_3_1_33 | -1784.98 | -1661.81 | 123.17 | -1485.67 | -176.14 | -128.63 | -7.74 | -104.43 | 1.07 | Fusobacterium_animalis_3_1_33 | 0 | 0 | 6.13 | 6.13 | increased | Extra |
| C04261 | Protein N(pi)-phospho-L-histidine | 1256225 | Lacticaseibacillus_paracasei_subsp.\_paracasei_Lpp225 | -102.67 | -107.70 | -5.02 | -322.27 | 214.57 | -126.41 | -117.37 | 2516.35 | 0.95 | Lacticaseibacillus_paracasei_subsp.\_paracasei_Lpp225 | 0 | 0 | 8.43 | 8.43 | increased | Extra |
| C00019 | S-Adenosyl-L-methionine | 469603 | Fusobacterium_animalis_3_1_33 | -3133.72 | -2181.23 | 952.49 | -2305.73 | 124.49 | -122.50 | -5.62 | -12.86 | 1.44 | Fusobacterium_animalis_3_1_33 | 0 | 0 | 6.13 | 6.13 | increased | Extra |
| C00014 | Ammonia | 469603 | Fusobacterium_animalis_3_1_33 | 3881.59 | 3584.43 | -297.16 | 3564.16 | 20.27 | 110.25 | 3.08 | -37.10 | 1.08 | Fusobacterium_animalis_3_1_33 | 0 | 0 | 6.13 | 6.13 | increased | Extra |
| C00021 | S-Adenosyl-L-homocysteine | 469603 | Fusobacterium_animalis_3_1_33 | 4094.65 | 3057.03 | -1037.62 | 3272.24 | -215.22 | 110.25 | 3.61 | -10.63 | 1.34 | Fusobacterium_animalis_3_1_33 | 0 | 0 | 6.13 | 6.13 | increased | Extra |
| C00024 | Acetyl-CoA | 1256225 | Lacticaseibacillus_paracasei_subsp.\_paracasei_Lpp225 | -1085.73 | -791.07 | 294.66 | -793.70 | 2.63 | -109.55 | -13.85 | -37.18 | 1.37 | Lacticaseibacillus_paracasei_subsp.\_paracasei_Lpp225 | 0 | 0 | 8.43 | 8.43 | increased | Extra |

<div style="overflow-x: auto;">

``` r
extra_summary_pat19 <- contribution_extras_pat19 %>%
  group_by(
    metabolite,
    metabolite_name,
    dStart,
    dHat,
    dRef,
    req_shift
  ) %>%
  summarise(
    extra_C_change = sum(C_change, na.rm = TRUE),
    
    extra_abs_C_change = sum(abs(C_change), na.rm = TRUE),
    
    n_extras_contributing = sum(C_change != 0),
    
    .groups = "drop"
  ) %>%
  mutate(
    ## signed contribution of Extras toward the required shift
    extra_pct_req_shift = ifelse(
      abs(req_shift) > 1e-8,
      100 * extra_C_change / req_shift,
      NA_real_
    ),
    
    ## magnitude relative to final reference profile
    extra_pct_ref = ifelse(
      abs(dRef) > 1e-8,
      100 * abs(extra_C_change) / abs(dRef),
      NA_real_
    ),
    
    ## actual total shift achieved by the whole reconstruction
    achieved_shift = dHat - dStart,
    
    ## how much of the ACHIEVED shift came from Extras
    extra_pct_achieved_shift = ifelse(
      abs(achieved_shift) > 1e-8,
      100 * extra_C_change / achieved_shift,
      NA_real_
    )
  )

extra_summary_pat19 <- extra_summary_pat19 %>%
  mutate(
    ## fraction of required shift actually achieved
    achieved_pct_req =
      ifelse(
        abs(req_shift) > 1e-8,
        100 * achieved_shift / req_shift,
        NA_real_
      ),
    
    ## absolute reconstruction error for this metabolite
    residual_abs = abs(dRef - dHat),
    
    ## residual relative to magnitude of required shift
    residual_pct_req =
      ifelse(
        abs(req_shift) > 1e-8,
        100 * abs(dRef - dHat) / abs(req_shift),
        NA_real_
      )
  )

interesting_extras_pat19 <- extra_summary_pat19 %>%
  filter(
    abs(req_shift) >= 10,             # reference is meaningfully different
    residual_pct_req <= 20,           # reconstruction gets close
    extra_pct_req_shift > 0,          # Extras act toward reference
    extra_pct_achieved_shift >= 50,   # Extras account for much of achieved shift
    extra_pct_achieved_shift <= 120   # But not too much to be compensated
  ) %>%
  arrange(desc(abs(req_shift)))

show_top(interesting_extras_pat19, n = 15, sort_col = "req_shift")
```

| metabolite | metabolite_name | dStart | dHat | dRef | req_shift | extra_C_change | extra_abs_C_change | n_extras_contributing | extra_pct_req_shift | extra_pct_ref | achieved_shift | extra_pct_achieved_shift | achieved_pct_req | residual_abs | residual_pct_req |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| C00342 | Thioredoxin | 642.55 | 1038.16 | 1050.78 | 408.23 | 254.07 | 254.07 | 5 | 62.24 | 24.18 | 395.61 | 64.22 | 96.91 | 12.62 | 3.09 |
| C00083 | Malonyl-CoA | 0.69 | -157.14 | -162.20 | -162.89 | -104.54 | 125.12 | 6 | 64.18 | 64.45 | -157.83 | 66.23 | 96.90 | 5.06 | 3.10 |
| C00094 | Sulfite | 50.34 | 116.14 | 127.55 | 77.21 | 63.63 | 63.63 | 5 | 82.41 | 49.89 | 65.79 | 96.71 | 85.22 | 11.42 | 14.78 |
| C00199 | D-Ribulose 5-phosphate | 78.31 | 125.47 | 123.59 | 45.27 | 23.71 | 40.93 | 5 | 52.37 | 19.19 | 47.15 | 50.28 | 104.16 | 1.88 | 4.16 |
| C02133 | Acyl phosphate | 41.93 | 76.58 | 83.77 | 41.85 | 18.03 | 18.03 | 2 | 43.08 | 21.52 | 34.66 | 52.02 | 82.82 | 7.19 | 17.18 |
| C00894 | Propenoyl-CoA | 1.93 | 28.90 | 33.89 | 31.96 | 16.26 | 16.26 | 4 | 50.89 | 48.00 | 26.97 | 60.31 | 84.39 | 4.99 | 15.61 |
| C00133 | D-Alanine | 13.10 | 42.21 | 41.53 | 28.44 | 30.20 | 34.89 | 6 | 106.19 | 72.71 | 29.11 | 103.73 | 102.37 | 0.67 | 2.37 |
| C02232 | 3-Oxoadipyl-CoA | 17.93 | 41.46 | 46.10 | 28.17 | 13.29 | 13.29 | 5 | 47.16 | 28.82 | 23.53 | 56.47 | 83.53 | 4.64 | 16.47 |
| C22178 | 4-Nitrobenzoyl-CoA | -1.92 | -29.67 | -28.89 | -26.97 | -17.04 | 17.04 | 4 | 63.18 | 58.97 | -27.75 | 61.40 | 102.89 | 0.78 | 2.89 |
| C01050 | UDP-N-acetylmuramate | -21.46 | -49.15 | -47.48 | -26.02 | -18.21 | 18.21 | 5 | 69.97 | 38.35 | -27.69 | 65.75 | 106.42 | 1.67 | 6.42 |
| C03345 | 2-Methylbut-2-enoyl-CoA | 3.81 | 22.63 | 20.46 | 16.65 | 10.00 | 10.00 | 4 | 60.08 | 48.88 | 18.82 | 53.15 | 113.05 | 2.17 | 13.05 |
| C00882 | Dephospho-CoA | -79.04 | -90.23 | -89.75 | -10.71 | -10.96 | 10.96 | 4 | 102.33 | 12.21 | -11.19 | 97.92 | 104.50 | 0.48 | 4.50 |
| C19706 | cis-3-Hydroxy-L-proline | 0.32 | -8.24 | -9.88 | -10.20 | -8.24 | 8.24 | 2 | 80.72 | 83.37 | -8.56 | 96.21 | 83.90 | 1.64 | 16.10 |

``` r
contribution_sulfite_pat19 <- metrics_pat19$contribution_table %>%
  filter(
    metabolite %in% "C00094",
    abs(C_change) >= 1 &
      abs(pct_of_ref) >= 0)

show_top(contribution_sulfite_pat19, n = 15, sort_col = "C_change")
```

    Showing top 15 of 16 rows, sorted by | C_change |.

| metabolite | metabolite_name | taxon | taxon_name | dStart | dRef | req_shift | dHat | resid_shift | C_change | pct_of_ref | pct_of_req_shift | start_relative_to_ref | taxnam | wStart | wRef | wHat | w_shift | abundance_change | taxon_category |
|:---|:---|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---|---:|---:|---:|---:|:---|:---|
| C00094 | Sulfite | 1256225 | Lacticaseibacillus_paracasei_subsp.\_paracasei_Lpp225 | 50.34 | 127.55 | 77.21 | 116.14 | 11.42 | 50.56 | 39.64 | 65.49 | 0.39 | Lacticaseibacillus_paracasei_subsp.\_paracasei_Lpp225 | 0.00 | 0.00 | 8.43 | 8.43 | increased | Extra |
| C00094 | Sulfite | 411460 | \[Ruminococcus\]\_torques_ATCC_27756 | 50.34 | 127.55 | 77.21 | 116.14 | 11.42 | -18.67 | -14.64 | -24.19 | 0.39 | \[Ruminococcus\]\_torques_ATCC_27756 | 6.22 | 0.02 | 0.00 | -6.22 | decreased | Shared |
| C00094 | Sulfite | 888066 | Enterococcus_casseliflavus_ATCC_12755 | 50.34 | 127.55 | 77.21 | 116.14 | 11.42 | 16.43 | 12.88 | 21.28 | 0.39 | Enterococcus_casseliflavus_ATCC_12755 | 0.12 | 0.00 | 4.23 | 4.11 | increased | Start-specific |
| C00094 | Sulfite | 411476 | Bacteroides_ovatus_ATCC_8483 | 50.34 | 127.55 | 77.21 | 116.14 | 11.42 | -13.93 | -10.92 | -18.05 | 0.39 | Bacteroides_ovatus_ATCC_8483 | 25.00 | 1.12 | 11.07 | -13.93 | decreased | Shared |
| C00094 | Sulfite | 469610 | Burkholderiales_bacterium_1_1_47 | 50.34 | 127.55 | 77.21 | 116.14 | 11.42 | 9.88 | 7.74 | 12.79 | 0.39 | Burkholderiales_bacterium_1_1_47 | 0.92 | 0.00 | 5.86 | 4.94 | increased | Start-specific |
| C00094 | Sulfite | 537011 | Segatella_copri_DSM_18205 | 50.34 | 127.55 | 77.21 | 116.14 | 11.42 | 8.09 | 6.34 | 10.48 | 0.39 | Segatella_copri_DSM_18205 | 0.04 | 0.00 | 8.13 | 8.09 | increased | Shared |
| C00094 | Sulfite | 469603 | Fusobacterium_animalis_3_1_33 | 50.34 | 127.55 | 77.21 | 116.14 | 11.42 | 6.13 | 4.80 | 7.93 | 0.39 | Fusobacterium_animalis_3_1_33 | 0.00 | 0.00 | 6.13 | 6.13 | increased | Extra |
| C00094 | Sulfite | 536231 | Roseburia_intestinalis_L1-82 | 50.34 | 127.55 | 77.21 | 116.14 | 11.42 | 4.32 | 3.38 | 5.59 | 0.39 | Roseburia_intestinalis_L1-82 | 4.32 | 0.00 | 0.00 | -4.32 | decreased | Start-specific |
| C00094 | Sulfite | 242619 | Porphyromonas_gingivalis_W83 | 50.34 | 127.55 | 77.21 | 116.14 | 11.42 | 4.22 | 3.31 | 5.47 | 0.39 | Porphyromonas_gingivalis_W83 | 0.00 | 0.00 | 2.11 | 2.11 | increased | Extra |
| C00094 | Sulfite | 563192 | Bilophila_wadsworthia_3_1_6 | 50.34 | 127.55 | 77.21 | 116.14 | 11.42 | 3.73 | 2.93 | 4.83 | 0.39 | Bilophila_wadsworthia_3_1_6 | 0.16 | 0.00 | 0.78 | 0.62 | increased | Shared |
| C00094 | Sulfite | 622312 | Roseburia_inulinivorans_DSM_16841 | 50.34 | 127.55 | 77.21 | 116.14 | 11.42 | -2.99 | -2.34 | -3.87 | 0.39 | Roseburia_inulinivorans_DSM_16841 | 2.99 | 0.00 | 0.00 | -2.99 | decreased | Start-specific |
| C00094 | Sulfite | 1547 | Thomasclavelia_ramosa | 50.34 | 127.55 | 77.21 | 116.14 | 11.42 | -2.82 | -2.21 | -3.65 | 0.39 | Thomasclavelia_ramosa | 1.41 | 0.00 | 0.00 | -1.41 | decreased | Start-specific |
| C00094 | Sulfite | 649757 | Anaerostipes_hadrus_ATCC_29173 | 50.34 | 127.55 | 77.21 | 116.14 | 11.42 | 2.67 | 2.09 | 3.45 | 0.39 | Anaerostipes_hadrus_ATCC_29173 | 2.67 | 0.01 | 0.00 | -2.67 | decreased | Shared |
| C00094 | Sulfite | 2100482 | Escherichia_coli_O83:H31 | 50.34 | 127.55 | 77.21 | 116.14 | 11.42 | 2.35 | 1.84 | 3.04 | 0.39 | Escherichia_coli_O83:H31 | 0.00 | 0.00 | 1.17 | 1.17 | increased | Extra |
| C00094 | Sulfite | 762966 | Parasutterella_excrementihominis_YIT_11859 | 50.34 | 127.55 | 77.21 | 116.14 | 11.42 | -1.97 | -1.54 | -2.55 | 0.39 | Parasutterella_excrementihominis_YIT_11859 | 1.97 | 0.00 | 0.00 | -1.97 | decreased | Start-specific |

``` r
contribution_dalanine_pat19 <- metrics_pat19$contribution_table %>%
  filter(
    metabolite == "C00133",
    C_change != 0
  ) %>%
  arrange(
    taxon_category,
    desc(abs(C_change))
  )
# FIX: this used to reference `contribution_sd_alanine_pat19`, which is
# never created anywhere -- the object actually built two lines above is
# `contribution_dalanine_pat19`. That typo would throw "object not found"
# on a from-scratch render; corrected here.
show_top(contribution_dalanine_pat19, n = 15, sort_col = "C_change")
```

    Showing top 15 of 42 rows, sorted by | C_change |.

| metabolite | metabolite_name | taxon | taxon_name | dStart | dRef | req_shift | dHat | resid_shift | C_change | pct_of_ref | pct_of_req_shift | start_relative_to_ref | taxnam | wStart | wRef | wHat | w_shift | abundance_change | taxon_category |
|:---|:---|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---|---:|---:|---:|---:|:---|:---|
| C00133 | D-Alanine | 411477 | Parabacteroides_merdae_ATCC_43184 | 13.1 | 41.53 | 28.44 | 42.21 | -0.67 | 40.03 | 96.38 | 140.77 | 0.32 | Parabacteroides_merdae_ATCC_43184 | 48.93 | 2.62 | 8.90 | -40.03 | decreased | Shared |
| C00133 | D-Alanine | 999410 | \[Clostridium\]\_clostridioforme_CM201 | 13.1 | 41.53 | 28.44 | 42.21 | -0.67 | -34.76 | -83.69 | -122.23 | 0.32 | \[Clostridium\]\_clostridioforme_CM201 | 0.27 | 3.80 | 11.85 | 11.59 | increased | Shared |
| C00133 | D-Alanine | 411460 | \[Ruminococcus\]\_torques_ATCC_27756 | 13.1 | 41.53 | 28.44 | 42.21 | -0.67 | -18.67 | -44.96 | -65.67 | 0.32 | \[Ruminococcus\]\_torques_ATCC_27756 | 6.22 | 0.02 | 0.00 | -6.22 | decreased | Shared |
| C00133 | D-Alanine | 1256225 | Lacticaseibacillus_paracasei_subsp.\_paracasei_Lpp225 | 13.1 | 41.53 | 28.44 | 42.21 | -0.67 | 16.85 | 40.58 | 59.27 | 0.32 | Lacticaseibacillus_paracasei_subsp.\_paracasei_Lpp225 | 0.00 | 0.00 | 8.43 | 8.43 | increased | Extra |
| C00133 | D-Alanine | 1203611 | Alistipes_onderdonkii_WAL_8169 | 13.1 | 41.53 | 28.44 | 42.21 | -0.67 | 15.51 | 37.35 | 54.56 | 0.32 | Alistipes_onderdonkii_WAL_8169 | 2.72 | 13.62 | 18.23 | 15.51 | increased | Shared |
| C00133 | D-Alanine | 1256908 | Eubacterium_ramulus_ATCC_29099 | 13.1 | 41.53 | 28.44 | 42.21 | -0.67 | 14.75 | 35.51 | 51.87 | 0.32 | Eubacterium_ramulus_ATCC_29099 | 0.00 | 0.00 | 3.69 | 3.69 | increased | Start-specific |
| C00133 | D-Alanine | 411476 | Bacteroides_ovatus_ATCC_8483 | 13.1 | 41.53 | 28.44 | 42.21 | -0.67 | -13.93 | -33.55 | -49.00 | 0.32 | Bacteroides_ovatus_ATCC_8483 | 25.00 | 1.12 | 11.07 | -13.93 | decreased | Shared |
| C00133 | D-Alanine | 622312 | Roseburia_inulinivorans_DSM_16841 | 13.1 | 41.53 | 28.44 | 42.21 | -0.67 | -8.96 | -21.57 | -31.51 | 0.32 | Roseburia_inulinivorans_DSM_16841 | 2.99 | 0.00 | 0.00 | -2.99 | decreased | Start-specific |
| C00133 | D-Alanine | 536231 | Roseburia_intestinalis_L1-82 | 13.1 | 41.53 | 28.44 | 42.21 | -0.67 | -8.63 | -20.78 | -30.35 | 0.32 | Roseburia_intestinalis_L1-82 | 4.32 | 0.00 | 0.00 | -4.32 | decreased | Start-specific |
| C00133 | D-Alanine | 537011 | Segatella_copri_DSM_18205 | 13.1 | 41.53 | 28.44 | 42.21 | -0.67 | 8.09 | 19.47 | 28.44 | 0.32 | Segatella_copri_DSM_18205 | 0.04 | 0.00 | 8.13 | 8.09 | increased | Shared |
| C00133 | D-Alanine | 1123263 | Solobacterium_moorei_DSM_22971 | 13.1 | 41.53 | 28.44 | 42.21 | -0.67 | 7.08 | 17.05 | 24.90 | 0.32 | Solobacterium_moorei_DSM_22971 | 0.00 | 0.00 | 7.08 | 7.08 | increased | Extra |
| C00133 | D-Alanine | 469603 | Fusobacterium_animalis_3_1_33 | 13.1 | 41.53 | 28.44 | 42.21 | -0.67 | 6.13 | 14.75 | 21.54 | 0.32 | Fusobacterium_animalis_3_1_33 | 0.00 | 0.00 | 6.13 | 6.13 | increased | Extra |
| C00133 | D-Alanine | 469610 | Burkholderiales_bacterium_1_1_47 | 13.1 | 41.53 | 28.44 | 42.21 | -0.67 | 4.94 | 11.89 | 17.36 | 0.32 | Burkholderiales_bacterium_1_1_47 | 0.92 | 0.00 | 5.86 | 4.94 | increased | Start-specific |
| C00133 | D-Alanine | 649757 | Anaerostipes_hadrus_ATCC_29173 | 13.1 | 41.53 | 28.44 | 42.21 | -0.67 | 2.67 | 6.42 | 9.37 | 0.32 | Anaerostipes_hadrus_ATCC_29173 | 2.67 | 0.01 | 0.00 | -2.67 | decreased | Shared |
| C00133 | D-Alanine | 470146 | Coprococcus_comes_ATCC_27758 | 13.1 | 41.53 | 28.44 | 42.21 | -0.67 | 2.35 | 5.65 | 8.25 | 0.32 | Coprococcus_comes_ATCC_27758 | 0.78 | 0.00 | 0.00 | -0.78 | decreased | Start-specific |

``` r
contribution_dalanine_extras_pat19 <- contribution_dalanine_pat19 %>%
  filter(taxon_category == "Extra") %>%
  arrange(desc(abs(C_change)))


contribution_malonylcoa_pat19 <- metrics_pat19$contribution_table %>%
  filter(
    metabolite == "C00083",
    C_change != 0
  ) %>%
  arrange(
    taxon_category,
    desc(abs(C_change))
  )
show_top(contribution_malonylcoa_pat19, n = 15, sort_col = "C_change")
```

    Showing top 15 of 42 rows, sorted by | C_change |.

| metabolite | metabolite_name | taxon | taxon_name | dStart | dRef | req_shift | dHat | resid_shift | C_change | pct_of_ref | pct_of_req_shift | start_relative_to_ref | taxnam | wStart | wRef | wHat | w_shift | abundance_change | taxon_category |
|:---|:---|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---|---:|---:|---:|---:|:---|:---|
| C00083 | Malonyl-CoA | 1256225 | Lacticaseibacillus_paracasei_subsp.\_paracasei_Lpp225 | 0.69 | -162.2 | -162.89 | -157.14 | -5.06 | -75.84 | -46.76 | 46.56 | 0 | Lacticaseibacillus_paracasei_subsp.\_paracasei_Lpp225 | 0.00 | 0.00 | 8.43 | 8.43 | increased | Extra |
| C00083 | Malonyl-CoA | 537011 | Segatella_copri_DSM_18205 | 0.69 | -162.2 | -162.89 | -157.14 | -5.06 | -72.79 | -44.88 | 44.69 | 0 | Segatella_copri_DSM_18205 | 0.04 | 0.00 | 8.13 | 8.09 | increased | Shared |
| C00083 | Malonyl-CoA | 411476 | Bacteroides_ovatus_ATCC_8483 | 0.69 | -162.2 | -162.89 | -157.14 | -5.06 | -55.74 | -34.36 | 34.22 | 0 | Bacteroides_ovatus_ATCC_8483 | 25.00 | 1.12 | 11.07 | -13.93 | decreased | Shared |
| C00083 | Malonyl-CoA | 469610 | Burkholderiales_bacterium_1_1_47 | 0.69 | -162.2 | -162.89 | -157.14 | -5.06 | -49.38 | -30.44 | 30.31 | 0 | Burkholderiales_bacterium_1_1_47 | 0.92 | 0.00 | 5.86 | 4.94 | increased | Start-specific |
| C00083 | Malonyl-CoA | 411477 | Parabacteroides_merdae_ATCC_43184 | 0.69 | -162.2 | -162.89 | -157.14 | -5.06 | 40.03 | 24.68 | -24.57 | 0 | Parabacteroides_merdae_ATCC_43184 | 48.93 | 2.62 | 8.90 | -40.03 | decreased | Shared |
| C00083 | Malonyl-CoA | 469603 | Fusobacterium_animalis_3_1_33 | 0.69 | -162.2 | -162.89 | -157.14 | -5.06 | -36.75 | -22.66 | 22.56 | 0 | Fusobacterium_animalis_3_1_33 | 0.00 | 0.00 | 6.13 | 6.13 | increased | Extra |
| C00083 | Malonyl-CoA | 1547 | Thomasclavelia_ramosa | 0.69 | -162.2 | -162.89 | -157.14 | -5.06 | 25.37 | 15.64 | -15.58 | 0 | Thomasclavelia_ramosa | 1.41 | 0.00 | 0.00 | -1.41 | decreased | Start-specific |
| C00083 | Malonyl-CoA | 888066 | Enterococcus_casseliflavus_ATCC_12755 | 0.69 | -162.2 | -162.89 | -157.14 | -5.06 | 20.53 | 12.66 | -12.61 | 0 | Enterococcus_casseliflavus_ATCC_12755 | 0.12 | 0.00 | 4.23 | 4.11 | increased | Start-specific |
| C00083 | Malonyl-CoA | 762966 | Parasutterella_excrementihominis_YIT_11859 | 0.69 | -162.2 | -162.89 | -157.14 | -5.06 | 19.69 | 12.14 | -12.08 | 0 | Parasutterella_excrementihominis_YIT_11859 | 1.97 | 0.00 | 0.00 | -1.97 | decreased | Start-specific |
| C00083 | Malonyl-CoA | 1203611 | Alistipes_onderdonkii_WAL_8169 | 0.69 | -162.2 | -162.89 | -157.14 | -5.06 | 15.51 | 9.57 | -9.52 | 0 | Alistipes_onderdonkii_WAL_8169 | 2.72 | 13.62 | 18.23 | 15.51 | increased | Shared |
| C00083 | Malonyl-CoA | 411460 | \[Ruminococcus\]\_torques_ATCC_27756 | 0.69 | -162.2 | -162.89 | -157.14 | -5.06 | 12.45 | 7.68 | -7.64 | 0 | \[Ruminococcus\]\_torques_ATCC_27756 | 6.22 | 0.02 | 0.00 | -6.22 | decreased | Shared |
| C00083 | Malonyl-CoA | 536231 | Roseburia_intestinalis_L1-82 | 0.69 | -162.2 | -162.89 | -157.14 | -5.06 | -8.63 | -5.32 | 5.30 | 0 | Roseburia_intestinalis_L1-82 | 4.32 | 0.00 | 0.00 | -4.32 | decreased | Start-specific |
| C00083 | Malonyl-CoA | 622312 | Roseburia_inulinivorans_DSM_16841 | 0.69 | -162.2 | -162.89 | -157.14 | -5.06 | -5.97 | -3.68 | 3.67 | 0 | Roseburia_inulinivorans_DSM_16841 | 2.99 | 0.00 | 0.00 | -2.99 | decreased | Start-specific |
| C00083 | Malonyl-CoA | 2100482 | Escherichia_coli_O83:H31 | 0.69 | -162.2 | -162.89 | -157.14 | -5.06 | 5.87 | 3.62 | -3.60 | 0 | Escherichia_coli_O83:H31 | 0.00 | 0.00 | 1.17 | 1.17 | increased | Extra |
| C00083 | Malonyl-CoA | 1256908 | Eubacterium_ramulus_ATCC_29099 | 0.69 | -162.2 | -162.89 | -157.14 | -5.06 | 3.69 | 2.27 | -2.26 | 0 | Eubacterium_ramulus_ATCC_29099 | 0.00 | 0.00 | 3.69 | 3.69 | increased | Start-specific |

``` r
contribution_thioredoxin_pat19 <- metrics_pat19$contribution_table %>%
  filter(
    metabolite == "C00342",
    C_change != 0
  ) %>%
  arrange(
    taxon_category,
    desc(abs(C_change))
  )
show_top(contribution_thioredoxin_pat19, n = 15, sort_col = "C_change")
```

    Showing top 15 of 43 rows, sorted by | C_change |.

| metabolite | metabolite_name | taxon | taxon_name | dStart | dRef | req_shift | dHat | resid_shift | C_change | pct_of_ref | pct_of_req_shift | start_relative_to_ref | taxnam | wStart | wRef | wHat | w_shift | abundance_change | taxon_category |
|:---|:---|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---|---:|---:|---:|---:|:---|:---|
| C00342 | Thioredoxin | 1203611 | Alistipes_onderdonkii_WAL_8169 | 642.55 | 1050.78 | 408.23 | 1038.16 | 12.62 | 248.23 | 23.62 | 60.81 | 0.61 | Alistipes_onderdonkii_WAL_8169 | 2.72 | 13.62 | 18.23 | 15.51 | increased | Shared |
| C00342 | Thioredoxin | 999410 | \[Clostridium\]\_clostridioforme_CM201 | 642.55 | 1050.78 | 408.23 | 1038.16 | 12.62 | 220.13 | 20.95 | 53.92 | 0.61 | \[Clostridium\]\_clostridioforme_CM201 | 0.27 | 3.80 | 11.85 | 11.59 | increased | Shared |
| C00342 | Thioredoxin | 1256225 | Lacticaseibacillus_paracasei_subsp.\_paracasei_Lpp225 | 642.55 | 1050.78 | 408.23 | 1038.16 | 12.62 | 168.54 | 16.04 | 41.29 | 0.61 | Lacticaseibacillus_paracasei_subsp.\_paracasei_Lpp225 | 0.00 | 0.00 | 8.43 | 8.43 | increased | Extra |
| C00342 | Thioredoxin | 411476 | Bacteroides_ovatus_ATCC_8483 | 642.55 | 1050.78 | 408.23 | 1038.16 | 12.62 | -167.21 | -15.91 | -40.96 | 0.61 | Bacteroides_ovatus_ATCC_8483 | 25.00 | 1.12 | 11.07 | -13.93 | decreased | Shared |
| C00342 | Thioredoxin | 411477 | Parabacteroides_merdae_ATCC_43184 | 642.55 | 1050.78 | 408.23 | 1038.16 | 12.62 | -120.09 | -11.43 | -29.42 | 0.61 | Parabacteroides_merdae_ATCC_43184 | 48.93 | 2.62 | 8.90 | -40.03 | decreased | Shared |
| C00342 | Thioredoxin | 411460 | \[Ruminococcus\]\_torques_ATCC_27756 | 642.55 | 1050.78 | 408.23 | 1038.16 | 12.62 | -80.92 | -7.70 | -19.82 | 0.61 | \[Ruminococcus\]\_torques_ATCC_27756 | 6.22 | 0.02 | 0.00 | -6.22 | decreased | Shared |
| C00342 | Thioredoxin | 888066 | Enterococcus_casseliflavus_ATCC_12755 | 642.55 | 1050.78 | 408.23 | 1038.16 | 12.62 | 65.71 | 6.25 | 16.10 | 0.61 | Enterococcus_casseliflavus_ATCC_12755 | 0.12 | 0.00 | 4.23 | 4.11 | increased | Start-specific |
| C00342 | Thioredoxin | 469603 | Fusobacterium_animalis_3_1_33 | 642.55 | 1050.78 | 408.23 | 1038.16 | 12.62 | 49.00 | 4.66 | 12.00 | 0.61 | Fusobacterium_animalis_3_1_33 | 0.00 | 0.00 | 6.13 | 6.13 | increased | Extra |
| C00342 | Thioredoxin | 537011 | Segatella_copri_DSM_18205 | 642.55 | 1050.78 | 408.23 | 1038.16 | 12.62 | 48.53 | 4.62 | 11.89 | 0.61 | Segatella_copri_DSM_18205 | 0.04 | 0.00 | 8.13 | 8.09 | increased | Shared |
| C00342 | Thioredoxin | 1256908 | Eubacterium_ramulus_ATCC_29099 | 642.55 | 1050.78 | 408.23 | 1038.16 | 12.62 | -25.81 | -2.46 | -6.32 | 0.61 | Eubacterium_ramulus_ATCC_29099 | 0.00 | 0.00 | 3.69 | 3.69 | increased | Start-specific |
| C00342 | Thioredoxin | 2100482 | Escherichia_coli_O83:H31 | 642.55 | 1050.78 | 408.23 | 1038.16 | 12.62 | 18.77 | 1.79 | 4.60 | 0.61 | Escherichia_coli_O83:H31 | 0.00 | 0.00 | 1.17 | 1.17 | increased | Extra |
| C00342 | Thioredoxin | 1547 | Thomasclavelia_ramosa | 642.55 | 1050.78 | 408.23 | 1038.16 | 12.62 | -18.33 | -1.74 | -4.49 | 0.61 | Thomasclavelia_ramosa | 1.41 | 0.00 | 0.00 | -1.41 | decreased | Start-specific |
| C00342 | Thioredoxin | 537937 | Bifidobacterium_longum_subsp.\_infantis_CCUG_52486 | 642.55 | 1050.78 | 408.23 | 1038.16 | 12.62 | 16.59 | 1.58 | 4.06 | 0.61 | Bifidobacterium_longum_subsp.\_infantis_CCUG_52486 | 0.02 | 0.86 | 0.81 | 0.79 | increased | Shared |
| C00342 | Thioredoxin | 622312 | Roseburia_inulinivorans_DSM_16841 | 642.55 | 1050.78 | 408.23 | 1038.16 | 12.62 | -14.93 | -1.42 | -3.66 | 0.61 | Roseburia_inulinivorans_DSM_16841 | 2.99 | 0.00 | 0.00 | -2.99 | decreased | Start-specific |
| C00342 | Thioredoxin | 242619 | Porphyromonas_gingivalis_W83 | 642.55 | 1050.78 | 408.23 | 1038.16 | 12.62 | 14.78 | 1.41 | 3.62 | 0.61 | Porphyromonas_gingivalis_W83 | 0.00 | 0.00 | 2.11 | 2.11 | increased | Extra |

``` r
contribution_UDP_N_acetylmuramate_pat19 <- metrics_pat19$contribution_table %>%
  filter(
    metabolite == "C01050",
    C_change != 0
  ) %>%
  arrange(
    taxon_category,
    desc(abs(C_change))
  )
show_top(contribution_UDP_N_acetylmuramate_pat19, n = 15, sort_col = "C_change")
```

    Showing top 15 of 35 rows, sorted by | C_change |.

| metabolite | metabolite_name | taxon | taxon_name | dStart | dRef | req_shift | dHat | resid_shift | C_change | pct_of_ref | pct_of_req_shift | start_relative_to_ref | taxnam | wStart | wRef | wHat | w_shift | abundance_change | taxon_category |
|:---|:---|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---|---:|---:|---:|---:|:---|:---|
| C01050 | UDP-N-acetylmuramate | 999410 | \[Clostridium\]\_clostridioforme_CM201 | -21.46 | -47.48 | -26.02 | -49.15 | 1.67 | -11.59 | -24.40 | 44.52 | 0.45 | \[Clostridium\]\_clostridioforme_CM201 | 0.27 | 3.80 | 11.85 | 11.59 | increased | Shared |
| C01050 | UDP-N-acetylmuramate | 1256225 | Lacticaseibacillus_paracasei_subsp.\_paracasei_Lpp225 | -21.46 | -47.48 | -26.02 | -49.15 | 1.67 | -8.43 | -17.75 | 32.38 | 0.45 | Lacticaseibacillus_paracasei_subsp.\_paracasei_Lpp225 | 0.00 | 0.00 | 8.43 | 8.43 | increased | Extra |
| C01050 | UDP-N-acetylmuramate | 1256908 | Eubacterium_ramulus_ATCC_29099 | -21.46 | -47.48 | -26.02 | -49.15 | 1.67 | -7.38 | -15.53 | 28.34 | 0.45 | Eubacterium_ramulus_ATCC_29099 | 0.00 | 0.00 | 3.69 | 3.69 | increased | Start-specific |
| C01050 | UDP-N-acetylmuramate | 411460 | \[Ruminococcus\]\_torques_ATCC_27756 | -21.46 | -47.48 | -26.02 | -49.15 | 1.67 | 6.22 | 13.11 | -23.92 | 0.45 | \[Ruminococcus\]\_torques_ATCC_27756 | 6.22 | 0.02 | 0.00 | -6.22 | decreased | Shared |
| C01050 | UDP-N-acetylmuramate | 469603 | Fusobacterium_animalis_3_1_33 | -21.46 | -47.48 | -26.02 | -49.15 | 1.67 | -6.13 | -12.90 | 23.54 | 0.45 | Fusobacterium_animalis_3_1_33 | 0.00 | 0.00 | 6.13 | 6.13 | increased | Extra |
| C01050 | UDP-N-acetylmuramate | 469610 | Burkholderiales_bacterium_1_1_47 | -21.46 | -47.48 | -26.02 | -49.15 | 1.67 | -4.94 | -10.40 | 18.97 | 0.45 | Burkholderiales_bacterium_1_1_47 | 0.92 | 0.00 | 5.86 | 4.94 | increased | Start-specific |
| C01050 | UDP-N-acetylmuramate | 536231 | Roseburia_intestinalis_L1-82 | -21.46 | -47.48 | -26.02 | -49.15 | 1.67 | 4.32 | 9.09 | -16.58 | 0.45 | Roseburia_intestinalis_L1-82 | 4.32 | 0.00 | 0.00 | -4.32 | decreased | Start-specific |
| C01050 | UDP-N-acetylmuramate | 888066 | Enterococcus_casseliflavus_ATCC_12755 | -21.46 | -47.48 | -26.02 | -49.15 | 1.67 | -4.11 | -8.65 | 15.78 | 0.45 | Enterococcus_casseliflavus_ATCC_12755 | 0.12 | 0.00 | 4.23 | 4.11 | increased | Start-specific |
| C01050 | UDP-N-acetylmuramate | 622312 | Roseburia_inulinivorans_DSM_16841 | -21.46 | -47.48 | -26.02 | -49.15 | 1.67 | 2.99 | 6.29 | -11.48 | 0.45 | Roseburia_inulinivorans_DSM_16841 | 2.99 | 0.00 | 0.00 | -2.99 | decreased | Start-specific |
| C01050 | UDP-N-acetylmuramate | 649757 | Anaerostipes_hadrus_ATCC_29173 | -21.46 | -47.48 | -26.02 | -49.15 | 1.67 | 2.67 | 5.61 | -10.24 | 0.45 | Anaerostipes_hadrus_ATCC_29173 | 2.67 | 0.01 | 0.00 | -2.67 | decreased | Shared |
| C01050 | UDP-N-acetylmuramate | 242619 | Porphyromonas_gingivalis_W83 | -21.46 | -47.48 | -26.02 | -49.15 | 1.67 | -2.11 | -4.45 | 8.11 | 0.45 | Porphyromonas_gingivalis_W83 | 0.00 | 0.00 | 2.11 | 2.11 | increased | Extra |
| C01050 | UDP-N-acetylmuramate | 762966 | Parasutterella_excrementihominis_YIT_11859 | -21.46 | -47.48 | -26.02 | -49.15 | 1.67 | 1.97 | 4.15 | -7.56 | 0.45 | Parasutterella_excrementihominis_YIT_11859 | 1.97 | 0.00 | 0.00 | -1.97 | decreased | Start-specific |
| C01050 | UDP-N-acetylmuramate | 537937 | Bifidobacterium_longum_subsp.\_infantis_CCUG_52486 | -21.46 | -47.48 | -26.02 | -49.15 | 1.67 | -1.58 | -3.33 | 6.07 | 0.45 | Bifidobacterium_longum_subsp.\_infantis_CCUG_52486 | 0.02 | 0.86 | 0.81 | 0.79 | increased | Shared |
| C01050 | UDP-N-acetylmuramate | 2100482 | Escherichia_coli_O83:H31 | -21.46 | -47.48 | -26.02 | -49.15 | 1.67 | -1.17 | -2.47 | 4.51 | 0.45 | Escherichia_coli_O83:H31 | 0.00 | 0.00 | 1.17 | 1.17 | increased | Extra |
| C01050 | UDP-N-acetylmuramate | 470146 | Coprococcus_comes_ATCC_27758 | -21.46 | -47.48 | -26.02 | -49.15 | 1.67 | 0.78 | 1.65 | -3.01 | 0.45 | Coprococcus_comes_ATCC_27758 | 0.78 | 0.00 | 0.00 | -0.78 | decreased | Start-specific |

``` r
#### lets look at individual extras in patient 19 reconstruction, that were driving the correct direction

extra_profiles_pat19 <- lapply(
  w_res_pat19$extra_taxa_ids,
  function(x) get_emergent_metabolites(metrics_pat19, x)
)

names(extra_profiles_pat19) <- w_res_pat19$extra_taxa_ids

show_top(
  w_res_pat19$w_res %>% filter(taxon %in% w_res_pat19$extra_taxa_ids),
  n = 15, sort_col = "wHat"
)
```

| taxon | taxnam | wStart | wRef | wHat |
|:---|:---|---:|---:|---:|
| 1256225 | Lacticaseibacillus_paracasei_subsp.\_paracasei_Lpp225 | 0 | 0 | 8.43 |
| 1123263 | Solobacterium_moorei_DSM_22971 | 0 | 0 | 7.08 |
| 469603 | Fusobacterium_animalis_3_1_33 | 0 | 0 | 6.13 |
| 242619 | Porphyromonas_gingivalis_W83 | 0 | 0 | 2.11 |
| 2100482 | Escherichia_coli_O83:H31 | 0 | 0 | 1.17 |
| 1278306 | Fusobacterium_russii_ATCC_25533 | 0 | 0 | 1.16 |
| 469606 | Fusobacterium_vincentii_4_1_13 | 0 | 0 | 0.37 |

``` r
show_top(extra_profiles_pat19$`1123263`, n = 15, sort_col = "pct_of_req_shift")
```

| metabolite | metabolite_name | taxon | taxon_name | dStart | dRef | req_shift | dHat | resid_shift | C_change | pct_of_ref | pct_of_req_shift | start_relative_to_ref | taxnam | wStart | wRef | wHat | w_shift | abundance_change | taxon_category |
|:---|:---|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---|---:|---:|---:|---:|:---|:---|
| C00121 | D-Ribose | 1123263 | Solobacterium_moorei_DSM_22971 | 4.81 | 86.73 | 81.91 | 70.95 | 15.78 | 21.24 | 24.49 | 25.93 | 0.06 | Solobacterium_moorei_DSM_22971 | 0 | 0 | 7.08 | 7.08 | increased | Extra |

``` r
extra_profiles_pat19_moreLose <- lapply(
  w_res_pat19$extra_taxa_ids,
  function(x) get_emergent_metabolites(metrics_pat19,x,require_near_zero_start = FALSE)
)
names(extra_profiles_pat19_moreLose) <- w_res_pat19$extra_taxa_ids
```

</div>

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
