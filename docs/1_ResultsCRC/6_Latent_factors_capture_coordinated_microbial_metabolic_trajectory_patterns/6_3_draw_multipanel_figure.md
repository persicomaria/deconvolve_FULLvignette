# Cohort level: multi-omics factor analysis (3/3) — multipanel driver figures


- [Purpose](#purpose)
- [Workflow overview](#workflow-overview)
- [Analysis](#analysis)
  - [Setup](#setup)
  - [Figure functions](#figure-functions)
  - [Build the two figures](#build-the-two-figures)
  - [Reconstruction contrast view](#reconstruction-contrast-view)
  - [Residual contrast view](#residual-contrast-view)
  - [Save the figures (PDF and SVG)](#save-the-figures-pdf-and-svg)
- [References](#references)

# Purpose

> **Objective.** Interpret the MOFA model locked by `01_mofa_model.qmd`:
> how much variation each factor explains in the reconstruction contrast
> and residual contrast views, which metabolite–bacterium combinations
> drive each factor, how the trajectories group into routes, and how
> factors relate to the characteristics of the attractor patients and of
> the healthy individuals.
>
> This document trains nothing: it only reads the locked bundle, so it
> renders in seconds and does not need the Python MOFA backend.

# Workflow overview

``` mermaid
flowchart TD
    A["Locked bundle<br>mofa_lock.rds"]
    B["Metadata of attractors<br>and healthy origins"]
    C["Variance explained<br>factor classes"]
    D["Drivers: weights of<br>metabolite–bacterium features"]
    E["Routes: clustering of<br>trajectories on factor scores"]
    F["Driver figures<br>reconstruction contrast and residual contrast views"]
    G["Factor–metadata associations"]
    H["Discriminant features per grouping<br>DIABLO + plotLoadings"]

    A --> C --> D --> F
    A --> B --> E --> F
    B --> G
    A --> E
    D --> H
    E --> H
```

# Analysis

We want to derive here one figure per view, reconstruction contrast view
(wHat − wStart) and residual contrast view (wHat − wRef). with the
following logic: A top, left factor scores (trajectories as columns,
dendrogram above, CRC stage as text, approximation error as grey bars,
factor rows ordered by clustering) below Δw of the selected bacteria,
same columns; on its left the role bars and the black factor strips
(F1–F5 in numerical order); route band just above the trajectory names
top, right metabolite × bacterium pairs (ex panel C), transposed: same
bacterium rows, metabolite names above, legend below legends row Route ·
Δw · Role across trajectories (horizontal) B bottom left UMAP of the
factor space C bottom right DIABLO strip: the block of this view on top,
clinical below

The second chunk of R code reads only the objects exported by document
02, `02_factors_routes_mofa_final.qmd` (chunk `export-figure-inputs`),
so render document 02 with the same `HC_K` first: 7 routes for the
manuscript, 6 for the appendix.

Outputs, next to this document (folders created if missing):

- `figures/overleaf/mofa_drivers_reconstruction_contrast.pdf` and
  `figures/overleaf/mofa_drivers_residual_contrast.pdf`: the two figures
  for Overleaf (main figure and its figure supplement), 180 × 250 mm,
  written only for the 7-route manuscript version;
- `figures/mofa_dgrnlr_k<HC_K>_drivers_{reconstruction,residual}_contrast.{pdf,svg}`:
  copies named by the number of routes (SVG for Inkscape), also for the
  6-route appendix;
- the figures embedded in the `.md` for GitHub, written by Quarto to
  `figures/github/` when rendering with
  `quarto render 03_draw_multipanel_figure.qmd --to gfm` (commit that
  folder with the `.md`).

## Setup

``` r
# ── Figures embedded in the .md / HTML: figures/github/, not <doc>_files/figure-commonmark/ ──
# File names start with the name of this document, so renaming the .qmd renames them
# and documents in the same folder never overwrite each other's figures.
FIG_DOC_STEM <- tools::file_path_sans_ext(basename(knitr::current_input()))
knitr::opts_chunk$set(fig.path = file.path("figures", "github", paste0(FIG_DOC_STEM, "-")))

# ── Paths: found from the location of this document, no path to edit ─────────
# Same method as document 02: the project root is the first folder, from this
# document upwards, that contains both data/ and src/. It therefore works in any
# clone of the repository (e.g. ~/fresh_clone). Set the environment variable
# MOFA_PROJECT_ROOT to override.
get_script_dir <- function() {
  inp <- tryCatch(knitr::current_input(dir = TRUE), error = function(e) NULL)   # 1. render
  if (!is.null(inp) && nzchar(inp) && file.exists(inp))
    return(dirname(normalizePath(inp, winslash = "/", mustWork = FALSE)))
  for (i in rev(seq_len(sys.nframe()))) {                                       # 2. source("file.R")
    f <- sys.frame(i)$ofile
    if (!is.null(f) && nzchar(f)) return(dirname(normalizePath(f, winslash = "/", mustWork = FALSE)))
  }
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {   # 3. RStudio
    path <- rstudioapi::getActiveDocumentContext()$path
    if (!is.null(path) && nzchar(path))
      return(dirname(normalizePath(path, winslash = "/", mustWork = FALSE)))
  }
  normalizePath(getwd(), winslash = "/", mustWork = FALSE)                       # 4. fallback
}
find_project_root <- function(start, max_up = 6) {
  env <- Sys.getenv("MOFA_PROJECT_ROOT")
  if (nzchar(env)) return(normalizePath(env, winslash = "/", mustWork = TRUE))
  d <- normalizePath(start, winslash = "/", mustWork = FALSE)
  for (i in 0:max_up) {
    if (dir.exists(file.path(d, "data")) && dir.exists(file.path(d, "src"))) return(d)
    up <- dirname(d); if (identical(up, d)) break; d <- up
  }
  stop("No folder with data/ and src/ found above ", start,
       ". Set MOFA_PROJECT_ROOT to the project folder.")
}
SCRIPT_DIR   <- get_script_dir()
PROJECT_ROOT <- find_project_root(SCRIPT_DIR)
SRC_DIR      <- file.path(PROJECT_ROOT, "src")
DATA_DIR     <- file.path(PROJECT_ROOT, "data")
METADATA     <- file.path(DATA_DIR, "wirbel_meta.csv")
# Figures next to this document, as in document 02:
#   figures/           PDF + SVG named by the number of routes (Inkscape)
#   figures/overleaf/  the files to upload to Overleaf
FIG_DIR          <- file.path(SCRIPT_DIR, "figures")
FIG_OVERLEAF_DIR <- file.path(FIG_DIR, "overleaf")
for (d in c(FIG_DIR, FIG_OVERLEAF_DIR)) dir.create(d, showWarnings = FALSE, recursive = TRUE)
cat("Document:", SCRIPT_DIR, "\nProject root:", PROJECT_ROOT, "\nFigures:", FIG_DIR, "\n")
```

    Document: C:/deconvolve_FULLvignette-main/docs/ResultsCRC/6_Latent_factors_capture_coordinated_microbial_metabolic_trajectory_patterns 
    Project root: C:/deconvolve_FULLvignette-main 
    Figures: C:/deconvolve_FULLvignette-main/docs/ResultsCRC/6_Latent_factors_capture_coordinated_microbial_metabolic_trajectory_patterns/figures 

``` r
# Name dictionaries (id -> name). Adjust the file names to yours.
DICT_TAXA_FILE <- file.path(DATA_DIR, "newNAMS.rda")        # contains newNAMS
DICT_CHEM_FILE <- file.path(DATA_DIR, "CHEMnamsKEGGCMPD.rda")   # contains CHEMnamsKEGGCMPD

# ── Parameters ───────────────────────────────────────────────────────────────
VIEW_TRAJ    <- "hat_minus_start"   # reconstruction contrast view: start -> estimate
VIEW_CNVRGNZ <- "hat_minus_ref"     # residual contrast view: estimate vs reference
HC_K         <- 7                   # routes: 7 for the manuscript; 6 (highest silhouette) for the appendix
N_TOP        <- 55                  # drivers kept per factor and view
N_SHOW       <- 10                  # drivers shown in the printed tables
N_PLOT       <- 15                  # drivers shown in the loading plots
WEAK_R2      <- 1                   # % variance below which a factor is weak

library(MOFA2)
library(mixOmics)        # before dplyr: mixOmics attaches MASS, whose select() would mask dplyr's
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(ggrepel)
library(RColorBrewer)
library(ComplexHeatmap)
library(circlize)
library(grid)
library(umap)
library(knitr)

source(file.path(SRC_DIR, "mofa_dGRNLR_build_metadata_optimal.v2.R"))
```

``` r
# ── 1. Input and output ──────────────────────────────────────────────────────
# The number of routes comes from the setup chunk (HC_K)
INPUT_DIR <- Sys.getenv("MOFA_FIG_DIR", unset = DATA_DIR)   # default: data/ of the project root

INPUT_RDS <- file.path(INPUT_DIR, sprintf("mofa_dgrnlr_figure_inputs_k%d.rds", HC_K))
if (!file.exists(INPUT_RDS))
  stop(INPUT_RDS, " not found: render 02_factors_routes_mofa_final.qmd with HC_K <- ", HC_K, " first.")

inp <- readRDS(INPUT_RDS)
if (inp$HC_K != HC_K)
  stop(sprintf("%s was exported with HC_K = %d, not %d: render the document with HC_K <- %d first.",
               basename(INPUT_RDS), inp$HC_K, HC_K, HC_K))
list2env(inp, envir = globalenv())
```

    <environment: R_GlobalEnv>

``` r
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(ggrepel)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
  library(RColorBrewer)
})

# Page
FIG_W_MM         <- 180   # \textwidth of the Overleaf template
FIG_H_MM         <- 250   # A4 page minus margins and room for the caption
TITLE_MM         <- 6
LEGEND_ROW_MM    <- 15    # horizontal legends between A and B/C
MIN_BOTTOM_MM    <- 90    # bacterium rows shrink until B and C get at least this
BOTTOM_LEFT_FRAC <- 0.5   # share of the bottom width for the UMAP (B)

# Content of the driver panels
N_PAIRS_BOTTOM    <- 15   # metabolite–bacterium pairs per factor
MAX_CMPD_PER_BACT <- 3    # at most this many metabolites per bacterium and factor
METAB_ORDER       <- "staircase"   # "staircase" (follows the bacterium rows) or "alphabetical"

# Sizes, mm
CELL_W_MAX    <- 3.5      # column width (trajectories and metabolites), shrunk to fit the width
BACT_ROW_MM   <- 3.2      # bacterium row height, shrunk if B and C would get too little room
FACTOR_ROW_MM <- 3        # factor row height of the factor-score heatmap
MIN_CELL_MM   <- 1.2
DEND_MM       <- 7        # trajectory dendrogram
STAGE_MM      <- 2.5      # CRC stage (text)
ERR_BAR_MM    <- 5        # approximation error (bars)
ROUTE_BAND_MM <- 2        # route band above the trajectory names
ROLE_BAR_MM   <- 8        # role bars
STRIP_COL_MM  <- 2        # each black factor strip
EXTRA_BOTTOM_MM <- 3      # room under A for the caption of the factor strips

# Colours (kept few: routes, factors in C, roles; everything else grey or black)
ERR_COL <- "grey55"
col_z   <- colorRamp2(seq(-3, 3, length.out = 100),
                      colorRampPalette(rev(brewer.pal(11, "RdBu")))(100))

# Fonts, pt
LABEL_PT <- 6             # bacterium, metabolite and factor names
SMALL_PT <- 5             # annotation names, trajectory names, captions

# DIABLO strip
STRIP_LABEL_PT     <- 5.5
STRIP_LABEL_BOLD   <- TRUE
STRIP_DROP_STRAIN  <- TRUE
STRIP_CHARS        <- 40
STRIP_ROUTE_LEGEND <- TRUE   # "Route (highest)" legend under the strip

# ── 3. Helpers ───────────────────────────────────────────────────────────────
PT_PER_MM  <- 2.845
fit_font   <- function(cell_mm, max_pt = LABEL_PT) min(max_pt, 0.9 * cell_mm * PT_PER_MM)
short_name <- function(x) sub("^([A-Z])[a-z]+ ", "\\1. ", gsub("_", " ", x))
trunc_lab  <- function(x, n = 28) ifelse(nchar(x) > n, paste0(substr(x, 1, n - 1), "\u2026"), x)
name_or_id <- function(ids, dict) {
  nm <- unname(dict[ids])
  ifelse(is.na(nm) | nm == "", ids, nm)
}
fshort  <- function(f) sub("^Factor", "F", f)

# ── Taxon names: italics by the nomenclature convention (as in document 02) ──
# Genus, species and subspecies in italics; "sp.", "subsp.", "bacterium",
# brackets of reclassified genera ([Clostridium]) and strain designations upright.
taxon_segments <- function(x, abbreviate_genus = FALSE) {
  tok <- strsplit(trimws(gsub("_", " ", x)), " +")[[1]]
  txt <- character(0); it <- logical(0)
  add <- function(t, i) { txt <<- c(txt, t); it <<- c(it, i) }
  if (length(tok) == 0) return(list(text = x, italic = FALSE))
  if (tok[1] %in% c("Candidatus", "Ca.")) {             # Candidatus italic, name upright
    add(paste0(tok[1], " "), TRUE); add(paste(tok[-1], collapse = " "), FALSE)
    return(list(text = txt, italic = it))
  }
  genus   <- tok[1]; rest <- tok[-1]
  has_epi <- length(rest) > 0 && grepl("^[a-z][a-z-]+\u2026?$", rest[1]) &&
             !rest[1] %in% c("sp", "spp", "bacterium", "str", "strain")
  bracket <- grepl("^\\[.+\\]$", genus)
  g       <- gsub("^\\[|\\]$", "", genus)
  if (abbreviate_genus && has_epi && !grepl("\\.$", g)) g <- paste0(substr(g, 1, 1), ".")
  if (bracket) { add("[", FALSE); add(g, TRUE); add("]", FALSE) } else add(g, TRUE)
  if (has_epi) {
    add(" ", FALSE); add(rest[1], TRUE); rest <- rest[-1]
    if (length(rest) >= 2 && rest[1] %in% c("subsp.", "subsp")) {
      add(" subsp. ", FALSE); add(rest[2], TRUE); rest <- rest[-(1:2)]
    }
  }
  if (length(rest)) add(paste0(" ", paste(rest, collapse = " ")), FALSE)
  list(text = txt, italic = it)
}

# Cut a label made of segments to n characters, ending with "…" (as trunc_lab)
trunc_segments <- function(s, n) {
  chars <- unlist(strsplit(s$text, ""))
  flags <- rep(s$italic, nchar(s$text))
  if (length(chars) > n) {
    chars <- c(chars[seq_len(n - 1)], "\u2026"); flags <- c(flags[seq_len(n - 1)], flags[n - 1])
  }
  r <- rle(flags); ends <- cumsum(r$lengths); starts <- ends - r$lengths + 1
  list(text = mapply(function(a, b) paste(chars[a:b], collapse = ""), starts, ends),
       italic = r$values)
}

# Segments -> one plotmath call (italic/plain, or bolditalic/bold)
segments_call <- function(s, bold = FALSE) {
  f <- function(i) if (i) (if (bold) "bolditalic" else "italic") else (if (bold) "bold" else "plain")
  parts <- Map(function(t, i) call(f(i), t), s$text, s$italic)
  Reduce(function(a, b) call("*", a, b), unname(parts))
}

# Bacterium labels of panel A: full name from the dictionary, genus abbreviated
taxon_label_expr <- function(taxa, n_chars, bold = FALSE) {
  as.expression(lapply(taxa, function(tx) {
    nm <- unname(newNAMS[tx])
    s <- if (is.na(nm) || nm == "") list(text = tx, italic = FALSE)   # no name: id, upright
         else taxon_segments(nm, abbreviate_genus = TRUE)
    segments_call(trunc_segments(s, n_chars), bold)
  }))
}
# Invisible device for measuring (cairo, so "…", "Δ", "−" are measured like the final PDF)
open_measure_device <- function() {
  if (capabilities("cairo")) grDevices::cairo_pdf(tempfile(fileext = ".pdf"),
                                                  width = FIG_W_MM / 25.4, height = FIG_H_MM / 25.4)
  else pdf(NULL, width = FIG_W_MM / 25.4, height = FIG_H_MM / 25.4)
}

text_mm <- function(x, pt, bold = FALSE) {        # width of the longest label, mm
  if (dev.cur() == 1) { open_measure_device(); on.exit(dev.off()) }
  convertWidth(max_text_width(x, gp = gpar(fontsize = pt, fontface = if (bold) "bold" else "plain")),
               "mm", valueOnly = TRUE)
}

# ComplexHeatmap measures some text on its own pdf(NULL) device, which cannot
# encode "…", "Δ" or "−" and warns; the measured widths are unaffected in practice
# and the final PDF/SVG are drawn with cairo/svglite. Only that warning is silenced.
quiet_encoding <- function(expr) withCallingHandlers(expr, warning = function(w)
  if (grepl("conversion failure", conditionMessage(w))) invokeRestart("muffleWarning"))

# Size (mm) of a heatmap list once drawn (on the invisible device)
measure_mm <- function(ht, ...) {
  open_measure_device()
  on.exit(dev.off())
  d <- draw(ht, ...)
  c(w = convertWidth(ComplexHeatmap:::width(d),  "mm", valueOnly = TRUE),
    h = convertHeight(ComplexHeatmap:::height(d), "mm", valueOnly = TRUE))
}

N_FACT       <- length(FACTOR_NAMES)
n_traj       <- length(samples)
meta_aligned <- metadata[match(samples, metadata$sample), ]
stopifnot(identical(meta_aligned$sample, samples))

# New class names, plus the old ones so that figure inputs exported before the renaming still
# get the new labels (otherwise the strip tags would read "F1 NA")
class_short <- c(reconstruction_driven = "rec.driven", residual_driven = "res.driven",
                 trajectory_driven = "rec.driven", convergence_driven = "res.driven",
                 mixed = "mixed", weak = "weak")
factor_cols <- setNames(brewer.pal(max(3, N_FACT), "Set2")[seq_len(N_FACT)], FACTOR_NAMES)

# Δw: one colour scale for both figures, so they are comparable
SYMLOG_A   <- 1e-3
symlog     <- function(x) sign(x) * log10(1 + abs(x) / SYMLOG_A)
DELTA_MAX  <- max(abs(c(delta_w_traj, delta_w_conv)))
breaks_vec <- DELTA_MAX * c(-1, -0.1, -0.01, 0, 0.01, 0.1, 1)
col_delta  <- colorRamp2(symlog(breaks_vec),
                         colorRampPalette(c("blue", "aquamarine", "grey", "white",
                                            "yellow", "violetred1", "magenta"))(length(breaks_vec)))
# The clinical variable is the approximation error of the deconvolution
rename_clin <- function(x) sub("Prediction error", "Approximation error", x, fixed = TRUE)
strip_df <- strip_df %>%
  mutate(feature = rename_clin(feature),
         key     = factor(rename_clin(as.character(key)), levels = rename_clin(levels(key))))
```

## Figure functions

Functions that select the drivers and build the panels. Nothing is drawn
here.

``` r
# ── 4. Selection of drivers in one view ──────────────────────────────────────
select_drivers <- function(view) {
  w <- weights_df %>% filter(view == !!view)
  pairs <- w %>%
    group_by(factor, taxon_id) %>%
    slice_max(abs(weight), n = MAX_CMPD_PER_BACT, with_ties = FALSE) %>%
    group_by(factor) %>%
    slice_max(abs(weight), n = N_PAIRS_BOTTOM, with_ties = FALSE) %>%
    ungroup() %>%
    rename(source_factor = factor)
  taxa <- pairs %>% arrange(match(source_factor, FACTOR_NAMES), desc(abs(weight))) %>%
    pull(taxon_id) %>% unique()
  r2 <- var_exp[FACTOR_NAMES, view]
  list(view = view, pairs = pairs, taxa = taxa, r2 = r2,
       # pairs legend: factor and R² in this view
       factor_tag = setNames(sprintf("%s \u00b7 %.1f%%", fshort(FACTOR_NAMES), r2), FACTOR_NAMES),
       # black strips: factor and its classification
       strip_tag  = setNames(sprintf("%s %s", fshort(FACTOR_NAMES), class_short[factor_classes[FACTOR_NAMES]]),
                             FACTOR_NAMES),
       # factor-score rows: factor – total R² (R² in this view)
       score_tag  = setNames(sprintf("%s \u2013 %.1f%% (%.1f%%)", fshort(FACTOR_NAMES),
                                     total_r2_per_factor[FACTOR_NAMES], r2), FACTOR_NAMES))
}

# Everything drawn on the bacterium rows: Δw, role bars, factor strips, pairs
prep_rows <- function(sel, delta) {
  taxa <- sel$taxa
  stopifnot(all(taxa %in% colnames(delta)))

  # Factor(s) selecting each bacterium, F1 … F5 in numerical order
  indicator <- sapply(FACTOR_NAMES, function(fc)
    ifelse(taxa %in% sel$pairs$taxon_id[sel$pairs$source_factor == fc], "1", "0"))
  indicator <- matrix(indicator, nrow = length(taxa),
                      dimnames = list(taxa, sel$strip_tag[FACTOR_NAMES]))

  # Share of the trajectories in which each bacterium has each role
  roles     <- taxon_role[samples, taxa, drop = FALSE]
  role_prop <- t(apply(roles, 2, function(r) table(factor(r, levels = names(role_cols))) / length(r)))

  # Pairs matrix: bacteria × metabolites, cell = factor(s) selecting the pair
  kegg <- unique(sel$pairs$kegg_id)
  m <- matrix(NA_character_, length(taxa), length(kegg), dimnames = list(taxa, kegg))
  for (i in seq_len(nrow(sel$pairs))) {
    tx <- sel$pairs$taxon_id[i]; k <- sel$pairs$kegg_id[i]; f <- sel$pairs$source_factor[i]
    cur <- m[tx, k]
    if (is.na(cur)) m[tx, k] <- f
    else if (!f %in% strsplit(cur, "/")[[1]]) m[tx, k] <- paste(cur, f, sep = "/")
  }
  # Metabolite order: "staircase" follows the first bacterium row using each metabolite
  ord <- if (METAB_ORDER == "staircase") {
    first_row <- apply(!is.na(m), 2, function(x) which(x)[1])
    order(first_row, name_or_id(kegg, CHEMnamsKEGGCMPD))
  } else order(name_or_id(kegg, CHEMnamsKEGGCMPD))
  m <- m[, ord, drop = FALSE]

  combos     <- setdiff(sort(unique(na.omit(as.vector(m)))), FACTOR_NAMES)
  combo_cols <- setNames(colorRampPalette(brewer.pal(8, "Dark2"))(max(1, length(combos)))[seq_along(combos)],
                         combos)
  list(taxa = taxa, indicator = indicator, role_prop = role_prop, m = m,
       score_labels = sel$score_tag,
       pair_cols = c(factor_cols, combo_cols),
       pair_labels = c(sel$factor_tag[FACTOR_NAMES], setNames(gsub("Factor", "F", combos), combos)),
       taxa_labels  = taxon_label_expr(taxa, 24),             # italic names (plotmath)
       metab_labels = trunc_lab(name_or_id(colnames(m), CHEMnamsKEGGCMPD), 28))
}

# ── 5. Panel A ───────────────────────────────────────────────────────────────
score_z      <- t(scale(factors_matrix))         # factors × trajectories, columns in `samples` order

build_scores <- function(cell_w, score_labels) {
  top_ha <- HeatmapAnnotation(
    `CRC stage` = anno_text(as.character(meta_aligned$CRC_stage), rot = 0, just = "center",
                            location = 0.5, gp = gpar(fontsize = fit_font(cell_w, SMALL_PT)),
                            height = unit(STAGE_MM, "mm")),
    `Approximation error` = anno_barplot(meta_aligned$pred_err, gp = gpar(fill = ERR_COL, col = NA),
                                         bar_width = 0.8, border = FALSE,
                                         axis_param = list(side = "right", gp = gpar(fontsize = 4)),
                                         height = unit(ERR_BAR_MM, "mm")),
    annotation_name_side = "left", annotation_name_gp = gpar(fontsize = SMALL_PT),
    gap = unit(0.6, "mm"))
  Heatmap(score_z, name = "z-score", col = col_z, show_heatmap_legend = FALSE,
          top_annotation = top_ha,
          cluster_columns = as.dendrogram(hc_final), column_dend_height = unit(DEND_MM, "mm"),
          cluster_rows = TRUE, show_row_dend = FALSE,           # factor order from clustering
          row_labels = score_labels[rownames(score_z)], row_names_side = "left",
          row_names_gp = gpar(fontsize = fit_font(FACTOR_ROW_MM)),
          row_title = "Factor contribution\noverall", row_title_side = "left",
          row_title_gp = gpar(fontsize = SMALL_PT), row_title_rot = 90,
          show_column_names = FALSE,
          width  = unit(n_traj * cell_w, "mm"),
          height = unit(N_FACT * FACTOR_ROW_MM, "mm"),
          border = FALSE)
}

# Pairs (ex panel C) drawn as a row annotation, so its rows are the Δw rows
anno_pairs <- function(rows, cell_w) {
  m <- rows$m; cols <- rows$pair_cols; labs <- rows$metab_labels
  fs <- fit_font(cell_w)
  AnnotationFunction(
    fun = function(index, k, n) {
      mm <- m[index, , drop = FALSE]; nr <- nrow(mm); nc <- ncol(mm)
      pushViewport(viewport(xscale = c(0, nc), yscale = c(0, nr)))
      for (i in seq_len(nr)) {
        fill <- ifelse(is.na(mm[i, ]), "white", cols[mm[i, ]])
        grid.rect(x = seq_len(nc) - 0.5, y = nr - i + 0.5, width = 1, height = 1,
                  default.units = "native", gp = gpar(fill = fill, col = "gray88", lwd = 0.3))
      }
      grid.text(labs, x = unit(seq_len(nc) - 0.5, "native"), y = unit(1, "npc") + unit(1, "mm"),
                rot = 90, just = "left", gp = gpar(fontsize = fs))
      popViewport()
    },
    var_import = list(m = m, cols = cols, labs = labs, fs = fs),
    which = "row", n = nrow(m), subsettable = FALSE,
    width = unit(ncol(m) * cell_w, "mm"))
}

build_delta <- function(rows, delta, cell_w, cell_h) {
  ind <- as.data.frame(rows$indicator, check.names = FALSE)
  left_ha <- do.call(rowAnnotation, c(
    list(Role = anno_barplot(rows$role_prop, gp = gpar(fill = role_cols, col = NA),
                             bar_width = 1, border = FALSE, axis = FALSE, which = "row",
                             width = unit(ROLE_BAR_MM, "mm"))),
    as.list(ind),
    list(col = setNames(rep(list(c("0" = "white", "1" = "black")), ncol(ind)), colnames(ind)),
         show_legend = FALSE, simple_anno_size = unit(STRIP_COL_MM, "mm"),
         annotation_name_side = "bottom", annotation_name_rot = 90,
         annotation_name_gp = gpar(fontsize = SMALL_PT),
         gap = unit(c(1, rep(0.3, N_FACT - 1)), "mm"))))
  right_ha <- rowAnnotation(
    Bacteria = anno_text(rows$taxa_labels, gp = gpar(fontsize = fit_font(cell_h)),
                         just = "left", location = unit(0.5, "mm")),
    Pairs    = anno_pairs(rows, cell_w),
    gap = unit(1.5, "mm"), show_annotation_name = FALSE)
  bottom_ha <- HeatmapAnnotation(
    Route = as.character(meta_aligned$route), col = list(Route = route_cols),
    show_legend = FALSE, simple_anno_size = unit(ROUTE_BAND_MM, "mm"),
    annotation_name_side = "right", annotation_name_gp = gpar(fontsize = SMALL_PT))

  Heatmap(t(symlog(delta[samples, rows$taxa, drop = FALSE])), name = "delta", col = col_delta,
          show_heatmap_legend = FALSE,
          left_annotation = left_ha, right_annotation = right_ha, bottom_annotation = bottom_ha,
          cluster_rows = FALSE, show_row_names = FALSE,
          column_names_side = "bottom", column_names_rot = 90,
          column_names_gp = gpar(fontsize = fit_font(cell_w, SMALL_PT)),
          width  = unit(n_traj * cell_w, "mm"),
          height = unit(length(rows$taxa) * cell_h, "mm"),
          border = FALSE)
}

HT_GAP <- unit(1.5, "mm")
build_top <- function(rows, delta, cell_w, cell_h)
  build_scores(cell_w, rows$score_labels) %v% build_delta(rows, delta, cell_w, cell_h)

# Column width fills the page width; bacterium rows shrink until B and C fit
fit_top <- function(rows, delta) {
  open_measure_device(); on.exit(dev.off())   # text annotations measure their labels when built
  n_cols <- n_traj + ncol(rows$m)
  cell_w <- CELL_W_MAX; cell_h <- BACT_ROW_MM
  for (i in 1:8) {
    ht <- build_top(rows, delta, cell_w, cell_h)
    sz <- measure_mm(ht, ht_gap = HT_GAP)
    # Metabolite names stick out above the pairs: extra room at the top if needed
    h_scores <- measure_mm(build_scores(cell_w, rows$score_labels))[["h"]]
    top_pad  <- max(0, text_mm(rows$metab_labels, fit_font(cell_w)) + 2 - h_scores)
    top_h    <- top_pad + sz[["h"]] + EXTRA_BOTTOM_MM
    fixed_w  <- sz[["w"]] - n_cols * cell_w
    new_w    <- min(CELL_W_MAX, (FIG_W_MM - 2 - fixed_w) / n_cols)
    over_h   <- top_h - (FIG_H_MM - TITLE_MM - LEGEND_ROW_MM - MIN_BOTTOM_MM)
    if (abs(new_w - cell_w) < 0.01 && (over_h <= 0 || cell_h <= MIN_CELL_MM)) break
    cell_w <- max(MIN_CELL_MM, new_w)
    if (over_h > 0) cell_h <- max(MIN_CELL_MM, cell_h - over_h / length(rows$taxa))
  }
  if (over_h > 0) message("Panel A leaves less than MIN_BOTTOM_MM for B and C: ",
                          "lower N_PAIRS_BOTTOM or MIN_BOTTOM_MM.")
  if (fit_font(cell_h) < 5 || fit_font(cell_w) < 4.5)
    message(sprintf("Small labels: bacteria %.1f pt, metabolites %.1f pt.",
                    fit_font(cell_h), fit_font(cell_w)))
  list(ht = ht, w = sz[["w"]], h = top_h, list_h = sz[["h"]], top_pad = top_pad,
       cell_w = cell_w, cell_h = cell_h)
}


# Decorations drawn on panel A once it is placed.
# Legend() measures text on a temporary device of its own; when that device closes,
# R makes the *next* open device current, which inside Quarto/knitr is knitr's own
# device, not the figure's. So all legends are built first, and the figure's device
# (dev_fig) is made current again before each decoration.
decorate_top <- function(rows, top, dev_fig = dev.cur()) {
  # z-score legend, right of the factor-score heatmap
  z_lgd <- Legend(col_fun = col_z, title = "z-score", at = c(-3, 0, 3),
                  legend_height = unit(N_FACT * FACTOR_ROW_MM - 4, "mm"), grid_width = unit(1.5, "mm"),
                  title_gp = gpar(fontsize = SMALL_PT, fontface = "bold"),
                  labels_gp = gpar(fontsize = 4.5))
  # Legend of the pairs, under them
  labs   <- unname(rows$pair_labels[names(rows$pair_cols)])
  item_w <- 2 + text_mm(labs, 4.5) + 2                    # key + label + gap, mm
  c_w    <- ncol(rows$m) * top$cell_w + 1                 # room under the pairs, to the page edge
  n_col  <- max(1, min(length(labs), floor(c_w / item_w)))
  pair_lgd <- Legend(labels = labs, legend_gp = gpar(fill = unname(rows$pair_cols)),
                     title = "Factor \u00b7 R\u00b2 in view", direction = "horizontal",
                     ncol = n_col, by_row = TRUE, title_position = "topleft",
                     title_gp = gpar(fontsize = SMALL_PT, fontface = "bold"),
                     labels_gp = gpar(fontsize = 4.5),
                     grid_height = unit(2, "mm"), grid_width = unit(2, "mm"))
  taxa_w <- text_mm(rows$taxa_labels, fit_font(top$cell_h))
  z_w    <- convertWidth(ComplexHeatmap:::width(z_lgd), "mm", valueOnly = TRUE)
  strip_names_mm <- text_mm(colnames(rows$indicator), SMALL_PT)
  if (1.5 + z_w > taxa_w + 1.5)
    message("The z-score legend may touch the metabolite names: move the legend.")

  dev.set(dev_fig)                                        # back to the figure's device
  decorate_heatmap_body("z-score", {
    draw(z_lgd, x = unit(1, "npc") + unit(1.5, "mm"), y = unit(0.5, "npc"), just = "left")
  })
  dev.set(dev_fig)
  # Caption under the factor strips
  decorate_annotation(colnames(rows$indicator)[N_FACT], {
    grid.text("Factor in which the\nbacterium is contributing",
              x = unit(1, "npc"), y = unit(0, "npc") - unit(strip_names_mm + 2.5, "mm"),
              just = c("right", "top"), gp = gpar(fontsize = SMALL_PT, lineheight = 0.9))
  })
  # Name of the stage row (ComplexHeatmap draws no name for text annotations)
  decorate_annotation("CRC stage", {
    grid.text("CRC stage", x = unit(0, "npc") - unit(1, "mm"), y = unit(0.5, "npc"),
              just = "right", gp = gpar(fontsize = SMALL_PT))
  })
  dev.set(dev_fig)
  decorate_annotation("Pairs", {
    draw(pair_lgd, x = unit(0, "npc"), y = unit(0, "npc") - unit(2, "mm"), just = c("left", "top"))
  })
  dev.set(dev_fig)
}

# ── 6. Legends row ───────────────────────────────────────────────────────────
make_legends_row <- function(delta_label) {
  lg <- list(title_gp = gpar(fontsize = 6, fontface = "bold"), labels_gp = gpar(fontsize = 5),
             grid_height = unit(2.5, "mm"), grid_width = unit(2.5, "mm"))
  route_lgd <- do.call(Legend, c(list(
    title = "Route", labels = sub("_", " ", names(route_cols)), legend_gp = gpar(fill = route_cols),
    nrow = 2, by_row = TRUE, direction = "horizontal", title_position = "leftcenter"), lg))
  delta_lgd <- do.call(Legend, c(list(
    title = delta_label, col_fun = col_delta, at = symlog(breaks_vec),
    labels = signif(breaks_vec, 2), direction = "horizontal",
    legend_width = unit(42, "mm"), title_position = "topcenter"), lg))
  role_lgd <- do.call(Legend, c(list(
    title = "Role across\ntrajectories", labels = role_labels[names(role_cols)],
    legend_gp = gpar(fill = role_cols), nrow = 4, by_row = FALSE,
    direction = "horizontal", title_position = "leftcenter"), lg))
  packLegend(route_lgd, delta_lgd, role_lgd, direction = "horizontal", gap = unit(6, "mm"))
}

# ── 7. Panel B: UMAP ─────────────────────────────────────────────────────────
STAGE_SHAPES <- c("i" = 16, "ii" = 17, "iii" = 15, "iv" = 18, "0" = 21)
p_umap <- ggplot(umap_df, aes(UMAP1, UMAP2)) +
  geom_point(aes(colour = route, shape = CRC_stage), size = 1.8, alpha = 0.85) +
  geom_text_repel(aes(label = sample), size = 2.1, max.overlaps = 20,
                  segment.size = 0.2, min.segment.length = 0.1) +
  scale_colour_manual(values = route_cols, guide = "none") +   # route legend: legends row
  scale_shape_manual(values = STAGE_SHAPES) +
  labs(title = "Factor space (UMAP)", shape = "Attractor\nstage") +
  theme_classic(base_size = 7) +
  (if (packageVersion("ggplot2") >= "3.5.0")
     theme(legend.position = "inside", legend.position.inside = c(0.99, 0.99))
   else theme(legend.position = c(0.99, 0.99))) +
  theme(legend.justification = c(1, 1), legend.key.size = unit(2.5, "mm"),
        legend.title = element_text(size = 6), legend.text = element_text(size = 5.5),
        plot.margin = margin(4, 2, 2, 2, "mm"))

# ── 8. Panel C: DIABLO strip, this view's block on top, clinical below ───────
# Display labels only: the block names (trajectory, convergence) are internal
block_short <- c(trajectory = "Reconstruction\ncontrast", convergence = "Residual\ncontrast",
                 clinical = "Clinical")

# Labels of panel C: "taxon | metabolite" with the taxon in italics (plotmath);
# clinical variables upright
strip_label <- function(x, n_chars, bold = STRIP_LABEL_BOLD) {
  f <- sub("^.*___", "", x)
  as.expression(lapply(strsplit(f, " | ", fixed = TRUE), function(p) {
    if (length(p) < 2) return(segments_call(list(text = trunc_lab(p[1], n_chars), italic = FALSE), bold))
    sp <- if (STRIP_DROP_STRAIN) sub("^(\\S+ \\S+).*$", "\\1", p[1]) else p[1]
    s  <- taxon_segments(sp)
    s  <- list(text = c(s$text, paste0(" | ", paste(p[-1], collapse = " | "))), italic = c(s$italic, FALSE))
    segments_call(trunc_segments(s, n_chars), bold)
  }))
}

make_strip <- function(view_block) {
  d <- strip_df %>% filter(block %in% c(view_block, "clinical")) %>% droplevels()
  ggplot(d, aes(r, key, fill = top_group, alpha = selected)) +
    geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.2) +
    geom_col(width = 0.75) +
    facet_grid(block ~ component, scales = "free_y", space = "free_y",   # equal row heights
               labeller = labeller(block     = as_labeller(block_short),
                                   component = as_labeller(function(x) paste("Comp.", x)))) +
    scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.3), guide = "none") +
    scale_fill_manual(values = route_cols, name = "Route (highest)",
                      guide = if (STRIP_ROUTE_LEGEND) guide_legend(nrow = 2) else "none") +
    scale_x_continuous(limits = c(-1, 1), breaks = c(-1, 0, 1)) +
    scale_y_discrete(labels = function(x) strip_label(x, STRIP_CHARS)) +
    labs(x = "Correlation with DIABLO component", y = NULL) +
    theme_bw(base_size = 6) +
    theme(axis.text.y     = element_text(size = STRIP_LABEL_PT,
                                         face = if (STRIP_LABEL_BOLD) "bold" else "plain"),
          axis.text.x     = element_text(size = 5),
          strip.text      = element_text(size = 6, face = "bold"),
          panel.spacing   = unit(1.5, "mm"),
          legend.position = "bottom",
          legend.key.size = unit(2.5, "mm"),
          legend.title    = element_text(size = 5.5, face = "bold"),
          legend.text     = element_text(size = 5),
          plot.margin     = margin(4, 1, 1, 1, "mm"))
}

# ── 9. One figure for one view ───────────────────────────────────────────────
make_figure <- function(view, delta, view_label, delta_label, diablo_block) {
  sel  <- select_drivers(view)
  rows <- prep_rows(sel, delta)
  top  <- quiet_encoding(fit_top(rows, delta))
  cat(sprintf("%s: %d bacteria \u00d7 %d metabolites | columns %.2f mm, bacterium rows %.2f mm | A %.0f \u00d7 %.0f mm, B/C %.0f mm high\n",
              view_label, length(rows$taxa), ncol(rows$m), top$cell_w, top$cell_h,
              top$w, top$h, FIG_H_MM - TITLE_MM - top$h - LEGEND_ROW_MM))
  legends <- quiet_encoding(make_legends_row(delta_label))
  list(sel = sel, rows = rows, top = top, legends = legends,
       strip = make_strip(diablo_block),
       title = sprintf("%s \u00b7 total R\u00b2 = %.1f %%", view_label, total_var[[view]]))
}

panel_letter <- function(l, y_mm = 1) {
  grid.text(l, x = unit(1, "mm"), y = unit(1, "npc") - unit(y_mm, "mm"),
            just = c("left", "top"), gp = gpar(fontsize = 9, fontface = "bold"))
}


draw_figure <- function(fig) {
  dev_fig <- dev.cur()                       # the device this figure is drawn on
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(
    nrow = 4, ncol = 2,
    heights = unit(c(TITLE_MM, fig$top$h, LEGEND_ROW_MM, 1), c("mm", "mm", "mm", "null")),
    widths  = unit(c(BOTTOM_LEFT_FRAC, 1 - BOTTOM_LEFT_FRAC), "null"))))

  pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 1:2))
  grid.text(fig$title, x = unit(1, "mm"), just = "left", gp = gpar(fontsize = 8, fontface = "bold"))
  popViewport()

  # A: the heatmap list in a viewport of exactly its measured size
  pushViewport(viewport(layout.pos.row = 2, layout.pos.col = 1:2))
  pushViewport(viewport(x = unit(1, "mm"), y = unit(1, "npc") - unit(fig$top$top_pad, "mm"),
                        width = unit(fig$top$w, "mm"), height = unit(fig$top$list_h, "mm"),
                        just = c("left", "top")))
  draw(fig$top$ht, newpage = FALSE, ht_gap = HT_GAP)
  decorate_top(fig$rows, fig$top, dev_fig)
  popViewport()
  panel_letter("A")
  popViewport()

  pushViewport(viewport(layout.pos.row = 3, layout.pos.col = 1:2))
  dev.set(dev_fig)
  draw(fig$legends, x = unit(1, "mm"), just = "left")
  popViewport()

  pushViewport(viewport(layout.pos.row = 4, layout.pos.col = 1))
  g_umap <- ggplotGrob(p_umap); dev.set(dev_fig)
  grid.draw(g_umap)
  panel_letter("B")
  popViewport()

  pushViewport(viewport(layout.pos.row = 4, layout.pos.col = 2))
  g_strip <- ggplotGrob(fig$strip); dev.set(dev_fig)
  grid.draw(g_strip)
  panel_letter("C")
  popViewport()
}
```

## Build the two figures

Selection of the drivers and fitting of panel A to the page, for each
view. The printed line gives the cell sizes and panel heights.

``` r
# diablo_block: internal block keys of strip_df, set by document 02 (chunk diablo3-fit,
# list X3). They are never shown: block_short (section 8) turns them into
# "Reconstruction contrast" and "Residual contrast" in panel C.
fig_rec <- make_figure(VIEW_TRAJ, delta_w_traj,
                       view_label   = "Reconstruction contrast view (estimate \u2212 start)",
                       delta_label  = "\u0394w = wHat \u2212 wStart",
                       diablo_block = "trajectory")
```

    Reconstruction contrast view (estimate − start): 15 bacteria × 24 metabolites | columns 2.12 mm, bacterium rows 3.20 mm | A 178 × 103 mm, B/C 126 mm high

``` r
fig_res <- make_figure(VIEW_CNVRGNZ, delta_w_conv,
                       view_label   = "Residual contrast view (estimate \u2212 reference)",
                       delta_label  = "\u0394w = wHat \u2212 wRef",
                       diablo_block = "convergence")
```

    Residual contrast view (estimate − reference): 19 bacteria × 26 metabolites | columns 2.06 mm, bacterium rows 3.20 mm | A 178 × 116 mm, B/C 113 mm high

## Reconstruction contrast view

``` r
draw_figure(fig_rec)
```

![Driver figure, reconstruction contrast view (wHat −
wStart).](figures/github/6_3_draw_multipanel_figure-multi-panel-fig-reconstruction-contrast-1.png)

## Residual contrast view

``` r
draw_figure(fig_res)
```

![Driver figure, residual contrast view (wHat −
wRef).](figures/github/6_3_draw_multipanel_figure-multi-panel-fig-residual-contrast-1.png)

## Save the figures (PDF and SVG)

The same figures, saved at 180 × 250 mm: PDF and SVG named by the number
of routes (Inkscape) in `figures/`, and, for the 7-route manuscript
version, the two PDFs to upload to Overleaf in `figures/overleaf/` under
fixed names.

``` r
# PDF through cairo (keeps \u0394, \u2212 and \u00b2 as text) and SVG (editable in Inkscape)
save_figure <- function(fig, file_stem) {
  pdf_dev <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
  pdf_dev(paste0(file_stem, ".pdf"), width = FIG_W_MM / 25.4, height = FIG_H_MM / 25.4)
  draw_figure(fig); invisible(dev.off())
  if (requireNamespace("svglite", quietly = TRUE)) {
    svglite::svglite(paste0(file_stem, ".svg"), width = FIG_W_MM / 25.4, height = FIG_H_MM / 25.4)
  } else {
    grDevices::svg(paste0(file_stem, ".svg"), width = FIG_W_MM / 25.4, height = FIG_H_MM / 25.4)
  }
  draw_figure(fig); invisible(dev.off())
  cat("Saved", paste0(file_stem, c(".pdf", ".svg")), sep = "\n  ")
}

# Copies named by the number of routes (7 and 6 routes do not overwrite each other)
FIG_PREFIX <- file.path(FIG_DIR, sprintf("mofa_dgrnlr_k%d", HC_K))
save_figure(fig_rec, paste0(FIG_PREFIX, "_drivers_reconstruction_contrast"))
```

    Saved
      C:/deconvolve_FULLvignette-main/docs/ResultsCRC/6_Latent_factors_capture_coordinated_microbial_metabolic_trajectory_patterns/figures/mofa_dgrnlr_k7_drivers_reconstruction_contrast.pdf
      C:/deconvolve_FULLvignette-main/docs/ResultsCRC/6_Latent_factors_capture_coordinated_microbial_metabolic_trajectory_patterns/figures/mofa_dgrnlr_k7_drivers_reconstruction_contrast.svg

``` r
save_figure(fig_res, paste0(FIG_PREFIX, "_drivers_residual_contrast"))
```

    Saved
      C:/deconvolve_FULLvignette-main/docs/ResultsCRC/6_Latent_factors_capture_coordinated_microbial_metabolic_trajectory_patterns/figures/mofa_dgrnlr_k7_drivers_residual_contrast.pdf
      C:/deconvolve_FULLvignette-main/docs/ResultsCRC/6_Latent_factors_capture_coordinated_microbial_metabolic_trajectory_patterns/figures/mofa_dgrnlr_k7_drivers_residual_contrast.svg

``` r
# Overleaf: fixed names, manuscript version (7 routes) only
if (HC_K == 7L) {
  for (v in c("reconstruction_contrast", "residual_contrast")) {
    from <- paste0(FIG_PREFIX, "_drivers_", v, ".pdf")
    to   <- file.path(FIG_OVERLEAF_DIR, sprintf("mofa_drivers_%s.pdf", v))
    stopifnot(file.copy(from, to, overwrite = TRUE))
    cat("For Overleaf:", to, "\n")
  }
}
```

    For Overleaf: C:/deconvolve_FULLvignette-main/docs/ResultsCRC/6_Latent_factors_capture_coordinated_microbial_metabolic_trajectory_patterns/figures/overleaf/mofa_drivers_reconstruction_contrast.pdf 
    For Overleaf: C:/deconvolve_FULLvignette-main/docs/ResultsCRC/6_Latent_factors_capture_coordinated_microbial_metabolic_trajectory_patterns/figures/overleaf/mofa_drivers_residual_contrast.pdf 

``` r
sessionInfo()
```

    R version 4.6.1 (2026-06-24 ucrt)
    Platform: x86_64-w64-mingw32/x64
    Running under: Windows 11 x64 (build 26200)

    Matrix products: default
      LAPACK version 3.12.1

    locale:
    [1] LC_COLLATE=Czech_Czechia.utf8  LC_CTYPE=Czech_Czechia.utf8   
    [3] LC_MONETARY=Czech_Czechia.utf8 LC_NUMERIC=C                  
    [5] LC_TIME=Czech_Czechia.utf8    

    time zone: Europe/Prague
    tzcode source: internal

    attached base packages:
    [1] grid      stats     graphics  grDevices utils     datasets  methods  
    [8] base     

    other attached packages:
     [1] readr_2.2.0           knitr_1.51            umap_0.2.10.0        
     [4] circlize_0.4.18       ComplexHeatmap_2.28.0 RColorBrewer_1.1-3   
     [7] ggrepel_0.9.8         tibble_3.3.1          tidyr_1.3.2          
    [10] dplyr_1.2.1           mixOmics_6.36.0       ggplot2_4.0.3        
    [13] lattice_0.22-9        MASS_7.3-65           MOFA2_1.22.1         

    loaded via a namespace (and not attached):
     [1] tidyselect_1.2.1      farver_2.1.2          filelock_1.0.3       
     [4] S7_0.2.2              fastmap_1.2.0         digest_0.6.39        
     [7] lifecycle_1.0.5       cluster_2.1.8.2       Cairo_1.7-0          
    [10] magrittr_2.0.5        compiler_4.6.1        rlang_1.3.0          
    [13] tools_4.6.1           igraph_2.3.2          yaml_2.3.12          
    [16] corrplot_0.95         labeling_0.4.3        askpass_1.2.1        
    [19] S4Arrays_1.12.1       rARPACK_0.11-0        reticulate_1.46.0    
    [22] DelayedArray_0.38.2   plyr_1.8.9            abind_1.4-8          
    [25] BiocParallel_1.46.0   HDF5Array_1.40.0      Rtsne_0.17           
    [28] withr_3.0.2           purrr_1.2.2           BiocGenerics_0.58.1  
    [31] stats4_4.6.1          colorspace_2.1-2      Rhdf5lib_2.0.0       
    [34] scales_1.4.0          iterators_1.0.14      cli_3.6.6            
    [37] ellipse_0.5.0         rmarkdown_2.31        crayon_1.5.3         
    [40] generics_0.1.4        otel_0.2.0            rstudioapi_0.19.0    
    [43] RSpectra_0.16-2       tzdb_0.5.0            reshape2_1.4.5       
    [46] rjson_0.2.23          rhdf5_2.56.1          stringr_1.6.0        
    [49] parallel_4.6.1        XVector_0.52.0        matrixStats_1.5.0    
    [52] basilisk_1.24.0       vctrs_0.7.3           Matrix_1.7-5         
    [55] jsonlite_2.0.0        dir.expiry_1.20.0     hms_1.1.4            
    [58] IRanges_2.46.0        GetoptLong_1.1.1      S4Vectors_0.50.2     
    [61] clue_0.3-68           systemfonts_1.3.2     h5mread_1.4.1        
    [64] foreach_1.5.2         glue_1.8.1            codetools_0.2-20     
    [67] cowplot_1.2.0         uwot_0.2.5            shape_1.4.6.1        
    [70] stringi_1.8.7         gtable_0.3.6          pillar_1.11.1        
    [73] htmltools_0.5.9       rhdf5filters_1.24.1   openssl_2.4.1        
    [76] R6_2.6.1              textshaping_1.0.5     doParallel_1.0.17    
    [79] evaluate_1.0.5        png_0.1-9             pheatmap_1.0.13      
    [82] corpcor_1.6.10        Rcpp_1.1.1-1.1        svglite_2.2.2        
    [85] gridExtra_2.3         SparseArray_1.12.3    xfun_0.59            
    [88] MatrixGenerics_1.24.0 forcats_1.0.1         pkgconfig_2.0.3      
    [91] GlobalOptions_0.1.4  

# References

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-mofa2" class="csl-entry">

Argelaguet, Ricard, Damien Arnol, Danila Bredikhin, et al. 2020. “MOFA+:
A Statistical Framework for Comprehensive Integration of Multi-Modal
Single-Cell Data.” *Genome Biology* 21 (1): 111.
<https://doi.org/10.1186/s13059-020-02015-1>.

</div>

</div>
