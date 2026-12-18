# Metabolite-level contributions reveal how individual taxa shape the reconstructed metabolic profile


- [Workflow overview](#workflow-overview)
- [Inputs](#inputs)
- [Outputs](#outputs)
- [Assumptions](#assumptions)
- [Methodological decisions](#methodological-decisions)
- [Main functions](#main-functions)
- [Analysis](#analysis)
  - [Packages and settings](#packages-and-settings)
  - [Load inputs](#load-inputs)
  - [Choosing the references](#choosing-the-references)
  - [Per-pair analysis](#per-pair-analysis)
  - [Panel A: abundances](#panel-a-abundances)
  - [Panel B: metabolic potential](#panel-b-metabolic-potential)
  - [Figures](#figures)
    - [Best-approximated
      reconstruction](#best-approximated-reconstruction)
    - [Worst-approximated
      reconstruction](#worst-approximated-reconstruction)
  - [Contribution of the Extra taxa to the metabolic
    shifts](#contribution-of-the-extra-taxa-to-the-metabolic-shifts)
  - [Decomposition of one metabolite by
    taxon](#decomposition-of-one-metabolite-by-taxon)
  - [Contributions of one taxon to the metabolic
    profile](#contributions-of-one-taxon-to-the-metabolic-profile)
  - [Export of the LaTeX tables](#export-of-the-latex-tables)
  - [Numbers for the text](#numbers-for-the-text)
  - [Session information](#session-information)

This workflow examines the reconstruction of one healthy starting
community at the level of its individual taxa and metabolites. For two
contrasting references of the same individual, the best-approximated and
the worst-approximated one, it shows which taxa change (relative
abundance of the start, the reconstruction and the reference) and how
these changes translate into the predicted metabolic potential, and it
decomposes the shift of single metabolites by taxon. It uses the
reusable composition profiles, approximation errors and the
taxon-specific metabolic-potential matrix produced by the earlier
workflows; no reconstruction is repeated.

Save this document in
`docs/ResultsCRC/2_Dissecting_reference-guided_reconstruction_at_the_individual_level/2_1_Metabolite_level_contributions/`.
The default `work_dir: "../../../.."` resolves the repository root
relative to this document; an absolute repository path can also be
supplied. All other path parameters are relative to `work_dir`. Tables
are exported to `output_dir`; figures are exported to
`chapter_dir/figures/`. Upload the rendered `.md` and `figures/`
together with the `.qmd`, preserving their relative locations.

# Workflow overview

```mermaid
flowchart TD
    A["Approximation errors"] --> B["Best and worst<br>reference of the individual"]
    C["Compositions<br>w start, w ref, w hat"] --> D["Per taxon: group and<br>change of abundance"]
    B --> D
    E["S matrix"] --> F["Metabolic potential d = S w<br>and contributions S x w"]
    C --> F
    D --> G["Panel A: modulated taxa<br>and selected extras"]
    F --> H["Panel B: metabolites with the<br>largest required shift"]
    G --> I["Figure: panels A and B"]
    H --> I
    F --> J["Extras and metabolite shifts"]
    F --> K["Decomposition of one metabolite<br>and contributions of one taxon"]
    J --> L["Tables (TSV, LaTeX)"]
    K --> L
```

# Inputs

No analysis objects need to be present in the R environment before
execution.

| Input | File / object | Description |
|----|----|----|
| Bacterial compositions | `data/pairwise_reconstruction_composition_profiles.rdata`: `W_start`, `W_ref`, `W_hat` | Taxa × healthy and taxa × reference matrices; taxa × healthy × reference reconstruction array (weights sum to 100). |
| Approximation errors | `data/pairwise_reconstruction_errors_and_distances.rdata`: `pred_err_matrix` | Healthy × CRC-reference errors; used to choose the best and the worst reference of the individual. `Ddist` and `Wdist` are loaded but not used. |
| S matrix | `data/Smat2026.rda`: `Smat2026` | Taxon-specific metabolic potential (compounds × taxa). Taxa of the composition space that are not columns of `Smat2026` (phages) never have abundance and are dropped. |
| Predefined Extra taxa | `extras_exp1_b_reverse_23bacteria_segata2019_16fusobactAGORA773.rda`, `probiotics.10.rda` | `EXTRAS <- unique(c(extras_exp1_b_reverse, probiotics))`; searched in `data/` including `data/toBeRevised/`. |
| Taxon names | `data/newNAMS.rda`: object `newNAMS` | Named character vector, taxon ID → name. |
| Compound names | `data/CHEMnamsKEGGCMPD.rda`: object `CHEMnamsKEGGCMPD` | Named character vector, KEGG compound ID → name (the file also holds the inverse `CHEMnamsKEGGCMPD_inv`, which is not used). |

# Outputs

Tables are written to `results/`, figures to `figures/`. `<pair>` is
`<individual>_<reference>`, e.g. `hea27_pat6`.

| Output | Type | Description |
|----|----|----|
| `individual_reference_errors.tsv` | TSV | Approximation error of the individual for every CRC reference, its rank and the role (best / worst). |
| `taxon_changes_<pair>.tsv` | TSV | Every taxon with non-zero abundance in the start, reconstruction or reference: abundances, change, group (Extra, Shared, Start-specific, Reference-specific) and trajectory (increased, decreased, removed, unchanged, introduced). |
| `panel_A_data_<pair>.tsv` | TSV | Rows of the heat map: block (modulated taxa, selected extras), display order and the three abundances. |
| `metabolite_profiles_<pair>.tsv` | TSV | All compounds: `d_start`, `d_ref`, `d_hat`, required shift, contribution of the Extra taxa and whether the compound is shown in panel B. |
| `Fig_AB_<pair>.pdf`, `.png` | PDF, PNG | Panel A (abundances) and panel B (metabolic potential) of the pair; PNG at `png_dpi`, PDF is vector. |
| `extras_metabolite_shifts_<pair>.tsv` | TSV | Metabolites whose required shift is largely accounted for by the Extra taxa (table reference only). |
| `decomposition_<KEGG>_<pair>.tsv` | TSV | All taxa with a non-zero change in their contribution to the focus metabolite (table reference only). |
| `taxon_contributions_<taxon>_<pair>.tsv` | TSV | All compounds with the contribution change of the focus taxon and whether they pass the selection (table reference only). |
| `table_extras_metabolite_shifts_<pair>.tex`, `table_decomposition_<KEGG>_<pair>.tex`, `table_taxon_contributions_<taxon>_<pair>.tex` | LaTeX | The three tables with caption, label and footnote. |
| `text_values_<pair>.tsv` | TSV | Numbers needed to describe the pair in the text. |
| `sessionInfo.txt` | Text | R version, platform and package information. |

# Assumptions

- The reference-selection workflow has produced the two reusable
  `.rdata` files; their taxon and sample dimensions are named and
  consistent.
- The metabolic potential of a composition is linear,
  $\mathbf{d} = \mathbf{S}\,\mathbf{w}$ (weights in per cent), so the
  contribution of taxon $j$ to compound $m$ is $C_{mj} = S_{mj}\,w_j$
  and the contributions add up to $d_m$. $d_\mathrm{Start}$,
  $d_\mathrm{Hat}$ and $d_\mathrm{Ref}$ are computed from
  $\mathbf{w}_\mathrm{start}$, $\mathbf{w}_\mathrm{hat}$ and
  $\mathbf{w}_\mathrm{ref}$.
- An Extra taxon is a member of the predefined Extras list that is
  absent from the starting community. Taxa that are absent from the
  starting community can enter the reconstruction only as Extras; this
  is checked.
- A taxon is *present* in a profile if its abundance is greater than 0.
- Required packages: `dplyr`, `tidyr`, `ggplot2`, `cowplot`, `knitr`,
  `ComplexHeatmap`, `circlize` (Bioconductor:
  `BiocManager::install("ComplexHeatmap")`).

# Methodological decisions

| Decision | Rationale / interpretation |
|----|----|
| Which references are shown | `references: "auto"`: the references with the lowest and the highest approximation error of the individual (`pred_err_matrix`). Two reference IDs can be given instead (best, then worst). |
| Taxon groups | *Extra*: predefined extra absent from the start. *Shared*: present in start and reference. *Start-specific*: present in the start, absent from the reference. *Reference-specific*: absent from the start, present in the reference (not an Extra). |
| Taxon trajectory | Taxa present in the start: *removed* (absent from the reconstruction), *increased* or *decreased* (change larger than `unchanged_tolerance` percentage points), otherwise *unchanged*. Extras that receive a non-zero abundance are *introduced*. |
| Panel A, upper block | Taxa that are not Extras and whose abundance differs by more than `change_threshold` (3.5) percentage points between any two of the three profiles, ordered by hierarchical clustering (complete linkage on the three abundances). |
| Panel A, lower block | Extras with a reconstructed abundance above `extras_min` (0.1 %), ordered by their reconstructed abundance. |
| Panel B | The `n_shift_metabolites` (40) compounds with the largest required shift $\lvert d_\mathrm{Ref}-d_\mathrm{Start}\rvert$ plus the `discussed_metabolites` (sulfite, D-alanine, malonyl-CoA, thioredoxin), ordered by their reference value. |
| Contribution change | $\Delta C_{mj} = C^\mathrm{Hat}_{mj}-C^\mathrm{Start}_{mj} = S_{mj}(w^\mathrm{Hat}_j-w^\mathrm{Start}_j)$; shares are $100\,\Delta C/(d_\mathrm{Ref}-d_\mathrm{Start})$ (% of the required shift). Contributions of several taxa are summed. |
| Metabolites with a substantial contribution of Extras | The Extras explain between `extra_share_min` and `extra_share_max` % of the required shift, the required shift is at least `extra_min_shift` in magnitude, $d_\mathrm{Start}$ and $d_\mathrm{Ref}$ have the same sign, and the reconstructed value is within `extra_max_residual` of the required shift from the reference ($\lvert d_\mathrm{Hat}-d_\mathrm{Ref}\rvert \le$ `extra_max_residual` × $\lvert d_\mathrm{Ref}-d_\mathrm{Start}\rvert$). Sorted by the share. |
| Decomposition of one metabolite | All taxa with a non-zero $\Delta C$ for `focus_metabolite`; the `n_focus_taxa` taxa with the largest positive contribution are printed in the table. |
| Contributions of one taxon | Compounds for which the start value is small relative to the reference ($\lvert d_\mathrm{Start}\rvert/\lvert d_\mathrm{Ref}\rvert \le$ `taxon_start_ratio_max`), the required shift and the reference value exceed `taxon_min_abs` in magnitude, and the contribution of `focus_taxon` acts in the direction of the reference and accounts for at least `taxon_min_share` % of the required shift. Sorted by the share. |
| Table pair | The three tables are computed for `table_reference` (“best”, “worst” or a reference ID). |
| Figure size | `fig_width_in` × `fig_height_in` (18 × 13.8 in) for every pair, so that all figures have the same scale; PNG at 300 dpi, PDF in vector form. |

# Main functions

| Function / source | Role |
|----|----|
| `find_input()` | Locate an input file in the chapter folder or in `data/`. |
| `analyse_pair()` | Per-taxon table, $\mathbf{d}$ vectors and contribution changes of one start–reference pair. |
| `panel_A_data()` | Select and order the rows of panel A. |
| `draw_panel_A()`, `draw_panel_B()` | ComplexHeatmap heat map of the abundances and lollipop plot of the metabolic potential. |
| `taxon_label_expr()`, `latex_taxon()` | Taxon names with the italics of the convention (plotmath and LaTeX). |
| `write_tex_table()` | Write a table with caption, label and footnote to `.tex`. |
| `write.table()`, `sessionInfo()` | Export tables and the execution environment. |

# Analysis

## Packages and settings

``` r
library(dplyr)
```

    Attaching package: 'dplyr'

    The following objects are masked from 'package:stats':

        filter, lag

    The following objects are masked from 'package:base':

        intersect, setdiff, setequal, union

``` r
library(tidyr)
library(ggplot2)
library(cowplot)
library(knitr)
library(grid)
suppressPackageStartupMessages({
  library(ComplexHeatmap)
  library(circlize)
})

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

individual <- params$individual
change_threshold <- params$change_threshold
extras_min <- params$extras_min
unchanged_tolerance <- params$unchanged_tolerance
n_shift_metabolites <- params$n_shift_metabolites
discussed_metabolites <- unlist(params$discussed_metabolites)
png_dpi <- params$png_dpi

# size of the figure (inches)
fig_width_in <- params$fig_width_in
fig_height_in <- params$fig_height_in
# Layout of the manuscript figure: positions in points (1/72 in) on the 18 x 13.8 in page, measured from the top left corner.
# The values were read from the two figures of the manuscript (hea27 with pat19 and with pat6) and then fixed.
lay <- list(
  letter_size = 30, letter_top = 20.2,                 # panel letters
  A_rows_total_mm = 265.1, A_rows_extra = 2.27,        # heat maps: row height = total / (rows + extra), so fewer rows give taller rows
  A_gap_rows = 1.404,                                  # gap between the two blocks, in row heights
  A_body_bottom = 804.9,                               # bottom of the heat maps (the same for all pairs)
  A_viewport_offset = 7.6,                             # offset between the heat map body and its drawing viewport
  A_label_w = 341.3,                                   # from the letter A to the left edge of the heat map cells (taxon names)
  A_names_pad_mm = 0.8,                                # extra space between the heat map and the column names
  A_gap_right = 12.8,                                  # from the right edge of the heat map cells to the end of panel A
  A_legend_center = 494.1,                             # centre of the colour legend of panel A (the same place for all pairs)
  AB_span = 632.9,                                     # the figure is centred; panel B (from its letter to the right edge of its plot) is this wide
  B_first_row = 58.7,                                  # centre of the first metabolite row of panel B
  B_row_pitch = 17.5,                                  # distance between two metabolite rows of panel B
  B_panel_left = 257.85,                               # left edge of the plotting area of panel B, measured from the letter B
  B_panel_w = 374.5,                                   # width of the plotting area of panel B (the same for all pairs)
  B_title_gap = 65.3,                                  # space between the tick labels and the axis title of panel B
  B_legend_gap = 28.8)                                 # space between the axis title and the legend of panel B

write_tsv_result <- function(df, file) {
  write.table(df, file.path(output_dir, file), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}
```

## Load inputs

``` r
# search an input file in the chapter folder and in data/ (recursively, so that data/toBeRevised is covered)
find_input <- function(name) {
  hits <- list.files(c(chapter_dir, data_dir), pattern = paste0("^", gsub("\\.", "\\\\.", name), "$"),
                     recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  if (!length(hits)) stop("Input file not found: ", name, "\n  searched in: ", chapter_dir, " and ", data_dir)
  hits[1]
}

# W_start: taxa x healthy; W_ref: taxa x CRC references; W_hat: taxa x healthy x CRC references
load(find_input("pairwise_reconstruction_composition_profiles.rdata"))
load(find_input("pairwise_reconstruction_errors_and_distances.rdata"))   # pred_err_matrix (and Ddist, Wdist, unused)

e_s <- new.env(); load(find_input("Smat2026.rda"), envir = e_s)
Smat <- e_s$Smat2026

e_n <- new.env(); load(find_input("newNAMS.rda"), envir = e_n)            # newNAMS: taxon ID -> name
newNAMS <- e_n$newNAMS
e_c <- new.env(); load(find_input("CHEMnamsKEGGCMPD.rda"), envir = e_c)    # CHEMnamsKEGGCMPD: KEGG compound ID -> name
CHEMnams <- e_c$CHEMnamsKEGGCMPD

# predefined Extras = unique(c(extras_exp1_b_reverse, probiotics))
e_x <- new.env()
load(find_input("extras_exp1_b_reverse_23bacteria_segata2019_16fusobactAGORA773.rda"), envir = e_x)
load(find_input("probiotics.10.rda"), envir = e_x)
EXTRAS <- unique(as.character(c(e_x$extras_exp1_b_reverse, e_x$probiotics)))
stopifnot(length(EXTRAS) > 0)

# taxa used: columns of S that are in the composition space (phages of the composition space are not in S)
taxa <- intersect(rownames(W_ref), colnames(Smat))
dropped <- setdiff(rownames(W_ref), taxa)
used_w <- c(W_start[dropped, ], W_ref[dropped, ], W_hat[dropped, , ])
stopifnot(all(used_w == 0))   # the taxa that are dropped never have abundance
cat(length(taxa), "taxa used;", length(dropped), "taxa of the composition space without S column\n")
```

    313 taxa used; 7 taxa of the composition space without S column

``` r
stopifnot(individual %in% colnames(W_start), all(discussed_metabolites %in% rownames(Smat)))

taxon_name <- function(id) { nm <- unname(newNAMS[as.character(id)]); nm[is.na(nm)] <- as.character(id)[is.na(nm)]; nm }
met_name   <- function(id) { nm <- unname(CHEMnams[as.character(id)]);  nm[is.na(nm)] <- as.character(id)[is.na(nm)]; nm }
```

## Choosing the references

The reconstruction of one individual is available for every CRC
reference. The reference with the lowest approximation error is the
best-approximated one, the reference with the highest error the
worst-approximated one (`references: "auto"`); two reference IDs in
`references` override this.

``` r
err_ind <- pred_err_matrix[individual, ]
refs <- if (identical(unlist(params$references), "auto")) {
  c(best = names(which.min(err_ind)), worst = names(which.max(err_ind)))
} else {
  setNames(unlist(params$references), c("best", "worst"))
}
stopifnot(length(refs) == 2, all(refs %in% colnames(W_ref)))

ref_errors <- data.frame(individual = individual, reference = names(err_ind), error = as.numeric(err_ind)) %>%
  mutate(rank = rank(error, ties.method = "min"),
         role = case_when(reference == refs["best"] ~ "best",
                          reference == refs["worst"] ~ "worst",
                          TRUE ~ "")) %>%
  arrange(rank)
write_tsv_result(ref_errors, "individual_reference_errors.tsv")

table_ref <- switch(params$table_reference, best = refs[["best"]], worst = refs[["worst"]], params$table_reference)
stopifnot(table_ref %in% refs)

kable(ref_errors %>% filter(role != "") %>% mutate(error = round(error, 4)),
      caption = paste0("Best and worst approximated reference of ", individual, "."))
```

| individual | reference |  error | rank | role  |
|:-----------|:----------|-------:|-----:|:------|
| hea27      | pat6      | 0.0157 |    1 | best  |
| hea27      | pat19     | 0.2024 |   22 | worst |

Best and worst approximated reference of hea27.

## Per-pair analysis

For one start–reference pair `analyse_pair()` returns the abundances (in
%) with the taxon group and trajectory, the three metabolic-potential
vectors $\mathbf{d}$ and the per-taxon change of contribution
$\Delta C_{mj}$.

``` r
analyse_pair <- function(ind, ref) {
  ws <- W_start[taxa, ind]; wr <- W_ref[taxa, ref]; wh <- W_hat[taxa, ind, ref]
  S <- Smat[, taxa, drop = FALSE]
  d_start <- drop(S %*% ws); d_ref <- drop(S %*% wr); d_hat <- drop(S %*% wh)
  names(d_start) <- names(d_ref) <- names(d_hat) <- rownames(Smat)

  is_extra <- taxa %in% EXTRAS
  # taxa absent from the start can only enter the reconstruction as Extras
  stopifnot(all(wh[ws == 0 & !is_extra] == 0))

  tx <- data.frame(id = taxa, taxon = taxon_name(taxa), w_start = ws, w_ref = wr, w_hat = wh,
                   is_extra = is_extra, stringsAsFactors = FALSE)
  tx$change <- tx$w_hat - tx$w_start
  tx$group <- with(tx, case_when(
    is_extra & w_start == 0 ~ "Extra",
    w_start > 0 & w_ref > 0 ~ "Shared",
    w_start > 0 ~ "Start-specific",
    w_ref > 0 ~ "Reference-specific",
    TRUE ~ "Absent"))
  tx$trajectory <- with(tx, case_when(
    w_start == 0 & w_hat > 0 ~ "introduced",
    w_start > 0 & w_hat == 0 ~ "removed",
    w_start > 0 & change > unchanged_tolerance ~ "increased",
    w_start > 0 & change < -unchanged_tolerance ~ "decreased",
    w_start > 0 ~ "unchanged",
    TRUE ~ "absent"))

  dC <- sweep(S, 2, wh - ws, `*`)     # compounds x taxa: S_mj (w_hat_j - w_start_j)
  list(ind = ind, ref = ref, pair = paste0(ind, "_", ref), tx = tx,
       d_start = d_start, d_ref = d_ref, d_hat = d_hat, dC = dC)
}

P <- list(best = analyse_pair(individual, refs[["best"]]),
          worst = analyse_pair(individual, refs[["worst"]]))
stopifnot(isTRUE(all.equal(P$best$d_hat, drop(Smat[, taxa] %*% W_hat[taxa, individual, refs[["best"]]]), check.attributes = FALSE)))

# taxon tables
for (p in P) {
  out <- p$tx %>% filter(w_start > 0 | w_ref > 0 | w_hat > 0) %>%
    select(taxon_id = id, taxon, w_start, w_hat, w_ref, change, group, trajectory) %>%
    arrange(group, desc(abs(change)))
  write_tsv_result(out, paste0("taxon_changes_", p$pair, ".tsv"))
}

groups_n <- bind_rows(lapply(P, function(p) {
  p$tx %>% filter(w_start > 0 | w_ref > 0 | w_hat > 0) %>% count(group) %>% mutate(pair = p$pair)
})) %>% pivot_wider(names_from = group, values_from = n, values_fill = 0)
kable(groups_n, caption = "Number of taxa per group in the start, the reconstruction or the reference.")
```

| pair        | Extra | Reference-specific | Shared | Start-specific |
|:------------|------:|-------------------:|-------:|---------------:|
| hea27_pat6  |    12 |                 52 |     15 |             24 |
| hea27_pat19 |     7 |                 31 |     18 |             21 |

Number of taxa per group in the start, the reconstruction or the
reference.

``` r
traj <- bind_rows(lapply(names(P), function(r) {
  P[[r]]$tx %>% filter(w_start > 0 | w_hat > 0) %>% count(trajectory) %>% mutate(pair = P[[r]]$pair)
})) %>% pivot_wider(names_from = trajectory, values_from = n, values_fill = 0)
kable(traj, caption = "Trajectory of the taxa of the start and of the reconstruction.")
```

| pair        | decreased | increased | introduced | removed | unchanged |
|:------------|----------:|----------:|-----------:|--------:|----------:|
| hea27_pat6  |         8 |        15 |         10 |      13 |         3 |
| hea27_pat19 |         3 |         6 |          7 |      29 |         1 |

Trajectory of the taxa of the start and of the reconstruction.

## Panel A: abundances

``` r
panel_A_data <- function(p) {
  tx <- p$tx
  w3 <- as.matrix(tx[, c("w_ref", "w_start", "w_hat")]); rownames(w3) <- tx$id
  diffs <- cbind(abs(tx$w_hat - tx$w_start), abs(tx$w_hat - tx$w_ref), abs(tx$w_ref - tx$w_start))
  mod <- tx$id[rowSums(diffs > change_threshold) > 0 & !tx$is_extra]
  if (length(mod) > 1) mod <- mod[hclust(dist(w3[mod, , drop = FALSE]))$order]
  ext <- tx$id[tx$is_extra & tx$w_hat > extras_min]
  ext <- ext[order(-tx$w_hat[match(ext, tx$id)])]
  rows <- c(mod, ext)
  data.frame(block = c(rep("Modulated taxa", length(mod)), rep("Selected Extras", length(ext))),
             order = seq_along(rows), taxon_id = rows, taxon = taxon_name(rows),
             Start = tx$w_start[match(rows, tx$id)], Reconstruction = tx$w_hat[match(rows, tx$id)],
             Reference = tx$w_ref[match(rows, tx$id)], stringsAsFactors = FALSE)
}
A <- lapply(P, panel_A_data)
for (r in names(P)) write_tsv_result(A[[r]], paste0("panel_A_data_", P[[r]]$pair, ".tsv"))
cat("rows of panel A (modulated taxa / selected extras):\n")
```

    rows of panel A (modulated taxa / selected extras):

``` r
print(sapply(A, function(a) table(factor(a$block, levels = c("Modulated taxa", "Selected Extras")))))
```

                    best worst
    Modulated taxa     6    12
    Selected Extras    7     7

## Panel B: metabolic potential

``` r
metabolite_table <- function(p) {
  shift <- p$d_ref - p$d_start
  ext_ids <- p$tx$id[p$tx$group == "Extra" & p$tx$w_hat > 0]
  dC_ext <- if (length(ext_ids)) rowSums(p$dC[, ext_ids, drop = FALSE]) else rep(0, length(shift))
  top <- names(sort(abs(shift), decreasing = TRUE))[seq_len(n_shift_metabolites)]
  data.frame(kegg = names(shift), metabolite = met_name(names(shift)),
             d_start = p$d_start, d_ref = p$d_ref, d_hat = p$d_hat, shift = shift,
             extra_dC = dC_ext, extra_share = 100 * dC_ext / shift,
             in_panel_B = names(shift) %in% union(top, discussed_metabolites),
             stringsAsFactors = FALSE, row.names = NULL)
}
M <- lapply(P, metabolite_table)
for (r in names(P)) write_tsv_result(M[[r]], paste0("metabolite_profiles_", P[[r]]$pair, ".tsv"))
cat("metabolites in panel B:", sapply(M, function(m) sum(m$in_panel_B)), "\n")
```

    metabolites in panel B: 43 43 

## Figures

Panel A is a heat map of the relative abundances (%); empty cells are
taxa that are absent from the profile. Panel B shows the metabolic
potential of the three profiles; dashed grey lines connect the three
values of each metabolite and the dotted red line marks zero.

``` r
# --- taxon names with the italics of the convention ---------------------------------
taxon_pieces <- function(name) {
  tok <- strsplit(gsub("_", " ", name), " ")[[1]]
  if (length(tok) < 2 || tok[2] %in% c("bacterium", "sp.", "sp", "archaeon")) {
    return(list(list(text = paste(tok, collapse = " "), italic = FALSE)))
  }
  sub_at <- match("subsp.", tok)
  n_it <- 2
  pieces <- list(list(text = paste(tok[1:2], collapse = " "), italic = TRUE))
  rest <- if (length(tok) > 2) tok[3:length(tok)] else character(0)
  if (!is.na(sub_at) && sub_at < length(tok)) {
    pieces <- c(pieces, list(list(text = "subsp.", italic = FALSE), list(text = tok[sub_at + 1], italic = TRUE)))
    rest <- tok[-seq_len(sub_at + 1)]
  }
  if (length(rest)) pieces <- c(pieces, list(list(text = paste(rest, collapse = " "), italic = FALSE)))
  pieces
}
taxon_label_expr <- function(name) {
  pcs <- taxon_pieces(name)
  terms <- vapply(pcs, function(x) sprintf(if (x$italic) 'italic("%s")' else '"%s"', gsub('"', "", x$text)), "")
  parse(text = paste(terms, collapse = " ~ "))[[1]]
}
latex_taxon <- function(name) {
  esc <- function(s) gsub("([&%#_$])", "\\\\\\1", s)
  paste(vapply(taxon_pieces(name), function(x) if (x$italic) paste0("\\textit{", esc(x$text), "}") else esc(x$text), ""), collapse = " ")
}

# --- panel A --------------------------------------------------------------------------
col_abu <- colorRamp2(c(0, 0.01, 0.1, 1, 10, 20, 30, 40, 50, 60, 80, 100),
                      colorRampPalette(c("#F8F8F8", "snow3", "lightblue1", "yellow", "orange",
                                         "firebrick1", "violetred1", "magenta"))(12))

abu_heatmap <- function(a, title, bottom, rh) {
  m <- as.matrix(a[, c("Start", "Reconstruction", "Reference")]); rownames(m) <- a$taxon_id
  labs <- as.expression(lapply(a$taxon, taxon_label_expr))
  Heatmap(m, name = paste0("abundance_", gsub(" ", "_", title)), col = col_abu,
          cluster_rows = FALSE, cluster_columns = FALSE,
          row_labels = labs, row_names_side = "left", row_names_gp = gpar(fontsize = 13),
          show_column_names = bottom, column_names_side = "bottom", column_names_rot = 45,
          column_names_gp = gpar(fontsize = 13),
                    rect_gp = gpar(col = "white", lwd = 1),
          width = unit(3 * rh, "mm"), height = unit(nrow(m) * rh, "mm"),
          cell_fun = function(j, i, x, y, width, height, fill) {
            v <- m[i, j]
            if (v > extras_min) grid.text(sprintf("%.1f", v), x, y, gp = gpar(fontsize = 12))
          },
          bottom_annotation = if (bottom) HeatmapAnnotation(sp = anno_empty(border = FALSE, height = unit(lay$A_names_pad_mm, "mm"))),
          show_heatmap_legend = FALSE)
}
draw_panel_A <- function(a, x_letter) {   # x_letter: position of the letter A (pt)
  top <- a[a$block == "Modulated taxa", ]; bot <- a[a$block == "Selected Extras", ]
  n_row <- nrow(a)
  rh <- lay$A_rows_total_mm / (n_row + lay$A_rows_extra)            # row height (mm)
  gap_mm <- lay$A_gap_rows * rh * (nrow(bot) > 0)                     # gap between the blocks (mm)
  ht <- abu_heatmap(top, "Modulated taxa", bottom = nrow(bot) == 0, rh = rh)
  if (nrow(bot)) ht <- ht %v% abu_heatmap(bot, "Selected Extras", bottom = TRUE, rh = rh)
  pdf(NULL); sz <- ht_size(ht); dev.off()
  ht_h <- sz$height + unit(max(gap_mm - 1, 0), "mm")                  # ht_size() assumes the default 1 mm gap
  ht_w <- sz$width + unit(4, "mm")                                    # + the 2 mm padding on both sides
  body_h_pt <- (n_row + lay$A_gap_rows * (nrow(bot) > 0)) * rh / 25.4 * 72
  top_pt <- lay$A_body_bottom - body_h_pt - lay$A_viewport_offset    # the heat maps end at the same height for all pairs
  title_off <- unit(6.45 + 0.44 * (rh - 12.465), "mm")
  grid.grabExpr({
    pushViewport(viewport(x = unit(x_letter + lay$A_label_w + 3 * rh / 25.4 * 72 + 2 / 25.4 * 72, "bigpts"), y = unit(1, "npc") - unit(top_pt, "bigpts"),
                          just = c("right", "top"), width = ht_w, height = ht_h))
    ComplexHeatmap::draw(ht, ht_gap = unit(gap_mm, "mm"), newpage = FALSE, show_heatmap_legend = FALSE,
                         padding = unit(c(2, 2, 2, 2), "mm"))
    # block titles (a vertical heat map list draws only the first column title, so both are added here)
    decorate_heatmap_body("abundance_Modulated_taxa", {
      grid.text("Modulated taxa", x = unit(3, "bigpts"), y = unit(1, "npc") + title_off, hjust = 0, gp = gpar(fontsize = 14, fontface = "bold"))
    }, slice = 1)
    if (nrow(bot)) {
      decorate_heatmap_body("abundance_Selected_Extras", {
        grid.text("Selected Extras", x = unit(3, "bigpts"), y = unit(1, "npc") + title_off, hjust = 0, gp = gpar(fontsize = 14, fontface = "bold"))
      }, slice = 1)
    }
    upViewport()
  })
}
# colour legend of panel A; it is added to the whole figure (below the heat maps, as in the manuscript figure)
draw_legend_A <- function() {
  lgd <- Legend(title = "Relative abundance (%)", col_fun = col_abu, at = c(0, 10, 25, 50, 75, 100),
                direction = "horizontal", legend_width = unit(81.5, "mm"), grid_height = unit(6, "mm"),
                title_gp = gpar(fontsize = 12, fontface = "bold"), labels_gp = gpar(fontsize = 11.5))
  grid.grabExpr(ComplexHeatmap::draw(lgd, x = unit(0.5, "npc"), y = unit(0.5, "npc"), just = "center"))
}

# --- panel B --------------------------------------------------------------------------
draw_panel_B <- function(m, left_pt = 0) {
  m <- m[m$in_panel_B, ]
  m <- m[order(-m$d_ref), ]
  m$metabolite <- factor(m$metabolite, levels = m$metabolite)
  long <- m %>% select(metabolite, Reference = d_ref, Start = d_start, Reconstruction = d_hat) %>%
    pivot_longer(-metabolite, names_to = "profile", values_to = "score") %>%
    mutate(profile = factor(profile, levels = c("Reference", "Start", "Reconstruction")))
  seg <- long %>% group_by(metabolite) %>% summarise(lo = min(score), hi = max(score), .groups = "drop")
  n_row <- nlevels(m$metabolite)
  # panel size: fixed width of the plotting area and fixed spacing of the rows
  panel_w <- lay$B_panel_w
  panel_h <- (n_row - 1 + 1.2) * lay$B_row_pitch
  ggplot(long, aes(x = metabolite, y = score)) +
    geom_segment(data = seg, aes(x = metabolite, xend = metabolite, y = hi, yend = lo),
                 colour = "grey50", linetype = "dashed", linewidth = 0.25, inherit.aes = FALSE) +
    geom_hline(yintercept = 0, linetype = "dotted", colour = "red", linewidth = 0.4) +
    geom_point(aes(colour = profile, size = profile)) +
    scale_colour_manual(values = c(Reference = "blue", Start = "black", Reconstruction = "green3")) +
    scale_size_manual(values = c(Reference = 3.6, Start = 2.1, Reconstruction = 1.3)) +
    scale_x_discrete(limits = rev(levels(m$metabolite))) +
    coord_flip() +
    labs(x = NULL, y = "Metabolic potential (raw score)") +
    theme_minimal(base_size = 11) +
    theme(axis.text.y = element_text(size = 13, colour = "black"), axis.text.x = element_text(size = 14, colour = "black", margin = margin(t = 4)),
          axis.title.x = element_text(size = 14, margin = margin(t = lay$B_title_gap)),
          panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
          legend.position = "bottom", legend.title = element_blank(),
          legend.text = element_text(size = 12), plot.background = element_blank(), legend.box.spacing = unit(lay$B_legend_gap, "pt"),
          panel.widths = unit(panel_w, "bigpts"), panel.heights = unit(panel_h, "bigpts"),
          plot.margin = margin(lay$B_first_row - 0.6 * lay$B_row_pitch, 6, 4, left_pt, "bigpts")) +
    guides(colour = guide_legend(nrow = 1), size = guide_legend(nrow = 1))
}
```

``` r
page_w <- fig_width_in * 72; page_h <- fig_height_in * 72      # page in points
for (r in names(P)) {
  # panel positions: the figure is centred on the page; the width of panel A depends on the size of the heat map cells
  n_row <- nrow(A[[r]])
  cell_pt <- lay$A_rows_total_mm / (n_row + lay$A_rows_extra) / 25.4 * 72        # heat map cells are square
  x_A <- (page_w - lay$AB_span - (lay$A_label_w + 3 * cell_pt + lay$A_gap_right)) / 2
  x_B <- page_w - x_A - lay$AB_span
  gA <- draw_panel_A(A[[r]], x_A)
  panel_left <- x_B + lay$B_panel_left        # left edge of the plotting area of panel B
  # place the left edge of the plotting area exactly: measure it on the built plot and correct the left margin
  build_B <- function(left_pt) {
    g <- ggplotGrob(draw_panel_B(M[[r]], left_pt = left_pt))
    pc <- g$layout$l[g$layout$name == "panel"][1]
    list(grob = g, left = convertWidth(sum(g$widths[seq_len(pc - 1)]), "bigpts", valueOnly = TRUE))
  }
  pdf(NULL)
  b1 <- build_B(0); b2 <- build_B(panel_left - b1$left)
  gB <- build_B(panel_left - b1$left + (panel_left - b2$left))$grob
  dev.off()
  gB$vp <- viewport(x = unit(0, "npc"), y = unit(1, "npc"), just = c("left", "top"),
                    width = sum(gB$widths), height = sum(gB$heights))
  letter <- function(l, x) draw_label(l, x = x / page_w, y = 1 - (lay$letter_top + 13.9) / page_h, hjust = 0, vjust = 0.5,
                                      fontface = "bold", size = lay$letter_size)
  # the colour legend of panel A sits below its heat maps, centred under the three columns
  x_centre <- lay$A_legend_center / page_w
  fig <- ggdraw() + draw_grob(gA) + draw_grob(gB) + letter("A", x_A) + letter("B", x_B) +
    draw_grob(draw_legend_A(), x = x_centre - 0.14 - 0.6 / page_w, y = 0.0124, width = 0.28, height = 0.075)
  base <- file.path(figure_dir, paste0("Fig_AB_", P[[r]]$pair))
  ggsave(paste0(base, ".pdf"), fig, width = fig_width_in, height = fig_height_in, device = "pdf", bg = "white")
  ggsave(paste0(base, ".png"), fig, width = fig_width_in, height = fig_height_in, dpi = png_dpi, bg = "white")
}
```

### Best-approximated reconstruction

``` r
knitr::include_graphics(file.path("figures", paste0("Fig_AB_", P$best$pair, ".png")))
```

<img src="figures/Fig_AB_hea27_pat6.png" style="width:100.0%" />

Relative abundances (%) of the taxa in the starting community, the
reconstructed community and the reference (A) and metabolic potential of
the three profiles for the metabolites with the largest required shift
(B) for the best-approximated reference of the individual.

### Worst-approximated reconstruction

``` r
knitr::include_graphics(file.path("figures", paste0("Fig_AB_", P$worst$pair, ".png")))
```

<img src="figures/Fig_AB_hea27_pat19.png" style="width:100.0%" />

The same display for the worst-approximated reference.

## Contribution of the Extra taxa to the metabolic shifts

The Extra taxa are absent from the starting community. For each compound
we sum the change of their contributions,
$\Delta C = \sum_{j \in \mathrm{Extras}} S_{mj}(w^\mathrm{Hat}_j - w^\mathrm{Start}_j)$,
and express it as a percentage of the required shift
$d_\mathrm{Ref}-d_\mathrm{Start}$. Compounds with a substantial
contribution are selected by the rule in the methodological decisions.

``` r
pt <- P[[ifelse(table_ref == refs[["best"]], "best", "worst")]]
mt <- M[[ifelse(table_ref == refs[["best"]], "best", "worst")]]

t_extras <- mt %>%
  filter(is.finite(extra_share), extra_share >= params$extra_share_min, extra_share <= params$extra_share_max,
         abs(shift) >= params$extra_min_shift, sign(d_start) == sign(d_ref),
         abs(d_hat - d_ref) <= params$extra_max_residual * abs(shift)) %>%
  arrange(desc(extra_share), kegg)
write_tsv_result(t_extras %>% select(kegg, metabolite, d_start, d_ref, d_hat, extra_dC, extra_share),
                 paste0("extras_metabolite_shifts_", pt$pair, ".tsv"))

ext_tx <- pt$tx %>% filter(group == "Extra", w_hat > 0)
cat(nrow(ext_tx), "Extra taxa present in the reconstruction of", pt$pair, "- together", round(sum(ext_tx$w_hat), 1), "% of the reconstructed community\n")
```

    7 Extra taxa present in the reconstruction of hea27_pat19 - together 29.2 % of the reconstructed community

``` r
kable(t_extras %>% transmute(KEGG = kegg, Metabolite = metabolite, `d Start` = round(d_start, 2), `d Ref` = round(d_ref, 2),
                             `d Hat` = round(d_hat, 2), `Extra dC` = round(extra_dC, 2), `Extra % shift` = round(extra_share, 1)),
      caption = paste0("Metabolic shifts with substantial contributions from Extras in the ", pt$ind, "--", pt$ref, " reconstruction."))
```

| KEGG | Metabolite | d Start | d Ref | d Hat | Extra dC | Extra % shift |
|:---|:---|---:|---:|---:|---:|---:|
| C07277 | dTDP-D-fucose | -77.46 | -88.23 | -89.28 | -12.89 | 119.6 |
| C00094 | Sulfite | 50.34 | 127.49 | 117.86 | 73.22 | 94.9 |
| C05199 | Flavodoxin semiquinone | 126.09 | 149.60 | 149.17 | 19.41 | 82.6 |
| C00342 | Thioredoxin | 642.55 | 1050.24 | 1053.09 | 309.37 | 75.9 |
| C00199 | D-Ribulose 5-phosphate | 78.31 | 123.11 | 120.28 | 32.07 | 71.6 |
| C02133 | Acyl phosphate | 41.93 | 83.59 | 79.11 | 25.43 | 61.0 |
| C22178 | 4-Nitrobenzoyl-CoA | -1.92 | -29.04 | -27.14 | -15.74 | 58.0 |
| C00121 | D-Ribose | 4.81 | 86.54 | 81.37 | 47.17 | 57.7 |
| C00633 | 4-Hydroxybenzaldehyde | 11.67 | 35.32 | 32.73 | 13.04 | 55.1 |
| C14582 | 2,4-Dimethylphenol | -5.84 | -17.66 | -16.37 | -6.52 | 55.1 |
| C21166 | 4-Hydroxy-3-methylbenzaldehyde | 5.84 | 17.66 | 16.37 | 6.52 | 55.1 |
| C05357 | Oxidized azurin | -70.05 | -212.01 | -196.40 | -78.23 | 55.1 |
| C05358 | Reduced azurin | 70.05 | 212.01 | 196.40 | 78.23 | 55.1 |

Metabolic shifts with substantial contributions from Extras in the
hea27–pat19 reconstruction.

## Decomposition of one metabolite by taxon

``` r
fm <- params$focus_metabolite
stopifnot(fm %in% rownames(Smat))
fm_shift <- pt$d_ref[fm] - pt$d_start[fm]
t_dec <- pt$tx %>%
  mutate(dC = unname(pt$dC[fm, id]), share = 100 * dC / fm_shift) %>%
  filter(abs(dC) > 1e-12) %>%
  select(taxon_id = id, taxon, group, w_start, w_hat, dC, share) %>%
  arrange(desc(dC))
write_tsv_result(t_dec, paste0("decomposition_", fm, "_", pt$pair, ".tsv"))
stopifnot(isTRUE(all.equal(sum(t_dec$dC), unname(pt$d_hat[fm] - pt$d_start[fm]))))   # contributions add up to the change

kable(head(t_dec, params$n_focus_taxa) %>% transmute(Taxon = taxon, Group = group, `w Start` = round(w_start, 2), `w Hat` = round(w_hat, 2),
                                                      dC = round(dC, 2), `% required shift` = round(share, 2)),
      caption = paste0("Largest positive contributions to the shift of ", met_name(fm), " (", fm, "); ", nrow(t_dec),
                       " taxa have a non-zero change."))
```

|  | Taxon | Group | w Start | w Hat | dC | % required shift |
|:---|:---|:---|---:|---:|---:|---:|
| 1256225 | Lacticaseibacillus_paracasei_subsp.\_paracasei_Lpp225 | Extra | 0.00 | 6.37 | 38.22 | 49.53 |
| 644042 | Lactiplantibacillus_plantarum_JDM1 | Extra | 0.00 | 6.17 | 24.68 | 31.99 |
| 469610 | Burkholderiales_bacterium_1_1_47 | Start-specific | 0.92 | 6.52 | 11.20 | 14.52 |
| 537011 | Segatella_copri_DSM_18205 | Shared | 0.04 | 8.34 | 8.30 | 10.76 |
| 888066 | Enterococcus_casseliflavus_ATCC_12755 | Start-specific | 0.12 | 1.86 | 6.95 | 9.00 |
| 469599 | Fusobacterium_periodonticum_2_1_31 | Extra | 0.00 | 4.44 | 4.44 | 5.76 |
| 536231 | Roseburia_intestinalis_L1-82 | Start-specific | 4.32 | 0.00 | 4.32 | 5.59 |
| 242619 | Porphyromonas_gingivalis_W83 | Extra | 0.00 | 1.98 | 3.96 | 5.13 |

Largest positive contributions to the shift of Sulfite (C00094); 33 taxa
have a non-zero change.

## Contributions of one taxon to the metabolic profile

``` r
ft <- as.character(params$focus_taxon)
stopifnot(ft %in% taxa)
ft_dC <- pt$dC[, ft]
shift_all <- pt$d_ref - pt$d_start
t_tax_all <- data.frame(kegg = rownames(Smat), metabolite = met_name(rownames(Smat)),
                        d_start = pt$d_start, d_ref = pt$d_ref, shift = shift_all,
                        dC = ft_dC, share = 100 * ft_dC / shift_all, d_hat = pt$d_hat, row.names = NULL)
t_tax_all$selected <- with(t_tax_all, is.finite(share) & d_ref != 0 &
  abs(d_start) / abs(d_ref) <= params$taxon_start_ratio_max &
  abs(shift) > params$taxon_min_abs & abs(d_ref) > params$taxon_min_abs &
  sign(dC) == sign(shift) & share >= params$taxon_min_share)
write_tsv_result(t_tax_all, paste0("taxon_contributions_", ft, "_", pt$pair, ".tsv"))
t_tax <- t_tax_all %>% filter(selected) %>% arrange(desc(share), kegg)
ft_row <- pt$tx[pt$tx$id == ft, ]

kable(t_tax %>% transmute(KEGG = kegg, Metabolite = metabolite, `d Start` = round(d_start, 2), `d Ref` = round(d_ref, 2),
                          dC = round(dC, 2), `% shift` = round(share, 1), `d Hat` = round(d_hat, 2)),
      caption = paste0("Metabolic contributions associated with ", ft_row$taxon, " (", round(ft_row$w_hat, 2), "% in the reconstruction)."))
```

| KEGG | Metabolite | d Start | d Ref | dC | % shift | d Hat |
|:---|:---|---:|---:|---:|---:|---:|
| C22423 | Cu+ | 0.00 | -11.79 | -25.48 | 216.1 | -51.55 |
| C22424 | Cu2+ | 0.00 | 11.79 | 25.48 | 216.1 | 51.55 |
| C19687 | 7-Chloro-L-tryptophan | -1.61 | -11.62 | -6.37 | 63.6 | -14.92 |
| C00577 | D-Glyceraldehyde | -4.06 | -22.19 | -6.37 | 35.1 | -33.02 |
| C00083 | Malonyl-CoA | 0.69 | -163.14 | -57.32 | 35.0 | -147.10 |
| C22178 | 4-Nitrobenzoyl-CoA | -1.92 | -29.04 | -6.37 | 23.5 | -27.14 |
| C16236 | \[Protein\]-N6-(octanoyl)-L-lysine | -1.16 | -31.98 | -6.37 | 20.7 | -44.78 |
| C22159 | \[Glycine cleavage system H\]-N6-octanoyl-L-lysine | -1.16 | -31.98 | -6.37 | 20.7 | -44.78 |

Metabolic contributions associated with
Lacticaseibacillus_paracasei_subsp.\_paracasei_Lpp225 (6.37% in the
reconstruction).

## Export of the LaTeX tables

``` r
fmt <- function(x, d = 2) { x <- round(x, d); x[abs(x) < 10^-d / 2] <- 0; sprintf(paste0("%.", d, "f"), x) }
tex_esc <- function(s) gsub("([&%#_$])", "\\\\\\1", s)
pair_tex <- paste0(pt$ind, "--", pt$ref)

write_tex_table <- function(file, caption, label, colspec, header, rows, footnote) {
  lines <- c("\\begin{table}[htbp]", "\\centering", "\\caption{", caption, "}",
             paste0("\\label{", label, "}"), "\\small",
             paste0("\\begin{tabular}{", colspec, "}"), "\\hline", paste0(header, " \\\\"), "\\hline",
             paste0(rows, " \\\\"), "\\hline", "\\end{tabular}", "",
             "\\begin{flushleft}", "\\footnotesize", footnote, "\\end{flushleft}", "\\end{table}")
  writeLines(lines, file.path(output_dir, file))
}
dR <- "$d_{\\mathrm{Ref}}$"; dS <- "$d_{\\mathrm{Start}}$"; dH <- "$d_{\\mathrm{Hat}}$"

# --- extras ------------------------------------------------------------------------------
write_tex_table(
  paste0("table_extras_metabolite_shifts_", pt$pair, ".tex"),
  caption = paste0("Metabolic shifts with substantial contributions from extras in the ", pair_tex, " reconstruction.\n",
                   "Extras are predefined taxa that were absent from the starting community and were introduced during reconstruction.\n",
                   "The contribution of extras is expressed relative to the required shift from the starting (", dS, ")\n",
                   "to the reference (", dR, ") metabolic potential."),
  label = paste0("tab:", pt$ref, "_extra_metabolites"), colspec = "llrrrrr",
  header = paste("KEGG & Metabolite", dS, dR, dH, "Extra $\\Delta C$ & Extra \\% shift", sep = " & "),
  rows = paste(t_extras$kegg, tex_esc(t_extras$metabolite), fmt(t_extras$d_start), fmt(t_extras$d_ref), fmt(t_extras$d_hat),
               fmt(t_extras$extra_dC), fmt(t_extras$extra_share, 1), sep = " & "),
  footnote = c("$\\Delta C$ denotes the summed change in taxon-specific metabolic contribution",
               "($C_{\\mathrm{Hat}}-C_{\\mathrm{Start}}$) attributable to extras.",
               paste0("Extra \\% shift is $100\\times\\Delta C/(", "d_{\\mathrm{Ref}}-d_{\\mathrm{Start}})$."),
               "Positive values indicate contributions in the direction required to approach the reference profile."))

# --- decomposition of one metabolite ---------------------------------------------------------
top_dec <- head(t_dec, params$n_focus_taxa)
write_tex_table(
  paste0("table_decomposition_", fm, "_", pt$pair, ".tex"),
  caption = paste0("Taxon-level decomposition of the ", tolower(met_name(fm)), " shift in the ", pair_tex, " reconstruction.\n",
                   tex_esc(met_name(fm)), " changed from ", dS, "$=", fmt(pt$d_start[fm]), "$ toward the reference value\n",
                   dR, "$=", fmt(pt$d_ref[fm]), "$, reaching ", dH, "$=", fmt(pt$d_hat[fm]), "$.\n",
                   "The table illustrates how the reconstructed metabolic shift can be decomposed\n",
                   "into contributions associated with changes in individual taxa, including taxa\n",
                   "introduced as extras."),
  label = paste0("tab:", pt$ref, "_", gsub("[^a-z0-9]", "", tolower(met_name(fm))), "_decomposition"), colspec = "llrrrr",
  header = paste("Taxon & Category", "$w_{\\mathrm{Start}}$", "$w_{\\mathrm{Hat}}$", "$\\Delta C$", "\\% required shift", sep = " & "),
  rows = paste(vapply(top_dec$taxon, latex_taxon, ""), ifelse(top_dec$group == "Extra", "Extra", top_dec$group),
               fmt(top_dec$w_start), fmt(top_dec$w_hat), fmt(top_dec$dC), fmt(top_dec$share), sep = " & "),
  footnote = paste0("The ", nrow(top_dec), " taxa with the largest positive contribution are shown; all taxa with a non-zero change in their ",
                    tolower(met_name(fm)), " contribution are listed in the accompanying table file."))

# --- contributions of one taxon --------------------------------------------------------------
tax_slug <- local({ tok <- strsplit(gsub("_", " ", ft_row$taxon), " ")[[1]]; tolower(paste0(substr(tok[1], 1, 1), tok[2])) })
write_tex_table(
  paste0("table_taxon_contributions_", tax_slug, "_", pt$pair, ".tex"),
  caption = paste0("Selected metabolic contributions associated with the introduction of\n", latex_taxon(ft_row$taxon), "\n",
                   "in the ", pair_tex, " reconstruction.\n",
                   "The taxon was absent from the starting community and was assigned an abundance of ", fmt(ft_row$w_hat), "\\% in the reconstructed community."),
  label = paste0("tab:", pt$ref, "_", tax_slug), colspec = "llrrrrr",
  header = paste("KEGG & Metabolite", dS, dR, "$\\Delta C$", "\\% shift", dH, sep = " & "),
  rows = paste(t_tax$kegg, tex_esc(t_tax$metabolite), fmt(t_tax$d_start), fmt(t_tax$d_ref), fmt(t_tax$dC), fmt(t_tax$share, 1), fmt(t_tax$d_hat), sep = " & "),
  footnote = c(paste0("Shown are metabolites for which the starting metabolic value was small relative to the reference ($|d_{\\mathrm{Start}}|/|d_{\\mathrm{Ref}}|\\leq", params$taxon_start_ratio_max,
                      "$), the required absolute shift and the reference value were above ", params$taxon_min_abs,
                      " in magnitude, and the contribution associated with the taxon acted in the direction of the reference and accounted for at least ",
                      params$taxon_min_share, "\\% of the required shift."),
               "$\\Delta C=C_{\\mathrm{Hat}}-C_{\\mathrm{Start}}$ is the taxon-specific contribution change; \\% shift is",
               "$100\\times\\Delta C/(d_{\\mathrm{Ref}}-d_{\\mathrm{Start}})$."))
list.files(output_dir, pattern = "\\.tex$")
```

    [1] "table_decomposition_C00094_hea27_pat19.tex"          
    [2] "table_extras_metabolite_shifts_hea27_pat19.tex"      
    [3] "table_taxon_contributions_lparacasei_hea27_pat19.tex"

## Numbers for the text

``` r
text_values <- function(p) {
  tx <- p$tx
  top_inc <- tx %>% filter(!is_extra, w_start > 0 | w_hat > 0) %>% arrange(desc(change)) %>% head(3)
  top_dec <- tx %>% filter(!is_extra, w_start > 0 | w_hat > 0) %>% arrange(change) %>% head(3)
  ex <- tx %>% filter(group == "Extra", w_hat > 0)
  base <- data.frame(item = c("pair", "approximation_error", "n_modulated_taxa", "n_extras_selected", "extras_total_pct_reconstruction",
                              "n_extras_above_threshold"),
                     value = c(p$pair, sprintf("%.4f", pred_err_matrix[p$ind, p$ref]), sum(A[[ifelse(p$ref == refs[["best"]], "best", "worst")]]$block == "Modulated taxa"),
                               nrow(ex), sprintf("%.1f", sum(ex$w_hat)), sum(ex$w_hat > extras_min)))
  fmt_taxa <- function(d, tag) if (nrow(d)) data.frame(item = paste0(tag, "_", seq_len(nrow(d))),
                                                       value = sprintf("%s: %.2f -> %.2f", d$taxon, d$w_start, d$w_hat)) else NULL
  ex_rows <- if (nrow(ex)) data.frame(item = paste0("extra_", seq_len(nrow(ex))),
                                      value = sprintf("%s: %.2f (reference %.2f)", ex$taxon, ex$w_hat, ex$w_ref)) else NULL
  bind_rows(base, fmt_taxa(top_inc, "largest_increase"), fmt_taxa(top_dec, "largest_decrease"), ex_rows)
}
for (r in names(P)) {
  tv <- text_values(P[[r]])
  write_tsv_result(tv, paste0("text_values_", P[[r]]$pair, ".tsv"))
}
kable(text_values(P$worst), caption = paste("Numbers for the", P$worst$pair, "reconstruction."))
```

| item | value |
|:---|:---|
| pair | hea27_pat19 |
| approximation_error | 0.2024 |
| n_modulated_taxa | 12 |
| n_extras_selected | 7 |
| extras_total_pct_reconstruction | 29.2 |
| n_extras_above_threshold | 7 |
| largest_increase_1 | Alistipes_onderdonkii_WAL_8169: 2.72 -\> 19.19 |
| largest_increase_2 | \[Clostridium\]\_clostridioforme_CM201: 0.27 -\> 11.19 |
| largest_increase_3 | Segatella_copri_DSM_18205: 0.04 -\> 8.34 |
| largest_decrease_1 | Parabacteroides_merdae_ATCC_43184: 48.93 -\> 7.77 |
| largest_decrease_2 | Bacteroides_ovatus_ATCC_8483: 25.00 -\> 11.67 |
| largest_decrease_3 | \[Ruminococcus\]\_torques_ATCC_27756: 6.22 -\> 0.97 |
| extra_1 | Lacticaseibacillus_paracasei_subsp.\_paracasei_Lpp225: 6.37 (reference 0.00) |
| extra_2 | Escherichia_coli_O83:H31: 0.35 (reference 0.00) |
| extra_3 | Lactiplantibacillus_plantarum_JDM1: 6.17 (reference 0.00) |
| extra_4 | Solobacterium_moorei_DSM_22971: 8.62 (reference 0.00) |
| extra_5 | Porphyromonas_gingivalis_W83: 1.98 (reference 0.00) |
| extra_6 | Fusobacterium_periodonticum_2_1_31: 4.44 (reference 0.00) |
| extra_7 | Fusobacterium_vincentii_4_1_13: 1.22 (reference 0.21) |

Numbers for the hea27_pat19 reconstruction.

## Session information

``` r
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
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
    [1] circlize_0.4.18       ComplexHeatmap_2.28.0 knitr_1.51           
    [4] cowplot_1.2.0         ggplot2_4.0.3         tidyr_1.3.2          
    [7] dplyr_1.2.1          

    loaded via a namespace (and not attached):
     [1] generics_0.1.4      shape_1.4.6.1       digest_0.6.39      
     [4] magrittr_2.0.5      evaluate_1.0.5      RColorBrewer_1.1-3 
     [7] iterators_1.0.14    fastmap_1.2.0       foreach_1.5.2      
    [10] doParallel_1.0.17   jsonlite_2.0.0      GlobalOptions_0.1.4
    [13] purrr_1.2.2         scales_1.4.0        textshaping_1.0.5  
    [16] codetools_0.2-20    cli_3.6.6           rlang_1.3.0        
    [19] crayon_1.5.3        withr_3.0.2         yaml_2.3.12        
    [22] otel_0.2.0          tools_4.6.1         parallel_4.6.1     
    [25] colorspace_2.1-2    GetoptLong_1.1.1    BiocGenerics_0.58.1
    [28] vctrs_0.7.3         R6_2.6.1            png_0.1-9          
    [31] matrixStats_1.5.0   stats4_4.6.1        lifecycle_1.0.5    
    [34] S4Vectors_0.50.2    IRanges_2.46.0      clue_0.3-68        
    [37] ragg_1.5.2          cluster_2.1.8.2     pkgconfig_2.0.3    
    [40] pillar_1.11.1       gtable_0.3.6        glue_1.8.1         
    [43] systemfonts_1.3.2   xfun_0.59           tibble_3.3.1       
    [46] tidyselect_1.2.1    rstudioapi_0.19.0   farver_2.1.2       
    [49] rjson_0.2.23        htmltools_0.5.9     labeling_0.4.3     
    [52] rmarkdown_2.31      Cairo_1.7-0         compiler_4.6.1     
    [55] S7_0.2.2           
