# Different starting communities reach the same CRC reference through different compositions (equifinality)


- [Workflow overview](#workflow-overview)
- [Inputs](#inputs)
- [Outputs](#outputs)
- [Assumptions](#assumptions)
- [Methodological decisions](#methodological-decisions)
- [Main functions](#main-functions)
- [Analysis](#analysis)
  - [Packages and settings](#packages-and-settings)
  - [Settings that are not computed](#settings-that-are-not-computed)
  - [Load inputs](#load-inputs)
  - [Choosing the reference and the
    individuals](#choosing-the-reference-and-the-individuals)
  - [Choosing the coloured taxa](#choosing-the-coloured-taxa)
  - [Contributions of taxa to the
    metabolites](#contributions-of-taxa-to-the-metabolites)
  - [Choosing the metabolites](#choosing-the-metabolites)
  - [Composition shares and tables](#composition-shares-and-tables)
  - [Equifinality figure](#equifinality-figure)
  - [Numbers quoted in the Results
    text](#numbers-quoted-in-the-results-text)
  - [Session information](#session-information)

This workflow shows that the metabolic-potential profile of one CRC
reference (`pat12`) can be approximated equally well from different
healthy starting communities, which reach it through clearly different
microbial compositions and different per-taxon contributions to the same
metabolites. It uses the reusable composition profiles, approximation
errors and the taxon-specific metabolic-potential matrix produced by the
earlier workflows; no reconstruction is repeated.

Save this document in
`docs/ResultsCRC/2_Dissecting_reference-guided_reconstruction_at_the_individual_level/2_2_Equifinality/`.
The default `work_dir: "../../../.."` resolves the repository root
relative to this document; an absolute repository path can also be
supplied. All other path parameters are relative to `work_dir`. Tables
are exported to `output_dir`; figures are exported to
`chapter_dir/figures/`. Upload the rendered `.md` and `figures/`
together with the `.qmd`, preserving their relative locations.

# Workflow overview

```mermaid
flowchart TD
    A["Approximation errors<br>and compositions"] --> B["Screen references,<br>choose individuals"]
    B --> C["Choose coloured taxa"]
    B --> F["Contributions S x w<br>on a common scale"]
    C --> F
    D["S matrix"] --> F
    F --> G["Choose metabolites:<br>score = vis - gap"]
    G --> I["Stacked-bar figure<br>and composition bars"]
    B --> J["Tables and<br>text values"]
    G --> J
    I --> K["Export PNG and PDF"]
```

# Inputs

No analysis objects need to be present in the R environment before
execution.

| Input | File / object | Description |
|----|----|----|
| Bacterial compositions | `data/pairwise_reconstruction_composition_profiles.rdata`: `W_start`, `W_ref`, `W_hat` | Taxa × healthy and taxa × reference matrices; taxa × healthy × reference reconstruction array (weights sum to 100). |
| Approximation errors | `data/pairwise_reconstruction_errors_and_distances.rdata`: `pred_err_matrix` | Healthy × CRC-reference errors. `Ddist` and `Wdist` are loaded but not used. |
| S matrix | `data/Smat2026.rda`: `Smat2026` | Taxon-specific metabolic potential (compounds × taxa). Taxa of the composition space that are not columns of `Smat2026` (phages) never have abundance and are dropped. |
| Predefined Extra taxa | `extras_exp1_b_reverse_23bacteria_segata2019_16fusobactAGORA773.rda`, `probiotics.10.rda` | `EXTRAS <- unique(c(extras_exp1_b_reverse, probiotics))`; searched in `data/` including `data/toBeRevised/`. |
| Taxon names | `data/newNAMS.rda`: object `newNAMS` | Named character vector, taxon ID → name. |
| Compound names | `data/CHEMnamsKEGGCMPD.rda`: object `CHEMnamsKEGGCMPD` | Named character vector, KEGG compound ID → name (the file also holds the inverse `CHEMnamsKEGGCMPD_inv`, which is not used). |

# Outputs

Tables are written to `results/`, figures to `figures/`.

| Output | Type | Description |
|----|----|----|
| `equifinality_reference_screening.tsv` | TSV | All references: number of candidates, mean pairwise composition difference of the selected individuals, selected individuals, rank. |
| `equifinality_<reference>_candidate_individuals.tsv` | TSV | All healthy individuals: approximation error and composition difference for the reference, whether the error is below the threshold, whether the individual is shown. |
| `equifinality_<reference>_chosen_taxa.tsv` | TSV | The coloured taxa: ID, name, colour, and abundance in the reference and in the shown individuals (start and reconstruction). |
| `equifinality_<reference>_group_composition.tsv` | TSV | Share (%) of the coloured taxa, of all other taxa and of Extra taxa in each composition (the right-hand bars). |
| `equifinality_<reference>_metabolite_ranking.tsv` | TSV | All candidate metabolites with reference value, `vis`, `gap`, `score`, rank and whether they are shown. |
| `equifinality_<reference>_figure_data.tsv` | TSV | Long table behind the stacked bars: metabolite, composition, taxon group, scaled contribution, plus totals. |
| `equifinality_<reference>_text_values.tsv` | TSV | Numbers quoted in the Results text. |
| `Table_equifinality_<reference>_individuals.tex` | LaTeX | Table of the shown individuals (error, difference, Extra share). |
| `Table_equifinality_<reference>_taxa.tex` | LaTeX | Table of the coloured taxa (reference and reconstructed abundances). |
| `equifinality_<reference>_three_top10_auto.png`, `.pdf` | PNG, PDF | Final figure (PNG at `png_dpi`; PDF is vector). The suffix `_auto` is added when `metabolite_mode: "auto"`. |
| `sessionInfo.txt` | Text | R version, platform and package information. |

# Assumptions

- The reference-selection workflow has produced the two reusable
  `.rdata` files; their taxon and sample dimensions are named and
  consistent.
- The profile of a composition is linear,
  $\mathbf{d} = \mathbf{S}\,\mathbf{w}$, so the contribution of taxon
  $j$ to metabolite $m$ is $S_{mj}\,w_j$ and contributions add up to the
  profile value.
- The individuals, the coloured taxa and the metabolites are **selected
  by explicit rules** (see Methodological decisions) and every rule has
  a parameter or a manual override (`individuals`, `taxa_manual`,
  `metabolites_manual`). The 19 `curated_metabolites` are the candidate
  metabolites of the first version of the figure and are used when
  `metabolite_mode: "curated"`.
- An Extra taxon is a member of the predefined Extras list that is
  absent from the starting community (`wStart` = 0) and present in the
  reconstruction. Every Extra taxon is therefore, by construction,
  outside the starting community, whether or not it is present in the
  reference.
- Required packages: `dplyr`, `tidyr`, `ggplot2`, `cowplot` and `knitr`.

# Methodological decisions

| Decision | Rationale / interpretation |
|----|----|
| Which reconstructions are comparable | Only reconstructions of the same reference with approximation error ≤ `error_threshold` (0.045) are treated as equally good approximations of it. |
| Choice of the reference | References are screened by the number of such candidates and by the mean pairwise composition difference of the selected individuals (`equifinality_reference_screening.tsv`). A reference is suitable if it has at least `n_individuals` candidates and a large difference. |
| Choice of the individuals | One *close* individual for comparison: the candidate with the best approximation and the largest overlap with the reference (lowest rank sum of error and composition difference). Plus `n_individuals − 1` candidates that, together with the close one, maximise the mean pairwise composition difference. |
| Composition difference (“diff”) | Half the L1 distance between the reconstructed and the reference composition, $0.5\sum_j|\hat w_j - w^{\mathrm{ref}}_j|$ (%). It is 0 for identical and 100 for non-overlapping compositions. |
| Approximation error (“err”) | Stored value of `pred_err_matrix` for the pair, shown as a percentage. |
| Per-taxon contribution | $S_{mj}\,w_j$ for the reference and for each reconstruction; positive and negative contributions are stacked separately above and below zero. |
| Common scale per metabolite | Each metabolite is divided by the largest stacked sum (positive or absolute negative) among the four compositions, so all four rows of a metabolite share one scale and the reference value lies within ±1. The scale differs between metabolites; absolute heights are not comparable across metabolites. |
| Coloured taxa and groups | `n_taxa` taxa are shown individually: the `n_top_reference_taxa` most abundant taxa of the reference, then the taxa with the largest gain in abundance in any individual. Predefined Extras are never coloured. All remaining taxa form “all other taxa” and the Extra taxa of the individual form “Extra taxa”. |
| Metabolite ranking | Score is `vis − gap`. `vis` is the mean, over the three pairs of individuals, of the half L1 distance between their vectors of group contributions (15 taxa + all other + Extra). `gap` is the largest absolute deviation of an individual’s total from the reference value. High `vis` means the groups contribute differently; subtracting `gap` keeps only metabolites that all three individuals also reproduce. Curated mode ranks the 19 candidate metabolites; auto mode screens all compounds of the S matrix with the filters producers ≥ `min_producer_fraction` of taxa, `gap ≤ gap_max`, Extra contribution ≥ `extra_min`, no duplicate S rows. The `n_metabolites` highest scores are shown. |
| Markers | × = reference value; ● = reconstructed value (sum of the stacked contributions); both on the common scale of the metabolite. |
| Presentation | Only the reference value is shown for the reference row (nothing is reconstructed there). The reference row has a shaded background. |
| Figure size | 7.2 in wide (full page width of the journal template); PNG at 300 dpi, PDF in vector form. |

# Main functions

| Function / source | Role |
|----|----|
| `find_input()` | Locate an input file in the chapter folder or in `data/`. |
| `short_taxon()`, `taxon_label()` | Short taxon label (“M. gnavus”; “Lachnosp.” plus strain) and its plotmath expression with conventional italics. |
| `select_individuals()` | Rule for the close individual and the different individuals of one reference; applied to all references for the screening table. |
| `contribution_matrix()` | Per-taxon contributions $S_{mj}\,w_j$ of a composition for the candidate metabolites. |
| `group_contrib()` | Collapse contributions to the 15 coloured taxa, “all other taxa” and “Extra taxa”. |
| `draw_equifinality()` | Draw reference and individuals in one inch-based coordinate system (labels, stacked bars, composition bars). |
| `taxa_legend()` | Legend of the coloured taxa (cowplot). |
| `write_tex_table()` | Write a booktabs table to `.tex`. |
| `ggplot2::ggsave()`, `write.table()`, `sessionInfo()` | Export figures, tables and the execution environment. |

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

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

reference <- params$reference
error_threshold <- params$error_threshold
n_metabolites <- params$n_metabolites
presence_threshold <- params$presence_threshold
png_dpi <- params$png_dpi
fig_name <- paste0("equifinality_", reference, "_three_top10", if (params$metabolite_mode == "auto") "_auto" else "")
```

## Settings that are not computed

Only the palette and the optional manual lists are fixed here; the
individuals, the coloured taxa and (in `metabolite_mode: "auto"`) the
metabolites are selected by the rules in the following sections.

``` r
# palette of the coloured taxa (Okabe-Ito based, then further colours); the i-th selected taxon gets the i-th colour
palette_taxa <- c("#56B4E9", "#E69F00", "#009E73", "#F0E442", "#8B4513", "#6A3D9A", "#D55E00", "#9ACD32",
                  "#00CED1", "#808000", "#FB9A99", "#CC79A7", "#2F4F4F", "#0072B2", "#B2A1E5",
                  "#E41A1C", "#999933", "#44AA99", "#882255", "#117733")
col_other <- "#c4c4c4"   # all other taxa
col_extra <- "#D6006E"   # Extra taxa

# metabolite_mode = "curated": the 19 candidate metabolites (KEGG compound IDs) of the first version of the figure;
# the figure shows the n_metabolites with the highest score among them.
# metabolite_mode = "auto": all compounds of the S matrix are screened with the rule described below.
curated_metabolites <- c("C00283", "C00092", "C14818", "C00169", "C00683", "C00024", "C00387",
                         "C00199", "C00181", "C01179", "C06506", "C01528", "C00041", "C01185",
                         "C00254", "C03838", "C00155", "C00789", "C00145")

# optional overrides (leave NULL to use the rules): vector of taxon IDs to colour / vector of compound IDs to show
taxa_manual <- NULL
metabolites_manual <- NULL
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

load(file.path(data_dir, "newNAMS.rda"))              # newNAMS: taxon ID -> name
load(file.path(data_dir, "CHEMnamsKEGGCMPD.rda"))      # CHEMnamsKEGGCMPD: KEGG compound ID -> name
CHEMnams <- CHEMnamsKEGGCMPD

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
stopifnot(reference %in% colnames(W_ref), all(curated_metabolites %in% rownames(Smat)))

taxon_name <- function(id) { nm <- unname(newNAMS[as.character(id)]); nm[is.na(nm)] <- as.character(id)[is.na(nm)]; nm }
met_name   <- function(id) { nm <- unname(CHEMnams[as.character(id)]);  nm[is.na(nm)] <- as.character(id)[is.na(nm)]; nm }
```

## Choosing the reference and the individuals

The pairwise reconstructions give, for every CRC reference, an
approximation error for each healthy starting community. To show
equifinality we need reconstructions of one reference that are (i) all
good approximations and (ii) built from clearly different compositions.
The following rule picks them (`individuals: "auto"`); a vector of IDs
in `individuals` overrides it.

1.  **Candidates:** healthy individuals whose reconstruction of the
    reference has approximation error ≤ `error_threshold`.
2.  **Close individual (comparison):** the candidate with the best
    approximation and the largest overlap with the reference composition
    (lowest sum of the ranks of the error and of the composition
    difference).
3.  **Different individuals:** the `n_individuals − 1` other candidates
    that, together with the close individual, give the largest mean
    pairwise composition difference (half the L1 distance of the
    reconstructed compositions).

All references are screened in the same way (table
`reference_screening`): a reference is suitable for the figure if it has
enough candidates and a large mean pairwise difference.

``` r
all_healthy <- colnames(W_start)
half_l1 <- function(a, b) 0.5 * sum(abs(a - b))                   # in % (weights sum to 100)

select_individuals <- function(ref, thr = error_threshold, k = params$n_individuals) {
  err <- pred_err_matrix[all_healthy, ref]
  ok <- all_healthy[err <= thr]
  if (length(ok) < k) return(NULL)
  Wh <- sapply(ok, function(h) W_hat[taxa, h, ref])
  d_ref <- apply(Wh, 2, half_l1, b = W_ref[taxa, ref])
  e_ok <- err[match(ok, all_healthy)]
  close <- ok[order(rank(e_ok) + rank(d_ref), e_ok)[1]]
  others <- setdiff(ok, close)
  trip <- combn(others, k - 1, simplify = FALSE)
  mean_diff <- sapply(trip, function(t) {
    s <- c(close, t); mean(combn(s, 2, function(p) half_l1(Wh[, p[1]], Wh[, p[2]])))
  })
  best <- trip[[which.max(mean_diff)]]
  best <- best[order(err[match(best, all_healthy)])]
  list(n_candidates = length(ok), individuals = c(close, best), mean_diff = max(mean_diff))
}

ref_screen <- do.call(rbind, lapply(colnames(pred_err_matrix), function(r) {
  x <- select_individuals(r)
  data.frame(reference = r, n_candidates = sum(pred_err_matrix[, r] <= error_threshold),
             mean_pairwise_diff_pct = if (is.null(x)) NA else x$mean_diff,
             individuals = if (is.null(x)) "" else paste(x$individuals, collapse = ","))
}))
ref_screen <- ref_screen[order(-ref_screen$mean_pairwise_diff_pct), ]
ref_screen$rank <- seq_len(nrow(ref_screen)); ref_screen$rank[is.na(ref_screen$mean_pairwise_diff_pct)] <- NA
write.table(ref_screen, file.path(output_dir, "equifinality_reference_screening.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

individuals <- if (identical(unlist(params$individuals), "auto")) select_individuals(reference)$individuals else unlist(params$individuals)
stopifnot(all(individuals %in% all_healthy))
cat("Reference", reference, "- individuals:", paste(individuals, collapse = ", "), "\n")
```

    Reference pat12 - individuals: hea14, hea9, hea32 

``` r
w_ref <- W_ref[taxa, reference]
cand <- data.frame(
  healthy = all_healthy,
  err_pct = 100 * pred_err_matrix[all_healthy, reference],
  diff_pct = sapply(all_healthy, function(h) half_l1(W_hat[taxa, h, reference], w_ref)),
  stringsAsFactors = FALSE, row.names = NULL
)
cand$below_threshold <- cand$err_pct / 100 <= error_threshold
cand$shown <- cand$healthy %in% individuals
cand <- cand[order(cand$err_pct), ]

ok <- cand$healthy[cand$below_threshold]
pair_diff <- outer(ok, ok, Vectorize(function(a, b) half_l1(W_hat[taxa, a, reference], W_hat[taxa, b, reference])))
dimnames(pair_diff) <- list(ok, ok)

write.table(cand, file.path(output_dir, paste0("equifinality_", reference, "_candidate_individuals.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
kable(head(ref_screen, 8), digits = 1, caption = "Reference screening (best 8 references)")
```

|     | reference | n_candidates | mean_pairwise_diff_pct | individuals       | rank |
|:----|:----------|-------------:|-----------------------:|:------------------|-----:|
| 4   | pat4      |           29 |                   49.3 | hea3,hea24,hea26  |    1 |
| 12  | pat12     |            7 |                   45.4 | hea14,hea9,hea32  |    2 |
| 16  | pat16     |           20 |                   38.0 | hea1,hea7,hea28   |    3 |
| 7   | pat7      |           32 |                   37.4 | hea29,hea24,hea27 |    4 |
| 8   | pat8      |           29 |                   35.8 | hea29,hea11,hea6  |    5 |
| 9   | pat9      |           23 |                   34.1 | hea29,hea26,hea24 |    6 |
| 17  | pat17     |           12 |                   31.6 | hea1,hea3,hea11   |    7 |
| 5   | pat5      |           20 |                   31.4 | hea3,hea23,hea13  |    8 |

Reference screening (best 8 references)

``` r
kable(cand[cand$below_threshold, ], digits = 1,
      caption = paste0("Individuals reconstructed towards ", reference, " with approximation error <= ", error_threshold))
```

|     | healthy | err_pct | diff_pct | below_threshold | shown |
|:----|:--------|--------:|---------:|:----------------|:------|
| 14  | hea14   |     1.0 |     11.5 | TRUE            | TRUE  |
| 20  | hea20   |     1.4 |     15.3 | TRUE            | FALSE |
| 10  | hea10   |     2.5 |     21.1 | TRUE            | FALSE |
| 24  | hea24   |     2.7 |     30.1 | TRUE            | FALSE |
| 9   | hea9    |     3.4 |     34.8 | TRUE            | TRUE  |
| 17  | hea17   |     3.6 |     33.6 | TRUE            | FALSE |
| 32  | hea32   |     3.8 |     46.0 | TRUE            | TRUE  |

Individuals reconstructed towards pat12 with approximation error \<=
0.045

``` r
kable(round(pair_diff, 1), caption = "Pairwise composition difference (%) among these reconstructions")
```

|       | hea14 | hea20 | hea10 | hea24 | hea9 | hea17 | hea32 |
|:------|------:|------:|------:|------:|-----:|------:|------:|
| hea14 |   0.0 |  13.1 |  24.4 |  29.2 | 30.3 |  34.0 |  45.1 |
| hea20 |  13.1 |   0.0 |  26.2 |  27.1 | 30.9 |  30.0 |  44.2 |
| hea10 |  24.4 |  26.2 |   0.0 |  30.1 | 42.8 |  38.2 |  37.7 |
| hea24 |  29.2 |  27.1 |  30.1 |   0.0 | 45.2 |  38.6 |  45.7 |
| hea9  |  30.3 |  30.9 |  42.8 |  45.2 |  0.0 |  49.7 |  60.8 |
| hea17 |  34.0 |  30.0 |  38.2 |  38.6 | 49.7 |   0.0 |  40.8 |
| hea32 |  45.1 |  44.2 |  37.7 |  45.7 | 60.8 |  40.8 |   0.0 |

Pairwise composition difference (%) among these reconstructions

## Choosing the coloured taxa

The taxa that are shown individually are (i) the `n_top_reference_taxa`
most abundant taxa of the reference and (ii) the taxa with the largest
gain in abundance, $\max_h(\hat w_{hj} - w^{\mathrm{ref}}_j)$ over the
shown individuals, until `n_taxa` taxa are selected. Members of the
predefined Extras list are not coloured; they are always shown as the
group “Extra taxa”. Alternatively, `taxa_manual` fixes the list.

``` r
Wsel <- sapply(individuals, function(h) W_hat[taxa, h, reference])        # taxa x individuals
if (!is.null(taxa_manual)) {
  chosen_ids <- as.character(taxa_manual); source_of <- rep("manual", length(chosen_ids))
} else {
  eligible <- setdiff(taxa, EXTRAS)
  by_ref  <- eligible[order(-w_ref[eligible])][seq_len(params$n_top_reference_taxa)]
  gain    <- apply(Wsel - w_ref, 1, max)
  by_gain <- setdiff(eligible[order(-gain[eligible])], by_ref)[seq_len(params$n_taxa - params$n_top_reference_taxa)]
  chosen_ids <- c(by_ref, by_gain)
  source_of <- c(rep("most abundant in reference", length(by_ref)), rep("largest gain", length(by_gain)))
}
stopifnot(all(chosen_ids %in% taxa), length(chosen_ids) <= length(palette_taxa))
chosen_taxa <- data.frame(id = chosen_ids, colour = palette_taxa[seq_along(chosen_ids)], source = source_of,
                          stringsAsFactors = FALSE)
is_chosen <- taxa %in% chosen_taxa$id
```

## Contributions of taxa to the metabolites

``` r
metabolite_mode <- params$metabolite_mode
metabolite_pool <- if (!is.null(metabolites_manual)) as.character(metabolites_manual) else
  if (metabolite_mode == "auto") rownames(Smat) else curated_metabolites
stopifnot(all(metabolite_pool %in% rownames(Smat)))
candidate_ids <- metabolite_pool
M <- Smat[candidate_ids, taxa, drop = FALSE]            # metabolites x taxa

# compositions: reference first, then the individuals (weights restricted to the taxa of S)
compositions <- c(list(w_ref), lapply(individuals, function(h) W_hat[taxa, h, reference]))
names(compositions) <- c(reference, individuals)

# Extra mask: member of the predefined Extras, absent from the start (wStart == 0); coloured taxa are never Extra
extra_mask <- lapply(setNames(individuals, individuals), function(h) W_start[taxa, h] == 0 & taxa %in% EXTRAS & !is_chosen)
extra_mask[[reference]] <- rep(FALSE, length(taxa))      # no Extras in the reference
extra_mask <- extra_mask[names(compositions)]

# per-taxon contributions S_mj * w_j (metabolites x taxa) for every composition
contribution_matrix <- function(w) sweep(M, 2, w, `*`)
Cfull <- lapply(compositions, contribution_matrix)

# common scale per metabolite: largest stacked sum (positive or |negative|) among the four compositions
stack_extent <- function(C) pmax(rowSums(pmax(C, 0)), -rowSums(pmin(C, 0)))
scale_m <- do.call(pmax, lapply(Cfull, stack_extent))
has_scale <- scale_m > 1e-12
scale_m[!has_scale] <- 1                                  # metabolites without any contribution are excluded below
Cs <- lapply(Cfull, function(C) C / scale_m)              # scaled contributions
ref_value <- rowSums(Cs[[reference]])                     # reference value on the common scale

# group contributions: coloured taxa, all other taxa, Extra taxa
group_contrib <- function(C, ex) {
  chosen <- C[, chosen_taxa$id, drop = FALSE]
  other  <- rowSums(C[, !is_chosen & !ex, drop = FALSE])
  extra  <- rowSums(C[, !is_chosen & ex, drop = FALSE])
  cbind(chosen, other = other, extra = extra)
}
G <- Map(group_contrib, Cs, extra_mask)                   # list of metabolites x (n_taxa + 2) matrices
```

## Choosing the metabolites

For every metabolite the figure needs two properties: the three
reconstructions reproduce the reference value (**small gap**), and they
do so through **different taxa**, including Extra taxa (**large vis**).

- `vis`: mean over the pairs of individuals of half the L1 distance
  between their vectors of group contributions (coloured taxa, all other
  taxa, Extra taxa), on the common scale.
- `gap`: largest absolute deviation of an individual’s total from the
  reference value, on the common scale.
- `score = vis − gap`; the `n_metabolites` highest scores are shown.

In `metabolite_mode: "curated"` the ranking is applied to the 19
candidate metabolites of the first version of the figure (no further
filter). In `"auto"` all compounds of the S matrix are screened.
Compounds are considered only if they (i) are produced by at least
`min_producer_fraction` of the taxa (so that alternative producers
exist), (ii) have `gap ≤ gap_max`, (iii) have an Extra contribution of
at least `extra_min` (on the common scale) in at least one individual,
and (iv) are not an exact duplicate of another compound’s S row.

``` r
ind_names <- individuals
pairs_ind <- combn(ind_names, 2, simplify = FALSE)

vis <- Reduce(`+`, lapply(pairs_ind, function(p) 0.5 * rowSums(abs(G[[p[1]]] - G[[p[2]]])))) / length(pairs_ind)
gap <- do.call(pmax, lapply(ind_names, function(h) abs(rowSums(Cs[[h]]) - ref_value)))
extra_involvement <- do.call(pmax, lapply(ind_names, function(h) abs(G[[h]][, "extra"])))
n_producers <- rowSums(M != 0)
score <- vis - gap

eligible_m <- has_scale
if (is.null(metabolites_manual) && metabolite_mode == "auto") {
  eligible_m <- eligible_m & !duplicated(round(M, 8)) &
    n_producers >= params$min_producer_fraction * length(taxa) &
    gap <= params$gap_max & extra_involvement >= params$extra_min
}
cat(sum(eligible_m), "of", length(candidate_ids), "metabolites pass the filters\n")
```

    500 of 4195 metabolites pass the filters

``` r
order_m <- order(-score); order_m <- order_m[eligible_m[order_m]]
top <- order_m[seq_len(min(n_metabolites, length(order_m)))]    # shown metabolites, best first

ranking <- data.frame(
  compound_id = candidate_ids, metabolite = met_name(candidate_ids),
  reference_value = ref_value, vis = vis, gap = gap, extra_involvement = extra_involvement,
  n_producers = n_producers, eligible = eligible_m, score = score, row.names = NULL
)
ranking$rank <- NA_integer_; ranking$rank[order_m] <- seq_along(order_m)
ranking$shown <- seq_along(candidate_ids) %in% top
ranking <- ranking[!is.na(ranking$rank), ]
ranking <- ranking[order(ranking$rank), ]
write.table(head(ranking, 500), file.path(output_dir, paste0("equifinality_", reference, "_metabolite_ranking.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
kable(head(ranking, 15), digits = 3, caption = "Metabolites ranked by score = vis - gap (best 15)")
```

|  | compound_id | metabolite | reference_value | vis | gap | extra_involvement | n_producers | eligible | score | rank | shown |
|:---|:---|:---|---:|---:|---:|---:|---:|:---|---:|---:|:---|
| 65 | C00092 | D-Glucose 6-phosphate | 0.220 | 0.633 | 0.070 | 0.050 | 267 | TRUE | 0.563 | 1 | TRUE |
| 610 | C00921 | Dihydropteroate | 0.073 | 0.611 | 0.057 | 0.039 | 170 | TRUE | 0.555 | 2 | TRUE |
| 105 | C00136 | Butanoyl-CoA | 0.440 | 0.598 | 0.064 | 0.119 | 179 | TRUE | 0.535 | 3 | TRUE |
| 1507 | C04419 | Carboxybiotin-carboxyl-carrier protein | -0.056 | 0.574 | 0.056 | 0.128 | 199 | TRUE | 0.518 | 4 | TRUE |
| 64 | C00091 | Succinyl-CoA | 0.376 | 0.520 | 0.028 | 0.032 | 249 | TRUE | 0.492 | 5 | TRUE |
| 2716 | C16240 | \[Lipoyl-carrier protein\]-L-lysine | -0.153 | 0.512 | 0.025 | 0.043 | 244 | TRUE | 0.487 | 6 | TRUE |
| 187 | C00233 | 4-Methyl-2-oxopentanoate | 0.453 | 0.505 | 0.039 | 0.114 | 196 | TRUE | 0.465 | 7 | TRUE |
| 548 | C00789 | CDP-ribitol | 0.496 | 0.470 | 0.062 | 0.144 | 220 | TRUE | 0.408 | 8 | TRUE |
| 45 | C00071 | Aldehyde | 0.579 | 0.430 | 0.023 | 0.070 | 246 | TRUE | 0.407 | 9 | TRUE |
| 136 | C00169 | Carbamoyl phosphate | 0.023 | 0.581 | 0.175 | 0.064 | 289 | TRUE | 0.406 | 10 | TRUE |
| 266 | C00344 | Phosphatidylglycerol | -0.891 | 0.450 | 0.056 | 0.079 | 222 | TRUE | 0.393 | 11 | FALSE |
| 1912 | C05947 | L-erythro-4-Hydroxyglutamate | -0.327 | 0.477 | 0.088 | 0.120 | 189 | TRUE | 0.389 | 12 | FALSE |
| 2672 | C15972 | Enzyme N6-(lipoyl)lysine | -0.970 | 0.460 | 0.084 | 0.173 | 234 | TRUE | 0.376 | 13 | FALSE |
| 19 | C00040 | Acyl-CoA | -0.738 | 0.438 | 0.064 | 0.074 | 222 | TRUE | 0.374 | 14 | FALSE |
| 423 | C00576 | Betaine aldehyde | 0.988 | 0.392 | 0.019 | 0.061 | 247 | TRUE | 0.373 | 15 | FALSE |

Metabolites ranked by score = vis - gap (best 15)

## Composition shares and tables

``` r
share <- function(w, ex) c(coloured = sum(w[is_chosen]), other = sum(w[!is_chosen & !ex]), extra = sum(w[!is_chosen & ex]))
group_comp <- do.call(rbind, Map(share, compositions, extra_mask))
group_comp <- data.frame(composition = names(compositions), group_comp, row.names = NULL)
colnames(group_comp)[2:4] <- c("coloured_taxa_pct", "all_other_taxa_pct", "extra_taxa_pct")
write.table(group_comp, file.path(output_dir, paste0("equifinality_", reference, "_group_composition.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)

short_taxon <- function(id) {
  # same rule as in the figure legend: "G. species"; Lachnospiraceae bacterium -> "Lachnosp." + strain
  n <- strsplit(gsub("[][]", "", taxon_name(id)), "_")[[1]]
  if (n[2] == "bacterium") return(paste("Lachnosp.", paste(n[-(1:2)], collapse = "_")))
  if (n[2] == "sp.")       return(paste0(substr(n[1], 1, 1), ". sp. ", paste(n[-(1:2)], collapse = "_")))
  paste0(substr(n[1], 1, 1), ". ", n[2])
}
chosen_taxa$name <- taxon_name(chosen_taxa$id)
chosen_taxa$short <- vapply(chosen_taxa$id, short_taxon, "")

taxa_tab <- data.frame(taxon_id = chosen_taxa$id, taxon = chosen_taxa$name, label = chosen_taxa$short,
                       colour = chosen_taxa$colour, wRef = W_ref[chosen_taxa$id, reference])
for (h in individuals) {
  taxa_tab[[paste0("wStart_", h)]] <- W_start[chosen_taxa$id, h]
  taxa_tab[[paste0("wHat_", h)]]   <- W_hat[chosen_taxa$id, h, reference]
}
write.table(taxa_tab, file.path(output_dir, paste0("equifinality_", reference, "_chosen_taxa.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)

# long table behind the stacked bars
figure_data <- do.call(rbind, lapply(names(G), function(cn) {
  g <- G[[cn]][candidate_ids[top], , drop = FALSE]
  d <- as.data.frame(g); d$compound_id <- rownames(g)
  d <- pivot_longer(d, -compound_id, names_to = "group", values_to = "scaled_contribution")
  d$composition <- cn
  d$group_label <- ifelse(d$group %in% chosen_taxa$id, chosen_taxa$short[match(d$group, chosen_taxa$id)],
                          ifelse(d$group == "other", "all other taxa", "Extra taxa"))
  d$metabolite <- met_name(d$compound_id)
  d$total <- rowSums(g)[d$compound_id]
  d$reference_value <- ref_value[match(d$compound_id, candidate_ids)]
  d$shown <- TRUE
  d[, c("composition", "compound_id", "metabolite", "group", "group_label", "scaled_contribution", "total", "reference_value", "shown")]
}))
write.table(figure_data, file.path(output_dir, paste0("equifinality_", reference, "_figure_data.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)

kable(taxa_tab[, c("label", "wRef", paste0("wHat_", individuals))], digits = 2,
      caption = "Coloured taxa: abundance (%) in the reference and in the reconstructions")
```

|             | label                   |  wRef | wHat_hea14 | wHat_hea9 | wHat_hea32 |
|:------------|:------------------------|------:|-----------:|----------:|-----------:|
| 658086      | Lachnosp. 3_1_57FAA_CT1 | 19.62 |      19.57 |     19.29 |      17.57 |
| 411470      | M. gnavus               | 14.71 |      14.83 |      0.00 |      13.32 |
| 657321      | R. bromii               |  9.49 |       9.84 |     10.41 |       0.00 |
| 483216      | B. eggerthii            |  7.80 |       7.64 |      7.33 |       0.00 |
| 483217      | P. dorei                |  6.02 |       5.94 |      4.71 |       0.00 |
| 537937      | B. longum               |  5.36 |       6.07 |      7.70 |       6.35 |
| 445970      | A. putredinis           |  3.89 |       3.79 |      2.95 |       4.61 |
| 500632      | C. nexile               |  3.05 |       0.00 |      0.00 |       0.00 |
| 658082      | Lachnosp. 2_1_58FAA     |  0.00 |       0.00 |     12.21 |       0.00 |
| 435590      | P. vulgatus             |  2.04 |       2.20 |      1.66 |       5.77 |
| 457424      | B. fragilis             |  0.00 |       0.00 |      0.00 |       2.58 |
| 1349822     | C. fastidiosus          |  0.07 |       0.32 |      0.84 |       2.54 |
| 1118060     | E. massiliensis         |  0.00 |       0.00 |      0.00 |       2.46 |
| UP000008960 | A. hadrus               |  0.00 |       0.00 |      0.00 |       2.12 |
| 226186      | B. thetaiotaomicron     |  0.00 |       0.51 |      2.09 |       0.00 |

Coloured taxa: abundance (%) in the reference and in the reconstructions

``` r
kable(group_comp, digits = 1, caption = "Composition shares (%) shown in the right-hand bars")
```

| composition | coloured_taxa_pct | all_other_taxa_pct | extra_taxa_pct |
|:------------|------------------:|-------------------:|---------------:|
| pat12       |              72.1 |               27.9 |            0.0 |
| hea14       |              70.7 |               28.6 |            0.7 |
| hea9        |              69.2 |               29.9 |            0.9 |
| hea32       |              57.3 |               39.0 |            3.6 |

Composition shares (%) shown in the right-hand bars

``` r
# ---- LaTeX tables (booktabs; italic genus + species) ----------------------------------------
tex_taxon <- function(id) {
  nm <- gsub("[][]", "", taxon_name(id))
  nm <- gsub("([0-9])_([0-9])", "\\1@@\\2", nm); nm <- gsub("([0-9])_([0-9])", "\\1@@\\2", nm)
  w <- strsplit(gsub("_", " ", nm), " ")[[1]]; w <- gsub("@@", "\\_", w, fixed = TRUE)
  ital <- rep(FALSE, length(w)); ital[seq_len(min(2, length(w)))] <- TRUE
  for (j in which(w == "subsp.")) if (j < length(w)) ital[j + 1] <- TRUE
  if (w[2] == "bacterium") ital[2] <- FALSE
  out <- character(); i <- 1
  while (i <= length(w)) {
    if (ital[i]) { j <- i; while (j < length(w) && ital[j + 1]) j <- j + 1
      out <- c(out, paste0("\\textit{", paste(w[i:j], collapse = " "), "}")); i <- j + 1
    } else { out <- c(out, w[i]); i <- i + 1 }
  }
  paste(out, collapse = " ")
}
fmt <- function(x, d = 1) formatC(x, format = "f", digits = d)
write_tex_table <- function(file, header, rows, align, caption, label) {
  writeLines(c("\\begin{table}[ht]", "\\centering", "\\small",
               paste0("\\begin{tabular}{", align, "}"), "\\toprule",
               paste0(paste(header, collapse = " & "), " \\\\"), "\\midrule",
               paste0(rows, " \\\\"), "\\bottomrule", "\\end{tabular}",
               paste0("\\caption{", caption, "}"), paste0("\\label{", label, "}"), "\\end{table}"), file)
}

# individuals
ind_tab <- cand[match(individuals, cand$healthy), ]
ind_tab$extra_pct <- group_comp$extra_taxa_pct[match(individuals, group_comp$composition)]
rows_i <- sprintf("%s & %s & %s & %s", ind_tab$healthy, fmt(ind_tab$err_pct), fmt(ind_tab$diff_pct, 0), fmt(ind_tab$extra_pct))
write_tex_table(file.path(output_dir, paste0("Table_equifinality_", reference, "_individuals.tex")),
                c("Healthy individual", "Approximation error (\\%)", "Composition difference (\\%)", "Extra taxa (\\%)"),
                rows_i, "lrrr",
                paste0("Healthy individuals reconstructed towards ", reference, " with low approximation error. ",
                       "Composition difference is half the L1 distance between the reconstructed and the reference composition; ",
                       "Extra taxa are predefined taxa absent from the starting community."),
                paste0("tab:equifinality_", reference, "_individuals"))

# taxa
rows_t <- sprintf("%s & %s & %s", vapply(chosen_taxa$id, tex_taxon, ""), fmt(taxa_tab$wRef, 1),
                  do.call(paste, c(lapply(individuals, function(h) fmt(taxa_tab[[paste0("wHat_", h)]], 1)), sep = " & ")))
write_tex_table(file.path(output_dir, paste0("Table_equifinality_", reference, "_taxa.tex")),
                c("Taxon", paste0("Reference ", reference), paste0("Reconstruction ", individuals)),
                rows_t, paste0("lr", strrep("r", length(individuals))),
                paste0("Relative abundance (\\%) of the coloured taxa in the ", reference, " reference and in the reconstructions."),
                paste0("tab:equifinality_", reference, "_taxa"))
```

## Equifinality figure

``` r
# Drawing in one coordinate system in inches (1 unit = 1 inch), so that layout, fonts and markers are exact.
# Layout (inches): figure width 7.2; row axes of equal height; left block = row labels and y ticks,
# then the stacked bars (4.4 parts), then the composition bar (1 part).
LAY <- list(W = 7.2, row_in = 1.4, top_in = 0.55, xlab_in = 1.8, leg_in_row = 0.21, leg_in_pad = 0.2,
            left = 0.142, right = 0.97, hspace = 0.1, wspace = 0.06, wr = c(4.4, 1),
            ylim = 1.12, bar_w = 0.78, comp_h = 0.4,
            fs_row = 10.5, fs_tick = 10, fs_met = 10.5, fs_comp = 10.5, fs_leg = 10, fs_top = 11)

pt  <- function(x) x / .pt                       # font size in pt -> geom_text size
lw  <- function(x) x / 0.75 / .pt                # line width in pt -> ggplot linewidth

taxon_label <- function(short, id) {
  # conventional italics: whole name italic; for "Lachnosp. <strain>" only "Lachnosp." is italic
  if (startsWith(short, "Lachnosp. ")) {
    sprintf('italic("Lachnosp.")*" %s"', sub("^Lachnosp\\. ", "", short))
  } else sprintf('italic("%s")', short)
}

draw_equifinality <- function(Gs, comps, extra_mask, ref_value, top, metab_labels, info, L = LAY, reference) {
  n <- length(Gs); nm <- length(top)
  L$xlab_in <- max(1.4, 0.707 * (0.073 * max(nchar(unlist(strsplit(metab_labels, "\n")))) + 0.15) + 0.1)   # room for the rotated labels
  axh <- n * L$row_in / (n + (n - 1) * L$hspace); gap <- L$hspace * axh
  H <- L$top_in + n * L$row_in + L$xlab_in
  k <- L$W * (L$right - L$left) / (sum(L$wr) + L$wspace * mean(L$wr))
  a1 <- L$wr[1] * k; a2 <- L$wr[2] * k; ws <- L$wspace * mean(L$wr) * k
  x0 <- L$W * L$left; xc0 <- x0 + a1 + ws
  ytop <- H - L$top_in - (seq_len(n) - 1) * (axh + gap); ybot <- ytop - axh
  xr <- c(-0.55, nm - 0.55); X <- function(m) x0 + (m - xr[1]) / diff(xr) * a1
  Y  <- function(r, y) ybot[r] + (y + L$ylim) / (2 * L$ylim) * axh
  Xc <- function(v) xc0 + v / 100 * a2
  Yc <- function(r, y) ybot[r] + (y + 0.5) * axh

  grp_cols <- c(chosen_taxa$colour, col_other, col_extra)
  grp_ids  <- c(chosen_taxa$id, "other", "extra")

  # stacked rectangles: positive part up from 0, negative part down from 0, in the stacking order of the groups
  rects <- list(); comp_rects <- list()
  for (r in seq_len(n)) {
    g <- Gs[[r]][top, grp_ids, drop = FALSE]
    up <- rep(0, nm); dn <- rep(0, nm)
    w <- comps[[r]]; ex <- extra_mask[[r]]
    left <- 0
    for (gi in seq_along(grp_ids)) {
      v <- g[, gi]; p <- pmax(v, 0); q <- pmin(v, 0)
      rects[[length(rects) + 1]] <- data.frame(
        r = r, m = seq_len(nm) - 1, fill = grp_cols[gi],
        xmin = X(seq_len(nm) - 1 - L$bar_w / 2), xmax = X(seq_len(nm) - 1 + L$bar_w / 2),
        ymin = Y(r, c(up)), ymax = Y(r, up + p))
      rects[[length(rects) + 1]] <- data.frame(
        r = r, m = seq_len(nm) - 1, fill = grp_cols[gi],
        xmin = X(seq_len(nm) - 1 - L$bar_w / 2), xmax = X(seq_len(nm) - 1 + L$bar_w / 2),
        ymin = Y(r, dn + q), ymax = Y(r, c(dn)))
      up <- up + p; dn <- dn + q
      wsum <- if (grp_ids[gi] == "other") sum(w[!is_chosen & !ex]) else if (grp_ids[gi] == "extra") sum(w[!is_chosen & ex]) else w[grp_ids[gi]]
      comp_rects[[length(comp_rects) + 1]] <- data.frame(
        r = r, fill = grp_cols[gi], xmin = Xc(left), xmax = Xc(left + wsum),
        ymin = Yc(r, -L$comp_h / 2), ymax = Yc(r, L$comp_h / 2))
      left <- left + wsum
    }
  }
  rects <- do.call(rbind, rects); comp_rects <- do.call(rbind, comp_rects)
  rects <- rects[abs(rects$ymax - rects$ymin) > 1e-12, ]

  totals <- do.call(rbind, lapply(seq_len(n), function(r)
    data.frame(r = r, x = X(seq_len(nm) - 1), y = Y(r, rowSums(Gs[[r]][top, , drop = FALSE])))))
  refpts <- do.call(rbind, lapply(seq_len(n), function(r)
    data.frame(r = r, x = X(seq_len(nm) - 1), y = Y(r, ref_value[top]))))

  p <- ggplot() + coord_fixed(xlim = c(0, L$W), ylim = c(0, H), expand = FALSE, clip = "off") +
    theme_void() + theme(plot.margin = margin(0, 0, 0, 0), plot.background = element_rect(fill = "white", colour = NA))

  # shaded background of the reference row (stacked-bar axes and composition axes separately)
  p <- p + annotate("rect", xmin = x0, xmax = x0 + a1, ymin = ybot[1], ymax = ytop[1], fill = "#f1ecdc") +
    annotate("rect", xmin = xc0, xmax = xc0 + a2, ymin = ybot[1], ymax = ytop[1], fill = "#f1ecdc")
  # vertical separators between metabolites
  sep <- expand.grid(r = seq_len(n), c = seq_len(nm - 1) - 1)
  p <- p + geom_segment(data = data.frame(x = X(sep$c + 0.5), y = ybot[sep$r], yend = ytop[sep$r]),
                        aes(x = x, xend = x, y = y, yend = yend), colour = "#dddddd", linewidth = lw(0.5))
  # bars
  p <- p + geom_rect(data = rects, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = I(fill)), colour = NA) +
    geom_rect(data = comp_rects, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = I(fill)), colour = NA)
  # zero line, y axis spine, ticks and tick labels
  p <- p + geom_segment(data = data.frame(y = Y(seq_len(n), 0)), aes(x = x0, xend = x0 + a1, y = y, yend = y), linewidth = lw(0.5)) +
    geom_segment(data = data.frame(y0 = ybot, y1 = ytop), aes(x = x0, xend = x0, y = y0, yend = y1), linewidth = lw(0.7))
  tk <- expand.grid(r = seq_len(n), v = c(-1, 0, 1))
  p <- p + geom_segment(data = data.frame(y = Y(tk$r, tk$v)), aes(x = x0 - 0.028, xend = x0, y = y, yend = y), linewidth = lw(0.7)) +
    geom_text(data = data.frame(y = Y(tk$r, tk$v), lab = c(paste0(intToUtf8(8722L), "1"), "0", "1")[match(tk$v, c(-1, 0, 1))]),
              aes(x = x0 - 0.06, y = y, label = lab), hjust = 1, vjust = 0.5, size = pt(L$fs_tick))
  # markers: reference value (x) and reconstructed value (dot, individuals only)
  p <- p + geom_point(data = refpts, aes(x = x, y = y), shape = 4, size = 7.5 / .pt * 1.05, stroke = 0.75, colour = "black") +
    geom_point(data = totals[totals$r > 1, ], aes(x = x, y = y), shape = 16, size = 4 / .pt * 1.45, stroke = 0, colour = "black")
  # row labels
  p <- p + geom_text(data = data.frame(r = seq_len(n), y = (ybot + ytop) / 2, lab = info,
                                       face = c("bold", rep("plain", n - 1))),
                     aes(x = x0 - 0.33, y = y, label = lab, fontface = face), hjust = 1, vjust = 0.5,
                     size = pt(L$fs_row), lineheight = 1.0)
  # metabolite labels (45 degrees, right-aligned at the tick)
  p <- p + geom_text(data = data.frame(x = X(seq_len(nm) - 1), y = ybot[n] - 0.06, lab = metab_labels),
                     aes(x = x, y = y, label = lab), angle = 45, hjust = 1, vjust = 1, size = pt(L$fs_met))
  # composition axis: title and 0 / 100 % labels
  p <- p + annotate("text", x = xc0 + a2 / 2, y = ytop[1] + 0.055, label = "composition", vjust = 0, size = pt(L$fs_comp)) +
    annotate("text", x = xc0, y = Yc(n, -0.25), label = "0", hjust = 0, vjust = 1, size = pt(L$fs_tick)) +
    annotate("text", x = xc0 + a2, y = Yc(n, -0.25), label = "100 %", hjust = 1, vjust = 1, size = pt(L$fs_tick))
  # marker legend (top right)
  yl <- H - 0.17
  p <- p + annotate("point", x = 3.55, y = yl, shape = 4, size = 6 / .pt * 1.05, stroke = 0.75) +
    annotate("text", x = 3.72, y = yl, label = "reference value", hjust = 0, size = pt(L$fs_top)) +
    annotate("point", x = 5.3, y = yl, shape = 16, size = 4 / .pt * 1.45, stroke = 0) +
    annotate("text", x = 5.47, y = yl, label = "reconstructed value", hjust = 0, size = pt(L$fs_top))
  list(plot = p, H = H)
}

taxa_legend <- function(L = LAY, ncol_leg = 4) {
  labs <- unname(c(Map(function(s, i) parse(text = taxon_label(s, i))[[1]], chosen_taxa$short, chosen_taxa$id),
                   list("all other taxa", "Extra taxa")))   # unnamed: named labels would be matched by name
  d <- data.frame(g = factor(c(chosen_taxa$id, "other", "extra"), levels = c(chosen_taxa$id, "other", "extra")), y = 1)
  nrow_leg <- ceiling(length(labs) / ncol_leg)
  pl <- ggplot(d, aes(x = g, y = y, fill = g)) + geom_col() +
    scale_fill_manual(values = setNames(c(chosen_taxa$colour, col_other, col_extra), levels(d$g)),
                      labels = as.expression(labs), name = NULL) +
    guides(fill = guide_legend(nrow = nrow_leg, byrow = FALSE)) +
    theme(legend.position = "bottom", legend.text.align = 0, legend.text = element_text(size = L$fs_leg, hjust = 0, margin = margin(l = 3, r = 4)),
          legend.key.width = unit(0.15, "in"), legend.key.height = unit(0.17, "in"),
          legend.key = element_rect(fill = NA, colour = NA), legend.background = element_rect(fill = NA, colour = NA),
          legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, 0, 0))
  cowplot::get_legend(pl)
}
```

``` r
# row labels: reference and the three individuals with approximation error and composition difference
info_lab <- c(paste0(reference, "\nreference"),
              sapply(individuals, function(h) {
                i <- cand[cand$healthy == h, ]
                sprintf("%s\nerr %.1f %%\ndiff %.0f %%", h, i$err_pct, i$diff_pct)
              }))

metab_labels <- vapply(strwrap(met_name(candidate_ids[top]), width = 60, simplify = FALSE), paste, "", collapse = "\n")   # wrap only very long names

fig <- draw_equifinality(G, compositions, extra_mask, ref_value, top, metab_labels, info_lab, reference = reference)
leg <- taxa_legend()
leg_in <- LAY$leg_in_row * ceiling((nrow(chosen_taxa) + 2) / 4) + LAY$leg_in_pad

final <- cowplot::plot_grid(fig$plot, cowplot::ggdraw(leg), ncol = 1, rel_heights = c(fig$H, leg_in))
fig_height <- fig$H + leg_in

png_file <- file.path(figure_dir, paste0(fig_name, ".png"))
pdf_file <- file.path(figure_dir, paste0(fig_name, ".pdf"))
ggsave(png_file, final, width = LAY$W, height = fig_height, units = "in", dpi = png_dpi, bg = "white")
ggsave(pdf_file, final, width = LAY$W, height = fig_height, units = "in",
       device = if (capabilities("cairo")) cairo_pdf else "pdf", bg = "white")
include_graphics(png_file)
```

![](figures/equifinality_pat12_three_top10_auto.png)

**Figure.** Different healthy starting communities reach the metabolic
potential of the CRC reference pat12 with low approximation error, but
through different compositions. Top row: reference composition (right)
and its taxon contributions to 10 metabolites. Rows below:
reconstructions of hea14, hea9, hea32 (error 1.0 %, 3.4 %, 3.8 %); the
first is the individual with the best approximation and the largest
overlap with the reference, shown for comparison. Each bar stacks the
contributions $S_{mj}\,w_j$ of the coloured taxa, of all other taxa and
of Extra taxa; positive contributions are stacked upwards and negative
ones downwards. Every metabolite is scaled to the largest stacked sum
among the compositions. × is the reference value, ● the reconstructed
value. The right-hand bars show the composition. “diff” is the
composition difference to the reference.

## Numbers quoted in the Results text

``` r
idx <- function(h) which(names(compositions) == h)
tv <- list()
for (h in individuals) {
  i <- cand[cand$healthy == h, ]
  tv[[h]] <- data.frame(
    individual = h, err_pct = i$err_pct, diff_pct = i$diff_pct,
    coloured_pct = group_comp$coloured_taxa_pct[idx(h)], other_pct = group_comp$all_other_taxa_pct[idx(h)],
    extra_pct = group_comp$extra_taxa_pct[idx(h)],
    n_taxa_hat = sum(W_hat[taxa, h, reference] > presence_threshold),
    n_extra = sum(extra_mask[[h]] & W_hat[taxa, h, reference] > presence_threshold),
    max_abs_gap_shown = max(abs(rowSums(Cs[[h]][candidate_ids[top], , drop = FALSE]) - ref_value[candidate_ids[top]])))
}
tv <- do.call(rbind, tv)
ref_row <- data.frame(individual = reference, err_pct = NA, diff_pct = NA,
                      coloured_pct = group_comp$coloured_taxa_pct[1], other_pct = group_comp$all_other_taxa_pct[1],
                      extra_pct = 0, n_taxa_hat = sum(w_ref > presence_threshold), n_extra = 0, max_abs_gap_shown = NA)
tv <- rbind(ref_row, tv)

extra_ids <- lapply(individuals, function(h) taxa[extra_mask[[h]] & W_hat[taxa, h, reference] > presence_threshold])
names(extra_ids) <- individuals
extra_tab <- do.call(rbind, lapply(individuals, function(h) {
  if (!length(extra_ids[[h]])) return(NULL)
  data.frame(individual = h, taxon_id = extra_ids[[h]], taxon = taxon_name(extra_ids[[h]]),
             wHat = W_hat[extra_ids[[h]], h, reference], in_reference = W_ref[extra_ids[[h]], reference] > 0)
}))
mean_pair_diff <- mean(sapply(pairs_ind, function(p) 0.5 * sum(abs(compositions[[p[1]]] - compositions[[p[2]]]))))

write.table(tv, file.path(output_dir, paste0("equifinality_", reference, "_text_values.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
if (!is.null(extra_tab))
  write.table(extra_tab, file.path(output_dir, paste0("equifinality_", reference, "_extra_taxa.tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
cat("Mean pairwise composition difference among the three reconstructions (%):", round(mean_pair_diff, 1), "\n")
```

    Mean pairwise composition difference among the three reconstructions (%): 45.4 

``` r
cat("Shown metabolites:", paste(metab_labels, collapse = "; "), "\n")
```

    Shown metabolites: D-Glucose 6-phosphate; Dihydropteroate; Butanoyl-CoA; Carboxybiotin-carboxyl-carrier protein; Succinyl-CoA; [Lipoyl-carrier protein]-L-lysine; 4-Methyl-2-oxopentanoate; CDP-ribitol; Aldehyde; Carbamoyl phosphate 

``` r
kable(tv, digits = 2)
```

|  | individual | err_pct | diff_pct | coloured_pct | other_pct | extra_pct | n_taxa_hat | n_extra | max_abs_gap_shown |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | pat12 | NA | NA | 72.06 | 27.94 | 0.00 | 78 | 0 | NA |
| hea14 | hea14 | 1.00 | 11.53 | 70.72 | 28.56 | 0.72 | 63 | 5 | 0.06 |
| hea9 | hea9 | 3.38 | 34.85 | 69.19 | 29.90 | 0.90 | 46 | 2 | 0.18 |
| hea32 | hea32 | 3.78 | 45.97 | 57.31 | 39.04 | 3.64 | 54 | 4 | 0.07 |

``` r
if (!is.null(extra_tab)) kable(extra_tab, digits = 2, caption = "Extra taxa of the shown individuals")
```

|  | individual | taxon_id | taxon | wHat | in_reference |
|:---|:---|:---|:---|---:|:---|
| 2100482 | hea14 | 2100482 | Escherichia_coli_O83:H31 | 0.12 | FALSE |
| 326425 | hea14 | 326425 | Lactobacillus_helveticus_CNRZ32 | 0.07 | FALSE |
| 644042 | hea14 | 644042 | Lactiplantibacillus_plantarum_JDM1 | 0.14 | FALSE |
| 469607 | hea14 | 469607 | Fusobacterium_animalis_4_8 | 0.16 | FALSE |
| 556263 | hea14 | 556263 | Fusobacterium_necrophorum_D12 | 0.23 | FALSE |
| 316435 | hea9 | 316435 | Escherichia_coli_Nissle_1917 | 0.54 | FALSE |
| 706433 | hea9 | 706433 | Solobacterium_moorei_F0204 | 0.37 | FALSE |
| 1042402 | hea32 | 1042402 | Lactococcus_lactis_subsp.\_lactis_CNCM_I-1631 | 0.55 | FALSE |
| 1408260 | hea32 | 1408260 | Lactococcus_lactis_subsp.\_lactis_bv.\_diacetylactis_LD61 | 0.70 | FALSE |
| 3164351 | hea32 | 316435 | Escherichia_coli_Nissle_1917 | 1.26 | FALSE |
| 6440421 | hea32 | 644042 | Lactiplantibacillus_plantarum_JDM1 | 1.13 | FALSE |

Extra taxa of the shown individuals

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
    [1] stats     graphics  grDevices utils     datasets  methods   base     

    other attached packages:
    [1] knitr_1.51    cowplot_1.2.0 ggplot2_4.0.3 tidyr_1.3.2   dplyr_1.2.1  

    loaded via a namespace (and not attached):
     [1] gtable_0.3.6       jsonlite_2.0.0     compiler_4.6.1     tidyselect_1.2.1  
     [5] png_0.1-9          textshaping_1.0.5  systemfonts_1.3.2  scales_1.4.0      
     [9] yaml_2.3.12        fastmap_1.2.0      R6_2.6.1           labeling_0.4.3    
    [13] generics_0.1.4     tibble_3.3.1       pillar_1.11.1      RColorBrewer_1.1-3
    [17] rlang_1.3.0        xfun_0.59          S7_0.2.2           otel_0.2.0        
    [21] cli_3.6.6          withr_3.0.2        magrittr_2.0.5     digest_0.6.39     
    [25] grid_4.6.1         rstudioapi_0.19.0  lifecycle_1.0.5    vctrs_0.7.3       
    [29] evaluate_1.0.5     glue_1.8.1         farver_2.1.2       ragg_1.5.2        
    [33] rmarkdown_2.31     purrr_1.2.2        tools_4.6.1        pkgconfig_2.0.3   
    [37] htmltools_0.5.9   
