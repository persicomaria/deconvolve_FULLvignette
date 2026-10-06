---
title: "Reference selection and variability in reconstruction performance"
format:
  html:
    toc: true
    code-fold: true
    code-tools: true
    embed-resources: true
    page-layout: full
    keep-md: true
execute:
  echo: true
  message: false
  warning: true
  cache: false
params:
  project_dir: "/home/eva/Documents/microbiomeDeconvolve/"
  results_dir: "data/dcvltn_results_2Oct2026"
  output_dir: "results/reference_selection"
  plot_function: "src/plot_reconstruction_pca_v3.R"
---

This document recomputes the analysis of all 32 healthy starting individuals and 22 CRC references (704 pairs), exports the tables and profiles, and saves all figures as PNG files at 300 dpi.

Before rendering, adjust the paths in `params` above. Place `plot_reconstruction_pca_v3.R` in the project root, or specify its path in `plot_function`. Input files contain the reconstruction object `res`; annotation files are read from `data`.

PCA uses all features, with centering and no variance scaling (`center = TRUE, scale. = FALSE`). Microbial compositions are CLR transformed after adding the same pseudocount used for the Aitchison distances. Metabolic profiles are used directly. Selection of loading arrows affects only the annotations, not the PCA input.



## Packages and settings


::: {.cell}

```{.r .cell-code}
library(corrplot)
```

::: {.cell-output .cell-output-stderr}

```
corrplot 0.95 loaded
```


:::

```{.r .cell-code}
library(compositions)
```

::: {.cell-output .cell-output-stderr}

```
Welcome to compositions, a package for compositional data analysis.
Find an intro with "? compositions"
```


:::

::: {.cell-output .cell-output-stderr}

```

Attaching package: 'compositions'
```


:::

::: {.cell-output .cell-output-stderr}

```
The following objects are masked from 'package:stats':

    anova, cor, cov, dist, var
```


:::

::: {.cell-output .cell-output-stderr}

```
The following object is masked from 'package:graphics':

    segments
```


:::

::: {.cell-output .cell-output-stderr}

```
The following objects are masked from 'package:base':

    %*%, norm, scale, scale.default
```


:::

```{.r .cell-code}
library(ggplot2)
library(ggrepel)
library(patchwork)

results_dir <- params$results_dir
output_dir <- params$output_dir

figure_dir <- file.path(output_dir, "figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)


healthy_names <- paste0("hea", 1:32)
reference_names <- paste0("pat", 1:22)

png_dpi <- 300

aitchison_pseudocount <- 1e-6


# Named vectors mapping feature IDs to readable labels.

load("data/newNAMS.rda")
load("data/CHEMnamsKEGGCMPD.rda")

taxon_label_map <- newNAMS
metabolic_label_map <- CHEMnamsKEGGCMPD
```
:::


## Locate and load reconstruction results


::: {.cell}

```{.r .cell-code}
getwd()
```

::: {.cell-output .cell-output-stdout}

```
[1] "/home/eva/Documents/microbiomeDeconvolve"
```


:::

```{.r .cell-code}
results_dir
```

::: {.cell-output .cell-output-stdout}

```
[1] "data/dcvltn_results_2Oct2026"
```


:::

```{.r .cell-code}
dir.exists(results_dir)
```

::: {.cell-output .cell-output-stdout}

```
[1] TRUE
```


:::

```{.r .cell-code}
result_files <- list.files(
  results_dir,
  pattern = "\\.(rda|rdata)$",
  full.names = TRUE,
  recursive = TRUE,
  ignore.case = TRUE
)

length(result_files)
```

::: {.cell-output .cell-output-stdout}

```
[1] 704
```


:::

```{.r .cell-code}
head(result_files)
```

::: {.cell-output .cell-output-stdout}

```
[1] "data/dcvltn_results_2Oct2026/dcvltn_reverseB_hea1_pat1.rda" 
[2] "data/dcvltn_results_2Oct2026/dcvltn_reverseB_hea1_pat10.rda"
[3] "data/dcvltn_results_2Oct2026/dcvltn_reverseB_hea1_pat11.rda"
[4] "data/dcvltn_results_2Oct2026/dcvltn_reverseB_hea1_pat12.rda"
[5] "data/dcvltn_results_2Oct2026/dcvltn_reverseB_hea1_pat13.rda"
[6] "data/dcvltn_results_2Oct2026/dcvltn_reverseB_hea1_pat14.rda"
```


:::

```{.r .cell-code}
pair_ids <- sub(
  ".*(hea[0-9]+_pat[0-9]+).*", "\\1",
  basename(result_files)
)

file_index <- data.frame(
  file = result_files,
  healthy = sub("_.*", "", pair_ids),
  reference = sub(".*_", "", pair_ids)
)
```
:::



::: {.cell}

```{.r .cell-code}
# Each file contains res$wStart/wHat/wRef, dStart/dHat/dRef and predErr.
# Start depends only on the healthy individual; ref depends only on the CRC one.
# Named indexing explicitly aligns features when the vectors have different order.

loaded <- new.env()
load(file_index$file[1], envir = loaded)
taxon_names <- names(loaded$res$wStart)
feature_names <- names(loaded$res$dStart)

W_start <- matrix(NA_real_, length(taxon_names), length(healthy_names),
                  dimnames = list(taxon_names, healthy_names))
W_ref <- matrix(NA_real_, length(taxon_names), length(reference_names),
                dimnames = list(taxon_names, reference_names))
W_hat <- array(NA_real_, c(length(taxon_names), length(healthy_names), length(reference_names)),
               dimnames = list(taxon_names, healthy_names, reference_names))
D_start <- matrix(NA_real_, length(feature_names), length(healthy_names),
                  dimnames = list(feature_names, healthy_names))
D_ref <- matrix(NA_real_, length(feature_names), length(reference_names),
                dimnames = list(feature_names, reference_names))
D_hat <- array(NA_real_, c(length(feature_names), length(healthy_names), length(reference_names)),
               dimnames = list(feature_names, healthy_names, reference_names))
pred_err_matrix <- matrix(NA_real_, length(healthy_names), length(reference_names),
                          dimnames = list(healthy_names, reference_names))

for (i in seq_len(nrow(file_index))) {
  cat("loading ",i,"\n")
  load(file_index$file[i], envir = loaded)
  res <- loaded$res
  hea <- file_index$healthy[i]
  pat <- file_index$reference[i]
  W_start[, hea] <- res$wStart[taxon_names]
  W_ref[, pat] <- res$wRef[taxon_names]
  W_hat[, hea, pat] <- res$wHat[taxon_names]
  D_start[, hea] <- res$dStart[feature_names]
  D_ref[, pat] <- res$dRef[feature_names]
  D_hat[, hea, pat] <- res$dHat[feature_names]
  pred_err_matrix[hea, pat] <- res$predErr
}
rm(loaded, res)
```
:::


## Initial distances and saved profiles

Metabolic-potential distance is the Euclidean distance between the original profiles. Aitchison distance is the Euclidean distance between CLR-transformed compositions. The three `.rdata` exports are written to the project’s `results` directory.


::: {.cell}

```{.r .cell-code}
D_all_dist <- as.matrix(stats::dist(t(cbind(D_start, D_ref))))
Ddist <- D_all_dist[healthy_names, reference_names, drop = FALSE]

# Aitchison distance = Euclidean distance of CLR-transformed compositions.
# Samples are rows; taxa are columns. Renormalising before CLR is unnecessary.
W_all <- t(cbind(W_start, W_ref)) + aitchison_pseudocount
W_all_clr <- compositions::clr(W_all)
W_all_dist <- as.matrix(stats::dist(W_all_clr))
Wdist <- W_all_dist[healthy_names, reference_names, drop = FALSE]


dir.create("results", recursive = TRUE, showWarnings = FALSE)

save(
  pred_err_matrix,
  Ddist,
  Wdist,
  file = "results/pairwise_reconstruction_errors_and_distances.rdata"
)

save(
  D_start,
  D_ref,
  D_hat,
  file = "results/pairwise_reconstruction_metabolic_profiles.rdata"
)

save(
  W_start,
  W_ref,
  W_hat,
  file = "results/pairwise_reconstruction_composition_profiles.rdata"
)
```
:::


## Reference selection and pairwise associations

The pooled correlations are descriptive: pairs share healthy individuals and CRC references, so the nominal p-values do not assume the dependence structure of these data.


::: {.cell}

```{.r .cell-code}
expected_pairs <- expand.grid(
  healthy = healthy_names,
  reference = reference_names,
  stringsAsFactors = FALSE
)

df_pairs <- expected_pairs

# expand.grid varies the healthy factor fastest, matching R matrix vectorisation.
df_pairs$approximation_error <- as.vector(pred_err_matrix)
df_pairs$d_distance <- as.vector(Ddist)
df_pairs$w_distance <- as.vector(Wdist)
rho_d <- cor.test(df_pairs$approximation_error, df_pairs$d_distance,
                   method = "spearman", exact = FALSE)
rho_w <- cor.test(df_pairs$approximation_error, df_pairs$w_distance,
                   method = "spearman", exact = FALSE)

cat(
  "Spearman rho: approximation error vs metabolic-potential distance =",
  round(rho_d$estimate, 2), "\n"
)
```

::: {.cell-output .cell-output-stdout}

```
Spearman rho: approximation error vs metabolic-potential distance = 0.32 
```


:::

```{.r .cell-code}
cat(
  "Spearman rho: approximation error vs Aitchison distance =",
  round(rho_w$estimate, 2), "\n"
)
```

::: {.cell-output .cell-output-stdout}

```
Spearman rho: approximation error vs Aitchison distance = 0.49 
```


:::

```{.r .cell-code}
# P-values are nominal: the 704 pairs share individuals, so these are descriptive
# pooled associations, not 704 independent observations.

correlation_summary <- data.frame(
  comparison = c("metabolic_potential", "composition_aitchison"),
  spearman_rho = c(unname(rho_d$estimate), unname(rho_w$estimate)),
  nominal_p_value = c(rho_d$p.value, rho_w$p.value), n_pairs = nrow(df_pairs))

summary_table <- data.frame(healthy = healthy_names,
  best_reference = NA_character_, rank_by_ddist = NA_real_, rank_by_wdist = NA_real_,
  min_error = NA_real_, worst_reference = NA_character_, max_error = NA_real_,
  cumulative_error = NA_real_, closest_reference_ddist = NA_character_,
  closest_reference_wdist = NA_character_)

for (i in seq_along(healthy_names)) {
  j <- which.min(pred_err_matrix[i, ])  # First reference in pat1..pat22 order wins ties.
  summary_table$best_reference[i] <- reference_names[j]
  summary_table$rank_by_ddist[i] <- rank(Ddist[i, ], ties.method = "min")[j]
  summary_table$rank_by_wdist[i] <- rank(Wdist[i, ], ties.method = "min")[j]
  summary_table$min_error[i] <- pred_err_matrix[i, j]
  summary_table$worst_reference[i] <- reference_names[which.max(pred_err_matrix[i, ])]
  summary_table$max_error[i] <- max(pred_err_matrix[i, ])
  summary_table$cumulative_error[i] <- sum(pred_err_matrix[i, ])
  summary_table$closest_reference_ddist[i] <- reference_names[which.min(Ddist[i, ])]
  summary_table$closest_reference_wdist[i] <- reference_names[which.min(Wdist[i, ])]
}

# Keep the canonical pair selection in healthy order for the PCA inputs below.

best_reference <- summary_table$best_reference
indiStringPairs <- setNames(paste(healthy_names, best_reference, sep = "_"), healthy_names)
cumulative_error <- setNames(summary_table$cumulative_error, healthy_names)
summary_table <- summary_table[order(summary_table$min_error), ]

reference_performance_summary <- data.frame(reference = reference_names,
  n_times_best = as.integer(table(factor(best_reference, levels = reference_names))),
  mean_error = colMeans(pred_err_matrix), median_error = apply(pred_err_matrix, 2, median),
  min_error = apply(pred_err_matrix, 2, min), max_error = apply(pred_err_matrix, 2, max),
  cumulative_error = colSums(pred_err_matrix), row.names = NULL)

hea27_errors <- data.frame(reference = reference_names,
  approximation_error = as.numeric(pred_err_matrix["hea27", ]),
  d_distance = as.numeric(Ddist["hea27", ]), w_distance = as.numeric(Wdist["hea27", ]))

hea27_errors$rank_by_error <- rank(hea27_errors$approximation_error, ties.method = "min")
hea27_errors$rank_by_ddist <- rank(hea27_errors$d_distance, ties.method = "min")
hea27_errors$rank_by_wdist <- rank(hea27_errors$w_distance, ties.method = "min")
hea27_best <- hea27_errors[which.min(hea27_errors$approximation_error), ]
hea27_worst <- hea27_errors[which.max(hea27_errors$approximation_error), ]
hea27_closest_d <- hea27_errors[which.min(hea27_errors$d_distance), ]
```
:::


## Manuscript tables


::: {.cell}

```{.r .cell-code}
write.table(df_pairs, file.path(output_dir, "all_pairwise_errors_and_distances.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(summary_table, file.path(output_dir, "best_reference_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(correlation_summary, file.path(output_dir, "correlation_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(reference_performance_summary, file.path(output_dir, "reference_performance_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(hea27_errors, file.path(output_dir, "hea27_reference_errors.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
knitr::kable(summary_table, digits = 4, caption = "Table 1. Best-performing references and reconstruction errors by healthy individual.")
```

::: {.cell-output-display}


Table: Table 1. Best-performing references and reconstruction errors by healthy individual.

|   |healthy |best_reference | rank_by_ddist| rank_by_wdist| min_error|worst_reference | max_error| cumulative_error|closest_reference_ddist |closest_reference_wdist |
|:--|:-------|:--------------|-------------:|-------------:|---------:|:---------------|---------:|----------------:|:-----------------------|:-----------------------|
|29 |hea29   |pat8           |             9|            15|    0.0009|pat15           |    0.1109|           0.6962|pat7                    |pat11                   |
|31 |hea31   |pat8           |             9|             4|    0.0011|pat6            |    0.2411|           1.7428|pat10                   |pat7                    |
|4  |hea4    |pat8           |            15|            13|    0.0022|pat6            |    0.2434|           0.9996|pat21                   |pat20                   |
|14 |hea14   |pat1           |            21|             6|    0.0022|pat15           |    0.1364|           1.0157|pat21                   |pat12                   |
|10 |hea10   |pat13          |             9|             1|    0.0024|pat1            |    0.1396|           0.8796|pat8                    |pat13                   |
|1  |hea1    |pat17          |             7|             2|    0.0025|pat6            |    0.2515|           1.6100|pat12                   |pat18                   |
|9  |hea9    |pat1           |            19|            18|    0.0026|pat6            |    0.1559|           0.9398|pat4                    |pat17                   |
|22 |hea22   |pat10          |            17|             1|    0.0026|pat6            |    0.2556|           1.1117|pat13                   |pat10                   |
|21 |hea21   |pat11          |            16|             2|    0.0032|pat6            |    0.2505|           1.0920|pat9                    |pat10                   |
|25 |hea25   |pat1           |            20|            19|    0.0035|pat6            |    0.2475|           1.4268|pat9                    |pat13                   |
|3  |hea3    |pat9           |             2|             4|    0.0036|pat6            |    0.1516|           1.0252|pat7                    |pat7                    |
|12 |hea12   |pat10          |             4|             2|    0.0037|pat6            |    0.2485|           1.4499|pat7                    |pat18                   |
|30 |hea30   |pat10          |             6|             1|    0.0039|pat19           |    0.1922|           1.6541|pat22                   |pat10                   |
|2  |hea2    |pat1           |            21|             9|    0.0042|pat14           |    0.1173|           1.0146|pat10                   |pat10                   |
|28 |hea28   |pat8           |            14|            14|    0.0042|pat15           |    0.1156|           0.8025|pat10                   |pat10                   |
|8  |hea8    |pat10          |            20|             2|    0.0046|pat6            |    0.2596|           1.7312|pat4                    |pat7                    |
|13 |hea13   |pat1           |             3|            19|    0.0048|pat15           |    0.1206|           1.1131|pat4                    |pat20                   |
|20 |hea20   |pat9           |             4|             4|    0.0050|pat15           |    0.1181|           0.8466|pat13                   |pat17                   |
|15 |hea15   |pat9           |             6|            11|    0.0052|pat14           |    0.1164|           0.8526|pat16                   |pat7                    |
|6  |hea6    |pat1           |             2|            21|    0.0053|pat15           |    0.1321|           1.0744|pat8                    |pat13                   |
|26 |hea26   |pat8           |            14|             3|    0.0056|pat19           |    0.2028|           1.5807|pat10                   |pat10                   |
|17 |hea17   |pat1           |            21|            17|    0.0058|pat14           |    0.1264|           1.0613|pat18                   |pat13                   |
|18 |hea18   |pat9           |             3|             1|    0.0064|pat19           |    0.1989|           1.5286|pat7                    |pat9                    |
|24 |hea24   |pat6           |            22|            21|    0.0069|pat19           |    0.1955|           1.7819|pat4                    |pat22                   |
|11 |hea11   |pat18          |             4|             1|    0.0071|pat6            |    0.2536|           2.0125|pat22                   |pat18                   |
|19 |hea19   |pat1           |            19|            21|    0.0073|pat6            |    0.2582|           1.3617|pat17                   |pat7                    |
|32 |hea32   |pat8           |            12|             2|    0.0083|pat1            |    0.1300|           1.1827|pat16                   |pat13                   |
|7  |hea7    |pat6           |            22|            10|    0.0086|pat19           |    0.2153|           2.0752|pat8                    |pat10                   |
|5  |hea5    |pat9           |             2|            10|    0.0091|pat1            |    0.1184|           1.1225|pat12                   |pat7                    |
|16 |hea16   |pat10          |             7|             9|    0.0097|pat6            |    0.2625|           1.1754|pat16                   |pat22                   |
|23 |hea23   |pat11          |            14|             2|    0.0099|pat6            |    0.2435|           1.4270|pat8                    |pat13                   |
|27 |hea27   |pat6           |            21|            17|    0.0157|pat19           |    0.2024|           2.3484|pat3                    |pat19                   |


:::

```{.r .cell-code}
knitr::kable(correlation_summary, digits = 4, caption = "Pooled Spearman associations across healthy–CRC pairs.")
```

::: {.cell-output-display}


Table: Pooled Spearman associations across healthy–CRC pairs.

|comparison            | spearman_rho| nominal_p_value| n_pairs|
|:---------------------|------------:|---------------:|-------:|
|metabolic_potential   |       0.3180|               0|     704|
|composition_aitchison |       0.4885|               0|     704|


:::

```{.r .cell-code}
cat("Best is initially closest in d-space:",
    sum(summary_table$best_reference == summary_table$closest_reference_ddist), "of 32\n")
```

::: {.cell-output .cell-output-stdout}

```
Best is initially closest in d-space: 0 of 32
```


:::

```{.r .cell-code}
cat("Best is initially closest in w-space:",
    sum(summary_table$best_reference == summary_table$closest_reference_wdist), "of 32\n")
```

::: {.cell-output .cell-output-stdout}

```
Best is initially closest in w-space: 5 of 32
```


:::

```{.r .cell-code}
cat("Best-reference rank ranges: d =", range(summary_table$rank_by_ddist),
    "; w =", range(summary_table$rank_by_wdist), "\n")
```

::: {.cell-output .cell-output-stdout}

```
Best-reference rank ranges: d = 2 22 ; w = 1 21 
```


:::
:::


The best-performing reference is initially nearest in metabolic-potential space for 0 of 32 starting individuals, and nearest in compositional space for 5 (15.6%). Its distance rank ranges from 2 to 22 in metabolic-potential space and from 1 to 21 in compositional space.

## Figure 9: initial distances and reconstruction errors


::: {.cell}

```{.r .cell-code}
selected_healthy <- c("hea29", "hea5", "hea27")
highlight_colours <- c(hea29 = "#0072B2", hea5 = "#E69F00", hea27 = "#CC79A7")
highlight_symbols <- c(hea29 = 16, hea5 = 17, hea27 = 15)
row_order <- hclust(dist(pred_err_matrix))$order
column_order <- hclust(dist(t(pred_err_matrix)))$order
errors_plot <- pred_err_matrix[row_order, column_order]

png(file.path(figure_dir, "Figure9_pairwise_reconstruction.png"),
    width = 15, height = 5.2, units = "in", res = png_dpi)
layout(matrix(1:3, nrow = 1), widths = c(1.25, 1, 1))
par(mar = c(4.5, 4.5, 2, 1))
corrplot::corrplot(errors_plot, is.corr = FALSE, tl.col = "black", tl.cex = 0.65,
                    col = corrplot::COL1("YlOrBr", 200)[50:200])
for (i in seq_along(healthy_names)) {
  x <- match(best_reference[i], colnames(errors_plot))
  y <- nrow(errors_plot) - match(healthy_names[i], rownames(errors_plot)) + 1
  rect(x - 0.5, y - 0.5, x + 0.5, y + 0.5, border = "red", lwd = 1.5)
}
mtext("A", side = 3, adj = 0, line = 0.2, font = 2)

# The two scatter panels share the same layout; all plotting remains visible here.
for (panel in 1:2) {
  y_values <- if (panel == 1) df_pairs$d_distance else df_pairs$w_distance
  y_label <- if (panel == 1) "Initial metabolic-potential distance" else "Initial Aitchison distance"
  par(mar = c(4.5, 4.7, 2, 1))
  plot(df_pairs$approximation_error, y_values, pch = 16,
       col = adjustcolor("grey65", alpha.f = 0.45), cex = 0.75,
       xlab = "Approximation error", ylab = y_label, las = 1, bty = "l")
  for (hea in selected_healthy) {
    ii <- df_pairs$healthy == hea
    points(df_pairs$approximation_error[ii], y_values[ii],
           pch = highlight_symbols[hea], col = highlight_colours[hea], cex = 1.15)
  }
  limits <- par("usr")
  text(limits[2] - 0.03 * diff(limits[1:2]), limits[4] - 0.05 * diff(limits[3:4]),
       labels = bquote(Spearman~rho == .(round(correlation_summary$spearman_rho[panel], 2))),
       adj = c(1, 1), cex = 0.85)
  if (panel == 2) {
    legend("bottomright", legend = paste0(selected_healthy, " (cumulative error = ",
      sprintf("%.2f", cumulative_error[selected_healthy]), ")"),
      col = highlight_colours[selected_healthy], pch = highlight_symbols[selected_healthy],
      bty = "n", cex = 0.78)
  }
  mtext(c("B", "C")[panel], side = 3, adj = 0, line = 0.2, font = 2)
}
invisible(dev.off())

knitr::include_graphics(file.path(figure_dir, "Figure9_pairwise_reconstruction.png"))
```

::: {.cell-output-display}
![Figure 9. Initial similarity and reconstruction performance across healthy–CRC pairs. (A) Approximation errors for all 704 pairs; red boxes mark each healthy individual’s best-performing reference. (B) Initial metabolic-potential distance versus approximation error. (C) Initial Aitchison distance versus approximation error.](results/reference_selection/figures/Figure9_pairwise_reconstruction.png){width=100%}
:::
:::


## Cohort PCA inputs

The cohort PCA includes 32 starting profiles, 32 reconstructions towards their best-performing references, and 22 unique CRC reference profiles.


::: {.cell}

```{.r .cell-code}
# Only reconstructed profiles vary by selected pair; original references occur once.

source(params$plot_function)

W_hat_best <- matrix(NA_real_, length(taxon_names), length(healthy_names),
                     dimnames = list(taxon_names, paste0("hat:", indiStringPairs)))
D_hat_best <- matrix(NA_real_, length(feature_names), length(healthy_names),
                     dimnames = list(feature_names, paste0("hat:", indiStringPairs)))

for (i in seq_along(healthy_names)) {
  W_hat_best[, i] <- W_hat[, healthy_names[i], best_reference[i]]
  D_hat_best[, i] <- D_hat[, healthy_names[i], best_reference[i]]
}

cohort_info <- rbind(
  data.frame(id = paste0("start:", healthy_names), category = "start", label = healthy_names),
  data.frame(id = colnames(W_hat_best), category = "hat", label = unname(indiStringPairs)),
  data.frame(id = paste0("ref:", reference_names),
    category = ifelse(reference_names %in% best_reference, "ref", "candidate"), label = reference_names))

cohort_triplets <- data.frame(start = paste0("start:", healthy_names),
  hat = colnames(W_hat_best), ref = paste0("ref:", best_reference))
```
:::


## Figure 10: microbial compositions


::: {.cell}

```{.r .cell-code}
W_cohort <- cbind(W_start, W_hat_best, W_ref)
colnames(W_cohort) <- cohort_info$id

W_cohort_clr <- compositions::clr(
  t(W_cohort) + aitchison_pseudocount
)

pr_w <- prcomp(W_cohort_clr, center = TRUE, scale. = FALSE)


figure10 <- plot_reconstruction_pca(pr_w, 
                                    cohort_info, 
                                    cohort_triplets,
                                    profile_type = "microbiome", 
                                    feature_labels = taxon_label_map,
                                    loading_selection = "sector", 
                                    top_n = 1, 
                                    manual_features = c("411470", "349741"),
                                    sector_width = 30,
                                    title = "Starting, reconstructed and reference microbial compositions"
                                    )

ggsave(file.path(figure_dir, "Figure10_microbiome_PCA.png"), figure10,
       width = 14, height = 14, units = "in", dpi = png_dpi, device = "png")



knitr::include_graphics(file.path(figure_dir, "Figure10_microbiome_PCA.png"))
```

::: {.cell-output-display}
![Figure 10. PCA of CLR-transformed starting, reconstructed and reference microbial compositions, using all taxa. Loading arrows are selected by 30-degree sectors, with the two manually specified taxa added.](results/reference_selection/figures/Figure10_microbiome_PCA.png){width=100%}
:::
:::


## Figure 11: metabolic-potential profiles


::: {.cell}

```{.r .cell-code}
# Native dStart/dHat/dRef are used directly; no Smat normalisation or recalculation.

D_cohort <- cbind(D_start, D_hat_best, D_ref)
colnames(D_cohort) <- cohort_info$id

pr_d <- prcomp(t(D_cohort), center = TRUE, scale. = FALSE)

figure11 <- plot_reconstruction_pca(pr_d, 
                                    cohort_info, 
                                    cohort_triplets,
                                    profile_type = "metabolic", 
                                    feature_labels = metabolic_label_map,
                                    loading_selection = "sector", 
                                    top_n = 1, 
                                    loading_scale = NULL,
                                    sector_width = 20,
                                    show_segments = TRUE,
                                    title = "Starting, reconstructed and reference metabolic-potential profiles"
                                    )

ggsave(file.path(figure_dir, "Figure11-v2_metabolic_PCA.png"), figure11,
       width = 14, height = 14, units = "in", dpi = png_dpi,  device = grDevices::png)




knitr::include_graphics(file.path(figure_dir, "Figure11-v2_metabolic_PCA.png"))
```

::: {.cell-output-display}
![Figure 11. PCA of starting, reconstructed and reference metabolic-potential profiles, using all features without variance scaling. Grey lines connect starting, reconstructed and best-performing reference profiles; loading arrows are selected by 20-degree sectors.](results/reference_selection/figures/Figure11-v2_metabolic_PCA.png){width=100%}
:::
:::


## Figure 11: reference-specific panels

Each panel highlights the triplets sharing one best-performing reference. Other profiles and their labels remain light grey, with their original shapes and sizes. Loading arrows appear above the grey profiles and below highlighted profiles. All panels reuse the same PCA, loading selection and arrow scaling. Individual panels and the combined 3 × 3 figure are saved as PNG.


::: {.cell}

```{.r .cell-code}
best_references <- unique(sub("^ref:", "", cohort_triplets$ref))
figure11_panels <- list()

for (reference in best_references) {
  figure11_panels[[reference]] <- plot_reconstruction_pca(
    pr_d,
    cohort_info,
    cohort_triplets,
    profile_type = "metabolic",
    feature_labels = metabolic_label_map,
    loading_selection = "sector",
    loadings_above_background = TRUE,
    top_n = 1,
    loading_scale = NULL,
    sector_width = 20,
    show_segments = TRUE,
    highlight_reference = reference,
    background_colour = "grey90",
    title = reference
  )
  ggsave(
    file.path(figure_dir, paste0("Figure11-", reference, "_metabolic_PCA.png")),
    figure11_panels[[reference]],
    width = 14,
    height = 14,
    units = "in",
    dpi = png_dpi,
    device = grDevices::png
  )
}

figure11_combined <- wrap_plots(
  figure11_panels,
  ncol = 3,
  nrow = 3,
  guides = "collect"
) +
  plot_annotation(
    title = "Starting, reconstructed and reference metabolic-potential profiles",
    tag_levels = "A"
  )

figure11_combined <- figure11_combined &
  theme(legend.position = "bottom")

ggsave(
  file.path(figure_dir, "Figure11_metabolic_PCA_3x3.png"),
  figure11_combined,
  width = 24,
  height = 24,
  units = "in",
  dpi = png_dpi,
  device = grDevices::png
)

knitr::include_graphics(file.path(figure_dir, "Figure11_metabolic_PCA_3x3.png"))
```

::: {.cell-output-display}
![Figure 11, reference-specific view. Nine panels highlighting starting profiles and reconstructions associated with each best-performing CRC reference, in the same cohort PCA space. Connections are shown only for highlighted triplets.](results/reference_selection/figures/Figure11_metabolic_PCA_3x3.png){width=100%}
:::
:::


## Figure 12: hea27 reconstructed towards all references

This separate PCA includes hea27, its 22 reconstructed profiles, and the 22 CRC references. Its PCA basis is fitted to these 45 profiles.


::: {.cell}

```{.r .cell-code}
# 1 start + 22 estimates + 22 unique references = 45 profiles.
# Only the best reference for hea27 is marked ref; the other 21 are candidate.

D_hea27_hat <- D_hat[, "hea27", reference_names]
colnames(D_hea27_hat) <- paste0("hat:hea27_", reference_names)

hea27_info <- rbind(
  data.frame(id = "start:hea27", category = "start", label = "hea27"),
  data.frame(id = colnames(D_hea27_hat), category = "hat", label = paste0("hea27_", reference_names)),
  data.frame(id = paste0("ref:", reference_names),
    category = ifelse(reference_names == hea27_best$reference, "ref", "candidate"), label = reference_names))

hea27_triplets <- data.frame(start = "start:hea27", hat = colnames(D_hea27_hat),
                             ref = paste0("ref:", reference_names))

D_hea27 <- cbind(D_start[, "hea27", drop = FALSE], D_hea27_hat, D_ref)
colnames(D_hea27) <- hea27_info$id

pr_hea27 <- prcomp(t(D_hea27), center = TRUE, scale. = FALSE)

figure12 <- plot_reconstruction_pca(pr_hea27, 
                                    hea27_info, 
                                    hea27_triplets,
                                    profile_type = "metabolic", 
                                    feature_labels = metabolic_label_map,
                                    loading_selection = "sector", 
                                    top_n = 1, 
                                    loading_scale = NULL,
                                    sector_width = 20,
                                    title = "hea27 reconstructed towards all 22 CRC reference profiles")

ggsave(file.path(figure_dir, "Figure12_hea27_metabolic_PCA.png"), figure12,
       width = 12, height = 12, units = "in", dpi = png_dpi, device = "png")

#Set show_segments = TRUE in any of the three calls above to draw triplet links.

knitr::include_graphics(file.path(figure_dir, "Figure12_hea27_metabolic_PCA.png"))
```

::: {.cell-output-display}
![Figure 12. Metabolic-potential PCA of hea27 and its reconstructions towards all 22 CRC references, using all features without variance scaling. The best-performing reference is distinguished from the other CRC references.](results/reference_selection/figures/Figure12_hea27_metabolic_PCA.png){width=100%}
:::
:::


## Figure 13: reconstruction errors for hea27


::: {.cell}

```{.r .cell-code}
hea27_plot <- hea27_errors[order(-hea27_errors$approximation_error), ]

png(file.path(figure_dir, "Figure13_hea27_errors.png"),
    width = 9, height = 5.5, units = "in", res = png_dpi)
  par(mar = c(6, 4.5, 2, 1))
  plot(seq_len(nrow(hea27_plot)), hea27_plot$approximation_error, type = "o",
     pch = 16, col = "blue3", xaxt = "n", xlab = "CRC reference",
     ylab = "Approximation error", las = 1, bty = "l")
  axis(1, at = seq_len(nrow(hea27_plot)), labels = hea27_plot$reference, las = 2)
  highlight_refs <- c(hea27_best$reference, hea27_worst$reference, hea27_closest_d$reference)
  highlight_ref_colours <- c("#009E73", "#CC79A7", "#0072B2")
  for (i in seq_along(highlight_refs)) {
    j <- match(highlight_refs[i], hea27_plot$reference)
    points(j, hea27_plot$approximation_error[j], pch = 21,
           bg = highlight_ref_colours[i], cex = 1.5)
  }
  legend("topright", legend = c(paste("Best reconstruction:", hea27_best$reference),
    paste("Worst reconstruction:", hea27_worst$reference),
    paste("Initially nearest in d-space:", hea27_closest_d$reference)),
    pch = 21, pt.bg = highlight_ref_colours, bty = "n", cex = 0.82)
invisible(dev.off())



knitr::include_graphics(file.path(figure_dir, "Figure13_hea27_errors.png"))
```

::: {.cell-output-display}
![Figure 13. Approximation errors for hea27 across the 22 CRC references, ordered from largest to smallest. The best-performing, worst-performing and initially nearest metabolic-potential references are highlighted.](results/reference_selection/figures/Figure13_hea27_errors.png){width=100%}
:::
:::


For hea27, pairwise errors range from 0.0157 for pat6 to 0.2024 for pat19. The cumulative error across all references is 2.3484. Its best-performing reference ranks 21 in initial metabolic-potential distance and 17 in initial compositional distance.

## Additional reference-performance overview


::: {.cell}

```{.r .cell-code}
png(file.path(figure_dir, "Figure_reference_performance.png"),
    width = 10, height = 5.5, units = "in", res = png_dpi)
  par(mar = c(6, 4.5, 2, 1))
  barplot(reference_performance_summary$n_times_best, names.arg = reference_names,
        col = "#D8A72D", border = NA, las = 2, ylab = "Number of healthy individuals",
        xlab = "CRC reference")
invisible(dev.off())

knitr::include_graphics(file.path(figure_dir, "Figure_reference_performance.png"))
```

::: {.cell-output-display}
![Reference-performance overview (provisional Figure XA). Number of healthy starting individuals for which each CRC reference yields the lowest approximation error.](results/reference_selection/figures/Figure_reference_performance.png){width=100%}
:::
:::


## Numerical summary and session information


::: {.cell}

```{.r .cell-code}
cat("hea27: minimum error =", hea27_best$approximation_error, "for", hea27_best$reference,
    "; maximum individual-pair error =", hea27_worst$approximation_error,
    "for", hea27_worst$reference, "; cumulative error =", cumulative_error["hea27"], "\n")
```

::: {.cell-output .cell-output-stdout}

```
hea27: minimum error = 0.01574296 for pat6 ; maximum individual-pair error = 0.2023973 for pat19 ; cumulative error = 2.3484 
```


:::

```{.r .cell-code}
cat("Figures saved in:", normalizePath(figure_dir), "\n")
```

::: {.cell-output .cell-output-stdout}

```
Figures saved in: /home/eva/Documents/microbiomeDeconvolve/results/reference_selection/figures 
```


:::

```{.r .cell-code}
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
sessionInfo()
```

::: {.cell-output .cell-output-stdout}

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
[1] patchwork_1.3.2    ggrepel_0.9.6      ggplot2_4.0.3      compositions_2.0-9
[5] corrplot_0.95     

loaded via a namespace (and not attached):
 [1] gtable_0.3.6       jsonlite_2.0.0     dplyr_1.2.1        compiler_4.5.2    
 [5] tidyselect_1.2.1   Rcpp_1.1.1         bayesm_3.1-7       textshaping_1.0.4 
 [9] systemfonts_1.3.1  scales_1.4.0       yaml_2.3.12        fastmap_1.2.0     
[13] R6_2.6.1           labeling_0.4.3     generics_0.1.4     robustbase_0.99-7 
[17] knitr_1.51         htmlwidgets_1.6.4  MASS_7.3-65        tibble_3.3.1      
[21] pillar_1.11.1      RColorBrewer_1.1-3 rlang_1.2.0        xfun_0.56         
[25] S7_0.2.1           otel_0.2.0         cli_3.6.6          withr_3.0.2       
[29] magrittr_2.0.4     digest_0.6.39      grid_4.5.2         rstudioapi_0.18.0 
[33] lifecycle_1.0.5    DEoptimR_1.1-4     vctrs_0.7.1        evaluate_1.0.5    
[37] glue_1.8.0         tensorA_0.36.2.1   farver_2.1.2       ragg_1.5.0        
[41] rmarkdown_2.30     tools_4.5.2        pkgconfig_2.0.3    htmltools_0.5.9   
```


:::
:::


