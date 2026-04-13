# =============================================================================
# Downstream analysis — MOFA2 dGRNLR 2-view pipeline
# =============================================================================
# Adapted from the 4-view analysis script.
#
# VIEW MAPPING (old → new):
#   wstart_what  + dstart_dhat  →  "hat_minus_start"  (individual trajectory)
#   wstart_wref  + dstart_dref  →  "ref_minus_start"  (attractor distance)
#
# The two views encode complementary biological signals:
#   hat_minus_start : how much the algorithm SHIFTED the individual's microbiome
#                     (the actual deconvolution trajectory)
#   ref_minus_start : how far the individual's start is from the reference
#                     (attractor pull magnitude, including absent taxa = 0)
#
# Run this script AFTER the main pipeline has produced mofa_obj.
# Requires: mofa_obj, metadata (data.frame with columns: sample, CRC_stage,
#           pred_err, and any other covariates you want to correlate)
#save(swmat_store, vec_store, diff_store, mofa_input, mofa_obj,
#     file = "./DataRR/mofa_dGRNLR_pipeline_objects_filterAppliedDefault_32healthyVersusOneBestRef.RData")

load("./DataRR/mofa_dGRNLR_pipeline_objects_filterAppliedDefault_32healthyVersusOneBestRef.RData")
load("/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/DataRR/meta_df.rda")
colnames(meta_df)
# =============================================================================

library(MOFA2)
library(ggplot2)
library(ggrepel)
library(dplyr)
library(tidyr)
library(tibble)
library(pheatmap)
library(cluster)    # silhouette()
library(umap)
library(tidyverse)
# ── View name constants (change here if views are renamed upstream) ───────────
VIEW_TRAJ  <- "hat_minus_start"   # individual trajectory view
VIEW_ATTR  <- "ref_minus_start"   # attractor distance view

# Route colour palette (supports up to 4 routes; extend if needed)
ROUTE_COLOURS <- c(
  "Route_1" = "#E41A1C",
  "Route_2" = "#377EB8",
  "Route_3" = "#FFD700",
  "Route_4" = "#4DAF4A",
  "Route_5" = "#66C",
  "Route_6" = "#FC8",
  "Route_7" = "#E78"
)

STAGE_COLOURS <- c("i" = "#66C2A5", "ii" = "#FC8D62",
                   "iii" = "#8DA0CB", "iv" = "#E78AC3")
STAGE_SHAPES  <- c("i" = 16, "ii" = 17, "iii" = 15, "iv" = 18)

# =============================================================================
# SECTION 3 — FACTOR DIAGNOSTICS
# =============================================================================

factors_matrix <- get_factors(mofa_obj)[[1]]   # samples × factors
n_factors      <- ncol(factors_matrix)
cat("Factors retained after training:", n_factors, "\n")
# 3

# ── 3.1  Variance explained ───────────────────────────────────────────────────
plot_variance_explained(mofa_obj, x = "view", y = "factor", plot_total = TRUE)
# Reading guide:
#   hat_minus_start column : factor captures the individual's TRAJECTORY signal
#   ref_minus_start column : factor captures the ATTRACTOR DISTANCE signal
#
#   Factor high in BOTH views → coordinated trajectory + distance shift
#   Factor high in hat_minus_start only → pure trajectory variation
#   Factor high in ref_minus_start only → pure attractor/reference variation

var_exp   <- get_variance_explained(mofa_obj)$r2_per_factor[[1]]
total_r2  <- get_variance_explained(mofa_obj)$r2_total[[1]]

cat("\nVariance explained per factor per view:\n")
print(round(var_exp, 4))
#        hat_minus_start ref_minus_start
#Factor1         10.5302         10.6034
#Factor2          6.2672          6.6496
#Factor3          0.0772          0.0900

cat("\nTotal R² per view:\n")
print(round(total_r2, 4))

#hat_minus_start ref_minus_start 
#1.9310         -7.0595 

# ── 3.2  Classify each factor by primary signal ───────────────────────────────
# trajectory_score : factor loads on hat_minus_start
#                    → captures the deconvolution shift (where did the algorithm move?)
# attractor_score  : factor loads on ref_minus_start
#                    → captures reference distance (how far from the healthy reference?)
# mixed            : loads comparably on both views

classify_factor <- function(r2_row) {
  traj <- r2_row[VIEW_TRAJ]
  attr <- r2_row[VIEW_ATTR]
  if (max(traj, attr, na.rm = TRUE) < 0.01) return("weak")
  ratio <- traj / (traj + attr + 1e-9)
  if (ratio > 0.65)      return("trajectory")
  if (ratio < 0.35)      return("attractor")
  return("mixed")
}

factor_classes <- apply(var_exp, 1, classify_factor)
cat("\nFactor classification:\n")
print(factor_classes)
#Factor1 Factor2 Factor3 
#"mixed" "mixed" "mixed"

# ── 3.3  Factor–metadata correlation ─────────────────────────────────────────
# metadata must have a column called "sample" matching rownames(factors_matrix)
colnames(meta_df)
#[1] "sample"    "patient"   "CRC_stage" "pred_err" 

metadata<-meta_df

metadata <- metadata %>%
  mutate(
    healthy_id = str_extract(sample, "^hea[0-9]+"),   # e.g. "hea1"
    CRC_stage  = factor(CRC_stage, levels = c("i","ii","iii","iv")),
    stage_num  = as.integer(CRC_stage)                # numeric stage for correlations
  )

#View(metadata)

meta_aligned <- metadata[match(rownames(factors_matrix), metadata$sample), ]

factor_meta_df <- as.data.frame(factors_matrix) %>%
  bind_cols(meta_aligned %>% select(stage_num, pred_err))

factor_meta_cor <- sapply(colnames(factors_matrix), function(f) {
  c(
    stage_num = cor(factor_meta_df[[f]], factor_meta_df$stage_num,
                    method = "spearman", use = "complete.obs"),
    pred_err  = cor(factor_meta_df[[f]], factor_meta_df$pred_err,
                    method = "spearman", use = "complete.obs")
  )
})

cat("\nFactor ~ metadata Spearman correlations:\n")
print(round(factor_meta_cor, 3))
#        Factor1 Factor2 Factor3
#stage_num   0.335   0.528  -0.067
#pred_err    0.309   0.015   0.138

pheatmap(
  factor_meta_cor,
  color           = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
  breaks          = seq(-1, 1, length.out = 101),
  display_numbers = TRUE,
  number_format   = "%.2f",
  main            = paste0("Factor ~ Metadata (Spearman r)\n",
                           "stage_num: CRC stage  |  pred_err: algorithm error"),
  fontsize        = 11,
  filename          = "FactorMetadataCRCstagePredErrSpearmanCorrHeatmap_2view_dGRNLR.pdf",
  width             = 12,
  height            = 10
)
# KEY: any factor with |pred_err correlation| > 0.4 may reflect algorithm
# quality rather than biology — flag but do not automatically discard.

# ── 3.4  Factor score scatter: Factor1 vs Factor2 coloured by CRC stage ───────
pdf("Factor1vsFactor2colouredCRCstage_2views_dGRNLR.pdf")
factor_df <- as.data.frame(factors_matrix) %>%
  rownames_to_column("sample") %>%
  left_join(metadata, by = "sample")

if (n_factors >= 2) {
  p_f1f2 <- ggplot(factor_df,
                   aes(x = Factor1, y = Factor2, color = CRC_stage)) +
    geom_point(size = 4, alpha = 0.85) +
    ggrepel::geom_text_repel(aes(label = sample), size = 2.2) +
    stat_ellipse(type = "norm", linetype = "dashed") +
    scale_color_manual(values = STAGE_COLOURS) +
    labs(
      title    = "MOFA factor space — do stages separate?",
      subtitle = paste0("Factor1 class: ", factor_classes["Factor1"],
                        "  |  Factor2 class: ", factor_classes["Factor2"]),
      x = paste0("Factor1 (", factor_classes["Factor1"], ")"),
      y = paste0("Factor2 (", factor_classes["Factor2"], ")")
    ) +
    theme_classic(base_size = 12)
  print(p_f1f2)
}
dev.off()
# =============================================================================
# SECTION 4 — CLUSTERING IN FACTOR SPACE
# =============================================================================

# ── 4.1  Select factors for clustering ────────────────────────────────────────
# Exclude weak factors and those correlated with pred_err (algorithm artefacts)
noisy   <- names(which(abs(factor_meta_cor["pred_err", ]) > 0.4))
weak    <- names(which(factor_classes == "weak"))
exclude <- union(noisy, weak)

factors_to_use <- setdiff(colnames(factors_matrix), exclude)
cat("\nFactors used for clustering :", paste(factors_to_use, collapse = ", "), "\n")
cat("Factors excluded             :", paste(exclude,         collapse = ", "), "\n")

cluster_input <- factors_matrix[, factors_to_use, drop = FALSE]

# ── 4.2  Silhouette to find optimal k ─────────────────────────────────────────
#set.seed(42)
#max_k       <- min(6, nrow(cluster_input) - 1)
#sil_scores  <- sapply(2:max_k, function(k) {
#  km  <- kmeans(cluster_input, centers = k, nstart = 100, iter.max = 200)
#  sil <- silhouette(km$cluster, dist(cluster_input))
#  mean(sil[, 3])
#})

#sil_df    <- data.frame(k = 2:max_k, silhouette = sil_scores)
#optimal_k <- sil_df$k[which.max(sil_df$silhouette)]
#cat("Silhouette-optimal k:", optimal_k, "\n")
#Silhouette-optimal k: 3
#pdf("SilhouetteOptimal_k3_2views_dGRNLR.pdf")
#print(
#  ggplot(sil_df, aes(x = k, y = silhouette)) +
#    geom_line(linewidth = 1.2, color = "#2196F3") +
#    geom_point(size = 3.5, color = "#2196F3") +
#    geom_vline(xintercept = optimal_k, linetype = "dashed", color = "red") +
#    annotate("text", x = optimal_k + 0.15, y = min(sil_df$silhouette),
#             label = paste("optimal k =", optimal_k),
#             hjust = 0, color = "red") +
#    labs(title = "Silhouette score vs number of clusters",
#         x = "k", y = "Mean silhouette score") +
#    theme_classic()
#)
#dev.off()

# ── 4.3  Final clustering at optimal_k ───────────────────────────────────────
# NOTE: we use optimal_k from silhouette; override manually if needed
#set.seed(42)
#km_final       <- kmeans(cluster_input, centers = optimal_k,
                         #nstart = 200, iter.max = 300)
#metadata$route <- factor(paste0("Route_", km_final$cluster))
#cat("\nSamples per route:\n")
#print(table(metadata$route))

# ── 4.4  Factor score plot (2D scatter or UMAP if > 2 factors) ───────────────
#plot_df <- as.data.frame(factors_matrix) %>%
#  rownames_to_column("sample") %>%
#  left_join(metadata, by = "sample")

#pdf("FactorSpace_2views_3cluOptimalBySil.pdf", width = 9, height = 7)
#if (length(factors_to_use) == 2) {

  #p_main <- ggplot(plot_df,
  #                 aes(x = .data[[factors_to_use[1]]],
  #                     y = .data[[factors_to_use[2]]])) +
  #  geom_point(aes(color = route, shape = CRC_stage), size = 4, alpha = 0.85) +
  #  ggrepel::geom_text_repel(aes(label = sample), size = 2.2, max.overlaps = 20) +
   # stat_ellipse(aes(color = route), type = "norm",
  #               linetype = "dashed", linewidth = 0.8) +
  #  scale_color_manual(values = ROUTE_COLOURS) +
  #  scale_shape_manual(values = STAGE_SHAPES) +
  #  labs(
  #    title    = "MOFA2 factor space — healthy-to-CRC trajectories",
  #    subtitle = paste0(
  #      factors_to_use[1], " = ", factor_classes[factors_to_use[1]], " axis  |  ",
  #      factors_to_use[2], " = ", factor_classes[factors_to_use[2]], " axis\n",
  #      "Shape = CRC stage  |  Colour = Route"
  #    ),
  #    x = paste0(factors_to_use[1], " score"),
  #    y = paste0(factors_to_use[2], " score"),
  #    color = "Route", shape = "CRC Stage"
  #  ) +
  #  theme_classic(base_size = 12) +
   # theme(legend.position = "right")
  #print(p_main)

#} else {
  # UMAP projection for > 2 factors
 # umap_config              <- umap.defaults
#  umap_config$n_neighbors  <- min(10, nrow(cluster_input) - 1)
#  umap_config$random_state <- 42
#  umap_res                 <- umap(cluster_input, config = umap_config)

  #plot_df$UMAP1 <- umap_res$layout[match(plot_df$sample,
  #                                       rownames(cluster_input)), 1]
  #plot_df$UMAP2 <- umap_res$layout[match(plot_df$sample,
  #                                       rownames(cluster_input)), 2]

  #p_main <- ggplot(plot_df, aes(UMAP1, UMAP2)) +
  #  geom_point(aes(color = route, shape = CRC_stage), size = 4, alpha = 0.85) +
  #  ggrepel::geom_text_repel(aes(label = sample), size = 2.2, max.overlaps = 20) +
   # scale_color_manual(values = ROUTE_COLOURS) +
  #  scale_shape_manual(values = STAGE_SHAPES) +
  #  labs(title    = "MOFA2 factor space (UMAP projection) — 2-view dGRNLR",
   #      subtitle = "Shape = CRC stage  |  Colour = Route",
  #       color    = "Route", shape = "CRC Stage") +
  #  theme_classic(base_size = 12)
  #print(p_main)
#}
#dev.off()
# -- trying with 5 clusters

# ── 4.3  Final clustering at optimal_k ───────────────────────────────────────
# NOTE: we try 5 clu with kmeans
#optimal_k <- 5
#set.seed(42)
#km_final       <- kmeans(cluster_input, centers = optimal_k,
#                         nstart = 200, iter.max = 300)
#metadata$route <- factor(paste0("Route_", km_final$cluster))
#cat("\nSamples per route:\n")
#print(table(metadata$route))

# ── 4.4  Factor score plot (2D scatter or UMAP if > 2 factors) ───────────────
#plot_df <- as.data.frame(factors_matrix) %>%
#  rownames_to_column("sample") %>%
#  left_join(metadata, by = "sample")#

#pdf("FactorSpace_2views_5clu.pdf", width = 9, height = 7)
#if (length(factors_to_use) == 2) {
  
 # p_main <- ggplot(plot_df,
#                   aes(x = .data[[factors_to_use[1]]],
#                       y = .data[[factors_to_use[2]]])) +
#    geom_point(aes(color = route, shape = CRC_stage), size = 4, alpha = 0.85) +
#    ggrepel::geom_text_repel(aes(label = sample), size = 2.2, max.overlaps = 20) +
#    stat_ellipse(aes(color = route), type = "norm",
 #                linetype = "dashed", linewidth = 0.8) +
#    scale_color_manual(values = ROUTE_COLOURS) +
#    scale_shape_manual(values = STAGE_SHAPES) +
#    labs(
#      title    = "MOFA2 factor space — healthy-to-CRC trajectories",
#      subtitle = paste0(
#         factors_to_use[1], " = ", factor_classes[factors_to_use[1]], " axis  |  ",
#        factors_to_use[2], " = ", factor_classes[factors_to_use[2]], " axis\n",
#        "Shape = CRC stage  |  Colour = Route"
#      ),
#      x = paste0(factors_to_use[1], " score"),
#      y = paste0(factors_to_use[2], " score"),
#      color = "Route", shape = "CRC Stage"
#    ) +
 #   theme_classic(base_size = 12) +
#    theme(legend.position = "right")
#  print(p_main)
  #
#} else {
#  # UMAP projection for > 2 factors
#  umap_config              <- umap.defaults
#  umap_config$n_neighbors  <- min(10, nrow(cluster_input) - 1)
#  umap_config$random_state <- 42
#  umap_res                 <- umap(cluster_input, config = umap_config)
  
 ## plot_df$UMAP1 <- umap_res$layout[match(plot_df$sample,
  #                                       rownames(cluster_input)), 1]
  #plot_df$UMAP2 <- umap_res$layout[match(plot_df$sample,
  #                                       rownames(cluster_input)), 2]
#  
#  p_main <- ggplot(plot_df, aes(UMAP1, UMAP2)) +
#    geom_point(aes(color = route, shape = CRC_stage), size = 4, alpha = 0.85) +
#    ggrepel::geom_text_repel(aes(label = sample), size = 2.2, max.overlaps = 20) +
#  scale_color_manual(values = ROUTE_COLOURS) +
#    scale_shape_manual(values = STAGE_SHAPES) +
#    labs(title    = "MOFA2 factor space (UMAP projection) — 2-view dGRNLR",
#         subtitle = "Shape = CRC stage  |  Colour = Route",
 #        color    = "Route", shape = "CRC Stage") +
#    theme_classic(base_size = 12)
#  print(p_main)
#}
#dev.off()

colnames(factors_matrix)
#Cluster individuals in this latent space using hierarchical clustering

indiInLatentSpaceF1F2F3.hclust=hclust(dist(factors_matrix), method = "ward.D2")
inspect.cutree.4<-cutree(indiInLatentSpaceF1F2F3.hclust,k=7)
table(cutree(indiInLatentSpaceF1F2F3.hclust,k=7))

hc_final<-indiInLatentSpaceF1F2F3.hclust

# Set number of clusters (replaces optimal_k from silhouette)
HC_K <- 7   # ← tune this; inspect the dendrogram below to decide

hc_clusters    <- cutree(hc_final, k = HC_K)
metadata$route <- factor(paste0("Route_", hc_clusters[metadata$sample]))

cat("\nSamples per route (hierarchical, k =", HC_K, "):\n")
print(table(metadata$route))

# Optional: inspect the dendrogram to validate your k choice
pdf("dGRNLR_AllCohortPairedClosest_Dendrogram_factorSpace.pdf", width = 12, height = 6)
plot(hc_final, labels = rownames(cluster_input),
     main = paste0("Ward D2 dendrogram — factor space (", 
                   ncol(cluster_input), " factors)"),
     xlab = "", sub = "", cex = 0.8)
rect.hclust(hc_final, k = HC_K, border = unname(ROUTE_COLOURS[1:HC_K]))
dev.off()

# ── 4.4  Factor score plot (2D scatter or UMAP if > 2 factors) ───────────────
plot_df <- as.data.frame(factors_matrix) %>%
  rownames_to_column("sample") %>%
  left_join(metadata, by = "sample")

pdf("dGRNLR_AllCohortPairedClosest_FactorSpace_2views_hc.pdf", width = 9, height = 10)
if (length(factors_to_use) == 2) {
  
  p_main <- ggplot(plot_df,
                   aes(x = .data[[factors_to_use[1]]],
                       y = .data[[factors_to_use[2]]])) +
    geom_point(aes(color = route, shape = CRC_stage), size = 4, alpha = 0.85) +
    ggrepel::geom_text_repel(aes(label = sample), size = 2.2, max.overlaps = 20) +
    stat_ellipse(aes(color = route), type = "norm",
                 linetype = "dashed", linewidth = 0.8) +
    scale_color_manual(values = ROUTE_COLOURS) +
    scale_shape_manual(values = STAGE_SHAPES) +
    labs(
      title    = "MOFA2 factor space — healthy-to-CRC trajectories",
      subtitle = paste0(
        factors_to_use[1], " = ", factor_classes[factors_to_use[1]], " axis  |  ",
        factors_to_use[2], " = ", factor_classes[factors_to_use[2]], " axis\n",
        "Shape = CRC stage  |  Colour = Route  |  Method = Ward D2 hclust k=", HC_K
      ),
      x = paste0(factors_to_use[1], " score"),
      y = paste0(factors_to_use[2], " score"),
      color = "Route", shape = "CRC Stage"
    ) +
    theme_classic(base_size = 12) +
    theme(legend.position = "right")
  print(p_main)
  
} else {
  # UMAP projection for > 2 factors
  # hclust clusters feed into plot_df via metadata$route (already joined above)
  # UMAP is purely for 2D layout — clustering was done in full factor space
  umap_config              <- umap.defaults
  umap_config$n_neighbors  <- min(10, nrow(cluster_input) - 1)
  umap_config$random_state <- 42
  umap_res                 <- umap(cluster_input, config = umap_config)
  
  plot_df$UMAP1 <- umap_res$layout[match(plot_df$sample,
                                         rownames(cluster_input)), 1]
  plot_df$UMAP2 <- umap_res$layout[match(plot_df$sample,
                                         rownames(cluster_input)), 2]
  
  p_main <- ggplot(plot_df, aes(UMAP1, UMAP2)) +
    geom_point(aes(color = route, shape = CRC_stage), size = 4, alpha = 0.85) +
    ggrepel::geom_text_repel(aes(label = sample), size = 2.2, max.overlaps = 20) +
    scale_color_manual(values = ROUTE_COLOURS) +
    scale_shape_manual(values = STAGE_SHAPES) +
    labs(title    = "MOFA2 factor space (UMAP projection) — Ward D2 hclust",
         subtitle = paste0("Clustering done in full factor space, UMAP is 2D layout only\n",
                           "Shape = CRC stage  |  Colour = Route"),
         color = "Route", shape = "CRC Stage") +
    theme_classic(base_size = 12)
  print(p_main)
}
dev.off()

# ── 4.5  Route × CRC stage composition ───────────────────────────────────────
route_stage_table <- table(metadata$route, metadata$CRC_stage)
cat("\nRoute × CRC Stage contingency table:\n")
print(route_stage_table)

#        i ii iii iv
#Route_1 1  0   3  0
#Route_2 0  2   0  0
#Route_3 1  6   0  4
#Route_4 0  4   1  0
#Route_5 0  3   0  0
#Route_6 0  3   1  1
#Route_7 0  2   0  0

cat("\nRow percentages:\n")
print(round(prop.table(route_stage_table, margin = 1) * 100, 1))

fisher_res <- fisher.test(route_stage_table, simulate.p.value = TRUE)
cat("\nFisher exact test Route ~ CRC Stage: p =",
    round(fisher_res$p.value, 4), "\n")
# Fisher exact test Route ~ CRC Stage: p = 0.0915 

route_stage_pct <- as.data.frame(route_stage_table) %>%
  rename(route = Var1, CRC_stage = Var2, n = Freq) %>%
  group_by(route) %>%
  mutate(pct = n / sum(n) * 100)

pdf("dGRNLR_AllCohortPairedClosest_CRCstagePerRoute_2views_hc.pdf")
print(
  ggplot(route_stage_pct, aes(x = route, y = pct, fill = CRC_stage)) +
    geom_bar(stat = "identity", width = 0.55) +
    geom_text(aes(label = ifelse(n > 0,
                                 paste0(n, "\n(", round(pct), "%)"), "")),
              position = position_stack(vjust = 0.5), size = 3.5) +
    scale_fill_manual(values = STAGE_COLOURS) +
    labs(title    = "CRC stage composition per route",
         subtitle = "n = number of healthy-CRC pairs",
         x = "Route", y = "% of samples", fill = "CRC Stage") +
    theme_classic(base_size = 12)
)
dev.off()

# ── 4.6  Prediction error check per route ────────────────────────────────────
#
pred_err_threshold <- quantile(metadata$pred_err, 0.90)  # top 10% = suspicious
cat("Prediction error 90th percentile:", pred_err_threshold, "\n")

metadata <- metadata %>%
  mutate(high_pred_err = pred_err > pred_err_threshold)

# Optional: exclude high-error samples before training
samples_to_keep <- metadata$sample[!metadata$high_pred_err]
metadata$high_pred_err
metadata$sample[metadata$high_pred_err]

pdf("dGRNLR_AllCohortPairedClosest_PredictionErrorPerRoute_2views_hc_7clu.pdf")
print(
  ggplot(metadata, aes(x = route, y = pred_err, fill = route)) +
    geom_boxplot(alpha = 0.6, outlier.shape = NA, width = 0.45) +
    geom_jitter(aes(color = high_pred_err), width = 0.12,
                size = 2.5, alpha = 0.8) +
    scale_fill_manual(values  = ROUTE_COLOURS) +
    scale_color_manual(values = c("FALSE" = "grey40", "TRUE" = "black"),
                       labels = c("Normal", "High pred_err (>Q90)")) +
    labs(title    = "Prediction error distribution per route",
         subtitle = "Black dots = samples flagged as high prediction error",
         x = "Route", y = "Prediction error", color = "") +
    theme_classic(base_size = 12) +
    theme(legend.position = "bottom")
)
dev.off()
# INTERPRETATION:
#   If high-pred_err samples concentrate in one route → that route may partly
#   reflect algorithmic uncertainty rather than true biology.
#   Flag in your narrative but do not automatically discard the route.

# =============================================================================
# SECTION 5 — FACTOR INTERPRETATION
# =============================================================================

# ── 5.1  Factor score distributions across CRC stage ─────────────────────────
factor_long <- as.data.frame(factors_matrix) %>%
  rownames_to_column("sample") %>%
  pivot_longer(-sample, names_to = "factor", values_to = "score") %>%
  left_join(metadata, by = "sample")

pdf("dGRNLR_AllCohortPairedClosest_FactorScoreDistrib_ByCRCstage_2vs_dGRNLR_indiOfInterest_hea27.pdf", width = 12, height = 10)
print(
  ggplot(factor_long, aes(x = CRC_stage, y = score, fill = CRC_stage)) +
    geom_boxplot(alpha = 0.55, outlier.shape = NA) +
    geom_jitter(aes(color = route), width = 0.15, size = 2.2, alpha = 0.8) +
    facet_wrap(~ factor, scales = "free_y") +
    scale_fill_manual(values  = STAGE_COLOURS) +
    scale_color_manual(values = ROUTE_COLOURS) +
    labs(title    = "Factor scores by CRC stage",
         subtitle = "Fill = CRC stage  |  Dot colour = Route",
         x = "CRC Stage", y = "Factor score") +
    theme_classic(base_size = 11) +
    theme(legend.position = "bottom")
)
dev.off()

# ── 5.2  Factor score distributions across route ─────────────────────────────
pdf("dGRNLR_AllCohortPairedClosest_FactorScoreDistrib_ByRoute_2views_dGRNLRindiOfInterest_hea27.pdf", width = 12, height = 14)
print(
  ggplot(factor_long, aes(x = route, y = score, fill = route)) +
    geom_boxplot(alpha = 0.6, outlier.shape = NA, width = 0.45) +
    geom_jitter(aes(shape = CRC_stage), width = 0.12, size = 2.5, alpha = 0.8) +
    facet_wrap(~ factor, scales = "free_y") +
    scale_fill_manual(values  = ROUTE_COLOURS) +
    scale_shape_manual(values = STAGE_SHAPES) +
    labs(title    = "Factor scores by route",
         subtitle = "Shape = CRC stage",
         x = "Route", y = "Factor score") +
    theme_classic(base_size = 11) +
    theme(legend.position = "bottom")
)
dev.off()

# =============================================================================
# SECTION 6 — DRIVER EXTRACTION PER ROUTE
# =============================================================================

#str(all_factor_drivers)
load("./DataRR/newNAMSnewNAMSinv.rda")
load("./DataRR/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")

head(CHEMnamsKEGGCMPD)
head(newNAMS)
# ── 6.1  Get loadings ─────────────────────────────────────────────────────────
weights <- get_weights(mofa_obj, as.data.frame = TRUE) %>%
  as_tibble() %>%
  rename(feature = feature, view = view, factor = factor, loading = value)

# ── 6.2  Top features per factor per view ─────────────────────────────────────
# Both views are now relevant for driver narration:
#   VIEW_TRAJ (hat_minus_start) : features driving the TRAJECTORY shift
#   VIEW_ATTR (ref_minus_start) : features driving ATTRACTOR DISTANCE
#     → positive loading: individual is CLOSER to reference for this feature
#     → negative loading: individual is FARTHER (attractor pull is strong here)

extract_top_features <- function(factor_name, view_name, n_top = 20) {
  weights %>%
    filter(factor == factor_name, view == view_name) %>%
    arrange(desc(abs(loading))) %>%
    slice_head(n = n_top) %>%
    mutate(
      direction = ifelse(loading > 0, "positive", "negative"),
      # Feature names have the form: dGRNLR_<keggID>_<taxonID>_<viewSuffix>
      # Strip the view suffix FIRST so taxon_id is parsed correctly
      # (without this, taxon_id captures e.g. "411470_hat_minus_start")
      feature_clean  = sub("_(hat_minus_start|ref_minus_start)$", "",
                           as.character(feature)),
      kegg_id        = sub("^dGRNLR_([^_]+)_.*$", "\\1", feature_clean),
      taxon_id       = sub("^dGRNLR_[^_]+_(.+)$", "\\1", feature_clean),
      # Human-readable names from the two lookup vectors:
      #   CHEMnamsKEGGCMPD : named character vector  kegg_id  -> chemical name
      #   newNAMS           : named character vector  taxon_id -> species name
      chem_name      = unname(CHEMnamsKEGGCMPD[kegg_id]),
      species_name   = unname(newNAMS[taxon_id]),
      # Axis label: "SpeciesName | ChemName"
      # Falls back to the raw ID when the lookup returns NA
      readable_label = paste0(
        ifelse(is.na(species_name), taxon_id,  species_name), " | ",
        ifelse(is.na(chem_name),    kegg_id,   chem_name)
      )
    )
}

all_factor_drivers <- lapply(colnames(factors_matrix), function(fac) {
  traj <- extract_top_features(fac, VIEW_TRAJ, n_top = 20) %>%
    mutate(signal_type = "trajectory")
  attr <- extract_top_features(fac, VIEW_ATTR, n_top = 20) %>%
    mutate(signal_type = "attractor")
  bind_rows(traj, attr)
})
names(all_factor_drivers) <- colnames(factors_matrix)



# ── 6.3  Loading plots per factor ─────────────────────────────────────────────
# Axis labels show "SpeciesName | ChemName" (readable_label column).
# Raw IDs are used as fallback when a lookup returns NA.
# The tooltip-style secondary label on each bar shows the raw feature ID
# so traceability back to dGRNLR_<keggID>_<taxonID> is preserved.

plot_factor_loadings <- function(factor_name, n_show = 15) {
  df <- all_factor_drivers[[factor_name]] %>%
    group_by(signal_type) %>%
    slice_max(abs(loading), n = n_show) %>%
    ungroup() %>%
    mutate(
      signal_label = case_when(
        signal_type == "trajectory" ~ "Trajectory (hat\u2212start)",
        signal_type == "attractor"  ~ "Attractor distance (ref\u2212start)"
      ),
      # Make labels unique within each signal_type panel before factoring:
      # if two features share the same "Species | Compound" string (e.g. two
      # taxon IDs resolving to the same species name carrying the same compound),
      # append the raw feature_clean ID in parentheses to disambiguate.
      readable_label = make.unique(readable_label, sep = " @@"),
      readable_label = ifelse(
        grepl(" @@", readable_label),
        paste0(sub(" @@.*", "", readable_label), " (", feature_clean, ")"),
        readable_label
      ),
      # Now safe to factor for ordered axis
      readable_label = factor(readable_label,
                              levels = unique(readable_label[order(loading)]))
    )
  
  ggplot(df, aes(x = readable_label,
                 y = loading,
                 fill = direction)) +
    geom_col(width = 0.7, alpha = 0.85) +
    # Overlay the raw feature ID as small grey text inside each bar for
    # traceability — suppressed when bars are very short
    geom_text(aes(label = feature_clean,
                  hjust = ifelse(loading >= 0, 1.05, -0.05)),
              size = 2.2, color = "grey30", fontface = "italic") +
    coord_flip() +
    facet_wrap(~ signal_label, scales = "free_y") +
    scale_fill_manual(values = c("positive" = "#D73027",
                                 "negative" = "#4575B4")) +
    labs(
      title    = paste("Feature loadings \u2014", factor_name),
      subtitle = paste0(
        "Class: ", factor_classes[factor_name], "\n",
        "Trajectory view  \u2014 red: feature INCREASED along shift, blue: DECREASED\n",
        "Attractor view   \u2014 red: closer to reference, blue: farther (strong attractor pull)\n",
        "Axis label: Species | Compound   |   grey text: raw dGRNLR feature ID"
      ),
      x    = "Species | Compound",
      y    = "Loading",
      fill = "Direction"
    ) +
    theme_classic(base_size = 11) +
    theme(
      strip.text   = element_text(face = "bold"),
      axis.text.y  = element_text(size = 8),   # readable_label can be long
      plot.subtitle = element_text(size = 8)
    )
}

pdf("dGRNLR_AllCohortPairedClosest_FactorLoadings_2views_NamesUnique.pdf", width = 20, height = 12)
lapply(colnames(factors_matrix), function(f) print(plot_factor_loadings(f)))
dev.off()

# ── 6.4  Attractor feature summary — which taxa/compounds pull the hardest? ───
# These are the ref-only features (ref_value - 0) with high absolute loadings:
# they represent taxa the reference has but the individual lacks entirely.

attractor_drivers <- weights %>%
  filter(view == VIEW_ATTR) %>%
  group_by(factor) %>%
  slice_max(abs(loading), n = 30) %>%
  ungroup() %>%
  mutate(
    # Strip view suffix before parsing, same as in extract_top_features
    feature_clean  = sub("_(hat_minus_start|ref_minus_start)$", "",
                         as.character(feature)),
    kegg_id        = sub("^dGRNLR_([^_]+)_.*$", "\\1", feature_clean),
    taxon_id       = sub("^dGRNLR_[^_]+_(.+)$", "\\1", feature_clean),
    # Human-readable lookups
    chem_name      = unname(CHEMnamsKEGGCMPD[kegg_id]),
    species_name   = unname(newNAMS[taxon_id]),
    readable_label = paste0(
      ifelse(is.na(species_name), taxon_id,  species_name), " | ",
      ifelse(is.na(chem_name),    kegg_id,   chem_name)
    )
  )

cat("\nTop attractor features (ref_minus_start view) per factor:\n")
print(attractor_drivers %>%
        select(factor, feature_clean, kegg_id, taxon_id,
               chem_name, species_name, readable_label, loading) %>%
        arrange(factor, desc(abs(loading))))

cat("\nAnalysis complete.\n")
###################################### heatmap ###################
# =============================================================================
# ── Heatmap: all individuals × all factors ────────────────────────────────────
# Uses: factors_matrix (from MOFAobject_trained), metadata, factor_classes

library(pheatmap)
library(RColorBrewer)

# ── 1. Score matrix ───────────────────────────────────────────────────────────
score_matrix <- as.matrix(factors_matrix)   # already samples × factors

# Align metadata to matrix row order
meta_aligned <- metadata[match(rownames(score_matrix), metadata$sample), ]

# ── 2. Row annotations (one column per meaningful metadata variable) ──────────
annotation_row <- data.frame(
  Route     = as.character(meta_aligned$route),
  CRC_stage = as.character(meta_aligned$CRC_stage),
  Pred_err  = meta_aligned$pred_err,
  row.names = meta_aligned$sample,
  stringsAsFactors = FALSE
)

# ── 3. Column annotations (factor class, from your classify_factor output) ────
annotation_col <- data.frame(
  Factor_class = factor(factor_classes[colnames(score_matrix)]),
  row.names    = colnames(score_matrix)
)

# ── 4. Annotation colours ─────────────────────────────────────────────────────
#route_cols <- c(
#  "Route_1" = "#E41A1C",
#  "Route_2" = "#377EB8",
#  "Route_3" = "#4DAF4A"
#)

route_cols <- c(
  "Route_1" = "#E41A1C",
  "Route_2" = "#377EB8",
  "Route_3" = "#FFD700",
  "Route_4" = "#4DAF4A",
  "Route_5" = "#66C",
  "Route_6" = "#FC8",
  "Route_7" = "#E78"
)

stage_cols <- c(
  "0"   = "#B3B3B3",   # stage 0 — grey, distinct from the progression palette
  "i"   = "#66C2A5",
  "ii"  = "#FC8D62",
  "iii" = "#8DA0CB",
  "iv"  = "#E78AC3"
)

# Pred_err is continuous — pheatmap handles it automatically with a colour ramp
# For factor class, assign one colour per class present in your data
class_levels <- unique(factor_classes)
class_palette <- setNames(
  brewer.pal(max(3, length(class_levels)), "Set2")[seq_along(class_levels)],
  class_levels
)

annotation_colors <- list(
  Route       = route_cols,
  CRC_stage   = stage_cols,
  Factor_class = class_palette
  # Pred_err: leave out — pheatmap auto-scales continuous variables
)

# ── 5. Clean factor column names for display ──────────────────────────────────
# Optionally append class to column label so reader knows at a glance
colnames(score_matrix) <- paste0(
  colnames(score_matrix), "\n(", factor_classes[colnames(score_matrix)], ")"
)
# Also update annotation_col rownames to match
rownames(annotation_col) <- colnames(score_matrix)

# ── 6. Draw and save ──────────────────────────────────────────────────────────
pheatmap(
  score_matrix,
  annotation_row    = annotation_row,
  annotation_col    = annotation_col,
  annotation_colors = annotation_colors,
  clustering_method = "ward.D2",
  clustering_distance_rows = "euclidean",
  clustering_distance_cols = "euclidean",
  scale             = "column",        # z-score each factor across samples
  show_rownames     = TRUE,
  show_colnames     = TRUE,
  fontsize_row      = 7,
  fontsize_col      = 9,
  color             = colorRampPalette(
    rev(brewer.pal(11, "RdBu")))(100),
  breaks            = seq(-3, 3, length.out = 101),  # cap at ±3 SD
  border_color      = NA,
  main              = "Individual × Factor heatmap — 2-view model GRANULAR (ward.D2)",
  filename          = "dGRNLR_AllCohortPairedClosest_IndiFactorHeatmap_2views.pdf",
  width             = 12,
  height            = 10
)
##
# ── Defensive: ensure CRC_stage is a plain character, no ghost factor levels ──
meta_aligned$CRC_stage <- as.character(meta_aligned$CRC_stage)

# ── Check what levels are actually present ────────────────────────────────────
present_stages <- sort(unique(meta_aligned$CRC_stage))
cat("CRC_stage levels present in data:", paste(present_stages, collapse = ", "), "\n")
cat("CRC_stage levels in stage_cols  :", paste(names(stage_cols), collapse = ", "), "\n")
missing_from_cols <- setdiff(present_stages, names(stage_cols))
if (length(missing_from_cols) > 0)
  cat("⚠ Missing from stage_cols:", paste(missing_from_cols, collapse = ", "), "\n")


save(
  # pipeline objects
  #mat_view1, mat_view2, diff_store, indiStringPairs,
  # MOFA outputs
  factors_matrix, var_exp, total_r2, factor_classes,
  factor_meta_cor, weights,
  # clustering
  cluster_input, hc_final, metadata,
  # driver tables
  all_factor_drivers, attractor_drivers,
  # lookup vectors
  CHEMnamsKEGGCMPD, newNAMS,
  file = "mofa_dGRNLR_downstream_indiPairedClosestobjects.RData"
)
#saving the hclust object; TODOs ->>> try different values of k later with just cutree(hc_final, k = X)
# and regenerate all the route-based plots instantly, without rerunning the clustering or touching the MOFA model. 

