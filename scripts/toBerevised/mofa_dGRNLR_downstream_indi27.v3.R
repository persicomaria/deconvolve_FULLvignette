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



source("./src/mofa_dGRNLR_build_metadata.R")
metadata <- build_mofa_metadata_hea27(
  wirbel_csv_path = "./DataRR/wirbel_meta.csv",
  pred_err_matrix = "./DataRR/pred_err_matrix.rda",
  extra_cols      = NULL)

#pred_err_matrix["hea27","pat17"]

colnames(metadata)
# =============================================================================
# SECTION 3 — FACTOR DIAGNOSTICS
# =============================================================================

factors_matrix <- get_factors(mofa_obj)[[1]]   # samples × factors
n_factors      <- ncol(factors_matrix)
cat("Factors retained after training:", n_factors, "\n")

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
#View(var_exp)
#    hat_minus_start ref_minus_start

#Factor1 1.065818e+01    7.8941882
#Factor2 6.663561e+00    4.4309616
#Factor3 2.519542e+00    3.1438112
#Factor4 1.118898e+00    1.7336369
#Factor5 1.192093e-05    1.2039185
#Factor6 7.781982e-02    0.1485109
#Factor7 2.020001e-02    0.1003206

total_r2  <- get_variance_explained(mofa_obj)$r2_total[[1]]

cat("\nVariance explained per factor per view:\n")
print(round(var_exp, 4))
cat("\nTotal R² per view:\n")
print(round(total_r2, 4))

#Variance explained per factor per view:
#  > print(round(var_exp, 4))
#hat_minus_start ref_minus_start
#Factor1         10.6582          7.8942
#Factor2          6.6636          4.4310
#Factor3          2.5195          3.1438
#Factor4          1.1189          1.7336
#Factor5          0.0000          1.2039
#Factor6          0.0778          0.1485
#Factor7          0.0202          0.1003
#> cat("\nTotal R² per view:\n")

#Total R² per view:
#  > print(round(total_r2, 4))
#hat_minus_start ref_minus_start 
#20.2719         18.5323 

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
  # In the single-individual setup (hea27 vs all patients):
  #   "patient_driven" : factor captures which CRC patient's attractor
  #                      shifted hea27's trajectory (hat_minus_start view)
  #   "attractor"      : factor captures how far hea27 is from each CRC
  #                      patient in reference space (ref_minus_start view)
  #   "mixed"          : factor loads on both views comparably
  if (ratio > 0.65)      return("patient_driven")
  if (ratio < 0.35)      return("attractor")
  return("mixed")
}

factor_classes <- apply(var_exp, 1, classify_factor)
cat("\nFactor classification:\n")
print(factor_classes)
#Factor1     Factor2     Factor3     Factor4     Factor5     Factor6     Factor7 
#"mixed"     "mixed"     "mixed"     "mixed" "attractor" "attractor" "attractor" 

# ── 3.3  Factor–metadata correlation ─────────────────────────────────────────
# metadata must have a column called "sample" matching rownames(factors_matrix)
meta_aligned <- metadata[match(rownames(factors_matrix), metadata$sample), ]
colnames(meta_aligned)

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

pheatmap(
  factor_meta_cor,
  color           = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
  breaks          = seq(-1, 1, length.out = 101),
  display_numbers = TRUE,
  number_format   = "%.2f",
  main            = paste0("Factor ~ Metadata (Spearman r)\n",
                           "stage_num: CRC stage  |  pred_err: algorithm error"),
  fontsize        = 11,
  filename          = "SpearmanCor_2views_dGRNLR_factorVSpred_err_CRCstage.pdf",
  width             = 12,
  height            = 10
)
# KEY: any factor with |pred_err correlation| > 0.4 may reflect algorithm
# quality rather than biology — flag but do not automatically discard.

# ── 3.4  Factor score scatter: Factor1 vs Factor2 coloured by CRC stage ───────
factor_df <- as.data.frame(factors_matrix) %>%
  rownames_to_column("sample") %>%
  left_join(metadata, by = "sample")

pdf(file="Factor1vsFactor2colouredCRCstage_dGRNLR_indiOfInterest.pdf",width = 12,height  = 10)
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
noisy   <- names(which(abs(factor_meta_cor["pred_err", ]) > 0.8)) # before it was 0.4 and this was the reason why factor 2 was excluded
weak    <- names(which(factor_classes == "weak"))
exclude <- union(noisy, weak)

factors_to_use <- setdiff(colnames(factors_matrix), exclude)
cat("\nFactors used for clustering :", paste(factors_to_use, collapse = ", "), "\n")
cat("Factors excluded             :", paste(exclude,         collapse = ", "), "\n")
#Factors excluded             : Factor2 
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

#pdf("hea27_SilhouetteOptimal_2views.pdf")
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
#                         nstart = 200, iter.max = 300)
#metadata$route <- factor(paste0("Route_", km_final$cluster))
#cat("\nSamples per route:\n")
#print(table(metadata$route))

#View(factors_matrix)
#Cluster individuals in this latent space using hierarchical clustering
indiInLatentSpaceFtoF7.hclust=hclust(dist(factors_matrix), method = "ward.D2")
inspect.cutree.4<-cutree(indiInLatentSpaceFtoF7.hclust,k=7)
table(cutree(indiInLatentSpaceFtoF7.hclust,k=7))

hc_final<-indiInLatentSpaceFtoF7.hclust

# Set number of clusters (replaces optimal_k from silhouette)
HC_K <- 7   # ← tune this; inspect the dendrogram below to decide

hc_clusters    <- cutree(hc_final, k = HC_K)
metadata$route <- factor(paste0("Route_", hc_clusters[metadata$sample]))

cat("\nSamples per route (hierarchical, k =", HC_K, "):\n")
print(table(metadata$route))

# Optional: inspect the dendrogram to validate your k choice
pdf("dGRNLRindiOfInterest_hea27_Dendrogram_7factorsSpace.pdf", width = 12, height  = 10)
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

pdf("umapFactorSpace_2vs_dGRNLRindiOfInterest_hc_7clu.pdf", width = 9, height = 7)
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
# In this single-individual setup, routes = groups of CRC patients that
# exert similar attractor pull on hea27. The Fisher test now directly asks:
# "do CRC patients of similar stage cluster into the same route?" — a clean
# biological question since hea27 is fixed and all variation is patient-driven.
route_stage_table <- table(metadata$route, metadata$CRC_stage)
cat("\nRoute × CRC Stage contingency table:\n")
print(route_stage_table)
cat("\nRow percentages:\n")
print(round(prop.table(route_stage_table, margin = 1) * 100, 1))

fisher_res <- fisher.test(route_stage_table, simulate.p.value = TRUE)
cat("\nFisher exact test Route ~ CRC Stage: p =",
    round(fisher_res$p.value, 4), "\n")
#Fisher exact test Route ~ CRC Stage: p = 0.986
# KEY: a significant p-value here means CRC stage predicts which attractor
# direction hea27 is pulled towards — strong biological support for the routes.

route_stage_pct <- as.data.frame(route_stage_table) %>%
  rename(route = Var1, CRC_stage = Var2, n = Freq) %>%
  group_by(route) %>%
  mutate(pct = n / sum(n) * 100)

pdf("hea27_CRCstagePerRoute_2views.pdf")
print(
  ggplot(route_stage_pct, aes(x = route, y = pct, fill = CRC_stage)) +
    geom_bar(stat = "identity", width = 0.55) +
    geom_text(aes(label = ifelse(n > 0,
                                 paste0(n, "\n(", round(pct), "%)"), "")),
              position = position_stack(vjust = 0.5), size = 3.5) +
    scale_fill_manual(values = STAGE_COLOURS) +
    labs(title    = "CRC stage composition per route",
         subtitle = "n = number of CRC patients  |  hea27 fixed as healthy reference",
         x = "Route", y = "% of samples", fill = "CRC Stage") +
    theme_classic(base_size = 12)
)
dev.off()

# ── 4.6  Prediction error check per route ────────────────────────────────────
pdf("hea27_PredictionErrorPerRoute_2views.pdf")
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

pdf("hea27_FactorScoreDistrib_ByCRCstage_2views.pdf", width = 12, height = 6)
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
pdf("hea27_FactorScoreDistrib_ByRoute_2views.pdf", width = 12, height = 6)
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
        signal_type == "trajectory" ~ "Patient-driven shift (hat\u2212start)",
        signal_type == "attractor"  ~ "Attractor distance from hea27 (ref\u2212start)"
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
        "Patient-driven view (hat-start) \u2014 red: feature INCREASED in hea27 shift towards this patient, blue: DECREASED\n",
        "Attractor view   (ref-start) \u2014 red: hea27 closer to this patient, blue: hea27 farther (strong pull)\n",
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

pdf("hea27_FactorLoadings_2views.pdf", width = 20, height = 12)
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

# ── Defensive: ensure CRC_stage is a plain character, no ghost factor levels ──
meta_aligned$CRC_stage <- as.character(meta_aligned$CRC_stage)
# ── Check what levels are actually present ────────────────────────────────────
present_stages <- sort(unique(meta_aligned$CRC_stage))
cat("CRC_stage levels present in data:", paste(present_stages, collapse = ", "), "\n")
cat("CRC_stage levels in stage_cols  :", paste(names(stage_cols), collapse = ", "), "\n")
missing_from_cols <- setdiff(present_stages, names(stage_cols))
if (length(missing_from_cols) > 0)
cat("⚠ Missing from stage_cols:", paste(missing_from_cols, collapse = ", "), "\n")
stage_cols <- c(
"0"   = "#B3B3B3",   # stage 0 — grey, distinct from the progression palette
"i"   = "#66C2A5",
"ii"  = "#FC8D62",
"iii" = "#8DA0CB",
"iv"  = "#E78AC3"
)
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
filename          = "IndiFactorHeatmap_2views_dGRNLRindiOfInterest_hea27.pdf",
width             = 12,
height            = 10
)
##

