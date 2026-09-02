setwd("~/deconvolve_github_persicomaria/FULL/codechuncks/")
library(reticulate)
use_condaenv("mofa_env", required = TRUE)  # must come BEFORE library(MOFA2)

library(MOFA2)

####################################################################################################
######################## Feature–factor association analysis
####################################################################################################
##### Rationale #####
#While factor loadings indicate which features contribute most to each factor, a complementary question is: across all features in
#a given view, what fraction show a statistically significant association with each factor score across the 22 CRC patients? 
#This per-view, per-factor association analysis provides a global picture of how much of each view’s feature space is captured by 
#each latent factor, beyond just the top-loading features shown in the weight plots.
#For each combination of feature, view, and factor, a Pearson correlation is computed between the feature’s values across samples
#and the factor scores. P-values are adjusted for multiple testing within each view using the Benjamini-Hochberg FDR procedure, 
#with significance threshold taken from the MOFA training options (fdr_threshold, default 0.05). 
#The resulting fraction of significant associations per view × factor combination is visualised as a grouped bar chart.
##### Interpretation guide #####
#A high fraction of significant associations for a given factor × view combination means that factor captures broad, pervasive
#variation in that view — most features co-vary with the factor scores across patients. A low fraction means the factor is driven by
#a small subset of extreme features. Comparing the two views (hat_minus_start vs hat_minus_ref) for the same factor reveals whether
#the factor is primarily a trajectory signal, a convergence signal, or both.

fdr_threshold <- 0.05

#load("mofa_dGRNLR_automatic_viewComb_selection.rda")
mofa_B<-result$mofa_B


library(data.table)
library(ggpubr)

# Extract data and factor scores as data.tables
data.dt <- get_data(mofa_B, as.data.frame = TRUE) %>%
  as.data.table() %>%
  .[, group := NULL]

factor.dt <- get_factors(mofa_B, as.data.frame = TRUE) %>%
  as.data.table() %>%
  .[, group := NULL]

# Merge: one row per feature × sample × factor combination
# allow.cartesian=TRUE needed because data has many features per sample
dt <- merge(data.dt, factor.dt, by = "sample", allow.cartesian = TRUE)

head(dt)
#Key: <sample>
#  sample            view                              feature   value.x  factor   value.y
#<char>          <fctr>                               <fctr>     <num>  <fctr>     <num>
#  1: hea27_pat1 hat_minus_start dGRNLR_C00021_411470_hat_minus_start -32.72923 Factor1 -2.171480
#2: hea27_pat1 hat_minus_start dGRNLR_C00021_411470_hat_minus_start -32.72923 Factor2 -2.850623
#3: hea27_pat1 hat_minus_start dGRNLR_C00021_411470_hat_minus_start -32.72923 Factor3  9.138205
#4: hea27_pat1 hat_minus_start dGRNLR_C00021_411470_hat_minus_start -32.72923 Factor4  4.751534
#5: hea27_pat1 hat_minus_start dGRNLR_C00021_411470_hat_minus_start -32.72923 Factor5 -4.126561
#6: hea27_pat1 hat_minus_start dGRNLR_C00021_411470_hat_minus_start -32.72923 Factor6 -2.865337

# For each feature × view × factor: Pearson correlation p-value ....it takes a while !!!!!!!!!!!!!!!!!!!!
foo <- dt[,
          .(p = cor.test(value.x, value.y, method = "pearson")[["p.value"]]),
          by = c("feature", "view", "factor")
] %>%
  # FDR correction within each view
  .[, padj_fdr := p.adjust(p, method = "fdr"), by = "view"] %>%
  # Flag significant associations using MOFA's trained FDR threshold
  .[, sig := padj_fdr < fdr_threshold] %>%
  # Summarise: fraction of significant features per view × factor
  .[, .(frac_sig = round(mean(sig), 2)), by = c("view", "factor")]


# Grouped bar chart: fraction of significant feature–factor associations
# coloured by view, one bar group per factor
p_assoc <- ggbarplot(
  foo,
  x       = "factor",
  y       = "frac_sig",
  fill    = "view",
  color   = "black",
  palette = "Set1",
  label   = TRUE,
  lab.col = "white",
  lab.pos = "in"
) +
  labs(
    x        = "",
    y        = "Fraction of significant associations",
    title    = "Feature–factor associations per view",
    subtitle = paste0("Pearson correlation, FDR < ", fdr_threshold,
                      " (Benjamini-Hochberg, corrected within view)")
  ) +
  theme(
    legend.title = element_blank(),
    axis.text.x  = element_text(size = rel(1.0), color = "black")
  )

# Save to PDF
pdf("Associations_ViewVsFactor_dGRNLR_mofaOptB_hea27.pdf", width = 14, height = 5)
print(p_assoc)
dev.off()

# Also display inline
p_assoc


########## moda option mofa_A

mofa_A<-result$mofa_A
#load("mofa_optionA.hdf5")

#library(data.table)
#library(ggpubr)

# Extract data and factor scores as data.tables
data.dt <- get_data(mofa_A, as.data.frame = TRUE) %>%
  as.data.table() %>%
  .[, group := NULL]

factor.dt <- get_factors(mofa_A, as.data.frame = TRUE) %>%
  as.data.table() %>%
  .[, group := NULL]

# Merge: one row per feature × sample × factor combination
# allow.cartesian=TRUE needed because data has many features per sample
dt <- merge(data.dt, factor.dt, by = "sample", allow.cartesian = TRUE)

head(dt)
#Key: <sample>
#  sample            view                              feature   value.x  factor   value.y
#<char>          <fctr>                               <fctr>     <num>  <fctr>     <num>
#  1: hea27_pat1 hat_minus_start dGRNLR_C00021_411470_hat_minus_start -32.72923 Factor1 -2.171480
#2: hea27_pat1 hat_minus_start dGRNLR_C00021_411470_hat_minus_start -32.72923 Factor2 -2.850623
#3: hea27_pat1 hat_minus_start dGRNLR_C00021_411470_hat_minus_start -32.72923 Factor3  9.138205
#4: hea27_pat1 hat_minus_start dGRNLR_C00021_411470_hat_minus_start -32.72923 Factor4  4.751534
#5: hea27_pat1 hat_minus_start dGRNLR_C00021_411470_hat_minus_start -32.72923 Factor5 -4.126561
#6: hea27_pat1 hat_minus_start dGRNLR_C00021_411470_hat_minus_start -32.72923 Factor6 -2.865337

# For each feature × view × factor: Pearson correlation p-value ....it takes a while !!!!!!!!!!!!!!!!!!!!
foo <- dt[,
          .(p = cor.test(value.x, value.y, method = "pearson")[["p.value"]]),
          by = c("feature", "view", "factor")
] %>%
  # FDR correction within each view
  .[, padj_fdr := p.adjust(p, method = "fdr"), by = "view"] %>%
  # Flag significant associations using MOFA's trained FDR threshold
  .[, sig := padj_fdr < fdr_threshold] %>%
  # Summarise: fraction of significant features per view × factor
  .[, .(frac_sig = round(mean(sig), 2)), by = c("view", "factor")]


# Grouped bar chart: fraction of significant feature–factor associations
# coloured by view, one bar group per factor
p_assoc <- ggbarplot(
  foo,
  x       = "factor",
  y       = "frac_sig",
  fill    = "view",
  color   = "black",
  palette = "Set1",
  label   = TRUE,
  lab.col = "white",
  lab.pos = "in"
) +
  labs(
    x        = "",
    y        = "Fraction of significant associations",
    title    = "Feature–factor associations per view",
    subtitle = paste0("Pearson correlation, FDR < ", fdr_threshold,
                      " (Benjamini-Hochberg, corrected within view)")
  ) +
  theme(
    legend.title = element_blank(),
    axis.text.x  = element_text(size = rel(1.0), color = "black")
  )

# Save to PDF
pdf("Associations_ViewVsFactor_dGRNLR_mofaOptA_hea27.pdf", width = 14, height = 5)
print(p_assoc)
dev.off()

# Also display inline
p_assoc

#############

load("./DataRR/mofa_optionC.hdf5") 
#Error in gsub("[\n\r]*", "", magic) : input string 1 is invalid
#In addition: Warning messages:
#  1: In grepl("RD[ABX][2-9]\n", magic) :
#  ' to a wide stringate '<89>HDF
#2: In grepl("RD[ABX][2-9]\n", magic) : input string 1 is invalid
#3: In grepl("RD[ABX][2-9]\r", magic) :
#  ' to a wide stringate '<89>HDF
#4: In grepl("RD[ABX][2-9]\r", magic) : input string 1 is invalid
#5: In gsub("[\n\r]*", "", magic) :
#  ' to a wide stringate '<89>HDF

#library(data.table)
#library(ggpubr)

# Extract data and factor scores as data.tables
data.dt <- get_data(mofa_C, as.data.frame = TRUE) %>%
  as.data.table() %>%
  .[, group := NULL]

factor.dt <- get_factors(mofa_C, as.data.frame = TRUE) %>%
  as.data.table() %>%
  .[, group := NULL]

# Merge: one row per feature × sample × factor combination
# allow.cartesian=TRUE needed because data has many features per sample
dt <- merge(data.dt, factor.dt, by = "sample", allow.cartesian = TRUE)

head(dt)
#Key: <sample>
#  sample            view                              feature   value.x  factor   value.y
#<char>          <fctr>                               <fctr>     <num>  <fctr>     <num>
#  1: hea27_pat1 hat_minus_start dGRNLR_C00021_411470_hat_minus_start -32.72923 Factor1 -2.171480
#2: hea27_pat1 hat_minus_start dGRNLR_C00021_411470_hat_minus_start -32.72923 Factor2 -2.850623
#3: hea27_pat1 hat_minus_start dGRNLR_C00021_411470_hat_minus_start -32.72923 Factor3  9.138205
#4: hea27_pat1 hat_minus_start dGRNLR_C00021_411470_hat_minus_start -32.72923 Factor4  4.751534
#5: hea27_pat1 hat_minus_start dGRNLR_C00021_411470_hat_minus_start -32.72923 Factor5 -4.126561
#6: hea27_pat1 hat_minus_start dGRNLR_C00021_411470_hat_minus_start -32.72923 Factor6 -2.865337

# For each feature × view × factor: Pearson correlation p-value ....it takes a while !!!!!!!!!!!!!!!!!!!!
foo <- dt[,
          .(p = cor.test(value.x, value.y, method = "pearson")[["p.value"]]),
          by = c("feature", "view", "factor")
] %>%
  # FDR correction within each view
  .[, padj_fdr := p.adjust(p, method = "fdr"), by = "view"] %>%
  # Flag significant associations using MOFA's trained FDR threshold
  .[, sig := padj_fdr < fdr_threshold] %>%
  # Summarise: fraction of significant features per view × factor
  .[, .(frac_sig = round(mean(sig), 2)), by = c("view", "factor")]


# Grouped bar chart: fraction of significant feature–factor associations
# coloured by view, one bar group per factor
p_assoc <- ggbarplot(
  foo,
  x       = "factor",
  y       = "frac_sig",
  fill    = "view",
  color   = "black",
  palette = "Set1",
  label   = TRUE,
  lab.col = "white",
  lab.pos = "in"
) +
  labs(
    x        = "",
    y        = "Fraction of significant associations",
    title    = "Feature–factor associations per view",
    subtitle = paste0("Pearson correlation, FDR < ", fdr_threshold,
                      " (Benjamini-Hochberg, corrected within view)")
  ) +
  theme(
    legend.title = element_blank(),
    axis.text.x  = element_text(size = rel(1.0), color = "black")
  )

# Save to PDF
pdf("Associations_ViewVsFactor_dGRNLR_mofaOptionC_hea27.pdf", width = 14, height = 5)
print(p_assoc)
dev.off()

# Also display inline
p_assoc

###############################################################################
####################### Factor weight visualisation,Feature label preparation
##############################################################################
rename_mofa_features <- function(mofa_obj,
                                 chem_lookup,
                                 species_lookup,
                                 max_species_chars = 12,
                                 max_chem_chars    = 10) {
  for (view_name in views_names(mofa_obj)) {
    old_names <- features_names(mofa_obj)[[view_name]]
    
    # Strip view suffix and dGRNLR prefix
    clean    <- sub("_(hat_minus_start|hat_minus_ref|ref_minus_start)$",
                    "", old_names)
    kegg_id  <- sub("^dGRNLR_([^_]+)_.*$", "\\1", clean)
    taxon_id <- sub("^dGRNLR_[^_]+_(.+)$", "\\1", clean)
    
    chem_name    <- unname(chem_lookup[kegg_id])
    species_name <- unname(species_lookup[taxon_id])
    
    chem_short <- ifelse(
      is.na(chem_name), kegg_id,
      substr(chem_name, 1, max_chem_chars)
    )
    
    # Abbreviate genus to initial: "Faecalibacterium_prausnitzii" → "F.prausnitzii"
    species_short <- mapply(function(sn, tid) {
      if (is.na(species_lookup[tid]))
        return(substr(tid, 1, max_species_chars))
      parts <- strsplit(sn, "_")[[1]]
      if (length(parts) >= 2)
        paste0(substr(parts[1], 1, 1), ".", parts[2])
      else
        substr(sn, 1, max_species_chars)
    }, species_name, taxon_id, SIMPLIFY = TRUE, USE.NAMES = FALSE)
    
    new_names <- paste0(species_short, " | ", chem_short)
    # Disambiguate duplicates arising from different raw IDs resolving
    # to the same species+compound label
    new_names <- make.unique(new_names, sep = "_")
    features_names(mofa_obj)[[view_name]] <- new_names
  }
  mofa_obj
}

load("./DataRR/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
load("./DataRR/newNAMSnewNAMSinv.rda")

# Apply to a copy — preserves mofa_B for all other downstream analyses
mofa_B_labeled <- rename_mofa_features(
  mofa_obj       = mofa_B,
  chem_lookup    = CHEMnamsKEGGCMPD,
  species_lookup = newNAMS
)


plot_weights_fn <- function(mofa, factor = 1, view = 1, nfeatures = 10) {
  p1 <- plot_weights(mofa,
                     factors   = factor,
                     view      = view,
                     nfeatures = nfeatures,
                     text_size = 4)
  p2 <- plot_top_weights(mofa,
                         factors   = factor,
                         view      = view,
                         nfeatures = nfeatures)
  cowplot::plot_grid(plotlist = list(p1, p2), nrow = 1)
}
pdf("rankedBarChartTopFeatures_dGRNLR_mofaOptionB_hea27.pdf", width = 14, height = 5)
plot_weights_fn(mofa_B_labeled,
                factor   = 1,
                view     = "hat_minus_start",
                nfeatures = 8)


plot_weights_fn(mofa_B_labeled,
                factor   = 1,
                view     = "hat_minus_ref",
                nfeatures = 8)

dev.off()

pdf("rankedBarChartTopFeatures_dGRNLR_mofaOptB_factor2_hea27.pdf", width = 14, height = 5)
plot_weights_fn(mofa_B_labeled,
                factor   = 2,
                view     = "hat_minus_start",
                nfeatures = 8)


plot_weights_fn(mofa_B_labeled,
                factor   = 2,
                view     = "hat_minus_ref",
                nfeatures = 8)

dev.off()

#############################################################################
##################### clustering of factor matrix ###########################
#############################################################################


library(ggplot2)
library(ggrepel)
library(dplyr)
library(tidyr)
library(tibble)
library(pheatmap)
library(umap)
library(patchwork)

library(cluster)    # silhouette()

# factors_matrix can be derived from mofa_obj that is contained in the loaded RData

factors_matrix <- get_factors(mofa_B)[[1]]   # samples × factors
n_factors      <- ncol(factors_matrix)
cat("Factors retained after training:", n_factors, "\n")
head(factors_matrix)
d_cosine <- as.dist(1 - cor(t(factors_matrix), method = "pearson"))
hc_final <- hclust(d_cosine, method = "ward.D2")
HC_K     <- 7
hc_clusters    <- cutree(hc_final, k = HC_K)

load("metadata_wit_predErr.rda")
metadata$route <- factor(paste0("Route_", hc_clusters[metadata$sample]))

var_exp   <- get_variance_explained(mofa_B)$r2_per_factor[[1]]

# ── View name constants (change here if views are renamed upstream) ───────────
VIEW_TRAJ  <- "hat_minus_start"   # individual trajectory view
VIEW_ATTR  <- "ref_minus_start"   # attractor distance view
VIEW_CNVRGNZ  <- "hat_minus_ref"   # algo convergence view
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


#@

library(pheatmap)
library(cowplot)
library(RColorBrewer)
library(dplyr)
library(grid)

# ── Tunable parameters ────────────────────────────────────────────────────────
TOP_N_PER_FACTOR <- 5    # top N bacteria per factor for right heatmap
# total columns = n_factors × TOP_N_PER_FACTOR
# (deduplicated if same taxon appears in >1 factor)

# =============================================================================
# BLOCK 1 — LEFT HEATMAP: factor scores with variance explained annotation
# =============================================================================

# ── 1a. Score matrix, reordered to match hc_final ────────────────────────────
score_matrix <- as.matrix(factors_matrix)
score_matrix <- score_matrix[hc_final$order, , drop = FALSE]
meta_aligned <- metadata[match(rownames(score_matrix), metadata$sample), ]


classify_factor <- function(r2_row) {
  traj <- r2_row[VIEW_TRAJ]
  #attr <- r2_row[VIEW_ATTR]
  cnvrgnz<- r2_row[VIEW_CNVRGNZ]
  if (max(traj, cnvrgnz, na.rm = TRUE) < 0.01) return("weak")
  ratio <- traj / (traj + cnvrgnz + 1e-9)
  # In the single-individual setup (hea27 vs all patients):
  #   "patient_driven" : factor captures which CRC patient's attractor
  #                      shifted hea27's trajectory (hat_minus_start view)
  #   "attractor"      : factor captures how far hea27 is from each CRC
  #                      patient in reference space (ref_minus_start view)
  #   "mixed"          : factor loads on both views comparably
  # "cnvrgnz"  factor captures how well the algorithm converged
  if (ratio > 0.65)      return("patient_driven")
  if (ratio < 0.35)      return("cnvrgnz")
  return("mixed")
}

factor_classes <- apply(var_exp, 1, classify_factor)
cat("\nFactor classification:\n")
print(factor_classes)
#Factor1          Factor2          Factor3          Factor4          Factor5          Factor6          Factor7 
#"patient_driven"          "mixed"        "cnvrgnz"          "mixed"        "cnvrgnz"        "cnvrgnz"        "cnvrgnz" 
#Factor8          Factor9         Factor10 
#"cnvrgnz"        "cnvrgnz"        "cnvrgnz" 

# ── 1b. Add variance explained to column labels ───────────────────────────────
# var_exp is factors × views matrix from get_variance_explained()
# Compute total R² per factor (sum across views)
total_r2_per_factor <- rowSums(var_exp, na.rm = TRUE)

# Build display column names: "FactorN\n(class)\nR²=X.X%"
original_colnames <- colnames(score_matrix)
display_colnames <- paste0(
  original_colnames, "\n",
  "(", factor_classes[original_colnames], ")\n",
  "R²=", round(total_r2_per_factor[original_colnames] * 100, 1), "%"
)
colnames(score_matrix) <- display_colnames

# ── 1c. Row annotations ───────────────────────────────────────────────────────
annotation_row <- data.frame(
  Route     = as.character(meta_aligned$route),
  CRC_stage = as.character(meta_aligned$CRC_stage),
  Pred_err  = meta_aligned$pred_err,
  row.names = meta_aligned$sample,
  stringsAsFactors = FALSE
)

#rownames(var_exp)
colnames(var_exp)
#str(var_exp)

rownames(var_exp)
factor_names <- sub("\n.*", "", original_colnames)
# ── 1d. Column annotations: factor class + per-view R² ───────────────────────
#annotation_col <- data.frame(
#  Factor_class = factor(factor_classes[original_colnames]),
#  R2_traj      = var_exp[original_colnames, "hat_minus_start"],
  ##R2_attr      = var_exp[original_colnames, "ref_minus_start"],
  #R2_cnvrgnz      = var_exp[original_colnames, "hat_minus_ref"],
  #row.names    = display_colnames,
  #stringsAsFactors = FALSE
#)
#annotation_col <- data.frame(
#  Factor_class = factor(factor_classes[original_colnames]),
#  R2_traj      = var_exp[original_colnames, VIEW_TRAJ],
#  R2_cnvrgnz   = var_exp[original_colnames, VIEW_CNVRGNZ],
#  row.names    = display_colnames,
#  stringsAsFactors = FALSE
#)

annotation_col <- data.frame(
  Factor_class = factor(factor_classes[factor_names]),
  R2_traj      = var_exp[factor_names, VIEW_TRAJ],
  R2_cnvrgnz   = var_exp[factor_names, VIEW_CNVRGNZ],
  row.names    = display_colnames,
  stringsAsFactors = FALSE
)
head(rownames(var_exp))
head(original_colnames)
# ── 1e. Colours ───────────────────────────────────────────────────────────────
route_cols <- c(
  "Route_1" = "#E41A1C", "Route_2" = "#377EB8", "Route_3" = "#FFD700",
  "Route_4" = "#4DAF4A", "Route_5" = "#6666CC", "Route_6" = "#FFCC88",
  "Route_7" = "#EE7788"
)
stage_cols <- c(
  "0" = "#B3B3B3", "i" = "#66C2A5", "ii" = "#FC8D62",
  "iii" = "#8DA0CB", "iv" = "#E78AC3"
)
class_levels  <- unique(factor_classes)
class_palette <- setNames(
  brewer.pal(max(3, length(class_levels)), "Set2")[seq_along(class_levels)],
  class_levels
)

annotation_colors <- list(
  Route        = route_cols,
  CRC_stage    = stage_cols,
  Factor_class = class_palette
  # R2_traj, R2_attr, Pred_err: continuous → pheatmap auto-scales
)

head(score_matrix)

# ── 1f. Draw left heatmap, capture as grob ────────────────────────────────────
p_left <- pheatmap(
  score_matrix,
  annotation_row = annotation_row,
  annotation_col = annotation_col,
  annotation_colors = annotation_colors,
  cluster_rows = TRUE,
  clustering_distance_rows = d_cosine,
  clustering_method = "ward.D2",
  cluster_cols = TRUE,
  scale = "column",
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize_row = 7,
  fontsize_col = 8,
  color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
  breaks = seq(-3,3,length.out=101),
  border_color = NA,
  main = paste0("Factor scores — hea27 vs CRC patients\n",
                "(Ward D2, k=", HC_K, ")"),
  silent = TRUE
)
# =============================================================================
# BLOCK 2 — ASSEMBLE wRef ABUNDANCE MATRIX (taxa × patients)
# =============================================================================
#@

hea27.all<-paste0("hea27_", paste0("pat", 1:22))
#[1] "hea27_pat1"  "hea27_pat2"  "hea27_pat3"  "hea27_pat4"  "hea27_pat5"  "hea27_pat6"  "hea27_pat7"  "hea27_pat8" 
#[9] "hea27_pat9"  "hea27_pat10" "hea27_pat11" "hea27_pat12" "hea27_pat13" "hea27_pat14" "hea27_pat15" "hea27_pat16"
#[17] "hea27_pat17" "hea27_pat18" "hea27_pat19" "hea27_pat20" "hea27_pat21" "hea27_pat22"

BASE_DIR <- "/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/ReverseB_Smat_18Sept2025"

indiOfInterest.all<-hea27.all

fileNameList_result_indiOfInterest.all <- setNames(
  file.path(BASE_DIR,
            paste0("dcvltn_WvecRescaled_Smat18Sept2025_",
                   indiOfInterest.all, ".rda")),
  indiOfInterest.all
)

#@

#
cat("=== Loading wRef abundances for all hea27 pairs ===\n")

wref_list <- lapply(indiOfInterest.all, function(ele) {
  
  fpath <- fileNameList_result_indiOfInterest.all[ele]
  if (!file.exists(fpath)) {
    warning(sprintf("[%s] File not found — skipping.", ele))
    return(NULL)
  }
  
  tmp_env <- new.env(parent = emptyenv())
  load(fpath, envir = tmp_env)
  
  if (!exists("result", envir = tmp_env) ||
      is.null(tmp_env$result$wRef)) {
    warning(sprintf("[%s] wRef not found — skipping.", ele))
    return(NULL)
  }
  
  tmp_env$result$wRef   # named numeric vector: taxon_id -> abundance
})
names(wref_list) <- indiOfInterest.all

# Remove NULLs
wref_list <- Filter(Negate(is.null), wref_list)
cat(sprintf("  Loaded wRef for %d individuals.\n", length(wref_list)))

# Union of all taxa across all individuals
all_taxa <- sort(unique(unlist(lapply(wref_list, names))))

# Build taxa × samples matrix (fill absent taxa with 0)
wref_mat <- matrix(0,
                   nrow = length(all_taxa),
                   ncol = length(wref_list),
                   dimnames = list(all_taxa, names(wref_list)))

for (smp in names(wref_list)) {
  v   <- wref_list[[smp]]
  idx <- match(names(v), all_taxa)
  wref_mat[idx, smp] <- v
}

cat(sprintf("  wRef matrix: %d taxa × %d samples\n",
            nrow(wref_mat), ncol(wref_mat)))

# =============================================================================
# BLOCK 3 — SELECT TOP-N TAXA PER FACTOR for right heatmap columns
# =============================================================================
# Section 6.1 — re-run this first

mofa_obj<-mofa_B

mofa_weights <- get_weights(mofa_obj, as.data.frame = TRUE) %>%
  as_tibble() %>%
  rename(feature = feature, view = view, factor = factor, loading = value)

cat("mofa_weights dimensions:", nrow(mofa_weights), "rows x", 
    ncol(mofa_weights), "cols\n")
print(head(mofa_weights, 3))


#@
extract_top_features <- function(factor_name, view_name, n_top = 20) {
  mofa_weights %>%
    dplyr::filter(factor == factor_name, view == view_name) %>%   # <- explicit
    arrange(desc(abs(loading))) %>%
    slice_head(n = n_top) %>%
    mutate(
      direction      = ifelse(loading > 0, "positive", "negative"),
      feature_clean  = sub("_(hat_minus_start|ref_minus_start)$", "",
                           as.character(feature)),
      kegg_id        = sub("^dGRNLR_([^_]+)_.*$", "\\1", feature_clean),
      taxon_id       = sub("^dGRNLR_[^_]+_(.+)$", "\\1", feature_clean),
      chem_name      = unname(CHEMnamsKEGGCMPD[kegg_id]),
      species_name   = unname(newNAMS[taxon_id]),
      readable_label = paste0(
        ifelse(is.na(species_name), taxon_id,  species_name), " | ",
        ifelse(is.na(chem_name),    kegg_id,   chem_name)
      )
    )
}

all_factor_drivers <- lapply(colnames(factors_matrix), function(fac) {
  traj_df <- extract_top_features(fac, VIEW_TRAJ, n_top = 20) %>%
    mutate(signal_type = "trajectory")
  cnvrgnz_df <- extract_top_features(fac, VIEW_CNVRGNZ, n_top = 20) %>%
    mutate(signal_type = "convergence")
  bind_rows(traj_df, cnvrgnz_df)
})
names(all_factor_drivers) <- colnames(factors_matrix)

# Check which filter is currently active
#find("filter")

# Check what weights is in your environment
#class(weights)
#head(weights, 2)

# And check if it is visible
#find("weights")
# Should show "package:dplyr" first
# If it shows "package:stats" first — that's your culprit

# Extract top N taxon_ids per factor from all_factor_drivers
# Use the trajectory view (hat_minus_start) as primary; attractor as fallback
top_taxa_per_factor <- lapply(names(all_factor_drivers), function(fac) {
  df <- all_factor_drivers[[fac]] %>%
    # prefer trajectory signal for abundance interpretation
    filter(signal_type == "trajectory") %>%
    slice_max(abs(loading), n = TOP_N_PER_FACTOR) %>%
    select(factor, taxon_id, species_name, loading) %>%
    mutate(source_factor = fac)
  
  # fallback: if trajectory has fewer than TOP_N, top up from attractor
  if (nrow(df) < TOP_N_PER_FACTOR) {
    extra <- all_factor_drivers[[fac]] %>%
      filter(signal_type == "attractor") %>%
      slice_max(abs(loading), n = TOP_N_PER_FACTOR - nrow(df)) %>%
      select(factor, taxon_id, species_name, loading) %>%
      mutate(source_factor = fac)
    df <- bind_rows(df, extra)
  }
  df
})
names(top_taxa_per_factor) <- names(all_factor_drivers)

# Combine into one data.frame preserving factor order
top_taxa_df <- bind_rows(top_taxa_per_factor) %>%
  # keep first occurrence if same taxon appears in multiple factors
  distinct(taxon_id, .keep_all = FALSE) %>%
  # re-join to get all columns back after dedup
  { left_join(data.frame(taxon_id = .$taxon_id), 
              bind_rows(top_taxa_per_factor) %>% 
                distinct(taxon_id, .keep_all = TRUE),
              by = "taxon_id") }

cat(sprintf("\nTop taxa selected: %d (across %d factors, top %d each)\n",
            nrow(top_taxa_df), length(all_factor_drivers), TOP_N_PER_FACTOR))

# Verify all selected taxa are in wref_mat
missing_taxa <- setdiff(top_taxa_df$taxon_id, rownames(wref_mat))
if (length(missing_taxa) > 0)
  warning(sprintf("%d selected taxa not found in wRef matrix: %s",
                  length(missing_taxa),
                  paste(missing_taxa, collapse = ", ")))

taxa_to_show <- intersect(top_taxa_df$taxon_id, rownames(wref_mat))

# =============================================================================
# BLOCK 4 — RIGHT HEATMAP: wRef abundances
# =============================================================================

# ── 4a. Subset and reorder wref_mat ──────────────────────────────────────────
# Rows: selected taxa (ordered by factor then by loading)
# Cols: CRC patients only (exclude hea27 itself), in same row order as left HM

# Column order: match the hc_final sample order from left heatmap
# Left heatmap rows = "hea27_patN"; right heatmap cols = same "hea27_patN"
sample_order <- rownames(score_matrix)   # already reordered by hc_final

# Subset wref_mat to selected taxa and ordered samples
abund_mat <- wref_mat[taxa_to_show, sample_order, drop = FALSE]

# ── 4b. Build readable row labels for taxa ────────────────────────────────────
row_labels_right <- ifelse(
  is.na(newNAMS[rownames(abund_mat)]),
  rownames(abund_mat),
  newNAMS[rownames(abund_mat)]
)

# ── 4c. Column annotation for right heatmap: factor block labels ──────────────
# Which factor does each taxon come from?
factor_block <- top_taxa_df$source_factor[match(taxa_to_show,
                                                top_taxa_df$taxon_id)]
annotation_row_right <- data.frame(
  Source_factor = factor(factor_block),
  row.names     = taxa_to_show,
  stringsAsFactors = FALSE
)

# Colour each factor block distinctly
n_factors_shown <- length(unique(factor_block))
factor_block_cols <- setNames(
  colorRampPalette(brewer.pal(min(9, n_factors_shown), "Set1"))(n_factors_shown),
  unique(factor_block)
)

# ── 4d. Log-transform abundances for display (wRef values span orders of mag) ─
# log10 keeps zeros as 0 and compresses the dynamic range
abund_mat_log <- log10(abund_mat)

# ── 4e. Draw right heatmap ───────────────────────────────────────────────────
p_right <- pheatmap(
  t(abund_mat_log),               # transpose: rows=samples, cols=taxa
  # so rows align with left heatmap rows
  annotation_row  = annotation_row[ , c("Route", "CRC_stage"), drop = FALSE],
  annotation_col  = annotation_row_right,
  annotation_colors = list(
    Route         = route_cols,
    CRC_stage     = stage_cols,
    Source_factor = factor_block_cols
  ),
  cluster_rows    = FALSE,#hclust(d_cosine, method = "ward.D2"),         # LOCKED — must match left heatmap order
  cluster_cols    = FALSE,         # keep taxa grouped by factor block
  scale           = "none",        # show raw log10 abundances
  show_rownames   = FALSE,         # sample names already shown in left HM
  show_colnames   = TRUE,
  labels_col      = row_labels_right,
  fontsize_col    = 7,
  fontsize_row    = 7,
  color           = colorRampPalette(c("white", "#FEE08B", "#D73027"))(100),
  border_color    = NA,
  main            = paste0("CRC patient wRef abundances\n",
                           "top ", TOP_N_PER_FACTOR,
                           " taxa per factor (log10)"),
  silent          = TRUE
)

# =============================================================================
# BLOCK 5 — ASSEMBLE SIDE BY SIDE WITH COWPLOT
# =============================================================================

# Extract ggplot-compatible grobs from pheatmap objects
library(grid)

grob_left  <- p_left$gtable
grob_right <- p_right$gtable

# force identical row heights
grob_right$heights <- grob_left$heights

# Combine: left panel wider (factor scores) than right (abundance)
combined <- plot_grid(
  grob_left,
  grob_right,
  ncol = 2,
  rel_widths = c(1.4,1),
  align = "h"
)

# Save
ggsave(
  "DualHeatmap_mofaB_FactorScores_wRefAbundances_hea27.pdf",
  plot   = combined,
  width  = 24,
  height = 12,
  device = "pdf"
)

cat("\nDual heatmap saved to DualHeatmap_FactorScores_wRefAbundances_hea27.pdf\n")


#@

str(hc_final)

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

noisy   <- names(which(abs(factor_meta_cor["pred_err", ]) > 0.8)) # before it was 0.4 and this was the reason why factor 2 was excluded
weak    <- names(which(factor_classes == "weak"))
exclude <- union(noisy, weak)

factors_to_use <- setdiff(colnames(factors_matrix), exclude)
cat("\nFactors used for clustering :", paste(factors_to_use, collapse = ", "), "\n")
cat("Factors excluded             :", paste(exclude,         collapse = ", "), "\n")
#Factors excluded             : Factor2 
cluster_input <- factors_matrix[, factors_to_use, drop = FALSE]


# Optional: inspect the dendrogram to validate your k choice
pdf("dGRNLRindiOfInterest_hea27_Dendrogram_7factorsSpace_mofaB_.pdf", width = 12, height  = 10)
plot(hc_final, labels = rownames(cluster_input),
     main = paste0("Ward D2 dendrogram — factor space (", 
                   ncol(cluster_input), " factors)"),
     xlab = "", sub = "", cex = 0.8)
rect.hclust(hc_final, k = HC_K, border = unname(ROUTE_COLOURS[1:HC_K]))
dev.off()
###########################################################################################################
################################ using complexHeatmap ##################
###########################################################################################################
# =============================================================================
# =============================================================================
# Dual heatmap using ComplexHeatmap - FIXED VERSION
# =============================================================================

library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)
library(grid)

# --- NEW GLOBAL SETTINGS ---
# Reducing cell height from 8mm to 5mm makes the labels much easier to see
CELL_H = unit(5, "mm") 
CELL_W = unit(7.5, "mm")

# =============================================================================
# BLOCK 1 -- LEFT HEATMAP: factor scores
# =============================================================================

score_matrix <- as.matrix(factors_matrix)
original_colnames   <- colnames(score_matrix)
total_r2_per_factor <- rowSums(var_exp, na.rm = TRUE)

display_colnames <- paste0(
  original_colnames, "\n",
  "(", factor_classes[original_colnames], ")\n",
  "R²=", round(total_r2_per_factor[original_colnames] * 100, 1), "%"
)

meta_aligned <- metadata[match(rownames(score_matrix), metadata$sample), ]

# ... [Colour scale definitions remain the same] ...
route_cols <- c("Route_1" = "#E41A1C", "Route_2" = "#377EB8", "Route_3" = "#FFD700", "Route_4" = "#4DAF4A", "Route_5" = "#6666CC", "Route_6" = "#FFCC88", "Route_7" = "#EE7788")
stage_cols <- c("0" = "#B3B3B3", "i" = "#66C2A5", "ii" = "#FC8D62", "iii" = "#8DA0CB", "iv" = "#E78AC3")
class_levels  <- unique(factor_classes)
class_palette <- setNames(brewer.pal(max(3, length(class_levels)), "Set2")[seq_along(class_levels)], class_levels)
score_col_fun <- colorRamp2(seq(-3, 3, length.out = 11), rev(brewer.pal(11, "RdBu")))

row_anno_left <- rowAnnotation(
  Route = anno_simple(as.character(meta_aligned$route), col = route_cols, simple_anno_size = unit(4, "mm")),
  CRC_stage = anno_simple(as.character(meta_aligned$CRC_stage), col = stage_cols, simple_anno_size = unit(4, "mm")),
  Pred_err = anno_barplot(meta_aligned$pred_err, bar_width = 0.8, gp = gpar(fill = "#888888", col = NA), width = unit(20, "mm")),
  annotation_name_side = "top"
)

col_anno_left <- HeatmapAnnotation(
  Factor_class = anno_simple(as.character(factor_classes[original_colnames]), col = class_palette, simple_anno_size = unit(4, "mm")),
  R2_traj = anno_barplot(var_exp[original_colnames, VIEW_TRAJ], gp = gpar(fill = "#4393C3", col = NA), height = unit(15, "mm")),
  R2_cnvrgnz = anno_barplot(var_exp[original_colnames, VIEW_CNVRGNZ], gp = gpar(fill = "#D6604D", col = NA), height = unit(15, "mm")),
  annotation_name_side = "left"
)

# --- FIX 1 & 2 applied here: Fixed height per row + Row name width allocation ---
ht_left <- Heatmap(
  scale(score_matrix),
  name = "Factor\nscore\n(z)",
  col = score_col_fun,
  cluster_rows = hc_final,
  cluster_columns = TRUE,
  clustering_method_columns = "ward.D2",
  column_labels = display_colnames,
  column_names_gp = gpar(fontsize = 8),
  column_names_rot = 45,
  top_annotation = col_anno_left,
  left_annotation = row_anno_left,
  show_row_names = TRUE,
  row_names_side = "right",
  row_names_gp = gpar(fontsize = 7), # Slightly smaller font to ensure fit
  row_names_max_width = unit(6, "cm"), # FORCE space for the names
  height = nrow(score_matrix) * CELL_H, # Control height via row count
  width = ncol(score_matrix) * CELL_W,
  show_heatmap_legend = TRUE,
  heatmap_legend_param = list(title = "Factor score\n(z-score)"),
  row_title = "CRC patients",
  column_title = "Factor scores"
)

# =============================================================================
# BLOCK 4 -- RIGHT HEATMAP: wRef abundances
# =============================================================================

sample_order <- rownames(score_matrix)[hc_final$order]
abund_mat    <- wref_mat[taxa_to_show, sample_order, drop = FALSE]
col_labels_right <- ifelse(is.na(newNAMS[rownames(abund_mat)]), rownames(abund_mat), newNAMS[rownames(abund_mat)])

# ... [Factor block annotations remain same] ...
factor_block <- top_taxa_df$source_factor[match(taxa_to_show, top_taxa_df$taxon_id)]
n_factors_shown   <- length(unique(factor_block))
factor_block_cols <- setNames(colorRampPalette(brewer.pal(min(9, n_factors_shown), "Set1"))(n_factors_shown), unique(factor_block))

col_anno_right <- HeatmapAnnotation(
  Source_factor = anno_simple(as.character(factor_block), col = factor_block_cols, simple_anno_size = unit(4, "mm")),
  annotation_name_side = "left"
)

meta_reordered <- metadata[match(sample_order, metadata$sample), ]
row_anno_right <- rowAnnotation(
  Route = anno_simple(as.character(meta_reordered$route), col = route_cols, simple_anno_size = unit(4, "mm")),
  CRC_stage = anno_simple(as.character(meta_reordered$CRC_stage), col = stage_cols, simple_anno_size = unit(4, "mm")),
  show_legend = FALSE
)

abund_mat_log <- log1p(t(abund_mat))
rownames(abund_mat_log) <- NULL
max_abund <- max(abund_mat_log, na.rm = TRUE)
abund_col_fun <- colorRamp2(c(0, max_abund / 2, max_abund), c("white", "#FEE08B", "#D73027"))

# ── 4f. Right heatmap object ──────────────────────────────────────────────────
# We define a much smaller width for the taxa columns
TAXA_CELL_W = unit(6, "mm") # Half the size of the factor columns

ht_right <- Heatmap(
  abund_mat_log,
  name                  = "Abundance\n(log1p)",
  col                   = abund_col_fun,
  cluster_rows          = hc_final,
  cluster_columns       = FALSE,
  
  # KEEP height synced with left heatmap
  height                = nrow(abund_mat_log) * CELL_H, 
  
  # REDUCE width of the right heatmap
  width                 = ncol(abund_mat_log) * TAXA_CELL_W,
  
  column_labels         = col_labels_right,
  column_names_gp       = gpar(fontsize = 6), # Shrink font to fit narrow columns
  column_names_rot      = 90,                 # Vertical labels save horizontal space
  
  show_row_names        = FALSE,
  top_annotation        = col_anno_right,
  right_annotation      = row_anno_right,
  heatmap_legend_param  = list(title = "wRef abundance\n(log1p)"),
  border                = FALSE,
  column_title          = "Taxa Abundances",
  column_title_gp       = gpar(fontsize = 10, fontface = "bold")
)

# =============================================================================
# BLOCK 5 -- COMBINE AND SAVE
# =============================================================================

# Since we shrunk the heatmap, we can reduce the PDF width to make it look tighter
pdf("DualHeatmap_Balanced_hea27.pdf", width = 18, height = 12)

draw(
  ht_left + ht_right,
  ht_gap = unit(40, "mm"), # Space for your row labels
  main_heatmap = "Factor\nscore\n(z)",
  auto_adjust = FALSE,
  merge_legend = TRUE
)

dev.off()


# =============================================================================
# LEGENDS FOR ANNOTATION COLOURS (printed separately if needed)
# =============================================================================
# ComplexHeatmap collects all legends automatically when merge_legend=TRUE.
# If you need a standalone legend panel:
#
# lgd_route <- Legend(labels = names(route_cols), title = "Route",
#                     legend_gp = gpar(fill = route_cols))
# lgd_stage <- Legend(labels = names(stage_cols), title = "CRC Stage",
#                     legend_gp = gpar(fill = stage_cols))
# lgd_class <- Legend(labels = names(class_palette), title = "Factor class",
#                     legend_gp = gpar(fill = class_palette))
# draw(packLegend(lgd_route, lgd_stage, lgd_class, direction = "vertical"))


##############################
############# UMAP ###############
###############################

# ── 4.4  Factor score plot (2D scatter or UMAP if > 2 factors) ───────────────
plot_df <- as.data.frame(factors_matrix) %>%
  rownames_to_column("sample") %>%
  left_join(metadata, by = "sample")


pdf("umapFactorSpace_2vs_mofaB_dGRNLRindiOfInterest_hc_7clu.pdf", width = 9, height = 7)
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


