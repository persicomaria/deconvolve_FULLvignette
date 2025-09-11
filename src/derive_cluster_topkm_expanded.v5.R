# debug
#indi2km<-indi2KEGGmod_mat_smatRelease2023_filtVarUp250
#topMod=50
#topModSort=5
#n_row_clu=6
#n_col_clu=8
#usage
#res_out_table=list()
#for(i in 1:length(i2km.list)){
  
  #res_out_table[[i]] <- cluster_topkm_expanded(indi2km , n_row_clu= 6,n_col_clu=6,topMod=50,topModSort=5)
#}
# 
cluster_topkm_expanded <- function(indi2km , 
                                   n_row_clu,
                                   n_col_clu,
                                   topMod,
                                   topModSort,
                                   visualize =TRUE,
                                   exp_flag,
                                   pcRange) {
  source("~/deconvolve_github_persicomaria/FULL/codechuncks/src/pca_on_IndiBydvecKEGGmod_biplot.R")
  library(dplyr)
  library(tidyr)
  
  if (length(pcRange) != 2 || !is.numeric(pcRange)) {
    stop("pcRange must be a numeric vector of length 2, e.g. 1:2 or 2:3")
  }
  
  load("~/deconvolve_github_persicomaria/FULL/codechuncks/DataRR/keggModuleData.rda")
  pca_res <- pca_on_gaps(indi2km,
                         center = TRUE,
                         scale. = TRUE, 
                         top_modules = topMod,
                         pcRange=pcRange
                         )#@<<
  
  scores<-pca_res$scores
  proximity<-pca_res$proximity
 
  # --- Row clustering
  d_rows <- dist(proximity, method = "euclidean")
  hc_rows <- hclust(d_rows, method = "ward.D2")
  row_clusters <- cutree(hc_rows, k = n_row_clu)
  
  # --- Column clustering
  d_cols <- dist(t(proximity), method = "euclidean")
  hc_cols <- hclust(d_cols, method = "ward.D2")
  col_clusters <- cutree(hc_cols, k = n_col_clu)
  
  scores$cluster <- factor(row_clusters)
  
  ##@ Compute mean proximity per cluster × module
  cluster_module_prox <- aggregate(proximity, by = list(cluster = scores$cluster), mean)
  
  top_modules_per_cluster <- apply(cluster_module_prox[,-1], 1, function(x) {
    n <- min(topModSort, length(x))  # make sure we don't ask for more than available
    names(sort(x, decreasing = TRUE))[1:n]
  }, simplify = FALSE)
  
  # Ensure it's a list, not a matrix
  #top_modules_per_cluster_bis <- split(unlist(top_modules_per_cluster), 
                                  # cluster_module_prox[,1])#row(top_modules_per_cluster_matrix)[,1])
 
  # Add cluster IDs as names
  names(top_modules_per_cluster) <- cluster_module_prox$cluster
  #str(top_modules_per_cluster)
  
  # Convert list -> long dataframe
  cluster_top_long <- stack(top_modules_per_cluster)
  colnames(cluster_top_long) <- c("module", "cluster")
  
  modules <- unique(as.vector(cluster_top_long$module))
  
  rownames(keggModuleDataListOf3Slots[[2]])<-keggModuleDataListOf3Slots[[2]]$keggModulID
  
  kegg_info<-keggModuleDataListOf3Slots[[2]][modules,]
  
  colnames(kegg_info)<-c("module","description","pathways","otherInfo")
  
  #knitr::kable(x, "simple", digits = getOption("digits"), row.names = NA,
   #            col.names = NA, align="c", caption = "kegg module description for kegg modules in proximity matrix",
    #           label = NULL, format.args = list(), escape = TRUE)
  
  # Merge with KEGG descriptions
  cluster_top_expanded <- cluster_top_long %>%
    left_join(kegg_info, by = c("module")) %>%
    group_by(cluster) %>%
    summarise(
      top_modules = paste(module, collapse = ", "),
      descriptions = paste(description, collapse = "; ")
    )
  
  # Ensure same type for join
  scores <- scores %>%
    mutate(cluster = as.character(cluster))
  
  cluster_top_expanded <- cluster_top_expanded %>%
    mutate(cluster = as.character(cluster))
 
  ##@ Final table: individuals + cluster + KEGG modules + descriptions
  output_table <- scores %>%
    select(pair, cluster) %>%
    left_join(cluster_top_expanded, by = "cluster")
  
if(visualize){
  #source("./src/pca_on_IndiBydvecKEGGmod_biplot.R")
library(ComplexHeatmap)
row_anno <- rowAnnotation(Cluster = factor(row_clusters))
col_anno <- HeatmapAnnotation(Cluster = factor(col_clusters))

mat<-proximity
ht <- Heatmap(mat,
              cluster_rows = hc_rows,
              cluster_columns = hc_cols,
              top_annotation = col_anno,
              left_annotation = row_anno,
              show_row_names = TRUE,
              show_column_names = TRUE,
              row_names_gp = gpar( fontfamily="sans",#
                                   fontsize = 7.9  #
              ),

              column_names_gp = gpar(fontfamily="sans",##
                                     fontsize = 8.1,
                                     col = 'black'
              ),


              row_names_side="left",
              column_names_rot = 45,
              name = "proximity indi kegg modules matrix")
draw(ht)
fn.partial1="ProximityHM_indi2KEGGmod_mat"
fn.partial2="ClusteringResultsProximity_indi2KEGGmod"
fn.full1=paste(fn.partial1,'_',exp_flag,format(Sys.Date(), format = "%d_%B_%Y"),'_',format(Sys.time(), "%H_%M_%S"),'.pdf',sep="")

pdf(fn.full1,width=26,height=18)
draw(ht)
dev.off()

fn.full2=paste(fn.partial2,'_',format(Sys.Date(), format = "%d_%B_%Y"),'_',format(Sys.time(), "%H_%M_%S"),'.rda',sep="")
save(row_clusters,col_clusters,proximity,file=fn.full2)
cat("end for clustering / hm of proximity mat\n")
## end for clustering / hm of proximity mat
cat("start for pca vased visualization\n")
## start pca
#visualize=TRUE
library("ggrepel")
scores$indi <- rownames(pca_res$prcomp$x)
scores$group <- ifelse(grepl("^hea", scores$indi), "Healthy", "CRC")
#dim(scores)

# Scale loadings for plotting
loadings <- as.data.frame(pca_res$prcomp$rotation)
loadings$var <- rownames(loadings)

scaling <- 50
loadings_scaled <- loadings
loadings_scaled[, pcRange] <- loadings_scaled[, pcRange] * scaling
#head(loadings_scaled)

# Variance explained
var_explained <- (pca_res$prcomp$sdev^2 / sum(pca_res$prcomp$sdev^2)) * 100
PCX_label <- paste0("PC",pcRange[1], "(", round(var_explained[1], 1), "%)")
PCY_label <- paste0("PC",pcRange[2], "(", round(var_explained[2], 1), "%)")

scores$cluster <- factor(row_clusters)
PCX=paste0("PC",pcRange[1])
PCY =paste0("PC",pcRange[2] )
library(ggplot2)
library(ggrepel)
library(rlang)   # for sym()

PCX <- paste0("PC", pcRange[1])
PCY <- paste0("PC", pcRange[2])

p <- ggplot(scores, aes(x = !!sym(PCX), y = !!sym(PCY), color = cluster)) +
  geom_point(size = 3) +
  geom_text_repel(aes(label = indi), max.overlaps = Inf) +
  geom_segment(
    data = loadings_scaled,
    aes(x = 0, y = 0, xend = !!sym(PCX), yend = !!sym(PCY)),
    arrow = arrow(length = unit(0.2, "cm")),
    color = "grey90"
  ) +
  geom_text_repel(
    data = loadings_scaled,
    aes(x = !!sym(PCX), y = !!sym(PCY), label = var),
    color = "grey50"
  ) +
  coord_fixed(ratio = 1, xlim = c(-20, 15), ylim = c(-15, 15)) +
  theme_minimal() +
  labs(
    title = paste0(exp_flag, " PCA Biplot with Clustering (k=", n_row_clu, ")"),
    x = PCX_label,
    y = PCY_label,
    color = "Cluster"
  )


fn.partial3="pca_on_indi2KEGGmod_mat_improved_PCX_PCY.pdf"
fn.full3=paste(fn.partial3,'_',exp_flag,format(Sys.Date(), format = "%d_%B_%Y"),'_',format(Sys.time(), "%H_%M_%S"),'.pdf',sep="")
pdf(fn.full3,width=26,height=16)
plot(p)
dev.off()

##
  }

  return(list(
    output_table = output_table,
    modules = modules,
    match_table = table(row_clusters, scores$group)
  ))
  
  }
