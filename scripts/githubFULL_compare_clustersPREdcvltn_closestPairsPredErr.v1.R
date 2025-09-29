
setwd("~/deconvolve_github_persicomaria/FULL/codechuncks/")

load("./DataRR/newSmatrix18Sept2025YesFilterForLowCurrencyMetabNoDupl.rda")
#load("/home/maria/deconvolve_github_persicomaria/SMATpipeline/DataRR/newSmatrix18Sept2025YesFilterForLowCurrencyMetabNoDupl.rda")
dim(SMAT2025lowCurrencyMetabFilteredOut.nodupl)
# [1] 4195  320
range(SMAT2025lowCurrencyMetabFilteredOut.nodupl)
Smat <- SMAT2025lowCurrencyMetabFilteredOut.nodupl#

source("./scripts/d0_Sept9-25deriveDvectors_WirbelCohort.R")
# now we have df (data frame of d vectors)
head(d.vec.ref_start_WvecRescaled)

df<-d.vec.ref_start_WvecRescaled
dim(df)

pair_indi_by_proximityInpca <- function(df...)

pair_groups_by_cluster <- function(df,
                                   groupX_index,
                                   groupY_index,
                                   clusteringMethod = "kmeans",# c("hc","dbscan","kmeans")
                                   distanceMetric = "euclidean",
                                   k = 4,
                                   dbscan_eps = 0.5,
                                   dbscan_minPts = 3,
                                   seed = 123) {
  set.seed(seed)

  # Extract groups
  groupX <- df[, groupX_index]
  groupY <- df[, groupY_index]

  # Transpose groupY for clustering (rows = individuals)
  groupY_matrix <- t(groupY)

  # ---- Distance Metric Handling ----
  compute_distance <- function(a, b) {
    if (distanceMetric == "euclidean") {
      return(sqrt(sum((a - b)^2)))
    } else if (distanceMetric == "cosine_distance") {
      sim <- sum(a * b) / (sqrt(sum(a^2)) * sqrt(sum(b^2)))
      return(1 - sim)
    } else if (distanceMetric == "cosine_similarity") {
      sim <- sum(a * b) / (sqrt(sum(a^2)) * sqrt(sum(b^2)))
      return(-sim)  # For compatibility with min()
    } else {
      stop("Unsupported distance metric.")
    }
  }

  # ---- Clustering ----
  if (clusteringMethod == "kmeans") {
    clustering <- kmeans(groupY_matrix, centers = k)
    cluster_labels <- clustering$cluster
    centroids <- clustering$centers

  } else if (clusteringMethod == "hc") {
    if (!require(proxy)) install.packages("proxy", quiet = TRUE)
    library(proxy)
    dist_matrix <- proxy::dist(groupY_matrix, method = ifelse(distanceMetric == "euclidean", "euclidean", "cosine"))
    hc <- hclust(dist_matrix)
    cluster_labels <- cutree(hc, k = k)
    centroids <- sapply(1:k, function(cluster_id) {
      colMeans(groupY_matrix[cluster_labels == cluster_id, , drop = FALSE])
    })
    centroids <- t(centroids)

  } else if (clusteringMethod == "dbscan") {
    if (!require(dbscan)) install.packages("dbscan", quiet = TRUE)
    library(dbscan)
    db <- dbscan::dbscan(groupY_matrix, eps = dbscan_eps, minPts = dbscan_minPts)
    cluster_labels <- db$cluster
    valid_clusters <- unique(cluster_labels[cluster_labels > 0])
    if (length(valid_clusters) == 0) stop("DBSCAN found no clusters.")
    centroids <- sapply(valid_clusters, function(cluster_id) {
      colMeans(groupY_matrix[cluster_labels == cluster_id, , drop = FALSE])
    })
    centroids <- t(centroids)
    cluster_labels <- ifelse(cluster_labels == 0, NA, cluster_labels)

  } else {
    stop("Unsupported clustering method.")
  }

  # ---- Pairing GroupX to Centroids in GroupY ----
  pair_indices <- integer(ncol(groupX))

  for (i in 1:ncol(groupX)) {
    vector_x <- groupX[, i]

    distances <- apply(centroids, 1, function(centroid) {
      compute_distance(vector_x, centroid)
    })

    closest_cluster <- which.min(distances)

    if (clusteringMethod == "dbscan") {
      cluster_id <- valid_clusters[closest_cluster]
    } else {
      cluster_id <- closest_cluster
    }

    members <- which(cluster_labels == cluster_id)

    if (length(members) == 0) {
      warning(paste("No members in cluster", cluster_id, "for individual", i))
      pair_indices[i] <- NA
    } else {
      selected <- sample(members, 1)
      pair_indices[i] <- groupY_index[selected]
    }
  }

  names(pair_indices) <- colnames(groupX)
  relative_indices <- match(pair_indices, groupY_index)
  pair_vector <- paste("pat", relative_indices, sep = "")
  names(pair_vector) <- colnames(df)[groupX_index]

  return(list(
    pair_indices = pair_vector,
    cluster_membership = cluster_labels,
    centroids = centroids
  ))

  #return(list(
  #pair_indices = pair_indices,
  #cluster_labels = cluster_labels,
  #centroids = centroids
  #))
}


# Run pairing
result_pairingByCentroids <- pair_groups_by_cluster(
  df,
  groupX_index = 1:32,
  groupY_index = 33:54,
  clusteringMethod = "hc",#
  distanceMetric = "cosine_distance",
  k = 3
)

str(result_pairingByCentroids)

###
visualize_groups <- function(df,
                             groupX_index,
                             groupY_index,
                             cluster_labels,
                             method = "PCA",
                             perplexity = 10,
                             seed = 123) {
  set.seed(seed)

  # Combine both groups
  combined <- df[, c(groupX_index, groupY_index)]
  combined_t <- t(combined)

  # Remove zero-variance features
  variances <- apply(combined_t, 2, var)
  non_constant <- which(variances > 0)
  combined_t <- combined_t[, non_constant]

  # Labels and metadata
  labels <- colnames(combined)
  is_patient <- seq_along(labels) %in% (length(groupX_index)+1):(length(groupX_index)+length(groupY_index))
  group_type <- ifelse(is_patient, "patient", "healthy")

  cluster_vector <- rep(NA, length(labels))
  cluster_vector[group_type == "patient"] <- cluster_labels

  metadata <- data.frame(
    ID = labels,
    Group = group_type,
    Cluster = factor(cluster_vector, levels = sort(unique(na.omit(cluster_vector))))
  )

  # Dimensionality reduction
  if (method == "PCA") {
    pca <- prcomp(combined_t, center = TRUE, scale. = TRUE)
    dim_red <- as.data.frame(pca$x[, 1:2])
    colnames(dim_red) <- c("Dim1", "Dim2")
  } else if (method == "TSNE") {
    if (!require(Rtsne)) install.packages("Rtsne", quiet = TRUE)
    library(Rtsne)
    tsne <- Rtsne(combined_t, dims = 2, perplexity = perplexity, verbose = FALSE)
    dim_red <- as.data.frame(tsne$Y)
    colnames(dim_red) <- c("Dim1", "Dim2")
  } else {
    stop("Unsupported method. Use 'PCA' or 'TSNE'.")
  }

  plot_data <- cbind(dim_red, metadata)

  library(ggplot2)
  p <- ggplot(plot_data, aes(x = Dim1, y = Dim2)) +
    geom_point(aes(color = Cluster, shape = Group), size = 3, alpha = 0.8) +
    geom_text(aes(label = ID), vjust = -1, size = 1.5) +
    scale_shape_manual(values = c("healthy" = 17, "patient" = 16)) +
    scale_color_manual(values = c("red", RColorBrewer::brewer.pal(8, "Set2"))) +
    theme_minimal() +
    labs(title = paste("Group Visualization -", method),
         color = "Cluster", shape = "Group") +
    theme(legend.position = "bottom")

  print(p)
}
########### apply the visualiz func
# Assume df and result already exist
visualize_groups(
  df = df,
  groupX_index = 1:32,
  groupY_index = 33:54,
  cluster_labels = result_pairingByCentroids$cluster_membership,
  method = "PCA"  # or "TSNE"
)

pdf("result_pairingByCentroids_cluster_memberships.pdf", width = 8, height = 6)
visualize_groups(
  df = df,
  groupX_index = 1:32,
  groupY_index = 33:54,
  cluster_labels = result_pairingByCentroids$cluster_membership,
  method = "PCA"  # or "TSNE"
)
dev.off()

###################################


### chunck_loadPEM_deriveNetwork

# we did pairwise but maybe it is not the most clever way....it depends from the size of the cohort study...
load("~/deconvolve_github_persicomaria/FULL/codechuncks/ReverseB_Smat_18Sept2025/pred_err_matrix_RevB_Smat_18Sept2025notRescaled.rda")
dim(pred_err_matrix)

pred_err_matrix_revB<-pred_err_matrix
# given that I am in scenario reverse B, this is the portion of the matrix I am interested in
PEMB<-pred_err_matrix_revB[paste0("hea",c(1:32)),paste0("pat",c(1:22))]
dim(PEMB)
View(PEMB)

hist(as.vector(PEMB))

#closestA<-apply(PEMA,1,function(x) names(sort(x))[1])
closestB<-apply(PEMB,1,function(x) names(sort(x))[1])
closestB.df<-data.frame( closestB)
#closestAB<-data.frame(closestA, closestB)

#head(closestAB)

#closestA
#closestB
#closestB==closestA
#which(closestB!=closestA)


library(network)
library(sna)
library(ggnet)
library(scales)
#install.packages("network")
#install.packages("sna")
#install.packages("scales")
#install.packages("GGally")

#devtools::install_github("briatte/ggnet")

# here I am focused on the closest 
pair_indices<-closestB
seq_along(pair_indices)

pair_indices[7]

groupX_index<-1:32
groupY_index<-(1:22)+32

plot_bipartite_pairs <- function(df, groupX_index, groupY_index, pair_indices) {
  healthy_names <- colnames(df)[groupX_index]
  patient_names <- colnames(df)[groupY_index]

  mat <- matrix(0, nrow = length(healthy_names), ncol = length(patient_names),
                dimnames = list(healthy_names, patient_names))

  for (i in seq_along(pair_indices)) { #
    j <- pair_indices[i]
    cat(pair_indices[i],"\n")
    mat[names(pair_indices[i]),as.character(pair_indices[i])] <- PEMB[names(pair_indices[i]),as.character(pair_indices[i])]#1
  }

  bip <- network(mat,
                 matrix.type = "bipartite",
                 ignore.eval = FALSE,
                 names.eval = "weights")

  ggnet2(bip,
         label = TRUE,
         color = "bipartite",
         size = 4,
         label.size = 3,
         shape = "bipartite",
         edge.color = "gray50")
}

#groupX_index = 1:32
#groupY_index = 33:54



pdf("result_pairingByCentroids_asBipartiteGraph.pdf", width = 8, height = 6)
plot_bipartite_pairs(df, groupX_index, groupY_index,pair_indices )
#result_pairingByCentroids$pair_indices
dev.off()


# pairing_indices: indices like 54, 47, 39
# groupY_index: e.g., 33:54

# Find the relative index within the patient group
relative_indices <- match(result_pairingByCentroids$pair_indices, groupY_index)
#shuffled(alias first argument for match function)=reference(second argument for match function)[matchOutput]
# Then label accordingly

pair_vector <- paste("pat", relative_indices, sep = "")
names(pair_vector) <- colnames(df)[groupX_index]


