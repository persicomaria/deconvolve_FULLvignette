pair_groups_by_cluster <- function(df, 
                                   groupX_index,
                                   groupY_index,
                                   clusteringMethod = "kmeans", 
                                   distanceMetric = "euclidean", 
                                   k = 5, 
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

  return(list(
    pair_indices = pair_indices,
    cluster_labels = cluster_labels,
    centroids = centroids
  ))
}
# Simulate toy data
#set.seed(1)
#df <- as.data.frame(matrix(rnorm(50 * 54), nrow = 50))
#colnames(df)[1:32] <- paste0("healthy_", 1:32)
#colnames(df)[33:54] <- paste0("pat_", 1:22)

# Run pairing
#result <- pair_groups_by_cluster(
#  df,
#  groupX_index = 1:32,
#  groupY_index = 33:54,
#  clusteringMethod = "kmeans",
#  distanceMetric = "cosine_distance",
#  k = 5
#)

# Output pairing
#print(result$pair_indices)

# Cluster assignments of patients
#print(result$cluster_labels)
