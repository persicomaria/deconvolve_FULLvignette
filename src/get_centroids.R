get_dVec_centroids <- function(df, 
                                     clusteringMethod = "kmeans", 
                                     distanceMetric = "euclidean", 
                                     k = 5, 
                                     dbscan_eps = 0.5, 
                                     dbscan_minPts = 3,
                                     seed = 123) {
  set.seed(seed)
  
  # Split healthy and patient data
  healthy_data <- df[, 1:32]
  patient_data <- df[, 33:54]
  
  # Transpose for clustering (rows = individuals)
  patient_matrix <- t(patient_data)
  
  # Distance function setup
  compute_distance <- function(a, b) {
    if (distanceMetric == "euclidean") {
      return(sqrt(sum((a - b)^2)))
    } else if (distanceMetric == "cosine_distance") {
      sim <- sum(a * b) / (sqrt(sum(a^2)) * sqrt(sum(b^2)))
      return(1 - sim)
    } else if (distanceMetric == "cosine_similarity") {
      sim <- sum(a * b) / (sqrt(sum(a^2)) * sqrt(sum(b^2)))
      return(-sim)  # Convert similarity to "pseudo-distance"
    } else {
      stop("Unsupported distance metric.")
    }
  }
  
  # ---- Clustering ----
  if (clusteringMethod == "kmeans") {
    clustering <- kmeans(patient_matrix, centers = k)
    cluster_labels <- clustering$cluster
    centroids <- clustering$centers
    
  } else if (clusteringMethod == "hc") {
    if (!require(proxy)) install.packages("proxy")
    library(proxy)
    dist_matrix <- proxy::dist(patient_matrix, method = ifelse(distanceMetric == "euclidean", "euclidean", "cosine"))
    hc <- hclust(dist_matrix)
    cluster_labels <- cutree(hc, k = k)
    centroids <- sapply(1:k, function(cluster_id) {
      colMeans(patient_matrix[cluster_labels == cluster_id, , drop = FALSE])
    })
    centroids <- t(centroids)  # shape: k x features
    
  } else if (clusteringMethod == "dbscan") {
    if (!require(dbscan)) install.packages("dbscan")
    library(dbscan)
    db <- dbscan::dbscan(patient_matrix, eps = dbscan_eps, minPts = dbscan_minPts)
    cluster_labels <- db$cluster
    valid_clusters <- unique(cluster_labels[cluster_labels > 0])
    if (length(valid_clusters) == 0) stop("DBSCAN found no clusters.")
    centroids <- sapply(valid_clusters, function(cluster_id) {
      colMeans(patient_matrix[cluster_labels == cluster_id, , drop = FALSE])
    })
    centroids <- t(centroids)
    cluster_labels <- ifelse(cluster_labels == 0, NA, cluster_labels)
    
  } else {
    stop("Unsupported clustering method.")
  }
  
  # ---- Pairing ----
  pair_indices <- integer(ncol(healthy_data))
  
  for (i in 1:ncol(healthy_data)) {
    healthy_vector <- healthy_data[, i]
    
    distances <- apply(centroids, 1, function(centroid) {
      compute_distance(healthy_vector, centroid)
    })
    
    closest_cluster <- which.min(distances)
    
    if (clusteringMethod == "dbscan") {
      cluster_id <- valid_clusters[closest_cluster]
    } else {
      cluster_id <- closest_cluster
    }
    
    patients_in_cluster <- which(cluster_labels == cluster_id)
    
    if (length(patients_in_cluster) == 0) {
      warning(paste("No patients in cluster", cluster_id, "for healthy subject", i))
      pair_indices[i] <- NA
    } else {
      chosen_patient <- sample(patients_in_cluster, 1)
      pair_indices[i] <- 32 + chosen_patient
    }
  }
  
  names(pair_indices) <- colnames(healthy_data)
  return(pair_indices)
}
