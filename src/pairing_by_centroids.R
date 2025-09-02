#df<-d.vec.references_WvecRescaled
#groupX_index=1:32
#groupY_index=33:54
#clusteringMethod = "kmeans"
#distanceMetric = "euclidean"
#k = 5
#seed = 123
# example of output
#str(result)
#List of 3
#$ pair_indices  : Named int [1:32] 41 48 42 44 45 49 49 33 34 35 ...
#..- attr(*, "names")= chr [1:32] "hea1" "hea2" "hea3" "hea4" ...
#$ cluster_labels: Named int [1:22] 4 4 4 4 2 5 1 4 1 1 ...
#..- attr(*, "names")= chr [1:22] "pat1" "pat2" "pat3" "pat4" ...
#$ centroids     : num [1:5, 1:3578] 0 0 0 0 0 ...
#..- attr(*, "dimnames")=List of 2
#.. ..$ : chr [1:5] "1" "2" "3" "4" ...
#.. ..$ : chr [1:3578] "C00469" "C00084" "C00473" "C00376" ...
get_dVec_centroids <- function(df, 
                               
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
  
  # Split healthy and patient data
  #healthy_data <- df[, 1:32]
  #patient_data <- df[, 33:54]
  
  # Transpose for clustering (rows = individuals)
  patient_matrix <- t(groupY)
  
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
  pair_indices <- integer(ncol(groupX))
  
  for (i in 1:ncol(groupX)) {
    healthy_vector <- groupX[, i]
    
    distances <- apply(centroids, 1, function(centroid) {
      compute_distance(healthy_vector, centroid)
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
