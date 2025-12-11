# last version ?
# Simulate toy data
#set.seed(1)
#df <- as.data.frame(matrix(rnorm(50 * 54), nrow = 50))
#colnames(df)[1:32] <- paste0("healthy_", 1:32)
#colnames(df)[33:54] <- paste0("pat_", 1:22)

# Use the function
#pairs <- pair_healthy_to_patients(df, clusteringMethod = "kmeans", distanceMetric = "cosine_distance", k = 5)
#print(pairs)


pair_healthy_to_patients <- function(df, 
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

# is this the last working version?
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




# v1 prototype code
#head(d.vec.references_WvecRescaled) 
#        hea1      hea2    hea3    hea4      hea5    hea6      hea7      hea8    hea9      hea10 
#C00469 0.000000 0.00000 0.000000 0.00000000 0.000000 0.000000 0.000000 0.000000 0.000000 0.000000 
#C00084 0.000000 0.00000 0.000000 0.00000000 0.000000 0.000000 0.000000 0.000000 0.000000 0.000000 
#C00473 -4.862323 -10.52903 -5.096243 -3.08247627 -6.499737 -8.942543 -9.404524 -4.004116 -3.432567 -7.835606
#C00376 0.000000 0.00000 0.000000 0.00000000 0.000000 0.000000 0.000000 0.000000 0.000000 0.000000 
#C05577 0.000000 0.00000 0.000000 0.04267017 0.000000 0.000000 0.000000 0.000000 0.000000 0.000000 
#C05576 0.000000 0.00000 0.000000 0.00000000 0.000000 0.000000 0.000000 0.000000 0.000000 0.000000

# Assumes df is your 50 x 54 data frame
set.seed(123)  # for reproducibility

# Step 1: Separate healthy and patient data
healthy <- df[, 1:32]
patients <- df[, 33:54]

# Step 2: Transpose for clustering (observations as rows)
patients_t <- t(patients)

# Step 3: Choose number of clusters (k) - for toy example let's say k = 10
k <- 10
clustering <- kmeans(patients_t, centers = k)

# Get cluster assignments and centroids
cluster_assignments <- clustering$cluster
centroids <- clustering$centers  # k x 50 matrix (same as num of metabolites)

# Step 4: Pair each healthy individual to closest centroid
pair_indices <- integer(ncol(healthy))  # to store patient indices
for (i in 1:ncol(healthy)) {
  healthy_vec <- healthy[, i]
  
  # Compute distances to all centroids (Euclidean)
  dists <- apply(centroids, 1, function(centroid) {
    sqrt(sum((healthy_vec - centroid)^2))
  })
  
  closest_cluster <- which.min(dists)
  
  # Get indices of patients in that cluster
  cluster_members <- which(cluster_assignments == closest_cluster)
  
  # Pick one patient at random from that cluster
  selected_patient_idx <- sample(cluster_members, 1)
  
  # Store the patient ID (adjust to full df column index)
  pair_indices[i] <- 32 + selected_patient_idx
}

# Output: Vector of patient column indices paired with each healthy individual
print(pair_indices)


# v2
# expected output
#[1] 36 45 40 48 34 41 44 46 39 52 47 43 50 46 ...
# get readable pairing
#healthy_1   healthy_2   healthy_3  ...
#"pat_4"     "pat_13"    "pat_8"    ...

# ---- Setup ----
set.seed(123)  # Reproducibility

# Simulating toy data (50 metabolites x 54 individuals)
# 32 healthy + 22 patients
df <- as.data.frame(matrix(rnorm(50 * 54), nrow = 50, ncol = 54))
colnames(df)[1:32] <- paste0("healthy_", 1:32)
colnames(df)[33:54] <- paste0("pat_", 1:22)

# ---- Step 1: Split into healthy and patient groups ----
healthy_data <- df[, 1:32]
patient_data <- df[, 33:54]

# ---- Step 2: Transpose patient data for clustering (individuals as rows) ----
patient_matrix <- t(patient_data)  # Now: 22 x 50

# ---- Step 3: Cluster patient vectors into k groups ----
# Choose number of clusters, e.g., 5
k <- 5
kmeans_result <- kmeans(patient_matrix, centers = k)

# Centroids of clusters (k x 50)
centroids <- kmeans_result$centers

# Cluster assignment for each patient (1 to 5)
cluster_assignment <- kmeans_result$cluster  # length = 22

# ---- Step 4: For each healthy individual ----
pair_indices <- integer(ncol(healthy_data))  # To store final patient indices

for (i in 1:ncol(healthy_data)) {
  healthy_vector <- healthy_data[, i]  # 50 elements
  
  # Compute Euclidean distance to each cluster centroid
  distances <- apply(centroids, 1, function(centroid) {
    sqrt(sum((healthy_vector - centroid)^2))
  })
  
  # Find closest centroid
  closest_cluster <- which.min(distances)
  
  # Get patient indices in this cluster
  patients_in_cluster <- which(cluster_assignment == closest_cluster)
  
  # Randomly choose one patient from this cluster
  chosen_patient <- sample(patients_in_cluster, 1)
  
  # Convert to actual df column index (since patients start at column 33)
  pair_indices[i] <- 32 + chosen_patient
}

# ---- Output: Vector of 32 patient column indices ----
print(pair_indices)

# Optional: Name the pairs
names(pair_indices) <- colnames(healthy_data)
paired_patient_ids <- colnames(df)[pair_indices]
print(paired_patient_ids)

# v3
# include cosine distances
#Why Use Cosine Distance?
#  Cosine distance is especially useful when:
#  The magnitude of vectors is less important than their direction or pattern.
# You're dealing with high-dimensional data (like metabolite profiles).

# Install and load proxy if not already
if (!require(proxy)) install.packages("proxy")
library(proxy)

# Inside the loop, replace Euclidean with cosine:
for (i in 1:ncol(healthy_data)) {
  healthy_vector <- healthy_data[, i]  # 50 elements
  
  # proxy::dist requires both inputs as rows
  # So we transpose the vectors to 1-row matrices
  distances <- proxy::dist(t(centroids), t(healthy_vector), method = "cosine")
  
  # Find the closest centroid (lowest cosine distance)
  closest_cluster <- which.min(as.vector(distances))
  
  # Get patient indices in this cluster
  patients_in_cluster <- which(cluster_assignment == closest_cluster)
  
  # Randomly choose one patient from this cluster
  chosen_patient <- sample(patients_in_cluster, 1)
  
  # Store the full column index (patients start at col 33)
  pair_indices[i] <- 32 + chosen_patient
}

