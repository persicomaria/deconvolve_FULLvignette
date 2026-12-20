# ============================================================================
# UTILITY FUNCTIONS
# ============================================================================

# Match simulation output files by abundance distribution
file_pattern_for <- function(distribution) {
  
  # The output filename uses "gamma" for the gammamix distribution.
  distribution_label <- if (distribution == "gammamix") {
    "gamma"
  } else {
    distribution
  }
  
  paste0(
    "^deconvoluteOUTPUT_flag_.*_distr_",
    distribution_label,
    "_iter_.*\\.rda$"
  )
}


# Extract a scalar value from a result object
get_scalar <- function(x, name, default = NA_real_) {
  if (is.null(x[[name]]) || length(x[[name]]) == 0) return(default)
  x[[name]][1]
}


# Extract solver status
get_solver_status <- function(x) {
  if (!is.null(x$solver_info) &&
      !is.null(x$solver_info$status) &&
      length(x$solver_info$status) > 0) {
    return(as.character(x$solver_info$status[1]))
  }
  NA_character_
}


# Classify simulation scenarios
classify_scenario <- function(scenario) {
  if (scenario == "potentialIsEqActive") return("true_taxa_only")
  if (scenario == "zero") return("full_dictionary")
  if (scenario == "delSetIsEqActive") return("true_taxa_removed")
  if (grepl("^distbasedDelSet", scenario)) return("distance_pruning")
  "other"
}


# Define the order of simulation scenarios
scenario_order <- function(scenario, distance_threshold) {
  if (scenario == "potentialIsEqActive") return(1)
  if (scenario == "zero") return(2)
  if (scenario == "delSetIsEqActive") return(3)
  
  if (grepl("^distbasedDelSet", scenario) &&
      is.finite(distance_threshold)) {
    return(3 + distance_threshold * 10)
  }
  
  NA_real_
}


# Calculate taxonomic recovery metrics
calculate_taxonomic_metrics <- function(wRef, wHat) {
  
  if (is.null(wRef) || is.null(wHat)) {
    return(list(
      n_true = NA_integer_,
      n_hat = NA_integer_,
      n_shared_hat_true = NA_integer_,
      taxon_recall = NA_real_,
      taxon_precision = NA_real_
    ))
  }
  
  true_taxa <- names(wRef)[wRef > 0]
  hat_taxa  <- names(wHat)[wHat > 0]
  
  n_true <- length(true_taxa)
  n_hat <- length(hat_taxa)
  n_shared <- length(intersect(true_taxa, hat_taxa))
  
  list(
    n_true = n_true,
    n_hat = n_hat,
    n_shared_hat_true = n_shared,
    taxon_recall = if (n_true > 0) n_shared / n_true else NA_real_,
    taxon_precision = if (n_hat > 0) n_shared / n_hat else NA_real_
  )
}


load_valid_groundtruths <- function(
    GTRUTHPath,
    distrflag,
    ExpFlag,
    p,
    Smat,
    SmatDIST,
    threshold = 0.2
) {
  
  # Find all matching ground-truth files
  pattern <- paste0(
    "^",
    distrflag,
    "_groundTruth_",
    ExpFlag,
    "_NumOfSpeciesIs_",
    p,
    "_NumOfIterationsIs_1000.*\\.rda$"
  )
  
  gt_files <- list.files(
    GTRUTHPath,
    pattern = pattern,
    full.names = TRUE
  )
  
  if (length(gt_files) == 0) {
    stop("No matching ground-truth files found.")
  }
  
  cat("\nGround-truth files found:", length(gt_files), "\n")
  
  valid_groundtruths <- list()
  
  # Iterate over all files
  for (file in gt_files) {
    
    cat("Checking:", basename(file), "\n")
    
    env <- new.env()
    
    load(file, envir = env)
    
    if (!exists("groundtruthAsList", envir = env)) {
      stop("groundtruthAsList not found in: ", file)
    }
    
    gt_list <- env$groundtruthAsList
    
    # Iterate over all communities in the file
    for (i in seq_along(gt_list)) {
      
      wvec <- gt_list[[i]]
      
      if (is.null(wvec)) {
        next
      }
      
      wvec <- alignGroundTruthToSmat(
        wvec,
        Smat
      )
      
      # Normalize abundance
      if (!is.finite(sum(wvec)) || sum(wvec) <= 0) {
        next
      }
      
      if (!isTRUE(all.equal(
        sum(wvec),
        100,
        tolerance = 1e-8
      ))) {
        wvec <- wvec / sum(wvec) * 100
      }
      
      # Check number of active bacteria
      active_positions <- which(wvec > 0)
      
      if (length(active_positions) != ExpFlag) {
        next
      }
      
      # Check pairwise distances
      if (length(active_positions) >= 2) {
        
        active_names <- colnames(Smat)[active_positions]
        
        dist_active <- SmatDIST[
          active_names,
          active_names,
          drop = FALSE
        ]
        
        distances <- dist_active[upper.tri(dist_active)]
        
        if (any(distances <= threshold)) {
          next
        }
      }
      
      # Store valid community and its source
      source_iteration <- if (!is.null(names(gt_list))) {
        names(gt_list)[i]
      } else {
        paste0(i, "_")
      }
      
      valid_groundtruths[[length(valid_groundtruths) + 1]] <- list(
        wvec = wvec,
        source_file = basename(file),
        source_iteration = source_iteration
      )
    }
    
    rm(env, gt_list)
    gc()
  }
  
  cat("\nValid communities found:", length(valid_groundtruths), "\n")
  
  valid_groundtruths
}


check_groundtruth_distance <- function(
    wvec.gtruth,
    SmatDIST,
    threshold = 0.2
) {
  
  active <- names(wvec.gtruth)[wvec.gtruth > 0]
  
  if (length(active) < 2) {
    return(list(
      valid = TRUE,
      min_distance = NA_real_,
      problematic_pairs = NULL
    ))
  }
  
  dist_active <- SmatDIST[
    active,
    active,
    drop = FALSE
  ]
  
  upper_dist <- dist_active[upper.tri(dist_active)]
  
  problematic_pairs <- which(
    dist_active <= threshold &
      upper.tri(dist_active),
    arr.ind = TRUE
  )
  
  list(
    valid = all(upper_dist > threshold),
    min_distance = min(upper_dist),
    problematic_pairs = if (nrow(problematic_pairs) > 0) {
      
      data.frame(
        Bacteria1 = rownames(dist_active)[problematic_pairs[, 1]],
        Bacteria2 = colnames(dist_active)[problematic_pairs[, 2]],
        Distance = dist_active[problematic_pairs]
      )
      
    } else {
      NULL
    }
  )
}
