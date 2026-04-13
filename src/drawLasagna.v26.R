drawLasagna <- function(inputData,
                        finalSelectionOfBactCategories,
                        finalSelectionOfMetabs,
                        zoomInMetabs,
                        zoomInBacts,
                        deconvoluteRes,
                        nClBact=8,
                        nClCPDS=8,
                        labelText=" "){
  #' Draw Lasagna Plot with ComplexHeatmap
  #'
  #' Creates a comprehensive heatmap visualization with four sections (start, traj, hat, ref)
  #' showing bacterial metabolic profiles with color-coded row labels by subgroup.
  #'
  #' @param inputData Matrix with rownames like "BACTERIAID_suffix" where suffix is 
  #'   one of "start", "hat", or "ref". Columns are metabolite IDs (e.g., "C00124").
  #' @param finalSelectionOfBactCategories List with 7 elements defining bacterial subgroups:
  #'   - hatString_shrd: character vector of rownames in hat shared group
  #'   - hatString_spcfc: character vector of rownames in hat specific group  
  #'   - hatString_xtrs: character vector of rownames in hat extra group
  #'   - startString_shrd: character vector of rownames in start shared group
  #'   - startString_spcfc: character vector of rownames in start specific group
  #'   - refString_shrd: character vector of rownames in ref shared group
  #'   - refString_spcfc: character vector of rownames in ref specific group
  #' @param finalSelectionOfMetabs Character vector of metabolite IDs to include
  #' @param zoomInMetabs Character vector of metabolite IDs to highlight in red
  #' @param zoomInBacts Character vector of bacterial IDs to highlight (currently unused)
  #' @param deconvoluteRes List containing deconvolution results with elements:
  #'   - wStart: named vector of bacterial weights for start condition
  #'   - wHat: named vector of bacterial weights for hat condition
  #'   - wRef: named vector of bacterial weights for ref condition
  #'   - dStart: named vector of metabolite D values for start
  #'   - dHat: named vector of metabolite D values for hat
  #'   - dRef: named vector of metabolite D values for ref
  #' @param nClBact Integer, number of bacterial clusters (currently unused, default=8)
  #' @param nClCPDS Integer, number of metabolite clusters (currently unused, default=8)
  #' @param labelText Character string prefix for output PDF filename
  #'
  #' @return List containing:
  #'   - matrices: list of reordered matrices (start, traj, hat, ref)
  #'   - clustering: clustering information
  #'   - all_bacteria: character vector of all unique bacterial IDs
  #'
  #' @details The function creates a four-panel heatmap showing bacterial-metabolite 
  #'   interactions across four conditions (start, trajectory, hat, ref). 
  #'   Row labels are color-coded by subgroup:
  #'   - hat_shrd: darkolivegreen3
  #'   - hat_spcfc: blue
  #'   - hat_xtrs: orange
  #'   - start_shrd: darkgreen
  #'   - start_spcfc: navy
  #'   - ref_shrd: limegreen
  #'   - ref_spcfc: violet
  #'   
  #'   Additionally exports PRMT scores to CSV files for each condition.
  
  library("lsa")
  load("~/deconvolve_github_persicomaria/FULL/codechuncks/DataRR/newNAMSnewNAMSinv.rda")
  load("~/deconvolve_github_persicomaria/FULL/codechuncks/Data/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
  
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
  
  factorCategories <- factor(sapply(stringr::str_split(rownames(inputData), "_"),
                                    function(x) x[length(x)]),
                             levels = c("start","hat","ref"))
  
  splitIdx <- split(seq_len(nrow(inputData)), factorCategories) 
  matList <- lapply(splitIdx, function(idx) { inputData[idx, , drop = FALSE] }) 
  
  strip_suffix <- function(x) sub("_(hat|start|ref)$", "", x) 
  
  hat_ids <- strip_suffix(rownames(matList$hat)) 
  start_ids <- strip_suffix(rownames(matList$start)) 
  ref_ids <- strip_suffix(rownames(matList$ref)) 
  
  # Get UNION of all bacteria across all three components
  all_bacteria <- unique(c(hat_ids, start_ids, ref_ids))
  cat("Total unique bacteria (union):", length(all_bacteria), "\n")
  
  # Pad START matrix with missing bacteria
  missing_in_start <- setdiff(all_bacteria, start_ids)
  cat("Missing in START:", length(missing_in_start), "\n")
  if(length(missing_in_start) > 0) {
    zeroStart <- matrix(0, nrow = length(missing_in_start), ncol = ncol(inputData),
                        dimnames = list(paste0(missing_in_start, "_start"), colnames(inputData)))
    matList$start <- rbind(matList$start, zeroStart)
  }
  
  # Pad HAT matrix with missing bacteria
  missing_in_hat <- setdiff(all_bacteria, hat_ids)
  cat("Missing in HAT:", length(missing_in_hat), "\n")
  if(length(missing_in_hat) > 0) {
    zeroHat <- matrix(0, nrow = length(missing_in_hat), ncol = ncol(inputData),
                      dimnames = list(paste0(missing_in_hat, "_hat"), colnames(inputData)))
    matList$hat <- rbind(matList$hat, zeroHat)
  }
  
  # Pad REF matrix with missing bacteria
  missing_in_ref <- setdiff(all_bacteria, ref_ids)
  cat("Missing in REF:", length(missing_in_ref), "\n")
  if(length(missing_in_ref) > 0) {
    zeroRef <- matrix(0, nrow = length(missing_in_ref), ncol = ncol(inputData),
                      dimnames = list(paste0(missing_in_ref, "_ref"), colnames(inputData)))
    matList$ref <- rbind(matList$ref, zeroRef)
  }
  
  # Verify all matrices now have the same number of rows
  cat("Rows in START:", nrow(matList$start), "\n")
  cat("Rows in HAT:", nrow(matList$hat), "\n")
  cat("Rows in REF:", nrow(matList$ref), "\n")
  
  # Calculate trajectory matrix
  matList$trajectory <- matList$hat - matList$start
  
  ######################################### ROWS CLUSTERING 
  
  row_clust_cosine <- function(mat) {
    cosine_similarity_mat <- cosine(t(mat))
    cosine_similarity_mat[which(cosine_similarity_mat=="NaN")] <- 0
    
    # Convert similarity to distance
    distance_matrix <- as.dist(1 - cosine_similarity_mat)
    
    bacteria.clust <- hclust(distance_matrix)
    return(bacteria.clust)
  }
  
  # Cluster using combined data from all conditions
  hc_start <- row_clust_cosine(cbind(matList$start, matList$trajectory, matList$hat, matList$ref))
  start_order <- hc_start$order
  
  # HAT: order by START clustering
  hat_ids_new <- strip_suffix(rownames(matList$hat))
  start_ids_new <- strip_suffix(rownames(matList$start))
  start_id_order <- start_ids_new[start_order]
  hat_match_idx <- match(start_id_order, hat_ids_new)
  hat_order_from_start <- hat_match_idx[!is.na(hat_match_idx)]
  hat_extra_idx <- which(!hat_ids_new %in% start_ids_new)
  hat_order <- c(hat_order_from_start, hat_extra_idx)
  
  # TRAJ: order by START clustering
  traj_ids_new <- strip_suffix(rownames(matList$trajectory))
  traj_match_idx <- match(start_id_order, traj_ids_new)
  traj_order_from_start <- traj_match_idx[!is.na(traj_match_idx)]
  traj_extra_idx <- which(!traj_ids_new %in% start_ids_new)
  traj_order <- c(traj_order_from_start, traj_extra_idx)
  
  # REF: order by START clustering
  ref_ids_new <- strip_suffix(rownames(matList$ref))
  ref_match_idx <- match(start_id_order, ref_ids_new)
  ref_order_from_start <- ref_match_idx[!is.na(ref_match_idx)]
  ref_extra_idx <- which(!ref_ids_new %in% start_ids_new)
  ref_order <- c(ref_order_from_start, ref_extra_idx)
  
  # Reorder all matrices
  matList_ord <- list(
    start = matList$start[start_order, , drop = FALSE],
    traj = matList$trajectory[start_order, , drop = FALSE],
    hat   = matList$hat[start_order, , drop = FALSE],
    ref   = matList$ref[start_order, , drop = FALSE]
  )
  
  # Update mat_* variables with ordered matrices
  mat_start <- matList_ord$start
  mat_traj <- matList_ord$traj
  mat_hat <- matList_ord$hat
  mat_ref <- matList_ord$ref
  
  clustering <- list(
    start = hc_start,
    traj = list(
      ordered_by = "start",
      row_order = traj_order
    ),
    hat = list(
      ordered_by = "start",
      row_order = hat_order
    ),
    ref = list(
      ordered_by = "start",
      row_order = ref_order
    )
  )
  
  ###############################
  # COLUMN ANNOTATION (bottom) + ROW ANNOTATIONS (left)
  ###############################
  
  # Final metabolites to include
  finalSelectionOfMetabs <- colnames(mat_ref)
  
  # Extract D values
  result <- deconvoluteRes
  dstart <- result$dStart
  dHat   <- result$dHat
  dref   <- result$dRef
  
  myDstart <- dstart[finalSelectionOfMetabs]
  myDhat   <- dHat[finalSelectionOfMetabs]
  myDref   <- as.vector(dref)
  names(myDref) <- dimnames(dref)[[1]]
  myDref <- myDref[finalSelectionOfMetabs]
  names(myDref) <- finalSelectionOfMetabs
  
  # Symlog transform
  a <- 0.01
  symlog <- function(x) sign(x) * log10(1 + abs(x)/a)
  
  myDstart_t <- symlog(myDstart)
  myDhat_t   <- symlog(myDhat)
  myDref_t   <- symlog(myDref)
  
  # Check column alignment
  stopifnot(
    identical(colnames(mat_start), colnames(mat_hat)),
    identical(colnames(mat_start), colnames(mat_ref)),
    identical(colnames(mat_start), names(myDstart_t)),
    identical(colnames(mat_start), names(myDhat_t)),
    identical(colnames(mat_start), names(myDref_t))
  )
  
  # Define color function for column annotation
  breaks_vec <- c(-5000,-2000,-1000,-500,-100,-50,-10,-1,-0.1, 0, 0.1, 1, 10, 50, 100, 500, 1000, 2000, 5000)
  t_breaks <- symlog(breaks_vec)
  colorsFun <- colorRampPalette(c(
    "navy","blue","aquamarine","green","grey50","grey80","white",
    "white","white","yellow","gold","orange","violetred1","magenta","brown"
  ))
  color.palette <- colorsFun(n=length(breaks_vec))
  define_colFun <- colorRamp2(t_breaks, color.palette)
  
  # Calculate trajectory D values
  myDtraj <- myDhat - myDstart
  myDtraj_t <- symlog(myDtraj)
  
  # COLUMN ANNOTATION (bottom) — 4 stacked tracks
  column_ha_bottom <- columnAnnotation(
    Dstart = anno_simple(
      myDstart_t,
      col = define_colFun,
      which = "column",
      height = unit(1.4, "cm"),
      border = FALSE
    ),
    Dtraj = anno_simple(
      myDtraj_t,
      col = define_colFun,
      which = "column",
      height = unit(1.4, "cm"),
      border = FALSE
    ),
    Dhat = anno_simple(
      myDhat_t,
      col = define_colFun,
      which = "column",
      height = unit(1.4, "cm"),
      border = FALSE
    ),
    Dref = anno_simple(
      myDref_t,
      col = define_colFun,
      which = "column",
      height = unit(1.4, "cm"),
      border = FALSE
    ),
    annotation_name_side = "left",
    annotation_name_gp = gpar(fontsize = 10),
    show_legend = TRUE
  )
  
  ##############################
  # ROW ANNOTATIONS (left) — lateral barplots
  ##############################
  
  # Determine consistent scaling
  start_hat_xlim <- c(0, max(c(result$wStart, result$wHat), na.rm = TRUE))
  ref_xlim <- c(0, max(c(result$wStart, result$wHat, result$wRef), na.rm = TRUE))
  
  # Extract IDs for all conditions
  ids_start <- sub("_(hat|start|ref)$", "", rownames(mat_start))
  ids_hat <- sub("_(hat|start|ref)$", "", rownames(mat_hat))
  ids_ref <- sub("_(hat|start|ref)$", "", rownames(mat_ref))
  
  # Extract weight values
  wStart_vec_start <- result$wStart[ids_start]
  wHat_vec_start   <- result$wHat[ids_start]
  wRef_vec_start   <- result$wRef[ids_start]
  
  wHat_vec_hat   <- result$wHat[ids_hat]
  wStart_vec_hat <- result$wStart[ids_hat]
  wRef_vec_hat   <- result$wRef[ids_hat]
  
  wRef_vec <- result$wRef[ids_ref]
  wStart_vec_ref <- result$wStart[ids_ref]
  wHat_vec_ref <- result$wHat[ids_ref]
  
  # Replace NA with 0
  wStart_vec_start[is.na(wStart_vec_start)] <- 0
  wHat_vec_start[is.na(wHat_vec_start)] <- 0
  wRef_vec_start[is.na(wRef_vec_start)] <- 0
  
  wHat_vec_hat[is.na(wHat_vec_hat)] <- 0
  wStart_vec_hat[is.na(wStart_vec_hat)] <- 0
  wRef_vec_hat[is.na(wRef_vec_hat)] <- 0
  
  wRef_vec[is.na(wRef_vec)] <- 0
  wStart_vec_ref[is.na(wStart_vec_ref)] <- 0
  wHat_vec_ref[is.na(wHat_vec_ref)] <- 0
  
  # Calculate trajectory weights
  wTraj_vec_start <- wHat_vec_start - wStart_vec_start
  
  # ------------------------
  # START section annotation
  # ------------------------
  row_ha_start <- rowAnnotation(
    foo = anno_empty(border = TRUE, width = unit(0.5, "cm")),
    wStart = anno_barplot(
      wStart_vec_start, 
      which = "row",
      gp = gpar(fill = "black"),
      width = unit(1.5, "cm"), 
      border = FALSE,
      xlim = start_hat_xlim,
      axis_param = list(side = "bottom", labels_rot = 45, gp = gpar(fontsize = 6))
    ),
    wTraj = anno_barplot(
      wTraj_vec_start, 
      which = "row",
      gp = gpar(fill = "grey90"),
      width = unit(1.5, "cm"), 
      border = FALSE,
      xlim = start_hat_xlim,
      axis_param = list(side = "bottom", labels_rot = 45, gp = gpar(fontsize = 6))
    ),
    wHat = anno_barplot(
      wHat_vec_start, 
      which = "row",
      gp = gpar(fill = "grey90"),
      width = unit(1.5, "cm"), 
      border = FALSE,
      xlim = start_hat_xlim,
      axis_param = list(side = "bottom", labels_rot = 45, gp = gpar(fontsize = 6))
    ),
    wRef = anno_barplot(
      wRef_vec_start, 
      which = "row",
      gp = gpar(fill = "grey90"),
      width = unit(1.5, "cm"), 
      border = FALSE,
      xlim = ref_xlim,
      axis_param = list(side = "bottom", labels_rot = 45, gp = gpar(fontsize = 6))
    ),
    annotation_name_gp = gpar(fontsize = 9),
    annotation_name_side = "top",
    gap = unit(4, "mm")
  )
  
  # ------------------------
  # TRAJ section annotation
  # ------------------------
  row_ha_traj <- rowAnnotation(
    foo = anno_empty(border = TRUE, width = unit(0.5, "cm")),
    wStart = anno_barplot(
      wStart_vec_hat, 
      which = "row",
      gp = gpar(fill = "grey90"),
      width = unit(1.5, "cm"), 
      border = FALSE,
      xlim = start_hat_xlim,
      axis_param = list(side = "bottom", labels_rot = 45, gp = gpar(fontsize = 6))
    ),
    wTraj = anno_barplot(
      wTraj_vec_start, 
      which = "row",
      gp = gpar(fill = "black"),
      width = unit(1.5, "cm"), 
      border = FALSE,
      xlim = start_hat_xlim,
      axis_param = list(side = "bottom", labels_rot = 45, gp = gpar(fontsize = 6))
    ),
    wHat = anno_barplot(
      wHat_vec_hat, 
      which = "row",
      gp = gpar(fill = "grey90"),
      width = unit(1.5, "cm"), 
      border = FALSE,
      xlim = start_hat_xlim,
      axis_param = list(side = "bottom", labels_rot = 45, gp = gpar(fontsize = 6))
    ),
    wRef = anno_barplot(
      wRef_vec_hat, 
      which = "row",
      gp = gpar(fill = "grey90"),
      width = unit(1.5, "cm"), 
      border = FALSE,
      xlim = ref_xlim,
      axis_param = list(side = "bottom", labels_rot = 45, gp = gpar(fontsize = 6))
    ),
    annotation_name_gp = gpar(fontsize = 9),
    annotation_name_side = "top",
    gap = unit(4, "mm")
  )
  
  # ------------------------
  # HAT section annotation
  # ------------------------
  row_ha_hat <- rowAnnotation(
    foo = anno_empty(border = TRUE, width = unit(0.5, "cm")),
    wStart = anno_barplot(
      wStart_vec_hat, 
      which = "row",
      gp = gpar(fill = "grey90"),
      width = unit(1.5, "cm"), 
      border = FALSE,
      xlim = start_hat_xlim,
      axis_param = list(side = "bottom", labels_rot = 45, gp = gpar(fontsize = 6))
    ),
    wTraj = anno_barplot(
      wTraj_vec_start, 
      which = "row",
      gp = gpar(fill = "grey90"),
      width = unit(1.5, "cm"), 
      border = FALSE,
      xlim = start_hat_xlim,
      axis_param = list(side = "bottom", labels_rot = 45, gp = gpar(fontsize = 6))
    ),
    wHat = anno_barplot(
      wHat_vec_hat, 
      which = "row",
      gp = gpar(fill = "black"),
      width = unit(1.5, "cm"), 
      border = FALSE,
      xlim = start_hat_xlim,
      axis_param = list(side = "bottom", labels_rot = 45, gp = gpar(fontsize = 6))
    ),
    wRef = anno_barplot(
      wRef_vec_hat, 
      which = "row",
      gp = gpar(fill = "grey90"),
      width = unit(1.5, "cm"), 
      border = FALSE,
      xlim = ref_xlim,
      axis_param = list(side = "bottom", labels_rot = 45, gp = gpar(fontsize = 6))
    ),
    annotation_name_gp = gpar(fontsize = 9),
    annotation_name_side = "top",
    gap = unit(4, "mm")
  )
  
  # ------------------------
  # REF section annotation
  # ------------------------
  row_ha_ref <- rowAnnotation(
    foo = anno_empty(border = TRUE, width = unit(0.5, "cm")),
    wStart = anno_barplot(
      wStart_vec_ref, 
      which = "row",
      gp = gpar(fill = "grey90"),
      width = unit(1.5, "cm"),
      border = FALSE,
      xlim = start_hat_xlim,
      axis_param = list(side = "bottom", labels_rot = 45, gp = gpar(fontsize = 6))
    ),
    wTraj = anno_barplot(
      wTraj_vec_start, 
      which = "row",
      gp = gpar(fill = "grey90"),
      width = unit(1.5, "cm"), 
      border = FALSE,
      xlim = start_hat_xlim,
      axis_param = list(side = "bottom", labels_rot = 45, gp = gpar(fontsize = 6))
    ),
    wHat = anno_barplot(
      wHat_vec_ref, 
      which = "row",
      gp = gpar(fill = "grey90"),
      width = unit(1.5, "cm"),
      border = FALSE,
      xlim = start_hat_xlim,
      axis_param = list(side = "bottom", labels_rot = 45, gp = gpar(fontsize = 6))
    ),
    wRef = anno_barplot(
      wRef_vec, 
      which = "row",
      gp = gpar(fill = "black"),
      width = unit(1.5, "cm"),
      border = FALSE,
      xlim = ref_xlim,
      axis_param = list(side = "bottom", labels_rot = 45, gp = gpar(fontsize = 6))
    ),
    annotation_name_gp = gpar(fontsize = 9),
    annotation_name_side = "top",
    gap = unit(4, "mm")
  )
  
  # ------------------------
  # HEATMAPS with DENDROGRAMS
  # ------------------------
  
  ####### VISUALIZE METABOLITES with color code
  labelcolors.col <- rep("black", ncol(mat_start))
  names(labelcolors.col) <- colnames(mat_start)
  labelcolors.col[zoomInMetabs] <- "red"
  
  newBothLabelsChemicals <- paste(colnames(mat_start), 
                                  CHEMnamsKEGGCMPD[colnames(mat_start)], 
                                  sep = '_')
  colnames(mat_start) <- newBothLabelsChemicals
  colnames(mat_hat) <- newBothLabelsChemicals
  colnames(mat_ref) <- newBothLabelsChemicals
  colnames(mat_traj) <- newBothLabelsChemicals
  
  # Transform matrices
  t_mat_start <- symlog(mat_start)
  t_mat_hat <- symlog(mat_hat)
  t_mat_ref <- symlog(mat_ref)
  t_mat_traj <- symlog(mat_traj)
  
  #########################################################
  # CRITICAL FIX: Create subgroup colors BEFORE renaming
  #########################################################
  
  # Define color mapping for each subgroup
  subgroup_cols <- c(
    hat_shrd    = "darkolivegreen3",
    hat_spcfc   = "blue",
    hat_xtrs    = "orange",
    start_shrd  = "darkgreen",
    start_spcfc = "navy",
    ref_shrd    = "limegreen",
    ref_spcfc   = "violet",
    none        = "black"  # default for unassigned
  )
  
  # Create subgroup assignment using ORIGINAL rownames (e.g., "1130804_start")
  subgroup <- rep("none", nrow(mat_start))
  names(subgroup) <- rownames(mat_start)
  
  # Assign subgroups based on finalSelectionOfBactCategories
  subgroup[finalSelectionOfBactCategories$hatString_shrd]    <- "hat_shrd"
  subgroup[finalSelectionOfBactCategories$hatString_spcfc]  <- "hat_spcfc"
  subgroup[finalSelectionOfBactCategories$hatString_xtrs]   <- "hat_xtrs"
  subgroup[finalSelectionOfBactCategories$startString_shrd]  <- "start_shrd"
  subgroup[finalSelectionOfBactCategories$startString_spcfc] <- "start_spcfc"
  subgroup[finalSelectionOfBactCategories$refString_shrd]   <- "ref_shrd"
  subgroup[finalSelectionOfBactCategories$refString_spcfc]  <- "ref_spcfc"
  
  # Create color vector based on subgroup assignments
  row_label_colors_original <- subgroup_cols[subgroup]
  
  #########################################################
  # NOW prepare display rownames and update color mapping
  #########################################################
  
  # Prepare row labels for START
  mat_start2plot <- t_mat_start
  rownames(mat_start2plot) <- paste0(
    as.vector(newNAMS[stringr::str_split_fixed(rownames(mat_start2plot), "_", 2)[,1]]),
    "_", 
    stringr::str_split_fixed(rownames(mat_start2plot), "_", 2)[,2]
  )
  rowlabels_start <- rownames(mat_start2plot)
  
  # Prepare row labels for TRAJ
  mat_traj2plot <- t_mat_traj
  rownames(mat_traj2plot) <- paste0(
    as.vector(newNAMS[stringr::str_split_fixed(rownames(mat_traj2plot), "_", 2)[,1]]),
    "_", 
    stringr::str_split_fixed(rownames(mat_traj2plot), "_", 2)[,2]
  )
  rowlabels_traj <- rownames(mat_traj2plot)
  
  # Prepare row labels for HAT
  mat_hat2plot <- t_mat_hat
  rownames(mat_hat2plot) <- paste0(
    as.vector(newNAMS[stringr::str_split_fixed(rownames(mat_hat2plot), "_", 2)[,1]]),
    "_", 
    stringr::str_split_fixed(rownames(mat_hat2plot), "_", 2)[,2]
  )
  rowlabels_hat <- rownames(mat_hat2plot)
  
  # Prepare row labels for REF
  mat_ref2plot <- t_mat_ref
  rownames(mat_ref2plot) <- paste0(
    as.vector(newNAMS[stringr::str_split_fixed(rownames(mat_ref2plot), "_", 2)[,1]]),
    "_", 
    stringr::str_split_fixed(rownames(mat_ref2plot), "_", 2)[,2]
  )
  rowlabels_ref <- rownames(mat_ref2plot)
  
  #########################################################
  # CSV EXPORT - Export PRMT scores for later analysis
  #########################################################
  
  # Export to CSV ref
  t_mat_ref_csv_filename <- paste0(
    "LasagnaPlots2CSVfile_", 
    labelText, 
    "_PRMTscoresForRef.csv"
  )
  
  mat_ref2csv<-mat_ref2plot[start_order,]
  write.csv(mat_ref2csv, t_mat_ref_csv_filename, row.names = TRUE)
  cat("Exported REF PRMT scores to:", t_mat_ref_csv_filename, "\n")
  
  # Export to CSV hat
  t_mat_hat_csv_filename <- paste0(
    "LasagnaPlots2CSVfile_", 
    labelText, 
    "_PRMTscoresForHat.csv"
  )
  mat_hat2csv<-mat_hat2plot[start_order,]
  write.csv(mat_hat2csv, t_mat_hat_csv_filename, row.names = TRUE)
  cat("Exported HAT PRMT scores to:", t_mat_hat_csv_filename, "\n")
  
  # Export to CSV start
  
  t_mat_start_csv_filename <- paste0(
    "LasagnaPlots2CSVfile_", 
    labelText, 
    "_PRMTscoresForStart.csv"
  )
  mat_start2csv<-mat_start2plot[start_order,]
  write.csv(mat_start2csv, t_mat_start_csv_filename, row.names = TRUE)
  cat("Exported START PRMT scores to:", t_mat_start_csv_filename, "\n")
  
  # Export to CSV traj
  t_mat_traj_csv_filename <- paste0(
    "LasagnaPlots2CSVfile_", 
    labelText, 
    "_PRMTscoresForTraj.csv"
  )
  mat_traj2csv<-mat_traj2plot[start_order,]
  write.csv(mat_traj2csv, t_mat_traj_csv_filename, row.names = TRUE)
  cat("Exported TRAJ PRMT scores to:", t_mat_traj_csv_filename, "\n")
  
  #########################################################
  # CREATE HEATMAPS
  #########################################################
  
  # START heatmap - show dendrogram WITH LEGEND
  ht_start <- Heatmap(
    t_mat_start,
    name = "start",
    col = define_colFun,
    cluster_rows = hc_start,
    row_order = start_order,
    cluster_columns = FALSE,
    show_row_names = TRUE,
    row_names_side = "left",
    row_labels = rowlabels_start,
    row_names_gp = gpar(fontfamily = "sans", fontsize = 16, col = as.vector(row_label_colors_original)),
    column_names_gp = gpar(fontsize = 9.9, col = as.vector(labelcolors.col)),
    column_names_rot = 45,
    show_column_names = TRUE,
    left_annotation = row_ha_start,
    bottom_annotation = column_ha_bottom,
    show_heatmap_legend = TRUE,  # Changed to TRUE to show legend
    heatmap_legend_param = list(
      title = "PRMT Score",
      direction = "vertical",
      legend_width = unit(6, "cm"),
      legend_height = unit(12, "cm"),
      at = t_breaks,
      labels = as.character(breaks_vec),
      title_gp = gpar(fontsize = 12, fontface = "bold"),
      labels_gp = gpar(fontsize = 10)
    ),
    row_dend_width = unit(2, "cm"),
    cell_fun = function(j, i, x, y, w, h, fill) {
      grid.rect(x = x, y = y, width = w, height = h, gp = gpar(col = "grey70", lwd = 0.5))
    }
  )
  
  # TRAJ heatmap
  ht_traj <- Heatmap(
    t_mat_traj,
    name = "traj",
    col = define_colFun,
    cluster_rows = FALSE,
    row_order = traj_order,
    cluster_columns = FALSE,
    show_row_names = TRUE,
    row_names_side = "left",
    row_labels = rowlabels_traj,
    row_names_gp = gpar(fontfamily = "sans", fontsize = 16, col = as.vector(row_label_colors_original)),
    column_names_gp = gpar(fontsize = 9.9, col = as.vector(labelcolors.col)),
    column_names_rot = 45,
    show_column_names = TRUE,
    left_annotation = row_ha_traj,
    bottom_annotation = column_ha_bottom,
    show_heatmap_legend = FALSE,
    cell_fun = function(j, i, x, y, w, h, fill) {
      grid.rect(x = x, y = y, width = w, height = h, gp = gpar(col = "grey70", lwd = 0.5))
    }
  )
  
  # HAT heatmap
  ht_hat <- Heatmap(
    t_mat_hat,
    name = "hat",
    col = define_colFun,
    cluster_rows = FALSE,
    row_order = hat_order,
    cluster_columns = FALSE,
    show_row_names = TRUE,
    row_names_side = "left",
    row_labels = rowlabels_hat,
    row_names_gp = gpar(fontfamily = "sans", fontsize = 16, col = as.vector(row_label_colors_original)),
    column_names_gp = gpar(fontsize = 9.9, col = as.vector(labelcolors.col)),
    column_names_rot = 45,
    show_column_names = TRUE,
    left_annotation = row_ha_hat,
    bottom_annotation = column_ha_bottom,
    show_heatmap_legend = FALSE,
    cell_fun = function(j, i, x, y, w, h, fill) {
      grid.rect(x = x, y = y, width = w, height = h, gp = gpar(col = "grey70", lwd = 0.5))
    }
  )
  
  # REF heatmap
  ht_ref <- Heatmap(
    t_mat_ref,
    name = "ref",
    col = define_colFun,
    cluster_rows = FALSE,
    row_order = ref_order,
    cluster_columns = FALSE,
    show_row_names = TRUE,
    row_names_side = "left",
    row_labels = rowlabels_ref,
    row_names_gp = gpar(fontfamily = "sans", fontsize = 16, col = as.vector(row_label_colors_original)),
    column_names_gp = gpar(fontsize = 9.9, col = as.vector(labelcolors.col)),
    column_names_rot = 45,
    show_column_names = TRUE,
    left_annotation = row_ha_ref,
    bottom_annotation = column_ha_bottom,
    row_dend_width = unit(2, "cm"),
    cell_fun = function(j, i, x, y, w, h, fill) {
      grid.rect(x = x, y = y, width = w, height = h, gp = gpar(col = "grey70", lwd = 0.5))
    }
  )
  
  #########################################################
  # DRAW AND SAVE PDF - CRITICAL FIX HERE
  #########################################################
  
  # HORIZONTAL concatenation (side-by-side)
  ht_list <- ht_start + ht_traj + ht_hat + ht_ref
  
  fileName <- paste(labelText, "_NewLayout_Horizontal_F6Febr2026.pdf", sep = "")
  
  # CRITICAL: Open PDF device FIRST, THEN call grid.newpage()
  pdf(fileName, width = 52, height = 22)
  grid::grid.newpage()  # Called AFTER pdf() is open
  
  draw(
    ht_list,
    heatmap_legend_side = "right",
    annotation_legend_side = "right",
    ht_gap = unit(8, "mm"),
    padding = unit(c(2, 2, 10, 2), "mm")
  )
  
  # Add D value text overlays
  decorate_annotation("Dstart", {
    grid::grid.text(
      round(myDstart, 1),
      x = unit(seq_along(myDstart) - 0.25, "native"),
      y = unit(0.5, "npc"),
      rot = 45,
      gp = grid::gpar(fontsize = 6)
    )
  })
  
  decorate_annotation("Dtraj", {
    grid::grid.text(
      round(myDtraj, 1),
      x = unit(seq_along(myDtraj) - 0.25, "native"),
      y = unit(0.5, "npc"),
      rot = 45,
      gp = grid::gpar(fontsize = 6)
    )
  })
  
  decorate_annotation("Dhat", {
    grid::grid.text(
      round(myDhat, 1),
      x = unit(seq_along(myDhat) - 0.25, "native"),
      y = unit(0.5, "npc"),
      rot = 45,
      gp = grid::gpar(fontsize = 6)
    )
  })
  
  decorate_annotation("Dref", {
    grid::grid.text(
      round(myDref, 1),
      x = unit(seq_along(myDref) - 0.25, "native") + unit(0.9, "mm"),
      y = unit(0.5, "npc"),
      rot = 45,
      gp = grid::gpar(fontsize = 6)
    )
  })
  
  dev.off()
  cat("PDF saved to:", fileName, "\n")
  
  return(list(
    matrices = matList_ord,
    clustering = clustering,
    all_bacteria = all_bacteria
  ))
}
