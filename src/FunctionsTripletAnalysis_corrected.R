# Corrected version of FunctionsTripletAnalysis.R
#
# Corrections applied:
#   1. triplet_module_analysis() now includes pair_id in its output.
#   2. summarise_triplet() uses the correct trajectory label
#      gained_only_in_reconstructed.
#   3. summarise_triplet() prints gain_rec instead of an undefined gained_rec.
#   4. activity counts use na.rm = TRUE.
#   5. plot_heatmap_triplet() avoids creating filenames ending in .pdf.pdf.

### functions for triplet module analysis,including visualization inlcuding multiple triplets analysis ###

triplet_module_analysis <- function(pair_id,
                                    start_module_df,
                                    rec_module_df,
                                    ref_module_df) {
  # pair_id           : e.g. "hea15_pat9"
  # *_module_df     :  data frames - of outputs from
  #                     evaluate_all_modules_for_individual_basic/fast/etc.
  #                     Each element must contain module_id and is_active.
  #
  # Returns one row per module present in at least one of the three evaluation
  # tables. Activity is taken ONLY from is_active, not from KO coverage percent.
  
  message(sprintf("\n=== Triplet analysis: %s ===", pair_id))
  
  message(sprintf("  Active  — start: %d | reconstructed: %d | reference: %d",
                  sum(start_module_df$is_active, na.rm = TRUE),
                  sum(rec_module_df$is_active,     na.rm = TRUE),
                  sum(ref_module_df$is_active,     na.rm = TRUE)))
  
  # Merge by module_id only; metadata are then coalesced from start/rec/ref.
  merged <- dplyr::full_join(start_module_df[,c("module_id","module_name","is_active")], 
                             rec_module_df[,c("module_id","module_name","is_active")], 
                             by = c("module_id","module_name"), suffix = c("_start", "_rec")) |>
    dplyr::full_join(ref_module_df[,c("module_id","is_active")], by = "module_id")
  
  merged <- merged |>
    dplyr::rename(is_active_ref = is_active) |>
    dplyr::mutate(pair_id = pair_id, .before = 1)
  
  # Describes the transition: start -> reconstructed -> reference
  trajectory_levels <- c(
    "lost_only_in_reconstructed",
    "active_all",
    "healthy_specific_stable",
    "gained_toward_ref",
    "gained_only_in_reconstructed",
    "lost_toward_ref",
    "ref_exclusive",
    "inactive_all",
    "other"
  )
  
  merged$trajectory <- with(merged, dplyr::case_when(
    is_active_start & !is_active_rec &  is_active_ref ~ "lost_only_in_reconstructed",
    is_active_start &  is_active_rec &  is_active_ref ~ "active_all",
    is_active_start &  is_active_rec & !is_active_ref ~ "healthy_specific_stable",
    !is_active_start &  is_active_rec &  is_active_ref ~ "gained_toward_ref",
    !is_active_start &  is_active_rec & !is_active_ref ~ "gained_only_in_reconstructed",
    is_active_start & !is_active_rec & !is_active_ref ~  "lost_toward_ref",
    !is_active_start & !is_active_rec &  is_active_ref ~ "ref_exclusive",
    !is_active_start & !is_active_rec & !is_active_ref ~ "inactive_all",
    TRUE ~ "other"
  ))
  
  merged$trajectory <- factor(
    merged$trajectory,
    levels = trajectory_levels
  )

  return(merged)
}


summarise_triplet <- function(triplet_df, verbose=TRUE) {
  # Quick summary of module counts per trajectory class.
  # Uses active_* flags derived from is_active.
  
  traj_counts <- sort(table(triplet_df$trajectory), decreasing = TRUE)
  
  gained <- triplet_df[triplet_df$trajectory == "gained_toward_ref",
                       c("module_id","module_name")]
  gain_rec <- triplet_df[triplet_df$trajectory == "gained_only_in_reconstructed",
                         c("module_id","module_name")]
  lost_rec <- triplet_df[triplet_df$trajectory == "lost_only_in_reconstructed",
                         c("module_id","module_name")]
  lost <- triplet_df[triplet_df$trajectory == "lost_toward_ref",
                     c("module_id","module_name")]
  
  if (verbose)
  {
  cat("\n── Module trajectory summary ──────────────────────────────\n")
  cat(sprintf("  Pair: %s\n", unique(triplet_df$pair_id)))
  cat(sprintf("  Active in START:     %d\n", sum(triplet_df$is_active_start, na.rm = TRUE)))
  cat(sprintf("  Active in RECONSTRUCTED: %d\n", sum(triplet_df$is_active_rec, na.rm = TRUE)))
  cat(sprintf("  Active in REFERENCE: %d\n", sum(triplet_df$is_active_ref, na.rm = TRUE)))
  cat("\n  Trajectory class breakdown:\n")
  print(traj_counts)
  
  cat("\n── Modules GAINED toward reference (start✗, rec✓, ref✓) ──\n")
 
  print(gained)
  
  cat("\n── Modules LOST toward reference (start✓, rec✗, ref✗) ──────\n")

  print(lost)
  
  
  cat("\n── Modules LOST in trajectory (start✓, rec✗, ref✓────\n")

  print(lost_rec)
  
  cat("\n── Modules GAINED in trajectory (start✗, rec✓, ref✗───\n")

  print(gain_rec)
  }
  invisible(list(gained = gained, lost = lost, lost_rec = lost_rec, gain_rec = gain_rec, trajectory_table = traj_counts))
}


plot_heatmap_triplet <- function(triplet_df, path_to_plot, name_to_plot) {
  
  library(dplyr)
  library(ComplexHeatmap)
  library(grid)
  library(stringr)
  
  hm_df <- triplet_df |>
    filter(trajectory != "inactive_all") |>
    arrange(trajectory, module_id)
  
  mat <- hm_df |>
    select(is_active_start, is_active_rec, is_active_ref) |>
    as.matrix()
  
  mode(mat) <- "numeric"
  
  colnames(mat) <- c("Start", "Reconstructed", "Reference")
  rownames(mat) <- hm_df$module_id
  
  left_annot <- rowAnnotation(
    `Module ID` = anno_text(
      hm_df$module_id,
      just = "left",
      gp = gpar(fontsize = 8)
    ),
    `Module name` = anno_text(
      hm_df$module_name,
      just = "left",
      gp = gpar(fontsize = 7)
    ),
    annotation_width = unit.c(
      unit(2, "cm"),
      unit(18, "cm")
    ),
    show_annotation_name = TRUE,
    annotation_name_gp = gpar(fontsize = 9, fontface = "bold")
  )
  
  ht <- Heatmap(
    mat,
    name = "Activity",
    col = c("0" = "white", "1" = "red"),
    cluster_rows = FALSE,
    cluster_row_slices = FALSE,
    cluster_columns = FALSE,
    row_split = hm_df$trajectory,
    row_title_rot = 0,
    show_row_names = FALSE,
    rect_gp = gpar(col = "grey60", lwd = 0.5),
    left_annotation = left_annot,
    width = unit(1.5, "cm"),
    border = "black",
    heatmap_legend_param = list(
      title = "Active",
      at = c(0, 1),
      labels = c("No", "Yes")
    )
  )
  
  if (!dir.exists(path_to_plot)) {
    dir.create(path_to_plot, recursive = TRUE)
  }
  
  plot_file <- if (grepl("\\.pdf$", name_to_plot, ignore.case = TRUE)) {
    name_to_plot
  } else {
    paste0(name_to_plot, ".pdf")
  }
  
  pdf(
    file = file.path(path_to_plot, plot_file),
    height = 21,
    width = 14
  )
  
  on.exit(dev.off(), add = TRUE)
  
  ht <- draw(ht)
  
  num_splits <- nlevels(droplevels(hm_df$trajectory))
  
  for (i in seq_len(num_splits)) {
    
    decorate_annotation("Module ID", slice = i, {
      grid.rect(gp = gpar(col = "grey50", fill = NA, lwd = 1.5))
    })
    
    decorate_annotation("Module name", slice = i, {
      grid.rect(gp = gpar(col = "grey50", fill = NA, lwd = 1.5))
    })
    
    decorate_heatmap_body("Activity", slice = i, {
      grid.rect(gp = gpar(col = "grey50", fill = NA, lwd = 1.5))
    })
  }
}


plot_alluvial_triplets<-function(triplet_df)
{
library(dplyr)
library(ggplot2)
library(ggalluvial)

alluvial_df <- triplet_df |>
  filter(trajectory != "inactive_all") |>
  mutate(
    Start = ifelse(is_active_start, "active", "inactive"),
    Reconstructed = ifelse(is_active_rec, "active", "inactive"),
    Reference = ifelse(is_active_ref, "active", "inactive")
  ) |>
  count(Start, Reconstructed, Reference, trajectory, .drop = FALSE)

ggplot(
  alluvial_df,
  aes(axis1 = Start, axis2 = Reconstructed, axis3 = Reference, y = n)
) +
  geom_alluvium(aes(fill = trajectory), width = 1/12, alpha = 0.8) +
  geom_stratum(width = 1/12, fill = "grey90", color = "grey40") +
  geom_text(stat = "stratum", aes(label = after_stat(stratum))) +
  scale_x_discrete(limits = c("Start", "Reconstructed", "Reference")) +
  theme_bw() +
  labs(x = NULL, y = "Number of modules")
}


## summarizing multiple triplets - build_triplet_cohort_df ##

combine_triplets <- function(triplet_list) {
  
  out <- dplyr::bind_rows(triplet_list, .id = "pair_id_from_list")
  
  if ("pair_id" %in% colnames(out)) {
    out <- out |>
      dplyr::mutate(
        pair_id = dplyr::coalesce(.data$pair_id, .data$pair_id_from_list)
      ) |>
      dplyr::select(-pair_id_from_list)
  } else {
    out <- out |>
      dplyr::rename(pair_id = pair_id_from_list)
  }
  
  out
}

### summary by module function ###
#------------------------------------------------------------------------------
# Summarize module trajectories across a cohort of triplets
#
# This function aggregates the results of triplet_module_analysis() across
# multiple healthy–reconstructed–reference triplets.
#
# For each KEGG module, it computes:
#   - prevalence of module activity in the Start, Reconstructed and Reference
#     profiles,
#   - counts of all trajectory classes,
#   - summary scores describing activation/deactivation behaviour,
#   - recovery metrics measuring how successfully the deconvolution recovered
#     the expected module activity,
#   - simple prevalence differences between profiles.
#
# Input:
#   triplet_cohort_df
#       Combined data frame obtained from combine_triplets(), where each row
#       corresponds to one module in one triplet.
#
# Output:
#   One row per KEGG module containing prevalence statistics, trajectory
#   frequencies and recovery scores.

#------------------------------------------------------------------------------
# Module-level summary metrics
#
# The output statistics are organized into four groups:
#
# 1. Activity prevalence
#    Describes how frequently the module is active in each profile.
#
#       prev_start
#       prev_rec
#       prev_ref
#
# 2. Trajectory frequencies
#    Counts of individual trajectory classes across the cohort.
#
#       n_active_all
#       n_lost_only_in_reconstructed
#       n_gained_toward_ref
#       ...
#
# 3. Transition scores
#    Overall tendency of the module to become activated or deactivated.
#
#       score_gained
#       score_lost
#       net_score
#
# 4. Deconvolution performance metrics
#    Measures how well the reconstructed profile reproduces the expected biological
#    transition towards the reference profile.
#
#       recovery_gain
#       recovery_loss
#       delta_rec_start
#       delta_ref_start
#       delta_rec_ref
#------------------------------------------------------------------------------
#------------------------------------------------------------------------------
summarise_triplets_by_module <- function(triplet_cohort_df) {
  
  ## Preserve the original ordering of trajectory categories
  trajectory_levels <- levels(triplet_cohort_df$trajectory)
  
  ##---------------------------------------------------------------------------
  ## Calculate activity prevalence for each module
  ##
  ## n_active_*  : number of triplets in which the module is active
  ## prev_*      : prevalence (proportion of triplets with active module)
  ##---------------------------------------------------------------------------
  
  triplet_cohort_df |>
    dplyr::group_by(module_id, module_name) |>
    dplyr::summarise(
      n_triplets = dplyr::n_distinct(pair_id),
      
      n_active_start = sum(is_active_start, na.rm = TRUE),
      n_active_rec   = sum(is_active_rec,   na.rm = TRUE),
      n_active_ref   = sum(is_active_ref,   na.rm = TRUE),
      
      prev_start = n_active_start / n_triplets,
      prev_rec   = n_active_rec   / n_triplets,
      prev_ref   = n_active_ref   / n_triplets,
      
      .groups = "drop"
    ) |>
    
    ##---------------------------------------------------------------------------
  ## Count how many triplets fall into each trajectory class
  ##
  ## Creates columns such as:
  ##   n_active_all
  ##   n_gained_toward_ref
  ##   n_ref_exclusive
  ##   ...
  ##---------------------------------------------------------------------------
  
  dplyr::left_join(
    triplet_cohort_df |>
      dplyr::count(module_id, trajectory, name = "n") |>
      tidyr::complete(
        module_id,
        trajectory = trajectory_levels,
        fill = list(n = 0)
      ) |>
      tidyr::pivot_wider(
        names_from = trajectory,
        values_from = n,
        names_prefix = "n_"
      ),
    by = "module_id"
  ) |>
    
    ##---------------------------------------------------------------------------
  ## Compute summary metrics
  ##---------------------------------------------------------------------------
  
  dplyr::mutate(
    
    ## Fraction of triplets where the module became active
    score_gained = (
      dplyr::coalesce(n_gained_toward_ref, 0L) +
        dplyr::coalesce(n_gained_only_in_reconstructed, 0L)
    ) / n_triplets,
    
    ## Fraction of triplets where the module became inactive
    score_lost = (
      dplyr::coalesce(n_lost_toward_ref, 0L) +
        dplyr::coalesce(n_lost_only_in_reconstructed, 0L)
    ) / n_triplets,
    
    ## Net tendency towards activation (+) or deactivation (-)
    net_score = score_gained - score_lost,
    
    ##-------------------------------------------------------
    ## Recovery metrics
    ##-------------------------------------------------------
    
    ## Among modules that should have been activated
    ## (inactive in Start, active in Reference),
    ## proportion successfully activated in Reconstructed
    recovery_gain = dplyr::if_else(
      dplyr::coalesce(n_gained_toward_ref, 0L) +
        dplyr::coalesce(n_ref_exclusive, 0L) > 0,
      dplyr::coalesce(n_gained_toward_ref, 0L) /
        (
          dplyr::coalesce(n_gained_toward_ref, 0L) +
            dplyr::coalesce(n_ref_exclusive, 0L)
        ),
      NA_real_
    ),
    
    ## Among modules that should have been deactivated
    ## (active in Start, inactive in Reference),
    ## proportion successfully deactivated in Reconstructed
    recovery_loss = dplyr::if_else(
      dplyr::coalesce(n_lost_toward_ref, 0L) +
        dplyr::coalesce(n_healthy_specific_stable, 0L) > 0,
      dplyr::coalesce(n_lost_toward_ref, 0L) /
        (
          dplyr::coalesce(n_lost_toward_ref, 0L) +
            dplyr::coalesce(n_healthy_specific_stable, 0L)
        ),
      NA_real_
    ),
    
    ##-------------------------------------------------------
    ## Differences in activity prevalence
    ##-------------------------------------------------------
    
    ## Change introduced by deconvolution
    delta_rec_start = prev_rec - prev_start,
    
    ## Biological difference between Start and Reference
    delta_ref_start = prev_ref - prev_start,
    
    ## Remaining discrepancy between Reconstructed and Reference
    delta_rec_ref   = prev_rec - prev_ref
  )
}


### visualizations ###

plot_trajectory_counts <- function(triplet_cohort_df) {
  
  triplet_cohort_df |>
    dplyr::count(trajectory, .drop = FALSE) |>
    ggplot2::ggplot(ggplot2::aes(x = trajectory, y = n)) +
    ggplot2::geom_col() +
    ggplot2::coord_flip() +
    ggplot2::theme_bw() +
    ggplot2::labs(
      x = NULL,
      y = "Number of module-triplet observations",
      title = "Trajectory class distribution across all triplets"
    )
}



plot_recovery_scatter <- function(module_summary) {
  
  module_summary |>
    ggplot2::ggplot(
      ggplot2::aes(
        x = recovery_gain,
        y = recovery_loss
      )
    ) +
    ggplot2::geom_point(alpha = 0.7) +
    ggplot2::theme_bw() +
    ggplot2::labs(
      x = "Recovery of gained activity",
      y = "Recovery of lost activity",
      title = "Module-level deconvolution recovery"
    )
}



plot_trajectory_heatmap <- function(triplet_cohort_df,
                                    top_modules = NULL,
                                    cluster_rows = TRUE,
                                    cluster_columns = TRUE) {
  
  library(dplyr)
  library(tidyr)
  library(ComplexHeatmap)
  library(grid)
  
  
  
  trajectory_cols <- c(
    "active_all"                = "lightyellow",
    "lost_only_in_reconstructed"    = "lightblue",
    "healthy_specific_stable"   = "lightgreen",
    "gained_toward_ref"         = "red3",
    "gained_only_in_reconstructed"  = "#F5C4B3",
    "lost_toward_ref"           = "blue",
    "ref_exclusive"             = "violet",
    "other"                     = "#BDBDBD"
  )
  
  df <- triplet_cohort_df |>
    dplyr::filter(
      trajectory != "inactive_all",
      is.null(top_modules) | module_id %in% top_modules
    ) |>
    dplyr::mutate(
      trajectory = as.character(trajectory)
    )
  
  module_info <- df |>
    dplyr::distinct(module_id, module_name)
  
  traj_mat <- df |>
    dplyr::select(module_id, pair_id, trajectory) |>
    tidyr::pivot_wider(
      names_from = pair_id,
      values_from = trajectory
    ) |>
    tibble::column_to_rownames("module_id") |>
    as.matrix()
  
  ## Remove empty rows/columns after filtering
  traj_mat <- traj_mat[rowSums(!is.na(traj_mat)) > 0, , drop = FALSE]
  traj_mat <- traj_mat[, colSums(!is.na(traj_mat)) > 0, drop = FALSE]
  
  if (nrow(traj_mat) == 0 || ncol(traj_mat) == 0) {
    stop("No non-inactive trajectories available for plotting.")
  }
  
  ## Numeric matrix only for clustering
  traj_levels <- names(trajectory_cols)
  
  traj_num <- matrix(
    match(traj_mat, traj_levels),
    nrow = nrow(traj_mat),
    dimnames = dimnames(traj_mat)
  )
  
  ## NA means that the module was inactive_all in that triplet
  ## We keep it white in the plot, but set it to 0 for clustering.
  traj_num_for_clustering <- traj_num
  traj_num_for_clustering[is.na(traj_num_for_clustering)] <- 0
  
  row_clust <- if (cluster_rows && nrow(traj_num_for_clustering) > 1) {
    stats::hclust(
      stats::dist(traj_num_for_clustering),
      method = "complete"
    )
  } else {
    FALSE
  }
  
  col_clust <- if (cluster_columns && ncol(traj_num_for_clustering) > 1) {
    stats::hclust(
      stats::dist(t(traj_num_for_clustering)),
      method = "complete"
    )
  } else {
    FALSE
  }
  
  used_classes <- unique(as.vector(traj_mat))
  used_classes <- used_classes[!is.na(used_classes)]
  used_classes <- traj_levels[traj_levels %in% used_classes]
  
  trajectory_cols_used <- trajectory_cols[used_classes]
  
  left_annot <- rowAnnotation(
    `Module ID` = anno_text(
      rownames(traj_mat),
      just = "left",
      gp = gpar(fontsize = 8)
    ),
    
    `Module name` = anno_text(
      module_info$module_name[
        match(rownames(traj_mat), module_info$module_id)
      ],
      just = "left",
      gp = gpar(fontsize = 7)
    ),
    
    annotation_width = unit.c(
      unit(2, "cm"),
      unit(18, "cm")
    ),
    
    show_annotation_name = TRUE,
    annotation_name_gp = gpar(fontsize = 9, fontface = "bold")
  )
  
  ht <- ComplexHeatmap::Heatmap(
    traj_mat,
    name = "Trajectory",
    col = trajectory_cols_used,
    cluster_rows = row_clust,
    cluster_columns = col_clust,
    show_row_names = TRUE,
    show_column_names = TRUE,
    row_names_gp = grid::gpar(fontsize = 7),
    column_names_gp = grid::gpar(fontsize = 7),
    rect_gp = grid::gpar(col = "white", lwd = 0.5),
    na_col = "white",
    heatmap_legend_param = list(
      title = "Trajectory",
      at = names(trajectory_cols_used),
      labels = names(trajectory_cols_used)
    ), 
    left_annotation = left_annot
  )
  
  ComplexHeatmap::draw(ht)
}


### MC Nemar's test ###

test_reference_recovery_mcnemar <- function(module_summary) {
  
  module_summary |>
    dplyr::mutate(
      ## Gain direction:
      ## Start inactive, Reference active
      ## success = Reconstructed became active
      gain_success = dplyr::coalesce(n_gained_toward_ref, 0L),
      gain_failure = dplyr::coalesce(n_ref_exclusive, 0L),
      gain_total   = gain_success + gain_failure,
      
      gain_recovery = dplyr::if_else(
        gain_total > 0,
        gain_success / gain_total,
        NA_real_
      ),
      
      gain_p = purrr::map2_dbl(
        gain_success,
        gain_total,
        ~ if (.y > 0) {
          stats::binom.test(.x, .y, p = 0.5, alternative = "greater")$p.value
        } else {
          NA_real_
        }
      ),
      
      ## Loss direction:
      ## Start active, Reference inactive
      ## success = Reconstructed became inactive
      loss_success = dplyr::coalesce(n_lost_toward_ref, 0L),
      loss_failure = dplyr::coalesce(n_healthy_specific_stable, 0L),
      loss_total   = loss_success + loss_failure,
      
      loss_recovery = dplyr::if_else(
        loss_total > 0,
        loss_success / loss_total,
        NA_real_
      ),
      
      loss_p = purrr::map2_dbl(
        loss_success,
        loss_total,
        ~ if (.y > 0) {
          stats::binom.test(.x, .y, p = 0.5, alternative = "greater")$p.value
        } else {
          NA_real_
        }
      ),
      
      gain_q = p.adjust(gain_p, method = "BH"),
      loss_q = p.adjust(loss_p, method = "BH")
    )
}


build_glmm_recovery_df <- function(triplet_cohort_res,
                                   pred_err_matrix,
                                   recovery_type = c("gain", "loss")) {
  
  recovery_type <- match.arg(recovery_type)
  
  df <- purrr::map_dfr(
    names(triplet_cohort_res),
    function(hea_id) {
      triplet_cohort_res[[hea_id]]$triple_cohort_df
    }
  ) |>
    dplyr::mutate(
      healthy_id = sub("_pat\\d+$", "", pair_id),
      reference_id = sub("^hea\\d+_", "", pair_id),
      trajectory = as.character(trajectory)
    )
  
  pair_errors <- expand.grid(
    healthy_id = rownames(pred_err_matrix),
    reference_id = colnames(pred_err_matrix),
    stringsAsFactors = FALSE
  ) |>
    dplyr::mutate(
      pred_error = pred_err_matrix[cbind(healthy_id, reference_id)]
    )
  
  df <- df |>
    dplyr::left_join(pair_errors, by = c("healthy_id", "reference_id"))
  
  if (recovery_type == "gain") {
    
    model_df <- df |>
      dplyr::filter(
        !is_active_start,
        is_active_ref
      ) |>
      dplyr::mutate(
        success = trajectory == "gained_toward_ref"
      )
    
  } else {
    
    model_df <- df |>
      dplyr::filter(
        is_active_start,
        !is_active_ref
      ) |>
      dplyr::mutate(
        success = trajectory == "lost_toward_ref"
      )
  }
  
  model_df |>
    dplyr::filter(!is.na(pred_error), is.finite(pred_error)) |>
    dplyr::mutate(
      success = as.integer(success),
      pred_error_z = as.numeric(scale(pred_error)),
      module_id = factor(module_id),
      healthy_id = factor(healthy_id),
      reference_id = factor(reference_id)
    )
}

# ==============================================================================
# Reaction-level interpretation of a KEGG module triplet
# ==============================================================================


.format_ko_bacteria_support <- function(kos,
                                        profile,
                                        max_bacteria_per_ko = 5) {
  kos <- unique(kos)
  
  if (!length(kos) || is.null(profile)) {
    return("")
  }
  
  tab <- get_ko_bacteria_support(
    ko_subset = kos,
    profile = profile,
    max_bacteria_per_ko = max_bacteria_per_ko
  )
  
  if (!nrow(tab)) {
    return("")
  }
  
  paste(
    paste0(
      tab$KO,
      ": ",
      ifelse(
        nzchar(tab$bacteria),
        tab$bacteria,
        "-"
      )
    ),
    collapse = "; "
  )
}


.standardise_reaction_table <- function(result,
                                        reaction_ids,
                                        suffix) {
  reaction_table <- result$reaction_table
  
  if (is.null(reaction_table) || !nrow(reaction_table)) {
    reaction_table <- data.frame(
      reaction = reaction_ids,
      active_by_KO = FALSE,
      executed_local = FALSE,
      on_complete_route = FALSE,
      blocked_reason = NA_character_,
      stringsAsFactors = FALSE
    )
  }
  
  if (!"reaction" %in% names(reaction_table)) {
    stop(
      "reaction_table must contain a 'reaction' column."
    )
  }
  
  required_columns <- c(
    "active_by_KO",
    "executed_local",
    "on_complete_route",
    "blocked_reason"
  )
  
  for (column_name in required_columns) {
    if (!column_name %in% names(reaction_table)) {
      reaction_table[[column_name]] <-
        if (column_name == "blocked_reason") {
          NA_character_
        } else {
          NA
        }
    }
  }
  
  out <- merge(
    data.frame(
      reaction = reaction_ids,
      stringsAsFactors = FALSE
    ),
    reaction_table[
      ,
      c("reaction", required_columns),
      drop = FALSE
    ],
    by = "reaction",
    all.x = TRUE,
    sort = FALSE
  )
  
  names(out)[names(out) != "reaction"] <- paste0(
    names(out)[names(out) != "reaction"],
    "_",
    suffix
  )
  
  out
}


.get_reaction_ko_changes <- function(alternatives,
                                     ko_before,
                                     ko_after) {
  if (is.null(alternatives) || !length(alternatives)) {
    return(
      list(
        enabled_before = NA,
        enabled_after = NA,
        gained_relevant = character(0),
        lost_relevant = character(0),
        enabling_gained = character(0),
        additional_gained = character(0),
        enabling_lost = character(0),
        additional_lost = character(0)
      )
    )
  }
  
  alternatives <- lapply(
    alternatives,
    function(x) unique(as.character(x))
  )
  
  satisfied_before <- vapply(
    alternatives,
    function(required_kos) {
      all(required_kos %in% ko_before)
    },
    logical(1)
  )
  
  satisfied_after <- vapply(
    alternatives,
    function(required_kos) {
      all(required_kos %in% ko_after)
    },
    logical(1)
  )
  
  enabled_before <- any(satisfied_before)
  enabled_after <- any(satisfied_after)
  
  all_reaction_kos <- sort(
    unique(
      unlist(alternatives)
    )
  )
  
  gained_relevant <- sort(
    intersect(
      all_reaction_kos,
      setdiff(ko_after, ko_before)
    )
  )
  
  lost_relevant <- sort(
    intersect(
      all_reaction_kos,
      setdiff(ko_before, ko_after)
    )
  )
  
  newly_satisfied_alternatives <- alternatives[
    !satisfied_before & satisfied_after
  ]
  
  newly_lost_alternatives <- alternatives[
    satisfied_before & !satisfied_after
  ]
  
  gained_in_newly_satisfied <- sort(
    intersect(
      unique(
        unlist(newly_satisfied_alternatives)
      ),
      gained_relevant
    )
  )
  
  lost_in_newly_lost <- sort(
    intersect(
      unique(
        unlist(newly_lost_alternatives)
      ),
      lost_relevant
    )
  )
  
  if (!enabled_before && enabled_after) {
    enabling_gained <- gained_in_newly_satisfied
    additional_gained <- setdiff(
      gained_relevant,
      enabling_gained
    )
  } else {
    enabling_gained <- character(0)
    additional_gained <- gained_relevant
  }
  
  if (enabled_before && !enabled_after) {
    enabling_lost <- lost_in_newly_lost
    additional_lost <- setdiff(
      lost_relevant,
      enabling_lost
    )
  } else {
    enabling_lost <- character(0)
    additional_lost <- lost_relevant
  }
  
  list(
    enabled_before = enabled_before,
    enabled_after = enabled_after,
    
    gained_relevant = gained_relevant,
    lost_relevant = lost_relevant,
    
    enabling_gained = sort(
      unique(enabling_gained)
    ),
    
    additional_gained = sort(
      unique(additional_gained)
    ),
    
    enabling_lost = sort(
      unique(enabling_lost)
    ),
    
    additional_lost = sort(
      unique(additional_lost)
    )
  )
}


build_module_transition_table <- function(
    mc,
    start_result,
    reconstructed_result,
    reference_result,
    start_profile,
    reconstructed_profile,
    reference_profile,
    max_bacteria_per_ko = 5,
    changed_only = TRUE) {
  
  if (
    is.null(mc) ||
    is.null(mc$rxn_ids) ||
    !length(mc$rxn_ids)
  ) {
    stop(
      "mc must be a valid module cache entry with reaction IDs."
    )
  }
  
  reaction_ids <- mc$rxn_ids
  
  start_table <- .standardise_reaction_table(
    result = start_result,
    reaction_ids = reaction_ids,
    suffix = "start"
  )
  
  reconstructed_table <- .standardise_reaction_table(
    result = reconstructed_result,
    reaction_ids = reaction_ids,
    suffix = "reconstructed"
  )
  
  reference_table <- .standardise_reaction_table(
    result = reference_result,
    reaction_ids = reaction_ids,
    suffix = "reference"
  )
  
  comparison <- Reduce(
    function(x, y) {
      merge(
        x,
        y,
        by = "reaction",
        all = TRUE,
        sort = FALSE
      )
    },
    list(
      start_table,
      reconstructed_table,
      reference_table
    )
  )
  
  comparison <- comparison[
    match(
      reaction_ids,
      comparison$reaction
    ),
    ,
    drop = FALSE
  ]
  
  ko_start <- names(
    start_profile$ko_present
  )
  
  ko_reconstructed <- names(
    reconstructed_profile$ko_present
  )
  
  ko_reference <- names(
    reference_profile$ko_present
  )
  
  if (is.null(ko_start)) {
    ko_start <- character(0)
  }
  
  if (is.null(ko_reconstructed)) {
    ko_reconstructed <- character(0)
  }
  
  if (is.null(ko_reference)) {
    ko_reference <- character(0)
  }
  
  reaction_dependency_graph <-
    build_reaction_dependency_graph(
      mc$parsed
    )
  
  ko_changes <- lapply(
    reaction_ids,
    function(reaction_id) {
      .get_reaction_ko_changes(
        alternatives = mc$rid2alts[[reaction_id]],
        ko_before = ko_start,
        ko_after = ko_reconstructed
      )
    }
  )
  
  names(ko_changes) <- reaction_ids
  
  reactions_with_enabling_gain <- reaction_ids[
    vapply(
      ko_changes,
      function(x) {
        length(
          x$enabling_gained
        ) > 0
      },
      logical(1)
    )
  ]
  
  reactions_with_enabling_loss <- reaction_ids[
    vapply(
      ko_changes,
      function(x) {
        length(
          x$enabling_lost
        ) > 0
      },
      logical(1)
    )
  ]
  
  get_upstream_causes <- function(
    reaction_id,
    candidate_reactions) {
    
    if (
      !reaction_id %in%
      igraph::V(
        reaction_dependency_graph
      )$name ||
      !length(candidate_reactions)
    ) {
      return(character(0))
    }
    
    ancestor_vertices <-
      igraph::subcomponent(
        reaction_dependency_graph,
        v = reaction_id,
        mode = "in"
      )
    
    ancestor_reactions <-
      igraph::V(
        reaction_dependency_graph
      )$name[
        ancestor_vertices
      ]
    
    sort(
      intersect(
        setdiff(
          ancestor_reactions,
          reaction_id
        ),
        candidate_reactions
      )
    )
  }
  
  interpretation_rows <- lapply(
    seq_along(reaction_ids),
    function(i) {
      
      reaction_id <- reaction_ids[i]
      ko_change <- ko_changes[[reaction_id]]
      
      start_ko_enabled <-
        isTRUE(
          comparison$active_by_KO_start[i]
        )
      
      reconstructed_ko_enabled <-
        isTRUE(
          comparison$active_by_KO_reconstructed[i]
        )
      
      reference_ko_enabled <-
        isTRUE(
          comparison$active_by_KO_reference[i]
        )
      
      start_complete_route <-
        isTRUE(
          comparison$on_complete_route_start[i]
        )
      
      reconstructed_complete_route <-
        isTRUE(
          comparison$on_complete_route_reconstructed[i]
        )
      
      reference_complete_route <-
        isTRUE(
          comparison$on_complete_route_reference[i]
        )
      
      ko_status_change <- dplyr::case_when(
        !start_ko_enabled &&
          reconstructed_ko_enabled ~
          "disabled_to_enabled",
        
        start_ko_enabled &&
          !reconstructed_ko_enabled ~
          "enabled_to_disabled",
        
        start_ko_enabled &&
          reconstructed_ko_enabled ~
          "remained_enabled",
        
        TRUE ~
          "remained_disabled"
      )
      
      route_status_change <- dplyr::case_when(
        !start_complete_route &&
          reconstructed_complete_route ~
          "entered_complete_route",
        
        start_complete_route &&
          !reconstructed_complete_route ~
          "left_complete_route",
        
        start_complete_route &&
          reconstructed_complete_route ~
          "remained_on_complete_route",
        
        TRUE ~
          "remained_off_complete_route"
      )
      
      upstream_gain_reactions <-
        if (
          !start_complete_route &&
          reconstructed_complete_route
        ) {
          get_upstream_causes(
            reaction_id,
            reactions_with_enabling_gain
          )
        } else {
          character(0)
        }
      
      upstream_loss_reactions <-
        if (
          start_complete_route &&
          !reconstructed_complete_route
        ) {
          get_upstream_causes(
            reaction_id,
            reactions_with_enabling_loss
          )
        } else {
          character(0)
        }
      
      interpretation_parts <- character(0)
      
      if (
        length(
          ko_change$enabling_gained
        )
      ) {
        interpretation_parts <- c(
          interpretation_parts,
          paste0(
            "The reaction changed from KO-disabled to KO-enabled following gain of ",
            paste(
              ko_change$enabling_gained,
              collapse = ", "
            ),
            "."
          )
        )
      }
      
      if (
        length(
          ko_change$additional_gained
        )
      ) {
        interpretation_parts <- c(
          interpretation_parts,
          paste0(
            "The reaction was already KO-enabled, but Reconstructed gained additional KO support: ",
            paste(
              ko_change$additional_gained,
              collapse = ", "
            ),
            "."
          )
        )
      }
      
      if (
        length(
          ko_change$enabling_lost
        )
      ) {
        interpretation_parts <- c(
          interpretation_parts,
          paste0(
            "The reaction changed from KO-enabled to KO-disabled following loss of ",
            paste(
              ko_change$enabling_lost,
              collapse = ", "
            ),
            "."
          )
        )
      }
      
      if (
        length(
          ko_change$additional_lost
        )
      ) {
        interpretation_parts <- c(
          interpretation_parts,
          paste0(
            "The reaction remained KO-enabled, but lost additional KO support: ",
            paste(
              ko_change$additional_lost,
              collapse = ", "
            ),
            "."
          )
        )
      }
      
      if (
        route_status_change ==
        "entered_complete_route"
      ) {
        if (
          length(
            upstream_gain_reactions
          )
        ) {
          interpretation_parts <- c(
            interpretation_parts,
            paste0(
              "The reaction entered a complete route downstream of reaction(s) directly enabled by KO gain: ",
              paste(
                upstream_gain_reactions,
                collapse = ", "
              ),
              "."
            )
          )
        } else {
          interpretation_parts <- c(
            interpretation_parts,
            "The reaction entered a complete route following upstream changes."
          )
        }
      }
      
      if (
        route_status_change ==
        "left_complete_route"
      ) {
        if (
          length(
            upstream_loss_reactions
          )
        ) {
          interpretation_parts <- c(
            interpretation_parts,
            paste0(
              "The reaction left the complete route downstream of reaction(s) directly disabled by KO loss: ",
              paste(
                upstream_loss_reactions,
                collapse = ", "
              ),
              "."
            )
          )
        } else {
          interpretation_parts <- c(
            interpretation_parts,
            "The reaction left the complete route following upstream changes."
          )
        }
      }
      
      if (!length(interpretation_parts)) {
        interpretation_parts <-
          "No relevant change between Start and Reconstructed"
      }
      
      data.frame(
        module_id = mc$module_id,
        module_name = mc$module_name,
        reaction = reaction_id,
        
        ko_status_start =
          ifelse(
            start_ko_enabled,
            "enabled",
            "disabled"
          ),
        
        ko_status_reconstructed =
          ifelse(
            reconstructed_ko_enabled,
            "enabled",
            "disabled"
          ),
        
        ko_status_reference =
          ifelse(
            reference_ko_enabled,
            "enabled",
            "disabled"
          ),
        
        route_status_start =
          ifelse(
            start_complete_route,
            "on_complete_route",
            "off_complete_route"
          ),
        
        route_status_reconstructed =
          ifelse(
            reconstructed_complete_route,
            "on_complete_route",
            "off_complete_route"
          ),
        
        route_status_reference =
          ifelse(
            reference_complete_route,
            "on_complete_route",
            "off_complete_route"
          ),
        
        ko_status_change =
          ko_status_change,
        
        route_status_change =
          route_status_change,
        
        enabling_gained_KOs =
          paste(
            ko_change$enabling_gained,
            collapse = ", "
          ),
        
        additional_gained_KOs =
          paste(
            ko_change$additional_gained,
            collapse = ", "
          ),
        
        enabling_lost_KOs =
          paste(
            ko_change$enabling_lost,
            collapse = ", "
          ),
        
        additional_lost_KOs =
          paste(
            ko_change$additional_lost,
            collapse = ", "
          ),
        
        bacteria_supporting_enabling_gains =
          .format_ko_bacteria_support(
            kos =
              ko_change$enabling_gained,
            profile =
              reconstructed_profile,
            max_bacteria_per_ko =
              max_bacteria_per_ko
          ),
        
        bacteria_supporting_additional_gains =
          .format_ko_bacteria_support(
            kos =
              ko_change$additional_gained,
            profile =
              reconstructed_profile,
            max_bacteria_per_ko =
              max_bacteria_per_ko
          ),
        
        bacteria_supporting_enabling_losses =
          .format_ko_bacteria_support(
            kos =
              ko_change$enabling_lost,
            profile =
              start_profile,
            max_bacteria_per_ko =
              max_bacteria_per_ko
          ),
        
        bacteria_supporting_additional_losses =
          .format_ko_bacteria_support(
            kos =
              ko_change$additional_lost,
            profile =
              start_profile,
            max_bacteria_per_ko =
              max_bacteria_per_ko
          ),
        
        upstream_enabling_gain_reactions =
          paste(
            upstream_gain_reactions,
            collapse = ", "
          ),
        
        upstream_enabling_loss_reactions =
          paste(
            upstream_loss_reactions,
            collapse = ", "
          ),
        
        interpretation = paste(
          interpretation_parts,
          collapse = " "
        ),
        
        stringsAsFactors = FALSE
      )
    }
  )
  
  out <- do.call(
    rbind,
    interpretation_rows
  )
  
  if (isTRUE(changed_only)) {
    keep <- !(
      out$ko_status_change %in%
        c(
          "remained_enabled",
          "remained_disabled"
        ) &
        out$route_status_change %in%
        c(
          "remained_on_complete_route",
          "remained_off_complete_route"
        ) &
        out$enabling_gained_KOs == "" &
        out$additional_gained_KOs == "" &
        out$enabling_lost_KOs == "" &
        out$additional_lost_KOs == ""
    )
    
    out <- out[
      keep,
      ,
      drop = FALSE
    ]
  }
  
  rownames(out) <- NULL
  
  out
}