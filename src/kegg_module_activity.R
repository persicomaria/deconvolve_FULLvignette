# KEGG module core: profile construction and module activity evaluation
# Generated from the current working functions without renaming them.


# ==============================================================================
# 7. KO & Bacteria Profiling
# ==============================================================================
# Build per-individual KO presence profiles and look up which bacteria
# contribute which KOs to a module.


#' Build a KO presence profile for an individual (e.g., one metagenome)
#'
#' Subsets a KO-by-species count matrix to bacteria that are listed as
#' present, then computes per-KO totals and an optional support table.
#'
#' @param ko_by_spe              A matrix (KOs x bacteria) of gene copy counts.
#' @param bacteria_present       Character vector of bacterial taxa that are present.
#' @param min_copies             Minimum copies for a KO to be counted as present.
#' @param build_support_table    If \code{TRUE}, include a per-KO bacteria table.
#' @param max_bacteria_per_ko    Cap on bacteria listed per KO in the support table.
#' @return                       A named list with \code{ko_present}, \code{ko_n_bacteria},
#'                               \code{support_mat}, and optionally \code{ko_support_table}.
build_individual_ko_profile <- function(ko_by_spe,
                                        bacteria_present,
                                        min_copies = 1,
                                        build_support_table = TRUE,
                                        max_bacteria_per_ko = Inf) {
  if (is.null(rownames(ko_by_spe)) || is.null(colnames(ko_by_spe))) {
    stop("ko_by_spe must have rownames = KOs and colnames = bacteria")
  }
  
  bac <- intersect(unique(bacteria_present), colnames(ko_by_spe))
  
  if (!length(bac)) {
    return(list(
      ko_present = integer(0),
      ko_n_bacteria = integer(0),
      support_mat = matrix(0, nrow = 0, ncol = 0),
      ko_support_table = NULL
    ))
  }
  
  mat <- as.matrix(ko_by_spe[, bac, drop = FALSE])
  storage.mode(mat) <- "numeric"
  
  present_mat <- mat >= min_copies
  ko_n_bacteria <- rowSums(present_mat, na.rm = TRUE)
  ko_total <- rowSums(mat, na.rm = TRUE)
  
  keep <- ko_n_bacteria > 0
  
  ko_total <- ko_total[keep]
  ko_n_bacteria <- ko_n_bacteria[keep]
  mat <- mat[keep, , drop = FALSE]
  
  profile <- list(
    ko_present = ko_total,
    ko_n_bacteria = ko_n_bacteria,
    support_mat = mat
  )
  
  if (build_support_table) {
    ko_ids <- names(ko_total)
    
    ko_support_table <- data.frame(
      KO = ko_ids,
      KO_in_table = TRUE,
      n_bacteria_with_KO = as.integer(ko_n_bacteria),
      copies_total = as.integer(ko_total),
      stringsAsFactors = FALSE
    )
    
    ko_support_table$bacteria <- vapply(ko_ids, function(ko) {
      v <- mat[ko, , drop = TRUE]
      v <- as.numeric(v)
      names(v) <- colnames(mat)
      v <- v[!is.na(v) & v > 0]
      if (!length(v)) return("")
      v <- v[order(-v, names(v))]
      if (is.finite(max_bacteria_per_ko) && length(v) > max_bacteria_per_ko) {
        v <- v[seq_len(max_bacteria_per_ko)]
      }
      paste(names(v), collapse = ", ")
    }, character(1))
    
    profile$ko_support_table <- ko_support_table
  } else {
    profile$ko_support_table <- NULL
  }
  
  profile
}



#' Evaluate module activity using the topology-specific route/cycle engine
#'
#' Dispatches module evaluation according to \code{route_engine_class}.
#'
#' @param mc                 Single module cache entry.
#' @param ko_list            Character vector of present KO IDs.
#' @param module_topology_df Output of \code{classify_all_modules_topology()}.
#' @return                   Named list with module activity diagnostics.
evaluate_module_engine <- function(mc,
                                      ko_list,
                                      module_topology_df) {
  if (is.null(mc) || is.null(mc$module_id)) {
    stop("evaluate_module_engine() expects one valid module cache entry")
  }
  
  topo_row <- module_topology_df[module_topology_df$module_id == mc$module_id, , drop = FALSE]
  if (!nrow(topo_row)) {
    stop("Module ID not found in module_topology_df: ", mc$module_id)
  }
  
  route_engine_class <- topo_row$route_engine_class[1]
  
  if (identical(route_engine_class, "routes_terminal_acyclic")) {
    return(evaluate_terminal_acyclic_module(
      mc = mc,
      ko_list = ko_list
    ))
  }
  
  if (identical(route_engine_class, "cycles_pure_cycle") ||
      identical(route_engine_class, "cycles_cycle_like_hybrid")) {
    return(evaluate_cycle_module(
      mc = mc,
      ko_list = ko_list
    ))
  }
  
  if (identical(route_engine_class, "fallback_no_terminal")) {
    stop(
      "route_engine_class 'fallback_no_terminal' requires the legacy fallback engine, " ,
      "which is not included in this reduced core."
    )
  }
  
  if (identical(route_engine_class, "routes_terminal_cycle_hybrid_productive")) {
    return(evaluate_terminal_cycle_hybrid_productive(
      mc = mc,
      ko_list = ko_list
    ))
  }
  
  stop("Unsupported route_engine_class: ", route_engine_class)
}


evaluate_all_modules_for_individual_basic <- function(profile,
                                                      module_cache,
                                                      module_topology_df) {
  ko_set <- names(profile$ko_present)
  if (is.null(ko_set)) ko_set <- character(0)
  
  res <- lapply(module_cache, function(mc) {
    if (is.null(mc)) return(NULL)
    
    evaluate_module_engine(
      mc = mc,
      ko_list = ko_set,
      module_topology_df = module_topology_df
    )
  })
  
  summary_list <- lapply(seq_along(module_cache), function(i) {
    mc <- module_cache[[i]]
    x  <- res[[i]]
    
    if (is.null(mc) || is.null(x)) return(NULL)
    
    module_kos <- mc$module_kos
    present_kos <- intersect(module_kos, ko_set)
    missing_kos <- setdiff(module_kos, ko_set)
    
    data.frame(
      module_id = x$module_id,
      module_name = x$module_name,
      
      is_active = x$is_active,
      is_fully_active = x$is_fully_active %||% NA,
      
      n_KOs_present = x$n_KOs_present,
      n_KOs_total = x$n_KOs_total,
      fraction_KOs_present = x$fraction_KOs_present,
      
      n_reactions_executed = x$n_reactions_executed,
      n_reactions_total = x$n_reactions_total,
      fraction_reactions_executed = x$fraction_reactions_executed,
      
      has_structural_terminal = x$has_structural_terminal,
      has_reaction_cycle = x$has_reaction_cycle,
      activity_rule_used = x$activity_rule_used,
      failure_due_to = x$failure_due_to,
      
      n_terminal_outputs_reached = length(x$terminal_outputs),
      terminal_outputs = if (length(x$terminal_outputs)) {
        paste(x$terminal_outputs, collapse = ",")
      } else {
        ""
      },
      
      n_branches_total = x$n_branches_total %||% NA_integer_,
      n_branches_active = x$n_branches_active %||% NA_integer_,
      fraction_branches_active = x$fraction_branches_active %||% NA_real_,
      
      n_paths_total = x$n_paths_total,
      n_paths_runnable = x$n_paths_runnable,
      fraction_paths_runnable = x$fraction_paths_runnable,
      
      n_cycles_total = x$n_cycles_total,
      n_cycles_active = x$n_cycles_active,
      fraction_cycles_active = x$fraction_cycles_active,
      
      module_KOs = paste(module_kos, collapse = ","),
      present_KOs = paste(present_kos, collapse = ","),
      missing_KOs = paste(missing_kos, collapse = ","),
      n_missing_KOs = length(missing_kos),
      
      stringsAsFactors = FALSE
    )
  })
  
  summary_list <- summary_list[!vapply(summary_list, is.null, logical(1))]
  
  if (!length(summary_list)) {
    return(list(
      summary = data.frame(),
      module_results = res
    ))
  }
  
  summary <- do.call(rbind, summary_list)
  
  summary <- summary[order(
    -summary$is_active,
    -summary$is_fully_active,
    -summary$fraction_branches_active,
    -summary$fraction_paths_runnable,
    -summary$fraction_cycles_active,
    -summary$fraction_reactions_executed,
    -summary$fraction_KOs_present,
    na.last = TRUE
  ), , drop = FALSE]
  
  rownames(summary) <- NULL
  
  list(
    summary = summary,
    module_results = res
  )
}
