# KEGG module core: route, cycle and hybrid engines
# Generated from the current working functions without renaming them.


#' Build a compound -> producer reactions map from parsed reactions
#'
#' @param parsed  Named list of parsed reactions (rid -> substrates/products).
#' @return        Named list: compound ID -> character vector of producer reaction IDs.
build_compound_producer_map <- function(parsed) {
  producers <- list()
  
  for (rid in names(parsed)) {
    cp <- parsed[[rid]]
    if (is.null(cp)) next
    for (p in unique(cp$products)) {
      producers[[p]] <- unique(c(producers[[p]], rid))
    }
  }
  
  producers
}




#' Build a canonical key for a route
#'
#' @param terminal_compound  Target terminal compound ID.
#' @param reaction_ids       Character vector of reaction IDs in the route.
#' @return                   Single character string uniquely identifying the route.
make_route_key <- function(terminal_compound, reaction_ids) {
  paste0(
    terminal_compound,
    "::",
    paste(sort(unique(reaction_ids)), collapse = ",")
  )
}




#' Deduplicate a list of routes by terminal compound and reaction set
#'
#' @param routes  List of route objects.
#' @return        Deduplicated list of route objects.
deduplicate_routes <- function(routes) {
  if (is.null(routes) || !length(routes)) return(list())
  
  keys <- vapply(routes, function(x) x$route_key, character(1))
  routes[!duplicated(keys)]
}




#' Normalize route objects by sorting and uniquifying reaction IDs
#'
#' @param routes  List of route objects.
#' @return        List of normalized route objects.
normalize_routes <- function(routes) {
  if (is.null(routes) || !length(routes)) return(list())
  
  lapply(routes, function(x) {
    x$reaction_ids <- sort(unique(x$reaction_ids))
    x$route_key <- make_route_key(x$terminal_compound, x$reaction_ids)
    x
  })
}



#' Enumerate minimal routes for a terminal acyclic module
#'
#' A route is defined as a minimal set of reactions sufficient to produce one
#' true terminal compound from the inferred seed compounds. Required upstream
#' branches are combined within the same route; alternative producers generate
#' distinct routes.
#'
#' @param mc  Single module cache entry classified as terminal_acyclic.
#' @return    Named list with elements:
#'   \describe{
#'     \item{routes}{List of route objects.}
#'     \item{true_terminal_compounds}{Character vector of target compounds.}
#'     \item{seed_compounds}{Character vector of seed compounds.}
#'   }
enumerate_routes_terminal_acyclic <- function(mc) {
  if (is.null(mc) || is.null(mc$parsed)) {
    stop("enumerate_routes_terminal_acyclic() expects one valid module cache entry")
  }
  
  parsed <- mc$parsed
  producers <- build_compound_producer_map(parsed)
  seed_compounds <- unique(c(
    mc$seed_info$seed_compounds %||% character(0),
    mc$seed_info$structural_inputs %||% character(0)
  ))
  true_terminal_compounds <- detect_true_terminal_compounds(parsed)
  
  build_routes_for_compound <- function(compound, visited_compounds = character(0)) {
    if (compound %in% seed_compounds) {
      return(list(character(0)))
    }
    
    if (compound %in% visited_compounds) {
      return(list())
    }
    
    producer_rids <- producers[[compound]]
    if (is.null(producer_rids) || !length(producer_rids)) {
      return(list())
    }
    
    out_routes <- list()
    
    for (rid in producer_rids) {
      cp <- parsed[[rid]]
      if (is.null(cp)) next
      
      subs <- unique(cp$substrates)
      
      sub_route_sets <- vector("list", length(subs))
      ok <- TRUE
      
      for (j in seq_along(subs)) {
        s <- subs[j]
        sr <- build_routes_for_compound(
          compound = s,
          visited_compounds = c(visited_compounds, compound)
        )
        if (!length(sr)) {
          ok <- FALSE
          break
        }
        sub_route_sets[[j]] <- sr
      }
      
      if (!ok) next
      
      if (!length(subs)) {
        out_routes[[length(out_routes) + 1L]] <- rid
        next
      }
      
      idx_grid <- expand.grid(
        lapply(sub_route_sets, seq_along),
        KEEP.OUT.ATTRS = FALSE,
        stringsAsFactors = FALSE
      )
      
      for (k in seq_len(nrow(idx_grid))) {
        rs <- rid
        for (j in seq_along(sub_route_sets)) {
          rs <- c(rs, sub_route_sets[[j]][[idx_grid[k, j]]])
        }
        out_routes[[length(out_routes) + 1L]] <- sort(unique(rs))
      }
    }
    
    if (!length(out_routes)) return(list())
    
    keys <- vapply(out_routes, function(x) paste(sort(unique(x)), collapse = ","), character(1))
    out_routes[!duplicated(keys)]
  }
  
  routes <- list()
  
  for (term in true_terminal_compounds) {
    rr <- build_routes_for_compound(term)
    if (!length(rr)) next
    
    for (reaction_ids in rr) {
      routes[[length(routes) + 1L]] <- list(
        terminal_compound = term,
        reaction_ids = sort(unique(reaction_ids)),
        route_key = make_route_key(term, reaction_ids),
        route_type = "terminal_acyclic"
      )
    }
  }
  
  routes <- normalize_routes(routes)
  routes <- deduplicate_routes(routes)
  
  list(
    routes = routes,
    true_terminal_compounds = true_terminal_compounds,
    seed_compounds = seed_compounds
  )
}




#' Compute a canonical string key for a reaction cycle (rotation-invariant)
#'
#' @param cyc  Character vector of reaction IDs forming one cycle.
#' @return     A single string that is identical for all rotations of the cycle.
canonical_cycle_key <- function(cyc) {
  n <- length(cyc)
  rots <- vapply(seq_len(n), function(i) {
    paste(c(cyc[i:n], cyc[seq_len(i - 1)]), collapse = "->")
  }, character(1))
  min(rots)
}




#' Enumerate all distinct minimal cycles in the reaction dependency graph
#'
#' Uses DFS from every reaction vertex to find all simple cycles. Cycles
#' are deduplicated via a canonical rotation key.
#'
#' @param parsed      Named list of compound lists.
#' @param max_cycles  Maximum number of cycles to return (safety cap).
#' @return            A list of character vectors, each being one cycle
#'                    (ordered sequence of reaction IDs).
enumerate_reaction_cycle_variants <- function(parsed, max_cycles = 50000) {
  g_rx <- build_reaction_dependency_graph(parsed)
  rxn_ids <- igraph::V(g_rx)$name
  
  if (!length(rxn_ids)) return(list())
  
  cycles <- list()
  seen <- character(0)
  n_found <- 0L
  
  dfs_cycle <- function(start, current, path, visited) {
    nbrs <- igraph::neighbors(g_rx, current, mode = "out")$name
    
    for (nx in nbrs) {
      if (nx == start && length(path) >= 2) {
        cyc <- c(path)
        key <- canonical_cycle_key(cyc)
        if (!(key %in% seen)) {
          seen <<- c(seen, key)
          n_found <<- n_found + 1L
          cycles[[n_found]] <<- cyc
          if (n_found >= max_cycles) return(TRUE)
        }
      } else if (!(nx %in% visited)) {
        stop_now <- dfs_cycle(start, nx, c(path, nx), c(visited, nx))
        if (isTRUE(stop_now)) return(TRUE)
      }
    }
    FALSE
  }
  
  for (st in rxn_ids) {
    if (n_found >= max_cycles) break
    dfs_cycle(st, st, c(st), c(st))
  }
  
  cycles
}




#' Evaluate whether one cycle variant is active under a KO set
#'
#' A cycle variant is active if all reactions in the cycle have at least one
#' satisfied KO alternative.
#'
#' @param cycle_variant Character vector of reaction IDs forming one cycle variant.
#' @param rid2alts      Named list of KO alternatives per reaction.
#' @param ko_set        Character vector of present KO IDs.
#' @return              Named list with activity status and KO diagnostics.
is_cycle_variant_active <- function(cycle_variant,
                                       rid2alts,
                                       ko_set) {
  ko_set <- unique(trimws(ko_set))
  rids <- sort(unique(cycle_variant))
  
  active_by_ko <- setNames(logical(length(rids)), rids)
  ko_status <- setNames(rep("OK", length(rids)), rids)
  
  for (rid in rids) {
    alts <- rid2alts[[rid]]
    
    if (is.null(alts) || !length(alts)) {
      active_by_ko[rid] <- FALSE
      ko_status[rid] <- "KO_rule_unmapped"
    } else {
      ok <- any(vapply(alts, function(req) all(req %in% ko_set), logical(1)))
      active_by_ko[rid] <- ok
      if (!ok) ko_status[rid] <- "KO_missing"
    }
  }
  
  if (any(ko_status == "KO_rule_unmapped")) {
    failure_due_to <- "KO_rule_unmapped"
  } else if (!all(active_by_ko)) {
    failure_due_to <- "KO_missing"
  } else {
    failure_due_to <- "none"
  }
  
  list(
    is_active = all(active_by_ko),
    failure_due_to = failure_due_to,
    active_by_ko = active_by_ko,
    ko_status = ko_status
  )
}




#' Evaluate a pure cycle or cycle-like hybrid module
#'
#' Evaluates all pre-enumerated cycle variants in a module cache entry.
#' A cyclic module is considered active if at least one cycle variant is
#' fully KO-enabled.
#'
#' @param mc      Single module cache entry.
#' @param ko_list Character vector of present KO IDs.
#' @return        Named list compatible with route-based module evaluation output.
evaluate_cycle_module <- function(mc, ko_list) {
  if (is.null(mc$rxn_ids) || is.null(mc$rid2alts)) {
    stop("evaluate_cycle_module() expects one valid module cache entry")
  }
  
  ko_list <- unique(trimws(ko_list))
  
  rxn_ids <- mc$rxn_ids
  rid2alts <- mc$rid2alts
  module_kos <- mc$module_kos
  cycle_variants <- mc$cycle_variants
  if (is.null(cycle_variants)) cycle_variants <- list()
  
  # --------------------------------------------------------------------------
  # Reaction-level KO activity across the whole module
  # --------------------------------------------------------------------------
  active_rxn <- vapply(rxn_ids, function(rid) {
    alts <- rid2alts[[rid]]
    if (is.null(alts) || !length(alts)) return(FALSE)
    any(vapply(alts, function(req) all(req %in% ko_list), logical(1)))
  }, logical(1))
  names(active_rxn) <- rxn_ids
  
  blocked_reason <- rep(NA_character_, length(rxn_ids))
  names(blocked_reason) <- rxn_ids
  
  for (rid in rxn_ids) {
    if (active_rxn[rid]) next
    
    alts <- rid2alts[[rid]]
    if (is.null(alts) || !length(alts)) {
      blocked_reason[rid] <- "KO_rule_unmapped"
    } else {
      blocked_reason[rid] <- "KO_missing"
    }
  }
  
  # --------------------------------------------------------------------------
  # Cycle variant activity
  # --------------------------------------------------------------------------
  cycle_eval <- lapply(cycle_variants, function(cyc) {
    is_cycle_variant_active(
      cycle_variant = cyc,
      rid2alts = rid2alts,
      ko_set = ko_list
    )
  })
  
  cycle_ok <- vapply(cycle_eval, function(x) isTRUE(x$is_active), logical(1))
  
  n_cycles_total <- length(cycle_variants)
  n_cycles_active <- sum(cycle_ok)
  fraction_cycles_active <- if (n_cycles_total > 0) {
    n_cycles_active / n_cycles_total
  } else {
    NA_real_
  }
  
  active_cycles <- cycle_variants[cycle_ok]
  
  on_complete_route <- setNames(rep(FALSE, length(rxn_ids)), rxn_ids)
  if (length(active_cycles)) {
    for (cyc in active_cycles) {
      on_complete_route[unique(cyc)] <- TRUE
    }
  }
  
  is_active <- n_cycles_active > 0
  
  if (is_active) {
    failure_due_to <- "none"
  } else if (!length(cycle_variants)) {
    failure_due_to <- "no_cycle_variant"
  } else {
    cycle_failures <- vapply(cycle_eval, function(x) x$failure_due_to, character(1))
    
    if (any(cycle_failures == "KO_missing")) {
      failure_due_to <- "KO_missing"
    } else if (any(cycle_failures == "KO_rule_unmapped")) {
      failure_due_to <- "KO_rule_unmapped"
    } else {
      failure_due_to <- "no_active_cycle_variant"
    }
  }
  
  reaction_table <- data.frame(
    reaction = rxn_ids,
    active_by_KO = active_rxn,
    executed_local = active_rxn,
    on_complete_route = on_complete_route,
    blocked_reason = blocked_reason,
    stringsAsFactors = FALSE
  )
  
  n_kos_total <- length(module_kos)
  n_kos_present <- sum(module_kos %in% ko_list)
  fraction_kos_present <- if (n_kos_total > 0) n_kos_present / n_kos_total else NA_real_
  
  n_reactions_total <- length(rxn_ids)
  n_reactions_executed <- sum(active_rxn)
  fraction_reactions_executed <- if (n_reactions_total > 0) {
    n_reactions_executed / n_reactions_total
  } else {
    NA_real_
  }
  
  list(
    module_id = mc$module_id,
    module_name = mc$module_name,
    
    is_active = is_active,
    activity_rule_used = "any_active_cycle_variant",
    failure_due_to = failure_due_to,
    
    has_structural_terminal = mc$has_structural_terminal,
    has_reaction_cycle = mc$has_reaction_cycle,
    
    seed_compounds = unique(c(
      mc$seed_info$seed_compounds %||% character(0),
      mc$seed_info$structural_inputs %||% character(0)
    )),
    structural_inputs = mc$seed_info$structural_inputs,
    terminal_compounds = character(0),
    terminal_outputs = character(0),
    
    n_KOs_present = n_kos_present,
    n_KOs_total = n_kos_total,
    fraction_KOs_present = fraction_kos_present,
    
    n_reactions_executed = n_reactions_executed,
    n_reactions_total = n_reactions_total,
    fraction_reactions_executed = fraction_reactions_executed,
    
    n_paths_total = NA_integer_,
    n_paths_runnable = NA_integer_,
    fraction_paths_runnable = NA_real_,
    
    n_cycles_total = n_cycles_total,
    n_cycles_active = n_cycles_active,
    fraction_cycles_active = fraction_cycles_active,
    
    reaction_table = reaction_table,
    
    cycle_variants = cycle_variants,
    cycle_evaluation = cycle_eval,
    cycle_is_active = cycle_ok
  )
}




#' Build local output-centric branches for a terminal acyclic module
#'
#' Output branches are defined by the full product set of terminal-producing
#' reactions. A terminal-producing reaction is any reaction that produces at least
#' one true terminal compound.
#'
#' Each branch is evaluated as a local segment ending in its terminal-producing
#' reaction. The backward search stops at:
#' \itemize{
#'   \item module seed compounds,
#'   \item products of other terminal-producing reactions.
#' }
#'
#' This makes repeated release modules, elongation modules, terminal coproducts,
#' and parallel terminal branches use the same branch logic.
#'
#' @param mc Single terminal acyclic module cache entry.
#' @return   Named list with output branches and branch-specific route variants.
build_output_branches <- function(mc) {
  if (is.null(mc) || is.null(mc$parsed)) {
    stop("build_output_branches() expects one valid module cache entry")
  }
  
  parsed <- mc$parsed
  
  module_seeds <- unique(c(
    mc$seed_info$seed_compounds %||% character(0),
    mc$seed_info$structural_inputs %||% character(0)
  ))
  
  true_terminals <- mc$true_terminal_compounds %||%
    detect_true_terminal_compounds(parsed)
  
  if (!length(true_terminals)) {
    return(list(
      branches = list(),
      routes = list(),
      n_branches = 0L,
      terminal_reactions = character(0),
      terminal_reaction_table = data.frame()
    ))
  }
  
  producers <- build_compound_producer_map(parsed)
  
  terminal_reactions <- names(parsed)[vapply(parsed, function(cp) {
    !is.null(cp) && length(intersect(unique(cp$products), true_terminals)) > 0
  }, logical(1))]
  
  if (!length(terminal_reactions)) {
    return(list(
      branches = list(),
      routes = list(),
      n_branches = 0L,
      terminal_reactions = character(0),
      terminal_reaction_table = data.frame()
    ))
  }
  
  terminal_rx_df <- do.call(rbind, lapply(terminal_reactions, function(rid) {
    products <- sort(unique(parsed[[rid]]$products))
    
    data.frame(
      terminal_reaction = rid,
      output_set_key = paste(products, collapse = ","),
      output_compounds = paste(products, collapse = ","),
      stringsAsFactors = FALSE
    )
  }))
  
  build_routes_for_compound_local <- function(compound,
                                              boundary_reactions,
                                              visited = character(0)) {
    if (compound %in% module_seeds) {
      return(list(character(0)))
    }
    
    boundary_products <- unique(unlist(lapply(boundary_reactions, function(rid) {
      parsed[[rid]]$products
    })))
    
    if (compound %in% boundary_products) {
      return(list(character(0)))
    }
    
    if (compound %in% visited) {
      return(list())
    }
    
    producer_rids <- producers[[compound]]
    
    if (is.null(producer_rids) || !length(producer_rids)) {
      return(list())
    }
    
    producer_rids <- setdiff(producer_rids, boundary_reactions)
    
    if (!length(producer_rids)) {
      return(list(character(0)))
    }
    
    out <- list()
    
    for (rid in producer_rids) {
      cp <- parsed[[rid]]
      if (is.null(cp)) next
      
      subs <- unique(cp$substrates)
      
      sub_routes <- lapply(subs, function(s) {
        build_routes_for_compound_local(
          compound = s,
          boundary_reactions = boundary_reactions,
          visited = c(visited, compound)
        )
      })
      
      if (any(vapply(sub_routes, length, integer(1)) == 0)) next
      
      grid <- expand.grid(
        lapply(sub_routes, seq_along),
        KEEP.OUT.ATTRS = FALSE,
        stringsAsFactors = FALSE
      )
      
      for (i in seq_len(nrow(grid))) {
        rs <- rid
        
        for (j in seq_along(sub_routes)) {
          rs <- c(rs, sub_routes[[j]][[grid[i, j]]])
        }
        
        out[[length(out) + 1L]] <- sort(unique(rs))
      }
    }
    
    if (!length(out)) return(list())
    
    keys <- vapply(out, function(x) paste(sort(unique(x)), collapse = ","), character(1))
    out[!duplicated(keys)]
  }
  
  build_routes_for_terminal_reaction_local <- function(final_rid) {
    cp <- parsed[[final_rid]]
    if (is.null(cp)) return(list())
    
    boundary_reactions <- setdiff(terminal_reactions, final_rid)
    
    subs <- unique(cp$substrates)
    
    sub_routes <- lapply(subs, function(s) {
      build_routes_for_compound_local(
        compound = s,
        boundary_reactions = boundary_reactions
      )
    })
    
    if (any(vapply(sub_routes, length, integer(1)) == 0)) {
      return(list())
    }
    
    grid <- expand.grid(
      lapply(sub_routes, seq_along),
      KEEP.OUT.ATTRS = FALSE,
      stringsAsFactors = FALSE
    )
    
    routes <- list()
    
    for (i in seq_len(nrow(grid))) {
      rs <- final_rid
      
      for (j in seq_along(sub_routes)) {
        rs <- c(rs, sub_routes[[j]][[grid[i, j]]])
      }
      
      routes[[length(routes) + 1L]] <- sort(unique(rs))
    }
    
    if (!length(routes)) return(list())
    
    keys <- vapply(routes, function(x) paste(sort(unique(x)), collapse = ","), character(1))
    routes[!duplicated(keys)]
  }
  
  branch_keys <- sort(unique(terminal_rx_df$output_set_key))
  all_routes <- list()
  
  branches <- lapply(seq_along(branch_keys), function(i) {
    key <- branch_keys[i]
    
    terminal_rx <- terminal_rx_df$terminal_reaction[
      terminal_rx_df$output_set_key == key
    ]
    
    output_compounds <- strsplit(key, ",", fixed = TRUE)[[1]]
    output_compounds <- output_compounds[nzchar(output_compounds)]
    
    branch_routes <- list()
    
    for (rid in terminal_rx) {
      rr <- build_routes_for_terminal_reaction_local(rid)
      
      for (rs in rr) {
        branch_routes[[length(branch_routes) + 1L]] <- list(
          output_set_key = key,
          output_compounds = output_compounds,
          terminal_reaction = rid,
          reaction_ids = sort(unique(rs)),
          route_key = paste(sort(unique(rs)), collapse = ","),
          route_type = "terminal_acyclic_output_branch_local"
        )
      }
    }
    
    if (length(branch_routes)) {
      route_keys <- vapply(branch_routes, function(rt) rt$route_key, character(1))
      branch_routes <- branch_routes[!duplicated(route_keys)]
    }
    
    route_start <- length(all_routes) + 1L
    all_routes <<- c(all_routes, branch_routes)
    route_end <- length(all_routes)
    
    route_indices <- if (length(branch_routes)) route_start:route_end else integer(0)
    
    branch_reactions <- sort(unique(unlist(lapply(branch_routes, function(rt) {
      rt$reaction_ids
    }))))
    
    branch_seeds <- infer_branch_seed_compounds(
      reaction_ids = branch_reactions,
      parsed = parsed,
      module_seeds = module_seeds
    )
    
    list(
      branch_index = i,
      branch_id = paste0(mc$module_id, "_branch_", i),
      
      output_set_key = key,
      output_compounds = output_compounds,
      n_output_compounds = length(output_compounds),
      
      terminal_reactions = sort(unique(terminal_rx)),
      n_terminal_reactions = length(unique(terminal_rx)),
      
      route_indices = route_indices,
      n_route_variants = length(branch_routes),
      route_keys = vapply(branch_routes, function(rt) rt$route_key, character(1)),
      
      reaction_ids = branch_reactions,
      n_reactions = length(branch_reactions),
      
      seed_compounds = branch_seeds
    )
  })
  
  list(
    branches = branches,
    routes = all_routes,
    n_branches = length(branches),
    terminal_reactions = terminal_reactions,
    terminal_reaction_table = terminal_rx_df
  )
}




#' Evaluate whether one route in an output branch is runnable
#'
#' @param route          Route object from build_output_branches().
#' @param parsed         Named list of parsed reactions.
#' @param rid2alts       Named list of KO alternatives per reaction.
#' @param ko_set         Character vector of present KOs.
#' @param seed_compounds Seed compounds for this branch.
#' @return               Named list with route runnability diagnostics.
is_output_branch_route_runnable <- function(route,
                                            parsed,
                                            rid2alts,
                                            ko_set,
                                            seed_compounds) {
  ko_set <- unique(trimws(ko_set))
  route_rids <- sort(unique(route$reaction_ids))
  
  active_by_ko <- setNames(logical(length(route_rids)), route_rids)
  ko_status <- setNames(rep("OK", length(route_rids)), route_rids)
  
  for (rid in route_rids) {
    alts <- rid2alts[[rid]]
    
    if (is.null(alts) || !length(alts)) {
      active_by_ko[rid] <- FALSE
      ko_status[rid] <- "KO_rule_unmapped"
    } else {
      ok <- any(vapply(alts, function(req) all(req %in% ko_set), logical(1)))
      active_by_ko[rid] <- ok
      if (!ok) ko_status[rid] <- "KO_missing"
    }
  }
  
  if (any(ko_status == "KO_rule_unmapped")) {
    return(list(
      is_runnable = FALSE,
      failure_due_to = "KO_rule_unmapped",
      active_by_ko = active_by_ko,
      ko_status = ko_status,
      executed_reactions = setNames(rep(FALSE, length(route_rids)), route_rids),
      produced_compounds = unique(seed_compounds)
    ))
  }
  
  if (!all(active_by_ko)) {
    return(list(
      is_runnable = FALSE,
      failure_due_to = "KO_missing",
      active_by_ko = active_by_ko,
      ko_status = ko_status,
      executed_reactions = setNames(rep(FALSE, length(route_rids)), route_rids),
      produced_compounds = unique(seed_compounds)
    ))
  }
  
  avail <- unique(seed_compounds)
  executed <- setNames(rep(FALSE, length(route_rids)), route_rids)
  
  changed <- TRUE
  while (changed) {
    changed <- FALSE
    
    for (rid in route_rids) {
      if (executed[rid]) next
      
      cp <- parsed[[rid]]
      if (is.null(cp)) next
      
      subs <- unique(cp$substrates)
      prods <- unique(cp$products)
      
      if (all(subs %in% avail)) {
        executed[rid] <- TRUE
        newp <- setdiff(prods, avail)
        if (length(newp)) changed <- TRUE
        avail <- unique(c(avail, prods))
      }
    }
  }
  
  terminal_reaction_executed <- isTRUE(executed[route$terminal_reaction])
  outputs_available <- all(route$output_compounds %in% avail)
  
  is_runnable <- terminal_reaction_executed && outputs_available
  
  list(
    is_runnable = is_runnable,
    failure_due_to = if (is_runnable) "none" else "no_complete_route",
    active_by_ko = active_by_ko,
    ko_status = ko_status,
    executed_reactions = executed,
    produced_compounds = avail,
    terminal_reaction_executed = terminal_reaction_executed,
    outputs_available = outputs_available
  )
}



#' Evaluate one output branch
#'
#' A branch is active if at least one of its route variants is runnable.
#'
#' @param branch  Branch object from build_output_branches().
#' @param routes  Route list from build_output_branches().
#' @param parsed  Named list of parsed reactions.
#' @param rid2alts Named list of KO alternatives per reaction.
#' @param ko_set  Character vector of present KOs.
#' @return        Named list with branch activity diagnostics.
evaluate_output_branch <- function(branch,
                                      routes,
                                      parsed,
                                      rid2alts,
                                      ko_set) {
  route_idx <- branch$route_indices
  
  route_eval <- lapply(route_idx, function(i) {
    is_output_branch_route_runnable(
      route = routes[[i]],
      parsed = parsed,
      rid2alts = rid2alts,
      ko_set = ko_set,
      seed_compounds = branch$seed_compounds
    )
  })
  
  route_ok <- vapply(route_eval, function(x) isTRUE(x$is_runnable), logical(1))
  
  n_routes_total <- length(route_idx)
  n_routes_runnable <- sum(route_ok)
  
  list(
    branch_id = branch$branch_id,
    branch_index = branch$branch_index,
    
    is_active = n_routes_runnable > 0,
    
    output_set_key = branch$output_set_key,
    output_compounds = branch$output_compounds,
    terminal_reactions = branch$terminal_reactions,
    seed_compounds = branch$seed_compounds,
    reaction_ids = branch$reaction_ids,
    
    n_routes_total = n_routes_total,
    n_routes_runnable = n_routes_runnable,
    fraction_routes_runnable = if (n_routes_total > 0) {
      n_routes_runnable / n_routes_total
    } else {
      NA_real_
    },
    
    route_indices = route_idx,
    route_is_runnable = route_ok,
    route_evaluation = route_eval
  )
}



#' Infer branch seed compounds from a reaction set
#'
#' Branch seeds are compounds consumed by reactions in the branch but not produced
#' by reactions in the same branch. They are intersected with the module-level
#' seed compounds where possible.
#'
#' @param reaction_ids  Character vector of reaction IDs in the branch.
#' @param parsed        Named list of parsed reactions.
#' @param module_seeds  Character vector of module-level seed compounds.
#' @return              Character vector of branch seed compounds.
infer_branch_seed_compounds <- function(reaction_ids, parsed, module_seeds = character(0)) {
  reaction_ids <- intersect(unique(reaction_ids), names(parsed))
  
  consumed <- unique(unlist(lapply(reaction_ids, function(rid) {
    cp <- parsed[[rid]]
    if (is.null(cp)) character(0) else unique(cp$substrates)
  })))
  
  produced <- unique(unlist(lapply(reaction_ids, function(rid) {
    cp <- parsed[[rid]]
    if (is.null(cp)) character(0) else unique(cp$products)
  })))
  
  branch_inputs <- setdiff(consumed, produced)
  
  if (length(module_seeds)) {
    seed_intersection <- intersect(branch_inputs, module_seeds)
    if (length(seed_intersection)) return(seed_intersection)
  }
  
  branch_inputs
}



#' Evaluate a terminal acyclic module using output-branch logic
#'
#' The module is active if at least one output branch is active.
#' It is fully active if all output branches are active.
#'
#' @param mc      Single module cache entry.
#' @param ko_list Character vector of present KOs.
#' @return        Named list with module, branch, route, and reaction diagnostics.
evaluate_terminal_acyclic_module <- function(mc, ko_list) {
  if (is.null(mc$rxn_ids) || is.null(mc$parsed) || is.null(mc$rid2alts)) {
    stop("evaluate_terminal_acyclic_module() expects one valid module cache entry")
  }
  
  ko_list <- unique(trimws(ko_list))
  
  rxn_ids <- mc$rxn_ids
  parsed <- mc$parsed
  rid2alts <- mc$rid2alts
  module_kos <- mc$module_kos
  
  branch_info <- build_output_branches(mc)
  branches <- branch_info$branches
  routes <- branch_info$routes
  
  active_rxn <- vapply(rxn_ids, function(rid) {
    alts <- rid2alts[[rid]]
    if (is.null(alts) || !length(alts)) return(FALSE)
    any(vapply(alts, function(req) all(req %in% ko_list), logical(1)))
  }, logical(1))
  names(active_rxn) <- rxn_ids
  
  blocked_reason <- rep(NA_character_, length(rxn_ids))
  names(blocked_reason) <- rxn_ids
  
  for (rid in rxn_ids) {
    if (active_rxn[rid]) next
    
    alts <- rid2alts[[rid]]
    if (is.null(alts) || !length(alts)) {
      blocked_reason[rid] <- "KO_rule_unmapped"
    } else {
      blocked_reason[rid] <- "KO_missing"
    }
  }
  
  branch_eval <- lapply(branches, function(br) {
    evaluate_output_branch(
      branch = br,
      routes = routes,
      parsed = parsed,
      rid2alts = rid2alts,
      ko_set = ko_list
    )
  })
  
  branch_ok <- vapply(branch_eval, function(x) isTRUE(x$is_active), logical(1))
  
  n_branches_total <- length(branches)
  n_branches_active <- sum(branch_ok)
  fraction_branches_active <- if (n_branches_total > 0) {
    n_branches_active / n_branches_total
  } else {
    NA_real_
  }
  
  route_ok_all <- rep(FALSE, length(routes))
  
  if (length(branch_eval)) {
    for (be in branch_eval) {
      route_ok_all[be$route_indices] <- be$route_is_runnable
    }
  }
  
  n_paths_total <- length(routes)
  n_paths_runnable <- sum(route_ok_all)
  fraction_paths_runnable <- if (n_paths_total > 0) {
    n_paths_runnable / n_paths_total
  } else {
    NA_real_
  }
  
  runnable_routes <- routes[route_ok_all]
  
  on_complete_route <- setNames(rep(FALSE, length(rxn_ids)), rxn_ids)
  if (length(runnable_routes)) {
    for (rt in runnable_routes) {
      on_complete_route[rt$reaction_ids] <- TRUE
    }
  }
  
  terminal_outputs <- sort(unique(unlist(lapply(branch_eval[branch_ok], function(be) {
    be$output_compounds
  }))))
  
  is_active <- n_branches_active > 0
  is_fully_active <- n_branches_total > 0 && n_branches_active == n_branches_total
  
  if (is_active) {
    failure_due_to <- "none"
  } else if (!length(routes)) {
    failure_due_to <- "no_route_variant"
  } else {
    route_failures <- unlist(lapply(branch_eval, function(be) {
      vapply(be$route_evaluation, function(x) x$failure_due_to, character(1))
    }))
    
    if (any(route_failures == "KO_missing")) {
      failure_due_to <- "KO_missing"
    } else if (any(route_failures == "KO_rule_unmapped")) {
      failure_due_to <- "KO_rule_unmapped"
    } else {
      failure_due_to <- "no_complete_route"
    }
  }
  
  reaction_table <- data.frame(
    reaction = rxn_ids,
    active_by_KO = active_rxn,
    executed_local = active_rxn,
    on_complete_route = on_complete_route,
    blocked_reason = blocked_reason,
    stringsAsFactors = FALSE
  )
  
  n_kos_total <- length(module_kos)
  n_kos_present <- sum(module_kos %in% ko_list)
  
  n_reactions_total <- length(rxn_ids)
  n_reactions_executed <- sum(active_rxn)
  
  list(
    module_id = mc$module_id,
    module_name = mc$module_name,
    
    is_active = is_active,
    is_fully_active = is_fully_active,
    activity_rule_used = "any_active_output_branch",
    failure_due_to = failure_due_to,
    
    has_structural_terminal = mc$has_structural_terminal,
    has_reaction_cycle = mc$has_reaction_cycle,
    
    seed_compounds = unique(c(
      mc$seed_info$seed_compounds %||% character(0),
      mc$seed_info$structural_inputs %||% character(0)
    )),
    structural_inputs = mc$seed_info$structural_inputs,
    terminal_compounds = mc$true_terminal_compounds %||% detect_true_terminal_compounds(parsed),
    terminal_outputs = terminal_outputs,
    
    n_KOs_present = n_kos_present,
    n_KOs_total = n_kos_total,
    fraction_KOs_present = if (n_kos_total > 0) n_kos_present / n_kos_total else NA_real_,
    
    n_reactions_executed = n_reactions_executed,
    n_reactions_total = n_reactions_total,
    fraction_reactions_executed = if (n_reactions_total > 0) {
      n_reactions_executed / n_reactions_total
    } else {
      NA_real_
    },
    
    n_branches_total = n_branches_total,
    n_branches_active = n_branches_active,
    fraction_branches_active = fraction_branches_active,
    
    n_paths_total = n_paths_total,
    n_paths_runnable = n_paths_runnable,
    fraction_paths_runnable = fraction_paths_runnable,
    
    n_cycles_total = NA_integer_,
    n_cycles_active = NA_integer_,
    fraction_cycles_active = NA_real_,
    
    reaction_table = reaction_table,
    
    branches = branches,
    branch_evaluation = branch_eval,
    branch_is_active = branch_ok,
    
    routes = routes,
    route_is_runnable = route_ok_all
  )
}


minimize_route_to_outputs <- function(route_rids,
                                      parsed,
                                      seed_compounds,
                                      output_compounds) {
  route_rids <- sort(unique(route_rids))
  
  is_sufficient <- function(rids) {
    avail <- unique(seed_compounds)
    executed <- setNames(rep(FALSE, length(rids)), rids)
    
    changed <- TRUE
    while (changed) {
      changed <- FALSE
      
      for (rid in rids) {
        if (executed[rid]) next
        
        cp <- parsed[[rid]]
        if (is.null(cp)) next
        
        if (all(unique(cp$substrates) %in% avail)) {
          executed[rid] <- TRUE
          old_n <- length(avail)
          avail <- unique(c(avail, unique(cp$products)))
          if (length(avail) > old_n) changed <- TRUE
        }
      }
    }
    
    all(output_compounds %in% avail)
  }
  
  current <- route_rids
  
  changed <- TRUE
  while (changed) {
    changed <- FALSE
    
    for (rid in current) {
      candidate <- setdiff(current, rid)
      
      if (is_sufficient(candidate)) {
        current <- candidate
        changed <- TRUE
        break
      }
    }
  }
  
  sort(unique(current))
}


build_hybrid_terminal_routes <- function(mc, max_routes = 50000) {
  parsed <- mc$parsed
  producers <- build_compound_producer_map(parsed)
  
  module_seeds <- unique(c(
    mc$seed_info$seed_compounds %||% character(0),
    mc$seed_info$structural_inputs %||% character(0)
  ))
  
  internally_produced <- unique(unlist(lapply(parsed, function(cp) {
    if (is.null(cp)) character(0) else unique(cp$products)
  })))
  
  base_seeds <- setdiff(module_seeds, internally_produced)
  if (!length(base_seeds)) base_seeds <- module_seeds
  
  true_terminals <- mc$true_terminal_compounds %||%
    detect_true_terminal_compounds(parsed)
  
  cycle_variants <- mc$cycle_variants %||% list()
  
  if (!length(true_terminals) || !length(cycle_variants)) {
    return(list(branches = list(), routes = list(), n_branches = 0L,
                base_seed_compounds = base_seeds))
  }
  
  terminal_reactions <- names(parsed)[vapply(parsed, function(cp) {
    !is.null(cp) && length(intersect(unique(cp$products), true_terminals)) > 0
  }, logical(1))]
  
  routes_for_compound <- function(compound, stop_compounds, forbidden_rids, visited = character(0)) {
    if (compound %in% stop_compounds) return(list(character(0)))
    if (compound %in% visited) return(list())
    
    prod_rids <- producers[[compound]]
    if (is.null(prod_rids) || !length(prod_rids)) return(list())
    
    prod_rids <- setdiff(prod_rids, forbidden_rids)
    if (!length(prod_rids)) return(list())
    
    out <- list()
    
    for (rid in prod_rids) {
      cp <- parsed[[rid]]
      subs <- unique(cp$substrates)
      
      sub_routes <- lapply(subs, function(s) {
        routes_for_compound(
          compound = s,
          stop_compounds = stop_compounds,
          forbidden_rids = forbidden_rids,
          visited = c(visited, compound)
        )
      })
      
      if (any(vapply(sub_routes, length, integer(1)) == 0)) next
      
      grid <- expand.grid(lapply(sub_routes, seq_along),
                          KEEP.OUT.ATTRS = FALSE,
                          stringsAsFactors = FALSE)
      
      for (i in seq_len(nrow(grid))) {
        rs <- rid
        for (j in seq_along(sub_routes)) {
          rs <- c(rs, sub_routes[[j]][[grid[i, j]]])
        }
        out[[length(out) + 1L]] <- sort(unique(rs))
      }
    }
    
    if (!length(out)) return(list())
    
    keys <- vapply(out, function(x) paste(sort(unique(x)), collapse = ","), character(1))
    out[!duplicated(keys)]
  }
  
  build_prefix_for_cycle <- function(cycle_rids) {
    cycle_subs <- unique(unlist(lapply(cycle_rids, function(rid) parsed[[rid]]$substrates)))
    cycle_prods <- unique(unlist(lapply(cycle_rids, function(rid) parsed[[rid]]$products)))
    
    external_subs <- setdiff(cycle_subs, cycle_prods)
    external_subs <- setdiff(external_subs, base_seeds)
    
    if (!length(external_subs)) return(list(character(0)))
    
    sub_routes <- lapply(external_subs, function(s) {
      routes_for_compound(
        compound = s,
        stop_compounds = base_seeds,
        forbidden_rids = cycle_rids
      )
    })
    
    if (any(vapply(sub_routes, length, integer(1)) == 0)) return(list())
    
    grid <- expand.grid(lapply(sub_routes, seq_along),
                        KEEP.OUT.ATTRS = FALSE,
                        stringsAsFactors = FALSE)
    
    out <- list()
    for (i in seq_len(nrow(grid))) {
      rs <- character(0)
      for (j in seq_along(sub_routes)) {
        rs <- c(rs, sub_routes[[j]][[grid[i, j]]])
      }
      out[[length(out) + 1L]] <- sort(unique(rs))
    }
    
    keys <- vapply(out, function(x) paste(sort(unique(x)), collapse = ","), character(1))
    out[!duplicated(keys)]
  }
  
  build_suffix_for_terminal_reaction <- function(final_rid, stop_compounds, forbidden_rids) {
    cp <- parsed[[final_rid]]
    subs <- unique(cp$substrates)
    
    sub_routes <- lapply(subs, function(s) {
      routes_for_compound(
        compound = s,
        stop_compounds = stop_compounds,
        forbidden_rids = forbidden_rids
      )
    })
    
    if (any(vapply(sub_routes, length, integer(1)) == 0)) return(list())
    
    grid <- expand.grid(lapply(sub_routes, seq_along),
                        KEEP.OUT.ATTRS = FALSE,
                        stringsAsFactors = FALSE)
    
    out <- list()
    for (i in seq_len(nrow(grid))) {
      rs <- final_rid
      for (j in seq_along(sub_routes)) {
        rs <- c(rs, sub_routes[[j]][[grid[i, j]]])
      }
      out[[length(out) + 1L]] <- sort(unique(rs))
    }
    
    keys <- vapply(out, function(x) paste(sort(unique(x)), collapse = ","), character(1))
    out[!duplicated(keys)]
  }
  
  raw_routes <- list()
  
  for (cv_i in seq_along(cycle_variants)) {
    cycle_rids <- sort(unique(cycle_variants[[cv_i]]))
    
    prefix_routes <- build_prefix_for_cycle(cycle_rids)
    if (!length(prefix_routes)) next
    
    cycle_compounds <- unique(unlist(lapply(cycle_rids, function(rid) {
      c(parsed[[rid]]$substrates, parsed[[rid]]$products)
    })))
    
    for (prefix in prefix_routes) {
      prefix_compounds <- unique(unlist(lapply(prefix, function(rid) {
        if (!rid %in% names(parsed)) character(0) else parsed[[rid]]$products
      })))
      
      stop_compounds <- unique(c(base_seeds, cycle_compounds, prefix_compounds))
      
      for (final_rid in terminal_reactions) {
        suffix_routes <- build_suffix_for_terminal_reaction(
          final_rid = final_rid,
          stop_compounds = stop_compounds,
          forbidden_rids = character(0)
        )
        
        for (suffix in suffix_routes) {
          candidate_rids <- sort(unique(c(prefix, cycle_rids, suffix)))
          
          route_products <- unique(unlist(lapply(candidate_rids, function(rid) {
            parsed[[rid]]$products
          })))
          
          route_outputs <- sort(intersect(route_products, true_terminals))
          if (!length(route_outputs)) next
          
          if (final_rid %in% cycle_rids) {
            route_rids <- candidate_rids
          } else {
            minimized <- minimize_route_to_outputs(
              route_rids = candidate_rids,
              parsed = parsed,
              seed_compounds = module_seeds,
              output_compounds = route_outputs
            )
            
            route_rids <- sort(unique(c(
              prefix,
              suffix,
              intersect(cycle_rids, minimized)
            )))
          }
          
          prefix_min <- intersect(sort(unique(prefix)), route_rids)
          cycle_min  <- intersect(sort(unique(cycle_rids)), route_rids)
          suffix_min <- intersect(sort(unique(suffix)), route_rids)
          suffix_min <- setdiff(suffix_min, cycle_min)
          
          raw_routes[[length(raw_routes) + 1L]] <- list(
            output_set_key = paste(route_outputs, collapse = ","),
            output_compounds = route_outputs,
            terminal_reaction = final_rid,
            cycle_variant_index = cv_i,
            prefix_reaction_ids = prefix_min,
            cycle_reaction_ids = cycle_min,
            suffix_reaction_ids = suffix_min,
            reaction_ids = route_rids,
            route_key = paste(route_rids, collapse = ","),
            route_type = "terminal_cycle_hybrid_prefix_cycle_suffix_route"
          )
        }
      }
    }
  }
  
  if (length(raw_routes)) {
    keys <- vapply(raw_routes, function(rt) rt$route_key, character(1))
    raw_routes <- raw_routes[!duplicated(keys)]
  }
  
  if (!length(raw_routes)) {
    return(list(branches = list(), routes = list(), n_branches = 0L,
                base_seed_compounds = base_seeds))
  }
  
  branch_keys <- sort(unique(vapply(raw_routes, `[[`, character(1), "output_set_key")))
  
  branches <- lapply(seq_along(branch_keys), function(i) {
    key <- branch_keys[i]
    route_indices <- which(vapply(raw_routes, function(rt) identical(rt$output_set_key, key), logical(1)))
    branch_routes <- raw_routes[route_indices]
    
    list(
      branch_index = i,
      branch_id = paste0(mc$module_id, "_branch_", i),
      output_set_key = key,
      output_compounds = strsplit(key, ",", fixed = TRUE)[[1]],
      n_output_compounds = length(strsplit(key, ",", fixed = TRUE)[[1]]),
      terminal_reactions = sort(unique(vapply(branch_routes, `[[`, character(1), "terminal_reaction"))),
      n_terminal_reactions = length(unique(vapply(branch_routes, `[[`, character(1), "terminal_reaction"))),
      route_indices = route_indices,
      n_route_variants = length(route_indices),
      route_keys = vapply(branch_routes, `[[`, character(1), "route_key"),
      reaction_ids = sort(unique(unlist(lapply(branch_routes, `[[`, "reaction_ids")))),
      n_reactions = length(sort(unique(unlist(lapply(branch_routes, `[[`, "reaction_ids"))))),
      seed_compounds = base_seeds
    )
  })
  
  list(
    branches = branches,
    routes = raw_routes,
    n_branches = length(branches),
    base_seed_compounds = base_seeds
  )
}


evaluate_terminal_cycle_hybrid_productive <- function(mc, ko_list) {
  branch_info <- build_hybrid_terminal_routes(mc)
  
  tmp <- mc
  tmp$route_variants <- branch_info$routes
  
  # Reuse branch evaluator logic manually
  branches <- branch_info$branches
  routes <- branch_info$routes
  
  branch_eval <- lapply(branches, function(br) {
    evaluate_output_branch(
      branch = br,
      routes = routes,
      parsed = mc$parsed,
      rid2alts = mc$rid2alts,
      ko_set = ko_list
    )
  })
  
  branch_ok <- vapply(branch_eval, function(x) isTRUE(x$is_active), logical(1))
  
  n_branches_total <- length(branches)
  n_branches_active <- sum(branch_ok)
  
  route_ok_all <- rep(FALSE, length(routes))
  for (be in branch_eval) {
    route_ok_all[be$route_indices] <- be$route_is_runnable
  }
  
  cycle_res <- evaluate_cycle_module(mc, ko_list)
  
  active_rxn <- vapply(mc$rxn_ids, function(rid) {
    alts <- mc$rid2alts[[rid]]
    if (is.null(alts) || !length(alts)) return(FALSE)
    any(vapply(alts, function(req) all(req %in% ko_list), logical(1)))
  }, logical(1))
  names(active_rxn) <- mc$rxn_ids
  
  blocked_reason <- rep(NA_character_, length(mc$rxn_ids))
  names(blocked_reason) <- mc$rxn_ids
  for (rid in mc$rxn_ids) {
    if (active_rxn[rid]) next
    alts <- mc$rid2alts[[rid]]
    blocked_reason[rid] <- if (is.null(alts) || !length(alts)) {
      "KO_rule_unmapped"
    } else {
      "KO_missing"
    }
  }
  
  runnable_routes <- routes[route_ok_all]
  on_complete_route <- setNames(rep(FALSE, length(mc$rxn_ids)), mc$rxn_ids)
  for (rt in runnable_routes) {
    on_complete_route[rt$reaction_ids] <- TRUE
  }
  
  terminal_outputs <- sort(unique(unlist(lapply(branch_eval[branch_ok], function(be) {
    be$output_compounds
  }))))
  
  is_active <- n_branches_active > 0
  
  module_kos <- mc$module_kos
  n_kos_total <- length(module_kos)
  n_kos_present <- sum(module_kos %in% ko_list)
  
  list(
    module_id = mc$module_id,
    module_name = mc$module_name,
    
    is_active = is_active,
    is_fully_active = n_branches_total > 0 && n_branches_active == n_branches_total,
    activity_rule_used = "hybrid_cycle_supported_terminal_output_branch",
    failure_due_to = if (is_active) "none" else "no_runnable_hybrid_terminal_route",
    
    has_structural_terminal = mc$has_structural_terminal,
    has_reaction_cycle = mc$has_reaction_cycle,
    
    seed_compounds = unique(c(
      mc$seed_info$seed_compounds %||% character(0),
      mc$seed_info$structural_inputs %||% character(0)
    )),
    structural_inputs = mc$seed_info$structural_inputs,
    terminal_compounds = detect_true_terminal_compounds(mc$parsed),
    terminal_outputs = terminal_outputs,
    
    n_KOs_present = n_kos_present,
    n_KOs_total = n_kos_total,
    fraction_KOs_present = if (n_kos_total > 0) n_kos_present / n_kos_total else NA_real_,
    
    n_reactions_executed = sum(on_complete_route),
    n_reactions_total = length(mc$rxn_ids),
    fraction_reactions_executed = sum(on_complete_route) / length(mc$rxn_ids),
    
    n_branches_total = n_branches_total,
    n_branches_active = n_branches_active,
    fraction_branches_active = if (n_branches_total > 0) {
      n_branches_active / n_branches_total
    } else {
      NA_real_
    },
    
    n_paths_total = length(routes),
    n_paths_runnable = sum(route_ok_all),
    fraction_paths_runnable = if (length(routes) > 0) {
      sum(route_ok_all) / length(routes)
    } else {
      NA_real_
    },
    
    n_cycles_total = cycle_res$n_cycles_total,
    n_cycles_active = cycle_res$n_cycles_active,
    fraction_cycles_active = cycle_res$fraction_cycles_active,
    
    cycle_part_active = cycle_res$is_active,
    
    reaction_table = data.frame(
      reaction = mc$rxn_ids,
      active_by_KO = active_rxn,
      executed_local = active_rxn,
      on_complete_route = on_complete_route,
      blocked_reason = blocked_reason,
      stringsAsFactors = FALSE
    ),
    
    branches = branches,
    branch_evaluation = branch_eval,
    branch_is_active = branch_ok,
    routes = routes,
    route_is_runnable = route_ok_all,
    cycle_evaluation = cycle_res$cycle_evaluation,
    cycle_is_active = cycle_res$cycle_is_active
  )
}
