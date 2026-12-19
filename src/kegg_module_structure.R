# KEGG module core: parsing, graph construction, cache and topology
# Generated from the current working functions without renaming them.

suppressPackageStartupMessages(library(igraph))


`%||%` <- function(a, b) if (is.null(a)) b else a


#' Detect true terminal compounds in a module
#'
#' A true terminal compound is defined as a compound that is produced
#' but never consumed within the module.
#'
#' @param parsed Named list of parsed reactions (rid -> substrates/products).
#' @return Character vector of true terminal compound IDs.
detect_true_terminal_compounds <- function(parsed) {
  if (is.null(parsed) || !length(parsed)) return(character(0))
  
  produced <- unique(unlist(lapply(parsed, function(x) {
    if (is.null(x)) character(0) else unique(x$products)
  })))
  
  consumed <- unique(unlist(lapply(parsed, function(x) {
    if (is.null(x)) character(0) else unique(x$substrates)
  })))
  
  setdiff(produced, consumed)
}




#' Classify terminal-cycle hybrid modules as productive or cycle-like
#'
#' @param mc Single module cache entry.
#' @return Named list with true terminal compounds, their count, and hybrid type.
classify_hybrid_terminal_type <- function(mc) {
  if (is.null(mc) || is.null(mc$parsed)) {
    return(list(
      true_terminal_compounds = character(0),
      n_true_terminals = 0L,
      hybrid_functional_type = NA_character_
    ))
  }
  
  true_terminals <- detect_true_terminal_compounds(mc$parsed)
  
  list(
    true_terminal_compounds = true_terminals,
    n_true_terminals = length(true_terminals),
    hybrid_functional_type = if (length(true_terminals) > 0) {
      "terminal_cycle_hybrid_productive"
    } else {
      "terminal_cycle_hybrid_cycle_like"
    }
  )
}




#' Build a compound-level directed graph from parsed reactions
#'
#' Creates a compound adjacency list where an edge A -> B means that at least one
#' reaction consumes A and produces B.
#'
#' @param parsed Named list of parsed reactions.
#' @return Named list: compound -> reachable product compounds in one reaction step.
build_compound_dependency_graph <- function(parsed) {
  graph <- list()
  
  if (is.null(parsed) || !length(parsed)) return(graph)
  
  for (rid in names(parsed)) {
    cp <- parsed[[rid]]
    if (is.null(cp)) next
    
    subs <- unique(cp$substrates)
    prods <- unique(cp$products)
    
    if (!length(subs) || !length(prods)) next
    
    for (s in subs) {
      graph[[s]] <- unique(c(graph[[s]], prods))
    }
  }
  
  graph
}




#' Test reachability between two compounds in a compound dependency graph
#'
#' @param graph Named adjacency list from \code{build_compound_dependency_graph()}.
#' @param from  Starting compound.
#' @param to    Target compound.
#' @return Logical; TRUE if \code{to} is reachable from \code{from}.
has_compound_path <- function(graph, from, to) {
  if (is.null(graph) || !length(graph)) return(FALSE)
  if (is.na(from) || is.na(to)) return(FALSE)
  if (identical(from, to)) return(TRUE)
  
  visited <- character(0)
  stack <- from
  
  while (length(stack)) {
    node <- stack[1]
    stack <- stack[-1]
    
    if (node == to) return(TRUE)
    if (node %in% visited) next
    
    visited <- c(visited, node)
    
    nxt <- graph[[node]]
    if (!is.null(nxt) && length(nxt)) {
      stack <- unique(c(stack, setdiff(nxt, visited)))
    }
  }
  
  FALSE
}




#' Identify true convergence reactions in a module
#'
#' A true convergence reaction is a reaction requiring more than one internal
#' non-seed substrate. Internal substrates are substrates that are produced
#' somewhere else in the same module.
#'
#' @param mc Single module cache entry.
#' @return Data frame describing true convergence reactions.
identify_true_convergence_reactions <- function(mc) {
  if (is.null(mc) || is.null(mc$parsed)) {
    return(data.frame(
      reaction = character(0),
      substrates_total = character(0),
      substrates_internal_nonseed = character(0),
      n_internal_nonseed = integer(0),
      stringsAsFactors = FALSE
    ))
  }
  
  parsed <- mc$parsed
  
  seed_compounds <- unique(c(
    mc$seed_info$seed_compounds %||% character(0),
    mc$seed_info$structural_inputs %||% character(0)
  ))
  
  produced_compounds_all <- unique(unlist(lapply(parsed, function(x) {
    if (is.null(x)) character(0) else unique(x$products)
  })))
  
  out <- lapply(names(parsed), function(rid) {
    cp <- parsed[[rid]]
    if (is.null(cp)) return(NULL)
    
    subs_total <- unique(cp$substrates)
    subs_internal <- intersect(subs_total, produced_compounds_all)
    subs_internal_nonseed <- setdiff(subs_internal, seed_compounds)
    
    data.frame(
      reaction = rid,
      substrates_total = if (length(subs_total)) paste(subs_total, collapse = ",") else "",
      substrates_internal_nonseed = if (length(subs_internal_nonseed)) {
        paste(subs_internal_nonseed, collapse = ",")
      } else {
        ""
      },
      n_internal_nonseed = length(subs_internal_nonseed),
      stringsAsFactors = FALSE
    )
  })
  
  out <- out[!vapply(out, is.null, logical(1))]
  
  if (!length(out)) {
    return(data.frame(
      reaction = character(0),
      substrates_total = character(0),
      substrates_internal_nonseed = character(0),
      n_internal_nonseed = integer(0),
      stringsAsFactors = FALSE
    ))
  }
  
  out <- do.call(rbind, out)
  out[out$n_internal_nonseed > 1, , drop = FALSE]
}




#' Detect convergence type in a module
#'
#' Classifies true convergence as:
#' \itemize{
#'   \item \code{"none"} if no true convergence reaction exists,
#'   \item \code{"serial_convergence"} if at least one converging substrate is
#'         reachable from another converging substrate,
#'   \item \code{"independent_convergence"} if true convergence exists but
#'         converging substrates are not mutually reachable.
#' }
#'
#' @param mc Single module cache entry.
#' @return Character scalar.
detect_convergence_type <- function(mc) {
  true_conv <- identify_true_convergence_reactions(mc)
  
  if (!nrow(true_conv)) return("none")
  
  graph <- build_compound_dependency_graph(mc$parsed)
  
  for (i in seq_len(nrow(true_conv))) {
    subs_txt <- true_conv$substrates_internal_nonseed[i]
    if (is.na(subs_txt) || !nzchar(subs_txt)) next
    
    subs <- trimws(strsplit(subs_txt, ",", fixed = TRUE)[[1]])
    subs <- subs[nzchar(subs)]
    
    if (length(subs) < 2) next
    
    for (a_idx in seq_len(length(subs) - 1)) {
      for (b_idx in (a_idx + 1):length(subs)) {
        a <- subs[a_idx]
        b <- subs[b_idx]
        
        if (has_compound_path(graph, a, b) ||
            has_compound_path(graph, b, a)) {
          return("serial_convergence")
        }
      }
    }
  }
  
  "independent_convergence"
}




#' Count route variants in a module cache entry
#'
#' @param mc Single module cache entry.
#' @return Integer number of route variants.
count_route_variants <- function(mc) {
  if (is.null(mc) || is.null(mc$parsed)) return(0L)
  
  if (isTRUE(mc$has_structural_terminal) && !isTRUE(mc$has_reaction_cycle)) {
    bo <- tryCatch(
      build_output_branches(mc),
      error = function(e) NULL
    )
    if (is.null(bo) || is.null(bo$routes)) return(0L)
    return(length(bo$routes))
  }
  
  if (isTRUE(mc$has_structural_terminal) && isTRUE(mc$has_reaction_cycle)) {
    bo <- tryCatch(
      build_hybrid_terminal_routes(mc),
      error = function(e) NULL
    )
    if (is.null(bo) || is.null(bo$routes)) return(0L)
    return(length(bo$routes))
  }
  
  0L
}



#' Count cycle variants in a module cache entry
#'
#' @param mc Single module cache entry.
#' @return Integer number of cycle variants.
count_cycle_variants <- function(mc) {
  if (is.null(mc) || is.null(mc$cycle_variants)) return(0L)
  length(mc$cycle_variants)
}




#' Classify all cached KEGG modules into topology-aware categories
#'
#' Builds a compact topology summary for all modules in \code{module_cache}.
#' The output contains variables used for module classification or route/cycle
#' engine dispatch.
#'
#' @param module_cache Cache returned by \code{build_module_cache()}.
#' @return Data frame with one row per module.
classify_all_modules_topology <- function(module_cache) {
  if (!is.list(module_cache)) stop("module_cache must be a list")
  
  out <- lapply(module_cache, function(mc) {
    if (is.null(mc)) return(NULL)
    
    parsed <- mc$parsed
    rxn_ids <- mc$rxn_ids
    
    if (is.null(parsed) || is.null(rxn_ids)) return(NULL)
    
    g_rx <- build_reaction_dependency_graph(parsed)
    
    rx_names <- igraph::V(g_rx)$name
    rx_outdegree <- setNames(igraph::degree(g_rx, mode = "out"), rx_names)
    
    n_branching_reactions <- sum(rx_outdegree > 1, na.rm = TRUE)
    has_branching <- n_branching_reactions > 0
    
    seed_compounds <- unique(c(
      mc$seed_info$seed_compounds %||% character(0),
      mc$seed_info$structural_inputs %||% character(0)
    ))
    
    true_terminals <- detect_true_terminal_compounds(parsed)
    n_true_terminals <- length(true_terminals)
    
    true_convergence_df <- identify_true_convergence_reactions(mc)
    n_true_convergence_reactions <- nrow(true_convergence_df)
    has_true_convergence <- n_true_convergence_reactions > 0
    convergence_type <- detect_convergence_type(mc)
    
    n_route_variants <- count_route_variants(mc)
    has_alternative_route_variants <- n_route_variants > 1
    
    n_cycle_variants <- count_cycle_variants(mc)
    has_alternative_cycle_variants <- n_cycle_variants > 1
    
    module_category <-
      if (isTRUE(mc$has_structural_terminal) && !isTRUE(mc$has_reaction_cycle)) {
        "terminal_acyclic"
      } else if (isTRUE(mc$has_structural_terminal) && isTRUE(mc$has_reaction_cycle)) {
        "terminal_cycle_hybrid"
      } else if (!isTRUE(mc$has_structural_terminal) && isTRUE(mc$has_reaction_cycle)) {
        "pure_cycle"
      } else if (!isTRUE(mc$has_structural_terminal) && !isTRUE(mc$has_reaction_cycle)) {
        "acyclic_no_terminal_fallback"
      } else {
        "other_or_unclassified"
      }
    
    module_subcategory <-
      if (module_category == "terminal_acyclic") {
        
        if (!has_branching && !has_true_convergence) {
          "terminal_linear"
        } else if (has_branching && !has_true_convergence) {
          "terminal_alternative_branching"
        } else if (!has_branching && has_true_convergence) {
          "terminal_true_convergence_dag"
        } else if (has_branching && has_true_convergence) {
          "terminal_branching_and_true_convergence_dag"
        } else {
          "terminal_acyclic_other"
        }
        
      } else if (module_category == "terminal_cycle_hybrid") {
        
        if (has_true_convergence) {
          "terminal_cycle_hybrid_convergent"
        } else if (has_alternative_cycle_variants) {
          "terminal_cycle_hybrid_alternative_variants"
        } else {
          "terminal_cycle_hybrid_single_variant"
        }
        
      } else if (module_category == "pure_cycle") {
        
        if (has_true_convergence) {
          "pure_cycle_convergent"
        } else if (has_alternative_cycle_variants) {
          "pure_cycle_alternative_variants"
        } else {
          "pure_cycle_single_variant"
        }
        
      } else if (module_category == "acyclic_no_terminal_fallback") {
        
        "acyclic_no_terminal_fallback"
        
      } else {
        
        "other_or_unclassified"
      }
    
    hybrid_info <- classify_hybrid_terminal_type(mc)
    
    hybrid_functional_type <- if (module_category == "terminal_cycle_hybrid") {
      hybrid_info$hybrid_functional_type
    } else {
      NA_character_
    }
    
    route_engine_class <-
      if (module_category == "terminal_acyclic") {
        "routes_terminal_acyclic"
      } else if (module_category == "terminal_cycle_hybrid" &&
                 identical(hybrid_functional_type, "terminal_cycle_hybrid_productive")) {
        "routes_terminal_cycle_hybrid_productive"
      } else if (module_category == "terminal_cycle_hybrid" &&
                 identical(hybrid_functional_type, "terminal_cycle_hybrid_cycle_like")) {
        "cycles_cycle_like_hybrid"
      } else if (module_category == "pure_cycle") {
        "cycles_pure_cycle"
      } else if (module_category == "acyclic_no_terminal_fallback") {
        "fallback_no_terminal"
      } else {
        "unclassified"
      }
    
    data.frame(
      module_id = mc$module_id,
      module_name = mc$module_name,
      
      has_structural_terminal = mc$has_structural_terminal,
      has_reaction_cycle = mc$has_reaction_cycle,
      
      n_reactions = length(rxn_ids),
      
      n_seed_compounds = length(seed_compounds),
      seed_compounds = if (length(seed_compounds)) paste(seed_compounds, collapse = ",") else "",
      
      n_true_terminals = n_true_terminals,
      true_terminal_compounds = if (length(true_terminals)) paste(true_terminals, collapse = ",") else "",
      
      n_branching_reactions = n_branching_reactions,
      has_branching = has_branching,
      
      n_true_convergence_reactions = n_true_convergence_reactions,
      has_true_convergence = has_true_convergence,
      convergence_type = convergence_type,
      
      n_route_variants = n_route_variants,
      has_alternative_route_variants = has_alternative_route_variants,
      
      n_cycle_variants = n_cycle_variants,
      has_alternative_cycle_variants = has_alternative_cycle_variants,
      
      module_category = module_category,
      module_subcategory = module_subcategory,
      hybrid_functional_type = hybrid_functional_type,
      route_engine_class = route_engine_class,
      
      stringsAsFactors = FALSE
    )
  })
  
  out <- out[!vapply(out, is.null, logical(1))]
  
  if (!length(out)) return(data.frame())
  
  out_df <- do.call(rbind, out)
  rownames(out_df) <- NULL
  out_df
}




# ==============================================================================
# KEGG Module Reachability Analysis
# ==============================================================================
# Evaluates whether KEGG metabolic modules are functionally active given a set
# of KEGG Orthology (KO) identifiers (e.g., from a metagenome or isolate).
#
# Workflow overview:
#   1. Parse module entries and normalize reactions
#   2. Build bipartite compound-reaction graphs
#   3. Infer seed/terminal compounds
#   4. Enumerate paths or cycles through each module
#   5. Evaluate module reachability for a given KO set
#   6. Summarize results and identify failure modes / repair candidates
# ==============================================================================


# ==============================================================================
# 1. Parsing & Normalization
# ==============================================================================
# Functions that read and clean raw KEGG module entry fields before any
# graph construction or evaluation takes place.


#' Expand comma-concatenated reaction IDs in a module's REACTION field
#'
#' KEGG module entries sometimes list multiple reaction IDs under a single
#' key (e.g., "R00001,R00002" -> equation). This function splits those
#' composite keys so every reaction ID gets its own named entry.
#'
#' @param mod_entry  A parsed KEGG module list containing at least a $REACTION element.
#' @return           A copy of \code{mod_entry} with $REACTION keys expanded.
normalize_module_reactions <- function(mod_entry) {
  if (is.null(mod_entry$REACTION) || length(mod_entry$REACTION) == 0) return(mod_entry)
  
  rx <- mod_entry$REACTION
  if (is.null(names(rx))) {                       # unnamed form: "R00001,R00002 C1 -> C2"
    rx <- setNames(trimws(sub("^\\S+\\s+", "", rx)), sub("\\s.*$", "", rx))
  }

  new_rx <- setNames(character(0), character(0))
  
  for (nm in names(rx)) {
    rids <- trimws(strsplit(nm, ",", fixed = TRUE)[[1]])
    for (rid in rids) {
      if (!nzchar(rid)) next
      new_rx[rid] <- unname(rx[[nm]])
    }
  }
  
  mod2 <- mod_entry
  mod2$REACTION <- new_rx
  mod2
}




#' Extract substrate and product compound IDs from a reaction equation string
#'
#' Splits a KEGG reaction equation string on the arrow token ("<=>", "=>",
#' "->", etc.) and returns all C/G compound identifiers on each side.
#'
#' @param equation  A single reaction equation string (KEGG format).
#' @return          A named list with elements \code{substrates} and \code{products},
#'                  each a character vector of KEGG compound IDs, or \code{NULL}
#'                  if the equation cannot be parsed.
extract_reaction_compounds <- function(equation) {
  parts <- strsplit(equation, "\\s+<?[-=]+>\\s+", perl = TRUE)[[1]]
  if (length(parts) != 2) return(NULL)
  
  lhs <- regmatches(parts[1], gregexpr("\\b[CG]\\d{5}\\b", parts[1], perl = TRUE))[[1]]
  rhs <- regmatches(parts[2], gregexpr("\\b[CG]\\d{5}\\b", parts[2], perl = TRUE))[[1]]
  
  list(substrates = lhs, products = rhs)
}




#' Parse KO-to-reaction mappings from a module's ORTHOLOGY field
#'
#' Returns a named list (reaction ID -> list of KO alternatives). Each
#' alternative is a character vector of KO IDs that must ALL be present
#' (i.e., alternatives are OR; elements within an alternative are AND).
#'
#' @param mod_entry  A parsed KEGG module list.
#' @return           Named list: \code{rid2alts[[rid]]} is a list of character
#'                   vectors, one per KO alternative for that reaction.
parse_module_rid2kos <- function(mod_entry) {
  rid2alts <- list()
  if (is.null(mod_entry$ORTHOLOGY) || length(mod_entry$ORTHOLOGY) == 0) return(rid2alts)
  
  ortho <- mod_entry$ORTHOLOGY
  ko_keys <- names(ortho)
  
  for (i in seq_along(ortho)) {
    key <- ko_keys[i]
    
    alt_tokens <- trimws(unlist(strsplit(key, ",", fixed = TRUE)))
    alts <- lapply(alt_tokens, function(tok) trimws(unlist(strsplit(tok, "+", fixed = TRUE))))
    
    rids <- unique(regmatches(ortho[i], gregexpr("\\bR\\d{5}\\b", ortho[i]))[[1]])
    if (!length(rids)) next
    
    for (rid in rids) {
      rid2alts[[rid]] <- c(rid2alts[[rid]], alts)
    }
  }
  
  for (rid in names(rid2alts)) {
    keys <- vapply(rid2alts[[rid]], function(x) paste(x, collapse = "+"), character(1))
    rid2alts[[rid]] <- rid2alts[[rid]][!duplicated(keys)]
  }
  
  rid2alts
}




# ==============================================================================
# 2. Graph Construction
# ==============================================================================
# Build igraph objects that represent the reaction network of a module, either
# as a bipartite compound-reaction graph or as a reaction dependency graph.


#' Build a bipartite compound-reaction graph from a parsed module entry
#'
#' Creates a directed igraph where compounds and reactions are vertices.
#' Edges go compound -> reaction (substrate_of) and reaction -> compound
#' (produces). Vertex labels are enriched with compound names when available.
#'
#' @param mod_entry  A parsed KEGG module list (with $REACTION and optionally $COMPOUND).
#' @return           A named list with elements:
#'   \describe{
#'     \item{graph}{An igraph object.}
#'     \item{edges}{A data frame of all edges with columns from, to, etype.}
#'   }
build_bipartite_from_module_entry <- function(mod_entry) {
  if (is.null(mod_entry$REACTION) || !length(mod_entry$REACTION))
    stop("mod_entry$REACTION missing/empty")
  
  rxn_ids <- names(mod_entry$REACTION)
  eqs <- unname(mod_entry$REACTION)
  
  edges <- data.frame(from=character(), to=character(), etype=character(), stringsAsFactors=FALSE)
  
  for (i in seq_along(rxn_ids)) {
    rid <- rxn_ids[i]
    cp <- extract_reaction_compounds(eqs[i])
    if (is.null(cp)) next
    
    if (length(cp$substrates)) {
      edges <- rbind(edges, data.frame(from=cp$substrates, to=rid, etype="substrate_of", stringsAsFactors=FALSE))
    }
    if (length(cp$products)) {
      edges <- rbind(edges, data.frame(from=rid, to=cp$products, etype="produces", stringsAsFactors=FALSE))
    }
  }
  edges <- unique(edges)
  
  g <- igraph::graph_from_data_frame(edges[,c("from","to")], directed = TRUE)
  igraph::E(g)$etype <- edges$etype
  
  igraph::V(g)$vtype <- ifelse(grepl("^[CG]\\d{5}$", igraph::V(g)$name), "compound",
                               ifelse(grepl("^R\\d{5}$", igraph::V(g)$name), "reaction", "other"))
  
  if (!is.null(mod_entry$COMPOUND) && length(mod_entry$COMPOUND)) {
    igraph::V(g)$label <- ifelse(
      igraph::V(g)$vtype=="compound" & igraph::V(g)$name %in% names(mod_entry$COMPOUND),
      paste0(igraph::V(g)$name, ": ", unname(mod_entry$COMPOUND[igraph::V(g)$name])),
      igraph::V(g)$name
    )
  } else {
    igraph::V(g)$label <- igraph::V(g)$name
  }
  
  list(graph=g, edges=edges)
}




#' Build a reaction-to-reaction dependency graph
#'
#' Creates a directed graph where an edge R1 -> R2 means that at least one
#' product of R1 is a substrate of R2 (i.e., R1 must run before R2).
#'
#' @param parsed  Named list of compound lists as returned by applying
#'                \code{extract_reaction_compounds} to each reaction equation.
#' @return        A directed igraph with all reaction IDs as vertices.
build_reaction_dependency_graph <- function(parsed) {
  rxn_ids <- names(parsed)
  
  edges <- list()
  k <- 1L
  
  for (r1 in rxn_ids) {
    p1 <- parsed[[r1]]$products
    if (is.null(p1) || !length(p1)) next
    
    for (r2 in rxn_ids) {
      if (r1 == r2) next
      s2 <- parsed[[r2]]$substrates
      if (is.null(s2) || !length(s2)) next
      
      if (length(intersect(p1, s2)) > 0) {
        edges[[k]] <- c(r1, r2)
        k <- k + 1L
      }
    }
  }
  
  if (!length(edges)) {
    return(igraph::make_empty_graph(directed = TRUE) + igraph::vertices(rxn_ids))
  }
  
  edf <- as.data.frame(do.call(rbind, edges), stringsAsFactors = FALSE)
  colnames(edf) <- c("from", "to")
  edf <- unique(edf)
  
  igraph::graph_from_data_frame(edf, directed = TRUE, vertices = rxn_ids)
}




# ==============================================================================
# 3. Seed & Compound Inference
# ==============================================================================
# Identify which compounds serve as module inputs (seeds) and which are
# terminal outputs, based purely on graph structure (no KO information needed).


#' Infer seed (input) and terminal (output) compounds from reaction topology
#'
#' Compounds that appear only as substrates (never as products) are structural
#' inputs. Compounds that appear only as products are terminal outputs.
#' An iterative procedure resolves ambiguous cases where a candidate seed
#' compound is not directly producible and must be declared an external input.
#'
#' @param rxn_ids  Character vector of reaction IDs.
#' @param parsed   Named list as returned by \code{extract_reaction_compounds}.
#' @return         A named list with elements:
#'   \describe{
#'     \item{structural_inputs}{Compound IDs that are never produced.}
#'     \item{seed_compounds}{Resolved set of starting compounds.}
#'     \item{entry_reactions}{Reactions executable from the seed set.}
#'     \item{terminal_compounds_structural}{Compounds that are never consumed.}
#'     \item{produced_compounds_structural}{All compounds ever produced.}
#'   }
infer_default_seeds <- function(rxn_ids, parsed) {
  subs_all  <- unique(unlist(lapply(parsed, \(x) if (is.null(x)) character(0) else x$substrates)))
  prods_all <- unique(unlist(lapply(parsed, \(x) if (is.null(x)) character(0) else x$products)))
  
  structural_inputs <- setdiff(subs_all, prods_all)
  terminal_compounds_structural <- setdiff(prods_all, subs_all)
  produced_compounds_structural <- prods_all
  
  consumes <- function(rid, cpd) {
    cp <- parsed[[rid]]
    !is.null(cp) && any(cp$substrates == cpd)
  }
  
  rx_executable <- function(rid, seed) {
    cp <- parsed[[rid]]
    if (is.null(cp)) return(FALSE)
    all(unique(cp$substrates) %in% seed)
  }
  
  if (!length(structural_inputs)) {
    cp1 <- parsed[[rxn_ids[1]]]
    seed <- if (!is.null(cp1)) unique(cp1$substrates) else character(0)
    entry_rx <- if (length(rxn_ids)) rxn_ids[1] else character(0)
    return(list(
      structural_inputs = structural_inputs,
      seed_compounds = seed,
      entry_reactions = entry_rx,
      terminal_compounds_structural = terminal_compounds_structural,
      produced_compounds_structural = produced_compounds_structural
    ))
  }
  
  cand_by_input <- lapply(structural_inputs, function(S) rxn_ids[vapply(rxn_ids, consumes, logical(1), cpd = S)])
  names(cand_by_input) <- structural_inputs
  
  seed <- unique(structural_inputs)
  
  sub_freq <- table(unlist(lapply(rxn_ids, function(rid) {
    cp <- parsed[[rid]]
    if (is.null(cp)) character(0) else unique(cp$substrates)
  })))
  sub_freq <- as.integer(sub_freq)
  names(sub_freq) <- names(table(unlist(lapply(rxn_ids, function(rid) {
    cp <- parsed[[rid]]
    if (is.null(cp)) character(0) else unique(cp$substrates)
  })) ))
  
  max_iter <- 50
  for (iter in seq_len(max_iter)) {
    ok_input <- vapply(structural_inputs, function(S) {
      cand <- cand_by_input[[S]]
      if (!length(cand)) return(FALSE)
      any(vapply(cand, rx_executable, logical(1), seed = seed))
    }, logical(1))
    
    if (all(ok_input)) break
    
    missing_pool <- character(0)
    for (S in structural_inputs[!ok_input]) {
      cand <- cand_by_input[[S]]
      if (!length(cand)) next
      for (rid in cand) {
        cp <- parsed[[rid]]
        if (is.null(cp)) next
        miss <- setdiff(unique(cp$substrates), seed)
        if (length(miss)) missing_pool <- c(missing_pool, miss)
      }
    }
    missing_pool <- unique(missing_pool)
    if (!length(missing_pool)) break
    
    freq <- sub_freq[missing_pool]
    freq[is.na(freq)] <- 0L
    pick <- missing_pool[order(-freq, missing_pool)][1]
    
    if (pick %in% seed) break
    seed <- unique(c(seed, pick))
  }
  
  entry_rx <- unique(unlist(lapply(structural_inputs, function(S) {
    cand <- cand_by_input[[S]]
    cand[vapply(cand, rx_executable, logical(1), seed = seed)]
  })))
  
  list(
    structural_inputs = structural_inputs,
    seed_compounds = unique(seed),
    entry_reactions = entry_rx,
    terminal_compounds_structural = terminal_compounds_structural,
    produced_compounds_structural = produced_compounds_structural
  )
}




# ==============================================================================
# 4. Path & Cycle Enumeration
# ==============================================================================
# Enumerate all simple paths (for terminal modules) or all minimal cycles
# (for cyclic modules) through a module's reaction network.


#' Check whether the reaction dependency graph contains cycles
#'
#' @param parsed  Named list of compound lists (see \code{extract_reaction_compounds}).
#' @return        \code{TRUE} if the graph is cyclic, \code{FALSE} otherwise.
is_reaction_graph_cyclic <- function(parsed) {
  g_rx <- build_reaction_dependency_graph(parsed)
  !igraph::is_dag(g_rx)
}




# ==============================================================================
# 5. Module Cache
# ==============================================================================

#' Pre-compute topology, route, and cycle data for KEGG modules
#'
#' Version 2 of the module cache builder. Unlike the original cache, this function
#' stores terminal acyclic route variants using the new route engine and stores
#' cycle variants for all cyclic modules, including terminal-cycle hybrids.
#'
#' @param modules_list A named list of parsed KEGG module entries.
#' @param max_routes   Safety cap for route enumeration per module.
#' @param max_cycles   Safety cap for cycle enumeration per module.
#' @return             A named list of module cache entries.
build_module_cache <- function(modules_list,
                                  max_routes = 50000,
                                  max_cycles = 50000) {
  cache <- vector("list", length(modules_list))
  names(cache) <- names(modules_list)
  
  for (i in seq_along(modules_list)) {
    mod <- modules_list[[i]]
    
    if (is.list(mod) && length(mod) == 1 && is.null(mod$REACTION) &&
        is.list(mod[[1]]) && !is.null(mod[[1]]$REACTION)) {
      mod <- mod[[1]]
    }
    
    mod <- normalize_module_reactions(mod)
    
    if (is.null(mod$REACTION) || length(mod$REACTION) == 0) {
      cache[[i]] <- NULL
      next
    }
    
    rxn_ids <- names(mod$REACTION)
    eqs <- unname(mod$REACTION)
    
    parsed <- lapply(eqs, extract_reaction_compounds)
    names(parsed) <- rxn_ids
    
    rid2alts <- parse_module_rid2kos(mod)
    seed_info <- infer_default_seeds(rxn_ids, parsed)
    module_kos <- sort(unique(unlist(rid2alts)))
    
    has_structural_terminal <- length(seed_info$terminal_compounds_structural) > 0
    has_reaction_cycle <- is_reaction_graph_cyclic(parsed)
    
    true_terminal_compounds <- detect_true_terminal_compounds(parsed)
    
    # ------------------------------------------------------------------------
    # Build preliminary cache entry
    # ------------------------------------------------------------------------
    mc_tmp <- list(
      module_id = if (!is.null(mod$ENTRY)) unname(mod$ENTRY[1]) else names(modules_list)[i],
      module_name = if (!is.null(mod$NAME)) unname(mod$NAME[1]) else NA_character_,
      mod = mod,
      rxn_ids = rxn_ids,
      parsed = parsed,
      rid2alts = rid2alts,
      seed_info = seed_info,
      module_kos = module_kos,
      has_structural_terminal = has_structural_terminal,
      has_reaction_cycle = has_reaction_cycle,
      true_terminal_compounds = true_terminal_compounds
    )
    
    route_variants <- NULL
    
    if (isTRUE(has_structural_terminal) && !isTRUE(has_reaction_cycle)) {
      route_info <- tryCatch(
        enumerate_routes_terminal_acyclic(mc_tmp),
        error = function(e) {
          warning(
            "Route enumeration failed for ",
            mc_tmp$module_id,
            ": ",
            conditionMessage(e)
          )
          NULL
        }
      )
      
      if (!is.null(route_info)) {
        route_variants <- route_info$routes
        
        if (!is.null(route_variants) && length(route_variants) > max_routes) {
          warning(
            "max_routes reached for ",
            mc_tmp$module_id,
            "; truncating to ",
            max_routes
          )
          route_variants <- route_variants[seq_len(max_routes)]
        }
      }
    }
    
    # ------------------------------------------------------------------------
    # Cycle variants: all cyclic modules, including terminal-cycle hybrids
    # ------------------------------------------------------------------------
    cycle_variants <- NULL
    
    if (isTRUE(has_reaction_cycle)) {
      cycle_variants <- tryCatch(
        enumerate_reaction_cycle_variants(
          parsed = parsed,
          max_cycles = max_cycles
        ),
        error = function(e) {
          warning(
            "Cycle enumeration failed for ",
            mc_tmp$module_id,
            ": ",
            conditionMessage(e)
          )
          NULL
        }
      )
    }
    
    cache[[i]] <- c(
      mc_tmp,
      list(
        route_variants = route_variants,
        cycle_variants = cycle_variants,
        
        # legacy fields kept for compatibility, but no longer used as routes
        reaction_sequences = NULL
      )
    )
  }
  
  # Remove empty entries created for modules without reactions
  cache <- Filter(Negate(is.null), cache)
  
  module_ids <- vapply(
    cache,
    function(x) x$module_id,
    character(1)
  )
  
  if (anyNA(module_ids) || any(module_ids == "")) {
    stop(
      "Each non-empty cache entry must contain a valid module_id."
    )
  }
  
  if (anyDuplicated(module_ids)) {
    duplicated_ids <- unique(
      module_ids[duplicated(module_ids)]
    )
    
    stop(
      "Duplicated module_id values in module cache: ",
      paste(duplicated_ids, collapse = ", ")
    )
  }
  
  names(cache) <- module_ids
  
  cache
}

