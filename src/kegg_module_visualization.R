# ==============================================================================
# KEGG Module Activity Visualization
# ==============================================================================
#
# Functions for plotting a single KEGG module as a directed bipartite
# compound-reaction graph and overlaying topology-aware activity diagnostics.
#
# This file belongs to the KEGG module activity component.
#
# Required functions defined elsewhere in the KEGG module core:
#   - build_bipartite_from_module_entry()
#   - parse_module_rid2kos()
#
# Required package:
#   - igraph
#
# The main user-facing function is:
#   - plot_module_overlay()
#
# Optional bacteria annotations additionally require a profile created with
# build_individual_ko_profile(..., build_support_table = TRUE), or at minimum
# a profile containing $ko_present and $support_mat.
# ==============================================================================


# ==============================================================================
# 1. KO and bacterial support helpers
# ==============================================================================


#' Retrieve bacteria supporting a subset of KOs from a pre-built profile
#'
#' @param ko_subset           Character vector of KO IDs to look up.
#' @param profile             Profile list from \code{build_individual_ko_profile}.
#' @param max_bacteria_per_ko Cap on bacteria listed per KO.
#' @param sort_by             Sort bacteria by \code{"copies"} (default) or \code{"name"}.
#' @return                    A data frame with one row per KO and columns:
#'                            KO, KO_in_table, n_bacteria_with_KO, copies_total, bacteria.
get_ko_bacteria_support <- function(ko_subset, profile,
                                    max_bacteria_per_ko = Inf,
                                    sort_by = "copies") {
  ko_subset <- intersect(ko_subset, names(profile$ko_present))
  
  if (!length(ko_subset)) {
    return(data.frame(
      KO = character(0),
      KO_in_table = logical(0),
      n_bacteria_with_KO = integer(0),
      copies_total = integer(0),
      bacteria = character(0),
      stringsAsFactors = FALSE
    ))
  }
  
  mat <- profile$support_mat
  
  out <- lapply(ko_subset, function(ko) {
    v <- mat[ko, , drop = TRUE]
    v <- v[v > 0]
    
    if (!length(v)) {
      return(data.frame(
        KO = ko,
        KO_in_table = TRUE,
        n_bacteria_with_KO = 0L,
        copies_total = 0L,
        bacteria = "",
        stringsAsFactors = FALSE
      ))
    }
    
    if (sort_by == "copies") {
      v <- v[order(-v, names(v))]
    } else {
      v <- v[order(names(v))]
    }
    
    copies_total <- sum(v)
    
    if (is.finite(max_bacteria_per_ko) && length(v) > max_bacteria_per_ko) {
      v_show <- v[seq_len(max_bacteria_per_ko)]
      bact_txt <- paste(names(v_show), collapse = ", ")
    } else {
      bact_txt <- paste(names(v), collapse = ", ")
    }
    
    data.frame(
      KO = ko,
      KO_in_table = TRUE,
      n_bacteria_with_KO = length(v),
      copies_total = copies_total,
      bacteria = bact_txt,
      stringsAsFactors = FALSE
    )
  })
  
  do.call(rbind, out)
}


#' Build per-reaction KO:bacteria annotation lines for plot labels
#'
#' For each reaction in \code{rid2alts}, produces a character vector of
#' "KO: bac1, bac2, ..." lines that can be concatenated into vertex labels.
#'
#' @param rid2alts            Named list of KO alternatives per reaction.
#' @param profile             Profile list from \code{build_individual_ko_profile}.
#' @param ko_list             Character vector of KOs to annotate.
#' @param max_bacteria_shown  Cap on bacteria names shown per KO line.
#' @return                    Named list (reaction ID -> character vector of annotation lines).

build_reaction_ko_bacteria_lines <- function(rid2alts,
                                             profile,
                                             ko_list,
                                             max_bacteria_shown = 3) {
  ko_table <- get_ko_bacteria_support(
    ko_subset = ko_list,
    profile = profile,
    max_bacteria_per_ko = max_bacteria_shown
  )
  
  rownames(ko_table) <- ko_table$KO
  rid_lines <- list()
  
  for (rid in names(rid2alts)) {
    alts <- rid2alts[[rid]]
    kos <- sort(unique(unlist(alts)))
    kos <- intersect(kos, ko_list)
    
    if (!length(kos)) {
      rid_lines[[rid]] <- character(0)
      next
    }
    
    lines <- vapply(kos, function(ko) {
      if (!(ko %in% rownames(ko_table))) return(paste0(ko, ": -"))
      txt <- ko_table[ko, "bacteria"]
      if (!nzchar(txt)) return(paste0(ko, ": -"))
      paste0(ko, ": ", txt)
    }, character(1))
    
    rid_lines[[rid]] <- lines
  }
  
  rid_lines
}


# ==============================================================================
# 2. Reaction label helpers
# ==============================================================================


#' Build a named vector of KO label strings for each reaction
#'
#' Returns strings of the form "K00001+K00002 | K00003" summarizing which
#' KO alternatives can carry out each reaction.
#'
#' @param mod_entry  A parsed KEGG module list.
#' @return           Named character vector (reaction ID -> KO label string).
format_reaction_KO_labels <- function(mod_entry) {
  rid2alts <- parse_module_rid2kos(mod_entry)
  rids <- unique(names(rid2alts))
  out <- setNames(rep("", length(rids)), rids)
  
  for (rid in rids) {
    alts <- rid2alts[[rid]]
    if (is.null(alts) || !length(alts)) {
      out[rid] <- ""
      next
    }
    
    alt_str <- vapply(alts, function(req) {
      req <- req[nzchar(req)]
      if (!length(req)) return("")
      paste(req, collapse = "+")
    }, character(1))
    
    alt_str <- alt_str[nzchar(alt_str)]
    out[rid] <- if (!length(alt_str)) "" else paste(alt_str, collapse = " | ")
  }
  
  out
}


#' Compose full multi-line vertex labels for reaction nodes in a plot
#'
#' Optionally appends KO identifiers and per-KO bacteria annotations to each
#' reaction's base label, producing multi-line strings suitable for igraph
#' vertex labels.
#'
#' @param mod_entry           A parsed KEGG module list.
#' @param profile             Optional profile list (needed for bacteria lines).
#' @param ko_list             Optional character vector of present KO IDs.
#' @param show_ko_labels      Logical; include KO identifiers in the label.
#' @param show_bacteria_lines Logical; include KO:bacteria annotation lines.
#' @param max_bacteria_shown  Cap on bacteria names per KO line.
#' @return                    Named character vector (reaction ID -> full label).
format_reaction_labels_with_bacteria <- function(mod_entry,
                                                 profile = NULL,
                                                 ko_list = NULL,
                                                 show_ko_labels = TRUE,
                                                 show_bacteria_lines = FALSE,
                                                 max_bacteria_shown = 3) {
  rid2alts <- parse_module_rid2kos(mod_entry)
  rids <- unique(names(rid2alts))
  out <- setNames(rep("", length(rids)), rids)
  
  reaction_ko_bacteria_lines <- NULL
  if (isTRUE(show_bacteria_lines) && !is.null(profile) && !is.null(ko_list)) {
    reaction_ko_bacteria_lines <- build_reaction_ko_bacteria_lines(
      rid2alts = rid2alts,
      profile = profile,
      ko_list = ko_list,
      max_bacteria_shown = max_bacteria_shown
    )
  }
  
  for (rid in rids) {
    parts <- c(rid)
    
    if (isTRUE(show_ko_labels)) {
      alts <- rid2alts[[rid]]
      if (!is.null(alts) && length(alts)) {
        alt_str <- vapply(alts, function(req) {
          req <- req[nzchar(req)]
          if (!length(req)) return("")
          paste(req, collapse = "+")
        }, character(1))
        
        alt_str <- alt_str[nzchar(alt_str)]
        if (length(alt_str)) {
          parts <- c(parts, paste(alt_str, collapse = " | "))
        }
      }
    }
    
    if (isTRUE(show_bacteria_lines) && !is.null(reaction_ko_bacteria_lines)) {
      lines <- reaction_ko_bacteria_lines[[rid]]
      if (!is.null(lines) && length(lines)) {
        parts <- c(parts, lines)
      }
    }
    
    out[rid] <- paste(parts, collapse = "\n")
  }
  
  out
}


# ==============================================================================
# 3. Graph layout
# ==============================================================================


#' Compute a fixed, jittered Sugiyama layout for a bipartite module graph
#'
#' Applies the Sugiyama layered layout algorithm and optionally adds a small
#' amount of Gaussian jitter to reduce node overlap.
#'
#' @param g_bip      An igraph bipartite graph.
#' @param seed       Random seed for reproducibility.
#' @param x_scale    Horizontal scaling factor.
#' @param y_scale    Vertical scaling factor (applied after flipping Y axis).
#' @param jitter_sd  Standard deviation of Gaussian jitter (0 = no jitter).
#' @return           A numeric matrix of 2D coordinates (rows = vertices).
prep_fixed_layout<-function(g_bip,
                            seed = 1,
                            x_scale = 0.85,
                            y_scale = 1.15,
                            jitter_sd = 0.002) {
  
  set.seed(seed)
  
  lay <- layout_with_sugiyama(g_bip)$layout
  
  lay[,2] <- -lay[,2]
  
  if (jitter_sd > 0) {
    lay <- lay + matrix(
      rnorm(length(lay), sd = jitter_sd),
      ncol = 2
    )
  }
  
  lay[,1] <- lay[,1] * x_scale
  lay[,2] <- lay[,2] * y_scale
  
  rownames(lay) <- V(g_bip)$name
  
  lay
}


format_reaction_labels_with_bacteria <- function(
    mod_entry,
    profile = NULL,
    ko_list = NULL,
    show_ko_labels = TRUE,
    show_bacteria_lines = FALSE,
    max_bacteria_shown = 3) {
  
  rid2alts <- parse_module_rid2kos(mod_entry)
  rids <- unique(names(rid2alts))
  
  # ------------------------------------------------------------
  # Build bacteria annotation lines in the original text format
  # ------------------------------------------------------------
  
  reaction_ko_bacteria_lines <- NULL
  
  if (isTRUE(show_bacteria_lines) &&
      !is.null(profile) &&
      !is.null(ko_list)) {
    
    reaction_ko_bacteria_lines <- build_reaction_ko_bacteria_lines(
      rid2alts = rid2alts,
      profile = profile,
      ko_list = ko_list,
      max_bacteria_shown = max_bacteria_shown
    )
  }
  
  
  # ------------------------------------------------------------
  # If bacteria are NOT shown, retain the original character
  # labels. This keeps the original behaviour unchanged.
  # ------------------------------------------------------------
  
  if (!isTRUE(show_bacteria_lines)) {
    
    out <- setNames(rep("", length(rids)), rids)
    
    for (rid in rids) {
      
      parts <- c(rid)
      
      if (isTRUE(show_ko_labels)) {
        
        alts <- rid2alts[[rid]]
        
        if (!is.null(alts) && length(alts)) {
          
          alt_str <- vapply(alts, function(req) {
            req <- req[nzchar(req)]
            if (!length(req)) return("")
            paste(req, collapse = "+")
          }, character(1))
          
          alt_str <- alt_str[nzchar(alt_str)]
          
          if (length(alt_str)) {
            lines[[length(lines) + 1]] <-
              call(
                "displaystyle",
                paste(alt_str, collapse = " | ")
              )
          }
        }
      }
      
      out[rid] <- paste(parts, collapse = "\n")
    }
    
    return(out)
  }
  
  
  # ------------------------------------------------------------
  # Helper:
  # convert a line such as
  #
  # K00971: Prevotella copri, Bacteroides ovatus
  #
  # into a plotmath expression in which only bacterial names
  # are italicised.
  # ------------------------------------------------------------
  
  bacteria_line_to_expression <- function(x) {
    
    # Separate KO from bacterial annotation
    pos <- regexpr(": ", x, fixed = TRUE)
    
    # Safety fallback
    if (pos < 0) {
      return(call("textstyle", x))
    }
    
    ko <- substr(x, 1, pos - 1)
    bact_txt <- substr(x, pos + 2, nchar(x))
    
    # Cases such as "Kxxxxx: -"
    if (!nzchar(bact_txt) || bact_txt == "-") {
      return(
        call(
          "paste",
          paste0(ko, ": "),
          bact_txt
        )
      )
    }
    
    bacteria <- strsplit(
      bact_txt,
      ", ",
      fixed = TRUE
    )[[1]]
    
    # Construct:
    #
    # paste("K00971: ",
    #       italic("Prevotella copri"),
    #       ", ",
    #       italic("Bacteroides ovatus"))
    
    args <- list(paste0(ko, ": "))
    
    for (i in seq_along(bacteria)) {
      
      args[[length(args) + 1]] <- call(
        "italic",
        bacteria[i]
      )
      
      if (i < length(bacteria)) {
        args[[length(args) + 1]] <- ", "
      }
    }
    
    call(
      "displaystyle",
      as.call(c(list(as.name("paste")), args))
    )
  }
  # ------------------------------------------------------------
  # Construct expression labels
  # ------------------------------------------------------------
  
  out <- vector("list", length(rids))
  names(out) <- rids
  
  for (rid in rids) {
    
    lines <- list(
      call(
        "displaystyle",
        rid
      )
    )
    
    # ---- KO rule line ----
    
    if (isTRUE(show_ko_labels)) {
      
      alts <- rid2alts[[rid]]
      
      if (!is.null(alts) && length(alts)) {
        
        alt_str <- vapply(alts, function(req) {
          req <- req[nzchar(req)]
          if (!length(req)) return("")
          paste(req, collapse = "+")
        }, character(1))
        
        alt_str <- alt_str[nzchar(alt_str)]
        
        if (length(alt_str)) {
          lines[[length(lines) + 1]] <-
            call(
              "displaystyle",
              paste(alt_str, collapse = " | ")
            )
        }
      }
    }
    
    
    # ---- bacteria lines ----
    
    if (!is.null(reaction_ko_bacteria_lines)) {
      
      bact_lines <- reaction_ko_bacteria_lines[[rid]]
      
      if (!is.null(bact_lines) && length(bact_lines)) {
        
        for (x in bact_lines) {
          
          lines[[length(lines) + 1]] <-
            bacteria_line_to_expression(x)
        }
      }
    }
    
    
    # ----------------------------------------------------------
    # Combine individual lines vertically using atop()
    #
    # atop(line1,
    #      atop(line2,
    #           line3))
    # ----------------------------------------------------------
    
    expr <- lines[[length(lines)]]
    
    if (length(lines) > 1) {
      
      for (i in rev(seq_len(length(lines) - 1))) {
        
        expr <- call(
          "atop",
          lines[[i]],
          expr
        )
      }
    }
    
    out[[rid]] <- expr
  }
  
  out
}

# ==============================================================================
# 4. Module activity overlay
# ==============================================================================


#' Plot a module bipartite graph with reaction/compound status overlay
#'
#' Renders the module's compound-reaction graph with vertices colored by
#' their execution/activity status and edges colored by reachability.
#' Optionally overlays KO labels and per-KO bacteria annotations.
#'
#' Color scheme for reaction vertices:
#' \itemize{
#'   \item \strong{palegreen3} — on a complete runnable path
#'   \item \strong{khaki1}     — locally executable but not on a complete path
#'   \item \strong{orange}     — active by KO but substrate-blocked
#'   \item \strong{tomato}     — inactive due to missing KO
#'   \item \strong{plum}       — inactive because reaction has no KO mapping
#'   \item \strong{grey90}     — other / unreachable
#' }
#'
#' @param mc                   Module cache entry.
#' @param res_reach            Result from \code{evaluate_module_reachability}.
#' @param layout_mat           Optional pre-computed layout matrix.
#' @param seed                 Random seed for layout (if \code{layout_mat} is \code{NULL}).
#' @param compound_size        igraph vertex size for compound nodes.
#' @param reaction_size        igraph vertex size for reaction nodes.
#' @param compound_label_cex   Character expansion for compound labels.
#' @param reaction_label_cex   Character expansion for reaction labels.
#' @param reaction_label_dist  Label distance from reaction node centre.
#' @param reaction_label_degree Angle (radians) for reaction label placement.
#' @param curved               Edge curvature passed to igraph::plot.
#' @param show_ko_labels       Logical; show KO identifiers on reaction nodes.
#' @param show_bacteria_lines  Logical; show per-KO bacteria lines on reaction nodes.
#' @param profile              Optional profile list (required for bacteria lines).
#' @param ko_list              Optional KO vector (required for bacteria lines).
#' @param max_bacteria_shown   Cap on bacteria names per KO annotation line.
#' @param show_legends         Logical; draw the status legend.
#' @return                     Invisibly returns a list with \code{graph},
#'                             \code{layout}, \code{reaction_status}, and
#'                             \code{reachable_compounds}.
plot_module_overlay <- function(mc,
                                res_reach,
                                layout_mat = NULL,
                                seed = 42,
                                x_scale = 0.85,
                                y_scale = 1.15, 
                                jitter_sd = 0.002,
                                compound_size = 12,
                                reaction_size = 8,
                                reaction_height = 8,
                                compound_label_cex = 0.60,
                                reaction_label_cex = 0.52,
                                reaction_label_dist = 1.15,
                                reaction_label_degree = 0,
                                curved = 0.15,
                                show_ko_labels = TRUE,
                                show_bacteria_lines = FALSE,
                                profile = NULL,
                                ko_list = NULL,
                                max_bacteria_shown = 3,
                                show_legends = TRUE,
                                rescale = TRUE, 
                                asp = NA) {
  
  mod_entry <- mc$mod
  g <- build_bipartite_from_module_entry(mod_entry)$graph
  
  vname <- V(g)$name
  vtype <- V(g)$vtype
  is_rx <- vtype == "reaction"
  is_c  <- vtype == "compound"
  
  # Compute or apply layout
  if (!is.null(layout_mat)) {
    lay <- layout_mat[vname, , drop = FALSE]
  } else {
    lay <- prep_fixed_layout(
      g,
      seed = seed,
      x_scale = x_scale,
      y_scale = y_scale,
      jitter_sd = jitter_sd
    )
    lay <- lay[vname, , drop = FALSE]
  }
  
  # Base labels: use compound names where available
  label_vec <- if (!is.null(V(g)$label)) V(g)$label else vname
  
  if (isTRUE(show_ko_labels)) {
    rid2ko_label <- format_reaction_KO_labels(mod_entry)
    rx_lab <- vname[is_rx]
    ko_txt <- rid2ko_label[rx_lab]
    ko_txt[is.na(ko_txt)] <- ""
    
    label_vec[is_rx] <- ifelse(
      nzchar(ko_txt),
      paste0(rx_lab, "\n", ko_txt),
      rx_lab
    )
  } else {
    label_vec[is_rx] <- vname[is_rx]
  }
  
  # Optionally replace reaction labels with full KO + bacteria annotation
  reaction_label_map <- format_reaction_labels_with_bacteria(
    mod_entry = mod_entry,
    profile = profile,
    ko_list = ko_list,
    show_ko_labels = show_ko_labels,
    show_bacteria_lines = show_bacteria_lines,
    max_bacteria_shown = max_bacteria_shown
  )
  
  rx_lab <- vname[is_rx]
  
  if (isTRUE(show_bacteria_lines)) {
    
    # Expressions cannot safely be stored in an ordinary
    # character vector, therefore use a list of labels.
    label_vec <- as.list(label_vec)
    
    for (rid in rx_lab) {
      idx <- match(rid, vname)
      label_vec[[idx]] <- reaction_label_map[[rid]]
    }
    
  } else {
    
    rx_full_labels <- reaction_label_map[rx_lab]
    rx_full_labels[is.na(rx_full_labels)] <- rx_lab
    label_vec[is_rx] <- rx_full_labels
  }
  
  # Vertex shapes and sizes
  shape_vec <- ifelse(is_rx, "rectangle", "circle")
  
  # vertex.size controls width
  size_vec <- ifelse(
    is_rx,
    reaction_size,
    compound_size
  )
  
  # vertex.size2 controls height for rectangles
  size2_vec <- ifelse(
    is_rx,
    reaction_height,
    compound_size
  )
  
  # Extract per-reaction status flags from reachability result
  rt <- res_reach$reaction_table
  rownames(rt) <- rt$reaction
  rx_names <- vname[is_rx]
  
  activeR   <- rt[rx_names, "active_by_KO", drop = TRUE]
  execLocal <- rt[rx_names, "executed_local", drop = TRUE]
  onRoute   <- rt[rx_names, "on_complete_route", drop = TRUE]
  blocked   <- rt[rx_names, "blocked_reason", drop = TRUE]
  
  activeR[is.na(activeR)] <- FALSE
  execLocal[is.na(execLocal)] <- FALSE
  onRoute[is.na(onRoute)] <- FALSE
  blocked[is.na(blocked)] <- ""
  
  # Assign reaction status category
  rx_status <- rep("other", length(rx_names))
  names(rx_status) <- rx_names
  
  rx_status[activeR & !execLocal & blocked == ""] <- "substrate_blocked"
  rx_status[execLocal & !onRoute & blocked == ""] <- "executed_local_only"
  rx_status[onRoute & blocked == ""] <- "on_complete_route"
  rx_status[blocked == "KO_missing"] <- "KO_missing"
  rx_status[blocked == "KO_rule_unmapped"] <- "KO_rule_unmapped"
  
  # Propagate reachable compounds from executed reactions
  availC <- unique(res_reach$seed_compounds)
  
  executed_rx <- names(rx_status)[
    rx_status %in% c("executed_local_only", "on_complete_route")
  ]
  
  if (length(executed_rx)) {
    parsed_local <- mc$parsed[executed_rx]
    
    local_products <- unique(unlist(lapply(parsed_local, function(x) {
      if (is.null(x)) {
        character(0)
      } else {
        x$products
      }
    })))
    
    availC <- unique(c(availC, local_products))
  }
  
  all_products <- unique(unlist(lapply(mc$parsed, function(x) {
    if (is.null(x)) {
      character(0)
    } else {
      x$products
    }
  })))
  
  input_only <- setdiff(
    res_reach$seed_compounds,
    all_products
  )
  
  # Identify compounds related to substrate-blocked reactions
  blocked_rx_names <- names(rx_status)[
    rx_status == "substrate_blocked"
  ]
  
  blocked_related_compounds <- unique(unlist(
    lapply(blocked_rx_names, function(rid) {
      cp <- mc$parsed[[rid]]
      
      if (is.null(cp)) {
        return(character(0))
      }
      
      unique(c(
        cp$substrates,
        cp$products
      ))
    })
  ))
  
  blocked_related_compounds <- setdiff(
    blocked_related_compounds,
    availC
  )
  
  # Assign vertex colors
  col_vec <- rep("grey90", vcount(g))
  
  col_vec[is_c] <- "grey90"
  col_vec[
    is_c & (vname %in% blocked_related_compounds)
  ] <- "moccasin"
  col_vec[
    is_c & (vname %in% availC)
  ] <- "lightsteelblue"
  col_vec[
    is_c & (vname %in% input_only)
  ] <- "pink"
  
  idx_rx <- which(is_rx)
  
  col_vec[idx_rx] <- "grey90"
  col_vec[idx_rx][
    rx_status == "substrate_blocked"
  ] <- "orange"
  col_vec[idx_rx][
    rx_status == "executed_local_only"
  ] <- "khaki1"
  col_vec[idx_rx][
    rx_status == "on_complete_route"
  ] <- "palegreen3"
  col_vec[idx_rx][
    rx_status == "KO_missing"
  ] <- "tomato"
  col_vec[idx_rx][
    rx_status == "KO_rule_unmapped"
  ] <- "plum"
  
  # Highlight seed and terminal compounds with colored frames
  frame_col <- rep("black", vcount(g))
  frame_w   <- rep(1, vcount(g))
  
  idx_in <- match(
    res_reach$seed_compounds,
    vname
  )
  
  idx_in <- idx_in[!is.na(idx_in)]
  
  if (length(idx_in)) {
    frame_col[idx_in] <- "firebrick2"
    frame_w[idx_in] <- 2.5
  }
  
  idx_term <- match(
    res_reach$terminal_compounds,
    vname
  )
  
  idx_term <- idx_term[!is.na(idx_term)]
  
  if (length(idx_term)) {
    frame_col[idx_term] <- "purple"
    frame_w[idx_term] <- 2.5
  }
  
  # Edge styling: dashed for substrate->reaction,
  # solid for reaction->compound
  ends_mat <- ends(g, E(g))
  
  tail_type <- vtype[
    match(ends_mat[, 1], vname)
  ]
  
  head_type <- vtype[
    match(ends_mat[, 2], vname)
  ]
  
  elty <- rep("solid", ecount(g))
  
  elty[
    tail_type == "compound" &
      head_type == "reaction"
  ] <- "dashed"
  
  arrow_mode <- rep(1, ecount(g))
  
  is_sub <- elty == "dashed"
  
  arrow_mode[is_sub] <- ifelse(
    head_type[is_sub] == "reaction",
    2,
    1
  )
  
  arrow_mode[!is_sub] <- ifelse(
    head_type[!is_sub] == "compound",
    2,
    1
  )
  
  # Color edges by whether their tail node is reachable
  tail_name <- ends_mat[, 1]
  
  tail_reachable <- rep(
    FALSE,
    ecount(g)
  )
  
  tail_reachable[
    tail_name %in% availC
  ] <- TRUE
  
  tail_reachable[
    tail_name %in% names(rx_status) &
      rx_status[tail_name] %in%
      c("executed_local_only", "on_complete_route")
  ] <- TRUE
  
  ecolor <- ifelse(
    tail_reachable,
    "black",
    "grey75"
  )
  
  ewidth <- ifelse(
    tail_reachable,
    0.9,
    0.6
  )
  
  # Assign all computed attributes to the graph
  V(g)$plot_label  <- label_vec
  V(g)$shape       <- shape_vec
  V(g)$size        <- size_vec
  V(g)$size2       <- size2_vec
  V(g)$color       <- col_vec
  V(g)$frame.color <- frame_col
  V(g)$frame.width <- frame_w
  
  E(g)$lty        <- elty
  E(g)$arrow.mode <- arrow_mode
  E(g)$color      <- ecolor
  E(g)$width      <- ewidth
  
  # Label properties
  v_label_dist <- rep(
    0,
    vcount(g)
  )
  
  v_label_deg <- rep(
    0,
    vcount(g)
  )
  
  v_label_cex <- rep(
    compound_label_cex,
    vcount(g)
  )
  
  v_label_dist[is_rx] <- reaction_label_dist
  v_label_deg[is_rx]  <- reaction_label_degree
  v_label_cex[is_rx]  <- reaction_label_cex
  
  # Plot graph
  plot(
    g,
    layout = lay,
    vertex.label = label_vec,
    vertex.label.cex = v_label_cex,
    vertex.label.color = "black",
    vertex.label.dist = v_label_dist,
    vertex.label.degree = v_label_deg,
    vertex.color = V(g)$color,
    vertex.frame.color = V(g)$frame.color,
    vertex.frame.width = V(g)$frame.width,
    vertex.size = V(g)$size,
    vertex.size2 = V(g)$size2,
    vertex.shape = V(g)$shape,
    edge.color = E(g)$color,
    edge.width = E(g)$width,
    edge.lty = E(g)$lty,
    edge.arrow.size = 0.35,
    edge.arrow.mode = E(g)$arrow.mode,
    edge.curved = curved,
    rescale = rescale,
    asp = asp
  )
  
  # Draw status legend
  if (isTRUE(show_legends)) {
    legend(
      "topleft",
      inset = 0.02,
      bg = "white",
      box.col = "grey40",
      cex = 0.75,
      
      legend = c(
        "Reaction on complete route",
        "Reaction locally executable only",
        "Reaction substrate-blocked",
        "Reaction inactive (KO missing)",
        "Reaction inactive (KO unmapped)",
        "Locally reachable compound",
        "Compound near substrate block",
        "Unreachable compound",
        "Input-only compound",
        "Substrate -> Reaction",
        "Reaction -> Compound",
        "Seed/input compound",
        "Terminal compound"
      ),
      
      pch = c(
        15, 15, 15, 15, 15,
        16, 16, 16, 16,
        NA, NA,
        21, 21
      ),
      
      pt.bg = c(
        "palegreen3",
        "khaki1",
        "orange",
        "tomato",
        "plum",
        "lightsteelblue",
        "moccasin",
        "grey90",
        "pink",
        NA,
        NA,
        "white",
        "white"
      ),
      
      col = c(
        "palegreen3",
        "khaki1",
        "orange",
        "tomato",
        "plum",
        "lightsteelblue",
        "moccasin",
        "grey90",
        "pink",
        "black",
        "black",
        "firebrick2",
        "purple"
      ),
      
      lty = c(
        rep(NA, 9),
        "dashed",
        "solid",
        NA,
        NA
      ),
      
      lwd = c(
        rep(NA, 9),
        2,
        2,
        2.5,
        2.5
      ),
      
      pt.cex = c(
        rep(1.3, 5),
        rep(1.2, 4),
        NA,
        NA,
        1.4,
        1.4
      )
    )
  }
  
  invisible(list(
    graph = g,
    layout = lay,
    reaction_status = rx_status,
    reachable_compounds = availC
  ))
}
