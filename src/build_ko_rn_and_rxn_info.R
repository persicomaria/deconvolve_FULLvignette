# Main corrected function
build_ko_rn_and_rxn_info_v2 <- function(ko_ids,
                                        ko_chunk_size = 50,
                                        ko_sleep = 0.6,
                                        rxn_chunk_size = 50,
                                        rxn_sleep = 0.6,
                                        verbose = TRUE) {
  # sanitize KO list
  ko_ids <- unique(clean_ko_name(ko_ids))
  ko_ids <- ko_ids[!is.na(ko_ids) & nzchar(ko_ids)]
  if(length(ko_ids) == 0) stop("ko_ids is empty after cleaning.")
  
  # 1) KO -> RN with chunking
  ko_chunks <- chunk_vec(ko_ids, ko_chunk_size)
  ko2rn_accum <- list()
  if(verbose) message(sprintf("Querying %d KOs in %d chunks...", length(ko_ids), length(ko_chunks)))
  
  for(i in seq_along(ko_chunks)) {
    chunk <- ko_chunks[[i]]
    if(verbose) message(sprintf(" KO chunk %d/%d (n=%d)...", i, length(ko_chunks), length(chunk)))
    
    # call keggLink with explicit "ko:" prefix for each KO
    query_keys <- paste0("ko:", chunk)
    res_raw <- tryCatch(keggLink("rn", query_keys), error = function(e) {
      warning("keggLink failed on chunk ", i, ": ", conditionMessage(e)); return(NULL)
    })
    
    if(!is.null(res_raw) && length(res_raw) > 0) {
      # two possible formats: named vector or plain lines "ko:KXXXXX\trn:RXXXXX"
      if(!is.null(names(res_raw)) && any(nzchar(names(res_raw)))) {
        srcs <- sub("^ko:", "", names(res_raw))
        tgts <- sub("^rn:", "", as.character(res_raw))
        pairs <- data.frame(ko = srcs, rn = tgts, stringsAsFactors = FALSE)
      } else {
        lines <- as.character(res_raw)
        lines <- lines[nzchar(lines)]
        parts <- strsplit(lines, "\t")
        parts <- Filter(function(x) length(x) >= 2, parts)
        if(length(parts) > 0) {
          srcs <- vapply(parts, function(x) sub("^ko:", "", x[1]), FUN.VALUE = character(1))
          tgts <- vapply(parts, function(x) sub("^rn:", "", x[2]), FUN.VALUE = character(1))
          pairs <- data.frame(ko = srcs, rn = tgts, stringsAsFactors = FALSE)
        } else {
          pairs <- data.frame(ko = character(0), rn = character(0), stringsAsFactors = FALSE)
        }
      }
      # aggregate into ko2rn_accum
      if(nrow(pairs) > 0) {
        # for each ko, add rns
        for(j in seq_len(nrow(pairs))) {
          k <- pairs$ko[j]
          r <- pairs$rn[j]
          if(is.null(ko2rn_accum[[k]])) ko2rn_accum[[k]] <- character(0)
          ko2rn_accum[[k]] <- unique(c(ko2rn_accum[[k]], r))
        }
      }
    } # else no pairs returned for this chunk
    
    Sys.sleep(ko_sleep)
  }
  
  # Ensure every requested KO present (even if no RNs)
  missing_kos <- setdiff(ko_ids, names(ko2rn_accum))
  if(length(missing_kos) > 0) {
    for(k in missing_kos) ko2rn_accum[[k]] <- character(0)
  }
  
  # 2) Collect unique RN ids and fetch reaction info (in chunks)
  all_rn <- unique(unlist(ko2rn_accum))
  all_rn <- all_rn[!is.na(all_rn) & nzchar(all_rn)]
  if(verbose) message(sprintf("Found %d unique RN ids (will fetch in chunks)...", length(all_rn)))
  
  rn_info_tbl <- tibble(rn = character(0), EC = character(0), equation = character(0))
  if(length(all_rn) > 0) {
    rn_chunks <- chunk_vec(all_rn, rxn_chunk_size)
    for(i in seq_along(rn_chunks)) {
      chunk <- rn_chunks[[i]]
      if(verbose) message(sprintf(" RN chunk %d/%d (n=%d)...", i, length(rn_chunks), length(chunk)))
      
      # prefix with rn: to be safe
      query_keys <- paste0("rn:", chunk)
      res_rxn <- tryCatch(keggGet(query_keys), error = function(e) {
        warning("keggGet failed on RN chunk ", i, ": ", conditionMessage(e)); return(NULL)
      })
      
      if(!is.null(res_rxn) && length(res_rxn) > 0) {
        parsed_rows <- lapply(res_rxn, function(x) {
          # ENTRY may contain "R00746  Reaction"
          rn_id <- NA_character_
          if(!is.null(x$ENTRY)) {
            rn_id <- sub("\\s.*$", "", x$ENTRY)
            rn_id <- sub("^rn:", "", rn_id)
          } else if(!is.null(x$ENTRY)) rn_id <- as.character(x$ENTRY)
          
          # ENZYME or ENZYME field (some entries use ENZYME)
          ec_field <- NA_character_
          if(!is.null(x$ENZYME)) {
            # ENZYME can be a character vector of ECs
            ec_field <- paste(unique(as.character(x$ENZYME)), collapse = ";")
          } else if(!is.null(x$ENZYME)) {
            ec_field <- as.character(x$ENZYME)
          }
          
          # prefer EQUATION, fallback to DEFINITION
          eq <- NA_character_
          if(!is.null(x$EQUATION)) eq <- x$EQUATION else if(!is.null(x$DEFINITION)) eq <- x$DEFINITION
          
          tibble(rn = rn_id, EC = ifelse(is.na(ec_field), NA_character_, ec_field), equation = ifelse(is.null(eq), NA_character_, eq))
        })
        rn_info_tbl <- bind_rows(rn_info_tbl, bind_rows(parsed_rows))
      }
      
      Sys.sleep(rxn_sleep)
    }
    rn_info_tbl <- distinct(rn_info_tbl, rn, .keep_all = TRUE)
  } else {
    if(verbose) message("No RN IDs to fetch.")
  }
  
  return(list(ko2rn = ko2rn_accum, rn_info = rn_info_tbl))
}
