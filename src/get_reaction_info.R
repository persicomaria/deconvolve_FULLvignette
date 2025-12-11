#library(KEGGREST)
#library(dplyr)
#library(tibble)

get_reaction_info <- function(rn, cache_env, sleep=0.4, verbose=TRUE) {
  # Check cache
  if (!is.null(cache_env[[rn]])) {
    return(cache_env[[rn]])
  }
  
  # Query KEGG (safe)
  key <- paste0("rn:", rn)
  res <- tryCatch(keggGet(key), error=function(e) NULL)
  
  # If empty return placeholder
  if (is.null(res) || length(res)==0) {
    out <- tibble(
      rn = rn,
      EC = NA_character_,
      equation = NA_character_,
      definition = NA_character_
    )
    cache_env[[rn]] <- out
    return(out)
  }
  
  x <- res[[1]]
  
  EC <- if(!is.null(x$ENZYME)) paste(x$ENZYME, collapse=";") else NA_character_
  equation <- if(!is.null(x$EQUATION)) x$EQUATION else NA_character_
  definition <- if(!is.null(x$DEFINITION)) x$DEFINITION else NA_character_
  
  out <- tibble(
    rn = rn,
    EC = EC,
    equation = equation,
    definition = definition
  )
  
  # Save to cache
  cache_env[[rn]] <- out
  
  if(verbose) message("Fetched: ", rn)
  Sys.sleep(sleep)
  return(out)
}
