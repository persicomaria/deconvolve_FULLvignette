
extract_module_names <- function(x, ids) {
  out <- vector("list", length(ids))
  k <- 0L
  
  for (i in seq_along(x)) {
    entry <- as.character(x[[i]][[1]]$ENTRY)
    
    if (entry %in% ids) {
      k <- k + 1L
      out[[k]] <- list(
        index = i,
        module_id = entry,
        module_name = x[[i]][[1]]$NAME
      )
    }
  }
  
  if (k == 0L)
    stop("None of the requested module IDs were found")
  
  do.call(rbind.data.frame, out[seq_len(k)])
}