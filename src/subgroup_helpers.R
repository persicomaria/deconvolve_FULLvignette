.internal_format_selection <- function(x, suffix) {
  if (length(x) == 0) return(x)
  paste0(x, "_", suffix)
}

.internal_prepare_subgroups <- function(shrd, hat_spcfc, ref_spcfc, hat_xtrs, start_spcfc) {
  subgroups <- c(rep('hat_shrd', length(shrd)),
                 rep('hat_spcfc', length(hat_spcfc)),
                 rep('start_shrd', length(shrd)),
                 rep('start_spcfc', length(start_spcfc)),
                 rep('ref_shrd', length(shrd)),
                 rep('ref_spcfc', length(ref_spcfc)))
  
  if (length(hat_xtrs) > 0) {
    tmp <- rep('hat_xtrs', length(hat_xtrs))
    names(tmp) <- paste0(hat_xtrs, "_hat")
    subgroups <- c(subgroups, tmp)
  }
  
   # 🔥 SAFE version: direct mapping, no get()
  subgroup_vectors <- list(
    hat_shrd = shrd,
    hat_spcfc = hat_spcfc,
    start_shrd = shrd,
    start_spcfc = start_spcfc,
    ref_shrd = shrd,
    ref_spcfc = ref_spcfc,
    hat_xtrs = hat_xtrs
  )

  namsSbg <- unlist(lapply(unique(subgroups), function(i) {
    paste0(subgroup_vectors[[i]], "_", strsplit(i, "_")[[1]][1])
  }))
  names(subgroups) <- namsSbg
  
  return(subgroups)
}