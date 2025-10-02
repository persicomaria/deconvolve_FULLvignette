.internal_check_required_fields <- function(deconvoluteRes) {
  required_fields <- c("wHat", "wStart", "wRef", "dRef", "dHat", "dStart", 
                       "shrd", "case.spcfc", "ref.spcfc")
  missing_fields <- setdiff(required_fields, names(deconvoluteRes))
  if (length(missing_fields) > 0) {
    stop(paste("deconvoluteRes is missing required fields:", paste(missing_fields, collapse = ", ")))
  }
}

.internal_unpack_deconvolute_res <- function(deconvoluteRes) {
  wHat <- as.vector(deconvoluteRes$wHat)
  names(wHat) <- names(deconvoluteRes$wHat)
  
  dHat <- deconvoluteRes$dHat
  if (is.matrix(dHat)) {
    dHat_temp <- as.vector(dHat)
    names(dHat_temp) <- rownames(dHat)
    dHat <- dHat_temp
  }
  
  wstart.updated <- if (!is.null(deconvoluteRes$xtrs)) {
    tmp <- c(as.vector(deconvoluteRes$wStart), rep(0, length(deconvoluteRes$xtrs)))
    names(tmp) <- c(names(deconvoluteRes$wStart), deconvoluteRes$xtrs)
    tmp
  } else {
    deconvoluteRes$wStart
  }
  
  list(
    wHat = wHat,
    wStart = deconvoluteRes$wStart,
    wRef = deconvoluteRes$wRef,
    dRef = deconvoluteRes$dRef,
    dHat = dHat,
    dStart = deconvoluteRes$dStart,
    shrd = deconvoluteRes$shrd,
    hat_spcfc = deconvoluteRes$case.spcfc,
    ref_spcfc = deconvoluteRes$ref.spcfc,
    hat_xtrs = deconvoluteRes$xtrs,
    wstart.updated = wstart.updated
  )
}
