.internal_check_s_matrix <- function(Smat, weights, expected, label) {
  # FIRST: Check for missing columns BEFORE subsetting!
  missing_cols <- setdiff(names(weights), colnames(Smat))
  
  if (length(missing_cols) > 0) {
    stop(simpleError(
      paste0("S matrix is missing required columns for ", label, 
             ": ", paste(missing_cols, collapse = ", "))
    ))
  }
  
  # ONLY THEN: Do the subsetting and matrix multiplication
  product <- as.numeric(Smat[, names(weights), drop = FALSE] %*% weights)
  
  # THEN: Check consistency
  if (!isTRUE(all(round(product,6)==round(expected,6)))) {
    stop(simpleError(
      paste0("❌ The S matrix you provided is not identical to the one used for ", label, "!")
    ))
  }
}


.internal_classify_transitions <- function(wSmatStart, wSmatHat) {
  classify_transition <- function(a, b) {
    if (a == b) {
      return("No change")
    } else if (a < 0 & b < 0) {
      return(ifelse(b > a, "NeglessNeg", "NegmoreNeg"))
    } else if (a < 0 & b >= 0) {
      return(ifelse(b > 0, "NegPos", "Neg0"))
    } else if (a == 0 & b != 0) {
      return(ifelse(b > 0, "0Pos", "0Neg"))
    } else if (a > 0 & b <= 0) {
      return(ifelse(b < 0, "PosNeg", "Pos0"))
    } else if (a > 0 & b > 0) {
      return(ifelse(b >= a, "PosmorePos", "PoslessPos"))
    } else {
      return("Unknown")
    }
  }
  matrix(
    mapply(classify_transition, wSmatStart, wSmatHat), 
    nrow = nrow(wSmatStart), 
    ncol = ncol(wSmatHat),
    dimnames = list(rownames(wSmatHat), colnames(wSmatHat))
  )
}
