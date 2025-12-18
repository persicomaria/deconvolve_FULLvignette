build_numeric_matrix <- function(mat) {
  
  tcat_levels <- c(
    "NegmoreNeg" = -2,
    "NeglessNeg" = -1,
    "Neg0"       = -0.5,
    "No change"  = 0,
    "0Pos"       = 0.5,
    "PoslessPos" = 1,
    "PosmorePos" = 2
  )
  
  
  
  apply(mat, c(1, 2), function(x) tcat_levels[x])
}
