# version 1 Wed 27 / Thurs 28-8-25

# usage examples
#mymatrix <- matrix(
#  1:12, 
#  nrow = 4, 
#  ncol = 3, 
#  dimnames = list(c("a","b","c","d"), c("A","B","C"))
#)

#find_value(gap_dRef_dStart_matrix, 12.64509)


find_value(mymatrix, 12)



find_value <- function(m, val, tol = 1e-8) {
  # Flatten matrix
  vec <- as.vector(m)
  
  # Find closest index
  idx <- which.min(abs(vec - val))
  
  # Check if it's within tolerance
  if (abs(vec[idx] - val) > tol) {
    warning("No value found within tolerance")
    return(NULL)
  }
  
  # Map back to row/col
  coords <- arrayInd(idx, dim(m))
  
  list(
    row = rownames(m)[coords[1]],
    col = colnames(m)[coords[2]],
    value = m[coords[1], coords[2]],
    index = idx
  )
}
