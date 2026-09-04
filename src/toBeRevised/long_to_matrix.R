## ============================================================================
##  long_to_matrix()
##
##  Base-R reshape of a long data frame into a wide numeric matrix.
##  rownames = unique row_col values, colnames = unique col_col values.
##  Cells not present in `df` are filled with `fill` (default 0).
## ============================================================================

long_to_matrix <- function(df, row_col, col_col, val_col, fill = 0) {
  rows <- unique(df[[row_col]])
  cols <- unique(df[[col_col]])
  mat  <- matrix(fill, nrow = length(rows), ncol = length(cols),
                 dimnames = list(rows, cols))
  ir <- match(df[[row_col]], rows)
  ic <- match(df[[col_col]], cols)
  for (k in seq_len(nrow(df))) mat[ir[k], ic[k]] <- df[[val_col]][k]
  mat
}
