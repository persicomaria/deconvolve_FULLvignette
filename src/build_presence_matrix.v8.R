

build_presence_matrix <- function(bacteriaA, bacteriaB, h) {
  
  # --- Collect substrings for each category ---
  setA <- unique(unlist(h[bacteriaA], use.names = FALSE))
  setB <- unique(unlist(h[bacteriaB], use.names = FALSE))
  
  # --- Universe of substrings ---
  universe <- sort(unique(c(setA, setB)))
  
  # --- Presence/absence ---
  mat <- data.frame(
    substrings = universe,
    categoryA = as.integer(universe %in% setA),
    categoryB = as.integer(universe %in% setB),
    row.names = universe,
    stringsAsFactors = FALSE
  )
  
  return(mat)
}
#pm <- build_presence_matrix(
#  bacteriaA = "1002367",# set of ref specific not shared !
#  bacteriaB = "UP000307517",
#  h = h
#)
#View(pm)


