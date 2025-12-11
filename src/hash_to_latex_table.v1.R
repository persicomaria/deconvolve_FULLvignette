#library(hash)
#library(stringr)
#library(xtable)

# Function to convert a hash to a LaTeX-ready data.frame
hash_to_latex_table <- function(h, return_xtable = TRUE, sort_result = TRUE) {
  if (!inherits(h, "hash")) stop("Input must be a hash object")
  
  #@@
  #h<-hNegPos#h0Neg#hNoChange#listOfRes[["listOfH"]][[tCat]]
  
  results <- data.frame(
    Metabolite = character(),
    Bacterium = character(),
    Individual = character(),
    stringsAsFactors = FALSE
  )
  
  
  for (k in keys(h)) {
    
    #@@
    #k<-"C00188_hea1"
    
    # Split key into Metabolite and Individual
    parts <- strsplit(k, "_")[[1]]
    if (length(parts) < 2) next  # skip malformed keys
    
    
    metabolite <- parts[1]
    individual <- parts[2]
    
    bacteria<-h[[k]]
    # Split values by whitespace
    #bacteria <- strsplit(h[[k]], "\\s+")[[1]] # "\\s+"
    #bacteria <- bacteria[bacteria != ""]  # Remove empty tokens
    
    if (length(bacteria) > 0) {
      rows <- data.frame(
        Metabolite = rep(metabolite, length(bacteria)),
        Bacterium = bacteria,
        Individual = rep(individual, length(bacteria)),
        stringsAsFactors = FALSE
      )
      results <- rbind(results, rows)
    }
  }
  
  if (sort_result) {
    results <- results[order(results$Metabolite, results$Individual), ]
  }
  
  if (return_xtable) {
    return(xtable(results), include.rownames = FALSE)
  } else {
    return(results)
  }
}
