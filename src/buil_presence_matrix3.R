#my idea Tue 9-12-25
#evaluating patterns like "001", "010", "111" to detect metabolic contrast or overlap 
#across three organisms (or three groups of organisms).

#Patterns:
  
#  "100" → unique to pathogen → potential virulence- or infiltration-associated pathway.

#"011" → shared by commensals but missing in pathogen → pathogen lacks gut-essential metabolism.

#"111" → core metabolic functions required by all three organisms.

#"101" → something pathogen shares with one commensal but not the other — interesting for niche overlap.

##########################Generalized Presence Matrix for 3 Categories
##########################This supports one or multiple bacteria per category.

build_presence_matrix3 <- function(bacteriaA, bacteriaB, bacteriaC, h) {
  
  # Collect union of substrings for each category
  setA <- unique(unlist(h[bacteriaA], use.names = FALSE))
  setB <- unique(unlist(h[bacteriaB], use.names = FALSE))
  setC <- unique(unlist(h[bacteriaC], use.names = FALSE))
  
  # Universe of substrings
  universe <- sort(unique(c(setA, setB, setC)))
  
  # Build 01 presence matrix
  mat <- data.frame(
    substrings = universe,
    A = as.integer(universe %in% setA),
    B = as.integer(universe %in% setB),
    C = as.integer(universe %in% setC),
    row.names = universe,
    stringsAsFactors = FALSE
  )
  
  # Add pattern column like "001", "110", "101", etc.
  mat$pattern <- apply(mat[,c("A","B","C")], 1, paste, collapse = "")
  
  return(mat)
}

#Compare:
  
#  Category A: one pathogen

#Category B: one gut commensal

#Category C: another gut commensal

pm3 <- build_presence_matrix3(
  bacteriaA = "1278306",
  bacteriaB = "316435",
  bacteriaC = "1002367",
  h = h
)

#Extract metabolic contrasts quickly

#Exactly what you wanted:
  
  # All substrings present only in C
  only_C <- rownames(pm3)[pm3$pattern == "001"]

# Only in B
only_B <- rownames(pm3)[pm3$pattern == "010"]

# Only in A
only_A <- rownames(pm3)[pm3$pattern == "100"]

# Shared by all three
shared_ABC <- rownames(pm3)[pm3$pattern == "111"]

# Present in A and C but not B
AC_not_B <- rownames(pm3)[pm3$pattern == "101"]


#This becomes incredibly useful when comparing metabolic signatures.