
# step 2
kos <- rownames(kosbyspe)
library(hash)
library(stringr)
h <- list()

for (col in colnames(kosbyspe)) {
  
  # KOs present in the column
  present_kos <- kos[kosbyspe[, col] > 0]
  
  # Look up modules for each present KO
  mods <- unique(unlist(ko2module[present_kos], use.names = FALSE))
  
  # Build desired string: "module_KO"
  assoc <- unlist(
    lapply(mods, function(m) paste(m, kosInkeggModID[[m]], sep = "_"))
  )
  tmp<-stringr::str_split_fixed(assoc, "_",2)[,2]
  assoc_restricted_kos_completeness_of_bact<- tmp[tmp %in%  present_kos] 
  # store in hash
  h[[col]] <- assoc_restricted_kos_completeness_of_bact #assoc
}
h[["242619"]]