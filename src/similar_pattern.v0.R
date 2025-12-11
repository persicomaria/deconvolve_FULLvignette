
### find an exact pattern has been painful and disappointing...biology does not work in this way....
### let's go in search of similar patterns...

similar_pattern <- function(pattern1, pattern2, min_overlap = 0.4) {
  inter <- length(intersect(pattern1, pattern2))
  union <- length(union(pattern1, pattern2))
  if (union == 0) return(FALSE)
  (inter / union) >= min_overlap
}

# Example: find individuals sharing partially similar pattern with hea1’s C00014
#target_pattern <- metabolite_bact_patterns$hea1_pat17[[1]][["C00014"]]

target_pattern <-listOfHash_metab_patterns$hea1_pat17[["C00014"]]
#listOfHash_metab_patterns[-1]
#$hea2_pat1
#<hash> containing 22 key-value pair(s).
#C00014 : 1278306     405566      562982      596315      UP000307517
#C00021 : 1278306     405566      562982      596315      UP000307517
#C00022 : 1278306     UP000307517
#C00024 : 405566
#C00025 : 1278306     405566      562982      596315      UP000307517
# ...
#$hea3_pat9
#<hash> containing 18 key-value pair(s).
#C00014 : 1256225 469602  562982
#C00021 : 1256225 469602  562982
#C00025 : 469602 562982
#C00031 : 1256225
#C00073 : 1256225 469602  562982



inds <- names(which(partial_hits))#c("hea8_pat10", "hea10_pat13", "hea17_pat1", "hea30_pat10")
met <- "C00014"

# Extract the bacterial sets for that metabolite
patterns <- lapply(listOfHash_metab_patterns[inds], function(h) h[[met]])
patterns

#$hea8_pat10
#[1] "1278306" "405566"  "411465"  "457405"  "469616"  "556263"  "562982"  "596315"  "706433"

#$hea10_pat13
#[1] "1278306" "1408260" "411465"  "562982"  "596315"  "706433"

#$hea17_pat1
#[1] "1122984"     "1256225"     "1278306"     "1408260"     "316435"      "326425"      "469616"      "596315"
#[9] "UP000307517"

#$hea30_pat10
#[1] "242619" "469605" "469616" "556263" "562982" "596315" "706433"
# by doing this listOfHash_metab_patterns[-1], you remove the first name (for example you remove "hea2_pat1" from the list of indi that before included "hea2_pat1")
partial_hits <- sapply(listOfHash_metab_patterns[-1], function(h) {
  any(vapply(values(h), function(p) similar_pattern(p, target_pattern, 0.4), logical(1)))
})

which(partial_hits)
#hea8_pat10 hea10_pat13  hea17_pat1 hea30_pat10
#      7           9          16          29
names(which(partial_hits))
