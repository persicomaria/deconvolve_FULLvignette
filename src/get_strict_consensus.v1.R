#usage
# example usage with extracting metab as keys (so looking for consensu at level of bacterial sets)
# consensus bact in all metabs for tCat X
# example individuals showing a partial pattern for the same metabolite
inds <- indiStringPairs#c("hea8_pat10", "hea10_pat13", "hea17_pat1", "hea30_pat10")

# pick one metabolite for demonstration
met <- "C00014"
tCat<-"0Pos"
# --- single example ---
example_row <- get_strict_consensus(met, inds, listOfHash_metab_patterns,tCat)
print(example_row)


# keep only rows where a strict consensus was found
results <- results[!sapply(results$strict_consensus_bacteria, is.na), ]

# show the table
print(results, row.names = FALSE)
#transitionCategory metabolite                                     strict_consensus_bacteria
#0Pos     C00026                                                        411465
#0Pos     C00091                                       1122984, 562982, 596315
#0Pos     C00191                                                   UP000307517
#0Pos     C00111                                               1408260, 252598
#0Pos     C00103                                                       1408260
#0Pos     C00169                                469616, 556263, 562982, 596315
#0Pos     C15972                                                        562982
#0Pos     C00046                                                        316435
#0Pos     C00119 1122984, 1278306, 316435, 469617, 562982, 596315, UP000307517
#0Pos     C00979                                                        405566
#0Pos     C00074                                           562982, UP000307517
#0Pos     C00048                               2100482, 405566, 469617, 469618
#0Pos     C00019                                                       1123263
#0Pos     C00199                                      1256225, 1408260, 316435
#0Pos     C22150                                       1278306, 556263, 706433
#0Pos     C00042                                       1278306, 405566, 562982
#0Pos     C15973                                                        242619
#0Pos     C00037                                                        596315
#0Pos     C00041                               1278306, 405566, 562982, 596315
#0Pos     C04832                                               1122984, 469618
#individuals_present_in
#hea1_pat17, hea10_pat13, hea18_pat9
#hea1_pat17
#hea2_pat1, hea25_pat1
#hea4_pat8
#hea7_pat6, hea24_pat6, hea27_pat6
#hea8_pat10, hea30_pat10
#hea9_pat1, hea14_pat1, hea23_pat11, hea27_pat6, hea27_pat8
#hea11_pat18, hea17_pat1, hea19_pat1, hea20_pat9, hea26_pat8, hea32_pat8
#hea11_pat18
#hea13_pat1
#hea14_pat1, hea20_pat9
#hea16_pat10
#hea18_pat9
#hea19_pat1
#hea20_pat9
#hea23_pat11
#hea23_pat11
#hea30_pat10
#hea27_pat8
#hea27_pat8

# --- general case across all metabolites ---
# gather all unique metabolites in those individuals
all_mets <- unique(unlist(lapply(listOfHash_metab_patterns[inds], keys)))

results <- do.call(rbind, lapply(all_mets, function(m) {
  get_strict_consensus(m, inds, listOfHash_metab_patterns,tCat)
}))

# transition category of interest
transitionCategory <- "0Pos"
############################################### FUNCTION DEFINITION ##############################ààà
# function computing strict consensus and presence
get_strict_consensus <- function(metabolite, inds, pattern_list,tCat) {
  # extract bacterial sets for the metabolite across selected individuals
  patterns <- lapply(pattern_list[inds], function(h) h[[metabolite]])
  patterns <- patterns[!sapply(patterns, is.null)]
  if (length(patterns) == 0) return(NULL)

  strict <- Reduce(intersect, patterns)
  if (length(strict) == 0) return(NULL)

  present_in <- names(patterns)
  data.frame(
    transitionCategory = tCat,
    metabolite = metabolite,
    strict_consensus_bacteria = paste(strict, collapse = ", "),
    individuals_present_in = paste(present_in, collapse = ", "),
    stringsAsFactors = FALSE
  )
}
######################################## end for FUNCTION DEFINITION ###############################

# example usage with extracting bact as keys (so looking for consensu at level of metabolite sets)
# consensus metabolites in all bact
all_bacts <- unique(unlist(lapply(listOfHash_bact_patterns[inds], keys)))

results <- do.call(rbind, lapply(all_bacts, function(b) {
  get_strict_consensus(b, inds, listOfHash_bact_patterns,tCat)
}))

str(results)

# keep only rows where a strict consensus was found
# CHANGE IN FUNCTION DEFINITION : strict_consensus_bacteria MUST BE strict_consensus_METABOLITES
results <- results[!sapply(results$strict_consensus_bacteria, is.na), ]

# show the table
print(results, row.names = FALSE)
#> print(results, row.names = FALSE)
#transitionCategory  metabolite
#        0Pos     1042402
#        0Pos     1122984
#        0Pos     1256225
#        0Pos     1408260
#        0Pos      411465
#        0Pos      469616
#...
#strict_consensus_bacteria<< wrong , should be stric cons metabolite
#C00014, C00021, C00031, C00073, C00124, C00140, C00221, C00270, C00390, C00620, C05198
#C00014, C00021, C00031, C00073, C00124, C00138, C00221, C00620, C05198
#C00014, C00021, C00031, C00073, C00124, C00221, C00620, C05198
#C00014, C00021, C00031, C00073, C00124, C00138, C00221, C00620, C05198
#C00014, C00021, C00025, C00073, C00138, C00342, C00390, C00620, C05198
#C00014, C00021, C00031, C00073, C00138, C00620, C05198
#...
#individuals_present_in
#hea1_pat17, hea9_pat1, hea14_pat1, hea25_pat1, hea32_pat8
#hea1_pat17, hea6_pat1, hea11_pat18, hea17_pat1, hea28_pat8, hea27_pat8
#hea1_pat17, hea3_pat9, hea13_pat1, hea15_pat9, hea17_pat1, hea18_pat9, hea19_pat1, hea28_pat8, hea29_pat8, hea31_pat8
#hea1_pat17, hea4_pat8, hea6_pat1, hea7_pat6, hea9_pat1, hea10_pat13, hea14_pat1, hea17_pat1, hea18_pat9, hea19_pat1, hea21_pat11, hea24_pat6, hea27_pat6
#hea1_pat17, hea8_pat10, hea10_pat13, hea18_pat9
#hea1_pat17, hea4_pat8, hea5_pat9, hea6_pat1, hea8_pat10, hea12_pat10, hea17_pat1, hea30_pat10
#hea17_pat1, hea20_pat9, hea30_pat10, hea27_pat8

