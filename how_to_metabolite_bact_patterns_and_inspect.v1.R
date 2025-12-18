################################################### union of metabs  #################################################

fromLdgs.cmpds.revB.list <- lapply(fileNameListProcRes, function(fpath) {
  if (!file.exists(fpath)) {
    warning("File not found: ", fpath)
    return(NULL)
  }
  load(fpath)  # this loads object `result2`
  return(result2$final_variables_cmpds)
  
  
})
names(fromLdgs.cmpds.revB.list)
fromLdgs.cmpds.revB.list[["hea3_pat9"]]

dcvltnRes2tCatCollection <- setNames(
  
  lapply(names(fileNameListProcRes), function(ele) {
    fpath <- fileNameListProcRes[ele]
    
    if (!file.exists(fpath)) {
      warning("File not found: ", fpath)
      return(NULL)
    }
    
    load(fpath)  # loads 'result' into environment
    
    # === your code block ===
    dcvltn.tmp<-result2$wSmatDiffCateg
    
    
    return(dcvltn.tmp)
  })
  ,names(fileNameListProcRes)  # <-- assign names here
)
#

str(dcvltnRes2tCatCollection)

dcvltnRes2tCatCollection$hea1_pat17[1:6, 1:6]

cohort_wirbel<-dcvltnRes2tCatCollection
cohort_wirbel$hea1_pat17[1:6, 1:6]
#        1121101      1125630     1130798 1203611      1256908      1349822
#C00021 "PosmorePos" "Pos0"      "Pos0"  "PosmorePos" "PosmorePos" "PosmorePos"
#C00014 "PosmorePos" "Pos0"      "Pos0"  "PosmorePos" "PosmorePos" "PosmorePos"
#C00019 "NegmoreNeg" "Neg0"      "Neg0"  "NegmoreNeg" "NegmoreNeg" "NegmoreNeg"
#C00024 "NegmoreNeg" "Neg0"      "Neg0"  "NegmoreNeg" "NegmoreNeg" "NegmoreNeg"
#C00031 "PosmorePos" "Pos0"      "Pos0"  "PosmorePos" "PosmorePos" "PosmorePos"
#C00221 "PosmorePos" "No change" "Pos0"  "PosmorePos" "PosmorePos" "PosmorePos"
#mat<-cohort_wirbel$hea1_pat17
#tCat<-"0Pos"
#idx <- which(mat == tCat, arr.ind = TRUE)
#row col

library(hash)

tcats <- c(
  "No change","NeglessNeg","NegmoreNeg","NegPos","Neg0",
  "0Pos","0Neg","PosNeg","Pos0","PosmorePos","PoslessPos","Unknown"
)

metabolite_bact_patterns <- list()

for (tCat in tcats) {
  
  metabolite_bact_patterns[[tCat]] <- list()
  
  for (nam in names(cohort_wirbel)) {
    
    mat <- cohort_wirbel[[nam]]
    
    idx <- which(mat == tCat, arr.ind = TRUE)
    
    h_metab <- hash()
    h_bact  <- hash()
    
    if (nrow(idx) > 0) {
      for (i in seq_len(nrow(idx))) {
        met <- rownames(mat)[idx[i, 1]]
        bac <- colnames(mat)[idx[i, 2]]
        
        h_metab[[met]] <- sort(unique(c(h_metab[[met]], bac)))
        h_bact[[bac]]  <- sort(unique(c(h_bact[[bac]], met)))
      }
    }
    
    metabolite_bact_patterns[[tCat]][[nam]] <- list(
      met = h_metab,
      bac = h_bact
    )
  }
  
  fn <- paste0("metabs_bact_patterns_", tCat, ".rda")
  save(list = "metabolite_bact_patterns", file = fn)
  
}

metabolite_bact_patterns[["PoslessPos"]]$ `hea1_pat17`$"bac"
#<hash> containing 19 key-value pair(s).
#2585118 : C00014 C00021 C00025 C00027 C00031 C00033 C00073 C00091 C00124 C00138 C00140 C00162 C00221 C00342 C00390 C00620 C00672 C01132 C05198
#28118 : C00014 C00021 C00022 C00025 C00027 C00031 C00033 C00051 C00073 C00091 C00124 C00138 C00140 C00162 C00221 C00270 C00342 C00390 C00620 C00672 C01132 C05198

library(hash)

# x: the full metabolite_bact_patterns list
# query: the compound or bacterial ID to search
# type: "met" or "bac" — determines which slot to search
find_in_patterns <- function(x, query, type = c("met", "bac")) {
  
  type <- match.arg(type)
  
  results <- do.call(rbind, lapply(names(x), function(cat) {
    cat_hashes <- x[[cat]]
    
    do.call(rbind, lapply(names(cat_hashes), function(pattern) {
      h <- cat_hashes[[pattern]][[type]]
      if (has.key(query, h)) {
        data.frame(
          category = cat,
          pattern  = pattern,
          slot     = type,
          stringsAsFactors = FALSE
        )
      } else {
        NULL
      }
    }))
    
  }))
  
  # Return empty data frame if nothing found
  if (is.null(results)) {
    return(data.frame(category=character(),
                      pattern=character(),
                      slot=character(),
                      stringsAsFactors=FALSE))
  } else {
    return(results)
  }
}
metabolite_bact_patterns[["0Pos"]]$hea1_pat17$met[["C00169"]]

metabolite_bact_patterns$NeglessNeg$hea1_pat17$met[["C00169"]]
metabolite_bact_patterns[["Neg0"]]$ `hea1_pat17`$"bac"
#<hash> containing 14 key-value pair(s).
#1125630 : C00019 C00024 C00026 C00029 C00051 C00091 C00092 C00201 C04261
#1130798 : C00019 C00024 C00026 C00029 C00064 C00092 C00162 C00201 C01209 C04261
#204516 : C00019 C00022 C00024 C00026 C00029 C00064 C00092 C00139 C00201 C01209
metabolite_bact_patterns[["Neg0"]]$ `hea1_pat17`$"met"
#C00342 : 411463 585394
#C00390 : 518637
#C01132 : 518637
#C01209 : 1130798 204516  310297  310298  411463  435590  518637  546273  585394  763034  862965  889204 
#C04261 : 1125630 1130798 411463  511145  518637  585394  862965  889204 

metabolite_bact_patterns[["PosmorePos"]][["hea1_pat17"]]$"met"[["C00169"]]
metabolite_bact_patterns[["0Neg"]][["hea1_pat17"]]$"met"[["C04261"]]

scan_output<-find_in_patterns(metabolite_bact_patterns, "C00169", type = "met")
View(scan_output)
#     category     pattern slot
#1   No change  hea8_pat10  met
#2   No change hea30_pat10  met
#3  NeglessNeg  hea8_pat10  met
#4  NeglessNeg hea30_pat10  met
#5  NegmoreNeg  hea8_pat10  met
#6  NegmoreNeg hea30_pat10  met
#7        Neg0  hea8_pat10  met
#8        Neg0 hea30_pat10  met
#9        0Pos  hea8_pat10  met
#10       0Pos hea30_pat10  met
#11       0Neg  hea8_pat10  met
#12       0Neg hea30_pat10  met
#13       Pos0  hea8_pat10  met
#14       Pos0 hea30_pat10  met
#15 PosmorePos  hea8_pat10  met
#16 PosmorePos hea30_pat10  met
#17 PoslessPos  hea8_pat10  met
#18 PoslessPos hea30_pat10  met