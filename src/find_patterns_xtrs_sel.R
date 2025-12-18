find_patterns_xtrs_sel <- function(fileNameListDCVLTN, indiStringPairs) {

#indiStringPairs


# Assume: indiStringPairs <- c("hea1_pat10", "hea2_pat11", ...)
#fileNameListDCVLTN<- setNames(
  #paste0("/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/ReverseB_Smat_18Sept2025/dcvltn_WvecRescaled_Smat18Sept2025_", indiStringPairs, ".rda"),
  #indiStringPairs
#)


# Now use lapply() to process each file and build wVecHeaIndi
#and also harvest the xtrs selected by the algorithm
wVecHeaIndiPlusExtras<-list()
wVecHeaIndiPlusExtras <- setNames(
  
  lapply(names(fileNameListDCVLTN), function(ele) {
    fpath <- fileNameListDCVLTN[ele]
    
    if (!file.exists(fpath)) {
      warning("File not found: ", fpath)
      return(NULL)
    }
    
    load(fpath)  # loads 'result' into environment
    
    # === your code block ===
    wHatRevB <- as.vector(result$wHat)
    names(wHatRevB) <- names(result$wHat)
    
    wStart <- result$wStart
    hat_xtrs <- result$xtrs
    
    wstart.updated <- c(as.vector(wStart), rep(0, length(hat_xtrs)))
    names(wstart.updated) <- c(names(wStart), hat_xtrs)
    
    wRef.df <- data.frame(wRef = result$wRef)
    rownames(wRef.df) <- names(result$wRef)
    
    tmp1 <- merge(wRef.df,
                  cbind(wstart.updated, wHatRevB),
                  by = "row.names", all = TRUE)
    tmp2 <- tmp1[, -1]
    rownames(tmp2) <- tmp1[, 1]
    
    tmp2[is.na(tmp2)] <- 0  # optionally fill missing values
    
    # remember that the order is wref, wstart,wHat
    tmp3=which(apply((tmp2[,2:3]>0)+0,1,function(y) paste(y, collapse=""))=="01")
    # tmp3 is something like
    #408260  252598  326425  405566  457405  469605  562982
    #50      61      74      86     125     140     198
    # Return the resulting data frame
    return(list(tmp2,tmp3))
  })
  ,names(fileNameListDCVLTN)  # <-- assign names here
)


#str(wVecHeaIndiPlusExtras)
#$ hea23_pat11:List of 2
#..$ :'data.frame':	317 obs. of  3 variables:
#.. ..$ wRef          : num [1:317] 0 0 0 0 0 ...
#.. ..$ wstart.updated: num [1:317] 0 0 0 0 0 0 0 0 0 0 ...
#.. ..$ wHatRevB      : num [1:317] 0 0 0 0 0 0 0 0 0 0 ...
#..$ : Named int [1:5] 43 60 86 198 251

## with slot [[1]],access to wVec
# with slot [[2]],access to selected xtrs
#xtrs_1=names(wVecHeaIndiPlusExtras$hea27_pat6[[2]])
#xtrs_2=names(wVecHeaIndiPlusExtras$hea27_pat8[[2]])
#xtrs_1
#xtrs_2
### this is easiest
#lt <- setNames(
#  lapply(indiStringPairs, function(x) names(wVecHeaIndiPlusExtras[[x]][[2]])),
#  indiStringPairs
#)

lt <- setNames(
  lapply(indiStringPairs, function(x) {
    eval(parse(text = paste0("names(wVecHeaIndiPlusExtras$", x, "[[2]])")))
  }),
  indiStringPairs
)


# remember that in each slot of lt, there are "bact list" with zero rel abu in wstart and rel abu!=0 in wHat
# you can create a structure similar to lt using a different criterion (bact increased/decreased more that a certain cutoff)

my01xtrs=list_to_matrix(lt)
#str(my01xtrs)
#head(my01xtrs);dim(my01xtrs)

return(my01xtrs)
}
