.internal_check_s_matrix <- function(Smat, weights, expected, label) {
  # FIRST: Check for missing columns BEFORE subsetting!
  missing_cols <- setdiff(names(weights), colnames(Smat))
  
  if (length(missing_cols) > 0) {
    stop(simpleError(
      paste0("S matrix is missing required columns for ", label, 
             ": ", paste(missing_cols, collapse = ", "))
    ))
  }
  
  # ONLY THEN: Do the subsetting and matrix multiplication
  product <- as.numeric(Smat[, names(weights), drop = FALSE] %*% weights)
  
  # THEN: Check consistency
  if (!isTRUE(all(round(product,6)==round(expected,6)))) {
    stop(simpleError(
      paste0("❌ The S matrix you provided is not identical to the one used for ", label, "!")
    ))
  }
}


.internal_classify_transitions <- function(wSmatStart, wSmatHat) {
  classify_transition <- function(a, b) {
    if (a == b) {
      return("No change")
    } else if (a < 0 & b < 0) {
      return(ifelse(b > a, "NeglessNeg", "NegmoreNeg"))
    } else if (a < 0 & b >= 0) {
      return(ifelse(b > 0, "NegPos", "Neg0"))
    } else if (a == 0 & b != 0) {
      return(ifelse(b > 0, "0Pos", "0Neg"))
    } else if (a > 0 & b <= 0) {
      return(ifelse(b < 0, "PosNeg", "Pos0"))
    } else if (a > 0 & b > 0) {
      return(ifelse(b >= a, "PosmorePos", "PoslessPos"))
    } else {
      return("Unknown")
    }
  }
  matrix(
    mapply(classify_transition, wSmatStart, wSmatHat), 
    nrow = nrow(wSmatStart), 
    ncol = ncol(wSmatHat),
    dimnames = list(rownames(wSmatHat), colnames(wSmatHat))
  )
}


.internal_Smat_differences <- function(wSmatStart, wSmatHat, wSmatRef) {
all_nams<-union(union(colnames(wSmatHat), colnames(wSmatStart)), colnames(wSmatRef))

wSmatStart_ext<-cbind(wSmatStart, matrix(0, nrow = nrow(wSmatStart), ncol=length(setdiff(all_nams,colnames(wSmatStart)))))
colnames(wSmatStart_ext)[c(ncol(wSmatStart)+1):ncol(wSmatStart_ext)]<-setdiff(all_nams,colnames(wSmatStart))
wSmatStart_ext<-wSmatStart_ext[,all_nams]

wSmatHat_ext<-cbind(wSmatStart, matrix(0, nrow = nrow(wSmatHat), ncol=length(setdiff(all_nams,colnames(wSmatHat)))))
colnames(wSmatHat_ext)[c(ncol(wSmatStart)+1):ncol(wSmatHat_ext)]<-setdiff(all_nams,colnames(wSmatHat))
wSmatHat_ext<-wSmatHat_ext[,all_nams]

if(length(setdiff(all_nams,colnames(wSmatRef))) != 0){
  wSmatRef_ext<-cbind(wSmatRef, matrix(0, nrow = nrow(wSmatRef), ncol=length(setdiff(all_nams,colnames(wSmatRef)))))
  colnames(wSmatRef_ext)[c(ncol(wSmatRef)+1):ncol(wSmatRef_ext)]<-setdiff(all_nams,colnames(wSmatRef))
  wSmatRef_ext<-wSmatRef_ext[,all_nams] 
}else if(length(setdiff(all_nams,colnames(wSmatRef))) == 0){ # ref set is coincident with all species set and start(hat) set is included in ref set
  wSmatRef_ext<-wSmatRef[,all_nams]
  cat("ref set comprises all bact including start community\n")
}

wRefStartSmatDiff<-wSmatRef_ext-wSmatStart_ext
colnames(wRefStartSmatDiff)<-paste0(colnames(wRefStartSmatDiff), "_diff_RS")
wRefHatSmatDiff<-wSmatRef_ext-wSmatHat_ext
colnames(wRefHatSmatDiff)<-paste0(colnames(wRefHatSmatDiff), "_diff_RH")


return(cbind(wRefStartSmatDiff,wRefHatSmatDiff))
}