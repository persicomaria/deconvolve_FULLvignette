setwd("~/deconvolve_github_persicomaria/FULL/codechuncks/")

"%w/o%" <- function(x, y) x[!x %in% y] #--  x without y
load("DataRR/deconvoluteMAINResultScenario_ReverseB.rdata")

# a elements are meant to be elements of wSmatStart-> A matrix 
# b elements are considered taken from wSmatHat-> B matrix 
# the transition goes from A to B
# examples where the function is applied :
#categorical_matrix <- matrix(mapply(classify_transition, A, B), nrow = nrow(A), ncol = ncol(A)) 
#dShift.cat.tmp[[heaString]]<-mapply(classify_transition, cbind(dStart.restricted), cbind(dHat.restricted))

#transitionFTest1<-function(a,b){if (a > 0 & b > 0){
#if(b-a <0){return("PosNeg")}else if(b-a >0){return(ifelse(b >= a, "PosmorePos", "PoslessPos"))} 
#}
#}

#a<-50
#b<-48
#transitionFTest1(a,b)
#[1] "PosNeg"

#transitionFTest2<-function(a,b){if (a > 0 & b <= 0) {if(b==0){return("Pos0")}else if(b < 0){return("PosNeg")}}}
#categorical_matrix["C03824","411465_hat"]
#[1] "Unknown"
#B["C03824","411465_hat"]
#[1] 0.4269613
#A["C03824","411465_hat"]
#[1] 0

############################## on Thurs 27-3-25 this case went in the cat "unknown"....
#a<-0
#b<-0.4269613

# this would imply to add another color and I do not like this
#transitionFTest3<-function(a,b){  if (a == 0 & b > 0) {   return("0Pos")}}
#transitionFTest3(a,b)
#[1] "0Pos"

# ....thinking about just expanding the cat PosmorePos
#transitionFTest4<-function(a,b){

#  if (a >= 0 & b > 0) {
#    if(b-a <0){return("PosNeg")}else if(b-a >=0){return(ifelse(b >= a, "0OrPosmorePos", "PoslessPos"))}}
#}

#transitionFTest4(a,b)
#"0OrPosmorePos"

#a<-0
#b<- -0.4269613

#transitionFTest5<-function(a,b){if(b-a >0){return("NegPos")}else if(b-a <0){return(
#  ifelse(b > a, "NeglessNeg","0OrNegmoreNeg" ))}}
#transitionFTest5(a,b)

col_fun <- c("NegmoreNeg" = "navyblue",
             "NeglessNeg" = "royalblue2",
             "0Neg" = "turquoise",
             "Neg0" = "light blue",
             "PosNeg" = "light grey",
             "Pos0" = "light yellow",
             "0Pos" = "pink",
             "NegPos" = "dark grey",
             "PoslessPos" = "tomato2",
             "PosmorePos" = "darkred",
             "Unknown"= "green",# till debug phase ends then white
             "No change"="white")

classify_transition <- function(a, b) {
  if (a==b){return("No change")
  } else if (a < 0 & b < 0) {
    return(ifelse(b > a, "NeglessNeg", "NegmoreNeg"))
  } else if (a < 0 & b >= 0) {
    return(ifelse(b > 0, "NegPos", "Neg0"))
  } else if (a == 0 & b!=0) {
    return(ifelse(b > 0, "0Pos", "0Neg"))
  } else if (a > 0 & b <= 0) {
    return(ifelse(b < 0, "PosNeg", "Pos0"))
  } else if (a > 0 & b > 0) {
    return(ifelse(b >= a, "PosmorePos", "PoslessPos"))
  } else {
    return("Unknown")
  }
}  

all_are_zero <- function(row) all(row == 0)
not_all_are_zero <- function(row) ! all_are_zero(row)

library(hash)

source("./src/inspectBactContr.R")
source("./src/processResults.v10.R") # 

source("./src/chmCore.R")
source("./src/colorRampEVA.R")

###@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@  start loading needed r obj @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
load("./DataRR/newNAMSnewNAMSinv.rda")
load("./Data/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")

load("./Data/Smat_reverseB.rda")
Smat<-S_reverseB
dim(Smat)
Smat<-Smat[,-which(duplicated(colnames(Smat)))]
dim(Smat)

load("./DataRR/procres_deconvolute_Traj2Disease_OMPno_bactSelPCAcmpdSelPCA.rda")

# this workflow requires to have in your r env the union of targeted bact in all cohort AND the union of "targeted cmpds" in all cohort
# load 247 metabolites
#load 129 bact
load("union.targeted.cmpds.rda")
# unique(unlist(lapply(1:length(names(procres_deconvolute_Traj2Disease_OMPno)), function(i)
load("union.targeted.bact.rda")
# unique(unlist(lapply(1:length(names(procres_deconvolute_Traj2Disease_OMPno)), function(i)
###@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@ end for loading needed r obj @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

# the following for loop wants to pursue the mining and the categorical matrix and the derivation of hash structures where
# for each transition category and for each each metabolite of interest (set of relevant metabolites) 
# I can get as hash value the set of associated bacteria in each individual belonging to the cohort study: I can inspect an arrays of small heatmaps
# from where I can observe bw individuals common/uncommon  patterns of bacteria-metabolites
# I can also derive a latex table with information about a specific bact , its associated metabolites in a specific transition category and 
# the frequencies of metabolites in all cohort

matlist.tmp<-list()
#matlist.toy<-list()
wSmat.restricted.flatten<-list()

indiTargetedBactList<-list() # from this you can get the union of all bact targeted by the procedure in all cohort in the designed comp. exp.

dShift<-list()
dShift.cat<-list()

dShift.tmp<-list()
dShift.cat.tmp<-list()

wShift.tmp<-list()

dStart<-list()
dHat<-list()
listOfH<-list()

for(i in 1:32){
  heaString<-paste('hea',i,sep = "")

  indiTargetedBactList[[heaString]]<-list()
  
  dShift[[heaString]]<-list()
  dShift.tmp[[heaString]]<-list()
  dShift.cat.tmp[[heaString]]<-list()
  
  matlist.tmp[[heaString]]<-list()
  #matlist.toy[[heaString]]<-list()
  
  listOfH[[heaString]]<-list()
  
  proc_res<-procres_deconvolute_Traj2Disease_OMPno[[heaString]]
  
  idx.hats<-grep("_hat" ,proc_res$finalSelectionOfBacteria)
  
  indiTargetedBactList[[heaString]]<-proc_res$finalSelectionOfBacteria[idx.hats]
  
  idx.start<-grep("_start" ,colnames(proc_res$wSmat))
  bactStart<-colnames(proc_res$wSmat)[idx.start]
  
  idx.xrts<-grep("_xtrs" ,proc_res$subgroups)
  
  bactXrts<-colnames(proc_res$wSmat)[idx.xrts]
  toBeExcludedBactXrts<-setdiff(bactXrts,indiTargetedBactList[[heaString]])
  
  cat("are there extras not targeted by the algorithm?\n")
  cat(length(toBeExcludedBactXrts),"\n")
  
  XtrsWithoutSetDiff<-bactXrts %w/o% toBeExcludedBactXrts
  fakeForWSmatStart<-matrix(0, nrow=length(union.targeted.cmpds), ncol=length(XtrsWithoutSetDiff),dimnames = list(union.targeted.cmpds,gsub("_hat","_start",XtrsWithoutSetDiff)))
  
  # not all the start....only the ones corresponding to the hats after applying the filter.... 
  mystarts.idx<-which(stringr::str_split_fixed(bactStart,"_",2)[,1] %in% stringr::str_split_fixed(indiTargetedBactList[[heaString]],"_",2)[,1])
  
  bactStartFiltered<-bactStart[mystarts.idx]
  cat(length(bactStartFiltered),"\n")
  
  matlist.tmp[[heaString]][["wSmatHat"]]<-list()
  matlist.tmp[[heaString]][["wSmatStart"]]<-list()
  
  wSmat.restricted.flatten[[heaString]]<-list()
  
  #matlist.toy[[heaString]][["wSmatHat"]]<-list()
  #matlist.toy[[heaString]][["wSmatStart"]]<-list()
  
  wSmat.restricted.tmp<-proc_res$wSmat[union.targeted.cmpds, indiTargetedBactList[[heaString]]]
  cat("dim of wSmat.restricted.tmp \n")
  cat(dim(wSmat.restricted.tmp),"\n")
  
  matlist.tmp[[heaString]][["wSmatHat"]]<-wSmat.restricted.tmp
  
  wSmatStart.restricted.tmp<-cbind(proc_res$wSmat[union.targeted.cmpds, bactStartFiltered], fakeForWSmatStart)
  cat(dim(wSmatStart.restricted.tmp),"\n")
  
  matlist.tmp[[heaString]][["wSmatStart"]]<-wSmatStart.restricted.tmp
  
  wSmat.restricted.flatten[[heaString]]<-as.vector(wSmat.restricted.tmp)
  
  #wSmat.restricted2counts<-wSmat.restricted.tmp
  #wSmat.restricted2counts<-(wSmat.restricted2counts>0)+0 #lets normalize in a way to end up with only zeros and one values
  
  #wSmat.restricted2counts.pos<-(wSmat.restricted2counts>0)+0 #lets normalize in a way to end up with only zeros and one values
  #wSmat.restricted2counts.neg<-(wSmat.restricted2counts<0)+0
  #aBactSampling<-c()
  commonbact<-gsub("_start","",colnames(matlist.tmp[[heaString]][["wSmatStart"]]))
  wHat<-deconvoluteMAINResultScenario_ReverseB[[heaString]]$resnoOMP$wHat[commonbact]
  wStart<-deconvoluteMAINResultScenario_ReverseB[[heaString]]$resnoOMP$wStart[commonbact]
  names(wStart)<-commonbact
  wStart[which(is.na(wStart))]<-0
  
  wShift.tmp[[heaString]]<-wHat-wStart
  
  B<-matlist.tmp[[heaString]][["wSmatHat"]]<-wSmat.restricted.tmp#[,aBactSampling]
  A<-matlist.tmp[[heaString]][["wSmatStart"]]<-wSmatStart.restricted.tmp#[,aBactSampling]
  
  categorical_matrix <- matrix(mapply(classify_transition, A, B), nrow = nrow(A), ncol = ncol(A))   # Print result
  dim(categorical_matrix)
  
  rownames(categorical_matrix)<-rownames(B)
  colnames(categorical_matrix)<-colnames(B)
  
  # c("","","","","","","","","Unknown","No change")
  
  #1 "navyblue",
  mat.neg.moreneg<-which(categorical_matrix == "NegmoreNeg", arr.ind = TRUE)
  # col.idx.neg.moreneg<-unique(mat.neg.moreneg[,"col"])
  #2 "royalblue2"
  mat.neg.lessneg<-which(categorical_matrix == "NeglessNeg", arr.ind = TRUE)
  # col.idx.neg.lessneg<-unique(mat.neg.lessneg[,"col"])
  
  #3  "turquoise"
  mat.0neg<-which(categorical_matrix == "0Neg", arr.ind = TRUE)
  # col.idx.0neg<-unique(mat.0neg[,"col"])
  #4 "light blue"
  mat.neg0<-which(categorical_matrix == "Neg0", arr.ind = TRUE)
  # col.idx.neg0<-unique(mat.neg0[,"col"])
  #5 "light grey"
  mat.pos.neg<-which(categorical_matrix == "PosNeg", arr.ind = TRUE)
  # col.idx.pos.neg<-unique(mat.pos.neg[,"col"])
  #6 "light yellow"
  mat.pos0<-which(categorical_matrix == "Pos0", arr.ind = TRUE)
  # col.idx.pos0<-unique(mat.pos0[,"col"])
  #7 "pink"
  mat.0pos<-which(categorical_matrix == "0Pos", arr.ind = TRUE)
  # col.idx.0pos<-unique(mat.0pos[,"col"])
  
  #8 "dark grey"
  mat.neg.pos<-which(categorical_matrix == "NegPos", arr.ind = TRUE)
  # col.idx.neg.pos<-unique(mat.neg.pos[,"col"])
  
  #9 "tomato2"
  mat.pos.lesspos<-which(categorical_matrix == "PoslessPos", arr.ind = TRUE)
  # col.idx.pos.lesspos<-unique(mat.pos.lesspos[,"col"])
  #10 "darkred"
  mat.pos.morepos<-which(categorical_matrix == "PosmorePos", arr.ind = TRUE)
  # col.idx.pos.morepos<-unique(mat.pos.morepos[,"col"])
  #11 green till we debug then "white"
  mat.unknown<-which(categorical_matrix == "Unknown", arr.ind = TRUE)
  # col.idx.unknown<-unique(mat.unknown[,"col"])
  #12 "white"
  mat.nochange<-which(categorical_matrix == "No change", arr.ind = TRUE)
  # col.idx.nochange<-unique(mat.nochange[,"col"])
  
  #for( key in procres_deconvolute_Traj2Disease_OMPno[[heaString]]$final_variables_cmpds){
  for( key in union.targeted.cmpds){ 
    listOfH[[heaString]][[key]]<-list()
    
    listOfH[[heaString]][[key]][["hNegmoreNeg"]]<-list()
    listOfH[[heaString]][[key]][["hNeglessNeg"]]<-list()
    listOfH[[heaString]][[key]][["h0Neg"]]<-list()   
    listOfH[[heaString]][[key]][["hNeg0"]]<-list()
    listOfH[[heaString]][[key]][["hPosNeg"]]<-list() 
    listOfH[[heaString]][[key]][["hPos0"]]<-list() 
    
    listOfH[[heaString]][[key]][["h0Pos"]]<-list() #
    listOfH[[heaString]][[key]][["hNegPos"]]<-list() #
    
    listOfH[[heaString]][[key]][["hPoslessPos"]]<-list() 
    listOfH[[heaString]][[key]][["hPosmorePos"]]<-list() #
    
    listOfH[[heaString]][[key]][["hUnknown"]]<-list() 
    listOfH[[heaString]][[key]][["hNoChange"]]<-list() #"No change"
    
    hNegmoreNeg<-hash()
    hNegmoreNeg[[key]]<- colnames(categorical_matrix)[mat.neg.moreneg[rownames(mat.neg.moreneg)%in%key,"col"]] #1
    listOfH[[heaString]][[key]][["hNegmoreNeg"]]<-hNegmoreNeg[[key]]
    
    hNeglessNeg<-hash()
    hNeglessNeg[[key]]<- colnames(categorical_matrix)[mat.neg.lessneg[rownames(mat.neg.lessneg)%in%key,"col"]] #2 
    listOfH[[heaString]][[key]][["hNeglessNeg"]]<-hNeglessNeg[[key]]
    
    h0Neg<-hash()
    h0Neg[[key]]<- colnames(categorical_matrix)[mat.0neg[rownames(mat.0neg)%in%key,"col"]] #3
    listOfH[[heaString]][[key]][["h0Neg"]]<-h0Neg[[key]]
    
    hNeg0<-hash()
    hNeg0[[key]]<- colnames(categorical_matrix)[mat.neg0[rownames(mat.neg0)%in%key,"col"]] # 4
    listOfH[[heaString]][[key]][["hNeg0"]]<-hNeg0[[key]]
    
    hPosNeg<-hash()
    hPosNeg[[key]]<- colnames(categorical_matrix)[mat.pos.neg[rownames(mat.pos.neg)%in%key,"col"]] # 5
    listOfH[[heaString]][[key]][["hPosNeg"]]<-hPosNeg[[key]]
    
    hPos0<-hash()
    hPos0[[key]]<- colnames(categorical_matrix)[mat.pos0[rownames(mat.pos0)%in%key,"col"]]# 6
    listOfH[[heaString]][[key]][["hPos0"]]<-hPos0[[key]]
    
    #@
    h0Pos<-hash()
    h0Pos[[key]]<- colnames(categorical_matrix)[mat.0pos[rownames(mat.0pos)%in%key,"col"]] # 7
    listOfH[[heaString]][[key]][["h0Pos"]]<-h0Pos[[key]]
    
    hNegPos<-hash()
    hNegPos[[key]]<- colnames(categorical_matrix)[mat.neg.pos[rownames(mat.neg.pos)%in%key,"col"]]# 8
    listOfH[[heaString]][[key]][["hNegPos"]]<-hNegPos[[key]]
    
    hPoslessPos<-hash()
    hPoslessPos[[key]]<- colnames(categorical_matrix)[mat.pos.lesspos[rownames(mat.pos.lesspos)%in%key,"col"]]# 9
    listOfH[[heaString]][[key]][["hPoslessPos"]]<-hPoslessPos[[key]]
    
    hPosmorePos<-hash()
    hPosmorePos[[key]]<- colnames(categorical_matrix)[mat.pos.morepos[rownames(mat.pos.morepos)%in%key,"col"]]# 10
    listOfH[[heaString]][[key]][["hPosmorePos"]]<-hPosmorePos[[key]]
    
    hUnknown<-hash()
    hUnknown[[key]]<- colnames(categorical_matrix)[mat.unknown[rownames(mat.unknown)%in%key,"col"]]# 11
    listOfH[[heaString]][[key]][["hUnknown"]]<-hUnknown[[key]]
    hNoChange<-hash()
    hNoChange[[key]]<- colnames(categorical_matrix)[mat.nochange[rownames(mat.nochange)%in%key,"col"]]# No change 12 
    listOfH[[heaString]][[key]][["hNoChange"]]<-hNoChange[[key]]
    
    
    hAll<-hash()
    hAll[[key]]<- colnames(categorical_matrix)# union of all previous transition categories 
    listOfH[[heaString]][[key]][["hAll"]]<-hAll[[key]]     
    
  } # end for loop on key-> metab in $final_variables_cmpds
  
  ## also the dVecs, same selection for bact and cmpds (see up) 
  dHat.restricted<-rowSums(wSmat.restricted.tmp)
  dStart.restricted<-rowSums(wSmatStart.restricted.tmp)
  
  dShift.tmp[[heaString]]<-dHat.restricted-dStart.restricted
  
  dShift.cat.tmp[[heaString]]<-mapply(classify_transition, cbind(dStart.restricted), cbind(dHat.restricted))
  # Print result
  names(dShift.cat.tmp[[heaString]])<-names(dShift.tmp[[heaString]])
  
  dshiftvec.tmp<-rep(0,length(union.targeted.cmpds))
  dshiftvec.cat.tmp<-rep("Unknown",length(union.targeted.cmpds))
  names(dshiftvec.cat.tmp)<-names(dshiftvec.tmp)<-union.targeted.cmpds
  
  dshiftvec.tmp[names(dshiftvec.tmp) %in% names(dShift.tmp[[heaString]])]<-dShift.tmp[[heaString]]
  dshiftvec.cat.tmp[names(dshiftvec.cat.tmp) %in% names(dShift.cat.tmp[[heaString]])]<-dShift.cat.tmp[[heaString]]
  
  dShift[[heaString]]<-dshiftvec.tmp
  dShift.cat[[heaString]]<-dshiftvec.cat.tmp
  
  dHat[[heaString]]<-dHat.restricted
  dStart[[heaString]]<-dStart.restricted
  
}# end of for loop



########### Eva's analysis based on transition in Dstart->Dhat vectors ###############################################

myDshifts_categorical <- do.call(cbind, dShift.cat)


library(ComplexHeatmap)
library(gridExtra)
library(circlize)
library(dendextend)
#### heatmap of categories ####

# Define custom colors for categories
col_fun <- c("NegmoreNeg" = "navyblue",
             "NeglessNeg" = "royalblue2",
             "0Neg" = "turquoise",
             "Neg0" = "light blue",
             "PosNeg" = "light grey",
             "Pos0" = "light yellow",
             "0Pos" = "pink",
             "NegPos" = "dark grey",
             "PoslessPos" = "tomato2",
             "PosmorePos" = "darkred",
             "Unknown"= "green",# later white
             "No change"="white")


View(myDshifts_categorical)


# Generate heatmap
Heatmap(
  myDshifts_categorical,
  col = col_fun,
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  rect_gp = gpar(col = "white"),  # optional: white borders
  show_heatmap_legend = TRUE,
  heatmap_legend_param = list(title = "Category")
)


ordinal_matrix <- apply(myDshifts_categorical, c(1, 2), function(x) {
  match(x, names(col_fun))
})
#View(ordinal_matrix)
row_dist <- dist(ordinal_matrix, method = "euclidean")
col_dist <- dist(t(ordinal_matrix), method = "euclidean")

rownames(myDshifts_categorical)<-CHEMnamsKEGGCMPD[rownames(myDshifts_categorical)]

pdf("D_diff_TrCategory_heatmap.pdf", width=16, height=34)
Heatmap(
  myDshifts_categorical,
  col = col_fun,
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  clustering_distance_rows = row_dist,
  clustering_distance_columns = col_dist,
  rect_gp = gpar(col = "white"),
  heatmap_legend_param = list(title = "Category"),
  row_names_max_width = max_text_width(
    rownames(myDshifts_categorical), 
    gp = gpar(fontsize = 12)),
)
dev.off()



########################################## https://github.com/jokergoo/ComplexHeatmap/issues/1178 #############################
library(circlize)
library(ComplexHeatmap)

m1 = as.matrix(as.data.frame(dStart)) #matrix(runif(100), 10)
m2 = as.matrix(as.data.frame(dHat)) 

rownames(m1)<-CHEMnamsKEGGCMPD[rownames(m1)]
col_fun1 = colorRamp2(c(-100, 0, 100), c("blue", "white", "red"))


# here the clustering is from `m1`
ht = Heatmap(m1, rect_gp = gpar(type = "none"), 
             cell_fun = function(j, i, x, y, w, h, f) {
               # draw graphics in each cell
               # upper triangle
               grid.polygon(unit.c(x - w*0.5, x - w*0.5, x + w*0.5),
                            unit.c(y - h*0.5, y + h*0.5, y + h*0.5),
                            gp = gpar(col = "black", fill = col_fun1(m1[i, j])))
               # lower triangle
               grid.polygon(unit.c(x - w*0.5, x + w*0.5, x + w*0.5),
                            unit.c(y - h*0.5, y - h*0.5, y + h*0.5),
                            gp = gpar(col = "black", fill = col_fun1(m2[i, j])))
             }, show_heatmap_legend = FALSE,
             row_names_max_width = max_text_width(
               rownames(myDshifts_categorical), 
               gp = gpar(fontsize = 12)))

lgd = packLegend(
  Legend(title = "Color key", col_fun = col_fun1)
)
library(ComplexHeatmap)

# Dummy heatmap for clustering based on m2
ht2 = Heatmap(m2-m1, clustering_distance_columns = "pearson", clustering_distance_rows="pearson")
ht2_built = draw(ht2)

ht3 = Heatmap(m2-m1)
ht3_built = draw(ht3)

# Extract clustering information
row_ord = row_order(ht2_built)
col_ord = column_order(ht2_built)
row_dend = row_dend(ht2_built)
col_dend = column_dend(ht2_built)

row_hclust = as.hclust(row_dend)
col_hclust = as.hclust(col_dend)


# Main heatmap with dual triangles and dendrograms from m2
ht = Heatmap(
  matrix = m1,
  rect_gp = gpar(type = "none"),
  cluster_rows = row_hclust,
  cluster_columns = col_hclust,
  cell_fun = function(j, i, x, y, w, h, f) {
    grid.polygon(unit.c(x - w*0.5, x - w*0.5, x + w*0.5),
                 unit.c(y - h*0.5, y + h*0.5, y + h*0.5),
                 gp = gpar(col = "black", fill = col_fun1(m1[i, j])))
    grid.polygon(unit.c(x - w*0.5, x + w*0.5, x + w*0.5),
                 unit.c(y - h*0.5, y - h*0.5, y + h*0.5),
                 gp = gpar(col = "black", fill = col_fun1(m2[i, j])))
  },
  show_heatmap_legend = FALSE,
  row_names_max_width = max_text_width(
    rownames(myDshifts_categorical), gp = gpar(fontsize = 12)
  )
)

draw(ht)

pdf("Triangles.pdf", width=16, height=34)
draw(ht, heatmap_legend_list = lgd)
dev.off()

#TFmat<-matrix(myDshifts_categorical%in%c("0Pos","0Neg","Neg0","Pos0","PosNeg","NegPos"), nrow=nrow(myDshifts_categorical), ncol=ncol(myDshifts_categorical))



### TF matrix for selected change transitions ###
TFmat<-matrix(myDshifts_categorical%in%c("0Neg","NegmoreNeg","PoslessPos","Pos0","PosNeg"), nrow=nrow(myDshifts_categorical), ncol=ncol(myDshifts_categorical))
TFmatUP<-matrix(myDshifts_categorical%in%c("0Pos","NeglessNeg","PosmorePos","NegPos","Neg0"), nrow=nrow(myDshifts_categorical), ncol=ncol(myDshifts_categorical))
TFmat0Pos<-matrix(myDshifts_categorical%in%c("0Pos"), nrow=nrow(myDshifts_categorical), ncol=ncol(myDshifts_categorical))

rws<-unique(which(TFmat, arr.ind=T)[,1])
clm<-unique(which(TFmat, arr.ind=T)[,2])

rwsUP<-unique(which(TFmatUP, arr.ind=T)[,1])
clmUP<-unique(which(TFmatUP, arr.ind=T)[,2])

rws0Pos<-unique(which(TFmat0Pos, arr.ind=T)[,1])
clm0Pos<-unique(which(TFmat0Pos, arr.ind=T)[,2])

rownames(TFmat0Pos)<-rownames(TFmat)<-rownames(TFmatUP)<-rownames(myDshifts_categorical)
colnames(TFmat0Pos)<-colnames(TFmat)<-colnames(TFmatUP)<-colnames(myDshifts_categorical)

# zeroing those that did not follow the same change
m1.only<-m1[rws,clm]
m2.only<-m2[rws,clm]

m1.only[which(!TFmat[rws,clm])]<-0
m2.only[which(!TFmat[rws,clm])]<-0

ht2 = Heatmap(m1.only, rect_gp = gpar(type = "none"), 
              cell_fun = function(j, i, x, y, w, h, f) {
                # draw graphics in each cell
                # upper triangle
                grid.polygon(unit.c(x - w*0.5, x - w*0.5, x + w*0.5),
                             unit.c(y - h*0.5, y + h*0.5, y + h*0.5),
                             gp = gpar(col = "black", fill = col_fun1(m1.only[i, j])))
                # lower triangle
                grid.polygon(unit.c(x - w*0.5, x + w*0.5, x + w*0.5),
                             unit.c(y - h*0.5, y - h*0.5, y + h*0.5),
                             gp = gpar(col = "black", fill = col_fun1(m2.only[i, j])))
              }, show_heatmap_legend = FALSE)


lgd = packLegend(
  Legend(title = "m1", col_fun = col_fun1),
  Legend(title = "m2", col_fun = col_fun1)
)
pdf("testheatmap2.pdf", width=7, height=24)
draw(ht2, heatmap_legend_list = lgd)
dev.off()

# showing all combinations
ht3 = Heatmap(m1[rws, clm], rect_gp = gpar(type = "none"), 
              cell_fun = function(j, i, x, y, w, h, f) {
                # draw graphics in each cell
                # upper triangle
                grid.polygon(unit.c(x - w*0.5, x - w*0.5, x + w*0.5),
                             unit.c(y - h*0.5, y + h*0.5, y + h*0.5),
                             gp = gpar(col = "black", fill = col_fun1(m1[rws,clm][i, j])))
                # lower triangle
                grid.polygon(unit.c(x - w*0.5, x + w*0.5, x + w*0.5),
                             unit.c(y - h*0.5, y - h*0.5, y + h*0.5),
                             gp = gpar(col = "black", fill = col_fun1(m2[rws,clm][i, j])))
                # If the values are (almost) identical, draw an asterisk
                if (abs(m1[rws,clm][i, j] - m2[rws,clm][i, j]) < 5) {
                  grid.text("*", x = x, y = y, gp = gpar(fontsize = 12, col = "grey"))
                }},
              show_heatmap_legend = FALSE)


lgd = packLegend(
  Legend(title = "m1", col_fun = col_fun1),
  Legend(title = "m2", col_fun = col_fun1)
)
pdf("testheatmap3.pdf", width=7, height=24)
draw(ht3, heatmap_legend_list = lgd)
dev.off()

pdf("exampleOfTilesInComplexHM.pdf")
draw(ht, heatmap_legend_list = lgd)
dev.off()

## heatmap for 0pos change bacteria ##
# zeroing those that did not follow the same change
m1.only<-m1[rws0Pos,clm0Pos]
m2.only<-m2[rws0Pos,clm0Pos]

m1.only[which(!TFmat[rws,clm])]<-0
m2.only[which(!TFmat[rws,clm])]<-0

ht2 = Heatmap(m1.only, rect_gp = gpar(type = "none"), 
              cell_fun = function(j, i, x, y, w, h, f) {
                # draw graphics in each cell
                # upper triangle
                grid.polygon(unit.c(x - w*0.5, x - w*0.5, x + w*0.5),
                             unit.c(y - h*0.5, y + h*0.5, y + h*0.5),
                             gp = gpar(col = "black", fill = col_fun1(m1.only[i, j])))
                # lower triangle
                grid.polygon(unit.c(x - w*0.5, x + w*0.5, x + w*0.5),
                             unit.c(y - h*0.5, y - h*0.5, y + h*0.5),
                             gp = gpar(col = "black", fill = col_fun1(m2.only[i, j])))
              }, show_heatmap_legend = FALSE)


lgd = packLegend(
  Legend(title = "m1", col_fun = col_fun1),
  Legend(title = "m2", col_fun = col_fun1)
)
pdf("testheatmap2.pdf", width=7, height=24)
draw(ht2, heatmap_legend_list = lgd)
dev.off()
############

###################################################################
interestingIndi<-c('hea8','hea14','hea19','hea22','hea9',"hea15","hea24")

source("./src/getTransitionPatterns.R")
myAssociationsMatricesPerMetab=list()
myAssociationsMatricesPerMetab[["zerOnemat"]]=list()
myAssociationsMatricesPerMetab[["Diffmat"]]=list()

myAssociationsMatricesPerMetab<-getTransitionPatterns("upcat",
                                                      metabolite="C11927",
                                                      IndiSet=interestingIndi, #=cluster_within_group()
                                                      listOfHashes=listOfH) 

str(myAssociationsMatricesPerMetab)
View(myAssociationsMatricesPerMetab[[1]])
################## prototype code for ./src/getTransitionPatterns.R

#interestingIndi<-c('hea8','hea14','hea19','hea22','hea9',"hea15","hea24")

## extracting all downs in one metabolite ##
interestingIndi<-names(which(TFmat[21,]))
myZerosOnes.mat<-matrix(0, nrow=length(interestingIndi),ncol = length(union.targeted.bact ))
myDiffs.mat<-matrix(0, nrow=length(interestingIndi),ncol = length(union.targeted.bact ))
rownames(myZerosOnes.mat)<-rownames(myDiffs.mat)<-interestingIndi
colnames(myZerosOnes.mat)<-colnames(myDiffs.mat)<-union.targeted.bact

upcat<-c("hNegPos","h0Pos","hPosmorePos", "hNeg0", "hNeglessNeg")
downcat<-c("hPosNeg","hPos0","hNegmoreNeg","hPoslessPos","h0Neg")

for(indi in interestingIndi){
  myMetab="C01050"
  tmp<-listOfH[[indi]][[myMetab]]
  selbact<-unlist(tmp[which(names(tmp)%in%downcat)])
  myZerosOnes.mat[indi,selbact]<-1
  
  tmp2<-matlist.tmp[[indi]][["wSmatHat"]][myMetab,selbact]-matlist.tmp[[indi]][["wSmatStart"]][myMetab,gsub("_hat","_start",selbact)]
  myDiffs.mat[indi,selbact]<-tmp2
}

which(rowSums(myZerosOnes.mat)>0)

myDiffs.mat<-myDiffs.mat[,which(colSums(myZerosOnes.mat)>0)]
myZerosOnes.mat<-myZerosOnes.mat[,which(colSums(myZerosOnes.mat)>0)]

myZerosOnes.mat.nams<-myZerosOnes.mat
colnames(myDiffs.mat)<-colnames(myZerosOnes.mat.nams)<-newNAMS[gsub("_hat","",colnames(myZerosOnes.mat))]

View(t(myZerosOnes.mat.nams[,order(colSums(myZerosOnes.mat.nams), decreasing=T)]))
View(t(myDiffs.mat[,order(colSums(myZerosOnes.mat.nams), decreasing=T)]))


wShift<-lapply(wShift.tmp, function(x) {y=x[gsub("_hat","",union.targeted.bact)]; names(y)<-gsub("_hat","",union.targeted.bact); y[which(is.na(y))]<-0;return(y)})
wShift.mat<-as.matrix(as.data.frame(wShift))
rownames(wShift.mat)<-newNAMS[rownames(wShift.mat)]


mord<-myDiffs.mat[,order(colSums(myZerosOnes.mat.nams), decreasing=T)]

wShift.mat[colnames(mord),rownames(mord)][t(myZerosOnes.mat.nams[,order(colSums(myZerosOnes.mat.nams), decreasing=T)])==F]<-0

View(wShift.mat[colnames(mord),rownames(mord)])
negatives<-names(which(sign(rowSums(wShift.mat[colnames(mord),rownames(mord)]))==1))
positives<-names(which(sign(rowSums(wShift.mat[colnames(mord),rownames(mord)]))==-1))


## extracting all UPs in one metabolite ##
interestingIndi<-names(which(TFmatUP[21,]))
myZerosOnes.mat<-matrix(0, nrow=length(interestingIndi),ncol = length(union.targeted.bact ))
myDiffs.mat<-matrix(0, nrow=length(interestingIndi),ncol = length(union.targeted.bact ))
rownames(myZerosOnes.mat)<-rownames(myDiffs.mat)<-interestingIndi
colnames(myZerosOnes.mat)<-colnames(myDiffs.mat)<-union.targeted.bact

upcat<-c("hNegPos","h0Pos","hPosmorePos", "hNeg0", "hNeglessNeg")
downcat<-c("hPosNeg","hPos0","hNegmoreNeg","hPoslessPos","h0Neg")

for(indi in interestingIndi){
  myMetab="C01050"
  tmp<-listOfH[[indi]][[myMetab]]
  selbact<-unlist(tmp[which(names(tmp)%in%upcat)])
  myZerosOnes.mat[indi,selbact]<-1
  
  tmp2<-matlist.tmp[[indi]][["wSmatHat"]][myMetab,selbact]-matlist.tmp[[indi]][["wSmatStart"]][myMetab,gsub("_hat","_start",selbact)]
  myDiffs.mat[indi,selbact]<-tmp2
}

which(rowSums(myZerosOnes.mat)>0)

myDiffs.mat<-myDiffs.mat[,which(colSums(myZerosOnes.mat)>0)]
myZerosOnes.mat<-myZerosOnes.mat[,which(colSums(myZerosOnes.mat)>0)]

myZerosOnes.mat.nams<-myZerosOnes.mat
colnames(myDiffs.mat)<-colnames(myZerosOnes.mat.nams)<-newNAMS[gsub("_hat","",colnames(myZerosOnes.mat))]

View(t(myZerosOnes.mat.nams[,order(colSums(myZerosOnes.mat.nams), decreasing=T)]))
View(t(myDiffs.mat[,order(colSums(myZerosOnes.mat.nams), decreasing=T)]))


wShift<-lapply(wShift.tmp, function(x) {y=x[gsub("_hat","",union.targeted.bact)]; names(y)<-gsub("_hat","",union.targeted.bact); y[which(is.na(y))]<-0;return(y)})
wShift.mat<-as.matrix(as.data.frame(wShift))
rownames(wShift.mat)<-newNAMS[rownames(wShift.mat)]


mord<-myDiffs.mat[,order(colSums(myZerosOnes.mat.nams), decreasing=T)]

wShift.mat[colnames(mord),rownames(mord)][t(myZerosOnes.mat.nams[,order(colSums(myZerosOnes.mat.nams), decreasing=T)])==F]<-0

View(wShift.mat[colnames(mord),rownames(mord)])
wentUp<-names(which(sign(rowSums(wShift.mat[colnames(mord),rownames(mord)]))==1))
wentDown<-names(which(sign(rowSums(wShift.mat[colnames(mord),rownames(mord)]))==-1))




## extracting only 0Pos ##


interestingIndi<-names(which(TFmatUP[21,]))
myZerosOnes.mat<-matrix(0, nrow=length(interestingIndi),ncol = length(union.targeted.bact ))
myDiffs.mat<-matrix(0, nrow=length(interestingIndi),ncol = length(union.targeted.bact ))
rownames(myZerosOnes.mat)<-rownames(myDiffs.mat)<-interestingIndi
colnames(myZerosOnes.mat)<-colnames(myDiffs.mat)<-union.targeted.bact

upcat<-c("hNegPos","h0Pos","hPosmorePos", "hNeg0", "hNeglessNeg")
downcat<-c("hPosNeg","hPos0","hNegmoreNeg","hPoslessPos","h0Neg")

for(indi in interestingIndi){
  myMetab="C01050"
  tmp<-listOfH[[indi]][[myMetab]]
  selbact<-unlist(tmp[which(names(tmp)%in%upcat)])
  myZerosOnes.mat[indi,selbact]<-1
  
  tmp2<-matlist.tmp[[indi]][["wSmatHat"]][myMetab,selbact]-matlist.tmp[[indi]][["wSmatStart"]][myMetab,gsub("_hat","_start",selbact)]
  myDiffs.mat[indi,selbact]<-tmp2
}

which(rowSums(myZerosOnes.mat)>0)

myDiffs.mat<-myDiffs.mat[,which(colSums(myZerosOnes.mat)>0)]
myZerosOnes.mat<-myZerosOnes.mat[,which(colSums(myZerosOnes.mat)>0)]

myZerosOnes.mat.nams<-myZerosOnes.mat
colnames(myDiffs.mat)<-colnames(myZerosOnes.mat.nams)<-newNAMS[gsub("_hat","",colnames(myZerosOnes.mat))]

View(t(myZerosOnes.mat.nams[,order(colSums(myZerosOnes.mat.nams), decreasing=T)]))
View(t(myDiffs.mat[,order(colSums(myZerosOnes.mat.nams), decreasing=T)]))


wShift<-lapply(wShift.tmp, function(x) {y=x[gsub("_hat","",union.targeted.bact)]; names(y)<-gsub("_hat","",union.targeted.bact); y[which(is.na(y))]<-0;return(y)})
wShift.mat<-as.matrix(as.data.frame(wShift))
rownames(wShift.mat)<-newNAMS[rownames(wShift.mat)]


mord<-myDiffs.mat[,order(colSums(myZerosOnes.mat.nams), decreasing=T)]

wShift.mat[colnames(mord),rownames(mord)][t(myZerosOnes.mat.nams[,order(colSums(myZerosOnes.mat.nams), decreasing=T)])==F]<-0

View(wShift.mat[colnames(mord),rownames(mord)])
wentUp<-names(which(sign(rowSums(wShift.mat[colnames(mord),rownames(mord)]))==1))
wentDown<-names(which(sign(rowSums(wShift.mat[colnames(mord),rownames(mord)]))==-1))


#########################################################################################################