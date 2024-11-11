setwd("~/deconvolve_github_persicomaria/FULL/codechuncks/")

library(PCAtools)

# Load tidyr package
library(tidyr)
library(dplyr)

library(ggplot2)

library(grid)  # Needed for the arrow function

source("mybiplotdebug1bis.R")
######## HEA 8  CLUSTER 8
load("./rObjects/pcatoolsResWed9stOct24.ChoosenThreshold005.rda")

load("./rObjects/clValidTrajectories_Wed9Oct2024.rda")

load("./rObjects/toplot_FIN_Wed9Oct2024.rda")

######################################################################
i=8
str(pcatoolsRes[[i]])
ls()

heaString=paste('hea',i,sep="") 
heaString

A<-as.matrix(pcatoolsRes[[i]]$rotated[,1:2])
dim(A)
#209 2
length(grep("_ref", rownames(A))) #85
length(grep("_hat", rownames(A))) #62
length(grep("_start", rownames(A))) #62

newnams<-gsub("_hat","",gsub("_ref","",gsub("_start","",rownames(A)) ) )

clValidTrajectories[[heaString]]$num

# 1  2  3  4  5  6  7  8<-  9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 27 28 29 30 
#36 14  3  3  1  1  1 14<-  1  3  4  3  1  2  1  1  1  2  1  1  1  1  1  1  1  1  1  1  1  1 

cl_id= 8 #14 members
cl_id
names( which(clValidTrajectories[[heaString]]$memberships == cl_id ))
# are there 14 names? yes there are 
#[1] "264199" "411461" "471870" "511145" "537937" "556269" "61171"  "622312" "658087" "702447" "717962" "742725" "857290" "862965"

mysel_clX=paste('mysel_',cl_id,sep="")
mysel_clX=which(newnams %in% names( which(clValidTrajectories[[heaString]]$memberships == cl_id )))
rownames(A)[mysel_clX]
#Are there > 14*3=42 selected for display bacteria?
#[1] 42
#[1] "511145_hat"   "537937_hat"   "264199_hat"   "702447_hat"   "862965_hat"   "411461_hat"   "556269_hat"   "471870_hat"  
#[9] "857290_hat"   "742725_hat"   "622312_hat"   "61171_hat"    "717962_hat"   "658087_hat"   "511145_start" "537937_start"
#[17] "264199_start" "702447_start" "862965_start" "411461_start" "556269_start" "471870_start" "857290_start" "742725_start"
#[25] "622312_start" "61171_start"  "717962_start" "658087_start" "511145_ref"   "537937_ref"   "264199_ref"   "702447_ref"  
#[33] "862965_ref"   "411461_ref"   "556269_ref"   "471870_ref"   "857290_ref"   "742725_ref"   "622312_ref"   "61171_ref"   
#[41] "717962_ref"   "658087_ref" 
cl_id

dim(toplot_FIN[[i]])# 104, there are NA because of ref missing in hat&start and hat&start missing in ref

View(toplot_FIN[[i]][names( which(clValidTrajectories[[heaString]]$memberships ==cl_id )), ])
plt<-mybiplotdebug( pcatoolsRes[[i]],
                    mysel_clX,#vector of indices
                    showLoadings = T,
                    labSize = 3.5,
                    pointSize = 3,
                    sizeLoadingsNames = 2.5,
                    lengthLoadingsArrowsFactor = 0.5,
                    ntopLoadings = 5,
                    max.overlaps = 100,
                    
                    lab = rownames(pcatoolsRes[[i]]$rotated),
                    selectLab=rownames(pcatoolsRes[[i]]$rotated)[mysel_clX],#rownames(pcatoolsRes[[i]]$rotated)[ which(newnams %in% names(which(hclusgrp==cl_id)))],
                    #c(newNAMS[ s1],
                    #     newNAMS[ s2],
                    #    newNAMS[ s1],
                    #   newNAMS[ s2]
                    #), 
                    colLoadingsArrows="grey", 
                    colby = 'subgroups',#pcatoolsRes[[i]]$metadata$subgroups[which(newnams %in% names(which(hclusgrp==cl_id)))], # turquoise grey40 darkgreen blue orange lightgreen
                    colkey = c(
                      hat_shrd = "darkolivegreen3",
                      #hat_intxtrs = 'gold3',
                      hat_spcfc='blue',
                      hat_xtrs= 'orange',
                      
                      start_shrd='darkgreen',
                      #start_intxtrs='salmon',
                      start_spcfc='navy',
                      start_xtrs='gray40', #they were zeros
                      
                      ref_shrd='lightgreen',
                      #ref_intxtrs='gold',
                      ref_spcfc='violet'),
                    
                    #colkey = c(hat = "darkolivegreen3", start = 'darkgreen',ref='lightgreen'),
                    ylim=c(-5, 2.5),
                    xlim=c(-15, 0)
)

clID=paste('cl',cl_id,sep = "")
clID
pcatoolsRes[[i]][[clID]]<-plt

fileName=paste('pca_SWmat_Wed16Oct24_', clID,'_',heaString,'.pdf',sep="")
pdf(fileName, width =20, height=26)
#return(list( hm.disj, )
plot(pcatoolsRes[[i]][[clID]])
dev.off()

# faceting with ggplot
LastC=dim(toplot_FIN[[i]])[2]
colnames(toplot_FIN[[i]])[LastC]<-"PC1.z";colnames(toplot_FIN[[i]])[LastC-1]<-"PC2.z"

df<-data.frame(id=rownames(toplot_FIN[[i]]),
               clIDS=as.vector(clValidTrajectories[[heaString]]$memberships),
               toplot_FIN[[i]])


# Reshape from wide to long, ensuring the id column is retained
df_long <- pivot_longer(
  df,
  cols = starts_with("PC"),  # Columns to reshape
  names_to = c(".value", "status"),  # Split column names into value and status
  names_pattern = "PC(\\d)\\.(.*)",  # Extract PC number and status
  values_drop_na = TRUE  # In case there are any missing values
)

df_long$status <- recode(df_long$status, x = "reference", y = "start", z = "hat")
# Ensure that the original `id` column is retained during the reshaping process


# Print the reshaped data
print(df_long)
# Load required libraries

fileName=paste('trajectories_SWmat_Wed16Oct24_allClusters_',heaString,'.pdf',sep="")

pdf(fileName, width =20, height=36)
# Plot the trajectories with arrows using geom_segment
ggplot(df_long, aes(x = `1`, y = `2`, color = status, group = id)) +
  geom_point(size = 3) +  # Plot points for each status
  # Add arrows between the statuses (start -> hat -> reference)
  geom_segment(aes(xend = lead(`1`), yend = lead(`2`)), 
               arrow = arrow(length = unit(0.3, "cm")),  # Add arrowhead
               show.legend = FALSE) +                   # Hide line legend
  theme_minimal() +                                     # Apply a minimal theme
  labs(title = "Item Trajectories with Arrows",
       x = "PC1",
       y = "PC2") +
  scale_color_manual(values = c("start" = "blue", "intermediate" = "orange", "reference" = "green", "hat" = "red")) +
  facet_wrap(~ clIDS, nrow = 15, ncol = 2) +  # Arrange facets in a grid with M rows and N columns
  theme(legend.position = "right")           # Position the legend to the right
dev.off()

# Plot the trajectories using ggplot2 with faceting
ggplot(df_long, aes(x = `1`, y = `2`, color = status, group = id)) +
  geom_point(size = 3) +                       # Plot points for each status
  geom_line() +                                # Connect the points with lines to show trajectories
  theme_minimal() +                            # Apply a minimal theme
  labs(title = "Item Trajectories Faceted by Cluster IDs",
       x = "PC1",
       y = "PC2") +
  scale_color_manual(values = c("start" = "blue", "intermediate" = "orange", "reference" = "green", "hat" = "red")) +
  facet_wrap(~ clIDS, nrow = 1) +              # Facet by clIDS, with 1 row of facets
  theme(legend.position = "right")             # Position the legend to the right

ggplot(df_long, aes(x = `1`, y = `2`, color = status, group = id)) +
  geom_point(size = 3) +                       # Plot points for each status
  geom_line() +                                # Connect the points with lines to show trajectories
  theme_minimal() +                            # Apply a minimal theme
  labs(title = "Item Trajectories Faceted by Cluster IDs",
       x = "PC1",
       y = "PC2") +
  scale_color_manual(values = c("start" = "blue", "intermediate" = "orange", "reference" = "green", "hat" = "red")) +
  facet_wrap(~ clIDS, nrow = 20, ncol = 3) +    # Arrange facets in 6 rows and 5 columns
  theme(legend.position = "right")             # Position the legend to the right

#toplot_FIN_longF[[i]]<-df_long

# Plot the trajectories using ggplot2
ggplot(df_long, aes(x = `1`, y = `2`, color = status, group = id)) +
  geom_point(size = 3) +   # Plot points for each status
  geom_line() +            # Connect the points with lines to show trajectories
  facet_wrap(~ clIDS, nrow = 1) +  # Facet by cluster
  theme_minimal() +        # Apply a minimal theme
  labs(title = "Item Trajectories Across Different Statuses",
       x = "PC1",
       y = "PC2") +
  scale_color_manual(values = c("start" = "blue", "hat" = "orange", "reference" = "green")) +
  
  
  ggplot(df_long, aes(x = x, y = y, color = status, group = item)) +
  geom_point(size = 3) +
  geom_line() +  # Connect the points (trajectories)
  facet_wrap(~ cluster, nrow = 1) +  # Facet by cluster
  theme_minimal() +
  labs(title = "Item Trajectories by Cluster", x = "X Coordinate", y = "Y Coordinate")

####################################### junk
toplot_FIN_longF<-list()
i=28
toplot_FIN_longF[[i]]<-list()
#toplot_FIN_longF[[i]]<-tidyr::pivot_longer(as.matrix(toplot_FIN[[i]]))
#head(toplot_FIN[[i]])



# Sample data
#df <- data.frame(
#id = c(1118060, 1121101, 1123263),
#PC1.x = c(-9.5195015, -0.8405001, 0.0000000),
#PC2.x = c(-4.755032, 5.269687, 0.000000),
#PC1.y = c(0.000000, 0.000000, -9.543084),
#PC2.y = c(0.000000, 0.000000, -4.772612),
#PC1.z = c(0.000000, 0.000000, -8.458985),
#PC2.z = c(0.000000, 0.000000, -2.992673)
#)
###############################################################################

cl_id= 11 #4 members
names( which(clValidTrajectories[[heaString]]$memberships ==cl_id ))
mysel_clX=paste('mysel_',cl_id,sep="")
mysel_clX=which(newnams %in% names( which(clValidTrajectories[[heaString]]$memberships ==cl_id )))
rownames(A)[mysel_clX]
#[1] "435591_hat"   "226186_hat"   "457412_hat"   "435591_start" "226186_start" "457412_start" "435591_ref"   "226186_ref"   "457412_ref"  

cl_id= 8 #3 members
names( which(clValidTrajectories[[heaString]]$memberships ==cl_id ))
mysel_cl8=which(newnams %in% names( which(clValidTrajectories[[heaString]]$memberships ==cl_id )))
rownames(A)[mysel_cl8]
#[1] "264199_hat"   "411460_hat"   "411461_hat"   "264199_start" "411460_start" "411461_start" "264199_ref"   "411460_ref"   "411461_ref" 

cl_id= 9 #3 members
names( which(clValidTrajectories[[heaString]]$memberships ==cl_id ))
mysel_cl9=which(newnams %in% names( which(clValidTrajectories[[heaString]]$memberships ==cl_id )))
rownames(A)[mysel_cl9]
#[1] "347253_hat"   "411470_hat"   "552398_hat"   "347253_start" "411470_start" "552398_start"

cl_id= 2 #11 members
names( which(clValidTrajectories[[heaString]]$memberships ==cl_id ))
mysel_cl2=which(newnams %in% names( which(clValidTrajectories[[heaString]]$memberships ==cl_id )))
rownames(A)[mysel_cl2]

cl_id= 1 #11 members
names( which(clValidTrajectories[[heaString]]$memberships ==cl_id ))
mysel_cl1=which(newnams %in% names( which(clValidTrajectories[[heaString]]$memberships ==cl_id )))
rownames(A)[mysel_cl1]

# just a visualization restricted to only members of cluster X

source("mybiplotdebug.R")

cl_id=8
View(toplot_FIN[[2]][names( which(clValidTrajectories[[heaString]]$memberships ==cl_id )), ])
plt<-mybiplotdebug( pcatoolsRes[[i]],
                    mysel_cl8,#vector of indices
                    showLoadings = T,
                    labSize = 3.5,
                    pointSize = 3,
                    sizeLoadingsNames = 2.5,
                    lengthLoadingsArrowsFactor = 0.5,
                    ntopLoadings = 5,
                    max.overlaps = 100,
                    
                    lab = rownames(pcatoolsRes[[i]]$rotated),
                    selectLab=rownames(pcatoolsRes[[i]]$rotated)[mysel_cl8],#rownames(pcatoolsRes[[i]]$rotated)[ which(newnams %in% names(which(hclusgrp==cl_id)))],
                    #c(newNAMS[ s1],
                    #     newNAMS[ s2],
                    #    newNAMS[ s1],
                    #   newNAMS[ s2]
                    #), 
                    colLoadingsArrows="grey", 
                    colby = 'subgroups',#pcatoolsRes[[i]]$metadata$subgroups[which(newnams %in% names(which(hclusgrp==cl_id)))], # turquoise grey40 darkgreen blue orange lightgreen
                    colkey = c(
                      hat_shrd = "darkolivegreen3",
                      #hat_intxtrs = 'gold3',
                      hat_spcfc='blue',
                      hat_xtrs= 'orange',
                      
                      start_shrd='darkgreen',
                      #start_intxtrs='salmon',
                      start_spcfc='navy',
                      start_xtrs='gray40', #they were zeros
                      
                      ref_shrd='lightgreen',
                      #ref_intxtrs='gold',
                      ref_spcfc='violet'),
                    
                    #colkey = c(hat = "darkolivegreen3", start = 'darkgreen',ref='lightgreen'),
                    #ylim=c(250, -250),
                    #xlim=c(-250, 250)
)

clID=paste('cl',cl_id,sep = "")
clID
pcatoolsRes[[i]][[clID]]<-plt

fileName=paste('pca_SWmat_Wed9Oct24_', clID,'_',heaString,'.pdf',sep="")
pdf(fileName, width =20, height=26)
#return(list( hm.disj, )
plot(pcatoolsRes[[i]][[clID]])
dev.off()

cl_id=1 ##41 members
View(toplot_FIN[[2]][names( which(clValidTrajectories[[heaString]]$memberships ==cl_id )), ])
clID=paste('cl',cl_id,sep = "")
clID

names( which(clValidTrajectories[[heaString]]$memberships ==cl_id ))
mysel_cl1=which(newnams %in% names( which(clValidTrajectories[[heaString]]$memberships ==cl_id )))
rownames(A)[mysel_cl1]
#source("mybiplot.R")
plt<-mybiplotdebug(   pcatoolsRes[[i]],
                      mysel_cl1,#vector of indices
                      showLoadings = T,
                      labSize = 3.5,
                      pointSize = 3,
                      sizeLoadingsNames = 2.5,
                      lengthLoadingsArrowsFactor = 0.5,
                      ntopLoadings = 5,
                      max.overlaps = 26,
                      
                      lab = rownames(pcatoolsRes[[i]]$rotated),
                      selectLab=rownames(pcatoolsRes[[i]]$rotated)[mysel_cl1],#rownames(pcatoolsRes[[i]]$rotated)[ which(newnams %in% names(which(hclusgrp==cl_id)))],
                      #c(newNAMS[ s1],
                      #     newNAMS[ s2],
                      #    newNAMS[ s1],
                      #   newNAMS[ s2]
                      #), 
                      colLoadingsArrows="grey", 
                      colby = 'subgroups',#pcatoolsRes[[i]]$metadata$subgroups[which(newnams %in% names(which(hclusgrp==cl_id)))], # turquoise grey40 darkgreen blue orange lightgreen
                      colkey = c(
                        hat_shrd = "darkolivegreen3",
                        #hat_intxtrs = 'gold3',
                        hat_spcfc='blue',
                        hat_xtrs= 'orange',
                        
                        start_shrd='darkgreen',
                        #start_intxtrs='salmon',
                        start_spcfc='navy',
                        start_xtrs='gray40', #they were zeros
                        
                        ref_shrd='lightgreen',
                        #ref_intxtrs='gold',
                        ref_spcfc='violet'),
                      
                      #colkey = c(hat = "darkolivegreen3", start = 'darkgreen',ref='lightgreen'),
                      #ylim=c(250, -250),
                      #xlim=c(-250, 250)
)

#clID=paste('cl',cl_id,sep = "")
pcatoolsRes[[i]][[clID]]<-plt
clID
fileName=paste('pca_SWmat_Wed9Oct24_', clID,'_',heaString,'.pdf',sep="")
pdf(fileName, width =20, height=26)
#return(list( hm.disj, )
plot(pcatoolsRes[[i]][[clID]])
dev.off()


cl_id=2 ##11 members
View(toplot_FIN[[2]][names( which(clValidTrajectories[[heaString]]$memberships ==cl_id )), ])
clID=paste('cl',cl_id,sep = "")

clID

names( which(clValidTrajectories[[heaString]]$memberships ==cl_id ))
mysel_cl2=which(newnams %in% names( which(clValidTrajectories[[heaString]]$memberships ==cl_id )))
rownames(A)[mysel_cl2]
#source("mybiplot.R")
plt<-mybiplotdebug(   pcatoolsRes[[i]],
                      mysel_cl2,#vector of indices
                      showLoadings = T,
                      labSize = 3.5,
                      pointSize = 3,
                      sizeLoadingsNames = 2.5,
                      lengthLoadingsArrowsFactor = 0.5,
                      ntopLoadings = 5,
                      max.overlaps = 26,
                      
                      lab = rownames(pcatoolsRes[[i]]$rotated),
                      selectLab=rownames(pcatoolsRes[[i]]$rotated)[mysel_cl2],#rownames(pcatoolsRes[[i]]$rotated)[ which(newnams %in% names(which(hclusgrp==cl_id)))],
                      #c(newNAMS[ s1],
                      #     newNAMS[ s2],
                      #    newNAMS[ s1],
                      #   newNAMS[ s2]
                      #), 
                      colLoadingsArrows="grey", 
                      colby = 'subgroups',#pcatoolsRes[[i]]$metadata$subgroups[which(newnams %in% names(which(hclusgrp==cl_id)))], # turquoise grey40 darkgreen blue orange lightgreen
                      colkey = c(
                        hat_shrd = "darkolivegreen3",
                        #hat_intxtrs = 'gold3',
                        hat_spcfc='blue',
                        hat_xtrs= 'orange',
                        
                        start_shrd='darkgreen',
                        #start_intxtrs='salmon',
                        start_spcfc='navy',
                        start_xtrs='gray40', #they were zeros
                        
                        ref_shrd='lightgreen',
                        #ref_intxtrs='gold',
                        ref_spcfc='violet'),
                      
                      #colkey = c(hat = "darkolivegreen3", start = 'darkgreen',ref='lightgreen'),
                      #ylim=c(250, -250),
                      #xlim=c(-250, 250)
)

#clID=paste('cl',cl_id,sep = "")
pcatoolsRes[[i]][[clID]]<-plt
clID
fileName=paste('pca_SWmat_Wed9Oct24_', clID,'_',heaString,'.pdf',sep="")
pdf(fileName, width =20, height=26)
#return(list( hm.disj, )
plot(pcatoolsRes[[i]][[clID]])
dev.off()

##################################### heatmap showing association compounds bacteria, which compounds contributed more in a specific cluster
######################### heatmap showing association bw compounds and bacteria in cluster bestK[i] ##########################################################
######################### in individual hea2 , compounds most contributing for trajectory bestK[i] ##########################################################
#### inspired by http://

#load("toplotByHindScenario1b_reverse_digitalizedBacteria_Wed9Oct24.rda")

A1<-t(toplotByHindScenario1b_reverse_digitalizedBacteria[[i]][rownames(pcatoolsRes[[i]]$loadings),])*pcatoolsRes[[i]]$loadings[,1] # weighted by PCA1
A2<-t(toplotByHindScenario1b_reverse_digitalizedBacteria[[i]][rownames(pcatoolsRes[[i]]$loadings),])*pcatoolsRes[[i]]$loadings[,2] # weighted by PCA2
Afin<-A1+A2 #sum of PCA1+PCA2
dim(Afin)
# 273 3220 
Afin[1:5,1:5]
#C01050        C00123        C02047        C02554        C02992
#457424_hat  2.182412e-02 -7.538256e-02  1.076169e-02  1.552674e-03 -1.733993e-05
#537937_hat -4.743942e-09 -1.102936e-09 -4.776210e-10  1.718587e-10 -3.427824e-13
#264199_hat  0.000000e+00 -2.695596e-09 -1.940796e-09 -6.300799e-11  8.101431e-13
#435590_hat -1.537371e-01 -3.005062e-02 -1.570144e-02  1.288300e-03  2.495246e-05
#702459_hat  5.784152e-02  1.353430e-02  1.851163e-03 -8.833028e-04 -9.385741e-06
Afin[160:165,1:5]
#C01050        C00123        C02047        C02554        C02992
#1034346_start 0.0000000000 -9.583666e-05 -4.817985e-05  2.011727e-08  8.360813e-16
#658086_start  0.0001651343  6.671309e-04 -5.564728e-05 -1.196923e-07 -5.820065e-15
#552398_start  0.0001091824 -1.440689e-05 -1.992877e-05 -7.942189e-08 -3.611582e-16
#658657_start  0.0003965344 -2.170211e-04 -1.547469e-04  6.167110e-07 -2.804394e-15
#469610_start  0.0035190101 -9.840392e-04 -7.018913e-04  2.455797e-06  1.271999e-14
#1118060_start 0.0000000000  1.568620e-03 -1.253619e-03 -4.386199e-06 -1.588009e-14

# plotting the heatmap for each group of trajectories
impbact<-apply(Afin, 1, function(x) names(sort(abs(x), decreasing=T)[1:5]))
dim(impbact)
impbact[,1:6]
#      457424_hat 537937_hat 264199_hat 435590_hat 702459_hat
#[1,] "C06032"   "C01050"   "C06032"   "C01050"   "C01050"  
#[2,] "C16146"   "C01944"   "C03680"   "C08620"   "C06032"  
#[3,] "C06240"   "C06032"   "C15812"   "C06240"   "C07277"  
#[4,] "C00123"   "C15812"   "C00123"   "C06032"   "C06250"  
#[5,] "C03511"   "C02504"   "C05539"   "C00582"   "C00618"

head( unique(as.vector(impbact)))
#[1] "C06032" "C16146" "C06240" "C00123" "C03511" "C01050"
length( unique(as.vector(impbact)))
#
cl_id=1
clID=paste('cl',cl_id,sep = "")

df<-Afin[which(clValidTrajectories[[heaString]]$memberships ==cl_id ),unique(as.vector(impbact))]
threshold=0.05
df_filtered <- df[apply(df, 1, function(row) all(abs(row) >= threshold)), ]

# Step 1: Zero out values below the threshold (in absolute value)
df[df < threshold & df > -threshold] <- 0

# Step 2: Remove rows where all values are zero
df_filtered1 <- df[rowSums(df != 0) > 0, ]
dim(df_filtered1)

df_filtered2 <- df_filtered1[,colSums(df_filtered1) > 0 ]
dim(df_filtered2)

# Print the filtered data frame
str(df_filtered2)
load("./Data/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
load("./Data/NAMSandNAMSinv.updated.rda")
colnames(df_filtered2)<-CHEMnamsKEGGCMPD[colnames(df_filtered2)]
row2_labels<-gsub("_hat","",gsub("_ref","",gsub("_start","",rownames(df_filtered2)) ) )
newNAMS[row2_labels]
rownames(df_filtered2)<-paste(newNAMS[row2_labels],'_',rownames(df_filtered2),sep="")

library(gplots)

fileName=paste('heatmap_SWmat_filtered_Wed9Oct24_', clID,'_',heaString,'.pdf',sep="")
pdf(fileName, width =8, height=4)
heatmap.2(df_filtered2, col=colorRampPalette(c("blue","white","red"))(100), trace="none",Rowv = FALSE,dendrogram = "column", # Only column dendrogram
          cexRow = 0.45,          # Reduce the size of row labels
          cexCol = 0.45,
          srtCol = 45,           # Set column labels at 45-degree angle
          adjCol = c(1, 1),
          margins = c(10, 10),
          lhei=c(3,10), keysize=0.8, #key.par = list(cex=0.5),
          #keysize = 0.8,           # Reduce the size of the color key
          #lwid=c(1,9),
          key.par = list(cex = 0.5))
#mtext(side = 2, at = seq(from = 0.5, to = 3.5, length.out = length(row2_labels)),
#text =as.vector(newNAMS[row2_labels]), las = 1, cex = 0.8, adj = 1,line=-2)

dev.off()
#