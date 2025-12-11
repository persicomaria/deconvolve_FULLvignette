options(warn = -1)
setwd("/home/maria/deconvolve_github_persicomaria/FULL/codechuncks")

load("~/deconvolve_github_persicomaria/cmpd_ko_role_table_combined_version_with_pathways_v6.rdata")
load("~/deconvolve_github_persicomaria/FULL/codechuncks/DataRR/kosbyspe_25816_331.rda")

# step 0.a , preamble
# build detailed_flat
#detailed_flat[[16]][[1]]$NAME

# step 0.b , preamble
# build kosInkeggModID ; it will be a named list: moduleID -> vector of KOs


kosInkeggModID<-list()
cmpdsInkeggModID<-list()
for(i in 1:557){# len of detailed_flat[[i]][[1]]$ENTRY
  
  modID<-as.character(detailed_flat[[i]][[1]]$ENTRY)
  
  kosInkeggModID[[modID]]<-list()
  cmpdsInkeggModID[[modID]]<-list()
  
  tmp1<-detailed_flat[[i]][[1]]$DEFINITION
  # Extract all KO identifiers (K + 5 digits)
  tmp2 <- unlist(regmatches(tmp1, gregexpr("K\\d{5}", tmp1)))
  kosInkeggModID[[modID]]<-tmp2
  cmpdsInkeggModID[[modID]]<-detailed_flat[[i]][[1]]$COMPOUND
}

length(names(kosInkeggModID))
head(names(kosInkeggModID))
length(names(cmpdsInkeggModID))
head(names(cmpdsInkeggModID))

cmpdsInkeggModID[["M00168"]]

kosInkeggModID[["M00168"]]
kosInkeggModID[["M00006"]]
#[1] "K13937" "K00036" "K19243" "K01057" "K07404" "K00033"
save(kosInkeggModID,cmpdsInkeggModID,file="./DataRR/kosANDcmpdsInEach_KEGG_ModuleID.list.rda")

# step  ,derive hash h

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
  #tmp<-stringr::str_split_fixed(assoc, "_",2)[,2]
  #assoc_restricted_kos_completeness_of_bact<- tmp[tmp %in%  present_kos] 
  # store in hash
  h[[col]] <- assoc#assoc_restricted_kos_completeness_of_bact #
}
# the quadruplet of interest: 1278306_316435_596315_UP000307517
head(h[["1278306"]])
head(h[["316435"]])
head(h[["596315"]])
head(h[["UP000307517"]])

# step 2

library(tidyverse)

# h is your named list: h[["1278306"]] etc.
df <- imap_dfr(h, ~{
  tibble(
    genome = .y,
    pair   = .x
  ) %>%
    separate(pair, into = c("module", "ko"), sep = "_", remove = TRUE)
})
head(df)
# A tibble: 6 × 3
#genome  module ko    
#<chr>   <chr>  <chr> 
#  1 1002367 M00014 K00012
#2 1002367 M00014 K12447
#3 1002367 M00014 K16190
#4 1002367 M00014 K00699

# another branch or just part of the workflow ?
######################################################################################################
## here you can merge with Eva's object....but how to link with kos given that in Eva's obj there are EC?
#####################################################################################################
head(cmpd_ko_role_table_combined)
#        EC Compound      Role Confidence                 Source Reaction_ID Stoichiometry SignCoef
#1 1.1.1.1   C00226 substrate       high kegg_enzyme & kegg_rxn      R00623             1       -1
#2 1.1.1.1   C00003 substrate       high kegg_enzyme & kegg_rxn      R00623             1       -1
#3 1.1.1.1   C00071   product       high kegg_enzyme & kegg_rxn      R00623             1        1
#4 1.1.1.1   C00004   product       high kegg_enzyme & kegg_rxn      R00623             1        1
#5 1.1.1.1   C00080   product       high kegg_enzyme & kegg_rxn      R00623             1        1
#6 1.1.1.1   C01612 substrate       high kegg_enzyme & kegg_rxn      R00624             1       -1
#Equation
#1 C00226 + C00003 <=> C00071 + C00004 + C00080
#2 C00226 + C00003 <=> C00071 + C00004 + C00080
#3 C00226 + C00003 <=> C00071 + C00004 + C00080
#4 C00226 + C00003 <=> C00071 + C00004 + C00080
#5 C00226 + C00003 <=> C00071 + C00004 + C00080
#6 C01612 + C00003 <=> C01450 + C00004 + C00080

names(detailed_flat[[13]][[1]])

head(names(detailed_flat[[13]][[1]]$ORTHOLOGY))
#[1] "K00248" "K00232" "K07511" "K14729" "K05605" "K23146"
head(as.vector(detailed_flat[[13]][[1]]$ORTHOLOGY))

detailed_flat[[13]][[1]]$REACTION
#    R04432,R12356             R03045             R03158             R01608      R00705,R00706 
#"C00100 -> C00894" "C00894 -> C05668" "C05668 -> C01013" "C01013 -> C00222" "C00222 -> C00024" 

detailed_flat[[13]][[1]]$REFERENCE
detailed_flat[[13]][[1]]$COMPOUND
detailed_flat[[13]][[1]]$COMPLETE
#[190] "nhe  Fusarium vanettenii"                                            
#[191] "ffc  Fusarium falciforme"                                            
#[192] "fkr  Fusarium keratoplasticum"

library(KEGGREST)
library(dplyr)
library(tidyr)
library(purrr)
library(tibble)
# Helper: split vector into chunks
chunk_vec <- function(x, chunk_size) {
  split(x, ceiling(seq_along(x)/chunk_size))
}

# 1. Build KO → Reaction map
ko_ids <- unique(df$ko)
length(ko_ids)

# Use keggLink to get reaction IDs
#ko2rn_raw <- keggLink("rn", ko_ids)
# ko2rn_raw is a named character vector: names = KO, values = RNs (might be multiple, separated by \t)
#ko2rn <- lapply(ko2rn_raw, function(x) strsplit(x, "\t")[[1]])
#names(ko2rn) <- names(ko2rn_raw)

# more robust solution
source("./src/build_ko_rn_and_rxn_info.R")

# Helper: split vector into chunks
chunk_vec <- function(x, chunk_size) {
  split(x, ceiling(seq_along(x)/chunk_size))
}

# clean KO names (remove accidental prefixes like "1." etc)
clean_ko_name <- function(x) {
  x <- as.character(x)
  x <- sub("^[0-9]+\\.", "", x)   # remove leading "1." or "2." etc
  x <- sub("^ko:", "", x)         # remove ko: prefix if present
  x
}
# ko_ids <- unique(df$ko)
# maps <- build_ko_rn_and_rxn_info_v2(ko_ids,
#                                    ko_chunk_size = 40,
#                                    ko_sleep = 0.6,
#                                    rxn_chunk_size = 40,
#                                    rxn_sleep = 0.6,
#                                    verbose = TRUE)
# ko2rn <- maps$ko2rn
# rn_info <- maps$rn_info



# 
maps <- build_ko_rn_and_rxn_info_v2(ko_ids,
                                  ko_chunk_size = 40,
                                  ko_sleep = 0.6,
                                  rxn_chunk_size = 40,
                                  rxn_sleep = 0.6,
                                  verbose = TRUE)

 # ko2rn:
  ko2rn <- maps$ko2rn
 length(ko2rn)
  #
 # rn_info (data.frame with columns rn, EC, equation)
 # this does not work 
 rn_info <- maps$rn_info
 dim(rn_info)
 str(maps)

 # recap
#  KO → RN mapping is correct
# ✅ Reaction retrieval via keggGet("rn:Rxxxx") works
# ❌ The earlier code failed because of how keggGet() handles vectors of reaction IDs.
 
# KEGGREST often fails silently when you give it multiple RN IDs at once, especially >10.
# But keggGet("rn:R00286") works great.
 
# So the solution is:
   
#   ✅ Fetch reactions one-by-one (or in small batches) with retries & caching
 
# No need to requery KOs—you already have ko2rn.
 
# Below is a fully working, bulletproof implementation that:
   
#   ✔ loops over RN IDs one-by-one
# ✔ uses retries and sleep to avoid KEGG throttling
# ✔ parses ENTRY, EC, EQUATION, NAME, DEFINITION
# ✔ stores everything in a tibble
# ✔ caches everything locally (so you never requery) 
 
# 1. Reaction Fetcher with Automatic Parsing + Caching
 source("./src/get_reaction_info.R")
 
# 2. Run over all your RN IDs

 # ko2rn you already have from earlier
 all_rn <- sort(unique(unlist(ko2rn)))
 all_rn <- all_rn[nzchar(all_rn)]
 
 # local environment = your reaction database cache
 reaction_cache <- new.env(parent = emptyenv())
 
 # fetch all
 rn_info <- bind_rows(lapply(all_rn, get_reaction_info, cache_env = reaction_cache))
 
 saveRDS(as.list(reaction_cache), "reaction_cache.rds")
 
 #reaction_cache <- list2env(readRDS("reaction_cache.rds"), parent = emptyenv())
 
# 3. Build KO → EC and KO → equation
 ko2ec <- lapply(names(ko2rn), function(k) {
   rns <- ko2rn[[k]]
   ecs <- rn_info$EC[match(rns, rn_info$rn)]
   ecs <- unique(ecs[!is.na(ecs)])
   if(length(ecs)==0) NA_character_ else paste(ecs, collapse=";")
 })
 names(ko2ec) <- names(ko2rn)
 
 ko2eq <- lapply(names(ko2rn), function(k) {
   rns <- ko2rn[[k]]
   eqs <- rn_info$equation[match(rns, rn_info$rn)]
   eqs <- unique(eqs[!is.na(eqs)])
   if(length(eqs)==0) NA_character_ else paste(eqs, collapse=" || ")
 })
 names(ko2eq) <- names(ko2rn)
 
# 4. Expand your dataframe df
 
 df_expanded <- df %>%
   mutate(
     EC = ko2ec[ko],
     equation = ko2eq[ko]
   )
# You now have:
   
#   KO → RN
 
# RN → EC, equation, definition

# KO → EC, KO → equation
 
# Genome(ncbi taxon id for our collection of bacteria) × Module × KO × EC × ReactionEquation
 
# All fully parsed and cached.

head(df_expanded)
df_expanded$EC

# from create_showcase* we have selected M00169_K01006 (pattern 110 in data frame pm , presence of module in bact from ref spec, bact from xtrs, bact from shared)
# M00169_K01006
#pm3 <- build_presence_matrix3(
#  bacteriaA = "1002367",# ref specific
#  bacteriaB = "UP000307517",# xtrs
#  bacteriaC = "1035188",# shared
#  h = h
#)
idx.modOfInterest<-which(df_expanded[,"module"] == "M00169")
df_restricted<-df_expanded[idx.modOfInterest,]
dim(df_restricted)
idx.kosOfInterest<-which(names(df_restricted$equation) == "K01006")
df_restricted.2<-df_restricted[idx.kosOfInterest,]
dim(df_restricted.2)
#169 5
View(df_restricted.2)
unique(df_restricted.2$equation)
# [[1]]
#[1] "C00002 + C00022 + C00009 <=> C00020 + C00074 + C00013"
# to dos
#inspect transition cat Smat for these metabolites and for the 3 bacteria selected 
result2$wSmatDiffCateg[c("C00002","C00022","C00009","C00020","C00074","C00013"),c("","","")]
save(df_expanded,file="./DataRR/txID_mod_ko_ec_rn_equation.rda") 

 # but it has not rn_info !!!
save(maps,file="./DataRR/maps_kos2rn2rnInfo.rda")

############################################ end branching ########################
# step 2
# Build presence/absence matrices
#Module × Genome matrix
module_mat <- df %>%
  distinct(genome, module) %>%
  mutate(value = 1) %>%
  pivot_wider(names_from = genome, values_from = value, values_fill = 0)

#KO × Genome matrix
ko_mat <- df %>%
  distinct(genome, ko) %>%
  mutate(value = 1) %>%
  pivot_wider(names_from = genome, values_from = value, values_fill = 0)
#These two matrices are the core objects for comparative functional genomics.

# step 3 Compute genome–genome functional similarity (Jaccard similarity is standard for presence/absence)
# it allows to have a similarity score between every pair of bacteria based on modules.
#Do the same with KO matrix if needed.

library(vegan)

# convert to matrix, remove module column
m <- as.matrix(module_mat[,-1])

# Jaccard distances between genomes
dist_j <- vegdist(t(m), method = "jaccard")

# Convert to similarity
sim_j <- 1 - as.matrix(dist_j)


# step 4
pathogens <- c("1278306", "316435", "596315", "UP000307517")
nonpath   <- setdiff(colnames(module_mat), pathogens)
#Example: similarity of each pathogen to every non-pathogen
sim_path_nonpath <- sim_j[pathogens, nonpath, drop = FALSE]

#  Which normal bacteria are functionally closest to each pathogen?
  
#  Does pathogen X share ≥50% of its modules with a normal gut bacterium?
  
#  Are some KOs enriched only in pathogens?

# step 5
shared_modules <- function(g1, g2) {
  intersect(
    df %>% filter(genome == g1) %>% pull(module),
    df %>% filter(genome == g2) %>% pull(module)
  )
}
shared_modules("1278306", "1002367")

shared_kos <- function(g1, g2) {
  intersect(
    df %>% filter(genome == g1) %>% pull(ko),
    df %>% filter(genome == g2) %>% pull(ko)
  )
}


#“Can an oral pathogen infiltrate gut flora because it can contribute similar metabolites (same modules/KOs) as normal gut bacteria?”

#You can test this by:
  
#  Checking similarity scores

#Identifying shared metabolic modules (e.g. amino acid biosynthesis, glycan pathways)

#Looking for “complementation” modules (pathogen contributes something missing in gut community)

#If a pathogen shares many core intestinal metabolic modules, it is more likely to:
  
#  Compete effectively

#Complement other members (cross-feeding)

#Survive colonization bottlenecks

#This is a valid ecological hypothesis and supported by metabolic network theory.

