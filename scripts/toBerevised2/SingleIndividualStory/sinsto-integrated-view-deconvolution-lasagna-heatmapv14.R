## flowchart TD
##     A["Input objects<br/>result (deconvolution output)<br/>result2 (wSmat matrices + final_variables_cmpds)"] --> B1
## 
##     B1["Zoom-in selection<br/>extractTopNbySortedAbsDiff() /<br/>getBactMetabSubsets()"] --> Q{"What do you want to see?<br/>e.g. did the extra bacteria<br/>contribute to some metabolites?"}
## 
##     Q -->|"Yes"| B1a["xtrsYesOrNo = TRUE<br/>non-zero xtrs unioned into topN"]
##     Q -->|"No"| B1b["xtrsYesOrNo = FALSE<br/>topN by abs(start - hat) only"]
## 
##     B1a --> B2
##     B1b --> B2
## 
##     B2["Build wSmat<br/>cbind wSmatHat/_hat, wSmatStart/_start, wSmatRef/_ref"] --> B3["Subset wSmat to<br/>subsetOfBacteria x subsetOfMetabolites"]
## 
##     B3 --> B4["customizeInput2LasagnaPlot()<br/>see Methodological decisions section"]
## 
##     B4 --> C["Results<br/>inputData: bacteria x metabolites matrix<br/>+ category labels (shared / case-specific / extras / ref-specific)"]
## 
##     C --> D["drawLasagna()<br/>heatmap — rows = bacteria (color-coded by subgroup),<br/>columns = metabolites"]
## 
##     D --> E[Biological interpretation]

## ----chunck0, echo=TRUE, eval=TRUE--------------------------------------------

library(conflicted)
conflicts_prefer(base::union)

# Base & Project paths
BASE_DIR     <- "/home/maria/deconvolve_github_persicomaria/FULL/codechuncks"
RDATA_DIR    <- file.path(BASE_DIR, "ReverseB_Smat_18Sept2025")

# Safely expand tilde for home directory
ROOT_PROJECT <- path.expand("~/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project")

DATA_DIR     <- file.path(ROOT_PROJECT, "data")
SRC_DIR      <- file.path(ROOT_PROJECT, "src")
FIG_DIR      <- file.path(ROOT_PROJECT, "figures")


load(file.path(ROOT_PROJECT, "data", "newNAMS_updated_inv.rda"))
load(file.path(ROOT_PROJECT, "data", "CHEMnamsKEGGCMPD_inv_new.rda"))

# Resolve conflicts only after every package has been attached.
conflicts_prefer(base::`%*%`)
conflicts_prefer(stats::var)


# Base & Project paths
BASE_DIR     <- "/home/maria/deconvolve_github_persicomaria/FULL/codechuncks"
RDATA_DIR    <- file.path(BASE_DIR, "ReverseB_Smat_18Sept2025")

# Safely expand tilde for home directory
#ROOT_PROJECT <- path.expand("~/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project")

DATA_DIR     <- file.path(ROOT_PROJECT, "data")
SRC_DIR      <- file.path(ROOT_PROJECT, "src")
FIG_DIR      <- file.path(ROOT_PROJECT, "figures")
# ── 2. Source R Scripts ──────────────────────────────────────────────────────
#source("./src/")
source(file.path(SRC_DIR,"customizeInput2LasagnaPlot.v4.R"))
source(file.path(SRC_DIR, "draw_horizontalHM_Fig3A.v16.R"))
source(file.path(SRC_DIR, "lasagnaPlot_sources_v7.R"))
source(file.path(SRC_DIR, "compareMetabolicContributions.v5.R"))
# ── 3. Load Data ─────────────────────────────────────────────────────────────
#load(file.path(DATA_DIR, "newNAMS_updated_inv.rda"))
#load(file.path(DATA_DIR, "CHEMnamsKEGGCMPD_new_inv_new.rda"))


## ----chunk1, echo=TRUE, eval=TRUE, fig.width=20, fig.height=14, fig.dpi=300, dev="ragg_png"----
indiStringPairOfInterest <- "hea27_pat6"# "hea27_pat6"

# ---- file-name lists --------------------------------------------------------
#rda_dir <- file.path(ROOT_PROJECT2, "ReverseB_Smat_18Sept2025")
RDATA_DIR    <- file.path(BASE_DIR, "ReverseB_Smat_18Sept2025")
fileNameList_result <- setNames(
  file.path(RDATA_DIR,
            paste0("dcvltn_WvecRescaled_Smat18Sept2025_", indiStringPairOfInterest, ".rda")),
  indiStringPairOfInterest
)

fileNameList_result2 <- setNames(
  file.path(RDATA_DIR,
            paste0("proc_res_WvecRescaled_ReverseB_smat18Sept2025_",
                   indiStringPairOfInterest, ".rda")),
  indiStringPairOfInterest
)

# ---- select a pair and load -------------------------------------------------
load(fileNameList_result[indiStringPairOfInterest])


names(result)


source(file.path(ROOT_PROJECT, "src", "extracttopnbysortedabsdiff.R"))
conflicts_prefer(base::union)
out <- getBactMetabSubsets(
  result           = result,
  sampleID         = "hea27_pat6",
  topNbact_size    = 13,
  topNmetab_size   = 6,
  xtrsYesOrNo      = TRUE,
  BACTnam          = newNAMS_updated,
  CHEMnam          = CHEMnamsKEGGCMPD_new
)

str(out)
subsetOfBacteria    <- out$subsetOfBacteria
subsetOfMetabolites <- out$subsetOfMetabolites

 
load(fileNameList_result2[indiStringPairOfInterest])
 
names(result2)


colnames(result2$wSmatHat)   <- paste0(colnames(result2$wSmatHat),   "_hat")
colnames(result2$wSmatStart) <- paste0(colnames(result2$wSmatStart), "_start")
colnames(result2$wSmatRef)   <- paste0(colnames(result2$wSmatRef),   "_ref")

wSmat <- cbind(result2$wSmatHat, result2$wSmatStart, result2$wSmatRef)
wSmat_hea27_pat6<-wSmat

library(stringr)
ss.idx<-which(stringr::str_split_fixed(colnames(wSmat_hea27_pat6),pattern = "_", 2)[, 1] %in% subsetOfBacteria)
my.ss.bacts<-colnames(wSmat_hea27_pat6)[ss.idx]
wSmat_hea27_pat6_2overleaf<-wSmat_hea27_pat6[subsetOfMetabolites,my.ss.bacts]
dim(wSmat_hea27_pat6_2overleaf)

# mode A (useExactlyProvidedMatrix= TRUE)

labelText<-"hea27_pat6"

#source("./src/")
#source("./src/lasagnaPlot_sources_v7.R")

deconvoluteRes_hea27_pat6<-result

prep_asis <- customizeInput2LasagnaPlot(
  wSmat                            = wSmat_hea27_pat6_2overleaf,# 
  deconvoluteRes                   = deconvoluteRes_hea27_pat6,
  cmpds                            = "default",
  zoomInMetabs                     = "default",
  thresh                           = "default",
  bactList                         = "default",
  finalSelectionOfBactSampleOrFull  = "sample",
  finalSelectionOfMetabsSampleOrFull = "sample",
  sample_size                       = NULL,
  labelText                         = labelText,
  useExactlyProvidedMatrix          = TRUE
)
str(prep_asis$inputData)


sapply(prep_asis$finalSelectionOfBactCategories,length)



## ----chunk2, echo=TRUE, eval=TRUE, fig.width=20, fig.height=14, fig.dpi=300, dev="ragg_png"----
##| echo: true
##| fig-width: 6
##| fig-height: 8
##| fig-dpi: 300
##| fig-align: center
#setwd(ROOT_PROJECT)
res_full <- drawLasagna(
     inputData                          = prep_asis$inputData,
     whichBranch                        = "useExactlyProvidedMatrix",
     finalSelectionOfBactCategories     = prep_asis$finalSelectionOfBactCategories,
     finalSelectionOfMetabsSampleOrFull = NULL,   
     zoomInMetabs                       = subsetOfMetabolites,
     zoomInBacts                        = subsetOfBacteria,
     deconvoluteRes                     = deconvoluteRes_hea27_pat6,
     nClBact                            = NULL,      
     nClCPDS                            = NULL,   
     labelText                          = "hea27_pat6_fig3A",
     title                              = "hea27_pat6",  
     newNAMS                            = newNAMS_updated,
     CHEMnamsKEGGCMPD                   = CHEMnamsKEGGCMPD_new,
     width_per_cell                     = 8, # Increase to widen the cells
     height_per_cell                    = 6,  # Increase to taller the cells
     sample_size                        = NULL,
     savePNG=TRUE,
     savePDF=TRUE,
      pngDir= FIG_DIR,
     saveCSV=TRUE 
     
)
  


## ----chunk3, echo=TRUE, eval=TRUE, fig.width=20, fig.height=14, fig.dpi=300, dev="ragg_png"----
csv_files <- res_full$output_files$csv

stopifnot(
  all(c("Start", "Hat", "Ref") %in% names(csv_files))
)

#csv_files <- res_full$output_files$csv

colnames(read.csv(
  csv_files[["Start"]],
  row.names = 1,
  check.names = FALSE
))


result.a <- compareMetabolicContributions(
  csv_start_path = csv_files[["Start"]],
  csv_ref_path = csv_files[["Ref"]],
  metabolites_to_compare = c("C00014", "C00049", "C00270"),
  top_n_bacteria = 10,
  output_prefix = "start_vs_ref_comparison",
  output_dir = FIG_DIR,
  render_plots = TRUE,
  newNAMS = newNAMS_updated
)

result.b <- compareMetabolicContributions(
  csv_hat_path = csv_files[["Hat"]],
  csv_ref_path = csv_files[["Ref"]],
  metabolites_to_compare = c("C00014", "C00049", "C00270"),
  top_n_bacteria = 10,
  output_prefix = "hat_vs_ref_comparison",
  output_dir = FIG_DIR,
  render_plots = TRUE,
   newNAMS = newNAMS_updated
)


requested_metabolites <- c("C00342", "C01050", "C00121")

requested_metabolites %in% rownames(wSmat_hea27_pat6)
requested_metabolites %in% subsetOfMetabolites
requested_metabolites %in% colnames(prep_asis$inputData)



