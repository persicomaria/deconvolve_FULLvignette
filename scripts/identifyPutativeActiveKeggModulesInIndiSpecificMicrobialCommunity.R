setwd("~/deconvolve_github_persicomaria/POST_HOC_metab_func_profiles4spam/toyWirbel")
#aim: identify putative kegg modules cvrg80Percent at the level of individual specific microbial community


 # get all the modules potentially cvrg80Percent in the intestinal flora of a certain individual
 # given rownames from the two aforementioned list filtered by which(reordered.listOfDataFramesCRC[[6]]$V1 !=0 ), 
 # which are the associated KOs (bag of KOs for an individual)? And once grabbed these KOs, 
 # which are the potentially cvrg80Percent kegg modules based on some enrichment analysis performed using the bag of KOs 
 # for an individual and the KOs based module definition?

 get_individual_KOs <- function(sample_df, kosByspe) {
  # sample_df : one element from reordered.listOfDataFramesCRC or H
  #             rownames are NCBI taxon IDs, V2 is relative abundance
  # kosByspe  : matrix KO x taxon_ID, values = gene copy number (or presence)
  
  # 1. Keep only species with non-zero abundance
  cvrg80Percent_taxa <- rownames(sample_df)[sample_df$V2 != 0]
  
  # 2. Intersect with taxa present in kosByspe
  common_taxa <- intersect(cvrg80Percent_taxa, colnames(kosByspe))
  
  if (length(common_taxa) == 0) {
    warning("No taxa in common between sample and kosByspe.")
    return(character(0))
  }
  
  # 3. Subset kosByspe to cvrg80Percent taxa only
  sub_mat <- kosByspe[, common_taxa, drop = FALSE]
  
  # 4. A KO is present if at least one cvrg80Percent taxon carries it (row sum > 0)
  ko_present <- rownames(sub_mat)[rowSums(sub_mat) > 0]
  
  return(ko_present)
}
load("../data/keggModules_detailed_flat.rda")
ls()
str(detailed_flat)
load("../data/reordered.listOfDataFramesBoth.rda")
load("../data/kosbyspe_25816_331.rda")



ko_bag <- get_individual_KOs(
  sample_df  = reordered.listOfDataFramesCRC[[6]],
  kosByspe   = kosbyspe
)
head(ko_bag)
# [1] "K00003" "K00005" "K00023" ...

parse_module_definition <- function(definition_str) {
  # Returns a list of "steps", each step being a character vector of
  # alternative KOs that satisfy it.
  # e.g. "K00001 (K00002,K00003) K00004" ->
  #   list(c("K00001"), c("K00002","K00003"), c("K00004"))
  
  # Remove leading/trailing spaces
  def <- trimws(definition_str)
  
  # Split on whitespace (AND steps) — but respect parentheses
  # Strategy: tokenise by balanced parentheses first
  tokens <- character(0)
  depth  <- 0L
  buf    <- ""
  
  for (ch in strsplit(def, "")[[1]]) {
    if (ch == "(") {
      depth <- depth + 1L
      buf   <- paste0(buf, ch)
    } else if (ch == ")") {
      depth <- depth - 1L
      buf   <- paste0(buf, ch)
    } else if (ch == " " && depth == 0L) {
      if (nchar(trimws(buf)) > 0) tokens <- c(tokens, trimws(buf))
      buf <- ""
    } else {
      buf <- paste0(buf, ch)
    }
  }
  if (nchar(trimws(buf)) > 0) tokens <- c(tokens, trimws(buf))
  
  # For each token, extract the set of alternative KOs
  steps <- lapply(tokens, function(tok) {
    # Strip outer parentheses if present
    tok <- gsub("^\\((.*)\\)$", "\\1", tok)
    # Split on comma for alternatives
    alts <- unlist(strsplit(tok, ","))
    # Keep only strings that look like KO IDs; strip anything else
    kos  <- regmatches(alts, gregexpr("K\\d{5}", alts))
    unique(unlist(kos))
  })
  
  # Drop empty steps (e.g. from --K notation or pure compound refs)
  steps <- Filter(function(s) length(s) > 0, steps)
  return(steps)
}

score_module <- function(steps, ko_bag) {
  # steps  : output of parse_module_definition()
  # ko_bag : character vector of KOs present in the individual
  #
  # Returns a list:
  #   $n_steps        total mandatory steps
  #   $n_covered      steps covered by >= 1 KO in ko_bag
  #   $coverage       fraction of steps covered  [0,1]
  #   $step_detail    logical vector, one entry per step
  
  if (length(steps) == 0) return(NULL)
  
  covered <- sapply(steps, function(alts) any(alts %in% ko_bag))
  
  list(
    n_steps   = length(steps),
    n_covered = sum(covered),
    coverage  = sum(covered) / length(steps),
    step_detail = covered
  )
}

get_cvrg80Percent_modules <- function(sample_df,
                               kosByspe,
                               detailed_flat,
                               coverage_threshold = 0.80) {
# sample_df          : data frame from one individual (rownames = taxon IDs)
  # kosByspe           : KO x taxon matrix
  # detailed_flat      : parsed KEGG module list (as described)
  # coverage_threshold : minimum fraction of steps covered to call a module "cvrg80Percent"
  #
  # Returns a data.frame with one row per module, sorted by coverage desc.
  
  # --- 1. Bag of KOs for this individual ---
  ko_bag <- get_individual_KOs(sample_df, kosByspe)
  message(sprintf("KOs in bag: %d", length(ko_bag)))
 #--- 2. Score every module ---
  results <- lapply(detailed_flat, function(mod_outer) {
    mod <- mod_outer[[1]]

    entry      <- mod$ENTRY
    name       <- mod$NAME
    definition <- mod$DEFINITION

    # ── FIX: collapse multi-element vectors to a single string ──
    if (is.null(definition) || length(definition) == 0) return(NULL)
    definition <- paste(definition, collapse = " ")
    if (nchar(trimws(definition)) == 0) return(NULL)
    # ────────────────────────────────────────────────────────────

    steps <- tryCatch(
      parse_module_definition(definition),
      error = function(e) NULL
    )
    if (is.null(steps) || length(steps) == 0) return(NULL)

    sc <- score_module(steps, ko_bag)
    if (is.null(sc)) return(NULL)

    data.frame(
      module_id = entry,
      name      = name,
      n_steps   = sc$n_steps,
      n_covered = sc$n_covered,
      coverage  = round(sc$coverage, 4),
      stringsAsFactors = FALSE
    )
  })
# --- 3. Combine and filter --
  results_df <- do.call(rbind, Filter(Negate(is.null), results))
  cvrg80Percent_df  <- results_df[results_df$coverage >= coverage_threshold, ]
  cvrg80Percent_df  <- cvrg80Percent_df[order(-cvrg80Percent_df$coverage, -cvrg80Percent_df$n_covered), ]
  rownames(cvrg80Percent_df) <- NULL

  return(cvrg80Percent_df)
}


cvrg80Percent_mods <- get_cvrg80Percent_modules(
  sample_df          = reordered.listOfDataFramesCRC[[6]],
  kosByspe           = kosbyspe,
  detailed_flat      = detailed_flat,
  coverage_threshold = 0.80      # tune this: 0.66, 0.80, 1.0 (complete)
)

head(cvrg80Percent_mods)

#KOs in bag: 5667
#> head(cvrg80Percent_mods)
#  module_id
#1    M00924
#2    M00925
#3    M00173
#4    M00001
#5    M00009
#6    M00048
                                                                                                   name
#1 Cobalamin biosynthesis, anaerobic, uroporphyrinogen III => sirohydrochlorin => cobyrinate a,c-diamide
#2        Cobalamin biosynthesis, aerobic, uroporphyrinogen III => precorrin 2 => cobyrinate a,c-diamide
#3                                                        Reductive citrate cycle (Arnon-Buchanan cycle)
#4                                             Glycolysis (Embden-Meyerhof pathway), glucose => pyruvate
#5                                                                Citrate cycle (TCA cycle, Krebs cycle)
6                                                  De novo purine biosynthesis, PRPP + glutamine => IMP
#  n_steps n_covered coverage
#1      11        11        1
#2      11        11        1
#3      10        10        1
#4       9         9        1
#5       8         8        1
#6       8         8        1

tail(cvrg80Percent_mods)

dim(cvrg80Percent_mods)
# 148 5 if cvrg 0.80
# 171 5 if cvrg 0.75

cvrg80Percent_mods$coverage
#101] 1.0000 1.0000 1.0000 1.0000 1.0000 1.0000 1.0000 1.0000 1.0000 1.0000
#[111] 1.0000 1.0000 1.0000 1.0000 1.0000 1.0000 1.0000 1.0000 1.0000 1.0000
#[121] 1.0000 0.8889 0.8889 0.8889 0.8889 0.8571 0.8571 0.8571 0.8571 0.8571
#[131] 0.8571 0.8571 0.8333 0.8333 0.8333 0.8000 0.8000 0.8000 0.8000 0.8000
#[141] 0.8000 0.8000 0.8000 0.8000 0.8000 0.8000 0.8000 0.8000 0.7778 0.7692
#[151] 0.7500 0.7500 0.7500 0.7500 0.7500 0.7500 0.7500 0.7500 0.7500 0.7500
#[161] 0.7500 0.7500 0.7500 0.7500 0.7500 0.7500 0.7500 0.7500 0.7500 0.7500
#[171] 0.7500

length(cvrg80Percent_mods$module_id)

#Key Design Decisions 
#Decision    What was chosen Rationale / Alternative
#KO presence Any taxon with non-zero abundance carries the KO You could weight by V2 abundance for a soft score
#Module scoring Step-wise coverage fraction KEGG's own completeness metric; alternatives: MiComplete, HMM-based
#Coverage threshold0.75 (≥ 75% of steps)Common in literature; 1.0 = only complete modules
#OR logic in stepsAt least one alternative KO suffices Matches KEGG semantics
#Optional KOs (–K)Stripped out in parserConservative; you could exclude from denominator

#A few important caveats worth keeping in mind for the biological interpretation:

#KO presence ≠ expression: this is a purely genomic/metagenomic inference — you're identifying metabolic potential, not activity.
#The kosByspe matrix encodes gene copy number per taxon; you may want to consider normalising by genome size or using a 
#binary presence/absence version depending on your analysis goals.
#The DEFINITION parser handles the most common KEGG grammar but complex nested boolean expressions (e.g. M00611) may 
#need refinement — worth spot-checking a few modules manually.
#################################### ALL COHORT ANALYSIS ####################################
run_cohort_module_analysis <- function(list_of_dfs,
                                       kosByspe,
                                       detailed_flat,
                                       coverage_threshold = 0.80,#0.75,
                                       group_label = "H") {
  # Returns a named list: one cvrg80Percent-module data.frame per individual
  
  all_results <- lapply(seq_along(list_of_dfs), function(i) {
    message(sprintf("[%s] Individual %d / %d", group_label, i, length(list_of_dfs)))
    df <- get_cvrg80Percent_modules(
      sample_df          = list_of_dfs[[i]],
      kosByspe           = kosByspe,
      detailed_flat      = detailed_flat,
      coverage_threshold = coverage_threshold
    )
    df$individual <- i
    df$group      <- group_label
    df
  })
  
  names(all_results) <- paste0(group_label, "_", seq_along(list_of_dfs))
  return(all_results)
}

# Run for both groups
results_H   <- run_cohort_module_analysis(reordered.listOfDataFramesH,
                                          kosbyspe, detailed_flat,
                                          coverage_threshold = 0.80, "H")# 0.75 is a common threshold, but you can adjust based on how many modules you want to consider "active" in each individual.

results_CRC <- run_cohort_module_analysis(reordered.listOfDataFramesCRC,
                                          kosbyspe, detailed_flat,
                                          coverage_threshold = 0.80, "CRC")

# Flatten to a single data frame for downstream stats
all_results <- do.call(rbind, c(results_H, results_CRC))
write.csv(all_results, file = "all_results.csv", append = FALSE, quote = TRUE, sep = " ")

str(all_results)    
############## collect results from all algorithmically generated individuals ##############

load("/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/DataRR/what_list.rda")

BASE_DIR <- "/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/ReverseB_Smat_18Sept2025"

fileNameList_result <- setNames(
  file.path(BASE_DIR,
            paste0("dcvltn_WvecRescaled_Smat18Sept2025_",
                   indiStringPairs, ".rda")),
  indiStringPairs
)

load_vector <- function(var_name) {
  lst <- lapply(indiStringPairs, function(ele) {
    fpath <- fileNameList_result[ele]
    if (!file.exists(fpath)) return(NULL)

    tmp_env <- new.env(parent = emptyenv())
    load(fpath, envir = tmp_env)

    if (!exists("result", envir = tmp_env)) return(NULL)
    tmp_env$result[[var_name]]
  })

  names(lst) <- indiStringPairs
  Filter(Negate(is.null), lst)
}

#wref_list   <- load_vector("wRef")
#wstart_list <- load_vector("wStart")
#what_list <- load_vector("wHat")
str(what_list)


#Would you like me to extend this with a differential module activity analysis between CRC and healthy groups
# (e.g. Fisher's exact test or a prevalence-based comparison), 
#or add abundance-weighted KO scoring using the V2 column?