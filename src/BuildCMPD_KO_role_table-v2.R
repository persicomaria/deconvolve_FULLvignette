setwd("Y:/000020-Shares/999990-rcxag/Projects/1_Internal/1_MethodDevelopment/deconvolve_FULLvignette-main/DataRR")

# Load required libraries
library(data.table)
library(brendaDb)
library(KEGGREST)
library(stringr)

get_kegg_compound_table<-function() {
  compound_list1 <- keggList("compound")  # cpd:C00001 → "ATP"
  compound_list2 <- keggList("glycan")
  compound_dt <- data.table(
    compound_id = c(names(compound_list1),names(compound_list2)),
    name = c(tolower(trimws(unname(compound_list1))),tolower(trimws(unname(compound_list2))))
  )
  return(compound_dt)
}

expand_kegg_compound_synonyms <- function(kegg_compounds_df) {
  library(data.table)
  compound_dt <- as.data.table(kegg_compounds_df)
  compound_dt[, synonym := strsplit(name, ";\\s*")]
  compound_dt <- compound_dt[, .(synonym = unlist(synonym)), by = compound_id]
  compound_dt[, norm_synonym := tolower(gsub("[^a-zA-Z0-9]", "", synonym))]
  return(compound_dt)
}

create_name_to_cid_lookup <- function(expanded_df) {
  lookup_vec <- setNames(expanded_df$compound_id, expanded_df$norm_synonym)
  return(lookup_vec)
}

# Parse single compound term into (coefficient, compound_id)
parse_stoich_term <- function(term) {
  term <- str_trim(term)
  match <- str_match(term, "^(\\d+)?\\s*(C\\d{5}|G\\d{5})$")
  coef <- as.numeric(match[,2])
  compound <- match[,3]
  if (is.na(compound)) return(NULL)
  if (is.na(coef)) coef <- 1
  return(list(compound = compound, coef = coef))
}

# Parse entire side of the equation (left or right)
parse_equation_side <- function(side_str) {
  terms <- unlist(strsplit(side_str, "\\+"))
  parsed <- lapply(terms, parse_stoich_term)
  parsed <- parsed[!sapply(parsed, is.null)]
  compounds <- sapply(parsed, `[[`, "compound")
  coefs <- sapply(parsed, `[[`, "coef")
  return(list(compounds = compounds, coefs = coefs))
}

## infer direction from brenda
infer_direction_from_brenda <- function(
    ec,
    left_compounds,          # CIDs (Cxxxxx/Gxxxxx) from KEGG reaction LEFT side
    right_compounds,         # CIDs (Cxxxxx/Gxxxxx) from KEGG reaction RIGHT side
    sp_tbl,                  # brenda_tbl$interactions$substrate.product for this EC
    name_to_cid_lookup       # named vector: names = normalized KEGG synonyms, values = C/G IDs
){
  # --- guards ---
  if (is.null(sp_tbl) || nrow(sp_tbl) == 0) {
    return(data.frame(Direction = "unknown", Confidence = "unknown", stringsAsFactors = FALSE))
  }
  if (length(left_compounds) == 0 && length(right_compounds) == 0) {
    return(data.frame(Direction = "unknown", Confidence = "unknown", stringsAsFactors = FALSE))
  }
  
  # --- normalizers (string -> key) ---
  norm_strict <- function(x) tolower(gsub("[^a-zA-Z0-9]", "", x))
  norm_simple <- function(x) {
    x <- tolower(x)
    x <- gsub("\\b(alpha|beta)\\b|-|\\b(d|l)\\b\\-?", "", x)
    gsub("[^a-z0-9]", "", x)
  }
  
  # --- map a character vector of names -> unique set of C/G IDs from lookup ---
  map_names_to_cids <- function(nms, lookup, normalizer = norm_strict) {
    if (length(nms) == 0) return(character())
    keys <- normalizer(nms)
    # lookup is a named vector; allow duplicates => take all, drop NAs
    hits <- unname(lookup[keys])
    hits <- hits[!is.na(hits)]
    unique(hits)
  }
  
  # --- extract all BRENDA names from the table (we’ll aggregate across rows) ---
  split_plus <- function(x) unlist(strsplit(x, " \\+ ", fixed = TRUE))
  br_sub_names <- unique(na.omit(unlist(lapply(sp_tbl$substrate, split_plus))))
  br_prod_names <- unique(na.omit(unlist(lapply(sp_tbl$product,   split_plus))))
  
  # --- strict mapping ---
  br_sub_cids_strict  <- map_names_to_cids(br_sub_names,  name_to_cid_lookup, norm_strict)
  br_prod_cids_strict <- map_names_to_cids(br_prod_names, name_to_cid_lookup, norm_strict)
  
  # --- simple mapping (fallback) ---
  br_sub_cids_simple  <- map_names_to_cids(br_sub_names,  name_to_cid_lookup, norm_simple)
  br_prod_cids_simple <- map_names_to_cids(br_prod_names, name_to_cid_lookup, norm_simple)
  
  decide_direction <- function(left, right, br_sub, br_prod) {
    # require that ALL left compounds are seen as substrates AND
    # ALL right compounds as products, and not the opposite
    left_as_sub   <- all(left  %in% br_sub)
    right_as_prod <- all(right %in% br_prod)
    left_as_prod  <- all(left  %in% br_prod)
    right_as_sub  <- all(right %in% br_sub)
    
    if (left_as_sub && right_as_prod && !(left_as_prod || right_as_sub)) {
      return(c("forward","moderate"))
    }
    if (left_as_prod && right_as_sub && !(left_as_sub || right_as_prod)) {
      return(c("reverse","moderate"))
    }
    return(c("ambiguous","low"))
  }
  
  # Pass 1: strict
  res1 <- decide_direction(left_compounds, right_compounds,
                           br_sub_cids_strict, br_prod_cids_strict)
  
  # If still ambiguous/unknown, Pass 2: simple
  res <- res1
  if (res1[1] == "ambiguous") {
    res2 <- decide_direction(left_compounds, right_compounds,
                             br_sub_cids_simple, br_prod_cids_simple)
    res <- res2
  }
  
  # If still ambiguous, use overlap scoring (looser)
  if (res[1] == "ambiguous") {
    # scores using both strict+simple pools
    br_sub_all  <- unique(c(br_sub_cids_strict,  br_sub_cids_simple))
    br_prod_all <- unique(c(br_prod_cids_strict, br_prod_cids_simple))
    
    score_forward <- sum(left_compounds  %in% br_sub_all) +
      sum(right_compounds %in% br_prod_all)
    score_reverse <- sum(left_compounds  %in% br_prod_all) +
      sum(right_compounds %in% br_sub_all)
    
    if (score_forward > score_reverse) {
      res <- c("forward","moderate")
    } else if (score_reverse > score_forward) {
      res <- c("reverse","moderate")
    } else {
      res <- c("ambiguous","low")
    }
  }
  
  data.frame(Direction = res[1], Confidence = res[2], stringsAsFactors = FALSE)
}


# Main function to build compound-KO-role-confidence table from ec_map
safe_kegg_get <- function(entry_id, retries = 3, wait_sec = 5) {
  for (i in seq_len(retries)) {
    result <- tryCatch(keggGet(entry_id), error = function(e) NULL)
    if (!is.null(result) && length(result) > 0 && !is.null(result[[1]])) return(result[[1]])
    Sys.sleep(wait_sec)
  }
  return(NULL)
}  

safe_kegg_link <- function(target, source, retries = 3, wait_sec = 5) {
  for (i in seq_len(retries)) {
    result <- tryCatch(keggLink(target, source), error = function(e) NULL)
    if (!is.null(result) && length(result) > 0) return(result)
    Sys.sleep(wait_sec)
  }
  return(NULL)
}

library(data.table)
library(stringr)

# helper: extract C/G IDs from one side string
.extract_cg_ids <- function(side_str) {
  if (is.na(side_str) || !nzchar(side_str)) return(character())
  unique(str_extract_all(side_str, "(?:C|G)\\d{5}")[[1]])
}

# helper: detect direction and split equation
.split_equation <- function(eq) {
  if (grepl("\\s<=>\\s", eq)) {
    parts <- strsplit(eq, "\\s<=>\\s", perl = TRUE)[[1]]
    list(dir = "reversible", left = parts[1], right = parts[2])
  } else if (grepl("\\s=>\\s", eq)) {
    parts <- strsplit(eq, "\\s=>\\s", perl = TRUE)[[1]]
    list(dir = "forward", left = parts[1], right = parts[2])
  } else {
    list(dir = "unknown", left = NA_character_, right = NA_character_)
  }
}

#' Load KEGG KGML-derived pathway direction priors
#' @param file path to `reaction_mapformula.lst`
#'        lines like: R00005: 00220: C01010 => C00011
#' @param long if TRUE, returns long tidy table with one row per compound role
#' @return data.table
load_pathway_prior <- function(file, long = FALSE) {
  # Read as raw lines then parse, to be tolerant to spacing
  raw <- readLines(file, warn = FALSE)
  # Drop empties
  raw <- raw[nzchar(trimws(raw))]
  # Split into three fields by the two colons
  # safer parse than fread with ":" because equations also contain ":" in names sometimes
  parsed <- t(vapply(strsplit(raw, ":", fixed = TRUE), function(x) {
    # Expect at least 3 fields: Rxxxx, pathway, equation
    c(Reaction_ID = trimws(x[1]),
      Pathway_ID  = trimws(x[2]),
      Equation    = trimws(paste(x[-c(1,2)], collapse = ":")))
  }, FUN.VALUE = c(Reaction_ID = "", Pathway_ID = "", Equation = "")))
  dt <- as.data.table(parsed)
  
  # Normalize IDs
  dt[, Reaction_ID := gsub("^R", "R", Reaction_ID)]  # keep as is
  dt[, Pathway_ID  := gsub("^0*", "", Pathway_ID)]   # strip leading zeros for convenience (optional)
  
  # Split equation and detect direction
  spl <- lapply(dt$Equation, .split_equation)
  dt[, Direction := vapply(spl, `[[`, "", "dir")]
  dt[, Left_Str  := vapply(spl, `[[`, "", "left")]
  dt[, Right_Str := vapply(spl, `[[`, "", "right")]
  
  # Extract C/G IDs into list columns (no sorting by these!)
  dt[, Left_Compounds  := lapply(Left_Str,  .extract_cg_ids)]
  dt[, Right_Compounds := lapply(Right_Str, .extract_cg_ids)]
  
  # You can safely order by scalar columns only
  setorder(dt, Reaction_ID, Pathway_ID, Direction)
  
  if (!long) return(dt)
  
  # Long tidy form: one row per side/compound with stoichiometry sign (+1/-1 for forward)
  # For reversible, we keep Role = both ways at +1/-1 in two rows each.
  long_list <- list()
  for (i in seq_len(nrow(dt))) {
    rid <- dt$Reaction_ID[i]
    pid <- dt$Pathway_ID[i]
    dir <- dt$Direction[i]
    eqn <- dt$Equation[i]
    L   <- dt$Left_Compounds[[i]]
    R   <- dt$Right_Compounds[[i]]
    
    if (length(L)) {
      long_list[[length(long_list)+1]] <- data.table(
        Reaction_ID = rid, Pathway_ID = pid, Direction = dir, Equation = eqn,
        Role = "substrate", Compound = L, Stoich_Sign = -1L
      )
    }
    if (length(R)) {
      long_list[[length(long_list)+1]] <- data.table(
        Reaction_ID = rid, Pathway_ID = pid, Direction = dir, Equation = eqn,
        Role = "product", Compound = R, Stoich_Sign = 1L
      )
    }
    if (identical(dir, "reversible")) {
      # also add reversed interpretation (optional; comment out if you don’t want it)
      if (length(R)) {
        long_list[[length(long_list)+1]] <- data.table(
          Reaction_ID = rid, Pathway_ID = pid, Direction = "reversible",
          Equation = eqn, Role = "substrate_rev", Compound = R, Stoich_Sign = -1L
        )
      }
      if (length(L)) {
        long_list[[length(long_list)+1]] <- data.table(
          Reaction_ID = rid, Pathway_ID = pid, Direction = "reversible",
          Equation = eqn, Role = "product_rev", Compound = L, Stoich_Sign = 1L
        )
      }
    }
  }
  out <- rbindlist(long_list, use.names = TRUE, fill = TRUE)
  setorder(out, Reaction_ID, Pathway_ID, Role, Compound)
  out
}

# creating new version of the function grabbing the information anyway
safe_QueryBrenda <- function(brenda_tbl, ec) {
  res <- tryCatch({
    QueryBrenda(brenda_tbl, EC = ec)
  }, error = function(e) {
    message("Error querying BRENDA for EC ", ec, ": ", e$message)
    return(NULL)
  })
  
  # Handle empty results too
  if (is.null(res) || length(res) == 0) {
    message("The EC number ", ec, " is not in the BRENDA DB")
    return(NULL)
  }
  
  return(res[[1]])
}

#ECs - is a vector of unique EC numbers in the sample of interest
#brenda_tbl - to be downloaded from Brenda db or using BrendaDb library
#kegg_compounds_df_exp - a data table with kegg compounds and glycans and synonyms
#kegg_rxn_dt - prepared table of kegg reactions
#pathway_prior_dt -  pathway reaction map formula
#verbose = TRUE if information neede

build_cmpd_ec_role_table <- function(
    ECs, brenda_tbl, kegg_compounds_df_exp, kegg_rxn_dt, pathway_prior_dt, verbose = TRUE
) {
  `%||%` <- function(x, y) {
    if (!is.null(x)) x else y
  }
  unique_ecs <- unique(ECs)
  cmpd_list <- list()
  name_to_cid_lookup <- create_name_to_cid_lookup(kegg_compounds_df_exp)
  
  for (ec in unique_ecs) {
    if (verbose) cat("Processing EC", ec, "\n")
    
    entry <- safe_kegg_get(ec)
    substrates <- entry$SUBSTRATE
    products   <- entry$PRODUCT
    
    ec_rxns <- kegg_rxn_dt[EC == ec]
    
    enzyme_subs  <- if (!is.null(substrates)) unlist(regmatches(substrates, gregexpr("[CG]\\d{5}", substrates))) else character()
    enzyme_prods <- if (!is.null(products))   unlist(regmatches(products,   gregexpr("[CG]\\d{5}", products)))   else character()
    
    has_subs_prods <- length(enzyme_subs) > 0 || length(enzyme_prods) > 0
    has_rxns       <- nrow(ec_rxns) > 0
    
    # Case 1: no reactions, but enzyme entry has substrates/products
    if (has_subs_prods && !has_rxns) {
      if (verbose) cat("  - No reaction IDs; using enzyme substrate/product data directly\n")
      for (s in enzyme_subs) {
        cmpd_list[[length(cmpd_list) + 1]] <- data.table(
          EC = ec, Compound = s, Role = "substrate", Stoichiometry = -1,
          Confidence = "moderate", Source = "kegg_enzyme_entry",
          Reaction_ID = NA_character_, Equation = entry$REACTION %||% NA_character_
        )
      }
      for (p in enzyme_prods) {
        cmpd_list[[length(cmpd_list) + 1]] <- data.table(
          EC = ec, Compound = p, Role = "product", Stoichiometry = 1,
          Confidence = "moderate", Source = "kegg_enzyme_entry",
          Reaction_ID = NA_character_, Equation = entry$REACTION %||% NA_character_
        )
      }
    }
    
    # Case 2: have reactions
    if (has_rxns) {
      if (verbose) cat(" Using enzyme substrate/product data from reaction\n")
      
      entry_brenda <- NULL ## this is important, do not remove it
      brenda_is_needed <- FALSE  ## this is important, do not remove it
      
      for (i in seq_len(nrow(ec_rxns))) {
        row <- ec_rxns[i]
        left        <- row$Left_Compounds[[1]]
        right       <- row$Right_Compounds[[1]]
        left_coefs  <- row$Left_Coefficients[[1]]
        right_coefs <- row$Right_Coefficients[[1]]
        reaction_id <- row$Reaction_ID
        is_uni      <- row$Is_Unidirectional
        
        direction  <- NULL
        dir_source <- NULL

 
        # 2.1: Unidirectional KEGG equation => forward
        if (is_uni) {
          if (verbose) cat("The reaction was unidirectional\n")
          
          direction  <- "forward"
          dir_source <- "kegg_rxn"
          confidence <- "high"
        }
        
        # 2.2: Use enzyme SUBSTRATE/PRODUCT side overlap if still unresolved
        if (is.null(direction) && has_subs_prods) {
          if (verbose) cat("Trying enzyme SUBSTRATE/PRODUCT side overlap to resolve reaction\n")
          # Check for a clear forward direction
          if (sum(left %in% enzyme_subs) > 0 && 
              sum(right %in% enzyme_prods) > 0 && 
              sum(left %in% enzyme_prods) == 0 && 
              sum(right %in% enzyme_subs) == 0) {
            direction <- "forward"
            dir_source <- "kegg_enzyme & kegg_rxn"
            confidence <- "high"
          } 
          # Check for a clear reverse direction
          if (sum(left %in% enzyme_prods) > 0 && 
                   sum(right %in% enzyme_subs) > 0 &&
                   sum(left %in% enzyme_subs) == 0 &&
                   sum(right %in% enzyme_prods) == 0) {
            direction <- "reverse"
            dir_source <- "kegg_enzyme & kegg_rxn"
            confidence <- "high"
          }
        }
        
        # 2.3: Try BRENDA if still unresolved and reaction reversible
        if (is.null(direction) && !is_uni) {
          if (verbose) cat("  Trying Brenda to resolve reaction\n")
          
          if (!brenda_is_needed) {
            entry_brenda <- safe_QueryBrenda(brenda_tbl, ec)
            brenda_is_needed <- TRUE
          }
          
          if (!is.null(entry_brenda) && !is.null(entry_brenda$interactions$substrate.product)) {
            sp_tbl <- entry_brenda$interactions$substrate.product
            if (nrow(sp_tbl) > 0) {
              dir_info <- infer_direction_from_brenda(
                ec = ec,
                left_compounds  = left,
                right_compounds = right,
                sp_tbl = sp_tbl,
                name_to_cid_lookup = name_to_cid_lookup
              )
              if (nrow(dir_info) > 0 && dir_info$Direction[1] %in% c("forward","reverse")) {
                direction  <- dir_info$Direction[1]
                dir_source <- "brenda"
                confidence <- dir_info$Confidence[1]
              }
            }
          }
        }
        
        # 2.4: LAST RESORT – use pathway prior if still unresolved
        if (is.null(direction) && !is.null(pathway_prior_dt)) {
          if (verbose) cat(" Trying Pathway-level resolution\n")
          pri <- pathway_prior_dt[.(reaction_id)]
          if (nrow(pri) > 0 && any(pri$KGML_Direction == "forward")) {
            direction  <- "forward"
            dir_source <- "kegg_pathway_prior"
            confidence <- "low"
          }
          if (nrow(pri) > 0 && any(pri$KGML_Direction == "reverse")) {
            direction  <- "reverse"
            dir_source <- "kegg_pathway_prior"
            confidence <- "low"
          }
        }
        
        # default
        if (is.null(direction)) { direction <- "ambiguous"; dir_source <- "unknown" }
        
        # Emit roles with stoichiometry
        if (direction %in% c("forward", "ambiguous")) {
          for (j in seq_along(left)) {
            cmpd_list[[length(cmpd_list)+1]] <- data.table(
              EC = ec, Compound = left[j], Role = "substrate",
              Confidence = confidence, Source = dir_source,
              Reaction_ID = reaction_id, Stoichiometry = -left_coefs[j]
            )
          }
          for (j in seq_along(right)) {
            cmpd_list[[length(cmpd_list)+1]] <- data.table(
              EC = ec, Compound = right[j], Role = "product",
              Confidence = confidence, Source = dir_source,
              Reaction_ID = reaction_id, Stoichiometry = right_coefs[j]
            )
          }
        }
        if (direction %in% c("reverse", "ambiguous")) {
          for (j in seq_along(right)) {
            cmpd_list[[length(cmpd_list)+1]] <- data.table(
              EC = ec, Compound = right[j], Role = "substrate",
              Confidence = confidence, Source = dir_source,
              Reaction_ID = reaction_id, Stoichiometry = -right_coefs[j]
            )
          }
          for (j in seq_along(left)) {
            cmpd_list[[length(cmpd_list)+1]] <- data.table(
              EC = ec, Compound = left[j], Role = "product",
              Confidence = confidence, Source = dir_source,
              Reaction_ID = reaction_id, Stoichiometry = left_coefs[j]
            )
          }
        }
      }
    }
  }
  
  rbindlist(cmpd_list, fill = TRUE)
}

### assembling important data structures to perform the analysis ###
kegg_cmpds <- get_kegg_compound_table()
save(kegg_cmpds, file="kegg_cmpds.rdata")

kegg_compounds_df_exp<-expand_kegg_compound_synonyms(kegg_cmpds)
save(kegg_compounds_df_exp, file="kegg_compounds_df_exp.rdata")


# upload the kegg reactions table (created in step XXXX)

load("/run/user/1000/gvfs/smb-share:server=ces-hsm.cerit-sc.cz,share=export/home/40822/000020-Shares/999990-rcxag/Projects/2_Infrastructure/1_Bioinformatics/Tools/16S_PRMT/DATABASE_202505/KeggReactions.rda")
#load("Y:/000020-Shares/999990-rcxag/Projects/2_Infrastructure/1_Bioinformatics/Tools/16S_PRMT/DATABASE_202505/KeggReactions.rda")

kegg_reactions_list<-all_kegg$Reaction_info
kegg_rxn_dt <- rbindlist(lapply(kegg_reactions_list, function(entry) {
  if (is.null(entry$ENZYME) || is.null(entry$EQUATION)) return(NULL)
  
  equation <- entry$EQUATION
  reaction_id <- gsub('"', '', entry$ENTRY)
  
  # Determine directionality
  if (grepl(" <=> ", equation)) {
    is_uni <- FALSE
    split_str <- " <=> "
  } else if (grepl(" => ", equation)) {
    is_uni <- TRUE
    split_str <- " => "
  } else {
    return(NULL)  # unrecognized format
  }
  
  parts <- strsplit(equation, split_str)[[1]]
  if (length(parts) != 2) return(NULL)  # malformed equation
  
  left <- parse_equation_side(parts[1])
  right <- parse_equation_side(parts[2])
  
  data.table(
    EC = entry$ENZYME,
    Reaction_ID = reaction_id,
    Equation = equation,
    Is_Unidirectional = is_uni,
    Left_Compounds = list(left$compounds),
    Left_Coefficients = list(left$coefs),
    Right_Compounds = list(right$compounds),
    Right_Coefficients = list(right$coefs)
  )
}), fill = TRUE)

## downloading the EC_KO map
url <- "https://rest.kegg.jp/link/ec/ko"
destfile <- "kos_ecs.txt"
download.file(url, destfile, method = "auto")  # or use method = "curl" if needed

#read it into a file and adjust the names
ec_map <- fread(destfile, header = FALSE)
names(ec_map)<-c("KO","EC")
ec_map$KO<-gsub("ko:","",ec_map$KO)
ec_map$EC<-gsub("ec:","",ec_map$EC)
save(ec_map, file="ec_map.rdata")

#grab the Enzymes
ECs<-unique(ec_map$EC) 
length(ECs)
#[1] 5625

# Getting brenda database
library(brendaDb)

## Download and parse the latest BRENDA database (takes a few minutes)
# download brenda (in newer brendaDb version)
DownloadBrenda()  # downloads a file 

## if this does not work, giving an error, try 

# --- HOTFIX for collect(Inf) compatibility ---------------------------
hotfix_collect_inf <- function() {
  if (!requireNamespace("dplyr", quietly = TRUE) ||
      !requireNamespace("dbplyr", quietly = TRUE)) {
    stop("Please install dplyr and dbplyr first.")
  }
  # Replace the dplyr S3 method so unnamed 'Inf' is treated as n = Inf
  fun <- function(x, n = Inf, ...) dbplyr:::collect.tbl_sql(x, n = n, ...)
  registerS3method("collect", "tbl_sql", fun, envir = asNamespace("dplyr"))
  message("Hotfix installed: dplyr::collect.tbl_sql now accepts 'n = Inf'.")
}
hotfix_collect_inf()
# ---------------------------------------------------------------------

tmp <- DownloadBrenda() #downloads brenda into a file
tmp
#[1] "~/.cache/brendaDb/brenda_download.txt"
#tmp<-"C:\\Users\\40822\\AppData\\Local/brendaDb/brendaDb/Cache/brenda_download.txt"
# reads the file
brenda_tbl <- ReadBrenda(tmp)

save(brenda_tbl, file="brenda_tbl.rdata")

### alternatively
#1) Manually download the TXT after accepting the license:
# https://www.brenda-enzymes.org/download_brenda_without_registration.php
# Save it e.g. to "brenda_cache/brenda_full_download.txt"
#library(brendaDb)
#brenda_tbl <- ReadBrenda("brenda_cache/brenda_full_download.txt")


## getting pathway reaction map formula ##
kgml_prior_dt <- load_pathway_prior("/run/user/1000/gvfs/smb-share:server=ces-hsm.cerit-sc.cz,share=export/home/40822/000020-Shares/999990-rcxag/Projects/2_Infrastructure/1_Bioinformatics/Tools/16S_PRMT/DATABASE_202505/reaction_mapformula.lst")
#kgml_prior_dt <- load_pathway_prior("Y:/000020-Shares/999990-rcxag/Projects/2_Infrastructure/1_Bioinformatics/Tools/16S_PRMT/DATABASE_202505/reaction_mapformula.lst")
setkey(kgml_prior_dt, Reaction_ID)


### build the cmpd_ko_role_table ###
library(httr)
library(xml2)
library(KEGGREST)

#resolve enzyme products and reactions
batch_size <- 100
n_batches <- ceiling(length(ECs) / batch_size)

cmpd_ko_role_table_list <- list()
for (i in seq_len(n_batches)) {
  cat("*********** Processing batch", i, "of", n_batches, "**************","\n")
  start_idx <- (i - 1) * batch_size + 1
  end_idx <- min(i * batch_size, length(ECs))
  cat(paste0(start_idx,"_",end_idx),"\n")
  
  subset <- ECs[start_idx:end_idx]
  
  result <- tryCatch({
    build_cmpd_ec_role_table(
      ECs = subset,
      brenda_tbl = brenda_tbl,
      kegg_compounds_df_exp = kegg_compounds_df_exp,
      kegg_rxn_dt = kegg_rxn_dt,
      pathway_prior_dt = kgml_prior_dt,
      verbose = TRUE
    )
  }, error = function(e) {
    message("Error in batch ", i, ": ", conditionMessage(e))
    return(NULL)
  })
  
  cmpd_ko_role_table_list[[i]] <- result
  
}

cmpd_ko_role_table_combined <- rbindlist(cmpd_ko_role_table_list, fill = TRUE)

save(cmpd_ko_role_table_combined, file="cmpd_ko_role_table_combined_version_with_pathways.rdata")


# finding those that were not resolved 
length(ECs) #number of ECs
#[1] 5625

length(unique(cmpd_ko_role_table_combined$EC)) ## resolved ECs
#[1] 4359

ECs_missing<-setdiff(ECs, unique(cmpd_ko_role_table_combined$EC))
length(ECs_missing) #missing ECs
#[1] 1266 

#There is 1266 unresolved enzymes out of 5623

#lets see how they were resolved and why

table(cmpd_ko_role_table_combined$Source)
#brenda kegg_enzyme & kegg_rxn      kegg_enzyme_entry                unknown 
#1336                  28969                   1100                  10476 
# this indicates that the pathways are most probably not adding any information, because in this version we also use kegg_enzyme_entry

#### CREATING EMM MAP ####

# Make sure both are data.tables
setDT(ec_map)
setDT(cmpd_ko_role_table_combined)

# Step 1: Join on EC
joined <- merge(cmpd_ko_role_table_combined, ec_map, by = "EC", allow.cartesian = TRUE)

# Step 2: Collapse duplicates by taking sum (if any) of stoichimetric values
collapsed <- joined[, .(Value = sum(Stoichiometry)), by = .(KO, Compound)]

# Step 3: Reshape to wide matrix
matrix_dt <- dcast(collapsed, KO ~ Compound, value.var = "Value", fill = 0)

# Optional: convert to matrix (if needed for computation)
ko_cmpd_matrix <- as.matrix(matrix_dt[, -1, with = FALSE])
rownames(ko_cmpd_matrix) <- matrix_dt$KO

save(ko_cmpd_matrix, file="ko_cmpd_matrix_with_pathways-5-9-2025.rdata")
