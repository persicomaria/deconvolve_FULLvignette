# =============================================================================
# build_mofa_metadata_hea27()
# =============================================================================
# Builds a metadata data.frame suitable for the hea27-specific MOFA analysis
# by joining:
#   (1) the Wirbel et al. published clinical metadata (wirbel_meta.csv)
#   (2) prediction errors from pred_err_matrix for the hea27 row
#
# The function is flexible: any subset of clinically meaningful columns from
# the Wirbel metadata can be requested via the `extra_cols` argument.
#
# INPUTS:
#   wirbel_csv_path  : path to wirbel_meta.csv
#   pred_err_matrix  : the 54x54 numeric matrix (already loaded in R), OR
#                      a file path to the .rda containing it
#   healthy_id       : the healthy individual to focus on (default "hea27")
#   n_patients       : number of CRC patients (default 22, i.e. pat1:pat22)
#   extra_cols       : character vector of additional Wirbel columns to include
#                      beyond the mandatory ones (ajcc, tnm, age, gender, BMI)
#                      Set to NULL to get only the mandatory set.
#                      Set to "all" to pull every available clinical column.
#
# OUTPUT:
#   A data.frame with one row per CRC patient, columns:
#     sample         : MOFA sample ID  e.g. "hea27_pat1"
#     patient        : raw patient ID  e.g. "pat1"
#     healthy_id     : always "hea27" (or whatever healthy_id was set to)
#     pred_err       : prediction error from pred_err_matrix[healthy_id, patN]
#     high_pred_err  : logical, TRUE if pred_err > 90th percentile
#     ajcc           : AJCC stage ("0","i","ii","iii","iv")
#     CRC_stage      : same as ajcc, kept for downstream script compatibility
#     stage_num      : numeric encoding (0=0,1=i,2=ii,3=iii,4=iv) for Spearman
#     tnm            : TNM string (e.g. "t3n0m0")
#     age            : patient age
#     gender         : patient gender
#     BMI            : patient BMI
#     age_category   : "adult" / "senior"
#     ... any extra_cols requested
#
# =============================================================================

library(dplyr)
library(readr)

# ── Columns that are always meaningful for CRC MOFA analysis ─────────────────
MANDATORY_COLS <- c("ajcc", "tnm", "age", "age_category", "gender", "BMI")

# ── Columns that are technical/redundant and never worth including ────────────
EXCLUDE_COLS <- c("RUNS", "wirbelSamples", "SAMPLENAME", "PROJECTNAME",
                  "study_name", "sample_id", "subject_id", "body_site",
                  "sequencing_platform", "DNA_extraction_kit", "PMID",
                  "number_reads", "number_bases",
                  "minimum_read_length", "median_read_length",
                  "non_westernized", "curator",
                  "study_condition", "disease")   # redundant: all CRC here

build_mofa_metadata_hea27 <- function(
    wirbel_csv_path,
    pred_err_matrix,          # matrix object OR path to .rda file
    healthy_id  = "hea27",
    n_patients  = 22,
    extra_cols  = NULL        # NULL | "all" | character vector of col names
) {

  # ── 1. Load Wirbel metadata ─────────────────────────────────────────────────
  wirbel <- read_csv(wirbel_csv_path,
                     col_types = cols(.default = col_character()),
                     show_col_types = FALSE) %>%
    rename(wirbel_id = `...1`)   # first unnamed column is the row name

  # Coerce numeric columns back from character
  numeric_cols <- c("age", "BMI", "number_reads", "number_bases",
                    "minimum_read_length", "median_read_length")
  for (col in intersect(numeric_cols, colnames(wirbel)))
    wirbel[[col]] <- suppressWarnings(as.numeric(wirbel[[col]]))

  cat(sprintf("Wirbel metadata loaded: %d rows x %d columns\n",
              nrow(wirbel), ncol(wirbel)))

  # ── 2. Keep only CRC patients ───────────────────────────────────────────────
  wirbel_pat <- wirbel %>%
    filter(grepl("^pat", wirbel_id)) %>%
    rename(patient = wirbel_id)

  cat(sprintf("CRC patients found in Wirbel metadata: %d\n", nrow(wirbel_pat)))

  # ── 3. Determine which extra columns to include ─────────────────────────────
  available_extra <- setdiff(colnames(wirbel_pat),
                             c("patient", MANDATORY_COLS, EXCLUDE_COLS))

  if (identical(extra_cols, "all")) {
    use_extra <- available_extra
  } else if (is.null(extra_cols)) {
    use_extra <- character(0)
  } else {
    unknown <- setdiff(extra_cols, colnames(wirbel_pat))
    if (length(unknown) > 0)
      warning(sprintf("Requested extra_cols not found and skipped: %s",
                      paste(unknown, collapse = ", ")))
    use_extra <- intersect(extra_cols, colnames(wirbel_pat))
  }

  cols_to_keep <- c("patient", MANDATORY_COLS, use_extra)
  wirbel_pat   <- wirbel_pat %>% select(all_of(cols_to_keep))

  cat(sprintf("Columns included: %s\n",
              paste(setdiff(cols_to_keep, "patient"), collapse = ", ")))
  cat(sprintf("Available but not requested: %s\n",
              paste(setdiff(available_extra, use_extra), collapse = ", ")))

  # ── 4. Load pred_err_matrix if a path was supplied ─────────────────────────
  if (is.character(pred_err_matrix)) {
    tmp <- new.env(parent = emptyenv())
    load(pred_err_matrix, envir = tmp)
    # find the matrix object in the loaded environment
    mat_names <- ls(tmp)
    pred_err_matrix <- tmp[[mat_names[1]]]
    cat(sprintf("pred_err_matrix loaded from: %s\n", pred_err_matrix))
  }

  stopifnot(is.matrix(pred_err_matrix))
  stopifnot(healthy_id %in% rownames(pred_err_matrix))

  # ── 5. Build MOFA sample IDs and extract prediction errors ─────────────────
  pat_ids   <- paste0("pat", seq_len(n_patients))
  mofa_ids  <- paste0(healthy_id, "_", pat_ids)

  # Verify all patient IDs exist in pred_err_matrix
  missing_in_mat <- setdiff(pat_ids, colnames(pred_err_matrix))
  if (length(missing_in_mat) > 0)
    stop(sprintf("Missing from pred_err_matrix columns: %s",
                 paste(missing_in_mat, collapse = ", ")))

  pred_err_vec <- pred_err_matrix[healthy_id, pat_ids]
  names(pred_err_vec) <- mofa_ids

  # ── 6. Assemble metadata ────────────────────────────────────────────────────
  base_df <- data.frame(
    sample     = mofa_ids,
    patient    = pat_ids,
    healthy_id = healthy_id,
    pred_err   = pred_err_vec,
    stringsAsFactors = FALSE,
    row.names  = NULL
  )

  metadata_out <- base_df %>%
    left_join(wirbel_pat, by = "patient") %>%
    mutate(
      # Standardise AJCC stage: lowercase, strip whitespace
      ajcc      = trimws(tolower(ajcc)),
      CRC_stage = ajcc,   # alias kept for downstream script compatibility

      # Numeric stage encoding for Spearman correlations
      stage_num = case_when(
        ajcc == "0"   ~ 0L,
        ajcc == "i"   ~ 1L,
        ajcc == "ii"  ~ 2L,
        ajcc == "iii" ~ 3L,
        ajcc == "iv"  ~ 4L,
        TRUE          ~ NA_integer_
      ),

      # Flag high prediction error (above 90th percentile within this cohort)
      high_pred_err = pred_err > quantile(pred_err, 0.9, na.rm = TRUE)
    )

  # ── 7. Validation report ────────────────────────────────────────────────────
  cat("\n=== Metadata summary ===\n")
  cat(sprintf("Rows (CRC patients) : %d\n", nrow(metadata_out)))
  cat(sprintf("Columns             : %d\n", ncol(metadata_out)))

  cat("\nAJCC stage distribution:\n")
  print(table(metadata_out$CRC_stage, useNA = "ifany"))

  cat("\nPrediction error summary:\n")
  print(summary(metadata_out$pred_err))
  cat(sprintf("High pred_err (>Q90): %d samples\n",
              sum(metadata_out$high_pred_err, na.rm = TRUE)))

  na_counts <- colSums(is.na(metadata_out))
  if (any(na_counts > 0)) {
    cat("\nColumns with NAs:\n")
    print(na_counts[na_counts > 0])
  } else {
    cat("\nNo NAs detected.\n")
  }

  metadata_out
}

# =============================================================================
# USAGE EXAMPLES
# =============================================================================

# ── Minimal: only mandatory clinical columns ──────────────────────────────────
# metadata <- build_mofa_metadata_hea27(
#   wirbel_csv_path = "./DataRR/wirbel_meta.csv",
#   pred_err_matrix = pred_err_matrix,   # already loaded matrix
#   healthy_id      = "hea27",
#   n_patients      = 22,
#   extra_cols      = NULL
# )

# ── With country (even though all are DEU here, useful for multi-cohort) ──────
# metadata <- build_mofa_metadata_hea27(
#   wirbel_csv_path = "./DataRR/wirbel_meta.csv",
#   pred_err_matrix = pred_err_matrix,
#   extra_cols      = c("country", "antibiotics_current_use")
# )

# ── Pull everything non-technical ────────────────────────────────────────────
# metadata <- build_mofa_metadata_hea27(
#   wirbel_csv_path = "./DataRR/wirbel_meta.csv",
#   pred_err_matrix = pred_err_matrix,
#   extra_cols      = "all"
# )

# ── Load pred_err_matrix directly from file path ─────────────────────────────
# metadata <- build_mofa_metadata_hea27(
#   wirbel_csv_path = "./DataRR/wirbel_meta.csv",
#   pred_err_matrix = "./DataRR/pred_err_matrix.rda",
#   extra_cols      = NULL
# )
