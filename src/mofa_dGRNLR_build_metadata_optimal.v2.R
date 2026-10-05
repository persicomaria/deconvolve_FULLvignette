# =============================================================================
# build_mofa_metadata_optimal_trajectories()   — v5 (Oct 2026)
# =============================================================================
# Builds the metadata data.frame for the MOFA analysis: one row per pair.
#
# Biological logic: each pair is a trajectory that moves one individual (the
# ORIGIN) towards another (the ATTRACTOR), on which it lands. The metadata
# describe the ATTRACTOR of each pair.
#
#   attractor = "pat" (default): healthy individual -> disease.
#       For "hea7_pat22" the row carries age, BMI, sex, ... of pat22.
#   attractor = "hea": the framework run in the opposite direction,
#       patient -> healthy. For "pat22_hea7" the row carries the
#       characteristics of hea7.
#
# The roles are identified by the "hea"/"pat" prefixes, never by position, so
# pair IDs may list the two individuals in either order.
#
# The tumour stage (ajcc, tnm, CRC_stage, stage_num) is always taken from the
# PATIENT of the pair, whichever role it plays: a pair contains exactly one
# patient, and a healthy individual has no stage. With attractor = "pat" this
# is simply the attractor's stage.
#
# INPUTS
#   indiStringPairs : character vector of pair IDs ("heaN_patM" or "patM_heaN"),
#                     e.g. from pairs_from_results_dir() or the rownames of the
#                     MOFA factors. The output follows this order.
#   wirbel_csv_path : path to wirbel_meta.csv (first column = hea*/pat* IDs;
#                     it holds rows for both healthy individuals and patients)
#   attractor       : "pat" (default) or "hea": which member of each pair the
#                     individual metadata describe
#   pred_err_table  : optional data.frame with columns hea, pat, predErr
#                     (e.g. predErr_pairs.rds or best_per_hea), or a path to
#                     an .rds file. Looked up per pair, regardless of order.
#   extra_cols      : NULL | "all" | character vector of extra Wirbel columns
#                     of the attractor
#
# OUTPUT: data.frame, one row per pair:
#   sample, attractor_id, origin_id, healthy_id, patient,
#   pred_err, high_pred_err,
#   age, age_category, gender, BMI (+ extra_cols)   <- ATTRACTOR
#   ajcc, CRC_stage, stage_num, tnm                  <- PATIENT of the pair
# =============================================================================

library(dplyr)
library(readr)

# Characteristics of the attractor, always included
INDIVIDUAL_COLS <- c("age", "age_category", "gender", "BMI")

# Tumour stage, always taken from the patient of the pair
STAGE_COLS <- c("ajcc", "tnm")

# Technical/redundant columns never offered as extras
EXCLUDE_COLS <- c("RUNS", "wirbelSamples", "SAMPLENAME", "PROJECTNAME",
                  "study_name", "sample_id", "subject_id", "body_site",
                  "sequencing_platform", "DNA_extraction_kit", "PMID",
                  "number_reads", "number_bases",
                  "minimum_read_length", "median_read_length",
                  "non_westernized", "curator",
                  "study_condition", "disease")

ID_PATTERN <- "(hea|pat)[0-9]+"


# -----------------------------------------------------------------------------
# Helper: collect the pair IDs from the result files of a dcvltn_* folder
# -----------------------------------------------------------------------------
# Finds every file whose name contains "heaN_patM" or "patM_heaN" and returns
# those pair IDs (unique, in file order).
pairs_from_results_dir <- function(results_dir, file_pattern = "\\.rda$") {
  files <- list.files(results_dir, pattern = file_pattern)
  rx    <- sprintf("%s_%s", ID_PATTERN, ID_PATTERN)
  hit   <- regmatches(files, regexpr(rx, files))
  if (length(hit) == 0) stop("No hea*_pat* / pat*_hea* pairs found in ", results_dir)
  unique(hit)
}


build_mofa_metadata_optimal_trajectories <- function(
    indiStringPairs,
    wirbel_csv_path,
    attractor      = c("pat", "hea"),
    pred_err_table = NULL,
    extra_cols     = NULL
) {
  attractor <- match.arg(attractor)
  origin    <- setdiff(c("pat", "hea"), attractor)

  # ── 1. Parse the pair IDs ──────────────────────────────────────────────────
  if (anyDuplicated(indiStringPairs))
    stop("indiStringPairs contains duplicated pair IDs.")

  ok <- grepl(sprintf("^%s_%s$", ID_PATTERN, ID_PATTERN), indiStringPairs)
  if (!all(ok))
    stop(sprintf("Pair IDs not of the form heaN_patM / patM_heaN: %s",
                 paste(indiStringPairs[!ok], collapse = ", ")))

  parts <- strsplit(indiStringPairs, "_", fixed = TRUE)
  a <- vapply(parts, `[`, "", 1)
  b <- vapply(parts, `[`, "", 2)

  # Each pair must contain exactly one healthy individual and one patient
  ok_mix <- xor(startsWith(a, "pat"), startsWith(b, "pat"))
  if (!all(ok_mix))
    stop(sprintf("Pairs without exactly one hea and one pat: %s",
                 paste(indiStringPairs[!ok_mix], collapse = ", ")))

  # Identify roles by prefix, wherever they are in the ID
  pair_df <- data.frame(
    sample     = indiStringPairs,
    healthy_id = ifelse(startsWith(a, "hea"), a, b),
    patient    = ifelse(startsWith(a, "pat"), a, b),
    stringsAsFactors = FALSE
  )
  pair_df$attractor_id <- if (attractor == "pat") pair_df$patient else pair_df$healthy_id
  pair_df$origin_id    <- if (attractor == "pat") pair_df$healthy_id else pair_df$patient
  pair_df <- pair_df[, c("sample", "attractor_id", "origin_id", "healthy_id", "patient")]

  cat(sprintf("Direction: %s -> %s (attractor = %s)\n", origin, attractor, attractor))
  cat(sprintf("Pairs: %d   distinct origins: %d   distinct attractors: %d\n",
              nrow(pair_df), length(unique(pair_df$origin_id)),
              length(unique(pair_df$attractor_id))))

  # ── 2. Prediction error, looked up per pair (order-independent) ───────────
  pair_df$pred_err <- NA_real_
  if (!is.null(pred_err_table)) {
    if (is.character(pred_err_table)) pred_err_table <- readRDS(pred_err_table)
    pe <- as.data.frame(pred_err_table)
    if (!"predErr" %in% names(pe) && "pred_err" %in% names(pe)) pe$predErr <- pe$pred_err
    miss <- setdiff(c("hea", "pat", "predErr"), names(pe))
    if (length(miss) > 0)
      stop(sprintf("pred_err_table is missing column(s): %s", paste(miss, collapse = ", ")))

    key_tab  <- paste(pe$hea, pe$pat)
    if (anyDuplicated(key_tab)) stop("pred_err_table has more than one row for some hea–pat pair.")
    idx <- match(paste(pair_df$healthy_id, pair_df$patient), key_tab)
    pair_df$pred_err <- as.numeric(pe$predErr[idx])

    if (anyNA(idx))
      warning(sprintf("No predErr found for: %s",
                      paste(pair_df$sample[is.na(idx)], collapse = ", ")))
    cat(sprintf("Prediction error range: %.6f -- %.6f\n",
                min(pair_df$pred_err, na.rm = TRUE), max(pair_df$pred_err, na.rm = TRUE)))
  }

  # ── 3. Load Wirbel metadata ────────────────────────────────────────────────
  wirbel <- readr::read_csv(wirbel_csv_path,
                            col_types = readr::cols(.default = readr::col_character()),
                            show_col_types = FALSE, name_repair = "minimal")
  names(wirbel)[1] <- "wirbel_id"   # unnamed first column holds hea*/pat* IDs

  for (col in intersect(c("age", "BMI"), colnames(wirbel)))
    wirbel[[col]] <- suppressWarnings(as.numeric(wirbel[[col]]))

  miss_cols <- setdiff(c(INDIVIDUAL_COLS, STAGE_COLS), colnames(wirbel))
  if (length(miss_cols) > 0)
    stop(sprintf("Required Wirbel column(s) not found: %s", paste(miss_cols, collapse = ", ")))

  unknown_ids <- setdiff(c(pair_df$attractor_id, pair_df$patient), wirbel$wirbel_id)
  if (length(unknown_ids) > 0)
    warning(sprintf("IDs not found in the Wirbel CSV (their columns will be NA): %s",
                    paste(unknown_ids, collapse = ", ")))

  # ── 4. Attractor metadata ─────────────────────────────────────────────────
  wirbel_att <- wirbel %>%
    dplyr::filter(startsWith(wirbel_id, attractor)) %>%
    dplyr::rename(attractor_id = wirbel_id)

  available_extra <- setdiff(colnames(wirbel_att),
                             c("attractor_id", INDIVIDUAL_COLS, STAGE_COLS, EXCLUDE_COLS))
  use_extra <- if (identical(extra_cols, "all")) {
    available_extra
  } else if (is.null(extra_cols)) {
    character(0)
  } else {
    unknown <- setdiff(extra_cols, colnames(wirbel_att))
    if (length(unknown) > 0)
      warning(sprintf("Requested extra_cols not found and skipped: %s",
                      paste(unknown, collapse = ", ")))
    intersect(extra_cols, colnames(wirbel_att))
  }

  wirbel_att <- wirbel_att %>%
    dplyr::select(dplyr::all_of(c("attractor_id", INDIVIDUAL_COLS, use_extra)))

  # Tumour stage of the patient of each pair
  wirbel_stage <- wirbel %>%
    dplyr::filter(startsWith(wirbel_id, "pat")) %>%
    dplyr::select(dplyr::all_of(c("wirbel_id", STAGE_COLS))) %>%
    dplyr::rename(patient = wirbel_id)

  # ── 5. Join: every pair gets the metadata of its attractor ────────────────
  # An attractor can receive several trajectories; the join simply repeats
  # its metadata on each of those rows.
  metadata_out <- pair_df %>%
    dplyr::left_join(wirbel_att,   by = "attractor_id") %>%
    dplyr::left_join(wirbel_stage, by = "patient") %>%
    dplyr::mutate(
      ajcc      = trimws(tolower(ajcc)),
      CRC_stage = ajcc,
      stage_num = dplyr::case_when(
        ajcc == "0"   ~ 0L,
        ajcc == "i"   ~ 1L,
        ajcc == "ii"  ~ 2L,
        ajcc == "iii" ~ 3L,
        ajcc == "iv"  ~ 4L,
        TRUE          ~ NA_integer_
      ),
      high_pred_err = pred_err > stats::quantile(pred_err, 0.9, na.rm = TRUE)
    )

  stopifnot(nrow(metadata_out) == nrow(pair_df),          # joins must not duplicate rows
            identical(metadata_out$sample, indiStringPairs))

  # ── 6. Report ──────────────────────────────────────────────────────────────
  cat("\n=== Metadata summary ===\n")
  cat(sprintf("Rows (pairs): %d   Columns: %d\n", nrow(metadata_out), ncol(metadata_out)))
  cat(sprintf("Attractor (%s) columns: %s\n", attractor,
              paste(c(INDIVIDUAL_COLS, use_extra), collapse = ", ")))

  cat("\nCRC stage of the patient of each pair:\n")
  print(table(metadata_out$CRC_stage, useNA = "ifany"))

  cat("\nAttractor reuse (trajectories landing on the same attractor):\n")
  print(sort(table(metadata_out$attractor_id), decreasing = TRUE))

  if (!all(is.na(metadata_out$pred_err))) {
    cat("\nPrediction error summary:\n")
    print(summary(metadata_out$pred_err))
  }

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
# USAGE
# =============================================================================
# # Pairs from the result files (or: indiStringPairs <- rownames of MOFA factors)
# indiStringPairs <- pairs_from_results_dir(RES_DIR)
#
# metadata <- build_mofa_metadata_optimal_trajectories(
#   indiStringPairs = indiStringPairs,
#   wirbel_csv_path = METADATA,
#   attractor       = "pat",                                    # or "hea" for the reverse direction
#   pred_err_table  = file.path(RES_DIR, "predErr_pairs.rds"),  # optional
#   extra_cols      = NULL                                       # or "all" or c("country", ...)
# )
