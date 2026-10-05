# =============================================================================
# USAGE
# =============================================================================
# result <- select_best_mofa_views(
#   vec_store        = vec_store,
#   N_FACTORS        = 6,
#   SEED             = 42,
#   HC_K             = 7,
#   outfile_dir      = DATA_DIR
# )
#
# print(result$comparison)     # one row per view combination, labelled by
#                               # its own description — no A/B/C anywhere
# cat(result$explanation)
#
# # Pull out any specific trained model by its own descriptive label:
# mofa_obj <- result$models[["hat-start + hat-ref"]]
#
# # Or just take whichever one the function recommends:
# mofa_obj <- result$models[[result$recommendation]]
#
# # To compare a DIFFERENT set of view combinations (any number, any labels),
# # supply your own view_configs instead of relying on the default three:
# result <- select_best_mofa_views(
#   vec_store    = vec_store,
#   view_configs = list(
#     "hat-start + hat-ref"   = c("hat_minus_start", "hat_minus_ref"),
#     "hat-ref + ref-start"   = c("hat_minus_ref",   "ref_minus_start")
#   ),
#   N_FACTORS = 6, outfile_dir = DATA_DIR
# )
#
# # To run this as one iteration of a robustness-check loop (varying
# # N_FACTORS/SEED), pass run_label so every row of $comparison — and every
# # line printed while it trains — is tagged with which run it came from:
# result <- select_best_mofa_views(
#   vec_store = vec_store, N_FACTORS = 6, SEED = 42,
#   outfile_dir = DATA_DIR, run_label = "nf6_seed42"
# )
# result$comparison   # now has a leading `run` column: "nf6_seed42" on every row
#
# # Across a whole loop, this means $comparison can be rbound directly — no
# # separate cbind(run = key, ...) step needed afterwards:
# #   diagnostics <- do.call(rbind, lapply(robustness_check, `[[`, "comparison"))

# =============================================================================
# select_best_mofa_views()
# =============================================================================
# Compares an arbitrary number of two-view MOFA constructions built from the
# three difference vectors derived from vec_store (hat_minus_start,
# ref_minus_start, hat_minus_ref). For each configuration in `view_configs`
# the function:
#   1. Derives the required difference vectors from vec_store (once, shared
#      across all configurations)
#   2. Applies the same filtering pipeline (prevalence + variance) to each
#      difference matrix (once, shared across all configurations)
#   3. Trains MOFA with identical hyperparameters for every configuration
#   4. Compares outputs on:
#        (a) Total variance explained (sum R² across all factors and views)
#        (b) View redundancy (correlation of per-factor R² between the two
#            views of a given configuration)
#        (c) Factor-factor correlation (are the retained factors themselves
#            independent axes, or partially redundant with each other?)
#        (d) Silhouette score at a fixed k with cosine distance
#        (e) Fraction of "weak" factors (R² < 0.01 in every view)
#   5. Returns one comparison table (one row per configuration, labelled by
#      its own name) and all trained MOFA objects, keyed by that same name
#
# INPUTS:
#   vec_store        : list of per-individual named vectors (hat, start, ref)
#                      as produced by Step 2 of the main pipeline
#   diff_all         : optional, pre-computed difference vectors (skips Step 1
#                      if supplied; also returned back, so a caller looping
#                      over many (N_FACTORS, SEED) combinations only pays the
#                      Step 1 cost once)
#   view_configs     : named list. Each element is a length-2 character
#                      vector naming which two of the three difference
#                      matrices ("hat_minus_start", "ref_minus_start",
#                      "hat_minus_ref") to pair as that configuration's two
#                      views. The *name* of each list element is used as the
#                      configuration's label everywhere — in the comparison
#                      table, in $models, in the printed explanation, and in
#                      any "structurally inflated" caveat. There is no fixed
#                      A/B/C anywhere in this function: add, remove, or
#                      rename configurations here and everything downstream
#                      (the comparison table, the ranking, the returned
#                      models) adapts automatically, with no other code to
#                      touch. Defaults to the three pairwise combinations of
#                      the three available difference matrices.
#   MIN_NONZERO      : prevalence filter threshold (default 3)
#   TOP_N_FEATURES   : variance filter threshold per view (default 10000)
#   N_FACTORS        : number of MOFA factors to train (default 10)
#   HC_K             : number of clusters for silhouette evaluation (default 7)
#   SEED             : random seed for reproducibility (default 42)
#   outfile_dir      : directory in which to write one .hdf5 file per
#                      configuration (filename auto-derived from its label)
#   run_label        : optional character. If supplied, every printed
#                      section header, every row of $comparison (as a
#                      leading `run` column), and the explanation text are
#                      tagged with this label — e.g. "nf6_seed42" when this
#                      call is one iteration of an outer robustness-check
#                      loop over several N_FACTORS/SEED combinations. This
#                      is what makes a single call's console output (and
#                      each row of its comparison table) self-identifying,
#                      instead of only being distinguishable after an outer
#                      loop manually stitches a "run" column on afterwards.
#
# OUTPUT (single list, explicitly returned):
#   $comparison             : data.frame, one row per configuration, labelled
#                              by its own name — safe to rbind across many
#                              calls (e.g. a robustness-check loop over
#                              several N_FACTORS/SEED combinations)
#   $models                 : named list of trained MOFA2 objects, one per
#                              configuration, keyed by the same label used in
#                              $comparison — e.g. result$models[["hat-start +
#                              hat-ref"]]
#   $recommendation         : character, the label (not a letter) of the
#                              composite-score winner (reference only, see
#                              $explanation)
#   $primary_recommendation : character, the label of the winner by total_r2
#                              + max_factor_cor rank alone (the primary,
#                              minimal-metric verdict)
#   $any_dropped, $any_warnings, $degenerate_flag : booleans, TRUE if true for
#                              ANY configuration
#   $explanation            : human-readable summary string
#   $diff_all               : the (possibly newly computed) difference
#                              vectors, for reuse in a subsequent call
#
# NOTE ON PRIOR VERSIONS OF THIS FUNCTION:
#   v9 hardcoded three configurations (Option A/B/C) as three separate,
#   sequential, copy-pasted training + evaluation + comparison blocks. Two
#   bugs resulted directly from that design: (1) only the last block's
#   un-returned list() ever survived as the function's actual return value
#   (R returns the value of the last expression when there's no explicit
#   return()), silently discarding Option A's model and the A-vs-B / A-vs-C
#   comparisons; and (2) in the surviving B-vs-C block, Option B's own model
#   was evaluated but mislabelled with the string "Option A ..." — a
#   copy-paste leftover from reusing the A-vs-B block's code as a template.
#   v10 fixed both bugs while keeping the fixed-three-options design. This
#   version (v11) removes that design entirely: view combinations are now
#   data (a named list passed in, or a sensible default), trained and
#   evaluated in a single loop, and labelled throughout by their own
#   descriptive name rather than an arbitrary letter that has to be kept in
#   sync with the underlying formula by hand. Adding, removing, or renaming
#   a configuration is a one-line change to `view_configs`, with no
#   duplicated code path that could drift out of sync the way v9's did.
#
# v13 (Oct 2026, adaptation to the new C_* deconvolution structure):
#   - new `mat_lookup` argument/return value: the filtered matrices from
#     Steps 1-3 can be reused across a robustness loop (they do not depend on
#     N_FACTORS or SEED); `vec_store` may then be NULL
#   - fast cbind path in build_raw_matrix() when all samples share the same
#     feature names (always true with the full 4195 × 320 C_* grid)
#   - vectorised row variances (matrixStats, if installed)
#   - hdf5 file names include run_label, so loop iterations don't overwrite
#     each other on disk
#   Training and evaluation logic is unchanged, so metrics stay comparable.
#
# v14 (Oct 2026):
#   - new `prepare_only` argument: when TRUE, the function stops after
#     Steps 1-3 and returns list(mat_lookup = ...) without training, so the
#     view matrices can be built, inspected and scaled before any model is fit
# =============================================================================

library(MOFA2)
library(cluster)
library(dplyr)

select_best_mofa_views <- function(
    vec_store,
    diff_all       = NULL,
    view_configs   = NULL,
    MIN_NONZERO    = 3,
    TOP_N_FEATURES = 10000,
    N_FACTORS      = 10,
    HC_K           = 7,
    SEED           = 42,
    outfile_dir    = ".",
    run_label      = NULL,
    mat_lookup     = NULL,
    prepare_only   = FALSE
) {
# ===========================================================================
# v13: Steps 1-3 (difference vectors, raw matrices, filtering) do not depend
# on N_FACTORS or SEED. If `mat_lookup` (returned by a previous call) is
# supplied, they are skipped entirely, so a robustness loop pays for them once.
# ===========================================================================
if (!is.null(mat_lookup)) {
  cat("=== STEPS 1-3: filtered matrices supplied by caller — reusing them ===\n")
  for (nm in names(mat_lookup)) {
    cat(sprintf("  %-20s : %d features × %d samples\n",
                nm, nrow(mat_lookup[[nm]]), ncol(mat_lookup[[nm]])))
  }
} else {
if (is.null(diff_all) && is.null(vec_store)) {
  stop("Supply at least one of `mat_lookup`, `diff_all` or `vec_store`.")
}
# ===========================================================================
# STEP 1 — Derive all three difference vectors per individual
# ===========================================================================
cat("=== STEP 1: Deriving difference vectors ===\n")
if (is.null(diff_all)) {
  cat("[diff_all] not supplied — computing now.\n")

  diff_all <- lapply(names(vec_store), function(ele) {
    v <- vec_store[[ele]]

    key_hat   <- sub("^dGRNLR_hat_",   "dGRNLR_", names(v$hat))
    key_start <- sub("^dGRNLR_start_", "dGRNLR_", names(v$start))
    key_ref   <- sub("^dGRNLR_ref_",   "dGRNLR_", names(v$ref))

    names(v$hat)   <- key_hat
    names(v$start) <- key_start
    names(v$ref)   <- key_ref

    shared_hs        <- intersect(key_hat, key_start)
    hat_minus_start  <- v$hat[shared_hs] - v$start[shared_hs]

    union_rs     <- union(key_ref, key_start)
    ref_pad      <- setNames(rep(0, length(union_rs)), union_rs)
    start_pad_rs <- setNames(rep(0, length(union_rs)), union_rs)
    ref_pad[key_ref]      <- v$ref
    start_pad_rs[key_start] <- v$start
    ref_minus_start <- ref_pad - start_pad_rs

    union_hr       <- union(key_hat, key_ref)
    hat_pad        <- setNames(rep(0, length(union_hr)), union_hr)
    ref_pad_hr     <- setNames(rep(0, length(union_hr)), union_hr)
    hat_pad[key_hat]    <- v$hat
    ref_pad_hr[key_ref] <- v$ref
    hat_minus_ref  <- hat_pad - ref_pad_hr

    list(
      hat_minus_start = hat_minus_start,
      ref_minus_start = ref_minus_start,
      hat_minus_ref   = hat_minus_ref
    )
  })
  names(diff_all) <- names(vec_store)

} else {
  cat("[diff_all] supplied by caller — reusing it.\n")
}

# ===========================================================================
# STEP 2 — Build raw features × samples matrices for all three views
# ===========================================================================
build_raw_matrix <- function(diff_list, slot_name, fill = 0) {
  vecs <- lapply(diff_list, `[[`, slot_name)

  # v13 fast path: with the new C_* structure every sample has the same
  # features in the same order (full compounds × bacteria grid), so the
  # matrix is a plain cbind. This avoids unlist()/unique()/sort()/match()
  # over (n_samples × 1.34M) strings, which is very memory-hungry.
  ref_names <- names(vecs[[1]])
  same_names <- all(vapply(vecs, function(v) identical(names(v), ref_names), logical(1)))
  if (same_names) {
    mat <- do.call(cbind, lapply(vecs, unname))
    dimnames(mat) <- list(ref_names, names(vecs))
    cat(sprintf("  %-20s : %d features × %d samples (raw, aligned)\n",
                slot_name, nrow(mat), ncol(mat)))
    return(mat)
  }

  # General path (old structure: feature sets differ between samples)
  all_features <- sort(unique(unlist(lapply(vecs, names))))
  all_samples  <- names(vecs)
  mat <- matrix(fill,
                nrow = length(all_features),
                ncol = length(all_samples),
                dimnames = list(all_features, all_samples))
  for (smp in all_samples) {
    v   <- vecs[[smp]]
    idx <- match(names(v), all_features)
    mat[idx, smp] <- v
  }
  cat(sprintf("  %-20s : %d features × %d samples (raw)\n",
              slot_name, nrow(mat), ncol(mat)))
  mat
}

mat_hat_start <- build_raw_matrix(diff_all, "hat_minus_start")
mat_ref_start <- build_raw_matrix(diff_all, "ref_minus_start")
mat_hat_ref   <- build_raw_matrix(diff_all, "hat_minus_ref")

# ===========================================================================
# STEP 3 — Apply prevalence + variance filter to each matrix
# ===========================================================================
cat("=== STEP 3: Filtering matrices ===\n")
filter_matrix <- function(mat, label) {
  nonzero  <- rowSums(mat != 0)
  mat      <- mat[nonzero >= MIN_NONZERO, , drop = FALSE]
  if (nrow(mat) > TOP_N_FEATURES) {
    # v13: vectorised row variances (identical values to apply(mat, 1, stats::var)),
    # much faster on ~1M rows and independent of any var() conflict.
    rv <- if (requireNamespace("matrixStats", quietly = TRUE)) {
      matrixStats::rowVars(mat, na.rm = TRUE)
    } else {
      apply(mat, 1, stats::var, na.rm = TRUE)
    }
    top_idx <- order(rv, decreasing = TRUE)[1:TOP_N_FEATURES]
    mat <- mat[top_idx, , drop = FALSE]
  }
  cat(sprintf("  %-20s : %d features after filtering\n", label, nrow(mat)))
  mat
}

mat_lookup <- list(
  hat_minus_start = filter_matrix(mat_hat_start, "hat_minus_start"),
  ref_minus_start = filter_matrix(mat_ref_start, "ref_minus_start"),
  hat_minus_ref   = filter_matrix(mat_hat_ref,   "hat_minus_ref")
)
rm(mat_hat_start, mat_ref_start, mat_hat_ref); invisible(gc())
}  # end of `if (is.null(mat_lookup))` — Steps 1-3

# v14: return the filtered view matrices without training any model
if (prepare_only) {
  cat("=== prepare_only = TRUE: returning filtered matrices, no training ===\n")
  return(list(mat_lookup = mat_lookup))
}

# ===========================================================================
# STEP 4 — Train MOFA for every requested view configuration
# ===========================================================================
if (is.null(view_configs)) {
  view_configs <- list(
    "hat-start + ref-start" = c("hat_minus_start", "ref_minus_start"),
    "hat-start + hat-ref"   = c("hat_minus_start", "hat_minus_ref"),
    "hat-ref + ref-start"   = c("hat_minus_ref",   "ref_minus_start")
  )
}
if (is.null(names(view_configs)) || any(names(view_configs) == "")) {
  stop("view_configs must be a NAMED list — each name is used as that ",
       "configuration's label throughout the output.")
}
bad <- vapply(view_configs, function(pair) {
  length(pair) != 2 || !all(pair %in% names(mat_lookup))
}, logical(1))
if (any(bad)) {
  stop(sprintf(
    "view_configs entries must each name exactly 2 of: %s. Invalid: %s",
    paste(names(mat_lookup), collapse = ", "),
    paste(names(view_configs)[bad], collapse = ", ")
  ))
}

train_mofa <- function(view_list, outfile, seed = SEED, n_factors = N_FACTORS) {
  mofa_obj   <- create_mofa(view_list)
  data_opts  <- get_default_data_options(mofa_obj)
  model_opts <- get_default_model_options(mofa_obj)
  model_opts$num_factors <- n_factors
  train_opts <- get_default_training_options(mofa_obj)
  train_opts$seed        <- seed
  train_opts$verbose     <- FALSE
  mofa_obj <- prepare_mofa(mofa_obj,
                           data_options     = data_opts,
                           model_options    = model_opts,
                           training_options = train_opts)

  captured_warnings <- character(0)
  mofa_trained <- withCallingHandlers(
    run_mofa(mofa_obj, outfile = outfile, use_basilisk = FALSE),
    warning = function(w) {
      captured_warnings <<- c(captured_warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )

  n_factors_retained <- ncol(get_factors(mofa_trained)[[1]])

  list(
    mofa_obj             = mofa_trained,
    n_factors_requested  = n_factors,
    n_factors_retained   = n_factors_retained,
    n_factors_dropped    = n_factors - n_factors_retained,
    warnings             = captured_warnings,
    had_warnings         = length(captured_warnings) > 0
  )
}

trained <- list()
for (label in names(view_configs)) {
  pair <- view_configs[[label]]
  view_list <- setNames(list(mat_lookup[[pair[1]]], mat_lookup[[pair[2]]]), pair)
  safe_name <- gsub("[^A-Za-z0-9]+", "_", label)
  # v13: include run_label so runs of a robustness loop don't overwrite each other
  if (!is.null(run_label)) safe_name <- paste0(gsub("[^A-Za-z0-9]+", "_", run_label), "_", safe_name)
  outfile   <- file.path(outfile_dir, sprintf("mofa_%s.hdf5", safe_name))
  cat(sprintf("  Training '%s'%s (%s + %s)...\n", label,
              if (!is.null(run_label)) sprintf(" [run: %s]", run_label) else "",
              pair[1], pair[2]))
  trained[[label]] <- train_mofa(view_list, outfile = outfile)
}

# ===========================================================================
# STEP 5 — Evaluate every trained configuration
# ===========================================================================
cat(sprintf("=== STEP 5: Evaluating configurations%s ===\n",
            if (!is.null(run_label)) sprintf(" (run: %s)", run_label) else ""))

evaluate_mofa <- function(train_result, label) {

  mofa_obj <- train_result$mofa_obj

  var_exp   <- get_variance_explained(mofa_obj)$r2_per_factor[[1]]
  total_var <- sum(get_variance_explained(mofa_obj)$r2_total[[1]], na.rm = TRUE)

  factors_mat <- get_factors(mofa_obj)[[1]]

  view_names <- colnames(var_exp)
  if (length(view_names) == 2) {
    r2_v1 <- var_exp[, view_names[1]]
    r2_v2 <- var_exp[, view_names[2]]
    view_redundancy_cor <- suppressWarnings(cor(r2_v1, r2_v2, use = "complete.obs"))
    if (!is.finite(view_redundancy_cor)) view_redundancy_cor <- NA_real_
  } else {
    view_redundancy_cor <- NA_real_
  }

  if (ncol(factors_mat) >= 2) {
    factor_cor_mat <- suppressWarnings(cor(factors_mat, use = "complete.obs"))
    off_diag       <- factor_cor_mat[upper.tri(factor_cor_mat)]
    max_factor_cor  <- suppressWarnings(max(abs(off_diag), na.rm = TRUE))
    mean_factor_cor <- suppressWarnings(mean(abs(off_diag), na.rm = TRUE))
    if (!is.finite(max_factor_cor))  max_factor_cor  <- NA_real_
    if (!is.finite(mean_factor_cor)) mean_factor_cor <- NA_real_
  } else {
    max_factor_cor  <- NA_real_
    mean_factor_cor <- NA_real_
  }

  d_cosine <- as.dist(1 - suppressWarnings(cor(t(factors_mat), method = "pearson")))
  hc       <- hclust(d_cosine, method = "ward.D2")
  cl       <- cutree(hc, k = HC_K)
  sil      <- mean(silhouette(cl, d_cosine)[, 3])

  weak_frac <- mean(apply(var_exp, 1, function(r) all(r < 0.01, na.rm = TRUE)))

  header <- if (!is.null(run_label)) sprintf("%s | %s", run_label, label) else label
  cat(sprintf("\n  [%s]\n", header))
  cat(sprintf("    Total R\u00b2                : %.4f\n", total_var))
  cat(sprintf("    View redundancy corr    : %s\n",
              if (is.na(view_redundancy_cor)) "NA" else sprintf("%.4f", view_redundancy_cor)))
  cat(sprintf("    Max factor-factor corr  : %s\n",
              if (is.na(max_factor_cor)) "NA" else sprintf("%.4f", max_factor_cor)))
  cat(sprintf("    Mean factor-factor corr : %s\n",
              if (is.na(mean_factor_cor)) "NA" else sprintf("%.4f", mean_factor_cor)))
  cat(sprintf("    Silhouette (k=%d)        : %.4f\n", HC_K, sil))
  cat(sprintf("    Weak factor fraction    : %.4f\n", weak_frac))
  cat(sprintf("    Factors requested/kept  : %d / %d (dropped %d)\n",
              train_result$n_factors_requested,
              train_result$n_factors_retained,
              train_result$n_factors_dropped))
  if (train_result$had_warnings) {
    cat(sprintf("    Training warnings       : %s\n",
                paste(train_result$warnings, collapse = " | ")))
  }

  data.frame(
    option               = label,
    total_r2             = total_var,
    view_redundancy_cor  = view_redundancy_cor,
    max_factor_cor       = max_factor_cor,
    mean_factor_cor      = mean_factor_cor,
    silhouette           = sil,
    weak_frac            = weak_frac,
    n_factors_requested  = train_result$n_factors_requested,
    n_factors_retained   = train_result$n_factors_retained,
    n_factors_dropped    = train_result$n_factors_dropped,
    had_warnings         = train_result$had_warnings,
    warnings_text        = paste(train_result$warnings, collapse = " | "),
    stringsAsFactors = FALSE
  )
}

comparison_overall <- bind_rows(lapply(names(trained), function(label) {
  evaluate_mofa(trained[[label]], label)
}))
if (!is.null(run_label)) {
  comparison_overall <- cbind(run = run_label, comparison_overall,
                              stringsAsFactors = FALSE)
}

# ===========================================================================
# STEP 6 — Rank across however many configurations were supplied, and return
# ===========================================================================
norm <- function(x, higher_is_better = TRUE) {
  if (anyNA(x)) {
    out <- rep(0.5, length(x))
    ok  <- !is.na(x)
    if (sum(ok) >= 2 && diff(range(x[ok])) > 0) {
      r <- (x[ok] - min(x[ok])) / (max(x[ok]) - min(x[ok]) + 1e-9)
      if (!higher_is_better) r <- 1 - r
      out[ok] <- r
    }
    return(out)
  }
  if (max(x) == min(x)) return(rep(0.5, length(x)))
  r <- (x - min(x)) / (max(x) - min(x) + 1e-9)
  if (!higher_is_better) r <- 1 - r
  r
}

primary_combined_rank <- with(comparison_overall, {
  r2_rank <- rank(-total_r2)
  if (anyNA(max_factor_cor)) r2_rank else r2_rank + rank(max_factor_cor)
})
primary_recommendation <- comparison_overall$option[which.min(primary_combined_rank)]

any_dropped     <- any(comparison_overall$n_factors_dropped > 0)
any_warnings    <- any(comparison_overall$had_warnings)
degenerate_flag <- any(comparison_overall$total_r2 < 0)

scores <- with(comparison_overall,
               norm(total_r2,            TRUE)  * 0.40 +
                 norm(max_factor_cor,      FALSE) * 0.30 +
                 norm(view_redundancy_cor, FALSE) * 0.15 +
                 norm(silhouette,          TRUE)  * 0.10 +
                 norm(weak_frac,           FALSE) * 0.05
)
recommendation <- comparison_overall$option[which.max(scores)]

# Any configuration(s) whose view_redundancy_cor > 0.8 are named directly by
# their own label — no assumption about which formula "usually" causes this.
redundancy_flag <- comparison_overall$option[
  !is.na(comparison_overall$view_redundancy_cor) &
    comparison_overall$view_redundancy_cor > 0.8
]
redundancy_note <- if (length(redundancy_flag) > 0) {
  sprintf("Caution — structurally inflated view redundancy for: %s (interpret cautiously)",
          paste(redundancy_flag, collapse = "; "))
} else {
  ""
}

diag_cols <- c("option", "total_r2", "view_redundancy_cor", "max_factor_cor",
               "mean_factor_cor", "silhouette", "weak_frac",
               "n_factors_dropped", "had_warnings")
if (!is.null(run_label)) diag_cols <- c("run", diag_cols)
diag_table_text <- paste(
  utils::capture.output(print(comparison_overall[, diag_cols], row.names = FALSE)),
  collapse = "\n"
)

explanation <- paste(
  sprintf("Primary recommendation (R2 + factor-correlation only): %s", primary_recommendation),
  sprintf("Composite-score recommendation (reference only): %s", recommendation),
  "",
  diag_table_text,
  if (nchar(redundancy_note) > 0) redundancy_note else NULL,
  if (degenerate_flag) "WARNING: at least one configuration has negative total R2 (degenerate fit)." else NULL,
  sep = "\n"
)

cat(sprintf("\n=== RECOMMENDATION%s ===\n",
            if (!is.null(run_label)) sprintf(" (run: %s)", run_label) else ""))
cat(explanation, "\n")

return(list(
  run_label               = run_label,
  comparison              = comparison_overall,
  models                  = setNames(lapply(trained, `[[`, "mofa_obj"), names(trained)),
  recommendation          = recommendation,
  primary_recommendation  = primary_recommendation,
  any_dropped             = any_dropped,
  any_warnings            = any_warnings,
  degenerate_flag         = degenerate_flag,
  explanation             = explanation,
  diff_all                = diff_all,     # NULL if mat_lookup was supplied
  mat_lookup              = mat_lookup    # v13: pass back in to skip Steps 1-3
))

}
