# =============================================================================
# customizeInput2LasagnaPlot.v4.R
#
# Prepares the input matrix and bacterial category lists for drawLasagna().
#
# -----------------------------------------------------------------------------
# SIMPLIFIED CALL SURFACE: cmpds / zoomInMetabs / thresh / bactList
#
# Each of these four parameters now accepts exactly THREE kinds of input:
#
#   1. the literal string "default"
#        -> the function's built-in, pre-defined filtering/behavior for that
#           parameter is applied automatically. Silent (no warning) because
#           this is a deliberate, well-understood choice.
#
#   2. NULL
#        -> no filtering is applied on that axis; wSmat is used AS-IS with
#           respect to that parameter. A warning is issued every time,
#           because this bypasses a check a naive user might not realize
#           they're bypassing. If you know exactly what you're doing (e.g.
#           you already hand-curated wSmat), this is the deliberate escape
#           hatch -- just expect (and can safely ignore) the warning.
#
#   3. a concrete custom value (character vector / numeric threshold)
#        -> used exactly as provided, no substitution.
#
# Built-in "default" presets, concretely:
#   cmpds        "default" -> defaultCmpds if you supplied it explicitly;
#                              OTHERWISE automatically looks for an object
#                              named `result2` in whatever environment called
#                              this function, and uses
#                              result2$final_variables_cmpds. This means you
#                              can normally just write cmpds = "default" and
#                              nothing else, as long as your usual `result2`
#                              object is in scope. Errors (does not silently
#                              fall back to "all metabolites") if neither is
#                              found -- a 4000+ compound matrix has no sane
#                              universal default.
#   zoomInMetabs "default" -> none (character(0); nothing forced/highlighted)
#   thresh       "default" -> DEFAULT_THRESH (see constant below --
#                              currently 2.5, your validated cutoff; you
#                              mentioned testing 3.5 too for page-constrained
#                              figures)
#   bactList     "default" -> none (NULL; rely on thresh-based selection only)
#
# NULL resolves to a genuinely permissive "take everything present" fallback
# for cmpds/zoomInMetabs/bactList -- for cmpds specifically this means ALL
# metabolites in wSmat (potentially 4000+), which is why NULL warns loudly;
# it is deliberately NOT the same as "default" (the curated compound set,
# whether supplied via defaultCmpds or auto-discovered from result2) for
# this parameter. For thresh, NULL means "contribute no threshold-based
# filtering at all", as opposed to "default" supplying an active numeric
# cutoff.
# -----------------------------------------------------------------------------
#
# Three usage modes, controlled by the combination of parameters:
#
#  MODE A — useExactlyProvidedMatrix = TRUE
#    • wSmat is a HAND-CURATED reduced matrix (e.g. wSmat2fig_hea27_pat19).
#    • The function returns it as-is (after transposing and metabolite union):
#      no thresh/bactList filtering, no sampling.
#    • deconvoluteRes IS still used (if supplied) to derive the bacterial
#      sub-group categories (xtrs / shared / case-specific / ref-specific),
#      restricted to whatever bacteria are actually present in the curated
#      matrix.  This is what drives the row-label COLOR CODE in drawLasagna
#      (orange = xtrs, olive/dark green = shared, blue/navy = case-specific,
#      light green/violet = ref / ref-specific) — it is independent of which
#      rows happen to be in wSmat.
#    • If deconvoluteRes is NULL, categories cannot be derived and
#      finalSelectionOfBactCategories = list() is returned (all labels black),
#      with a message explaining why.
#    • Intended for the small, polished Fig 3A Overleaf panel.
#
#  MODE B — useExactlyProvidedMatrix = FALSE  (default),
#            finalSelectionOfBactSampleOrFull = "full"
#    • The FULL wSmat (all bacteria in deconvoluteRes) is filtered by thresh
#      and/or bactList, keeping all passing rows.
#    • deconvoluteRes IS used to build sub-group color categories.
#    • Intended for supplementary figures.
#
#  MODE C — useExactlyProvidedMatrix = FALSE,
#            finalSelectionOfBactSampleOrFull = "sample",
#            sample_size = <integer>
#    • Same as Mode B but a random sub-sample of bacteria (and optionally
#      metabolites) is drawn after filtering.
#    • zoomInBacts and zoomInMetabs are always retained in the sample.
#
# In ALL modes:
#   • Bacteria in zoomInBacts → row labels UPPER CASE in the heatmap.
#   • Metabolites in zoomInMetabs that are present in the final column set
#     keep their default (black) color; those ABSENT are colored RED.
#
# @param wSmat
#   Numeric matrix, metabolites × samples.
#   Column names: "<bacterium_id>_hat", "<bacterium_id>_start", "<bacterium_id>_ref".
#   For Mode A this is the pre-curated subset matrix (e.g. wSmat2fig_hea27_pat19).
#
# @param deconvoluteRes
#   List from the deconvolution procedure.  Required in Modes B/C.
#   In Mode A it is OPTIONAL but, if supplied, is used to build the bacterial
#   sub-group color categories (restricted to bacteria present in wSmat).
#   Must contain: wHat, wStart, wRef, shrd, case.spcfc, xtrs, ref.spcfc, predErr.
#
# @param cmpds        Character vector of KEGG metabolite IDs to include,
#   OR "default" (-> defaultCmpds if supplied, else auto-discovered from
#   result2$final_variables_cmpds in the caller's environment -- see below),
#   OR NULL (-> ALL metabolites present in wSmat -- almost never what you
#   want on a 4000+ compound matrix; a warning is issued).
# @param defaultCmpds Character vector: explicit override for the compound
#   set substituted in when cmpds = "default". Optional -- if left NULL
#   (the default), the function automatically looks for an object literally
#   named `result2` in the environment that called this function and uses
#   result2$final_variables_cmpds instead, so you normally never need to
#   set this argument at all.
# @param zoomInMetabs Character vector of metabolite IDs to highlight
#   (union-ed into cmpds automatically), OR "default"/NULL (-> none;
#   NULL additionally warns).
# @param thresh       Numeric: bacteria with |wHat - wStart| >= thresh are
#   included (Modes B/C). OR "default" (-> DEFAULT_THRESH, an actual active
#   cutoff -- tune the constant near the top of this file to your data).
#   OR NULL (-> no threshold-based filtering contributed at all; a warning
#   is issued). Fine to leave NULL/"default" when bactList supplies bacteria.
# @param bactList     Character vector of bacteria IDs to force-include
#   (Modes B/C), OR "default"/NULL (-> none / rely on thresh; NULL warns).
# @param finalSelectionOfBactSampleOrFull  "full" or "sample" (Modes B/C).
# @param finalSelectionOfMetabsSampleOrFull "full" or "sample".
# @param sample_size  Integer.  Sub-sample size (Mode C).  Setting this
#   automatically switches both selectors to "sample".
# @param labelText    Character prefix for log messages.
# @param useExactlyProvidedMatrix  Logical (default FALSE).  TRUE → Mode A.
#
# @return Named list:
#   $inputData                      — matrix (bacteria × metabolites)
#   $finalSelectionOfBactCategories — named list of 7 character vectors,
#     restricted to bacteria present in $inputData.  list() only when
#     deconvoluteRes is unavailable (Mode A without it supplied).
# =============================================================================

# -----------------------------------------------------------------------------
# TUNABLE DEFAULT ------------------------------------------------------------
# Active only when thresh = "default". Validated value: 2.5. You mentioned
# 3.5 also works and may be preferable for page-constrained figures -- adjust
# here if/when you settle on it.
# -----------------------------------------------------------------------------
DEFAULT_THRESH <- 2.5

#' Resolve a "default" / NULL / custom-value parameter into a concrete value.
#'
#' @param value        what the caller passed in (may be "default", NULL, or
#'                      a real value)
#' @param defaultValue what to substitute when value is "default" (silent)
#' @param label         parameter name, used in warning/error messages
#' @param asIsValue    what to substitute when value is NULL (warns). Defaults
#'                      to defaultValue itself; pass a different asIsValue
#'                      when NULL should behave differently from "default"
#'                      (true for both thresh and cmpds in this function).
#' @param requireDefault  if TRUE, "default" errors instead of silently
#'                      falling back when defaultValue is NULL -- used for
#'                      cmpds, where there is no sane universal fallback.
.resolveDefaultOrNull <- function(value, defaultValue, label, asIsValue = defaultValue,
                                   requireDefault = FALSE) {
  if (is.character(value) && length(value) == 1 && identical(tolower(value), "default")) {
    if (requireDefault && is.null(defaultValue)) {
      stop(
        "'", label, "' = \"default\" was requested, but no default value ",
        "was supplied (the corresponding default* argument is NULL). ",
        "Either supply that argument (e.g. defaultCmpds = result2$final_variables_cmpds) ",
        "or pass a concrete value for '", label, "' directly.",
        call. = FALSE
      )
    }
    return(defaultValue)
  }
  if (is.null(value)) {
    warning(
      "'", label, "' = NULL: no filtering is being applied on this axis; ",
      "wSmat will be used AS-IS with respect to '", label, "'. Pass ",
      "\"default\" instead if you want the built-in pre-defined behavior ",
      "applied automatically (and silently).",
      call. = FALSE
    )
    return(asIsValue)
  }
  value  # custom, user-supplied value -> pass through untouched
}

customizeInput2LasagnaPlot <- function(wSmat,
                                       deconvoluteRes                     = NULL,
                                       cmpds                              = "default",
                                       defaultCmpds                       = NULL,
                                       zoomInMetabs                       = "default",
                                       thresh                             = "default",
                                       bactList                           = "default",
                                       finalSelectionOfBactSampleOrFull   = c("full", "sample"),
                                       finalSelectionOfMetabsSampleOrFull = c("full", "sample"),
                                       sample_size                        = NULL,
                                       labelText                          = " ",
                                       useExactlyProvidedMatrix           = FALSE) {

  # ---- argument validation --------------------------------------------------
  finalSelectionOfBactSampleOrFull   <- match.arg(finalSelectionOfBactSampleOrFull)
  finalSelectionOfMetabsSampleOrFull <- match.arg(finalSelectionOfMetabsSampleOrFull)

  # ---- resolve cmpds: "default" / NULL / custom -----------------------------
  # Special-cased (not run through the generic .resolveDefaultOrNull helper)
  # because "default" here needs to reach OUTSIDE this function's own
  # arguments: if the caller didn't pass `defaultCmpds` explicitly, we look
  # for an object literally named `result2` in the environment that CALLED
  # customizeInput2LasagnaPlot(), and use its $final_variables_cmpds. This is
  # what lets the user write just cmpds = "default" with nothing else, as
  # long as their usual `result2` object is sitting in scope (exactly as it
  # is in your normal workflow) -- no need to type
  # defaultCmpds = result2$final_variables_cmpds every time.
  allMetabsInWsmat <- rownames(as.matrix(wSmat))  # NULL/as-is fallback only

  if (is.character(cmpds) && length(cmpds) == 1 && identical(tolower(cmpds), "default")) {

    resolvedCmpds <- defaultCmpds  # explicit override, if the caller gave one

    if (is.null(resolvedCmpds)) {
      callerEnv <- parent.frame()
      if (exists("result2", envir = callerEnv, inherits = TRUE)) {
        result2Obj <- get("result2", envir = callerEnv, inherits = TRUE)
        resolvedCmpds <- result2Obj$final_variables_cmpds
      }
    }

    if (is.null(resolvedCmpds)) {
      stop(
        "cmpds = \"default\" was requested, but no compound set could be ",
        "found: neither was `defaultCmpds` supplied, nor was an object ",
        "named `result2` (with a $final_variables_cmpds element) found in ",
        "the calling environment. Either make sure `result2` is loaded ",
        "before calling this function, or pass defaultCmpds / a concrete ",
        "cmpds vector explicitly.",
        call. = FALSE
      )
    }
    cmpds <- resolvedCmpds

  } else if (is.null(cmpds)) {
    warning(
      "'cmpds' = NULL: no filtering is being applied on this axis; ALL ",
      "metabolites present in wSmat (potentially thousands) will be used ",
      "as-is. Pass \"default\" instead to use the curated compound set ",
      "(result2$final_variables_cmpds) automatically and silently.",
      call. = FALSE
    )
    cmpds <- allMetabsInWsmat
  }
  # else: cmpds was already a concrete custom value -> used as provided

  zoomInMetabs <- .resolveDefaultOrNull(
    zoomInMetabs, defaultValue = character(0), label = "zoomInMetabs"
  )

  if (!useExactlyProvidedMatrix) {
    thresh <- .resolveDefaultOrNull(
      thresh, defaultValue = DEFAULT_THRESH, label = "thresh", asIsValue = NULL
    )
    bactList <- .resolveDefaultOrNull(
      bactList, defaultValue = NULL, label = "bactList"
    )

    if (is.null(bactList) && is.null(thresh))
      stop("Both 'thresh' and 'bactList' resolved to NULL: no bacteria ",
           "would be selected. Leave at least one as \"default\" (or ",
           "supply a concrete value), or set useExactlyProvidedMatrix = TRUE.")
  }

  if (!is.null(sample_size)) {
    if (!is.numeric(sample_size) || sample_size < 1)
      stop("'sample_size' must be a positive integer.")
    sample_size <- as.integer(sample_size)
    finalSelectionOfBactSampleOrFull   <- "sample"
    finalSelectionOfMetabsSampleOrFull <- "sample"
  }

  # ---- merge metabolite sets and transpose ----------------------------------
  cmpds    <- union(cmpds, zoomInMetabs)
  inputMat <- t(as.matrix(wSmat))   # rows = "<bact_id>_suffix", cols = metabolites

  missing_cmpds <- setdiff(cmpds, colnames(inputMat))
  if (length(missing_cmpds) > 0) {
    warning("Metabolites absent from wSmat and dropped: ",
            paste(missing_cmpds, collapse = ", "))
    cmpds <- intersect(cmpds, colnames(inputMat))
  }
  if (length(cmpds) < 4)
    stop("Fewer than 4 valid metabolites remain.")

  # ==========================================================================
  # SHARED HELPER — build the 7 bacterial sub-group category vectors
  # (xtrs, shared, case-specific, ref-specific) from deconvoluteRes.
  #
  # restrictTo: optional character vector of bacteria IDs (no suffix) to keep.
  #   - Modes B/C pass finalBactList (the thresh/bactList selection).
  #   - Mode A passes NULL -> no restriction; every bacterium known to
  #     deconvoluteRes gets categorized, and the result is intersected
  #     against wSmat's rows afterward (categories never gate row inclusion
  #     in Mode A; they only drive the COLOR of whichever rows wSmat has).
  # ==========================================================================
  .buildBactCategories <- function(deconvoluteRes, restrictTo = NULL) {
    hat_shrd  <- deconvoluteRes$shrd
    hat_spcfc <- deconvoluteRes$case.spcfc
    hat_xtrs  <- deconvoluteRes$xtrs
    ref_shrd  <- deconvoluteRes$shrd
    ref_spcfc <- deconvoluteRes$ref.spcfc

    .keep <- function(x) {
      if (is.null(restrictTo)) x else x[x %in% restrictTo]
    }
    .sfx <- function(x, sfx) if (length(x) == 0) character(0) else paste0(x, "_", sfx)

    list(
      hatString_shrd    = .sfx(.keep(hat_shrd),                  "hat"),
      hatString_spcfc   = .sfx(.keep(hat_spcfc),                 "hat"),
      hatString_xtrs    = .sfx(.keep(hat_xtrs),                  "hat"),
      startString_shrd  = .sfx(.keep(deconvoluteRes$shrd),       "start"),
      startString_spcfc = .sfx(.keep(deconvoluteRes$case.spcfc), "start"),
      refString_shrd    = .sfx(.keep(ref_shrd),                  "ref"),
      refString_spcfc   = .sfx(.keep(ref_spcfc),                 "ref")
    )
  }

  # ==========================================================================
  # MODE A — return the matrix exactly as provided
  # ==========================================================================
  if (useExactlyProvidedMatrix) {
    cat("customizeInput2LasagnaPlot: using exactly provided matrix.\n")
    cat("  Dimensions: ", nrow(inputMat), "bacteria x",
        length(cmpds), "metabolites\n")

    inputData <- inputMat[, cmpds, drop = FALSE]
    attr(inputData, "suggested_nClBact") <- .suggest_k(nrow(inputData))
    attr(inputData, "suggested_nClCPDS") <- .suggest_k(ncol(inputData))

    if (!is.null(deconvoluteRes)) {
      # Build categories from the FULL deconvolution result (no thresh/bactList
      # filtering — Mode A never filters rows), then keep only entries that
      # are actually present as rownames of the curated matrix. This is what
      # restores the orange/olive/blue/navy/light-green/violet color code on
      # whatever subset of bacteria the curated wSmat happens to contain.
      rawCategories <- .buildBactCategories(deconvoluteRes, restrictTo = NULL)
      finalSelectionOfBactCategories <- lapply(
        rawCategories, intersect, rownames(inputData)
      )

      cat("  Bacterial categories derived from deconvoluteRes, ",
          "restricted to curated matrix rows:\n")
      print(sapply(finalSelectionOfBactCategories, length))

      # ------------------------------------------------------------------
      # CONSISTENCY CHECK: every bacterium actually present in the curated
      # matrix should be classified into exactly one category for each
      # suffix it carries. A bacterium that is present but uncategorized
      # usually means deconvoluteRes is stale, mismatched (e.g. the wrong
      # patient/sample's deconvoluteRes was passed), or genuinely missing
      # that bacterium's classification upstream.
      #
      # Per-suffix membership rules (NOT symmetric across suffixes):
      #   _hat   row -> must be in hatString_shrd | hatString_spcfc | hatString_xtrs
      #   _ref   row -> must be in refString_shrd | refString_spcfc
      #   _start row -> must be in startString_shrd | startString_spcfc
      #                 OR be an "xtrs" bacterium (hatString_xtrs): extras
      #                 are allowed a start row with no separate start
      #                 category, since by definition they start at zero
      #                 and are already explained by the hat-side xtrs tag.
      # ------------------------------------------------------------------
      .bare_of <- function(x) sub("_[^_]+$", "", x)
      .sfx_of  <- function(x) sub(".*_",      "", x)

      all_rows  <- rownames(inputData)
      bare_ids  <- .bare_of(all_rows)
      sfx_ids   <- .sfx_of(all_rows)

      xtrs_bare <- .bare_of(finalSelectionOfBactCategories$hatString_xtrs)

      hat_ok   <- union(.bare_of(finalSelectionOfBactCategories$hatString_shrd),
                        union(.bare_of(finalSelectionOfBactCategories$hatString_spcfc),
                              xtrs_bare))
      ref_ok   <- union(.bare_of(finalSelectionOfBactCategories$refString_shrd),
                        .bare_of(finalSelectionOfBactCategories$refString_spcfc))
      start_ok <- union(.bare_of(finalSelectionOfBactCategories$startString_shrd),
                        union(.bare_of(finalSelectionOfBactCategories$startString_spcfc),
                              xtrs_bare))

      uncategorized <- character(0)
      if (any(sfx_ids == "hat"))
        uncategorized <- c(uncategorized,
                           all_rows[sfx_ids == "hat" & !(bare_ids %in% hat_ok)])
      if (any(sfx_ids == "ref"))
        uncategorized <- c(uncategorized,
                           all_rows[sfx_ids == "ref" & !(bare_ids %in% ref_ok)])
      if (any(sfx_ids == "start"))
        uncategorized <- c(uncategorized,
                           all_rows[sfx_ids == "start" & !(bare_ids %in% start_ok)])

      if (length(uncategorized) > 0) {
        warning(
          "customizeInput2LasagnaPlot: ", length(uncategorized), " row(s) ",
          "are present in the curated matrix but NOT classified into any ",
          "of the four categories (shared / case-specific / extras / ",
          "reference-specific) by the supplied deconvoluteRes. A bacterium ",
          "present in the data must have a category assigned; an ",
          "uncategorized bacterium usually signals a mismatched or stale ",
          "deconvoluteRes (e.g. the wrong sample's deconvoluteRes was ",
          "passed). These rows will render with BLACK labels in drawLasagna ",
          "even though they are real data, not padding:\n  ",
          paste(sort(uncategorized), collapse = ", "),
          call. = FALSE
        )
      }
    } else {
      message("customizeInput2LasagnaPlot: deconvoluteRes not supplied in ",
              "Mode A -> bacterial categories cannot be derived; ",
              "finalSelectionOfBactCategories = list() (all row labels black).")
      finalSelectionOfBactCategories <- list()
    }

    return(list(inputData                      = inputData,
                finalSelectionOfBactCategories = finalSelectionOfBactCategories))
  }

  # ==========================================================================
  # MODES B / C — filter via deconvoluteRes
  # ==========================================================================
  cat("customizeInput2LasagnaPlot: applying standard filtering.\n")

  if (is.null(deconvoluteRes))
    stop("'deconvoluteRes' must be provided when useExactlyProvidedMatrix = FALSE.")

  wHat   <- setNames(as.vector(deconvoluteRes$wHat), names(deconvoluteRes$wHat))
  wstart <- deconvoluteRes$wStart
  hat_xtrs <- deconvoluteRes$xtrs

  # extend wStart to include hat_xtrs (which have zero start weight)
  if (!is.null(hat_xtrs) && length(hat_xtrs) > 0) {
    wstart.updated <- c(as.vector(wstart), rep(0, length(hat_xtrs)))
    names(wstart.updated) <- c(names(wstart), hat_xtrs)
  } else {
    wstart.updated <- setNames(as.vector(wstart), names(wstart))
  }

  # ---- build bacteria list from threshold and/or bactList ------------------
  thresh_selected <- if (!is.null(thresh)) {
    cat("  Threshold |wHat - wStart| >=", thresh, "\n")
    common <- intersect(names(wHat), names(wstart.updated))
    names(wHat)[names(wHat) %in% common &
                  abs(wHat[common] - wstart.updated[common]) >= thresh]
  } else {
    character(0)
  }

  finalBactList <- union(thresh_selected, bactList)
  if (length(finalBactList) == 0)
    stop("No bacteria selected. Lower 'thresh' or supply 'bactList'.")

  # ---- build sub-group categories restricted to finalBactList --------------
  finalSelectionOfBactCategories <- .buildBactCategories(
    deconvoluteRes, restrictTo = finalBactList
  )

  .sfx <- function(x, sfx) if (length(x) == 0) character(0) else paste0(x, "_", sfx)

  # ---- restrict to rows actually present in wSmat --------------------------
  finalSelection <- intersect(
    unlist(finalSelectionOfBactCategories, use.names = FALSE),
    rownames(inputMat)
  )

  if (length(finalSelection) == 0)
    stop("No selected bacteria found in wSmat rownames. ",
         "Verify that rownames use '<id>_hat / _start / _ref' convention.")

  cat("  Selected bacteria (", length(finalSelection), " rows):",
      paste(sort(finalSelection), collapse = " "), "\n")

  inputData <- inputMat[finalSelection, cmpds, drop = FALSE]
  cat("  Dimensions after filtering: bacteria =", nrow(inputData),
      " metabolites =", ncol(inputData), "\n")

  # ---- MODE C: sub-sampling — bacteria -------------------------------------
  if (finalSelectionOfBactSampleOrFull == "sample" && !is.null(sample_size)) {
    n_bact <- nrow(inputData)
    if (sample_size < n_bact) {
      forced_rn  <- c(.sfx(bactList, "hat"), .sfx(bactList, "start"),
                      .sfx(bactList, "ref"))
      forced_idx <- which(rownames(inputData) %in% forced_rn)
      remaining  <- setdiff(seq_len(n_bact), forced_idx)
      extra_n    <- max(0L, sample_size - length(forced_idx))
      sampled    <- sort(c(forced_idx,
                           sample(remaining, min(extra_n, length(remaining)))))
      inputData  <- inputData[sampled, , drop = FALSE]
      cat("  After bacteria sampling — rows:", nrow(inputData), "\n")
    } else {
      message("sample_size (", sample_size, ") >= bacteria count (",
              n_bact, "); no sub-sampling.")
    }
  }

  # ---- MODE C: sub-sampling — metabolites ----------------------------------
  if (finalSelectionOfMetabsSampleOrFull == "sample" && !is.null(sample_size)) {
    n_metab <- ncol(inputData)
    if (sample_size < n_metab) {
      forced_col  <- which(colnames(inputData) %in% zoomInMetabs)
      remaining   <- setdiff(seq_len(n_metab), forced_col)
      extra_n     <- max(0L, sample_size - length(forced_col))
      sampled_col <- sort(c(forced_col,
                            sample(remaining, min(extra_n, length(remaining)))))
      inputData   <- inputData[, sampled_col, drop = FALSE]
      cat("  After metabolite sampling — cols:", ncol(inputData), "\n")
    } else {
      message("sample_size (", sample_size, ") >= metabolite count (",
              n_metab, "); no sub-sampling.")
    }
  }

  attr(inputData, "suggested_nClBact") <- .suggest_k(nrow(inputData))
  attr(inputData, "suggested_nClCPDS") <- .suggest_k(ncol(inputData))
  cat("  Suggested nClBact:", attr(inputData, "suggested_nClBact"),
      " nClCPDS:", attr(inputData, "suggested_nClCPDS"), "\n")

  return(list(inputData                      = inputData,
              finalSelectionOfBactCategories = finalSelectionOfBactCategories))
}
