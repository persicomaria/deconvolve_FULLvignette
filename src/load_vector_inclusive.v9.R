# =============================================================================
# load_vector_inclusive.R
# =============================================================================
#
# PURPOSE
# -------
# Load a named slot (var_name, e.g. "what", "wref", "wstart") from a set of
# deconvolution result .rda files, one file per heaX_patY individual pair.
# Returns a named list of vectors, one entry per successfully loaded pair.
#
# KEY DESIGN DECISION — indiStringPairs is a USER-SIDE PARAMETER
# --------------------------------------------------------------
# Previous versions hard-coded the 32 canonical heaX_patY pairs inside the
# function. This made it difficult to reuse the loader for different analyses
# (e.g. a single-individual trajectory, a subset cohort, or a full Cartesian
# expansion). The new design externalises indiStringPairs completely: the user
# builds the vector of pair strings before calling the function, using whatever
# logic fits the analysis. The function is then a pure loader with no embedded
# cohort assumptions.
#
# CARTESIAN PRODUCT PAIRS — what this means and how to build them
# ---------------------------------------------------------------
# A "Cartesian product" of two sets A and B is the set of ALL ordered pairs
# (a, b) with a ∈ A and b ∈ B. Here A = {hea1, hea2, …} and B = {pat1, …}.
# The canonical 32 pairs are a *subset* of this product (one pat per hea).
# For trajectory analyses you often need the full product — e.g. every
# attractor (heaX) evaluated against every patient (patY):
#
#   hea_set <- paste0("hea", 1:32)
#   pat_set <- paste0("pat", 1:22)
#   indiStringPairs <- as.vector(outer(hea_set, pat_set, paste, sep = "_"))
#   # → 32 × 22 = 704 pairs: "hea1_pat1", "hea1_pat2", …, "hea32_pat22"
#
# For a single individual (hea27) against all patients:
#   indiStringPairs <- paste0("hea27_pat", 1:22)
#
# For a custom subset (as in the original expand.grid approach):
#   set1 <- c("hea11", "hea31", "hea19")
#   set2 <- c("pat19", "pat7",  "pat2" )
#   grid <- expand.grid(hea = set1, pat = set2, stringsAsFactors = FALSE)
#   indiStringPairs <- paste(grid$hea, grid$pat, sep = "_")
#
# FILE NAMING
# -----------
# The function tries two known filename prefixes for each pair, in order:
#   1. dcvltn_WvecRescaled_Smat18Sept2025_<pair>.rda      (wref / wstart)
#   2. proc_res_WvecRescaled_ReverseB_smat18Sept2025_<pair>.rda  (what)
# The first existing file wins. If neither exists the pair is skipped with a
# message. Add further prefixes to FILE_PREFIXES if the naming convention
# changes in future runs.
#
# CACHE
# -----
# Pass cache_name = "<object_name>" (a string) to enable session-level caching.
# On first call the pairs are loaded from disk and the result is returned.
# On subsequent calls within the same R session, if the named object already
# exists in the calling environment and contains all requested pairs as
# names/colnames, the function returns it immediately with no disk I/O.
# If the cached object is incomplete it falls through to a full recompute.
#
# USAGE EXAMPLES (see bottom of file)
# =============================================================================

load_vector_inclusive <- function(var_name,
                                  indiStringPairs,
                                  cache_name = NULL,
                                  BASE_DIR) {

  # ── Normalise var_name: map user-facing lowercase to actual camelCase slots ──
  # names(result) inside the .rda files use camelCase: wRef, wHat, wStart, etc.
  SLOT_NAME_MAP <- c(
    wref   = "wRef",
    what   = "wHat",
    wstart = "wStart",
    dref   = "dRef",
    dhat   = "dHat",
    dstart = "dStart"
  )
  actual_slot <- if (var_name %in% names(SLOT_NAME_MAP)) {
    SLOT_NAME_MAP[[var_name]]
  } else {
    var_name   # pass through as-is if already camelCase or unknown
  }
  message(sprintf("load_vector_inclusive: looking for slot '%s' (requested: '%s').",
                  actual_slot, var_name))

  # Filename prefixes tried in order for every pair; first hit wins.
  FILE_PREFIXES <- c(
    "dcvltn_WvecRescaled_Smat18Sept2025_",
    "proc_res_WvecRescaled_ReverseB_smat18Sept2025_"
  )

  # ── Validate indiStringPairs ─────────────────────────────────────────────────
  if (missing(indiStringPairs) || !is.character(indiStringPairs) || length(indiStringPairs) == 0L)
    stop("load_vector_inclusive: `indiStringPairs` must be a non-empty character vector of heaX_patY strings.")

  # ── File-finder: first existing path among all known prefixes, or NA ─────────
  find_file_for_pair <- function(pair) {
    for (pfx in FILE_PREFIXES) {
      p <- file.path(BASE_DIR, paste0(pfx, pair, ".rda"))
      if (file.exists(p)) return(p)
    }
    NA_character_
  }

  # ── Loader: character vector of pairs → named list of var_name slots ─────────
  # Mirrors the working manual loop exactly:
  #   fpath is extracted as a plain scalar string (not a named vector)
  #   load() dumps `result` into a dedicated tmp_env with parent = baseenv()
  load_pairs <- function(pairs) {
    lst <- lapply(pairs, function(ele) {
      # find_file_for_pair returns a plain scalar string from file.path()
      fpath <- find_file_for_pair(ele)
      if (is.na(fpath)) {
        message(sprintf("load_vector_inclusive: no file found for pair  →  %s", ele))
        return(NULL)
      }
      tmp_env <- new.env(parent = baseenv())
      load(file = as.character(fpath), envir = tmp_env)   # as.character() guarantees plain scalar
      if (!exists("result", envir = tmp_env, inherits = FALSE)) {
        warning(sprintf(
          "load_vector_inclusive: 'result' not found after load() for %s\n  objects present: %s",
          ele, paste(ls(tmp_env), collapse = ", ")),
          call. = FALSE)
        return(NULL)
      }
      slot_val <- tmp_env$result[[actual_slot]]
      if (is.null(slot_val))
        warning(sprintf(
          "load_vector_inclusive: result[[\"%s\"]] is NULL for %s — dropped.",
          actual_slot, ele),
          call. = FALSE)
      slot_val
    })
    names(lst) <- pairs
    Filter(Negate(is.null), lst)
  }

  # ── Cache check ──────────────────────────────────────────────────────────────
  # Valid cache = exists in calling env + list/matrix/df + all requested pairs
  # already present as names / colnames.
  if (!is.null(cache_name)) {

    cache_exists <- exists(cache_name, envir = parent.frame(), inherits = FALSE)
    cache_obj    <- if (cache_exists)
      get(cache_name, envir = parent.frame(), inherits = FALSE) else NULL

    cache_sample_names <- if (is.list(cache_obj) && !is.data.frame(cache_obj)) {
      names(cache_obj)
    } else if (is.matrix(cache_obj) || is.data.frame(cache_obj)) {
      colnames(cache_obj)
    } else NULL

    cache_valid <- cache_exists &&
                   !is.null(cache_sample_names) &&
                   all(indiStringPairs %in% cache_sample_names)

    if (cache_valid) {
      message(sprintf(
        "load_vector_inclusive: '%s' found in environment (%d entries) — all %d requested pairs present. Skipping I/O.",
        cache_name, length(cache_sample_names), length(indiStringPairs)))
      return(cache_obj)

    } else if (cache_exists && !cache_valid) {
      missing_pairs <- setdiff(indiStringPairs, cache_sample_names)
      message(sprintf(
        "load_vector_inclusive: '%s' exists but is missing %d requested pair(s) (e.g. %s). Recomputing.",
        cache_name, length(missing_pairs),
        paste(head(missing_pairs, 3), collapse = ", ")))
      # fall through to full load
    }
    # object not yet in env → fall through silently
  }

  # ── Full load ────────────────────────────────────────────────────────────────
  message(sprintf(
    "load_vector_inclusive: loading '%s' for %d pair(s).",
    var_name, length(indiStringPairs)))

  load_pairs(indiStringPairs)
}


# =============================================================================
# USAGE EXAMPLES
# =============================================================================
#
# ── 1. Canonical 32 pairs (the original hard-coded set) ──────────────────────
#
#   indiStringPairs_canonical <- c(
#     "hea1_pat17", "hea2_pat1", "hea3_pat9", ... , "hea32_pat8"
#   )
#   what_list <- load_vector_inclusive("what", indiStringPairs_canonical)
#
# ── 2. Single individual hea27 against all 22 patients ───────────────────────
#
#   indiStringPairs_hea27 <- paste0("hea27_pat", 1:22)
#   wref_list <- load_vector_inclusive("wref", indiStringPairs_hea27)
#
# ── 3. Full Cartesian product: every heaX paired with every patY ─────────────
#
#   hea_set <- paste0("hea", 1:32)
#   pat_set <- paste0("pat", 1:22)
#   indiStringPairs_full <- as.vector(outer(hea_set, pat_set, paste, sep = "_"))
#   # 32 × 22 = 704 pairs
#   wref_list <- load_vector_inclusive("wref", indiStringPairs_full)
#
# ── 4. Custom subset via expand.grid ─────────────────────────────────────────
#
#   set1 <- c("hea11", "hea31", "hea19", "hea4",  "hea14")
#   set2 <- c("pat19", "pat7",  "pat2",  "pat6",  "pat15")
#   grid <- expand.grid(hea = set1, pat = set2, stringsAsFactors = FALSE)
#   indiStringPairs_custom <- paste(grid$hea, grid$pat, sep = "_")
#   what_list <- load_vector_inclusive("what", indiStringPairs_custom)
#
# ── 5. Pat-indexed attractors for trajectory visualisation ───────────────────
#    (all heaX_patY pairs where patY ∈ names(PEMB_singleIndi))
#
#   pat_set  <- names(PEMB_singleIndi)          # e.g. "pat1" … "pat22"
#   hea_set  <- paste0("hea", 1:32)
#   indiStringPairs_traj <- as.vector(outer(hea_set, pat_set, paste, sep = "_"))
#   wref_list <- load_vector_inclusive("wref", indiStringPairs_traj,
#                                      cache_name = "wref_list")
#
# ── 6. Cache-aware call (Rmd-safe, no disk I/O on warm cache) ────────────────
#
#   wref_list <- load_vector_inclusive("wref", indiStringPairs_canonical,
#                                      cache_name = "wref_list")
#   # second call in same session returns instantly:
#   wref_list <- load_vector_inclusive("wref", indiStringPairs_canonical,
#                                      cache_name = "wref_list")
