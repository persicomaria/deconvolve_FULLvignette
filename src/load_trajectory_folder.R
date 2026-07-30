## ============================================================================
##  load_trajectory_folder()
##
##  Load every per-trajectory raw file in `folder` matching the expected
##  naming convention ("relAbu_distanceSummary_allPairs_*.csv/tsv/txt"),
##  normalise column names/casing, tag each row with its trajectory id
##  (derived from the filename), and row-bind everything into one
##  data.table.
##
##  Falls back to loading every CSV/TSV/TXT file in the folder (with a
##  warning) if no file matches the expected naming pattern, so that the
##  column-presence check below can still skip anything malformed.
## ============================================================================
library(data.table)
library(stringr)

load_trajectory_folder <- function(folder,
                                    expected_cols = c(
                                      "bacteria", "subgroup", "wRef", "wStart", "wHat",
                                      "distance_what_wstart", "distance_what_wref",
                                      "distance_wref_wstart"
                                    )) {

  files <- list.files(folder,
                       pattern    = "relAbu_distanceSummary_allPairs_.*\\.(csv|tsv|txt)$",
                       full.names = TRUE)
  if (length(files) == 0) {
    files <- list.files(folder, pattern = "\\.(csv|tsv|txt)$", full.names = TRUE)
    message("No 'relAbu_distanceSummary_allPairs_*' files found; loading all ",
            length(files), " CSV/TSV files in folder.")
  }
  if (length(files) == 0) stop("No files found in: ", folder)
  message("Found ", length(files), " trajectory file(s) in '", folder, "'")

  rbindlist(lapply(files, function(f) {
    raw_id      <- tools::file_path_sans_ext(basename(f))
    
    # Clean unwanted prefix/suffix patterns
    clean_id <- str_replace_all(raw_id, "^relAbu_distanceSummary_allPairs_", "") 
    clean_id <- str_replace_all(clean_id, '"', '')
    
    first_line   <- readLines(f, n = 1, warn = FALSE)
    first_fields <- str_trim(str_split(first_line, "\t|,")[[1]])
    skip_rows    <- if (grepl("^Snippet|^trajectory|^#", first_fields[1],
                              ignore.case = TRUE)) 1L else 0L
    has_header   <- first_fields[1] %in% c("bacteria", "Bacteria", "BACTERIA",
                                            "taxon", "Taxon", "TAXON")
    dt <- fread(f, sep = "auto", header = has_header, skip = skip_rows, fill = TRUE)
    if (!has_header) {
      n <- min(ncol(dt), length(expected_cols))
      setnames(dt, old = seq_len(n), new = expected_cols[seq_len(n)])
    }
    setnames(dt, names(dt), str_trim(names(dt)))
    cmap <- c(Bacteria = "bacteria", BACTERIA = "bacteria", Subgroup = "subgroup",
              SUBGROUP = "subgroup", WRef = "wRef", WREF = "wRef", wref = "wRef",
              WStart = "wStart", WSTART = "wStart", wstart = "wStart",
              WHat = "wHat", WHAT = "wHat", what = "wHat")
    for (nm in names(cmap)) if (nm %in% names(dt)) setnames(dt, nm, cmap[[nm]])
    missing_cols <- setdiff(c("bacteria", "subgroup", "wRef", "wStart", "wHat"), names(dt))
    if (length(missing_cols) > 0) {
      warning("Skipping '", basename(f), "': missing ", paste(missing_cols, collapse = ", "))
      return(NULL)
    }
    dt <- dt[nchar(str_trim(bacteria)) > 0 &
               !bacteria %in% c("bacteria", "Bacteria", "BACTERIA")]
    dt[, trajectory := clean_id]
    dt
  }), fill = TRUE)
}
