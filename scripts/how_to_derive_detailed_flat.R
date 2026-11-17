# Install/load KEGGREST
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
if (!requireNamespace("KEGGREST", quietly = TRUE))
  BiocManager::install("KEGGREST")

library(KEGGREST)

# Your module IDs
my_modules <- c("M00001", "M00002", "M00003", "M00004", "M00006", "M00007",
                "M00008", "M00015", "M00017", "M00019", "M00021", "M00027",
                "M00028", "M00029", "M00034", "M00035", "M00045", "M00050",
                "M00117", "M00142", "M00143", "M00144", "M00163", "M00165",
                "M00175", "M00345", "M00368", "M00528", "M00532", "M00609",
                "M00621")

# Split modules into chunks of max 10
chunks <- split(my_modules, ceiling(seq_along(my_modules)/10))

# Safe fetch function
fetch_modules_safe <- function(modules_chunk) {
  tryCatch({
    keggGet(paste0("md:", modules_chunk))
  }, error = function(e) {
    warning("KEGGREST failed for chunk: ", paste(modules_chunk, collapse = ", "))
    return(NULL)
  })
}

# Fetch all modules with 1 min pause between chunks
detailed <- lapply(chunks, function(chunk) {
  res <- fetch_modules_safe(chunk)
  Sys.sleep(60)  # 1-minute pause
  res
})

# Flatten list and remove NULLs
detailed_flat <- do.call(c, detailed)
detailed_flat <- detailed_flat[!sapply(detailed_flat, is.null)]

# Extract module info safely
df_annot <- data.frame(
  module_id = sapply(detailed_flat, function(x) if(!is.null(x$ENTRY)) x$ENTRY else NA),
  description = sapply(detailed_flat, function(x) if(!is.null(x$DEFINITION)) x$DEFINITION else NA),
  stringsAsFactors = FALSE
)

# Extract ORTHOLOGY (KO IDs)
df_annot$orthology <- sapply(detailed_flat, function(x) {
  if(!is.null(x$ORTHOLOGY)) paste(names(x$ORTHOLOGY), collapse = "; ") else NA
})

# Extract ORTHOLOGY names
df_annot$orthology_names <- sapply(detailed_flat, function(x) {
  if(!is.null(x$ORTHOLOGY)) paste(unname(x$ORTHOLOGY), collapse = "; ") else NA
})

# View results
head(df_annot)
