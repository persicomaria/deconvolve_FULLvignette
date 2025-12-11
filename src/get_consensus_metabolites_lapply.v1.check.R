# more compact version
# maybe you should have this:

cooc_df <- data.frame(
  taxa1 = c("596315", "562982"),
  taxa2 = c("562982", "1278306"),
  score = c(9, 8),
  sample_list = c("hea32_pat8,hea3_pat8,hea32_pat11",
                  "hea2_pat18,hea13_pat18,hea3_pat11"),
  stringsAsFactors = FALSE
)

#cooc_df
#taxa1   taxa2 score                       sample_list
#1 596315  562982     9  hea32_pat8,hea3_pat8,hea32_pat11
#2 562982 1278306     8 hea2_pat18,hea13_pat18,hea3_pat11

selected_hashes<-listOfHash_bact_patterns[c("hea27_pat8","hea32_pat11","hea32_pat8")]

library(hash)

#sample_list = c("hea32_pat8,hea3_pat8,hea32_pat11",
#                "hea2_pat18,hea13_pat18,hea3_pat11"),



get_consensus_metabolites_lapply <- function(cooc_df, all_hashes, method = c("intersect", "union")) {
  method <- match.arg(method)

  # Apply over each row of cooc_df
  result <- lapply(seq_len(nrow(cooc_df)), function(i) {
    taxa1 <- cooc_df$taxa1[i]
    taxa2 <- cooc_df$taxa2[i]
    sample_ids <- unlist(strsplit(cooc_df$sample_list[i], ","))

    # Extract metabolites for both taxa across selected samples
    metabolites_list <- unlist(
      lapply(sample_ids, function(samp) {
        if (!samp %in% names(all_hashes)) return(NULL)
        h <- all_hashes[[samp]]
        c(
          if (taxa1 %in% keys(h)) h[[taxa1]] else NULL,
          if (taxa2 %in% keys(h)) h[[taxa2]] else NULL
        )
      }),
      recursive = FALSE
    )

    # Compute consensus or return NULL
    if (length(metabolites_list) == 0) return(NULL)
    if (method == "intersect") Reduce(intersect, metabolites_list) else unique(unlist(metabolites_list))
  })

  # Name the list elements with taxa pairs
  names(result) <- paste(cooc_df$taxa1, cooc_df$taxa2, sep = "_")

  return(result)
}
