# previous steps
# define the cooc_df

cooc_df <- data.frame(
  taxa1 = c("596315", "562982"),
  taxa2 = c("1042402", "1122984"),
  score = c(9, 8),
  sample_list = I(list(
    c("hea1_pat17","hea9_pat1","hea14_pat1","hea25_pat1","hea32_pat8"),
    c("hea1_pat17","hea6_pat1","hea11_pat18","hea17_pat1","hea28_pat8","hea27_pat8")
  )),
  stringsAsFactors = FALSE
)

# usage
# from the chat with chatgpt:
#cooc_df$sample_list <- lapply(raw_samples, function(x) {
#  strsplit(gsub("\\s+", "", x), ",")[[1]]
#})
#selected_hashes <- cooc_df$sample_list
# my real data:
selected_hashes <- listOfHash_bact_patterns[ cooc_df$sample_list[[1]] ]

consensus_result <- get_consensus_metabolites_lapply2(
  cooc_df[1, , drop = FALSE],   # first row only
  selected_hashes,
  method = "union"
)
#$`596315_1042402`
#[1] "C00014" "C00021" "C00025" "C00027" "C00031" "C00033" "C00073" "C00091" "C00138"
#[10] "C00342" "C00390" "C00620" "C00672" "C05198" "C00051" "C00124" "C00140" "C00162"
#[19] "C00221" "C00270" "C01132" "C00018" "C00095" "C00144" "C00641" "C14818" "C00074"
#[28] "C00055" "C00229" "C00283"

# read this
#https://chatgpt.com/c/69186cd2-0b50-832e-af72-8d47b5850ac4


get_consensus_metabolites_lapply2 <- function(cooc_df, all_hashes, method = c("intersect", "union")) {
  method <- match.arg(method)

  result <- lapply(seq_len(nrow(cooc_df)), function(i) {
    taxa1 <- cooc_df$taxa1[i]
    taxa2 <- cooc_df$taxa2[i]

    # sample_list is already a vector
    sample_ids <- cooc_df$sample_list[[i]]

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
