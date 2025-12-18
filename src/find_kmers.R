#usage
#res_quadruplet<-find_kmers(my01xtrs, k = 4, min_prop = 0.05)
#res_quadruplet[["1278306_316435_596315_UP000307517"]]$individuals
#names(res_quadruplet[["1278306_316435_596315_UP000307517"]]$individuals)


find_kmers <- function(mat, k = 3, min_prop = 0.25) {
# mat: presence/absence matrix (bact × indiv)
# k: size of the k-mer
# min_prop: required proportion of individuals
bacteria <- rownames(mat)
n_indiv <- ncol(mat)
min_count <- ceiling(min_prop * n_indiv)
# generate all combinations of size k
combos <- combn(bacteria, k, simplify = FALSE)
results <- list()
for (combo in combos) {
# count individuals where all k bacteria are present
match_idx <- which(colSums(mat[combo, , drop = FALSE]) == k)
if (length(match_idx) >= min_count) {
id <- paste(combo, collapse = "_")
results[[id]] <- list(
bacteria = combo,
individuals = match_idx,
count = length(match_idx),
proportion = length(match_idx) / n_indiv
)
}
}
return(results)
}
