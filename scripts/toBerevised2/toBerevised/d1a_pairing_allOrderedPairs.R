# input colnames(WvectorsCollectorDFh_rescaled),colnames(WvectorsCollectorDFcrc_rescaled)
# output result_vector (vector of pairs of individuals belonging to the choosen cohort dataset)
# example of output  c("hea1_pat19","hea2_pat11","hea3_pat6","hea4_pat5","hea5_pat19","hea6_pat1")

# Define the sets
set1 <- colnames(WvectorsCollectorDFh_rescaled)#hea.ss#c("hea11", "hea31", "hea19", "hea4", "hea14")
set2 <- colnames(WvectorsCollectorDFcrc_rescaled)#pat.ss#c("pat19", "pat7", "pat2", "pat6", "pat15")

# Create all ordered pairs
all_pairs <- expand.grid(a = c(set1, set2), b = c(set1, set2), stringsAsFactors = FALSE)
dim(all_pairs)
# Filter pairs: keep if elements are the same OR if one from set1 and one from set2
filtered_pairs <- all_pairs[
  (all_pairs$a == all_pairs$b) |
    (all_pairs$a %in% set1 & all_pairs$b %in% set2) |
    (all_pairs$a %in% set2 & all_pairs$b %in% set1),
]
dim(filtered_pairs)
# Format as "element1_element2"
result_vector <- paste(filtered_pairs$a, filtered_pairs$b, sep = "_")
save(result_vector,file="result_vector_1462IndiPairs.rda")
save(result_vector,file="./RR/result_vector_IndiStringPairs.rda")

# View result
idx.sample<-sample(1:length(result_vector),10,replace = F)
toy_result_vector<-result_vector[idx.sample]
print(toy_result_vector)
 
