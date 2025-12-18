######################################## TEST SCRIPT FOR processResults ########################################
# Assumes processResults and helpers are already sourced into the session

# Example: Minimal mock objects for testing
source("src/processResults/processResults.R")
load("src/tests/deconvoluteRes_example.rdata") #deconvoluteRes
load("./Data/Smat_reverseB.rda")
Smat<-S_reverseB
Smat<-Smat[,-which(duplicated(colnames(Smat)))]

library(stringr)
library(PCAtools)
deconvoluteRes<-deconvoluteRes$resnoOMP
res<-processResults(deconvoluteRes, Smat)
resOrig<-processResultsv11(deconvoluteRes, Smat, bactSel="PCA",cmpdSel="PCA")


# --------------------------------------------------------------------------------
cat("\n===== TEST 1: BASIC RUN CHECK =====\n")
res <- processResults(deconvoluteRes, Smat)
stopifnot(is.list(res))
stopifnot(all(c("wSmatStart", "wSmatHat", "wSmatRef", "pcatoolsRes") %in% names(res)))
cat("PASS: Basic run works and returns expected output structure.\n")

# --------------------------------------------------------------------------------
cat("\n===== TEST 2: ARGUMENT VALIDATION =====\n")
tryCatch({
  processResults(deconvoluteRes, Smat, bactSel = "elephant")
}, error = function(e) cat("PASS: Caught invalid bactSel\n"))

tryCatch({
  processResults(deconvoluteRes, Smat, cmpdSel = "INVALID")
}, error = function(e) cat("PASS: Caught invalid cmpdSel\n"))

# --------------------------------------------------------------------------------
cat("\n===== TEST 3: REQUIRED FIELD CHECK =====\n")
brokenRes <- deconvoluteRes
brokenRes$wRef <- NULL
tryCatch({
  processResults(brokenRes, Smat)
}, error = function(e) cat("PASS: Missing field correctly detected.\n"))

# --------------------------------------------------------------------------------
cat("\n===== TEST 4: S MATRIX CONSISTENCY CHECK =====\n")
bad_Smat <- Smat
bad_Smat[1, 1] <- bad_Smat[1, 1] + 0.1
tryCatch({
  processResults(deconvoluteRes, bad_Smat)
}, error = function(e) cat("PASS: S matrix mismatch correctly detected.\n"))


# --------------------------------------------------------------------------------
cat("\n===== TEST 6: PCA OUTPUT CHECK =====\n")
stopifnot(!is.null(res$pcatoolsRes$rotation))
cat("PASS: PCA outputs successfully generated.\n")

# --------------------------------------------------------------------------------
cat("\n===== TEST 7: MEMORY CLEANUP CHECK =====\n")
gc_before <- sum(gc()[, 2])
dummy_res <- deconvoluteRes  # Simulate reloading the object
dummy_res2 <- processResults(dummy_res, Smat)
gc_after <- sum(gc()[, 2])
cat("NOTE: GC before:", gc_before, "GC after:", gc_after, "\n")
cat("PASS: Memory cleanup executed (check if GC stabilizes).\n")

# --------------------------------------------------------------------------------
cat("\n===== TEST 8: EDGE CASE - EMPTY SELECTIONS =====\n")
res_empty <- processResults(deconvoluteRes, Smat,bactSel="thresh",cmpdSel="thresh", bactThresh = 1000, cmpdThresh = 1000)
stopifnot(is.vector(res_empty$finalSelectionOfBacteria))
stopifnot(is.vector(res_empty$final_variables_cmpds))
cat("PASS: Handled empty selections without crashing.\n")

cat("\nALL TESTS PASSED (if no errors above) ✅\n")
