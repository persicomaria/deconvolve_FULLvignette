# Simulation study: deconvolution of ground-truth communities


- [Purpose](#purpose)
- [Workflow overview](#workflow-overview)
- [Inputs](#inputs)
- [Outputs](#outputs)
- [Methodological decisions](#methodological-decisions)
- [Analysis](#analysis)
  - [Packages and settings](#packages-and-settings)
  - [Step 1 — Simulation matrix and
    distances](#step-1--simulation-matrix-and-distances)
  - [Step 2 — Ground-truth
    communities](#step-2--ground-truth-communities)
  - [Step 3 — Dictionary scenarios](#step-3--dictionary-scenarios)
  - [Step 4 — Run the deconvolution](#step-4--run-the-deconvolution)
  - [Step 5 — Check the results](#step-5--check-the-results)
- [Output files](#output-files)
- [Session information](#session-information)

# Purpose

This document runs the **deconvolution of the ground-truth communities**
generated in `00_Ground_truth.qmd`. For every community, the metabolic
profile $\mathbf d_{\mathrm{ref}} = S\,\mathbf w_{\mathrm{ref}}$ is
computed and the deconvolution then estimates the composition
$\hat{\mathbf w}$ from $\mathbf d_{\mathrm{ref}}$ and $S$, under 12
*dictionary scenarios* that differ in which bacteria the algorithm may
use. The estimate is compared with the known composition in
`02_Tidy_results.qmd`.

The simulations call the same function, `deconvoluteCORE()` of
`src/deconvoluteCOREv2.R`, as the analysis of the CRC cohorts.

# Workflow overview

```mermaid
flowchart TD
    A["data/Smat_simulation.rda"] --> C["Normalized Euclidean<br>distance between taxa"]
    B["results/ground_truth_communities.csv<br>(00_Ground_truth.qmd)"] --> D["For each community:<br>12 dictionary scenarios"]
    C --> D
    D --> E["deconvoluteCORE()<br>CVXR + ECOS, no OMP"]
    A --> E
    E --> F["results/deconvolution_DISTRIBUTION_kK.rds<br>(12 files)"]
```

# Inputs

| Input | File / object | Description |
|----|----|----|
| Simulation matrix | `data/Smat_simulation.rda` (object `Smat`) | 1,296 compounds × 6,252 bacteria (KEGG organism codes), as in `00_Ground_truth.qmd` |
| Ground-truth communities | `results/ground_truth_communities.csv` | Output of `00_Ground_truth.qmd`: 100 communities for each of 6 richness levels $k$ and 2 abundance distributions |
| Deconvolution core | `src/deconvoluteCOREv2.R` | Constrained convex optimisation with `CVXR`; the core of the CRC analysis |
| Distance functions | `src/distanceSimulationUtils.R` | Normalized Euclidean distance, dictionary deletion sets, distance-based difficulty |
| Parameters | header of this document | `solver`, `distance_thresholds`, `n_cores`, `checkpoint_every`, `quick_test` |

# Outputs

| Output | Type | Description |
|----|----|----|
| `results/deconvolution_<distribution>_k<k>.rds` | 12 `.rds` files | One file per distribution and richness $k$ (`deconvolution_gammamix_k005.rds`, …). Each holds, for every community and scenario, the status of the run, errors, the estimated composition `wHat` (non-zero entries) and the difficulty descriptors. Read by `02_Tidy_results.qmd`. |
| `results/sessionInfo_01_Simulations.txt`, `results/readme_01_Simulations.txt` | text | R and CVXR versions; description of the files |

# Methodological decisions

- **Same core as the CRC analysis.** `deconvoluteCORE()`
  (`src/deconvoluteCOREv2.R`) is called with `ompCall = FALSE`,
  `solver = "ECOS"`, no feature weights and renormalisation to 100: it
  minimises
  $\lVert S_{\mathrm{adm}}\,\mathbf b - \mathbf d_{\mathrm{ref}}\rVert_F$
  subject to $\mathbf b \ge 0$ and $\sum b = 100$, where
  $S_{\mathrm{adm}}$ contains the admissible bacteria. Weights below
  `1e-5` are set to zero. No OMP pre-selection is used.
- **Dictionary scenarios.** Let $A$ be the set of active (true) taxa of
  a community. The algorithm may use all bacteria except those in the
  *deletion set*:

| Scenario | Deletion set | Admissible bacteria |
|----|----|----|
| `zero` | none | all 6,252 |
| `potentialIsEqActive` | all bacteria except $A$ | only the true taxa $A$ |
| `delSetIsEqActive` | $A$ | all but the true taxa |
| `distbasedDelSet010` … `distbasedDelSet090` | every bacterium at normalized Euclidean distance $\le t$ from any taxon of $A$ (the taxa of $A$ included), $t = 0.1, \dots, 0.9$ | all others |

- **Difficulty of a scenario.** For every true taxon, the distance to
  the nearest bacterium that stays in the dictionary is recorded
  (`MINS`); `SCORE` is the mean of these distances weighted by the true
  abundance. `SCORE = 0` means that a bacterium with an identical
  profile remains available; a larger score means that the true taxa
  have to be replaced by more different ones.
- **Distance.** Euclidean distance between the columns of $S$, divided
  by the largest such distance (see `00_Ground_truth.qmd`). Identical
  columns are at distance exactly 0.
- **Empty dictionary.** If a scenario deletes every bacterium, the
  optimisation is not run and the status is `empty_dictionary`.
- **Errors.** An optimisation that fails is recorded with status `error`
  and the message, and the run continues.
- **Stored result.** To keep the files small, only the non-zero entries
  of `wHat` are stored (the true composition is in the ground-truth
  file; $\mathbf d_{\mathrm{ref}}$ and $\hat{\mathbf d}$ can be
  recomputed from $S$).
- **Resuming.** Results are saved after every `checkpoint_every`
  communities. If the document is run again, finished communities are
  skipped, so an interrupted run continues where it stopped. To start
  from scratch, delete the `deconvolution_*.rds` files.
- **Run time.** An optimisation with a (nearly) complete dictionary
  takes tens of seconds, and 14,400 are run in total (6 values of $k$ ×
  2 distributions × 100 communities × 12 scenarios). The total solver
  time is reported at the end. `n_cores` runs several optimisations in
  parallel; set `quick_test: true` for a short test run (one richness
  level, one distribution, two communities, results written to a
  temporary folder).

# Analysis

## Packages and settings

``` r
library(CVXR)
```

    Attaching package: 'CVXR'

    The following objects are masked from 'package:stats':

        convolve, power, sd, var

    The following objects are masked from 'package:base':

        diag, norm, outer

``` r
source(file.path(src_dir, "deconvoluteCOREv2.R"))
source(file.path(src_dir, "distanceSimulationUtils.R"))

solver                <- params$solver
distance_thresholds   <- params$distance_thresholds
distance_threshold_gt <- params$distance_threshold_gt
n_cores               <- params$n_cores
checkpoint_every      <- params$checkpoint_every
quick_test            <- isTRUE(params$quick_test)

gt_file <- file.path(output_dir, "ground_truth_communities.csv")
stopifnot(file.exists(gt_file))

# A quick test never touches the chapter's results
run_dir <- if (quick_test) file.path(tempdir(), "quick_test") else output_dir
dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)

c(solver = solver, CVXR = as.character(packageVersion("CVXR")),
  results_written_to = if (quick_test) "temporary folder (quick_test)" else "results/")
```

                solver               CVXR results_written_to 
                "ECOS"            "1.9.2"         "results/" 

## Step 1 — Simulation matrix and distances

``` r
load(file.path(data_dir, "Smat_simulation.rda"))
stopifnot(exists("Smat"))

Smat <- as.matrix(Smat)
stopifnot(!is.null(rownames(Smat)), !is.null(colnames(Smat)), !anyNA(Smat))

p <- ncol(Smat)
taxa <- colnames(Smat)

SmatDIST <- computeSmatDistance(Smat, normalize = TRUE)
SmatDIST <- setIdenticalToZero(SmatDIST, identicalColumnGroups(Smat))
stopifnot(identical(rownames(SmatDIST), taxa))

dim(Smat)
```

    [1] 1296 6252

## Step 2 — Ground-truth communities

``` r
gt_table <- read.csv(gt_file, stringsAsFactors = FALSE)
gt_md5 <- unname(tools::md5sum(gt_file))

distributions <- unique(gt_table$distribution)
k_values      <- sort(unique(gt_table$k))
n_iter        <- max(gt_table$iteration)

if (quick_test) {
  distributions <- distributions[1]
  k_values      <- k_values[1]
  n_iter        <- min(n_iter, 2L)
}

# One named vector over all p bacteria for every community
get_community <- function(distribution, k, iteration) {
  rows <- gt_table[gt_table$distribution == distribution & gt_table$k == k &
                     gt_table$iteration == iteration, ]
  stopifnot(nrow(rows) == k, all(rows$taxon %in% taxa))
  w <- setNames(numeric(p), taxa)
  w[rows$taxon] <- rows$abundance
  w / sum(w) * 100            # the file stores abundances with 15 digits
}

# The communities must satisfy the validity rule of 00_Ground_truth.qmd
for (distribution in distributions) {
  for (k in k_values) {
    for (i in seq_len(n_iter)) {
      d <- min_active_distance <- {
        act <- gt_table$taxon[gt_table$distribution == distribution &
                                gt_table$k == k & gt_table$iteration == i]
        if (length(act) < 2) NA_real_ else {
          dd <- SmatDIST[act, act, drop = FALSE]; min(dd[upper.tri(dd)])
        }
      }
      stopifnot(is.na(d) || d > distance_threshold_gt)
    }
  }
}

data.frame(distributions = paste(distributions, collapse = ", "),
           k = paste(k_values, collapse = ", "), communities_per_cell = n_iter)
```

          distributions                       k communities_per_cell
    1 uniform, gammamix 5, 10, 25, 50, 100, 200                  100

## Step 3 — Dictionary scenarios

For one community, `make_scenarios()` returns the deletion set of each
scenario and its difficulty descriptors.

``` r
distance_scenarios <- paste0("distbasedDelSet", sprintf("%03d", round(distance_thresholds * 100)))
scenario_names <- c("zero", "potentialIsEqActive", "delSetIsEqActive", distance_scenarios)

make_scenarios <- function(w) {

  active <- which(w > 0)

  delsets <- list(
    zero                = integer(0),
    potentialIsEqActive = setdiff(seq_len(p), active),
    delSetIsEqActive    = active
  )
  for (j in seq_along(distance_thresholds)) {
    delsets[[distance_scenarios[j]]] <- generateDistBasedDelSet(
      SmatDIST = SmatDIST, W = active, distTHR = distance_thresholds[j]
    )
  }

  lapply(scenario_names, function(s) {
    del <- unique(delsets[[s]])
    retained <- setdiff(seq_len(p), del)
    diff <- Eval_Difficulties_Distance(p = p, SmatDIST = SmatDIST,
                                       delSet = del, wTrue = w)
    list(
      scenario = s,
      retained = retained,
      numOfSmatReducedCol = diff$numOfSmatReducedCol,
      fractionDeleted = diff$fractionDeleted,
      MINS = diff$MINS,
      SCORE = diff$SCORE,
      distanceThreshold = if (s %in% distance_scenarios)
        distance_thresholds[match(s, distance_scenarios)] else NA_real_
    )
  }) |> setNames(scenario_names)
}

# Example: sizes of the dictionaries of the first community
example_w <- get_community(distributions[1], k_values[1], 1)
example <- make_scenarios(example_w)
data.frame(
  scenario = scenario_names,
  admissible = sapply(example, function(x) length(x$retained)),
  SCORE = round(sapply(example, function(x) x$SCORE), 3),
  row.names = NULL
)
```

                  scenario admissible SCORE
    1                 zero       6252 0.000
    2  potentialIsEqActive          5 0.000
    3     delSetIsEqActive       6247 0.059
    4   distbasedDelSet010       6109 0.110
    5   distbasedDelSet020       3090 0.200
    6   distbasedDelSet030        835 0.302
    7   distbasedDelSet040        248 0.403
    8   distbasedDelSet050         64 0.512
    9   distbasedDelSet060         12 0.631
    10  distbasedDelSet070          2 0.821
    11  distbasedDelSet080          1 0.849
    12  distbasedDelSet090          0    NA

## Step 4 — Run the deconvolution

`solve_task()` runs one optimisation and returns a compact record; it is
also what the parallel workers run.

``` r
solve_task <- function(task) {

  base <- task[c("iteration", "scenario", "numOfSmatReducedCol", "fractionDeleted",
                 "MINS", "SCORE", "distanceThreshold")]

  if (length(task$retained) == 0) {
    return(c(base, list(status = "empty_dictionary")))
  }

  res <- tryCatch(
    deconvoluteCORE(
      Smat = Smat,
      wRef = task$wRef,
      admissible_bacteria = colnames(Smat)[task$retained],
      ompCall = FALSE,
      solver = solver
    ),
    error = function(e) e
  )

  if (inherits(res, "error")) {
    return(c(base, list(status = "error", message = conditionMessage(res))))
  }

  c(base, list(
    status        = "ok",
    solver_status = as.character(res$solver_info$status)[1],
    solve_time    = as.numeric(res$solver_info$solve_time)[1],
    num_iters     = as.integer(res$solver_info$num_iters)[1],
    predErr       = res$predErr,
    estErr        = res$estErr,
    kHat          = res$kHat,
    wHat          = res$wHat[res$wHat > 0]
  ))
}
```

``` r
cl <- NULL
if (n_cores > 1) {
  library(parallel)
  cl <- makeCluster(n_cores)
  clusterExport(cl, c("Smat", "solver", "solve_task", "src_dir"))
  clusterEvalQ(cl, {
    library(CVXR)
    source(file.path(src_dir, "deconvoluteCOREv2.R"))
  })
}
```

    [[1]]
    [[1]]$value
    function (Smat, wRef, admissible_bacteria = colnames(Smat), feature_weights = NULL, 
        ompCall = FALSE, omp_ncoef = NULL, omp_tol = 0, solver = "ECOS", 
        zero_threshold = 1e-05, renormalize = TRUE) 
    {
        if (!requireNamespace("CVXR", quietly = TRUE)) {
            stop("Package 'CVXR' is required.")
        }
        if (!is.matrix(Smat)) {
            Smat <- as.matrix(Smat)
        }
        if (is.null(rownames(Smat)) || is.null(colnames(Smat))) {
            stop("Smat must have row names and column names.")
        }
        if (is.null(names(wRef))) {
            stop("wRef must be a named numeric vector.")
        }
        if (any(!is.finite(wRef)) || any(wRef < 0)) {
            stop("wRef must contain finite, non-negative values.")
        }
        if (sum(wRef) <= 0) {
            stop("wRef must have positive total abundance.")
        }
        missing_ref <- setdiff(names(wRef), colnames(Smat))
        if (length(missing_ref) > 0) {
            stop("Smat does not contain all bacteria present in wRef: ", 
                paste(missing_ref, collapse = ", "))
        }
        admissible_bacteria <- unique(admissible_bacteria)
        missing_admissible <- setdiff(admissible_bacteria, colnames(Smat))
        if (length(missing_admissible) > 0) {
            stop("Unknown bacteria in admissible_bacteria: ", paste(missing_admissible, 
                collapse = ", "))
        }
        if (length(admissible_bacteria) == 0) {
            stop("admissible_bacteria is empty.")
        }
        if (renormalize && !isTRUE(all.equal(sum(wRef), 100, tolerance = 1e-08))) {
            wRef <- wRef/sum(wRef) * 100
        }
        all_bacteria <- colnames(Smat)
        wRef_full <- setNames(numeric(length(all_bacteria)), all_bacteria)
        wRef_full[names(wRef)] <- as.numeric(wRef)
        dRef <- as.numeric(Smat %*% wRef_full)
        names(dRef) <- rownames(Smat)
        Smat_dcv <- Smat[, admissible_bacteria, drop = FALSE]
        if (ompCall) {
            if (!exists("omp", mode = "function")) {
                stop("ompCall = TRUE, but omp() is not available. ", 
                    "Source omp_saveDetails.R before calling deconvoluteCORE().")
            }
            if (is.null(omp_ncoef)) {
                omp_ncoef <- ncol(Smat_dcv)
            }
            resOMP <- omp(Smat_dcv, dRef, nonneg = TRUE, ncoef = omp_ncoef, 
                maxit = 200, tol = omp_tol, ztol = 1e-12, verbose = FALSE)
            selected_idx <- which(resOMP$coef > 0)
            if (length(selected_idx) == 0) {
                stop("OMP selected no bacterial predictors.")
            }
            selected_bacteria <- colnames(Smat_dcv)[selected_idx]
            Smat_opt <- Smat_dcv[, selected_bacteria, drop = FALSE]
        }
        else {
            resOMP <- NULL
            selected_bacteria <- colnames(Smat_dcv)
            Smat_opt <- Smat_dcv
        }
        if (ompCall) {
            omp_info <- list(performed = TRUE, n_selected = length(selected_bacteria), 
                selected_bacteria = selected_bacteria, final_error = if (length(resOMP$err) > 
                    0) tail(resOMP$err, 1) else NA_real_)
        }
        else {
            omp_info <- list(performed = FALSE, n_selected = length(selected_bacteria), 
                selected_bacteria = selected_bacteria, final_error = NA_real_)
        }
        rm(resOMP)
        p_opt <- ncol(Smat_opt)
        betahat <- CVXR::Variable(p_opt)
        if (!is.null(feature_weights)) {
            weights_vec <- feature_weights[rownames(Smat_opt)]
            loss <- CVXR::norm(diag(weights_vec) %*% (Smat_opt %*% 
                betahat - dRef), "F")
        }
        else {
            loss <- CVXR::norm(Smat_opt %*% betahat - dRef, "F")
        }
        constraints_list <- list(betahat >= 0)
        if (renormalize) {
            constraints_list <- c(constraints_list, list(sum(betahat) == 
                100))
        }
        problem <- CVXR::Problem(CVXR::Minimize(loss), constraints = constraints_list)
        opt_value <- CVXR::psolve(problem, solver = solver)
        wHat_selected <- suppressWarnings(as.numeric(CVXR::value(betahat)))
        if (length(wHat_selected) != p_opt || any(!is.finite(wHat_selected))) {
            wHat_selected <- as.numeric(opt_value$getValue(betahat))
        }
        wHat_selected[wHat_selected < zero_threshold] <- 0
        names(wHat_selected) <- selected_bacteria
        wHat_full <- setNames(numeric(length(all_bacteria)), all_bacteria)
        wHat_full[selected_bacteria] <- wHat_selected
        dHat <- as.numeric(Smat %*% wHat_full)
        names(dHat) <- rownames(Smat)
        norm_dRef <- sqrt(sum(dRef^2))
        predErr <- if (norm_dRef == 0) 
            NA_real_
        else sqrt(sum((dRef - dHat)^2))/norm_dRef
        norm_wRef <- sqrt(sum(wRef_full^2))
        estErr <- if (norm_wRef == 0) 
            NA_real_
        else sqrt(sum((wRef_full - wHat_full)^2))/norm_wRef
        stats <- CVXR::solver_stats(problem)
        solver_info <- list(value = opt_value, status = CVXR::status(problem), 
            solver = stats@solver_name, solve_time = stats@solve_time, 
            setup_time = stats@setup_time, num_iters = stats@num_iters)
        return(list(wRef = wRef_full, dRef = dRef, wHat = wHat_full, 
            kHat = sum(wHat_full > 0), dHat = dHat, predErr = predErr, 
            estErr = estErr, admissible_bacteria = admissible_bacteria, 
            selected_bacteria = selected_bacteria, solver_info = solver_info, 
            omp_info = omp_info, feature_weights = feature_weights))
    }

    [[1]]$visible
    [1] FALSE


    [[2]]
    [[2]]$value
    function (Smat, wRef, admissible_bacteria = colnames(Smat), feature_weights = NULL, 
        ompCall = FALSE, omp_ncoef = NULL, omp_tol = 0, solver = "ECOS", 
        zero_threshold = 1e-05, renormalize = TRUE) 
    {
        if (!requireNamespace("CVXR", quietly = TRUE)) {
            stop("Package 'CVXR' is required.")
        }
        if (!is.matrix(Smat)) {
            Smat <- as.matrix(Smat)
        }
        if (is.null(rownames(Smat)) || is.null(colnames(Smat))) {
            stop("Smat must have row names and column names.")
        }
        if (is.null(names(wRef))) {
            stop("wRef must be a named numeric vector.")
        }
        if (any(!is.finite(wRef)) || any(wRef < 0)) {
            stop("wRef must contain finite, non-negative values.")
        }
        if (sum(wRef) <= 0) {
            stop("wRef must have positive total abundance.")
        }
        missing_ref <- setdiff(names(wRef), colnames(Smat))
        if (length(missing_ref) > 0) {
            stop("Smat does not contain all bacteria present in wRef: ", 
                paste(missing_ref, collapse = ", "))
        }
        admissible_bacteria <- unique(admissible_bacteria)
        missing_admissible <- setdiff(admissible_bacteria, colnames(Smat))
        if (length(missing_admissible) > 0) {
            stop("Unknown bacteria in admissible_bacteria: ", paste(missing_admissible, 
                collapse = ", "))
        }
        if (length(admissible_bacteria) == 0) {
            stop("admissible_bacteria is empty.")
        }
        if (renormalize && !isTRUE(all.equal(sum(wRef), 100, tolerance = 1e-08))) {
            wRef <- wRef/sum(wRef) * 100
        }
        all_bacteria <- colnames(Smat)
        wRef_full <- setNames(numeric(length(all_bacteria)), all_bacteria)
        wRef_full[names(wRef)] <- as.numeric(wRef)
        dRef <- as.numeric(Smat %*% wRef_full)
        names(dRef) <- rownames(Smat)
        Smat_dcv <- Smat[, admissible_bacteria, drop = FALSE]
        if (ompCall) {
            if (!exists("omp", mode = "function")) {
                stop("ompCall = TRUE, but omp() is not available. ", 
                    "Source omp_saveDetails.R before calling deconvoluteCORE().")
            }
            if (is.null(omp_ncoef)) {
                omp_ncoef <- ncol(Smat_dcv)
            }
            resOMP <- omp(Smat_dcv, dRef, nonneg = TRUE, ncoef = omp_ncoef, 
                maxit = 200, tol = omp_tol, ztol = 1e-12, verbose = FALSE)
            selected_idx <- which(resOMP$coef > 0)
            if (length(selected_idx) == 0) {
                stop("OMP selected no bacterial predictors.")
            }
            selected_bacteria <- colnames(Smat_dcv)[selected_idx]
            Smat_opt <- Smat_dcv[, selected_bacteria, drop = FALSE]
        }
        else {
            resOMP <- NULL
            selected_bacteria <- colnames(Smat_dcv)
            Smat_opt <- Smat_dcv
        }
        if (ompCall) {
            omp_info <- list(performed = TRUE, n_selected = length(selected_bacteria), 
                selected_bacteria = selected_bacteria, final_error = if (length(resOMP$err) > 
                    0) tail(resOMP$err, 1) else NA_real_)
        }
        else {
            omp_info <- list(performed = FALSE, n_selected = length(selected_bacteria), 
                selected_bacteria = selected_bacteria, final_error = NA_real_)
        }
        rm(resOMP)
        p_opt <- ncol(Smat_opt)
        betahat <- CVXR::Variable(p_opt)
        if (!is.null(feature_weights)) {
            weights_vec <- feature_weights[rownames(Smat_opt)]
            loss <- CVXR::norm(diag(weights_vec) %*% (Smat_opt %*% 
                betahat - dRef), "F")
        }
        else {
            loss <- CVXR::norm(Smat_opt %*% betahat - dRef, "F")
        }
        constraints_list <- list(betahat >= 0)
        if (renormalize) {
            constraints_list <- c(constraints_list, list(sum(betahat) == 
                100))
        }
        problem <- CVXR::Problem(CVXR::Minimize(loss), constraints = constraints_list)
        opt_value <- CVXR::psolve(problem, solver = solver)
        wHat_selected <- suppressWarnings(as.numeric(CVXR::value(betahat)))
        if (length(wHat_selected) != p_opt || any(!is.finite(wHat_selected))) {
            wHat_selected <- as.numeric(opt_value$getValue(betahat))
        }
        wHat_selected[wHat_selected < zero_threshold] <- 0
        names(wHat_selected) <- selected_bacteria
        wHat_full <- setNames(numeric(length(all_bacteria)), all_bacteria)
        wHat_full[selected_bacteria] <- wHat_selected
        dHat <- as.numeric(Smat %*% wHat_full)
        names(dHat) <- rownames(Smat)
        norm_dRef <- sqrt(sum(dRef^2))
        predErr <- if (norm_dRef == 0) 
            NA_real_
        else sqrt(sum((dRef - dHat)^2))/norm_dRef
        norm_wRef <- sqrt(sum(wRef_full^2))
        estErr <- if (norm_wRef == 0) 
            NA_real_
        else sqrt(sum((wRef_full - wHat_full)^2))/norm_wRef
        stats <- CVXR::solver_stats(problem)
        solver_info <- list(value = opt_value, status = CVXR::status(problem), 
            solver = stats@solver_name, solve_time = stats@solve_time, 
            setup_time = stats@setup_time, num_iters = stats@num_iters)
        return(list(wRef = wRef_full, dRef = dRef, wHat = wHat_full, 
            kHat = sum(wHat_full > 0), dHat = dHat, predErr = predErr, 
            estErr = estErr, admissible_bacteria = admissible_bacteria, 
            selected_bacteria = selected_bacteria, solver_info = solver_info, 
            omp_info = omp_info, feature_weights = feature_weights))
    }

    [[2]]$visible
    [1] FALSE


    [[3]]
    [[3]]$value
    function (Smat, wRef, admissible_bacteria = colnames(Smat), feature_weights = NULL, 
        ompCall = FALSE, omp_ncoef = NULL, omp_tol = 0, solver = "ECOS", 
        zero_threshold = 1e-05, renormalize = TRUE) 
    {
        if (!requireNamespace("CVXR", quietly = TRUE)) {
            stop("Package 'CVXR' is required.")
        }
        if (!is.matrix(Smat)) {
            Smat <- as.matrix(Smat)
        }
        if (is.null(rownames(Smat)) || is.null(colnames(Smat))) {
            stop("Smat must have row names and column names.")
        }
        if (is.null(names(wRef))) {
            stop("wRef must be a named numeric vector.")
        }
        if (any(!is.finite(wRef)) || any(wRef < 0)) {
            stop("wRef must contain finite, non-negative values.")
        }
        if (sum(wRef) <= 0) {
            stop("wRef must have positive total abundance.")
        }
        missing_ref <- setdiff(names(wRef), colnames(Smat))
        if (length(missing_ref) > 0) {
            stop("Smat does not contain all bacteria present in wRef: ", 
                paste(missing_ref, collapse = ", "))
        }
        admissible_bacteria <- unique(admissible_bacteria)
        missing_admissible <- setdiff(admissible_bacteria, colnames(Smat))
        if (length(missing_admissible) > 0) {
            stop("Unknown bacteria in admissible_bacteria: ", paste(missing_admissible, 
                collapse = ", "))
        }
        if (length(admissible_bacteria) == 0) {
            stop("admissible_bacteria is empty.")
        }
        if (renormalize && !isTRUE(all.equal(sum(wRef), 100, tolerance = 1e-08))) {
            wRef <- wRef/sum(wRef) * 100
        }
        all_bacteria <- colnames(Smat)
        wRef_full <- setNames(numeric(length(all_bacteria)), all_bacteria)
        wRef_full[names(wRef)] <- as.numeric(wRef)
        dRef <- as.numeric(Smat %*% wRef_full)
        names(dRef) <- rownames(Smat)
        Smat_dcv <- Smat[, admissible_bacteria, drop = FALSE]
        if (ompCall) {
            if (!exists("omp", mode = "function")) {
                stop("ompCall = TRUE, but omp() is not available. ", 
                    "Source omp_saveDetails.R before calling deconvoluteCORE().")
            }
            if (is.null(omp_ncoef)) {
                omp_ncoef <- ncol(Smat_dcv)
            }
            resOMP <- omp(Smat_dcv, dRef, nonneg = TRUE, ncoef = omp_ncoef, 
                maxit = 200, tol = omp_tol, ztol = 1e-12, verbose = FALSE)
            selected_idx <- which(resOMP$coef > 0)
            if (length(selected_idx) == 0) {
                stop("OMP selected no bacterial predictors.")
            }
            selected_bacteria <- colnames(Smat_dcv)[selected_idx]
            Smat_opt <- Smat_dcv[, selected_bacteria, drop = FALSE]
        }
        else {
            resOMP <- NULL
            selected_bacteria <- colnames(Smat_dcv)
            Smat_opt <- Smat_dcv
        }
        if (ompCall) {
            omp_info <- list(performed = TRUE, n_selected = length(selected_bacteria), 
                selected_bacteria = selected_bacteria, final_error = if (length(resOMP$err) > 
                    0) tail(resOMP$err, 1) else NA_real_)
        }
        else {
            omp_info <- list(performed = FALSE, n_selected = length(selected_bacteria), 
                selected_bacteria = selected_bacteria, final_error = NA_real_)
        }
        rm(resOMP)
        p_opt <- ncol(Smat_opt)
        betahat <- CVXR::Variable(p_opt)
        if (!is.null(feature_weights)) {
            weights_vec <- feature_weights[rownames(Smat_opt)]
            loss <- CVXR::norm(diag(weights_vec) %*% (Smat_opt %*% 
                betahat - dRef), "F")
        }
        else {
            loss <- CVXR::norm(Smat_opt %*% betahat - dRef, "F")
        }
        constraints_list <- list(betahat >= 0)
        if (renormalize) {
            constraints_list <- c(constraints_list, list(sum(betahat) == 
                100))
        }
        problem <- CVXR::Problem(CVXR::Minimize(loss), constraints = constraints_list)
        opt_value <- CVXR::psolve(problem, solver = solver)
        wHat_selected <- suppressWarnings(as.numeric(CVXR::value(betahat)))
        if (length(wHat_selected) != p_opt || any(!is.finite(wHat_selected))) {
            wHat_selected <- as.numeric(opt_value$getValue(betahat))
        }
        wHat_selected[wHat_selected < zero_threshold] <- 0
        names(wHat_selected) <- selected_bacteria
        wHat_full <- setNames(numeric(length(all_bacteria)), all_bacteria)
        wHat_full[selected_bacteria] <- wHat_selected
        dHat <- as.numeric(Smat %*% wHat_full)
        names(dHat) <- rownames(Smat)
        norm_dRef <- sqrt(sum(dRef^2))
        predErr <- if (norm_dRef == 0) 
            NA_real_
        else sqrt(sum((dRef - dHat)^2))/norm_dRef
        norm_wRef <- sqrt(sum(wRef_full^2))
        estErr <- if (norm_wRef == 0) 
            NA_real_
        else sqrt(sum((wRef_full - wHat_full)^2))/norm_wRef
        stats <- CVXR::solver_stats(problem)
        solver_info <- list(value = opt_value, status = CVXR::status(problem), 
            solver = stats@solver_name, solve_time = stats@solve_time, 
            setup_time = stats@setup_time, num_iters = stats@num_iters)
        return(list(wRef = wRef_full, dRef = dRef, wHat = wHat_full, 
            kHat = sum(wHat_full > 0), dHat = dHat, predErr = predErr, 
            estErr = estErr, admissible_bacteria = admissible_bacteria, 
            selected_bacteria = selected_bacteria, solver_info = solver_info, 
            omp_info = omp_info, feature_weights = feature_weights))
    }

    [[3]]$visible
    [1] FALSE

The loop below runs the 12 scenarios of every community. For each
distribution and richness $k$ it writes one file, after every
`checkpoint_every` communities.

``` r
run_started <- Sys.time()

for (distribution in distributions) {
  for (k in k_values) {

    cell_file <- file.path(run_dir, sprintf("deconvolution_%s_k%03d.rds", distribution, k))

    cell <- if (file.exists(cell_file)) readRDS(cell_file) else
      list(distribution = distribution, k = k, scenarios = scenario_names,
           solver = solver, CVXR_version = as.character(packageVersion("CVXR")),
           ground_truth_md5 = gt_md5, records = list())

    # Results can only be continued on the same ground truth
    stopifnot(identical(cell$ground_truth_md5, gt_md5),
              identical(cell$scenarios, scenario_names))

    todo <- setdiff(seq_len(n_iter), as.integer(names(cell$records)))
    cat(sprintf("\n%s, k = %d: %d of %d communities to run\n",
                distribution, k, length(todo), n_iter))

    for (block in split(todo, ceiling(seq_along(todo) / checkpoint_every))) {

      tasks <- list()
      for (i in block) {
        w <- get_community(distribution, k, i)
        for (sc in make_scenarios(w)) {
          tasks[[length(tasks) + 1]] <- c(list(iteration = i, wRef = w[w > 0]), sc)
        }
      }

      out <- if (is.null(cl)) lapply(tasks, solve_task) else
        parLapplyLB(cl, tasks, solve_task)

      for (rec in out) {
        it <- as.character(rec$iteration)
        cell$records[[it]][[rec$scenario]] <- rec[setdiff(names(rec), c("iteration", "scenario"))]
      }

      tmp <- paste0(cell_file, ".tmp")
      saveRDS(cell, tmp)
      file.rename(tmp, cell_file)

      cat(sprintf("  communities %d-%d done (%.1f min since start)\n",
                  min(block), max(block),
                  as.numeric(difftime(Sys.time(), run_started, units = "mins"))))
    }
  }
}
```

    uniform, k = 5: 100 of 100 communities to run
      communities 1-10 done (12.8 min since start)
      communities 11-20 done (25.4 min since start)
      communities 21-30 done (35.9 min since start)
      communities 31-40 done (45.8 min since start)
      communities 41-50 done (56.8 min since start)
      communities 51-60 done (72.3 min since start)
      communities 61-70 done (84.0 min since start)
      communities 71-80 done (98.1 min since start)
      communities 81-90 done (110.9 min since start)
      communities 91-100 done (124.5 min since start)

    uniform, k = 10: 100 of 100 communities to run
      communities 1-10 done (136.2 min since start)
      communities 11-20 done (147.5 min since start)
      communities 21-30 done (160.5 min since start)
      communities 31-40 done (171.4 min since start)
      communities 41-50 done (182.0 min since start)
      communities 51-60 done (193.5 min since start)
      communities 61-70 done (204.1 min since start)
      communities 71-80 done (215.5 min since start)
      communities 81-90 done (227.4 min since start)
      communities 91-100 done (239.3 min since start)

    uniform, k = 25: 100 of 100 communities to run
      communities 1-10 done (249.7 min since start)
      communities 11-20 done (260.3 min since start)
      communities 21-30 done (271.1 min since start)
      communities 31-40 done (281.4 min since start)
      communities 41-50 done (292.2 min since start)
      communities 51-60 done (303.3 min since start)
      communities 61-70 done (313.2 min since start)
      communities 71-80 done (323.8 min since start)
      communities 81-90 done (334.5 min since start)
      communities 91-100 done (345.5 min since start)

    uniform, k = 50: 100 of 100 communities to run
      communities 1-10 done (356.8 min since start)
      communities 11-20 done (369.8 min since start)
      communities 21-30 done (382.2 min since start)
      communities 31-40 done (396.5 min since start)
      communities 41-50 done (412.5 min since start)
      communities 51-60 done (424.1 min since start)
      communities 61-70 done (435.3 min since start)
      communities 71-80 done (445.7 min since start)
      communities 81-90 done (830.0 min since start)
      communities 91-100 done (845.9 min since start)

    uniform, k = 100: 100 of 100 communities to run
      communities 1-10 done (866.7 min since start)
      communities 11-20 done (878.9 min since start)
      communities 21-30 done (890.6 min since start)
      communities 31-40 done (901.6 min since start)
      communities 41-50 done (913.9 min since start)
      communities 51-60 done (926.1 min since start)
      communities 61-70 done (988.3 min since start)
      communities 71-80 done (1042.4 min since start)
      communities 81-90 done (1056.8 min since start)
      communities 91-100 done (1069.5 min since start)

    uniform, k = 200: 100 of 100 communities to run
      communities 1-10 done (1093.2 min since start)
      communities 11-20 done (1114.1 min since start)
      communities 21-30 done (1141.3 min since start)
      communities 31-40 done (1166.6 min since start)
      communities 41-50 done (1185.9 min since start)
      communities 51-60 done (1204.3 min since start)
      communities 61-70 done (1222.4 min since start)
      communities 71-80 done (1241.9 min since start)
      communities 81-90 done (1263.2 min since start)
      communities 91-100 done (1284.6 min since start)

    gammamix, k = 5: 100 of 100 communities to run
      communities 1-10 done (1294.5 min since start)
      communities 11-20 done (1304.2 min since start)
      communities 21-30 done (1314.4 min since start)
      communities 31-40 done (1331.0 min since start)
      communities 41-50 done (1351.2 min since start)
      communities 51-60 done (1370.2 min since start)
      communities 61-70 done (1388.4 min since start)
      communities 71-80 done (1405.0 min since start)
      communities 81-90 done (1417.5 min since start)
      communities 91-100 done (1429.5 min since start)

    gammamix, k = 10: 100 of 100 communities to run
      communities 1-10 done (1438.8 min since start)
      communities 11-20 done (1449.6 min since start)
      communities 21-30 done (1460.3 min since start)
      communities 31-40 done (1470.7 min since start)
      communities 41-50 done (1481.4 min since start)
      communities 51-60 done (1492.8 min since start)
      communities 61-70 done (1504.3 min since start)
      communities 71-80 done (1515.5 min since start)
      communities 81-90 done (1526.1 min since start)
      communities 91-100 done (1537.7 min since start)

    gammamix, k = 25: 100 of 100 communities to run
      communities 1-10 done (1551.1 min since start)
      communities 11-20 done (1562.1 min since start)
      communities 21-30 done (1575.7 min since start)
      communities 31-40 done (1589.4 min since start)
      communities 41-50 done (1601.2 min since start)
      communities 51-60 done (1610.6 min since start)
      communities 61-70 done (1620.6 min since start)
      communities 71-80 done (1630.0 min since start)
      communities 81-90 done (1639.8 min since start)
      communities 91-100 done (1651.7 min since start)

    gammamix, k = 50: 100 of 100 communities to run
      communities 1-10 done (1662.6 min since start)
      communities 11-20 done (1673.6 min since start)
      communities 21-30 done (1685.7 min since start)
      communities 31-40 done (1696.8 min since start)
      communities 41-50 done (1709.9 min since start)
      communities 51-60 done (1722.6 min since start)
      communities 61-70 done (1733.5 min since start)
      communities 71-80 done (1744.3 min since start)
      communities 81-90 done (1755.0 min since start)
      communities 91-100 done (1765.8 min since start)

    gammamix, k = 100: 100 of 100 communities to run
      communities 1-10 done (1776.9 min since start)
      communities 11-20 done (1788.8 min since start)
      communities 21-30 done (1803.9 min since start)
      communities 31-40 done (1817.0 min since start)
      communities 41-50 done (1832.8 min since start)
      communities 51-60 done (1846.5 min since start)
      communities 61-70 done (1858.2 min since start)
      communities 71-80 done (1871.6 min since start)
      communities 81-90 done (1886.3 min since start)
      communities 91-100 done (1900.9 min since start)

    gammamix, k = 200: 100 of 100 communities to run
      communities 1-10 done (1921.4 min since start)
      communities 11-20 done (1941.5 min since start)
      communities 21-30 done (1967.8 min since start)
      communities 31-40 done (1988.4 min since start)
      communities 41-50 done (2008.8 min since start)
      communities 51-60 done (2029.5 min since start)
      communities 61-70 done (2049.1 min since start)
      communities 71-80 done (2068.9 min since start)
      communities 81-90 done (2089.4 min since start)
      communities 91-100 done (2109.2 min since start)

``` r
if (!is.null(cl)) stopCluster(cl)
```

## Step 5 — Check the results

``` r
cell_files <- list.files(run_dir, pattern = "^deconvolution_.*\\.rds$", full.names = TRUE)

status_table <- do.call(rbind, lapply(cell_files, function(f) {
  cell <- readRDS(f)
  do.call(rbind, lapply(names(cell$records), function(it) {
    do.call(rbind, lapply(names(cell$records[[it]]), function(sc) {
      r <- cell$records[[it]][[sc]]
      data.frame(
        distribution = cell$distribution, k = cell$k, iteration = as.integer(it),
        scenario = sc, status = r$status,
        solver_status = if (is.null(r$solver_status)) NA_character_ else r$solver_status,
        solve_time = if (is.null(r$solve_time)) NA_real_ else r$solve_time
      )
    }))
  }))
}))

expected <- length(distributions) * length(k_values) * n_iter * length(scenario_names)
stopifnot(nrow(status_table) == expected)
```

All 14400 expected runs are present (12 files). Status of the runs:

``` r
knitr::kable(as.data.frame(table(status = status_table$status,
                                 solver_status = status_table$solver_status,
                                 useNA = "ifany")))
```

| status           | solver_status      |  Freq |
|:-----------------|:-------------------|------:|
| empty_dictionary | optimal            |     0 |
| ok               | optimal            | 10575 |
| empty_dictionary | optimal_inaccurate |     0 |
| ok               | optimal_inaccurate |    47 |
| empty_dictionary | user_limit         |     0 |
| ok               | user_limit         |   134 |
| empty_dictionary | NA                 |  3644 |
| ok               | NA                 |     0 |

``` r
cat(sprintf("Total solver time: %.1f h (sum over optimisations)\n",
            sum(status_table$solve_time, na.rm = TRUE) / 3600))
```

    Total solver time: 96.9 h (sum over optimisations)

``` r
errors <- status_table[status_table$status == "error", ]
nrow(errors)
```

    [1] 0

Runs with status `empty_dictionary` or `error`, and solver status other
than `optimal`, are listed and handled in `02_Tidy_results.qmd`.

# Output files

``` r
if (!quick_test) {
  writeLines(c(
    "Chapter 0_ResultsSimulation, document 01_Simulations.qmd",
    "",
    "deconvolution_<distribution>_k<k>.rds   deconvolution results for the ground-truth communities of one distribution and richness k.",
    "  list(distribution, k, scenarios, solver, CVXR_version, ground_truth_md5, records)",
    "  records[[iteration]][[scenario]]: status (ok / empty_dictionary / error), solver_status, solve_time, num_iters,",
    "  predErr, estErr, kHat, wHat (non-zero estimated abundances), numOfSmatReducedCol, fractionDeleted, MINS, SCORE, distanceThreshold",
    "sessionInfo_01_Simulations.txt          R environment of the last run of 01_Simulations.qmd"
  ), file.path(output_dir, "readme_01_Simulations.txt"))
}
```

# Session information

``` r
sessionInfo()
```

    R version 4.6.1 (2026-06-24 ucrt)
    Platform: x86_64-w64-mingw32/x64
    Running under: Windows 11 x64 (build 26200)

    Matrix products: default
      LAPACK version 3.12.1

    locale:
    [1] LC_COLLATE=Czech_Czechia.utf8  LC_CTYPE=Czech_Czechia.utf8   
    [3] LC_MONETARY=Czech_Czechia.utf8 LC_NUMERIC=C                  
    [5] LC_TIME=Czech_Czechia.utf8    

    time zone: Europe/Prague
    tzcode source: internal

    attached base packages:
    [1] parallel  stats     graphics  grDevices utils     datasets  methods  
    [8] base     

    other attached packages:
    [1] CVXR_1.9.2

    loaded via a namespace (and not attached):
     [1] backports_1.5.1   digest_0.6.39     fastmap_1.2.0     xfun_0.59        
     [5] Matrix_1.7-5      lattice_0.22-9    osqp_1.0.0        knitr_1.51       
     [9] gmp_0.7-5.1       htmltools_0.5.9   rmarkdown_2.31    cli_3.6.6        
    [13] S7_0.2.2          clarabel_0.11.3   grid_4.6.1        scs_3.2.7        
    [17] compiler_4.6.1    highs_1.14.0-2    rstudioapi_0.19.0 tools_4.6.1      
    [21] checkmate_2.3.4   evaluate_1.0.5    Rcpp_1.1.1-1.1    yaml_2.3.12      
    [25] otel_0.2.0        rlang_1.3.0       jsonlite_2.0.0   

``` r
if (!quick_test) {
  writeLines(capture.output(sessionInfo()),
             file.path(output_dir, "sessionInfo_01_Simulations.txt"))
}
```
