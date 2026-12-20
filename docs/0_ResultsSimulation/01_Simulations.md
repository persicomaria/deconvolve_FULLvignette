# Simulation framework for microbiome deconvolution


- [<span class="toc-section-number">1</span> Overview](#overview)
- [<span class="toc-section-number">2</span>
  Configuration](#configuration)
- [<span class="toc-section-number">3</span>
  Initialization](#initialization)
- [<span class="toc-section-number">4</span> Reference
  matrix](#reference-matrix)
- [<span class="toc-section-number">5</span> Normalized Euclidean
  distance matrix](#normalized-euclidean-distance-matrix)
- [<span class="toc-section-number">6</span> Simulation
  workflow](#simulation-workflow)

# Overview

This document implements the simulation framework used to evaluate the
microbiome deconvolution approach under different synthetic community
compositions and dictionary-reduction scenarios.

The simulations use existing ground-truth communities and evaluate
reconstruction performance after removing reference profiles from the
dictionary. Dictionary reduction is defined using normalized pairwise
Euclidean distances between columns of the reference matrix.

Two ground-truth abundance distributions are considered: `uniform` and
`gammamix`. Both distributions are processed within the same workflow;
their results are saved in separate output directories.

# Configuration

This section defines the project paths, input files, output directory,
and simulation parameters. All paths are constructed relative to the
project root, allowing the workflow to be executed without modifying
machine-specific file paths. The required input data and scripts must be
available in the corresponding project directories.

``` r
# ---- project paths ----------------------------------------------------------
project_dir <- getwd()

# Check project directory
if (!dir.exists(file.path(project_dir, "Scripts"))) {
  stop("The Scripts directory was not found. Please set the working directory to the project root.")
}

# ---- input and output directories ------------------------------------------

GTRUTHPath <- file.path(
  project_dir,
  "Data",
  "GROUND_TRUTH_DATA"
)


output_root <- file.path(
  project_dir,
  "Results"
)

# ---- check input directories and files -------------------------------------
if (!dir.exists(GTRUTHPath)) {
  stop("The GROUND_TRUTH_DATA directory was not found.")
}

smat_file <- file.path(
  project_dir,
  "Data",
  "CorrANDsmat.rda"
)

distance_file <- file.path(
  project_dir,
  "Data",
  "SmatDIST_euclidean_normalized_0_1.rda"
)

if (!file.exists(smat_file)) {
  stop("The CorrANDsmat.rda file was not found.")
}

if (!file.exists(distance_file)) {
  stop("The normalized Euclidean distance matrix was not found.")
}

# ---- simulation settings ----------------------------------------------------
# Abundance distributions included in the simulation workflow.
distributions <- c("gammamix", "uniform")

# Normalized Euclidean-distance thresholds used to define dictionary-reduction scenarios.
distance_thresholds <- seq(0.1, 0.9, by = 0.1)

# Minimum pairwise distance between active ground-truth taxa.
groundtruth_distance_threshold <- 0

# Simulation settings.
maxit <- 200
solver <- "ECOS"
```

# Initialization

Create the output directory and load the functions required by the
simulation workflow. The deconvolution algorithm, distance-related
utilities, and general helper functions are maintained in separate R
scripts to keep the simulation workflow modular and reusable.

``` r
dir.create(
  output_root,
  recursive = TRUE,
  showWarnings = FALSE
)

source(file.path(project_dir, "R","deconvoluteCORE2.R"))
source(file.path(project_dir, "R", "utils.R"))
```

# Reference matrix

The reference matrix `Smat` is loaded from the existing project data
file. Its row and column names are required for matching measured
features, microbial reference profiles, and ground-truth abundance
vectors.

\#\| results: hide

``` r
load(smat_file)

if (!exists("Smat")) {
  stop("Object 'Smat' was not found in: ", smat_file)
}

Smat <- as.matrix(Smat)


if (is.null(rownames(Smat)) || is.null(colnames(Smat))) {
  stop("Smat must have row names and column names.")
}

p <- ncol(Smat)

cat("Smat dimensions:", nrow(Smat), "x", ncol(Smat), "\n")
```

# Normalized Euclidean distance matrix

The pairwise Euclidean distance matrix is loaded from a cached file when
available. If the cache is not available, distances are computed from
Smat using normalized Euclidean distances and saved for subsequent runs.
The matrix is checked for consistency with the reference matrix,
including its dimensions, taxon ordering, and diagonal values. The
empirical distribution of pairwise distances is also summarized using
quantiles to support the selection and inspection of
dictionary-reduction thresholds.

``` r
if (file.exists(distance_file)) {
  
  cat("Loading cached Euclidean distance matrix:\n", distance_file, "\n")
  load(distance_file)
  
  if (!exists("SmatDIST")) {
    stop("distance_file does not contain object 'SmatDIST'.")
  }
  
} else {
  
  cat("Computing pairwise Euclidean distance matrix...\n")
  
  SmatDIST <- computeSmatDistance(
    Smat,
    normalize = TRUE
  )
  
  save(
    SmatDIST,
    file = distance_file
  )
  
  cat("Distance matrix saved to:\n", distance_file, "\n")
}


# Basic consistency checks.
if (!all(dim(SmatDIST) == c(p, p))) {
  stop("SmatDIST dimensions do not match the number of Smat columns.")
}

if (!identical(rownames(SmatDIST), colnames(Smat)) ||
    !identical(colnames(SmatDIST), colnames(Smat))) {
  stop("SmatDIST taxon ordering does not match Smat.")
}

if (max(abs(diag(SmatDIST))) > 1e-12) {
  stop("SmatDIST diagonal is not zero.")
}


# Inspect empirical distribution before trusting 0.1-wide thresholds.
pairwise_distances <- SmatDIST[upper.tri(SmatDIST)]

cat("\nNormalized pairwise Euclidean distance quantiles:\n")
print(
  quantile(
    pairwise_distances,
    probs = seq(0, 1, by = 0.05),
    na.rm = TRUE
  )
)

rm(pairwise_distances)
gc()
```

# Simulation workflow

For each community richness level and abundance distribution, the
workflow selects the required number of valid ground-truth communities.
Each selected community is reconstructed under a set of
dictionary-reduction scenarios. These scenarios vary in the number and
identity of reference profiles removed from the dictionary, including
distance-based removal relative to the active ground-truth taxa.

The simulation results are saved separately for each iteration and
abundance distribution. The original nested output structure is
preserved to ensure compatibility with the subsequent analysis workflow.

``` r
# ---- simulation settings ----------------------------------------------------

# Original study design described communities of these sizes.
ExpFlags <- c(5, 10, 25, 50, 100, 200)



# Existing ground-truth files contain 1000 iterations.
# Change this vector if you want a smaller test run first, e.g. 1:5.
iterations_to_run <- 1:100


for (ExpFlag in ExpFlags) {
  
  expflag <- paste0(ExpFlag, "_")
  cat("\n============================================================\n")
  cat("ExpFlag:", ExpFlag, "\n")
  cat("============================================================\n")
  
  for (distrflag in distributions) {
    
    cat("\nDistribution:", distrflag, "\n")
    
    # Create a separate output directory for each distribution.
    pathForOutput <- file.path(output_root, distrflag)
    
    dir.create(
      pathForOutput,
      recursive = TRUE,
      showWarnings = FALSE
    )
    
    distrtext <- if (distrflag == "gammamix") {
      "gamma"
    } else {
      "uniform"
    }
    
    valid_groundtruths <- load_valid_groundtruths(
      GTRUTHPath = GTRUTHPath,
      distrflag = distrflag,
      ExpFlag = ExpFlag,
      p = p,
      Smat = Smat,
      SmatDIST = SmatDIST,
      threshold = groundtruth_distance_threshold
    )
    
    # Check whether enough valid communities are available
    if (length(valid_groundtruths) < length(iterations_to_run)) {
      
      stop(
        "Not enough valid ground-truth communities for ExpFlag = ",
        ExpFlag,
        ". Required: ", length(iterations_to_run),
        ", available: ", length(valid_groundtruths)
      )
      
    }
    
    # Randomly select the required number of communities
    set.seed(123)
    
    selected_indices <- sample(
      seq_along(valid_groundtruths),
      length(iterations_to_run),
      replace = FALSE
    )
    
    selected_groundtruths <- valid_groundtruths[selected_indices]
    
    cat(
      "\nSelected",
      length(selected_groundtruths),
      "valid ground-truth communities.\n"
    )
    
    
    for (iteration in iterations_to_run) {
      
      iter <- paste0(iteration, "_")
      
      cat("\niteration:", iteration, "\n")
      
      # ----------------------------------------------------------------------
      # Ground truth/reference community
      # ----------------------------------------------------------------------
      
      selected_gt <- selected_groundtruths[[match(
        iteration,
        iterations_to_run
      )]]
      
      wvec.gtruth <- selected_gt$wvec
      
      groundtruth_source <- list(
        file = selected_gt$source_file,
        iteration = selected_gt$source_iteration
      )
      
      cat(
        "Ground truth source:",
        groundtruth_source$file,
        "| iteration:",
        groundtruth_source$iteration,
        "\n"
      )
      
      if (is.null(wvec.gtruth)) {
        stop(
          "Ground truth iteration '", iter,
          "' not found in selected_groundtruths."
        )
      }
      
      wvec.gtruth <- alignGroundTruthToSmat(
        wvec.gtruth,
        Smat
      )
      
      # Keep the same convention as the optimization constraints.
      if (!isTRUE(all.equal(sum(wvec.gtruth), 100, tolerance = 1e-8))) {
        wvec.gtruth <- wvec.gtruth / sum(wvec.gtruth) * 100
      }
      
      actives_positions <- which(wvec.gtruth > 0)
      
      if (length(actives_positions) == 0) {
        stop("Ground truth contains no active bacteria.")
      }
      
      
      
      # Reference metabolic profile. deconvoluteCORE() computes the same dRef
      # internally; we retain this here for explicit simulation bookkeeping.
      dVec <- as.numeric(Smat %*% wvec.gtruth)
      names(dVec) <- rownames(Smat)
      
      
      # ----------------------------------------------------------------------
      # Output structure kept close to the original simulation framework
      # ----------------------------------------------------------------------
      
      deconvoluteOUTPUT <- list()
      deconvoluteOUTPUT[[expflag]] <- list()
      deconvoluteOUTPUT[[expflag]][[distrflag]] <- list()
      deconvoluteOUTPUT[[expflag]][[distrflag]][[iter]] <- list()
      
      current_output <- deconvoluteOUTPUT[[expflag]][[distrflag]][[iter]]
      
      
      scenario_delsets <- list(
        zero = integer(0),
        potentialIsEqActive = setdiff(seq_len(p), actives_positions),
        delSetIsEqActive = actives_positions
      )
      
      for (thr in distance_thresholds) {
        
        scenario_name <- paste0(
          "distbasedDelSet",
          sprintf("%03d", round(thr * 100))
        )
        
        scenario_delsets[[scenario_name]] <- generateDistBasedDelSet(
          SmatDIST = SmatDIST,
          W = actives_positions,
          distTHR = thr
        )
      }
      
      
      # ----------------------------------------------------------------------
      # Run all scenarios
      # ----------------------------------------------------------------------
      
      for (scenario_name in names(scenario_delsets)) {
        
        cat("case:", scenario_name, "\n")
        
        DelSet <- unique(
          scenario_delsets[[scenario_name]]
        )
        
        retained_positions <- setdiff(
          seq_len(p),
          DelSet
        )
        
        # Do not run optimization if deletion removed the entire dictionary.
        if (length(retained_positions) == 0) {
          
          current_output[[scenario_name]] <- list(
            status = "empty_dictionary",
            numOfSmatReducedCol = 0L,
            fractionDeleted = 1,
            MINS = rep(NA_real_, length(actives_positions)),
            SCORE = NA_real_
          )
          
          next
        }
        
        admissible_bacteria <- colnames(Smat)[retained_positions]
        
        res <- try(
          deconvoluteCORE(
            Smat = Smat,
            wRef = wvec.gtruth,
            admissible_bacteria = admissible_bacteria,
            maxit = maxit,
            solver = solver,
            dist_mat = SmatDIST,
            dist_threshold = groundtruth_distance_threshold
          ),
          silent = TRUE
        )
        
        if (inherits(res, "try-error")) {
          
          current_output[[scenario_name]] <- list(
            status = "try-error",
            error = as.character(res),
            numOfSmatReducedCol = length(retained_positions),
            fractionDeleted = length(DelSet) / p
          )
          
          next
        }
        
        difficulty <- Eval_Difficulties_Distance(
          p = p,
          SmatDIST = SmatDIST,
          delSet = DelSet,
          wTrue = wvec.gtruth
        )
        
        # Add simulation-specific difficulty descriptors to the standard
        # deconvolution result.
        res$status <- "ok"
        res$numOfSmatReducedCol <- difficulty$numOfSmatReducedCol
        res$fractionDeleted <- difficulty$fractionDeleted
        res$MINS <- difficulty$MINS
        res$SCORE <- difficulty$SCORE
        
        if (grepl("^distbasedDelSet", scenario_name)) {
          scenario_idx <- match(
            scenario_name,
            names(scenario_delsets)
          ) - 3L
          
          res$distanceThreshold <- distance_thresholds[scenario_idx]
        } else {
          res$distanceThreshold <- NA_real_
        }
        
        current_output[[scenario_name]] <- res
      }
      
      
      # Put modified iteration object back into the original nested structure.
      deconvoluteOUTPUT[[expflag]][[distrflag]][[iter]] <- current_output
      
      
      # ----------------------------------------------------------------------
      # Save one iteration per file, as in the previous workflow
      # ----------------------------------------------------------------------
      
      output_file <- file.path(
        pathForOutput,
        paste0(
          "deconvoluteOUTPUT_flag_",
          ExpFlag,
          "_distr_",
          distrtext,
          "_iter_",
          iteration,
          ".rda"
        )
      )
      
      save(
        deconvoluteOUTPUT,
        groundtruth_source,
        file = output_file
      )
      
      rm(deconvoluteOUTPUT, current_output)
      gc()
    }
    
    rm(valid_groundtruths, selected_groundtruths)
    gc()
  }
}

cat("\nAll requested simulations finished.\n")
```
