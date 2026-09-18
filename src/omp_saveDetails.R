library(R6)

# Define the Result class
Result <- R6Class("Result",
                  public = list(
                    X = NULL,
                    y = NULL,
                    ypred = NULL,
                    residual = NULL,
                    coef = NULL,
                    active = NULL,
                    err = NULL,
                    active_track = NULL, 
                    coefi_track = NULL,
                    params = list(),
                    
                    initialize = function(...) {
                      params <- list(...)
                      self$params <- params
                    },
                    
                    update = function(coef, active, err, residual, ypred, active_track, coefi_track) {
                      self$coef <- coef
                      self$active <- active
                      self$err <- err
                      self$residual <- residual
                      self$ypred <- ypred
                      self$active_track <- active_track
                      self$coefi_track <- coefi_track
                    }
                  )
)

# Define the OMP function
# Define the custom OMP function from the previous conversion
omp <- function(X, y, nonneg = TRUE, ncoef = NULL, maxit = 200, tol = 1e-5, ztol = 1e-12, verbose = TRUE) {
  norm2 <- function(x) {
    return(sqrt(sum(x^2)) / sqrt(length(x)))
  }
  
  # Initialize result object
  result <- Result$new(nonneg = nonneg, ncoef = ncoef, maxit = maxit, tol = tol, ztol = ztol)
  if (verbose) {
    print(result$params)
  }
  
  # Convert data to matrix if not already
  if (!is.matrix(X)) {
    X <- as.matrix(X)
  }
  if (!is.matrix(y)) {
    y <- as.matrix(y)
  }
  
  # Check that n_samples match
  if (nrow(X) != nrow(y)) {
    print('X and y must have same number of rows (samples)')
    return(result)
  }
  
  # Store arrays in result object
  result$y <- y
  result$X <- X
  
  # By default set max number of coef to half of total possible
  if (is.null(ncoef)) {
    ncoef <- ncol(X) %/% 2
  }
  
  # Initialize variables
  X_transpose <- t(X)
  active <- integer(0)
  coef <- rep(0, ncol(X))
  residual <- y
  ypred <- rep(0, length(y))
  ynorm <- norm2(y)
  err <- rep(0, maxit)
  
  # Check if response has zero norm
  if (ynorm < tol) {
    if (verbose) {
      print('Norm of the response is less than convergence tolerance.')
    }
    result$update(coef, active, err[1], residual, ypred)
    return(result)
  }
  
  # Convert tolerances to relative
  tol <- tol * ynorm
  ztol <- ztol * ynorm
  
  if (verbose) {
    cat('\nIteration, relative error, number of non-zeros\n')
  }
  
  # Main iteration
  coefi_track<-list()
  active_track<-list()
  
  for (it in 1:maxit) {
    # Compute residual covariance vector and check threshold
    rcov <- X_transpose %*% residual
    if (nonneg) {
      i <- which.max(rcov)
      rc <- rcov[i]
    } else {
      i <- which.max(abs(rcov))
      rc <- abs(rcov[i])
    }
    if (rc < ztol) {
      if (verbose) {
        print('All residual covariances are below threshold.')
      }
      break
    }
    
    # Update active set
    if (!(i %in% active)) {
      active <- c(active, i)
      active_track[[it]]<-active
    }
    
    # Solve for new coefficients on active set
    if (nonneg) {
      coefi <- nnls(as.matrix(X[, active]), y)$x
     # coefi <-  lsqnonneg(as.matrix(X[, active]), as.vector(y))$x
    } else {
      coefi <- solve(t(as.matrix(X[, active])) %*% as.matrix(X[, active]), t(as.matrix(X[, active])) %*% y)
    }
    coefi_track[[it]]<-coefi
    coef[active] <- coefi
    
    # Update residual vector and error
    residual <- y - as.matrix(X[, active]) %*% coefi
    ypred <- y - residual
    err[it] <- norm2(residual) / ynorm
    
    # Print status
    if (verbose) {
      cat(sprintf('%d, %.5f, %d\n', it, err[it], length(active)))
    }
    
    # Check stopping criteria
    if (err[it] < tol) {
      if (verbose) {
        print('\nConverged.')
      }
      break
    }
    if (length(active) >= ncoef) {
      if (verbose) {
        print('\nFound solution with max number of coefficients.')
      }
      break
    }
    if (it == maxit) {
      if (verbose) {
        print('\nHit max iterations.')
      }
    }
  }
  
  result$update(coef, active, err[1:it], residual, ypred, active_track, coefi_track)
  return(result)
}

