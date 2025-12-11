omp <- function(X, y, nonneg = TRUE, ncoef = NULL, maxit = 200, tol = 1e-5, ztol = 1e-12, verbose = TRUE) {
  norm2 <- function(x) {
    sqrt(sum(x^2)) / sqrt(length(x))
  }
  
  # Convert data to matrix if not already
  if (!is.matrix(X)) X <- as.matrix(X)
  if (!is.matrix(y)) y <- as.matrix(y)
  
  # Check that n_samples match
  if (nrow(X) != nrow(y)) {
    stop("X and y must have the same number of rows (samples)")
  }
  
  # By default set max number of coef to half of total possible
  if (is.null(ncoef)) ncoef <- ncol(X) %/% 2
  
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
    if (verbose) message("Norm of the response is less than convergence tolerance.")
    return(list(coef = coef, active = active, err = err[1], residual = residual, ypred = ypred))
  }
  
  # Convert tolerances to relative
  tol <- tol * ynorm
  ztol <- ztol * ynorm
  
  if (verbose) cat("\nIteration, relative error, number of non-zeros\n")
  
  # Main iteration
  active_track <- list()
  coefi_track <- list()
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
      if (verbose) message("All residual covariances are below threshold.")
      break
    }
    
    # Update active set
    if (!(i %in% active)) {
      active <- c(active, i)
      active_track[[it]] <- active
    }
    
    # Solve for new coefficients on active set
    if (nonneg) {
      coefi <- nnls(as.matrix(X[, active]), y)$x
    } else {
      coefi <- solve(t(as.matrix(X[, active])) %*% as.matrix(X[, active]), 
                     t(as.matrix(X[, active])) %*% y)
    }
    coefi_track[[it]] <- coefi
    coef[active] <- coefi
    
    # Update residual vector and error
    residual <- y - as.matrix(X[, active]) %*% coefi
    ypred <- y - residual
    err[it] <- norm2(residual) / ynorm
    
    # Print status
    if (verbose) cat(sprintf("%d, %.5f, %d\n", it, err[it], length(active)))
    
    # Check stopping criteria
    if (err[it] < tol || length(active) >= ncoef || it == maxit) break
  }
  
  # Return results as a list
  list(
    coef = coef,
    active = active,
    err = err[1:it],
    residual = residual,
    ypred = ypred,
    active_track = active_track,
    coefi_track = coefi_track,
    params = list(nonneg = nonneg, ncoef = ncoef, maxit = maxit, tol = tol, ztol = ztol)
  )
}
