#' @title FIRE Model for Matrix Input
#' @rdname fire
#' @export
fire.matrix <- function(X, Y, dat_T,
                        kernels = list(cfbm), kernels_params = list(0.5),
                        kernel_iprior = 'cfbm', iprior_param = NULL,
                        control = list(),...) {

  # Set default control parameters
  con <- list(
    scale = TRUE,
    maxiter = 200,
    stop.eps = 1e-3,
    center = FALSE,
    std = TRUE,
    constant_h = FALSE,
    par_init = NULL,
    os_type = "Apple",
    cores = NULL,
    asymptote = TRUE,
    epsilon = 1,
    fast_brownian = TRUE,
    tol = 1e-12
  )
  # Override defaults with user-supplied control parameters
  con[names(control)] <- control

  scale = con$scale
  maxiter = con$maxiter
  stop.eps = con$stop.eps
  constant_h = con$constant_h
  center = con$center
  std = con$std
  par_init = con$par_init
  os_type = con$os_type
  cores = con$cores
  asymptote = con$asymptote
  epsilon = con$epsilon
  tol = con$tol

  # Input validation
  if (!is.matrix(X)) stop("X must be a matrix")
  if (nrow(X) != length(Y)) {
    stop("Number of rows in X (", nrow(X),
         ") must match length of Y (", length(Y), ")")
  }
  if (anyNA(X)) stop("NA values detected in X")
  if (anyNA(Y)) stop("NA values detected in Y")
  if (!kernel_iprior %in% c("cfbm", "rbf", "linear")) {
    stop("kernel_iprior must be one of: 'cfbm', 'rbf', 'linear'")
  }
  if(is.null(cores)) {
    cores <- if(interactive()) {
      max(1, parallel::detectCores() - 1)
    } else {
      1  # Default to 1 core during checking/examples
    }
  }
  cores <- min(cores, parallel::detectCores())
  # only work for without constant kernel term
  constant_g = FALSE

  intercept <- if(scale) mean(Y) else 0
  Y <- Y - intercept
  Ymean <- mean(Y)

  if(is.null(iprior_param)){
    if (kernel_iprior == 'cfbm') {
      iprior_param <- 0.5
    }else if(kernel_iprior == 'rbf'){
      iprior_param <- 1
    }else if(kernel_iprior == 'linear'){
      iprior_param <- 0
    }else if(kernel_iprior == 'poly'){
      iprior_param <- c(2, Ymean)
    }
  }

  N <- length(Y)
  d <- ncol(X)
  Index <- matrix(1:d, ncol = 1)

  if (!is.logical(con$fast_brownian) || length(con$fast_brownian) != 1L ||
      is.na(con$fast_brownian)) stop("control$fast_brownian must be TRUE or FALSE.")

  # Both solvers use the same observation kernel, starts and selection rule.
  prepare_fit <- function(nmat, spectral = FALSE) {
    base_gram <- iprior_base_gram(nmat, kernel_iprior, iprior_param)
    H.tilde <- base_gram
    if (kernel_iprior == "linear") H.tilde <- H.tilde + iprior_param
    if (constant_h) H.tilde <- 1 + H.tilde
    decomp <- if (spectral) eigen(H.tilde, symmetric = TRUE)
    if (asymptote) {
      # The original linear initializer excludes the fitting offset.
      same_init_gram <- kernel_iprior != "linear" || isTRUE(iprior_param == 0)
      initial <- if (spectral && same_init_gram) {
        iprior_initial_from_spectrum(decomp, Y, epsilon)
      } else {
        pre_initial(X, Y, dat_T, kernels, kernels_params, center = center, std = std,
                    Index = Index, kernel_iprior = kernel_iprior, iprior_param = iprior_param,
                    constant_g = constant_g, constant_h = constant_h, os_type = os_type,
                    cores = cores, sample_id = 1, epsilon = epsilon, base_gram = base_gram)
      }
      starts <- list(list(lambda = initial$lambda[1], noise = initial$lambda[2]),
                     list(lambda = initial$sigma[1], noise = initial$sigma[2]))
    } else if (is.null(par_init)) {
      starts <- list(list(lambda = 1, noise = 1))
    } else if (is.list(par_init)) {
      starts <- lapply(par_init, function(x) list(lambda = x[1], noise = x[2]))
    } else {
      starts <- list(list(lambda = par_init[1], noise = par_init[2]))
    }
    list(B = H.tilde, starts = starts, decomp = decomp)
  }

  # Function to run EM for a single initial point
  run_EM = function(init) {
    lambda = init$lambda
    noise = init$noise
    w = rep(0, N)
    W = diag(N)
    loglik = noise_est = lambda_est = c()
    w_est = list()

    # Start iteration
    niter = 0
    diff.loglik = 1
    start.time = Sys.time()

    pb <- txtProgressBar(min = 0, max = maxiter, style = 3)


    while (niter < maxiter) {
      ## Optimization wrt lambda
      res = optim(par = lambda, fn = Qfun_matrix,
                  X = X, Y = Y,
                  dat_T = dat_T, G = G,
                  kernels = kernels,kernels_params = kernels_params,
                  kernel_iprior = kernel_iprior, iprior_param = iprior_param,
                  noise = noise,
                  H.tilde = H.tilde,
                  Index = Index,
                  W = W, w = w, constant_g = constant_g, constant_h = constant_h,
                  os_type = os_type, cores = cores, tol = tol,
                  method = 'L-BFGS-B',
                  control = list(maxit = 2))

      lambda_new = lambda_est[niter + 1] = res$par

      # Update lambda
      H = lambda_new^2 * H.tilde
      eigen.H = eigen(H, symmetric = TRUE)
      U = eigen.H$values
      V = eigen.H$vectors

      # Update noise
      Hsq = V %*% (t(V) * U^2)
      Nnoise = crossprod(Y) - 2 * crossprod(Y, H %*% w) + sum(Hsq * W)
      Dnoise = sum(diag(W))
      noise = noise_est[niter + 1] = as.numeric(sqrt(sqrt(Nnoise / Dnoise)))

      # Update w and W
      d = (U^2) / (noise^2) + noise^2
      Vy.inv = tcrossprod(V %*% diag(1 / d), V)
      w = w_est[[niter + 1]] = (H %*% Vy.inv %*% Y) / (noise^2)
      W = Vy.inv + tcrossprod(w)

      # Update log-likelihood
      loglik[niter + 1] = -N / 2 * log(2 * pi) - 0.5 * crossprod(Y, Vy.inv) %*% Y - 0.5 * sum(log(d))

      # Check convergence
      if (niter == 0) {
        diff.loglik = loglik[niter + 1]
      } else {
        diff.loglik = loglik[niter + 1] - loglik[niter]
        if (loglik[niter + 1] < loglik[niter] - 0.1) break # numerical optimization may have rounding error
      }

      niter = niter + 1
      setTxtProgressBar(pb, niter)
      if (niter == maxiter | abs(diff.loglik) < stop.eps) break
    }

    close(pb)
    end.time = Sys.time()
    duration = end.time - start.time

    return(list(lambda = lambda_est, noise = noise_est,
                mloglik = loglik,
                niter = niter, duration = duration,
                w = w_est,
                init_lambda = init$lambda, init_noise = init$noise,
                diff.loglik = diff.loglik))
  }

  # A matrix row is one sampled curve. Only the exact Brownian domain
  # kernel on a numerically suitable grid can use weighted first differences.
  cache <- NULL
  if (con$fast_brownian && is.numeric(X) && is.null(dim(Y)) && N >= 2L &&
      length(os_type) == 1L && os_type %in% c("Apple", "Windows") &&
      length(cores) == 1L && is.finite(cores) && cores >= 1L &&
      all(is.finite(Y)) && all(is.finite(X))) {
    metric <- fire_brownian_grid(kernels, kernels_params, dat_T, std, d)
    if (!is.null(metric)) {
      features <- fire_brownian_features(X, metric)
      nmat <- if (!is.null(features)) fire_brownian_train_d2(features)
      if (!is.null(nmat)) {
        candidate <- tryCatch({
          setup <- prepare_fit(nmat, spectral = TRUE)
          scores <- drop(crossprod(setup$decomp$vectors, Y))
          lapply(setup$starts, brownian_em_start, decomp = setup$decomp,
                 scores = scores, maxiter = maxiter, stop.eps = stop.eps)
        }, error = function(e) NULL)
        if (length(candidate) && !any(vapply(candidate, is.null, logical(1)))) {
          results <- candidate
          init_points <- setup$starts
          cache <- list(B = setup$B, nmat = nmat, metric = metric, features = features)
        }
      }
    }
  }

  if (is.null(cache)) {
    G <- gmat(kernels = kernels, kernels_params = kernels_params, dat = dat_T,
              center = center, std = std)
    nmat <- Kronecker_norm_mat(X = X, G = G, alpha = c(1), constant = constant_g,
                               Index = Index, os_type = os_type, cores = cores,
                               sample_id = 1, tol = tol)
    setup <- prepare_fit(nmat)
    H.tilde <- setup$B
    init_points <- setup$starts
    results <- lapply(init_points, run_EM)
  }

  # Select the result with the maximum log-likelihood
  max_loglik_index = which.max(sapply(results, function(res) max(res$mloglik, na.rm = TRUE)))
  best_result = results[[max_loglik_index]]

  # Add chosen initial values to the final result
  best_result$init_lambda = init_points[[max_loglik_index]]$lambda
  best_result$init_noise = init_points[[max_loglik_index]]$noise

  # Add convergence status
  best_result$converged <- best_result$niter < maxiter && abs(best_result$diff.loglik) < stop.eps

  # Print convergence message
  if(best_result$converged) {
    message(sprintf(
      "Converged in %d iterations (mlogLik: %.3f, tol: %.1e)",
      best_result$niter,
      tail(best_result$mloglik, 1),
      stop.eps
    ))
  } else {
    if(best_result$niter < maxiter) {
      warning(sprintf(
        "Stopped early at iteration %d/%d despite non-decreasing mlogLik.
        Possible convergence to saddle point or very flat region.
        Final mlogLik: %.3f (rel. change: %.1e)",
        best_result$niter,
        maxiter,
        tail(best_result$mloglik, 1),
        abs(best_result$diff.loglik)
      ))
    } else {
      warning(sprintf(
        "Did not converge after %d iterations (final rel. change: %.1e)",
        maxiter,
        abs(best_result$diff.loglik)
      ))
    }
  }

  # Return structured result
  output <- structure(
    best_result,
    class = c("fire_matrix"),
    input_type = "matrix",
    dimensions = dim(X),
    call = match.call(),
    timestamp = Sys.time(),
    solver = if (is.null(cache)) "dense" else "brownian",
    training_data = X,
    original_response = Y,
    kernels = kernels,
    kernels_params = kernels_params,
    kernel_iprior = kernel_iprior,
    iprior_param = iprior_param,
    constant_g = constant_g,
    constant_h = constant_h,
    dat_T = dat_T,
    center = center,
    std = std,
    os_type = os_type,
    cores = cores,
    intercept = intercept,
    convergence = list(
      converged = best_result$converged,
      niter = best_result$niter,
      maxiter = maxiter,
      tolerance = stop.eps,
      final_change = abs(best_result$diff.loglik)
    )
  )
  if (!is.null(cache)) attr(output, "brownian_cache") <- cache
  output

}

# Keep Qfun_matrix as an unexported internal function in the same file
Qfun_matrix <- function(X, Y, dat_T, G, kernels, kernels_params,
                        kernel_iprior, iprior_param, lambda, noise,
                        H.tilde = NULL, Index, W, w, constant_g = TRUE, constant_h = FALSE,
                        os_type = "Apple", cores = NULL, tol = 1e-12) {

  # sample size
  N = length(Y)

  # use cfbm to construct gram matrix H without scale parameter tau
  if(is.null(H.tilde)){
    nmat = Kronecker_norm_mat(X = X, G = G,
                              alpha = c(1), constant = constant_g,
                              Index = Index,  os_type = os_type, cores = cores, sample_id = 1, tol = tol)
    # Generate Gram matrix based on I-prior kernel choice
    if (kernel_iprior == 'cfbm') {
      if (is.null(iprior_param)) {
        iprior_param <- 0.5
      }
      H.tilde <- cfbm_rkhs_kron(nmat = nmat, Hurst = iprior_param)
    } else if (kernel_iprior == 'rbf') {
      if (is.null(iprior_param)) {
        iprior_param <- 1
      }
      H.tilde <- rbf_rkhs_kron(nmat = nmat, lengthscale = iprior_param)
    } else if (kernel_iprior == 'linear') {
      if (is.null(iprior_param)) {
        iprior_param <- 0
      }
      H.tilde <- nmat + iprior_param
    }else if (kernel_iprior == 'poly'){
      if (is.null(iprior_param)) {
        iprior_param <- c(2, mean(Y))
      }
      H.tilde <- (nmat + iprior_param[2])^iprior_param[1]
    } else {
      stop(paste("Unsupported kernel_iprior:", kernel_iprior,
                 "- must be 'cfbm', 'rbf', 'linear' or 'poly"))
    }
    if(constant_h){
      H.tilde <- 1 + H.tilde
    }
    }



  H = lambda^2 * H.tilde
  H.eigen = eigen(H, symmetric = T)
  U = H.eigen$values
  V = H.eigen$vectors
  d = (U^2)/(noise^2) + noise^2 #eigenvalues of V_y
  Vy = tcrossprod(V%*%diag(d),V)
  Q = - 0.5 * sum(Y^2)/(noise^2) + crossprod(Y,H%*%w)/(noise^2) - 0.5*sum(Vy*W)

  return(-Q) # negative for maximization
}
