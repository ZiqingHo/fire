#' Predict Method for FIRE Models
#'
#' @description
#' Obtain predictions from FIRE models for either matrix or tensor input data.
#'
#' @param object A model object of class \code{fire_matrix} or \code{fire_tensor}.
#' @param newdata New data for prediction.
#' @param Ynew Optional true response values for test set evaluation.
#' @param interval Logical indicating whether to compute the credibility intervals for the predicted values
#' @param level Significance level for the intervals, between 0 and 1.
#' @param ... Not used.
#'
#' @return A list of class \code{fire_prediction} containing:
#' \itemize{
#'   \item \code{yhat}: Predicted values
#'   \item \code{y.actual}: True values (if \code{Ynew} provided)
#'   \item \code{test_metrics}: RMSE and residuals (if \code{Ynew} provided)
#'   \item \code{model}: Reference to the original model
#'   \item \code{CI}: A list with \code{upper}, \code{lower}, and \code{level} for intervals.
#' }
#'
#' @seealso \code{\link{fire}}
#' @examples
#' # For matrix input
#' data(Manure)
#' mod <- fire(X = Manure$absorp[1:5, ], Y = Manure$y$DM[1:5],
#'             dat_T = list(1:700), control = list(stop.eps = 2, maxiter = 4))
#' predict(mod, newdata = Manure$absorp[6:10, ])
#'
#' # For tensor input
#' data(Housing)
#' dat_T <- list(T1 = 1:4, T2 = 1:9)
#' mod <- fire(X = Housing$X[1:5,,], Y = Housing$y[1:5,2],
#'             kernels = list(kronecker_delta, kronecker_delta),
#'             kernels_params = list(NA, NA),
#'             dat_T = dat_T, control = list(stop.eps = 2, maxiter = 4))
#' predict(mod, newdata = Housing$X[6:10,,])
#' @name predict.fire
NULL

#' @rdname predict.fire
#' @method predict fire_matrix
#' @export
predict.fire_matrix <- function(object, newdata, Ynew = NULL,
                                interval = FALSE, level = 0.05, ...) {
  # Extract components from model object
  X_train <- attr(object, "training_data")
  Y_train <- attr(object, "original_response")
  w <- object$w[[length(object$w)]]
  lambda <- tail(object$lambda, 1)

  # Get parameters from object attributes
  kernels <- attr(object, "kernels")
  kernels_params <- attr(object, "kernels_params")
  kernel_iprior <- attr(object, "kernel_iprior")
  iprior_param <- attr(object, "iprior_param")
  constant_g <- attr(object, "constant_g")
  constant_h <- attr(object, "constant_h")
  dat_T <- attr(object, "dat_T")
  center <- attr(object, "center")
  std <- attr(object, "std")
  os_type <- attr(object, "os_type")
  cores <- attr(object, "cores")
  intercept <- ifelse(is.null(attr(object, "intercept")), 0, attr(object, "intercept"))

  # Validate newdata
  if (!is.matrix(newdata)) newdata <- as.matrix(newdata)
  if (ncol(newdata) != ncol(X_train)) {
    stop("New data must have ", ncol(X_train), " columns matching training data")
  }
  if (!is.null(Ynew) && length(Ynew) != nrow(newdata)) {
    stop("Ynew length must match number of rows in newdata")
  }

  cache <- attr(object, "brownian_cache", exact = TRUE)
  if (!is.null(cache) && is.numeric(newdata) && nrow(newdata) > 0L && all(is.finite(newdata))) {
    features <- fire_brownian_features(newdata, cache$metric)
    nmat.cross <- fire_brownian_cross_d2(cache$features, features)
  } else {
    nmat.cross <- NULL
  }
  if (!is.null(nmat.cross)) {
    nmat <- cache$nmat
  } else {
    cache <- NULL
    # Reconstruct dimensions
    d <- ncol(X_train)
    Index <- matrix(1:d, ncol = 1)

    # Construct kernel matrices
    G <- gmat(kernels = kernels,
              kernels_params = kernels_params,
              dat = dat_T,
              center = center, std = std)

    nmat <- Kronecker_norm_mat(X = X_train,
                               G = G,
                               alpha = c(1),
                               constant = constant_g,
                               Index = Index,
                               os_type = os_type, cores = cores,
                               sample_id = 1)

    nmat.cross <- Kronecker_norm_cross(Xtrain = X_train,
                                       Xnew = newdata,
                                       G = G,
                                       alpha = c(1),
                                       constant = constant_g,
                                       Index = Index,
                                       os_type = os_type, cores = cores,
                                       sample_id = 1)
  }

  # Generate cross kernel matrix
  if (kernel_iprior == 'cfbm') {
    if (is.null(iprior_param)) iprior_param <- 0.5
    Hcross.tilde <- cfbm_rkhs_kron_cross(nmat = nmat,
                                         nmat_cross = nmat.cross,
                                         Hurst = iprior_param)
  } else if (kernel_iprior == 'rbf') {
    if (is.null(iprior_param)) iprior_param <- 1
    Hcross.tilde <- rbf_rkhs_kron_cross(nmat_cross = nmat.cross,
                                        lengthscale = iprior_param)
  } else if (kernel_iprior == 'linear') {
    Hcross.tilde <- nmat.cross + iprior_param
  }else if (kernel_iprior == 'poly'){
    Hcross.tilde <- (nmat.cross  + iprior_param[2])^iprior_param[1]
    }


  if(constant_h){
    Hcross.tilde <- 1 + Hcross.tilde
  }
  # Calculate predictions
  Ypred <- as.vector(intercept + lambda^2 * Hcross.tilde %*% w)

  # Construct confidence band
  if(interval){
    noise <- tail(object$noise, 1)
    z <- qnorm(1 - level/2)
    sigma2 <- noise^2
    Hcross <- lambda^2 * Hcross.tilde

    if (!is.null(cache)) {
      H.tilde <- cache$B
    } else {
      # Generate Gram matrix
      if (kernel_iprior == 'cfbm') {
        if (is.null(iprior_param)) iprior_param <- 0.5
        H.tilde <- cfbm_rkhs_kron(nmat = nmat, Hurst = iprior_param)
      } else if (kernel_iprior == 'rbf') {
        if (is.null(iprior_param)) iprior_param <- 1
        H.tilde <- rbf_rkhs_kron(nmat = nmat, lengthscale = iprior_param)
      } else if (kernel_iprior == 'linear') {
        H.tilde <- nmat + iprior_param
      } else if (kernel_iprior == 'poly'){
        H.tilde <- (nmat + iprior_param[2])^iprior_param[1]
      }

      if(constant_h){
        H.tilde <- 1 + H.tilde
      }
    }
    H <- lambda^2 * H.tilde
    n <- length(Y_train)
    Psi <- diag(n)/sigma2
    Vy <- H %*% H %*% Psi + Psi
    Vy.inv <- solve(Vy)
    Sigma.new <- (Hcross) %*% (Psi - Psi %*% H %*% Vy.inv %*% t(H) %*% Psi) %*% t(Hcross) + sigma2
    se <- sqrt(diag(Sigma.new))
    upper <- Ypred + z * se
    lower <- Ypred - z * se
  }


  # Create comprehensive output object
  result <- structure(
    list(
      yhat = Ypred,
      y.actual = Ynew,
      newdata = newdata,
      model = object,
      test_metrics = if (!is.null(Ynew)) {
        test_residuals <- Ynew - Ypred
        list(
          rmse = sqrt(mean(test_residuals^2)),
          residuals = test_residuals
        )
      },
      CI = if(interval){
        list(upper = upper, lower = lower, level = level)
      }
    ),
    class = c("fire_prediction", "list")
  )

  # Print output automatically when not assigned
  if (sys.nframe() == 1) {
    print(result)
    return(invisible(result))
  }

  return(result)
}

#' @rdname predict.fire
#' @method predict fire_tensor
#' @export
predict.fire_tensor <- function(object, newdata, Ynew = NULL,
                                interval = FALSE, level = 0.05, ...) {
  # Extract components from model object
  X_train <- attr(object, "training_data")
  Y_train <- attr(object, "original_response")
  w <- object$w[[length(object$w)]]
  alpha <- tail(object$alpha, 1)
  tau <- tail(object$tau, 1)

  # Get parameters from object attributes
  kernels <- attr(object, "kernels")
  kernels_params <- attr(object, "kernels_params")
  kernel_iprior <- attr(object, "kernel_iprior")
  iprior_param <- attr(object, "iprior_param")
  constant_g <- attr(object, "constant_g")
  constant_h <- attr(object, "constant_h")
  dat_T <- attr(object, "dat_T")
  center <- attr(object, "center")
  std <- attr(object, "std")
  os_type <- attr(object, "os_type")
  cores <- attr(object, "cores")
  sample_id <- attr(object, "sample_id")
  intercept <- ifelse(is.null(attr(object, "intercept")), 0, attr(object, "intercept"))

  alpha_params = rep(alpha, length(kernels))

  cache <- attr(object, "tensor_brownian_cache", exact = TRUE)
  nmat <- NULL
  nmat.cross <- NULL
  if (!is.null(cache)) {
    nmat <- fire_tensor_brownian_train(cache, alpha_params)
    if (!is.null(nmat)) {
      samples <- if (is.list(newdata)) newdata else tensor_sample(newdata, sample_id)
      nmat.cross <- fire_tensor_brownian_cross(cache, samples, alpha_params)
    }
  }
  if (is.null(nmat.cross)) {
    Index <- create_index_matrix(dat_T)
    G <- gmat(kernels, kernels_params, dat_T, center = center, std = std)
    nmat <- Kronecker_norm_mat(X_train, G, alpha_params, constant = constant_g,
                               Index = Index, os_type = os_type, cores = cores,
                               sample_id = sample_id)
    nmat.cross <- Kronecker_norm_cross(X_train, newdata, G, alpha_params,
                                       constant = constant_g, Index = Index,
                                       os_type = os_type, cores = cores, sample_id = sample_id)
  }

  # Generate cross kernel matrix
  if (kernel_iprior == 'cfbm') {
    if (is.null(iprior_param)) iprior_param <- 0.5
    Hcross.tilde <- cfbm_rkhs_kron_cross(nmat = nmat,
                                         nmat_cross = nmat.cross,
                                         Hurst = iprior_param)
  } else if (kernel_iprior == 'rbf') {
    if (is.null(iprior_param)) iprior_param <- 1
    Hcross.tilde <- rbf_rkhs_kron_cross(nmat_cross = nmat.cross,
                                        lengthscale = iprior_param)
  } else if (kernel_iprior == 'linear') {
    Hcross.tilde <- nmat.cross + iprior_param
  }else if (kernel_iprior == 'poly'){
    Hcross.tilde <- (nmat.cross  + iprior_param[2])^iprior_param[1]
  }

  if(constant_h){
    Hcross.tilde <- 1 + Hcross.tilde
  }
  # Calculate predictions
  Ypred <- as.vector(intercept + tau^2 * Hcross.tilde %*% w)


  if(interval){
    noise <- tail(object$noise, 1)
    z = qnorm(1 - level/2)
    sigma2 = noise^2
    Hcross = tau^2 * Hcross.tilde

    # Generate Gram matrix
    if (kernel_iprior == 'cfbm') {
      if (is.null(iprior_param)) iprior_param <- 0.5
      H.tilde <- cfbm_rkhs_kron(nmat = nmat, Hurst = iprior_param)
    } else if (kernel_iprior == 'rbf') {
      if (is.null(iprior_param)) iprior_param <- 1
      H.tilde <- rbf_rkhs_kron(nmat = nmat, lengthscale = iprior_param)
    } else if (kernel_iprior == 'linear') {
      H.tilde <- nmat + iprior_param
    } else if (kernel_iprior == 'poly'){
      H.tilde <- (nmat + iprior_param[2])^iprior_param[1]
    }

    if(constant_h){
      H.tilde <- 1 + H.tilde
    }
    H <- tau^2 * H.tilde
    n <- length(Y_train)
    Psi <- diag(n)/sigma2
    Vy <- H %*% H %*% Psi + sigma2 * diag(n)
    Vy.inv <- solve(Vy)
    Sigma.new <- (Hcross) %*% (Psi - Psi %*% H %*% Vy.inv %*% t(H) %*% Psi) %*% t(Hcross) + sigma2
    se <- sqrt(diag(Sigma.new))
    upper <- Ypred + z * se
    lower <- Ypred - z * se
  }

  # Create comprehensive output object
  result <- structure(
    list(
      yhat = Ypred,
      y.actual = Ynew,
      newdata = newdata,
      model = object,
      test_metrics = if (!is.null(Ynew)) {
        test_residuals <- Ynew - Ypred
        list(
          rmse = sqrt(mean(test_residuals^2)),
          residuals = test_residuals
        )
      },
      CI = if(interval){
          list(upper = upper, lower = lower, level = level)
          }
    ),
    class = c("fire_prediction", "list")
  )

  # Print output automatically when not assigned
  if (sys.nframe() == 1) {
    print(result)
    return(invisible(result))
  }

  return(result)
}


#' Print FIRE Predictions
#'
#' @description
#' Summarizes prediction results for \code{fire_prediction} objects.
#'
#' @param x A \code{fire_prediction} object.
#' @param ... Not used.
#'
#' @return Invisibly returns the input object.
#' @method print fire_prediction
#' @seealso \code{\link{predict.fire}}
#' @export
print.fire_prediction <- function(x, ...) {
  cat("FIRE Model Predictions\n")
  cat("----------------------\n")
  cat(sprintf("Number of predictions: %d\n", length(x$yhat)))
  if (!is.null(x$test_metrics)) {
    cat(sprintf("Test RMSE: %.5f\n", x$test_metrics$rmse))
  }

  if(!is.null(x$CI)){
    lower <- x$CI$lower
    upper <- x$CI$upper
    result <- data.frame(lower, x$yhat, upper)
    lower.name <- paste0(x$CI$level / 2 * 100, "%")
    upper.name <- paste0((1 - x$CI$level / 2) * 100, "%")
    names(result) <- c(lower.name, "Mean", upper.name)
    index <- min(length(x$yhat), 6)
    cat("\nPredicted values:\n")
    print(result[seq_len(index),])
  }else{
  if (length(x$yhat) > 6) {
    cat("\nFirst 6 predicted values:\n")
    print(head(x$yhat))
    cat(sprintf("[... %d more values not shown]\n", length(x$yhat) - 6))
  }else{
    cat("\nThe",length(x$yhat) , "predicted values:\n")
    print(head(x$yhat))
    }
  }
  invisible(x)
}
