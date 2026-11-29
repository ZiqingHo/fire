#' @title One EM start in the eigenbasis of the FIRE training kernel
#' @name fire_cfbm_em
#' @aliases brownian_em_start
#' @description Fits one set of initial parameter values for the Brownian
#' matrix solver. The unscaled training Gram matrix is fixed across EM
#' iterations, so all starts can use the same eigenvectors and response scores.
#' @param init A list with scalar entries \code{lambda} and \code{noise},
#' the starting kernel scale and noise standard deviation.
#' @param decomp The result of \code{eigen(B, symmetric = TRUE)} for the
#' unscaled training Gram matrix \code{B}, with eigenvectors in columns.
#' @param scores Numeric vector of training responses projected onto those
#' eigenvectors after applying the fit's intercept convention.
#' @param maxiter Positive integer giving the maximum number of EM iterations.
#' @param stop.eps Absolute tolerance for the change in marginal log likelihood.
#' @details The E-step starts with zero posterior means and unit variances.
#' Each truncated M-step starts at the original \code{init$lambda}.
#' After a log-likelihood decrease greater than 0.1, the trace includes the
#' last update and \code{niter} counts the preceding iterations.
#' @return A list containing the per-update kernel scales (\code{lambda}),
#' noise standard deviations (\code{noise}), marginal log likelihoods
#' (\code{mloglik}) and posterior weight column matrices in the original
#' observation coordinates (\code{w}). Other entries are \code{niter},
#' elapsed \code{duration}, \code{init_lambda}, \code{init_noise} and the
#' final change \code{diff.loglik}. Unsupported starting or iteration
#' settings and non-finite posterior updates can produce \code{NULL}.
#' The matrix fitter falls back to its dense solver if any start returns
#' \code{NULL} or raises an error.
#' @seealso \code{\link{fire}}, \code{\link{fire_cfbm_geometry}}
#' @keywords internal
#' @examples
#' B <- diag(c(1, 2, 3))
#' y <- c(1, -2, 1)
#' decomp <- eigen(B, symmetric = TRUE)
#' scores <- drop(crossprod(decomp$vectors, y))
#' fit <- fire:::brownian_em_start(list(lambda = 1, noise = 1),
#'                                 decomp, scores, maxiter = 3L, stop.eps = 1e-3)
#' fit$mloglik
brownian_em_start <- function(init, decomp, scores, maxiter, stop.eps) {
  start_time <- Sys.time()
  eig <- decomp$values
  n <- length(scores)
  if (length(init$lambda) != 1L || !is.finite(init$lambda) ||
      length(init$noise) != 1L || !is.finite(init$noise) || init$noise == 0 ||
      length(maxiter) != 1L || !is.finite(maxiter) || maxiter < 1L ||
      maxiter > .Machine$integer.max || maxiter != as.integer(maxiter) ||
      length(stop.eps) != 1L || !is.finite(stop.eps)) return(NULL)
  noise <- init$noise
  posterior_mean <- numeric(n)
  posterior_var <- rep(1, n)
  # Grow only for iterations reached; maxiter can be much larger than the
  # number of matrices the original fitting routine would actually return.
  lambda_trace <- noise_trace <- loglik <- numeric()
  weight_scores <- list()
  niter <- 0

  for (i in seq_len(maxiter)) {
    v <- noise^2
    moment <- posterior_var + posterior_mean^2
    # In this basis the M-step criterion is a quartic in lambda. Hold
    # the E-step moments fixed across the optimizer's trial evaluations.
    q0 <- 0.5 * sum(scores^2) / v + 0.5 * v * sum(moment)
    q1 <- sum(scores * eig * posterior_mean) / v
    q2 <- 0.5 * sum(eig^2 * moment) / v
    neg_q <- function(lambda) q0 - q1 * lambda^2 + q2 * lambda^4
    # Each truncated M-step in fire.matrix starts at this run's original lambda.
    opt <- stats::optim(init$lambda, neg_q, method = "L-BFGS-B",
                        control = list(maxit = 2L))
    lambda <- unname(opt$par)
    scaled_eig <- lambda^2 * eig
    v <- sqrt(sum((scores - scaled_eig * posterior_mean)^2 +
                    scaled_eig^2 * posterior_var) / sum(moment))
    if (!is.finite(v) || v <= 0) return(NULL)
    noise <- sqrt(v)
    d <- scaled_eig^2 / v + v
    posterior_var <- 1 / d
    posterior_mean <- (scaled_eig / v) * posterior_var * scores
    ll <- -0.5 * (n * log(2 * pi) + sum(log(d) + scores^2 / d))
    if (!is.finite(ll) || any(!is.finite(posterior_mean))) return(NULL)
    loglik[i] <- ll
    lambda_trace[i] <- lambda
    noise_trace[i] <- noise
    weight_scores[[i]] <- posterior_mean

    change <- if (i == 1L) ll else ll - loglik[i - 1L]
    # fire.matrix stores a decreasing last iterate but does not count it.
    if (i > 1L && ll < loglik[i - 1L] - 0.1) break
    niter <- niter + 1
    if (abs(change) < stop.eps) break
  }
  iter <- seq_len(i)
  weights <- decomp$vectors %*% do.call(cbind, weight_scores)
  list(lambda = lambda_trace[iter], noise = noise_trace[iter],
       mloglik = loglik[iter], niter = niter, duration = Sys.time() - start_time,
       w = lapply(iter, function(j) weights[, j, drop = FALSE]),
       init_lambda = init$lambda, init_noise = init$noise, diff.loglik = change)
}
