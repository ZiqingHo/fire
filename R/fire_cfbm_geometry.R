#' Squared distances for curves under the Brownian domain kernel
#'
#' @name fire_cfbm_geometry
#' @aliases fire_brownian_grid
#' @description Internal helpers used by \code{\link{fire}} to calculate
#'   distances between curves on a common one-dimensional grid when the
#'   centred fractional Brownian domain kernel has Hurst parameter 0.5.
#' @details For two curves with difference \eqn{v}, the squared distance for
#'   the unstandardised domain kernel is
#'   \deqn{\sum_{j=1}^{p-1} (v_{j+1}-v_j)^2/(t_{j+1}-t_j).}
#'   Standardising the domain kernel multiplies this distance by the
#'   root mean square of the entries of its unstandardised Gram matrix.
#'   Each curve is transformed once by dividing its adjacent increments by
#'   the corresponding grid divisors. The squared Euclidean distances between
#'   transformed rows then give the Brownian squared distances.
#'
#'   The grid checks account for numerical precision and the singular-value
#'   tolerance of the dense solver. A further check compares the difference
#'   between the mean levels of two curves with the distance between their
#'   transformed rows. If these checks fail, the caller uses the dense path.
#' @param kernels List of domain kernel functions. The fast path requires
#'   a single entry equal to \code{cfbm}.
#' @param kernels_params List of domain kernel parameters. The required
#'   Hurst parameter is 0.5.
#' @param dat_T List containing the ordered, strictly increasing numeric
#'   coordinates of the curve grid, as a vector or a one-column matrix.
#' @param std Logical scalar indicating whether the domain kernel is standardised.
#' @param p Number of coordinates per curve, at least two.
#' @returns
#' \itemize{
#'   \item \code{fire_brownian_grid()} returns a list with a numeric vector
#'     \code{divisor} of length \eqn{p-1}, or \code{NULL} for an ineligible grid
#'     or kernel specification.
#'   \item \code{fire_brownian_features()} returns a matrix with one row per
#'     curve and \eqn{p-1} columns, or \code{NULL} for unsuitable input. Its
#'     \code{curve_means} and \code{level_scale} attributes support the level check.
#'   \item \code{fire_brownian_levels_safe()} returns a single logical value.
#'   \item \code{fire_brownian_train_d2()} returns a square training-by-training
#'     matrix of squared distances. \code{fire_brownian_cross_d2()} returns a
#'     new-by-training matrix of squared distances. Both return \code{NULL} when
#'     features are unavailable or the distances fail a numerical check.
#' }
#' @examples
#' t <- c(0, 2, 4)
#' X <- rbind(c(2, 4, 7), c(1, 3, 5))
#' metric <- fire:::fire_brownian_grid(list(fire::cfbm), list(0.5), list(t),
#'                                    std = FALSE, p = ncol(X))
#' Z <- fire:::fire_brownian_features(X, metric)
#' fire:::fire_brownian_train_d2(Z)[1, 2]  # (0^2 + 1^2) / 2 = 0.5
#' @seealso \code{\link{fire}}, \code{\link{cfbm}}
#' @keywords internal
fire_brownian_grid <- function(kernels, kernels_params, dat_T, std, p) {
  if (length(kernels) != 1L || !identical(kernels[[1L]], cfbm) ||
      length(kernels_params) != 1L || length(dat_T) != 1L) return(NULL)
  hurst <- kernels_params[[1L]]
  grid <- dat_T[[1L]]
  if (!is.numeric(hurst) || length(hurst) != 1L || !isTRUE(hurst == 0.5) ||
      !is.logical(std) || length(std) != 1L || is.na(std) ||
      !is.numeric(grid) || is.object(grid) ||
      (!is.null(dim(grid)) && !(is.matrix(grid) && ncol(grid) == 1L)) ||
      length(grid) != p || p < 2L || any(!is.finite(grid))) return(NULL)
  grid <- as.numeric(grid)
  gaps <- diff(grid)
  span <- grid[p] - grid[1L]
  min_gap <- min(gaps)
  if (!is.finite(span) || min_gap < sqrt(.Machine$double.xmin) ||
      max(abs(grid)) > sqrt(.Machine$double.xmax / 4)) return(NULL)

  # ||C^+|| <= 4/min_gap for the weighted first-difference operator;
  # lambda_max(C) <= trace(C) = sum_i gap_i * i*(p-i)/p <= p*span/4.
  # Keep a margin above MASS::ginv's relative singular-value cutoff.
  eps <- .Machine$double.eps
  if (min_gap / span / p <= 2 * sqrt(eps)) return(NULL)

  # The package builds its grid distances from squared coordinates. If that
  # operation loses small separations through cancellation, use its dense path.
  # Integer coordinates in this range have exact squared-distance arithmetic.
  max_coord <- max(abs(grid))
  exact_squares <- max_coord <= 2^25 && all(grid == trunc(grid))
  if (!exact_squares && 16 * eps * (max_coord / min_gap)^2 *
      (1 + log(p)) > sqrt(eps)) {
    sq <- grid^2
    for (start in seq.int(1L, p, by = 64L)) {
      i <- seq.int(start, min(start + 63L, p))
      old_distance <- sqrt(abs(outer(sq[i], sq, "+") - 2 * tcrossprod(grid[i], grid)))
      exact_distance <- abs(outer(grid[i], grid, "-"))
      if (any(rowSums(abs(old_distance - exact_distance)) > min_gap * sqrt(eps) / 4))
        return(NULL)
    }
  }

  rms <- 1
  if (std) {
    # C is a sum of outer products of centred step functions. The squared
    # inner product of steps i <= j divided by p^2 is (i/p)^2 * (1-j/p)^2.
    # Prefix sums give the exact Frobenius-norm formula in linear work.
    fraction <- seq_len(p - 1L) / p
    left <- (gaps / span) * fraction^2
    right <- (gaps / span) * (1 - fraction)^2
    preceding <- c(0, cumsum(left)[-length(left)])
    rms <- span * sqrt(sum(right * (left + 2 * preceding)))
    if (!is.finite(rms) || rms < sqrt(.Machine$double.xmin) ||
        rms > sqrt(.Machine$double.xmax)) return(NULL)
  }
  list(divisor = sqrt(gaps / rms))
}

#' @rdname fire_cfbm_geometry
#' @param X Numeric matrix of finite curve values, one row per curve and
#'   one column per grid coordinate.
#' @param metric List returned by \code{fire_brownian_grid()} for this grid.
fire_brownian_features <- function(X, metric) {
  if (!is.numeric(X) || !is.matrix(X) || ncol(X) != length(metric$divisor) + 1L ||
      any(!is.finite(X)) || nrow(X) < 1L) return(NULL)
  if (is.integer(X)) storage.mode(X) <- "double"
  increments <- X[, -1L, drop = FALSE] - X[, -ncol(X), drop = FALSE]
  Z <- sweep(increments, 2L, metric$divisor, "/")
  if (any(!is.finite(Z))) return(NULL)
  attr(Z, "curve_means") <- rowMeans(X)
  attr(Z, "level_scale") <- sqrt(ncol(X)) / min(metric$divisor)
  Z
}

#' @rdname fire_cfbm_geometry
#' @param first,second Feature matrices from \code{fire_brownian_features()}
#'   on the same grid, in the order of the rows and columns of \code{d2}.
#' @param d2 Matrix of squared distances between rows of \code{first} and
#'   rows of \code{second}.
fire_brownian_levels_safe <- function(first, second, d2) {
  offsets <- outer(attr(first, "curve_means"), attr(second, "curve_means"), "-")
  magnitude <- abs(offsets) * attr(first, "level_scale") * .Machine$double.eps^0.25
  all(is.finite(magnitude)) && all(magnitude <= sqrt(d2))
}

#' @rdname fire_cfbm_geometry
#' @param features Training feature matrix from \code{fire_brownian_features()}.
fire_brownian_train_d2 <- function(features) {
  if (is.null(features)) return(NULL)
  d2 <- unname(as.matrix(stats::dist(features))^2)
  if (any(!is.finite(d2)) || !fire_brownian_levels_safe(features, features, d2))
    return(NULL)
  d2
}

#' @rdname fire_cfbm_geometry
#' @param training_features,new_features Feature matrices for the training and
#'   new curves, respectively, computed with the same \code{metric}.
fire_brownian_cross_d2 <- function(training_features, new_features) {
  if (is.null(training_features) || is.null(new_features)) return(NULL)
  origin <- colMeans(training_features)
  a <- sweep(training_features, 2L, origin, "-")
  b <- sweep(new_features, 2L, origin, "-")
  squared_norms <- outer(rowSums(b^2), rowSums(a^2), "+")
  d2 <- squared_norms - 2 * tcrossprod(b, a)
  if (any(!is.finite(d2))) return(NULL)

  # Near-coincident curves can lose all digits in the dot-product formula.
  uncertain <- which(d2 <= 8 * ncol(a) * .Machine$double.eps * squared_norms, arr.ind = TRUE)
  for (i in unique(uncertain[, 1L])) {
    j <- uncertain[uncertain[, 1L] == i, 2L]
    difference <- sweep(training_features[j, , drop = FALSE], 2L, new_features[i, ], "-")
    d2[i, j] <- rowSums(difference^2)
  }
  if (any(!is.finite(d2)) || !fire_brownian_levels_safe(new_features, training_features, d2))
    return(NULL)
  unname(d2)
}
