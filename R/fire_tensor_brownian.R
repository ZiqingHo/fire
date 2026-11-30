# With constant_g, each mode has Gram matrix J + alpha^2 G. Its inverse
# quadratic form is the squared mean plus weighted squared increments / alpha^2.
# The product of two such forms gives a level, two margins and an interaction.
fire_tensor_brownian_cache <- function(X, kernels, kernels_params, dat_T, std,
                                       constant_g, tol = 1e-12) {
  if (!isTRUE(constant_g) || !isTRUE(tol == 1e-12) || length(kernels) != 2L ||
      length(kernels_params) != 2L || length(dat_T) != 2L ||
      !is.list(X) || !length(X) || !is.matrix(X[[1L]]) || !is.numeric(X[[1L]])) return(NULL)

  dims <- dim(X[[1L]])
  metrics <- lapply(1:2, function(j) {
    fire_brownian_grid(kernels[j], kernels_params[j], dat_T[j], std, dims[j])
  })
  if (any(vapply(metrics, is.null, logical(1)))) return(NULL)
  divisors <- lapply(metrics, `[[`, "divisor")

  # Bounds on the nonconstant eigenvalues of the standardised or raw G:
  # lambda_min >= min(gap)/4 and lambda_max <= trace(G), with gap in the
  # metric's units. The separate constant eigenvalue of J is the grid size.
  bounds <- vapply(divisors, function(d) {
    p <- length(d) + 1L
    j <- seq_along(d)
    c(min(d^2) / 4, sum(d^2 * (j / p) * (p - j)))
  }, numeric(2))
  if (any(!is.finite(bounds)) || any(bounds <= 0)) return(NULL)

  origin <- X[[1L]]
  storage.mode(origin) <- "double"
  features <- fire_tensor_brownian_features(X, origin, divisors)
  if (is.null(features)) return(NULL)
  parts <- lapply(features, function(z) unname(as.matrix(stats::dist(z))^2))
  parts <- fire_tensor_brownian_refine(parts, X, X, features, features, divisors, training = TRUE)
  if (is.null(parts)) return(NULL)
  list(origin = origin, divisors = divisors, bounds = bounds,
       train = X, parts = parts)
}

fire_tensor_brownian_features <- function(X, origin, divisors) {
  dims <- dim(origin)
  valid <- function(z) is.matrix(z) && is.numeric(z) && identical(dim(z), dims) &&
    all(is.finite(z))
  if (!is.list(X) || !length(X) || !all(vapply(X, valid, logical(1)))) return(NULL)
  nr <- dims[1L]
  u <- divisors[[1L]]
  v <- divisors[[2L]]
  uv <- outer(u, v)
  if (any(!is.finite(uv)) || any(uv <= 0)) return(NULL)

  # A common origin removes large shared backgrounds. Keep the translated
  # magnitude to detect pairs that need to be differenced before transformation.
  features <- lapply(X, function(surface) {
    z <- surface - origin
    c(fire_tensor_brownian_transform(z, u, v, uv), max(abs(z)))
  })
  z <- do.call(rbind, features)
  if (any(!is.finite(z))) return(NULL)
  blocks <- list(level = z[, 1L, drop = FALSE],
                 row = z[, 1L + seq_along(u), drop = FALSE],
                 column = z[, nr + seq_along(v), drop = FALSE],
                 mixed = z[, nr + length(v) + seq_along(uv), drop = FALSE])
  attr(blocks, "magnitude") <- z[, ncol(z)]
  blocks
}

fire_tensor_brownian_transform <- function(z, u, v, uv) {
  dz <- z[-1L, , drop = FALSE] - z[-nrow(z), , drop = FALSE]
  mixed <- (dz[, -1L, drop = FALSE] - dz[, -ncol(z), drop = FALSE]) / uv
  c(mean(z), diff(rowMeans(z)) / u, diff(colMeans(z)) / v, mixed)
}

fire_tensor_brownian_refine <- function(parts, left, right, a, b, divisors, training) {
  if (any(vapply(parts, function(z) any(!is.finite(z)), logical(1)))) return(NULL)
  u <- divisors[[1L]]
  v <- divisors[[2L]]
  uv <- outer(u, v)
  # Bounds on the norm of each transform applied to a surface with max norm 1.
  # When a block difference is small compared with the two transformed inputs,
  # subtract the native surfaces first, as in rkhs_norm_kron().
  bounds <- c(1, 2 * sqrt(sum(1 / u^2)), 2 * sqrt(sum(1 / v^2)),
              4 * sqrt(sum(1 / uv^2)))
  if (any(!is.finite(bounds))) return(NULL)
  magnitude <- outer(attr(a, "magnitude"), attr(b, "magnitude"), pmax)
  near <- matrix(FALSE, length(left), length(right))
  for (k in seq_along(parts)) {
    near <- near | sqrt(parts[[k]]) < sqrt(.Machine$double.eps) * bounds[k] * magnitude
  }
  if (training) near[lower.tri(near, diag = TRUE)] <- FALSE
  pairs <- which(near, arr.ind = TRUE)
  if (!nrow(pairs)) return(parts)
  widths <- c(1L, length(u), length(v), length(uv))
  block <- rep(seq_along(parts), widths)
  for (k in seq_len(nrow(pairs))) {
    i <- pairs[k, 1L]
    j <- pairs[k, 2L]
    delta <- as.double(left[[i]]) - right[[j]]
    z <- fire_tensor_brownian_transform(delta, u, v, uv)
    corrected <- drop(rowsum(z^2, block, reorder = FALSE))
    if (any(!is.finite(corrected))) return(NULL)
    for (h in seq_along(parts)) {
      parts[[h]][i, j] <- corrected[h]
      if (training) parts[[h]][j, i] <- corrected[h]
    }
  }
  parts
}

fire_tensor_brownian_weights <- function(cache, alpha) {
  if (is.null(cache) || !is.numeric(alpha) || !length(alpha) ||
      length(alpha) > 2L || any(!is.finite(alpha))) return(NULL)
  scale <- rep_len(as.numeric(alpha), 2L)^2
  modes <- rbind(dim(cache$origin), sweep(cache$bounds, 2L, scale, "*"))
  if (any(!is.finite(modes)) || any(modes <= 0)) return(NULL)
  # Lambda_inv drops eigenvalue products <= 1e-12 of the largest one. Use
  # the ordinary solver whenever the bounds cannot rule out that truncation.
  lower <- apply(modes, 2L, min)
  upper <- apply(modes, 2L, max)
  if (!is.finite(prod(upper)) || prod(lower) < 1 / .Machine$double.xmax ||
      prod(lower / upper) <= 2e-12) return(NULL)
  weights <- c(1, 1 / scale, 1 / scale[1L] / scale[2L])
  if (all(is.finite(weights)) && all(weights > 0)) weights else NULL
}

fire_tensor_brownian_combine <- function(parts, weights) {
  d2 <- parts$level + weights[2L] * parts$row + weights[3L] * parts$column +
    weights[4L] * parts$mixed
  if (all(is.finite(d2))) d2 else NULL
}

fire_tensor_brownian_train <- function(cache, alpha) {
  weights <- fire_tensor_brownian_weights(cache, alpha)
  if (is.null(weights)) return(NULL)
  fire_tensor_brownian_combine(cache$parts, weights)
}

fire_tensor_brownian_cross <- function(cache, new_list, alpha) {
  weights <- fire_tensor_brownian_weights(cache, alpha)
  if (is.null(weights)) return(NULL)
  features <- fire_tensor_brownian_features(new_list, cache$origin, cache$divisors)
  if (is.null(features)) return(NULL)
  train_features <- fire_tensor_brownian_features(cache$train, cache$origin, cache$divisors)
  # Compute cross distances without subtracting large Gram matrix entries.
  parts <- Map(function(train, new) {
    d2 <- matrix(0, nrow(new), nrow(train))
    for (i in seq_len(nrow(new))) {
      d2[i, ] <- rowSums(sweep(train, 2L, new[i, ], "-")^2)
    }
    d2
  }, train_features, features)
  parts <- fire_tensor_brownian_refine(parts, new_list, cache$train, features, train_features,
                                      cache$divisors, training = FALSE)
  if (is.null(parts)) return(NULL)
  fire_tensor_brownian_combine(parts, weights)
}
