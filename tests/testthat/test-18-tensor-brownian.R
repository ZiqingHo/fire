test_that("four tensor components reproduce Kronecker distances on irregular grids", {
  set.seed(1384)
  grid <- list(c(0, 0.5, 2, 4), c(1, 2, 5))
  kernels <- list(cfbm, cfbm)
  hurst <- list(0.5, 0.5)
  surface <- matrix(rnorm(12), 4, 3)
  train <- list(surface, surface + 2, matrix(rnorm(12), 4, 3))
  new <- list(surface, matrix(rnorm(12), 4, 3))
  alpha <- c(0.7, 1.6)

  for (std in c(FALSE, TRUE)) {
    cache <- fire_tensor_brownian_cache(train, kernels, hurst, grid, std, TRUE, 1e-12)
    expect_false(is.null(cache))
    grams <- gmat(kernels, hurst, grid, std = std)
    d <- fire_tensor_brownian_train(cache, alpha)
    dx <- fire_tensor_brownian_cross(cache, new, alpha)
    expect_equal(unname(d), unname(Kronecker_norm_mat(train, grams, alpha, cores = 1L)),
                 tolerance = 1e-11)
    expect_equal(unname(dx), unname(Kronecker_norm_cross(train, new, grams, alpha, cores = 1L)),
                 tolerance = 1e-11)
    expect_equal(as.numeric(d[1, 2]), 4, tolerance = 1e-12)
    expect_equal(as.numeric(dx[1, 1]), 0, tolerance = 1e-12)
    # The Kronecker routine can discard small products at extreme scales.
    expect_null(fire_tensor_brownian_train(cache, c(1e-8, 1e-8)))
    expect_null(fire_tensor_brownian_cross(cache, new, c(1e-8, 1e-8)))
  }

  make_cache <- function(k = kernels, h = hurst, t = grid, constant = TRUE) {
    fire_tensor_brownian_cache(train, k, h, t, TRUE, constant, 1e-12)
  }
  expect_null(make_cache(h = list(0.5, 0.25)))
  expect_null(make_cache(k = list(cfbm, rbf)))
  expect_null(make_cache(t = list(grid[[1]], c(1, 1, 2))))
  expect_null(make_cache(constant = FALSE))

  # Subtracting the first surface could erase the difference between 0 and 1.
  separated <- lapply(c(1e18, 0, 1), function(value) matrix(value, 4, 3))
  cache <- fire_tensor_brownian_cache(separated, kernels, hurst, grid, TRUE, TRUE, 1e-12)
  distances <- fire_tensor_brownian_train(cache, c(1, 1))
  expect_true(is.null(distances) || abs(distances[2, 3] - 1) < 1e-11)
  cross <- fire_tensor_brownian_cross(cache, separated[3], c(1, 1))
  expect_true(is.null(cross) || abs(cross[1, 2] - 1) < 1e-11)
})

test_that("tensor dispatch, predictions and legacy fits use consistent geometry", {
  set.seed(5307)
  X <- array(rnorm(4 * 3 * 8), c(4, 3, 8))
  train <- X[, , 1:6, drop = FALSE]
  test <- X[, , 7:8, drop = FALSE]
  y <- train[2, 1, ] + train[4, 3, ] / 2
  grid <- list(1:4, 1:3)
  controls <- list(cores = 1L, sample_id = 3L, maxiter = 5L, stop.eps = 1e3,
                   par_init = c(1, 0.7, 1))
  run <- function(control, h = 0.5) {
    fire::fire(train, y, grid, kernels = list(cfbm, cfbm), kernels_params = list(0.5, h),
               kernel_iprior = "rbf", iprior_param = 2, control = control)
  }
  automatic <- run(controls)
  dense <- run(c(controls, list(fast_brownian = FALSE)))
  expect_identical(attr(automatic, "solver", exact = TRUE), "brownian_tensor")
  expect_identical(attr(dense, "solver", exact = TRUE), "kronecker")
  expect_null(attr(run(controls, 0.75), "tensor_brownian_cache", exact = TRUE))
  expect_equal(fitted(automatic)$yhat, fitted(dense)$yhat, tolerance = 1e-6)
  expect_equal(predict(automatic, test)$yhat, predict(dense, test)$yhat, tolerance = 1e-6)

  restored <- unserialize(serialize(automatic, NULL))
  old <- automatic
  attr(old, "tensor_brownian_cache") <- NULL
  attr(old, "solver") <- NULL
  pred <- predict(restored, test, interval = TRUE)
  pred_old <- predict(old, test, interval = TRUE)
  expect_equal(pred$yhat, pred_old$yhat, tolerance = 1e-10)
  expect_equal(pred$CI, pred_old$CI, tolerance = 1e-10)
  expect_equal(fitted(restored, interval = TRUE)$CI, fitted(old, interval = TRUE)$CI,
               tolerance = 1e-10)
})
