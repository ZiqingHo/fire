test_that("Brownian matrix fitting dispatches automatically and survives serialization", {
  set.seed(917)
  curves <- matrix(rnorm(72), nrow = 12)
  response <- curves[1:10, 2] - curves[1:10, 4] + seq_len(10) / 10
  train <- curves[1:10, , drop = FALSE]
  test <- curves[11:12, , drop = FALSE]
  grid <- list(seq_len(ncol(curves)))
  controls <- list(cores = 1L, maxiter = 50L, stop.eps = 1e-2)

  automatic <- fire::fire(train, response, grid, control = controls)
  controls$fast_brownian <- FALSE
  dense <- fire::fire(train, response, grid, control = controls)
  expect_false(is.null(attr(automatic, "brownian_cache", exact = TRUE)))
  expect_null(attr(dense, "brownian_cache", exact = TRUE))
  expect_equal(fitted(automatic)$yhat, fitted(dense)$yhat, tolerance = 1e-6)
  predicted <- predict(automatic, newdata = test)$yhat
  expect_equal(predicted, predict(dense, newdata = test)$yhat, tolerance = 1e-6)

  restored <- unserialize(serialize(automatic, NULL))
  expect_identical(predict(restored, newdata = test)$yhat, predicted)
})

test_that("other domain kernels retain the dense matrix solver", {
  set.seed(816)
  curves <- matrix(rnorm(35), nrow = 7)
  grid <- list(seq_len(ncol(curves)))
  y <- rnorm(nrow(curves))
  controls <- list(cores = 1L, maxiter = 10L, stop.eps = 1e3)
  for (domain in list(list(fire::cfbm, 0.7), list(fire::rbf, 1))) {
    fit <- fire::fire(curves, y, grid, kernels = list(domain[[1L]]),
                      kernels_params = list(domain[[2L]]), control = controls)
    expect_null(attr(fit, "brownian_cache", exact = TRUE))
    expect_true(all(is.finite(fitted(fit)$yhat)))
  }
})
