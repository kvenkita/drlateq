test_that("smoothed indicator approaches the step function as h shrinks", {
  # Evaluate away from the tie y == y0 (a measure-zero point for continuous
  # outcomes), where the smooth kernel naturally returns 0.5.
  y <- c(-1, 0, 1)
  expect_equal(smooth_ind(0.5, y, h = 1e-6), as.numeric(y <= 0.5),
               tolerance = 1e-4)
  expect_equal(smooth_ind(0, 0, h = 1e-6), 0.5, tolerance = 1e-6)  # the tie
})

test_that("plug-in bandwidth is positive and scales with sd", {
  set.seed(1); y <- rnorm(200, sd = 3)
  expect_gt(bw_plugin(y), 0)
  expect_gt(bw_plugin(y), bw_plugin(y / 3))
})

test_that("resolve_bw accepts plugin, numeric, and function", {
  set.seed(1); y <- rnorm(100)
  expect_equal(resolve_bw("plugin", y), bw_plugin(y))
  expect_equal(resolve_bw(0.7, y), 0.7)
  expect_equal(resolve_bw(function(v) 2 * sd(v), y), 2 * sd(y))
  expect_error(resolve_bw(-1, y), "non-positive")
  expect_error(resolve_bw("nope", y), "must be")
})
