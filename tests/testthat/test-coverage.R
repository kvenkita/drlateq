# Monte Carlo coverage anchors. These are slow and run only off-CRAN. They
# track interval calibration so a regression in the sandwich variance shows up
# as a coverage drop rather than slipping by silently. Bands are deliberately
# generous (the analytic Wald intervals run mildly conservative-to-anticonservative
# at these sample sizes; the bootstrap is the tighter cross-check). See the
# review notes on mild large-n under-coverage.

test_that("IPW LQTE Wald coverage is near nominal at the median", {
  skip_on_cran()
  reps <- 150
  hit <- 0L
  z <- qnorm(0.975)
  for (r in seq_len(reps)) {
    dat <- dgp_full_compliance(2000, shift = 2, seed = 1000 + r)
    fit <- drlateq(y ~ d | z | 1, data = dat, estimand = "lqte",
                   method = "ipw", tau = 0.5)
    e <- fit$estimates
    if (abs(e$lqte - 2) <= z * e$se) hit <- hit + 1L
  }
  cov <- hit / reps
  expect_gt(cov, 0.86)
  expect_lt(cov, 0.99)
})

test_that("AIPW LDTE Wald coverage holds with active covariates", {
  # With a real covariate the augmentation is non-trivial, so this exercises the
  # analytic AIPW sandwich rather than collapsing to IPW.
  skip_on_cran()
  reps <- 120
  z <- qnorm(0.975)
  # True complier LDTE at the population median of y under this DGP, obtained
  # from a large reference sample.
  big <- dgp_interior(60000, seed = 99)
  gy <- as.numeric(quantile(big$y, 0.5))
  truth <- drlateq(y ~ d | z | x, big, estimand = "ldte", method = "aipw",
                   y_grid = gy)$estimates$ldte
  hit <- 0L
  for (r in seq_len(reps)) {
    dat <- dgp_interior(2500, seed = 2000 + r)
    fit <- drlateq(y ~ d | z | x, dat, estimand = "ldte", method = "aipw",
                   y_grid = gy)
    e <- fit$estimates
    if (abs(e$ldte - truth) <= z * e$se) hit <- hit + 1L
  }
  cov <- hit / reps
  expect_gt(cov, 0.84)
  expect_lt(cov, 0.99)
})
