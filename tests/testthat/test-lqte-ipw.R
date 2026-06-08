test_that("IPW LQTE recovers the location shift at the median", {
  dat <- dgp_full_compliance(6000, shift = 2, seed = 3)
  fit <- drlateq(y ~ d | z | 1, data = dat, estimand = "lqte",
                 method = "ipw", tau = 0.5)
  est <- fit$estimates
  expect_equal(est$lqte, 2, tolerance = 0.1)
  expect_gt(est$se, 0)
})

test_that("LQTE is constant across quantiles under a pure location shift", {
  dat <- dgp_full_compliance(8000, shift = 2, seed = 7)
  fit <- drlateq(y ~ d | z | 1, data = dat, estimand = "lqte",
                 method = "ipw", tau = c(0.25, 0.5, 0.75))
  expect_equal(fit$estimates$lqte, rep(2, 3), tolerance = 0.15)
})
