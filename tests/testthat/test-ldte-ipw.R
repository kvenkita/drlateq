test_that("IPW complier CDFs reduce to arm empirical CDFs under full compliance", {
  dat <- dgp_full_compliance(4000, shift = 2, seed = 2)
  fit <- drlateq(y ~ d | z | 1, data = dat, estimand = "ldte",
                 method = "ipw", y_grid = c(0, 1, 2))
  F1 <- ecdf(dat$y[dat$d == 1]); F0 <- ecdf(dat$y[dat$d == 0])
  est <- fit$estimates
  expect_equal(est$F1, F1(c(0, 1, 2)), tolerance = 0.03)
  expect_equal(est$F0, F0(c(0, 1, 2)), tolerance = 0.03)
})

test_that("LDTE estimates have positive SEs and the expected shape", {
  dat <- dgp_full_compliance(3000, shift = 2, seed = 5)
  fit <- drlateq(y ~ d | z | 1, data = dat, estimand = "ldte",
                 method = "ipw", y_grid = c(-1, 0, 1, 2, 3))
  expect_true(all(fit$estimates$se > 0))
  # F1 (shifted right by 2) lies below F0 over this range => LDTE <= 0
  expect_true(all(fit$estimates$ldte <= 0.02))
})
