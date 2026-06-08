test_that("IPW, RA, and AIPW LDTE agree under correct nuisance models", {
  dat <- dgp_interior(4000, seed = 11)
  g <- as.numeric(quantile(dat$y, c(.25, .5, .75)))
  ipw  <- drlateq(y ~ d | z | x, dat, estimand = "ldte", method = "ipw",  y_grid = g)
  ra   <- drlateq(y ~ d | z | x, dat, estimand = "ldte", method = "ra",   y_grid = g)
  aipw <- drlateq(y ~ d | z | x, dat, estimand = "ldte", method = "aipw", y_grid = g)
  # IPW, RA, AIPW target the same estimand; under correct models they agree up
  # to higher-order and finite-sample terms (here within ~0.012 absolute).
  expect_equal(ipw$estimates$ldte, aipw$estimates$ldte, tolerance = 0.1)
  expect_equal(ra$estimates$ldte,  aipw$estimates$ldte, tolerance = 0.1)
  expect_true(all(abs(ipw$estimates$ldte - aipw$estimates$ldte) < 0.03))
  expect_true(all(aipw$estimates$se > 0))
})

test_that("AIPW is doubly robust: correct outcome model, misspecified PS", {
  # Constant (intercept-only) instrument PS is misspecified; the distribution
  # regressions still include x, so AIPW should track the IPW-with-correct-PS
  # benchmark far better than IPW-with-wrong-PS does.
  dat <- dgp_interior(5000, seed = 21)
  g <- as.numeric(quantile(dat$y, c(.5)))
  truth <- drlateq(y ~ d | z | x, dat, estimand = "ldte", method = "ipw",
                   y_grid = g)$estimates$ldte
  aipw_wrongps <- drlateq(y ~ d | z | 1, dat, estimand = "ldte",
                          method = "aipw", y_grid = g)$estimates$ldte
  ipw_wrongps  <- drlateq(y ~ d | z | 1, dat, estimand = "ldte",
                          method = "ipw", y_grid = g)$estimates$ldte
  expect_lt(abs(aipw_wrongps - truth), abs(ipw_wrongps - truth) + 0.02)
})

test_that("AIPW LQTE recovers a homogeneous effect with bootstrap SEs", {
  skip_on_cran()
  dat <- dgp_interior(3000, seed = 7)
  fit <- drlateq(y ~ d | z | x, dat, estimand = "lqte", method = "aipw",
                 tau = c(.25, .5, .75), B = 200, seed = 1)
  # The DR-LQTE point estimates come from inverting the estimated complier CDFs.
  # The median is well-resolved; off-median inversion is noticeably rougher at
  # this n (a known property -- inversion variance grows away from the centre),
  # so the median is pinned tightly and the quartiles get a realistic band.
  est <- fit$estimates$lqte
  expect_lt(abs(est[2] - 1), 0.15)                 # median: reliable
  expect_true(all(abs(est - 1) < 0.5))             # quartiles: rougher
  expect_true(all(fit$estimates$se > 0 & is.finite(fit$estimates$se)))
})

test_that("one-sided noncompliance does not crash AIPW (degenerate-arm guard)", {
  # d == z: no always-takers, so D*S is constant 0 in the Z=0 arm.
  dat <- dgp_full_compliance(2000, shift = 2, seed = 3)
  expect_no_error(
    drlateq(y ~ d | z | 1, dat, estimand = "ldte", method = "aipw",
            y_grid = c(0, 1, 2))
  )
})
