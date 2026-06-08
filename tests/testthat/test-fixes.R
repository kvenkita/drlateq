# Regression tests for the adversarial-review fixes.

test_that("per-point SEs match single-point fits (closure-capture regression)", {
  # The per-grid-point block factories once captured the smoothed indicator as
  # a lazy promise, so every analytic SE except the last grid point bound to the
  # final loop value. A point's SE must not depend on how many siblings share
  # the stacked system: SE(point j in a grid) == SE(point j fitted alone).
  dat <- dgp_endogenous(2000, seed = 4)

  tau <- c(0.2, 0.5, 0.8)
  multi <- drlateq(y ~ d | z | x, dat, estimand = "lqte", method = "ipw",
                   tau = tau)
  for (k in seq_along(tau)) {
    one <- drlateq(y ~ d | z | x, dat, estimand = "lqte", method = "ipw",
                   tau = tau[k])
    expect_equal(multi$estimates$se[k], one$estimates$se, tolerance = 1e-6,
                 info = paste("lqte tau =", tau[k]))
  }

  g <- as.numeric(quantile(dat$y, c(.25, .5, .75)))
  multi_l <- drlateq(y ~ d | z | x, dat, estimand = "ldte", method = "ipw",
                     y_grid = g)
  for (j in seq_along(g)) {
    one_l <- drlateq(y ~ d | z | x, dat, estimand = "ldte", method = "ipw",
                     y_grid = g[j])
    expect_equal(multi_l$estimates$se[j], one_l$estimates$se, tolerance = 1e-6,
                 info = paste("ldte y =", g[j]))
  }
})

test_that("AIPW is doubly robust via separate PS / outcome covariates", {
  skip_on_cran()
  dat <- dgp_interior(6000, seed = 31)
  g <- as.numeric(quantile(dat$y, 0.5))
  truth <- drlateq(y ~ d | z | x, dat, estimand = "ldte", method = "ipw",
                   y_grid = g)$estimates$ldte
  # (a) correct outcome model (x), intercept-only (misspecified) instrument PS
  dr_a <- drlateq(y ~ d | z | 1 | x, dat, estimand = "ldte", method = "aipw",
                  y_grid = g)$estimates$ldte
  # (b) correct PS (x), intercept-only (misspecified) outcome model
  dr_b <- drlateq(y ~ d | z | x | 1, dat, estimand = "ldte", method = "aipw",
                  y_grid = g)$estimates$ldte
  # IPW with the misspecified PS does noticeably worse than either DR estimator.
  ipw_bad <- drlateq(y ~ d | z | 1, dat, estimand = "ldte", method = "ipw",
                     y_grid = g)$estimates$ldte
  expect_lt(abs(dr_a - truth), 0.05)
  expect_lt(abs(dr_b - truth), 0.05)
  expect_lt(max(abs(dr_a - truth), abs(dr_b - truth)), abs(ipw_bad - truth))
})

test_that("extreme grid points fall back to the constant arm regression", {
  # At an outcome value near the support boundary the smoothed indicator is ~0
  # for the whole arm, so the fractional-logit distribution regression is
  # near-degenerate. fit_arm_reg must fall back to the constant mean and return
  # a finite CDF rather than fitting a separation-prone (and crash-prone) logit.
  dat <- dgp_interior(3000, seed = 5)
  glow <- as.numeric(quantile(dat$y, 0.005))
  expect_no_error({
    fit <- drlateq(y ~ d | z | x, dat, estimand = "ldte", method = "aipw",
                   y_grid = glow)
  })
  expect_true(is.finite(fit$estimates$ldte))
  expect_true(fit$estimates$F1 >= 0 && fit$estimates$F1 <= 1)
})

test_that("AIPW LQTE bootstrap does not crash on a wide inversion grid", {
  # Regression guard for an intermittent C-level crash: the DR-LQTE bootstrap
  # inverts the complier CDF on a 1st-99th-percentile grid, and the extreme grid
  # points once fed near-boundary responses into the IRLS least-squares step.
  # This exact dataset (n=4000, seed=42) reproduced the crash before the
  # fit_arm_reg guard. A crash would abort the test process, so reaching the
  # assertions at all is the check.
  skip_on_cran()
  set.seed(42)
  n <- 4000
  x <- rnorm(n)
  z <- rbinom(n, 1, plogis(0.3 * x))
  d <- rbinom(n, 1, plogis(-0.3 + 1.4 * z + 0.5 * x))
  y <- 1 + d + x + rnorm(n)
  dd <- data.frame(y, d, z, x)
  expect_no_error({
    fit <- suppressMessages(
      drlateq(y ~ d | z | x, dd, estimand = "lqte", method = "aipw",
              tau = c(0.25, 0.5, 0.75), B = 60, seed = 1))
  })
  expect_true(all(is.finite(fit$estimates$lqte)))
  expect_true(all(fit$estimates$se > 0 & is.finite(fit$estimates$se)))
})

test_that("formula rejects more than four pipe-separated parts", {
  dat <- dgp_endogenous(200, seed = 1)
  expect_error(
    drlateq(y ~ d | z | x | x | x, dat, estimand = "ldte", method = "ipw"),
    "more than four"
  )
})

test_that("confint accepts effect labels by name", {
  dat <- dgp_full_compliance(3000, shift = 2, seed = 9)
  fit <- drlateq(y ~ d | z | 1, data = dat, estimand = "lqte", method = "ipw",
                 tau = c(0.25, 0.5, 0.75))
  labs <- names(coef(fit))
  by_name <- confint(fit, parm = labs[2])
  by_index <- confint(fit, parm = 2)
  expect_equal(unname(by_name), unname(by_index))
  expect_error(confint(fit, parm = "tau=0.999"), "not found")
})

test_that("plug-in bandwidth uses the undersmoothing rate n^(-2/7)", {
  y <- rnorm(1000)
  expect_equal(bw_plugin(y), sd(y) * 1000^(-2 / 7))
})

test_that("F1/F0 columns are clamped to [0, 1] and monotone in y", {
  dat <- dgp_full_compliance(4000, shift = 2, seed = 14)
  g <- as.numeric(quantile(dat$y, seq(0.05, 0.95, length.out = 12)))
  fit <- drlateq(y ~ d | z | 1, data = dat, estimand = "ldte", method = "ipw",
                 y_grid = g)
  expect_true(all(fit$estimates$F1 >= 0 & fit$estimates$F1 <= 1))
  expect_true(all(fit$estimates$F0 >= 0 & fit$estimates$F0 <= 1))
  expect_false(is.unsorted(fit$estimates$F1))
  expect_false(is.unsorted(fit$estimates$F0))
})
