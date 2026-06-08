# Self-validation: the autonomously-runnable correctness anchors.

test_that("smoothed-EE analytic SE agrees with the cluster bootstrap", {
  skip_on_cran()
  dat <- dgp_endogenous(2500, seed = 5)
  fit <- drlateq(y ~ d | z | x, data = dat, estimand = "lqte",
                 method = "ipw", tau = 0.5)
  cb <- confint(fit, method = "bootstrap", B = 200, seed = 11)
  wald_se <- fit$estimates$se
  boot_se <- (cb[, 2] - cb[, 1]) / (2 * qnorm(0.975))
  expect_equal(wald_se, unname(boot_se), tolerance = 0.30)
})

test_that("LQTE point estimate is stable across bandwidths", {
  dat <- dgp_full_compliance(6000, shift = 2, seed = 6)
  h0 <- bw_plugin(dat$y)
  fits <- lapply(c(0.5, 1, 2) * h0, function(h)
    drlateq(y ~ d | z | 1, data = dat, estimand = "lqte",
            method = "ipw", tau = 0.5, bandwidth = h)$estimates$lqte)
  v <- unlist(fits)
  expect_lt(max(abs(v - mean(v))) / abs(mean(v)), 0.10)
})

test_that("non-IV sanity: LQTE matches quantreg under full compliance", {
  skip_if_not_installed("quantreg")
  dat <- dgp_full_compliance(6000, shift = 2, seed = 12)
  fit <- drlateq(y ~ d | z | 1, data = dat, estimand = "lqte",
                 method = "ipw", tau = 0.5)
  rq <- suppressWarnings(quantreg::rq(y ~ d, tau = 0.5, data = dat))
  expect_equal(fit$estimates$lqte, unname(coef(rq)["d"]), tolerance = 0.1)
})
