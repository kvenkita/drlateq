test_that("drlateq returns a classed object with print/summary/coef/vcov", {
  dat <- dgp_endogenous(1500, seed = 4)
  fit <- drlateq(y ~ d | z | x, data = dat, estimand = "lqte",
                 method = "ipw", tau = c(.25, .5, .75))
  expect_s3_class(fit, "drlateq")
  expect_output(print(fit), "LQTE")
  expect_equal(length(coef(fit)), 3)
  expect_equal(dim(vcov(fit)), c(3, 3))
  expect_equal(nobs(fit), 1500)
  expect_output(print(summary(fit)), "Call:")
})

test_that("Wald confint has the right shape and brackets the estimate", {
  dat <- dgp_endogenous(2000, seed = 8)
  fit <- drlateq(y ~ d | z | x, data = dat, estimand = "lqte",
                 method = "ipw", tau = 0.5)
  ci <- confint(fit)
  expect_equal(dim(ci), c(1, 2))
  expect_true(ci[1, 1] < coef(fit)[1] && coef(fit)[1] < ci[1, 2])
})

test_that("unimplemented options error informatively", {
  dat <- dgp_endogenous(300, seed = 9)
  expect_error(drlateq(y ~ d | z | x, data = dat, method = "ipwra"),
               "not available")
  expect_error(drlateq(y ~ d | z | x, data = dat, subpop = "latt"),
               "not available")
  expect_error(drlateq(y ~ d | z | x, data = dat, estimand = "lqte",
                       tau = 1.5), "strictly in")
})

test_that("ldte default grid uses outcome deciles", {
  dat <- dgp_endogenous(800, seed = 10)
  fit <- drlateq(y ~ d | z | x, data = dat, estimand = "ldte", method = "ipw")
  expect_equal(nrow(fit$estimates), 9)
})
