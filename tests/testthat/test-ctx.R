test_that("ctx parses the four-part formula and fits the instrument PS", {
  dat <- dgp_endogenous(300, seed = 1)
  ctx <- drlateq_ctx(y ~ d | z | x, data = dat)
  expect_equal(ctx$n, 300)
  expect_setequal(unique(ctx$z), c(0, 1))
  expect_true(is.numeric(ctx$ps$bips) && length(ctx$ps$bips) == 2)  # intercept + x
})

test_that("ctx accepts an intercept-only instrument model and y ~ d | z", {
  dat <- dgp_full_compliance(200, seed = 2)
  ctx1 <- drlateq_ctx(y ~ d | z | 1, data = dat)
  ctx2 <- drlateq_ctx(y ~ d | z, data = dat)
  expect_equal(ncol(ctx1$Xz), 1L)
  expect_equal(ncol(ctx2$Xz), 1L)
})

test_that("ctx errors on non-binary treatment or instrument", {
  dat <- dgp_endogenous(200, seed = 3)
  dat$z <- dat$x                       # continuous
  expect_error(drlateq_ctx(y ~ d | z | x, data = dat), "binary")
})

test_that("ctx errors on a malformed formula", {
  dat <- dgp_full_compliance(50, seed = 4)
  expect_error(drlateq_ctx(y ~ d, data = dat), "treatment and an instrument")
})
