# Shared data-generating processes for tests.

# Full-compliance, randomly-assigned-instrument DGP: everyone is a complier
# (D == Z), so complier potential-outcome distributions equal the arm
# distributions and the location shift is known exactly.
dgp_full_compliance <- function(n, shift = 2, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  z <- rbinom(n, 1, 0.5)
  d <- z
  y <- ifelse(d == 1, rnorm(n, shift), rnorm(n, 0))
  data.frame(y = y, d = d, z = z)
}

# Endogenous DGP with covariate-dependent instrument and one-sided imperfect
# compliance among compliers; used for machinery and SE-agreement tests.
dgp_endogenous <- function(n, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  x <- rnorm(n)
  z <- rbinom(n, 1, plogis(0.3 * x))
  d <- rbinom(n, 1, plogis(-0.2 + 1.2 * z + 0.5 * x))
  u <- rnorm(n)
  y <- 1 + d + x + u
  data.frame(y = y, d = d, z = z, x = x)
}

# Interior two-sided-compliance DGP (always-takers, never-takers, compliers);
# all arms non-degenerate, so AIPW/RA distribution regressions are identified.
dgp_interior <- function(n, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  x <- rnorm(n)
  z <- rbinom(n, 1, plogis(0.3 * x))
  d <- rbinom(n, 1, plogis(-0.3 + 1.4 * z + 0.5 * x))
  y <- 1 + d + x + rnorm(n)
  data.frame(y = y, d = d, z = z, x = x)
}
