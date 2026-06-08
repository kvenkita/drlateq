# Smoothed-indicator kernel and bandwidth selection.
#
# The complier-CDF estimators evaluate E[w * 1{Y <= y0}]. Replacing the
# indicator 1{Y <= y0} with a smooth kernel CDF makes every moment
# differentiable in the parameters, so the numeric-Jacobian sandwich
# (R/core-sandwich.R) propagates first-stage and density uncertainty
# automatically. As the bandwidth h -> 0 the smoothed indicator converges to
# the step function, recovering the exact Abadie-kappa distributional
# estimands.

#' Smoothed indicator S(y0; Y, h) = K((y0 - Y) / h), with K = standard normal
#' CDF. Vectorized over `y`; `y0` and `h` are scalars. As h -> 0 this returns
#' 1{Y <= y0}.
#' @noRd
smooth_ind <- function(y0, y, h) stats::pnorm((y0 - y) / h)

#' Derivative of the smoothed indicator with respect to y0:
#' (1/h) * phi((y0 - Y) / h). This is the smoothing kernel (a density),
#' used by the quantile root-finder's analytic check and by diagnostics.
#' @noRd
smooth_dens <- function(y0, y, h) stats::dnorm((y0 - y) / h) / h

#' Undersmoothing plug-in bandwidth: c * sd(Y) * n^(-2/7).
#'
#' The complier CDF/quantile is estimated from a smoothed estimating equation,
#' so the smoothing bias enters the point estimate at order h^2. This is an
#' order-of-magnitude argument for undersmoothing: the density-optimal rate
#' n^(-1/5) leaves a bias of order sqrt(n) * h^2 = O(n^0.1), whereas n^(-2/7)
#' makes sqrt(n) * h^2 = O(n^(-1/14)) -> 0 while nh = O(n^(5/7)) -> infinity
#' keeps the smoothing well-defined. Monte Carlo confirms the bias reduction
#' (most visible in the tails of skewed outcomes), but at typical sample sizes
#' the effect on Wald *coverage* is second order: any residual under-coverage is
#' driven by the sandwich variance, not the smoothing bias, and is not removed
#' by the rate change. SE sensitivity to the bandwidth is reported and
#' cross-checked against the (bandwidth-free) bootstrap, which is the
#' recommended fallback when coverage is the priority.
#' @noRd
bw_plugin <- function(y, c = 1) c * stats::sd(y) * length(y)^(-2 / 7)

#' Resolve the user-facing `bandwidth` argument to a numeric h.
#' Accepts "plugin" (default), a positive numeric, or a function of y.
#' @noRd
resolve_bw <- function(bandwidth, y) {
  if (is.character(bandwidth) && identical(bandwidth, "plugin")) {
    return(bw_plugin(y))
  }
  if (is.function(bandwidth)) {
    h <- bandwidth(y)
  } else if (is.numeric(bandwidth) && length(bandwidth) == 1L) {
    h <- bandwidth
  } else {
    stop("`bandwidth` must be \"plugin\", a positive number, or a function ",
         "of the outcome vector.", call. = FALSE)
  }
  if (!is.finite(h) || h <= 0) {
    stop("`bandwidth` resolved to a non-positive value.", call. = FALSE)
  }
  h
}
