# Plot method: the effect curve (LQTE over tau, or LDTE over y) with a
# pointwise confidence band. Base graphics, so ggplot2 stays optional.

#' Plot a drlateq effect curve
#'
#' Draws the local quantile treatment effect against the probability `tau`
#' (for `estimand = "lqte"`) or the local distributional treatment effect
#' against the outcome value `y` (for `estimand = "ldte"`), with a pointwise
#' Wald confidence band and a reference line at zero.
#'
#' @param x A `drlateq` object.
#' @param level Confidence level for the band.
#' @param col Line colour.
#' @param band Band fill colour.
#' @param ... Passed to `plot()`.
#' @return `x`, invisibly.
#' @exportS3Method base::plot drlateq
plot.drlateq <- function(x, level = 0.95, col = "#2c3e50",
                         band = "#2c3e5022", ...) {
  est <- x$estimates
  eff <- est[[.effect_col(x)]]
  q <- stats::qnorm(1 - (1 - level) / 2)
  lo <- eff - q * est$se
  hi <- eff + q * est$se
  if (x$estimand == "lqte") {
    xv <- est$tau; xlab <- expression(tau ~ "(quantile)"); ylab <- "LQTE"
    main <- "Local quantile treatment effect"
  } else {
    xv <- est$y; xlab <- "y (outcome)"; ylab <- "LDTE"
    main <- "Local distributional treatment effect"
  }
  o <- order(xv); xv <- xv[o]; eff <- eff[o]; lo <- lo[o]; hi <- hi[o]
  plot(xv, eff, type = "n", ylim = range(c(lo, hi, 0)),
       xlab = xlab, ylab = ylab, main = main, ...)
  graphics::polygon(c(xv, rev(xv)), c(lo, rev(hi)), col = band, border = NA)
  graphics::abline(h = 0, col = "grey60", lty = 2)
  graphics::lines(xv, eff, col = col, lwd = 2)
  graphics::points(xv, eff, col = col, pch = 19)
  invisible(x)
}
