# Distribution-regression nuisances and doubly-robust ITT components.
#
# The doubly-robust complier-CDF estimators are built from doubly-robust
# intention-to-treat (ITT) contrasts of three responses, each a function of a
# smoothed indicator S_j = K((y_j - Y)/h):
#   ITT(D * S_j)   -> treated-complier CDF numerator
#   ITT(S_j)       -> distributional ITT (LDTE numerator)
#   ITT(D)         -> first stage / complier share (shared denominator)
# An ITT(R) is E[R | Z=1] - E[R | Z=0], each arm estimated by an AIPW
# (augmented inverse probability weighting) score:
#   ITT_aipw(R) = mean_w[ mR1 + Z/p (R - mR1) ] - mean_w[ mR0 + (1-Z)/(1-p)(R - mR0) ]
# with mRz(X) = E[R | X, Z=z] a distribution regression (fractional logit for
# responses in [0,1], linear otherwise). Dropping the IPW augmentation gives
# the regression-adjustment (RA) ITT mean_w[mR1] - mean_w[mR0]; keeping only
# the augmentation around a constant regression gives the IPW ITT. The score
# is doubly robust: consistent if either the propensity score or the
# distribution regressions are correct.

#' Fit one arm's distribution regression, falling back to the constant mean
#' when the response has no within-arm variation (one-sided noncompliance);
#' this avoids a degenerate GLM that would otherwise diverge.
#' @noRd
fit_arm_reg <- function(ctx, R, family, arm) {
  subset <- if (arm == 1L) ctx$z == 1 else ctx$z == 0
  Rsub <- R[subset]
  if (length(unique(Rsub)) <= 1L) {
    const <- if (length(Rsub)) Rsub[1L] else 0
    return(list(coefs = NULL, mu = rep(const, ctx$n), const = const))
  }
  b <- fit_wglm(R, ctx$Xout, family, ctx$w, subset)
  if (anyNA(b) || any(!is.finite(b))) {
    stop("a distribution regression failed to converge (near-degenerate ",
         "arm). Coarsen the grid, widen the bandwidth, or use method = ",
         "\"ipw\".", call. = FALSE)
  }
  list(coefs = b, mu = predict_glm(b, ctx$Xout, family), const = NULL)
}

#' Fit arm-wise distribution regressions for a response R and return the
#' AIPW (or RA) ITT point estimate plus the pieces needed to build the
#' stacked moment blocks.
#' @noRd
itt_components <- function(ctx, R, family = "binomial", augment = TRUE) {
  z <- ctx$z; w <- ctx$w; p <- ctx$ps$ps
  a1 <- fit_arm_reg(ctx, R, family, 1L)
  a0 <- fit_arm_reg(ctx, R, family, 0L)
  mR1 <- a1$mu; mR0 <- a0$mu
  if (augment) {
    arm1 <- wmean(mR1 + z / p * (R - mR1), w)
    arm0 <- wmean(mR0 + (1 - z) / (1 - p) * (R - mR0), w)
  } else {
    arm1 <- wmean(mR1, w)
    arm0 <- wmean(mR0, w)
  }
  list(itt = arm1 - arm0, arm1 = arm1, arm0 = arm0,
       bR1 = a1$coefs, bR0 = a0$coefs, mR1 = mR1, mR0 = mR0,
       const1 = a1$const, const0 = a0$const, family = family)
}

#' Build the stacked moment blocks for one AIPW/RA ITT contrast.
#' Adds two GLM regression blocks (`<eq>_r1`, `<eq>_r0`) and one scalar ITT
#' block (`<eq>`). `ew1`/`ew0` are the Z/p and (1-Z)/(1-p) closures (through
#' the PS linear index) when augmenting, or NULL for RA.
#' @noRd
itt_blocks <- function(ctx, eq, R, comp, ew1, ew0, augment = TRUE) {
  force(R)  # the ITT closure references R lazily; pin it to this call's value
  family <- comp$family
  r1 <- paste0(eq, "_r1"); r0 <- paste0(eq, "_r0")
  # Degenerate arm (one-sided noncompliance): use the constant prediction and
  # add no regression block for that arm.
  pred1 <- if (is.null(comp$const1)) pred_fun(ctx, r1, family, ctx$Xout) else
    pred_fun(ctx, r1, family, ctx$Xout, degenerate_value = comp$const1)
  pred0 <- if (is.null(comp$const0)) pred_fun(ctx, r0, family, ctx$Xout) else
    pred_fun(ctx, r0, family, ctx$Xout, degenerate_value = comp$const0)
  reg_blocks <- list()
  if (is.null(comp$const1)) {
    reg_blocks <- c(reg_blocks,
      list(make_glm_block(ctx, r1, family, ctx$Xout, R, 1, rw_one(ctx), comp$bR1)))
  }
  if (is.null(comp$const0)) {
    reg_blocks <- c(reg_blocks,
      list(make_glm_block(ctx, r0, family, ctx$Xout, R, 0, rw_one(ctx), comp$bR0)))
  }
  itt_blk <- make_custom_block(ctx, eq, comp$itt, function(theta, layout) {
    m1 <- pred1(theta, layout); m0 <- pred0(theta, layout)
    if (augment) {
      a1 <- m1 + ew1(theta, layout) * (R - m1)
      a0 <- m0 + ew0(theta, layout) * (R - m0)
    } else {
      a1 <- m1; a0 <- m0
    }
    theta[layout[[eq]]] - (a1 - a0)
  })
  c(reg_blocks, list(itt_blk))
}
