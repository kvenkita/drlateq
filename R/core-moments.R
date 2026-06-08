# ---------------------------------------------------------------------------
# VENDORED from the drlate package (frozen core, do not edit here).
# Source: drlate R/moments.R @ 0.2.0. Edits belong upstream in drlate.
# ---------------------------------------------------------------------------
# Moment-block architecture.
#
# Every estimator in drlate is a just-identified stacked M-estimation system:
# the per-observation moment conditions of the instrument propensity score,
# the outcome and treatment regressions, and the scalar aggregates
# (num, denom, late, plus normalization constants where applicable).
# Point estimates come from sequential fits (fit-nuisance.R); the stacked
# system exists solely to compute the joint sandwich variance, exactly like
# Stata's `gmm ..., onestep from(...) iterate(0)`.
#
# A *block* owns a slice of the global parameter vector theta and contributes
# a set of per-observation moment columns:
#   list(eq, parnames, k, start, g(theta, layout) -> n x k matrix)
# `layout` maps equation names to index ranges in theta, so blocks can
# reference other blocks' parameters (e.g. the PS linear index `zhat`).

#' @noRd
new_block <- function(eq, parnames, start, g) {
  stopifnot(length(parnames) == length(start))
  list(eq = eq, parnames = parnames, k = length(start),
       start = unname(start), g = g)
}

#' Linear combination of an equation's parameters (Stata gmm `{eq:}`)
#' @noRd
lc <- function(theta, layout, eq, X) drop(X %*% theta[layout[[eq]]])

# ---------------------------------------------------------------------------
# Instrument propensity score blocks
# ---------------------------------------------------------------------------

#' Logit MLE score: (z - p) * x
#' @noRd
make_ps_logit_block <- function(ctx, coefs, eq = "zhat") {
  make_score_logit_block(ctx, eq, ctx$Xz, ctx$z, coefs)
}

#' Generic logit score block for any binary response/design (used for the
#' treatment propensity score in the DR Hausman test)
#' @noRd
make_score_logit_block <- function(ctx, eq, X, yvar, coefs) {
  new_block(eq, paste0(eq, ":", colnames(X)), coefs,
    function(theta, layout)
      (yvar - stats::plogis(lc(theta, layout, eq, X))) * X)
}

#' Probit MLE score: ((z - Phi) / (Phi (1 - Phi))) * phi(xb) * x
#' (kappalate's eqips probit form)
#' @noRd
make_ps_probit_block <- function(ctx, coefs, eq = "zhat") {
  X <- ctx$Xz; z <- ctx$z
  new_block(eq, paste0(eq, ":", colnames(X)), coefs,
    function(theta, layout) {
      xb <- lc(theta, layout, eq, X)
      p <- stats::pnorm(xb)
      ((z - p) / (p * (1 - p)) * stats::dnorm(xb)) * X
    })
}

#' CBPS balancing moment: (z/p - (1-z)/(1-p)) * x
#' @noRd
make_ps_cbps_block <- function(ctx, coefs, eq = "zhat") {
  X <- ctx$Xz; z <- ctx$z
  new_block(eq, paste0(eq, ":", colnames(X)), coefs,
    function(theta, layout) {
      p <- stats::plogis(lc(theta, layout, eq, X))
      (z / p - (1 - z) / (1 - p)) * X
    })
}

#' IPT tilting moment for the Z=1 arm: (z * (1 + e^xb) / e^xb - 1) * x
#' @noRd
make_ps_ipt1_block <- function(ctx, coefs, eq = "zhat1") {
  X <- ctx$Xz; z <- ctx$z
  new_block(eq, paste0(eq, ":", colnames(X)), coefs,
    function(theta, layout) {
      xb <- lc(theta, layout, eq, X)
      (z * (1 + exp(xb)) / exp(xb) - 1) * X
    })
}

#' IPT tilting moment for the Z=0 arm: ((1-z) * (1 + e^xb) - 1) * x
#' @noRd
make_ps_ipt0_block <- function(ctx, coefs, eq = "zhat0") {
  X <- ctx$Xz; z <- ctx$z
  new_block(eq, paste0(eq, ":", colnames(X)), coefs,
    function(theta, layout) {
      xb <- lc(theta, layout, eq, X)
      ((1 - z) * (1 + exp(xb)) - 1) * X
    })
}

# ---------------------------------------------------------------------------
# Reweight factors (the IPW weights inlined into the moment conditions,
# expressed through the PS linear index so first-stage uncertainty
# propagates through the Jacobian)
# ---------------------------------------------------------------------------

#' No reweighting (RA, AIPW regression scores)
#' @noRd
rw_one <- function(ctx) function(theta, layout) 1

#' 1/p = 1 + exp(-zhat)   (Z=1 arm of IPWRA / IPW)
#' @noRd
rw_invp <- function(ctx, eq = "zhat") {
  X <- ctx$Xz
  function(theta, layout) 1 + exp(-lc(theta, layout, eq, X))
}

#' 1/(1-p) = 1 + exp(zhat)   (Z=0 arm of IPWRA / IPW)
#' @noRd
rw_inv1mp <- function(ctx, eq = "zhat") {
  X <- ctx$Xz
  function(theta, layout) 1 + exp(lc(theta, layout, eq, X))
}

#' 1/p = 1/pnorm(zhat)   (Z=1 arm, probit instrument PS)
#' @noRd
rw_invp_probit <- function(ctx, eq = "zhat") {
  X <- ctx$Xz
  function(theta, layout) 1 / stats::pnorm(lc(theta, layout, eq, X))
}

#' 1/(1-p) = 1/pnorm(-zhat)   (Z=0 arm, probit instrument PS)
#' @noRd
rw_inv1mp_probit <- function(ctx, eq = "zhat") {
  X <- ctx$Xz
  function(theta, layout) 1 / stats::pnorm(-lc(theta, layout, eq, X))
}

#' Odds p/(1-p) = exp(zhat)   (Z=0 arm of LATT estimators; with `X` it can
#' reference any propensity score equation, e.g. the treatment PS `dhat`)
#' @noRd
rw_odds <- function(ctx, eq = "zhat", X = NULL) {
  if (is.null(X)) X <- ctx$Xz
  function(theta, layout) exp(lc(theta, layout, eq, X))
}

# ---------------------------------------------------------------------------
# Regression blocks (outcome and treatment, all families, all methods)
# ---------------------------------------------------------------------------

#' Weighted GLM score restricted to one instrument arm:
#'   arm_indicator * reweight(theta) * (yvar - mu(X beta)) * X
#' One constructor covers eqy0/eqy1/eqd0/eqd1 across IPWRA, RA, AIPW and the
#' regression pieces of LATT; the (family, arm, reweight) triple is the
#' entire variation between Stata's ~40 hand-written gmm equation strings.
#' @noRd
make_glm_block <- function(ctx, eq, family, X, yvar, arm, reweight, coefs,
                           arm_var = NULL) {
  linkinv <- fam_linkinv(family)
  av <- if (is.null(arm_var)) ctx$z else arm_var
  a <- if (is.null(arm)) rep(1, ctx$n) else if (arm == 1) av else 1 - av
  new_block(eq, paste0(eq, ":", colnames(X)), coefs,
    function(theta, layout) {
      mu <- linkinv(lc(theta, layout, eq, X))
      (a * reweight(theta, layout) * (yvar - mu)) * X
    })
}

# ---------------------------------------------------------------------------
# Prediction closures used by the scalar aggregate blocks
# ---------------------------------------------------------------------------

#' Per-observation prediction of a fitted regression equation, or a constant
#' when the corresponding arm is degenerate (one-sided noncompliance).
#' @noRd
pred_fun <- function(ctx, eq, family, X, degenerate_value = NULL) {
  if (!is.null(degenerate_value)) {
    force(degenerate_value)
    return(function(theta, layout) rep(degenerate_value, ctx$n))
  }
  linkinv <- fam_linkinv(family)
  function(theta, layout) linkinv(lc(theta, layout, eq, X))
}

#' Term that evaluates to another scalar block's parameter (Stata `{num1}`)
#' @noRd
term_param <- function(eq) {
  force(eq)
  function(theta, layout) theta[layout[[eq]]]
}

#' Constant term (a degenerate arm's compliance mean)
#' @noRd
term_const <- function(value) {
  force(value)
  function(theta, layout) value
}

# ---------------------------------------------------------------------------
# Scalar aggregate blocks
# ---------------------------------------------------------------------------

#' Fully custom single-parameter block: `momentfun(theta, layout)` returns the
#' per-observation moment column. Used for the hand-written IPW/AIPW moment
#' forms that do not fit the contrast/scalar templates.
#' @noRd
make_custom_block <- function(ctx, eq, start, momentfun) {
  n <- ctx$n
  new_block(eq, eq, start,
    function(theta, layout) {
      m <- momentfun(theta, layout)
      if (length(m) == 1L) m <- rep(m, n)  # constant-per-obs moments
      cbind(m)
    })
}

#' Scalar moment: param - (term1(theta) - term0(theta)), optionally restricted
#' to an instrument arm (LATT aggregates are means over the Z=1 subsample).
#' @noRd
make_contrast_block <- function(ctx, eq, term1, term0, start, arm = NULL,
                                arm_var = NULL) {
  av <- if (is.null(arm_var)) ctx$z else arm_var
  a <- if (is.null(arm)) rep(1, ctx$n) else if (arm == 1) av else 1 - av
  new_block(eq, eq, start,
    function(theta, layout) {
      cbind(a * (theta[layout[[eq]]] - (term1(theta, layout) -
                                          term0(theta, layout))))
    })
}

#' Scalar moment: param - term(theta)
#' @noRd
make_scalar_block <- function(ctx, eq, term, start, arm = NULL) {
  a <- if (is.null(arm)) rep(1, ctx$n) else if (arm == 1) ctx$z else 1 - ctx$z
  new_block(eq, eq, start,
    function(theta, layout) {
      cbind(a * (theta[layout[[eq]]] - term(theta, layout)))
    })
}

#' The ratio: late - num/denom
#' @noRd
make_late_block <- function(ctx, start) {
  n <- ctx$n
  new_block("late", "late", start,
    function(theta, layout) {
      cbind(rep(theta[layout$late] -
                  theta[layout$num] / theta[layout$denom], n))
    })
}

#' The difference of two ratios: late - (num1/denom1 - num0/denom0)
#' (normalized Abadie kappa, kappalate tau_a,10). The calling builder must
#' register blocks named exactly num1, denom1, num0, denom0.
#' @noRd
make_late_diff_block <- function(ctx, start) {
  n <- ctx$n
  new_block("late", "late", start,
    function(theta, layout) {
      cbind(rep(theta[layout$late] -
                  (theta[layout$num1] / theta[layout$denom1] -
                   theta[layout$num0] / theta[layout$denom0]), n))
    })
}

# ---------------------------------------------------------------------------
# Assembler
# ---------------------------------------------------------------------------

#' Concatenate blocks into a square moment system.
#' Returns theta0 (named starting values = the reported point estimates),
#' g(theta) -> n x p matrix of per-observation moments, and the layout.
#' @noRd
assemble_system <- function(blocks) {
  layout <- list(); pnames <- character(0); theta0 <- numeric(0); pos <- 0L
  for (b in blocks) {
    if (!is.null(layout[[b$eq]])) {
      stop("internal error: duplicate equation name ", b$eq)
    }
    layout[[b$eq]] <- pos + seq_len(b$k)
    pos <- pos + b$k
    pnames <- c(pnames, b$parnames)
    theta0 <- c(theta0, b$start)
  }
  gfun <- function(theta) {
    do.call(cbind, lapply(blocks, function(b) {
      m <- b$g(theta, layout)
      if (is.null(dim(m))) m <- cbind(m)
      m
    }))
  }
  list(theta0 = stats::setNames(theta0, pnames), g = gfun,
       layout = layout, p = pos)
}
