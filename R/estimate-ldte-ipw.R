# IPW (Abadie-kappa) complier-CDF estimator and the local distributional
# treatment effect (LDTE).
#
# This adapts drlate's normalized kappa-weighting builder (kappalate tau_a,10:
# delta1/gamma1 - delta0/gamma0) by replacing the outcome Y with the smoothed
# indicator S_j(Y) = K((y_j - Y)/h) at each grid point y_j. The contrast
#   num1_j/denom1 = E[D * kap * S_j] / E[D * kap]   = F_{Y(1)|complier}(y_j)
#   num0_j/denom0 = E[(D-1) * kap * S_j] / E[(D-1)*kap] = F_{Y(0)|complier}(y_j)
# with kap = Z/p - (1-Z)/(1-p), and
#   LDTE(y_j) = F1(y_j) - F0(y_j).
# Note kap here is the instrument Horvitz-Thompson reweight (E[kap] = 0), not
# Abadie's kappa itself (kappa = 1 - (1-D)Z/p - D(1-Z)/(1-p)). The ratios above
# are the Abadie-Angrist-Imbens kappa-weighted complier moments E[D*kap*g] /
# E[D*kap]: multiplying the reweight by D (resp. D-1) and normalizing recovers
# the treated- (resp. untreated-) complier expectation.
# denom1 (= gamma1, treated-complier mass) and denom0 (= gamma0) are shared
# across grid points; the per-grid-point pieces are num1_j, num0_j, ldte_j.

#' Instrument propensity score block(s) and arm reweight closures.
#' Mirrors drlate's late_ps_setup: a single eqips block for logit/cbps/probit
#' (reweights through `zhat`), or two tilt blocks for ipt (through
#' `zhat1`/`zhat0`).
#' @noRd
drlateq_ps_setup <- function(ctx) {
  ps <- ctx$ps
  if (ctx$ivmodel == "ipt") {
    list(blocks = list(make_ps_ipt1_block(ctx, ps$bips1),
                       make_ps_ipt0_block(ctx, ps$bips0)),
         rw1 = rw_invp(ctx, "zhat1"),
         rw0 = rw_inv1mp(ctx, "zhat0"))
  } else if (ctx$ivmodel == "probit") {
    list(blocks = list(make_ps_probit_block(ctx, ps$bips)),
         rw1 = rw_invp_probit(ctx), rw0 = rw_inv1mp_probit(ctx))
  } else {
    blk <- switch(ctx$ivmodel,
      logit = make_ps_logit_block(ctx, ps$bips),
      cbps  = make_ps_cbps_block(ctx, ps$bips))
    list(blocks = list(blk), rw1 = rw_invp(ctx), rw0 = rw_inv1mp(ctx))
  }
}

#' Scalar moment block referencing two num/denom ratios: a contrast of CDFs.
#' The moment is the LDTE parameter minus (num1/denom1 - num0/denom0).
#' @noRd
make_cdf_diff_block <- function(ctx, eq, num1_eq, denom1_eq, num0_eq,
                                denom0_eq, start) {
  n <- ctx$n
  new_block(eq, eq, start, function(theta, layout) {
    val <- theta[layout[[num1_eq]]] / theta[layout[[denom1_eq]]] -
           theta[layout[[num0_eq]]] / theta[layout[[denom0_eq]]]
    cbind(rep(theta[layout[[eq]]] - val, n))
  })
}

#' Closed-form complier-CDF point estimates over an outcome grid (no sandwich).
#' Reused by the estimator and the bootstrap.
#' @noRd
ldte_point <- function(ctx, y_grid, h) {
  w <- ctx$w; d <- ctx$d; y <- ctx$y; ps <- ctx$ps
  kap <- ps$wt1 - ps$wt0
  denom1 <- wmean(d * kap, w)
  denom0 <- wmean((d - 1) * kap, w)
  ng <- length(y_grid)
  F1 <- F0 <- ldte <- numeric(ng)
  for (j in seq_len(ng)) {
    Sj <- smooth_ind(y_grid[j], y, h)
    F1[j] <- wmean(d * kap * Sj, w) / denom1
    F0[j] <- wmean((d - 1) * kap * Sj, w) / denom0
    ldte[j] <- F1[j] - F0[j]
  }
  list(F1 = F1, F0 = F0, ldte = ldte, denom1 = denom1, denom0 = denom0)
}

#' IPW complier-CDF estimator over an outcome grid; returns the LDTE.
#' @noRd
ldte_ipw <- function(ctx, y_grid, h) {
  w <- ctx$w; z <- ctx$z; d <- ctx$d; y <- ctx$y; ps <- ctx$ps
  setup <- drlateq_ps_setup(ctx)
  rw1 <- setup$rw1; rw0 <- setup$rw0

  kap <- ps$wt1 - ps$wt0                       # Z/p - (1-Z)/(1-p)
  pt <- ldte_point(ctx, y_grid, h)
  denom1 <- pt$denom1                          # gamma1
  denom0 <- pt$denom0                          # gamma0

  contrast <- function(theta, layout)
    z * rw1(theta, layout) - (1 - z) * rw0(theta, layout)

  blocks <- setup$blocks
  blocks <- c(blocks, list(
    make_custom_block(ctx, "denom1", denom1, function(theta, layout)
      d * contrast(theta, layout) - theta[layout$denom1]),
    make_custom_block(ctx, "denom0", denom0, function(theta, layout)
      (d - 1) * contrast(theta, layout) - theta[layout$denom0])
  ))

  # Per-grid-point block factory. Taking (j, Sj, ...) as arguments gives each
  # call its own environment; force() evaluates the promises now so the moment
  # closures capture this iteration's smoothed indicator rather than binding
  # lazily to the final loop value (R's loop/closure late-binding trap).
  grid_blocks <- function(j, Sj, num1_j, num0_j, ldte_j) {
    force(Sj); force(num1_j); force(num0_j); force(ldte_j)
    n1 <- paste0("num1_", j); n0 <- paste0("num0_", j); lj <- paste0("ldte_", j)
    list(
      make_custom_block(ctx, n1, num1_j, function(theta, layout)
        d * contrast(theta, layout) * Sj - theta[layout[[n1]]]),
      make_custom_block(ctx, n0, num0_j, function(theta, layout)
        (d - 1) * contrast(theta, layout) * Sj - theta[layout[[n0]]]),
      make_cdf_diff_block(ctx, lj, n1, "denom1", n0, "denom0", ldte_j)
    )
  }

  ng <- length(y_grid)
  F1 <- pt$F1; F0 <- pt$F0; ldte <- pt$ldte
  for (j in seq_len(ng)) {
    Sj <- smooth_ind(y_grid[j], y, h)
    num1_j <- wmean(d * kap * Sj, w)
    num0_j <- wmean((d - 1) * kap * Sj, w)
    blocks <- c(blocks, grid_blocks(j, Sj, num1_j, num0_j, ldte[j]))
  }

  sys <- assemble_system(blocks)
  V <- drlate_vcov(sys, sys$theta0, w, ctx$cluster)

  ldte_idx <- vapply(seq_len(ng), function(j) sys$layout[[paste0("ldte_", j)]],
                     integer(1))
  se <- sqrt(diag(V)[ldte_idx])

  estimates <- data.frame(y = y_grid, F1 = clamp_cdf(y_grid, F1),
                          F0 = clamp_cdf(y_grid, F0), ldte = ldte, se = se)
  Vsub <- V[ldte_idx, ldte_idx, drop = FALSE]
  dimnames(Vsub) <- list(paste0("ldte_", seq_len(ng)),
                         paste0("ldte_", seq_len(ng)))
  list(estimates = estimates, vcov = Vsub)
}
