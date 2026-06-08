# IPW (Abadie-kappa) complier-quantile estimator and the local quantile
# treatment effect (LQTE).
#
# For probability tau the treated- and untreated-complier quantiles solve the
# smoothed estimating equations
#   E[ D     * kap * (S(q1; Y, h) - tau) ] = 0   <=>  F_{Y(1)|c}(q1) = tau
#   E[ (D-1) * kap * (S(q0; Y, h) - tau) ] = 0   <=>  F_{Y(0)|c}(q0) = tau
# with kap = Z/p - (1-Z)/(1-p) and S the smoothed indicator. The quantile
# parameter enters S smoothly, so the moment is differentiable and the
# numeric-Jacobian sandwich yields the SE of LQTE(tau) = q1 - q0 directly.

#' Scalar difference block: moment is the LQTE parameter minus (q1 - q0).
#' @noRd
make_diff_block <- function(ctx, eq, a, b, start) {
  n <- ctx$n
  new_block(eq, eq, start, function(theta, layout)
    cbind(rep(theta[layout[[eq]]] - (theta[layout[[a]]] - theta[layout[[b]]]),
              n)))
}

#' Solve a smoothed complier-quantile estimating equation for one arm.
#' `armw` is the per-observation weight D*kap (treated) or (D-1)*kap (untreated).
#'
#' The kappa reweight kap = Z/p - (1-Z)/(1-p) is signed, so the sample
#' estimating function `f(q) = E_w[armw*(S(q)-tau)]` is not guaranteed monotone
#' and `uniroot` can land on a spurious crossing or return a root outside the
#' support under `extendInt`. We therefore validate the root and, on failure,
#' fall back to inverting the rearranged (monotone, clamped) smoothed complier
#' CDF on a fine grid.
#' @noRd
solve_cquantile <- function(armw, y, w, h, tau) {
  f <- function(q) wmean(armw * (smooth_ind(q, y, h) - tau), w)
  rng <- range(y)
  root <- tryCatch(
    stats::uniroot(f, interval = rng, extendInt = "yes", tol = 1e-8)$root,
    error = function(e) NA_real_
  )
  if (is.finite(root) && root >= rng[1] && root <= rng[2] &&
      abs(f(root)) < 1e-6) {
    return(root)
  }
  # Fallback: invert the monotone-rearranged smoothed complier CDF.
  gq <- seq(rng[1], rng[2], length.out = 512L)
  denom <- wmean(armw, w)
  Fhat <- vapply(gq, function(q) wmean(armw * smooth_ind(q, y, h), w) / denom,
                 numeric(1))
  invert_cdf(gq, Fhat, tau)
}

#' Closed-form complier-quantile point estimates over a tau grid (no sandwich).
#' Reused by the estimator and the bootstrap.
#' @noRd
lqte_point <- function(ctx, tau, h) {
  w <- ctx$w; d <- ctx$d; y <- ctx$y; ps <- ctx$ps
  kap <- ps$wt1 - ps$wt0
  armw1 <- d * kap; armw0 <- (d - 1) * kap
  nt <- length(tau)
  q1 <- q0 <- lqte <- numeric(nt)
  for (k in seq_len(nt)) {
    q1[k] <- solve_cquantile(armw1, y, w, h, tau[k])
    q0[k] <- solve_cquantile(armw0, y, w, h, tau[k])
    lqte[k] <- q1[k] - q0[k]
  }
  list(q1 = q1, q0 = q0, lqte = lqte)
}

#' IPW complier-quantile estimator over a tau grid; returns the LQTE.
#' @noRd
lqte_ipw <- function(ctx, tau, h) {
  w <- ctx$w; z <- ctx$z; d <- ctx$d; y <- ctx$y; ps <- ctx$ps
  setup <- drlateq_ps_setup(ctx)
  rw1 <- setup$rw1; rw0 <- setup$rw0

  kap <- ps$wt1 - ps$wt0
  armw1 <- d * kap            # treated-complier weight
  armw0 <- (d - 1) * kap      # untreated-complier weight

  contrast <- function(theta, layout)
    z * rw1(theta, layout) - (1 - z) * rw0(theta, layout)

  # Per-tau block factory: own environment, and force() the promises now so the
  # closures capture this iteration's tau rather than binding lazily to the
  # final loop value (R's loop/closure late-binding trap).
  tau_blocks <- function(k, tau_k, q1_k, q0_k, lqte_k) {
    force(tau_k); force(q1_k); force(q0_k); force(lqte_k)
    q1 <- paste0("q1_", k); q0 <- paste0("q0_", k); lk <- paste0("lqte_", k)
    list(
      make_custom_block(ctx, q1, q1_k, function(theta, layout)
        d * contrast(theta, layout) *
          (smooth_ind(theta[layout[[q1]]], y, h) - tau_k)),
      make_custom_block(ctx, q0, q0_k, function(theta, layout)
        (d - 1) * contrast(theta, layout) *
          (smooth_ind(theta[layout[[q0]]], y, h) - tau_k)),
      make_diff_block(ctx, lk, q1, q0, lqte_k)
    )
  }

  pt <- lqte_point(ctx, tau, h)
  q1 <- pt$q1; q0 <- pt$q0; lqte <- pt$lqte
  blocks <- setup$blocks
  nt <- length(tau)
  for (k in seq_len(nt)) {
    blocks <- c(blocks, tau_blocks(k, tau[k], q1[k], q0[k], lqte[k]))
  }

  sys <- assemble_system(blocks)
  V <- drlate_vcov(sys, sys$theta0, w, ctx$cluster)

  lqte_idx <- vapply(seq_len(nt), function(k) sys$layout[[paste0("lqte_", k)]],
                     integer(1))
  se <- sqrt(diag(V)[lqte_idx])

  estimates <- data.frame(tau = tau, q1 = q1, q0 = q0, lqte = lqte, se = se)
  Vsub <- V[lqte_idx, lqte_idx, drop = FALSE]
  dimnames(Vsub) <- list(paste0("lqte_", seq_len(nt)),
                         paste0("lqte_", seq_len(nt)))
  list(estimates = estimates, vcov = Vsub)
}
