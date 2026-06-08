# Doubly-robust (AIPW) and regression-adjustment (RA) complier-CDF estimators
# and the LDTE / LQTE derived from them.
#
# Treated- and untreated-complier CDFs at grid point y_j:
#   F1(y_j) =  ITT(D * S_j)            / ITT(D)
#   F0(y_j) = (ITT(D * S_j) - ITT(S_j)) / ITT(D)
#   LDTE(y_j) = F1 - F0 = ITT(S_j) / ITT(D)
# Each ITT is the AIPW (method = "aipw") or RA (method = "ra") contrast from
# cdf-nuisance.R. The estimator is doubly robust: consistent if EITHER the
# instrument propensity score OR the distribution regressions are correct.

#' Scalar ratio block: moment is the parameter minus num/den (by equation name).
#' @noRd
make_ratio_block <- function(ctx, eq, num_eq, den_eq, start) {
  n <- ctx$n
  new_block(eq, eq, start, function(theta, layout)
    cbind(rep(theta[layout[[eq]]] -
                theta[layout[[num_eq]]] / theta[layout[[den_eq]]], n)))
}

#' Closed-form DR/RA complier-CDF point estimates over an outcome grid.
#' @noRd
dr_cdf_point <- function(ctx, y_grid, h, augment) {
  y <- ctx$y; d <- ctx$d
  denom <- itt_components(ctx, d, "binomial", augment)$itt   # ITT(D)
  ng <- length(y_grid)
  F1 <- F0 <- ldte <- numeric(ng)
  for (j in seq_len(ng)) {
    Sj <- smooth_ind(y_grid[j], y, h)
    ittDS <- itt_components(ctx, d * Sj, "binomial", augment)$itt
    ittS  <- itt_components(ctx, Sj, "binomial", augment)$itt
    F1[j] <- ittDS / denom
    F0[j] <- (ittDS - ittS) / denom
    ldte[j] <- ittS / denom
  }
  list(F1 = F1, F0 = F0, ldte = ldte, denom = denom)
}

#' DR/RA LDTE estimator with the stacked smoothed-EE sandwich.
#' @noRd
ldte_dr <- function(ctx, y_grid, h, augment) {
  y <- ctx$y; d <- ctx$d; z <- ctx$z
  setup <- drlateq_ps_setup(ctx)
  ew1 <- function(theta, layout) z * setup$rw1(theta, layout)        # Z/p
  ew0 <- function(theta, layout) (1 - z) * setup$rw0(theta, layout)  # (1-Z)/(1-p)

  blocks <- if (augment) setup$blocks else list()  # RA needs no PS in the stack

  # Shared first stage: denom = ITT(D)
  cD <- itt_components(ctx, d, "binomial", augment)
  blocks <- c(blocks, itt_blocks(ctx, "denom", d, cD, ew1, ew0, augment))
  denom <- cD$itt

  grid_blocks <- function(j, Sj, cS, ldte_j) {
    force(Sj); force(cS); force(ldte_j)
    nS <- paste0("numS_", j); lj <- paste0("ldte_", j)
    c(itt_blocks(ctx, nS, Sj, cS, ew1, ew0, augment),
      list(make_ratio_block(ctx, lj, nS, "denom", ldte_j)))
  }

  ng <- length(y_grid)
  F1 <- F0 <- ldte <- numeric(ng)
  for (j in seq_len(ng)) {
    Sj <- smooth_ind(y_grid[j], y, h)
    cS <- itt_components(ctx, Sj, "binomial", augment)
    cDS <- itt_components(ctx, d * Sj, "binomial", augment)
    F1[j] <- cDS$itt / denom
    F0[j] <- (cDS$itt - cS$itt) / denom
    ldte[j] <- cS$itt / denom
    blocks <- c(blocks, grid_blocks(j, Sj, cS, ldte[j]))
  }

  sys <- assemble_system(blocks)
  V <- drlate_vcov(sys, sys$theta0, ctx$w, ctx$cluster)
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

#' Clamp a CDF estimate to the unit interval and monotonize in y, for display.
#' Operates in ascending-y order and returns values aligned to the input order.
#' Only the reported F1/F0 columns are sanitized; the LDTE point estimate and
#' its standard error (targeted directly by the sandwich) are unaffected.
#' @noRd
clamp_cdf <- function(y, Fhat) {
  o <- order(y)
  out <- numeric(length(Fhat))
  out[o] <- cummax(pmin(pmax(Fhat[o], 0), 1))
  out
}

#' Monotone-rearranged inversion of a DR/RA complier CDF on a fine grid.
#' Returns Q(tau) = inf{ y : F(y) >= tau } with linear interpolation.
#' @noRd
invert_cdf <- function(y_grid, Fhat, tau) {
  o <- order(y_grid)
  yg <- y_grid[o]; Fr <- cummax(pmin(pmax(Fhat[o], 0), 1))  # rearrange monotone
  vapply(tau, function(t) {
    if (t <= Fr[1]) return(yg[1])
    if (t >= Fr[length(Fr)]) return(yg[length(yg)])
    k <- which(Fr >= t)[1]
    if (Fr[k] == Fr[k - 1]) return(yg[k])
    yg[k - 1] + (t - Fr[k - 1]) / (Fr[k] - Fr[k - 1]) * (yg[k] - yg[k - 1])
  }, numeric(1))
}

#' DR/RA LQTE point estimates by inverting the DR complier CDFs on a fine grid.
#' Grid resolution and span come from `ctx` (set by `drlateq()` via
#' `lqte_grid_n`/`lqte_grid_span`) with widened defaults; a `tau` outside the
#' estimated CDF range is clamped to a grid endpoint and triggers a warning,
#' since the inversion cannot reach it.
#' @noRd
lqte_dr_point <- function(ctx, tau, h, augment) {
  grid_n <- if (is.null(ctx$lqte_grid_n)) 50L else ctx$lqte_grid_n
  span <- if (is.null(ctx$lqte_grid_span)) c(0.01, 0.99) else ctx$lqte_grid_span
  yg <- as.numeric(stats::quantile(ctx$y,
                                   probs = seq(span[1], span[2],
                                               length.out = grid_n)))
  yg <- sort(unique(yg))
  pt <- dr_cdf_point(ctx, yg, h, augment)
  rearr <- function(F) cummax(pmin(pmax(F, 0), 1))
  r1 <- range(rearr(pt$F1)); r0 <- range(rearr(pt$F0))
  if (any(tau < r1[1] | tau > r1[2] | tau < r0[1] | tau > r0[2])) {
    warning("some requested `tau` fall outside the estimated complier-CDF ",
            "range; those quantiles are clamped to the grid endpoints and may ",
            "be unstable. Extreme complier quantiles are often unidentified ",
            "in-sample (the estimated complier CDF need not reach 0 or 1), so ",
            "widening `lqte_grid_span` may not remove this -- prefer interior ",
            "`tau`.", call. = FALSE)
  }
  q1 <- invert_cdf(yg, pt$F1, tau)
  q0 <- invert_cdf(yg, pt$F0, tau)
  list(q1 = q1, q0 = q0, lqte = q1 - q0)
}

#' DR/RA LQTE estimator: point estimates by CDF inversion, SEs by the
#' cluster-aware bootstrap (the analytic DR-quantile sandwich is deferred:
#' the distribution-regression response depends on the quantile parameter).
#' @noRd
lqte_dr <- function(ctx, tau, h, augment, B = 999L, seed = NULL) {
  pt <- lqte_dr_point(ctx, tau, h, augment)
  # Each draw refits the propensity score and inverts the DR complier CDF, so
  # this path is markedly slower than the analytic-SE estimators. Warn the user
  # rather than appear to hang.
  message("drlateq: bootstrapping ", B, " draws for doubly-robust LQTE ",
          "standard errors; this can take several minutes. Lower `B`, coarsen ",
          "`lqte_grid_n`, or use method = \"ipw\" for an analytic SE if needed.")
  effect_fun <- function(c2) lqte_dr_point(c2, tau, h, augment)$lqte
  bt <- boot_effect(ctx, effect_fun, length(tau), B = B, seed = seed)
  estimates <- data.frame(tau = tau, q1 = pt$q1, q0 = pt$q0, lqte = pt$lqte,
                          se = bt$se)
  Vsub <- diag(bt$se^2, length(tau))
  dimnames(Vsub) <- list(paste0("lqte_", seq_along(tau)),
                         paste0("lqte_", seq_along(tau)))
  list(estimates = estimates, vcov = Vsub, ci = bt$ci)
}
