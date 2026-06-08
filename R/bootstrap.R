# Cluster-aware nonparametric bootstrap for the LDTE/LQTE point estimates.
# Each draw resamples observations (or whole clusters), refits the instrument
# propensity score, and recomputes the closed-form point estimates only (no
# sandwich) via ldte_point()/lqte_point(). Used as a bandwidth-free
# cross-check on the smoothed-EE analytic standard errors.

#' Resample a drlateq ctx by row indices and refit the propensity score.
#' @noRd
ctx_resample_q <- function(ctx, idx) {
  b <- ctx
  b$y <- ctx$y[idx]; b$d <- ctx$d[idx]; b$z <- ctx$z[idx]; b$w <- ctx$w[idx]
  b$Xz <- ctx$Xz[idx, , drop = FALSE]
  b$Xout <- if (is.null(ctx$Xout)) NULL else ctx$Xout[idx, , drop = FALSE]
  b$cluster <- if (is.null(ctx$cluster)) NULL else ctx$cluster[idx]
  b$n <- length(idx)
  b$osample <- TRUE                 # tolerate overlap edge cases within a draw
  b$ps <- fit_ps(b)
  b
}

#' One bootstrap draw: resample, refit, return the effect vector or NAs.
#' @noRd
boot_draw_q <- function(ctx, units, unit_rows, effect_fun, p) {
  take <- sample(length(units), replace = TRUE)
  idx <- unlist(unit_rows[take], use.names = FALSE)
  tryCatch(
    suppressWarnings(suppressMessages(effect_fun(ctx_resample_q(ctx, idx)))),
    error = function(e) rep(NA_real_, p)
  )
}

#' Generic cluster-aware bootstrap for any effect function of a resampled ctx.
#' `effect_fun(ctx)` must return a length-`p` numeric vector.
#' Returns list(se, ci, reps, reps_ok).
#' @noRd
boot_effect <- function(ctx, effect_fun, p, B = 999L, level = 0.95,
                        seed = NULL) {
  if (is.null(ctx$cluster)) {
    units <- seq_len(ctx$n)
    unit_rows <- as.list(units)
  } else {
    units <- unique(ctx$cluster)
    unit_rows <- split(seq_len(ctx$n), ctx$cluster)[as.character(units)]
    if (length(units) < 30L) {
      warning("cluster bootstrap with only ", length(units), " clusters: ",
              "percentile intervals may be unreliable.", call. = FALSE)
    }
  }

  if (!is.null(seed)) {
    old_kind <- RNGkind("L'Ecuyer-CMRG")
    on.exit(do.call(RNGkind, as.list(old_kind)), add = TRUE)
    set.seed(seed)
  }

  draws <- lapply(seq_len(B), function(i)
    boot_draw_q(ctx, units, unit_rows, effect_fun, p))
  draws <- do.call(rbind, draws)

  draws[!is.finite(draws)] <- NA_real_   # treat Inf/NaN draws as failures
  ok <- stats::complete.cases(draws)
  n_fail <- sum(!ok)
  if (n_fail > 0 && n_fail / B > 0.01) {
    warning(n_fail, " of ", B, " bootstrap draws failed and were dropped.",
            call. = FALSE)
  }
  good <- draws[ok, , drop = FALSE]
  if (nrow(good) < 2L) {
    stop("the bootstrap failed in nearly all draws; check sample size and ",
         "overlap.", call. = FALSE)
  }

  a <- (1 - level) / 2
  ci <- t(apply(good, 2, stats::quantile, probs = c(a, 1 - a)))
  list(se = apply(good, 2, stats::sd), ci = ci, reps = B, reps_ok = nrow(good))
}

#' Bootstrap a fitted drlateq object (dispatches on estimand and method).
#' @noRd
drlateq_boot <- function(fit, B = 999L, level = 0.95, seed = NULL) {
  ctx <- fit$ctx; h <- fit$h
  aug <- fit$method == "aipw"
  if (fit$estimand == "lqte") {
    grid <- fit$estimates$tau
    effect_fun <- if (fit$method == "ipw") {
      function(c2) lqte_point(c2, grid, h)$lqte
    } else {
      function(c2) lqte_dr_point(c2, grid, h, augment = aug)$lqte
    }
  } else {
    grid <- fit$estimates$y
    effect_fun <- if (fit$method == "ipw") {
      function(c2) ldte_point(c2, grid, h)$ldte
    } else {
      function(c2) dr_cdf_point(c2, grid, h, augment = aug)$ldte
    }
  }
  boot_effect(ctx, effect_fun, length(grid), B = B, level = level, seed = seed)
}
