# User-facing entry point, context builder, and estimator dispatch.

#' Build the estimation context from a multi-part formula.
#'
#' Formula grammar: `y ~ d | z | x` or `y ~ d | z | x_ps | x_out`
#' (outcome ~ treatment | instrument | propensity-score covariates |
#' outcome-model covariates). The third part enters the instrument propensity
#' score P(Z = 1 | X). The optional fourth part gives the covariates for the
#' distribution regressions used by `method = "ra"`/`"aipw"`; when omitted it
#' defaults to the third part (shared covariates). Supplying a fourth part that
#' differs from the third is what lets the double-robustness property be
#' exercised: one nuisance can be deliberately misspecified while the other is
#' correct. For the IPW (Abadie-kappa) estimators the outcome and treatment
#' equations are intercept-only, so only `x_ps` is used. Either covariate part
#' may be `1` (no covariates) and the whole tail may be omitted (`y ~ d | z`).
#' @noRd
drlateq_ctx <- function(formula, data, ivmodel = "logit",
                        weights = NULL, cluster = NULL,
                        pstolerance = 1e-5, osample = FALSE) {
  if (!inherits(formula, "formula")) {
    stop("`formula` must be a formula of the form y ~ d | z | x.",
         call. = FALSE)
  }
  f_str <- paste(deparse(formula), collapse = " ")
  sides <- strsplit(f_str, "~", fixed = TRUE)[[1]]
  if (length(sides) != 2L) {
    stop("`formula` must have exactly one `~`; use y ~ d | z | x.",
         call. = FALSE)
  }
  lhs <- trimws(sides[1])
  rhs_parts <- trimws(strsplit(trimws(sides[2]), "|", fixed = TRUE)[[1]])
  if (length(rhs_parts) < 2L) {
    stop("`formula` must name a treatment and an instrument: y ~ d | z | x.",
         call. = FALSE)
  }
  if (length(rhs_parts) > 4L) {
    stop("`formula` right-hand side has more than four `|`-separated parts. ",
         "The grammar is y ~ d | z | x_ps | x_out; `|` is reserved as the part ",
         "separator and cannot appear inside a covariate expression.",
         call. = FALSE)
  }
  yvar <- lhs
  dvar <- rhs_parts[1]
  zvar <- rhs_parts[2]
  xpart <- if (length(rhs_parts) >= 3L && nzchar(rhs_parts[3])) {
    rhs_parts[3]
  } else {
    "1"
  }
  # Outcome-model covariates: default to the PS covariates when not given.
  xout_part <- if (length(rhs_parts) >= 4L && nzchar(rhs_parts[4])) {
    rhs_parts[4]
  } else {
    xpart
  }

  y <- as.numeric(eval(parse(text = yvar), envir = data))
  d <- as.numeric(eval(parse(text = dvar), envir = data))
  z <- as.numeric(eval(parse(text = zvar), envir = data))
  Xz <- stats::model.matrix(stats::as.formula(paste("~", xpart)), data = data)
  Xout <- if (identical(xout_part, xpart)) {
    Xz
  } else {
    stats::model.matrix(stats::as.formula(paste("~", xout_part)), data = data)
  }

  n0 <- length(y)
  if (length(d) != n0 || length(z) != n0 || nrow(Xz) != n0 ||
      nrow(Xout) != n0) {
    stop("outcome, treatment, instrument, and covariates must have the same ",
         "number of observations (check for NAs in the covariates).",
         call. = FALSE)
  }

  w <- if (is.null(weights)) rep(1, n0) else as.numeric(weights)
  if (length(w) != n0) stop("`weights` length must match the data.", call. = FALSE)
  if (any(w < 0, na.rm = TRUE)) {
    stop("negative weights are not allowed.", call. = FALSE)
  }
  cl <- cluster

  ok <- stats::complete.cases(y, d, z, Xz, Xout, w)
  if (!is.null(cl)) ok <- ok & !is.na(cl)
  keep <- which(ok)
  n <- length(keep)
  if (n == 0L) stop("no complete observations.", call. = FALSE)

  y <- y[keep]; d <- d[keep]; z <- z[keep]; w <- w[keep]
  Xz <- Xz[keep, , drop = FALSE]
  shared_x <- identical(xout_part, xpart)
  Xout <- if (shared_x) Xz else Xout[keep, , drop = FALSE]
  cl <- if (is.null(cl)) NULL else cl[keep]

  check_binary(z, zvar, "instrument")
  check_binary(d, dvar, "treatment")

  Xz <- standardize_mm(Xz, w)
  Xout <- if (shared_x) Xz else standardize_mm(Xout, w)

  ctx <- list(
    y = y, d = d, z = z, w = w, cluster = cl, n = n,
    Xz = Xz, Xout = Xout, ivmodel = ivmodel,
    yvar = yvar, dvar = dvar, zvar = zvar,
    xpart = xpart, xout_part = xout_part,
    pstolerance = pstolerance, osample = osample
  )

  ps <- fit_ps(ctx)
  check_overlap(ps$ps, pstolerance, osample)
  ctx$ps <- ps
  ctx
}

#' Doubly robust local distributional and quantile treatment effects
#'
#' Estimates local distributional treatment effects (LDTE) and local quantile
#' treatment effects (LQTE) for the subpopulation of compliers, with a binary
#' endogenous treatment and a binary instrument.
#'
#' @param formula A multi-part formula `y ~ d | z | x_ps` or
#'   `y ~ d | z | x_ps | x_out`: outcome `y`, binary treatment `d`, binary
#'   instrument `z`, covariates `x_ps` for the instrument propensity score, and
#'   optional covariates `x_out` for the outcome distribution regressions
#'   (`method = "ra"`/`"aipw"`). When `x_out` is omitted it defaults to
#'   `x_ps`; supplying a different `x_out` lets you exercise double robustness
#'   by misspecifying one nuisance while keeping the other correct. Either
#'   covariate part may be `1`, and the whole tail may be omitted (`y ~ d | z`).
#' @param data A data frame.
#' @param estimand `"lqte"` (default) for local quantile treatment effects or
#'   `"ldte"` for local distributional treatment effects.
#' @param method Estimator: `"ipw"` (Abadie-kappa weighting), `"ra"`
#'   (regression adjustment via distribution regression), or `"aipw"`
#'   (augmented IPW; doubly robust). `"ipwra"` (normalized AIPW) is not yet
#'   available. For `estimand = "lqte"` the `"ra"`/`"aipw"` standard errors
#'   are obtained by the bootstrap (see `B`).
#' @param tau For `estimand = "lqte"`, a vector of probabilities in (0, 1).
#' @param y_grid For `estimand = "ldte"`, a vector of outcome values at which
#'   to evaluate the distributional effect. Defaults to the deciles of `y`.
#' @param subpop `"late"` (compliers; default). `"latt"` (treated compliers)
#'   arrives in a later release.
#' @param ps Instrument propensity score model: `"logit"` (default), `"cbps"`,
#'   `"ipt"`, or `"probit"`.
#' @param bandwidth Smoothing bandwidth for the indicator: `"plugin"`
#'   (default), a positive number, or a function of the outcome vector.
#' @param weights Optional non-negative observation weights.
#' @param cluster Optional cluster identifier for cluster-robust variance.
#' @param pstolerance Overlap tolerance for the propensity score.
#' @param osample If `TRUE`, do not error on overlap violations.
#' @param B Bootstrap replications for the `"ra"`/`"aipw"` LQTE standard
#'   errors (ignored otherwise). Each replication refits the propensity score
#'   and re-inverts the complier CDF, so this path is slow (minutes at moderate
#'   `n`); the function emits a one-time message when it starts. Lower `B` or
#'   coarsen `lqte_grid_n` to trade precision for speed.
#' @param seed Optional seed for the LQTE bootstrap.
#' @param lqte_grid_n Number of grid points for the `"ra"`/`"aipw"` LQTE CDF
#'   inversion (default 50).
#' @param lqte_grid_span Length-2 vector of outcome quantile probabilities
#'   bounding the inversion grid (default `c(0.01, 0.99)`). Widen toward
#'   `c(0, 1)` to reach more extreme `tau`.
#'
#' @return An object of class `"drlateq"` with elements `estimates` (a data
#'   frame), `vcov`, `call`, `estimand`, `method`, `subpop`, `h`, and `n`.
#'
#' @examples
#' set.seed(42)
#' n <- 1500
#' x <- rnorm(n)
#' z <- rbinom(n, 1, plogis(0.3 * x))                  # binary instrument
#' d <- rbinom(n, 1, plogis(-0.3 + 1.4 * z + 0.5 * x)) # endogenous treatment
#' y <- 1 + d + x + rnorm(n)
#' dat <- data.frame(y, d, z, x)
#'
#' # IPW local quantile treatment effects with analytic sandwich SEs (fast).
#' fit <- drlateq(y ~ d | z | x, data = dat, estimand = "lqte",
#'                method = "ipw", tau = c(0.25, 0.5, 0.75))
#' fit
#' confint(fit)
#'
#' # Doubly-robust local distributional effect (analytic SE).
#' drlateq(y ~ d | z | x, data = dat, estimand = "ldte", method = "aipw")
#'
#' # Stress-test double robustness: a misspecified (intercept-only) propensity
#' # score but a correct outcome model still recovers the effect.
#' drlateq(y ~ d | z | 1 | x, data = dat, estimand = "ldte", method = "aipw")
#'
#' \donttest{
#' # Doubly-robust LQTE: point estimates by CDF inversion, SEs by the
#' # cluster-aware bootstrap (slower -- refits each draw).
#' drlateq(y ~ d | z | x, data = dat, estimand = "lqte", method = "aipw",
#'         tau = c(0.25, 0.5, 0.75), B = 199, seed = 1)
#' }
#' @export
drlateq <- function(formula, data,
                    estimand = c("lqte", "ldte"),
                    method = c("ipw", "ra", "aipw", "ipwra"),
                    tau = c(0.25, 0.5, 0.75),
                    y_grid = NULL,
                    subpop = c("late", "latt"),
                    ps = c("logit", "cbps", "ipt", "probit"),
                    bandwidth = "plugin",
                    weights = NULL, cluster = NULL,
                    pstolerance = 1e-5, osample = FALSE,
                    B = 999L, seed = NULL,
                    lqte_grid_n = 50L, lqte_grid_span = c(0.01, 0.99)) {
  estimand <- match.arg(estimand)
  method <- match.arg(method)
  subpop <- match.arg(subpop)
  ps <- match.arg(ps)
  cl <- match.call()

  if (method == "ipwra") {
    stop("method = \"ipwra\" (normalized AIPW) is not available in this ",
         "release; use \"aipw\", \"ra\", or \"ipw\".", call. = FALSE)
  }
  if (subpop != "late") {
    stop("subpop = \"latt\" is not available in this release; only ",
         "\"late\" (compliers) is implemented so far.", call. = FALSE)
  }

  if (!is.numeric(lqte_grid_span) || length(lqte_grid_span) != 2L ||
      any(lqte_grid_span < 0) || any(lqte_grid_span > 1) ||
      lqte_grid_span[1] >= lqte_grid_span[2]) {
    stop("`lqte_grid_span` must be two increasing probabilities in [0, 1].",
         call. = FALSE)
  }
  ctx <- drlateq_ctx(formula, data, ivmodel = ps, weights = weights,
                     cluster = cluster, pstolerance = pstolerance,
                     osample = osample)
  ctx$lqte_grid_n <- as.integer(lqte_grid_n)
  ctx$lqte_grid_span <- lqte_grid_span
  h <- resolve_bw(bandwidth, ctx$y)
  augment <- method == "aipw"   # aipw: augmented; ra: regression only

  if (estimand == "ldte") {
    if (is.null(y_grid)) {
      y_grid <- as.numeric(stats::quantile(ctx$y, probs = seq(0.1, 0.9, 0.1)))
    }
    out <- switch(method,
      ipw = ldte_ipw(ctx, y_grid = y_grid, h = h),
      ldte_dr(ctx, y_grid = y_grid, h = h, augment = augment))
  } else {
    if (any(tau <= 0 | tau >= 1)) {
      stop("`tau` must lie strictly in (0, 1).", call. = FALSE)
    }
    tau <- sort(unique(tau))
    out <- switch(method,
      ipw = lqte_ipw(ctx, tau = tau, h = h),
      lqte_dr(ctx, tau = tau, h = h, augment = augment, B = B, seed = seed))
  }

  structure(
    list(estimates = out$estimates, vcov = out$vcov, call = cl,
         estimand = estimand, method = method, subpop = subpop,
         ps = ps, h = h, n = ctx$n, ctx = ctx),
    class = "drlateq"
  )
}
