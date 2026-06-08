# User-facing entry point, context builder, and estimator dispatch.

#' Build the estimation context from a four-part formula.
#'
#' Formula grammar: `y ~ d | z | x` (outcome ~ treatment | instrument |
#' covariates). The covariate part enters the instrument propensity score;
#' for the IPW (Abadie-kappa) estimators the outcome and treatment equations
#' are intercept-only, so `x` is used only to model P(Z = 1 | X). The covariate
#' part may be `1` (no covariates) and may itself be omitted (`y ~ d | z`).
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
  yvar <- lhs
  dvar <- rhs_parts[1]
  zvar <- rhs_parts[2]
  xpart <- if (length(rhs_parts) >= 3L && nzchar(rhs_parts[3])) {
    rhs_parts[3]
  } else {
    "1"
  }

  y <- as.numeric(eval(parse(text = yvar), envir = data))
  d <- as.numeric(eval(parse(text = dvar), envir = data))
  z <- as.numeric(eval(parse(text = zvar), envir = data))
  Xz <- stats::model.matrix(stats::as.formula(paste("~", xpart)), data = data)

  n0 <- length(y)
  if (length(d) != n0 || length(z) != n0 || nrow(Xz) != n0) {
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

  ok <- stats::complete.cases(y, d, z, Xz, w)
  if (!is.null(cl)) ok <- ok & !is.na(cl)
  keep <- which(ok)
  n <- length(keep)
  if (n == 0L) stop("no complete observations.", call. = FALSE)

  y <- y[keep]; d <- d[keep]; z <- z[keep]; w <- w[keep]
  Xz <- Xz[keep, , drop = FALSE]
  cl <- if (is.null(cl)) NULL else cl[keep]

  check_binary(z, zvar, "instrument")
  check_binary(d, dvar, "treatment")

  Xz <- standardize_mm(Xz, w)

  ctx <- list(
    y = y, d = d, z = z, w = w, cluster = cl, n = n,
    Xz = Xz, ivmodel = ivmodel,
    yvar = yvar, dvar = dvar, zvar = zvar, xpart = xpart,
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
#' @param formula A four-part formula `y ~ d | z | x`: outcome `y`, binary
#'   treatment `d`, binary instrument `z`, and covariates `x` for the
#'   instrument propensity score. The covariate part may be `1` or omitted.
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
#'   errors (ignored otherwise).
#' @param seed Optional seed for the LQTE bootstrap.
#'
#' @return An object of class `"drlateq"` with elements `estimates` (a data
#'   frame), `vcov`, `call`, `estimand`, `method`, `subpop`, `h`, and `n`.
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
                    B = 999L, seed = NULL) {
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

  ctx <- drlateq_ctx(formula, data, ivmodel = ps, weights = weights,
                     cluster = cluster, pstolerance = pstolerance,
                     osample = osample)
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
