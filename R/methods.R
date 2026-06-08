# S3 methods for the drlateq object.

#' @noRd
.effect_col <- function(object) {
  if (object$estimand == "lqte") "lqte" else "ldte"
}

#' @noRd
.effect_labels <- function(object) {
  if (object$estimand == "lqte") {
    paste0("tau=", format(object$estimates$tau))
  } else {
    paste0("y=", format(object$estimates$y))
  }
}

#' Coefficients (the LDTE/LQTE point estimates)
#' @param object A `drlateq` object.
#' @param ... Ignored.
#' @return A named numeric vector of effect estimates.
#' @exportS3Method stats::coef drlateq
coef.drlateq <- function(object, ...) {
  stats::setNames(object$estimates[[.effect_col(object)]],
                  .effect_labels(object))
}

#' Variance-covariance of the effect estimates
#' @param object A `drlateq` object.
#' @param ... Ignored.
#' @return The covariance matrix of the LDTE/LQTE estimates.
#' @exportS3Method stats::vcov drlateq
vcov.drlateq <- function(object, ...) {
  V <- object$vcov
  dimnames(V) <- list(.effect_labels(object), .effect_labels(object))
  V
}

#' Number of observations used
#' @param object A `drlateq` object.
#' @param ... Ignored.
#' @return Integer sample size.
#' @exportS3Method stats::nobs drlateq
nobs.drlateq <- function(object, ...) object$n

#' Confidence intervals for the effect estimates
#'
#' @param object A `drlateq` object.
#' @param parm Indices of the estimates; defaults to all.
#' @param level Confidence level.
#' @param method `"wald"` (default; smoothed-EE sandwich) or `"bootstrap"`
#'   (cluster-aware percentile interval).
#' @param B Bootstrap replications (when `method = "bootstrap"`).
#' @param seed Optional bootstrap seed.
#' @param ... Ignored.
#' @return A two-column matrix of lower/upper bounds.
#' @exportS3Method stats::confint drlateq
confint.drlateq <- function(object, parm, level = 0.95,
                            method = c("wald", "bootstrap"),
                            B = 999L, seed = NULL, ...) {
  method <- match.arg(method)
  est <- object$estimates[[.effect_col(object)]]
  labs <- .effect_labels(object)
  a <- (1 - level) / 2
  if (method == "wald") {
    se <- object$estimates$se
    q <- stats::qnorm(1 - a)
    ci <- cbind(est - q * se, est + q * se)
  } else {
    bt <- drlateq_boot(object, B = B, level = level, seed = seed)
    ci <- bt$ci
  }
  rownames(ci) <- labs
  colnames(ci) <- paste0(format(100 * c(a, 1 - a), trim = TRUE), " %")
  if (!missing(parm)) {
    if (is.character(parm)) {
      idx <- match(trimws(parm), trimws(labs))
      if (anyNA(idx)) {
        stop("`parm` name(s) not found: ",
             paste(parm[is.na(idx)], collapse = ", "),
             ". Available: ", paste(labs, collapse = ", "), call. = FALSE)
      }
      ci <- ci[idx, , drop = FALSE]
    } else {
      ci <- ci[parm, , drop = FALSE]
    }
  }
  ci
}

#' Print a drlateq object
#' @param x A `drlateq` object.
#' @param digits Number of significant digits.
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @exportS3Method base::print drlateq
print.drlateq <- function(x, digits = 4, ...) {
  title <- if (x$estimand == "lqte") {
    "Local Quantile Treatment Effects (LQTE)"
  } else {
    "Local Distributional Treatment Effects (LDTE)"
  }
  cat(title, "\n")
  cat(sprintf("Compliers; method = %s, instrument PS = %s, n = %d\n",
              x$method, x$ps, x$n))
  cat(sprintf("Smoothing bandwidth h = %.4g\n\n", x$h))
  est <- x$estimates
  eff <- est[[.effect_col(x)]]
  se <- est$se
  z <- eff / se
  pv <- 2 * stats::pnorm(-abs(z))
  if (x$estimand == "lqte") {
    tab <- cbind(tau = est$tau, q1 = est$q1, q0 = est$q0,
                 LQTE = eff, SE = se, z = z, `Pr(>|z|)` = pv)
  } else {
    tab <- cbind(y = est$y, F1 = est$F1, F0 = est$F0,
                 LDTE = eff, SE = se, z = z, `Pr(>|z|)` = pv)
  }
  print(round(tab, digits))
  invisible(x)
}

#' Summarize a drlateq object
#' @param object A `drlateq` object.
#' @param ... Ignored.
#' @return The `drlateq` object with class `summary.drlateq`.
#' @exportS3Method base::summary drlateq
summary.drlateq <- function(object, ...) {
  class(object) <- c("summary.drlateq", class(object))
  object
}

#' @exportS3Method base::print summary.drlateq
print.summary.drlateq <- function(x, digits = 4, ...) {
  cat("Call:\n"); print(x$call); cat("\n")
  class(x) <- "drlateq"
  print(x, digits = digits)
}
