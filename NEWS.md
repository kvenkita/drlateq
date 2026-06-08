# drlateq 0.0.0.9000

Initial development version.

## Milestone 2 (doubly-robust estimators)

* `method = "ra"` (regression adjustment) and `method = "aipw"` (augmented
  IPW; doubly robust) for both LDTE and LQTE. The outcome nuisance is a
  distribution regression — a fractional logit of the smoothed indicator at
  each grid point — so the complier CDFs come from doubly-robust ITT
  contrasts: consistent if either the instrument propensity score or the
  distribution regressions are correct.
* LDTE standard errors for `ra`/`aipw` come from the stacked smoothed-EE
  sandwich; LQTE point estimates invert the doubly-robust complier CDFs and
  their standard errors come from the cluster-aware bootstrap.
* One-sided-noncompliance guard: a distribution-regression arm with no
  within-arm response variation falls back to its constant mean instead of a
  divergent fit.
* `plot()` draws the effect curve (LQTE over tau, or LDTE over y) with a
  pointwise confidence band.
* Validated: IPW, RA, and AIPW agree under correct nuisances; AIPW remains
  close to the benchmark when the propensity score is misspecified.

## Milestone 1 (architecture)

* `drlateq()` estimates local distributional treatment effects (LDTE) and
  local quantile treatment effects (LQTE) for compliers, with a binary
  endogenous treatment and a binary instrument.
* IPW (Abadie-kappa) complier-CDF estimator: the normalized kappa-weighting
  machinery with the outcome replaced by a smoothed indicator, giving the
  treated- and untreated-complier potential-outcome CDFs, their difference
  (LDTE), and — via smoothed-quantile estimating equations — the LQTE.
* Smoothed estimating equations make the quantile moments differentiable, so
  standard errors come from a stacked M-estimation sandwich (vendored from the
  `drlate` package); a cluster-aware bootstrap provides a bandwidth-free
  cross-check.
* Instrument propensity score via logit, CBPS, IPT, or probit.
* S3 methods: `print`, `summary`, `coef`, `vcov`, `confint`, `nobs`.
* Self-validated: complier CDFs reduce to arm empirical CDFs under full
  compliance; LQTE recovers a known location shift; analytic SEs agree with
  the cluster bootstrap; estimates are stable across bandwidths; LQTE matches
  `quantreg` in the non-IV limit.
