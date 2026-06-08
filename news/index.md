# Changelog

## drlateq 0.0.0.9000

Initial development version.

### Review hardening

- **Stability:** the distribution-regression arm fit now falls back to
  the constant arm mean when the smoothed-indicator response is
  near-constant or pinned against 0/1 (extreme grid points), and
  squeezes the fractional-logit response away from the boundary. This
  removes an intermittent C-level crash in the doubly-robust LQTE
  bootstrap, where extreme inversion-grid points could feed non-finite
  working weights into the GLM’s least-squares step.
- **Correctness:** the per-grid-point and per-tau block factories now
  [`force()`](https://rdrr.io/r/base/force.html) the smoothed indicator
  (and the ITT response) so each stacked moment captures its own grid
  point. Previously these values bound lazily to the final loop
  iteration, corrupting every analytic standard error except the last
  point. Regression tests assert that a point’s standard error is
  identical whether it is fitted alone or as part of a grid.
- **Inference:** the default plug-in bandwidth now uses the
  undersmoothing rate `n^(-2/7)` instead of the density-optimal
  `n^(-1/5)`, which reduces the tail smoothing bias (an
  order-of-magnitude argument, borne out in simulation for skewed
  outcomes). Its effect on Wald coverage is second order at typical
  sample sizes; the bandwidth-free bootstrap remains the recommended
  cross-check when coverage is the priority.
- **Double robustness, made testable:** the formula grammar gains an
  optional fourth part, `y ~ d | z | x_ps | x_out`, giving the
  instrument propensity score and the outcome distribution regressions
  separate covariates. Misspecify one while keeping the other correct to
  exercise (and test) the doubly-robust property; `x_out` defaults to
  `x_ps` when omitted.
- **Robustness:** the IPW quantile solver validates its root and falls
  back to monotone CDF inversion when the signed-kappa estimating
  function is non-monotone; the DR-LQTE inversion grid is widened and
  user-controllable (`lqte_grid_n`, `lqte_grid_span`) and warns when an
  extreme `tau` is clamped; reported complier CDFs are clamped to
  `[0, 1]` and rearranged monotone;
  [`confint()`](https://rdrr.io/r/stats/confint.html) accepts effect
  labels by name; non-finite bootstrap draws are treated as failures.

### Milestone 2 (doubly-robust estimators)

- `method = "ra"` (regression adjustment) and `method = "aipw"`
  (augmented IPW; doubly robust) for both LDTE and LQTE. The outcome
  nuisance is a distribution regression — a fractional logit of the
  smoothed indicator at each grid point — so the complier CDFs come from
  doubly-robust ITT contrasts: consistent if either the instrument
  propensity score or the distribution regressions are correct.
- LDTE standard errors for `ra`/`aipw` come from the stacked smoothed-EE
  sandwich; LQTE point estimates invert the doubly-robust complier CDFs
  and their standard errors come from the cluster-aware bootstrap.
- One-sided-noncompliance guard: a distribution-regression arm with no
  within-arm response variation falls back to its constant mean instead
  of a divergent fit.
- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
  effect curve (LQTE over tau, or LDTE over y) with a pointwise
  confidence band.
- Validated: IPW, RA, and AIPW agree under correct nuisances; AIPW
  remains close to the benchmark when the propensity score is
  misspecified.

### Milestone 1 (architecture)

- [`drlateq()`](https://kvenkita.github.io/drlateq/reference/drlateq.md)
  estimates local distributional treatment effects (LDTE) and local
  quantile treatment effects (LQTE) for compliers, with a binary
  endogenous treatment and a binary instrument.
- IPW (Abadie-kappa) complier-CDF estimator: the normalized
  kappa-weighting machinery with the outcome replaced by a smoothed
  indicator, giving the treated- and untreated-complier
  potential-outcome CDFs, their difference (LDTE), and — via
  smoothed-quantile estimating equations — the LQTE.
- Smoothed estimating equations make the quantile moments
  differentiable, so standard errors come from a stacked M-estimation
  sandwich (vendored from the `drlate` package); a cluster-aware
  bootstrap provides a bandwidth-free cross-check.
- Instrument propensity score via logit, CBPS, IPT, or probit.
- S3 methods: `print`, `summary`, `coef`, `vcov`, `confint`, `nobs`.
- Self-validated: complier CDFs reduce to arm empirical CDFs under full
  compliance; LQTE recovers a known location shift; analytic SEs agree
  with the cluster bootstrap; estimates are stable across bandwidths;
  LQTE matches `quantreg` in the non-IV limit.
