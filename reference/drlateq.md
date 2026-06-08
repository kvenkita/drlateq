# Doubly robust local distributional and quantile treatment effects

Estimates local distributional treatment effects (LDTE) and local
quantile treatment effects (LQTE) for the subpopulation of compliers,
with a binary endogenous treatment and a binary instrument.

## Usage

``` r
drlateq(
  formula,
  data,
  estimand = c("lqte", "ldte"),
  method = c("ipw", "ra", "aipw", "ipwra"),
  tau = c(0.25, 0.5, 0.75),
  y_grid = NULL,
  subpop = c("late", "latt"),
  ps = c("logit", "cbps", "ipt", "probit"),
  bandwidth = "plugin",
  weights = NULL,
  cluster = NULL,
  pstolerance = 1e-05,
  osample = FALSE,
  B = 999L,
  seed = NULL,
  lqte_grid_n = 50L,
  lqte_grid_span = c(0.01, 0.99)
)
```

## Arguments

- formula:

  A multi-part formula `y ~ d | z | x_ps` or `y ~ d | z | x_ps | x_out`:
  outcome `y`, binary treatment `d`, binary instrument `z`, covariates
  `x_ps` for the instrument propensity score, and optional covariates
  `x_out` for the outcome distribution regressions
  (`method = "ra"`/`"aipw"`). When `x_out` is omitted it defaults to
  `x_ps`; supplying a different `x_out` lets you exercise double
  robustness by misspecifying one nuisance while keeping the other
  correct. Either covariate part may be `1`, and the whole tail may be
  omitted (`y ~ d | z`).

- data:

  A data frame.

- estimand:

  `"lqte"` (default) for local quantile treatment effects or `"ldte"`
  for local distributional treatment effects.

- method:

  Estimator: `"ipw"` (Abadie-kappa weighting), `"ra"` (regression
  adjustment via distribution regression), or `"aipw"` (augmented IPW;
  doubly robust). `"ipwra"` (normalized AIPW) is not yet available. For
  `estimand = "lqte"` the `"ra"`/`"aipw"` standard errors are obtained
  by the bootstrap (see `B`).

- tau:

  For `estimand = "lqte"`, a vector of probabilities in (0, 1).

- y_grid:

  For `estimand = "ldte"`, a vector of outcome values at which to
  evaluate the distributional effect. Defaults to the deciles of `y`.

- subpop:

  `"late"` (compliers; default). `"latt"` (treated compliers) arrives in
  a later release.

- ps:

  Instrument propensity score model: `"logit"` (default), `"cbps"`,
  `"ipt"`, or `"probit"`.

- bandwidth:

  Smoothing bandwidth for the indicator: `"plugin"` (default), a
  positive number, or a function of the outcome vector.

- weights:

  Optional non-negative observation weights.

- cluster:

  Optional cluster identifier for cluster-robust variance.

- pstolerance:

  Overlap tolerance for the propensity score.

- osample:

  If `TRUE`, do not error on overlap violations.

- B:

  Bootstrap replications for the `"ra"`/`"aipw"` LQTE standard errors
  (ignored otherwise). Each replication refits the propensity score and
  re-inverts the complier CDF, so this path is slow (minutes at moderate
  `n`); the function emits a one-time message when it starts. Lower `B`
  or coarsen `lqte_grid_n` to trade precision for speed.

- seed:

  Optional seed for the LQTE bootstrap.

- lqte_grid_n:

  Number of grid points for the `"ra"`/`"aipw"` LQTE CDF inversion
  (default 50).

- lqte_grid_span:

  Length-2 vector of outcome quantile probabilities bounding the
  inversion grid (default `c(0.01, 0.99)`). Widen toward `c(0, 1)` to
  reach more extreme `tau`.

## Value

An object of class `"drlateq"` with elements `estimates` (a data frame),
`vcov`, `call`, `estimand`, `method`, `subpop`, `h`, and `n`.

## Examples

``` r
set.seed(42)
n <- 1500
x <- rnorm(n)
z <- rbinom(n, 1, plogis(0.3 * x))                  # binary instrument
d <- rbinom(n, 1, plogis(-0.3 + 1.4 * z + 0.5 * x)) # endogenous treatment
y <- 1 + d + x + rnorm(n)
dat <- data.frame(y, d, z, x)

# IPW local quantile treatment effects with analytic sandwich SEs (fast).
fit <- drlateq(y ~ d | z | x, data = dat, estimand = "lqte",
               method = "ipw", tau = c(0.25, 0.5, 0.75))
fit
#> Local Quantile Treatment Effects (LQTE) 
#> Compliers; method = ipw, instrument PS = logit, n = 1500
#> Smoothing bandwidth h = 0.196
#> 
#>       tau     q1     q0   LQTE     SE      z Pr(>|z|)
#> [1,] 0.25 1.2164 0.1279 1.0885 0.1916 5.6818        0
#> [2,] 0.50 1.9525 0.7785 1.1740 0.1658 7.0820        0
#> [3,] 0.75 2.7523 1.6127 1.1396 0.2580 4.4162        0
confint(fit)
#>              2.5 %   97.5 %
#> tau=0.25 0.7130271 1.464002
#> tau=0.50 0.8490795 1.498889
#> tau=0.75 0.6338243 1.645346

# Doubly-robust local distributional effect (analytic SE).
drlateq(y ~ d | z | x, data = dat, estimand = "ldte", method = "aipw")
#> Local Distributional Treatment Effects (LDTE) 
#> Compliers; method = aipw, instrument PS = logit, n = 1500
#> Smoothing bandwidth h = 0.196
#> 
#>             y     F1     F0    LDTE     SE       z Pr(>|z|)
#>  [1,] -0.4503 0.0216 0.1143 -0.0927 0.0362 -2.5584   0.0105
#>  [2,]  0.2010 0.0720 0.2621 -0.1901 0.0449 -4.2366   0.0000
#>  [3,]  0.6938 0.1403 0.4642 -0.3239 0.0519 -6.2444   0.0000
#>  [4,]  1.1085 0.2276 0.6383 -0.4107 0.0542 -7.5807   0.0000
#>  [5,]  1.5135 0.3603 0.7479 -0.3876 0.0549 -7.0548   0.0000
#>  [6,]  1.9172 0.4953 0.8304 -0.3350 0.0536 -6.2551   0.0000
#>  [7,]  2.3095 0.6171 0.8898 -0.2727 0.0500 -5.4550   0.0000
#>  [8,]  2.8380 0.7675 0.9419 -0.1743 0.0441 -3.9509   0.0001
#>  [9,]  3.5216 0.8502 0.9825 -0.1323 0.0357 -3.7080   0.0002

# Stress-test double robustness: a misspecified (intercept-only) propensity
# score but a correct outcome model still recovers the effect.
drlateq(y ~ d | z | 1 | x, data = dat, estimand = "ldte", method = "aipw")
#> Local Distributional Treatment Effects (LDTE) 
#> Compliers; method = aipw, instrument PS = logit, n = 1500
#> Smoothing bandwidth h = 0.196
#> 
#>             y     F1     F0    LDTE     SE       z Pr(>|z|)
#>  [1,] -0.4503 0.0216 0.1142 -0.0927 0.0363 -2.5541   0.0106
#>  [2,]  0.2010 0.0719 0.2619 -0.1900 0.0449 -4.2350   0.0000
#>  [3,]  0.6938 0.1402 0.4640 -0.3238 0.0519 -6.2429   0.0000
#>  [4,]  1.1085 0.2273 0.6380 -0.4107 0.0542 -7.5825   0.0000
#>  [5,]  1.5135 0.3601 0.7476 -0.3876 0.0549 -7.0574   0.0000
#>  [6,]  1.9172 0.4952 0.8301 -0.3349 0.0536 -6.2531   0.0000
#>  [7,]  2.3095 0.6172 0.8898 -0.2726 0.0500 -5.4510   0.0000
#>  [8,]  2.8380 0.7683 0.9427 -0.1743 0.0441 -3.9491   0.0001
#>  [9,]  3.5216 0.8522 0.9842 -0.1320 0.0357 -3.6977   0.0002

# \donttest{
# Doubly-robust LQTE: point estimates by CDF inversion, SEs by the
# cluster-aware bootstrap (slower -- refits each draw).
drlateq(y ~ d | z | x, data = dat, estimand = "lqte", method = "aipw",
        tau = c(0.25, 0.5, 0.75), B = 199, seed = 1)
#> drlateq: bootstrapping 199 draws for doubly-robust LQTE standard errors; this can take several minutes. Lower `B`, coarsen `lqte_grid_n`, or use method = "ipw" for an analytic SE if needed.
#> Local Quantile Treatment Effects (LQTE) 
#> Compliers; method = aipw, instrument PS = logit, n = 1500
#> Smoothing bandwidth h = 0.196
#> 
#>       tau     q1     q0   LQTE     SE      z Pr(>|z|)
#> [1,] 0.25 1.1813 0.1567 1.0246 0.1889 5.4239        0
#> [2,] 0.50 1.9330 0.7679 1.1651 0.1539 7.5706        0
#> [3,] 0.75 2.7426 1.5227 1.2199 0.2710 4.5009        0
# }
```
