
<!-- README.md is generated from README.Rmd. Edit the .Rmd and re-knit. -->

# drlateq

<!-- badges: start -->

[![R-CMD-check](https://github.com/kvenkita/drlateq/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/kvenkita/drlateq/actions/workflows/R-CMD-check.yaml)
[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
<!-- badges: end -->

> Doubly-robust local **distributional** and **quantile** treatment
> effects for compliers, with a binary endogenous treatment and a binary
> instrument.

drlateq estimates how an endogenous binary treatment reshapes the
*entire* outcome distribution of compliers — not just its mean. It is
the distributional sibling of
[drlate](https://github.com/kvenkita/drlate) (doubly-robust mean
LATE/LATT), extending the same stacked M-estimation machinery from the
average effect to the local distributional treatment effect (LDTE) and
the local quantile treatment effect (LQTE).

## Why

The local average treatment effect collapses a treatment’s impact into a
single number. drlateq keeps the whole picture: it tells you whether
treatment lifts the bottom of the distribution, compresses the top,
shifts the median, or changes the spread — for the same compliers that
LATE describes. It does so with estimators that are **doubly robust**
(consistent if *either* the instrument propensity score or the outcome
model is correct) and reports **analytic sandwich standard errors** for
the distributional effects, with a cluster-aware bootstrap as a
bandwidth-free cross-check.

## Installation

``` r
# install.packages("remotes")
remotes::install_github("kvenkita/drlateq")
```

## Quick start

``` r
library(drlateq)

set.seed(42)
n <- 4000
x <- rnorm(n)
z <- rbinom(n, 1, plogis(0.3 * x))                  # binary instrument
d <- rbinom(n, 1, plogis(-0.3 + 1.4 * z + 0.5 * x)) # endogenous treatment
y <- 1 + d + x + rnorm(n)                            # true effect = 1 everywhere
dat <- data.frame(y, d, z, x)

fit <- drlateq(y ~ d | z | x, data = dat,
               estimand = "lqte", method = "ipw",
               tau = c(0.25, 0.5, 0.75))
fit
#> Local Quantile Treatment Effects (LQTE) 
#> Compliers; method = ipw, instrument PS = logit, n = 4000
#> Smoothing bandwidth h = 0.1492
#> 
#>       tau     q1     q0   LQTE     SE       z Pr(>|z|)
#> [1,] 0.25 1.1857 0.0511 1.1345 0.1407  8.0629        0
#> [2,] 0.50 2.1200 1.0565 1.0635 0.1478  7.1949        0
#> [3,] 0.75 3.1858 1.9080 1.2778 0.1045 12.2240        0
```

``` r
plot(fit)
```

<img src="man/figures/README-quickstart-plot-1.png" alt="" width="100%" />

The true effect is a constant shift of 1, recovered at every quantile.
Swap in `method = "aipw"` for the doubly-robust estimator (its quantile
standard errors come from a bootstrap). The formula has up to four
`|`-separated parts — `y ~ d | z | x_ps | x_out` — letting the
instrument propensity score and the outcome distribution regressions use
different covariates, which is how you exercise the double-robustness
property.

## Estimators

| `method` | Models | Consistent when |
|----|----|----|
| `"ipw"` | instrument propensity score (Abadie κ-weighting) | the propensity score is correct |
| `"ra"` | outcome distribution regressions | the regressions are correct |
| `"aipw"` | both (augmented IPW) | **either** is correct — *doubly robust* |

Standard errors come from a smoothed-estimating-equation sandwich for
the LDTE (all methods) and the IPW-LQTE, and from a cluster-aware
bootstrap for the doubly-robust LQTE. The default smoothing bandwidth
undersmooths at `n^(-2/7)` to keep the tail smoothing bias negligible;
the bootstrap is the recommended cross-check when interval coverage is
the priority.

## Where it fits in the R landscape

| Package | Estimand | Binary-IV LATE setting | Doubly robust | Analytic SE |
|----|----|:--:|:--:|:--:|
| **drlateq** | unconditional complier LDTE / LQTE | ✔ | ✔ | ✔ (+ bootstrap) |
| `quantreg` | conditional quantiles (no IV LATE) | ✘ | ✘ | ✔ |
| IVQR-type (Chernozhukov–Hansen) | conditional structural quantiles | partial | ✘ | ✔ |
| `ivqte` (Stata, not R) | Frölich–Melly unconditional QTE | ✔ | ✘ (efficient IPW) | ✔ |

drlateq fills the open niche: a doubly-robust, sandwich-inference
estimator of the *unconditional* complier distribution under a binary
instrument, native to R.

## Documentation

- `vignette("lqte-primer")` — an accessible, intuition-first
  introduction.
- `vignette("drlateq")` — the formal reference: model, assumptions,
  estimators, inference, and the full argument grammar.

## Citation

If you use drlateq in published work, please cite it (see
`citation("drlateq")`) and the underlying methodology: Imbens & Angrist
(1994); Abadie, Angrist & Imbens (2002); Frölich & Melly (2013).

## License

MIT © Kailas Venkitasubramanian
