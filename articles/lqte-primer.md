# A primer on local distributional and quantile treatment effects

This primer is the gentle introduction. It assumes you have run an
instrumental-variables regression before but have never thought about
the *distribution* of a treatment effect. The companion vignette,
[`vignette("drlateq")`](https://kvenkita.github.io/drlateq/articles/drlateq.md),
is the reference manual: it states the assumptions formally and
documents every argument.

## The question this package answers

You have a treatment `D` (0/1) that you suspect is endogenous — people
who take it differ from people who don’t in ways you cannot see. You
also have an instrument `Z` (0/1): something that nudges people toward
the treatment but is otherwise unrelated to their outcome. The classic
tool here is the **local average treatment effect** (LATE): the average
effect of `D` on the outcome `Y`, *for compliers* — the people who take
the treatment when nudged and skip it otherwise.

The LATE is a single number: an average. But an average can hide
everything that matters. A training program might raise mean earnings by
\$2,000 and yet *lower* earnings at the bottom of the distribution while
raising them at the top. A drug might shift the median not at all and
still move the tails. To see that, you need the effect at *every point
of the outcome distribution*, not just its mean.

drlateq estimates two such objects, both for the same complier
subpopulation that LATE describes:

- the **local distributional treatment effect (LDTE)** — how treatment
  reshapes the whole complier outcome distribution; and
- the **local quantile treatment effect (LQTE)** — the gap between the
  treated and untreated complier distributions at a given quantile (the
  10th percentile, the median, the 90th, …).

## A first example

We will simulate a world where the treatment adds a constant 1 to
everyone’s outcome, so the *true* effect is the same at every quantile.
The instrument depends on a covariate `x`, and so does selection into
treatment — exactly the setting where naive comparisons are biased.

``` r

library(drlateq)

set.seed(42)
n <- 4000
x <- rnorm(n)
z <- rbinom(n, 1, plogis(0.3 * x))                 # instrument
d <- rbinom(n, 1, plogis(-0.3 + 1.4 * z + 0.5 * x)) # endogenous treatment
y <- 1 + d + x + rnorm(n)                            # constant effect of 1
dat <- data.frame(y, d, z, x)
```

The formula has up to four parts, separated by `|`:

       y   ~   d   |   z   |   x_ps   |   x_out
    outcome  treatment  instrument  PS covariates  outcome-model covariates

The simplest call asks for the LQTE at three quantiles. We use the IPW
estimator here because its standard errors are analytic and instant; the
doubly-robust `method = "aipw"` targets the same effect (more on it
below).

``` r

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

Because the true effect is a constant shift of 1, the three LQTE
estimates should all sit near 1 — and they do, each with a confidence
interval you can read off `confint(fit)`.

``` r

confint(fit)
#>              2.5 %   97.5 %
#> tau=0.25 0.8587264 1.410292
#> tau=0.50 0.7737850 1.353198
#> tau=0.75 1.0728801 1.482623
```

Swapping in the doubly-robust estimator is a one-word change; its
quantile standard errors come from a bootstrap, so it is slower:

``` r

drlateq(y ~ d | z | x, data = dat, estimand = "lqte", method = "aipw",
        tau = c(0.25, 0.5, 0.75), B = 999, seed = 1)
```

## Reading a distributional effect

A pure location shift is the easy case. The interesting case is when
treatment changes the *shape* of the distribution. Here treatment
compresses the upper tail: it helps people who would otherwise do poorly
more than it helps people who would do well.

``` r

set.seed(7)
n <- 5000
x <- rnorm(n)
z <- rbinom(n, 1, plogis(0.2 * x))
d <- rbinom(n, 1, plogis(-0.2 + 1.3 * z + 0.4 * x))
# untreated: spread out; treated: same centre, smaller spread -> negative LQTE
# at high tau, positive at low tau
y0 <- 2 + 1.5 * rnorm(n)
y1 <- 2 + 0.6 * rnorm(n)
y  <- ifelse(d == 1, y1, y0) + 0.5 * x
dat2 <- data.frame(y, d, z, x)

fit2 <- drlateq(y ~ d | z | x, data = dat2, estimand = "lqte",
                method = "ipw", tau = seq(0.1, 0.9, 0.1))
plot(fit2)
```

![](lqte-primer_files/figure-html/unnamed-chunk-6-1.png)

The curve crosses zero: a positive LQTE at low quantiles (treatment
lifts the people who would have been at the bottom) and a negative LQTE
at high quantiles (it pulls down the people who would have been at the
top). A single LATE number would have reported something close to zero
and missed the entire story.

## A crucial caveat about quantile effects

The LQTE at `tau = 0.9` is **not** “the treatment effect for the person
at the 90th percentile.” It is the horizontal distance between the
treated and untreated complier distributions at their respective 90th
percentiles. Treatment can reshuffle who ends up where, and the LQTE
does not track individuals across that reshuffling unless you are
willing to assume rank invariance (that treatment preserves everyone’s
relative position). drlateq estimates the distributional object, which
is always identified; it does not assume rank invariance. Keep the
interpretation marginal: it is about distributions, not about named
individuals.

## Three estimators, one estimand

You will see three values of `method`. They target the *same* effect
and, when their models are correct, agree up to sampling noise. They
differ in what has to be right for the answer to be trustworthy.

| `method` | What it models | Consistent when |
|----|----|----|
| `"ipw"` | only the instrument propensity score P(Z = 1 \| x) | the propensity score is correct |
| `"ra"` | only the outcome distribution given x and Z | the outcome regressions are correct |
| `"aipw"` | both | **either** the propensity score **or** the outcome regressions is correct |

The last row is the doubly-robust promise: `aipw` gives you two chances
to be right. That is why it is the recommended default for the
distributional estimands.

## Seeing double robustness work

The four-part formula lets you hand the propensity score and the outcome
model *different* covariates — which is exactly how you stress-test
double robustness. Below we deliberately starve the propensity score
(intercept only, `1`) while giving the outcome model the real covariate
`x`. The doubly-robust estimator still lands on the truth because one of
its two models is right.

``` r

set.seed(11)
n <- 6000
x <- rnorm(n)
z <- rbinom(n, 1, plogis(0.3 * x))
d <- rbinom(n, 1, plogis(-0.3 + 1.4 * z + 0.5 * x))
y <- 1 + d + x + rnorm(n)
dat3 <- data.frame(y, d, z, x)
g <- as.numeric(quantile(y, 0.5))

# correct outcome model (x_out = x), broken propensity score (x_ps = 1)
dr   <- drlateq(y ~ d | z | 1 | x, dat3, estimand = "ldte",
                method = "aipw", y_grid = g)$estimates$ldte
# IPW has only the broken propensity score to lean on
ipw  <- drlateq(y ~ d | z | 1,     dat3, estimand = "ldte",
                method = "ipw",  y_grid = g)$estimates$ldte
c(doubly_robust = dr, ipw_only = ipw)
#> doubly_robust      ipw_only 
#>    -0.2650805    -0.4658922
```

The doubly-robust estimate stays close to the LDTE implied by the
constant effect, while the IPW-only estimate — which has nothing but the
misspecified propensity score — drifts away.

## How the standard errors are made

Every estimate needs an honest standard error that accounts for the fact
that the propensity score and the outcome regressions were themselves
*estimated*, not known. drlateq does this by stacking the score
equations of every stage — propensity score, distribution regressions,
the complier CDF, the quantile — into one big system of estimating
equations and applying the M-estimation sandwich to the whole thing. To
make a quantile (which is defined by a step function) play nicely with
this machinery, the step is replaced by a smooth kernel; the amount of
smoothing shrinks with the sample size at a rate chosen so it does not
bias the confidence intervals.

For the doubly-robust *quantile* effect the algebra gets heavy, so there
the standard error comes from a cluster-aware bootstrap instead —
slower, but assumption-light. You can always request the bootstrap
explicitly:

``` r

confint(fit, method = "bootstrap", B = 999, seed = 1)
```

## When to reach for this package

Use drlateq when **all** of the following hold: your treatment is binary
and endogenous; you have a binary (or you have coarsened to binary)
instrument; you believe the usual LATE assumptions (relevance,
exclusion, monotonicity); and you care about more than the average — the
tails, the spread, the median, the shape. If you only need the average
effect, the sibling package [drlate](https://github.com/kvenkita/drlate)
is the right tool. If you want the formal treatment and the full
argument reference, read
[`vignette("drlateq")`](https://kvenkita.github.io/drlateq/articles/drlateq.md).
