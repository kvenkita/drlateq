# drlateq: doubly-robust distributional and quantile LATE

This is the reference vignette. It states the model and assumptions,
defines the three estimators and their standard errors, documents the
formula grammar and the main arguments, and shows worked examples with
figures. For a gentle, intuition-first introduction read
[`vignette("lqte-primer")`](https://kvenkita.github.io/drlateq/articles/lqte-primer.md)
instead.

## 1. The model

We observe i.i.d. draws of an outcome $`Y`$, a binary treatment
$`D \in \{0,1\}`$, a binary instrument $`Z \in \{0,1\}`$, and covariates
$`X`$. Potential outcomes are $`Y(1), Y(0)`$ and potential treatments
$`D(1), D(0)`$ index the treatment a unit would take under $`Z=1`$ and
$`Z=0`$. We maintain the standard local-average- treatment-effect
assumptions (Imbens and Angrist 1994; Abadie et al. 2002):

1.  **Independence / unconfounded instrument:**
    $`(Y(1),Y(0),D(1),D(0)) \perp Z \mid X`$.
2.  **Exclusion:** $`Z`$ affects $`Y`$ only through $`D`$.
3.  **First stage / relevance:**
    $`P(D=1\mid Z=1,X) \neq P(D=1\mid Z=0,X)`$.
4.  **Monotonicity:** $`D(1) \ge D(0)`$ — no defiers.
5.  **Overlap:** the instrument propensity score $`p(X)=P(Z=1\mid X)`$
    is bounded away from 0 and 1.

**Compliers** are the units with $`D(1)=1, D(0)=0`$. Under 1–5 the
marginal distributions of $`Y(1)`$ and $`Y(0)`$ are identified *for
compliers*, and with them any functional of those two distributions.

## 2. The estimands

Let $`F_{1}(y)=P\big(Y(1)\le y \mid \text{complier}\big)`$ and
$`F_{0}(y)=P\big(Y(0)\le y \mid \text{complier}\big)`$ be the treated-
and untreated-complier CDFs. drlateq targets

- the **local distributional treatment effect**
  $`\mathrm{LDTE}(y) = F_{1}(y) - F_{0}(y)`$, and
- the **local quantile treatment effect**
  $`\mathrm{LQTE}(\tau) = F_{1}^{-1}(\tau) - F_{0}^{-1}(\tau)`$.

Both are *marginal* contrasts of the two complier distributions. The
LQTE is the horizontal distance between the curves $`F_1`$ and $`F_0`$
at height $`\tau`$; it is not the $`\tau`$-quantile of the individual
treatment effect $`Y(1)-Y(0)`$ unless one additionally assumes rank
invariance, which this package does **not** require or impose.

The complier CDFs are built from intention-to-treat (ITT) contrasts of
three responses, using the identities
``` math
F_1(y)=\frac{\mathrm{ITT}\!\big(D\,\mathbf 1\{Y\le y\}\big)}{\mathrm{ITT}(D)},
\qquad
F_0(y)=\frac{\mathrm{ITT}\!\big(D\,\mathbf 1\{Y\le y\}\big)-\mathrm{ITT}\!\big(\mathbf 1\{Y\le y\}\big)}{\mathrm{ITT}(D)},
```
so that
$`\mathrm{LDTE}(y)=\mathrm{ITT}\!\big(\mathbf 1\{Y\le y\}\big)/\mathrm{ITT}(D)`$,
where $`\mathrm{ITT}(R)=E[R\mid Z=1,X]-E[R\mid Z=0,X]`$ averaged over
$`X`$.

## 3. The three estimators

Each ITT contrast above can be estimated three ways. All target the same
estimand; they differ in which nuisance model must be correct.

| `method` | Nuisance(s) modelled | Consistent if |
|----|----|----|
| `"ipw"` | instrument PS $`p(X)`$ via Abadie-style weighting | $`p(X)`$ correct |
| `"ra"` | outcome distribution regressions $`E[R\mid X,Z]`$ | regressions correct |
| `"aipw"` | both, combined in an augmented-IPW score | **either** correct (doubly robust) |

- **IPW** uses the instrument reweight
  $`\kappa = Z/p(X) - (1-Z)/(1-p(X))`$. The treated-complier CDF
  numerator is $`E[D\,\kappa\,\mathbf 1\{Y\le y\}]`$ and the shared
  denominator is the complier share $`E[D\,\kappa]`$; this is the
  Abadie–Angrist–Imbens $`\kappa`$-weighting (Abadie et al. 2002), with
  the outcome replaced by an indicator.
- **RA** fits a distribution regression — a fractional logit of the
  (smoothed) indicator at each grid point — in each instrument arm and
  contrasts the fitted means.
- **AIPW** augments the regression with the IPW correction, giving a
  Neyman-orthogonal score that is consistent if *either* nuisance is
  correct.

## 4. Smoothing and standard errors

A CDF or quantile is defined through the indicator
$`\mathbf 1\{Y\le y\}`$, which is not differentiable in its threshold.
drlateq replaces it with a smooth kernel CDF
``` math
S(y; Y, h) = \Phi\!\Big(\frac{y - Y}{h}\Big),
```
so every moment becomes differentiable in the parameters. The full
estimator is then a stack of estimating equations — the instrument
propensity score, the distribution regressions, the ITT contrasts, the
complier CDFs, and (for the quantile) the smoothed quantile equation —
assembled into one M-estimation system. The sandwich variance of that
system, computed with a numeric Jacobian, delivers standard errors that
propagate first-stage and nuisance uncertainty automatically.

The default bandwidth **undersmooths**,
$`h \propto \mathrm{sd}(Y)\,n^{-2/7}`$, rather than using the
density-optimal $`n^{-1/5}`$. Undersmoothing makes the $`O(h^2)`$
smoothing bias first-order negligible relative to the $`O(n^{-1/2})`$
sampling error; in simulations this visibly reduces tail *bias* for
skewed outcomes. Its effect on Wald *coverage*, however, is second order
at typical sample sizes — any residual under-coverage you see comes from
the sandwich variance, not the smoothing bias. When coverage is the
priority, use the bootstrap (Section 7) as the cross-check. You can
override `bandwidth` with a number or a function of the outcome.

For the **doubly-robust quantile** effect the smoothed quantile equation
depends on the regression response, which makes the analytic sandwich
heavy; there the standard error comes from a **cluster-aware bootstrap**
instead. Analytic Wald intervals are available for LDTE (all methods)
and for IPW-LQTE.

## 5. The formula grammar

    y ~ d | z | x_ps | x_out

| part | meaning | default |
|----|----|----|
| `y` | outcome | — |
| `d` | binary treatment | — |
| `z` | binary instrument | — |
| `x_ps` | covariates for the instrument propensity score | `1` (none) |
| `x_out` | covariates for the outcome distribution regressions (`ra`/`aipw`) | equal to `x_ps` |

Giving `x_ps` and `x_out` *different* covariates is how you exercise
double robustness: misspecify one while keeping the other correct. The
whole tail is optional — `y ~ d | z` fits with no covariates. `|` is
reserved as the part separator and may not appear inside a covariate
expression.

## 6. Worked example: a distributional effect

``` r

library(drlateq)
set.seed(20240608)

# Treatment compresses the upper tail of the complier distribution.
n <- 2500
x <- rnorm(n)
z <- rbinom(n, 1, plogis(0.25 * x))
d <- rbinom(n, 1, plogis(-0.2 + 1.3 * z + 0.4 * x))
y0 <- 3 + 1.4 * rnorm(n)
y1 <- 3 + 0.7 * rnorm(n)
y  <- ifelse(d == 1, y1, y0) + 0.5 * x
dat <- data.frame(y, d, z, x)
```

### LDTE across the outcome range

``` r

grid <- as.numeric(quantile(dat$y, seq(0.1, 0.9, 0.1)))
ldte <- drlateq(y ~ d | z | x, dat, estimand = "ldte",
                method = "aipw", y_grid = grid)
ldte
#> Local Distributional Treatment Effects (LDTE) 
#> Compliers; method = aipw, instrument PS = logit, n = 2500
#> Smoothing bandwidth h = 0.1227
#> 
#>            y     F1     F0    LDTE     SE       z Pr(>|z|)
#>  [1,] 1.5700 0.0589 0.2187 -0.1598 0.0337 -4.7435   0.0000
#>  [2,] 2.1223 0.1881 0.3100 -0.1218 0.0446 -2.7320   0.0063
#>  [3,] 2.4529 0.2921 0.4136 -0.1215 0.0504 -2.4123   0.0159
#>  [4,] 2.7469 0.4150 0.5143 -0.0992 0.0537 -1.8467   0.0648
#>  [5,] 2.9905 0.5551 0.5669 -0.0119 0.0544 -0.2180   0.8274
#>  [6,] 3.2427 0.6570 0.6113  0.0457 0.0536  0.8528   0.3938
#>  [7,] 3.5452 0.7521 0.6761  0.0760 0.0509  1.4942   0.1351
#>  [8,] 3.8861 0.8459 0.7440  0.1019 0.0450  2.2660   0.0235
#>  [9,] 4.4017 0.9552 0.8279  0.1273 0.0339  3.7579   0.0002
plot(ldte)
```

![](drlateq_files/figure-html/unnamed-chunk-3-1.png)

The estimated complier CDFs are returned, clamped to $`[0,1]`$ and
rearranged to be monotone, in the `F1`/`F0` columns:

``` r

ldte$estimates[, c("y", "F1", "F0", "ldte", "se")]
#>               y         F1        F0        ldte         se
#> ldte_1 1.570001 0.05892765 0.2187463 -0.15981863 0.03369198
#> ldte_2 2.122295 0.18811934 0.3099552 -0.12183583 0.04459542
#> ldte_3 2.452876 0.29212473 0.4135942 -0.12146946 0.05035406
#> ldte_4 2.746945 0.41501381 0.5142559 -0.09924206 0.05374116
#> ldte_5 2.990476 0.55508501 0.5669443 -0.01185927 0.05440267
#> ldte_6 3.242704 0.65701891 0.6112894  0.04572950 0.05362512
#> ldte_7 3.545203 0.75213637 0.6761260  0.07601042 0.05087005
#> ldte_8 3.886149 0.84589723 0.7439962  0.10190105 0.04497017
#> ldte_9 4.401726 0.95522183 0.8278725  0.12734935 0.03388827
```

### LQTE across quantiles

For the quantile effect we use the IPW estimator, whose sandwich
standard errors are analytic and instant. (The doubly-robust
`method = "aipw"` targets the same estimand but obtains its quantile
standard errors from a bootstrap that refits every draw, so it is much
slower — see the note below.)

``` r

lqte <- drlateq(y ~ d | z | x, dat, estimand = "lqte",
                method = "ipw", tau = seq(0.1, 0.9, 0.1))
lqte
#> Local Quantile Treatment Effects (LQTE) 
#> Compliers; method = ipw, instrument PS = logit, n = 2500
#> Smoothing bandwidth h = 0.1227
#> 
#>       tau     q1     q0    LQTE     SE       z Pr(>|z|)
#>  [1,] 0.1 1.7832 0.6815  1.1017 0.1698  6.4869   0.0000
#>  [2,] 0.2 2.1610 1.4495  0.7115 0.1988  3.5792   0.0003
#>  [3,] 0.3 2.4886 2.0342  0.4544 0.2814  1.6150   0.1063
#>  [4,] 0.4 2.7246 2.4093  0.3153 0.1136  2.7744   0.0055
#>  [5,] 0.5 2.8948 2.6902  0.2047 0.1390  1.4728   0.1408
#>  [6,] 0.6 3.0895 3.1958 -0.1063 0.2081 -0.5106   0.6096
#>  [7,] 0.7 3.3784 3.6630 -0.2846 0.1936 -1.4701   0.1415
#>  [8,] 0.8 3.7185 4.2755 -0.5570 0.1919 -2.9017   0.0037
#>  [9,] 0.9 4.0839 4.8456 -0.7617 0.1747 -4.3612   0.0000
plot(lqte)
```

![](drlateq_files/figure-html/unnamed-chunk-5-1.png)

A negative LQTE that grows in magnitude toward the upper quantiles is
the signature of upper-tail compression: treatment pulls down the units
that would otherwise have been at the top, while leaving the bottom
roughly in place.

The doubly-robust quantile estimator is requested the same way, with a
bootstrap replication count; budget a few minutes at this sample size:

``` r

drlateq(y ~ d | z | x, dat, estimand = "lqte", method = "aipw",
        tau = seq(0.1, 0.9, 0.1), B = 999, seed = 1)
```

## 7. Inference options

[`confint()`](https://rdrr.io/r/stats/confint.html) defaults to the Wald
interval where one is available and otherwise to the bootstrap; you can
always force a method.

``` r

# Wald (sandwich) interval for an IPW LQTE
ipw <- drlateq(y ~ d | z | x, dat, estimand = "lqte", method = "ipw",
               tau = c(0.25, 0.5, 0.75))
confint(ipw)                                  # Wald
#>                2.5 %    97.5 %
#> tau=0.25  0.22600725 0.9601791
#> tau=0.50 -0.06770621 0.4770477
#> tau=0.75 -0.99290376 0.1376922
```

``` r

confint(ipw, method = "bootstrap", B = 999, seed = 1)   # bandwidth-free check
```

Cluster-robust variance and the cluster bootstrap are requested through
the `cluster` argument to
[`drlateq()`](https://kvenkita.github.io/drlateq/reference/drlateq.md);
observation weights through `weights`.

## 8. Choosing the bandwidth

``` r

h0 <- sd(dat$y) * length(dat$y)^(-2 / 7)      # the package default
fits <- sapply(c(0.5, 1, 2) * h0, function(h)
  drlateq(y ~ d | z | x, dat, estimand = "lqte", method = "ipw",
          tau = 0.5, bandwidth = h)$estimates$lqte)
setNames(fits, c("0.5x", "1x", "2x"))
#>      0.5x        1x        2x 
#> 0.2052445 0.2046707 0.1843866
```

Point estimates should be stable across a band of plausible $`h`$; large
movement is a sign that the grid or sample is too thin to resolve the
quantile.

## 9. Where drlateq sits

drlateq is the distributional sibling of
[drlate](https://github.com/kvenkita/drlate), which estimates the
doubly-robust *mean* LATE (and LATT). It extends that machinery from the
mean to the full outcome distribution. Relative to existing IV-quantile
software in R, it is the estimator that (i) targets the *unconditional*
complier distribution under a binary instrument, (ii) is *doubly
robust*, and (iii) reports *analytic sandwich* standard errors for the
distributional effects rather than relying on the bootstrap alone. See
the README for the full landscape comparison.

## References

Abadie, Alberto, Joshua Angrist, and Guido Imbens. 2002. “Instrumental
Variables Estimates of the Effect of Subsidized Training on the
Quantiles of Trainee Earnings.” *Econometrica* 70 (1): 91–117.

Imbens, Guido W., and Joshua D. Angrist. 1994. “Identification and
Estimation of Local Average Treatment Effects.” *Econometrica* 62 (2):
467–75.
