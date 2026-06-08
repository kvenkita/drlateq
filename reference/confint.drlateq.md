# Confidence intervals for the effect estimates

Confidence intervals for the effect estimates

## Usage

``` r
# S3 method for class 'drlateq'
confint(
  object,
  parm,
  level = 0.95,
  method = c("wald", "bootstrap"),
  B = 999L,
  seed = NULL,
  ...
)
```

## Arguments

- object:

  A `drlateq` object.

- parm:

  Indices of the estimates; defaults to all.

- level:

  Confidence level.

- method:

  `"wald"` (default; smoothed-EE sandwich) or `"bootstrap"`
  (cluster-aware percentile interval).

- B:

  Bootstrap replications (when `method = "bootstrap"`).

- seed:

  Optional bootstrap seed.

- ...:

  Ignored.

## Value

A two-column matrix of lower/upper bounds.
