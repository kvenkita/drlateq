# Plot a drlateq effect curve

Draws the local quantile treatment effect against the probability `tau`
(for `estimand = "lqte"`) or the local distributional treatment effect
against the outcome value `y` (for `estimand = "ldte"`), with a
pointwise Wald confidence band and a reference line at zero.

## Usage

``` r
# S3 method for class 'drlateq'
plot(x, level = 0.95, col = "#2c3e50", band = "#2c3e5022", ...)
```

## Arguments

- x:

  A `drlateq` object.

- level:

  Confidence level for the band.

- col:

  Line colour.

- band:

  Band fill colour.

- ...:

  Passed to [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

## Value

`x`, invisibly.
