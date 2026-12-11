# Plot an odebox fit

Observed data with the posterior mean of the ODE solution, its credible
interval and the prediction interval for new observations, one panel per
state, titled with the state's definition. Requires ggplot2.

## Usage

``` r
# S3 method for class 'odebox_fit'
plot(x, type = "full", interval = 0.9, ...)
```

## Arguments

- x:

  An `odebox_fit`

- type, interval, ...:

  Passed to
  [`predict.odebox_fit()`](https://jafernandez01.github.io/odebox/reference/predict.odebox_fit.md)

## Value

A ggplot object

## Details

For smooth curves on a fine grid, pass `times`, e.g.
`plot(fit, times = seq(0.1, 20, by = 0.1))`.
