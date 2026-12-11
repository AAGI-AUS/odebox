# Summarise the posterior of an odebox fit

Summarise the posterior of an odebox fit

## Usage

``` r
# S3 method for class 'odebox_fit'
summary(object, variables = NULL, probs = c(0.05, 0.95), ...)
```

## Arguments

- object:

  An `odebox_fit`

- variables:

  Variables to summarise; by default the model parameters, estimated
  initial states (`z0_<state>`, e.g. `z0_W`) and error parameters
  (`sigma_<state>`)

- probs:

  Probabilities of the posterior quantiles to report

- ...:

  Unused

## Value

A
[posterior::draws_summary](https://mc-stan.org/posterior/reference/draws_summary.html)
data frame with one row per variable: mean, SD, quantiles, R-hat and
bulk and tail effective sample sizes
