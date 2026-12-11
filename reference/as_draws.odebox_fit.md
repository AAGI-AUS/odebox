# Posterior draws of an odebox fit

Methods for the posterior package generics, for use with posterior and
bayesplot, e.g. `bayesplot::mcmc_trace(posterior::as_draws_array(fit))`.

## Usage

``` r
# S3 method for class 'odebox_fit'
as_draws(x, variables = NULL, ...)

# S3 method for class 'odebox_fit'
as_draws_array(x, variables = NULL, ...)

# S3 method for class 'odebox_fit'
as_draws_df(x, variables = NULL, ...)
```

## Arguments

- x:

  An `odebox_fit`

- variables:

  Variables to return; all by default

- ...:

  Unused
