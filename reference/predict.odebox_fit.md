# Predict from an odebox fit

Solves the ODE for every posterior draw at the requested times, and
draws new observations from the likelihood. Runs a separate Stan program
over the posterior draws (`$generate_quantities()`), compiled the first
time it is needed, so predictions can use new times and new forcing data
without refitting.

## Usage

``` r
# S3 method for class 'odebox_fit'
predict(
  object,
  type = c("fitted", "full"),
  times = NULL,
  newforcing = NULL,
  interval = 0.9,
  ndraws = NULL,
  seed = NULL,
  ...
)
```

## Arguments

- object:

  An `odebox_fit`

- type:

  `"fitted"` for the observation times, or `"full"` for a daily
  (unit-step) grid from `t0` to the end of the data or forcing,
  including `t0` itself

- times:

  Optional numeric vector of prediction times (all after `t0`);
  overrides `type`'s grid

- newforcing:

  Optional data frame of forcing data to predict with, e.g. a new
  season's weather; same columns as the forcing used for fitting

- interval:

  Width of the intervals, between 0 and 1

- ndraws:

  Optional number of posterior draws to use (approximately, by
  thinning); all draws by default

- seed:

  Random seed for the new observations

- ...:

  Unused

## Value

A data frame with one row per time and state: the time column (named as
in the data), `state`, `mean`, `lower` and `upper` (posterior mean and
credible interval of the ODE solution), and `pred_lower` and
`pred_upper` (prediction interval for a new observation, which adds
observation error). With a non-identity link, prediction intervals are
on the observation scale.
