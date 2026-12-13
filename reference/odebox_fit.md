# Fit an odebox model with Stan

Generates the Stan program for the model, prepares the data, compiles
the program (reusing a previous compilation of identical code) and
samples from the posterior with cmdstanr.

## Usage

``` r
odebox_fit(
  model,
  likelihood,
  solver = odebox_ode_rk45(),
  data,
  time = "time",
  initial_conditions = NULL,
  forcing_data = NULL,
  state_mapping = NULL,
  forcing_mapping = NULL,
  t0 = 0,
  init = NULL,
  verbose = TRUE,
  ...
)
```

## Arguments

- model:

  Model from
  [`odebox_create_model()`](https://jafernandez01.github.io/odebox/reference/odebox_create_model.md)

- likelihood:

  Likelihood from
  [`odebox_create_likelihood()`](https://jafernandez01.github.io/odebox/reference/odebox_create_likelihood.md)

- solver:

  Solver from
  [`odebox_ode_rk45()`](https://jafernandez01.github.io/odebox/reference/odebox_ode_rk45.md),
  [`odebox_ode_bdf()`](https://jafernandez01.github.io/odebox/reference/odebox_ode_bdf.md),
  [`odebox_ode_adams()`](https://jafernandez01.github.io/odebox/reference/odebox_ode_adams.md),
  [`odebox_ode_ckrk()`](https://jafernandez01.github.io/odebox/reference/odebox_ode_ckrk.md)
  or
  [`odebox_ode_euler()`](https://jafernandez01.github.io/odebox/reference/odebox_ode_euler.md)

- data:

  Data frame with the time column and one column per state. A missing
  value (`NA`) leaves out only that state's observation at that time;
  rows where every state is missing are dropped. Other columns are
  ignored

- time:

  Name of the time column in `data` (and in `forcing_data`)

- initial_conditions:

  Optional named numeric vector of values observed at `t0`. These are
  measurements, not the initial state itself: the initial state of each
  state is set by `initial` in
  [`odebox_create_state()`](https://jafernandez01.github.io/odebox/reference/odebox_create_state.md)
  (`z0_<state>` when estimated), and a value given here is an
  observation of it with the same measurement error as the later
  observations. Leave a state out (or use `NA`), or leave the argument
  out, when it was not measured at `t0`; its initial state is then
  informed by its prior and the later data

- forcing_data:

  Data frame with the time column and one column per forcing variable;
  required when the model has forcing variables

- state_mapping:

  Named character vector mapping model state names to columns of `data`,
  when they differ

- forcing_mapping:

  Named character vector mapping model forcing names to columns of
  `forcing_data`, when they differ

- t0:

  Time of the initial conditions; all observation times must be greater
  than `t0`

- init:

  Starting values for the sampler, passed to cmdstanr's `$sample()`:
  `NULL` (Stan's default, random values between -2 and 2 on the
  unconstrained scale, i.e. 0.13 to 7.4 for a positive parameter), a
  number, a list per chain or a function returning a list, e.g.
  `function() list(r = 0.03)`; parameters left out start at Stan's
  default. These are not the ODE's initial states, which are set by
  `initial` in
  [`odebox_create_state()`](https://jafernandez01.github.io/odebox/reference/odebox_create_state.md).
  A named argument here also stops `init` from being matched to
  `initial_conditions`

- verbose:

  If `TRUE`, say when the Stan program is compiled

- ...:

  Arguments passed to cmdstanr's `$sample()`, such as `chains`,
  `parallel_chains`, `iter_warmup`, `iter_sampling`, `seed` and
  `adapt_delta`

## Value

An object of class `odebox_fit`, with methods
[`print()`](https://rdrr.io/r/base/print.html),
[summary()](https://jafernandez01.github.io/odebox/reference/summary.odebox_fit.md),
[predict()](https://jafernandez01.github.io/odebox/reference/predict.odebox_fit.md),
[plot()](https://jafernandez01.github.io/odebox/reference/plot.odebox_fit.md),
[`odebox_stancode()`](https://jafernandez01.github.io/odebox/reference/odebox_stancode.md)
and
[`posterior::as_draws()`](https://mc-stan.org/posterior/reference/draws.html).
The cmdstanr fit is element `fit`.

## Details

Compiled programs are stored in `getOption("odebox.stan_dir")`, a folder
in the session's temporary directory by default. Set the option to a
permanent folder to reuse compiled models across R sessions.

Solver settings are passed to Stan as data, so refitting with different
tolerances or Euler step size does not recompile; changing the solver
type does.

## Examples

``` r
if (FALSE) { # \dontrun{
lv <- odebox_create_model(
  name = "lv",
  states = list(
    odebox_create_state("u", "Prey", "individuals", ~ (alpha - beta * v) * u,
                        initial = "lognormal(log(30), 1)"),
    odebox_create_state("v", "Predator", "individuals", ~ (-gamma + delta * u) * v,
                        initial = "lognormal(log(5), 1)")
  ),
  parameters = list(
    odebox_create_parameter("alpha", "Prey growth", "1/year", "normal(1, 0.5)", "<lower=0>"),
    odebox_create_parameter("beta", "Predation", "1/year", "normal(0.05, 0.05)", "<lower=0>"),
    odebox_create_parameter("gamma", "Predator death", "1/year", "normal(1, 0.5)", "<lower=0>"),
    odebox_create_parameter("delta", "Conversion", "1/year", "normal(0.05, 0.05)", "<lower=0>")
  )
)
state_lik <- list(distribution = "lognormal", link = "log", sigma_prior = "lognormal(-1, 1)")
lik <- odebox_create_likelihood(list(u = state_lik, v = state_lik))

fit <- odebox_fit(lv, lik, odebox_ode_rk45(), data = pelts, time = "year",
                  initial_conditions = c(u = 30, v = 4), chains = 4, seed = 1)
fit
predict(fit, type = "full")
plot(fit)
} # }
```
