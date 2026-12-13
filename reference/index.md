# Package index

## Build a model

Declare the states, parameters, forcing variables and helper functions,
combine them into a model, and describe how each state is observed.

- [`odebox_create_state()`](https://jafernandez01.github.io/odebox/reference/odebox_create_state.md)
  : Create an odebox ODE state variable
- [`odebox_create_parameter()`](https://jafernandez01.github.io/odebox/reference/odebox_create_parameter.md)
  : Create an odebox ODE parameter with prior
- [`odebox_create_forcing()`](https://jafernandez01.github.io/odebox/reference/odebox_create_forcing.md)
  : Create an odebox forcing variable
- [`odebox_create_function()`](https://jafernandez01.github.io/odebox/reference/odebox_create_function.md)
  : Create a helper function for rate equations
- [`odebox_create_model()`](https://jafernandez01.github.io/odebox/reference/odebox_create_model.md)
  : Create an odebox ODE model object
- [`odebox_create_likelihood()`](https://jafernandez01.github.io/odebox/reference/odebox_create_likelihood.md)
  : Create likelihood specification for ODE model states
- [`print(`*`<odebox_forcing>`*`)`](https://jafernandez01.github.io/odebox/reference/print.odebox_forcing.md)
  : Print method for odebox forcing variables

## Choose an ODE solver

Stan’s adaptive solvers and a fixed-step Euler solver.

- [`odebox_ode_rk45()`](https://jafernandez01.github.io/odebox/reference/odebox_ode_rk45.md)
  : Create ode_rk45 solver
- [`odebox_ode_bdf()`](https://jafernandez01.github.io/odebox/reference/odebox_ode_bdf.md)
  : Create ode_bdf solver
- [`odebox_ode_adams()`](https://jafernandez01.github.io/odebox/reference/odebox_ode_adams.md)
  : Create ode_adams solver
- [`odebox_ode_ckrk()`](https://jafernandez01.github.io/odebox/reference/odebox_ode_ckrk.md)
  : Create ode_ckrk solver
- [`odebox_ode_euler()`](https://jafernandez01.github.io/odebox/reference/odebox_ode_euler.md)
  : Create ode_euler solver with fixed time step

## Fit a model

Generate, compile and sample the Stan program in one call.

- [`odebox_fit()`](https://jafernandez01.github.io/odebox/reference/odebox_fit.md)
  : Fit an odebox model with Stan

## Work with a fit

Methods for the `odebox_fit` object returned by
[`odebox_fit()`](https://jafernandez01.github.io/odebox/reference/odebox_fit.md).

- [`summary(`*`<odebox_fit>`*`)`](https://jafernandez01.github.io/odebox/reference/summary.odebox_fit.md)
  : Summarise the posterior of an odebox fit
- [`plot(`*`<odebox_fit>`*`)`](https://jafernandez01.github.io/odebox/reference/plot.odebox_fit.md)
  : Plot an odebox fit
- [`predict(`*`<odebox_fit>`*`)`](https://jafernandez01.github.io/odebox/reference/predict.odebox_fit.md)
  : Predict from an odebox fit
- [`as_draws(`*`<odebox_fit>`*`)`](https://jafernandez01.github.io/odebox/reference/as_draws.odebox_fit.md)
  [`as_draws_array(`*`<odebox_fit>`*`)`](https://jafernandez01.github.io/odebox/reference/as_draws.odebox_fit.md)
  [`as_draws_df(`*`<odebox_fit>`*`)`](https://jafernandez01.github.io/odebox/reference/as_draws.odebox_fit.md)
  : Posterior draws of an odebox fit
- [`odebox_stancode()`](https://jafernandez01.github.io/odebox/reference/odebox_stancode.md)
  : Stan code of an odebox fit

## Stan code and data

The steps of
[`odebox_fit()`](https://jafernandez01.github.io/odebox/reference/odebox_fit.md)
on their own, to read, edit or run the Stan program with other tools.

- [`odebox_render_stan()`](https://jafernandez01.github.io/odebox/reference/odebox_render_stan.md)
  : Render complete Stan model using odebox framework
- [`odebox_prepare_data()`](https://jafernandez01.github.io/odebox/reference/odebox_prepare_data.md)
  : Prepare data for odebox Stan models

## Simulate with deSolve

- [`odebox_render_desolve()`](https://jafernandez01.github.io/odebox/reference/odebox_render_desolve.md)
  : Render deSolve-compatible function from ODEBox model

## Data

A simulated wheat season, used in the vignettes.

- [`wheat_radiation`](https://jafernandez01.github.io/odebox/reference/wheat_radiation.md)
  : Simulated wheat season: daily solar radiation
- [`wheat_biomass`](https://jafernandez01.github.io/odebox/reference/wheat_biomass.md)
  : Simulated wheat season: weekly above-ground biomass
