# Changelog

## odebox 0.2.0

First public version. odebox is repositioned as a toolbox for building
and fitting ODE models in Stan, such as process-based crop and
ecological models driven by forcing data.

### New features

- [`odebox_fit()`](https://jafernandez01.github.io/odebox/reference/odebox_fit.md)
  builds, compiles and samples a model in one call, and returns an
  `odebox_fit` object with
  [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html) (posterior
  summaries with R-hat and effective sample sizes),
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) and
  [`predict()`](https://rdrr.io/r/stats/predict.html) methods, and
  [`as_draws()`](https://mc-stan.org/posterior/reference/draws.html),
  [`as_draws_array()`](https://mc-stan.org/posterior/reference/draws_array.html)
  and
  [`as_draws_df()`](https://mc-stan.org/posterior/reference/draws_df.html)
  for the posterior draws.
- [`predict()`](https://rdrr.io/r/stats/predict.html) solves the ODE for
  every posterior draw at the observation times, on a daily grid, or at
  any `times`, and under new forcing data (`newforcing`), without
  refitting. It returns credible intervals for the curve and prediction
  intervals for new observations.
- [`odebox_stancode()`](https://jafernandez01.github.io/odebox/reference/odebox_stancode.md)
  returns the generated Stan code of a fit.
- [`odebox_fit()`](https://jafernandez01.github.io/odebox/reference/odebox_fit.md)
  takes `init`, the sampler’s starting values, passed to cmdstanr
  (e.g. `init = function() list(r = 0.03)` to start a rate near its
  plausible values).
- Compiled Stan programs are cached (`getOption("odebox.stan_dir")`),
  and solver settings are passed as data, so changing them does not
  recompile.
- Helper functions for rate equations are declared like states and
  parameters, with
  `odebox_create_function(name, definition, units, arguments, equation)`,
  e.g. `equation = ~ 0.008 * B * green(t, t_sen)`, and passed to
  [`odebox_create_model()`](https://jafernandez01.github.io/odebox/reference/odebox_create_model.md)
  in a list, `functions = list(lai_function)`. odebox translates the
  equation to Stan (arithmetic, Stan’s mathematical functions, local
  variables within `~ { }` and `if`/`else`), orders the helpers so that
  each is defined before the helpers that call it, and uses the same
  equation in the deSolve export. Printing a helper shows its Stan code.
  `stan` gives the body in Stan instead, for code the translation does
  not cover.
- Bounds of a parameter or an estimated initial state follow from its
  prior when left out: `<lower=0>` for priors defined only for positive
  values (lognormal, gamma, exponential, Weibull, …),
  `<lower=0, upper=1>` for beta, and `<lower=a, upper=b>` for
  `uniform(a, b)`; none for priors such as the normal. An initial state
  with a logit or probit link is kept within 0 and 1. Bounds that are
  given are kept, and are an error if they allow values the prior does
  not (this replaces the warning for `uniform()` priors).
- Datasets `wheat_radiation` and `wheat_biomass`: a simulated wheat
  season, used in the crop growth vignette.
- New vignette: soybean growth, fitting field plots one at a time and
  comparing with nonlinear least squares.

### Breaking changes

- Each state’s initial value is set by `initial` in
  [`odebox_create_state()`](https://jafernandez01.github.io/odebox/reference/odebox_create_state.md),
  which is required: a prior string when it is estimated, or a number
  when it is known (e.g. `initial = 0` for thermal time at emergence),
  in which case it is fixed and not a parameter. Its bounds are set by
  `initial_constraints`, written like a parameter’s constraints, or
  follow from the prior and the link when left out (see below). An
  estimated initial state is a parameter named `z0_<state>`
  (e.g. `z0_W`), in summaries and draws; it was the element `z_init[k]`
  of a vector.
  [`odebox_create_likelihood()`](https://jafernandez01.github.io/odebox/reference/odebox_create_likelihood.md)
  now describes the observations only, and rejects unknown fields:
  `init_error_prior` (which, when omitted, fell back to the prior on the
  measurement error) is no longer accepted. `error_prior` is renamed
  `sigma_prior`, and `init_distribution` and `init_link` are renamed
  `initial_distribution` and `initial_link`.
- Each state’s measurement error is a parameter named `sigma_<state>`
  (e.g. `sigma_W`) in summaries and draws; it was the element `sigma[k]`
  of an array.
- Argument names are the same across functions:
  - [`odebox_create_model()`](https://jafernandez01.github.io/odebox/reference/odebox_create_model.md)
    takes `states` and `parameters` (were `state` and `parms`), and the
    model object keeps them under those names.
  - Forcing data are `forcing_data` everywhere:
    [`odebox_fit()`](https://jafernandez01.github.io/odebox/reference/odebox_fit.md)’s
    `forcing` is renamed. `forcing` in
    [`odebox_create_model()`](https://jafernandez01.github.io/odebox/reference/odebox_create_model.md)
    stays the list of forcing variables, as `states` and `parameters`
    are lists of their objects.
  - The time column is `time` everywhere:
    [`odebox_prepare_data()`](https://jafernandez01.github.io/odebox/reference/odebox_prepare_data.md)
    and
    [`odebox_render_desolve()`](https://jafernandez01.github.io/odebox/reference/odebox_render_desolve.md)
    rename `indep_col`. The data are `data`:
    [`odebox_prepare_data()`](https://jafernandez01.github.io/odebox/reference/odebox_prepare_data.md)
    renames `observations`.
- The R6 solver classes (`odeboxOdeSolver`, `odeboxStanSolver`,
  `odeboxSimpleDtSolver`) are no longer exported; use the
  `odebox_ode_*()` functions.
- The gamma likelihood now has mean `z` and coefficient of variation
  `sigma`, matching its random-number generator; it used `log(z)` as its
  shape. The probit link now uses `inv_Phi()` (it used the inverse
  link). The Poisson likelihood is removed until observations can be
  integers.
- [`odebox_create_function()`](https://jafernandez01.github.io/odebox/reference/odebox_create_function.md)
  takes `name`, `definition`, `units`, `arguments` and `equation` (a
  one-sided formula); `signature` and `body` are replaced by `stan`, a
  body in Stan. Helpers must be declared with it: `functions` in
  [`odebox_create_model()`](https://jafernandez01.github.io/odebox/reference/odebox_create_model.md)
  no longer accepts R functions. The `definition` is written as a
  comment in the Stan code.
  [`odebox_render_desolve()`](https://jafernandez01.github.io/odebox/reference/odebox_render_desolve.md)
  loses `functions`: helpers run in R from their `equation`.
- [`odebox_render_stan()`](https://jafernandez01.github.io/odebox/reference/odebox_render_stan.md)
  takes the model, solver and likelihood only, and returns the program
  that
  [`odebox_fit()`](https://jafernandez01.github.io/odebox/reference/odebox_fit.md)
  samples. It loses `data_block` and `include_predictions`: the program
  has no generated quantities, as predictions come from
  [`predict()`](https://rdrr.io/r/stats/predict.html).
- Removed from the exported functions: `odebox_create_solver()`,
  `odebox_extract_predictions()`, `odebox_prepare_forcing()` (forcing
  data are passed as a data frame), `odebox_transformed_data_block()`
  and the block renderers `odebox_data_block()`, `odebox_model_block()`,
  `odebox_parameters_block()`, `odebox_render_generated_quantities()`,
  `odebox_render_odefun()` and `odebox_render_transformed_parameters()`.
  Use
  [`odebox_fit()`](https://jafernandez01.github.io/odebox/reference/odebox_fit.md),
  or
  [`odebox_render_stan()`](https://jafernandez01.github.io/odebox/reference/odebox_render_stan.md)
  for the complete Stan program.
- [`odebox_prepare_data()`](https://jafernandez01.github.io/odebox/reference/odebox_prepare_data.md)
  gains `solver` and `t0` and loses `include_predictions` and `id_cols`
  (several series in one fit come in a later version). Its data list no
  longer has the daily grid `N_full`, `ts_full` and `obs_idx`.

### Bug fixes

- `initial_conditions` is optional, per state: a state left out (or
  `NA`) was not measured at `t0`, and its initial state is informed by
  its prior in `initial` and the later observations only. This allows
  `t0` to be a time with no measurement, such as planting. A value given
  is an observation of the initial state, not the initial state itself.
- The start time was fixed at 0; it is now `t0` (`odebox_fit(t0 = )`),
  and an error is given if an observation is not after it.
- Default settings of
  [`odebox_ode_bdf()`](https://jafernandez01.github.io/odebox/reference/odebox_ode_bdf.md)
  and
  [`odebox_ode_adams()`](https://jafernandez01.github.io/odebox/reference/odebox_ode_adams.md)
  generated `max_num_steps` as `1e+08`, which Stan rejects.
- A parameter named `k` or `n` clashed with loop indices in the
  generated code.
- `d()` references matched inside other function names, such as
  [`round()`](https://rdrr.io/r/base/Round.html).
- Predictions were attached to the wrong state when the likelihood
  listed the states in a different order from the model.
- Tolerances were ignored, or dropped when equal to some values, in the
  generated code.
- The Euler solver overshot when the gap between output times was not a
  multiple of `dt`.
- A missing value for one state dropped the whole row, so the other
  states’ observations at that time were lost. Each state’s likelihood
  now uses the times where that state was observed.
- Observations were constrained to be positive, so normal data could not
  be negative.
- Predictions on a full grid matched observations to the nearest whole
  time, which was wrong for times such as 2.5.
- The deSolve export ignored `d()` references and forcing.
- Names are checked as valid Stan identifiers and against reserved
  names.
- [`odebox_create_model()`](https://jafernandez01.github.io/odebox/reference/odebox_create_model.md)
  checks that every name in the model (the model, states, parameters,
  forcing variables and helpers) is distinct, and that its components
  come from their constructors; such clashes used to fail later in
  Stan’s compiler.

### Other changes

- Progress is reported with
  [`message()`](https://rdrr.io/r/base/message.html) behind a `verbose`
  argument; the C++ compiler’s output and Stan’s progress during
  prediction no longer reach the console.
- A test suite covers the constructors, data preparation, the generated
  Stan code, agreement between Stan and deSolve, the likelihood
  densities and parameter recovery.

### Known limitations

- Each fit is one time series (e.g. one plot). Several series in one
  model and parameters that vary between groups are in development.
- Values observed at `t0` (`initial_conditions`) have the same
  measurement error as the other observations.

## odebox 0.1.0

- Initial development version: model specification, Stan code generation
  and deSolve export.
