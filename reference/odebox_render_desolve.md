# Render deSolve-compatible function from ODEBox model

Returns a function `f(t, y, parms)` for
[`deSolve::ode()`](https://rdrr.io/pkg/deSolve/man/ode.html). Rate
equations may use `d(state)` references and common Stan functions
(`fmax`, `fmin`, `square`, `inv_logit`, `step`, ...), which are mapped
to R equivalents.

## Usage

``` r
odebox_render_desolve(model, name = NULL, forcing_data = NULL, time = "time")
```

## Arguments

- model:

  Model object from odebox_create_model

- name:

  Function name (if NULL, uses model name with \_dydt suffix)

- forcing_data:

  Data frame with the independent variable and one column per forcing
  variable; required when the model has forcing variables. Values are
  interpolated linearly and held constant outside the data range, as in
  the Stan code.

- time:

  Name of the time column in `forcing_data`

## Details

Helper functions run in R from their `equation`
([`odebox_create_function()`](https://jafernandez01.github.io/odebox/reference/odebox_create_function.md)),
so a helper whose body is written in Stan needs an `equation` too.
