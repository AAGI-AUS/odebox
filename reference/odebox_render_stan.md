# Render complete Stan model using odebox framework

Generates the Stan program that
[`odebox_fit()`](https://jafernandez01.github.io/odebox/reference/odebox_fit.md)
compiles and samples. Use it to inspect or hand-edit the code; the
matching data list comes from
[`odebox_prepare_data()`](https://jafernandez01.github.io/odebox/reference/odebox_prepare_data.md)
with the same `solver`.

## Usage

``` r
odebox_render_stan(model, solver, likelihood)
```

## Arguments

- model:

  Model object created with odebox_create_model

- solver:

  Solver object created with odebox_ode_rk45(), odebox_ode_bdf(), etc.

- likelihood:

  Likelihood object from odebox_create_likelihood

## Value

A character vector of Stan code lines
