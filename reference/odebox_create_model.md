# Create an odebox ODE model object

Every name in the model (the model's own, states, parameters, forcing
variables and helper functions) must be distinct.

## Usage

``` r
odebox_create_model(name, states, parameters, forcing = NULL, functions = NULL)
```

## Arguments

- name:

  Name of the model, used as the name of the ODE function in the Stan
  code (a valid Stan identifier)

- states:

  List of state variables (from
  [`odebox_create_state()`](https://jafernandez01.github.io/odebox/reference/odebox_create_state.md)),
  in the order of the state vector

- parameters:

  List of parameters (from
  [`odebox_create_parameter()`](https://jafernandez01.github.io/odebox/reference/odebox_create_parameter.md))

- forcing:

  Optional list of forcing variables (from
  [`odebox_create_forcing()`](https://jafernandez01.github.io/odebox/reference/odebox_create_forcing.md))

- functions:

  Optional list of helper functions that rate equations can call (from
  [`odebox_create_function()`](https://jafernandez01.github.io/odebox/reference/odebox_create_function.md)).
