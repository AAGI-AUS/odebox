# Create an odebox ODE state variable

Create an odebox ODE state variable

## Usage

``` r
odebox_create_state(
  name,
  definition,
  units,
  equation,
  initial,
  initial_constraints = ""
)
```

## Arguments

- name:

  Name of the state variable (a valid Stan identifier)

- definition:

  Description of the state variable

- units:

  Units of the state variable

- equation:

  One-sided formula for the rate of change, e.g. `~ r * x`. Use
  `d(other_state)` to refer to the rate of change of another state.

- initial:

  The state at the start time `t0` of
  [`odebox_fit()`](https://jafernandez01.github.io/odebox/reference/odebox_fit.md).
  A number when it is known, e.g. `initial = 0` for thermal time at
  emergence: the solution then starts exactly there, and it needs no
  prior. A Stan prior string when it is estimated, e.g.
  `initial = "normal(0.01, 0.01)"`: it is then a parameter named
  `z0_<name>` (e.g. `z0_W` in summaries) with that prior, informed by
  the later observations and, if given, by a value measured at `t0`.

- initial_constraints:

  Bounds of an estimated initial state, written like a parameter's
  constraints, e.g. `"<lower=0>"` for a state that cannot be negative
  (zero is allowed). With a bound, the prior is cut at it, e.g.
  `initial = "normal(0.01, 0.01)"` with `"<lower=0>"`. When left out
  (`""`), they follow from the prior, as for
  [`odebox_create_parameter()`](https://jafernandez01.github.io/odebox/reference/odebox_create_parameter.md)
  (e.g. `"<lower=0>"` for a lognormal prior, none for a normal prior),
  and from the likelihood: a state with a logit or probit link is kept
  between 0 and 1.
