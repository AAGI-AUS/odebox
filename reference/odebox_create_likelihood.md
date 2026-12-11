# Create likelihood specification for ODE model states

Each state's observations follow one of these observation models, where
`z` is the ODE solution for the state and `sigma` its measurement error,
named `sigma_<state>` in summaries and draws (e.g. `sigma_W`):

## Usage

``` r
odebox_create_likelihood(states)
```

## Arguments

- states:

  Named list with one element per observed state. Each needs
  `distribution`, `link` and `sigma_prior` (the prior on `sigma`);
  optional are `initial_distribution` and `initial_link`.

## Value

A likelihood object for use with
[`odebox_fit()`](https://jafernandez01.github.io/odebox/reference/odebox_fit.md)

## Details

|  |  |  |
|----|----|----|
| distribution | links | model |
| `"normal"` | `"identity"`, `"log"`, `"logit"`, `"probit"` | `y ~ normal(link(z), sigma)` |
| `"lognormal"` | `"log"` | `y ~ lognormal(log(z), sigma)`; `z` is the median |
| `"gamma"` | `"identity"` | gamma with mean `z` and coefficient of variation `sigma` |

With `"log"`, `"logit"` or `"probit"` links on a normal distribution,
the observations must be on the transformed scale.

The likelihood describes the observations only. The initial state of
each state is set in
[`odebox_create_state()`](https://jafernandez01.github.io/odebox/reference/odebox_create_state.md)
(`initial`). Values measured at `t0` (the optional `initial_conditions`
of
[`odebox_fit()`](https://jafernandez01.github.io/odebox/reference/odebox_fit.md))
are observations of that initial state, with distribution
`initial_distribution` and link `initial_link` (by default the state's
own) and the state's `sigma`.

## Examples

``` r
likelihood <- odebox_create_likelihood(
  states = list(
    u = list(
      distribution = "lognormal",
      link = "log",
      sigma_prior = "lognormal(-1, 1)"
    ),
    v = list(
      distribution = "lognormal",
      link = "log",
      sigma_prior = "lognormal(-1, 1)"
    )
  )
)
```
