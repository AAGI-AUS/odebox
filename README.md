
<!-- README.md is generated from README.Rmd. Please edit that file -->

# odebox: a toolbox for building and fitting ODE models in Stan <img src="man/figures/logo.png" align="right" height="139" alt="" />

<!-- badges: start -->

[![lifecycle](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![Project Status:
Active](https://img.shields.io/badge/project%20status-active-brightgreen.svg)](https://www.repostatus.org/#active)
<!-- badges: end -->

> **ode·box** /ˈoʊdi ˌbɑks/: a toolbox for building and fitting ordinary
> differential equation (ODE) models in Stan.

Process-based models of crop growth, phenology and ecological dynamics
are usually written as ODEs driven by weather and other inputs.
**odebox** lets you declare such a model in R (its states, parameters
and priors, forcing data and a likelihood for each observed state) and
then writes the Stan program, fits it and returns posterior summaries,
plots and predictions. You do not need to write Stan code.

## Key features

- Models declared in R: rate equations as formulas, parameters with
  priors and bounds, and states that can use other states’ rates
  (`d(state)`)
- Forcing data such as daily weather, interpolated inside the ODE
- A likelihood for each observed state: normal (identity, log, logit or
  probit link), lognormal or gamma
- Stan’s ODE solvers (`rk45`, `bdf`, `adams`, `ckrk`) and a fixed-step
  Euler solver
- One call to fit, `odebox_fit()`, with `print()`, `summary()`, `plot()`
  and `predict()` methods, and posterior draws through the posterior
  package
- Predictions at new times or under new forcing data (e.g. another
  season’s weather) without refitting
- The generated Stan code is available (`odebox_stancode()`), and models
  can be exported for simulation with deSolve
  (`odebox_render_desolve()`)

## Installation

odebox fits models with
[CmdStan](https://mc-stan.org/users/interfaces/cmdstan) through the
[cmdstanr](https://mc-stan.org/cmdstanr/) package, which is not on CRAN.
Install both first:

``` r
install.packages("cmdstanr", repos = c("https://stan-dev.r-universe.dev", getOption("repos")))
cmdstanr::install_cmdstan()
```

Then install odebox from GitHub:

``` r
# install.packages("remotes")
remotes::install_github("jafernandez01/odebox")
```

## Example

Logistic growth of leaf weight in one soybean plot, from the `Soybean`
data of the nlme package:

``` r
library(odebox)

soy <- nlme::Soybean
plot_F1 <- soy[soy$Plot == "1988F1", ]

model <- odebox_create_model(
  name = "logistic",
  state = list(
    odebox_create_state("W", "Leaf weight per plant", "g", ~ r * W * (1 - W / K))
  ),
  parms = list(
    odebox_create_parameter("r", "Relative growth rate", "1/day", "normal(0.12, 0.05)", "<lower=0>"),
    odebox_create_parameter("K", "Maximum leaf weight", "g", "normal(20, 8)", "<lower=0>")
  )
)

likelihood <- odebox_create_likelihood(list(
  W = list(distribution = "lognormal", link = "log",
           error_prior = "normal(0, 0.5)", init_prior = "lognormal(log(0.1), 1)")
))

# The first sample (day 14) gives the initial condition
fit <- odebox_fit(
  model, likelihood, odebox_ode_rk45(),
  data = plot_F1[plot_F1$Time > 14, ], time = "Time",
  initial_conditions = c(W = plot_F1$weight[plot_F1$Time == 14]),
  state_mapping = c(W = "weight"), t0 = 14,
  chains = 4, parallel_chains = 4, seed = 1
)

fit
plot(fit)
predict(fit, times = c(84, 91))
```

## Documentation and examples

The vignettes work through complete examples:

- Lotka-Volterra predator-prey model
- Wheat phenology with temperature forcing
- Crop growth with environmental forcing
- Soybean growth: fitting field plots, compared with nonlinear least
  squares

## In development

This is an early version: each fit is one time series (e.g. one plot).
Work in progress includes fitting many series in one model, with
parameters that vary between groups such as varieties or sites (partial
pooling) and parameter formulas for treatment effects.

## Citation

To cite odebox, use `citation("odebox")`.

As odebox acts as an interface to Stan, please additionally cite:

Carpenter B., Gelman A., Hoffman M. D., Lee D., Goodrich B., Betancourt
M., Brubaker M., Guo J., Li P., and Riddell A. (2017). Stan: A
probabilistic programming language. *Journal of Statistical Software*,
76(1). <https://doi.org/10.18637/jss.v076.i01>

odebox also relies on other R packages, in particular
[cmdstanr](https://mc-stan.org/cmdstanr/), and on R itself; use
`citation("cmdstanr")` and `citation()` for their references.

## License

This package is licensed under the [GNU General Public License
(GPL)](LICENSE.md) (\>= 3). It includes code adapted from odemodeling
under the BSD 3-Clause License; see `inst/COPYRIGHTS`.

## Acknowledgments

odebox adapts code from, and builds on design patterns of, the following
packages:

- [**odemodeling**](https://github.com/jtimonen/odemodeling) by Juho
  Timonen (BSD 3-Clause License): the ODE solver classes and the Euler
  solver Stan template are adapted from this package (see
  `inst/COPYRIGHTS`)
- [**csmstan**](https://github.com/palderman/csmstan) by Phillip D.
  Alderman (BSD 3-Clause License): Stan code generation approaches
- [**csmbuilder**](https://github.com/palderman/csmbuilder) (formerly
  csmdeveloper) by Phillip D. Alderman and Pratishtha Poudel (GPL-3
  License): model specification functions

We gratefully acknowledge their contributions to the R modeling
ecosystem.
