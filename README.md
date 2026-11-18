
<!-- README.md is generated from README.Rmd. Please edit that file -->

# odebox: Bayesian ODE Modeling with Stan <img src="man/figures/logo.png" align="right" height="139" alt="" />

<!-- badges: start -->

[![lifecycle](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![Project Status:
Active](https://img.shields.io/badge/project%20status-active-brightgreen.svg)](https://www.repostatus.org/#active)
<!-- badges: end -->

> **ode·box** /ˈoʊdi ˌbɑks/: A toolbox for modelling ordinary
> differential equations (ODEs) in Bayesian using Stan.

**odebox** is an R package for Bayesian ordinary differential equation
(ODE) modeling using Stan’s native ODE solvers. It provides a
declarative, user-friendly interface for building ODE models while
leveraging the performance and reliability of Stan.

## Key Features

- Stan integration (native and custom ODE solvers)
- Declarative syntax for states, parameters, and equations
- Multiple solver support (rk45, bdf, adams, ckrk, euler)
- Automatic Stan code generation
- One-call fitting with `odebox_fit()`, with `summary()`, `predict()`
  and `plot()` methods
- Predictions under new forcing data (e.g. another season’s weather)
  without refitting
- Flexible output for Stan and deSolve

## Documentation & Examples

See the `vignettes/` directory for detailed examples and usage:

- Lotka-Volterra predator-prey model
- Wheat phenology with temperature forcing
- Crop growth with environmental forcing
- Soybean growth: fitting field plots, compared with nonlinear least
  squares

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
