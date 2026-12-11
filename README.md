
<!-- README.md is generated from README.Rmd. Please edit that file -->

# odebox <img src="man/figures/logo.png" align="right" height="139" alt="" />

<!-- badges: start -->

[![lifecycle](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![Project Status:
Active](https://img.shields.io/badge/project%20status-active-brightgreen.svg)](https://www.repostatus.org/#active)
[![R-CMD-check](https://github.com/jafernandez01/odebox/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/jafernandez01/odebox/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

> A toolbox for building and fitting ordinary differential equation
> (ODE) models in Stan.

Process-based models of crop growth, phenology and ecological dynamics
are often written as ODEs driven by weather or other inputs. With odebox
you describe the model in R, and odebox writes the Stan code, fits the
model and returns summaries, plots and predictions.

## Features

- Models written in R, with priors and bounds for each parameter
- Forcing data such as daily weather
- Normal, lognormal and gamma likelihoods for each observed state
- Stan’s ODE solvers and a fixed-step Euler solver
- Predictions at new times or under new weather, without refitting
- Access to the generated Stan code, and export to deSolve

## Installation

odebox uses [cmdstanr](https://mc-stan.org/cmdstanr/) and CmdStan, which
are installed separately:

``` r
install.packages("cmdstanr", repos = c("https://stan-dev.r-universe.dev", getOption("repos")))
cmdstanr::install_cmdstan()

remotes::install_github("jafernandez01/odebox")
```

## Getting started

The vignettes walk through complete examples, each adding one step to
the previous one:

1.  Lotka-Volterra: a first ODE model
2.  Soybean growth: fitting many plots
3.  Crop growth: adding weather forcing

This is a first version: each fit covers one time series, such as one
plot. Fitting many series together, with parameters that vary between
groups such as varieties or sites, is in development.

## Citation

To cite odebox, use `citation("odebox")`.

As odebox acts as an interface to Stan, please additionally cite:

> Carpenter B., Gelman A., Hoffman M. D., Lee D., Goodrich B.,
> Betancourt M., Brubaker M., Guo J., Li P., and Riddell A. (2017).
> Stan: A probabilistic programming language. *Journal of Statistical
> Software*, 76(1). <https://doi.org/10.18637/jss.v076.i01>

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
