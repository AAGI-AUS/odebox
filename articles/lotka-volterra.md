# Lotka-Volterra: a first ODE model

## Introduction

This vignette fits the Lotka-Volterra predator-prey model to 20 years of
Hudson Bay hare and lynx pelt counts. It is the first odebox vignette,
and shows the whole workflow: define the model, fit it, check the
sampler, and predict.

The model describes two species, prey and predator:

``` math
\frac{du}{dt} = (\alpha - \beta v) u
```
``` math
\frac{dv}{dt} = (-\gamma + \delta u) v
```

Where:

- $`u`$ = prey population
- $`v`$ = predator population
- $`\alpha`$ = prey growth rate
- $`\beta`$ = predation rate
- $`\gamma`$ = predator death rate
- $`\delta`$ = predation efficiency

Reference data: Howard (2009), as used in the Stan case study
[Predator-Prey Population
Dynamics](https://mc-stan.org/learn-stan/case-studies/lotka-volterra-predator-prey.html).

## Load required packages

``` r

library(ggplot2)
library(dplyr)
library(tidyr)
library(cmdstanr)
library(bayesplot)
library(posterior)
library(deSolve)
library(odebox)
```

## Data

The data have one row per year, with the number of hare and lynx pelts
traded (thousands): one column for the time and one per state.

``` r

# Load Hudson Bay lynx-hare data
lynx_hare_data <- read.csv("https://raw.githubusercontent.com/stan-dev/example-models/master/knitr/lotka-volterra/hudson-bay-lynx-hare.csv", skip = 2)
head(lynx_hare_data)
#>   Year Lynx Hare
#> 1 1900  4.0 30.0
#> 2 1901  6.1 47.2
#> 3 1902  9.8 70.2
#> 4 1903 35.2 77.4
#> 5 1904 59.4 36.3
#> 6 1905 41.7 20.6
```

## Model specification

### Define the state variables

``` r

# Prey population state
prey_state <- odebox_create_state(
  name = "u",
  definition = "Prey population",
  units = "individuals",
  equation = ~ (alpha - beta * v) * u,
  initial = "lognormal(log(10), 1)"  # prior on the initial value
)

# Predator population state
predator_state <- odebox_create_state(
  name = "v", 
  definition = "Predator population",
  units = "individuals",
  equation = ~ (-gamma + delta * u) * v,
  initial = "lognormal(log(10), 1)"  # prior on the initial value
)

# Combine states
lv_states <- list(prey_state, predator_state)
```

A lognormal prior allows only positive values, so the initial
populations are kept above zero without `initial_constraints`.

### Specify the parameters

``` r

# Model parameters with priors and constraints
alpha_param <- odebox_create_parameter(
  name = "alpha",
  definition = "Prey intrinsic growth rate", 
  units = "1/time",
  prior = "normal(1, 0.5)",
  constraints = "<lower=0>"
)

beta_param <- odebox_create_parameter(
  name = "beta",
  definition = "Predation rate",
  units = "1/(predator*time)", 
  prior = "normal(0.05, 0.05)",
  constraints = "<lower=0>"
)

gamma_param <- odebox_create_parameter(
  name = "gamma", 
  definition = "Predator death rate",
  units = "1/time",
  prior = "normal(1, 0.5)",
  constraints = "<lower=0>"
)

delta_param <- odebox_create_parameter(
  name = "delta",
  definition = "Predation efficiency",
  units = "1/(prey*time)",
  prior = "normal(0.05, 0.05)",
  constraints = "<lower=0, upper=1>"
)

# Combine parameters
lv_params <- list(alpha_param, beta_param, gamma_param, delta_param)
```

### Assemble the model

``` r

# Assemble the Lotka-Volterra model object
lv_model <- odebox_create_model(
  name = "dz_dt",
  states = lv_states,
  parameters = lv_params
)
```

### Choose an ODE solver

``` r

# Runge-Kutta 4/5 solver with explicit tolerances
rk45_solver <- odebox_ode_rk45(rel_tol = 1e-6, abs_tol = 1e-8, max_num_steps = 1000)

# Other solvers:
# odebox_ode_bdf()           # stiff systems
# odebox_ode_adams()         # smooth non-stiff systems, high accuracy
# odebox_ode_ckrk()          # non-stiff, fast oscillations
# odebox_ode_euler(dt = 0.1) # fixed step
```

The tolerances are passed to Stan as data, so changing them later does
not recompile the model.

### Specify the likelihood

``` r

# State-specific likelihood for each variable
lv_likelihood <- odebox_create_likelihood(
  states = list(
    u = list(
      distribution = "lognormal",
      link = "log",
      sigma_prior = "lognormal(-1, 1)"  # Observation error
    ),
    v = list(
      distribution = "lognormal",
      link = "log",
      sigma_prior = "lognormal(-1, 1)"  # Observation error
    )
  )
)
```

## Fit the model

The data start in 1900. We count time in years since 1900, so the 1900
pelts are the initial conditions (at `t0 = 0`) and the later years are
the observations.

``` r

lv_observations <- lynx_hare_data %>%
  dplyr::mutate(Year = Year - 1900) %>%
  dplyr::filter(Year > 0)

lv_initial_conditions <- c(
  u = lynx_hare_data$Hare[1],   # Hare pelts in 1900
  v = lynx_hare_data$Lynx[1]    # Lynx pelts in 1900
)
```

[`odebox_fit()`](https://jafernandez01.github.io/odebox/reference/odebox_fit.md)
generates the Stan program, prepares the data, compiles the program and
samples from the posterior. Arguments after `t0` are passed to
cmdstanr’s `$sample()`.

``` r

fit <- odebox_fit(
  lv_model, lv_likelihood, rk45_solver,
  data = lv_observations,
  time = "Year",
  initial_conditions = lv_initial_conditions,
  state_mapping = c(u = "Hare", v = "Lynx"),
  chains = 4,
  parallel_chains = 4,
  iter_warmup = 1000,
  iter_sampling = 1000,
  seed = 123,
  refresh = 0,
  show_messages = FALSE,
  show_exceptions = FALSE
)

fit
#> odebox fit of model 'dz_dt'
#>   States:      u, v
#>   Parameters:  alpha, beta, gamma, delta
#>   Solver:      ode_rk45(rel_tol=1e-06, abs_tol=1e-08, max_num_steps=1000)
#>   Data:        20 observation times after t0 = 0
#>   Sampling:    4 chains, 4000 draws
#>   Diagnostics: 0 divergent transitions, max R-hat 1
#> 
#> # A tibble: 8 × 8
#>   variable    mean      sd      q5     q95  rhat ess_bulk ess_tail
#>   <chr>      <dbl>   <dbl>   <dbl>   <dbl> <dbl>    <dbl>    <dbl>
#> 1 alpha     0.547  0.0622   0.453   0.655  1.00     1033.    1591.
#> 2 beta      0.0277 0.00413  0.0216  0.0349 1.00     1128.    1688.
#> 3 gamma     0.798  0.0877   0.662   0.952  1.00     1011.    1470.
#> 4 delta     0.0240 0.00342  0.0188  0.0300 1.00     1098.    1576.
#> 5 z0_u     34.1    2.90    29.7    39.2    1.00     2976.    2465.
#> 6 z0_v      5.94   0.528    5.12    6.83   1.00     1876.    2229.
#> 7 sigma_u   0.249  0.0435   0.191   0.330  1.000    3052.    2324.
#> 8 sigma_v   0.251  0.0444   0.189   0.333  1.00     2997.    2040.
```

The printout gives the model, solver and data, the sampler diagnostics,
and a posterior summary of the parameters, initial states (`z0_u`,
`z0_v`) and observation errors (`sigma_u`, `sigma_v`). `summary(fit)`
returns the same table as a data frame.

### Diagnostics

The draws work with the posterior and bayesplot packages.

``` r

draws <- as_draws_array(fit)
pars <- c("alpha", "beta", "gamma", "delta", "sigma_u", "sigma_v")

mcmc_trace(draws, pars = pars)
```

![Trace plots of alpha, beta, gamma, delta and the two
sigmas](figures/lotka-volterra-diagnostics-1.png)

Trace plots: the four chains overlap with no trends, so the sampler has
converged.

``` r

mcmc_dens_overlay(draws, pars = pars)
```

![Posterior densities by
chain](figures/lotka-volterra-diagnostics-2.png)

Posterior densities: the four chains agree for every parameter.

``` r

mcmc_pairs(draws, pars = c("alpha", "beta", "gamma", "delta"), off_diag_args = list(size = 0.5))
```

![Pairs plot of alpha, beta, gamma and
delta](figures/lotka-volterra-diagnostics-3.png)

Posterior pairs: the four rate parameters are strongly correlated, as
faster prey growth (alpha) can be offset by faster predation (beta) and
predator death (gamma).

### Predictions

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) shows the data
with the posterior mean of the ODE solution, its credible interval and
the prediction interval for new observations. By default it predicts on
a yearly grid; `times` gives a finer one for smooth curves.

``` r

plot(fit, interval = 0.9, times = seq(0.1, 20, by = 0.1)) +
  ggplot2::labs(x = "Years since 1900", y = "Pelts (thousands)")
```

![The fitted cycles follow both the hare and lynx pelts over 20 years;
the light band shows where new yearly counts would
fall.](figures/lotka-volterra-plot-fit-1.png)

The fitted cycles follow both the hare and lynx pelts over 20 years; the
light band shows where new yearly counts would fall.

[`predict()`](https://rdrr.io/r/stats/predict.html) returns the same
numbers as a data frame: at the observation times (`type = "fitted"`),
on a yearly grid from 1900 (`type = "full"`), or at any `times`.

``` r

predictions <- predict(fit, type = "full", interval = 0.9)
head(predictions)
#>   Year state     mean    lower    upper pred_lower pred_upper
#> 1    0     u 34.10679 29.70247 39.23957   21.85500   53.53287
#> 2    1     u 49.44284 42.72161 57.06264   31.57459   76.44760
#> 3    2     u 65.87289 55.68757 76.78510   41.89182  101.22592
#> 4    3     u 65.66669 55.16025 77.50449   41.48677  101.72037
#> 5    4     u 38.48898 32.14957 45.64392   24.71564   60.38527
#> 6    5     u 19.29295 16.48555 22.35519   12.30720   30.08406

# A finer grid, e.g. for smooth curves
fine <- predict(fit, times = seq(0.25, 20, by = 0.25))
```

Predictions run a separate Stan program over the posterior draws, so
they need no refit. The generated code of both programs is available
with
[`odebox_stancode()`](https://jafernandez01.github.io/odebox/reference/odebox_stancode.md):

``` r

odebox_stancode(fit)
#> functions {
#>   vector dz_dt(real t, // time
#>                vector z, // system state {Prey population, Predator population}
#>                array[] real theta) { // parameters
#>     real u = z[1]; // Prey population
#>     real v = z[2]; // Predator population
#> 
#>     real alpha = theta[1];
#>     real beta = theta[2];
#>     real gamma = theta[3];
#>     real delta = theta[4];
#> 
#>     vector[2] dzdt;
#>     dzdt[1] = (alpha - beta * v) * u;
#>     dzdt[2] = (-gamma + delta * u) * v;
#>     return dzdt;
#>   }
#> }
#> 
#> data {
#>   int<lower=0> N; // number of time points
#>   array[N] real ts; // time points
#>   real t0; // time of the initial conditions
#>   array[2] real y_init; // observations at t0 (0 where not measured)
#>   array[2] int<lower=0, upper=1> y_init_obs; // 1 if measured at t0
#>   array[N, 2] real y; // observed data (0 where missing)
#>   array[2] int<lower=0, upper=N> N_y; // observed values per state
#>   array[N, 2] int<lower=0, upper=N> y_idx; // rows observed for each state
#>   // Solver settings
#>   real<lower=0> rel_tol; // relative tolerance
#>   real<lower=0> abs_tol; // absolute tolerance
#>   int<lower=1> max_num_steps; // maximum number of solver steps
#> }
#> 
#> parameters {
#>   real<lower=0> alpha;
#>   real<lower=0> beta;
#>   real<lower=0> gamma;
#>   real<lower=0, upper=1> delta;
#>   real<lower=0> z0_u; // initial state of u
#>   real<lower=0> z0_v; // initial state of v
#>   real<lower=0> sigma_u; // measurement error of u
#>   real<lower=0> sigma_v; // measurement error of v
#> }
#> 
#> transformed parameters {
#>   vector[2] z_init; // initial states
#>   z_init[1] = z0_u;
#>   z_init[2] = z0_v;
#>   array[4] real theta = {alpha, beta, gamma, delta};
#>   array[N] vector[2] sol = ode_rk45_tol(dz_dt, z_init, t0, ts, rel_tol, abs_tol, max_num_steps, theta);
#>   array[N, 2] real z;
#>   for (i_time in 1:N) {
#>     for (i_state in 1:2) {
#>       z[i_time, i_state] = sol[i_time][i_state];
#>     }
#>   }
#> }
#> 
#> model {
#>   // Priors
#>   alpha ~ normal(1, 0.5);
#>   beta ~ normal(0.05, 0.05);
#>   gamma ~ normal(1, 0.5);
#>   delta ~ normal(0.05, 0.05);
#> 
#>   // Likelihood
#>   sigma_u ~ lognormal(-1, 1);
#>   sigma_v ~ lognormal(-1, 1);
#> 
#>   // Initial condition priors and likelihood
#>   z0_u ~ lognormal(log(10), 1);
#>   if (y_init_obs[1]) y_init[1] ~ lognormal(log(z_init[1]), sigma_u);
#>   z0_v ~ lognormal(log(10), 1);
#>   if (y_init_obs[2]) y_init[2] ~ lognormal(log(z_init[2]), sigma_v);
#> 
#>   // Observation likelihood
#>   y[y_idx[1:N_y[1], 1], 1] ~ lognormal(log(z[y_idx[1:N_y[1], 1], 1]), sigma_u);
#>   y[y_idx[1:N_y[2], 2], 2] ~ lognormal(log(z[y_idx[1:N_y[2], 2], 2]), sigma_v);
#> }
```

## Generate a deSolve function

``` r

# Generate deSolve function for the model
lv_desolve_fun <- odebox_render_desolve(lv_model, name = "lotka_volterra")

# Illustrative parameter values and initial state
desolve_params <- c(alpha = 1.0, beta = 0.05, gamma = 0.8, delta = 0.05)
lv_init <- c(u = 30, v = 4)
lv_times <- seq(0, 20, by = 0.1)

# Solve the system
lv_out <- ode(
  y = lv_init,
  times = lv_times,
  func = lv_desolve_fun,
  parms = desolve_params
)

# Convert output for plotting
lv_out_df <- as.data.frame(lv_out)
lv_out_long <- tidyr::pivot_longer(lv_out_df, cols = c("u", "v"), names_to = "species", values_to = "population")

ggplot2::ggplot(lv_out_long, ggplot2::aes(x = time, y = population, color = species)) +
  ggplot2::geom_line(linewidth = 0.8) +
  ggplot2::labs(title = "Lotka-Volterra model solved with deSolve",
       x = "Time",
       y = "Population",
       color = "Species") +
  ggplot2::scale_color_manual(values = c(u = "#00707A", v = "#F07A5A"),
                              labels = c(u = "Prey (u)", v = "Predator (v)"))
```

![The same model solved with deSolve at illustrative parameter values
(not the fitted ones): predator peaks lag prey peaks, the classic
Lotka-Volterra cycle.](figures/lotka-volterra-desolve-function-1.png)

The same model solved with deSolve at illustrative parameter values (not
the fitted ones): predator peaks lag prey peaks, the classic
Lotka-Volterra cycle.

## Summary

This vignette:

1.  defined the states, parameters and likelihood
    ([`odebox_create_state()`](https://jafernandez01.github.io/odebox/reference/odebox_create_state.md),
    [`odebox_create_parameter()`](https://jafernandez01.github.io/odebox/reference/odebox_create_parameter.md),
    [`odebox_create_model()`](https://jafernandez01.github.io/odebox/reference/odebox_create_model.md),
    [`odebox_create_likelihood()`](https://jafernandez01.github.io/odebox/reference/odebox_create_likelihood.md));
2.  fitted the model with
    [`odebox_fit()`](https://jafernandez01.github.io/odebox/reference/odebox_fit.md),
    with the 1900 counts as observations of the starting values;
3.  checked the sampler with bayesplot, and summarised the fit with
    [`plot()`](https://rdrr.io/r/graphics/plot.default.html) and
    [`predict()`](https://rdrr.io/r/stats/predict.html);
4.  ran the same model in deSolve with
    [`odebox_render_desolve()`](https://jafernandez01.github.io/odebox/reference/odebox_render_desolve.md).

## Appendix: working with the Stan code directly

[`odebox_fit()`](https://jafernandez01.github.io/odebox/reference/odebox_fit.md)
does three things: it writes the Stan program, builds the data list and
samples with cmdstanr. Each step is also available on its own, for when
you want to read or edit the Stan code, run it with other tools, or keep
the `.stan` file with an analysis.

[`odebox_render_stan()`](https://jafernandez01.github.io/odebox/reference/odebox_render_stan.md)
returns the Stan program that
[`odebox_fit()`](https://jafernandez01.github.io/odebox/reference/odebox_fit.md)
samples, which we write to a file.

``` r

stan_code <- odebox_render_stan(lv_model, rk45_solver, lv_likelihood)
stan_file <- file.path(tempdir(), "lotka_volterra.stan")
writeLines(stan_code, stan_file)
```

[`odebox_prepare_data()`](https://jafernandez01.github.io/odebox/reference/odebox_prepare_data.md)
builds the matching data list. It needs the same solver, as the solver’s
settings are passed to Stan as data.

``` r

stan_data <- odebox_prepare_data(
  lv_model, lv_observations,
  time = "Year",
  state_mapping = c(u = "Hare", v = "Lynx"),
  initial_conditions = lv_initial_conditions,
  solver = rk45_solver,
  verbose = FALSE
)
names(stan_data)
#>  [1] "N"             "ts"            "t0"            "y_init"       
#>  [5] "y_init_obs"    "y"             "N_y"           "y_idx"        
#>  [9] "rel_tol"       "abs_tol"       "max_num_steps"
```

The file and the data then work with cmdstanr directly. With the same
settings and seed, the result matches
[`odebox_fit()`](https://jafernandez01.github.io/odebox/reference/odebox_fit.md):

``` r

stan_model <- cmdstanr::cmdstan_model(stan_file, quiet = TRUE)
direct_fit <- stan_model$sample(
  data = stan_data,
  chains = 4, parallel_chains = 4, iter_warmup = 1000, iter_sampling = 1000,
  seed = 123, refresh = 0, show_messages = FALSE, show_exceptions = FALSE
)

parameters <- c("alpha", "beta", "gamma", "delta")
data.frame(
  parameter = parameters,
  odebox_fit = summary(fit, variables = parameters)$mean,
  cmdstanr = direct_fit$summary(parameters)$mean
)
#>   parameter odebox_fit   cmdstanr
#> 1     alpha 0.54746254 0.54746254
#> 2      beta 0.02774847 0.02774847
#> 3     gamma 0.79819033 0.79819033
#> 4     delta 0.02401437 0.02401437
```

The [`summary()`](https://rdrr.io/r/base/summary.html),
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) and
[`predict()`](https://rdrr.io/r/stats/predict.html) methods need an
`odebox_fit`, so with this route you summarise the draws yourself,
e.g. with the posterior and bayesplot packages.

## References

Carpenter, B. (2018). Predator-Prey Population Dynamics: the
Lotka-Volterra model in Stan. *Stan Case Studies*, 6(1).
<https://mc-stan.org/learn-stan/case-studies/lotka-volterra-predator-prey.html>

Howard, P. (2009). Modeling basics. Lecture Notes for Math 442, Texas
A&M University. <https://people.tamu.edu/~phoward/m442/modbasics.pdf>
