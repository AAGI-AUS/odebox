# Crop growth: adding weather forcing

## Introduction

This vignette fits a crop growth model driven by daily weather. It adds
two things to the earlier vignettes:

- forcing data: a time series, here solar radiation, that the rate
  equation reads at each time step but that the model does not predict.
  Once fitted, the model predicts growth under other weather without
  refitting;
- helper functions, which keep the rate equation readable.

The example is a simulated wheat season in southern Australia, with
weekly measurements of above-ground biomass.

### Model description

The model is based on radiation use efficiency (RUE): the crop turns the
solar radiation its canopy intercepts into biomass at a constant rate.
The canopy grows with the biomass, and from late in the season it
senesces, so it intercepts less light:

``` math
\begin{aligned}
\dfrac{dB}{dt} &= \mathrm{RUE} \cdot f_{\mathrm{int}} \cdot R(t) \\[6pt]
f_{\mathrm{int}} &= 1 - e^{-\kappa \cdot \mathrm{LAI}} \\[6pt]
\mathrm{LAI} &= \mathrm{LAR} \cdot B \cdot g(t) \\[6pt]
g(t) &= \dfrac{1}{1 + e^{(t - t_{\mathrm{sen}}) / s}}
\end{aligned}
```

Where:

- $`B`$ = above-ground biomass (g/m²)
- $`R(t)`$ = daily solar radiation, the forcing (MJ/m²/day)
- $`\mathrm{RUE}`$ = radiation use efficiency (g of biomass per MJ of
  intercepted solar radiation)
- $`f_{\mathrm{int}}`$ = fraction of the radiation intercepted by the
  canopy (Beer’s law)
- $`\kappa`$ = light extinction coefficient (dimensionless)
- $`\mathrm{LAI}`$ = green leaf area index (m² of green leaf per m² of
  ground)
- $`\mathrm{LAR}`$ = leaf area ratio, the leaf area per unit of
  above-ground biomass (m²/g)
- $`g(t)`$ = green fraction of the canopy: a decreasing logistic curve,
  from 1 early in the season to 0 at maturity, so the green LAI falls as
  the canopy senesces
- $`t_{\mathrm{sen}}`$ = day when half of the canopy has senesced (day)
- $`s`$ = rate of senescence (day): the smaller $`s`$, the faster
  $`g(t)`$ falls

We fix LAR at 0.008 m²/g and $`s`$ at 7 days, and estimate RUE,
$`\kappa`$ and $`t_{\mathrm{sen}}`$.

## Load required packages

``` r

library(ggplot2)
library(patchwork)
library(bayesplot)
library(posterior)
library(odebox)
```

## The data

The data are a simulated wheat season of 150 days, sown in mid-May, and
come with odebox. `wheat_radiation` has the daily solar radiation, the
forcing:

``` r

head(wheat_radiation)
#>   day radiation
#> 1   1      14.1
#> 2   2       9.2
#> 3   3      11.4
#> 4   4      12.0
#> 5   5      11.3
#> 6   6      10.0
```

`wheat_biomass` has weekly measurements of above-ground biomass from day
7. They were simulated from the model above, starting from 15 g/m² on
day 1, with a measurement error of about 8%
([`?wheat_biomass`](https://jafernandez01.github.io/odebox/reference/wheat_biomass.md)
gives the values used):

``` r

head(wheat_biomass)
#>   day biomass
#> 1   7    19.3
#> 2  14    23.4
#> 3  21    36.0
#> 4  28    40.8
#> 5  35    50.2
#> 6  42    56.5
```

``` r

radiation_plot <- ggplot(wheat_radiation, aes(day, radiation)) +
  geom_line(colour = "#A8998C", linewidth = 0.6) +
  labs(title = "Daily solar radiation", x = "Day after sowing",
       y = "Solar radiation (MJ/m²/day)")

biomass_plot <- ggplot(wheat_biomass, aes(day, biomass)) +
  geom_point(colour = "#2E4D50", size = 2) +
  labs(title = "Above-ground biomass", x = "Day after sowing",
       y = "Above-ground biomass (g/m²)")

radiation_plot / biomass_plot
```

![Simulated season: radiation rises from about 10 MJ/m²/day in winter to
about 20 in spring. Biomass grows slowly in winter, fastest in early
spring, and levels off as the canopy
senesces.](figures/crop-growth-with-forcing-plot-data-1.png)

Simulated season: radiation rises from about 10 MJ/m²/day in winter to
about 20 in spring. Biomass grows slowly in winter, fastest in early
spring, and levels off as the canopy senesces.

## Model specification

### Define the forcing variable

The forcing is declared by name. Its values are passed to
[`odebox_fit()`](https://jafernandez01.github.io/odebox/reference/odebox_fit.md)
as a data frame, `forcing_data`; between the daily values, odebox
interpolates linearly.

``` r

radiation_forcing <- odebox_create_forcing(
  name = "radiation",
  definition = "Daily solar radiation forcing",
  units = "MJ/m²/day"
)
```

### Define helper functions

The green fraction, the green leaf area index and the light interception
are written as helper functions. Each is declared like a state or a
parameter: a name, a definition, the units of the value it returns, its
arguments, and an equation that gives the value from the arguments.
Helpers can call each other, so the state equation below reads like the
model.

A helper sees only its arguments: parameters such as `t_sen`, states and
the time `t` (here, days after sowing) are passed in from the rate
equation. The fixed values are written in the equations: $`s`$ = 7 days
in `green` and LAR = 0.008 m²/g in `lai`.

``` r

green_function <- odebox_create_function(
  name = "green",
  definition = "Green fraction of the canopy",
  units = "-",
  arguments = c("t", "t_sen"),
  equation = ~ 1 / (1 + exp((t - t_sen) / 7))
)

lai_function <- odebox_create_function(
  name = "lai",
  definition = "Green leaf area index",
  units = "m²/m²",
  arguments = c("B", "t", "t_sen"),
  equation = ~ 0.008 * B * green(t, t_sen)
)

f_int_function <- odebox_create_function(
  name = "f_int",
  definition = "Fraction of radiation intercepted by the canopy",
  units = "-",
  arguments = c("LAI", "kappa"),
  equation = ~ 1 - exp(-kappa * LAI)
)
```

odebox translates each equation to Stan. Printing a helper shows the
result:

``` r

lai_function
#> Helper function 'lai': Green leaf area index (m²/m²)
#> Equation: lai(B, t, t_sen) = 0.008 * B * green(t, t_sen)
#> Stan code:
#> // Green leaf area index
#> real lai(real B, real t, real t_sen) {
#>   return 0.008 * B * green(t, t_sen);
#> }
```

### Define the state variable

``` r

biomass_state <- odebox_create_state(
  name = "B",
  definition = "Above-ground wheat biomass",
  units = "g/m²",
  equation = ~ RUE * f_int(lai(B, t, t_sen), kappa) * radiation,
  initial = "lognormal(log(15), 0.5)"  # prior on biomass on day 1
)
```

### Specify the parameters

The priors are centred near typical values for wheat, and their bounds
keep them within the plausible range.

``` r

RUE_param <- odebox_create_parameter(
  name = "RUE",
  definition = "Radiation use efficiency",
  units = "g/MJ",
  prior = "normal(1.2, 0.3)",
  constraints = "<lower=0.3, upper=3.0>"
)

k_param <- odebox_create_parameter(
  name = "kappa",
  definition = "Light extinction coefficient",
  units = "dimensionless",
  prior = "normal(0.5, 0.1)",
  constraints = "<lower=0.2, upper=1.0>"
)

t_sen_param <- odebox_create_parameter(
  name = "t_sen",
  definition = "Day when half of the canopy has senesced",
  units = "day",
  prior = "normal(120, 10)",
  constraints = "<lower=80, upper=150>"
)
```

### Assemble the model with forcing

The helper functions are passed to the model in a list, like the states
and parameters.

``` r

wheat_model <- odebox_create_model(
  name = "wheat_rue_forcing",
  states = list(biomass_state),
  parameters = list(RUE_param, k_param, t_sen_param),
  forcing = list(radiation_forcing),
  functions = list(green_function, lai_function, f_int_function)
)
```

### Choose a solver and specify the likelihood

We fit with a fixed-step Euler solver and a one-day step. The step size
is passed to Stan as data, so trying a smaller `dt` does not recompile
the model.

The measurement error is multiplicative: its size grows with the
biomass. A lognormal likelihood matches this. A normal likelihood, with
an error of constant size, would also put the prediction interval below
zero early in the season, when biomass is small.

``` r

wheat_solver <- odebox_ode_euler(dt = 1)

wheat_likelihood <- odebox_create_likelihood(
  states = list(
    B = list(
      distribution = "lognormal",
      link = "log",
      sigma_prior = "normal(0, 0.5)"
    )
  )
)
```

## Fit the model

Biomass on day 1 is the initial condition, so `t0 = 1` and the weekly
measurements from day 7 are the observations. The radiation data provide
the forcing.

``` r

wheat_fit <- odebox_fit(
  wheat_model, wheat_likelihood, wheat_solver,
  data = wheat_biomass,
  time = "day",
  initial_conditions = c(B = 15),
  state_mapping = c(B = "biomass"),
  forcing_data = wheat_radiation,
  t0 = 1,
  chains = 4,
  parallel_chains = 4,
  iter_warmup = 1000,
  iter_sampling = 1000,
  adapt_delta = 0.95,
  seed = 123,
  refresh = 0,
  show_messages = FALSE,
  show_exceptions = FALSE
)

wheat_fit
#> odebox fit of model 'wheat_rue_forcing'
#>   States:      B
#>   Parameters:  RUE, kappa, t_sen
#>   Forcing:     radiation
#>   Solver:      ode_euler(dt=1)
#>   Data:        21 observation times after t0 = 1
#>   Sampling:    4 chains, 4000 draws
#>   Diagnostics: 0 divergent transitions, max R-hat 1
#> 
#> # A tibble: 5 × 8
#>   variable     mean     sd       q5      q95  rhat ess_bulk ess_tail
#>   <chr>       <dbl>  <dbl>    <dbl>    <dbl> <dbl>    <dbl>    <dbl>
#> 1 RUE        1.10   0.111    0.940    1.30    1.00    1195.    1992.
#> 2 kappa      0.455  0.0558   0.366    0.549   1.00    1175.    1828.
#> 3 t_sen    124.     3.37   119.     130.      1.00    1608.    1728.
#> 4 z0_B      14.7    0.574   13.8     15.7     1.00    1723.    2172.
#> 5 sigma_B    0.0706 0.0126   0.0535   0.0932  1.00    1728.    1808.
```

The posterior means and 90% credible intervals are RUE 1.10 \[0.94,
1.30\] g/MJ, $`\kappa`$ 0.46 \[0.37, 0.55\] and $`t_{\mathrm{sen}}`$ 124
\[119, 130\] days. All three intervals cover the true values used to
simulate the data (RUE = 1.0 g/MJ, $`\kappa`$ = 0.5 and
$`t_{\mathrm{sen}}`$ = 125 days).

### Diagnostics

``` r

mcmc_trace(as_draws_array(wheat_fit), pars = c("RUE", "kappa", "t_sen", "sigma_B"))
```

![Trace plots: the four chains overlap with no trends, so the sampler
has converged for every
parameter.](figures/crop-growth-with-forcing-diagnostics-1.png)

Trace plots: the four chains overlap with no trends, so the sampler has
converged for every parameter.

### Predictions

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) shows the
measured biomass with the fitted daily curve, its credible interval and
the prediction interval for new measurements.

``` r

plot(wheat_fit, interval = 0.9) +
  labs(x = "Day after sowing", y = "Above-ground biomass (g/m²)")
```

![The fitted curve follows the measurements through slow winter growth,
the rapid spring phase and the plateau at maturity; the prediction band
covers their
scatter.](figures/crop-growth-with-forcing-plot-results-1.png)

The fitted curve follows the measurements through slow winter growth,
the rapid spring phase and the plateau at maturity; the prediction band
covers their scatter.

[`predict()`](https://rdrr.io/r/stats/predict.html) returns the states
only. The quantities inside the rate equation, such as the green
fraction $`g(t)`$, the green LAI or $`f_{\mathrm{int}}`$, are computed
at every solver step but not saved, so their posteriors are not
available from the fit.

### Predicting with new weather

Because the forcing is data, the fitted model can predict biomass under
other weather without refitting. Here, a season with 30% less radiation
every day:

``` r

low_radiation <- transform(wheat_radiation, radiation = 0.7 * radiation)

scenarios <- rbind(
  data.frame(predict(wheat_fit, type = "full"), season = "Observed weather"),
  data.frame(predict(wheat_fit, type = "full", newforcing = low_radiation),
             season = "30% less radiation")
)
scenarios$season <- factor(scenarios$season,
                           levels = c("Observed weather", "30% less radiation"))

ggplot(scenarios, aes(day, mean, colour = season, fill = season)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2, colour = NA) +
  geom_line(linewidth = 0.8) +
  scale_colour_manual(values = c("#00707A", "#F07A5A"), aesthetics = c("colour", "fill")) +
  labs(x = "Day after sowing", y = "Above-ground biomass (g/m²)", colour = NULL,
       fill = NULL)
```

![With 30% less radiation, predicted biomass at maturity falls by more
than half. No refit is
needed.](figures/crop-growth-with-forcing-new-weather-1.png)

With 30% less radiation, predicted biomass at maturity falls by more
than half. No refit is needed.

Predicted biomass at maturity falls from 850 to 380 g/m², a drop of 56%:
more than the 30% cut in radiation, because slower early growth leaves
less leaf area to intercept light later.

## Summary

This vignette:

1.  declared a forcing variable
    ([`odebox_create_forcing()`](https://jafernandez01.github.io/odebox/reference/odebox_create_forcing.md))
    and passed its daily values to
    [`odebox_fit()`](https://jafernandez01.github.io/odebox/reference/odebox_fit.md)
    as `forcing_data`;
2.  declared helper functions
    ([`odebox_create_function()`](https://jafernandez01.github.io/odebox/reference/odebox_create_function.md))
    and passed them to the model with `functions`; printing a helper
    shows its Stan translation;
3.  used the ODE time `t` in an equation, for canopy senescence;
4.  predicted growth under other weather with `predict(newforcing = )`,
    without refitting.
