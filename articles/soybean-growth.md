# Soybean growth: fitting many plots

## Introduction

This vignette builds a growth model for real field data, step by step,
and explains each odebox function as it is used. It adds one thing to
the Lotka-Volterra vignette: the ODE starts at planting, before the
first measurement, so its starting value is estimated from a prior.

We describe growth with an ordinary differential equation (ODE): an
equation for how fast the leaf weight changes, given its current value.
We fit one plot in detail, then every plot of one season, one at a time,
and compare the results with nonlinear least squares.

``` r

library(ggplot2)
library(nlme)
library(odebox)
```

## The data

The data are the `Soybean` dataset of the nlme package (Davidian and
Giltinan, 1995): field plots sampled about weekly. `Time` is the days
after planting, `weight` the average leaf weight per plant (g) and
`Variety` one of two genotypes, `F` or `P`. We use the 1988 season: 16
plots, sampled on up to ten days between day 14 and day 77.

``` r

soy <- as.data.frame(Soybean)
soy$Plot <- as.character(soy$Plot)
soy$Variety <- as.character(soy$Variety)
soy88 <- soy[soy$Year == "1988", c("Plot", "Variety", "Time", "weight")]
head(soy88)
#>     Plot Variety Time weight
#> 1 1988F1       F   14  0.106
#> 2 1988F1       F   21  0.261
#> 3 1988F1       F   28  0.666
#> 4 1988F1       F   35  2.110
#> 5 1988F1       F   42  3.560
#> 6 1988F1       F   49  6.230
```

``` r

variety_colours <- c(F = "#00707A", P = "#F07A5A")

ggplot(soy88, aes(Time, weight, group = Plot, colour = Variety)) +
  geom_line(alpha = 0.6) +
  geom_point(size = 0.8) +
  scale_colour_manual(values = variety_colours) +
  labs(x = "Days after planting", y = "Leaf weight per plant (g)")
```

![Leaf weight follows an S-shaped curve in every plot, and some plots
are still growing at the last
sample.](figures/soybean-growth-plot-data-1.png)

Leaf weight follows an S-shaped curve in every plot, and some plots are
still growing at the last sample.

## The growth model

Logistic growth is the classic model for an S-shaped curve. As an ODE,
it says that the leaf weight $`W`$ grows in proportion to its current
value, and that growth slows as $`W`$ approaches a maximum $`K`$:

``` math
\frac{dW}{dt} = r \cdot W \cdot \left(1 - \frac{W}{K}\right)
```

- $`r`$ is the growth rate (per day): how fast young plants grow.
- $`K`$ is the maximum leaf weight (g): the weight at which growth
  stops.

### Step 1: the state

The state is the quantity that the ODE follows over time: here, the leaf
weight $`W`$. Its equation is written as a formula, using the names of
the parameters defined in the next step.

An ODE also needs a starting point: the state at a starting time `t0`,
from which the solver follows the curve forward. We start at planting,
day 0, so the curve covers the whole season, including the two weeks
before the first sample.

Nothing was measured at planting, so the leaf weight on that day is
estimated like a parameter, and `initial` gives its prior. It must be
small but positive, as a logistic curve that starts at exactly 0 stays
at 0: we use a normal prior centred on 0.01 g.
`initial_constraints = "<lower=0>"` keeps the starting value from going
below zero, like a parameter’s constraints, so this prior is cut at
zero. A prior defined only for positive values, such as a lognormal,
sets this bound without `initial_constraints`. When a starting value is
known exactly, `initial` takes the number instead, e.g. `initial = 0`.

``` r

weight_state <- odebox_create_state(
  name = "W",
  definition = "Leaf weight per plant",
  units = "g",
  equation = ~ r * W * (1 - W / K),
  initial = "normal(0.01, 0.01)",
  initial_constraints = "<lower=0>"
)
```

### Step 2: the parameters

Each parameter has a prior: what we expect before seeing the data. The
constraint `<lower=0>` keeps both parameters positive. The prior on
$`r`$ is centred on a typical early growth rate for soybean (a doubling
time of about a week). The prior on $`K`$ is deliberately wide, so the
data alone set the maximum leaf weight, as in the least-squares
comparison at the end.

``` r

rate <- odebox_create_parameter(
  name = "r",
  definition = "Relative growth rate",
  units = "1/day",
  prior = "normal(0.12, 0.05)",
  constraints = "<lower=0>"
)

max_weight <- odebox_create_parameter(
  name = "K",
  definition = "Maximum leaf weight per plant",
  units = "g",
  prior = "normal(20, 50)",
  constraints = "<lower=0>"
)
```

### Step 3: the model

The model combines the state and the parameters.

``` r

soy_model <- odebox_create_model(
  name = "logistic",
  states = list(weight_state),
  parameters = list(rate, max_weight)
)
```

### Step 4: the likelihood

The likelihood says how the measurements scatter around the growth
curve. We use a normal distribution with a constant standard deviation,
`sigma_W` in the output. `sigma_prior` is its prior.

``` r

soy_likelihood <- odebox_create_likelihood(list(
  W = list(
    distribution = "normal",
    link = "identity",
    sigma_prior = "normal(0, 5)"
  )
))
```

## Fitting one plot

[`odebox_fit()`](https://jafernandez01.github.io/odebox/reference/odebox_fit.md)
takes the model, the likelihood and an ODE solver, plus the data. Here
we fit plot `1988F1` from planting, `t0 = 0` (the default, written out
here for clarity). All its samples, from day 14 on, are observations. By
default, odebox looks in the data for a column with the same name as
each state; `state_mapping` says instead that the state `W` is the
column `weight`. The remaining arguments go to the sampler.

``` r

plot_F1 <- soy88[soy88$Plot == "1988F1", ]

fit <- odebox_fit(
  soy_model, soy_likelihood, odebox_ode_rk45(),
  data = plot_F1, time = "Time", state_mapping = c(W = "weight"), t0 = 0,
  chains = 4, parallel_chains = 4, adapt_delta = 0.99,
  seed = 1, refresh = 0, show_messages = FALSE, show_exceptions = FALSE
)

fit
#> odebox fit of model 'logistic'
#>   States:      W
#>   Parameters:  r, K
#>   Solver:      ode_rk45(rel_tol=1e-06, abs_tol=1e-08, max_num_steps=1000)
#>   Data:        10 observation times after t0 = 0
#>   Sampling:    4 chains, 4000 draws
#>   Diagnostics: 0 divergent transitions, max R-hat 1.01
#> 
#> # A tibble: 4 × 8
#>   variable    mean      sd      q5     q95  rhat ess_bulk ess_tail
#>   <chr>      <dbl>   <dbl>   <dbl>   <dbl> <dbl>    <dbl>    <dbl>
#> 1 r         0.120  0.00657  0.110   0.131   1.01     955.    1225.
#> 2 K        19.2    0.766   18.0    20.5     1.00    1170.    1261.
#> 3 z0_W      0.0244 0.00728  0.0128  0.0367  1.01     977.    1187.
#> 4 sigma_W   0.566  0.198    0.334   0.949   1.00    1018.    1400.
```

The printout reports the sampler diagnostics (no divergent transitions
and R-hat values of 1 mean the chains agree) and the posterior of each
quantity, with a 90% credible interval (`q5` to `q95`). `z0_W` is the
estimated leaf weight at planting and `sigma_W` the measurement error
(g). `summary(fit)` returns the same table as a data frame.

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) shows the
measurements with the fitted curve, its credible interval and the
interval for new measurements.

``` r

plot(fit) +
  labs(x = "Days after planting", y = "Leaf weight per plant (g)")
```

![Plot 1988F1: from a small weight at planting, the logistic curve fits
the measurements from day 14 to 77 and levels off near 20
g.](figures/soybean-growth-plot-one-1.png)

Plot 1988F1: from a small weight at planting, the logistic curve fits
the measurements from day 14 to 77 and levels off near 20 g.

[`predict()`](https://rdrr.io/r/stats/predict.html) solves the ODE at
any times without refitting: here, the expected leaf weight one week
after planting, before the first sample, and two weeks after the last
one.

``` r

predict(fit, times = c(7, 77, 84, 91))
#>   Time state        mean       lower       upper pred_lower pred_upper
#> 1    7     W  0.05561375  0.03186183  0.07972146 -0.9222143  0.9820197
#> 2   77     W 17.74447573 16.96970280 18.48887750 16.5315404 18.9410939
#> 3   84     W 18.55990220 17.58049450 19.51479020 17.1486625 19.9446723
#> 4   91     W 18.94080139 17.83603655 20.02047975 17.4739284 20.3439893
```

## Fitting every plot

The same model fits each of the 16 plots of 1988, one at a time. The
Stan program is compiled once and reused, so each fit takes a few
seconds.

``` r

fit_plot <- function(d) {
  odebox_fit(
    soy_model, soy_likelihood, odebox_ode_rk45(),
    data = d, time = "Time", state_mapping = c(W = "weight"), t0 = 0,
    verbose = FALSE,
    chains = 4, parallel_chains = 4, adapt_delta = 0.99,
    seed = 1, refresh = 0, show_messages = FALSE, show_exceptions = FALSE
  )
}
fits <- lapply(split(soy88, soy88$Plot), fit_plot)

estimates <- do.call(rbind, lapply(names(fits), function(p) {
  s <- summary(fits[[p]], variables = c("r", "K"))
  data.frame(Plot = p, Variety = substr(p, 5, 5), parameter = s$variable,
             mean = s$mean, lower = s$q5, upper = s$q95, rhat = s$rhat)
}))
max(estimates$rhat)
#> [1] 1.007447
```

All chains agree (largest R-hat 1.007). The estimates for each plot,
with 90% credible intervals:

``` r

estimates$parameter <- factor(estimates$parameter, levels = c("r", "K"),
                              labels = c("r: growth rate (1/day)", "K: maximum leaf weight (g)"))

ggplot(estimates, aes(mean, Plot, colour = Variety)) +
  geom_pointrange(aes(xmin = lower, xmax = upper), size = 0.3) +
  facet_wrap(~ parameter, scales = "free_x") +
  scale_colour_manual(values = variety_colours) +
  labs(x = "Posterior mean and 90% credible interval", y = NULL)
```

![Growth rates are similar and precise in all 16 plots; maximum leaf
weights are less certain, most of all in plot
1988P6.](figures/soybean-growth-plot-all-1.png)

Growth rates are similar and precise in all 16 plots; maximum leaf
weights are less certain, most of all in plot 1988P6.

Growth rates are well determined, between 0.11 and 0.15 per day. Maximum
leaf weights are less certain where the data do not show the plateau
clearly, such as plot `1988P6`, still rising at the last sample.

## Comparison with nonlinear least squares

The usual alternative fits the logistic curve to each plot by nonlinear
least squares, with
[`nlsList()`](https://rdrr.io/pkg/nlme/man/nlsList.html) and the
self-starting [`SSlogis()`](https://rdrr.io/r/stats/SSlogis.html) model
of the nlme package (Pinheiro and Bates, 2000).
[`SSlogis()`](https://rdrr.io/r/stats/SSlogis.html) writes the solution
of the same logistic equation: its `Asym` is $`K`$ and `1 / scal` is
$`r`$.

``` r

nls_fits <- nlsList(weight ~ SSlogis(Time, Asym, xmid, scal) | Plot, data = soy88)
nls_coef <- coef(nls_fits)

r_odebox <- estimates[estimates$parameter == "r: growth rate (1/day)", ]
K_odebox <- estimates[estimates$parameter == "K: maximum leaf weight (g)", ]
comparison <- data.frame(
  Plot = K_odebox$Plot,
  Variety = K_odebox$Variety,
  r_odebox = r_odebox$mean,
  r_nls = 1 / nls_coef[r_odebox$Plot, "scal"],
  K_odebox = K_odebox$mean,
  K_lower = K_odebox$lower,
  K_upper = K_odebox$upper,
  K_nls = nls_coef[K_odebox$Plot, "Asym"]
)
```

The table gives both estimates for each plot.

``` r

knitr::kable(
  comparison[, c("Plot", "r_odebox", "r_nls", "K_odebox", "K_nls")],
  digits = c(0, 3, 3, 1, 1), row.names = FALSE,
  col.names = c("Plot", "r, odebox", "r, nlsList", "K, odebox (g)", "K, nlsList (g)")
)
```

| Plot   | r, odebox | r, nlsList | K, odebox (g) | K, nlsList (g) |
|:-------|----------:|-----------:|--------------:|---------------:|
| 1988F1 |     0.120 |      0.104 |          19.2 |           20.3 |
| 1988F2 |     0.126 |      0.119 |          19.5 |           19.7 |
| 1988F3 |     0.133 |      0.131 |          23.7 |           23.7 |
| 1988F4 |     0.144 |      0.193 |          16.0 |           15.2 |
| 1988F5 |     0.124 |      0.089 |          23.6 |           30.6 |
| 1988F6 |     0.115 |      0.103 |          22.1 |           23.3 |
| 1988F7 |     0.130 |      0.124 |          19.7 |           19.9 |
| 1988F8 |     0.121 |      0.111 |          22.0 |           22.8 |
| 1988P1 |     0.151 |      0.157 |          17.4 |           17.3 |
| 1988P2 |     0.128 |      0.084 |          28.4 |           36.7 |
| 1988P3 |     0.134 |      0.120 |          24.3 |           24.9 |
| 1988P4 |     0.139 |      0.085 |          19.5 |           24.0 |
| 1988P5 |     0.144 |      0.147 |          17.8 |           17.7 |
| 1988P6 |     0.126 |      0.056 |          33.1 |          163.7 |
| 1988P7 |     0.115 |      0.098 |          25.3 |           27.5 |
| 1988P8 |     0.121 |      0.091 |          24.0 |           28.2 |

The maximum leaf weights are close in most plots: for 11 of the 16
plots, the least-squares $`K`$ lies within the odebox 90% credible
interval. Growth rates differ more in the plots where least squares
gives unusually high or low values: there the prior on $`r`$ pulls the
odebox estimate towards typical values. Small differences remain because
least squares reports the single best-fitting curve, while odebox
reports the posterior mean, the average over all curves compatible with
the data.

### When the data do not show the plateau

In plot `1988P6`, the leaf weight is still rising at the last sample
(from 14.4 to 30.3 g in the final week), so the data do not show the
maximum. Least squares still gives one value, 164 g, far above any other
plot. odebox gives a range: the maximum lies somewhere between 20.4 and
58.5 g (90% interval). The wide interval shows that the data are not
enough to estimate it precisely. In plot `1988P5`, which levels off
within the data, both methods agree: 17.8 and 17.7 g.

``` r

two_plots <- c("1988P5", "1988P6")
times <- seq(15, 100, by = 0.5)

odebox_curves <- do.call(rbind, lapply(two_plots, function(p) {
  data.frame(Plot = p, predict(fits[[p]], times = times))
}))
nls_curves <- do.call(rbind, lapply(two_plots, function(p) {
  cf <- nls_coef[p, ]
  data.frame(Plot = p, Time = times,
             weight = cf$Asym / (1 + exp((cf$xmid - times) / cf$scal)))
}))

ggplot(odebox_curves, aes(Time)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "#F07A5A", alpha = 0.3) +
  geom_line(aes(y = mean, colour = "odebox posterior mean"), linewidth = 0.9) +
  geom_line(data = nls_curves, aes(y = weight, colour = "nlsList"),
            linetype = "dashed", linewidth = 0.7) +
  geom_point(data = soy88[soy88$Plot %in% two_plots, ], aes(y = weight),
             colour = "#2E4D50") +
  geom_vline(xintercept = 77, colour = "#A8998C", linetype = "dotted") +
  facet_wrap(~ Plot) +
  scale_colour_manual(values = c("odebox posterior mean" = "#F07A5A", nlsList = "#2E4D50")) +
  coord_cartesian(ylim = c(0, 50)) +
  labs(x = "Days after planting", y = "Leaf weight per plant (g)")
```

![Plot 1988P5 levels off within the data, and the two fits agree. Plot
1988P6 is still rising at day 77: least squares follows the last jump to
a single high plateau, while the odebox interval widens to show that the
plateau is unknown. Dotted line: the last sample (day 77). The y-axis is
cut at 50 g.](figures/soybean-growth-plot-p5-p6-1.png)

Plot 1988P5 levels off within the data, and the two fits agree. Plot
1988P6 is still rising at day 77: least squares follows the last jump to
a single high plateau, while the odebox interval widens to show that the
plateau is unknown. Dotted line: the last sample (day 77). The y-axis is
cut at 50 g.

## Summary

The workflow was:

1.  define the state, its rate equation and its starting value
    ([`odebox_create_state()`](https://jafernandez01.github.io/odebox/reference/odebox_create_state.md));
2.  define the parameters and their priors
    ([`odebox_create_parameter()`](https://jafernandez01.github.io/odebox/reference/odebox_create_parameter.md));
3.  combine them into a model
    ([`odebox_create_model()`](https://jafernandez01.github.io/odebox/reference/odebox_create_model.md));
4.  describe the measurements
    ([`odebox_create_likelihood()`](https://jafernandez01.github.io/odebox/reference/odebox_create_likelihood.md));
5.  fit
    ([`odebox_fit()`](https://jafernandez01.github.io/odebox/reference/odebox_fit.md)),
    then summarise, plot and predict.

Starting at planting, before the first sample, needs only a prior on the
starting value. Fitting the same model to many plots reuses the compiled
program. Where the data are not enough to estimate a parameter
precisely, its posterior interval is wide.

## References

Davidian, M. and Giltinan, D. M. (1995). *Nonlinear Models for Repeated
Measurement Data*. Chapman and Hall.

Pinheiro, J. C. and Bates, D. M. (2000). *Mixed-Effects Models in S and
S-PLUS*. Springer.
