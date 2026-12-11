# Simulated wheat season: weekly above-ground biomass

Weekly measurements of above-ground biomass for the simulated wheat
season of
[wheat_radiation](https://jafernandez01.github.io/odebox/reference/wheat_radiation.md).
Biomass was simulated with a radiation use efficiency model, in daily
steps from 15 g/m² on day 1: \$\$dB/dt = RUE \cdot (1 - e^{-\kappa \cdot
LAR \cdot B \cdot g(t)}) \cdot R(t)\$\$ where \\R(t)\\ is the radiation
and \\g(t) = 1 / (1 + e^{(t - t\_{sen}) / 7})\\ is the green fraction of
the canopy. The values used were RUE = 1.0 g/MJ, \\\kappa\\ = 0.5, LAR =
0.008 m²/g and \\t\_{sen}\\ = 125 days. Each measurement has a
multiplicative error of about 8% (lognormal, with a standard deviation
of 0.08 on the log scale).

## Usage

``` r
wheat_biomass
```

## Format

A data frame with 21 rows and 2 columns:

- day:

  Day after sowing (7, 14, ..., 147).

- biomass:

  Measured above-ground biomass (g/m²).

## Source

Simulated; the code is in `data-raw/wheat_rue.R` in the package source.

## See also

[wheat_radiation](https://jafernandez01.github.io/odebox/reference/wheat_radiation.md)
