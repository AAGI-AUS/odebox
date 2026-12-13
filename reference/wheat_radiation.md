# Simulated wheat season: daily solar radiation

Daily solar radiation for a simulated wheat season of 150 days, sown in
mid-May in southern Australia. Radiation is about 10 MJ/m²/day in winter
and rises to about 20 in spring, with day-to-day noise from cloud. It is
the forcing of the crop model in the vignette "Crop growth: adding
weather forcing", and was used to simulate
[wheat_biomass](https://jafernandez01.github.io/odebox/reference/wheat_biomass.md).

## Usage

``` r
wheat_radiation
```

## Format

A data frame with 150 rows and 2 columns:

- day:

  Day after sowing (1 to 150).

- radiation:

  Daily solar radiation (MJ/m²/day).

## Source

Simulated; the code is in `data-raw/wheat_rue.R` in the package source.

## See also

[wheat_biomass](https://jafernandez01.github.io/odebox/reference/wheat_biomass.md)
