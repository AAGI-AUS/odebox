# Simulated wheat season used in the vignette "Crop growth: adding weather
# forcing". Creates data/wheat_radiation.rda and data/wheat_biomass.rda.
# Run from the package root: source("data-raw/wheat_rue.R")

set.seed(42)

days <- 1:150
n_days <- length(days)
obs_days <- seq(7L, 150L, by = 7L)

# Daily solar radiation (MJ/m2/day) for a season sown in mid-May in southern
# Australia: about 10 in winter, rising to about 20 in spring, with noise from
# cloud
doy <- 134 + days
seasonal <- 17.5 - 8.5 * cos(2 * pi * (doy - 172) / 365)
radiation <- pmax(3, seasonal + rnorm(n_days, 0, 2.5))

# Above-ground biomass (g/m2) from the RUE model, with daily Euler steps
true_values <- list(RUE = 1.0, kappa = 0.5, LAR = 0.008, t_sen = 125, B0 = 15)
biomass <- numeric(n_days)
biomass[1] <- true_values$B0
for (i in 2:n_days) {
  t <- i - 1
  green <- 1 / (1 + exp((t - true_values$t_sen) / 7))
  lai <- true_values$LAR * biomass[i - 1] * green
  f_int <- 1 - exp(-true_values$kappa * lai)
  biomass[i] <- biomass[i - 1] + true_values$RUE * f_int * radiation[i - 1]
}

wheat_radiation <- data.frame(day = days, radiation = round(radiation, 1))

# Weekly measurements with a multiplicative error of about 8%
wheat_biomass <- data.frame(
  day = obs_days,
  biomass = round(biomass[obs_days] * exp(rnorm(length(obs_days), 0, 0.08)), 1)
)

save(wheat_radiation, file = "data/wheat_radiation.rda", compress = "xz")
save(wheat_biomass, file = "data/wheat_biomass.rda", compress = "xz")
