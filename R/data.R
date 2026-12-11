#' Simulated wheat season: daily solar radiation
#'
#' Daily solar radiation for a simulated wheat season of 150 days, sown in
#' mid-May in southern Australia. Radiation is about 10 MJ/m²/day in winter and
#' rises to about 20 in spring, with day-to-day noise from cloud. It is the
#' forcing of the crop model in the vignette "Crop growth: adding weather
#' forcing", and was used to simulate [wheat_biomass].
#'
#' @format A data frame with 150 rows and 2 columns:
#' \describe{
#'   \item{day}{Day after sowing (1 to 150).}
#'   \item{radiation}{Daily solar radiation (MJ/m²/day).}
#' }
#' @source Simulated; the code is in `data-raw/wheat_rue.R` in the package
#'   source.
#' @seealso [wheat_biomass]
"wheat_radiation"

#' Simulated wheat season: weekly above-ground biomass
#'
#' Weekly measurements of above-ground biomass for the simulated wheat season
#' of [wheat_radiation]. Biomass was simulated with a radiation use efficiency
#' model, in daily steps from 15 g/m² on day 1:
#' \deqn{dB/dt = RUE \cdot (1 - e^{-\kappa \cdot LAR \cdot B \cdot g(t)}) \cdot R(t)}{dB/dt = RUE * (1 - exp(-kappa * LAR * B * g(t))) * R(t)}
#' where \eqn{R(t)} is the radiation and
#' \eqn{g(t) = 1 / (1 + e^{(t - t_{sen}) / 7})}{g(t) = 1 / (1 + exp((t - t_sen) / 7))}
#' is the green fraction of the canopy. The values used were RUE = 1.0 g/MJ,
#' \eqn{\kappa} = 0.5, LAR = 0.008 m²/g and \eqn{t_{sen}}{t_sen} = 125 days.
#' Each measurement has a multiplicative error of about 8% (lognormal, with a
#' standard deviation of 0.08 on the log scale).
#'
#' @format A data frame with 21 rows and 2 columns:
#' \describe{
#'   \item{day}{Day after sowing (7, 14, ..., 147).}
#'   \item{biomass}{Measured above-ground biomass (g/m²).}
#' }
#' @source Simulated; the code is in `data-raw/wheat_rue.R` in the package
#'   source.
#' @seealso [wheat_radiation]
"wheat_biomass"
