# Reference models shared by the tests

# Lotka-Volterra predator-prey model: two states, no forcing
lv_model <- function() {
  odebox_create_model(
    name = "lv",
    state = list(
      odebox_create_state("u", "Prey", "individuals", ~ (alpha - beta * v) * u),
      odebox_create_state("v", "Predator", "individuals", ~ (-gamma + delta * u) * v)
    ),
    parms = list(
      odebox_create_parameter("alpha", "Prey growth rate", "1/time", "normal(1, 0.5)", "<lower=0>"),
      odebox_create_parameter("beta", "Predation rate", "1/time", "normal(0.05, 0.05)", "<lower=0>"),
      odebox_create_parameter("gamma", "Predator death rate", "1/time", "normal(1, 0.5)", "<lower=0>"),
      odebox_create_parameter("delta", "Predation efficiency", "1/time", "normal(0.05, 0.05)", "<lower=0>")
    )
  )
}

lv_likelihood <- function() {
  odebox_create_likelihood(states = list(
    u = list(distribution = "lognormal", link = "log", error_prior = "lognormal(-1, 1)",
             init_prior = "lognormal(log(30), 1)"),
    v = list(distribution = "lognormal", link = "log", error_prior = "lognormal(-1, 1)",
             init_prior = "lognormal(log(5), 1)")
  ))
}

# Radiation-use-efficiency crop model: one state driven by a radiation forcing
rue_model <- function() {
  odebox_create_model(
    name = "rue",
    state = list(
      odebox_create_state("B", "Biomass", "g/m2", ~ RUE * (1 - exp(-kappa * B)) * radiation - r * B)
    ),
    parms = list(
      odebox_create_parameter("RUE", "Radiation use efficiency", "g/MJ", "normal(1.4, 0.3)", "<lower=0>"),
      odebox_create_parameter("kappa", "Extinction coefficient", "-", "normal(0.5, 0.1)", "<lower=0>"),
      odebox_create_parameter("r", "Senescence rate", "1/day", "normal(0.015, 0.005)", "<lower=0>")
    ),
    forcing = list(odebox_create_forcing("radiation", "Solar radiation", "MJ/m2/day"))
  )
}

rue_likelihood <- function() {
  odebox_create_likelihood(states = list(
    B = list(distribution = "normal", link = "identity", error_prior = "normal(0, 10)",
             init_prior = "normal(5, 5)")
  ))
}

# Three states where two rates use other states' rates through d():
# thermal time TT accumulates temperature, leaf area L grows with d(TT),
# and canopy C follows d(L). States are deliberately listed out of dependency order.
dep_model <- function() {
  odebox_create_model(
    name = "dep",
    state = list(
      odebox_create_state("C", "Canopy", "-", ~ 0.5 * d(L)),
      odebox_create_state("L", "Leaf area", "m2/m2", ~ a * d(TT) - s * L),
      odebox_create_state("TT", "Thermal time", "Cd", ~ fmax(Temp - Tb, 0))
    ),
    parms = list(
      odebox_create_parameter("a", "Leaf area per degree-day", "m2/m2/Cd", "normal(0.01, 0.005)", "<lower=0>"),
      odebox_create_parameter("s", "Senescence rate", "1/day", "normal(0.02, 0.01)", "<lower=0>"),
      odebox_create_parameter("Tb", "Base temperature", "C", "normal(2, 1)")
    ),
    forcing = list(odebox_create_forcing("Temp", "Mean air temperature", "C"))
  )
}

dep_likelihood <- function(order = c("C", "L", "TT")) {
  spec <- list(
    C = list(distribution = "normal", link = "identity", error_prior = "normal(0, 1)",
             init_prior = "normal(0, 1)"),
    L = list(distribution = "normal", link = "identity", error_prior = "normal(0, 1)",
             init_prior = "normal(0, 1)"),
    TT = list(distribution = "normal", link = "identity", error_prior = "normal(0, 50)",
              init_prior = "normal(0, 10)")
  )
  odebox_create_likelihood(states = spec[order])
}

skip_if_no_cmdstan <- function() {
  testthat::skip_if_not_installed("cmdstanr")
  ok <- tryCatch(!is.null(cmdstanr::cmdstan_version(error_on_NA = FALSE)), error = function(e) FALSE)
  if (!ok) testthat::skip("CmdStan is not installed")
}

# Check Stan syntax without compiling to C++
expect_valid_stan <- function(code) {
  file <- cmdstanr::write_stan_file(code)
  mod <- cmdstanr::cmdstan_model(file, compile = FALSE)
  testthat::expect_true(suppressMessages(mod$check_syntax(quiet = TRUE)))
}
