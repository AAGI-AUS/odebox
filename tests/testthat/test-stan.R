# Tests that run Stan; skipped when CmdStan is not installed

solvers <- list(
  rk45 = odebox_ode_rk45(),
  bdf = odebox_ode_bdf(),
  adams = odebox_ode_adams(),
  ckrk = odebox_ode_ckrk(),
  euler = odebox_ode_euler(0.25)
)

test_that("generated code passes the Stan syntax check for every solver and mode", {
  skip_if_no_cmdstan()
  cases <- list(
    lv = list(lv_model(), lv_likelihood()),
    rue = list(rue_model(), rue_likelihood()),
    dep = list(dep_model(), dep_likelihood())
  )
  for (case in names(cases)) {
    for (s in names(solvers)) {
      for (mode in c("none", "fitted", "full")) {
        code <- odebox_render_stan(cases[[case]][[1]], solvers[[s]], likelihood = cases[[case]][[2]],
                                   include_predictions = mode)
        expect_valid_stan(code)
      }
      expect_valid_stan(odebox_render_predict(cases[[case]][[1]], solvers[[s]], cases[[case]][[2]]))
    }
  }
})

test_that("gamma and transformed-normal likelihoods pass the syntax check", {
  skip_if_no_cmdstan()
  lik <- odebox_create_likelihood(list(
    u = list(distribution = "gamma", link = "identity", error_prior = "normal(0, 0.5)",
             init_prior = "normal(30, 10)"),
    v = list(distribution = "normal", link = "log", error_prior = "normal(0, 1)",
             init_prior = "normal(5, 2)")
  ))
  for (mode in c("fitted", "full")) {
    expect_valid_stan(odebox_render_stan(lv_model(), odebox_ode_rk45(), likelihood = lik,
                                         include_predictions = mode))
  }
})

# Solve the model in Stan at fixed parameter values and return z as an N x n_state matrix
stan_solve <- function(model, solver, stan_data, params, z_init) {
  state_names <- vapply(model$state, function(s) s$name, character(1))
  lik <- odebox_create_likelihood(stats::setNames(
    rep(list(list(distribution = "normal", link = "identity", error_prior = "normal(0, 1)",
                  init_prior = "normal(0, 10)")),
        length(state_names)),
    state_names
  ))
  code <- odebox_render_stan(model, solver, likelihood = lik, include_predictions = "none")
  mod <- cmdstanr::cmdstan_model(cmdstanr::write_stan_file(code), quiet = TRUE)
  init <- c(as.list(params), list(z_init = z_init, sigma = rep(1, length(state_names))))
  stan_data <- c(stan_data, solver$standata())
  fit <- mod$sample(data = stan_data, fixed_param = TRUE, chains = 1, iter_sampling = 1,
                    init = list(init), refresh = 0, show_messages = FALSE)
  z <- as.numeric(posterior::as_draws_matrix(fit$draws("z")))
  matrix(z, nrow = stan_data$N)
}

test_that("Stan and deSolve give the same Lotka-Volterra trajectories", {
  skip_on_cran()
  skip_if_no_cmdstan()
  skip_if_not_installed("deSolve")

  p <- c(alpha = 0.55, beta = 0.028, gamma = 0.8, delta = 0.024)
  y0 <- c(u = 33, v = 6.2)
  times <- seq(0.5, 20, by = 0.5)
  obs <- data.frame(time = times, u = 1, v = 1)
  d <- odebox_prepare_data(lv_model(), obs, initial_conditions = y0, verbose = FALSE)

  z <- stan_solve(lv_model(), odebox_ode_rk45(1e-10, 1e-10, 1e6), d, p, y0)
  ref <- deSolve::ode(y0, c(0, times), odebox_render_desolve(lv_model()), p,
                      method = "lsoda", rtol = 1e-10, atol = 1e-10)[-1, -1]
  expect_equal(z, unname(ref), tolerance = 1e-6)
})

test_that("Stan and deSolve agree with forcing and d() references", {
  skip_on_cran()
  skip_if_no_cmdstan()
  skip_if_not_installed("deSolve")

  weather <- data.frame(time = 0:30, Temp = 12 + 6 * sin((0:30) / 4))
  p <- c(a = 0.01, s = 0.05, Tb = 2)
  y0 <- c(C = 0.1, L = 0.2, TT = 1)
  times <- c(1, 2.5, 5, 10, 17.3, 25, 30)
  obs <- data.frame(time = times, C = 1, L = 1, TT = 1)
  d <- odebox_prepare_data(dep_model(), obs, initial_conditions = y0, forcing_data = weather,
                           verbose = FALSE)

  z <- stan_solve(dep_model(), odebox_ode_rk45(1e-10, 1e-10, 1e6), d, p, y0)
  f <- odebox_render_desolve(dep_model(), forcing_data = weather)
  # Forcing is piecewise linear, so integrate up to each knot with tight tolerances
  ref <- deSolve::ode(y0, sort(unique(c(0, times, weather$time))), f, p,
                      method = "lsoda", rtol = 1e-10, atol = 1e-10)
  ref <- ref[match(times, ref[, "time"]), -1]
  expect_equal(z, unname(ref), tolerance = 1e-5)
})

test_that("Euler steps land exactly on output times", {
  skip_on_cran()
  skip_if_no_cmdstan()

  # x' = k has the exact Euler solution x0 + k * (t - t0) whatever the step size
  m <- odebox_create_model(
    "constant_rate",
    state = list(odebox_create_state("x", "x", "-", ~ k)),
    parms = list(odebox_create_parameter("k", "Rate", "1/time", "normal(1, 1)"))
  )
  times <- c(1, 2.5, 2.5, 4.1)
  d <- odebox_prepare_data(m, data.frame(time = times, x = 1), initial_conditions = c(x = 2),
                           t0 = 0.2, verbose = FALSE)
  z <- stan_solve(m, odebox_ode_euler(dt = 0.3), d, c(k = 1.5), 2)
  expect_equal(as.numeric(z), 2 + 1.5 * (times - 0.2), tolerance = 1e-10)
})

test_that("helpers written in R give the same trajectories in Stan and deSolve", {
  skip_on_cran()
  skip_if_no_cmdstan()
  skip_if_not_installed("deSolve")

  # Canopy growth with senescence: helpers that call each other, a local
  # variable, an if/else branch and a forcing variable passed as an argument
  m <- odebox_create_model(
    "canopy",
    state = list(odebox_create_state("B", "Biomass", "g/m2",
                                     ~ RUE * f_int(lai(B, t, t_sen), kappa) * radiation)),
    parms = list(
      odebox_create_parameter("RUE", "Radiation use efficiency", "g/MJ", "normal(1.4, 0.3)", "<lower=0>"),
      odebox_create_parameter("kappa", "Extinction coefficient", "-", "normal(0.5, 0.1)", "<lower=0>"),
      odebox_create_parameter("t_sen", "Onset of senescence", "day", "normal(40, 5)", "<lower=0>")
    ),
    forcing = list(odebox_create_forcing("radiation", "Solar radiation", "MJ/m2/day")),
    functions = list(
      f_int = function(LAI, kappa) if (LAI > 0) 1 - exp(-kappa * LAI) else 0,
      lai = function(B, t, t_sen) {
        sla <- 0.008
        sla * B * green(t, t_sen)
      },
      green = function(t, t_sen) inv_logit(-(t - t_sen) / 7)
    )
  )
  expect_valid_stan(odebox_render_stan(m, odebox_ode_rk45(), likelihood = rue_likelihood(),
                                       include_predictions = "full"))

  weather <- data.frame(time = 0:60, radiation = 18 + 5 * sin((0:60) / 6))
  p <- c(RUE = 1.3, kappa = 0.55, t_sen = 35)
  y0 <- c(B = 20)
  times <- c(5, 12.5, 20, 33, 47, 60)
  d <- odebox_prepare_data(m, data.frame(time = times, B = 1), initial_conditions = y0,
                           forcing_data = weather, verbose = FALSE)
  z <- stan_solve(m, odebox_ode_rk45(1e-10, 1e-10, 1e6), d, p, y0)
  f <- odebox_render_desolve(m, forcing_data = weather)
  ref <- deSolve::ode(y0, sort(unique(c(0, times, weather$time))), f, p,
                      method = "lsoda", rtol = 1e-10, atol = 1e-10)
  ref <- ref[match(times, ref[, "time"]), -1, drop = FALSE]
  expect_equal(z, unname(ref), tolerance = 1e-5)
})
