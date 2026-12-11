test_that("odebox_fit() checks its inputs before running Stan", {
  expect_error(odebox_fit(list(), lv_likelihood()), "odebox_create_model")
  expect_error(odebox_fit(lv_model(), list()), "odebox_create_likelihood")
  expect_error(odebox_fit(lv_model(), lv_likelihood(), solver = "rk45"), "solver must be created")
  expect_error(odebox_fit(lv_model(), lv_likelihood(), data = data.frame(time = 1, u = 1, v = 1),
                          initial_conditions = c(w = 1)), "unknown states: w")
})

# Simulated Lotka-Volterra data, fitted once and shared by the tests below
lv_truth <- c(alpha = 0.55, beta = 0.028, gamma = 0.8, delta = 0.024)

lv_fit <- local({
  fit <- NULL
  function() {
    if (is.null(fit)) {
      y0 <- c(u = 33, v = 6.2)
      times <- 1:20
      sol <- deSolve::ode(y0, c(0, times), odebox_render_desolve(lv_model()), lv_truth,
                          rtol = 1e-10, atol = 1e-10)[-1, ]
      set.seed(20261020)
      pelts <- data.frame(year = times,
                          hare = sol[, "u"] * exp(stats::rnorm(20, 0, 0.1)),
                          lynx = sol[, "v"] * exp(stats::rnorm(20, 0, 0.1)))
      init <- y0 * exp(stats::rnorm(2, 0, 0.1))

      state_lik <- list(distribution = "lognormal", link = "log",
                        error_prior = "lognormal(-1, 1)",
                        init = "lognormal(log(10), 1)")
      lik <- odebox_create_likelihood(list(u = state_lik, v = state_lik))
      fit <<- odebox_fit(lv_model(), lik, odebox_ode_rk45(), data = pelts, time = "year",
                         initial_conditions = init, state_mapping = c(u = "hare", v = "lynx"),
                         verbose = FALSE, chains = 2, parallel_chains = 2, iter_warmup = 500,
                         iter_sampling = 500, seed = 1, refresh = 0, show_messages = FALSE,
                         show_exceptions = FALSE)
    }
    fit
  }
})

test_that("Lotka-Volterra parameters are recovered from simulated data", {
  skip_on_cran()
  skip_if_no_cmdstan()
  skip_if_not_installed("deSolve")

  fit <- lv_fit()
  expect_s3_class(fit, "odebox_fit")
  s <- summary(fit, probs = c(0.005, 0.995))
  expect_equal(s$variable, c(names(lv_truth), "z_init[1]", "z_init[2]", "sigma[1]", "sigma[2]"))
  expect_true(all(s$rhat < 1.05))
  p <- s[s$variable %in% names(lv_truth), ]
  expect_true(all(p$q0.5 < lv_truth[p$variable] & lv_truth[p$variable] < p$q99.5),
              info = paste(capture.output(print(p)), collapse = "\n"))
})

test_that("print, odebox_stancode and as_draws work on a fit", {
  skip_on_cran()
  skip_if_no_cmdstan()
  skip_if_not_installed("deSolve")

  fit <- lv_fit()
  out <- capture.output(print(fit))
  expect_match(out[1], "odebox fit of model 'lv'")
  expect_true(any(grepl("Solver:      ode_rk45", out, fixed = TRUE)))
  expect_true(any(grepl("2 chains, 1000 draws", out, fixed = TRUE)))

  expect_s3_class(odebox_stancode(fit), "odebox_stancode")
  expect_identical(unclass(odebox_stancode(fit)), fit$stan_code)
  expect_true(any(grepl("generated quantities", odebox_stancode(fit, "predict"), fixed = TRUE)))

  d <- posterior::as_draws_df(fit, variables = "alpha")
  expect_equal(posterior::ndraws(d), 1000)
  expect_equal(posterior::variables(d), "alpha")
})

test_that("predict() gives fitted and full-period predictions", {
  skip_on_cran()
  skip_if_no_cmdstan()
  skip_if_not_installed("deSolve")

  fit <- lv_fit()
  p <- predict(fit, seed = 1)
  expect_named(p, c("year", "state", "mean", "lower", "upper", "pred_lower", "pred_upper"))
  expect_equal(nrow(p), 40)
  expect_equal(p$year[1:20], 1:20)
  expect_true(all(p$lower <= p$mean & p$mean <= p$upper))
  # prediction intervals add observation error
  expect_true(all(p$pred_lower < p$lower & p$upper < p$pred_upper))
  expect_equal(attr(p, "interval"), 0.9)

  full <- predict(fit, type = "full", ndraws = 200, seed = 1)
  expect_equal(unique(full$year), 0:20)
  expect_equal(full$state, rep(c("u", "v"), each = 21))
  # at t0 the solution is the initial state
  z_init <- summary(fit, "z_init")$mean
  expect_equal(full$mean[full$year == 0], z_init, tolerance = 0.05)

  p_times <- predict(fit, times = c(2.5, 30), seed = 1)
  expect_equal(p_times$year, c(2.5, 30, 2.5, 30))
  expect_error(predict(fit, times = c(-1, 2)), "greater than t0")
  expect_error(predict(fit, newforcing = data.frame(year = 1:3)), "no forcing variables")
})

test_that("predict() uses new forcing data", {
  skip_on_cran()
  skip_if_no_cmdstan()
  skip_if_not_installed("deSolve")

  days <- 0:60
  weather <- data.frame(day = days, radiation = 15 + 5 * sin(days / 6))
  truth <- c(RUE = 1.5, kappa = 0.5, r = 0.02)
  f <- odebox_render_desolve(rue_model(), forcing_data = weather, indep_col = "day")
  obs_days <- seq(5, 60, by = 5)
  sol <- deSolve::ode(c(B = 1), c(0, obs_days), f, truth, rtol = 1e-8, atol = 1e-8)[-1, ]
  set.seed(1)
  biomass <- data.frame(day = obs_days, B = sol[, "B"] + stats::rnorm(length(obs_days), 0, 10))

  lik <- odebox_create_likelihood(list(
    B = list(distribution = "normal", link = "identity", error_prior = "normal(0, 50)",
             init = "normal(1, 1)")
  ))
  fit <- odebox_fit(rue_model(), lik, odebox_ode_euler(0.5), data = biomass, time = "day",
                    initial_conditions = c(B = 1), forcing = weather, verbose = FALSE,
                    chains = 2, parallel_chains = 2, iter_warmup = 300, iter_sampling = 300,
                    seed = 2, refresh = 0, show_messages = FALSE, show_exceptions = FALSE)

  p <- predict(fit, type = "full", seed = 1)
  expect_equal(range(p$day), c(0, 60))
  expect_lt(max(abs(p$mean[p$day %in% obs_days] - sol[, "B"]) / sol[, "B"]), 0.1)

  # a duller season gives less biomass, over the new forcing's time span
  dull <- data.frame(day = 0:40, radiation = 8)
  p_dull <- predict(fit, type = "full", newforcing = dull, seed = 1)
  expect_equal(range(p_dull$day), c(0, 40))
  expect_true(all(p_dull$mean[p_dull$day == 40] < p$mean[p$day == 40]))

  skip_if_not_installed("ggplot2")
  expect_s3_class(plot(fit), "ggplot")
})

test_that("a fixed initial state is used as given, in the fit and in predictions", {
  skip_on_cran()
  skip_if_no_cmdstan()
  # Thermal time TT starts at exactly 0 (fixed); biomass B starts from an
  # estimated value, with nothing measured at t0
  m <- odebox_create_model(
    "tt_growth",
    state = list(
      odebox_create_state("TT", "Thermal time", "Cd", ~ 15),
      odebox_create_state("B", "Biomass", "g", ~ r * B)
    ),
    parms = list(odebox_create_parameter("r", "Rate", "1/day", "normal(0.1, 0.05)", "<lower=0>"))
  )
  lik <- odebox_create_likelihood(list(
    TT = list(distribution = "normal", link = "identity", error_prior = "normal(0, 5)", init = 0),
    B = list(distribution = "lognormal", link = "log", error_prior = "normal(0, 0.5)",
             init = "normal(1, 0.5)")
  ))
  code <- odebox_render_stan(m, odebox_ode_rk45(), likelihood = lik, include_predictions = "none")
  expect_true("  vector<lower=0>[1] z_init_free; // estimated initial states" %in% code)
  expect_true("  z_init[1] = 0; // known" %in% code)
  expect_false(any(grepl("z_init[1] ~", code, fixed = TRUE)))

  set.seed(3)
  times <- 1:10
  obs <- data.frame(time = times, TT = 15 * times + stats::rnorm(10, 0, 2),
                    B = 1.2 * exp(0.15 * times) * exp(stats::rnorm(10, 0, 0.05)))
  fit <- odebox_fit(m, lik, odebox_ode_rk45(), data = obs, verbose = FALSE, chains = 2,
                    parallel_chains = 2, iter_warmup = 400, iter_sampling = 400, seed = 1,
                    refresh = 0, show_messages = FALSE, show_exceptions = FALSE)
  s <- summary(fit)
  expect_equal(s$mean[s$variable == "z_init[1]"], 0)
  expect_equal(s$mean[s$variable == "r"], 0.15, tolerance = 0.1)
  expect_equal(s$mean[s$variable == "z_init[2]"], 1.2, tolerance = 0.2)

  pred <- predict(fit, type = "full", ndraws = 100)
  at_t0 <- pred[pred$time == 0 & pred$state == "TT", ]
  expect_equal(c(at_t0$mean, at_t0$lower, at_t0$upper), c(0, 0, 0))
  tt10 <- pred[pred$time == 10 & pred$state == "TT", ]
  expect_equal(tt10$mean, 150, tolerance = 1e-6)
})

test_that("init reaches the sampler and is not matched to initial_conditions", {
  expect_true("init" %in% names(formals(odebox_fit)))
  # Before init was an argument, `init =` was partly matched to initial_conditions
  expect_error(odebox_fit(lv_model(), lv_likelihood(), data = data.frame(time = 1, u = 1, v = 1),
                          initial_conditions = c(w = 1), init = 0.5), "unknown states: w")
})
