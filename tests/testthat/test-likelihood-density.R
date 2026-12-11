# Check the generated likelihood numerically: Stan's log density must match
# the same density written out in R. Stan's `~` statements drop constants, so
# compare differences in log density between parameter values.

decay_model <- function(initial_a = "normal(5, 2)", constraints_a = "<lower=0>",
                        constraints_b = "<lower=0>") {
  if (is.numeric(initial_a)) constraints_a <- ""
  odebox_create_model(
    "decay",
    states = list(
      odebox_create_state("a", "Pool a", "-", ~ -k * a, initial = initial_a,
                          initial_constraints = constraints_a),
      odebox_create_state("b", "Pool b", "-", ~ k * a, initial = "normal(1, 1)",
                          initial_constraints = constraints_b)
    ),
    parameters = list(odebox_create_parameter("k", "Transfer rate", "1/day", "normal(0.5, 0.2)", "<lower=0>"))
  )
}

# Analytic solution of the decay model
decay_solution <- function(times, k, z0) {
  cbind(a = z0[1] * exp(-k * times), b = z0[2] + z0[1] * (1 - exp(-k * times)))
}

# Log density written out in R
r_log_density <- function(p, d, dens_a, dens_b) {
  z0 <- c(p$z0_a, p$z0_b)
  z <- decay_solution(as.numeric(d$ts), p$k, z0)
  stats::dnorm(p$k, 0.5, 0.2, log = TRUE) +
    sum(stats::dnorm(p$sigma, 0, 1, log = TRUE)) +
    stats::dnorm(z0[1], 5, 2, log = TRUE) + stats::dnorm(z0[2], 1, 1, log = TRUE) +
    (if (d$y_init_obs[1] == 1) dens_a(d$y_init[1], z0[1], p$sigma[1]) else 0) +
    (if (d$y_init_obs[2] == 1) dens_b(d$y_init[2], z0[2], p$sigma[2]) else 0) +
    sum(dens_a(d$y[rows(d, 1), 1], z[rows(d, 1), 1], p$sigma[1])) +
    sum(dens_b(d$y[rows(d, 2), 2], z[rows(d, 2), 2], p$sigma[2]))
}

# Rows where state k was observed
rows <- function(d, k) d$y_idx[seq_len(d$N_y[k]), k]

# The points below give the two measurement errors as one vector, sigma; in
# Stan they are sigma_a and sigma_b
stan_point <- function(p) {
  p[c("sigma_a", "sigma_b")] <- as.list(p$sigma)
  p$sigma <- NULL
  p
}

check_density <- function(spec_a, spec_b, dens_a, dens_b, y, init = c(a = 4.6, b = 1.3),
                          points = NULL, model = decay_model()) {
  lik <- odebox_create_likelihood(list(
    a = c(spec_a, list(sigma_prior = "normal(0, 1)")),
    b = c(spec_b, list(sigma_prior = "normal(0, 1)"))
  ))
  solver <- odebox_ode_rk45(1e-10, 1e-10, 1e6)
  code <- odebox_render_stan(model, solver, lik)
  mod <- cmdstanr::cmdstan_model(cmdstanr::write_stan_file(code), quiet = TRUE,
                                 compile_model_methods = TRUE)
  d <- odebox_prepare_data(model, y, initial_conditions = init,
                           solver = solver, verbose = FALSE)

  points <- points %||% list(
    list(k = 0.4, z0_a = 5, z0_b = 1, sigma = c(0.2, 0.3)),
    list(k = 0.7, z0_a = 4.2, z0_b = 1.5, sigma = c(0.5, 0.1)),
    list(k = 0.3, z0_a = 6, z0_b = 0.8, sigma = c(0.1, 0.6))
  )
  fit <- mod$sample(data = d, fixed_param = TRUE, chains = 1, iter_sampling = 1,
                    init = list(stan_point(points[[1]])), refresh = 0, show_messages = FALSE)
  stan_lp <- vapply(points, function(p) {
    fit$log_prob(fit$unconstrain_variables(stan_point(p)), jacobian = FALSE)
  }, numeric(1))
  r_lp <- vapply(points, r_log_density, numeric(1), d = d, dens_a = dens_a, dens_b = dens_b)

  expect_equal(diff(stan_lp), diff(r_lp), tolerance = 1e-6)
}

obs <- data.frame(time = c(1, 2, 4, 7), a = c(3.1, 2.0, 0.9, 0.3), b = c(2.8, 3.9, 5.1, 5.6))

test_that("normal (identity) and lognormal likelihoods match their densities", {
  skip_on_cran()
  skip_if_no_cmdstan()
  check_density(
    list(distribution = "normal", link = "identity"),
    list(distribution = "lognormal", link = "log"),
    function(y, z, s) stats::dnorm(y, z, s, log = TRUE),
    function(y, z, s) stats::dlnorm(y, log(z), s, log = TRUE),
    obs
  )
})

test_that("gamma (mean z, CV sigma) and normal on the log scale match their densities", {
  skip_on_cran()
  skip_if_no_cmdstan()
  obs_log_b <- transform(obs, b = log(b))
  check_density(
    list(distribution = "gamma", link = "identity"),
    list(distribution = "normal", link = "log"),
    function(y, z, s) stats::dgamma(y, shape = 1 / s^2, rate = 1 / (s^2 * z), log = TRUE),
    function(y, z, s) stats::dnorm(y, log(z), s, log = TRUE),
    obs_log_b
  )
})

test_that("gamma with shape 1/CV^2 and rate shape/mean has the stated mean and CV", {
  set.seed(1)
  m <- 7; cv <- 0.3
  x <- stats::rgamma(2e5, shape = 1 / cv^2, rate = 1 / (cv^2 * m))
  expect_equal(mean(x), m, tolerance = 0.01)
  expect_equal(stats::sd(x) / mean(x), cv, tolerance = 0.01)
})

test_that("missing values leave out only that state's observation", {
  skip_on_cran()
  skip_if_no_cmdstan()
  # a is missing at day 2, b at days 4 and 9, and nothing is observed at day 8
  obs_na <- data.frame(time = c(1, 2, 4, 7, 8, 9), a = c(3.1, NA, 0.9, 0.3, NA, 0.2),
                       b = c(2.8, 3.9, NA, 5.6, NA, NA))
  d <- odebox_prepare_data(decay_model(), obs_na, initial_conditions = c(a = 4.6, b = 1.3),
                           verbose = FALSE)
  expect_equal(as.numeric(d$ts), c(1, 2, 4, 7, 9))
  expect_equal(as.integer(d$N_y), c(4L, 3L))
  expect_equal(rows(d, 1), c(1L, 3L, 4L, 5L))
  expect_equal(rows(d, 2), c(1L, 2L, 4L))
  expect_false(anyNA(d$y))

  check_density(
    list(distribution = "gamma", link = "identity"),
    list(distribution = "lognormal", link = "log"),
    function(y, z, s) stats::dgamma(y, shape = 1 / s^2, rate = 1 / (s^2 * z), log = TRUE),
    function(y, z, s) stats::dlnorm(y, log(z), s, log = TRUE),
    obs_na
  )
})

test_that("a state not measured at t0 has no observation term for its initial state", {
  skip_on_cran()
  skip_if_no_cmdstan()
  check_density(
    list(distribution = "lognormal", link = "log"),
    list(distribution = "normal", link = "identity"),
    function(y, z, s) stats::dlnorm(y, log(z), s, log = TRUE),
    function(y, z, s) stats::dnorm(y, z, s, log = TRUE),
    obs, init = c(b = 1.3)
  )
})

test_that("an unbounded initial state can be negative, next to a bounded one", {
  skip_on_cran()
  skip_if_no_cmdstan()
  # a starts below zero (allowed with initial_constraints = ""); b is bounded
  # within (0, 10). Priors truncated at fixed bounds differ from R's densities
  # by a constant, so differences in log density still match.
  check_density(
    list(distribution = "normal", link = "identity"),
    list(distribution = "normal", link = "identity"),
    function(y, z, s) stats::dnorm(y, z, s, log = TRUE),
    function(y, z, s) stats::dnorm(y, z, s, log = TRUE),
    transform(obs, a = -obs$a), init = c(a = -4.6, b = 1.3),
    model = decay_model(constraints_a = "", constraints_b = "<lower=0, upper=10>"),
    points = list(
      list(k = 0.4, z0_a = -5, z0_b = 1, sigma = c(0.2, 0.3)),
      list(k = 0.7, z0_a = -4.2, z0_b = 1.5, sigma = c(0.5, 0.1)),
      list(k = 0.3, z0_a = -6, z0_b = 0.8, sigma = c(0.1, 0.6))
    )
  )
})

test_that("a fixed initial state has no prior and is not a parameter", {
  skip_on_cran()
  skip_if_no_cmdstan()
  # a starts at exactly 4.6; b is estimated with prior normal(1, 1)
  lik <- odebox_create_likelihood(list(
    a = list(distribution = "normal", link = "identity", sigma_prior = "normal(0, 1)"),
    b = list(distribution = "normal", link = "identity", sigma_prior = "normal(0, 1)")
  ))
  model <- decay_model(initial_a = 4.6)
  solver <- odebox_ode_rk45(1e-10, 1e-10, 1e6)
  code <- odebox_render_stan(model, solver, lik)
  mod <- cmdstanr::cmdstan_model(cmdstanr::write_stan_file(code), quiet = TRUE,
                                 compile_model_methods = TRUE)
  d <- odebox_prepare_data(model, obs, solver = solver, verbose = FALSE)

  points <- list(
    list(k = 0.4, z0_b = 1, sigma = c(0.2, 0.3)),
    list(k = 0.7, z0_b = 1.5, sigma = c(0.5, 0.1)),
    list(k = 0.3, z0_b = 0.8, sigma = c(0.1, 0.6))
  )
  fit <- mod$sample(data = d, fixed_param = TRUE, chains = 1, iter_sampling = 1,
                    init = list(stan_point(points[[1]])), refresh = 0, show_messages = FALSE)
  stan_lp <- vapply(points, function(p) {
    fit$log_prob(fit$unconstrain_variables(stan_point(p)), jacobian = FALSE)
  }, numeric(1))
  r_lp <- vapply(points, function(p) {
    z0 <- c(4.6, p$z0_b)
    z <- decay_solution(as.numeric(d$ts), p$k, z0)
    stats::dnorm(p$k, 0.5, 0.2, log = TRUE) + sum(stats::dnorm(p$sigma, 0, 1, log = TRUE)) +
      stats::dnorm(z0[2], 1, 1, log = TRUE) +
      sum(stats::dnorm(d$y[, 1], z[, 1], p$sigma[1], log = TRUE)) +
      sum(stats::dnorm(d$y[, 2], z[, 2], p$sigma[2], log = TRUE))
  }, numeric(1))
  expect_equal(diff(stan_lp), diff(r_lp), tolerance = 1e-6)
})
