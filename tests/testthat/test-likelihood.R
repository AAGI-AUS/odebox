test_that("required fields are checked and initial-value fields default to the state's", {
  expect_error(odebox_create_likelihood(list(u = list(link = "log", sigma_prior = "x"))), "distribution")
  expect_error(odebox_create_likelihood(list(u = list(distribution = "normal", sigma_prior = "x"))), "link")
  expect_error(odebox_create_likelihood(list(u = list(distribution = "normal", link = "identity"))), "sigma_prior")

  lik <- lv_likelihood()
  expect_s3_class(lik, "odebox_likelihood")
  expect_equal(lik$states$u$initial_distribution, "lognormal")
  expect_equal(lik$states$u$initial_link, "log")
})

test_that("unknown fields are an error, and init fields point to the state", {
  base <- list(distribution = "normal", link = "identity", sigma_prior = "normal(0, 1)")
  for (old in c("init", "init_prior", "init_error_prior", "init_constraints")) {
    spec <- c(base, stats::setNames(list("normal(5, 1)"), old))
    expect_error(odebox_create_likelihood(list(x = spec)), "odebox_create_state\\(initial")
  }
  expect_error(odebox_create_likelihood(list(x = c(base, prior = "x"))), "unknown")
})

test_that("unsupported distribution-link combinations fail when the likelihood is created", {
  spec <- function(d, l) list(x = list(distribution = d, link = l, sigma_prior = "normal(0, 1)"))
  expect_error(odebox_create_likelihood(spec("lognormal", "identity")), "lognormal.*identity")
  expect_error(odebox_create_likelihood(spec("gamma", "logit")), "gamma.*logit")
  expect_error(odebox_create_likelihood(spec("poisson", "log")), "poisson")
  expect_error(odebox_create_likelihood(spec("student_t", "identity")), "student_t")
  for (l in c("identity", "log", "logit", "probit")) {
    expect_s3_class(odebox_create_likelihood(spec("normal", l)), "odebox_likelihood")
  }
})

test_that("likelihood and random draws use the same parameterisation", {
  # gamma: the state is the mean and sigma is the coefficient of variation
  expect_equal(
    odebox_lik_statement("y[:, 1]", "z[:, 1]", "gamma", "identity", "sigma[1]"),
    "y[:, 1] ~ gamma(inv_square(sigma[1]), inv_square(sigma[1]) ./ to_vector(z[:, 1]));"
  )
  expect_equal(
    odebox_rng_call("z[n, 1]", "gamma", "identity", "sigma[1]"),
    "gamma_rng(inv_square(sigma[1]), inv_square(sigma[1]) / z[n, 1])"
  )
  # probit maps a probability to the normal quantile scale
  expect_equal(
    odebox_rng_call("z[n, 1]", "normal", "probit", "sigma[1]"),
    "normal_rng(inv_Phi(z[n, 1]), sigma[1])"
  )
  expect_equal(
    odebox_lik_statement("y[:, 1]", "z[:, 1]", "lognormal", "log", "sigma[1]"),
    "y[:, 1] ~ lognormal(log(z[:, 1]), sigma[1]);"
  )
})

test_that("the likelihood must cover exactly the model's states", {
  partial <- odebox_create_likelihood(list(u = lv_likelihood()$states$u))
  expect_error(odebox_render_stan(lv_model(), odebox_ode_rk45(), likelihood = partial), "missing.*v")

  extra <- odebox_create_likelihood(c(lv_likelihood()$states, list(w = lv_likelihood()$states$u)))
  expect_error(odebox_render_stan(lv_model(), odebox_ode_rk45(), likelihood = extra), "unknown.*w")
})

test_that("initial states are bounded as given, or as their prior and link require", {
  lv <- function(cu = "", cv = "", prior = "normal(1, 1)") {
    m <- lv_model()
    m$states[[1]] <- odebox_create_state("u", "Prey", "-", ~ (alpha - beta * v) * u,
                                         initial = prior, initial_constraints = cu)
    m$states[[2]] <- odebox_create_state("v", "Predator", "-", ~ (-gamma + delta * u) * v,
                                         initial = prior, initial_constraints = cv)
    m
  }
  code <- odebox_render_stan(lv(), odebox_ode_rk45(), lv_likelihood())
  expect_true(all(c("  real z0_u; // initial state of u", "  real z0_v; // initial state of v") %in% code))
  mixed <- odebox_render_stan(lv("<lower=0>", "<lower=0, upper=100>"), odebox_ode_rk45(),
                              lv_likelihood())
  expect_true(all(c("  real<lower=0> z0_u; // initial state of u",
                    "  real<lower=0, upper=100> z0_v; // initial state of v") %in% mixed))
  expect_true(all(c("  real<lower=0> sigma_u; // measurement error of u",
                    "  sigma_u ~ lognormal(-1, 1);") %in% mixed))

  # A lognormal prior gives <lower=0>
  logn <- odebox_render_stan(lv(prior = "lognormal(0, 1)"), odebox_ode_rk45(), lv_likelihood())
  expect_true("  real<lower=0> z0_u; // initial state of u" %in% logn)

  # A logit or probit link keeps an initial state between 0 and 1: bounds left
  # out are set to that range, bounds given must stay within it
  spec <- list(distribution = "normal", link = "logit", sigma_prior = "normal(0, 1)")
  unit_lik <- odebox_create_likelihood(list(u = spec, v = spec))
  auto <- odebox_render_stan(lv(), odebox_ode_rk45(), unit_lik)
  expect_true("  real<lower=0, upper=1> z0_u; // initial state of u" %in% auto)
  auto_logn <- odebox_render_stan(lv(prior = "lognormal(-1, 1)"), odebox_ode_rk45(), unit_lik)
  expect_true("  real<lower=0, upper=1> z0_v; // initial state of v" %in% auto_logn)
  expect_error(odebox_render_stan(lv("<lower=0>", "<lower=0>"), odebox_ode_rk45(), unit_lik),
               "State 'u' uses a logit link")
  unit <- odebox_render_stan(lv("<lower=0, upper=1>", "<lower=0.2, upper=0.9>"), odebox_ode_rk45(),
                             unit_lik)
  expect_true(all(c("  real<lower=0, upper=1> z0_u; // initial state of u",
                    "  real<lower=0.2, upper=0.9> z0_v; // initial state of v") %in% unit))
})
