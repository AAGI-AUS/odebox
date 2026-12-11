test_that("required fields are checked and initial-value fields default to the state's", {
  expect_error(odebox_create_likelihood(list(u = list(link = "log", error_prior = "x"))), "distribution")
  expect_error(odebox_create_likelihood(list(u = list(distribution = "normal", error_prior = "x"))), "link")
  expect_error(odebox_create_likelihood(list(u = list(distribution = "normal", link = "identity"))), "error_prior")
  expect_error(odebox_create_likelihood(list(u = list(distribution = "normal", link = "identity",
                                                      error_prior = "x"))), "must specify 'init'")

  lik <- lv_likelihood()
  expect_s3_class(lik, "odebox_likelihood")
  expect_equal(lik$states$u$init_distribution, "lognormal")
  expect_equal(lik$states$u$init_link, "log")
})

test_that("init_prior and init_error_prior are accepted as former names of init", {
  base <- list(distribution = "normal", link = "identity", error_prior = "normal(0, 1)")
  for (old_name in c("init_prior", "init_error_prior")) {
    spec <- c(base, stats::setNames(list("normal(5, 1)"), old_name))
    expect_warning(old <- odebox_create_likelihood(list(x = spec)), "is now 'init'")
    expect_equal(old$states$x$init_prior, "normal(5, 1)")
    expect_false(old$states$x$init_fixed)
    expect_null(old$states$x$init_error_prior)
  }
})

test_that("init is a prior (estimated) or a number (fixed)", {
  base <- list(distribution = "normal", link = "identity", error_prior = "normal(0, 1)")
  fixed <- odebox_create_likelihood(list(x = c(base, init = 0)))
  expect_true(fixed$states$x$init_fixed)
  expect_equal(fixed$states$x$init_value, 0)
  expect_null(fixed$states$x$init_constraints)
  expect_error(odebox_create_likelihood(list(x = c(base, init = 0, init_constraints = "<lower=0>"))),
               "not to a fixed value")
  for (bad in list(c(1, 2), NA_real_, Inf, "", TRUE)) {
    expect_error(odebox_create_likelihood(list(x = c(base, list(init = bad)))),
                 "single number|must specify 'init'")
  }
})

test_that("unsupported distribution-link combinations fail when the likelihood is created", {
  spec <- function(d, l) list(x = list(distribution = d, link = l, error_prior = "normal(0, 1)",
                                       init = "normal(1, 1)"))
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

test_that("initial states take bounds from init_constraints, by default positive", {
  spec <- function(...) list(distribution = "normal", link = "identity",
                             error_prior = "normal(0, 1)", init = "normal(1, 1)", ...)
  lik <- odebox_create_likelihood(list(u = spec(), v = spec(init_constraints = "")))
  expect_equal(lik$states$u$init_constraints, "<lower=0>")
  unit <- odebox_create_likelihood(list(u = list(distribution = "normal", link = "logit",
                                                 error_prior = "normal(0, 1)", init = "beta(2, 2)")))
  expect_equal(unit$states$u$init_constraints, "<lower=0, upper=1>")

  same <- odebox_render_stan(lv_model(), odebox_ode_rk45(),
                             likelihood = odebox_create_likelihood(list(u = spec(), v = spec())))
  expect_true("  vector<lower=0>[2] z_init; // initial state" %in% same)
  mixed <- odebox_render_stan(lv_model(), odebox_ode_rk45(), likelihood = odebox_create_likelihood(
    list(u = spec(init_constraints = ""), v = spec(init_constraints = "<lower=0, upper=100>"))))
  expect_true(paste0("  vector<lower=[negative_infinity(), 0]', upper=[positive_infinity(), 100]'>[2]",
                     " z_init; // initial state") %in% mixed)

  for (bad in list("lower=0", "<lower=a>", "<offset=1>", "<lower=2, upper=1>", c("<lower=0>", ""))) {
    expect_error(odebox_create_likelihood(list(u = spec(init_constraints = bad), v = spec())),
                 "init_constraints must be")
  }
})
