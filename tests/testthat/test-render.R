render <- function(model, solver, likelihood, mode = "fitted") {
  odebox_render_stan(model, solver, likelihood = likelihood, include_predictions = mode)
}

test_that("generated Stan code is stable", {
  expect_snapshot(writeLines(render(lv_model(), odebox_ode_rk45(), lv_likelihood())))
  expect_snapshot(writeLines(render(lv_model(), odebox_ode_bdf(), lv_likelihood(), "full")))
  expect_snapshot(writeLines(render(rue_model(), odebox_ode_euler(0.5), rue_likelihood())))
  expect_snapshot(writeLines(render(dep_model(), odebox_ode_ckrk(), dep_likelihood(), "none")))
})

test_that("adaptive solvers always pass their tolerances, read from the data", {
  for (mode in c("fitted", "full")) {
    code <- render(lv_model(), odebox_ode_adams(1e-3, 1e-4, 50), lv_likelihood(), mode)
    expect_true(any(grepl("ode_adams_tol(lv, z_init, t0, ts", code, fixed = TRUE)), info = mode)
    expect_true(any(grepl(", rel_tol, abs_tol, max_num_steps, theta)", code, fixed = TRUE)),
                info = mode)
    expect_true(any(grepl("int<lower=1> max_num_steps;", code, fixed = TRUE)), info = mode)
  }
  code <- render(lv_model(), odebox_ode_euler(0.5), lv_likelihood())
  expect_true(any(grepl("ode_euler(z_init, t0, ts, dt, theta)", code, fixed = TRUE)))
  expect_true(any(grepl("real<lower=0> dt;", code, fixed = TRUE)))
})

test_that("changing solver settings does not change the Stan code", {
  expect_identical(render(lv_model(), odebox_ode_rk45(1e-6, 1e-8, 1000), lv_likelihood()),
                   render(lv_model(), odebox_ode_rk45(1e-3, 1e-3, 50), lv_likelihood()))
  expect_identical(render(rue_model(), odebox_ode_euler(1), rue_likelihood()),
                   render(rue_model(), odebox_ode_euler(0.1), rue_likelihood()))
})

test_that("solver settings are passed as Stan data", {
  expect_identical(odebox_ode_bdf()$standata(),
                   list(rel_tol = 1e-10, abs_tol = 1e-10, max_num_steps = 100000000L))
  expect_identical(odebox_ode_euler(0.5)$standata(), list(dt = 0.5))
})

test_that("solver settings are validated", {
  expect_error(odebox_ode_rk45(max_num_steps = 2.5), "max_num_steps")
  expect_error(odebox_ode_rk45(max_num_steps = 3e9), "max_num_steps")
  expect_error(odebox_ode_rk45(rel_tol = -1), "rel_tol")
  expect_error(odebox_ode_euler(dt = 0), "dt")
})

test_that("the initial time comes from the data, not a literal 0", {
  for (s in list(odebox_ode_rk45(), odebox_ode_euler(0.5))) {
    code <- render(lv_model(), s, lv_likelihood())
    expect_true(any(grepl("^  real t0;", code)))
    expect_false(any(grepl("z_init, 0,", code, fixed = TRUE)))
  }
})

test_that("observations are not constrained to be positive", {
  code <- render(rue_model(), odebox_ode_rk45(), rue_likelihood())
  expect_true(any(grepl("array[N, 1] real y;", code, fixed = TRUE)))
  expect_false(any(grepl("lower=0> y", code, fixed = TRUE)))
})

test_that("full mode reads observation indices from the data", {
  code <- render(lv_model(), odebox_ode_rk45(), lv_likelihood(), "full")
  expect_true(any(grepl("array[N] int<lower=1, upper=N_full> obs_idx;", code, fixed = TRUE)))
  expect_false(any(grepl("transformed data", code, fixed = TRUE)))
})

test_that("predictions follow model state order whatever the likelihood order", {
  lik <- dep_likelihood(c("TT", "C", "L"))
  lik$states$TT$distribution <- lik$states$TT$initial_distribution <- "lognormal"
  lik$states$TT$link <- lik$states$TT$initial_link <- "log"
  code <- render(dep_model(), odebox_ode_rk45(), lik)
  # TT is the third state in the model
  expect_true(any(grepl("y_rep[i_time, 3] = lognormal_rng(log(z[i_time, 3]), sigma[3]);", code, fixed = TRUE)))
  expect_true(any(grepl("y_rep[i_time, 1] = normal_rng(z[i_time, 1], sigma[1]);", code, fixed = TRUE)))
  expect_true(any(grepl("y[y_idx[1:N_y[3], 3], 3] ~ lognormal(log(z[y_idx[1:N_y[3], 3], 3]), sigma[3]);", code, fixed = TRUE)))
})

test_that("the Euler solver is rendered once, with the model's function name", {
  code <- render(rue_model(), odebox_ode_euler(0.5), rue_likelihood())
  expect_equal(sum(grepl("array[] vector ode_euler(", code, fixed = TRUE)), 1)
  expect_true(any(grepl("rue(current_time, state, theta, forcing_times, forcing_data)", code, fixed = TRUE)))
  expect_false(any(grepl("__", code, fixed = TRUE)))
})
