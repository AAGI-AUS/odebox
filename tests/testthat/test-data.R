lv_obs <- data.frame(
  time = c(3, 1, 2.5, 4),
  hare = c(30, 20, 25, 35),
  lynx = c(5, 4, 4.5, 6)
)
lv_init <- c(u = 18, v = 3.5)

prep <- function(...) {
  odebox_prepare_data(lv_model(), lv_obs, state_mapping = c(u = "hare", v = "lynx"),
                      initial_conditions = lv_init, verbose = FALSE, ...)
}

test_that("observations are sorted by time and mapped to model state order", {
  d <- prep()
  expect_equal(d$N, 4)
  expect_equal(as.numeric(d$ts), c(1, 2.5, 3, 4))
  expect_equal(unname(d$y[, 1]), c(20, 25, 30, 35))
  expect_equal(unname(d$y[, 2]), c(4, 4.5, 5, 6))
  expect_equal(as.numeric(d$y_init), c(18, 3.5))
  expect_equal(d$t0, 0)
})

test_that("mapping order does not matter", {
  d <- odebox_prepare_data(lv_model(), lv_obs, state_mapping = c(v = "lynx", u = "hare"),
                           initial_conditions = c(v = 3.5, u = 18), verbose = FALSE)
  expect_equal(unname(d$y[, 1]), c(20, 25, 30, 35))
  expect_equal(as.numeric(d$y_init), c(18, 3.5))
})

test_that("solver settings are added to the data", {
  d <- prep(solver = odebox_ode_rk45(1e-5, 1e-7, 500))
  expect_equal(d$rel_tol, 1e-5)
  expect_identical(d$max_num_steps, 500L)
  expect_equal(prep(solver = odebox_ode_euler(0.25))$dt, 0.25)
  expect_error(prep(solver = "rk45"), "solver must be created")
})

test_that("observation times must be after t0", {
  expect_error(prep(t0 = 1), "greater than t0")
  expect_equal(prep(t0 = -1)$t0, -1)
})

test_that("the full time grid contains every observation time exactly", {
  d <- prep()
  expect_true(all(d$ts_full > d$t0))
  expect_equal(as.numeric(d$ts_full[d$obs_idx]), as.numeric(d$ts))
  expect_true(2.5 %in% d$ts_full)
  expect_false(is.unsorted(d$ts_full))
})

test_that("forcing columns follow the model's forcing order", {
  m <- dep_model()
  obs <- data.frame(time = 1:3, C = 1:3, L = 1:3, TT = 1:3)
  weather <- data.frame(time = 0:5, rain = 0, Temp = 10:15)
  d <- odebox_prepare_data(m, obs, initial_conditions = c(C = 0, L = 0, TT = 0),
                           forcing_data = weather, verbose = FALSE)
  expect_equal(d$N_forcing_vars, 1)
  expect_equal(as.numeric(d$forcing_data[, 1]), 10:15)
  expect_error(
    odebox_prepare_data(m, obs, initial_conditions = c(C = 0, L = 0, TT = 0), verbose = FALSE),
    "no forcing_data"
  )
})

test_that("id_cols returns one data list per group", {
  obs <- rbind(cbind(lv_obs, site = "A"), cbind(lv_obs, site = "B"))
  d <- odebox_prepare_data(lv_model(), obs, state_mapping = c(u = "hare", v = "lynx"),
                           initial_conditions = lv_init, id_cols = "site", verbose = FALSE)
  expect_named(d, c("A", "B"))
  expect_equal(d$A$N, 4)
})

test_that("verbose = FALSE is silent and verbose = TRUE uses messages", {
  expect_silent(prep())
  msgs <- capture_messages(odebox_prepare_data(lv_model(), lv_obs,
                                               state_mapping = c(u = "hare", v = "lynx"),
                                               initial_conditions = lv_init, verbose = TRUE))
  expect_match(msgs[1], "Model expects state variables: u, v")
})

test_that("input errors are reported", {
  expect_error(odebox_prepare_data(list(), lv_obs), "odebox model")
  expect_error(prep(indep_col = "day"), "'day' not found")
  expect_error(odebox_prepare_data(lv_model(), lv_obs, initial_conditions = lv_init, verbose = FALSE),
               "not found in observations: u, v")
  expect_error(odebox_prepare_data(lv_model(), lv_obs, state_mapping = c(u = "hare", v = "lynx"),
                                   initial_conditions = c(u = 1, w = 2), verbose = FALSE),
               "unknown states: w")
})

test_that("observations at t0 are optional, per state", {
  map <- c(u = "hare", v = "lynx")
  none <- odebox_prepare_data(lv_model(), lv_obs, state_mapping = map, verbose = FALSE)
  expect_equal(as.integer(none$y_init_obs), c(0L, 0L))
  expect_false(anyNA(none$y_init))

  only_v <- odebox_prepare_data(lv_model(), lv_obs, state_mapping = map,
                                initial_conditions = c(v = 4), verbose = FALSE)
  expect_equal(as.integer(only_v$y_init_obs), c(0L, 1L))
  expect_equal(as.numeric(only_v$y_init), c(0, 4))

  na_u <- odebox_prepare_data(lv_model(), lv_obs, state_mapping = map,
                              initial_conditions = c(u = NA, v = 4), verbose = FALSE)
  expect_equal(na_u$y_init_obs, only_v$y_init_obs)
})

test_that("a missing value removes only that state's observation, not the row", {
  obs <- data.frame(time = c(1, 2, 3, 4), u = c(10, NA, 12, NA), v = c(5, 6, NA, NA))
  d <- odebox_prepare_data(lv_model(), obs, initial_conditions = c(u = 9, v = 4), verbose = FALSE)
  expect_equal(as.numeric(d$ts), c(1, 2, 3))
  expect_equal(as.integer(d$N_y), c(2L, 2L))
  expect_equal(d$y_idx[1:2, 1], c(1L, 3L))
  expect_equal(d$y_idx[1:2, 2], c(1L, 2L))
  expect_false(anyNA(d$y))

  # With a mapping, columns are matched to states by name, not position
  obs2 <- data.frame(time = 1:3, pred = c(5, NA, 7), prey = c(10, 11, NA))
  d2 <- odebox_prepare_data(lv_model(), obs2, initial_conditions = c(u = 9, v = 4),
                            state_mapping = c(u = "prey", v = "pred"), verbose = FALSE)
  expect_equal(d2$y[, 1], c(10, 11, 0))
  expect_equal(d2$y_idx[1:2, 2], c(1L, 3L))

  all_missing <- data.frame(time = 1:2, u = NA_real_, v = NA_real_)
  expect_error(odebox_prepare_data(lv_model(), all_missing, initial_conditions = c(u = 9, v = 4),
                                   verbose = FALSE), "every state value is missing")
})
