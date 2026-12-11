test_that("constructors return classed objects", {
  m <- lv_model()
  expect_s3_class(m, "odebox_model")
  expect_s3_class(m$state[[1]], "odebox_state")
  expect_s3_class(m$parms[[1]], "odebox_parameter")
  expect_s3_class(rue_model()$forcing[[1]], "odebox_forcing")
})

test_that("names must be valid Stan identifiers", {
  expect_error(odebox_create_state("1x", "x", "-", ~ x), "valid Stan identifier")
  expect_error(odebox_create_parameter("my.rate", "r", "-", "normal(0, 1)"), "valid Stan identifier")
  expect_error(odebox_create_forcing("air temp"), "valid Stan identifier")
})

test_that("names that clash with the generated ODE function are rejected", {
  expect_error(odebox_create_state("z", "z", "-", ~ z), "reserved")
  expect_error(odebox_create_parameter("t", "t", "-", "normal(0, 1)"), "reserved")
  expect_error(odebox_create_parameter("theta", "th", "-", "normal(0, 1)"), "reserved")
  expect_error(odebox_create_parameter("i_time", "i", "-", "normal(0, 1)"), "reserved")
  # parameters named like common loop indices are allowed
  expect_s3_class(odebox_create_parameter("k", "Extinction coefficient", "-", "normal(0.5, 0.1)"),
                  "odebox_parameter")
})

test_that("equations must be one-sided formulas", {
  expect_error(odebox_create_state("x", "x", "-", "k * x"), "one-sided formula")
  expect_error(odebox_create_state("x", "x", "-", y ~ k * x), "one-sided formula")
})

test_that("d() references are resolved in dependency order", {
  code <- odebox_render_odefun(dep_model())
  rates <- grep("dzdt\\[[0-9]\\] =", code, value = TRUE)
  # TT (state 3) first, then L (state 2) which uses d(TT), then C (state 1) which uses d(L)
  expect_match(rates[1], "dzdt[3] = fmax(Temp - Tb, 0);", fixed = TRUE)
  expect_match(rates[2], "dzdt[2] = a * dzdt[3] - s * L;", fixed = TRUE)
  expect_match(rates[3], "dzdt[1] = 0.5 * dzdt[2];", fixed = TRUE)
})

test_that("function names ending in d are not read as d() references", {
  m <- odebox_create_model(
    "r",
    state = list(odebox_create_state("x", "x", "-", ~ round(x) - fmod(x, k) - k * x)),
    parms = list(odebox_create_parameter("k", "k", "-", "normal(0, 1)"))
  )
  code <- odebox_render_odefun(m)
  expect_true(any(grepl("dzdt[1] = round(x) - fmod(x, k) - k * x;", code, fixed = TRUE)))
})

test_that("circular and self references are reported", {
  states <- list(
    odebox_create_state("a", "a", "-", ~ d(b)),
    odebox_create_state("b", "b", "-", ~ d(a))
  )
  p <- list(odebox_create_parameter("k", "k", "-", "normal(0, 1)"))
  expect_error(odebox_render_odefun(odebox_create_model("m", states, p)), "Circular dependency")

  self <- list(odebox_create_state("a", "a", "-", ~ k * d(a)))
  expect_error(odebox_render_odefun(odebox_create_model("m", self, p)), "Circular dependency")
})

test_that("d() of an unknown state is reported", {
  states <- list(odebox_create_state("a", "a", "-", ~ d(nope)))
  p <- list(odebox_create_parameter("k", "k", "-", "normal(0, 1)"))
  expect_error(odebox_render_odefun(odebox_create_model("m", states, p)), "'nope'.*does not exist")
})

test_that("uniform priors without matching bounds give a warning", {
  expect_warning(odebox_create_parameter("m", "m", "-", "uniform(20, 60)", "<lower=20>"),
                 "<lower=20, upper=60>")
  expect_warning(odebox_create_parameter("m", "m", "-", "uniform(20, 60)", "<lower=0, upper=60>"),
                 "uniform")
  expect_no_warning(odebox_create_parameter("m", "m", "-", "uniform(20, 60)", "<lower=20, upper=60>"))
  expect_no_warning(odebox_create_parameter("m", "m", "-", "uniform(20, 60)", "<lower=20.0,upper=60>"))
  expect_no_warning(odebox_create_parameter("m", "m", "-", "normal(0, 1)"))
})

test_that("the model checks its components and that every name is distinct", {
  st <- odebox_create_state("B", "Biomass", "g/m2", ~ r * B)
  r <- odebox_create_parameter("r", "Rate", "1/day", "normal(0.1, 0.05)")

  m <- odebox_create_model("growth", st, list(r))
  expect_length(m$state, 1)

  expect_error(odebox_create_model("growth", list(r), list(r)),
               "Element 1 of `state` is not an object from odebox_create_state")
  expect_error(odebox_create_model("growth", "B", list(r)), "`state` must be a list")
  expect_error(odebox_create_model("wheat-model", list(st), list(r)), "not a valid Stan identifier")
  expect_error(odebox_create_model("sigma", list(st), list(r)), "reserved")

  expect_error(odebox_create_model("B", list(st), list(r)),
               "'B' \\(the model, a state\\)")
  expect_error(odebox_create_model("m", list(st, st), list(r)), "'B' \\(a state, a state\\)")
  expect_error(odebox_create_model("m", list(st), list(r, odebox_create_parameter("B", "x", "-", "normal(0, 1)"))),
               "'B' \\(a state, a parameter\\)")
  expect_error(odebox_create_model("m", list(st), list(r), forcing = list(odebox_create_forcing("r"))),
               "'r' \\(a parameter, a forcing variable\\)")
  expect_error(odebox_create_model("m", list(st), list(r), functions = list(r = function(x) x)),
               "'r' \\(a parameter, a helper function\\)")
})
