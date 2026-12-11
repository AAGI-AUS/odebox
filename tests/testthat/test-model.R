test_that("constructors return classed objects", {
  m <- lv_model()
  expect_s3_class(m, "odebox_model")
  expect_s3_class(m$states[[1]], "odebox_state")
  expect_s3_class(m$parameters[[1]], "odebox_parameter")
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

test_that("initial is a known value or a prior, and its bounds are checked", {
  known <- odebox_create_state("TT", "Thermal time", "Cd", ~ 15, initial = 0)
  expect_true(known$initial_fixed)
  expect_equal(known$initial, 0)
  est <- odebox_create_state("W", "Weight", "g", ~ r * W, initial = "normal(0.01, 0.01)")
  expect_false(est$initial_fixed)
  expect_equal(est$initial_constraints, "")

  expect_error(odebox_create_state("W", "Weight", "g", ~ r * W), "needs `initial`")
  for (bad in list(c(1, 2), NA_real_, Inf, "", TRUE)) {
    expect_error(odebox_create_state("W", "Weight", "g", ~ r * W, initial = bad),
                 "single number")
  }
  expect_error(odebox_create_state("TT", "TT", "Cd", ~ 15, initial = 0,
                                   initial_constraints = "<lower=0>"), "not to a known value")
  for (bad in list("lower=0", "<lower=a>", "<offset=1>", "<lower=2, upper=1>", c("<lower=0>", ""))) {
    expect_error(odebox_create_state("W", "W", "g", ~ r * W, initial = "normal(1, 1)",
                                     initial_constraints = bad), "initial_constraints must be")
  }
})

test_that("a name may not clash with z0_<state> or sigma_<state>", {
  st <- odebox_create_state("W", "Weight", "g", ~ z0_W * W, initial = "normal(1, 1)")
  expect_error(
    odebox_create_model("m", list(st), list(odebox_create_parameter("z0_W", "Rate", "-", "normal(0, 1)"))),
    "'z0_W' is the name of the initial state of W"
  )
  expect_error(
    odebox_create_model("m", list(st), list(odebox_create_parameter("sigma_W", "Rate", "-", "normal(0, 1)"))),
    "'sigma_W' is the name of the measurement error of W"
  )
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
    states = list(odebox_create_state("x", "x", "-", ~ round(x) - fmod(x, k) - k * x, initial = 1)),
    parameters = list(odebox_create_parameter("k", "k", "-", "normal(0, 1)"))
  )
  code <- odebox_render_odefun(m)
  expect_true(any(grepl("dzdt[1] = round(x) - fmod(x, k) - k * x;", code, fixed = TRUE)))
})

test_that("circular and self references are reported", {
  states <- list(
    odebox_create_state("a", "a", "-", ~ d(b), initial = 1),
    odebox_create_state("b", "b", "-", ~ d(a), initial = 1)
  )
  p <- list(odebox_create_parameter("k", "k", "-", "normal(0, 1)"))
  expect_error(odebox_render_odefun(odebox_create_model("m", states, p)), "Circular dependency")

  self <- list(odebox_create_state("a", "a", "-", ~ k * d(a), initial = 1))
  expect_error(odebox_render_odefun(odebox_create_model("m", self, p)), "Circular dependency")
})

test_that("d() of an unknown state is reported", {
  states <- list(odebox_create_state("a", "a", "-", ~ d(nope), initial = 1))
  p <- list(odebox_create_parameter("k", "k", "-", "normal(0, 1)"))
  expect_error(odebox_render_odefun(odebox_create_model("m", states, p)), "'nope'.*does not exist")
})

test_that("bounds left out follow from the prior", {
  bounds <- function(prior) odebox_create_parameter("m", "m", "-", prior)$constraints
  expect_equal(bounds("lognormal(0, 1)"), "<lower=0>")
  expect_equal(bounds("gamma(2, 1)"), "<lower=0>")
  expect_equal(bounds(" exponential(1)"), "<lower=0>")
  expect_equal(bounds("beta(2, 2)"), "<lower=0, upper=1>")
  expect_equal(bounds("uniform(20, 60)"), "<lower=20, upper=60>")
  expect_equal(bounds("uniform(-0.5, 1.5)"), "<lower=-0.5, upper=1.5>")
  expect_equal(bounds("normal(0, 1)"), "")
  expect_equal(bounds("student_t(3, 0, 1)"), "")
  expect_equal(bounds("uniform(a, b)"), "")

  init_bounds <- function(prior) {
    odebox_create_state("W", "W", "g", ~ r * W, initial = prior)$initial_constraints
  }
  expect_equal(init_bounds("lognormal(log(5), 1)"), "<lower=0>")
  expect_equal(init_bounds("normal(5, 1)"), "")
})

test_that("bounds given are kept, and must stay within the values the prior allows", {
  given <- function(prior, constraints) {
    odebox_create_parameter("m", "m", "-", prior, constraints)$constraints
  }
  expect_equal(given("normal(1, 1)", "<lower=0>"), "<lower=0>")
  expect_equal(given("lognormal(0, 1)", "<lower=0, upper=100>"), "<lower=0, upper=100>")
  expect_equal(given("uniform(20, 60)", "<lower=20.0,upper=60>"), "<lower=20.0,upper=60>")
  expect_equal(given("uniform(20, 60)", "<lower=30, upper=50>"), "<lower=30, upper=50>")
  expect_error(given("uniform(20, 60)", "<lower=20>"), "within <lower=20, upper=60>")
  expect_error(given("uniform(20, 60)", "<lower=0, upper=60>"), "Parameter 'm'")
  expect_error(given("lognormal(0, 1)", "<lower=-1>"), "within <lower=0>")
  expect_error(given("beta(2, 2)", "<lower=0>"), "within <lower=0, upper=1>")
  expect_error(odebox_create_state("W", "W", "g", ~ r * W, initial = "gamma(2, 1)",
                                   initial_constraints = "<lower=-1>"), "State 'W'")
})

test_that("the model checks its components and that every name is distinct", {
  st <- odebox_create_state("B", "Biomass", "g/m2", ~ r * B, initial = "normal(0.1, 0.1)")
  r <- odebox_create_parameter("r", "Rate", "1/day", "normal(0.1, 0.05)")

  m <- odebox_create_model("growth", st, list(r))
  expect_length(m$states, 1)

  expect_error(odebox_create_model("growth", list(r), list(r)),
               "Element 1 of `states` is not an object from odebox_create_state")
  expect_error(odebox_create_model("growth", "B", list(r)), "`states` must be a list")
  expect_error(odebox_create_model("wheat-model", list(st), list(r)), "not a valid Stan identifier")
  expect_error(odebox_create_model("theta", list(st), list(r)), "reserved")

  expect_error(odebox_create_model("B", list(st), list(r)),
               "'B' \\(the model, a state\\)")
  expect_error(odebox_create_model("m", list(st, st), list(r)), "'B' \\(a state, a state\\)")
  expect_error(odebox_create_model("m", list(st), list(r, odebox_create_parameter("B", "x", "-", "normal(0, 1)"))),
               "'B' \\(a state, a parameter\\)")
  expect_error(odebox_create_model("m", list(st), list(r), forcing = list(odebox_create_forcing("r"))),
               "'r' \\(a parameter, a forcing variable\\)")
  expect_error(odebox_create_model("m", list(st), list(r), functions = list(odebox_create_function("r", "r", "-", "x", ~ x))),
               "'r' \\(a parameter, a helper function\\)")
})

test_that("the model keeps its states and parameters under those names", {
  m <- lv_model()
  expect_named(m, c("name", "states", "parameters", "forcing", "functions"))
  expect_error(odebox_create_model("m", states = list(), parameters = list(1)), "Element 1 of `parameters`")
})
