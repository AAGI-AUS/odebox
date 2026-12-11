# Helper functions: translation from R to Stan, names, order and deSolve export

test_that("a one-line R function becomes a Stan function returning real", {
  green <- function(t, t_sen) inv_logit(-(t - t_sen) / 7)
  expect_equal(odebox_function_stan(green), c(
    "real green(real t, real t_sen) {",
    "  return inv_logit(-(t - t_sen) / 7.0);",
    "}"
  ))
})

test_that("local variables, if/else chains and explicit return are translated", {
  response <- function(T, Tb, To, Tm) {
    if (T <= Tb || T >= Tm) {
      0
    } else if (T < To) {
      (T - Tb) / (To - Tb)
    } else {
      r <- (Tm - T) / (Tm - To)
      r^2
    }
  }
  expect_equal(odebox_function_stan(response), c(
    "real response(real T, real Tb, real To, real Tm) {",
    "  if (T <= Tb || T >= Tm) {",
    "    return 0.0;",
    "  } else if (T < To) {",
    "    return (T - Tb) / (To - Tb);",
    "  } else {",
    "    real r = (Tm - T) / (Tm - To);",
    "    return r ^ 2.0;",
    "  }",
    "}"
  ))

  f <- function(x) {
    y <- if (!x > 1 & x %% 2 == 0) 1 / 2 else -x
    y <- y + pi
    return(y)
  }
  expect_equal(odebox_function_stan(f), c(
    "real f(real x) {",
    "  real y = (!(x > 1.0) && fmod(x, 2.0) == 0.0 ? 1.0 / 2.0 : -x);",
    "  y = y + pi();",
    "  return y;",
    "}"
  ))
})

test_that("R names, literals and types map to Stan", {
  f <- function(x, n) ceiling(x) + gamma(x) + 1e-4 + 2L + TRUE + Inf + n
  out <- odebox_function_stan(odebox_create_function(f, types = c(n = "int"), returns = "real",
                                                     definition = "Mapping check"), name = "f")
  expect_equal(out, c(
    "// Mapping check",
    "real f(real x, int n) {",
    "  return ceil(x) + tgamma(x) + 1e-04 + 2 + 1 + positive_infinity() + n;",
    "}"
  ))
})

test_that("untranslatable R code gives an error that says what to do", {
  tr <- function(f) odebox_function_stan(f, name = "f")
  expect_error(tr(function(x) ifelse(x > 0, x, 0)), "use `if \\(cond\\) a else b`")
  expect_error(tr(function(x) pmax(x, 0)), "fmax")
  expect_error(tr(function(x) x * k), "add `k` as an argument")
  expect_error(tr(function(x, y = 1) x), "default values")
  expect_error(tr(function(...) 1), "`...`")
  expect_error(tr(function(x) { x <- 2; x }), "argument `x` cannot be changed")
  expect_error(tr(function(x) if (x > 0) 1), "needs an `else`")
  expect_error(tr(function(x) { y <- 1 }), "last statement is an assignment")
  expect_error(tr(function(x) { print(x); x }), "only assignments")
  expect_error(tr(function(x) x[1]), "`\\[` is not translated")
  expect_error(tr(function(x) sum(x)), "single numbers")
  expect_error(tr(function(x) log(x, 2)), "one argument")
  expect_error(tr(function(x) round(x, digits = 2)), "named arguments")
  expect_error(tr(function(x) x %/% 2), "floor")
  expect_error(tr(function(x) T), "TRUE or FALSE")
  expect_error(odebox_create_function(sum), "must be an R function")
  expect_error(odebox_create_function(function(x) x, types = c(y = "int")), "does not have: y")
})

test_that("helpers are named by the list and ordered so callees come first", {
  m <- odebox_create_model(
    "growth",
    states = list(odebox_create_state("B", "Biomass", "g/m2", ~ r * lai(B, t, t_sen),
                                     initial = "normal(1, 1)")),
    parameters = list(odebox_create_parameter("r", "Rate", "1/day", "normal(0.1, 0.05)", "<lower=0>"),
                 odebox_create_parameter("t_sen", "Senescence", "day", "normal(60, 5)", "<lower=0>")),
    functions = list(
      lai = function(B, t, t_sen) 0.008 * B * green(t, t_sen),
      green = function(t, t_sen) inv_logit(-(t - t_sen) / 7),
      step_up = odebox_create_function(signature = "real step_up(real x)",
                                       body = "return x > 0 ? 1.0 : 0.0;")
    )
  )
  expect_equal(names(m$functions), c("green", "step_up", "lai"))
  code <- odebox_render_custom_functions(m)
  expect_lt(grep("real green(", code, fixed = TRUE), grep("real lai(", code, fixed = TRUE))
  expect_true("    return x > 0 ? 1.0 : 0.0;" %in% code)
})

test_that("names come from the list or the Stan signature, and must be consistent", {
  sig <- odebox_create_function(signature = "real st(real x)", body = "return x;")
  expect_equal(sig$name, "st")
  m <- odebox_create_model("a", list(), list(), functions = list(sig))
  expect_equal(names(m$functions), "st")

  expect_error(odebox_create_model("a", list(), list(), functions = list(function(x) x)),
               "has no name")
  expect_error(odebox_create_model("a", list(), list(), functions = list(other = sig)),
               "different name")
  expect_error(odebox_create_model("a", list(), list(), functions = list(t = function(x) x)),
               "reserved")
  expect_error(odebox_create_model("a", list(), list(),
                                   functions = list(a = function(x) b(x), b = function(x) a(x))),
               "cycle")
  expect_error(odebox_create_model("a", list(), list(),
                                   functions = list(a = function(x) x, a = function(y) y)),
               "more than once")
  expect_error(odebox_create_model("a", list(), list(), functions = function(x) x),
               "named list")
  expect_error(odebox_create_function(signature = "st(x)", body = "return x;"),
               "Cannot read the function name")
  expect_error(odebox_create_function(function(x) x, signature = "real f(real x)", body = "x;"),
               "not both")
})

test_that("deSolve uses helpers written in R as they are, and needs R versions of Stan ones", {
  skip_if_not_installed("deSolve")
  m <- odebox_create_model(
    "decay",
    states = list(odebox_create_state("x", "x", "-", ~ -k * x * boost(x), initial = 2)),
    parameters = list(odebox_create_parameter("k", "Rate", "1/time", "normal(1, 1)")),
    functions = list(boost = function(x) 1 + inv_logit(x) * half(x), half = function(x) 0.5)
  )
  f <- odebox_render_desolve(m)
  rate <- f(0, c(x = 2), c(k = 0.3))[[1]]
  expect_equal(unname(rate), -0.3 * 2 * (1 + stats::plogis(2) * 0.5))

  m2 <- odebox_create_model(
    "decay",
    states = list(odebox_create_state("x", "x", "-", ~ -k * x * half(x), initial = 2)),
    parameters = list(odebox_create_parameter("k", "Rate", "1/time", "normal(1, 1)")),
    functions = list(odebox_create_function(signature = "real half(real x)", body = "return 0.5;"))
  )
  expect_error(odebox_render_desolve(m2), "written in Stan through `functions`: half")
  f2 <- odebox_render_desolve(m2, functions = list(half = function(x) 0.5))
  expect_equal(unname(f2(0, c(x = 2), c(k = 0.3))[[1]]), -0.3)
})
