# Helper functions: declaration, translation from R to Stan, order and deSolve export

fn <- function(name, arguments, equation, ...) {
  odebox_create_function(name, paste("Function", name), "-", arguments, equation, ...)
}
# Stan code of a helper, without the comment line
stan_of <- function(f) odebox_function_lines(f)[-1]

test_that("a one-line equation becomes a Stan function returning real", {
  green <- odebox_create_function("green", "Green fraction of the canopy", "-",
                                  c("t", "t_sen"), ~ inv_logit(-(t - t_sen) / 7))
  expect_s3_class(green, "odebox_function")
  expect_equal(odebox_function_lines(green), c(
    "// Green fraction of the canopy",
    "real green(real t, real t_sen) {",
    "  return inv_logit(-(t - t_sen) / 7.0);",
    "}"
  ))
  expect_output(print(green), "Helper function 'green': Green fraction of the canopy \\(-\\)")
  expect_output(print(green), "green\\(t, t_sen\\) = inv_logit")
  expect_output(print(green), "real green\\(real t, real t_sen\\) \\{")
})

test_that("local variables, if/else chains and explicit return are translated", {
  response <- fn("response", c("T", "Tb", "To", "Tm"), ~ {
    if (T <= Tb || T >= Tm) {
      0
    } else if (T < To) {
      (T - Tb) / (To - Tb)
    } else {
      r <- (Tm - T) / (Tm - To)
      r^2
    }
  })
  expect_equal(stan_of(response), c(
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

  f <- fn("f", "x", ~ {
    y <- if (!x > 1 & x %% 2 == 0) 1 / 2 else -x
    y <- y + pi
    return(y)
  })
  expect_equal(stan_of(f), c(
    "real f(real x) {",
    "  real y = (!(x > 1.0) && fmod(x, 2.0) == 0.0 ? 1.0 / 2.0 : -x);",
    "  y = y + pi();",
    "  return y;",
    "}"
  ))
})

test_that("R names, literals and types map to Stan", {
  f <- fn("f", c("x", "n"), ~ ceiling(x) + gamma(x) + 1e-4 + 2L + TRUE + Inf + n,
          types = c(n = "int"))
  expect_equal(stan_of(f), c(
    "real f(real x, int n) {",
    "  return ceil(x) + tgamma(x) + 1e-04 + 2 + 1 + positive_infinity() + n;",
    "}"
  ))
  expect_equal(stan_of(fn("one", character(0), ~ 1)), c("real one() {", "  return 1.0;", "}"))
})

test_that("untranslatable R code gives an error that says what to do", {
  tr <- function(equation, arguments = "x") fn("f", arguments, equation)
  expect_error(tr(~ ifelse(x > 0, x, 0)), "use `if \\(cond\\) a else b`")
  expect_error(tr(~ pmax(x, 0)), "fmax")
  expect_error(tr(~ x * k), "add `k` as an argument")
  expect_error(tr(~ { x <- 2; x }), "argument `x` cannot be changed")
  expect_error(tr(~ if (x > 0) 1), "needs an `else`")
  expect_error(tr(~ { y <- 1 }), "last statement is an assignment")
  expect_error(tr(~ { print(x); x }), "only assignments")
  expect_error(tr(~ x[1]), "`\\[` is not translated")
  expect_error(tr(~ sum(x)), "single numbers")
  expect_error(tr(~ log(x, 2)), "one argument")
  expect_error(tr(~ round(x, digits = 2)), "named arguments")
  expect_error(tr(~ x %/% 2), "floor")
  expect_error(tr(~ T), "TRUE or FALSE")
})

test_that("the declaration is checked", {
  expect_error(fn("t", "x", ~ x), "reserved")
  expect_error(fn("f", "x", x ~ x), "one-sided formula")
  expect_error(fn("f", "x", function(x) x), "one-sided formula")
  expect_error(fn("f", c("x", "x"), ~ x), "more than once: x")
  expect_error(fn("f", 1, ~ x), "character vector of argument names")
  expect_error(fn("f", "x", NULL), "needs `equation`")
  expect_error(fn("f", "x", ~ x, types = c(y = "int")), "does not have: y")
  expect_error(fn("f", "x", ~ x, stan = 1), "`stan` must be")
  expect_error(odebox_create_function("f", c("a", "b"), "-", "x", ~ x), "`definition`")
})

test_that("a body written in Stan replaces the translation", {
  step_up <- fn("step_up", "x", ~ if (x > 0) 1 else 0, stan = "return x > 0 ? 1.0 : 0.0;")
  expect_equal(stan_of(step_up), c("real step_up(real x) {", "  return x > 0 ? 1.0 : 0.0;", "}"))
  expect_output(print(step_up), "written in Stan")
  stan_only <- fn("half", "x", NULL, stan = "return 0.5;")
  expect_null(stan_only$fun)
})

test_that("models take a list of helpers and order them so callees come first", {
  m <- odebox_create_model(
    "growth",
    states = list(odebox_create_state("B", "Biomass", "g/m2", ~ r * lai(B, t, t_sen),
                                     initial = "normal(1, 1)")),
    parameters = list(odebox_create_parameter("r", "Rate", "1/day", "normal(0.1, 0.05)", "<lower=0>"),
                 odebox_create_parameter("t_sen", "Senescence", "day", "normal(60, 5)", "<lower=0>")),
    functions = list(
      fn("lai", c("B", "t", "t_sen"), ~ 0.008 * B * green(t, t_sen)),
      fn("green", c("t", "t_sen"), ~ inv_logit(-(t - t_sen) / 7)),
      fn("step_up", "x", NULL, stan = "return x > 0 ? 1.0 : 0.0;")
    )
  )
  expect_equal(names(m$functions), c("green", "step_up", "lai"))
  code <- odebox_render_custom_functions(m)
  expect_lt(grep("real green(", code, fixed = TRUE), grep("real lai(", code, fixed = TRUE))
  expect_true("    return x > 0 ? 1.0 : 0.0;" %in% code)
  expect_true("  // Function lai" %in% code)

  # A single helper need not be wrapped in a list
  one <- odebox_create_model("a", list(), list(), functions = fn("g", "x", ~ x))
  expect_equal(names(one$functions), "g")

  expect_error(odebox_create_model("a", list(), list(), functions = list(function(x) x)),
               "Declare it with odebox_create_function")
  expect_error(odebox_create_model("a", list(), list(), functions = function(x) x),
               "must be a list")
  expect_error(odebox_create_model("a", list(), list(),
                                   functions = list(fn("a", "x", ~ b(x)), fn("b", "x", ~ a(x)))),
               "cycle")
  expect_error(odebox_create_model("a", list(), list(),
                                   functions = list(fn("a", "x", ~ x), fn("a", "y", ~ y))),
               "more than once")
})

test_that("deSolve runs the helpers' equations in R, and needs one for Stan-only helpers", {
  skip_if_not_installed("deSolve")
  m <- odebox_create_model(
    "decay",
    states = list(odebox_create_state("x", "x", "-", ~ -k * x * boost(x), initial = 2)),
    parameters = list(odebox_create_parameter("k", "Rate", "1/time", "normal(1, 1)")),
    functions = list(fn("boost", "x", ~ 1 + inv_logit(x) * half(x)),
                     fn("half", "x", ~ 0.5, stan = "return 0.5;"))
  )
  f <- odebox_render_desolve(m)
  rate <- f(0, c(x = 2), c(k = 0.3))[[1]]
  expect_equal(unname(rate), -0.3 * 2 * (1 + stats::plogis(2) * 0.5))

  m2 <- odebox_create_model(
    "decay",
    states = list(odebox_create_state("x", "x", "-", ~ -k * x * half(x), initial = 2)),
    parameters = list(odebox_create_parameter("k", "Rate", "1/time", "normal(1, 1)")),
    functions = list(fn("half", "x", NULL, stan = "return 0.5;"))
  )
  expect_error(odebox_render_desolve(m2), "need an `equation` in R for deSolve: half")
})
