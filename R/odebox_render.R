# odebox_render.R
#
# Stan code rendering functions for odebox package
# Uses modern Stan ODE solvers (ode_rk45, ode_bdf, etc.)
#
# Attribution:
#   Reading a Stan template from inst/ and filling placeholders with gsub()
#   follows the approach in odemodeling (R/utils-stancode.R),
#   https://github.com/jtimonen/odemodeling, Copyright (c) 2021, Juho Timonen,
#   BSD 3-Clause License (see inst/COPYRIGHTS).
#   odebox_render_desolve() follows csm_render_model() in csmbuilder
#   (formerly csmdeveloper), https://github.com/palderman/csmbuilder,
#   by Phillip D. Alderman and Pratishtha Poudel, GPL-3: the R function is
#   built as text with one d<state>_dt rate line per state, then parsed and
#   evaluated.

#' Render complete Stan model using odebox framework
#'
#' Generates the Stan program that [odebox_fit()] compiles and samples. Use it
#' to inspect or hand-edit the code; the matching data list comes from
#' [odebox_prepare_data()] with the same `solver`.
#'
#' @param model Model object created with odebox_create_model
#' @param solver Solver object created with odebox_ode_rk45(), odebox_ode_bdf(), etc.
#' @param data_block Optional custom data block (uses default if NULL)
#' @param likelihood Optional likelihood object from odebox_create_likelihood
#' @param include_predictions Character string specifying prediction type: "none", "fitted", or "full"
#' @export
odebox_render_stan <- function(model, solver = NULL, data_block = NULL,
                               likelihood = NULL, include_predictions = "fitted") {

  if (is.null(model)) {
    stop("model is required", call. = FALSE)
  }

  if (is.null(solver)) {
    stop("solver is required. Use odebox_ode_rk45(), odebox_ode_bdf(), odebox_ode_adams(), ",
         "odebox_ode_ckrk() or odebox_ode_euler()", call. = FALSE)
  }

  if (!include_predictions %in% c("none", "fitted", "full")) {
    stop("include_predictions must be one of: 'none', 'fitted', 'full'", call. = FALSE)
  }

  state_names <- vapply(model$state, function(s) s$name, character(1))
  if (!is.null(likelihood)) {
    odebox_check_likelihood_states(likelihood, state_names)
  }

  n_state <- length(model$state)

  if (is.null(data_block)) {
    data_block <- odebox_data_block(n_state, model = model, include_predictions = include_predictions,
                                    solver = solver)
  }

  stan_blocks <- c(
    odebox_functions_block(model, solver),
    "",
    data_block,
    "",
    odebox_parameters_block(model$parms, n_state, odebox_init_constraints(model, likelihood),
                            odebox_init_fixed(model, likelihood)),
    "",
    odebox_render_transformed_parameters(model, solver, include_predictions, likelihood),
    "",
    odebox_model_block(model$parms, n_state, likelihood, model, include_predictions),
    "",
    odebox_render_generated_quantities(n_state, likelihood, include_predictions, state_names)
  )

  stan_blocks
}

# Stan functions block: user functions, forcing interpolation, ODE function, Euler solver
odebox_functions_block <- function(model, solver) {
  c(
    "functions {",
    odebox_render_custom_functions(model),
    if (odebox_has_forcing(model)) odebox_interpolation_function(),
    odebox_render_odefun(model),
    if (solver$type == "ode_euler") c("", odebox_render_euler(model)),
    "}"
  )
}

# User-defined Stan helper functions, already translated and ordered by
# odebox_prepare_functions()
odebox_render_custom_functions <- function(model) {
  if (is.null(model$functions) || length(model$functions) == 0) {
    return(character(0))
  }
  out <- "  // User-defined helper functions"
  for (func in model$functions) {
    out <- c(out, "", paste0("  ", odebox_function_lines(func)))
  }
  c(out, "")
}

# Linear interpolation of forcing variables, held constant outside their range
odebox_interpolation_function <- function() {
  c(
    "  // Multi-variable linear interpolation function for forcing variables",
    "  real linear_interp_multi(real t, array[] real time_points, array[,] real values, int var_idx) {",
    "    int n = size(time_points);",
    "    if (t <= time_points[1]) return values[1, var_idx];",
    "    if (t >= time_points[n]) return values[n, var_idx];",
    "",
    "    // Find bracketing indices",
    "    int idx = 1;",
    "    while (idx < n && time_points[idx] < t) {",
    "      idx += 1;",
    "    }",
    "",
    "    // Linear interpolation",
    "    real alpha = (t - time_points[idx-1]) / (time_points[idx] - time_points[idx-1]);",
    "    return (1 - alpha) * values[idx-1, var_idx] + alpha * values[idx, var_idx];",
    "  }",
    ""
  )
}

# Fixed-step Euler solver from the Stan template, specialised for the model
odebox_render_euler <- function(model) {
  template_path <- system.file("stan_templates", "ode_euler_template.stan", package = "odebox")
  if (!file.exists(template_path)) {
    stop("Could not find ode_euler template file", call. = FALSE)
  }
  lines <- readLines(template_path, warn = FALSE)
  lines <- lines[grep("^array\\[\\] vector ode_euler", lines)[1]:length(lines)]

  if (odebox_has_forcing(model)) {
    sign <- ",\n    data array[] real forcing_times,\n    data array[,] real forcing_data"
    args <- ", forcing_times, forcing_data"
  } else {
    sign <- ""
    args <- ""
  }
  code <- paste(lines, collapse = "\n")
  code <- gsub("__ODE_FUNCTION_NAME__", model$name, code, fixed = TRUE)
  code <- gsub("__ODEFUN_SIGN__", sign, code, fixed = TRUE)
  code <- gsub("__ODEFUN_ARGS__", args, code, fixed = TRUE)
  lines <- strsplit(code, "\n", fixed = TRUE)[[1]]

  c("  // Fixed-step Euler solver", ifelse(lines == "", "", paste0("  ", lines)))
}

#' Stan call that solves the model's ODE at the given output times
#'
#' Solver settings are data (`dt`, or `rel_tol`, `abs_tol`, `max_num_steps`),
#' so changing them does not need recompilation.
#'
#' @param times Name of the Stan array of output times
#' @noRd
odebox_solver_call <- function(model, solver, times) {
  forcing_args <- if (odebox_has_forcing(model)) ", forcing_times, forcing_data" else ""

  if (solver$type == "ode_euler") {
    return(paste0("ode_euler(z_init, t0, ", times, ", dt, theta", forcing_args, ")"))
  }
  if (!solver$type %in% c("ode_rk45", "ode_bdf", "ode_adams", "ode_ckrk")) {
    stop("Unknown solver type: ", solver$type, call. = FALSE)
  }

  # Always pass tolerances explicitly: Stan's defaults differ between solvers
  paste0(solver$type, "_tol(", model$name, ", z_init, t0, ", times,
         ", rel_tol, abs_tol, max_num_steps, theta", forcing_args, ")")
}

#' Render transformed parameters block with modern solver
#'
#' @param model Model object
#' @param solver Solver object
#' @param include_predictions Character string specifying prediction type: "none", "fitted", or "full"
#' @noRd
odebox_render_transformed_parameters <- function(model, solver, include_predictions = "fitted",
                                                 likelihood = NULL) {
  init_lines <- if (is.null(likelihood)) character(0) else odebox_init_assembly(model, likelihood)
  n_state <- length(model$state)
  n_parms <- length(model$parms)

  parm_names <- vapply(model$parms, function(p) p$name, character(1))
  theta_construction <- paste0("  array[", n_parms, "] real theta = {",
                               paste(parm_names, collapse = ", "), "};")

  if (include_predictions == "full") {
    # Solve for the full period and extract the observation times
    return(c(
      "transformed parameters {",
      init_lines,
      theta_construction,
      "",
      "  // Solve ODE for FULL period",
      paste0("  array[N_full] vector[", n_state, "] sol = ",
             odebox_solver_call(model, solver, "ts_full"), ";"),
      "",
      "  // Extract solutions at observation times",
      paste0("  array[N, ", n_state, "] real z;"),
      "  for (i_time in 1:N) {",
      paste0("    for (i_state in 1:", n_state, ") {"),
      "      z[i_time, i_state] = sol[obs_idx[i_time]][i_state];",
      "    }",
      "  }",
      "}"
    ))
  }

  c(
    "transformed parameters {",
    init_lines,
    theta_construction,
    paste0("  array[N] vector[", n_state, "] sol = ", odebox_solver_call(model, solver, "ts"), ";"),
    paste0("  array[N, ", n_state, "] real z;"),
    "  for (i_time in 1:N) {",
    paste0("    for (i_state in 1:", n_state, ") {"),
    "      z[i_time, i_state] = sol[i_time][i_state];",
    "    }",
    "  }",
    "}"
  )
}

#' Render generated quantities block
#'
#' @param n_state Number of states
#' @param likelihood Likelihood object specifying distributions for each state
#' @param include_predictions Character string specifying prediction type: "none", "fitted", or "full"
#' @param state_names Model state names, in model order. Predictions for state
#'   `i` use the likelihood specified for `state_names[i]`.
#' @noRd
odebox_render_generated_quantities <- function(n_state, likelihood = NULL,
                                               include_predictions = "fitted",
                                               state_names = names(likelihood$states)) {

  if (include_predictions == "none") {
    return(c(
      "generated quantities {",
      "  // No posterior predictive samples requested",
      "}"
    ))
  }

  if (is.null(likelihood) || is.null(likelihood$states)) {
    stop("Likelihood object must be provided when include_predictions != 'none'. ",
         "No fallback behavior available.", call. = FALSE)
  }
  if (length(state_names) != n_state) {
    stop("state_names must have one name per state (", n_state, ")", call. = FALSE)
  }
  odebox_check_likelihood_states(likelihood, state_names)

  if (include_predictions == "full") {
    n_time <- "N_full"
    state_at <- function(k) paste0("sol[i_time][", k, "]")
  } else {
    n_time <- "N"
    state_at <- function(k) paste0("z[i_time, ", k, "]")
  }

  gq_lines <- c(
    "generated quantities {",
    paste0("  array[", n_state, "] real y_init_rep;"),
    paste0("  array[", n_time, ", ", n_state, "] real y_rep;",
           if (include_predictions == "full") "   // Predictions for full period")
  )

  for (k in seq_len(n_state)) {
    spec <- likelihood$states[[state_names[k]]]
    sigma <- paste0("sigma[", k, "]")
    init_rng <- odebox_rng_call(paste0("z_init[", k, "]"), spec$init_distribution,
                                spec$init_link, sigma)
    rng <- odebox_rng_call(state_at(k), spec$distribution, spec$link, sigma)

    gq_lines <- c(
      gq_lines,
      "",
      paste0("  // ", state_names[k]),
      paste0("  y_init_rep[", k, "] = ", init_rng, ";"),
      paste0("  for (i_time in 1:", n_time, ") {"),
      paste0("    y_rep[i_time, ", k, "] = ", rng, ";"),
      "  }"
    )
  }

  c(gq_lines, "}")
}

#' Render the Stan prediction program
#'
#' A program with the same parameters as the fitted model, run with
#' `$generate_quantities()` over the posterior draws. It solves the ODE at
#' `ts_pred` (with the forcing passed as data) and draws new observations.
#'
#' @noRd
odebox_render_predict <- function(model, solver, likelihood) {
  state_names <- vapply(model$state, function(s) s$name, character(1))
  odebox_check_likelihood_states(likelihood, state_names)
  n_state <- length(state_names)
  parm_names <- vapply(model$parms, function(p) p$name, character(1))

  gq <- c(
    "generated quantities {",
    paste0("  array[N_pred, ", n_state, "] real z_pred; // ODE solution"),
    paste0("  array[N_pred, ", n_state, "] real y_pred; // new observations"),
    paste0("  array[", n_state, "] real y0_pred; // new observations at t0"),
    "  {",
    paste0("    array[", length(parm_names), "] real theta = {", paste(parm_names, collapse = ", "), "};"),
    paste0("    array[N_pred] vector[", n_state, "] sol = ", odebox_solver_call(model, solver, "ts_pred"), ";"),
    "    for (i_time in 1:N_pred) {",
    paste0("      for (i_state in 1:", n_state, ") {"),
    "        z_pred[i_time, i_state] = sol[i_time][i_state];",
    "      }",
    "    }",
    "  }"
  )
  for (k in seq_len(n_state)) {
    spec <- likelihood$states[[state_names[k]]]
    sigma <- paste0("sigma[", k, "]")
    gq <- c(
      gq,
      "",
      paste0("  // ", state_names[k]),
      paste0("  y0_pred[", k, "] = ", odebox_rng_call(paste0("z_init[", k, "]"), spec$init_distribution,
                                                       spec$init_link, sigma), ";"),
      "  for (i_time in 1:N_pred) {",
      paste0("    y_pred[i_time, ", k, "] = ", odebox_rng_call(paste0("z_pred[i_time, ", k, "]"),
                                                              spec$distribution, spec$link, sigma), ";"),
      "  }"
    )
  }

  c(
    odebox_functions_block(model, solver),
    "",
    "data {",
    "  int<lower=1> N_pred; // number of prediction times",
    "  array[N_pred] real ts_pred; // prediction times",
    "  real t0; // time of the initial conditions",
    odebox_solver_data_decl(solver),
    odebox_forcing_data_decl(model),
    "}",
    "",
    odebox_parameters_block(model$parms, n_state, odebox_init_constraints(model, likelihood),
                            odebox_init_fixed(model, likelihood)),
    "",
    if (any(odebox_init_fixed(model, likelihood))) {
      c("transformed parameters {", odebox_init_assembly(model, likelihood), "}", "")
    },
    gq,
    "}"
  )
}

# Helper function for null coalescing
`%||%` <- function(a, b) if (is.null(a)) b else a

# R versions of Stan functions commonly used in rate equations, so equations
# written for Stan also run in deSolve
odebox_stan_r_functions <- list(
  fmax = pmax,
  fmin = pmin,
  fabs = abs,
  fdim = function(x, y) pmax(x - y, 0),
  fmod = function(x, y) x - y * trunc(x / y),
  pow = function(x, y) x^y,
  square = function(x) x^2,
  inv = function(x) 1 / x,
  inv_square = function(x) 1 / x^2,
  inv_sqrt = function(x) 1 / sqrt(x),
  logit = stats::qlogis,
  inv_logit = stats::plogis,
  Phi = stats::pnorm,
  inv_Phi = stats::qnorm,
  step = function(x) as.numeric(x >= 0),
  int_step = function(x) as.numeric(x > 0),
  ceil = ceiling,
  tgamma = gamma,
  log1m = function(x) log1p(-x),
  log1p_exp = function(x) log1p(exp(x)),
  log_inv_logit = function(x) stats::plogis(x, log.p = TRUE)
)

#' Render deSolve-compatible function from ODEBox model
#'
#' Returns a function `f(t, y, parms)` for [deSolve::ode()]. Rate equations
#' may use `d(state)` references and common Stan functions (`fmax`, `fmin`,
#' `square`, `inv_logit`, `step`, ...), which are mapped to R equivalents.
#'
#' @param model Model object from odebox_create_model
#' @param name Function name (if NULL, uses model name with _dydt suffix)
#' @param forcing_data Data frame with the independent variable and one column
#'   per forcing variable; required when the model has forcing variables.
#'   Values are interpolated linearly and held constant outside the data range,
#'   as in the Stan code.
#' @param indep_col Name of the independent variable column in `forcing_data`
#' @param functions Named list of R versions of helper functions written in
#'   Stan (with `signature` and `body` in [odebox_create_function()]). Helpers
#'   written in R are used as they are and need no entry here; an entry with
#'   the same name replaces them.
#' @export
odebox_render_desolve <- function(model, name = NULL, forcing_data = NULL, indep_col = "time",
                                  functions = list()) {
  if (is.null(name)) {
    name <- paste0(model$name, "_dydt")
  }

  state_names <- vapply(model$state, function(s) s$name, character(1))
  deps <- odebox_state_dependencies(model$state)

  helpers <- model$functions %||% list()
  stan_only <- names(helpers)[vapply(helpers, function(f) is.null(f$fun), logical(1))]
  missing_functions <- setdiff(stan_only, names(functions))
  if (length(missing_functions) > 0) {
    stop("Provide R versions of the helper functions written in Stan through `functions`: ",
         paste(missing_functions, collapse = ", "), call. = FALSE)
  }

  env <- new.env(parent = asNamespace("stats"))
  list2env(odebox_stan_r_functions, envir = env)
  # Helpers written in R run as they are, and see the Stan function names
  # and each other, as in the Stan program
  for (f in helpers) {
    if (!is.null(f$fun)) {
      fun <- f$fun
      environment(fun) <- env
      assign(f$name, fun, envir = env)
    }
  }
  list2env(functions, envir = env)

  forcing_lines <- character(0)
  if (odebox_has_forcing(model)) {
    forcing_names <- vapply(model$forcing, function(f) f$name, character(1))
    if (is.null(forcing_data)) {
      stop("The model has forcing variables (", paste(forcing_names, collapse = ", "),
           "): supply them through forcing_data", call. = FALSE)
    }
    missing_cols <- setdiff(c(indep_col, forcing_names), names(forcing_data))
    if (length(missing_cols) > 0) {
      stop("Columns not found in forcing_data: ", paste(missing_cols, collapse = ", "),
           call. = FALSE)
    }
    env$.forcing <- lapply(stats::setNames(forcing_names, forcing_names), function(f) {
      stats::approxfun(forcing_data[[indep_col]], forcing_data[[f]], rule = 2, ties = mean)
    })
    forcing_lines <- paste0("    ", forcing_names, " <- .forcing$", forcing_names, "(t)")
  }

  rate_name <- function(j) paste0("d", state_names[j], "_dt")
  derivs <- vapply(deps$order, function(idx) {
    eq <- odebox_substitute_derivatives(deps$equations[idx], deps$dependencies[[idx]],
                                        state_names, rate_name)
    paste0("    ", rate_name(idx), " <- ", eq)
  }, character(1))

  code_vec <- c(
    paste0(name, " <- function(t, y, parms) {"),
    "  with(as.list(parms), {",
    paste0("    ", state_names, " <- y[[", seq_along(state_names), "]]"),
    forcing_lines,
    "",
    derivs,
    "",
    paste0("    list(c(", paste0(rate_name(seq_along(state_names)), collapse = ", "), "))"),
    "  })",
    "}"
  )

  eval(parse(text = paste(code_vec, collapse = "\n")), envir = env)
}
