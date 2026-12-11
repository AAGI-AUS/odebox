# odebox_model.R
#
# Model building functions for odebox package
# Uses modern Stan ODE syntax with ode_rk45, ode_bdf, etc.
#
# Attribution:
#   The declarative model specification (odebox_create_state(),
#   odebox_create_parameter() and odebox_create_model(), each taking a name,
#   definition, units and, for states, a one-sided formula for the rate of
#   change) follows the design of csm_create_state(), csm_create_parameter()
#   and csm_create_model() in csmbuilder (formerly csmdeveloper),
#   https://github.com/palderman/csmbuilder, by Phillip D. Alderman and
#   Pratishtha Poudel, GPL-3.
#   The layout of the generated Stan ODE function (one `real <state> = z[i];`
#   declaration per state, annotated with its definition, followed by one rate
#   equation per state) follows csm_create_stan_dydt() in csmstan,
#   https://github.com/palderman/csmstan, by Phillip D. Alderman, BSD 3-Clause.
#   No code is copied from either package; the implementation is independent.

# Names used by the generated ODE function's arguments and locals
odebox_function_reserved <- c("t", "z", "theta", "dzdt", "forcing_times", "forcing_data")

# Names declared at the top level of the generated Stan program
odebox_program_reserved <- c(
  "N", "ts", "t0", "y", "y_init", "y_init_obs", "N_y", "y_idx", "N_full", "ts_full", "obs_idx", "N_forcing",
  "N_forcing_vars", "forcing_times", "forcing_data", "z_init", "sigma", "theta",
  "sol", "z", "y_rep", "y_init_rep", "i_time", "i_state",
  "rel_tol", "abs_tol", "max_num_steps", "dt",
  "N_pred", "ts_pred", "z_pred", "y_pred", "y0_pred"
)

#' Check that a name is a valid, non-clashing Stan identifier
#' @noRd
odebox_check_name <- function(name, what, reserved = odebox_function_reserved) {
  if (!is.character(name) || length(name) != 1 || is.na(name) ||
      !grepl("^[A-Za-z][A-Za-z0-9_]*$", name) || grepl("__$", name)) {
    stop(what, " name '", paste(name, collapse = " "), "' is not a valid Stan identifier: ",
         "use letters, digits and underscores, starting with a letter.", call. = FALSE)
  }
  if (name %in% reserved) {
    stop(what, " name '", name, "' is reserved by the generated Stan code. ",
         "Reserved names: ", paste(reserved, collapse = ", "), ".", call. = FALSE)
  }
  invisible(name)
}

#' Create an odebox ODE state variable
#'
#' @param name Name of the state variable (a valid Stan identifier)
#' @param definition Description of the state variable
#' @param units Units of the state variable
#' @param equation One-sided formula for the rate of change, e.g. `~ r * x`.
#'   Use `d(other_state)` to refer to the rate of change of another state.
#' @param initial The state at the start time `t0` of [odebox_fit()]. A number
#'   when it is known, e.g. `initial = 0` for thermal time at emergence: the
#'   solution then starts exactly there, and it needs no prior. A Stan prior
#'   string when it is estimated, e.g. `initial = "normal(0.01, 0.01)"`: it is
#'   then a parameter (`z_init` in summaries) with that prior, informed by the
#'   later observations and, if given, by a value measured at `t0`.
#' @param initial_constraints Bounds of an estimated initial state, written like
#'   a parameter's constraints, e.g. `"<lower=0>"`, or `""` for a state that can
#'   be negative. By default it is positive, or between 0 and 1 when the
#'   likelihood uses a logit or probit link for the state. With a lower bound, a
#'   prior such as `"normal(0.01, 0.01)"` is cut at it.
#' @export
odebox_create_state <- function(name, definition, units, equation, initial,
                                initial_constraints = NULL) {
  odebox_check_name(name, "State")
  if (!inherits(equation, "formula") || length(equation) != 2) {
    stop("equation for state '", name, "' must be a one-sided formula, e.g. ~ r * ", name,
         call. = FALSE)
  }
  if (missing(initial)) {
    stop("State '", name, "' needs `initial`, its value at t0: a number when it is known ",
         "(e.g. initial = 0), or a prior when it is estimated (e.g. initial = ",
         "\"normal(0.01, 0.01)\").", call. = FALSE)
  }
  if (is.numeric(initial) && length(initial) == 1 && is.finite(initial)) {
    if (!is.null(initial_constraints)) {
      stop("State '", name, "': initial_constraints apply to an estimated initial state, ",
           "not to a known value (initial = ", initial, ").", call. = FALSE)
    }
    fixed <- TRUE
  } else if (is.character(initial) && length(initial) == 1 && !is.na(initial) &&
             nzchar(trimws(initial))) {
    fixed <- FALSE
    if (!is.null(initial_constraints)) odebox_parse_init_constraints(initial_constraints, name)
  } else {
    stop("State '", name, "': `initial` must be a single number (a known value) or a Stan ",
         "prior string (an estimated one).", call. = FALSE)
  }
  structure(list(
    name = name,
    definition = definition,
    units = units,
    equation = equation,
    initial = initial,
    initial_fixed = fixed,
    initial_constraints = initial_constraints
  ), class = "odebox_state")
}

#' Create an odebox ODE parameter with prior
#'
#' @param name Name of the parameter (a valid Stan identifier)
#' @param definition Description of the parameter
#' @param units Units of the parameter
#' @param prior Stan prior string (e.g., "normal(0,1)")
#' @param constraints Stan constraints (e.g., "<lower=0>")
#' @export
odebox_create_parameter <- function(name, definition, units, prior, constraints = "") {
  odebox_check_name(name, "Parameter",
                    reserved = union(odebox_function_reserved, odebox_program_reserved))
  odebox_check_uniform_bounds(name, prior, constraints)
  structure(list(
    name = name,
    definition = definition,
    units = units,
    prior = prior,
    constraints = constraints
  ), class = "odebox_parameter")
}

# A uniform(a, b) prior needs matching <lower=a, upper=b> constraints: without
# them the sampler proposes values with zero prior density, which are rejected
odebox_check_uniform_bounds <- function(name, prior, constraints) {
  m <- regmatches(prior, regexec("^\\s*uniform\\(\\s*([^,]+?)\\s*,\\s*([^)]+?)\\s*\\)\\s*$", prior))[[1]]
  if (length(m) == 0) {
    return(invisible())
  }
  bound <- function(which) {
    b <- regmatches(constraints, regexec(paste0(which, "\\s*=\\s*([^,>]+)"), constraints))[[1]]
    if (length(b) == 0) NA_character_ else trimws(b[2])
  }
  as_num <- function(x) suppressWarnings(as.numeric(x))
  lower <- bound("lower")
  upper <- bound("upper")
  if (is.na(lower) || is.na(upper) || !isTRUE(as_num(lower) == as_num(m[2])) ||
      !isTRUE(as_num(upper) == as_num(m[3]))) {
    warning("Parameter '", name, "' has prior ", prior, " but constraints '", constraints,
            "'. Use constraints = \"<lower=", m[2], ", upper=", m[3], ">\" so the sampler ",
            "stays where the prior density is positive.", call. = FALSE)
  }
  invisible()
}

#' Create an odebox ODE model object
#'
#' Every name in the model (the model's own, states, parameters, forcing
#' variables and helper functions) must be distinct.
#'
#' @param name Name of the model, used as the name of the ODE function in the
#'   Stan code (a valid Stan identifier)
#' @param state List of state variables (from [odebox_create_state()]), in the
#'   order of the state vector
#' @param parms List of parameters (from [odebox_create_parameter()])
#' @param forcing Optional list of forcing variables (from
#'   [odebox_create_forcing()])
#' @param functions Optional named list of helper functions that rate
#'   equations can call: R functions, translated to Stan, or objects from
#'   [odebox_create_function()]. The list names are the function names, e.g.
#'   `list(lai = function(B, sla) sla * B)`. See [odebox_create_function()]
#'   for what R code can be translated.
#' @export
odebox_create_model <- function(name, state, parms, forcing = NULL, functions = NULL) {
  odebox_check_name(name, "Model", reserved = union(odebox_function_reserved, odebox_program_reserved))
  state <- odebox_check_components(state, "state", "odebox_state", "odebox_create_state")
  parms <- odebox_check_components(parms, "parms", "odebox_parameter", "odebox_create_parameter")
  forcing <- odebox_check_components(forcing, "forcing", "odebox_forcing", "odebox_create_forcing")
  functions <- odebox_prepare_functions(functions)

  # One namespace in the Stan code: every name must be distinct
  all_names <- c(
    stats::setNames(name, "the model"),
    stats::setNames(vapply(state, function(x) x$name, character(1)), rep("a state", length(state))),
    stats::setNames(vapply(parms, function(x) x$name, character(1)), rep("a parameter", length(parms))),
    stats::setNames(vapply(forcing %||% list(), function(x) x$name, character(1)),
                    rep("a forcing variable", length(forcing))),
    stats::setNames(names(functions) %||% character(0), rep("a helper function", length(functions)))
  )
  dup <- unique(all_names[duplicated(all_names)])
  if (length(dup) > 0) {
    uses <- vapply(dup, function(nm) {
      paste0("'", nm, "' (", paste(names(all_names)[all_names == nm], collapse = ", "), ")")
    }, character(1))
    stop("Names in a model must be distinct; used more than once: ", paste(uses, collapse = "; "),
         ".", call. = FALSE)
  }

  structure(list(
    name = name,
    state = state,
    parms = parms,
    forcing = forcing,
    functions = functions
  ), class = "odebox_model")
}

# Check that a model component is a list of objects of one class; a single
# object is wrapped in a list
odebox_check_components <- function(x, arg, class, constructor) {
  if (is.null(x)) return(NULL)
  if (inherits(x, class)) return(list(x))
  if (!is.list(x) || inherits(x, c("odebox_state", "odebox_parameter", "odebox_forcing"))) {
    stop("`", arg, "` must be a list of objects from ", constructor, "().", call. = FALSE)
  }
  for (i in seq_along(x)) {
    if (!inherits(x[[i]], class)) {
      stop("Element ", i, " of `", arg, "` is not an object from ", constructor, "().",
           call. = FALSE)
    }
  }
  unname(x)
}

# Regular expression for d(<name>) that does not match inside other names,
# so round(x) and fmod(x, y) are not read as derivative references
odebox_derivative_regex <- function(name = "[^()]*") {
  paste0("(?<![A-Za-z0-9_.])d\\(\\s*(", name, ")\\s*\\)")
}

#' Analyse d(state) references between the rate equations
#'
#' Finds which states' rates each equation uses, checks the references and
#' the absence of cycles, and orders the equations so that every rate is
#' computed before it is used.
#'
#' @param state List of state objects
#' @return A list with `equations` (deparsed right-hand sides), `dependencies`
#'   (indices of the states whose rates each equation uses) and `order`
#'   (calculation order)
#' @noRd
odebox_state_dependencies <- function(state) {
  state_names <- vapply(state, function(s) s$name, character(1))
  equations <- vapply(state, function(s) paste(deparse(s$equation[[2]], width.cutoff = 500L),
                                               collapse = " "), character(1))

  odebox_validate_dependencies(equations, state_names)

  dependencies <- lapply(equations, function(eq) {
    which(vapply(state_names, function(nm) grepl(odebox_derivative_regex(nm), eq, perl = TRUE),
                 logical(1)))
  })

  odebox_detect_circular_dependencies(dependencies, state_names)

  list(
    equations = equations,
    dependencies = dependencies,
    order = odebox_topological_sort(dependencies)
  )
}

# Replace d(<state>) in an equation using `replacement(index)`
odebox_substitute_derivatives <- function(eq, deps, state_names, replacement) {
  for (j in deps) {
    eq <- gsub(odebox_derivative_regex(state_names[j]), replacement(j), eq, perl = TRUE)
  }
  eq
}

#' Generate ODE equations with proper dependency handling
#'
#' Generates the Stan rate equations, ordered so that a state's rate is computed
#' before any equation that uses it through `d(state_name)`.
#'
#' @param state List of state objects
#' @param state_names Character vector of state variable names
#' @return Character vector of Stan code lines for ODE equations
#' @noRd
odebox_generate_ode_equations <- function(state, state_names) {
  deps <- odebox_state_dependencies(state)

  code_lines <- paste0("    vector[", length(state_names), "] dzdt;")
  for (idx in deps$order) {
    eq <- odebox_substitute_derivatives(deps$equations[idx], deps$dependencies[[idx]],
                                        state_names, function(j) paste0("dzdt[", j, "]"))
    code_lines <- c(code_lines, paste0("    dzdt[", idx, "] = ", eq, ";"))
  }
  code_lines
}

#' Validate that all referenced dependencies exist
#'
#' @param equations Character vector of deparsed equations
#' @param state_names Character vector of state variable names
#' @noRd
odebox_validate_dependencies <- function(equations, state_names) {
  for (i in seq_along(equations)) {
    eq <- equations[i]
    refs <- regmatches(eq, gregexpr(odebox_derivative_regex(), eq, perl = TRUE))[[1]]
    referenced <- trimws(sub(odebox_derivative_regex(), "\\1", refs, perl = TRUE))

    for (k in seq_along(referenced)) {
      if (!referenced[k] %in% state_names) {
        stop("Error in equation for state '", state_names[i], "': ",
             "Referenced state '", referenced[k], "' in '", refs[k], "' does not exist. ",
             "Available states: ", paste(state_names, collapse = ", "), call. = FALSE)
      }
    }
  }
}

#' Detect circular dependencies in the dependency graph
#'
#' @param dependencies List of dependency indices for each equation
#' @param state_names Character vector of state variable names
#' @noRd
odebox_detect_circular_dependencies <- function(dependencies, state_names) {
  n <- length(dependencies)

  # DFS-based cycle detection using colors
  # 0 = white (unvisited), 1 = gray (visiting), 2 = black (visited)
  color <- rep(0, n)

  dfs_visit <- function(u, path) {
    if (color[u] == 1) {  # Back edge found - cycle detected
      cycle_path <- path[which(path == u)[1]:length(path)]
      stop("Circular dependency detected: ",
           paste(state_names[cycle_path], collapse = " -> "), " -> ", state_names[u], "\n",
           "State variables cannot have circular dependencies through d() references.",
           call. = FALSE)
    }

    if (color[u] == 0) {
      color[u] <<- 1

      for (v in dependencies[[u]]) {
        dfs_visit(v, c(path, u))
      }

      color[u] <<- 2
    }
  }

  for (i in seq_len(n)) {
    if (color[i] == 0) {
      dfs_visit(i, integer(0))
    }
  }
}

#' Perform topological sort on dependency graph
#'
#' @param dependencies List of dependency indices for each equation
#' @return Integer vector with calculation order (indices)
#' @noRd
odebox_topological_sort <- function(dependencies) {
  n <- length(dependencies)

  # Number of rates each equation waits for
  in_degree <- lengths(dependencies)

  queue <- which(in_degree == 0)
  result <- integer(0)

  while (length(queue) > 0) {
    current <- queue[1]
    queue <- queue[-1]
    result <- c(result, current)

    for (i in seq_len(n)) {
      if (current %in% dependencies[[i]]) {
        in_degree[i] <- in_degree[i] - 1
        if (in_degree[i] == 0) {
          queue <- c(queue, i)
        }
      }
    }
  }

  if (length(result) != n) {
    stop("Topological sort failed - circular dependency detected", call. = FALSE)
  }

  result
}

#' Render Stan ODE function block for the model (modern syntax)
#'
#' @param model Model object from odebox_create_model
#' @noRd
odebox_render_odefun <- function(model) {
  state <- model$state
  parms <- model$parms
  forcing <- model$forcing
  state_names <- vapply(state, function(s) s$name, character(1))
  parm_names <- vapply(parms, function(p) p$name, character(1))
  state_definitions <- vapply(state, function(s) s$definition, character(1))

  # State extraction (modern vector syntax)
  state_extract <- paste0(
    "    real ", state_names, " = z[", seq_along(state_names), "]; // ", state_definitions
  )

  # Parameter extraction from theta array
  parm_extract <- paste0(
    "    real ", parm_names, " = theta[", seq_along(parm_names), "];"
  )

  func_signature <- c(
    paste0("  vector ", model$name, "(real t, // time"),
    paste0("               vector z, // system state {", paste(state_definitions, collapse = ", "), "}")
  )

  if (!odebox_has_forcing(model)) {
    func_signature <- c(func_signature, "               array[] real theta) { // parameters")
    forcing_extract <- character(0)
  } else {
    forcing_names <- vapply(forcing, function(f) f$name, character(1))

    func_signature <- c(
      func_signature,
      "               array[] real theta, // parameters",
      "               array[] real forcing_times, // forcing time points",
      "               array[,] real forcing_data) { // forcing data values [time, variable]"
    )

    forcing_extract <- c(
      "    // Extract forcing variables using linear interpolation",
      paste0("    real ", forcing_names, " = linear_interp_multi(t, forcing_times, forcing_data, ",
             seq_along(forcing_names), ");")
    )
  }

  ode_code <- odebox_generate_ode_equations(state, state_names)

  c(
    func_signature,
    state_extract,
    "",
    parm_extract,
    "",
    forcing_extract,
    if (length(forcing_extract) > 0) "",
    ode_code,
    "    return dzdt;",
    "  }"
  )
}

odebox_has_forcing <- function(model) {
  !is.null(model$forcing) && length(model$forcing) > 0
}

#' Generate Stan data block for ODE models (modern syntax)
#'
#' @param n_state Number of states
#' @param n_obs Number of observations per time point
#' @param model Model object (to check for forcing variables)
#' @param include_predictions Character string specifying prediction type: "none", "fitted", or "full"
#' @param solver Solver object; its settings are declared as data
#' @noRd
odebox_data_block <- function(n_state, n_obs = NULL, model = NULL, include_predictions = "fitted",
                              solver = NULL) {
  if (is.null(n_obs)) n_obs <- n_state

  obs_data <- c(
    "  real t0; // time of the initial conditions",
    paste0("  array[", n_obs, "] real y_init; // observations at t0 (0 where not measured)"),
    paste0("  array[", n_obs, "] int<lower=0, upper=1> y_init_obs; // 1 if measured at t0"),
    paste0("  array[N, ", n_obs, "] real y; // observed data (0 where missing)"),
    paste0("  array[", n_obs, "] int<lower=0, upper=N> N_y; // observed values per state"),
    paste0("  array[N, ", n_obs, "] int<lower=0, upper=N> y_idx; // rows observed for each state")
  )

  if (include_predictions == "full") {
    base_data <- c(
      "data {",
      "  // Full period for ODE solution and predictions",
      "  int<lower=0> N_full; // total time points",
      "  array[N_full] real ts_full; // full time sequence",
      "  // Observations (subset of full period)",
      "  int<lower=0> N; // number of observations",
      "  array[N] real ts; // observation time points",
      "  array[N] int<lower=1, upper=N_full> obs_idx; // position of each observation in ts_full",
      obs_data
    )
  } else {
    base_data <- c(
      "data {",
      "  int<lower=0> N; // number of time points",
      "  array[N] real ts; // time points",
      obs_data
    )
  }

  c(base_data, odebox_solver_data_decl(solver), odebox_forcing_data_decl(model), "}")
}

# Data declarations for the solver settings
odebox_solver_data_decl <- function(solver) {
  if (is.null(solver)) {
    return(character(0))
  }
  if (solver$type == "ode_euler") {
    return(c("  // Solver settings", "  real<lower=0> dt; // Euler step size"))
  }
  c(
    "  // Solver settings",
    "  real<lower=0> rel_tol; // relative tolerance",
    "  real<lower=0> abs_tol; // absolute tolerance",
    "  int<lower=1> max_num_steps; // maximum number of solver steps"
  )
}

# Data declarations for forcing variables
odebox_forcing_data_decl <- function(model) {
  if (is.null(model) || !odebox_has_forcing(model)) {
    return(character(0))
  }
  c(
    "  // Forcing variables data",
    "  int<lower=1> N_forcing; // number of forcing time points",
    paste0("  int<lower=1> N_forcing_vars; // number of forcing variables (", length(model$forcing), ")"),
    "  array[N_forcing] real forcing_times; // forcing time points",
    "  array[N_forcing, N_forcing_vars] real forcing_data; // forcing data values [time, variable]"
  )
}

#' Generate Stan parameters block for ODE models (modern syntax)
#'
#' @param parms List of parameters
#' @param n_state Number of states
#' @param init_constraints Constraint string of each state's initial value
#' @noRd
odebox_parameters_block <- function(parms, n_state, init_constraints = rep("<lower=0>", n_state),
                                    init_fixed = rep(FALSE, n_state)) {
  param_declarations <- vapply(parms, function(p) {
    paste0("  real", p$constraints, " ", p$name, ";")
  }, character(1))
  free <- !init_fixed
  init_declaration <- if (all(free)) {
    paste0("  vector", odebox_vector_bounds(init_constraints), "[", n_state,
           "] z_init; // initial state")
  } else if (any(free)) {
    paste0("  vector", odebox_vector_bounds(init_constraints[free]), "[", sum(free),
           "] z_init_free; // estimated initial states")
  }

  c(
    "parameters {",
    param_declarations,
    init_declaration,
    paste0("  array[", n_state, "] real<lower=0> sigma; // measurement errors"),
    "}"
  )
}

# Which initial states are fixed at a known value, in model state order
odebox_init_fixed <- function(model) {
  vapply(model$state, function(s) isTRUE(s$initial_fixed), logical(1))
}

# When some initial states are fixed, z_init is assembled from the estimated
# ones (z_init_free) and the known values; otherwise it is a parameter itself
odebox_init_assembly <- function(model, indent = "  ") {
  fixed <- odebox_init_fixed(model)
  if (!any(fixed)) return(character(0))
  n_state <- length(fixed)
  j <- cumsum(!fixed)
  lines <- paste0(indent, "vector[", n_state, "] z_init; // initial states")
  for (k in seq_len(n_state)) {
    value <- if (fixed[k]) {
      v <- model$state[[k]]$initial
      paste0(as.character(signif(v, 15)), "; // known")
    } else {
      paste0("z_init_free[", j[k], "];")
    }
    lines <- c(lines, paste0(indent, "z_init[", k, "] = ", value))
  }
  lines
}

#' Generate Stan model block for ODE models
#'
#' @param parms List of parameters
#' @param n_state Number of states
#' @param likelihood Optional odebox_likelihood object
#' @param model Model object (needed for state names)
#' @param include_predictions Character string specifying prediction type: "none", "fitted", or "full"
#' @noRd
odebox_model_block <- function(parms, n_state, likelihood = NULL, model = NULL, include_predictions = "fitted") {
  prior_lines <- vapply(parms, function(p) {
    paste0("  ", p$name, " ~ ", p$prior, ";")
  }, character(1))

  if (is.null(likelihood) || !inherits(likelihood, "odebox_likelihood") ||
      likelihood$type != "state_specific") {
    stop("Must provide a valid state-specific likelihood using odebox_create_likelihood()",
         call. = FALSE)
  }

  c(
    "model {",
    "  // Priors",
    prior_lines,
    "",
    "  // Likelihood",
    generate_state_likelihood_code(likelihood, model),
    "}"
  )
}

#' Generate Stan likelihood code from state-specific specification
#' @param likelihood State-specific likelihood object
#' @param model Model object containing states
#' @noRd
generate_state_likelihood_code <- function(likelihood, model) {
  if (is.null(model) || is.null(model$state)) {
    stop("Model object with states is required for state-specific likelihood", call. = FALSE)
  }

  state_names <- vapply(model$state, function(s) s$name, character(1))
  odebox_check_likelihood_states(likelihood, state_names)
  specs <- likelihood$states[state_names]
  i <- seq_along(state_names)

  error_prior_lines <- paste0("  sigma[", i, "] ~ ", vapply(specs, `[[`, "", "error_prior"), ";")

  init_lines <- c("", "  // Initial condition priors and likelihood")
  obs_lines <- c("", "  // Observation likelihood")
  for (k in i) {
    spec <- specs[[k]]
    sigma <- paste0("sigma[", k, "]")
    # Each state's likelihood uses only the rows where it was observed
    rows <- paste0("y_idx[1:N_y[", k, "], ", k, "]")
    init_lines <- c(
      init_lines,
      if (!model$state[[k]]$initial_fixed) {
        paste0("  z_init[", k, "] ~ ", model$state[[k]]$initial, ";")
      },
      paste0("  if (y_init_obs[", k, "]) ",
             odebox_lik_statement(paste0("y_init[", k, "]"), paste0("z_init[", k, "]"),
                                  spec$initial_distribution, spec$initial_link, sigma))
    )
    obs_lines <- c(
      obs_lines,
      paste0("  ", odebox_lik_statement(paste0("y[", rows, ", ", k, "]"),
                                        paste0("z[", rows, ", ", k, "]"),
                                        spec$distribution, spec$link, sigma))
    )
  }

  c(error_prior_lines, init_lines, obs_lines)
}

# Constraints of the initial states, in model state order
# Bounds of each initial state: the state's initial_constraints, or by default
# positive, and between 0 and 1 when a logit or probit link needs it
odebox_init_constraints <- function(model, likelihood = NULL) {
  vapply(model$state, function(s) {
    if (!is.null(s$initial_constraints)) return(s$initial_constraints)
    spec <- likelihood$states[[s$name]]
    unit_interval <- any(c(spec$link, spec$initial_link) %in% c("logit", "probit"))
    if (unit_interval) "<lower=0, upper=1>" else "<lower=0>"
  }, character(1))
}

# Bounds of a constraint string such as "<lower=0, upper=1>": numeric lower and
# upper, infinite when absent
odebox_parse_init_constraints <- function(constraints, state_name) {
  bad <- function() {
    stop("State ", state_name, ": initial_constraints must be \"\" or bounds such as ",
         "\"<lower=0>\" or \"<lower=0, upper=1>\", with numbers; got '",
         paste(constraints, collapse = "', '"), "'",
         call. = FALSE)
  }
  if (!is.character(constraints) || length(constraints) != 1 || is.na(constraints)) bad()
  text <- gsub("\\s", "", constraints)
  if (text == "") return(c(lower = -Inf, upper = Inf))
  if (!grepl("^<[^<>]+>$", text)) bad()
  parts <- strsplit(substr(text, 2, nchar(text) - 1), ",", fixed = TRUE)[[1]]
  out <- c(lower = -Inf, upper = Inf)
  for (part in parts) {
    kv <- strsplit(part, "=", fixed = TRUE)[[1]]
    if (length(kv) != 2 || !kv[1] %in% c("lower", "upper")) bad()
    value <- suppressWarnings(as.numeric(kv[2]))
    if (is.na(value)) bad()
    out[[kv[1]]] <- value
  }
  if (out[["lower"]] >= out[["upper"]]) bad()
  out
}

# Stan bounds for a vector whose elements may have different constraints: the
# common constraint when all agree, otherwise vector bounds with infinities
# where an element is unbounded
odebox_vector_bounds <- function(constraints) {
  normalised <- gsub("\\s", "", constraints)
  if (length(unique(normalised)) == 1) return(constraints[1])
  bounds <- vapply(seq_along(constraints), function(k) {
    odebox_parse_init_constraints(constraints[k], k)
  }, numeric(2))
  literal <- function(x) {
    paste0("[", paste(ifelse(is.infinite(x), ifelse(x > 0, "positive_infinity()",
                                                      "negative_infinity()"),
                             as.character(signif(x, 15))), collapse = ", "), "]'")
  }
  parts <- c(
    if (any(is.finite(bounds["lower", ]))) paste0("lower=", literal(bounds["lower", ])),
    if (any(is.finite(bounds["upper", ]))) paste0("upper=", literal(bounds["upper", ]))
  )
  if (length(parts) == 0) "" else paste0("<", paste(parts, collapse = ", "), ">")
}
