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
  "N", "ts", "t0", "y", "y_init", "y_init_obs", "N_y", "y_idx", "N_forcing",
  "N_forcing_vars", "forcing_times", "forcing_data", "z_init", "theta",
  "sol", "z", "i_time", "i_state",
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
#'   then a parameter named `z0_<name>` (e.g. `z0_W` in summaries) with that prior, informed by the
#'   later observations and, if given, by a value measured at `t0`.
#' @param initial_constraints Bounds of an estimated initial state, written like
#'   a parameter's constraints, e.g. `"<lower=0>"` for a state that cannot be
#'   negative (zero is allowed). With a bound, the prior is cut at it, e.g.
#'   `initial = "normal(0.01, 0.01)"` with `"<lower=0>"`. When left out (`""`),
#'   they follow from the prior, as for [odebox_create_parameter()] (e.g.
#'   `"<lower=0>"` for a lognormal prior, none for a normal prior), and from the
#'   likelihood: a state with a logit or probit link is kept between 0 and 1.
#' @export
odebox_create_state <- function(name, definition, units, equation, initial,
                                initial_constraints = "") {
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
    if (!identical(initial_constraints, "")) {
      stop("State '", name, "': initial_constraints apply to an estimated initial state, ",
           "not to a known value (initial = ", initial, ").", call. = FALSE)
    }
    fixed <- TRUE
    auto <- FALSE
  } else if (is.character(initial) && length(initial) == 1 && !is.na(initial) &&
             nzchar(trimws(initial))) {
    fixed <- FALSE
    odebox_parse_init_constraints(initial_constraints, name)
    auto <- identical(trimws(initial_constraints), "")
    initial_constraints <- odebox_resolve_bounds(initial_constraints, initial,
                                                 paste0("State '", name, "'"))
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
    initial_constraints = initial_constraints,
    initial_constraints_auto = auto
  ), class = "odebox_state")
}

#' Create an odebox ODE parameter with prior
#'
#' @param name Name of the parameter (a valid Stan identifier)
#' @param definition Description of the parameter
#' @param units Units of the parameter
#' @param prior Stan prior string (e.g., "normal(0,1)")
#' @param constraints Stan constraints (e.g., "<lower=0>"). When left out
#'   (`""`), they follow from the prior: `"<lower=0>"` for a prior defined only
#'   for positive values (lognormal, gamma, exponential, Weibull, ...),
#'   `"<lower=0, upper=1>"` for a beta prior, `"<lower=a, upper=b>"` for
#'   `uniform(a, b)`, and none otherwise (e.g. a normal prior). Constraints you
#'   give are kept, and must stay within the values the prior allows.
#' @export
odebox_create_parameter <- function(name, definition, units, prior, constraints = "") {
  odebox_check_name(name, "Parameter",
                    reserved = union(odebox_function_reserved, odebox_program_reserved))
  constraints <- odebox_resolve_bounds(constraints, prior, paste0("Parameter '", name, "'"))
  structure(list(
    name = name,
    definition = definition,
    units = units,
    prior = prior,
    constraints = constraints
  ), class = "odebox_parameter")
}

# Priors defined only for positive values, or only between 0 and 1
odebox_positive_priors <- c("lognormal", "gamma", "inv_gamma", "exponential", "weibull",
                            "frechet", "rayleigh", "chi_square", "inv_chi_square",
                            "scaled_inv_chi_square", "loglogistic")
odebox_unit_priors <- c("beta", "beta_proportion")

# Values a prior allows, c(lower, upper), or NULL when it allows any value (or
# is not recognised)
odebox_prior_support <- function(prior) {
  if (!is.character(prior) || length(prior) != 1) return(NULL)
  dist <- regmatches(prior, regexec("^\\s*([A-Za-z_]+)\\s*\\(", prior))[[1]]
  if (length(dist) == 0) return(NULL)
  dist <- dist[2]
  if (dist %in% odebox_positive_priors) return(c(0, Inf))
  if (dist %in% odebox_unit_priors) return(c(0, 1))
  if (dist == "uniform") {
    ab <- regmatches(prior, regexec("^\\s*uniform\\(\\s*([^,]+?)\\s*,\\s*([^)]+?)\\s*\\)\\s*$", prior))[[1]]
    ab <- suppressWarnings(as.numeric(ab[-1]))
    if (length(ab) == 2 && all(is.finite(ab)) && ab[1] < ab[2]) return(ab)
  }
  NULL
}

# Constraint string for given bounds, e.g. c(0, Inf) -> "<lower=0>"
odebox_bounds_string <- function(lower, upper) {
  num <- function(x) as.character(signif(x, 15))
  parts <- c(if (is.finite(lower)) paste0("lower=", num(lower)),
             if (is.finite(upper)) paste0("upper=", num(upper)))
  if (length(parts) == 0) "" else paste0("<", paste(parts, collapse = ", "), ">")
}

# Bounds of a parameter or estimated initial state. Left out, they follow from
# the prior; given, they are kept, but must stay within the values the prior
# allows, or the sampler would propose values of zero prior density
odebox_resolve_bounds <- function(constraints, prior, what) {
  support <- odebox_prior_support(prior)
  if (identical(trimws(constraints), "")) {
    if (is.null(support)) return("")
    return(odebox_bounds_string(support[1], support[2]))
  }
  if (is.null(support)) return(constraints)
  given <- tryCatch(odebox_parse_init_constraints(constraints, ""), error = function(e) NULL)
  if (is.null(given)) return(constraints)
  if (given[["lower"]] < support[1] || given[["upper"]] > support[2]) {
    allowed <- odebox_bounds_string(support[1], support[2])
    stop(what, " has prior ", prior, ", which allows only values within ", allowed,
         ", but constraints '", constraints, "' allow others. Use constraints within ",
         allowed, ", or leave them out to use ", allowed, ".", call. = FALSE)
  }
  constraints
}

#' Create an odebox ODE model object
#'
#' Every name in the model (the model's own, states, parameters, forcing
#' variables and helper functions) must be distinct.
#'
#' @param name Name of the model, used as the name of the ODE function in the
#'   Stan code (a valid Stan identifier)
#' @param states List of state variables (from [odebox_create_state()]), in
#'   the order of the state vector
#' @param parameters List of parameters (from [odebox_create_parameter()])
#' @param forcing Optional list of forcing variables (from
#'   [odebox_create_forcing()])
#' @param functions Optional named list of helper functions that rate
#'   equations can call: R functions, translated to Stan, or objects from
#'   [odebox_create_function()]. The list names are the function names, e.g.
#'   `list(lai = function(B, sla) sla * B)`. See [odebox_create_function()]
#'   for what R code can be translated.
#' @export
odebox_create_model <- function(name, states, parameters, forcing = NULL, functions = NULL) {
  odebox_check_name(name, "Model", reserved = union(odebox_function_reserved, odebox_program_reserved))
  state <- odebox_check_components(states, "states", "odebox_state", "odebox_create_state")
  parms <- odebox_check_components(parameters, "parameters", "odebox_parameter", "odebox_create_parameter")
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
  # Each state's initial value and measurement error are named z0_<state> and
  # sigma_<state> in the Stan code
  state_names <- all_names[names(all_names) == "a state"]
  for (prefix in c("z0_", "sigma_")) {
    clash <- intersect(paste0(prefix, state_names), all_names)
    if (length(clash) > 0) {
      what <- if (prefix == "z0_") "initial state" else "measurement error"
      stop("'", clash[1], "' is the name of the ", what, " of ", sub(prefix, "", clash[1], fixed = TRUE),
           " in the Stan code; choose another name.", call. = FALSE)
    }
  }

  structure(list(
    name = name,
    states = state,
    parameters = parms,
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
  state <- model$states
  parms <- model$parameters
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

# Stan data block: observation times and values, solver settings, forcing
odebox_data_block <- function(model, solver = NULL) {
  n_state <- length(model$states)
  c(
    "data {",
    "  int<lower=0> N; // number of time points",
    "  array[N] real ts; // time points",
    "  real t0; // time of the initial conditions",
    paste0("  array[", n_state, "] real y_init; // observations at t0 (0 where not measured)"),
    paste0("  array[", n_state, "] int<lower=0, upper=1> y_init_obs; // 1 if measured at t0"),
    paste0("  array[N, ", n_state, "] real y; // observed data (0 where missing)"),
    paste0("  array[", n_state, "] int<lower=0, upper=N> N_y; // observed values per state"),
    paste0("  array[N, ", n_state, "] int<lower=0, upper=N> y_idx; // rows observed for each state"),
    odebox_solver_data_decl(solver),
    odebox_forcing_data_decl(model),
    "}"
  )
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

# Stan parameters block: the model parameters, one initial state z0_<state>
# per state with an estimated initial value, and the measurement errors
odebox_parameters_block <- function(model, init_constraints) {
  fixed <- odebox_init_fixed(model)
  state_names <- odebox_state_names(model)
  c(
    "parameters {",
    vapply(model$parameters, function(p) paste0("  real", p$constraints, " ", p$name, ";"), character(1)),
    paste0("  real", init_constraints[!fixed], " z0_", state_names[!fixed],
           "; // initial state of ", state_names[!fixed]),
    paste0("  real<lower=0> sigma_", state_names, "; // measurement error of ", state_names),
    "}"
  )
}

# Which initial states are fixed at a known value, in model state order
odebox_init_fixed <- function(model) {
  vapply(model$states, function(s) isTRUE(s$initial_fixed), logical(1))
}

# Names of the estimated initial states, as declared in the Stan program
odebox_init_variables <- function(model) {
  paste0("z0_", odebox_state_names(model)[!odebox_init_fixed(model)])
}

# The vector of initial states passed to the solver: the estimated z0_<state>
# and the known values
odebox_init_assembly <- function(model, indent = "  ") {
  n_state <- length(model$states)
  lines <- paste0(indent, "vector[", n_state, "] z_init; // initial states")
  for (k in seq_len(n_state)) {
    s <- model$states[[k]]
    value <- if (s$initial_fixed) {
      paste0(as.character(signif(s$initial, 15)), "; // known")
    } else {
      paste0("z0_", s$name, ";")
    }
    lines <- c(lines, paste0(indent, "z_init[", k, "] = ", value))
  }
  lines
}

# Stan model block: priors, then the likelihood of each state
odebox_model_block <- function(model, likelihood) {
  parms <- model$parameters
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
  if (is.null(model) || is.null(model$states)) {
    stop("Model object with states is required for state-specific likelihood", call. = FALSE)
  }

  state_names <- vapply(model$states, function(s) s$name, character(1))
  odebox_check_likelihood_states(likelihood, state_names)
  specs <- likelihood$states[state_names]
  i <- seq_along(state_names)

  sigma_prior_lines <- paste0("  sigma_", state_names, " ~ ", vapply(specs, `[[`, "", "sigma_prior"), ";")

  init_lines <- c("", "  // Initial condition priors and likelihood")
  obs_lines <- c("", "  // Observation likelihood")
  for (k in i) {
    spec <- specs[[k]]
    sigma <- paste0("sigma_", state_names[k])
    # Each state's likelihood uses only the rows where it was observed
    rows <- paste0("y_idx[1:N_y[", k, "], ", k, "]")
    init_lines <- c(
      init_lines,
      if (!model$states[[k]]$initial_fixed) {
        paste0("  z0_", state_names[k], " ~ ", model$states[[k]]$initial, ";")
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

  c(sigma_prior_lines, init_lines, obs_lines)
}

# Constraints of the initial states, in model state order
# Bounds of each initial state, as set in the state. A state observed through
# a logit or probit link must start between 0 and 1: bounds left out are set to
# that range, and bounds given must stay within it
odebox_init_constraints <- function(model, likelihood = NULL) {
  vapply(model$states, function(s) {
    spec <- likelihood$states[[s$name]]
    unit_link <- intersect(c(spec$link, spec$initial_link), c("logit", "probit"))
    if (s$initial_fixed || length(unit_link) == 0) return(s$initial_constraints)
    bounds <- odebox_parse_init_constraints(s$initial_constraints, s$name)
    if (isTRUE(s$initial_constraints_auto)) {
      return(odebox_bounds_string(max(0, bounds[["lower"]]), min(1, bounds[["upper"]])))
    }
    if (bounds[["lower"]] < 0 || bounds[["upper"]] > 1) {
      stop("State '", s$name, "' uses a ", unit_link[1], " link, so its initial state ",
           "must be between 0 and 1: use initial_constraints within ",
           "\"<lower=0, upper=1>\", or leave them out.", call. = FALSE)
    }
    s$initial_constraints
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
