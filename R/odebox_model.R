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

#' Create an odebox ODE state variable
#'
#' @param name Name of the state variable
#' @param definition Description of the state variable
#' @param units Units of the state variable
#' @param equation Formula for the rate of change (as an R formula)
#' @export
odebox_create_state <- function(name, definition, units, equation) {
  structure(list(
    name = name,
    definition = definition,
    units = units,
    equation = equation
  ), class = "odebox_state")
}

#' Create an odebox ODE parameter with prior
#'
#' @param name Name of the parameter
#' @param definition Description of the parameter
#' @param units Units of the parameter
#' @param prior Stan prior string (e.g., "normal(0,1)")
#' @param constraints Stan constraints (e.g., "<lower=0>")
#' @export
odebox_create_parameter <- function(name, definition, units, prior, constraints = "") {
  structure(list(
    name = name,
    definition = definition,
    units = units,
    prior = prior,
    constraints = constraints
  ), class = "odebox_parameter")
}

#' Create an odebox custom function for Stan functions block
#'
#' @param name Name of the function
#' @param definition Description of what the function does
#' @param signature Stan function signature (e.g., "real my_func(real x, real y)")
#' @param body Character vector of Stan function body lines
#' @export
odebox_create_function <- function(name, definition, signature, body) {
  structure(list(
    name = name,
    definition = definition,
    signature = signature,
    body = body
  ), class = "odebox_function")
}

#' Create an odebox ODE model object
#'
#' @param name Name of the ODE function
#' @param state List of state variables (from odebox_create_state)
#' @param parms List of parameters (from odebox_create_parameter)
#' @param forcing List of forcing variables (from odebox_create_forcing)
#' @param functions List of custom functions (from odebox_create_function)
#' @export
odebox_create_model <- function(name, state, parms, forcing = NULL, functions = NULL) {
  structure(list(
    name = name,
    state = state,
    parms = parms,
    forcing = forcing,
    functions = functions
  ), class = "odebox_model")
}

#' Process derivative references in ODE equations
#'
#' This function parses equations to find d(state_name) patterns and replaces them
#' with references to the appropriate dzdt\\[i\\] values for efficient Stan code generation.
#'
#' @param state List of state objects
#' @param state_names Character vector of state variable names
#' @return Character vector of processed equations
odebox_process_derivative_references <- function(state, state_names) {
  
  # Extract original equations as character strings
  original_equations <- vapply(state, function(s) as.character(s$equation)[2], character(1))
  
  # Process each equation to substitute d(state_name) references
  processed_equations <- character(length(original_equations))
  
  for (i in seq_along(original_equations)) {
    eq <- original_equations[i]
    
    # Find all d(state_name) patterns in the equation
    # Pattern matches: d(state_name) where state_name is any of the defined states
    for (j in seq_along(state_names)) {
      state_name <- state_names[j]
      pattern <- paste0("d\\(", state_name, "\\)")
      
      # Replace d(state_name) with dzdt[j] where j is the position of state_name
      if (grepl(pattern, eq)) {
        eq <- gsub(pattern, paste0("dzdt[", j, "]"), eq)
      }
    }
    
    processed_equations[i] <- eq
  }
  
  return(processed_equations)
}

#' Generate ODE equations with proper dependency handling
#'
#' This function generates Stan code for ODE equations, handling cases where
#' some state variables depend on derivatives of other state variables.
#' Uses topological sorting to handle dependencies in any order, with robust
#' error checking for circular dependencies and invalid references.
#'
#' Features:
#' - Automatically resolves dependencies regardless of state definition order
#' - Detects and reports circular dependencies with clear error messages
#' - Validates that all d(state_name) references point to existing states
#' - Generates efficient Stan code with minimal repeated calculations
#' - Supports complex dependency chains (A -> B -> C)
#'
#' @param state List of state objects
#' @param state_names Character vector of state variable names
#' @return Character vector of Stan code lines for ODE equations
odebox_generate_ode_equations <- function(state, state_names) {
  
  # Extract original equations as character strings
  original_equations <- vapply(state, function(s) as.character(s$equation)[2], character(1))
  
  # Analyze dependencies to build dependency graph
  dependencies <- list()
  for (i in seq_along(original_equations)) {
    deps <- integer(0)  # Store state indices, not just character
    for (j in seq_along(state_names)) {
      state_name <- state_names[j]
      pattern <- paste0("d\\(", state_name, "\\)")
      if (grepl(pattern, original_equations[i])) {
        deps <- c(deps, j)
      }
    }
    dependencies[[i]] <- deps
  }
  
  # Validate dependencies exist
  odebox_validate_dependencies(dependencies, state_names, original_equations)
  
  # Detect circular dependencies
  odebox_detect_circular_dependencies(dependencies, state_names)
  
  # Perform topological sort to determine calculation order
  calculation_order <- odebox_topological_sort(dependencies)
  
  # Generate code lines with proper ordering
  code_lines <- character(0)
  code_lines <- c(code_lines, paste0("    vector[", length(state_names), "] dzdt;"))
  
  # Generate equations in dependency-resolved order
  for (idx in calculation_order) {
    # Process equation idx, replacing d(state_name) with dzdt[j]
    processed_eq <- original_equations[idx]
    
    # Replace d(state_name) with dzdt[j] for all dependencies
    for (dep_idx in dependencies[[idx]]) {
      state_name <- state_names[dep_idx]
      pattern <- paste0("d\\(", state_name, "\\)")
      processed_eq <- gsub(pattern, paste0("dzdt[", dep_idx, "]"), processed_eq)
    }
    
    code_lines <- c(code_lines, paste0("    dzdt[", idx, "] = ", processed_eq, ";"))
  }
  
  return(code_lines)
}

#' Validate that all referenced dependencies exist
#'
#' @param dependencies List of dependency indices for each equation
#' @param state_names Character vector of state variable names
#' @param original_equations Character vector of original equations
odebox_validate_dependencies <- function(dependencies, state_names, original_equations) {
  for (i in seq_along(original_equations)) {
    eq <- original_equations[i]
    
    # Find all d(something) patterns
    d_patterns <- regmatches(eq, gregexpr("d\\([^)]+\\)", eq))[[1]]
    
    for (pattern in d_patterns) {
      # Extract the state name from d(state_name)
      state_name <- gsub("d\\((.+)\\)", "\\1", pattern)
      
      # Check if this state exists
      if (!state_name %in% state_names) {
        stop("Error in equation for state '", state_names[i], "': ",
             "Referenced state '", state_name, "' in '", pattern, "' does not exist. ",
             "Available states: ", paste(state_names, collapse = ", "))
      }
    }
  }
}

#' Detect circular dependencies in the dependency graph
#'
#' @param dependencies List of dependency indices for each equation
#' @param state_names Character vector of state variable names
odebox_detect_circular_dependencies <- function(dependencies, state_names) {
  n <- length(dependencies)
  
  # Build adjacency list: adj_list[i] contains states that state i depends on
  # We need to check for cycles in the "depends on" relationship
  
  # DFS-based cycle detection using colors
  # 0 = white (unvisited), 1 = gray (visiting), 2 = black (visited)
  color <- rep(0, n)
  
  dfs_visit <- function(u, path) {
    if (color[u] == 1) {  # Back edge found - cycle detected
      cycle_start_idx <- which(path == u)
      if (length(cycle_start_idx) > 0) {
        cycle_path <- path[cycle_start_idx[1]:length(path)]
        cycle_names <- state_names[cycle_path]
        stop("Circular dependency detected: ", 
             paste(cycle_names, collapse = " -> "), " -> ", state_names[u], "\n",
             "State variables cannot have circular dependencies through d() references.")
      }
    }
    
    if (color[u] == 0) {  # Unvisited
      color[u] <<- 1  # Mark as visiting (gray)
      
      # Visit all states that u depends on
      for (v in dependencies[[u]]) {
        dfs_visit(v, c(path, u))
      }
      
      color[u] <<- 2  # Mark as visited (black)
    }
  }
  
  # Check for cycles starting from each unvisited node
  for (i in 1:n) {
    if (color[i] == 0) {
      dfs_visit(i, integer(0))
    }
  }
}

#' Perform topological sort on dependency graph
#'
#' @param dependencies List of dependency indices for each equation
#' @return Integer vector with calculation order (indices)
odebox_topological_sort <- function(dependencies) {
  n <- length(dependencies)
  
  # Calculate in-degrees (how many equations depend on each state)
  in_degree <- integer(n)
  for (i in 1:n) {
    for (dep in dependencies[[i]]) {
      # State i depends on state dep, so dep must be calculated before i
      # This means i has an incoming edge from dep
      in_degree[i] <- in_degree[i] + 1
    }
  }
  
  # Initialize queue with nodes that have no dependencies (in_degree == 0)
  queue <- which(in_degree == 0)
  result <- integer(0)
  
  # Process nodes in topological order
  while (length(queue) > 0) {
    # Take a node with no incoming dependencies
    current <- queue[1]
    queue <- queue[-1]
    result <- c(result, current)
    
    # For each equation that depends on the current state
    for (i in 1:n) {
      if (current %in% dependencies[[i]]) {
        # Remove dependency: equation i no longer waits for current
        in_degree[i] <- in_degree[i] - 1
        
        # If i has no more dependencies, add to queue
        if (in_degree[i] == 0) {
          queue <- c(queue, i)
        }
      }
    }
  }
  
  # Check if all nodes were processed (no cycles)
  if (length(result) != n) {
    stop("Topological sort failed - circular dependency detected")
  }
  
  return(result)
}

#' Render Stan ODE function block for the model (modern syntax)
#'
#' @param model Model object from odebox_create_model
#' @export
odebox_render_odefun <- function(model) {
  state <- model$state
  parms <- model$parms
  forcing <- model$forcing
  n_state <- length(state)
  state_names <- vapply(state, function(s) s$name, character(1))
  parm_names <- vapply(parms, function(p) p$name, character(1))

  # State extraction (modern vector syntax)
  state_extract <- paste0(
    "    real ", state_names, " = z[", seq_along(state_names), "]; // ",
    vapply(state, function(s) s$definition, character(1))
  )
  
  # Parameter extraction from theta array
  parm_extract <- paste0(
    "    real ", parm_names, " = theta[", seq_along(parm_names), "];"
  )
  
  # Determine function signature based on whether forcing is present
  if (is.null(forcing) || length(forcing) == 0) {
    # No forcing variables - standard signature
    func_signature <- c(
      paste0("  vector ", model$name, "(real t, // time"),
      paste0("               vector z, // system state {", paste(vapply(state, function(s) s$definition, character(1)), collapse = ", "), "}"),
      "               array[] real theta) { // parameters"
    )
    forcing_extract <- character(0)
  } else {
    # With forcing variables - unified signature for single or multiple variables
    forcing_names <- vapply(forcing, function(f) f$name, character(1))
    
    func_signature <- c(
      paste0("  vector ", model$name, "(real t, // time"),
      paste0("               vector z, // system state {", paste(vapply(state, function(s) s$definition, character(1)), collapse = ", "), "}"),
      "               array[] real theta, // parameters",
      "               array[] real forcing_times, // forcing time points", 
      "               array[,] real forcing_data) { // forcing data values [time, variable]"
    )
    
    # Generate forcing variable extraction using unified approach
    forcing_extract <- c(
      "    // Extract forcing variables using linear interpolation"
    )
    
    for (i in seq_along(forcing_names)) {
      forcing_extract <- c(forcing_extract,
        paste0("    real ", forcing_names[i], " = linear_interp_multi(t, forcing_times, forcing_data, ", i, ");")
      )
    }
  }
  
  # Parse and process equations to handle d(state_name) references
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

#' Generate Stan data block for ODE models (modern syntax)
#'
#' @param n_state Number of states
#' @param n_obs Number of observations per time point
#' @param model Model object (to check for forcing variables)
#' @param include_predictions Character string specifying prediction type: "none", "fitted", or "full"
#' @export
odebox_data_block <- function(n_state, n_obs = NULL, model = NULL, include_predictions = "fitted") {
  if (is.null(n_obs)) n_obs <- n_state
  
  if (include_predictions == "full") {
    # Full prediction mode - separate observation and full period data
    base_data <- c(
      "data {",
      "  // Full period for ODE solution and predictions",
      "  int<lower=0> N_full; // total time points",
      "  array[N_full] real ts_full; // full time sequence",
      "  // Observations (subset of full period)",
      "  int<lower=0> N; // number of observations",
      "  array[N] real ts; // observation time points",
      paste0("  array[", n_obs, "] real y_init; // initial observations"),
      paste0("  array[N, ", n_obs, "] real<lower=0> y; // observed data")
    )
  } else {
    # Standard mode - fitted or none
    base_data <- c(
      "data {",
      "  int<lower=0> N; // number of time points",
      "  array[N] real ts; // time points",
      paste0("  array[", n_obs, "] real y_init; // initial observations"),
      paste0("  array[N, ", n_obs, "] real<lower=0> y; // observed data")
    )
  }
  
  # Add forcing data if model has forcing variables
  if (!is.null(model) && !is.null(model$forcing) && length(model$forcing) > 0) {
    n_forcing_vars <- length(model$forcing)
    forcing_data <- c(
      "  // Forcing variables data",
      "  int<lower=1> N_forcing; // number of forcing time points",
      paste0("  int<lower=1> N_forcing_vars; // number of forcing variables (", n_forcing_vars, ")"),
      "  array[N_forcing] real forcing_times; // forcing time points",
      "  array[N_forcing, N_forcing_vars] real forcing_data; // forcing data values [time, variable]"
    )
    base_data <- c(base_data, forcing_data)
  }
  
  c(base_data, "}")
}

#' Generate Stan transformed data block for full prediction mode
#'
#' @param include_predictions Character string specifying prediction type
#' @export
odebox_transformed_data_block <- function(include_predictions = "fitted") {
  if (include_predictions == "full") {
    return(c(
      "transformed data {",
      "  // Find indices of observation times in full time sequence", 
      "  array[N] int obs_idx;",
      "  for (i in 1:N) {",
      "    // Find closest match in ts_full for ts[i]",
      "    real min_diff = abs(ts_full[1] - ts[i]);",
      "    obs_idx[i] = 1;",
      "    for (j in 2:N_full) {",
      "      real diff = abs(ts_full[j] - ts[i]);",
      "      if (diff < min_diff) {",
      "        min_diff = diff;",
      "        obs_idx[i] = j;",
      "      }",
      "    }",
      "  }",
      "}"
    ))
  } else {
    return(character(0))  # No transformed data block needed for fitted mode
  }
}

#' Generate Stan parameters block for ODE models (modern syntax)
#'
#' @param parms List of parameters
#' @param n_state Number of states
#' @export
odebox_parameters_block <- function(parms, n_state) {
  parm_names <- vapply(parms, function(p) p$name, character(1))
  constraints <- vapply(parms, function(p) p$constraints, character(1))
  
  # Generate individual parameter declarations with their specific constraints
  param_declarations <- c()
  for (i in seq_along(parms)) {
    constraint_str <- if (constraints[i] != "") constraints[i] else ""
    param_declarations <- c(param_declarations,
      paste0("  real", constraint_str, " ", parm_names[i], ";")
    )
  }
  
  # Generate theta array construction in transformed parameters
  # This will be handled in the transformed parameters block
  
  c(
    "parameters {",
    param_declarations,
    paste0("  vector<lower=0>[", n_state, "] z_init; // initial state"),
    paste0("  array[", n_state, "] real<lower=0> sigma; // measurement errors"),
    "}"
  )
}

#' Generate Stan model block for ODE models
#'
#' @param parms List of parameters
#' @param n_state Number of states
#' @param likelihood Optional odebox_likelihood object
#' @param model Model object (needed for state names)
#' @param include_predictions Character string specifying prediction type: "none", "fitted", or "full"
#' @export
odebox_model_block <- function(parms, n_state, likelihood = NULL, model = NULL, include_predictions = "fitted") {
  # Generate priors using individual parameter names
  prior_lines <- vapply(parms, function(p) {
    paste0("  ", p$name, " ~ ", p$prior, ";")
  }, character(1))
  
  # Generate likelihood code
  if (!is.null(likelihood) && inherits(likelihood, "odebox_likelihood") && likelihood$type == "state_specific") {
    likelihood_code <- generate_state_likelihood_code(likelihood, model, n_state, include_predictions)
  } else {
    # No fallback - user must provide proper likelihood
    stop("Must provide a valid state-specific likelihood using odebox_create_likelihood()")
  }
  
  c(
    "model {",
    "  // Priors",
    prior_lines,
    "",
    "  // Likelihood", 
    likelihood_code,
    "}"
  )
}

#' Generate Stan likelihood code from state-specific specification
#' @param likelihood State-specific likelihood object
#' @param model Model object containing states
#' @param n_state Number of states
#' @param include_predictions Character string specifying prediction type
generate_state_likelihood_code <- function(likelihood, model, n_state, include_predictions = "fitted") {
  
  if (is.null(model) || is.null(model$state)) {
    stop("Model object with states is required for state-specific likelihood")
  }
  
  state_names <- vapply(model$state, function(s) s$name, character(1))
  
  # Determine variable names based on prediction mode
  # Always use 'z' for consistency - no need for z_obs
  z_var <- "z"
  
  # Generate error parameter priors
  error_prior_lines <- c()
  for (i in seq_along(state_names)) {
    state_name <- state_names[i]
    if (state_name %in% names(likelihood$states)) {
      spec <- likelihood$states[[state_name]]
      error_prior_lines <- c(error_prior_lines, 
                           paste0("  sigma[", i, "] ~ ", spec$error_prior, ";"))
    }
  }
  
  # Generate initial condition priors and likelihood
  init_lines <- c("", "  // Initial condition priors and likelihood")
  for (i in seq_along(state_names)) {
    state_name <- state_names[i]
    if (state_name %in% names(likelihood$states)) {
      spec <- likelihood$states[[state_name]]
      
      # Prior for initial state
      init_lines <- c(init_lines,
                     paste0("  z_init[", i, "] ~ ", spec$init_error_prior, ";"))
      
      # Likelihood for initial observation
      obs_expr <- generate_observation_expression("z_init", i, spec$init_link)
      likelihood_stmt <- generate_likelihood_statement("y_init", i, spec$init_distribution, obs_expr, i)
      init_lines <- c(init_lines, paste0("  ", likelihood_stmt))
    }
  }
  
  # Generate observation likelihood
  obs_lines <- c("", "  // Observation likelihood")
  for (i in seq_along(state_names)) {
    state_name <- state_names[i]
    if (state_name %in% names(likelihood$states)) {
      spec <- likelihood$states[[state_name]]
      
      obs_expr <- generate_observation_expression(z_var, i, spec$link)
      likelihood_stmt <- generate_likelihood_statement("y", i, spec$distribution, obs_expr, i)
      obs_lines <- c(obs_lines, paste0("  ", likelihood_stmt))
    }
  }
  
  return(c(error_prior_lines, init_lines, obs_lines))
}

#' Generate observation expression with link function
#' @param var_name Variable name (z_init or z)
#' @param index State index
#' @param link Link function name
generate_observation_expression <- function(var_name, index, link) {
  base_expr <- if (var_name == "z") {
    paste0(var_name, "[:, ", index, "]")
  } else {
    paste0(var_name, "[", index, "]")
  }
  
  switch(link,
    "identity" = base_expr,
    "log" = paste0("log(", base_expr, ")"),
    "logit" = paste0("logit(", base_expr, ")"),
    "probit" = paste0("Phi_approx(", base_expr, ")"),
    stop("Unsupported link function: ", link)
  )
}

#' Generate likelihood statement for a given distribution
#' @param obs_var Observation variable name  
#' @param index State index
#' @param distribution Distribution name
#' @param mean_expr Mean expression
#' @param sigma_index Sigma parameter index
generate_likelihood_statement <- function(obs_var, index, distribution, mean_expr, sigma_index) {
  if (obs_var == "y") {
    obs_expr <- paste0(obs_var, "[:, ", index, "]")
  } else {
    obs_expr <- paste0(obs_var, "[", index, "]")
  }
  
  switch(distribution,
    "normal" = paste0(obs_expr, " ~ normal(", mean_expr, ", sigma[", sigma_index, "]);"),
    "lognormal" = paste0(obs_expr, " ~ lognormal(", mean_expr, ", sigma[", sigma_index, "]);"),
    "gamma" = paste0(obs_expr, " ~ gamma(", mean_expr, ", sigma[", sigma_index, "]);"),
    "poisson" = paste0(obs_expr, " ~ poisson(exp(", mean_expr, "));"),
    stop("Unsupported distribution: ", distribution)
  )
}
