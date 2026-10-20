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
#' @param model Model object created with odebox_create_model
#' @param solver Solver object created with odebox_ode_rk45(), odebox_ode_bdf(), etc.
#' @param data_block Optional custom data block (uses default if NULL)
#' @param likelihood Optional likelihood object from odebox_create_likelihood
#' @param include_predictions Character string specifying prediction type: "none", "fitted", or "full"
#' @export
odebox_render_stan <- function(model, solver = NULL, data_block = NULL, 
                               likelihood = NULL, include_predictions = "fitted") {
  
  # Validate required inputs
  if (is.null(model)) {
    stop("model is required")
  }
  
  if (is.null(solver)) {
    stop("solver is required. Use odebox_ode_rk45(), odebox_ode_bdf(), odebox_ode_adams(), or odebox_ode_ckrk()")
  }
  
  # Validate include_predictions argument
  if (!include_predictions %in% c("none", "fitted", "full")) {
    stop("include_predictions must be one of: 'none', 'fitted', 'full'")
  }
  
  # Extract model components
  n_state <- length(model$state)
  
  # Generate code blocks
  functions_block <- c("functions {")
  
  # Add user-defined custom functions first
  if (!is.null(model$functions) && length(model$functions) > 0) {
    functions_block <- c(functions_block, "  // User-defined helper functions")
    
    for (func in model$functions) {
      if (inherits(func, "odebox_function")) {
        # Add function with proper indentation
        func_header <- paste0("  ", func$signature, " {")
        
        # Process body lines - ensure proper indentation
        if (is.character(func$body) && length(func$body) > 0) {
          func_body <- func$body
          # Add proper indentation if not already present
          func_body <- ifelse(grepl("^  ", func_body), func_body, paste0("    ", func_body))
        } else {
          stop("Function '", func$name, "' must have a non-empty body")
        }
        
        func_footer <- "  }"
        
        functions_block <- c(functions_block, "", func_header, func_body, func_footer)
      }
    }
    functions_block <- c(functions_block, "")
  }
  
  # Add linear interpolation function if forcing variables are present
  if (!is.null(model$forcing) && length(model$forcing) > 0) {
    functions_block <- c(functions_block,
      "  // Multi-variable linear interpolation function for forcing variables",
      "  real linear_interp_multi(real t, array[] real time_points, array[,] real values, int var_idx) {",
      "    int n = size(time_points);",
      "    if (t <= time_points[1]) return values[1, var_idx];",
      "    if (t >= time_points[n]) return values[n, var_idx];",
      "    ",
      "    // Find bracketing indices",
      "    int idx = 1;",
      "    while (idx < n && time_points[idx] < t) {",
      "      idx += 1;",
      "    }",
      "    ",
      "    // Linear interpolation",
      "    real alpha = (t - time_points[idx-1]) / (time_points[idx] - time_points[idx-1]);",
      "    return (1 - alpha) * values[idx-1, var_idx] + alpha * values[idx, var_idx];",
      "  }",
      ""
    )
  }
  
  # Add the ODE function
  functions_block <- c(functions_block, odebox_render_odefun(model))
  
  # Add ode_euler function if needed
  if (solver$type == "ode_euler") {
    template_path <- system.file("stan_templates", "ode_euler_template.stan", package = "odebox")
    
    if (file.exists(template_path)) {
      template_lines <- readLines(template_path)
      
      # Determine if model has forcing variables
      has_forcing <- !is.null(model$forcing) && length(model$forcing) > 0
      
      # Extract only the appropriate version of ode_euler
      if (has_forcing) {
        # Find the forcing version (starts with "// Euler solver with forcing variables")
        start_idx <- which(grepl("// Euler solver with forcing variables", template_lines))
        if (length(start_idx) == 0) {
          stop("Could not find forcing version of ode_euler in template")
        }
        # Find the end of this function (next function or end of template)
        end_idx <- length(template_lines)  # Default to end of file
        template_lines <- template_lines[start_idx:end_idx]
      } else {
        # Find the non-forcing version (first version in template)
        # Skip comment lines and get everything up to "// Euler solver with forcing variables"
        end_marker <- which(grepl("// Euler solver with forcing variables", template_lines))
        if (length(end_marker) > 0) {
          template_lines <- template_lines[1:(end_marker[1]-2)]  # -2 to exclude blank line before comment
        }
      }
      
      # Substitute the ODE function name
      template_lines <- gsub("__ODE_FUNCTION_NAME__", model$name, template_lines)
      functions_block <- c(functions_block, "", template_lines)
    } else {
      stop("Could not find ode_euler template file")
    }
  }
  
  functions_block <- c(functions_block, "}")
  
  data_block <- if (is.null(data_block)) odebox_data_block(n_state, model = model, include_predictions = include_predictions) else data_block
  
  transformed_data_block <- odebox_transformed_data_block(include_predictions)
  
  parameters_block <- odebox_parameters_block(model$parms, n_state)
  
  transformed_parameters_block <- odebox_render_transformed_parameters(model, solver, include_predictions)
  
  model_block <- odebox_model_block(model$parms, n_state, likelihood, model, include_predictions)
  
  generated_quantities_block <- odebox_render_generated_quantities(
    n_state, likelihood, include_predictions
  )
  
  # Combine all blocks
  stan_blocks <- c(
    functions_block,
    "",
    data_block
  )
  
  # Add transformed data block if needed
  if (length(transformed_data_block) > 0) {
    stan_blocks <- c(stan_blocks, "", transformed_data_block)
  }
  
  # Add remaining blocks
  stan_blocks <- c(
    stan_blocks,
    "",
    parameters_block,
    "",
    transformed_parameters_block,
    "",
    model_block,
    "",
    generated_quantities_block
  )
  
  return(stan_blocks)
}

#' Render transformed parameters block with modern solver
#'
#' @param model Model object
#' @param solver Solver object
#' @param include_predictions Character string specifying prediction type: "none", "fitted", or "full"
#' @export
odebox_render_transformed_parameters <- function(model, solver, include_predictions = "fitted") {
  n_state <- length(model$state)
  n_parms <- length(model$parms)
  
  # Get parameter names for theta array construction
  parm_names <- vapply(model$parms, function(p) p$name, character(1))
  theta_construction <- paste0("  array[", n_parms, "] real theta = {", 
                              paste(parm_names, collapse = ", "), "};")
  
  # Determine if forcing variables are present
  has_forcing <- !is.null(model$forcing) && length(model$forcing) > 0
  
  # Generate solver calls based on prediction type
  if (include_predictions == "full") {
    # Full prediction mode - solve for full period and extract observations
    if (has_forcing) {
      solver_call_full <- switch(solver$type,
        "ode_rk45" = paste0("ode_rk45(", model$name, ", z_init, 0, ts_full, theta, forcing_times, forcing_data)"),
        "ode_bdf" = paste0("ode_bdf(", model$name, ", z_init, 0, ts_full, theta, forcing_times, forcing_data)"),
        "ode_adams" = paste0("ode_adams(", model$name, ", z_init, 0, ts_full, theta, forcing_times, forcing_data)"),
        "ode_ckrk" = paste0("ode_ckrk(", model$name, ", z_init, 0, ts_full, theta, forcing_times, forcing_data)"),
        "ode_euler" = paste0("ode_euler(z_init, 0, ts_full, ", solver$dt, ", theta, forcing_times, forcing_data)"),
        stop("Unknown solver type: ", solver$type)
      )
    } else {
      solver_call_full <- switch(solver$type,
        "ode_rk45" = paste0("ode_rk45(", model$name, ", z_init, 0, ts_full, theta)"),
        "ode_bdf" = paste0("ode_bdf(", model$name, ", z_init, 0, ts_full, theta)"),
        "ode_adams" = paste0("ode_adams(", model$name, ", z_init, 0, ts_full, theta)"),
        "ode_ckrk" = paste0("ode_ckrk(", model$name, ", z_init, 0, ts_full, theta)"),
        "ode_euler" = paste0("ode_euler(z_init, 0, ts_full, ", solver$dt, ", theta)"),
        stop("Unknown solver type: ", solver$type)
      )
    }
    
    # Generate full period solution block
    tp_lines <- c(
      "transformed parameters {",
      theta_construction,
      "",
      "  // Solve ODE for FULL period",
      paste0("  array[N_full] vector[", n_state, "] sol = ", solver_call_full, ";"),
      "",
      "  // Extract solutions at observation times",
      paste0("  array[N, ", n_state, "] real z;"),
      "",
      "  // Extract solutions at observation indices",
      "  for (n in 1:N) {",
      paste0("    for (k in 1:", n_state, ") {"),
      "      z[n, k] = sol[obs_idx[n]][k];",
      "    }",
      "  }",
      "}"
    )
    
    return(tp_lines)
  }
  
  # Standard mode (fitted or none) - choose solver function based on type and presence of forcing
  if (has_forcing) {
    # With forcing - add forcing_times and forcing_data to solver calls
    solver_call <- switch(solver$type,
      "ode_rk45" = paste0("ode_rk45(", model$name, ", z_init, 0, ts, theta, forcing_times, forcing_data)"),
      "ode_bdf" = paste0("ode_bdf(", model$name, ", z_init, 0, ts, theta, forcing_times, forcing_data)"),
      "ode_adams" = paste0("ode_adams(", model$name, ", z_init, 0, ts, theta, forcing_times, forcing_data)"),
      "ode_ckrk" = paste0("ode_ckrk(", model$name, ", z_init, 0, ts, theta, forcing_times, forcing_data)"),
      "ode_euler" = paste0("ode_euler(z_init, 0, ts, ", solver$dt, ", theta, forcing_times, forcing_data)"),
      stop("Unknown solver type: ", solver$type)
    )
  } else {
    # No forcing - standard solver calls
    solver_call <- switch(solver$type,
      "ode_rk45" = paste0("ode_rk45(", model$name, ", z_init, 0, ts, theta)"),
      "ode_bdf" = paste0("ode_bdf(", model$name, ", z_init, 0, ts, theta)"),
      "ode_adams" = paste0("ode_adams(", model$name, ", z_init, 0, ts, theta)"),
      "ode_ckrk" = paste0("ode_ckrk(", model$name, ", z_init, 0, ts, theta)"),
      "ode_euler" = paste0("ode_euler(z_init, 0, ts, ", solver$dt, ", theta)"),
      stop("Unknown solver type: ", solver$type)
    )
  }
  
  # For tolerances, we can add them if needed
  # Modern Stan solvers have default tolerances, but can be specified
  if (solver$type %in% c("ode_rk45", "ode_bdf", "ode_adams", "ode_ckrk")) {
    # Check if we need tolerances (advanced usage)
    if (solver$rel_tol != 1e-6 || solver$abs_tol != 1e-8 || solver$max_num_steps != 1000) {
      # Use tolerance versions
      if (has_forcing) {
        solver_call <- switch(solver$type,
          "ode_rk45" = paste0("ode_rk45_tol(", model$name, ", z_init, 0, ts, ", 
                             solver$rel_tol, ", ", solver$abs_tol, ", ", solver$max_num_steps, ", theta, forcing_times, forcing_data)"),
          "ode_bdf" = paste0("ode_bdf_tol(", model$name, ", z_init, 0, ts, ", 
                            solver$rel_tol, ", ", solver$abs_tol, ", ", solver$max_num_steps, ", theta, forcing_times, forcing_data)"),
          "ode_adams" = paste0("ode_adams_tol(", model$name, ", z_init, 0, ts, ", 
                              solver$rel_tol, ", ", solver$abs_tol, ", ", solver$max_num_steps, ", theta, forcing_times, forcing_data)"),
          "ode_ckrk" = paste0("ode_ckrk_tol(", model$name, ", z_init, 0, ts, ", 
                             solver$rel_tol, ", ", solver$abs_tol, ", ", solver$max_num_steps, ", theta, forcing_times, forcing_data)")
        )
      } else {
        solver_call <- switch(solver$type,
          "ode_rk45" = paste0("ode_rk45_tol(", model$name, ", z_init, 0, ts, ", 
                             solver$rel_tol, ", ", solver$abs_tol, ", ", solver$max_num_steps, ", theta)"),
          "ode_bdf" = paste0("ode_bdf_tol(", model$name, ", z_init, 0, ts, ", 
                            solver$rel_tol, ", ", solver$abs_tol, ", ", solver$max_num_steps, ", theta)"),
          "ode_adams" = paste0("ode_adams_tol(", model$name, ", z_init, 0, ts, ", 
                              solver$rel_tol, ", ", solver$abs_tol, ", ", solver$max_num_steps, ", theta)"),
          "ode_ckrk" = paste0("ode_ckrk_tol(", model$name, ", z_init, 0, ts, ", 
                             solver$rel_tol, ", ", solver$abs_tol, ", ", solver$max_num_steps, ", theta)")
        )
      }
    }
  }

  # Standard transformed parameters block (for fitted and none modes)
  c(
    "transformed parameters {",
    theta_construction,
    paste0("  array[N] vector[", n_state, "] sol = ", solver_call, ";"),
    paste0("  array[N, ", n_state, "] real z;"),
    "  for (n in 1:N) {",
    paste0("    for (k in 1:", n_state, ") {"),
    "      z[n, k] = sol[n][k];",
    "    }",
    "  }",
    "}"
  )
}#' Render generated quantities block
#'
#' @param n_state Number of states
#' @param likelihood Likelihood object specifying distributions for each state
#' @param include_predictions Character string specifying prediction type: "none", "fitted", or "full"
#' @export
odebox_render_generated_quantities <- function(n_state, likelihood = NULL, include_predictions = "fitted") {
  
  # If no predictions wanted, return empty block
  if (include_predictions == "none") {
    return(c(
      "generated quantities {",
      "  // No posterior predictive samples requested",
      "}"
    ))
  }
  
  # Start building the generated quantities block
  gq_lines <- c("generated quantities {")
  
  # Add array declarations based on prediction type
  if (include_predictions == "full") {
    gq_lines <- c(gq_lines, 
      paste0("  array[", n_state, "] real y_init_rep;"),
      paste0("  array[N_full, ", n_state, "] real y_rep;   // Predictions for full period")
    )
  } else {
    gq_lines <- c(gq_lines, 
      paste0("  array[", n_state, "] real y_init_rep;"),
      paste0("  array[N, ", n_state, "] real y_rep;")
    )
  }
  
  # Generate predictions for each state
  if (!is.null(likelihood) && !is.null(likelihood$states)) {
    # Use state-specific distributions from likelihood
    state_names <- names(likelihood$states)
    
    gq_lines <- c(gq_lines, paste0("  for (k in 1:", n_state, ") {"))
    
    for (i in seq_along(state_names)) {
      state_name <- state_names[i]
      state_spec <- likelihood$states[[state_name]]
      
      # Get distribution and link function
      distribution <- state_spec$distribution
      link <- state_spec$link
      init_distribution <- state_spec$init_distribution %||% distribution
      init_link <- state_spec$init_link %||% link
      
      # Generate RNG function calls based on distribution and link
      init_rng_call <- generate_rng_call(init_distribution, init_link, "z_init[k]", "sigma[k]")
      
      gq_lines <- c(gq_lines,
        paste0("    if (k == ", i, ") {"),
        paste0("      y_init_rep[k] = ", init_rng_call, ";")
      )
      
      if (include_predictions == "full") {
        # Full mode - generate full period predictions only
        full_rng_call <- generate_rng_call(distribution, link, "sol[n][k]", "sigma[k]")
        
        gq_lines <- c(gq_lines,
          "      // Full-period predictions", 
          "      for (n in 1:N_full) {",
          paste0("        y_rep[n, k] = ", full_rng_call, ";"),
          "      }"
        )
      } else {
        # Fitted mode - generate fitted predictions only
        fitted_rng_call <- generate_rng_call(distribution, link, "z[n, k]", "sigma[k]")
        
        gq_lines <- c(gq_lines,
          "      for (n in 1:N) {",
          paste0("        y_rep[n, k] = ", fitted_rng_call, ";"),
          "      }"
        )
      }
      
      gq_lines <- c(gq_lines, "    }")
    }
    
    gq_lines <- c(gq_lines, "  }")
    
  } else {
    # No likelihood specified - error instead of fallback
    stop("Likelihood object must be provided when include_predictions != 'none'. No fallback behavior available.")
  }
  
  gq_lines <- c(gq_lines, "}")
  
  return(gq_lines)
}

# Helper function to generate appropriate RNG calls
generate_rng_call <- function(distribution, link, state_var, sigma_var) {
  if (distribution == "lognormal" && link == "log") {
    return(paste0("lognormal_rng(log(", state_var, "), ", sigma_var, ")"))
  } else if (distribution == "normal" && link == "identity") {
    return(paste0("normal_rng(", state_var, ", ", sigma_var, ")"))
  } else if (distribution == "poisson" && link == "log") {
    return(paste0("poisson_rng(", state_var, ")"))
  } else if (distribution == "gamma" && link == "log") {
    # For gamma, we need shape and rate parameters
    # This is a simplified version - may need more sophisticated handling
    return(paste0("gamma_rng(", state_var, "^2/", sigma_var, "^2, ", state_var, "/", sigma_var, "^2)"))
  } else {
    # No fallback - error for unsupported combinations
    stop("Unsupported distribution-link combination: ", distribution, " with ", link, 
         ". Supported combinations: lognormal-log, normal-identity, poisson-log, gamma-log")
  }
}

# Helper function for null coalescing
`%||%` <- function(a, b) if (is.null(a)) b else a

#' Render deSolve-compatible function from ODEBox model
#'
#' @param model Model object from odebox_create_model
#' @param name Function name (if NULL, uses model name with _dydt suffix)
#' @export
odebox_render_desolve <- function(model, name = NULL) {
  if (is.null(name)) {
    name <- paste0(model$name, "_dydt")
  }
  
  state <- model$state
  state_names <- vapply(state, function(s) s$name, character(1))
  
  # Generate function code
  func_def <- paste0(name, " <- function(t, y, parms) {")
  
  # State assignments
  state_assignments <- paste0("  ", state_names, " <- y[", seq_along(state_names), "]")
  
  # Parameter assignments - handled in parms section
  
  # Derivative calculations
  derivs <- vapply(state, function(s) {
    paste0("  d", s$name, "_dt <- ", as.character(s$equation)[2])
  }, character(1))
  
  # Return statement
  return_stmt <- paste0("  return(list(c(", paste0("d", state_names, "_dt", collapse = ", "), ")))")
  
  code_vec <- c(
    func_def,
    "  with(as.list(c(y, parms)), {",
    state_assignments,
    "",
    derivs,
    "",
    return_stmt,
    "  })",
    "}"
  )
  
  # Evaluate and return the function
  eval(parse(text = paste(code_vec, collapse = "\n")))
}
