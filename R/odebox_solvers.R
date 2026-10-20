# odebox_solvers.R
# 
# Solver classes and constructors for odebox package
#
# Attribution:
#   The R6 classes odeboxOdeSolver, odeboxStanSolver and odeboxSimpleDtSolver are
#   adapted from the OdeSolver, AdaptiveOdeSolver and FixedNumStepsOdeSolver
#   classes in odemodeling (R/classes-solver.R), and the default tolerances of
#   odebox_ode_bdf() and odebox_ode_adams() follow odemodeling's bdf() and adams().
#   odemodeling: https://github.com/jtimonen/odemodeling
#   Copyright (c) 2021, Juho Timonen. BSD 3-Clause License; the full licence
#   text is reproduced in inst/COPYRIGHTS.

#' @importFrom R6 R6Class
NULL

#' Abstract base class for ODE solvers
#' 
#' This is an abstract R6 class that provides the common interface for all ODE solvers.
#' 
#' @field name Character. The name of the solver
#' @field type Character. The type of the solver
#' 
#' @export
odeboxOdeSolver <- R6::R6Class("odeboxOdeSolver",
  public = list(
    name = NULL,
    type = NULL,
    #' @description Constructor method (not implemented for abstract class)
    initialize = function() {
      stop("odeboxOdeSolver is an abstract class that can't be initialized.")
    },
    #' @description Returns data list for Stan model
    standata = function() {
      stop("standata() must be overridden by inheriting class!")
    },
    #' @description Returns string representation of the solver
    to_string = function() {
      stop("to_string() must be overridden by inheriting class!")
    },
    #' @description Prints the solver information
    print = function() {
      cat(self$to_string())
      invisible(self)
    }
  )
)

#' Modern Stan ODE solver (ode_rk45, ode_bdf, ode_adams, ode_ckrk)
#' 
#' R6 class for modern Stan ODE solvers that support tolerance parameters.
#' 
#' @field rel_tol Numeric. Relative tolerance for the solver
#' @field abs_tol Numeric. Absolute tolerance for the solver
#' @field max_num_steps Numeric. Maximum number of steps for the solver
#' 
#' @export
odeboxStanSolver <- R6::R6Class("odeboxStanSolver",
  inherit = odeboxOdeSolver,
  public = list(
    rel_tol = NULL,
    abs_tol = NULL,
    max_num_steps = NULL,
    #' @description Constructor method
    #' @param type Character. Solver type (ode_rk45, ode_bdf, ode_adams, ode_ckrk)
    #' @param rel_tol Numeric. Relative tolerance
    #' @param abs_tol Numeric. Absolute tolerance
    #' @param max_num_steps Numeric. Maximum number of steps
    initialize = function(type, rel_tol, abs_tol, max_num_steps) {
      # Validate solver type
      if (!type %in% c("ode_rk45", "ode_bdf", "ode_adams", "ode_ckrk")) {
        stop("Unknown Stan solver type: ", type, ". Supported: ode_rk45, ode_bdf, ode_adams, ode_ckrk")
      }
      odebox_check_positive(rel_tol, "rel_tol")
      odebox_check_positive(abs_tol, "abs_tol")
      # Stan stores max_num_steps as a 32-bit integer
      if (!is.numeric(max_num_steps) || length(max_num_steps) != 1 || is.na(max_num_steps) ||
          max_num_steps < 1 || max_num_steps > .Machine$integer.max ||
          max_num_steps != round(max_num_steps)) {
        stop("max_num_steps must be a whole number between 1 and ", .Machine$integer.max,
             call. = FALSE)
      }

      self$type <- type
      self$name <- type  # name and type coincide for built-in Stan solvers
      self$rel_tol <- rel_tol
      self$abs_tol <- abs_tol
      self$max_num_steps <- max_num_steps
    },
    #' @description Returns data list for Stan model
    standata = function() {
      # Stan solvers don't need additional data, tolerances are passed directly to solver call
      list()
    },
    #' @description Returns string representation of the solver
    to_string = function() {
      paste0(self$type, "(rel_tol=", self$rel_tol, ", abs_tol=", self$abs_tol, ", max_num_steps=", self$max_num_steps, ")")
    }
  )
)

#' Simple dt-based ODE solver (ode_euler)
#' 
#' R6 class for simple fixed time-step ODE solvers.
#' 
#' @field dt Numeric. Fixed time step for the solver
#' 
#' @export
odeboxSimpleDtSolver <- R6::R6Class("odeboxSimpleDtSolver",
  inherit = odeboxOdeSolver,
  public = list(
    dt = NULL,
    #' @description Constructor method
    #' @param type Character. Solver type (ode_euler)
    #' @param dt Numeric. Fixed time step
    initialize = function(type, dt) {
      # Validate solver type
      if (!type %in% c("ode_euler")) {
        stop("Unknown simple dt solver type: ", type, ". Supported: ode_euler")
      }
      odebox_check_positive(dt, "dt")

      self$type <- type
      self$name <- type
      self$dt <- dt
    },
    #' @description Returns data list for Stan model
    standata = function() {
      # Simple dt solvers only need dt
      list()
    },
    #' @description Returns string representation of the solver
    to_string = function() {
      paste0(self$type, "(dt=", self$dt, ")")
    }
  )
)

odebox_check_positive <- function(x, name) {
  if (!is.numeric(x) || length(x) != 1 || !is.finite(x) || x <= 0) {
    stop(name, " must be a single positive number", call. = FALSE)
  }
}

# Solver constructors for built-in Stan solvers

#' Create ode_rk45 solver
#' @param rel_tol Relative tolerance
#' @param abs_tol Absolute tolerance
#' @param max_num_steps Maximum number of steps
#' @export
odebox_ode_rk45 <- function(rel_tol = 1e-6, abs_tol = 1e-8, max_num_steps = 1000) {
  odeboxStanSolver$new("ode_rk45", rel_tol, abs_tol, max_num_steps)
}

#' Create ode_bdf solver
#' @param rel_tol Relative tolerance
#' @param abs_tol Absolute tolerance
#' @param max_num_steps Maximum number of steps
#' @export
odebox_ode_bdf <- function(rel_tol = 1e-10, abs_tol = 1e-10, max_num_steps = 1e8) {
  odeboxStanSolver$new("ode_bdf", rel_tol, abs_tol, max_num_steps)
}

#' Create ode_adams solver
#' @param rel_tol Relative tolerance
#' @param abs_tol Absolute tolerance
#' @param max_num_steps Maximum number of steps
#' @export
odebox_ode_adams <- function(rel_tol = 1e-10, abs_tol = 1e-10, max_num_steps = 1e8) {
  odeboxStanSolver$new("ode_adams", rel_tol, abs_tol, max_num_steps)
}

#' Create ode_ckrk solver
#' @param rel_tol Relative tolerance
#' @param abs_tol Absolute tolerance
#' @param max_num_steps Maximum number of steps
#' @export
odebox_ode_ckrk <- function(rel_tol = 1e-6, abs_tol = 1e-8, max_num_steps = 1000) {
  odeboxStanSolver$new("ode_ckrk", rel_tol, abs_tol, max_num_steps)
}

#' Create ode_euler solver with fixed time step
#' @param dt Time step for integration
#' @export
odebox_ode_euler <- function(dt = 0.1) {
  odeboxSimpleDtSolver$new("ode_euler", dt)
}

# Legacy constructor for backward compatibility
#' Create an ODE solver (legacy function)
#' 
#' Legacy constructor function for creating ODE solvers. Use specific constructors like 
#' \code{odebox_ode_rk45()}, \code{odebox_ode_bdf()}, etc. instead.
#' 
#' @param type Character. Solver type: "ode_rk45", "ode_bdf", "ode_adams", "ode_ckrk", or "ode_euler"
#' @param rel_tol Numeric. Relative tolerance (default: 1e-6)
#' @param abs_tol Numeric. Absolute tolerance (default: 1e-8)
#' @param max_num_steps Numeric. Maximum number of steps (default: 1000)
#' @param dt Numeric. Time step for ode_euler solver (default: 0.1)
#' @return An ODEBox solver object
#' @export
odebox_create_solver <- function(type, rel_tol = 1e-6, abs_tol = 1e-8, max_num_steps = 1000, dt = 0.1) {
  switch(type,
    "ode_rk45" = odebox_ode_rk45(rel_tol, abs_tol, max_num_steps),
    "ode_bdf" = odebox_ode_bdf(rel_tol, abs_tol, max_num_steps),
    "ode_adams" = odebox_ode_adams(rel_tol, abs_tol, max_num_steps),
    "ode_ckrk" = odebox_ode_ckrk(rel_tol, abs_tol, max_num_steps),
    "ode_euler" = odebox_ode_euler(dt),
    stop("Unknown solver type: ", type, ". Supported: ode_rk45, ode_bdf, ode_adams, ode_ckrk, ode_euler")
  )
}
