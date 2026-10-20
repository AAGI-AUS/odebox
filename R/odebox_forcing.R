# odebox_forcing.R
# 
# Forcing functions for odebox package
# Handles time-varying external inputs to ODE systems

#' Create an odebox forcing variable
#'
#' @param name Name of the forcing variable (a valid Stan identifier, used in the Stan code)
#' @param definition Description of the forcing variable
#' @param units Units of the forcing variable
#' @export
odebox_create_forcing <- function(name, definition = NULL, units = NULL) {
  odebox_check_name(name, "Forcing")
  if (is.null(definition)) definition <- paste("External forcing:", name)
  if (is.null(units)) units <- "unspecified"
  
  structure(list(
    name = name,
    definition = definition,
    units = units
  ), class = "odebox_forcing")
}

#' Print method for odebox forcing variables
#' @param x An odebox_forcing object
#' @param ... Additional arguments (unused)
#' @export
print.odebox_forcing <- function(x, ...) {
  cat("odebox Forcing Variable:\n")
  cat("  Name:", x$name, "\n")
  cat("  Definition:", x$definition, "\n")
  cat("  Units:", x$units, "\n")
  invisible(x)
}

#' Prepare forcing data for Stan model with multiple variables
#'
#' @param forcing_times Numeric vector of time points
#' @param ... Named arguments where each name corresponds to a forcing variable
#'   and each value is a numeric vector of the same length as forcing_times
#' @return A list with components for Stan data: N_forcing, N_forcing_vars, 
#'   forcing_times, and forcing_data (matrix)
#' @export
#' @examples
#' # Single forcing variable
#' forcing_data <- odebox_prepare_forcing(c(0, 10, 20), radiation = c(100, 150, 200))
#' 
#' # Multiple forcing variables
#' forcing_data <- odebox_prepare_forcing(
#'   c(0, 10, 20), 
#'   radiation = c(100, 150, 200),
#'   temperature = c(20, 25, 30)
#' )
odebox_prepare_forcing <- function(forcing_times, ...) {
  forcing_vars <- list(...)
  
  if (length(forcing_vars) == 0) {
    stop("At least one forcing variable must be provided")
  }
  
  # Check that all forcing variables have the same length as times
  n_times <- length(forcing_times)
  for (var_name in names(forcing_vars)) {
    if (length(forcing_vars[[var_name]]) != n_times) {
      stop("Forcing variable '", var_name, "' must have same length as forcing_times")
    }
  }
  
  # Always prepare data as matrix [time, variable] - even for single variable
  forcing_data_matrix <- do.call(cbind, forcing_vars)
  
  list(
    N_forcing = n_times,
    N_forcing_vars = length(forcing_vars),
    forcing_times = forcing_times,
    forcing_data = forcing_data_matrix
  )
}
