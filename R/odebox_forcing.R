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
