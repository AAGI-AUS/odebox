# odebox Likelihood Functions
# Simple state-specific likelihood specification

#' Create likelihood specification for ODE model states
#'
#' @param states Named list where each element specifies likelihood for a state variable.
#'               Each state should have: distribution, link, error_prior
#'               Optionally: init_distribution, init_link, init_error_prior
#' 
#' @return A likelihood object for use with odebox_render_stan()
#' @export
#' 
#' @examples
#' likelihood <- odebox_create_likelihood(
#'   states = list(
#'     u = list(
#'       distribution = "lognormal", 
#'       link = "log", 
#'       error_prior = "lognormal(-1, 1)"
#'     ),
#'     v = list(
#'       distribution = "lognormal", 
#'       link = "log", 
#'       error_prior = "lognormal(-1, 1)"
#'     )
#'   )
#' )
#'
odebox_create_likelihood <- function(states) {
  
  # Validate that states is provided and is a list
  if (missing(states) || is.null(states) || !is.list(states)) {
    stop("states must be a named list specifying likelihood for each state variable")
  }
  
  # Validate each state specification
  for (state_name in names(states)) {
    state_spec <- states[[state_name]]
    
    # Check required fields
    if (is.null(state_spec$distribution)) {
      stop(paste("State", state_name, "must specify 'distribution'"))
    }
    if (is.null(state_spec$link)) {
      stop(paste("State", state_name, "must specify 'link'"))
    }
    if (is.null(state_spec$error_prior)) {
      stop(paste("State", state_name, "must specify 'error_prior'"))
    }
    
    # Set defaults for initial values (use same as state if not specified)
    if (is.null(state_spec$init_distribution)) {
      states[[state_name]]$init_distribution <- state_spec$distribution
    }
    if (is.null(state_spec$init_link)) {
      states[[state_name]]$init_link <- state_spec$link
    }
    if (is.null(state_spec$init_error_prior)) {
      states[[state_name]]$init_error_prior <- state_spec$error_prior
    }
  }
  
  # Create and return likelihood object
  likelihood <- list(
    type = "state_specific",
    states = states
  )
  class(likelihood) <- "odebox_likelihood"
  
  return(likelihood)
}