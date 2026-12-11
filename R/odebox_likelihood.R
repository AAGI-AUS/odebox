# odebox Likelihood Functions
# Simple state-specific likelihood specification

# Links each distribution accepts. The link transforms the ODE state into the
# distribution's location parameter:
#   normal:    y ~ normal(link(z), sigma)
#   lognormal: y ~ lognormal(log(z), sigma), so z is the median
#   gamma:     mean z and coefficient of variation sigma
odebox_supported_links <- list(
  normal = c("identity", "log", "logit", "probit"),
  lognormal = "log",
  gamma = "identity"
)

#' Create likelihood specification for ODE model states
#'
#' Each state's observations follow one of these observation models, where `z`
#' is the ODE solution for the state and `sigma` its measurement error, named
#' `sigma_<state>` in summaries and draws (e.g. `sigma_W`):
#'
#' | distribution | links | model |
#' |---|---|---|
#' | `"normal"` | `"identity"`, `"log"`, `"logit"`, `"probit"` | `y ~ normal(link(z), sigma)` |
#' | `"lognormal"` | `"log"` | `y ~ lognormal(log(z), sigma)`; `z` is the median |
#' | `"gamma"` | `"identity"` | gamma with mean `z` and coefficient of variation `sigma` |
#'
#' With `"log"`, `"logit"` or `"probit"` links on a normal distribution, the
#' observations must be on the transformed scale.
#'
#' The likelihood describes the observations only. The initial state of each
#' state is set in [odebox_create_state()] (`initial`). Values measured at `t0`
#' (the optional `initial_conditions` of [odebox_fit()]) are observations of
#' that initial state, with distribution `initial_distribution` and link
#' `initial_link` (by default the state's own) and the state's `sigma`.
#'
#' @param states Named list with one element per observed state. Each needs
#'   `distribution`, `link` and `sigma_prior` (the prior on `sigma`); optional
#'   are `initial_distribution` and `initial_link`.
#'
#' @return A likelihood object for use with [odebox_fit()]
#' @export
#'
#' @examples
#' likelihood <- odebox_create_likelihood(
#'   states = list(
#'     u = list(
#'       distribution = "lognormal",
#'       link = "log",
#'       sigma_prior = "lognormal(-1, 1)"
#'     ),
#'     v = list(
#'       distribution = "lognormal",
#'       link = "log",
#'       sigma_prior = "lognormal(-1, 1)"
#'     )
#'   )
#' )
#'
odebox_create_likelihood <- function(states) {

  if (missing(states) || is.null(states) || !is.list(states) ||
      is.null(names(states)) || any(names(states) == "")) {
    stop("states must be a named list specifying likelihood for each state variable",
         call. = FALSE)
  }

  for (state_name in names(states)) {
    spec <- states[[state_name]]

    for (field in c("distribution", "link", "sigma_prior")) {
      if (is.null(spec[[field]])) {
        stop("State ", state_name, " must specify '", field, "'", call. = FALSE)
      }
    }

    allowed <- c("distribution", "link", "sigma_prior", "initial_distribution", "initial_link")
    unknown <- setdiff(names(spec), allowed)
    if (length(unknown) > 0) {
      hint <- if (any(grepl("^init", unknown))) {
        " The initial state is set in odebox_create_state(initial = ...)."
      } else ""
      stop("State ", state_name, ": unknown fields ", paste(unknown, collapse = ", "),
           ". Allowed: ", paste(allowed, collapse = ", "), ".", hint, call. = FALSE)
    }

    # Initial values use the state's settings unless given
    spec$initial_distribution <- spec$initial_distribution %||% spec$distribution
    spec$initial_link <- spec$initial_link %||% spec$link

    odebox_check_observation_model(spec$distribution, spec$link, state_name)
    odebox_check_observation_model(spec$initial_distribution, spec$initial_link, state_name,
                                   "initial ")

    states[[state_name]] <- spec
  }

  likelihood <- list(
    type = "state_specific",
    states = states
  )
  class(likelihood) <- "odebox_likelihood"

  likelihood
}

odebox_check_observation_model <- function(distribution, link, state_name, what = "") {
  if (!distribution %in% names(odebox_supported_links)) {
    stop("State '", state_name, "': ", what, "distribution '", distribution,
         "' is not supported. Supported distributions: ",
         paste(names(odebox_supported_links), collapse = ", "), call. = FALSE)
  }
  links <- odebox_supported_links[[distribution]]
  if (!link %in% links) {
    stop("State '", state_name, "': ", what, "distribution '", distribution,
         "' does not support link '", link, "'. Supported links: ",
         paste(links, collapse = ", "), call. = FALSE)
  }
}

# Check that a likelihood covers exactly the model's states
odebox_check_likelihood_states <- function(likelihood, state_names) {
  missing_states <- setdiff(state_names, names(likelihood$states))
  if (length(missing_states) > 0) {
    stop("Likelihood is missing states: ", paste(missing_states, collapse = ", "),
         ". Every model state needs a likelihood.", call. = FALSE)
  }
  unknown_states <- setdiff(names(likelihood$states), state_names)
  if (length(unknown_states) > 0) {
    stop("Likelihood has unknown states: ", paste(unknown_states, collapse = ", "),
         ". Model states: ", paste(state_names, collapse = ", "), call. = FALSE)
  }
}

odebox_link_expression <- function(x, link) {
  switch(link,
    identity = x,
    log = paste0("log(", x, ")"),
    logit = paste0("logit(", x, ")"),
    probit = paste0("inv_Phi(", x, ")")
  )
}

#' Stan sampling statement for one state's observations
#'
#' @param obs Observation expression, e.g. `"y[y_idx[1:N_y[1], 1], 1]"` or
#'   `"y_init[1]"`; a vector of observations contains `:`
#' @param state ODE solution expression, e.g. `"z[y_idx[1:N_y[1], 1], 1]"` or
#'   `"z_init[1]"`
#' @param distribution,link Observation model (see [odebox_create_likelihood()])
#' @param sigma Error parameter expression, e.g. `"sigma_u"`
#' @noRd
odebox_lik_statement <- function(obs, state, distribution, link, sigma) {
  rhs <- switch(distribution,
    normal = paste0("normal(", odebox_link_expression(state, link), ", ", sigma, ")"),
    lognormal = paste0("lognormal(log(", state, "), ", sigma, ")"),
    gamma = if (grepl(":", state, fixed = TRUE)) {
      paste0("gamma(inv_square(", sigma, "), inv_square(", sigma, ") ./ to_vector(", state, "))")
    } else {
      paste0("gamma(inv_square(", sigma, "), inv_square(", sigma, ") / ", state, ")")
    }
  )
  paste0(obs, " ~ ", rhs, ";")
}

#' Stan random-number call matching odebox_lik_statement()
#' @noRd
odebox_rng_call <- function(state, distribution, link, sigma) {
  switch(distribution,
    normal = paste0("normal_rng(", odebox_link_expression(state, link), ", ", sigma, ")"),
    lognormal = paste0("lognormal_rng(log(", state, "), ", sigma, ")"),
    gamma = paste0("gamma_rng(inv_square(", sigma, "), inv_square(", sigma, ") / ", state, ")")
  )
}
