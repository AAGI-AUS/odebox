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
#' is the ODE solution for the state and `sigma` its error parameter:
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
#' Each state's initial state (at `t0`) is set by `init`. A number fixes it at
#' that known value, e.g. `init = 0` for thermal time at emergence: it is then
#' not estimated and needs no prior. A Stan prior string, e.g.
#' `init = "normal(0.01, 0.01)"`, makes it a parameter with that prior and
#' bounds `init_constraints`, written like a parameter's constraints. By default it is positive (`"<lower=0>"`), or between 0 and 1
#' when a logit or probit link needs it; use `""` for a state that can be
#' negative. With a lower bound, a prior such as `"normal(0.01, 0.01)"` is
#' truncated at it. Values observed at `t0` (the `initial_conditions` given to
#' [odebox_fit()], optional) enter the likelihood as observations of the initial
#' state, with distribution `init_distribution` and link `init_link` (by default
#' the state's own) and the state's `sigma`.
#'
#' @param states Named list where each element specifies likelihood for a
#'   state variable. Each state needs `distribution`, `link`, `error_prior`
#'   (the prior on `sigma`) and `init` (the initial state: a prior string when it
#'   is estimated, or a number when it is known).
#'   Optional: `init_constraints`, `init_distribution`, `init_link`.
#'   `init_prior` and `init_error_prior`, former names of `init`, are accepted
#'   with a warning.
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
#'       error_prior = "lognormal(-1, 1)",
#'       init = "lognormal(log(30), 1)"
#'     ),
#'     v = list(
#'       distribution = "lognormal",
#'       link = "log",
#'       error_prior = "lognormal(-1, 1)",
#'       init = "lognormal(log(5), 1)"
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

    for (field in c("distribution", "link", "error_prior")) {
      if (is.null(spec[[field]])) {
        stop("State ", state_name, " must specify '", field, "'", call. = FALSE)
      }
    }

    # Former names of `init`, accepted with a warning
    for (old in c("init_prior", "init_error_prior")) {
      if (!is.null(spec[[old]])) {
        warning("State ", state_name, ": '", old, "' is now 'init', which takes the prior on ",
                "the initial state, or its value when it is known", call. = FALSE)
        spec$init <- spec$init %||% spec[[old]]
        spec[[old]] <- NULL
      }
    }
    init <- spec$init
    if (is.null(init)) {
      stop("State ", state_name, " must specify 'init': a prior on its initial state, e.g. ",
           "\"normal(0.01, 0.01)\", or its value when it is known, e.g. 0", call. = FALSE)
    }
    if (is.numeric(init) && length(init) == 1 && is.finite(init)) {
      if (!is.null(spec$init_constraints)) {
        stop("State ", state_name, ": init_constraints apply to an estimated initial state, ",
             "not to a fixed value (init = ", init, ")", call. = FALSE)
      }
      spec$init_fixed <- TRUE
      spec$init_value <- as.numeric(init)
    } else if (is.character(init) && length(init) == 1 && !is.na(init) && nzchar(trimws(init))) {
      spec$init_fixed <- FALSE
      spec$init_prior <- init
    } else {
      stop("State ", state_name, ": 'init' must be a single number (a known initial value) ",
           "or a Stan prior string (an estimated one)", call. = FALSE)
    }

    # Initial values use the state's settings unless given
    spec$init_distribution <- spec$init_distribution %||% spec$distribution
    spec$init_link <- spec$init_link %||% spec$link

    odebox_check_observation_model(spec$distribution, spec$link, state_name)
    odebox_check_observation_model(spec$init_distribution, spec$init_link, state_name, "initial ")

    # Bounds of the initial state, as for a parameter: positive by default, or
    # between 0 and 1 when a logit or probit link needs it
    if (!spec$init_fixed && is.null(spec$init_constraints)) {
      unit_interval <- any(c(spec$link, spec$init_link) %in% c("logit", "probit"))
      spec$init_constraints <- if (unit_interval) "<lower=0, upper=1>" else "<lower=0>"
    }
    if (!spec$init_fixed) odebox_parse_init_constraints(spec$init_constraints, state_name)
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
#' @param sigma Error parameter expression, e.g. `"sigma[1]"`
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
