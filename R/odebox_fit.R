# odebox_fit.R
#
# Fitting workflow: odebox_fit() and its methods (print, summary, predict,
# plot, odebox_stancode, as_draws)

#' Fit an odebox model with Stan
#'
#' Generates the Stan program for the model, prepares the data, compiles the
#' program (reusing a previous compilation of identical code) and samples from
#' the posterior with cmdstanr.
#'
#' Compiled programs are stored in `getOption("odebox.stan_dir")`, a folder in
#' the session's temporary directory by default. Set the option to a permanent
#' folder to reuse compiled models across R sessions.
#'
#' Solver settings are passed to Stan as data, so refitting with different
#' tolerances or Euler step size does not recompile; changing the solver type
#' does.
#'
#' @param model Model from [odebox_create_model()]
#' @param likelihood Likelihood from [odebox_create_likelihood()]
#' @param solver Solver from [odebox_ode_rk45()], [odebox_ode_bdf()],
#'   [odebox_ode_adams()], [odebox_ode_ckrk()] or [odebox_ode_euler()]
#' @param data Data frame with the time column and one column per state. A
#'   missing value (`NA`) leaves out only that state's observation at that time;
#'   rows where every state is missing are dropped. Other columns are ignored
#' @param time Name of the time column in `data` (and in `forcing_data`)
#' @param initial_conditions Optional named numeric vector of values observed
#'   at `t0`. These are measurements, not the initial state itself: the initial
#'   state of each state is set by `initial` in [odebox_create_state()]
#'   (`z0_<state>` when estimated), and a value given here is an observation of it with the same measurement error
#'   as the later observations. Leave a state out (or use `NA`), or leave the
#'   argument out, when it was not measured at `t0`; its initial state is then
#'   informed by its prior and the later data
#' @param forcing_data Data frame with the time column and one column per
#'   forcing variable; required when the model has forcing variables
#' @param state_mapping Named character vector mapping model state names to
#'   columns of `data`, when they differ
#' @param forcing_mapping Named character vector mapping model forcing names to
#'   columns of `forcing_data`, when they differ
#' @param t0 Time of the initial conditions; all observation times must be
#'   greater than `t0`
#' @param init Starting values for the sampler, passed to cmdstanr's
#'   `$sample()`: `NULL` (Stan's default, random values between -2 and 2 on the
#'   unconstrained scale, i.e. 0.13 to 7.4 for a positive parameter), a number,
#'   a list per chain or a function returning a list, e.g.
#'   `function() list(r = 0.03)`; parameters left out start at Stan's default.
#'   These are not the ODE's initial states, which are set by `initial` in
#'   [odebox_create_state()]. A named argument here also stops `init`
#'   from being matched to `initial_conditions`
#' @param verbose If `TRUE`, say when the Stan program is compiled
#' @param ... Arguments passed to cmdstanr's `$sample()`, such as `chains`,
#'   `parallel_chains`, `iter_warmup`, `iter_sampling`, `seed` and `adapt_delta`
#'
#' @return An object of class `odebox_fit`, with methods `print()`,
#'   [summary()][summary.odebox_fit()], [predict()][predict.odebox_fit()],
#'   [plot()][plot.odebox_fit()], [odebox_stancode()] and
#'   [posterior::as_draws()]. The cmdstanr fit is element `fit`.
#'
#' @examples
#' \dontrun{
#' lv <- odebox_create_model(
#'   name = "lv",
#'   states = list(
#'     odebox_create_state("u", "Prey", "individuals", ~ (alpha - beta * v) * u,
#'                         initial = "lognormal(log(30), 1)", initial_constraints = "<lower=0>"),
#'     odebox_create_state("v", "Predator", "individuals", ~ (-gamma + delta * u) * v,
#'                         initial = "lognormal(log(5), 1)", initial_constraints = "<lower=0>")
#'   ),
#'   parameters = list(
#'     odebox_create_parameter("alpha", "Prey growth", "1/year", "normal(1, 0.5)", "<lower=0>"),
#'     odebox_create_parameter("beta", "Predation", "1/year", "normal(0.05, 0.05)", "<lower=0>"),
#'     odebox_create_parameter("gamma", "Predator death", "1/year", "normal(1, 0.5)", "<lower=0>"),
#'     odebox_create_parameter("delta", "Conversion", "1/year", "normal(0.05, 0.05)", "<lower=0>")
#'   )
#' )
#' state_lik <- list(distribution = "lognormal", link = "log", sigma_prior = "lognormal(-1, 1)")
#' lik <- odebox_create_likelihood(list(u = state_lik, v = state_lik))
#'
#' fit <- odebox_fit(lv, lik, odebox_ode_rk45(), data = pelts, time = "year",
#'                   initial_conditions = c(u = 30, v = 4), chains = 4, seed = 1)
#' fit
#' predict(fit, type = "full")
#' plot(fit)
#' }
#' @export
odebox_fit <- function(model, likelihood, solver = odebox_ode_rk45(), data, time = "time",
                       initial_conditions = NULL, forcing_data = NULL, state_mapping = NULL,
                       forcing_mapping = NULL, t0 = 0, init = NULL, verbose = TRUE, ...) {
  if (!inherits(model, "odebox_model")) {
    stop("model must be created with odebox_create_model()", call. = FALSE)
  }
  if (!inherits(likelihood, "odebox_likelihood")) {
    stop("likelihood must be created with odebox_create_likelihood()", call. = FALSE)
  }
  if (!inherits(solver, "odeboxOdeSolver")) {
    stop("solver must be created with odebox_ode_rk45(), odebox_ode_euler(), etc.", call. = FALSE)
  }

  # Check the inputs before CmdStan, so mistakes are reported either way
  stan_data <- odebox_prepare_data(
    model, data, time = time, state_mapping = state_mapping,
    initial_conditions = initial_conditions, forcing_data = forcing_data,
    forcing_mapping = forcing_mapping, solver = solver, t0 = t0, verbose = FALSE
  )
  code <- odebox_render_stan(model, solver, likelihood)
  odebox_require_cmdstan()
  stan_model <- odebox_compile(code, verbose)

  fit <- stan_model$sample(data = stan_data, init = init, ...)

  structure(
    list(
      fit = fit,
      model = model,
      likelihood = likelihood,
      solver = solver,
      stan_data = stan_data,
      data = data,
      forcing_data = forcing_data,
      time = time,
      t0 = t0,
      state_mapping = state_mapping,
      forcing_mapping = forcing_mapping,
      stan_code = code,
      cache = new.env(parent = emptyenv())
    ),
    class = "odebox_fit"
  )
}

odebox_require_cmdstan <- function() {
  if (!requireNamespace("cmdstanr", quietly = TRUE)) {
    stop("The cmdstanr package is required. Install it with\n",
         "  install.packages(\"cmdstanr\", repos = c(\"https://stan-dev.r-universe.dev\", ",
         "getOption(\"repos\")))", call. = FALSE)
  }
  version <- tryCatch(cmdstanr::cmdstan_version(error_on_NA = FALSE), error = function(e) NULL)
  if (is.null(version)) {
    stop("CmdStan is not installed or cannot be found. Install it with ",
         "cmdstanr::install_cmdstan()", call. = FALSE)
  }
}

#' @importFrom stats predict
#' @importFrom utils globalVariables
NULL

# ggplot2 data pronoun used in plot.odebox_fit()
globalVariables(".data")

# Compile Stan code, reusing an existing executable for identical code
odebox_compile <- function(code, verbose = TRUE) {
  dir <- getOption("odebox.stan_dir", file.path(tempdir(), "odebox"))
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  file <- cmdstanr::write_stan_file(code, dir = dir)
  mod <- cmdstanr::cmdstan_model(file, compile = FALSE)
  exe <- tryCatch(mod$exe_file(), error = function(e) "")
  if (verbose && !(length(exe) == 1 && file.exists(exe))) {
    message("Compiling the Stan program (once per model; later fits reuse it)...")
  }
  # The C++ compiler's own warnings come from Stan's libraries, not the model
  mod$compile(quiet = TRUE)
  mod
}

odebox_state_names <- function(model) vapply(model$states, function(s) s$name, character(1))

# Variables to summarise: parameters, initial states (fixed ones are
# constants) and error parameters
odebox_fit_variables <- function(x) {
  odebox_sampled_variables(x)
}

# Parameters of the fitted program, in declaration order, as standalone
# generated quantities need them
odebox_sampled_variables <- function(x) {
  c(vapply(x$model$parameters, function(p) p$name, character(1)), odebox_init_variables(x$model),
    paste0("sigma_", odebox_state_names(x$model)))
}

#' @export
print.odebox_fit <- function(x, ...) {
  m <- x$model
  draws <- x$fit$draws("lp__")
  s <- summary(x)
  n_div <- sum(x$fit$diagnostic_summary(quiet = TRUE)$num_divergent)
  max_rhat <- max(s$rhat, na.rm = TRUE)

  cat("odebox fit of model '", m$name, "'\n", sep = "")
  cat("  States:      ", paste(odebox_state_names(m), collapse = ", "), "\n", sep = "")
  cat("  Parameters:  ", paste(vapply(m$parameters, function(p) p$name, ""), collapse = ", "), "\n",
      sep = "")
  if (odebox_has_forcing(m)) {
    cat("  Forcing:     ", paste(vapply(m$forcing, function(f) f$name, ""), collapse = ", "), "\n",
        sep = "")
  }
  cat("  Solver:      ", x$solver$to_string(), "\n", sep = "")
  cat("  Data:        ", x$stan_data$N, " observation times after t0 = ", x$t0, "\n", sep = "")
  cat("  Sampling:    ", posterior::nchains(draws), " chains, ", posterior::ndraws(draws),
      " draws\n", sep = "")
  cat("  Diagnostics: ", n_div, " divergent transitions, max R-hat ",
      format(max_rhat, digits = 3), "\n", sep = "")
  if (n_div > 0 || max_rhat > 1.01) {
    cat("  Warning: check convergence before using the results",
        if (n_div > 0) " (consider a higher adapt_delta)", "\n", sep = "")
  }
  cat("\n")
  print(s, ...)
  invisible(x)
}

#' Summarise the posterior of an odebox fit
#'
#' @param object An `odebox_fit`
#' @param variables Variables to summarise; by default the model parameters,
#'   estimated initial states (`z0_<state>`, e.g. `z0_W`) and error
#'   parameters (`sigma_<state>`)
#' @param probs Probabilities of the posterior quantiles to report
#' @param ... Unused
#' @return A [posterior::draws_summary] data frame with one row per variable:
#'   mean, SD, quantiles, R-hat and bulk and tail effective sample sizes
#' @export
summary.odebox_fit <- function(object, variables = NULL, probs = c(0.05, 0.95), ...) {
  variables <- variables %||% odebox_fit_variables(object)
  posterior::summarise_draws(
    object$fit$draws(variables = variables),
    "mean", "sd", ~ posterior::quantile2(.x, probs = probs), "rhat", "ess_bulk", "ess_tail"
  )
}

#' Predict from an odebox fit
#'
#' Solves the ODE for every posterior draw at the requested times, and draws
#' new observations from the likelihood. Runs a separate Stan program over the
#' posterior draws (`$generate_quantities()`), compiled the first time it is
#' needed, so predictions can use new times and new forcing data without
#' refitting.
#'
#' @param object An `odebox_fit`
#' @param type `"fitted"` for the observation times, or `"full"` for a daily
#'   (unit-step) grid from `t0` to the end of the data or forcing, including
#'   `t0` itself
#' @param times Optional numeric vector of prediction times (all after `t0`);
#'   overrides `type`'s grid
#' @param newforcing Optional data frame of forcing data to predict with, e.g. a
#'   new season's weather; same columns as the forcing used for fitting
#' @param interval Width of the intervals, between 0 and 1
#' @param ndraws Optional number of posterior draws to use (approximately, by
#'   thinning); all draws by default
#' @param seed Random seed for the new observations
#' @param ... Unused
#'
#' @return A data frame with one row per time and state: the time column (named
#'   as in the data), `state`, `mean`, `lower` and `upper` (posterior mean and
#'   credible interval of the ODE solution), and `pred_lower` and `pred_upper`
#'   (prediction interval for a new observation, which adds observation error).
#'   With a non-identity link, prediction intervals are on the observation scale.
#' @export
predict.odebox_fit <- function(object, type = c("fitted", "full"), times = NULL,
                               newforcing = NULL, interval = 0.9, ndraws = NULL, seed = NULL,
                               ...) {
  type <- match.arg(type)
  if (!is.numeric(interval) || length(interval) != 1 || interval <= 0 || interval >= 1) {
    stop("interval must be a single number between 0 and 1", call. = FALSE)
  }
  model <- object$model
  t0 <- object$t0

  forcing <- newforcing %||% object$forcing_data
  forcing_arrays <- NULL
  if (odebox_has_forcing(model)) {
    forcing_names <- vapply(model$forcing, function(f) f$name, character(1))
    forcing_arrays <- prepare_forcing_arrays(forcing, forcing_names, object$forcing_mapping,
                                             object$time)
  } else if (!is.null(newforcing)) {
    stop("newforcing was given but the model has no forcing variables", call. = FALSE)
  }

  if (is.null(times)) {
    obs_times <- as.numeric(object$stan_data$ts)
    if (type == "fitted") {
      times <- obs_times
    } else {
      end <- max(if (is.null(newforcing)) obs_times, forcing_arrays$forcing_times)
      times <- c(seq(t0, end, by = 1), if (is.null(newforcing)) obs_times)
      times <- times[times > t0]
    }
  }
  times <- sort(unique(as.numeric(times)))
  if (length(times) == 0 || any(times <= t0)) {
    stop("Prediction times must be greater than t0 (", t0, ")", call. = FALSE)
  }

  pred_data <- c(
    list(N_pred = length(times), ts_pred = as.array(times), t0 = t0),
    object$solver$standata(),
    forcing_arrays
  )

  draws <- object$fit$draws(variables = unique(c(odebox_sampled_variables(object), "z_init")))
  n_total <- posterior::ndraws(draws)
  if (!is.null(ndraws) && ndraws < n_total) {
    draws <- posterior::thin_draws(draws, thin = floor(n_total / ndraws))
  }

  if (is.null(object$cache$predict_model)) {
    code <- odebox_render_predict(model, object$solver, object$likelihood)
    object$cache$predict_model <- odebox_compile(code, verbose = FALSE)
  }
  # cmdstanr reports progress on standard output; keep it out of the user's console
  utils::capture.output(
    gq <- object$cache$predict_model$generate_quantities(
      fitted_params = posterior::subset_draws(draws, odebox_sampled_variables(object)),
      data = pred_data, seed = seed
    )
  )

  probs <- c((1 - interval) / 2, 1 - (1 - interval) / 2)
  state_names <- odebox_state_names(model)
  out <- odebox_summarise_predictions(gq$draws(c("z_pred", "y_pred")), times, state_names, probs)

  if (type == "full") {
    # Add t0, where the solution is the initial state
    init <- posterior::bind_draws(posterior::subset_draws(draws, "z_init"), gq$draws("y0_pred"),
                                  along = "variable")
    init <- posterior::rename_variables(init, z_pred = "z_init", y_pred = "y0_pred")
    out <- rbind(odebox_summarise_predictions(init, t0, state_names, probs, init = TRUE), out)
  }

  out <- out[order(match(out$state, state_names), out$time), ]
  rownames(out) <- NULL
  names(out)[names(out) == "time"] <- object$time
  attr(out, "interval") <- interval
  out
}

# Long data frame of posterior summaries from draws of z_pred and y_pred
odebox_summarise_predictions <- function(draws, times, state_names, probs, init = FALSE) {
  m <- posterior::as_draws_matrix(draws)
  index <- function(prefix) {
    cols <- grep(paste0("^", prefix, "\\["), colnames(m), value = TRUE)
    if (init) {
      ij <- cbind(1, as.integer(sub(".*\\[([0-9]+)\\]$", "\\1", cols)))
    } else {
      ij <- cbind(as.integer(sub(".*\\[([0-9]+),.*", "\\1", cols)),
                  as.integer(sub(".*,([0-9]+)\\]$", "\\1", cols)))
    }
    list(cols = cols, key = paste(ij[, 1], ij[, 2]), ij = ij)
  }
  z <- index("z_pred")
  y <- index("y_pred")
  y_cols <- y$cols[match(z$key, y$key)]

  qz <- apply(m[, z$cols, drop = FALSE], 2, stats::quantile, probs = probs, names = FALSE)
  qy <- apply(m[, y_cols, drop = FALSE], 2, stats::quantile, probs = probs, names = FALSE)

  data.frame(
    time = times[z$ij[, 1]],
    state = state_names[z$ij[, 2]],
    mean = colMeans(m[, z$cols, drop = FALSE]),
    lower = qz[1, ],
    upper = qz[2, ],
    pred_lower = qy[1, ],
    pred_upper = qy[2, ],
    stringsAsFactors = FALSE,
    row.names = NULL
  )
}

#' Plot an odebox fit
#'
#' Observed data with the posterior mean of the ODE solution, its credible
#' interval and the prediction interval for new observations, one panel per
#' state, titled with the state's definition. Requires ggplot2.
#'
#' For smooth curves on a fine grid, pass `times`, e.g.
#' `plot(fit, times = seq(0.1, 20, by = 0.1))`.
#'
#' @param x An `odebox_fit`
#' @param type,interval,... Passed to [predict.odebox_fit()]
#' @return A ggplot object
#' @export
plot.odebox_fit <- function(x, type = "full", interval = 0.9, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("plot() needs the ggplot2 package", call. = FALSE)
  }
  state_names <- odebox_state_names(x$model)
  labels <- paste0(vapply(x$model$states, function(s) s$definition, character(1)),
                   " (", state_names, ")")
  pred <- predict(x, type = type, interval = interval, ...)
  names(pred)[names(pred) == x$time] <- "time"
  pred$state <- factor(pred$state, levels = state_names, labels = labels)

  y <- x$stan_data$y
  for (k in seq_len(ncol(y))) {
    y[setdiff(seq_len(nrow(y)), x$stan_data$y_idx[seq_len(x$stan_data$N_y[k]), k]), k] <- NA
  }
  y_init <- as.numeric(x$stan_data$y_init)
  y_init[as.numeric(x$stan_data$y_init_obs) == 0] <- NA
  y <- rbind(y_init, y)
  obs <- data.frame(
    time = rep(c(x$t0, as.numeric(x$stan_data$ts)), times = length(state_names)),
    state = factor(rep(state_names, each = nrow(y)), levels = state_names, labels = labels),
    value = as.numeric(y)
  )
  obs <- obs[!is.na(obs$value), , drop = FALSE]

  pal <- odebox_pal
  pct <- paste0(round(100 * interval), "%")
  ggplot2::ggplot(pred, ggplot2::aes(x = .data$time)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$pred_lower, ymax = .data$pred_upper),
                         fill = pal[["peach"]], alpha = 0.35) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lower, ymax = .data$upper),
                         fill = pal[["coral"]], alpha = 0.4) +
    ggplot2::geom_line(ggplot2::aes(y = .data$mean), colour = pal[["coral"]], linewidth = 0.8) +
    ggplot2::geom_point(data = obs, ggplot2::aes(y = .data$value), size = 1.4,
                        colour = pal[["ink"]]) +
    ggplot2::facet_wrap(~state, scales = "free_y") +
    ggplot2::labs(
      x = x$time, y = NULL,
      caption = paste0("Line: posterior mean of the ODE solution; dark band: ", pct,
                       " credible interval.\nLight band: ", pct,
                       " prediction interval for new observations.")
    ) +
    odebox_theme()
}

#' Stan code of an odebox fit
#'
#' @param x An `odebox_fit`
#' @param type `"fit"` for the program that was sampled, `"predict"` for the
#'   program used by [predict.odebox_fit()]
#' @return The code as a character vector of lines, printed with line breaks
#' @export
odebox_stancode <- function(x, type = c("fit", "predict")) {
  if (!inherits(x, "odebox_fit")) {
    stop("x must be an odebox_fit", call. = FALSE)
  }
  type <- match.arg(type)
  code <- if (type == "fit") x$stan_code else odebox_render_predict(x$model, x$solver, x$likelihood)
  structure(code, class = "odebox_stancode")
}

#' @export
print.odebox_stancode <- function(x, ...) {
  writeLines(unclass(x))
  invisible(x)
}

#' Posterior draws of an odebox fit
#'
#' Methods for the posterior package generics, for use with posterior and
#' bayesplot, e.g. `bayesplot::mcmc_trace(posterior::as_draws_array(fit))`.
#'
#' @param x An `odebox_fit`
#' @param variables Variables to return; all by default
#' @param ... Unused
#' @name as_draws.odebox_fit
NULL

#' @rdname as_draws.odebox_fit
#' @exportS3Method posterior::as_draws
as_draws.odebox_fit <- function(x, variables = NULL, ...) {
  x$fit$draws(variables = variables)
}

#' @rdname as_draws.odebox_fit
#' @exportS3Method posterior::as_draws_array
as_draws_array.odebox_fit <- function(x, variables = NULL, ...) {
  posterior::as_draws_array(x$fit$draws(variables = variables))
}

#' @rdname as_draws.odebox_fit
#' @exportS3Method posterior::as_draws_df
as_draws_df.odebox_fit <- function(x, variables = NULL, ...) {
  posterior::as_draws_df(x$fit$draws(variables = variables))
}
