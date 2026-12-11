# odebox_data.R
#
# Data preparation functions for odebox package
# Simplifies the process of preparing tibbles for Stan models

#' Prepare data for odebox Stan models
#'
#' Builds the data list for the Stan program from [odebox_render_stan()].
#' [odebox_fit()] calls it for you; use it directly only when running the
#' generated Stan code yourself.
#'
#' @param model odebox model object (to extract state and forcing variable names)
#' @param observations Tibble with independent variable and state variable observations
#' @param indep_col Name of independent variable column (default: "time")
#' @param state_mapping Named vector mapping model state names to observation columns
#'                      If NULL, assumes column names match model state names
#' @param initial_conditions Optional named numeric vector of values observed at
#'   `t0`. States left out or `NA` were not measured at `t0`
#' @param forcing_data Optional tibble with independent variable and forcing variables
#' @param forcing_mapping Named vector mapping model forcing names to forcing_data columns
#'                        If NULL, assumes column names match model forcing names
#' @param id_cols Character vector of ID columns to group by (for multi-series data)
#' @param solver Optional solver object; its settings (`dt`, or `rel_tol`,
#'   `abs_tol` and `max_num_steps`) are added to the data list, as the
#'   generated Stan code reads them from the data
#' @param t0 Time of the initial conditions. All observation times must be
#'   greater than `t0`.
#' @param verbose If `TRUE`, report progress with messages
#' @export
odebox_prepare_data <- function(model,
                               observations,
                               indep_col = "time",
                               state_mapping = NULL,
                               initial_conditions = NULL,
                               forcing_data = NULL,
                               forcing_mapping = NULL,
                               id_cols = NULL,
                               solver = NULL,
                               t0 = 0,
                               verbose = TRUE) {

  # Validate inputs
  if (!inherits(model, "odebox_model")) {
    stop("model must be an odebox model object created with odebox_create_model()")
  }

  if (!is.data.frame(observations)) {
    stop("observations must be a data frame or tibble")
  }

  if (!indep_col %in% names(observations)) {
    stop("Independent variable column '", indep_col, "' not found in observations")
  }

  if (!is.null(solver) && !inherits(solver, "odeboxOdeSolver")) {
    stop("solver must be created with odebox_ode_rk45(), odebox_ode_euler(), etc.", call. = FALSE)
  }

  # Extract state and forcing variable names from model
  state_names <- vapply(model$state, function(s) s$name, character(1))
  forcing_names <- if (!is.null(model$forcing)) {
    vapply(model$forcing, function(f) f$name, character(1))
  } else {
    character(0)
  }

  if (verbose) {
    message("Model expects state variables: ", paste(state_names, collapse = ", "))
    if (length(forcing_names) > 0) {
      message("Model expects forcing variables: ", paste(forcing_names, collapse = ", "))
    }
  }

  # Handle grouping by ID columns
  if (!is.null(id_cols)) {
    # Validate ID columns exist
    missing_id_cols <- setdiff(id_cols, names(observations))
    if (length(missing_id_cols) > 0) {
      stop("ID columns not found in observations: ", paste(missing_id_cols, collapse = ", "))
    }

    # Split data by ID combinations and recursively call function
    return(split_and_prepare_data(model, observations, indep_col, state_mapping,
                                 initial_conditions, forcing_data, forcing_mapping, id_cols,
                                 solver, t0, verbose))
  }

  # Map state variable columns
  if (is.null(state_mapping)) {
    # Auto-detect: use model state names directly
    state_cols <- state_names
    # Check if all state columns exist in observations
    missing_states <- setdiff(state_names, names(observations))
    if (length(missing_states) > 0) {
      stop("State variable columns not found in observations: ", paste(missing_states, collapse = ", "),
           "\nConsider using state_mapping to map model names to observation column names")
    }
  } else {
    # Use explicit mapping
    if (!is.character(state_mapping) || is.null(names(state_mapping))) {
      stop("state_mapping must be a named character vector")
    }

    # Validate all model states are mapped
    missing_mapped_states <- setdiff(state_names, names(state_mapping))
    if (length(missing_mapped_states) > 0) {
      stop("Missing state mappings for: ", paste(missing_mapped_states, collapse = ", "))
    }

    # Validate all mapped columns exist in observations
    missing_obs_cols <- setdiff(state_mapping, names(observations))
    if (length(missing_obs_cols) > 0) {
      stop("Mapped state columns not found in observations: ", paste(missing_obs_cols, collapse = ", "))
    }

    state_cols <- state_mapping
  }

  # Observed values at t0: optional. A state left out or NA was not measured at
  # t0; its initial state is then informed by its prior and the later data
  if (is.null(initial_conditions)) initial_conditions <- stats::setNames(numeric(0), character(0))
  if (!is.numeric(initial_conditions) || (length(initial_conditions) > 0 && is.null(names(initial_conditions)))) {
    stop("initial_conditions must be a named numeric vector of values observed at t0",
         call. = FALSE)
  }
  unknown_init <- setdiff(names(initial_conditions), state_names)
  if (length(unknown_init) > 0) {
    stop("initial_conditions has unknown states: ", paste(unknown_init, collapse = ", "),
         call. = FALSE)
  }

  # Auto-determine full range from forcing data or observations with better validation
  if (!is.null(forcing_data)) {
    if (!indep_col %in% names(forcing_data)) {
      stop("Independent variable column '", indep_col, "' not found in forcing_data")
    }

    full_range <- range(forcing_data[[indep_col]], na.rm = TRUE)
    if (any(!is.finite(full_range))) {
      stop("Invalid time range in forcing_data - contains non-finite values")
    }
    if (verbose) message("Using forcing data range for full period: ", full_range[1], " to ", full_range[2])
  } else {
    full_range <- range(observations[[indep_col]], na.rm = TRUE)
    if (any(!is.finite(full_range))) {
      stop("Invalid time range in observations - contains non-finite values")
    }
    if (verbose) message("Using observation range for full period: ", full_range[1], " to ", full_range[2])
  }

  # Validate time range makes sense
  if (full_range[2] <= full_range[1]) {
    stop("Invalid time range: end time must be greater than start time")
  }

  # Create full time sequence with bounds checking
  time_span <- full_range[2] - full_range[1]
  if (time_span > 10000) {
    warning("Very large time span detected (", time_span, " units). Consider using a coarser time step.")
  }

  if (!is.numeric(t0) || length(t0) != 1 || !is.finite(t0)) {
    stop("t0 must be a single finite number", call. = FALSE)
  }

  # Unit-spaced grid plus every observation time, strictly after t0 (Stan requires this)
  obs_times <- observations[[indep_col]][!is.na(observations[[indep_col]])]
  ts_full <- sort(unique(c(seq(from = full_range[1], to = full_range[2], by = 1), obs_times)))
  ts_full <- ts_full[ts_full > t0]
  N_full <- length(ts_full)

  if (verbose) message("Generated time series with ", N_full, " time points")

  # Handle forcing data if provided
  forcing_arrays <- NULL
  if (!is.null(forcing_data) && length(forcing_names) > 0) {
    forcing_arrays <- prepare_forcing_arrays(forcing_data, forcing_names, forcing_mapping,
                                            indep_col, ts_full)
  } else if (length(forcing_names) > 0) {
    stop("Model expects forcing variables but no forcing_data provided")
  }

  # Prepare observation data
  obs_data <- prepare_observation_data(observations, indep_col, state_names, state_cols,
                                      initial_conditions, ts_full)

  if (any(obs_data$ts <= t0)) {
    stop("All observation times must be greater than t0 (", t0, "), the time of the initial ",
         "conditions. Earliest observation time: ", min(obs_data$ts),
         ". Set t0 to a time before the first observation.", call. = FALSE)
  }
  obs_data$t0 <- t0
  obs_data$obs_idx <- as.array(match(obs_data$ts, ts_full))

  # Create Stan data structure
  stan_data <- create_stan_data_structure(obs_data, forcing_arrays, N_full, ts_full, verbose)

  if (!is.null(solver)) {
    stan_data <- c(stan_data, solver$standata())
  }

  stan_data
}

#' Split data by ID columns and prepare each group
#' @noRd
split_and_prepare_data <- function(model, observations, indep_col, state_mapping,
                                  initial_conditions, forcing_data, forcing_mapping, id_cols,
                                  solver = NULL, t0 = 0, verbose = TRUE) {

  # Create grouping combinations - use base R instead of dplyr
  obs_groups <- unique(observations[, id_cols, drop = FALSE])
  obs_groups <- obs_groups[do.call(order, obs_groups), , drop = FALSE]

  result_list <- list()

  if (nrow(obs_groups) > 0) {
    for (i in seq_len(nrow(obs_groups))) {
      # Create group identifier
      group_values <- obs_groups[i, , drop = FALSE]
      group_name <- paste(group_values, collapse = "_")

      if (verbose) message("Preparing data for group: ", group_name)

      # Filter observations for this group
      group_obs <- observations
      for (col in id_cols) {
        group_obs <- group_obs[group_obs[[col]] == group_values[[col]], ]
      }

      # Filter forcing data if provided
      group_forcing <- forcing_data
      if (!is.null(forcing_data)) {
        for (col in id_cols) {
          if (col %in% names(forcing_data)) {
            group_forcing <- group_forcing[group_forcing[[col]] == group_values[[col]], ]
          }
        }
      }

      # Recursively call main function for this group
      group_result <- odebox_prepare_data(
        model = model,
        observations = group_obs,
        indep_col = indep_col,
        state_mapping = state_mapping,
        initial_conditions = initial_conditions,
        forcing_data = group_forcing,
        forcing_mapping = forcing_mapping,
        id_cols = NULL,  # Remove ID columns for recursive call
        solver = solver,
        t0 = t0,
        verbose = verbose
      )

      result_list[[group_name]] <- group_result
    }
  }

  return(result_list)
}

#' Prepare forcing arrays for Stan
#' @noRd
prepare_forcing_arrays <- function(forcing_data, forcing_names, forcing_mapping,
                                  indep_col, ts_full) {

  # Map forcing variable columns
  if (is.null(forcing_mapping)) {
    # Auto-detect: use forcing names directly
    forcing_cols <- forcing_names
    missing_forcing <- setdiff(forcing_names, names(forcing_data))
    if (length(missing_forcing) > 0) {
      stop("Forcing variable columns not found in forcing_data: ", paste(missing_forcing, collapse = ", "),
           "\nConsider using forcing_mapping to map model names to forcing_data column names")
    }
  } else {
    # Use explicit mapping
    if (!is.character(forcing_mapping) || is.null(names(forcing_mapping))) {
      stop("forcing_mapping must be a named character vector")
    }

    missing_mapped_forcing <- setdiff(forcing_names, names(forcing_mapping))
    if (length(missing_mapped_forcing) > 0) {
      stop("Missing forcing mappings for: ", paste(missing_mapped_forcing, collapse = ", "))
    }

    missing_forcing_cols <- setdiff(forcing_mapping, names(forcing_data))
    if (length(missing_forcing_cols) > 0) {
      stop("Mapped forcing columns not found in forcing_data: ", paste(missing_forcing_cols, collapse = ", "))
    }

    forcing_cols <- forcing_mapping
  }

  # Sort forcing data by independent variable
  forcing_data <- forcing_data[order(forcing_data[[indep_col]]), ]

  # Extract forcing arrays
  forcing_times <- forcing_data[[indep_col]]
  forcing_matrix <- as.matrix(forcing_data[, forcing_cols, drop = FALSE])

  # If using mapping, reorder columns to match model order
  if (!is.null(forcing_mapping)) {
    # Reorder to match forcing_names order
    col_order <- forcing_mapping[forcing_names]
    forcing_matrix <- forcing_matrix[, col_order, drop = FALSE]
  }

  list(
    N_forcing = length(forcing_times),
    N_forcing_vars = length(forcing_names),
    forcing_times = as.array(forcing_times),
    forcing_data = forcing_matrix
  )
}

#' Prepare observation data for Stan
#' @noRd
prepare_observation_data <- function(observations, indep_col, state_names, state_cols,
                                    initial_conditions, ts_full) {

  # Sort observations by independent variable and remove NA times
  observations <- observations[order(observations[[indep_col]]), ]
  observations <- observations[!is.na(observations[[indep_col]]), ]

  # Keep rows where at least one state was observed: a state missing on a row
  # leaves that row out of its own likelihood only, not the others'
  observed <- !is.na(as.matrix(observations[, unname(state_cols), drop = FALSE]))
  observations <- observations[rowSums(observed) > 0, , drop = FALSE]

  if (nrow(observations) == 0) {
    stop("No observations found: every state value is missing")
  }

  # Get observation times
  obs_times <- observations[[indep_col]]

  # Extract state variable matrix, in model state order
  col_order <- if (is.null(names(state_cols))) state_cols else state_cols[state_names]
  y_matrix <- as.matrix(observations[, unname(col_order), drop = FALSE])
  storage.mode(y_matrix) <- "double"
  colnames(y_matrix) <- state_names

  # Rows observed for each state, padded with 0 (Stan data cannot be NA)
  observed <- !is.na(y_matrix)
  N_y <- colSums(observed)
  y_idx <- matrix(0L, nrow(y_matrix), ncol(y_matrix))
  for (k in seq_len(ncol(y_matrix))) {
    rows <- which(observed[, k])
    y_idx[seq_along(rows), k] <- rows
  }
  y_matrix[!observed] <- 0

  # Create initial conditions vector in model order
  y_init <- stats::setNames(rep(NA_real_, length(state_names)), state_names)
  given <- intersect(names(initial_conditions), state_names)
  y_init[given] <- initial_conditions[given]
  y_init_obs <- as.integer(!is.na(y_init))
  y_init[is.na(y_init)] <- 0

  list(
    N = length(obs_times),
    ts = as.array(obs_times),
    y_init = as.array(unname(y_init)),
    y_init_obs = as.array(y_init_obs),
    y = unname(y_matrix),
    N_y = as.array(unname(as.integer(N_y))),
    y_idx = y_idx
  )
}

#' Create final Stan data structure
#' @noRd
create_stan_data_structure <- function(obs_data, forcing_arrays, N_full, ts_full, verbose = TRUE) {

  # Base Stan data structure
  stan_data <- list(
    # Full period
    N_full = N_full,
    ts_full = as.array(ts_full),

    # Observations
    N = obs_data$N,
    ts = obs_data$ts,
    obs_idx = obs_data$obs_idx,
    t0 = obs_data$t0,
    y_init = obs_data$y_init,
    y_init_obs = obs_data$y_init_obs,
    y = obs_data$y,
    N_y = obs_data$N_y,
    y_idx = obs_data$y_idx
  )

  # Add forcing data if present
  if (!is.null(forcing_arrays)) {
    stan_data <- c(stan_data, forcing_arrays)
  }

  if (verbose) {
    message("Stan data summary:\n",
            "  Full period: ", N_full, " time points\n",
            "  Observations: ", obs_data$N, " time points\n",
            "  State variables: ", ncol(obs_data$y), " (observed values per state: ",
            paste(obs_data$N_y, collapse = ", "), ")",
            if (!is.null(forcing_arrays)) {
              paste0("\n  Forcing variables: ", forcing_arrays$N_forcing_vars,
                     "\n  Forcing time points: ", forcing_arrays$N_forcing)
            })
  }

  return(stan_data)
}
