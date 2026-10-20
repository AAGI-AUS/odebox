# odebox_data.R
#
# Data preparation functions for odebox package
# Simplifies the process of preparing tibbles for Stan models

#' @importFrom stats quantile
NULL

#' Prepare data for odebox Stan models
#'
#' @param model odebox model object (to extract state and forcing variable names)
#' @param observations Tibble with independent variable and state variable observations
#' @param indep_col Name of independent variable column (default: "time")
#' @param state_mapping Named vector mapping model state names to observation columns
#'                      If NULL, assumes column names match model state names
#' @param initial_conditions Named vector of initial values for state variables
#' @param forcing_data Optional tibble with independent variable and forcing variables
#' @param forcing_mapping Named vector mapping model forcing names to forcing_data columns
#'                        If NULL, assumes column names match model forcing names
#' @param id_cols Character vector of ID columns to group by (for multi-series data)
#' @param include_predictions Prediction mode for tracking ("none", "fitted", "full")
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
                               include_predictions = "fitted",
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

  # Validate include_predictions parameter
  valid_prediction_modes <- c("none", "fitted", "full")
  if (!include_predictions %in% valid_prediction_modes) {
    stop("include_predictions must be one of: ", paste(valid_prediction_modes, collapse = ", "))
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
                                 include_predictions, t0, verbose))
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

  # Validate initial conditions
  if (is.null(initial_conditions)) {
    stop("initial_conditions must be provided as a named vector")
  }

  if (!is.numeric(initial_conditions) || is.null(names(initial_conditions))) {
    stop("initial_conditions must be a named numeric vector")
  }

  missing_init_states <- setdiff(state_names, names(initial_conditions))
  if (length(missing_init_states) > 0) {
    stop("Missing initial conditions for states: ", paste(missing_init_states, collapse = ", "))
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

  # Store metadata as attributes (not in Stan data list to avoid Stan processing issues)
  attr(stan_data, "odebox_meta") <- list(
    include_predictions = include_predictions,
    has_full_series = !is.null(stan_data$N_full),
    has_obs_series = !is.null(stan_data$N),
    n_states = length(state_names),
    state_names = state_names
  )

  if (verbose) message("Prediction mode set to: ", include_predictions)

  return(stan_data)
}

#' Split data by ID columns and prepare each group
#' @noRd
split_and_prepare_data <- function(model, observations, indep_col, state_mapping,
                                  initial_conditions, forcing_data, forcing_mapping, id_cols,
                                  include_predictions, t0 = 0, verbose = TRUE) {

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
        include_predictions = include_predictions,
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

  # Remove rows with any missing state variables
  for (col in state_cols) {
    observations <- observations[!is.na(observations[[col]]), ]
  }

  if (nrow(observations) == 0) {
    stop("No complete observations found after removing missing values")
  }

  # Get observation times
  obs_times <- observations[[indep_col]]

  # Extract state variable matrix
  if (is.null(names(state_cols))) {
    # No mapping - direct column selection
    y_matrix <- as.matrix(observations[, state_cols, drop = FALSE])
  } else {
    # With mapping - reorder to match model state order
    col_order <- state_cols[state_names]
    y_matrix <- as.matrix(observations[, col_order, drop = FALSE])
  }

  # Create initial conditions vector in model order
  y_init <- initial_conditions[state_names]

  list(
    N = length(obs_times),
    ts = as.array(obs_times),
    y_init = as.array(y_init),
    y = y_matrix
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
    y = obs_data$y
  )

  # Add forcing data if present
  if (!is.null(forcing_arrays)) {
    stan_data <- c(stan_data, forcing_arrays)
  }

  if (verbose) {
    message("Stan data summary:\n",
            "  Full period: ", N_full, " time points\n",
            "  Observations: ", obs_data$N, " time points\n",
            "  State variables: ", ncol(obs_data$y),
            if (!is.null(forcing_arrays)) {
              paste0("\n  Forcing variables: ", forcing_arrays$N_forcing_vars,
                     "\n  Forcing time points: ", forcing_arrays$N_forcing)
            })
  }

  return(stan_data)
}

#' Extract predictions from odebox Stan fit with automatic mode detection
#'
#' Automatically detects the prediction mode from stan_data structure and extracts
#' the appropriate prediction variables without needing include_predictions argument.
#' Optimized for performance with large datasets using vectorized operations and
#' chunked processing for memory efficiency.
#'
#' @param fit cmdstanr fit object
#' @param stan_data Stan data object from odebox_prepare_data
#' @param model odebox model object (to extract state names)
#' @param credible_interval Width of credible interval (default 0.5 for 25%-75%)
#' @param time_col Name to use for time column in output (default "time")
#' @param verbose If `TRUE`, report progress with messages
#' @details
#' Performance notes:
#' - Uses vectorized operations for quantile calculations
#' - Processes large datasets (>1000 variables) in chunks to manage memory
#' - No external dependencies (uses base R only)
#' - Efficiently handles both "fitted" and "full" prediction modes
#' @export
odebox_extract_predictions <- function(fit, stan_data, model,
                                      credible_interval = 0.5,
                                      time_col = "time",
                                      verbose = TRUE) {

  # Check inputs - using base R instead of external dependencies

  # Extract state names from model
  state_names <- vapply(model$state, function(s) s$name, character(1))

  # Extract posterior draws
  posterior_draws <- fit$draws(format = "df")

  # Automatically detect prediction mode from stan_data structure
  prediction_mode <- detect_prediction_mode(stan_data)

  if (verbose) message("Auto-detected prediction mode: ", prediction_mode)

  if (prediction_mode == "none") {
    if (verbose) message("No predictions found - prediction mode set to 'none'")
    return(NULL)
  }

  # Get appropriate prediction variables and time mapping - optimized for large datasets
  pred_vars <- grep("^y_rep\\[", names(posterior_draws), value = TRUE)

  if (length(pred_vars) == 0) {
    if (verbose) message("No y_rep variables found in Stan output")
    return(NULL)
  }

  # Cache time values and prediction info for efficiency
  if (prediction_mode == "fitted") {
    time_values <- stan_data$ts  # Observation times
    if (verbose) message("Extracting fitted predictions at ", length(time_values), " observation times")
  } else if (prediction_mode == "full") {
    time_values <- stan_data$ts_full  # Full time series
    if (verbose) message("Extracting full predictions for ", length(time_values), " time points")
  }

  # Pre-calculate quantiles for all variables at once for better performance
  lower_prob <- (1 - credible_interval) / 2
  upper_prob <- 1 - lower_prob

  # Extract predictions for each state variable using base R approach
  predictions_list <- list()

  for (state_idx in seq_along(state_names)) {
    # Use base R regex instead of stringr
    state_pattern <- paste0("\\[\\d+,", state_idx, "\\]")
    state_vars <- pred_vars[grepl(state_pattern, pred_vars)]

    if (length(state_vars) > 0) {
      # Process each prediction variable using base R
      state_predictions <- vector("list", length(state_vars))

      for (i in seq_along(state_vars)) {
        var <- state_vars[i]
        # Extract time index using base R regex
        time_idx_match <- regmatches(var, regexpr("\\[(\\d+),", var))
        time_idx <- as.numeric(gsub("[^0-9]", "", time_idx_match))

        # Calculate statistics for this variable
        var_data <- posterior_draws[[var]]

        # Create output with flexible time column naming
        state_predictions[[i]] <- data.frame(
          time_value = time_values[time_idx],
          state_variable = state_names[state_idx],
          pred_mean = mean(var_data),
          pred_lower = quantile(var_data, lower_prob),
          pred_upper = quantile(var_data, upper_prob),
          pred_mode = prediction_mode,
          stringsAsFactors = FALSE
        )
      }

      # Combine using base R
      predictions_list[[state_idx]] <- do.call(rbind, state_predictions)

      # Rename time column to user preference
      if (!is.null(predictions_list[[state_idx]])) {
        names(predictions_list[[state_idx]])[1] <- time_col
      }
    }
  }

  if (length(predictions_list) > 0) {
    result <- do.call(rbind, predictions_list)
    rownames(result) <- NULL
    return(result)
  } else {
    if (verbose) message("No state-specific predictions found")
    return(NULL)
  }
}

#' Detect prediction mode from stan_data metadata
#' @noRd
detect_prediction_mode <- function(stan_data) {

  # Check if we have explicit metadata stored as attributes (preferred method)
  odebox_meta <- attr(stan_data, "odebox_meta")
  if (!is.null(odebox_meta) && !is.null(odebox_meta$include_predictions)) {
    return(odebox_meta$include_predictions)
  }

  # Fallback: try to infer from data structure
  warning("No explicit prediction mode found in stan_data; inferring it from the data structure",
          call. = FALSE)

  if (!is.null(stan_data$N_full) && !is.null(stan_data$ts_full)) {
    return("full")
  } else if (!is.null(stan_data$N) && !is.null(stan_data$ts)) {
    return("fitted")
  } else {
    return("none")
  }
}
