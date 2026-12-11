# Prepare data for odebox Stan models

Builds the data list for the Stan program from
[`odebox_render_stan()`](https://jafernandez01.github.io/odebox/reference/odebox_render_stan.md).
[`odebox_fit()`](https://jafernandez01.github.io/odebox/reference/odebox_fit.md)
calls it for you; use it directly only when running the generated Stan
code yourself.

## Usage

``` r
odebox_prepare_data(
  model,
  data,
  time = "time",
  state_mapping = NULL,
  initial_conditions = NULL,
  forcing_data = NULL,
  forcing_mapping = NULL,
  solver = NULL,
  t0 = 0,
  verbose = TRUE
)
```

## Arguments

- model:

  odebox model object (to extract state and forcing variable names)

- data:

  Data frame with the time column and one column per state. A missing
  value (`NA`) leaves out only that state's observation at that time

- time:

  Name of the time column in `data` (and in `forcing_data`)

- state_mapping:

  Named character vector mapping model state names to columns of `data`,
  when they differ

- initial_conditions:

  Optional named numeric vector of values observed at `t0`. States left
  out or `NA` were not measured at `t0`

- forcing_data:

  Data frame with the time column and one column per forcing variable;
  required when the model has forcing variables

- forcing_mapping:

  Named character vector mapping model forcing names to columns of
  `forcing_data`, when they differ

- solver:

  Optional solver object; its settings (`dt`, or `rel_tol`, `abs_tol`
  and `max_num_steps`) are added to the data list, as the generated Stan
  code reads them from the data

- t0:

  Time of the initial conditions. All observation times must be greater
  than `t0`.

- verbose:

  If `TRUE`, report progress with messages
