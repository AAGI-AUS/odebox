// ode_euler_template.stan
// Simple Euler solver with fixed time step dt for ODEBox
// Supports both forcing and non-forcing models
//
// Adapted from ode_euler_fixed_num_steps() in odemodeling
// (inst/template_functions.stan), https://github.com/jtimonen/odemodeling,
// Copyright (c) 2021, Juho Timonen, BSD 3-Clause License (see inst/COPYRIGHTS).
// Modified to step with a fixed dt rather than a fixed number of steps.
//
// Placeholders filled by odebox_render_stan():
//   __ODE_FUNCTION_NAME__  name of the model's ODE function
//   __ODEFUN_SIGN__        extra arguments in the signature (forcing data)
//   __ODEFUN_ARGS__        extra arguments passed to the ODE function

array[] vector ode_euler(vector y0, data real t0,
    data array[] real t, data real dt,
    array[] real theta__ODEFUN_SIGN__) {
  int N = size(t);
  int D = num_elements(y0);
  array[N] vector[D] y_sol;
  vector[D] state = y0;
  real current_time = t0;
  real h;

  // For each output time point
  for (n in 1:N) {
    // Step with dt, shortening the last step so that it lands exactly on t[n]
    while (t[n] - current_time > 1e-9 * dt) {
      h = fmin(dt, t[n] - current_time);
      state += h * __ODE_FUNCTION_NAME__(current_time, state, theta__ODEFUN_ARGS__);
      current_time += h;
    }
    current_time = t[n];

    // Store result at output time
    y_sol[n] = state;
  }

  return y_sol;
}
