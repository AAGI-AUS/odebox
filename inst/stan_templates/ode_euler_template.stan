// ode_euler_template.stan
// Simple Euler solver with fixed time step dt for ODEBox
// Supports both forcing and non-forcing models
//
// Adapted from ode_euler_fixed_num_steps() in odemodeling
// (inst/template_functions.stan), https://github.com/jtimonen/odemodeling,
// Copyright (c) 2021, Juho Timonen, BSD 3-Clause License (see inst/COPYRIGHTS).
// Modified to step with a fixed dt rather than a fixed number of steps.

array[] vector ode_euler(vector y0, data real t0,
    data array[] real t, data real dt,
    array[] real theta) {
  int N = size(t);
  int D = num_elements(y0);
  array[N] vector[D] y_sol;
  vector[D] state;
  vector[D] dV_dt;
  real current_time;
  
  // Initialize state
  state = y0;
  current_time = t0;
  
  // For each observation time point
  for(n in 1:N){
    // Integrate from current_time to t[n] using fixed dt steps
    while(current_time < t[n]){
      dV_dt = __ODE_FUNCTION_NAME__(current_time, state, theta);
      for(v in 1:D){
        state[v] += dV_dt[v] * dt;
      }
      current_time += dt;
    }
    
    // Store result at observation time
    y_sol[n] = state;
  }
  
  return y_sol;
}

// Euler solver with forcing variables
array[] vector ode_euler(vector y0, data real t0,
    data array[] real t, data real dt,
    array[] real theta,
    data array[] real forcing_times,
    data array[,] real forcing_data) {
  int N = size(t);
  int D = num_elements(y0);
  array[N] vector[D] y_sol;
  vector[D] state;
  vector[D] dV_dt;
  real current_time;
  
  // Initialize state
  state = y0;
  current_time = t0;
  
  // For each observation time point
  for(n in 1:N){
    // Integrate from current_time to t[n] using fixed dt steps
    while(current_time < t[n]){
      dV_dt = __ODE_FUNCTION_NAME__(current_time, state, theta, forcing_times, forcing_data);
      for(v in 1:D){
        state[v] += dV_dt[v] * dt;
      }
      current_time += dt;
    }
    
    // Store result at observation time
    y_sol[n] = state;
  }
  
  return y_sol;
}
