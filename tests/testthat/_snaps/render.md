# generated Stan code is stable

    Code
      writeLines(render(lv_model(), odebox_ode_rk45(), lv_likelihood()))
    Output
      functions {
        vector lv(real t, // time
                     vector z, // system state {Prey, Predator}
                     array[] real theta) { // parameters
          real u = z[1]; // Prey
          real v = z[2]; // Predator
      
          real alpha = theta[1];
          real beta = theta[2];
          real gamma = theta[3];
          real delta = theta[4];
      
          vector[2] dzdt;
          dzdt[1] = (alpha - beta * v) * u;
          dzdt[2] = (-gamma + delta * u) * v;
          return dzdt;
        }
      }
      
      data {
        int<lower=0> N; // number of time points
        array[N] real ts; // time points
        real t0; // time of the initial conditions
        array[2] real y_init; // observations at t0 (0 where not measured)
        array[2] int<lower=0, upper=1> y_init_obs; // 1 if measured at t0
        array[N, 2] real y; // observed data (0 where missing)
        array[2] int<lower=0, upper=N> N_y; // observed values per state
        array[N, 2] int<lower=0, upper=N> y_idx; // rows observed for each state
        // Solver settings
        real<lower=0> rel_tol; // relative tolerance
        real<lower=0> abs_tol; // absolute tolerance
        int<lower=1> max_num_steps; // maximum number of solver steps
      }
      
      parameters {
        real<lower=0> alpha;
        real<lower=0> beta;
        real<lower=0> gamma;
        real<lower=0> delta;
        vector<lower=0>[2] z_init; // initial state
        array[2] real<lower=0> sigma; // measurement errors
      }
      
      transformed parameters {
        array[4] real theta = {alpha, beta, gamma, delta};
        array[N] vector[2] sol = ode_rk45_tol(lv, z_init, t0, ts, rel_tol, abs_tol, max_num_steps, theta);
        array[N, 2] real z;
        for (i_time in 1:N) {
          for (i_state in 1:2) {
            z[i_time, i_state] = sol[i_time][i_state];
          }
        }
      }
      
      model {
        // Priors
        alpha ~ normal(1, 0.5);
        beta ~ normal(0.05, 0.05);
        gamma ~ normal(1, 0.5);
        delta ~ normal(0.05, 0.05);
      
        // Likelihood
        sigma[1] ~ lognormal(-1, 1);
        sigma[2] ~ lognormal(-1, 1);
      
        // Initial condition priors and likelihood
        z_init[1] ~ lognormal(log(30), 1);
        if (y_init_obs[1]) y_init[1] ~ lognormal(log(z_init[1]), sigma[1]);
        z_init[2] ~ lognormal(log(5), 1);
        if (y_init_obs[2]) y_init[2] ~ lognormal(log(z_init[2]), sigma[2]);
      
        // Observation likelihood
        y[y_idx[1:N_y[1], 1], 1] ~ lognormal(log(z[y_idx[1:N_y[1], 1], 1]), sigma[1]);
        y[y_idx[1:N_y[2], 2], 2] ~ lognormal(log(z[y_idx[1:N_y[2], 2], 2]), sigma[2]);
      }
      
      generated quantities {
        array[2] real y_init_rep;
        array[N, 2] real y_rep;
      
        // u
        y_init_rep[1] = lognormal_rng(log(z_init[1]), sigma[1]);
        for (i_time in 1:N) {
          y_rep[i_time, 1] = lognormal_rng(log(z[i_time, 1]), sigma[1]);
        }
      
        // v
        y_init_rep[2] = lognormal_rng(log(z_init[2]), sigma[2]);
        for (i_time in 1:N) {
          y_rep[i_time, 2] = lognormal_rng(log(z[i_time, 2]), sigma[2]);
        }
      }

---

    Code
      writeLines(render(lv_model(), odebox_ode_bdf(), lv_likelihood(), "full"))
    Output
      functions {
        vector lv(real t, // time
                     vector z, // system state {Prey, Predator}
                     array[] real theta) { // parameters
          real u = z[1]; // Prey
          real v = z[2]; // Predator
      
          real alpha = theta[1];
          real beta = theta[2];
          real gamma = theta[3];
          real delta = theta[4];
      
          vector[2] dzdt;
          dzdt[1] = (alpha - beta * v) * u;
          dzdt[2] = (-gamma + delta * u) * v;
          return dzdt;
        }
      }
      
      data {
        // Full period for ODE solution and predictions
        int<lower=0> N_full; // total time points
        array[N_full] real ts_full; // full time sequence
        // Observations (subset of full period)
        int<lower=0> N; // number of observations
        array[N] real ts; // observation time points
        array[N] int<lower=1, upper=N_full> obs_idx; // position of each observation in ts_full
        real t0; // time of the initial conditions
        array[2] real y_init; // observations at t0 (0 where not measured)
        array[2] int<lower=0, upper=1> y_init_obs; // 1 if measured at t0
        array[N, 2] real y; // observed data (0 where missing)
        array[2] int<lower=0, upper=N> N_y; // observed values per state
        array[N, 2] int<lower=0, upper=N> y_idx; // rows observed for each state
        // Solver settings
        real<lower=0> rel_tol; // relative tolerance
        real<lower=0> abs_tol; // absolute tolerance
        int<lower=1> max_num_steps; // maximum number of solver steps
      }
      
      parameters {
        real<lower=0> alpha;
        real<lower=0> beta;
        real<lower=0> gamma;
        real<lower=0> delta;
        vector<lower=0>[2] z_init; // initial state
        array[2] real<lower=0> sigma; // measurement errors
      }
      
      transformed parameters {
        array[4] real theta = {alpha, beta, gamma, delta};
      
        // Solve ODE for FULL period
        array[N_full] vector[2] sol = ode_bdf_tol(lv, z_init, t0, ts_full, rel_tol, abs_tol, max_num_steps, theta);
      
        // Extract solutions at observation times
        array[N, 2] real z;
        for (i_time in 1:N) {
          for (i_state in 1:2) {
            z[i_time, i_state] = sol[obs_idx[i_time]][i_state];
          }
        }
      }
      
      model {
        // Priors
        alpha ~ normal(1, 0.5);
        beta ~ normal(0.05, 0.05);
        gamma ~ normal(1, 0.5);
        delta ~ normal(0.05, 0.05);
      
        // Likelihood
        sigma[1] ~ lognormal(-1, 1);
        sigma[2] ~ lognormal(-1, 1);
      
        // Initial condition priors and likelihood
        z_init[1] ~ lognormal(log(30), 1);
        if (y_init_obs[1]) y_init[1] ~ lognormal(log(z_init[1]), sigma[1]);
        z_init[2] ~ lognormal(log(5), 1);
        if (y_init_obs[2]) y_init[2] ~ lognormal(log(z_init[2]), sigma[2]);
      
        // Observation likelihood
        y[y_idx[1:N_y[1], 1], 1] ~ lognormal(log(z[y_idx[1:N_y[1], 1], 1]), sigma[1]);
        y[y_idx[1:N_y[2], 2], 2] ~ lognormal(log(z[y_idx[1:N_y[2], 2], 2]), sigma[2]);
      }
      
      generated quantities {
        array[2] real y_init_rep;
        array[N_full, 2] real y_rep;   // Predictions for full period
      
        // u
        y_init_rep[1] = lognormal_rng(log(z_init[1]), sigma[1]);
        for (i_time in 1:N_full) {
          y_rep[i_time, 1] = lognormal_rng(log(sol[i_time][1]), sigma[1]);
        }
      
        // v
        y_init_rep[2] = lognormal_rng(log(z_init[2]), sigma[2]);
        for (i_time in 1:N_full) {
          y_rep[i_time, 2] = lognormal_rng(log(sol[i_time][2]), sigma[2]);
        }
      }

---

    Code
      writeLines(render(rue_model(), odebox_ode_euler(0.5), rue_likelihood()))
    Output
      functions {
        // Multi-variable linear interpolation function for forcing variables
        real linear_interp_multi(real t, array[] real time_points, array[,] real values, int var_idx) {
          int n = size(time_points);
          if (t <= time_points[1]) return values[1, var_idx];
          if (t >= time_points[n]) return values[n, var_idx];
      
          // Find bracketing indices
          int idx = 1;
          while (idx < n && time_points[idx] < t) {
            idx += 1;
          }
      
          // Linear interpolation
          real alpha = (t - time_points[idx-1]) / (time_points[idx] - time_points[idx-1]);
          return (1 - alpha) * values[idx-1, var_idx] + alpha * values[idx, var_idx];
        }
      
        vector rue(real t, // time
                     vector z, // system state {Biomass}
                     array[] real theta, // parameters
                     array[] real forcing_times, // forcing time points
                     array[,] real forcing_data) { // forcing data values [time, variable]
          real B = z[1]; // Biomass
      
          real RUE = theta[1];
          real kappa = theta[2];
          real r = theta[3];
      
          // Extract forcing variables using linear interpolation
          real radiation = linear_interp_multi(t, forcing_times, forcing_data, 1);
      
          vector[1] dzdt;
          dzdt[1] = RUE * (1 - exp(-kappa * B)) * radiation - r * B;
          return dzdt;
        }
      
        // Fixed-step Euler solver
        array[] vector ode_euler(vector y0, data real t0,
            data array[] real t, data real dt,
            array[] real theta,
            data array[] real forcing_times,
            data array[,] real forcing_data) {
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
              state += h * rue(current_time, state, theta, forcing_times, forcing_data);
              current_time += h;
            }
            current_time = t[n];
      
            // Store result at output time
            y_sol[n] = state;
          }
      
          return y_sol;
        }
      }
      
      data {
        int<lower=0> N; // number of time points
        array[N] real ts; // time points
        real t0; // time of the initial conditions
        array[1] real y_init; // observations at t0 (0 where not measured)
        array[1] int<lower=0, upper=1> y_init_obs; // 1 if measured at t0
        array[N, 1] real y; // observed data (0 where missing)
        array[1] int<lower=0, upper=N> N_y; // observed values per state
        array[N, 1] int<lower=0, upper=N> y_idx; // rows observed for each state
        // Solver settings
        real<lower=0> dt; // Euler step size
        // Forcing variables data
        int<lower=1> N_forcing; // number of forcing time points
        int<lower=1> N_forcing_vars; // number of forcing variables (1)
        array[N_forcing] real forcing_times; // forcing time points
        array[N_forcing, N_forcing_vars] real forcing_data; // forcing data values [time, variable]
      }
      
      parameters {
        real<lower=0> RUE;
        real<lower=0> kappa;
        real<lower=0> r;
        vector<lower=0>[1] z_init; // initial state
        array[1] real<lower=0> sigma; // measurement errors
      }
      
      transformed parameters {
        array[3] real theta = {RUE, kappa, r};
        array[N] vector[1] sol = ode_euler(z_init, t0, ts, dt, theta, forcing_times, forcing_data);
        array[N, 1] real z;
        for (i_time in 1:N) {
          for (i_state in 1:1) {
            z[i_time, i_state] = sol[i_time][i_state];
          }
        }
      }
      
      model {
        // Priors
        RUE ~ normal(1.4, 0.3);
        kappa ~ normal(0.5, 0.1);
        r ~ normal(0.015, 0.005);
      
        // Likelihood
        sigma[1] ~ normal(0, 10);
      
        // Initial condition priors and likelihood
        z_init[1] ~ normal(5, 5);
        if (y_init_obs[1]) y_init[1] ~ normal(z_init[1], sigma[1]);
      
        // Observation likelihood
        y[y_idx[1:N_y[1], 1], 1] ~ normal(z[y_idx[1:N_y[1], 1], 1], sigma[1]);
      }
      
      generated quantities {
        array[1] real y_init_rep;
        array[N, 1] real y_rep;
      
        // B
        y_init_rep[1] = normal_rng(z_init[1], sigma[1]);
        for (i_time in 1:N) {
          y_rep[i_time, 1] = normal_rng(z[i_time, 1], sigma[1]);
        }
      }

---

    Code
      writeLines(render(dep_model(), odebox_ode_ckrk(), dep_likelihood(), "none"))
    Output
      functions {
        // Multi-variable linear interpolation function for forcing variables
        real linear_interp_multi(real t, array[] real time_points, array[,] real values, int var_idx) {
          int n = size(time_points);
          if (t <= time_points[1]) return values[1, var_idx];
          if (t >= time_points[n]) return values[n, var_idx];
      
          // Find bracketing indices
          int idx = 1;
          while (idx < n && time_points[idx] < t) {
            idx += 1;
          }
      
          // Linear interpolation
          real alpha = (t - time_points[idx-1]) / (time_points[idx] - time_points[idx-1]);
          return (1 - alpha) * values[idx-1, var_idx] + alpha * values[idx, var_idx];
        }
      
        vector dep(real t, // time
                     vector z, // system state {Canopy, Leaf area, Thermal time}
                     array[] real theta, // parameters
                     array[] real forcing_times, // forcing time points
                     array[,] real forcing_data) { // forcing data values [time, variable]
          real C = z[1]; // Canopy
          real L = z[2]; // Leaf area
          real TT = z[3]; // Thermal time
      
          real a = theta[1];
          real s = theta[2];
          real Tb = theta[3];
      
          // Extract forcing variables using linear interpolation
          real Temp = linear_interp_multi(t, forcing_times, forcing_data, 1);
      
          vector[3] dzdt;
          dzdt[3] = fmax(Temp - Tb, 0);
          dzdt[2] = a * dzdt[3] - s * L;
          dzdt[1] = 0.5 * dzdt[2];
          return dzdt;
        }
      }
      
      data {
        int<lower=0> N; // number of time points
        array[N] real ts; // time points
        real t0; // time of the initial conditions
        array[3] real y_init; // observations at t0 (0 where not measured)
        array[3] int<lower=0, upper=1> y_init_obs; // 1 if measured at t0
        array[N, 3] real y; // observed data (0 where missing)
        array[3] int<lower=0, upper=N> N_y; // observed values per state
        array[N, 3] int<lower=0, upper=N> y_idx; // rows observed for each state
        // Solver settings
        real<lower=0> rel_tol; // relative tolerance
        real<lower=0> abs_tol; // absolute tolerance
        int<lower=1> max_num_steps; // maximum number of solver steps
        // Forcing variables data
        int<lower=1> N_forcing; // number of forcing time points
        int<lower=1> N_forcing_vars; // number of forcing variables (1)
        array[N_forcing] real forcing_times; // forcing time points
        array[N_forcing, N_forcing_vars] real forcing_data; // forcing data values [time, variable]
      }
      
      parameters {
        real<lower=0> a;
        real<lower=0> s;
        real Tb;
        vector<lower=0>[3] z_init; // initial state
        array[3] real<lower=0> sigma; // measurement errors
      }
      
      transformed parameters {
        array[3] real theta = {a, s, Tb};
        array[N] vector[3] sol = ode_ckrk_tol(dep, z_init, t0, ts, rel_tol, abs_tol, max_num_steps, theta, forcing_times, forcing_data);
        array[N, 3] real z;
        for (i_time in 1:N) {
          for (i_state in 1:3) {
            z[i_time, i_state] = sol[i_time][i_state];
          }
        }
      }
      
      model {
        // Priors
        a ~ normal(0.01, 0.005);
        s ~ normal(0.02, 0.01);
        Tb ~ normal(2, 1);
      
        // Likelihood
        sigma[1] ~ normal(0, 1);
        sigma[2] ~ normal(0, 1);
        sigma[3] ~ normal(0, 50);
      
        // Initial condition priors and likelihood
        z_init[1] ~ normal(0, 1);
        if (y_init_obs[1]) y_init[1] ~ normal(z_init[1], sigma[1]);
        z_init[2] ~ normal(0, 1);
        if (y_init_obs[2]) y_init[2] ~ normal(z_init[2], sigma[2]);
        z_init[3] ~ normal(0, 10);
        if (y_init_obs[3]) y_init[3] ~ normal(z_init[3], sigma[3]);
      
        // Observation likelihood
        y[y_idx[1:N_y[1], 1], 1] ~ normal(z[y_idx[1:N_y[1], 1], 1], sigma[1]);
        y[y_idx[1:N_y[2], 2], 2] ~ normal(z[y_idx[1:N_y[2], 2], 2], sigma[2]);
        y[y_idx[1:N_y[3], 3], 3] ~ normal(z[y_idx[1:N_y[3], 3], 3], sigma[3]);
      }
      
      generated quantities {
        // No posterior predictive samples requested
      }

