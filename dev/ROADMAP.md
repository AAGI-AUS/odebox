# odebox roadmap

Goal: position odebox as a tool for Bayesian calibration of process-based crop and
ecological models in Stan, with forcing data (e.g. weather), a likelihood per state and
group-level (hierarchical) parameters. All four phases ship together in one release; no
CRAN submission until they are done.

Status key: [ ] to do, [~] in progress, [x] done.

## Phase 1: Tests and bug fixes [x]

Test layers (testthat, 3rd edition; 38 tests, about 2.5 minutes with CmdStan):

- [x] Unit tests: constructors, `d(state)` dependency handling (sort, cycles, invalid
      references), data preparation (mapping, ordering, NA handling, groups)
- [x] Snapshot tests of generated Stan code (`tests/testthat/_snaps/render.md`)
- [x] Stan syntax check of generated code: 3 models x 5 solvers x 3 modes
- [x] Stan solution agrees with deSolve (Lotka-Volterra; forcing with `d()` references)
- [x] Parameter recovery from simulated Lotka-Volterra data (`skip_on_cran()`)

Bugs fixed, each with a test that failed first:

- [x] Default `odebox_ode_bdf()`/`odebox_ode_adams()` (and any `max_num_steps` of 1e5 or
      more) generated `1e+08`, which Stan rejects as an integer argument
- [x] A parameter named `k` or `n` clashed with loop indices in the generated code
      (loops now use `i_time`, `i_state`, which are reserved)
- [x] `d\(` regex matched inside other function names, e.g. `round(x)`, `fmod(x, y)`
- [x] Generated quantities paired states by likelihood order, so predictions were
      attached to the wrong state when it differed from model order
- [x] Gamma likelihood used `log(z)` as its shape; now mean `z` and CV `sigma`, matching
      its `_rng`. `probit` used `Phi_approx` (the inverse link); now `inv_Phi`.
      Unsupported combinations now fail in `odebox_create_likelihood()`, not later.
      Poisson removed until observations can be integers (Phase 3)
- [x] Start time hard-coded as `t0 = 0`; now `t0` data from `odebox_prepare_data(t0 = 0)`,
      with an error if an observation is not after it
- [x] Tolerances ignored in `include_predictions = "full"`
- [x] Tolerances dropped when equal to 1e-6/1e-8/1000, which are not Stan's defaults
- [x] Euler template overshot when the gap between output times was not a multiple of `dt`
- [x] `y` declared `real<lower=0>`, so normal data could not be negative
- [x] Full mode matched observations to the nearest whole time (wrong for times such as
      2.5); the grid now includes every observation time and `obs_idx` is data
- [x] deSolve export ignored `d()` references and forcing; it now resolves both and maps
      common Stan functions (`fmax`, `square`, `inv_logit`, ...) to R
- [x] Names are checked as valid Stan identifiers and against reserved names

CRAN housekeeping:

- [x] `cat()` replaced by `message()` behind a `verbose` argument (print methods keep `cat()`)
- [x] Internal helpers marked `@noRd`; R6 solver classes now documented
- [x] Missing newline at `}#'` in `R/odebox_render.R`
- [x] Dropped `tidyverse` and `here` from Suggests; added
      `Additional_repositories: https://stan-dev.r-universe.dev`

Done: `R CMD check --as-cran` gives 0 errors, 0 warnings, 0 notes with all tests run.

## Phase 2: Fit, predict and summary workflow [x]

- [x] `odebox_fit(model, likelihood, solver, data, time, initial_conditions, forcing,
      state_mapping, forcing_mapping, t0, ...)` returns S3 `odebox_fit`; `...` goes to
      cmdstanr's `$sample()`
- [x] Methods: `print`, `summary` (posterior summaries with R-hat and ESS), `predict`
      (`type = "fitted" | "full"`, `times`, `newforcing`, `interval`, `ndraws`), `plot`
      (ggplot2), `odebox_stancode()` (named to avoid masking `brms::stancode`), and
      posterior's `as_draws()`, `as_draws_array()`, `as_draws_df()`
- [x] Predictions run a separate Stan program over the posterior draws with
      `$generate_quantities()`, so new times and new forcing need no refit; the fit
      program has no generated quantities
- [x] Solver settings passed as Stan data (`dt`, or `rel_tol`, `abs_tol`,
      `max_num_steps`), so changing them does not recompile
- [x] Compiled programs cached in `getOption("odebox.stan_dir")` (session temp dir by default)
- [x] Unexported block-level renderers; removed `odebox_create_solver()`,
      `odebox_extract_predictions()` and `odebox_transformed_data_block()`;
      `odebox_prepare_data()` gains `solver =` and loses `include_predictions`
- [x] posterior moved to Imports (cmdstanr stays in Suggests, not on CRAN)
- [x] Likelihood checked numerically: Stan's log density matches the densities written
      in R (normal, lognormal, gamma with mean/CV, normal on log scale)
- [x] Warning when a `uniform(a, b)` prior lacks matching `<lower=a, upper=b>`
- [x] Vignettes rewritten with `odebox_fit()`; fixed along the way: Lotka-Volterra
      observations were one year late relative to the initial conditions; crop vignette
      initial-state prior was normal(0.1, 0.03) for a 50 g/m2 start and initial
      conditions came from day 7; wheat uniform priors lacked upper bounds (vignette
      time 548 s to 311 s); wheat intro claimed a Poisson likelihood; wheat
      simulation used a logistic head-count equation but the model fits a Gompertz one
      (simulation now Gompertz)

Open points noted for Phase 3:

- `initial_conditions` are treated as observations at `t0` with the same `sigma` as later
  observations, and `init_error_prior` is really the prior on the initial state
  `z_init`; rename it and add fixed / estimated / shared initial conditions
- `z_init` is declared `<lower=0>`; states that can be negative need another option

## Phase 3: Group-level parameters

- [ ] Data stored as one long vector across groups, with start/end indices per group;
      per-state observation indices so missing values do not drop whole rows
- [ ] `odebox_create_parameter(..., varies_by = "variety")`: non-centred, log scale for
      positive parameters; population mean and between-group SD get default priors
      that the user can override
- [ ] ODE solved once per group; shared parameters common to all groups
- [ ] Forcing data per group, joined to observations by `id_cols`
- [ ] Initial conditions: fixed, estimated per group, or shared
- [ ] `predict()` for an existing group and for a new group (drawn from the population)
- [ ] Recovery tests: group values and between-group SD
- [ ] Vignette: varieties × sites, comparing separate, pooled and hierarchical fits
- Later: crossed groupings, covariates on parameters, `reduce_sum`

## Phase 4: Positioning and release

- [ ] Title/Description: "Bayesian Calibration of Process-Based Crop and Ecological
      Models in Stan"
- [ ] README "When to use odebox": compare with odemodeling, BayesianTools/CroptimizR,
      BayesianFitForecast
- [ ] Pre-computed vignettes (CRAN has no CmdStan)
- [ ] NEWS.md, inst/CITATION, grouped pkgdown reference, GitHub Actions R-CMD-check
- [ ] Licence decision with UQ (MIT if approved), then win-devel and rhub checks

## Future (not planned now)

- Solver reliability check, as in odemodeling: re-solve with tighter tolerances and
  report the largest difference in trajectories and log-likelihood
  (`odebox_check_solver()`)
