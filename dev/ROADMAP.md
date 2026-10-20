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

## Phase 2: Fit, predict and summary workflow

- [ ] `odebox_fit(model, likelihood, solver, data, forcing, initial_conditions, ...)`
      returns S3 `odebox_fit` (cmdstanr fit, model, likelihood, solver, prepared data)
- [ ] Methods: `print`, `summary` (R-hat, ESS via posterior), `predict(type = "fitted" |
      "full", newforcing =)`, `plot`, `stancode`, `as_draws`
- [ ] Solver tolerances passed as Stan data (`*_tol` solvers always), so changing them
      does not recompile; `t0` taken from data
- [ ] Prediction mode moves from rendering to `predict()`
- [ ] Euler steps land exactly on output times
- [ ] Stable compile directory so cmdstanr's cache avoids recompiling
- [ ] Unexport block-level renderers (`odebox_data_block()` etc.); remove
      `odebox_create_solver()` (use `odebox_ode_rk45()` etc.)
- [ ] Rewrite the three vignettes with `odebox_fit()`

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
