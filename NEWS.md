# MSTest 0.1.9.9021

## Changes

* `summary()` of an `MMCLRTest()` result now also prints the box of nuisance
  parameters over which the p-value was maximized and the point at which it is
  largest.

## Removed

* `interMSARmdl()` and `interMSVARmdl()`. No function of the package has called
  them since version 0.1.8; the model functions compute the regime intercepts
  themselves and return them as `intercept`.

## Fixes

* `MMCLRTest()` with `crn = FALSE`: when the p-value at the estimate (`pval_0`) was larger than every p-value of the search, `pval` was `pval_0` but `theta_h0` was the best point of the search, so the reported p-value had not been computed at the reported parameter. `theta_h0` is now the estimate in that case. Results with the default `crn = TRUE` are unchanged.

* `MMCLRTest()` and `DLMMCTest()`: with two or more autoregressive
  coefficients, a single number given for `phi_low` or `phi_upp` stopped with
  an error about matrix dimensions. A single number is now applied to every
  coefficient; a vector must have one entry per coefficient, and any other
  length is an error that names the setting.
* Two error messages of `MMC_bounds()` were reworded (a value requested in
  `box_include` that a limit excludes; a box that does not reach the boundary).
* The Markov-switching model functions (`HMmdl`, `MSARmdl`, `MSARXmdl`,
  `MSVARmdl`, `MSVARXmdl`) now require `use_diff_init` and `maxit_converge` to
  each be one finite whole number of at least 1. `maxit_converge = NULL` used
  to stop with an error that named no setting, and a value such as `2.5` was
  silently read as `2`. `use_diff_init_sim` in the testing functions is
  checked the same way.
* `predict()`: forecasts more than one period ahead were wrong. The powers of
  the transition matrix and of the autoregressive companion matrix were taken
  entry by entry instead of as matrix powers. This affected every Markov
  switching model, and the one-regime models with two or more lags or several
  series. In the models with lags the forecasts also started one period too
  early (the first forecast was the fitted value of the last observation), and
  with two or more lags in a Markov switching model the past observations were
  paired with the regime probabilities of the wrong dates. Forecasts now start
  after the last observation. With exogenous regressors, the regressors are
  held at their means over the observations used in the estimation (now stated
  in the help). `predict()` also stopped with an error for a `VARmdl` fit and
  for an `Nmdl` fit with several series; both now work.
* `MSVARmdl()` and `MSVARXmdl()`: with two or more lags the reported regime
  intercepts (`intercept`, and through them `beta` and `fitted`) used only the
  first lag's coefficient matrix. `MSVARXmdl()`: the intercepts now account for
  the regressors, as in `MSARXmdl()`, and the fitted values include the
  regressor term. The fitted values of `HMmdl()` with regressors now include
  the regressor term as well. Estimates, log-likelihoods and tests are
  unaffected.
* Fitted values of the Markov switching models with lags (`MSARmdl()`,
  `MSARXmdl()`, `MSVARmdl()`, `MSVARXmdl()`) with a switching mean: they were
  computed from the regime probabilities of the current date only, ignoring the
  regimes of the lagged observations, so that fitted value plus residual did
  not equal the observation. They are now the observation minus the residual.
  With a common mean nothing changes.
* `Nmdl()` with several series and several regressors: the names of the
  regressor coefficients in `theta` did not match their order. The values are
  unchanged.
* `MCpval()` with `type = "two-tailed"` could return a value above 1 (with an
  even number of simulated statistics and the observed statistic at their
  median). The two-sided p-value is now at most 1. An observed statistic that
  is not a number now gives `NA` with a warning; with `type = "leq"` or
  `"two-tailed"` it used to give the smallest possible p-value.
* `CHPTest()`, `chpStat()` and `CHPbootCV()` now require `rho_b` to be a single
  number strictly between 0 and 1, and `N` to be a whole number of at least 1.
  Other values could exhaust memory or, for a missing value, never return. The
  bootstrap also stops with an error if no statistic can be computed for 200
  simulated samples in a row.
* `MSARXmdl()` with `em_best_iterate = FALSE`: when the stationarity step
  changed the autoregressive update, the reported `beta` did not agree with
  `phi` and `betaZ`.
* `simuVAR()` and `simuVARX()` started the first `p` values at the intercept
  of the process; they now start at its mean, as the other simulators do.
  After the default burn-in the difference is negligible, unless the VAR is
  close to a unit root or the burn-in is short; the Monte Carlo tests whose
  null model is such a VAR change accordingly.

# MSTest 0.1.9.9020

Summary of what changes in results. Models with one series: estimates change
only when random starting values lead to a different local maximum (the
starting values for variances are now in the units of the data), and standard
errors of coefficients close to zero change slightly. Models with several
series: as above, and in addition the lower bound on the regime variances has
a new form, which changes estimates when the bound is reached or when the
series are measured on very different scales.

## Variance constraints

* The lower bound (floor) on the regime variances now has one name for both
  estimation methods: model control `variance_constraint` (default 0.01, as
  before). The earlier names `em_variance_constraint` (read under
  `method = "EM"`) and `mle_variance_constraint` (read under `method = "MLE"`)
  are still accepted. A value above 1 is an error.
* With several series, the floor is now defined relative to the covariance
  matrix `S` of the one-regime model: each regime covariance matrix `Sigma`
  satisfies `Sigma - variance_constraint * S` positive semidefinite. This
  condition does not depend on the units in which the series are measured, and
  the estimates then do not either, up to the convergence tolerance of the
  estimation. Under the earlier rule (smallest eigenvalue of `Sigma` at least
  `variance_constraint * trace(S)/q`) a series measured on a much smaller scale
  than the others was held far above its own variance, also when the bound
  looked inactive. The earlier rule is available with
  `variance_constraint_rule = "trace"`.
* New model control `variance_constraint_upp`: an optional upper bound
  (ceiling) on the regime variances, as a multiple of the one-regime variance
  (default: none). New outputs `sigma_ceiling` and `sigma_ceiling_binding`.
* A model estimated with `method = "MLE"` now reports `sigma_floor`,
  `sigma_floor_binding` and its standard errors with the floor used by that
  method (they were computed with the floor of `method = "EM"`); a variance
  that the optimizer leaves within rounding of a bound is set to the bound. With
  one series the estimates are otherwise unchanged; with several series they
  can differ at the level of the optimizer's tolerance, because the constraint
  is written in the new form.
* In `MMCLRTest()`, the lower limit of a variance in the set of parameter
  values searched is now called `variance_low`; `variance_constraint` in the
  control of that function is still accepted. Its behaviour is unchanged.
* When the null model has more than one regime, the testing functions apply
  its variance settings (`variance_constraint`, `variance_constraint_upp`,
  `variance_constraint_rule`) to an alternative model whose control does not
  state them. Only a setting that is new in this version
  (`variance_constraint_upp`, `variance_constraint_rule`) can change a p-value
  through this.
* `MMCLRTest()` with `box_boundary` no longer stops with an error when the
  series are measured on very different scales.
* Collinear series (a singular covariance matrix of the one-regime model) are
  reported with a clear error.
* One-regime constructors no longer warn about `method` or the variance
  settings when a test passes them a control written for a Markov switching
  model.

## Starting values

* Random starting values for the regime variances are now drawn in the units of
  the data in every model class (they depended on the scale of the series).
  Their distribution is unchanged when the one-regime variance is 1 (with
  several series, when the one-regime covariance matrix is the identity).
* With several series, random starting values for the regime means follow the
  correlation between the series in the one-regime model.
* Because starting values change, estimates of Markov switching models with
  random starting values can differ from earlier versions when a different
  local maximum is reached.

## Standard errors

* Standard errors of autoregressive and regressor coefficients close to zero,
  and of coefficients linking series measured on very different scales, are
  more accurate; standard errors are now reported for a series measured on a
  very small scale (variance below about 2e-5).

# MSTest 0.1.9.9019

## How the tests simulate samples under the null

These changes affect the p-values of `LMCLRTest()`, `MMCLRTest()` and the
augmented tests. Results for a given seed differ from earlier versions. The
differences are of the size of ordinary simulation noise, except with short
samples and many lags, very persistent regimes, or a step-dummy regressor
near the start of the sample, where they can be larger.

* Simulated samples now have as many observations as the observed sample. With
  `p` autoregressive lags they were `p` observations shorter, so the simulated
  statistics were computed from fewer observations than the observed one. No
  observed value of the series enters a simulated sample, as before.
* The regime of the first date of a simulated path is now drawn from the
  stationary distribution of the transition matrix. Paths used to start in the
  first regime, with the burn-in relied on to remove the effect; for very
  persistent regimes it did not. This also applies to the simulation functions
  `simuMSAR()`, `simuMSARX()`, `simuMSVAR()`, `simuMSVARX()` and `simuHMM()`, so
  a simulation with a given seed gives a different series than before. The boundary procedures (`box_boundary`,
  `aBfixLMCTest()`) keep their start in the least persistent regime.
* New `control` entry `Z_burnin` in the tests: where the regressors sit during
  the burn-in of a simulated sample. `"mean"` (the default, and the previous
  behaviour) keeps them at their sample mean; `"first"` holds them at their
  value on the first date, which is the right choice for step dummies.
* The tests return `sim_n` and `sim_start`: the length of the simulated samples
  and the rule used for the first regime.
* The regressors `Z` must be a numeric matrix with one row per observation of
  `Y` in the tests (previously extra rows were accepted and misaligned).
* In the simulation functions with regressors (`simuARX()`, `simuMSARX()`,
  `simuVARX()`, `simuMSVARX()`), the first `p` values of a simulated series now
  include the regressor term when they are part of the returned sample, that
  is when the burn-in is shorter than `p`. With the default burn-in nothing
  changes. The boundary procedures, which use no burn-in, are affected when
  regressors are supplied.

## Search set of `MMCLRTest()`

* `box_include` also accepts a range per parameter (a matrix with two rows:
  lower end, upper end), in addition to a single value.
* New `control` entry `estim_union` (default `TRUE`), a single value or one per
  parameter. Where it is `FALSE` and `box_include` gives a range, the interval
  searched for that parameter is exactly that range, and the estimate may lie
  outside it. This is for a parameter whose estimate is not reliable, such as
  the coefficient of a dummy for a single date. The p-value at the estimate
  is still computed, and the reported p-value is never below it.

## Fixes

* `ARXmdl()` and `VARXmdl()`: the reported `mu` was computed with the regressor
  means over all dates, while the likelihood uses the means over the dates that
  enter the regression. When the two differ (for example a step dummy near the
  start of the sample) the reported `logLike`, `AIC` and `BIC` were slightly
  below their correct values. `mu` now uses the same means as the likelihood.
  Coefficients, residuals and fitted values are unchanged. Tests with a
  one-regime null and regressors are affected through the null log-likelihood.
* `limP()` (the stationary distribution of a transition matrix) lost accuracy
  when every regime was close to absorbing (staying probabilities within about
  1e-8 of 1) and then returned equal weights. It is now computed in a way that
  stays accurate there. Fits of the Markov switching models change only in the
  last digits; fits of `MSARXmdl()` and `MSVARXmdl()` can change by about 1e-5
  to 1e-4 in the parameters, because their starting values use the corrected
  `mu` of the one-regime model.
* `HLRTest()`: the simulated statistics behind the p-values and critical values
  are now maxima over the whole grid, as the observed statistic is and as in
  Hansen's (1992) program. Before, they were maxima over the grid points up to
  the one where the observed statistic was largest, which made p-values and
  critical values too small. Every p-value of `HLRTest()` can increase.
* `HLRTest()`: a grid point at which the second regime is identical to the
  first (every shift equal to zero, for example `mugrid_from = 0` without a
  switching variance) is no longer used. The statistic is 0/0 there; the call
  either stopped with an error or could report a value from that point.
  Calls with the default grid are not affected by this.
* Fitting a model with regressors from the settings stored in a fitted model no
  longer warns about an unknown name `Z`; the tests issued this warning once
  per simulated sample whenever regressors were supplied.

# MSTest 0.1.9.9018

## Bounds on the transition probabilities

* New model control `transition_constraint` for the Markov switching estimation
  functions: every transition probability of the fit is at least that value
  (so no probability is 0 or 1). It applies under both estimation methods:
  with `method = "EM"` exactly as `em_transition_constraint` did, and now also
  with `method = "MLE"`, where it was previously ignored.
  `em_transition_constraint` remains accepted as an earlier name with the same
  meaning; the fitted model reports the bound under both names. A bound of
  `1/k` or more for a `k`-regime model is an error, as before. A negative bound
  is now an error as well (earlier versions treated a negative
  `em_transition_constraint` as "no bound"; use `0` for that).
* `LMCLRTest()`, `MMCLRTest()` and the augmented tests (`aURfixLMCTest()`,
  `aBfixLMCTest()`, `aURdiffLMCTest()`, `aURdiffMMCTest()`) accept
  `transition_constraint_h0` and `transition_constraint_h1` in `control`: the
  bound for the null fit and for the alternative fit, applied identically to
  the observed data and to every simulated sample. The default is 0 for both
  (no bound), so default results are unchanged. A bound stated in
  `mdl_h0_control` or `mdl_h1_control` takes precedence.
* Estimation constraints and the limits of the `MMCLRTest()` search set are now
  separate settings:
    - A bound on the transition probabilities never limits the search set
      (previously, with the default `box_match_constraints = TRUE`, a bound in
      `mdl_h0_control` cut the search box to the bounded region and the
      boundary procedures `box_boundary` could not be used with it). The
      boundary procedures now run with a bounded null fit.
    - `box_match_constraints` now defaults to `FALSE`. Set it to `TRUE` to also
      impose the null fit's stationarity margin (`stationarity_constraint`) on
      the search set, as the default did before. Scripts that relied on that
      default must now set it explicitly.
* When `mdl_h0_control` states a variance floor (`em_variance_constraint`) and
  `mdl_h1_control` states none, and the null has two or more regimes, the
  alternative now uses the null's floor (with a warning when this changes it),
  so that both fits obey the same floor. The same holds for
  `mle_variance_constraint`. State the floor in `mdl_h1_control` to choose a
  different one.
* The warning given when a likelihood-ratio statistic is negative and set to 0
  now names both possible causes: the optimization, or settings under which
  the null model is not nested in the alternative.
* The help page of `MMCLRTest()` explains how to search a transition
  probability over the whole interval from 0 to 1 (a vector `eps`).

## Other fixes

* With `method = "MLE"` and starting values supplied through `init_theta`, the
  parameter limits `mle_theta_low` and `mle_theta_upp` were ignored. They are
  now applied, as they already were without `init_theta`.

# MSTest 0.1.9.9017

## New output flags

* The Markov switching estimation functions (`HMmdl()`, `MSARmdl()`,
  `MSARXmdl()`, `MSVARmdl()`, `MSVARXmdl()`) return `regime_empty`, a logical
  vector with one entry per regime. An entry is `TRUE` when the fit assigns
  essentially no observations to that regime (its smoothed probabilities sum to
  less than `1e-6` times the number of observations). Such a fit can report
  `converged = TRUE` although it uses fewer regimes than requested. The EM
  algorithm does not update the variance or the transition probabilities of an
  empty regime, so they are not estimates; in the autoregressive models with a
  switching mean, the means of all regimes can also stay at their previous
  values. A fit with an empty regime should be re-estimated with fewer regimes
  or other starting values. Nothing else changes: this is a flag only.
* In `MMCLRTest()`, `optim_diagnostics$type` is now `"early_stop"` whenever the
  search ended because of `threshold_stop`: when the search was skipped (as
  before), and also when it ran and stopped once a candidate reached the
  threshold (previously the optimizer's name was reported in that case). In
  both cases the reported p-value is a lower bound on the maximized p-value;
  the decision not to reject at any level below `threshold_stop` is unaffected.
  The optimizer used is in `control$type`, and `optim_diagnostics$feval` tells
  whether a search ran (`mmc_optimout` is unchanged).

## Tests

* New tests pin that a negative likelihood-ratio statistic is set to 0 by the
  same rule for the observed and the simulated samples in `LMCLRTest()`,
  `MMCLRTest()` and the augmented tests, and cover numerical safeguards of the
  EM algorithm that had no direct test (an observation at which every regime
  density underflows, an exactly absorbing starting transition column, a regime
  without weight), for the hidden Markov and the autoregressive models.

# MSTest 0.1.9.9016

## Standard errors

* The estimation functions and the test functions now compute standard errors
  in the same way (`thetaSE()`).
* Previously, when the Hessian could not be inverted, the package modified it
  to make it invertible; in rare cases this step never finished (R appeared to
  hang). The Hessian is no longer modified, and the package no longer depends
  on `pracma`.
* A parameter estimated at a bound is treated as known and has no standard
  error (`NA`): a regime variance at the variance floor (for several series, the
  whole covariance matrix of that regime), a transition probability at
  `em_transition_constraint` or within `1/n` of 0 or 1 (`n` the number of
  observations used in estimation), and the autoregressive coefficients when
  `stationarity_constraint` is binding. The standard errors of the other
  parameters are computed as if these values were known, so they do not
  reflect the uncertainty about them. The new output `se_fixed` marks these
  parameters.
* If the likelihood is flat in some direction, only the parameters involved
  get `NA`. If the reported point is not a local maximum, no standard error is
  reported and a warning suggests more starting values (`use_diff_init`) or a
  tighter tolerance (`thtol`, `ltol`). A warning is also given when a parameter
  held at a bound would raise the likelihood by moving away from it, and when
  some parameters are weakly identified. The new output `se_status` reports
  which case applied.
* The numerical Hessian no longer evaluates the likelihood at invalid
  parameter values (probabilities outside the unit interval, covariance
  matrices that are not positive definite).
* The numerical step for a mean is now one tenth of the error standard
  deviation of its series (the smallest across regimes), instead of one tenth
  of the mean itself. Standard errors and the
  "not a local maximum" verdict therefore no longer depend on where the data
  are located: adding a constant to the series leaves them unchanged.
  Previously, when the means were large compared with the spread of the data
  (for example an index around 100 that moves by a few units), the standard
  errors could be wrong by tens of percent, or missing. When the means are of
  the same order as the spread, the standard errors change very little.
* `se_method = "louis"` is no longer used automatically when the Hessian
  cannot be inverted; it is computed only when requested. Its help page now
  explains that these are the standard errors one would have if the regimes
  were observed, which are usually smaller than the correct ones (in theory
  never larger).
* Apart from the new step for the means, standard errors are unchanged for
  most fits. They change more when a parameter is
  at a bound, when the Hessian is not negative definite, when a transition
  probability is very close to 0 or 1, or when an estimated covariance matrix
  is close to singular. `MMCLRTest()` results can change with them when the
  null model has two or more regimes, because its search set is built from the
  standard errors of the null estimate (`CI_union = TRUE`).
* `nearPD_used` is kept in the output for compatibility and is always `FALSE`
  (it reported whether the Hessian had been modified).

## `MMCLRTest()`

* `mdl_h0_mmc` is now a list with `theta`, `logLike` and `note`. It describes
  the parameter value at which the maximized p-value is attained, which is not
  an estimate, so it no longer carries standard errors, `AIC`, `BIC` or fitted
  quantities. The null estimate and its standard errors remain in `mdl_h0`.

## Other fixes

* `HMmdl()` without exogenous regressors, given starting values through
  `init_theta`, returned parameter index vectors (`theta_x_ind`,
  `theta_sig_ind`, `theta_var_ind`) that were too long by one entry per series
  and shifted, because a placeholder regressor coefficient
  was kept. Anything that read them for such a model, such as the standard
  errors, the variance-floor check and the `MMCLRTest()` search set, could act
  on the wrong parameters. The placeholder is now dropped, as it already was
  without `init_theta`.

# MSTest 0.1.9.9015

* The Markov-switching constructors (`HMmdl()`, `MSARmdl()`, `MSARXmdl()`,
  `MSVARmdl()`, `MSVARXmdl()`) validate `control$method` up front: it must be
  exactly `"EM"` or `"MLE"`; any other value (a misspelling, a lowercase
  variant) errors by name instead of failing later with an unrelated message.

# MSTest 0.1.9.9014

## Stationarity margin for estimation

* New control `stationarity_constraint` (a margin `delta`; default `0` =
  disabled, bit-identical to the previous behavior) on `ARmdl()`, `ARXmdl()`,
  `MSARmdl()` and `MSARXmdl()`: the fitted autoregressive process satisfies
  companion spectral radius `<= 1 - delta`. At `p = 1` the constrained fit is
  exact (a clip of the unconstrained solve with the remaining coefficients
  re-solved exactly, under both least squares and the EM M-step); for
  `p >= 2` a root-scaling projection is used (a projection, not the
  constrained optimizer: its likelihood shortfall relative to the constrained
  optimum is typically a modest fraction of the constrained gap but can be
  large on strongly nonstationary higher-order fits), accepted under EM only
  when it does not lower the M-step objective, so the autoregressive step
  never lowers the expected complete-data log-likelihood. Starting values
  are projected into the margin region when the constraint is enabled.
  Binding fits are flagged in `phi_constraint_binding` (`NA` when the
  constraint could not be applied because the autoregressive block is
  unidentified) and the autoregressive block's standard errors are set to
  `NA`. For `method = "MLE"` the margin imposes the characteristic-root
  bound whenever it is set. `LMCLRTest()`/`MMCLRTest()` warn when the two
  model controls carry different margins. Intended for comparability with
  procedures whose validity theory assumes stationarity (parametric bootstrap
  tests); the Monte Carlo likelihood-ratio tests themselves do not require
  it, and it does not interact with `MMCLRTest()`'s `stationary_constraint`
  search control. When set on `LMCLRTest()`/`MMCLRTest()`'s
  `mdl_h0_control`, the margin also carries into the one-regime fit used to
  floor the null log-likelihood for `k0 > 1`, so every estimation feeding the
  statistic follows the same rule on the observed and simulated sides alike.
  Not implemented for the multivariate classes (loud error).
* `MMCLRTest()` aligns its nuisance search set with the estimation constraints
  in `mdl_h0_control` by default (new control `box_match_constraints = TRUE`):
  with a stationarity margin the search stays inside the margin region (the
  autoregressive box is clamped at `p = 1`, and candidates whose companion
  spectral radius exceeds `1 - delta` are excluded for any `p`, counted in
  `margin_penalty_hits`); with `em_transition_constraint` the transition-
  probability box is clamped to the bounded simplex. The maximized test then
  searches exactly the parameter space the constrained fits obey; `FALSE`
  restores the unclamped box with a warning. No effect without an estimation
  constraint. The transition-probability bound is aligned for EM nulls only;
  a `box_include` point outside the margin errors as contradictory.
* When `mdl_h0_control` sets `stationarity_constraint` and `mdl_h1_control` is
  silent about it, the alternative inherits the same margin (with a warning),
  as for `msmu`/`msvar`; an explicit different value still warns.
* The linear constructors (`ARmdl()`, `ARXmdl()`, `VARmdl()`, `VARXmdl()`)
  now accept the Markov-switching estimation controls that the testing
  functions forward to the null model regardless of its class
  (`use_diff_init`, `em_variance_constraint`, `em_transition_constraint`) as
  recognized-and-ignored names, removing the spurious "unknown names in
  control" warning that fired once per simulated draw; unrecognized names
  still warn.

# MSTest 0.1.9.9013

## Unit-root and boundary testing primitives

* `MMCLRTest()` gains three additive controls for testing near the parameter
  boundary of the null family. `box_include` guarantees supplied parameter
  values (for example the unit root) are inside the nuisance-parameter search
  box, as the two-sided convex hull of the ordinary interval and the value.
  `box_boundary` (`"union"` or `"face"`) builds the search box for a null of
  two or more regimes, one possibly absorbing: regimes are relabeled
  canonically (absorbing last), every candidate is simulated with the chain
  initialized in canonical state 1 of the fitted null (the least persistent
  transient regime; with more than one transient regime this fixed initial
  state is part of the family's definition) with no burn-in, and the box
  either stretches to cover the absorbing face (`"union"`) or is the face
  itself (`"face"`, whose reference evaluation is reported as `pval_proj`). `boundary_R` sets the moment-anchored search ranges for the
  parameters only the transient era identifies -- built per series for
  multivariate models, with the transient covariances ranging over the
  Cauchy-Schwarz bounds implied by the variance ranges; since a
  per-coordinate box cannot express positive definiteness, the search runs
  over the box intersected with the admissible parameter space (inadmissible
  covariance candidates are excluded before simulation). Exogenous regressors
  are supported throughout: their common coefficients are part of the
  consistently identified block. Defaults leave all of this off, and the
  default search is unchanged.
* Four new augmented tests, each an intersection-union composition (reject
  only if both component p-values are below the level): `aURfixLMCTest()`
  (LMC twice, second time simulating with the long-run autoregressive
  coefficient at exactly 1), `aBfixLMCTest()` (LMC twice, second time at the
  boundary projection with the absorbing regime's self-transition at exactly
  1), `aURdiffLMCTest()` and `aURdiffMMCTest()` (levels and first-differenced
  series with one fewer lag; exogenous regressors stay in levels for the
  differenced component). The two components of a fix pair share the same
  pre-drawn innovations and the same estimation-stream randomness, so they
  differ only through the simulation parameter. With `mc_seed` set,
  `aURfixLMCTest()`'s first component reproduces `LMCLRTest()` exactly;
  `aBfixLMCTest()`'s first component is the LMC of the transient-start family
  (canonical regime order, no burn-in), which coincides with `LMCLRTest()`
  only when the fitted labels are already canonical.
* `MMCLRTest()` output gains search diagnostics: the realized box
  (`theta_low`/`theta_upp`) and `optim_diagnostics` (exact evaluation count,
  the range of candidates the optimizer evaluated, and the number of
  candidates excluded by the positive-definiteness gate, for every optimizer
  and independently of `silence`).

# MSTest 0.1.9.9012

## Carrasco, Hu & Ploberger (2014) parameter stability test

* `CHPTest()` is about 30x faster for the switching-variance alternative,
  after moving the statistic and bootstrap into C++.
* Three defects fixed in the switching-variance alternative: an accumulated
  curvature total was halved again on every iteration instead of only its
  newly added term; a recursive cross term started one sample point late;
  and a random direction vector used the wrong normalization formula.
  Verified against Carrasco, Hu & Ploberger (2014), Table III, on
  `hamilton84GNP` and `chp10GNP`. The switching-mean-only alternative was
  not affected.

## MMC and DLMMC nuisance-parameter search box

* `eps = 0` is now a valid search half-width for `MMCLRTest()` and
  `DLMMCTest()`; `GenSA` nudges a zero entry to `1e-8` since it does not
  accept a literal zero-width bound, unlike `pso`/`GA`.
* `DLMMC_bounds()` now falls back to `eps` per coefficient when its standard
  error is non-finite, instead of discarding the confidence-interval
  widening for every coefficient because of one, matching `MMC_bounds()`.
* `phi_low`, `phi_upp`, `P_low`, `P_upp`, and `variance_constraint` are
  validated before use; a non-finite value now errors by name.

# MSTest 0.1.9.9011

## Maximized Monte Carlo LR test: transition-matrix search

* The null model's transition matrix is now correctly carried through the
  nuisance-parameter search via a new reduced-coordinate parameterization.
  Results-affecting for `k0 >= 2`.

## New function: canonical regime labeling

* `canonicalize_regimes()` relabels a fitted model's regimes in ascending order
  of persistence. New exported primitive; opt-in, never called automatically.

# MSTest 0.1.9.9009

## Monte Carlo LR tests: the alternative follows the null's specification

* When the null model restricts the mean or the variance to be regime invariant and
  `mdl_h1_control` does not name that flag, `LMCLRTest()` and `MMCLRTest()` now apply
  the same restriction to the alternative, with a warning. The test then varies the
  number of regimes alone; equality of means or variances can be tested separately.
  Previously the alternative was estimated with switching means and variances while
  its warm starts were built for the restricted model, so the warm starts were
  discarded for the observed data but kept for every simulated draw, and the two
  sides of the test were computed by different rules. Results change for that
  configuration under every initialization method, since the alternative model itself
  changes and not only its starting values. Stating the flag in `mdl_h1_control`
  keeps the previous behaviour.

## Reported regime means and standard deviations

* `HMmdl()`, `MSVARmdl()` and `MSVARXmdl()` reported the regime means as a
  transposed matrix when both the number of regimes and the number of series
  exceeded one, which also affected `intercept`, `beta`, `fitted`, the simulated null
  distribution of the Monte Carlo LR tests, and the warm starts built from a fitted
  null. Means are now read from the parameter vector, which is the form the
  estimation code and `mdledit()` already use. Parameter estimates and log
  likelihoods are unchanged.

* `HMmdl()` with a single series returned the variance in `stdev`. It now returns the
  standard deviation, as documented and as the other model classes do.

## Maximized Monte Carlo LR test

* `MMCLRTest()` no longer seeds the genetic algorithm with the fitted parameter
  vector when that vector lies outside the search box, and validates the parameter
  vector the optimizer returns before reporting a p-value for it. A search that
  returns a non-finite vector, or a transition matrix whose columns do not sum to
  one, is now an error rather than a reported result.

## Hidden Markov EM: mean update

* The maximization step for the mean in `HMmdl()` is now the exact conditional
  maximizer in every configuration. Two defects are fixed. When the mean does not
  switch (`msmu = FALSE`), the update accumulated onto the previous iterate instead of
  replacing it, so it converged to the sample mean inflated by a factor `T/(T-1)`
  (one percent at `T = 100`); and it used an unweighted mean, whereas with
  regime-specific covariances the maximizer is precision weighted,
  `mu = [sum_k w_k Sigma_k^-1]^-1 [sum_k Sigma_k^-1 sum_t xi_t(k) y_t]`
  (Krolzig 1997, Table 9.15). Separately, neither branch removed the contribution of
  exogenous regressors before computing the mean, so `HMmdl(Y, k, Z)` lost likelihood
  on every iteration in its default configuration. The mean now conditions on the
  previous `betaZ`, matching the ordering used by `MSARXmdl()` and `MSVARXmdl()`.
  Estimates change for `HMmdl()` fits with `msmu = FALSE` or with exogenous
  regressors; all other classes, the maximum-likelihood path, and `HMmdl()` with a
  switching mean and no exogenous regressors are unchanged.

* Two guards against malformed input reaching the maximization step directly: a
  non-finite exogenous coefficient in a supplied `init_theta` no longer propagates
  into the mean, and a per-regime covariance list shorter than the number of regimes
  now raises an error instead of reading past the end of the list.

# MSTest 0.1.9.9008

## Simulation of the null distribution: parameter propagation and guards

* `MMCLRTest()` now simulates each candidate null distribution from the candidate's
  own transition matrix. The internal routine that builds a simulation model from a
  candidate parameter vector wrote the means, variances, autoregressive coefficients
  and exogenous coefficients but never the transition matrix, so every candidate with
  `k0 > 1` was simulated from the fitted transition matrix instead. The limiting
  probabilities of the simulation model are refreshed with it.
* The transition-matrix constraint in the maximized Monte Carlo objective is now at
  least as strict as the simulators' own requirement, so a candidate that passes the
  constraint can always be simulated.
* `MSVARXmdl()` now returns the exogenous regressors in `Z`, as the other models with
  exogenous regressors do. Their absence made the Monte Carlo tests unusable with a
  Markov-switching vector autoregressive null with exogenous regressors.
* Hidden Markov nulls with a single time series are now simulated correctly inside
  `MMCLRTest()`: the candidate model's variances are passed in the form the hidden
  Markov simulator reads.
* Simulated draws from a hidden Markov model with exogenous regressors now include the
  contribution of those regressors, which was previously dropped.
* All five Markov-switching simulators now reject a transition matrix containing
  non-finite entries. Such a matrix previously passed the column-sum check (which
  ignores missing values) and produced a series that never left its initial regime.
* `MMCLRTest()` now reports an informative error when the nuisance-parameter search
  evaluates no admissible candidate, instead of returning the internal penalty value
  as a p-value. This can happen when user-supplied search bounds exclude the null
  model's own parameter values.
* The number of initial values for simulated draws is no longer passed to the null
  model's control list when the null has one regime, where it is not a valid option.
* The `print` and `summary` methods for the class `BootLRTest` are removed. No
  function in the package ever created an object of that class.

# MSTest 0.1.9.9007

## Performance and namespace-only usage

* The autoregressive moment grid and extended transition matrix helpers
  (`argrid_MSARmdl`, `argrid_MSVARmdl`, `arP`) are now computed in C++ inside the
  estimation code instead of being fetched and called as R functions from C++ on
  every likelihood evaluation and EM iteration. Results are bit-identical; typical
  speedups are 10-20% for EM estimation and the Monte Carlo LR tests, and 1.6-2x
  for univariate `method = "MLE"` fits. The R helpers remain exported and are the
  reference implementations; C++ counterparts are available as
  `argrid_MSARmdl_cpp()`, `argrid_MSVARmdl_cpp()`, and `arP_cpp()`.
* The package no longer needs to be attached to estimate models: internal C++ code
  previously looked up R helpers on the search path (`library(MSTest)` required,
  and namespace-only usage such as `MSTest::MSARmdl()` or some parallel-worker
  setups failed); lookups now resolve through the package namespace.

# MSTest 0.1.9.9006

## Constrained EM for the transition matrix (`em_transition_constraint`)

* New control `em_transition_constraint` (default `0` = off) for the five
  Markov-switching model classes (`HMmdl()`, `MSARmdl()`, `MSARXmdl()`,
  `MSVARmdl()`, `MSVARXmdl()`): bounds every transition probability below by the
  given value during EM estimation (`p_ij >= eps`; because columns sum to 1 this is
  equivalent to the two-sided bound `eps <= p_ij <= 1-eps` used by Kasahara and
  Shimotsu (2018) and Qu and Zhuo (2021)). The constrained update is the exact
  maximizer of the expected complete-data log-likelihood over the bounded simplex
  (a closed-form water-filling solution), so the EM monotone-ascent property is
  preserved (restricted EM in the sense of Kim and Taylor, 1995). Starting values
  are projected into the bound. The default `0` (or a negative value) disables the
  constraint and is bit-identical to the previous behavior. Must be less than
  `1/k`; note the bound implies each diagonal entry is at most
  `1 - (k-1)*em_transition_constraint`, so choose it with this cap in mind for
  `k > 2`.
* New additive outputs: `em_transition_constraint` (echoed) and
  `P_constraint_binding` (k x k logical, TRUE where a fitted entry sits at the
  bound). Entries at the bound are boundary estimates and their standard errors
  are `NA`. Both apply to `method = "EM"` only; MLE fits return
  `P_constraint_binding = NULL` (use `mle_theta_low`/`mle_theta_upp` to bound the
  MLE path).
* A user-supplied `init_theta` is now validated: its transition-matrix block (the
  last `k*k` entries, `vec(P)` column-major) must be finite, in `[0,1]`, and
  column-stochastic (columns summing to 1). Previously malformed starting values
  were accepted and could be returned as invalid "fitted" transition matrices;
  they now raise an informative error.

# MSTest 0.1.9.9005

## MLE estimation (`method = "MLE"`): corrected optimizer-result handling and constraints

* Fixed a defect that made every `method = "MLE"` fit return its starting values: the
  result guard tested `res$status`, but `nloptr::slsqp()` returns `res$convergence`
  (positive codes are successes). MLE fits now return the optimized solution. All five
  Markov-switching classes were affected (`HMmdl()`, `MSARmdl()`, `MSARXmdl()`,
  `MSVARmdl()`, `MSVARXmdl()`).
* `MSVARmdl_mle()` now passes `deprecatedBehavior = FALSE` to `nloptr::slsqp()`, matching
  the other classes; previously its inequality constraints were interpreted with the
  reversed (deprecated) sign convention.
* The MSVAR stationarity constraint now bounds the companion-matrix eigenvalue moduli by
  1 (`1 - Mod(eigenvalue) >= 0`); the previous form permitted moduli up to 2, admitting
  explosive solutions. Non-finite eigenvalues map to a finite penalty so the optimizer's
  finite-difference Jacobian stays defined.
* `HMmdl()` with exogenous regressors: the variance floor was applied to the `betaZ`
  block of the parameter vector (pinning coefficients near zero) because the constraint
  selector did not skip it; the selector now covers the full parameter layout.
* `mle_variance_constraint` is now relative in every class: the smallest covariance
  eigenvalue is bounded below by `mle_variance_constraint * tr(Sigma_lin)/q`, where
  `Sigma_lin` is the one-regime fit covariance — the same anchoring as
  `em_variance_constraint`. Previously `HMmdl()`, `MSVARmdl()`, and `MSVARXmdl()` used an
  absolute floor (default `1e-3`); their defaults are now `0.01` on the relative scale.
* Starting values are projected into the user box (`mle_theta_low`/`mle_theta_upp`)
  before optimization, with the transition-probability block projected onto the
  column-sum-to-one simplex inside the box; infeasible random starts no longer error and
  burn retry attempts.
* A failed `slsqp()` run whose final iterate is finite, feasible, and better than the
  starting value is now kept (with a warning) instead of discarded.
* Transition-probability entries returned by the optimizer are clipped into [0, 1] (with
  column renormalization) before the final smoothing pass when boundary optima produce
  entries a rounding error outside the interval.
* MLE fits now return `converged` (codes 1-4) and `convergence_code` (the `nloptr`
  status); `estimMdl()` with `converge_check` no longer errors on MLE fits.
* The exported `HMmdl_mle()`, `MSARmdl_mle()`, and `MSVARmdl_mle()` raise an informative
  error when `mdl_in$sigma` is missing and a variance floor is requested.

# MSTest 0.1.9.9004

## EM estimation: corrected transition-matrix update and smoothed probabilities for Markov-switching AR/VAR models

* The EM update of the transition matrix in `MSARmdl()`, `MSARXmdl()`, `MSVARmdl()`, and
  `MSVARXmdl()` now computes the smoothed transition counts from the extended
  (regime-history) state, as required when the conditional density depends on lagged
  regimes (Hamilton 1994, sec. 22.4, eq. 22.4.16; Krolzig 1997, eq. 6.14 and sec. 9.3.5).
  Previously the counts were computed from marginal single-regime probabilities, a formula
  that is valid for hidden Markov models (p = 0) but not for switching-mean AR models;
  this could cause the EM iteration to reduce the likelihood and converge to points that
  are not likelihood optima.
* The smoothed regime probabilities (`St`) returned by the same four model classes are now
  the aggregate of the extended-state smoother over the date-t regime. Previously they were
  computed by a separate marginal recursion subject to the same limitation.
* `limP()` now guarantees a valid probability vector: at boundary or rank-deficient
  transition matrices the least-squares solve could return tiny negative entries, which
  corrupted the filter and smoother downstream; such solutions are now clipped at zero and
  renormalized. The guard is conditional, so results are bit-identical whenever the
  solution was already nonnegative (all interior transition matrices).
* The EM drivers now execute exactly `maxit` iterations and the returned `iterations`
  reports the true count (previously one additional iteration ran and the count was one
  too low).
* Louis (1982) standard errors: the expected transition counts now sum over the same
  sample range as the EM update (an order 1/T correction to transition-probability
  standard errors).
* New control `em_best_iterate` (default `TRUE`) for the five Markov-switching model
  classes: the EM returns the iterate with the highest log-likelihood visited, with the
  smoothed probabilities, residuals, and log-likelihood evaluated at that iterate (one
  additional E-step). Set to `FALSE` for the previous behavior (return the final iterate,
  whose reported log-likelihood and smoothed probabilities lag the parameters by one
  E-step). The new output element `descents` counts likelihood decreases observed along
  the EM path.
* The default of the `maxit_converge` control (maximum number of fresh starting values
  attempted when an estimation attempt returns errors or non-finite values) is now `10`
  (was `500`). The retry loop is silent and was never observed to need more than one
  attempt in extensive testing; the old default allowed a pathological worst case of
  hundreds of wasted estimations per start.
* The `MMCLRTest()` nuisance-parameter search box now applies the `CI_union` rule per
  parameter: each parameter's bounds are the union of its `eps` band and its plus/minus two
  standard-error interval where the standard error is finite. Previously a single
  non-finite standard error (for example a variance at the EM floor, whose standard error
  is `NA` by design) discarded the standard-error information for every parameter,
  shrinking the whole search box to the `eps` band.
* If every starting value fails estimation (each exhausting its `maxit_converge`
  attempts), the Markov-switching constructors now raise an informative error naming the
  model class and the relevant controls; previously this crashed with an unrelated
  low-level error (`replacement has length zero`) part-way through the multistart loop.
* The `converged` flag of EM fits obtained through `estimMdl()` now reports convergence
  under the criterion selected by the `conv` control, as the model constructors already
  did; previously the dispatcher replaced it with the parameter-change test regardless of
  the chosen criterion. MLE fits, which do not set the flag, keep the parameter-change
  fallback.
* New regression tests: EM likelihood ascent, `limP` validity at boundary transition
  matrices, and smoothed-probability consistency with the extended-state smoother.
* `HMmdl()` (p = 0) is unaffected: the marginal formulas are exact there and unchanged.
  Fits with a common (non-switching) mean are numerically unaffected beyond floating-point
  noise. Estimates for switching-mean fits change; attained log-likelihoods typically
  increase (small decreases of order 1e-2 are possible on individual datasets because the
  filter is initialized at the ergodic distribution implied by the transition matrix, whose
  dependence on the transition probabilities the update does not account for).

# MSTest 0.1.9.9002

## Pre-simulation freeze
* This development version is the frozen state used for the Rodriguez-Rondon & Dufour (2026)
  simulation study; it is not on CRAN. It will be released to CRAN as version 0.2.0 once the
  simulation study is finalized. The GitHub tag matches the package version: `v0.1.9.9002`
  is this state (pre-simulation freeze plus the EM regime-variance floor); `v0.1.9.9001` was
  the freeze alone, before the variance floor.

## IMPORTANT: results of the Monte Carlo LR tests change relative to 0.1.9
* For a given seed, `LMCLRTest()` and `MMCLRTest()` produce different numerical results than
  version 0.1.9 (p-values, critical values, and possibly the observed statistic, which can only
  weakly increase). This is a consequence of the warm-start, LR >= 0, and common-random-numbers
  changes described below. Everything else is unchanged bit-for-bit: model estimation
  (`ARmdl()`, `MSARmdl()`, etc. with default controls), the simulation functions (`simu*`), and
  the other testing procedures (`DLMCTest()`, `DLMMCTest()`, `CHPTest()`, `HLRTest()`) reproduce
  0.1.9 exactly. The R Journal article results are reproduced exactly by CRAN version 0.1.9
  (see the note in `inst/examples/article.R`). Setting `init_method = "random"` and `crn = FALSE`
  recovers the legacy behavior of the LR tests.

## Regime-variance floor in the EM algorithm (new default; constrained ML)
* The Gaussian Markov-switching likelihood is unbounded: a regime variance driven to zero on a
  few observations sends the likelihood to infinity, so the unconstrained maximum likelihood
  estimate does not exist (Kiefer and Wolfowitz 1956; Day 1969; Hamilton 1994, p. 689). With
  thorough multi-start estimation these degenerate modes are found often enough to distort
  Monte Carlo LR tests: the simulated null statistics acquire spurious spikes, inflating the
  simulated critical values and destroying power. (Earlier versions were partly shielded by
  numerical fragility: the degenerate paths tended to abort before converging; the numerical
  stability work in 0.1.9 made them reachable.)
* The Markov-switching constructors (`HMmdl()`, `MSARmdl()`, `MSARXmdl()`, `MSVARmdl()`,
  `MSVARXmdl()`) now constrain the regime variances during EM estimation, via the new control
  `em_variance_constraint` (default `0.01`): `sigma_k^2 >= 0.01 * sigma_linear^2`, where
  `sigma_linear^2` is the variance of the one-regime fit of the same data (for multivariate
  models the bound applies to the smallest eigenvalue of each regime covariance). Setting the
  control to `0` disables it and reproduces the previous unconstrained behaviour. The bound
  follows Kasahara and Shimotsu (2018) (on the variance rather than the standard-deviation
  scale) and is in the spirit of the constrained maximum likelihood formulation of Hathaway
  (1985, 1986).
* Clipping the variance update at the bound in each EM iteration is the exact constrained
  maximization step, so monotone ascent of the (constrained) likelihood is retained; starting
  values are projected onto the bound so this holds from the first iteration.
* Fitted models gain the additive fields `em_variance_constraint`, `sigma_floor`, and
  `sigma_floor_binding` (per-regime logical). Standard errors of variances that end at the
  bound are reported as `NA`, since they are boundary estimates.
* The constraint applies identically to the observed data and to every simulated sample inside
  `LMCLRTest()` and `MMCLRTest()` (each sample's bound comes from its own linear fit), so the
  Monte Carlo p-values remain exact: Monte Carlo validity holds for any statistic computed by
  the same rule on both sides, and the constrained-likelihood ratio is such a statistic. NOTE:
  transition probabilities remain unconstrained, so the tests continue to allow boundary values
  of the transition matrix.

## Warm-started estimation of the alternative model (new default)
* `LMCLRTest()` and `MMCLRTest()` gain an `init_method` control (default `"warmstart"`). The
  alternative (`k1`-regime) model is now also initialized at deterministic warm starts built by
  embedding the fitted null model into the `k1`-regime parameter space (duplicating regimes with
  a split transition column, so the embedded point attains exactly the null log-likelihood, then
  applying a small antisymmetric perturbation; one start per way of distributing the extra
  regimes). These compete with the existing `use_diff_init` random starts, and the identical
  procedure is applied to the observed data and to every simulated draw, preserving the
  exchangeability underlying the Monte Carlo p-value. See `warmstart_theta()` (new, exported).
  The embedding follows the null-hypothesis geometry of Kasahara & Shimotsu (2018) and the
  component-splitting initialization of the EM-test literature (Chen & Li 2009).
* Model constructors (`HMmdl()`, `MSARmdl()`, `MSARXmdl()`, `MSVARmdl()`, `MSVARXmdl()`) gain an
  additive `init_theta_extra` control: a list of extra deterministic starting vectors that
  compete with the random multi-start draws (unlike `init_theta`, which bypasses the multi-start
  search). Default behavior is unchanged bit-for-bit.

## LR statistic numerical policy: floored at 0, never an error
* For nested models the LR statistic is non-negative by construction; a negative computed value
  is a numerical optimization artifact. `LMCLRTest()` and `MMCLRTest()` no longer stop with
  "LRT_0 is negative": the observed statistic is set to 0 with a warning (when the magnitude is
  non-negligible), and simulated null statistics are treated identically inside `LR_samp_dist()`
  (previously, negative simulated draws were silently redrawn). Applying the same rule on both
  sides preserves exchangeability; the induced ties at 0 are handled by the randomized
  tie-breaking rule of Dufour (2006) already implemented in `MCpval()` and can only make the
  test conservative. This also removes a source of bias in simulation studies, where
  discarded negative-statistic replications previously inflated empirical rejection rates.
* For `k0 > 1`, the null log-likelihood is floored at the one-regime (linear) fit — a feasible
  point of the null space — identically on the observed and simulated sides.

## Common random numbers (CRN) across the MMC nuisance-parameter search
* `MMCLRTest()` gains a `crn` control (default `TRUE`): an identical estimation-RNG stream (EM
  starting values; master and parallel-worker streams) is replayed at every candidate theta
  evaluation, so that together with the pre-drawn innovations the MC p-value is a deterministic
  function of theta during the search — implementing Dufour (2006, Prop. 4.2) with the
  estimation randomness folded into the fixed disturbance vector u. This removes optimizer
  objective noise (which is size-safe but costs power and can trigger `threshold_stop`
  spuriously) and makes the search fully reproducible. The RNG state is saved and restored
  around each evaluation, so the optimizer's own search randomness and the user's session RNG
  are unaffected.
* The p-value at the initial (estimated) nuisance parameters is now evaluated with the same
  worker configuration and CRN stream as the optimizer's evaluations and returned as `pval_0`
  (additive output field); under `crn = TRUE` the reported `pval` satisfies `pval >= pval_0` by
  construction.

## Seeding scheme
* Internal seeds (optimizer trajectory, worker RNG streams, CRN stream) are now drawn from the
  `mc_seed` stream via `sample.int()` instead of being derived as `mc_seed + 1`, `mc_seed + 2`.
  The arithmetic scheme made replication r's optimizer stream identical to replication (r+1)'s
  data/estimation stream whenever an outer simulation study used consecutive `mc_seed` values —
  correlating replications. Drawn seeds remove this systematic collision (a draw-then-reseed
  construction keeps the observed-data estimation and the pre-drawn innovations bit-identical
  to 0.1.9 for a given `mc_seed`; only optimizer/worker streams change). When `mc_seed` is
  `NULL`, internal seeds are drawn from the ambient RNG state, so a script-level `set.seed()`
  makes both sequential and parallel runs fully reproducible. In the sequential legacy
  configuration (`mc_seed = NULL`, `crn = FALSE`, `workers = 0`) no internal seeding happens at
  all, so a script-seeded legacy run reproduces version 0.1.9 bit-for-bit (verified on the
  R Journal article's MMC example).
* Documentation note: GenSA is deterministic given the fixed starting value used by
  `MMCLRTest()`, so its search trajectory does not depend on any seed; pso and GA consume the
  optimizer seed.

## Other
* `MMCLRTest()`: when the p-value at the initial values already satisfies
  `pval_0 >= threshold_stop`, the nuisance-parameter search is skipped entirely and
  `pval = pval_0` is returned (`mmc_optimout` carries an early-stop marker). Previously the
  optimizer was always launched and stopped via its own threshold rule, wasting one evaluation
  (GenSA) or a full first swarm (pso). With `threshold_stop` slightly above the significance
  level, most true-null replications in a simulation study now cost no more than a Local MC run.
* `MMCLRTest()`: user-supplied `mdl_h0_control`/`mdl_h1_control` sublists are now merged with
  their defaults instead of replacing them, fixing an "argument is of length zero" error when a
  supplied sublist omitted `getSE`.
* `LMCLRTest()`: the p-value is computed before the null draws are sorted (sorting is now only
  used for the reported critical values); numerically equivalent, clearer semantics.
* Documentation fix: the `sigma` element of the DGP list for the univariate simulators
  (`simuAR()`, `simuARX()`, `simuMSAR()`, `simuMSARX()`) was documented as a standard
  deviation; it is (and always was) a **variance** (per-regime variances for the
  Markov-switching versions), consistent with the multivariate simulators and the estimation
  output convention. Documentation only; no change to any computation.

# MSTest 0.1.9

## Reproducibility note
* The internal standard-normal generator `randSN()` now uses `arma::randn` instead of a Box-Muller
  transform (faster, and avoids a `log(0)` edge case). IMPORTANT: this changes the random numbers
  drawn for a given `set.seed()`, so simulated series (the `simu*` functions) and Monte Carlo
  p-values (`LMCLRTest()`, `MMCLRTest()`, `DLMCTest()`, `DLMMCTest()`, `CHPTest()`) differ
  numerically from earlier versions. Test conclusions and validity are unaffected.

## Testing procedures
* `MMCLRTest()`: the observed likelihood ratio statistic is now held fixed across the
  nuisance-parameter search, following Dufour (2006), instead of being recomputed at each candidate
  value. This corrects the maximized Monte Carlo p-value (which could previously be slightly liberal).
* `MMCLRTest()`: pre-drawn simulation innovations are now held fixed across the optimization
  (fixed-error Monte Carlo; Dufour 2006, Prop. 4.2).
* `LMCLRTest()` and `MMCLRTest()`: added an `mc_seed` control for fully reproducible Monte Carlo
  p-values; the number of parallel workers is capped at `N` when more workers than replications are
  requested.
* `LMCLRTest()` and `MMCLRTest()`: robust handling of failed simulated draws. Non-finite draws are
  dropped before the p-value is computed. If the simulated null distribution cannot be built at all
  (every draw fails even after the re-draw safety), the functions now stop with an informative message
  (increase `use_diff_init` or inspect the fit) instead of returning an invalid value or crashing the
  optimizer. In `MMCLRTest()`, a candidate parameter value whose null cannot be simulated is penalized
  so the optimizer avoids it; the initial value (`theta_0`) is exempt so that the MMC p-value remains
  at least as large as the LMC p-value.
* `MMCLRTest()`: the GA optimizer now uses `popSize = 10` by default (GA's own default of 50 makes the
  search perform 50 x `maxit` expensive evaluations); additional GA controls can be passed through
  `optim_control`.
* `MCpval()`: the `type` argument now accepts both long and short spellings
  (`"geq"`, `"leq"`, `"two-tailed"`/`"two-tail"`, `"absolute"`/`"abs"`) and raises an informative error
  for an unrecognized value (previously it silently returned a sentinel). The documentation now matches
  the accepted values.
* `DLMMCTest()`: fixed the sign of the stationarity penalty so non-stationary candidate parameters
  are correctly avoided by the optimizer (previously, in some cases the maximized p-value could be
  returned as the raw penalty constant).
* `DLMCTest()` and `DLMMCTest()`: corrected the sample size used to simulate the null distribution
  of the moment-based statistics. The simulated moments are now computed from samples of length
  `T - p`, matching the number of AR(`p`) residuals used for the observed statistic and for the
  p-value calibration in `approxDistDL()` (previously `T`). This restores the exact exchangeability
  underlying the Monte Carlo p-value (Dufour & Luger 2017); the effect is negligible for large
  samples and grows with `p/T`.
* `print()`/`summary()` for `DLMMCTest` objects now display the nuisance parameter value that
  maximizes the Monte Carlo p-value (`theta_max_min`/`theta_max_prod`) alongside the moment
  statistics, matching the output of `DLMCTest` (display only; the returned object is unchanged).

## Estimation (EM)
* New `conv` control for the EM stopping criterion in `HMmdl()`, `MSARmdl()`, `MSARXmdl()`,
  `MSVARmdl()`, and `MSVARXmdl()`, with options `"loglik"` (relative log-likelihood change; the new
  default), `"theta"` (relative parameter change, the previous behavior), `"both"` (both, following
  Krolzig 1997), and `"loglik-A"`/`"both-A"` (Aitken-accelerated log-likelihood; Böhning et al. 1994,
  McLachlan and Krishnan 2008). A separate `ltol` control sets the log-likelihood tolerance
  (default `1e-7`); `thtol` (default `1e-6`) remains the parameter tolerance. NOTE: the default change
  from parameter-based stopping to `"loglik"` can change estimates slightly for a given `set.seed()`;
  set `conv = "theta"` to recover the previous behavior. Simulations show `"loglik"` matches the size
  and power of `"theta"` while converging substantially faster. Each fitted model now also reports a
  `converged` flag.
* Corrected the M-step mean update for Markov-switching AR and VAR models following Krolzig (1997)
  (the previous weighted-average update is exact only for hidden Markov models).
* Comprehensive numerical-stability improvements to the EM algorithm: guarded matrix inversions
  (`solve()` with fallback), Hamilton-filter underflow handling, degenerate-regime guards,
  positive-definite covariance regularization, and stationarity checks. Several data sets that
  previously triggered `solve(): solution not found` now estimate successfully.
* Faster Hamilton filter and Kim smoother (O(M) forward/backward recursions).
* Correct Kim-smoother handling for the transition-probability update (renormalization fix) and
  additional guards against transition-matrix corruption in degenerate replications.
* Fixed `MSVARXmdl()` to call `MSVARXmdl_em()` (not `MSVARmdl_em()`) in the single-initial-value EM
  branch (used when `use_diff_init = 1` with a user-supplied `init_theta`), so exogenous regressors
  are handled correctly on that path.

## Standard errors
* New `se_method = "louis"` control for the Markov-switching model constructors (`HMmdl()`,
  `MSARmdl()`, `MSARXmdl()`, `MSVARmdl()`, `MSVARXmdl()`), computing expected-complete-data
  standard errors (Louis 1982); automatic fallback from the observed-information Hessian to Louis
  when the Hessian is ill-conditioned.
* Transition-matrix standard errors now use a reduced (free-parameter) parameterization, fixing
  inflated or `NA` standard errors for `k >= 2`. Per-parameter step sizes are used in the numerical
  Hessian to keep transition probabilities within `[0, 1]`.

## Other
* Model constructors now validate `use_diff_init >= 1` (and `maxit_converge >= 1`) with a clear error
  instead of failing cryptically.
* C++ sources: made integer/double literal usage explicit throughout (no change to results).
* Added a unit-test suite (`testthat`) and an introductory vignette.

# MSTest 0.1.8
* made changes to some function examples.

# MSTest 0.1.7
* Made change in trycatch error message for HLRTest() to better describe optimization issues. 
* Made minor changes to article.R example file.


# MSTest 0.1.6
* Updated MLE estimation following deprecation of hin>=0 (inequality constraint direction) in slsqr
* Changed OLS unbiased estimates of models with k=1 to be consistent with MLE estimates. Package is for testing more than estimation so comparison with MLE-based tetsing is prioritized. 
* Changed use of arma::is_finite(X) to std::isfinite(X) because former is now deprecated.


# MSTest 0.1.5
* patch to compile following (Rcpp) Armadillo update (i.e., added proper namespace scopeas_scalar).


# MSTest 0.1.2
* Made change to MSARmdl(), MSVARmdl(), and HMmdl(). Specifically, when msmu or msvar is FALSE, output list copies single regime value for each k regime. This is needed for simulating the null when either msmu or msvar is FALSE in LMCLRTest() and MMCLRTest().
* Added option to use different number of initial values for estimating MSMs with observed data vs. for null distribution (see documentation for LMCLRTest() and MMCLRTest()).
* Updated USGNP data set to include 2022 Q3.
* MMCLRTest() now has the option to add lower and upper bounds for autoregressive coefficients and transition probabilities to help reduce errors from polyroot() when optimizing. MMC_bounds() has been updated to reflect this. 
* DLMMCTest() now has the option to add lower and upper bounds for autoregressive coefficients to help reduce errors from polyroot() when optimizing. DLMMC_bounds() has been created for this. 
* Fixed error in bootCV() used by CHPTest(). When NaN occurs, new draw is used. 
* Added option to allow user to specify 'mle_theta_low' and 'mle_theta_upp' which determine the lower and upper bounds for optimization in HMmdl(), MSARmdl(), and MSVARmdl() when "method='MLE'" is specified.
* print.CHPTest() now used two lines to print description.
* In HLRTest() user can now define entire grid for transition probabilities. 
* added new optional optimization routine for HLRparamSearch() (nloptr::slsqp() can be used now).
* Fixed bug in HLRTest() where grid for sigma options are properly used now. 
* Now using nearest_spd() from pracma instead of nearPD() from lmf package.
* Added classes for simulation functions
* Added new methods, namely: coef, fitted, predict, summary, residuals, nobs, plot
* Made changes to print method.  
* Changed methods for models, namely: logLiklihood now uses logLik, and aic and bic now use AIC and BIC methods.
* Updated USGNP dataset to include data up to end of 2023.  
* Updated `README.md` file  with usage of new methods.
* Updated `DESCRIPTION` file for changed dependencies and new version.

# MSTest 0.1.1

* Made changes to MMC LRT related functions for obtaining null distribution of statistical test.
* Added more examples. Examples that take long to complete are commented out but serve to get familiar with usage. 
* Fixed bug related to using init_theta (setting initial values of parameters) when estimating Markov models (i.e. MSARmdl(), HMmdl(), and MSVARmdl()). 
* Fixed bug in MMC_bound() when k0>1
* Updated `DESCRIPTION` file for new version.

# MSTest 0.1.0

* Added a `NEWS.md` file to track changes to the package.
* Added a `README.md` file to describe the package.
* First public version of package.
