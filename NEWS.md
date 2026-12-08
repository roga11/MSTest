# MSTest 0.2.0

## What changes results

For the same data, settings and seed, the p-values of `LMCLRTest()` and
`MMCLRTest()` differ from those of 0.1.9, and so do the estimates of Markov
switching models. The main reasons:

* The EM update of the transition matrix in `MSARmdl()`, `MSARXmdl()`,
  `MSVARmdl()` and `MSVARXmdl()` was an approximation when the mean switches:
  it did not use the regimes of the lagged observations, on which each
  observation depends. It is now exact. Estimates and the smoothed
  probabilities `St` change.
* The regime variances are bounded below during estimation
  (`variance_constraint`, default `0.01` times the one-regime variance).
  Without a bound the likelihood is unbounded and a fit can collapse onto a
  few observations.
* Random starting values are drawn differently (variances in the units of the
  data), so a fit from random starts differs for a given seed.
* EM returns the best iterate visited (`em_best_iterate = TRUE`), and the
  search of `MMCLRTest()` uses common random numbers (`crn = TRUE`) and never
  reports a p-value below the local one (`pval_0`).
* In the tests, the alternative model is also started from values built from
  the fit of the null model (`init_method = "warmstart"`, the default).
* Simulated samples have as many observations as the observed sample (they
  had `p` fewer), and their regime path starts from a draw from the
  stationary distribution instead of regime 1 (this matters most with a short
  `burnin`).
* A negative likelihood ratio statistic is set to 0, for the observed and the
  simulated samples alike, instead of stopping or being redrawn.
* `MMCLRTest()` with a null of two or more regimes simulates each candidate
  from its own transition matrix; before, all used the estimated one.
* In version 0.1.9 only, `method = "MLE"` returned the best of its starting
  values (with a warning) instead of the optimum in every fit; it now returns
  the optimum, under corrected constraints.
* `HLRTest()` p-values and critical values can only increase for the same
  seed. The `CHPTest()` statistics change for the switching-variance
  alternative; its bootstrap samples now have as many observations as the
  data, so bootstrap p-values change for both alternatives.
* `DLMCTest()` gives the same results. `DLMMCTest()` can differ slightly
  through the standard errors that set its search box (see Standard errors and
  Fixes).
* `simuHMM()`, `simuMSAR()`, `simuMSARX()`, `simuMSVAR()` and `simuMSVARX()`
  give a different series for a given seed (see Simulation functions).

Some new behaviour can be switched off: `init_method = "random"`, `crn = FALSE`
in `MMCLRTest()`, `variance_constraint = 0`, `em_best_iterate = FALSE`. This
does not reproduce 0.1.9, because the corrections cannot be switched off.

## New functions

* `aURfixLMCTest()`, `aBfixLMCTest()`, `aURdiffLMCTest()` and `aURdiffMMCTest()`
  combine two Monte Carlo likelihood ratio tests and reject only if both
  reject (`pval` is the larger p-value). They protect the level when the null
  model may have a unit root or an absorbing regime.
* `aURfixLMCTest()` (one series) repeats the local test with the sum of the
  autoregressive coefficients set to 1; `aBfixLMCTest()` (`k0 >= 2`,
  `burnin = 0`) repeats it with the most persistent regime made absorbing.
* `aURdiffLMCTest()` and `aURdiffMMCTest()` run the test on the series in
  levels and on its first difference with one lag fewer.
* `canonicalize_regimes()` relabels the regimes of a fitted model by
  increasing probability of staying. The estimation functions do not call it.
* `warmstart_theta()` builds the starting values of the alternative model from
  the fit of the null model.

## Monte Carlo likelihood ratio tests

* New settings of `LMCLRTest()` and `MMCLRTest()`: `init_method`, `Z_burnin`
  (regressors during the burn-in: `"mean"`, the default, or `"first"`, for
  step dummies), and `transition_constraint_h0`, `transition_constraint_h1`
  (bound on the transition probabilities of each fit; default `0`, none).
* When the null model restricts a parameter and `mdl_h1_control` is silent
  about it, the alternative gets the same restriction: `msmu`, `msvar`, the
  stationarity margin and, when `k0 >= 2`, the variance bounds. A warning says
  so, except for a variance bound at its default.
* With `k0 >= 2`, the null log-likelihood is replaced by that of the one-regime
  model when the latter is larger, on observed and simulated samples.
* New setting `sim_start` of `LMCLRTest()` and `MMCLRTest()`: `"stationary"`
  (the default) draws the regime of the first date of each simulated sample
  from the stationary distribution; `"first"` orders the regimes of the fitted
  null by persistence and starts the regime path of every sample from the
  least persistent one, for a null model with an absorbing regime (`k0 >= 2`,
  `burnin = 0`). `aURfixLMCTest()` and `aBfixLMCTest()` keep their own
  rule (stationary and first regime) and stop when the other one is asked for.
* New outputs `sim_n` and `sim_start` (length of the simulated samples, rule
  for the regime of their first date).
* `Z` must be a numeric matrix with one row per observation of `Y`.

### `MMCLRTest()`

* `crn` (default `TRUE`): the fits use the same random starting values at every
  parameter value, so the p-value is a fixed function of the parameters.
* New output `pval_0`, the local Monte Carlo p-value at the estimate; `pval` is
  never below it. The search is skipped when `pval_0 >= threshold_stop`.
* `eps` can be one number per parameter; `1` at every transition probability
  of a column searches that column over all of [0, 1].
* `box_include` gives values or ranges the box must contain, for example the
  unit root with `stationary_constraint = FALSE` (a setting of `MMCLRTest()`).
  With `estim_union = FALSE`
  the interval of a parameter is exactly its range.
* `box_boundary` (`"union"` or `"face"`) and `boundary_R` give search sets for a
  null model with an absorbing regime (`k0 >= 2`, `burnin = 0`).
* `box_match_constraints = TRUE` makes the stationarity margin of the null fit
  also limit the box (default `FALSE`).
* In the control of `MMCLRTest()` the lower limit of variances in the box is
  now `variance_low`; `variance_constraint`, its name in 0.1.9, is still
  accepted there. In the model functions `variance_constraint` is the
  estimation bound.
* New outputs `theta_low`, `theta_upp` (the box searched; printed by
  `summary()`) and `optim_diagnostics` (number of evaluations, range of the
  candidates, `type = "early_stop"` when `threshold_stop` ended the search).
* `mdl_h0_mmc` is now a list with `theta`, `logLike` and `note`: the point of
  the maximum is not an estimate, so it has no standard errors or fitted
  values. The estimate stays in `mdl_h0`.
* With `k0 >= 2` the search runs over the free entries of each transition
  column, so every candidate has columns summing to 1.
* With several series, a candidate whose covariance matrix is not positive
  definite is rejected before any sample is simulated;
  `optim_diagnostics$pd_penalty_hits` counts them. Such a candidate was already
  rejected, after every simulation from it had failed, so results with
  `crn = TRUE` are the same; with `crn = FALSE` they can differ.
* Internal seeds are drawn from the `mc_seed` stream, so consecutive `mc_seed`
  values in a simulation study no longer share random numbers.

## Estimation

* `variance_constraint` (default `0.01`) bounds each regime variance below by
  that fraction of the one-regime variance, under EM and MLE.
  `variance_constraint_upp` adds an optional upper bound (default none).
* With several series the bounds hold for every linear combination of the
  series (`variance_constraint_rule = "relative"`, the default), so they do not
  depend on units; `"trace"` bounds the smallest eigenvalue instead.
* `em_variance_constraint` and `mle_variance_constraint` are accepted as earlier
  names. The MLE floor of `HMmdl()`, `MSVARmdl()` and `MSVARXmdl()` was an
  absolute `1e-3`; it is now relative, with default `0.01` as in the other
  classes.
* `transition_constraint` bounds every transition probability below, under EM
  and MLE (default `0`; must be below `1/k`). `em_transition_constraint` is
  accepted as another name.
* `stationarity_constraint` keeps a margin from the unit root in `ARmdl()`,
  `ARXmdl()`, `MSARmdl()` and `MSARXmdl()` (default `0`, none).
* New outputs flag estimates at a bound: `sigma_floor_binding`,
  `sigma_ceiling_binding`, `P_constraint_binding`, `phi_constraint_binding`.
* `em_best_iterate` (default `TRUE`): EM returns the iterate with the highest
  log-likelihood visited. The output `descents` counts iterations at which the
  log-likelihood fell.
* `init_theta_extra`: further starting vectors that compete with the random
  ones. `maxit_converge` now defaults to `10` (was `500`).
* `regime_empty` flags a regime to which the fit assigns essentially no
  observations; such a fit should be re-estimated.
* MLE fits report `converged` and `convergence_code`.
* Random starting values of the variances are drawn in the units of the data;
  with several series, those of the means follow the correlation of the series.
* `HMmdl()` mean update: with `msmu = FALSE` it converged to the mean times
  `T/(T-1)` and was not precision weighted, and it ignored regressors.
* `limP()` stays accurate when every regime is close to absorbing and never
  returns negative probabilities.
* Settings are checked: `method` must be `"EM"` or `"MLE"`; `use_diff_init`,
  `maxit_converge` and `use_diff_init_sim` one whole number of at least 1;
  `init_theta` of the length of `theta`, with a valid transition matrix; in
  the tests, `k1` must exceed `k0`.
* A model with `k > 1`, `msmu = FALSE` and `msvar = FALSE` is an error. If every
  starting value fails, the error names the model function.

## Standard errors

* One routine (`thetaSE()`) computes the standard errors of every model, in the
  estimation functions and in the tests.
* The Hessian is no longer modified when it cannot be inverted (this could make
  R hang). New output `se_status`: `"regular"`, `"flat"` (only the
  parameters involved get `NA`), `"not_maximum"` or `"nonfinite"`.
* A parameter estimated at a bound (including a transition probability within
  `1/n` of 0 or 1) gets `NA` and is held fixed; new output `se_fixed`.
* The numerical step for a mean is a tenth of the error standard deviation, so
  standard errors no longer depend on the level of the data. Coefficients
  close to zero also get more accurate standard errors.
* `se_method = "louis"` is computed only on request, no longer as a fallback.
  `nearPD_used` is always `FALSE`.

## Simulation functions

* `simuHMM()`, `simuMSAR()`, `simuMSARX()`, `simuMSVAR()` and `simuMSVARX()` draw
  the first regime from the stationary distribution of the transition matrix.
  With the entry `sim_init_regime = "first"` in the model list they start in
  the first regime instead.
* The five switching simulators stop with an error when the transition matrix
  has entries that are not finite.
* `simuVAR()` and `simuVARX()` start the first `p` values at the mean of the
  process (they started at the intercept).
* The help of `simuAR()`, `simuARX()`, `simuMSAR()` and `simuMSARX()` now says
  that `sigma` is a variance, as it always was.

## Other tests and methods

* `CHPTest()` is faster for the switching-variance alternative.
* `HLRTest()`: grid points at which the two regimes are identical are skipped.
* `DLMMCTest()`: `eps` can be one number per coefficient; a negative `eps` and
  a box that excludes the estimate are errors.
* `MCpval()`: the two-sided p-value is at most 1, and an observed statistic
  that is not a number gives `NA` with a warning.
* `predict()`: forecasts more than one period ahead are correct (matrix
  powers), start after the last observation, and work for `VARmdl` and
  multivariate `Nmdl` fits. Regressors are held at their sample means.
* `fitted()` of the switching AR and VAR models is the observation minus the
  residual.

## Data

* `USGNP` now holds real GNP (FRED series GNPC96), from 1947Q2 to 2026Q3,
  like `hamilton84GNP` and `chp10GNP`. Results computed from `USGNP` change.
* `USRGDP` is extended to 2026Q3. The whole series is the current FRED
  vintage, so values of earlier quarters are revised.

## Removed and changed interfaces

* `print()` and `summary()` methods for class `BootLRTest` (no function created
  such objects); `interMSARmdl()` and `interMSVARmdl()` (unused).
* `chpDmat()`, `calc_mu2t()` and `calc_mu2t_mv()`; `chpStat()` no longer takes
  the argument `ltmt`, and `CHPbootCV()` has a new argument `burnin`.

## Fixes

* `MMCLRTest()`: settings lists for `mdl_h0_control` or `mdl_h1_control`
  without `getSE` stopped with an error.
* `MMCLRTest()` could return the internal penalty as a p-value, or a parameter
  vector that is not finite or has transition columns not summing to 1. These
  are now errors, as is a box that excludes the estimate (unless
  `estim_union = FALSE`).
* `LMCLRTest()` and `MMCLRTest()` failed for a `MSVARXmdl()` null
  (`MSVARXmdl()` did not return `Z`); `MMCLRTest()` failed for a hidden Markov
  null with one series.
* `LMCLRTest()` and `MMCLRTest()` with `p = 0` and regressors simulated the
  null samples without the regressor term.
* A one-regime null no longer warns about unknown names in the control once
  per simulated sample.
* `MMCLRTest()` and `DLMMCTest()`: one number for `phi_low` or `phi_upp` with
  two or more autoregressive coefficients stopped with an error.
* `MMC_bounds()` and `DLMMC_bounds()`: one parameter without a finite standard
  error removed the `CI_union` widening for all parameters.
* `estimMdl()`, and through it `converge_check` in the tests, judged EM
  convergence by the parameter change whatever `conv` said, and stopped with
  an error for MLE fits.
* EM ran one iteration more than `maxit`, and `iterations` was one too low.
* `HMmdl()` with several series and a switching mean reported `intercept` and
  `beta` from a transposed matrix of means; with one series, `stdev` held the
  variance.
* `MSVARmdl()` and `MSVARXmdl()` with two or more lags: `intercept`, `beta` and
  `fitted` used only the first lag and, for `MSVARXmdl()`, ignored the
  regressors. Fitted values of `MSVARXmdl()` and `HMmdl()`
  now include the regressors.
* `ARXmdl()` and `VARXmdl()`: `mu`, `logLike`, `AIC` and `BIC` used regressor
  means over all dates instead of the dates in the regression.
* `CHPTest()`: three errors in the switching-variance statistic; results now
  agree with Carrasco, Hu and Ploberger (2014, Table III). `rho_b` must now lie
  strictly between 0 and 1 (values of 1 or more used to be accepted; very
  large values could exhaust memory or never return).
* `HLRTest()`: simulated statistics were maxima over part of the grid only,
  which made p-values and critical values too small.
* A series that takes a single value (in any column of `Y`) is reported by
  name in the ten model functions. It used to stop with an error about a
  singular matrix.
* `combine_stat()` and `DLMMCpval_fun()` stop with an error for a type other
  than `"min"` or `"prod"`. `combine_stat()` used to return zeros, and
  `DLMMCpval_fun()` printed a message and returned a p-value.
* `MMCLRTest()` checks `variance_low` (one number greater than 0 and less
  than 1) and `lambda` (one positive number); `DLMMCTest()` checks `lambda`.
  Values outside these ranges used to be accepted.

## Performance and dependencies

* EM estimation, MLE fits of univariate models and the Monte Carlo tests are
  faster.
* The package works without being attached (for example `MSTest::MSARmdl()`,
  or in parallel workers).
* `pracma` and `rlang` are no longer imported.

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
