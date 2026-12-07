## Submission

This is a minor release (0.2.0). It is not fully backward compatible with 0.1.9: results
of several functions change for the same data and seed, some defaults change, and five
exported helper functions are removed. The changes are listed in NEWS.md; its first section,
"What changes results", states what differs from 0.1.9 and why.

Main changes since 0.1.9:

* Estimation by EM (the default) of Markov switching autoregressive and vector
  autoregressive models with a switching mean: the update of the transition probabilities
  used a formula that is exact without autoregressive lags, but only approximate with
  lags and a switching mean. Estimates were close to the maximum of the likelihood but
  not at it. The update is now exact, so these estimates and the smoothed regime
  probabilities change.
* Estimation with `method = "MLE"` (not the default): in version 0.1.9 only, a fit
  returned its starting values, with a warning, instead of the optimum. This is corrected;
  for example the estimates of the model of Hamilton (1989) are again those of 0.1.8.
* Some reported fields were wrong in some configurations and are corrected: regime means
  of multivariate models when the mean does not switch, forecasts for horizons of two or
  more, and fitted values with a switching mean.
* The likelihood ratio tests `LMCLRTest()` and `MMCLRTest()` estimate the alternative
  model from additional starting values built from the null fit, bound the regime
  variances from below during estimation, simulate samples of the same length as the
  data, and (for `MMCLRTest()`) use common random numbers across the search. Their
  p-values therefore differ from 0.1.9 for a given seed.
* New functions: `aURfixLMCTest()`, `aURdiffLMCTest()`, `aURdiffMMCTest()` and
  `aBfixLMCTest()` (tests for nulls with a unit root or an absorbing regime),
  `canonicalize_regimes()` and `warmstart_theta()`.
* New optional settings of the estimation and testing functions (constraints on
  variances, transition probabilities and autoregressive roots; options of the search
  box of `MMCLRTest()`).
* Removed: five exported helpers. `interMSARmdl()` and `interMSVARmdl()` were not used
  by any function of the package; `chpDmat()`, `calc_mu2t()` and `calc_mu2t_mv()` were
  internal steps of `CHPTest()`, which now computes them itself. Also removed: the
  `print` and `summary` methods of a class `BootLRTest` that no function created.
* Data: `USGNP` now holds real GNP, and `USGNP` and `USRGDP` are extended to 2026Q3.
* Input that cannot be used (for example a setting outside its range, or a constant
  series) is now reported with an error that names it.
* The package no longer imports `pracma` and `rlang`.

## Test environments

* local: macOS (aarch64), R 4.4.0
* win-builder (Windows Server 2022, x86_64): R-release (4.6.2), R-devel (2026-11-17 r90926)
  and R-oldrelease (4.5.3)

## R CMD check results

0 errors | 0 warnings | 0 notes on the three win-builder environments (Status: OK).

Some URLs in the documentation (DOI links to publishers and pages of
fred.stlouisfed.org) refuse automated requests and can be reported as 403 or as a
timeout by the URL check. They open in a browser.

## Reverse dependencies

There are no reverse dependencies for this package.
