# Numerical safeguards of the EM algorithm: what the filter, the smoother and
# the update of the transition matrix do when a quantity they divide by is zero
# or not finite, or when a regime has no weight.

.g_mdl <- function(y) list(y = y, q = 1L, msmu = TRUE, msvar = TRUE, exog = FALSE)
.g_th  <- function(P) matrix(c(0, 2, 1, 1, as.numeric(P)), ncol = 1)

test_that("an observation at which every regime density underflows does not spread NaN", {
  set.seed(3)
  y <- matrix(rnorm(150, 1, 1), 150, 1); y[75, 1] <- 1e6
  th <- .g_th(matrix(c(.9, .1, .1, .9), 2))
  E <- MSTest:::ExpectationM_HMmdl(th, .g_mdl(y), 2L)
  expect_identical(E$logLike, -Inf)                       # the likelihood of that observation is 0
  for (nm in c("xi_t_t", "xi_tp1_t", "xi_t_T")){
    expect_true(all(is.finite(E[[nm]])))
    expect_equal(rowSums(E[[nm]]), rep(1, 150), tolerance = 1e-10)
  }
  M <- MSTest:::EMaximization_HMmdl(th, .g_mdl(y), E, 2L)
  expect_true(all(is.finite(M$theta)))
  expect_equal(colSums(M$P), c(1, 1), tolerance = 1e-12)
  expect_true(all(M$P >= 0 & M$P <= 1))
})

# Predicted probabilities are exactly 0 here; the smoother and the transition
# update must still return valid output (several safeguards act together: a
# clamp on the denominators and fallbacks for non-finite rows and columns).
test_that("an exactly absorbing starting column gives finite smoothed probabilities and a valid update", {
  set.seed(3)
  y <- matrix(rnorm(150, 1, 1), 150, 1)
  th <- .g_th(matrix(c(.9, .1, 0, 1), 2))                 # regime 2 absorbing: predicted probabilities reach 0
  E <- MSTest:::ExpectationM_HMmdl(th, .g_mdl(y), 2L)
  expect_true(all(is.finite(E$xi_t_T)))
  expect_true(all(E$xi_t_T >= 0))
  expect_equal(rowSums(E$xi_t_T), rep(1, 150), tolerance = 1e-10)
  M <- MSTest:::EMaximization_HMmdl(th, .g_mdl(y), E, 2L)
  expect_equal(colSums(M$P), c(1, 1), tolerance = 1e-12)
  expect_true(all(M$P >= 0 & M$P <= 1))
  # the same start through the constructor: finite, valid, and the standard errors return
  f <- suppressWarnings(HMmdl(y, 2, NULL, list(init_theta = as.numeric(th))))
  expect_true(is.finite(f$logLike))
  expect_equal(colSums(f$P), c(1, 1), tolerance = 1e-10)
  expect_true(f$se_status %in% c("regular", "flat", "not_maximum", "nonfinite"))
  expect_true(all(f$se_fixed[7:8]))                       # the absorbing column is held fixed
})

test_that("a regime without weight keeps its parameters and its transition column", {
  set.seed(3)
  y <- matrix(rnorm(150, 1, 1), 150, 1)
  # regime 2 cannot be entered and sits far from the data: zero smoothed weight
  th <- matrix(c(1, 50, 1, 3, 1, 0, .4, .6), ncol = 1)
  E <- MSTest:::ExpectationM_HMmdl(th, .g_mdl(y), 2L)
  expect_true(sum(E$xi_t_T[, 2]) < 1e-6 * 150)
  M <- MSTest:::EMaximization_HMmdl(th, .g_mdl(y), E, 2L)
  expect_true(all(is.finite(M$theta)))
  expect_equal(as.numeric(M$theta[2]), 50)                # mean of the empty regime unchanged
  expect_equal(as.numeric(M$theta[4]), 3)                 # variance unchanged
  expect_equal(as.numeric(M$P[, 2]), c(.4, .6))           # transition column unchanged
  expect_equal(colSums(M$P), c(1, 1), tolerance = 1e-12)
  # A regime with a tiny but positive weight (about 5e-9, below 1e-6 n): it is
  # entered with probability 1e-10 and differs from the data. Updating it from
  # that weight would give ratios dominated by rounding; it is left unchanged.
  th2 <- matrix(c(1, 3, 1, 2, 1 - 1e-10, 1e-10, .4, .6), ncol = 1)
  E2 <- MSTest:::ExpectationM_HMmdl(th2, .g_mdl(y), 2L)
  w2 <- sum(E2$xi_t_T[, 2])
  expect_true(w2 > 0 && w2 < 1e-6 * 150)
  M2 <- MSTest:::EMaximization_HMmdl(th2, .g_mdl(y), E2, 2L)
  expect_equal(as.numeric(M2$theta[c(2, 4)]), c(3, 2))
  expect_equal(as.numeric(M2$P[, 2]), c(.4, .6))
})

test_that("autoregressive model: absorbing start, underflow, and a regime without weight", {
  set.seed(5)
  y <- simuAR(list(n = 150, mu = 1, sigma = 1, phi = 0.4))$y
  valid <- function(f){
    expect_true(is.finite(f$logLike) || identical(f$logLike, -Inf))
    expect_true(all(is.finite(f$theta)))
    expect_true(all(is.finite(f$St)))
    expect_equal(rowSums(f$St), rep(1, nrow(f$St)), tolerance = 1e-8)
    expect_equal(colSums(f$P), c(1, 1), tolerance = 1e-10)
    expect_true(all(f$P >= 0 & f$P <= 1))
  }
  # exactly absorbing starting column
  valid(suppressWarnings(MSARmdl(y, 1, 2, list(init_theta = c(1, 2, 0.4, 1, 1, .9, .1, 0, 1), getSE = FALSE))))
  # an observation at which every regime density underflows
  yy <- y; yy[75, 1] <- 1e6
  valid(suppressWarnings(MSARmdl(yy, 1, 2, list(init_theta = c(0, 2, 0.1, 1, 1, .9, .1, .1, .9), getSE = FALSE,
                                                maxit = 3, em_variance_constraint = 0))))
  # a regime that cannot be entered: its variance and transition column are not updated
  f <- suppressWarnings(MSARmdl(y, 1, 2, list(init_theta = c(1, 50, 0.1, 1, 3, 1, 0, .4, .6), getSE = FALSE)))
  expect_identical(f$regime_empty, c(FALSE, TRUE))
  expect_equal(as.numeric(f$theta[5]), 3)                 # variance of the empty regime unchanged
  expect_equal(as.numeric(f$theta[8:9]), c(.4, .6))       # its transition column unchanged
  expect_true(abs(f$theta[4] - 1) > 1e-3)                 # the regime in use was updated
})

test_that("a transition column that cannot be computed keeps its previous values", {
  set.seed(3)
  y <- matrix(rnorm(150, 1, 1), 150, 1)
  th <- matrix(c(0, 2, 1, 1, .9, .1, .2, .8), ncol = 1)
  E <- MSTest:::ExpectationM_HMmdl(th, .g_mdl(y), 2L)
  # one filtered probability of regime 2 is not a number: the transition counts
  # out of regime 2 cannot be computed
  E$xi_t_t[10, 2] <- NaN
  M <- MSTest:::EMaximization_HMmdl(th, .g_mdl(y), E, 2L)
  expect_true(all(is.finite(M$P)))
  expect_identical(as.numeric(M$P[, 2]), c(.2, .8))        # column of regime 2 unchanged
  expect_false(isTRUE(all.equal(as.numeric(M$P[, 1]), c(.9, .1))))   # column of regime 1 updated
  expect_equal(colSums(M$P), c(1, 1), tolerance = 1e-12)
})

test_that("updated transition probabilities lie in [0, 1] and each column sums to 1", {
  set.seed(3)
  y <- matrix(rnorm(150, 1, 1), 150, 1)
  th <- matrix(c(0, 2, 1, 1, .9, .1, .2, .8), ncol = 1)
  E <- MSTest:::ExpectationM_HMmdl(th, .g_mdl(y), 2L)
  # smoothed probabilities made inconsistent with the filtered ones (as rounding
  # can do on a much smaller scale): the raw ratios no longer sum to 1 by column
  E$xi_t_T[, 1] <- E$xi_t_T[, 1] * 1.5
  M <- MSTest:::EMaximization_HMmdl(th, .g_mdl(y), E, 2L)
  expect_true(all(M$P >= 0 & M$P <= 1))
  expect_equal(colSums(M$P), c(1, 1), tolerance = 1e-12)
})

test_that("many lagged regime combinations: smoothed probabilities stay finite and sum to 1", {
  skip_on_cran()
  # three regimes and three lags: 81 combinations of current and lagged regimes,
  # most with a probability close to 0 because the regimes are persistent
  # (the smoother also rescales these probabilities at every step, which only
  # matters with a thousand or more combinations; that is not tested here)
  set.seed(8)
  y <- simuMSAR(list(n = 250, k = 3, mu = c(-2, 0, 2), sigma = c(1, 1, 1), phi = c(.3, .1, .1),
                     P = matrix(c(.98, .01, .01, .01, .98, .01, .01, .01, .98), 3)))$y
  f <- suppressWarnings(MSARmdl(y, 3, 3, list(getSE = FALSE, use_diff_init = 1, maxit = 30)))
  expect_true(is.finite(f$logLike))
  expect_true(all(is.finite(f$St)) && all(f$St >= 0))
  expect_equal(rowSums(f$St), rep(1, nrow(f$St)), tolerance = 1e-8)
  expect_equal(colSums(f$P), c(1, 1, 1), tolerance = 1e-10)
})

test_that("vector autoregressive model: absorbing start, underflow, and a regime without weight", {
  set.seed(5)
  y <- simuVAR(list(n = 150, q = 2, p = 1, mu = c(1, 1), sigma = diag(2), phi = diag(2) * 0.3))$y
  # theta: means of the two regimes, the four autoregressive coefficients, the
  # two covariance matrices (lower triangle), the transition matrix by column
  th <- function(mu2, P) c(1, 1, mu2, .3, 0, 0, .3, 1, 0, 1, 3, 0, 3, P)
  valid <- function(f){
    expect_true(is.finite(f$logLike) || identical(f$logLike, -Inf))
    expect_true(all(is.finite(f$theta)))
    expect_true(all(is.finite(f$St)))
    expect_equal(rowSums(f$St), rep(1, nrow(f$St)), tolerance = 1e-8)
    expect_equal(colSums(f$P), c(1, 1), tolerance = 1e-10)
    expect_true(all(f$P >= 0 & f$P <= 1))
  }
  # exactly absorbing starting column
  valid(suppressWarnings(MSVARmdl(y, 1, 2, list(init_theta = th(c(2, 2), c(.9, .1, 0, 1)), getSE = FALSE))))
  # an observation at which every regime density underflows
  yy <- y; yy[75, ] <- 1e6
  valid(suppressWarnings(MSVARmdl(yy, 1, 2, list(init_theta = th(c(2, 2), c(.9, .1, .1, .9)), getSE = FALSE,
                                                 maxit = 3, variance_constraint = 0))))
  # a regime that cannot be entered: its covariance matrix and transition column are not updated
  f <- suppressWarnings(MSVARmdl(y, 1, 2, list(init_theta = th(c(50, 50), c(1, 0, .4, .6)), getSE = FALSE)))
  expect_identical(f$regime_empty, c(FALSE, TRUE))
  expect_equal(as.numeric(f$theta[12:14]), c(3, 0, 3))    # covariance matrix of the empty regime unchanged
  expect_equal(as.numeric(f$theta[17:18]), c(.4, .6))     # its transition column unchanged
  expect_true(max(abs(f$theta[9:11] - c(1, 0, 1))) > 1e-3)   # the regime in use was updated
})
