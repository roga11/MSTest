# Output flags: a regime left without observations (regime_empty), and a
# maximized Monte Carlo search ended by threshold_stop (optim_diagnostics$type).

test_that("a regime that receives no observations is flagged", {
  expect_identical(MSTest:::.regime_empty(cbind(c(1, 1, 1), c(0, 0, 0))), c(FALSE, TRUE))
  expect_identical(MSTest:::.regime_empty(cbind(c(.5, .5), c(.5, .5))), c(FALSE, FALSE))
  expect_null(MSTest:::.regime_empty(NULL))
  # the threshold is 1e-6 times the number of observations
  n <- 1000
  St <- cbind(rep(1, n), c(0.9e-6 * n, rep(0, n - 1)), c(1.1e-6 * n, rep(0, n - 1)))
  expect_identical(MSTest:::.regime_empty(St), c(FALSE, TRUE, FALSE))
  set.seed(3)
  y <- matrix(rnorm(150, 1, 1), 150, 1)
  # Regime 2 starts far from the data and cannot be entered (both columns of
  # the starting transition matrix are (1, 0)), so it never receives weight.
  m <- suppressWarnings(HMmdl(y, 2, NULL, list(init_theta = c(1, 50, 1, 1, 1, 0, 1, 0), getSE = FALSE)))
  expect_true(m$converged)
  expect_identical(m$regime_empty, c(FALSE, TRUE))
  expect_equal(as.numeric(m$theta[c(2, 4)]), c(50, 1))   # its parameters were never updated
  ma <- suppressWarnings(MSARmdl(y, 1, 2, list(init_theta = c(1, 50, 0.1, 1, 1, 1, 0, 1, 0), getSE = FALSE)))
  expect_identical(ma$regime_empty, c(FALSE, TRUE))
  # an ordinary fit has no empty regime
  set.seed(4)
  y2 <- simuHMM(list(n = 200, q = 1, mu = as.matrix(c(-2, 2)), sigma = list(as.matrix(1), as.matrix(1)),
                     k = 2, P = matrix(c(.9, .1, .1, .9), 2)))$y
  m2 <- suppressWarnings(HMmdl(y2, 2, NULL, list(use_diff_init = 3, getSE = FALSE)))
  expect_identical(m2$regime_empty, c(FALSE, FALSE))
})

test_that("relabeling regimes carries the empty-regime flag", {
  set.seed(4)
  y <- simuHMM(list(n = 200, q = 1, mu = as.matrix(c(-2, 2)), sigma = list(as.matrix(1), as.matrix(1)),
                    k = 2, P = matrix(c(.95, .05, .2, .8), 2)))$y
  m <- suppressWarnings(HMmdl(y, 2, NULL, list(use_diff_init = 3, getSE = FALSE)))
  m$regime_empty <- c(TRUE, FALSE)                        # marker to follow through the relabeling
  mc <- canonicalize_regimes(m)
  swapped <- !isTRUE(all.equal(as.numeric(mc$P), as.numeric(m$P)))
  expect_identical(mc$regime_empty, if (swapped) c(FALSE, TRUE) else c(TRUE, FALSE))
})

test_that("a search ended by threshold_stop is marked, whether skipped or stopped partway", {
  # The Monte Carlo p-value function is replaced by a known function of the
  # candidate: 0.2 at the null estimate, rising with the distance from it, at
  # most 0.9. The search logic is then exercised without any simulation.
  fake <- function(theta, mdl_h0, ...) min(0.9, 0.2 + 20 * max(abs(as.numeric(theta) - as.numeric(mdl_h0$theta))))
  local_mocked_bindings(MMCLRpval_fun = fake,
                        MMCLRpval_fun_min = function(theta, mdl_h0, ...) -fake(theta, mdl_h0),
                        .package = "MSTest")
  set.seed(21)
  y <- simuAR(list(n = 120, mu = 0, sigma = 1, phi = 0.3))$y
  run <- function(thr) suppressWarnings(MMCLRTest(y, p = 1, k0 = 1, k1 = 2,
           control = list(N = 19, mc_seed = 9, maxit = 40, silence = TRUE, type = "pso", threshold_stop = thr,
                          mdl_h1_control = list(use_diff_init = 1, getSE = FALSE))))
  # the search runs and stops once a candidate reaches the threshold
  a <- run(0.5)
  expect_equal(a$pval_0, 0.2)
  expect_true(a$pval >= 0.5)
  expect_identical(a$optim_diagnostics$type, "early_stop")
  expect_false(isTRUE(a$mmc_optimout$early_stop))         # a search did run
  expect_true(a$optim_diagnostics$feval > 1)
  # the threshold is already met at the starting point: the search is skipped
  b <- run(0.1)
  expect_identical(b$optim_diagnostics$type, "early_stop")
  expect_true(isTRUE(b$mmc_optimout$early_stop))
  expect_identical(as.integer(b$optim_diagnostics$feval), 0L)   # no search evaluation
  expect_equal(b$pval, 0.2)
  # the threshold is never reached: the optimizer is reported
  c0 <- run(1)
  expect_true(c0$pval < 1)
  expect_identical(c0$optim_diagnostics$type, "pso")
})
