# A negative likelihood-ratio statistic is set to 0 by the same rule for the
# observed sample and for every simulated sample, in every test function. The
# alternative model is deliberately under-optimized here (one EM iteration from
# one random start), which makes the raw statistic negative on both sides.

.floor_ctl <- function(...) list(N = 19, mc_seed = 5, init_method = "random", silence = TRUE,
                                 mdl_h1_control = list(maxit = 1, use_diff_init = 1, em_best_iterate = FALSE,
                                                       getSE = FALSE), ...)
.collect <- function(expr){
  w <- character(0)
  val <- withCallingHandlers(expr, warning = function(c){ w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
  list(val = val, w = w)
}

test_that("LMCLRTest sets negative statistics to 0 on the observed and the simulated side", {
  set.seed(21)
  y <- simuAR(list(n = 120, mu = 0, sigma = 1, phi = 0.3))$y
  r <- .collect(LMCLRTest(y, p = 1, k0 = 1, k1 = 2, control = .floor_ctl()))
  out <- r$val
  expect_true(-2 * (out$mdl_h0$logLike - out$mdl_h1$logLike) < -1)   # the raw observed statistic is negative
  expect_identical(as.numeric(out$LRT_0), 0)
  expect_true(all(out$LRN == 0))                                     # every simulated statistic was negative too
  expect_true(any(grepl("observed LR statistic was negative", r$w)))
  expect_true(any(grepl("simulated LR statistics were negative", r$w)))
  expect_true(out$pval > 0 && out$pval <= 1)                         # ties at 0 are broken at random
})

test_that("MMCLRTest and the augmented tests apply the same rule", {
  set.seed(21)
  y <- simuAR(list(n = 120, mu = 0, sigma = 1, phi = 0.3))$y
  m <- .collect(MMCLRTest(y, p = 1, k0 = 1, k1 = 2, control = .floor_ctl(maxit = 2, type = "pso")))
  expect_identical(as.numeric(m$val$LRT_0), 0)
  expect_true(any(grepl("observed LR statistic was negative", m$w)))
  expect_true(any(grepl("simulated LR statistics were negative", m$w)))
  # MMCLRTest does not return the simulated statistics. If they were left
  # negative, the observed 0 would exceed all 19 of them and the p-value would be
  # exactly 1/20 whatever the seed; with all of them set to 0 it is a tie-broken
  # rank, which equals 1/20 only one time in twenty. Four seeds are used so the
  # check does not rest on one tie-break.
  p0 <- c(m$val$pval_0, vapply(6:8, function(sd)
    suppressWarnings(MMCLRTest(y, p = 1, k0 = 1, k1 = 2,
                               control = modifyList(.floor_ctl(maxit = 2, type = "pso"), list(mc_seed = sd))))$pval_0, 0))
  expect_true(any(p0 > 1 / 20))
  expect_true(all(p0 > 0 & p0 <= 1))
  a <- .collect(aURfixLMCTest(y, p = 1, k0 = 1, k1 = 2, control = .floor_ctl()))
  expect_identical(as.numeric(a$val$LRT_0), 0)
  expect_true(all(a$val$LRN == 0))
  # the second component's simulated statistics: none is negative, and those
  # that were negative (most of them, with this under-optimized alternative and
  # this seed) are 0
  expect_true(all(a$val$LRN_fix >= 0) && mean(a$val$LRN_fix == 0) > 0.5)
  expect_true(any(grepl("simulated LR statistics were negative", a$w)))
})
