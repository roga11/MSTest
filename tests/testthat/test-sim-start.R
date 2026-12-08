# The setting 'sim_start' of LMCLRTest() and MMCLRTest() (regime of the first
# date of each simulated sample), and the rejection, before any simulation, of a
# candidate covariance matrix that is not positive definite in MMCLRTest() with
# several series.

ss_quiet <- function(expr) suppressWarnings(suppressMessages(expr))
ss_ctl <- function(...) c(list(N = N_SIM, mc_seed = 2, burnin = 0,
                               mdl_h0_control = list(use_diff_init = 3, getSE = FALSE),
                               mdl_h1_control = list(use_diff_init = 1, getSE = FALSE)), list(...))
# a series whose two-regime fit, as estimated, has the more persistent regime first
ss_series <- function(){
  set.seed(25)
  simuMSAR(list(n = 150, mu = c(0, 3), sigma = c(1, 1), phi = 0.3, k = 2, P = matrix(c(0.9, 0.1, 0.05, 0.95), 2, 2)))$y
}

test_that("sim_start = \"first\" in LMCLRTest orders the null fit by persistence and starts every sample in the first regime", {
  skip_on_cran()
  y <- ss_series()
  got <- new.env(); got$rule <- character(0); got$P <- list()
  real_sim <- MSTest:::LR_samp_dist
  local_mocked_bindings(LR_samp_dist = function(mdl_h0, ...){
    got$rule <- c(got$rule, if (is.null(mdl_h0$sim_init_regime)) "stationary" else mdl_h0$sim_init_regime)
    got$P <- c(got$P, list(mdl_h0$P))
    real_sim(mdl_h0, ...)
  }, .package = "MSTest")
  l0 <- ss_quiet(LMCLRTest(y, 1, 2, 3, control = ss_ctl()))
  lf <- ss_quiet(LMCLRTest(y, 1, 2, 3, control = ss_ctl(sim_start = "first")))
  ls <- ss_quiet(LMCLRTest(y, 1, 2, 3, control = ss_ctl(sim_start = "stationary")))
  expect_identical(got$rule, c("stationary", "first", "stationary"))
  expect_identical(l0$sim_start, "stationary"); expect_identical(lf$sim_start, "first")
  # the default is the stationary start: stating it changes nothing
  expect_identical(ls$LRN, l0$LRN); expect_identical(ls$pval, l0$pval); expect_identical(ls$mdl_h0$theta, l0$mdl_h0$theta)
  # the fit as estimated has the more persistent regime first, so the ordering is not vacuous here
  expect_gt(l0$mdl_h0$P[1, 1], l0$mdl_h0$P[2, 2])
  # with "first": least persistent regime first, in the returned fit and in the model simulated from
  expect_lt(lf$mdl_h0$P[1, 1], lf$mdl_h0$P[2, 2])
  expect_identical(got$P[[2]], lf$mdl_h0$P)
  expect_equal(lf$mdl_h0$theta, canonicalize_regimes(l0$mdl_h0)$theta, tolerance = 1e-12)
  # the observed statistic does not depend on the order of the regimes; the simulated samples do
  expect_equal(lf$LRT_0, l0$LRT_0, tolerance = 1e-10)
  expect_false(isTRUE(all.equal(c(lf$LRN), c(l0$LRN))))
  # same simulated statistics as the first component of aBfixLMCTest, which uses the same family
  b <- ss_quiet(aBfixLMCTest(y, 1, 2, 3, control = ss_ctl()))
  expect_identical(lf$pval, b$pval_lmc)
})

test_that("with sim_start = \"first\" a simulated sample begins in the first regime of the ordered fit", {
  skip_on_cran()
  y <- ss_series()
  real_simu <- MSTest:::simuMdl
  # take the model the test simulates from, and simulate from it directly
  got <- new.env()
  local_mocked_bindings(LR_samp_dist = function(mdl_h0, k1, N, burnin, ...){ got$mdl <- mdl_h0; got$burnin <- burnin; rep(1, N) },
                        .package = "MSTest")
  lf <- ss_quiet(LMCLRTest(y, 1, 2, 3, control = ss_ctl(sim_start = "first")))
  expect_false(is.null(got$mdl))
  expect_identical(got$burnin, 0)
  m <- got$mdl
  # no noise, lag coefficient kept: the first value of a path that starts in regime 1 is the mean of regime 1
  m$sigma <- m$sigma * 0; m$stdev <- m$stdev * 0
  for (s in 1:20){
    set.seed(s); ysim <- real_simu(m, m$p, m$q, m$k, 0, FALSE)$y
    expect_equal(ysim[1], m$mu[1], tolerance = 1e-8)
  }
  expect_identical(nrow(ysim), nrow(y))
})

test_that("sim_start in MMCLRTest: ordinary box with the first-regime start, and its interplay with box_boundary", {
  skip_on_cran()
  y <- ss_series()
  # the transition matrix sits in theta by columns: the first and the fourth of its positions are P[1,1] and P[2,2]
  mrec <- new.env(); mrec$rule <- character(0); mrec$n <- integer(0); mrec$P11 <- numeric(0); mrec$P22 <- numeric(0)
  seen <- function(theta, mdl_h0){
    mrec$rule <- c(mrec$rule, if (is.null(mdl_h0$sim_init_regime)) "stationary" else mdl_h0$sim_init_regime)
    pp <- which(as.numeric(mdl_h0$theta_P_ind) == 1)
    mrec$n <- c(mrec$n, mdl_h0$n); mrec$P11 <- c(mrec$P11, theta[pp[1]]); mrec$P22 <- c(mrec$P22, theta[pp[4]]); 0.5
  }
  local_mocked_bindings(MMCLRpval_fun = function(theta, mdl_h0, ...) seen(theta, mdl_h0),
                        MMCLRpval_fun_min = function(theta, mdl_h0, ...) -seen(theta, mdl_h0), .package = "MSTest")
  mctl <- ss_ctl(maxit = 20, silence = TRUE, eps = 0.005, CI_union = FALSE)
  mf <- ss_quiet(MMCLRTest(y, 1, 2, 3, control = c(mctl, list(sim_start = "first"))))
  expect_identical(mf$sim_start, "first")
  expect_true(length(mrec$rule) > 5 && all(mrec$rule == "first") && all(mrec$n == nrow(y)))
  expect_lt(mf$mdl_h0$P[1, 1], mf$mdl_h0$P[2, 2])
  pp <- which(as.numeric(mf$mdl_h0$theta_P_ind) == 1)
  expect_identical(as.numeric(mf$mdl_h0$theta[pp[c(1, 4)]]), as.numeric(diag(mf$mdl_h0$P)))
  # the search moved the transition probabilities, and every candidate keeps the order of the fit:
  # the first regime is the less persistent one (the fitted values are 0.02 apart and the box is 0.005 on each
  # side, so the two cannot cross)
  expect_gt(mf$mdl_h0$P[2, 2] - mf$mdl_h0$P[1, 1], 0.015)
  expect_gt(length(unique(mrec$P11)), 1)
  expect_true(all(mrec$P11 < mrec$P22))
  expect_null(mf$boundary_mode)                              # the box is the ordinary one
  mrec$rule <- character(0)
  mo <- ss_quiet(MMCLRTest(y, 1, 2, 3, control = mctl))
  expect_identical(mo$sim_start, "stationary"); expect_true(all(mrec$rule == "stationary"))
  expect_gt(mo$mdl_h0$P[1, 1], mo$mdl_h0$P[2, 2])
  # box_boundary always uses the first-regime start
  mb <- ss_quiet(MMCLRTest(y, 1, 2, 3, control = c(mctl, list(box_boundary = "union", sim_start = "first"))))
  expect_identical(mb$sim_start, "first")
  expect_error(ss_quiet(MMCLRTest(y, 1, 2, 3, control = c(mctl, list(box_boundary = "union", sim_start = "stationary")))),
               "cannot be used with 'box_boundary'")
})

test_that("sim_start is checked before anything is estimated", {
  y <- ss_series()
  local_mocked_bindings(estimMdl = function(...) stop("estimation was reached"), .package = "MSTest")
  for (f in list(LMCLRTest, MMCLRTest)){
    expect_error(f(y, 1, 2, 3, control = list(sim_start = "first")), "requires burnin = 0")
    expect_error(f(y, 1, 2, 3, control = list(sim_start = "first", burnin = 10)), "requires burnin = 0")
    expect_error(f(y, 1, 1, 2, control = list(sim_start = "first", burnin = 0)), "k0 >= 2")
    expect_error(f(y, 1, 2, 3, control = list(sim_start = "last", burnin = 0)), "must be \"stationary\" or \"first\"")
    expect_error(f(y, 1, 2, 3, control = list(sim_start = c("first", "first"), burnin = 0)), "must be \"stationary\" or \"first\"")
    expect_error(f(y, 1, 2, 3, control = list(sim_start = TRUE, burnin = 0)), "must be \"stationary\" or \"first\"")
    expect_error(f(y, 1, 1, 2, control = list(sim_start = "stationary")), "estimation was reached")
  }
})

test_that("with several series, a candidate covariance matrix that is not positive definite never reaches the simulation", {
  skip_on_cran()
  set.seed(31)
  y2 <- simuMSVAR(list(n = 120, p = 1, q = 2, mu = rbind(c(0, 0), c(3, 3)), sigma = list(diag(2), diag(2)),
                       phi = diag(0.2, 2), k = 2, P = matrix(c(0.9, 0.1, 0.1, 0.9), 2, 2)))$y
  rec <- new.env(); rec$mineig <- numeric(0)
  seen <- function(theta){
    rec$mineig <- c(rec$mineig, min(eigen(matrix(c(theta[7], theta[8], theta[8], theta[9]), 2, 2), symmetric = TRUE)$values))
    0.5
  }
  local_mocked_bindings(MMCLRpval_fun = function(theta, mdl_h0, ...) seen(theta),
                        MMCLRpval_fun_min = function(theta, mdl_h0, ...) -seen(theta), .package = "MSTest")
  # one-regime null: theta = (mu1, mu2, four lag coefficients, s11, s21, s22). A wide interval for the
  # covariance s21 lets the search propose matrices that are not positive definite.
  ctl <- list(N = N_SIM, mc_seed = 3, maxit = 40, silence = TRUE, type = "pso", CI_union = FALSE,
              eps = c(rep(0.01, 7), 5, 0.01),
              mdl_h0_control = list(getSE = FALSE), mdl_h1_control = list(use_diff_init = 1, getSE = FALSE))
  m <- ss_quiet(MMCLRTest(y2, 1, 1, 2, control = ctl))
  expect_identical(as.numeric(m$mdl_h0$theta_sig_ind), c(0, 0, 0, 0, 0, 0, 1, 1, 1))
  expect_true(m$optim_diagnostics$pd_penalty_hits > 0)                 # such candidates were proposed and rejected
  expect_true(length(rec$mineig) > 0 && all(rec$mineig > 0))           # none of them was simulated
  # every candidate of the search was either rejected or simulated; the p-value at the estimate is one more call
  expect_equal(m$optim_diagnostics$feval, length(rec$mineig) - 1 + m$optim_diagnostics$pd_penalty_hits)
})

test_that("with one series there is no covariance matrix to check", {
  skip_on_cran()
  fake_pval()
  y1 <- ss_series()
  m1 <- ss_quiet(MMCLRTest(y1, 1, 1, 2, control = list(N = N_SIM, mc_seed = 3, maxit = 3, silence = TRUE,
                                                      mdl_h0_control = list(getSE = FALSE), mdl_h1_control = list(use_diff_init = 1, getSE = FALSE))))
  expect_true(is.na(m1$optim_diagnostics$pd_penalty_hits))
})

test_that("the two fixed-point tests accept only the starting rule they use", {
  skip_on_cran()
  y1 <- ss_series()
  ctl <- function(...) list(N = N_SIM, mc_seed = 3, mdl_h0_control = list(getSE = FALSE),
                            mdl_h1_control = list(use_diff_init = 1, getSE = FALSE), ...)
  expect_error(aURfixLMCTest(y1, 1, 1, 2, control = ctl(sim_start = "first")),
               "aURfixLMCTest: sim_start = \"first\" is not available")
  expect_error(aBfixLMCTest(y1, 1, 2, 3, control = ctl(sim_start = "stationary")),
               "aBfixLMCTest: sim_start = \"stationary\" is not available")
  expect_error(aURfixLMCTest(y1, 1, 1, 2, control = ctl(sim_start = "last")), "must be \"stationary\" or \"first\"")
  expect_error(aBfixLMCTest(y1, 1, 2, 3, control = ctl(sim_start = c("first", "first"))), "must be \"stationary\" or \"first\"")
  # the rule the test uses may be stated: same result as without it, and no warning about the name
  w <- character(0)
  a0 <- ss_quiet(aURfixLMCTest(y1, 1, 1, 2, control = ctl()))
  a1 <- withCallingHandlers(aURfixLMCTest(y1, 1, 1, 2, control = ctl(sim_start = "stationary")),
                            warning = function(e){ w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") },
                            message = function(e) invokeRestart("muffleMessage"))
  expect_false(any(grepl("unknown names in control", w)))
  expect_identical(a1$pval, a0$pval); expect_identical(a1$LRN_fix, a0$LRN_fix)
  expect_identical(a1$sim_start, "stationary")
})

test_that("a candidate covariance matrix with an entry that is not finite is rejected, not an error", {
  env <- new.env(); env$pd_hits <- 0L
  f <- MSTest:::.mmc_admissible_wrap(function(theta, ...) 0.5, list(3:5), 2, -100, env)
  expect_identical(f(c(0, 0, 1, 0.2, 1)), 0.5)
  for (bad in c(NaN, NA, Inf, -Inf)){
    expect_identical(f(c(0, 0, 1, bad, 1)), -100)
    expect_identical(f(c(0, 0, bad, 0.2, 1)), -100)
  }
  expect_identical(env$pd_hits, 8L)
  expect_identical(f(c(0, 0, 1, 2, 1)), -100)        # not positive definite: rejected as before
})
