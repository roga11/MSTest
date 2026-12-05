# Variance constraint (floor and ceiling), its names, the starting values and
# the minimum Hessian step.

gen_hmm2 <- function(seed, n = 200){
  set.seed(seed)
  simuHMM(list(n = n, k = 2, q = 2, mu = rbind(c(0, 0), c(1.5, 1)),
               sigma = list(matrix(c(1, .4, .4, 1), 2), matrix(c(2, .5, .5, 2), 2)),
               P = matrix(c(.9, .1, .1, .9), 2)))$y
}
gen_msar <- function(seed, n = 250, sig = c(1, 6)){
  set.seed(seed)
  simuMSAR(list(n = n, k = 2, mu = c(0, 3), sigma = sig, phi = 0.5,
                P = matrix(c(.9, .1, .1, .9), 2)))$y
}
weig <- function(S, L) MSTest:::.sigma_whiten_eig(S, L)

test_that("one name sets the floor for both estimation methods; earlier names still work", {
  y <- gen_msar(2)
  th0 <- c(0, 3, .5, 1, 6, .9, .1, .1, .9)
  a <- MSARmdl(y, 1, 2, control = list(init_theta = th0, variance_constraint = 0.05, getSE = FALSE))
  b <- MSARmdl(y, 1, 2, control = list(init_theta = th0, em_variance_constraint = 0.05, getSE = FALSE))
  expect_identical(a$theta, b$theta)
  expect_identical(a$sigma_floor, b$sigma_floor)
  lin <- ARmdl(y, 1, control = list(getSE = FALSE))
  expect_equal(a$sigma_floor, 0.05 * as.numeric(lin$sigma))
  expect_equal(a$variance_constraint, 0.05)
  expect_equal(a$control$em_variance_constraint, 0.05)
  # the stored control refits without a conflict
  expect_no_error(MSARmdl(y, 1, 2, control = a$control))
  # default
  d <- MSARmdl(y, 1, 2, control = list(init_theta = th0, getSE = FALSE))
  expect_equal(d$variance_constraint, 0.01)
  expect_equal(d$sigma_floor, 0.01 * as.numeric(lin$sigma))
  expect_identical(d$sigma_ceiling, Inf)
  expect_identical(d$sigma_ceiling_binding, c(FALSE, FALSE))
})

test_that("wrong values of the variance settings are errors", {
  y <- gen_msar(2, n = 120)
  f <- function(...) MSARmdl(y, 1, 2, control = list(getSE = FALSE, ...))
  expect_error(f(variance_constraint = 2), "at most 1")
  expect_error(f(em_variance_constraint = 2), "at most 1")
  expect_error(f(variance_constraint = -0.1), "non-negative")
  expect_error(f(variance_constraint_upp = 0.5), "at least 1")
  expect_error(f(variance_constraint = 1, variance_constraint_upp = 1), "larger than")
  expect_error(f(variance_constraint_upp = -3), "positive number")
  expect_error(f(variance_constraint = 0.02, em_variance_constraint = 0.05), "two names")
  expect_error(f(variance_constraint_rule = "matrix"), "relative")
  Y <- gen_hmm2(1, n = 120)
  expect_error(HMmdl(Y, 2, control = list(variance_constraint_rule = "trace", variance_constraint_upp = 5)),
               "not available")
  # an infinite ceiling is no ceiling
  expect_identical(f(variance_constraint_upp = Inf)$sigma_ceiling, Inf)
  # a different floor under the name of the method not in use is not a conflict
  expect_no_error(f(variance_constraint = 0.02, mle_variance_constraint = 0.05))
})

test_that("several series: the floor is relative to the one-regime covariance matrix", {
  Y <- gen_hmm2(101)
  set.seed(1)
  m <- HMmdl(Y, 2, control = list(use_diff_init = 3, getSE = FALSE, variance_constraint = 0.9))
  S <- Nmdl(Y, control = list(getSE = FALSE))$sigma
  L <- t(chol(S))
  ev <- sapply(m$sigma, weig, L = L)
  expect_true(all(ev >= 0.9 - 1e-8))
  expect_true(any(abs(ev - 0.9) < 1e-8))
  expect_identical(m$sigma_floor_binding, apply(ev, 2, min) <= 0.9 * (1 + 1e-6))
  expect_equal(m$sigma_floor, 0.9 * S, ignore_attr = TRUE)
  expect_identical(m$variance_constraint_rule, "relative")
  # the earlier rule bounds the eigenvalues of the matrix itself
  set.seed(1)
  tr <- HMmdl(Y, 2, control = list(use_diff_init = 3, getSE = FALSE, variance_constraint = 0.9,
                                   variance_constraint_rule = "trace"))
  fl <- 0.9 * mean(diag(S))
  expect_equal(tr$sigma_floor, fl)
  expect_true(all(sapply(tr$sigma, function(x) min(eigen(x)$values)) >= fl - 1e-8))
})

test_that("with the relative rule a fit does not depend on the units of a series", {
  ll <- function(Y, ...){
    set.seed(11)
    HMmdl(Y, 2, control = list(use_diff_init = 3, getSE = FALSE, ltol = 1e-12, maxit = 5000, ...))$logLike
  }
  for (i in 1:3){
    Y <- gen_hmm2(100 + i)
    for (a in c(100, 0.01)){
      d <- ll(Y %*% diag(c(1, a))) + nrow(Y) * log(a) - ll(Y)
      expect_lt(abs(d), 1e-6)
    }
  }
  # the earlier rule does depend on them
  Y <- gen_hmm2(101)
  d <- ll(Y %*% diag(c(1, 0.01)), variance_constraint_rule = "trace") + nrow(Y) * log(0.01) -
       ll(Y, variance_constraint_rule = "trace")
  expect_gt(abs(d), 1)
})

test_that("with a series on a small scale the two-regime fit is at least as good as the one-regime fit", {
  set.seed(5)
  y1 <- rnorm(200)
  Y <- cbind(y1, 1e-2 * (0.5 * y1 + rnorm(200)))
  lin <- Nmdl(Y, control = list(getSE = FALSE))
  set.seed(6)
  m <- HMmdl(Y, 2, control = list(use_diff_init = 3, getSE = FALSE))
  expect_gt(m$logLike, lin$logLike - 1e-6)
  set.seed(6)
  tr <- HMmdl(Y, 2, control = list(use_diff_init = 3, getSE = FALSE, variance_constraint_rule = "trace"))
  expect_lt(tr$logLike, lin$logLike - 10)
})

test_that("variance ceiling, one series", {
  y <- gen_msar(2)
  lin <- ARmdl(y, 1, control = list(getSE = FALSE))
  set.seed(3)
  w <- NULL
  u <- withCallingHandlers(
    MSARmdl(y, 1, 2, control = list(use_diff_init = 3, variance_constraint_upp = 1.2)),
    warning = function(x){ w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  expect_equal(u$sigma_ceiling, 1.2 * as.numeric(lin$sigma))
  expect_true(all(u$sigma <= u$sigma_ceiling * (1 + 1e-10)))
  expect_true(any(u$sigma_ceiling_binding))
  expect_identical(u$sigma_ceiling_binding, as.numeric(u$sigma) >= u$sigma_ceiling * (1 - 1e-6))
  # the variance at the ceiling is held fixed in the standard errors, and the
  # check of parameters at a bound looks below the ceiling, not above it
  expect_true(is.na(u$theta_se[which(u$theta_sig_ind == 1)[u$sigma_ceiling_binding]]))
  expect_false(any(grepl("increases when", w)))
  # the optimizer of the likelihood reaches the same constrained maximum
  mm <- MSARmdl(y, 1, 2, control = list(method = "MLE", init_theta = u$theta, variance_constraint_upp = 1.2,
                                        getSE = FALSE))
  expect_lt(abs(mm$logLike - u$logLike), 0.05)
  expect_true(all(mm$sigma <= u$sigma_ceiling * (1 + 1e-6)))
  # started from a fit without a ceiling, the optimizer still ends inside it
  set.seed(3)
  free <- MSARmdl(y, 1, 2, control = list(use_diff_init = 3, getSE = FALSE))
  expect_gt(max(free$sigma), u$sigma_ceiling)
  m2 <- MSARmdl(y, 1, 2, control = list(method = "MLE", init_theta = free$theta, variance_constraint_upp = 1.2,
                                        getSE = FALSE))
  expect_true(all(m2$sigma <= u$sigma_ceiling * (1 + 1e-5)))
})

test_that("variance floor and ceiling together, several series", {
  Y <- gen_hmm2(101)
  set.seed(1)
  m <- HMmdl(Y, 2, control = list(use_diff_init = 3, getSE = FALSE, variance_constraint = 0.9,
                                  variance_constraint_upp = 1.05, ltol = 1e-10))
  L <- m$sigma_con$L
  ev <- sapply(m$sigma, weig, L = L)
  expect_true(all(ev >= 0.9 - 1e-8) && all(ev <= 1.05 + 1e-8))
  expect_true(any(m$sigma_floor_binding) && any(m$sigma_ceiling_binding))
  expect_equal(m$sigma_ceiling, 1.05 * m$sigma_con$sigma_lin, ignore_attr = TRUE)
  # same constrained maximum by direct optimization of the likelihood
  mm <- HMmdl(Y, 2, control = list(method = "MLE", init_theta = m$theta, variance_constraint = 0.9,
                                   variance_constraint_upp = 1.05, getSE = FALSE))
  expect_lt(abs(mm$logLike - m$logLike), 0.05)
  evm <- sapply(mm$sigma, weig, L = L)
  expect_true(all(evm >= 0.9 - 1e-5) && all(evm <= 1.05 + 1e-5))
  # started from a fit without a ceiling, the optimizer still ends inside it
  set.seed(1)
  free <- HMmdl(Y, 2, control = list(use_diff_init = 3, getSE = FALSE))
  expect_gt(max(sapply(free$sigma, weig, L = L)), 1.05)
  m2 <- HMmdl(Y, 2, control = list(method = "MLE", init_theta = free$theta, variance_constraint_upp = 1.05,
                                   getSE = FALSE))
  expect_true(all(sapply(m2$sigma, weig, L = L) <= 1.05 + 1e-5))
})

test_that("a model estimated by MLE is judged with the floor of that method", {
  y <- gen_msar(2, sig = c(1, 1))
  lin <- ARmdl(y, 1, control = list(getSE = FALSE))
  m <- suppressWarnings(MSARmdl(y, 1, 2, control = list(method = "MLE", mle_variance_constraint = 0.9,
                                                         init_theta = c(0, 3, .5, 1, 1, .9, .1, .1, .9))))
  expect_equal(m$sigma_floor, 0.9 * as.numeric(lin$sigma))
  expect_true(all(m$sigma >= m$sigma_floor * (1 - 1e-6)))
  expect_true(any(m$sigma_floor_binding))
  expect_true(any(m$se_fixed[m$theta_sig_ind == 1]))
})

test_that("the alternative inherits floor, ceiling and rule as one setting", {
  inh <- MSTest:::.inherit_variance_floor
  h0 <- list(variance_constraint = 0.05, variance_constraint_upp = 20, variance_constraint_rule = "trace")
  w <- NULL
  out <- withCallingHandlers(inh(list(), h0, k0 = 2),
                             warning = function(x){ w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  expect_length(w, 3)
  expect_true(all(grepl("applied to the alternative", w)))
  expect_equal(out$variance_constraint, 0.05)
  expect_equal(out$variance_constraint_upp, 20)
  expect_identical(out$variance_constraint_rule, "trace")
  # any of the three floor names stated for the alternative stops the floor being inherited
  for (nm in c("variance_constraint", "em_variance_constraint", "mle_variance_constraint")){
    h1 <- stats::setNames(list(0.02), nm)
    out <- suppressWarnings(inh(h1, list(variance_constraint = 0.05, em_variance_constraint = 0.05), k0 = 2))
    expect_identical(names(out), nm)
  }
  # nothing for a one-regime null; no warning at the defaults
  expect_identical(inh(list(), h0, k0 = 1), list())
  expect_no_warning(inh(list(), list(em_variance_constraint = 0.01, variance_constraint_rule = "relative"), k0 = 2))
})

test_that("one-regime constructors accept the variance names without a warning", {
  y <- gen_msar(2, n = 100)
  ctl <- list(variance_constraint = 0.01, em_variance_constraint = 0.01, mle_variance_constraint = 0.01,
              variance_constraint_upp = 5, variance_constraint_rule = "trace", getSE = FALSE)
  expect_no_warning(ARmdl(y, 1, control = ctl))
  expect_no_warning(Nmdl(y, control = ctl))
  expect_no_warning(VARmdl(cbind(y, rev(y)), 1, control = ctl))
})

test_that("variance_low is the search-box limit of MMCLRTest; the earlier name still works", {
  r <- MSTest:::.resolve_variance_low
  expect_equal(r(list(variance_constraint = 0.01, variance_low = 0.05), "variance_low", "f")$variance_constraint, 0.05)
  expect_equal(r(list(variance_constraint = 0.03, variance_low = NULL), "variance_constraint", "f")$variance_low, 0.03)
  expect_error(r(list(variance_constraint = 0.03, variance_low = 0.05), c("variance_constraint", "variance_low"), "f"),
               "two names")
  out <- r(list(variance_constraint = 0.03, variance_low = 0.03), c("variance_constraint", "variance_low"), "f")
  expect_equal(out$variance_low, 0.03)
})

test_that("random starting values are in the units of the data", {
  # one series: the variance start scales with the variance
  base <- list(phi = 0.5, mu = 1, stdev = 1, msmu = TRUE, msvar = TRUE)
  set.seed(9); t1 <- MSTest:::initVals_MSARmdl(base, 2)
  big <- base; big$stdev <- 10; big$mu <- 10
  set.seed(9); t10 <- MSTest:::initVals_MSARmdl(big, 2)
  expect_equal(t10[4:5], 100 * t1[4:5])
  expect_equal(t10[1:2], 10 * t1[1:2])
  expect_true(all(t1[4:5] >= 0.1 & t1[4:5] <= 2))
  # several series: rescaling a series rescales the start
  S <- matrix(c(1, .5, .5, 2), 2); D <- diag(c(1, 100))
  h <- list(mu = c(1, 2), sigma = S, msmu = TRUE, msvar = TRUE, exog = FALSE)
  hD <- h; hD$mu <- as.numeric(D %*% h$mu); hD$sigma <- D %*% S %*% D
  set.seed(4); a <- MSTest:::initVals_HMmdl(h, 2)
  set.seed(4); b <- MSTest:::initVals_HMmdl(hD, 2)
  expect_equal(b[1:4], a[1:4] * c(1, 100, 1, 100))
  expect_equal(b[5:10], a[5:10] * c(1, 100, 1e4, 1, 100, 1e4))
  # with a unit covariance matrix the start is the earlier one: variances
  # between q and q + 4, no covariance
  hI <- h; hI$sigma <- diag(2)
  set.seed(4); e <- MSTest:::initVals_HMmdl(hI, 2)
  expect_equal(e[c(6, 9)], c(0, 0))
  expect_true(all(e[c(5, 7, 8, 10)] > 2 & e[c(5, 7, 8, 10)] < 6))
  # the mean starts of correlated series are correlated
  hC <- h; hC$sigma <- matrix(c(1, .9, .9, 1), 2)
  set.seed(4); mu <- t(replicate(400, MSTest:::initVals_HMmdl(hC, 2)[1:2] - c(1, 2)))
  expect_gt(cor(mu[, 1], mu[, 2]), 0.8)
  expect_equal(apply(mu, 2, sd), c(3, 3), tolerance = 0.15)
})

test_that("standard errors of coefficients do not depend on the units of the series", {
  # a sample in which one cross coefficient is estimated very close to zero
  set.seed(98)
  n <- 300
  e <- matrix(rnorm(2 * n), n)
  Y <- matrix(0, n, 2)
  for (t in 2:n) Y[t, ] <- c(0.5 * Y[t - 1, 1], 0.3 * Y[t - 1, 2]) + e[t, ]
  m1 <- VARmdl(Y, 1)
  pos <- which(m1$theta_phi_ind == 1)
  expect_lt(abs(m1$theta[pos][3]), 1e-3)
  for (a in c(1e3, 1e5)){
    m2 <- VARmdl(Y %*% diag(c(1, a)), 1)
    # coefficient of lagged series j in the equation of series i scales by s_i / s_j
    sc <- c(1, 1 / a, a, 1)
    expect_equal(as.numeric(m2$theta[pos]), as.numeric(m1$theta[pos]) * sc, tolerance = 1e-6)
    expect_true(all(is.finite(m2$theta_se[pos])))
    expect_equal(as.numeric(m2$theta_se[pos]), as.numeric(m1$theta_se[pos]) * sc, tolerance = 1e-5)
  }
  # the minimum step is used only where the default step is smaller
  st <- MSTest:::.se_steps_full(m1)
  x  <- abs(as.numeric(m1$theta[pos]))
  s_e <- sqrt(diag(m1$sigma)); s_y <- apply(m1$y, 2, sd)
  m_min <- 1e-3 * s_e[c(1, 1, 2, 2)] / s_y[c(1, 2, 1, 2)]
  expect_equal(st$d[pos] * x, pmax(0.1 * x, m_min))
  expect_true(any(st$d[pos] > 0.1) && any(st$d[pos] == 0.1))
})

test_that("boundary ranges take the variance lower end of each series", {
  Y <- gen_hmm2(101) %*% diag(c(1, 0.01))
  set.seed(1)
  m <- HMmdl(Y, 2, control = list(use_diff_init = 3, getSE = FALSE))
  R <- MSTest:::.mmc_R_ranges(m, list(mu_mult = 5, sigma_mult = 4, p_range = c(0.05, 0.95)))
  expect_equal(R$sig_low, 0.01 * diag(m$sigma_con$sigma_lin), ignore_attr = TRUE)
  expect_true(all(R$sig_low < R$sig_upp))
})

test_that("collinear series are reported with a clear error", {
  set.seed(1); y <- rnorm(150)
  expect_error(HMmdl(cbind(y, 2 * y), 2), "collinear")
})

test_that("under MLE a variance left within rounding of a bound is set to it, and standard errors are reported", {
  ok <- 0L
  for (i in 1:6){
    y <- gen_msar(300 + i, n = 200, sig = c(1, 1))
    set.seed(i)
    m <- suppressWarnings(MSARmdl(y, 1, 2, control = list(method = "MLE", variance_constraint = 0.2)))
    lo <- m$sigma_floor
    near <- as.numeric(m$sigma) <= lo * (1 + 1e-5)
    # nothing sits just above the floor without being flagged
    expect_identical(as.logical(m$sigma_floor_binding), near)
    expect_true(all(as.numeric(m$sigma)[near] == lo))
    if (any(near)){
      ok <- ok + 1L
      expect_true(all(is.na(m$theta_se[which(m$theta_sig_ind == 1)[near]])))
      expect_true(sum(is.finite(m$theta_se)) >= 5)
    }
  }
  expect_gt(ok, 0L)
})

test_that("a stored control can be reused with the other estimation method", {
  y <- gen_msar(2)
  th0 <- c(0, 3, .5, 1, 6, .9, .1, .1, .9)
  e <- MSARmdl(y, 1, 2, control = list(init_theta = th0, em_variance_constraint = 0.05, getSE = FALSE))
  expect_equal(e$control$mle_variance_constraint, 0.05)
  ctl <- e$control; ctl$method <- "MLE"
  m <- MSARmdl(y, 1, 2, control = ctl)
  expect_equal(m$variance_constraint, 0.05)
  ctl2 <- m$control; ctl2$method <- "EM"
  expect_no_error(MSARmdl(y, 1, 2, control = ctl2))
  # the earlier name of the method not in use is not read
  d <- MSARmdl(y, 1, 2, control = list(init_theta = th0, method = "MLE", em_variance_constraint = 0.05, getSE = FALSE))
  expect_equal(d$variance_constraint, 0.01)
})

test_that("messages name the setting the user gave; legacy values", {
  y <- gen_msar(2, n = 120)
  expect_error(MSARmdl(y, 1, 2, control = list(em_variance_constraint = 2)), "'em_variance_constraint' = 2")
  expect_error(MSARmdl(y, 1, 2, control = list(em_variance_constraint = NA)), "single number")
  expect_error(MSARmdl(y, 1, 2, control = list(mle_variance_constraint = c(0.1, 0.2))), "single number")
  # negative earlier names: no floor (EM); no restriction (MLE), and then no ceiling either
  m <- MSARmdl(y, 1, 2, control = list(em_variance_constraint = -1, getSE = FALSE, init_theta = c(0, 3, .5, 1, 6, .9, .1, .1, .9)))
  expect_identical(m$sigma_floor, 0)
  expect_null(m$control$variance_constraint)
  expect_error(MSARmdl(y, 1, 2, control = list(method = "MLE", mle_variance_constraint = -1, variance_constraint_upp = 5)),
               "cannot be combined")
  expect_no_warning(ARmdl(y, 1, control = list(method = "MLE", getSE = FALSE)))
})

test_that("a ceiling is not passed to an alternative that states the earlier rule", {
  inh <- MSTest:::.inherit_variance_floor
  out <- suppressWarnings(inh(list(variance_constraint_rule = "trace"),
                              list(variance_constraint_upp = 10, variance_constraint = 0.05), k0 = 2))
  expect_null(out$variance_constraint_upp)
  expect_equal(out$variance_constraint, 0.05)
})

test_that("standard errors are reported for a series on a very small scale", {
  y <- gen_msar(2)
  th0 <- c(0, 3, .5, 1, 6, .9, .1, .1, .9)
  a <- 1e-3
  m1 <- MSARmdl(y, 1, 2, control = list(init_theta = th0))
  m2 <- MSARmdl(y * a, 1, 2, control = list(init_theta = th0 * c(a, a, 1, a^2, a^2, 1, 1, 1, 1)))
  sc <- c(a, a, 1, a^2, a^2, 1, 1, 1, 1)
  expect_true(all(is.finite(m2$theta_se)))
  expect_equal(as.numeric(m2$theta_se), as.numeric(m1$theta_se) * sc, tolerance = 1e-3)
  l1 <- ARmdl(y, 1); l2 <- ARmdl(y * a, 1)
  expect_true(all(is.finite(l2$theta_se)))
  expect_equal(as.numeric(l2$theta_se), as.numeric(l1$theta_se) * c(a, 1, a^2), tolerance = 1e-3)
})

test_that("the minimum step matters for a Markov switching fit with a coefficient near zero", {
  # autoregressive coefficient estimated close to zero; the same data in other units
  set.seed(77)
  y <- simuMSAR(list(n = 400, k = 2, mu = c(0, 3), sigma = c(1, 1), phi = 0, P = matrix(c(.9, .1, .1, .9), 2)))$y
  th0 <- c(0, 3, 0, 1, 1, .9, .1, .1, .9)
  m1 <- MSARmdl(y, 1, 2, control = list(init_theta = th0, ltol = 1e-12, maxit = 5000))
  st <- MSTest:::.se_steps_full(m1)
  ip <- which(m1$theta_phi_ind == 1)
  x <- abs(m1$theta[ip])
  s_e <- sqrt(min(m1$theta[m1$theta_var_ind == 1])); s_y <- sd(m1$y)
  expect_equal(as.numeric(st$d[ip] * x + st$eps[ip] * (x < MSTest:::.se_zero_tol()) * (st$d[ip] == 0)),
               as.numeric(max(0.1 * x, 1e-3 * s_e / s_y)))
  # regressor coefficients: the minimum is in the units of the regressor
  set.seed(78)
  z <- matrix(rnorm(400) * 1000)
  mx <- ARXmdl(y, 1, Z = z)
  stx <- MSTest:::.se_steps_full(mx)
  ix <- which(mx$theta_x_ind == 1)
  xx <- abs(mx$theta[ix])
  expect_equal(as.numeric(stx$d[ix] * xx), as.numeric(max(0.1 * xx, 1e-3 * sqrt(mx$theta[mx$theta_var_ind == 1]) / sd(z))))
})

test_that("starting values of the other model classes are in the units of the data", {
  S <- matrix(c(1, .5, .5, 2), 2); D <- diag(c(1, 100))
  v <- list(phi = matrix(c(.4, 0, .1, .3), 2), mu = c(1, 2), sigma = S, msmu = TRUE, msvar = TRUE)
  vD <- v; vD$mu <- as.numeric(D %*% v$mu); vD$sigma <- D %*% S %*% D
  set.seed(4); a <- MSTest:::initVals_MSVARmdl(v, 2)
  set.seed(4); b <- MSTest:::initVals_MSVARmdl(vD, 2)
  expect_equal(b[1:4], a[1:4] * c(1, 100, 1, 100))
  expect_equal(b[9:14], a[9:14] * c(1, 100, 1e4, 1, 100, 1e4))
  vx <- c(v, list(betaZ = matrix(c(.1, .2), 1, 2))); vxD <- c(vD, list(betaZ = matrix(c(.1, 20), 1, 2)))
  set.seed(4); ax <- MSTest:::initVals_MSVARXmdl(vx, 2)
  set.seed(4); bx <- MSTest:::initVals_MSVARXmdl(vxD, 2)
  n <- length(ax); sig <- (n - 4 - 5):(n - 4)
  expect_equal(bx[sig], ax[sig] * c(1, 100, 1e4, 1, 100, 1e4))
  base <- list(phi = 0.5, mu = 1, stdev = 1, betaZ = 0.3, msmu = TRUE, msvar = TRUE)
  big <- base; big$stdev <- 10
  set.seed(9); t1 <- MSTest:::initVals_MSARXmdl(base, 2)
  set.seed(9); t10 <- MSTest:::initVals_MSARXmdl(big, 2)
  n <- length(t1); sig <- (n - 4 - 1):(n - 4)
  expect_equal(t10[sig], 100 * t1[sig])
})

test_that("LMCLRTest does not depend on the units of a series, and carries the settings to every fit", {
  skip_on_cran()
  set.seed(31)
  Y <- matrix(rnorm(300), 150) %*% chol(matrix(c(1, .4, .4, 1), 2))
  run <- function(Y, ...){
    ctl <- list(getSE = FALSE, ltol = 1e-12, maxit = 5000, ...)
    suppressWarnings(LMCLRTest(Y, p = 0, k0 = 1, k1 = 2,
                               control = list(N = 9, mc_seed = 5, mdl_h0_control = ctl, mdl_h1_control = ctl)))
  }
  t1 <- run(Y); t2 <- run(Y %*% diag(c(1, 100)))
  expect_equal(t2$LRT_0, t1$LRT_0, tolerance = 1e-6)
  expect_equal(sort(as.numeric(t2$LRN)), sort(as.numeric(t1$LRN)), tolerance = 1e-5)
  expect_identical(t2$pval, t1$pval)
  # a ceiling stated for the alternative reaches the fit of the alternative
  t3 <- run(Y, variance_constraint_upp = 1.05)
  expect_equal(t3$mdl_h1$variance_constraint_upp, 1.05)
  expect_true(all(sapply(t3$mdl_h1$sigma, weig, L = t3$mdl_h1$sigma_con$L) <= 1.05 * (1 + 1e-8)))
  expect_lt(t3$LRT_0, t1$LRT_0 + 1e-8)
})

test_that("minimum step: lag order with p = 2 and regressor coefficients of a VARX", {
  set.seed(98)
  n <- 300
  e <- matrix(rnorm(2 * n), n)
  Y <- matrix(0, n, 2)
  for (t in 3:n) Y[t, ] <- c(0.4 * Y[t - 1, 1], 0.3 * Y[t - 1, 2] + 0.2 * Y[t - 2, 2]) + e[t, ]
  a <- 1e4
  m1 <- VARmdl(Y, 2); m2 <- VARmdl(Y %*% diag(c(1, a)), 2)
  pos <- which(m1$theta_phi_ind == 1)
  # equation 1: lag 1 (series 1, 2), lag 2 (series 1, 2); then equation 2
  sc <- c(1, 1 / a, 1, 1 / a, a, 1, a, 1)
  expect_equal(as.numeric(m2$theta[pos]), as.numeric(m1$theta[pos]) * sc, tolerance = 1e-6)
  st1 <- MSTest:::.se_steps_full(m1); st2 <- MSTest:::.se_steps_full(m2)
  h <- function(m, st) ifelse(st$d[pos] == 0, st$eps[pos], st$d[pos] * abs(as.numeric(m$theta[pos])))
  expect_equal(h(m2, st2), h(m1, st1) * sc, tolerance = 1e-6)
  expect_true(all(is.finite(m2$theta_se[pos])))
  expect_equal(as.numeric(m2$theta_se[pos]), as.numeric(m1$theta_se[pos]) * sc, tolerance = 1e-5)
  # regressors on different scales
  set.seed(99)
  Z <- cbind(rnorm(n), 1000 * rnorm(n))
  x1 <- VARXmdl(Y, 1, Z = Z); x2 <- VARXmdl(Y %*% diag(c(1, a)), 1, Z = Z)
  xp <- which(x1$theta_x_ind == 1)
  # equation 1: regressor 1, 2; equation 2: regressor 1, 2
  scx <- c(1, 1, a, a)
  stx1 <- MSTest:::.se_steps_full(x1); stx2 <- MSTest:::.se_steps_full(x2)
  hx <- function(m, st) ifelse(st$d[xp] == 0, st$eps[xp], st$d[xp] * abs(as.numeric(m$theta[xp])))
  expect_equal(hx(x2, stx2), hx(x1, stx1) * scx, tolerance = 1e-6)
  s_e <- sqrt(diag(x1$sigma)); s_z <- apply(Z, 2, sd)
  expect_true(all(hx(x1, stx1) >= 1e-3 * s_e[c(1, 1, 2, 2)] / s_z[c(1, 2, 1, 2)] * (1 - 1e-8)))
  expect_equal(as.numeric(x2$theta_se[xp]), as.numeric(x1$theta_se[xp]) * scx, tolerance = 1e-5)
})

test_that("a model list that carries only the floor as a number is still honoured", {
  y <- gen_msar(2)
  init <- ARmdl(y, 1, control = list(getSE = FALSE))
  init$msmu <- TRUE; init$msvar <- TRUE
  init$sigma_floor <- 0.9 * as.numeric(init$sigma)
  opt <- list(maxit = 300, thtol = 1e-6, ltol = 1e-7, conv = "loglik", em_best_iterate = TRUE)
  th0 <- c(0, 3, .5, 1, 6, .9, .1, .1, .9)
  a <- MSTest:::MSARmdl_em(th0, init, 2, opt)
  init2 <- init
  init2$sigma_con <- MSTest:::.sigma_constraint(init$sigma, list(method = "EM", em_variance_constraint = 0.9,
                                                               variance_constraint_rule = "relative"), "test")
  b <- MSTest:::MSARmdl_em(th0, init2, 2, opt)
  expect_identical(a$theta, b$theta)
  expect_equal(min(a$sigma), init$sigma_floor)
})

test_that("data with missing values are reported as such", {
  Y <- gen_hmm2(1, n = 100); Y[5, 2] <- NA
  expect_error(HMmdl(Y, 2), "missing or non-finite|could not be fitted")
})

test_that("the exported bounds function accepts variance_low", {
  y <- gen_msar(2, n = 150)
  m <- ARmdl(y, 1)
  con <- list(eps = 0.1, CI_union = FALSE, type = "pso", variance_constraint = 0.01, phi_low = NULL, phi_upp = NULL,
              P_low = 0, P_upp = 1, stationary_constraint = TRUE)
  b1 <- tryCatch(MMC_bounds(m, con), error = function(e) e)
  con2 <- con; con2$variance_constraint <- NULL; con2$variance_low <- 0.01
  b2 <- tryCatch(MMC_bounds(m, con2), error = function(e) e)
  expect_false(inherits(b1, "error"))
  expect_identical(b1, b2)
})

test_that("minimum step for a coefficient below the zero tolerance of the numerical Hessian", {
  set.seed(98)
  n <- 300
  e <- matrix(rnorm(2 * n), n)
  Y <- matrix(0, n, 2)
  for (t in 2:n) Y[t, ] <- c(0.5 * Y[t - 1, 1], 0.3 * Y[t - 1, 2]) + e[t, ]
  m <- VARmdl(Y %*% diag(c(1, 1e4)), 1, control = list(getSE = FALSE))
  pos <- which(m$theta_phi_ind == 1)
  s_e <- sqrt(diag(m$sigma)); s_y <- apply(m$y, 2, sd)
  m_min <- 1e-3 * s_e[1] / s_y[2]          # coefficient of lagged series 2 in equation 1
  expect_lt(m_min, 1e-6)
  for (x in c(1e-5, 1e-9)){               # both below the tolerance (about 1.8e-5)
    m$theta[pos[2]] <- x
    st <- MSTest:::.se_steps_full(m)
    expect_identical(st$d[pos[2]], 0)
    expect_equal(st$eps[pos[2]], max(0.1 * x, m_min))
  }
})

# ----- The floor in estimation: degenerate fits, bitwise behaviour when it is
# not reached, ascent of EM, several series.

test_that("EM variance floor removes the degenerate sigma^2 -> 0 spike", {
  skip_on_cran()
  # Dataset/seed pair that reproducibly finds the spike mode without the floor
  # (a regime with sigma^2 ~ 1e-11 planted on ~1% of observations, LR ~ 35).
  set.seed(5010)
  y <- simuAR(list(n = 200, p = 1, q = 1, mu = 1, sigma = 1, phi = 0.9, burnin = 100))$y
  ar <- ARmdl(y, p = 1, control = list(getSE = FALSE))
  ctl <- list(getSE = FALSE, use_diff_init = 20, maxit = 500)
  # Unconstrained (legacy escape hatch): spike present
  set.seed(6010)
  ms_free <- suppressWarnings(MSARmdl(y, p = 1, k = 2,
                control = c(ctl, list(em_variance_constraint = 0))))
  expect_gt(-2 * (ar$logLike - ms_free$logLike), 20)
  expect_lt(min(as.numeric(ms_free$sigma)), 1e-6)
  # Constrained (default): spike gone, variances respect the floor
  set.seed(6010)
  ms_con <- suppressWarnings(MSARmdl(y, p = 1, k = 2, control = ctl))
  expect_lt(-2 * (ar$logLike - ms_con$logLike), 20)
  expect_gte(min(as.numeric(ms_con$sigma)), ms_con$sigma_floor * (1 - 1e-9))
  expect_equal(ms_con$sigma_floor, 0.01 * as.numeric(ar$sigma), tolerance = 1e-8)
})

test_that("variance floor is a no-op when slack (bit-identity) and flags/SEs behave", {
  skip_on_cran()
  # Well-separated regimes: the floor never binds, so results must be identical
  set.seed(1234)
  Y <- simuMSAR(list(n = 200, k = 2, mu = c(-2, 2), sigma = c(1, 1), phi = 0.3,
                     P = rbind(c(0.90, 0.10), c(0.10, 0.90))))$y
  set.seed(3); a <- MSARmdl(Y, p = 1, k = 2, control = list(getSE = FALSE, use_diff_init = 3))
  set.seed(3); b <- MSARmdl(Y, p = 1, k = 2,
                            control = list(getSE = FALSE, use_diff_init = 3,
                                           em_variance_constraint = 0))
  expect_identical(a$logLike, b$logLike)
  expect_identical(a$theta, b$theta)
  expect_false(any(a$sigma_floor_binding))
  # A binding fit flags the regime and returns NA SE for that variance only
  set.seed(5011)
  y2 <- simuAR(list(n = 200, p = 1, q = 1, mu = 1, sigma = 1, phi = 0.9, burnin = 100))$y
  set.seed(6011)
  m <- suppressWarnings(MSARmdl(y2, p = 1, k = 2,
         control = list(getSE = TRUE, use_diff_init = 20, maxit = 500)))
  expect_true(any(m$sigma_floor_binding))   # the fit must have a variance at the floor
  se_sig <- m$theta_se[as.logical(m$theta_sig_ind)]
  expect_true(all(is.na(se_sig[m$sigma_floor_binding])))
  # Parameters at a bound (the floored variance, and any transition
  # probability within 1/n of 0 or 1) are held fixed; all others keep a
  # standard error.
  expect_true(all(m$se_fixed[as.logical(m$theta_sig_ind)][m$sigma_floor_binding]))
  expect_true(all(is.finite(m$theta_se[!m$se_fixed])))
  expect_true(all(is.na(m$theta_se[m$se_fixed])))
})

test_that("constrained EM ascends monotonically and keeps starts feasible", {
  skip_on_cran()
  set.seed(5008)
  y <- simuAR(list(n = 200, p = 1, q = 1, mu = 1, sigma = 1, phi = 0.9, burnin = 100))$y
  # Deliberately strong floor so the constraint binds throughout the run
  lls <- vapply(1:8, function(m){
    set.seed(11)
    suppressWarnings(MSARmdl(y, p = 1, k = 2,
      control = list(getSE = FALSE, use_diff_init = 1, maxit = m, conv = "theta",
                     thtol = 1e-14, em_variance_constraint = 0.5))$logLike)
  }, 0.0)
  expect_true(all(diff(lls) >= -1e-8))
  # Warm starts (which perturb variances downward) are projected onto the floor
  ar <- ARmdl(y, p = 1, control = list(getSE = FALSE))
  set.seed(5)
  fw <- suppressWarnings(MSARmdl(y, p = 1, k = 2,
          control = list(getSE = FALSE, use_diff_init = 1, maxit = 300,
                         em_variance_constraint = 0.5,
                         init_theta_extra = warmstart_theta(ar, 2))))
  expect_gte(min(as.numeric(fw$sigma)), fw$sigma_floor * (1 - 1e-9))
})

test_that("variance floor works for multivariate models (eigenvalue clipping)", {
  # two series with two regimes (the same draws as in test-warmstart-crn.R)
  set.seed(42)
  y_uni <- simuMSAR(list(n = 150, p = 1, q = 1, mu = c(0, 2), sigma = c(0.5, 1),
                         phi = 0.5, k = 2,
                         P = matrix(c(0.9, 0.1, 0.1, 0.9), 2, 2), burnin = 50))$y
  Z_uni <- matrix(rnorm(150), 150, 1)
  y_biv <- simuMSVAR(list(n = 150, p = 1, q = 2, mu = rbind(c(0, 0), c(2, 2)),
                          sigma = list(diag(2) * 0.5, diag(2)), phi = diag(2) * 0.4,
                          k = 2, P = matrix(c(0.9, 0.1, 0.1, 0.9), 2, 2), burnin = 50))$y
  skip_on_cran()
  set.seed(9)
  mv <- suppressWarnings(MSVARmdl(y_biv, p = 1, k = 2,
          control = list(getSE = FALSE, use_diff_init = 2, maxit = 300)))
  expect_true(is.finite(mv$logLike))
  eig <- vapply(mv$sigma, function(S)
    min(eigen(as.matrix(S), symmetric = TRUE, only.values = TRUE)$values), 0.0)
  expect_true(all(eig >= mv$sigma_floor * (1 - 1e-9)))
  expect_equal(unname(colSums(mv$P)), rep(1, 2), tolerance = 1e-8)
})
