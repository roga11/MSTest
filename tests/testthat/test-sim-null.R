# How the tests simulate samples under the null: the stationary distribution,
# the regime in which a simulated path starts, the length of a simulated sample,
# the treatment of regressors, and the search box settings 'box_include' (value
# or range) and 'estim_union'.

sn_P <- matrix(c(0.8, 0.2, 0.1, 0.9), 2, 2)          # stationary distribution (1/3, 2/3)
sn_msar <- function(n, ...) c(list(n = n, mu = c(-1, 1), sigma = c(1, 1), phi = c(0.3, 0.1), k = 2, P = sn_P), list(...))
sn_hmm  <- function(n, ...) c(list(n = n, mu = matrix(c(-1, 1), 2, 1), sigma = list(matrix(1), matrix(1)),
                                   k = 2, q = 1, P = sn_P), list(...))
sn_quiet <- function(expr) suppressWarnings(suppressMessages(expr))

test_that("limP returns the stationary distribution, also when every regime is close to absorbing", {
  for (e in c(1e-2, 1e-6, 1e-8, 1e-10)){
    P <- matrix(c(1 - 2*e, 2*e, e, 1 - e), 2, 2)       # leave regime 1 twice as fast as regime 2
    expect_equal(as.numeric(limP(P)), c(1/3, 2/3), tolerance = 1e-6)
  }
  P3 <- matrix(c(0.7, 0.2, 0.1, 0.1, 0.8, 0.1, 0.05, 0.15, 0.8), 3, 3)
  pi3 <- as.numeric(limP(P3))
  expect_equal(as.numeric(P3 %*% pi3), pi3, tolerance = 1e-12)
  expect_equal(sum(pi3), 1, tolerance = 1e-12)
  expect_equal(as.numeric(limP(matrix(c(0.9, 0.1, 0, 1), 2, 2))), c(0, 1), tolerance = 1e-12)   # absorbing regime 2
  expect_equal(as.numeric(limP(matrix(c(0, 1, 1, 0), 2, 2))), c(0.5, 0.5), tolerance = 1e-12)   # periodic chain
  # several absorbing regimes: the stationary distribution is not unique; the
  # minimum-norm solution is returned (equal weights on single absorbing
  # regimes), without a message
  out <- utils::capture.output(two <- as.numeric(limP(diag(2))), type = "message")
  expect_equal(two, c(0.5, 0.5), tolerance = 1e-12)
  expect_equal(as.numeric(limP(matrix(c(1, 0, 0, 0, 1, 0, 0.3, 0.3, 0.4), 3, 3))), c(0.5, 0.5, 0), tolerance = 1e-10)
})

test_that("a simulated regime path starts from the stationary distribution", {
  # with supplied uniforms the first regimes are known exactly: position 0 from
  # (1/3, 2/3), position 1 as a transition out of the regime of position 0
  n <- 6; e <- matrix(0.5, n, 1)
  reg <- function(u0, u1, ...) as.numeric(MSTest:::simuMSAR_cpp(sn_msar(n, eps = e, state_rand = c(u0, u1, rep(0.5, n - 2)), ...), 0)$St[1:2])
  expect_identical(reg(0.30, 0.70), c(0, 0))     # u0 < 1/3 -> regime 1; 0.70 < P[1,1] = 0.8 -> stays
  expect_identical(reg(0.30, 0.85), c(0, 1))     # leaves regime 1
  expect_identical(reg(0.40, 0.05), c(1, 0))     # u0 > 1/3 -> regime 2; 0.05 < P[1,2] = 0.1 -> moves to 1
  expect_identical(reg(0.40, 0.50), c(1, 1))
  # the first p values are the mean of the drawn regime plus that regime's error
  s <- MSTest:::simuMSAR_cpp(sn_msar(n, eps = e, state_rand = c(0.40, 0.05, rep(0.5, n - 2))), 0)
  expect_equal(as.numeric(s$y[1:2]), c(1, -1) + 0.5)
  # hidden Markov model: position 0 from the stationary distribution
  h <- function(u0, ...) as.numeric(MSTest:::simuHMM_cpp(sn_hmm(3, eps = matrix(0, 3, 1), state_rand = c(u0, 0.5, 0.5), ...), 0)$St[1])
  expect_identical(h(0.30), 0); expect_identical(h(0.40), 1)
  # the same rule in the other autoregressive simulators
  zz <- matrix(0, n, 1)
  rx <- function(u0, u1, ...) as.numeric(MSTest:::simuMSARX_cpp(sn_msar(n, eps = e, Z = zz, betaZ = matrix(1), state_rand = c(u0, u1, rep(0.5, n - 2)), ...), 0)$St[1:2])
  mv <- function(n, ...) c(list(n = n, p = 2, q = 2, k = 2, mu = rbind(c(-1, -1), c(1, 1)), sigma = list(diag(2), diag(2)),
                                phi = cbind(diag(2)*0.3, diag(2)*0.1), P = sn_P), list(...))
  e2 <- matrix(0.5, n, 2)
  rv <- function(u0, u1, ...) as.numeric(MSTest:::simuMSVAR_cpp(mv(n, eps = e2, state_rand = c(u0, u1, rep(0.5, n - 2)), ...), 0)$St[1:2])
  rvx <- function(u0, u1, ...) as.numeric(MSTest:::simuMSVARX_cpp(mv(n, eps = e2, Z = zz, betaZ = matrix(1, 1, 2), state_rand = c(u0, u1, rep(0.5, n - 2)), ...), 0)$St[1:2])
  for (f in list(rx, rv, rvx)){
    expect_identical(f(0.30, 0.85), c(0, 1)); expect_identical(f(0.40, 0.05), c(1, 0)); expect_identical(f(0.40, 0.50), c(1, 1))
    expect_identical(f(0.40, 0.50, sim_init_regime = "first"), c(0, 0))
  }
  # frequencies without supplied uniforms, including the joint law of the first two positions
  set.seed(11)
  s0 <- replicate(3000, MSTest:::simuMSAR_cpp(sn_msar(4), 0)$St[1:2])
  expect_lt(abs(mean(s0[1, ] == 0) - 1/3), 0.03)
  expect_lt(abs(mean(s0[2, ] == 0) - 1/3), 0.03)
  expect_lt(abs(mean(s0[1, ] == 0 & s0[2, ] == 0) - 0.8/3), 0.03)
  # the start used by the boundary procedures: first regime (autoregressive
  # models), a transition out of the first regime (hidden Markov models)
  expect_identical(reg(0.40, 0.50, sim_init_regime = "first"), c(0, 0))
  expect_identical(h(0.40, sim_init_regime = "first"), 0)      # 0.40 < P[1,1] = 0.8
  expect_identical(h(0.85, sim_init_regime = "first"), 1)
})

test_that("ARXmdl and VARXmdl report the maximum of their likelihood with regressors", {
  set.seed(21); T <- 60; p <- 2
  Z <- cbind(d = as.numeric(seq_len(T) > 10))            # step dummy: its mean over the first p dates differs
  y <- as.matrix(as.numeric(arima.sim(list(ar = c(0.5, 0.2)), n = T)) + 2*Z[, 1])
  m <- ARXmdl(y, p, Z)
  yy <- y[(p + 1):T]; f <- stats::lm(yy ~ y[p:(T - 1)] + y[(p - 1):(T - 2)] + Z[(p + 1):T, 1])
  n <- length(yy); s2 <- sum(stats::resid(f)^2)/n
  expect_equal(as.numeric(m$logLike), -n/2*(log(2*pi*s2) + 1), tolerance = 1e-8)
  Y2 <- cbind(y, as.numeric(arima.sim(list(ar = 0.3), n = T)) - Z[, 1])
  v <- VARXmdl(Y2, 1, Z)
  f2 <- stats::lm(Y2[2:T, ] ~ Y2[1:(T - 1), ] + Z[2:T, 1]); S <- crossprod(stats::resid(f2))/(T - 1)
  expect_equal(as.numeric(v$logLike), -(T - 1)/2*(2*log(2*pi) + log(det(S)) + 2), tolerance = 1e-8)
})

test_that("simulation and estimation treat the regressors identically", {
  # a simulation with all errors set to zero must satisfy the fitted equation exactly
  set.seed(22); T <- 60
  Z <- cbind(d = as.numeric(seq_len(T) > 10))
  y <- as.matrix(as.numeric(arima.sim(list(ar = c(0.5, 0.2)), n = T)) + 2*Z[, 1])
  burn <- 80
  # one regime, univariate
  m <- ARXmdl(y, 2, Z)
  s <- MSTest:::simuARX_cpp(c(MSTest:::.sim_null_model(m, Z), list(eps = matrix(0, T + burn, 1))), burn)
  ys <- as.numeric(s$y); expect_length(ys, T)
  fit_eq <- cbind(1, ys[2:(T - 1)], ys[1:(T - 2)], Z[3:T, 1]) %*% m$beta
  expect_equal(ys[3:T], as.numeric(fit_eq), tolerance = 1e-9)
  # one regime, no lags: the regressor term is part of what the tests simulate
  n0 <- Nmdl(y, Z)
  s0 <- MSTest::simuMdl(c(MSTest:::.sim_null_model(n0, Z), list(eps = matrix(0, T, 1))), 0, 1, 1, 0, TRUE)
  expect_equal(as.numeric(s0$y), as.numeric(cbind(1, Z) %*% n0$beta), tolerance = 1e-9)
  # one regime, two series
  Y2 <- cbind(y, as.numeric(arima.sim(list(ar = 0.3), n = T)) - Z[, 1])
  v <- VARXmdl(Y2, 1, Z)
  sv <- MSTest:::simuVARX_cpp(c(MSTest:::.sim_null_model(v, Z), list(eps = matrix(0, T + burn, 2))), burn)
  expect_equal(sv$y[2:T, ], cbind(1, sv$y[1:(T - 1), ], Z[2:T, 1]) %*% v$beta, tolerance = 1e-9, ignore_attr = TRUE)
  # two regimes, univariate: the residual of the fitted equation is zero in every regime
  ms <- sn_quiet(MSARXmdl(y, 1, 2, Z, control = list(use_diff_init = 3, getSE = FALSE)))
  sm <- MSTest:::simuMSARX_cpp(c(MSTest:::.sim_null_model(ms, Z), list(eps = matrix(0, T + burn, 1))), burn)
  yz <- as.numeric(sm$y); st <- as.numeric(sm$St) + 1; mu <- as.numeric(ms$mu)
  zc <- Z[, 1] - mean(Z[2:T, 1])
  res <- (yz[2:T] - mu[st[2:T]]) - as.numeric(ms$phi)*(yz[1:(T - 1)] - mu[st[1:(T - 1)]]) - zc[2:T]*as.numeric(ms$betaZ)
  expect_lt(max(abs(res)), 1e-9)
})

test_that("regressors during the burn-in: at their mean by default, held at the first value on request", {
  set.seed(23); T <- 60
  Z <- cbind(d = as.numeric(seq_len(T) > 20))
  y <- as.matrix(as.numeric(arima.sim(list(ar = 0.5), n = T)) + 2*Z[, 1])
  m <- ARXmdl(y, 1, Z); zero <- list(eps = matrix(0, T + 80, 1))
  first <- as.numeric(MSTest:::simuARX_cpp(c(MSTest:::.sim_null_model(m, Z, "first"), zero), 80)$y)
  avg   <- as.numeric(MSTest:::simuARX_cpp(c(MSTest:::.sim_null_model(m, Z, "mean"), zero), 80)$y)
  # held at the first value: the series is already at its level for that value on the first date
  expect_lt(max(abs(first[1:20] - first[1])), 1e-9)
  # at the mean: the series starts elsewhere and moves to that level
  expect_gt(abs(avg[1] - first[1]), 0.1)
  expect_lt(abs(avg[20] - first[20]), 1e-4)
  # the same in the other simulators with regressors: held at the first value, the
  # series is at its level for that value from the first date
  flat <- function(v) max(abs(v[1:20] - v[1]))
  P2 <- matrix(c(0.9, 0.1, 0.1, 0.9), 2, 2)
  msx <- list(n = T, mu = c(1, 1), sigma = c(1, 1), phi = 0.5, k = 2, P = P2, Z = Z, betaZ = matrix(2), eps = matrix(0, T + 80, 1))
  expect_lt(flat(as.numeric(MSTest:::simuMSARX_cpp(c(msx, list(sim_Z_burnin = "first")), 80)$y)), 1e-9)
  expect_gt(flat(as.numeric(MSTest:::simuMSARX_cpp(msx, 80)$y)), 0.1)
  vx <- list(n = T, p = 1, q = 2, mu = c(0, 0), sigma = diag(2), phi = diag(2)*0.5, Z = Z, betaZ = matrix(c(2, -1), 1, 2), eps = matrix(0, T + 80, 2))
  expect_lt(flat(MSTest:::simuVARX_cpp(c(vx, list(sim_Z_burnin = "first")), 80)$y[, 1]), 1e-9)
  expect_gt(flat(MSTest:::simuVARX_cpp(vx, 80)$y[, 1]), 0.1)
  mvx <- c(vx, list(k = 2, P = P2)); mvx$mu <- rbind(c(0, 0), c(0, 0)); mvx$sigma <- list(diag(2), diag(2))
  expect_lt(flat(MSTest:::simuMSVARX_cpp(c(mvx, list(sim_Z_burnin = "first")), 80)$y[, 1]), 1e-9)
  expect_gt(flat(MSTest:::simuMSVARX_cpp(mvx, 80)$y[, 1]), 0.1)
  # first values that are part of the sample carry the regressor term of their own date
  zr <- cbind(z = as.numeric(1:10)); zc <- zr[, 1] - mean(zr)
  ax <- function(b, ...) c(list(n = 10, mu = 0, sigma = 1, phi = c(0.2, 0.1, 0.1), Z = zr, betaZ = matrix(1), eps = matrix(0, 10 + b, 1)), list(...))
  expect_equal(as.numeric(MSTest:::simuARX_cpp(ax(0), 0)$y)[1:3], zc[1:3])          # no burn-in: all three
  y1 <- as.numeric(MSTest:::simuARX_cpp(ax(1), 1)$y)
  expect_equal(y1[1:2], zc[1:2])                                                     # burn-in 1: positions 1 and 2 are sample dates 1 and 2
  expect_equal(as.numeric(MSTest:::simuARX_cpp(ax(1, sim_Z_burnin = "first"), 1)$y)[1:2], zc[1:2])
  mx <- function(b, ...) c(list(n = 10, mu = c(5, -5), sigma = c(1, 1), phi = c(0.2, 0.1, 0.1), k = 2, P = P2, Z = zr, betaZ = matrix(1),
                                eps = matrix(0, 10 + b, 1), state_rand = rep(0.5, 10 + b), sim_init_regime = "first"), list(...))
  expect_equal(as.numeric(MSTest:::simuMSARX_cpp(mx(0), 0)$y)[1:3], 5 + zc[1:3])
  vz <- function(b) list(n = 10, p = 2, q = 2, mu = c(0, 0), sigma = diag(2), phi = cbind(diag(2)*0.2, diag(2)*0.1), Z = zr,
                         betaZ = matrix(c(1, 2), 1, 2), eps = matrix(0, 10 + b, 2))
  v0 <- MSTest:::simuVARX_cpp(vz(0), 0)$y
  expect_equal(v0[1:2, 1], zc[1:2]); expect_equal(v0[1:2, 2], 2*zc[1:2])
  mvz <- c(vz(0), list(k = 2, P = P2, state_rand = rep(0.5, 10), sim_init_regime = "first")); mvz$mu <- rbind(c(5, 5), c(-5, -5)); mvz$sigma <- list(diag(2), diag(2))
  m0v <- MSTest:::simuMSVARX_cpp(mvz, 0)$y
  expect_equal(m0v[1:2, 1], 5 + zc[1:2]); expect_equal(m0v[1:2, 2], 5 + 2*zc[1:2])
  expect_error(LMCLRTest(y, 1, 1, 2, Z = Z[, 1], control = list(N = 9)), "numeric matrix")
  expect_error(LMCLRTest(y, 1, 1, 2, Z = Z, control = list(N = 9, Z_burnin = "last")), "Z_burnin")
  expect_error(LMCLRTest(y, 1, 1, 2, Z = Z[1:50, , drop = FALSE], control = list(N = 9)), "one row per observation")
})

test_that("every simulated sample has as many observations as the observed one", {
  skip_on_cran()
  seen <- new.env(); seen$n <- integer(0); seen$z <- integer(0)
  real_quiet <- MSTest:::.estimMdl_quiet
  local_mocked_bindings(.estimMdl_quiet = function(Y, p, q, k, Z = NULL, control = list()){
    seen$n <- c(seen$n, nrow(Y)); seen$z <- c(seen$z, if (is.null(Z)) NA_integer_ else nrow(Z))
    real_quiet(Y, p, q, k, Z, control)
  }, .package = "MSTest")
  set.seed(24); T <- 70
  Z <- cbind(d = as.numeric(seq_len(T) > 30))
  y <- as.matrix(as.numeric(arima.sim(list(ar = c(0.5, 0.2)), n = T)) + Z[, 1])
  h1 <- list(use_diff_init = 1, getSE = FALSE)
  w <- character(0)
  a <- withCallingHandlers(LMCLRTest(y, 2, 1, 2, Z = Z, control = list(N = 5, mc_seed = 1, mdl_h1_control = h1)),
                           warning = function(c){ w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") },
                           message = function(c) invokeRestart("muffleMessage"))
  expect_true(length(seen$n) >= 10 && all(seen$n == T) && all(seen$z == T))
  # the innovations drawn in advance are long enough for the longer samples
  expect_false(any(grepl("pre-drawn buffer exhausted", w)))
  expect_identical(a$sim_n, T); expect_identical(a$sim_start, "stationary")
  expect_equal(as.numeric(a$mdl_h0$n), T - 2)                      # the fit of the observed sample uses T - p
  seen$n <- integer(0)
  b <- sn_quiet(LMCLRTest(y, 2, 1, 2, control = list(N = 5, mdl_h1_control = h1)))     # without mc_seed
  expect_true(all(seen$n == T))
  seen$n <- integer(0)
  u <- sn_quiet(aURfixLMCTest(y, 2, 1, 2, control = list(N = 5, mc_seed = 1, mdl_h1_control = h1)))
  expect_true(length(seen$n) >= 20 && all(seen$n == T))    # both components
  expect_identical(u$sim_n, T); expect_identical(u$sim_start, "stationary")
  seen$n <- integer(0)
  w <- character(0)
  mm <- withCallingHandlers(MMCLRTest(y, 2, 1, 2, control = list(N = 5, mc_seed = 1, maxit = 2, silence = TRUE, mdl_h1_control = h1)),
                            warning = function(c){ w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") },
                            message = function(c) invokeRestart("muffleMessage"))
  expect_true(all(seen$n == T)); expect_identical(mm$sim_n, T)
  expect_false(any(grepl("pre-drawn buffer exhausted", w)))
  # a null with two regimes: the uniforms drawn in advance for the regime path are long enough too
  set.seed(27)
  y2 <- simuMSAR(list(n = 90, mu = c(0, 3), sigma = c(1, 1), phi = 0.3, k = 2, P = matrix(c(0.9, 0.1, 0.1, 0.9), 2, 2)))$y
  c2 <- list(N = 5, mc_seed = 1, mdl_h0_control = list(use_diff_init = 2, getSE = FALSE), mdl_h1_control = h1)
  w <- character(0); seen$n <- integer(0)
  hw <- function(c){ w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") }
  l2 <- withCallingHandlers(LMCLRTest(y2, 1, 2, 3, control = c2), warning = hw, message = function(c) invokeRestart("muffleMessage"))
  m2 <- withCallingHandlers(MMCLRTest(y2, 1, 2, 3, control = c(c2, list(maxit = 2, silence = TRUE))), warning = hw,
                            message = function(c) invokeRestart("muffleMessage"))
  expect_true(all(seen$n == 90)); expect_false(any(grepl("pre-drawn buffer exhausted", w)))
  # the differenced component of the unit-root tests uses its own length
  seen$n <- integer(0)
  d <- sn_quiet(aURdiffLMCTest(y, 2, 1, 2, control = list(N = 5, mc_seed = 1, mdl_h1_control = h1)))
  expect_true(all(seen$n %in% c(T, T - 1)) && any(seen$n == T - 1))
})

test_that("the boundary procedures start every simulated path in the first regime", {
  skip_on_cran()
  set.seed(25)
  yb <- simuMSAR(list(n = 150, mu = c(0, 3), sigma = c(1, 1), phi = 0.3, k = 2, P = matrix(c(0.9, 0.1, 0.05, 0.95), 2, 2)))$y
  got <- new.env(); got$rule <- character(0)
  real_sim <- MSTest:::LR_samp_dist
  local_mocked_bindings(LR_samp_dist = function(mdl_h0, ...){
    got$rule <- c(got$rule, if (is.null(mdl_h0$sim_init_regime)) "stationary" else mdl_h0$sim_init_regime)
    real_sim(mdl_h0, ...)
  }, .package = "MSTest")
  ctl <- list(N = 5, mc_seed = 2, burnin = 0, mdl_h0_control = list(use_diff_init = 3, getSE = FALSE),
              mdl_h1_control = list(use_diff_init = 1, getSE = FALSE))
  wb <- character(0)
  b <- withCallingHandlers(aBfixLMCTest(yb, 1, 2, 3, control = ctl),
                           warning = function(c){ wb <<- c(wb, conditionMessage(c)); invokeRestart("muffleWarning") },
                           message = function(c) invokeRestart("muffleMessage"))
  expect_identical(b$sim_start, "first"); expect_true(length(got$rule) == 2 && all(got$rule == "first"))
  expect_false(any(grepl("pre-drawn buffer exhausted", wb)))     # innovations and uniforms drawn in advance are long enough
  expect_error(sn_quiet(MMCLRTest(yb, 1, 2, 3, control = c(ctl, list(box_boundary = "face", estim_union = FALSE)))), "not meaningful")
  got$rule <- character(0)
  l <- sn_quiet(LMCLRTest(yb, 1, 2, 3, control = ctl))
  expect_identical(l$sim_start, "stationary"); expect_identical(got$rule, "stationary")
  # MMCLRTest: the model handed to the p-value function carries the start rule and the full length
  mrec <- new.env(); mrec$rule <- character(0); mrec$n <- integer(0)
  local_mocked_bindings(MMCLRpval_fun = function(theta, mdl_h0, ...){
                          mrec$rule <- c(mrec$rule, if (is.null(mdl_h0$sim_init_regime)) "stationary" else mdl_h0$sim_init_regime)
                          mrec$n <- c(mrec$n, mdl_h0$n); 0.5 },
                        MMCLRpval_fun_min = function(theta, mdl_h0, ...) -0.5, .package = "MSTest")
  mctl <- c(ctl, list(maxit = 2, silence = TRUE))
  mb <- sn_quiet(MMCLRTest(yb, 1, 2, 3, control = c(mctl, list(box_boundary = "union"))))
  expect_identical(mb$sim_start, "first"); expect_true(all(mrec$rule == "first") && all(mrec$n == nrow(yb)))
  mrec$rule <- character(0)
  mo <- sn_quiet(MMCLRTest(yb, 1, 2, 3, control = mctl))
  expect_identical(mo$sim_start, "stationary"); expect_true(all(mrec$rule == "stationary"))
})

test_that("box_include accepts a range, and estim_union decides whether the interval around the estimate is kept", {
  set.seed(26); T <- 100
  Z <- cbind(imp = as.numeric(seq_len(T) == 60))
  y <- as.matrix(as.numeric(arima.sim(list(ar = 0.5), n = T)) + 3*Z[, 1])
  m <- ARXmdl(y, 1, Z, control = list(getSE = TRUE)); n <- length(m$theta); est <- as.numeric(m$theta)
  con <- list(eps = 0.1, CI_union = FALSE, type = "pso", P_low = 0, P_upp = 1, variance_constraint = 0.01)
  b0 <- MMC_bounds(m, con)
  rng <- matrix(NA_real_, 2, n); rng[, 3] <- c(-1, 1)        # a range for the regressor coefficient
  # estim_union TRUE (default): the smallest interval containing both
  b1 <- MMC_bounds(m, c(con, list(box_include = rng)))
  expect_equal(c(b1$theta_low[3], b1$theta_upp[3]), c(-1, est[3] + 0.1))
  expect_identical(b1$theta_low[-3], b0$theta_low[-3]); expect_identical(b1$theta_upp[-3], b0$theta_upp[-3])
  # estim_union FALSE with a range: exactly the range, eps not applied; the estimate lies outside and that is accepted
  b2 <- MMC_bounds(m, c(con, list(box_include = rng, estim_union = c(TRUE, TRUE, FALSE, TRUE))))
  expect_equal(c(b2$theta_low[3], b2$theta_upp[3]), c(-1, 1)); expect_gt(est[3], 1)
  expect_identical(b2$theta_low[-3], b0$theta_low[-3])
  # estim_union FALSE without a range: no effect, with a warning
  expect_warning(b3 <- MMC_bounds(m, c(con, list(estim_union = FALSE))), "no effect")
  expect_identical(b3, b0)
  expect_warning(b4 <- MMC_bounds(m, c(con, list(estim_union = c(TRUE, FALSE, FALSE, TRUE), box_include = rng))), "no effect for phi_1")
  expect_identical(b4, b2)
  # a single FALSE applies to the parameters that have a range, without a warning
  expect_identical(expect_no_warning(MMC_bounds(m, c(con, list(box_include = rng, estim_union = FALSE)))), b2)
  # a single value behaves as before; the two forms agree for a degenerate range
  v <- rep(NA_real_, n); v[2] <- 0.99; one <- matrix(NA_real_, 2, n); one[, 2] <- 0.99
  expect_identical(MMC_bounds(m, c(con, list(box_include = v))), MMC_bounds(m, c(con, list(box_include = one))))
  # a single value with estim_union = FALSE fixes the parameter (GenSA gets a narrow interval, not a zero-width one)
  fx <- MMC_bounds(m, c(con, list(box_include = v, estim_union = c(TRUE, FALSE, TRUE, TRUE))))
  expect_equal(c(fx$theta_low[2], fx$theta_upp[2]), c(0.99, 0.99))
  fg <- MMC_bounds(m, c(modifyList(con, list(type = "GenSA")), list(box_include = v, estim_union = c(TRUE, FALSE, TRUE, TRUE))))
  expect_equal(c(fg$theta_low[2], fg$theta_upp[2]), c(0.99 - 1e-8, 0.99 + 1e-8))
  # wrong usage
  bad <- rng; bad[2, 3] <- NA
  expect_error(MMC_bounds(m, c(con, list(box_include = bad))), "only one end")
  bad <- rng; bad[, 3] <- c(1, -1)
  expect_error(MMC_bounds(m, c(con, list(box_include = bad))), "lower end is above its upper end for x_1")
  expect_error(MMC_bounds(m, c(con, list(estim_union = c(TRUE, FALSE)))), "estim_union")
  expect_error(MMCLRTest(y, 1, 1, 2, Z = Z, control = list(N = 9, estim_union = NA)), "estim_union")
  expect_error(MMCLRTest(y, 1, 1, 2, Z = Z, control = list(N = 9, estim_union = "no")), "estim_union")
  # with estim_union TRUE an estimate outside the box is still an error
  expect_error(MMC_bounds(m, c(con, list(phi_upp = est[2] - 0.05, phi_low = -1))), "falls outside the search box")
})

test_that("estim_union = FALSE on transition probabilities: every optimizer searches valid transition matrices in the box", {
  skip_on_cran()
  set.seed(28)
  yh <- simuHMM(list(n = 150, q = 1, mu = matrix(c(-2, 2), 2, 1), sigma = list(matrix(1), matrix(1)), k = 2,
                     P = matrix(c(0.9, 0.1, 0.1, 0.9), 2, 2)))$y
  rec <- new.env()
  f <- function(theta, mdl_h0){ est <- isTRUE(all.equal(as.numeric(theta), as.numeric(mdl_h0$theta)))
    rec$th <- rbind(rec$th, as.numeric(theta)); rec$est <- c(rec$est, est); if (est) rec$p_est else 0.10 }
  local_mocked_bindings(MMCLRpval_fun = function(theta, mdl_h0, ...) f(theta, mdl_h0),
                        MMCLRpval_fun_min = function(theta, mdl_h0, ...) -f(theta, mdl_h0), .package = "MSTest")
  for (type in c("pso", "GenSA", "GA")){
    for (p_est in c(0.30, 0.05)){
      rec$th <- NULL; rec$est <- logical(0); rec$p_est <- p_est
      m0 <- sn_quiet(HMmdl(yh, 2, control = list(use_diff_init = 3, getSE = FALSE)))
      Pi <- which(m0$theta_P_ind == 1); n <- length(m0$theta)
      rng <- matrix(NA_real_, 2, n); rng[, Pi[1]] <- c(0.2, 0.5); rng[, Pi[2]] <- c(0.5, 0.8)   # column 1, away from the estimate
      eu <- rep(TRUE, n); eu[Pi[1:2]] <- FALSE
      set.seed(5)
      r <- sn_quiet(MMCLRTest(yh, 0, 2, 3, control = list(N = 9, mc_seed = 5, maxit = 4, type = type, silence = TRUE, eps = 0.05,
             CI_union = FALSE, box_include = rng, estim_union = eu,
             mdl_h0_control = list(use_diff_init = 3, getSE = FALSE), mdl_h1_control = list(use_diff_init = 1, getSE = FALSE))))
      est <- as.numeric(r$mdl_h0$theta); Pe <- which(r$mdl_h0$theta_P_ind == 1)
      expect_true(est[Pe[1]] > 0.5)                                         # the estimate lies outside the stated range
      expect_identical(r$pval, max(p_est, 0.10))
      if (p_est > 0.10) expect_equal(as.numeric(r$theta_h0), est) else expect_false(isTRUE(all.equal(as.numeric(r$theta_h0), est)))
      srch <- rec$th[!rec$est, , drop = FALSE]
      expect_true(nrow(srch) > 0)
      expect_true(all(srch[, Pe[1]] >= 0.2 - 1e-9 & srch[, Pe[1]] <= 0.5 + 1e-9))   # searched points stay in the range
      expect_lt(max(abs(srch[, Pe[1]] + srch[, Pe[2]] - 1)), 1e-8)               # and are transition matrices
      expect_lt(max(abs(srch[, Pe[3]] + srch[, Pe[4]] - 1)), 1e-8)
    }
  }
})

test_that("a range for only part of a column of the transition matrix gives a warning", {
  set.seed(29)
  yh <- simuHMM(list(n = 120, q = 1, mu = matrix(c(-2, 2), 2, 1), sigma = list(matrix(1), matrix(1)), k = 2,
                     P = matrix(c(0.9, 0.1, 0.1, 0.9), 2, 2)))$y
  m <- sn_quiet(HMmdl(yh, 2, control = list(use_diff_init = 3, getSE = FALSE)))
  Pi <- which(m$theta_P_ind == 1); n <- length(m$theta)
  con <- list(eps = 0.1, CI_union = FALSE, type = "pso", P_low = 0, P_upp = 1, variance_constraint = 0.01)
  rng <- matrix(NA_real_, 2, n); rng[, Pi[1]] <- c(0.2, 0.5); eu <- rep(TRUE, n); eu[Pi[1]] <- FALSE
  expect_warning(MMC_bounds(m, c(con, list(box_include = rng, estim_union = eu))), "some but not all transition probabilities of column 1")
  rng[, Pi[2]] <- c(0.5, 0.8); eu[Pi[2]] <- FALSE
  expect_no_warning(MMC_bounds(m, c(con, list(box_include = rng, estim_union = eu))))
})

test_that("with the estimate outside the box, the search starts inside it and the estimate stays a candidate", {
  # starting point: nearest point of the box; a transition column is projected as a whole
  st <- MSTest:::.mmc_project_start(c(0, 0.95, 0.05, 0.3, 0.7), c(-1, 0.5, 0.1, 0, 0), c(1, 0.8, 0.5, 1, 1), c(0, 1, 1, 1, 1), 2)
  expect_equal(st, c(0, 0.8, 0.2, 0.3, 0.7))
  st2 <- MSTest:::.mmc_project_start(c(5, 0.6, 0.4, 0.3, 0.7), c(0, 0, 0, 0, 0), c(1, 1, 1, 1, 1), c(0, 1, 1, 1, 1), 2)
  expect_equal(st2, c(1, 0.6, 0.4, 0.3, 0.7))                # a column inside its intervals is not touched
  expect_error(MSTest:::.mmc_project_start(c(0, 0.95, 0.05, 0.3, 0.7), c(-1, 0.1, 0.1, 0, 0), c(1, 0.4, 0.4, 1, 1), c(0, 1, 1, 1, 1), 2),
               "no admissible values")
  skip_on_cran()
  set.seed(26); T <- 100
  Z <- cbind(imp = as.numeric(seq_len(T) == 60))
  y <- as.matrix(as.numeric(arima.sim(list(ar = 0.5), n = T)) + 3*Z[, 1])
  # the p-value function is replaced: 0.30 at the estimate, 0.10 elsewhere; candidates are recorded
  rec <- new.env(); rec$b <- numeric(0)
  local_mocked_bindings(MMCLRpval_fun = function(theta, mdl_h0, ...){ rec$b <- c(rec$b, theta[3])
                          if (isTRUE(all.equal(as.numeric(theta), as.numeric(mdl_h0$theta)))) 0.30 else 0.10 },
                        MMCLRpval_fun_min = function(theta, mdl_h0, ...){ rec$b <- c(rec$b, theta[3]); -0.10 },
                        .package = "MSTest")
  rng <- matrix(NA_real_, 2, 4); rng[, 3] <- c(-1, 1)
  r <- sn_quiet(MMCLRTest(y, 1, 1, 2, Z = Z, control = list(N = 9, mc_seed = 3, maxit = 6, silence = TRUE, eps = 0.05, CI_union = FALSE,
                          box_include = rng, estim_union = c(TRUE, TRUE, FALSE, TRUE), mdl_h1_control = list(use_diff_init = 1, getSE = FALSE))))
  est <- as.numeric(r$mdl_h0$theta[3]); expect_gt(est, 1)
  expect_equal(as.numeric(c(r$theta_low[3], r$theta_upp[3])), c(-1, 1))
  expect_identical(r$pval_0, 0.30); expect_identical(r$pval, 0.30)       # the estimate remains a candidate
  expect_equal(as.numeric(r$theta_h0), as.numeric(r$mdl_h0$theta))
  searched <- rec$b[rec$b != est]
  expect_true(length(searched) > 0 && all(searched >= -1 - 1e-12 & searched <= 1 + 1e-12))   # the search stays in the box
})
