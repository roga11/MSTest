# Input that cannot be used is reported by name: a constant series, an unknown
# way of combining the moment statistics, and two settings of the maximized
# tests outside their range.

test_that("a constant series is reported by name in every model function", {
  yc <- matrix(1, 60, 1)
  set.seed(1)
  y2 <- cbind(rnorm(60), 2)
  z  <- matrix(rnorm(60), 60, 1)
  msg <- "the series in Y is constant"
  expect_error(Nmdl(yc), paste("Nmdl:", msg))
  expect_error(ARmdl(yc, p = 1), paste("ARmdl:", msg))
  expect_error(ARXmdl(yc, p = 1, Z = z), paste("ARXmdl:", msg))
  expect_error(HMmdl(yc, k = 2), paste("HMmdl:", msg))
  expect_error(MSARmdl(yc, p = 1, k = 2), paste("MSARmdl:", msg))
  expect_error(MSARXmdl(yc, p = 1, k = 2, Z = z), paste("MSARXmdl:", msg))
  expect_error(Nmdl(y2), "Nmdl: column 2 of Y is constant")
  expect_error(VARmdl(y2, p = 1), "VARmdl: column 2 of Y is constant")
  expect_error(VARXmdl(y2, p = 1, Z = z), "VARXmdl: column 2 of Y is constant")
  expect_error(HMmdl(y2, k = 2), "HMmdl: column 2 of Y is constant")
  expect_error(MSVARmdl(y2, p = 1, k = 2), "MSVARmdl: column 2 of Y is constant")
  expect_error(MSVARXmdl(y2, p = 1, k = 2, Z = z), "MSVARXmdl: column 2 of Y is constant")
  expect_error(LMCLRTest(yc, p = 1, k0 = 1, k1 = 2, control = list(N = N_SIM)), msg)
  # a series with two distinct values is not constant
  yb <- matrix(rep(c(0, 1), 30), 60, 1)
  expect_true(is.finite(Nmdl(yb)$logLike))
})

test_that("an unknown type stops combine_stat and DLMMCpval_fun", {
  set.seed(2)
  st <- matrix(abs(rnorm(8)), 2, 4)
  pr <- approxDistDL(100, 200)
  expect_error(combine_stat(st, pr, "bad"), "type must be 'min' or 'prod'")
  expect_true(all(combine_stat(st, pr, "min") > 0))
  expect_true(all(combine_stat(st, pr, "prod") > 0))
  y   <- as.matrix(arima.sim(list(ar = 0.5), 120))
  m   <- ARmdl(y, 1)
  sim <- sim_DLmoments(119, 19)
  ss  <- combine_stat(sim, pr, "min")
  f <- function(type, theta = 0.5) DLMMCpval_fun(theta, m$y, m$x, pr, ss, type, TRUE, 100)
  expect_error(f("bad"), "pval_type must be 'min' or 'prod'")
  # also for a candidate that is not stationary, which never reaches the statistic
  expect_error(f("bad", theta = 1.5), "pval_type must be 'min' or 'prod'")
  p <- f("min")
  expect_true(p >= 0 && p <= 1)
  expect_equal(f("min", theta = 1.5), -100)
})

test_that("variance_low and lambda outside their range are errors", {
  set.seed(3)
  y <- as.matrix(arima.sim(list(ar = 0.5), 120))
  mmc <- function(...) MMCLRTest(y, p = 1, k0 = 1, k1 = 2,
                                 control = list(N = N_SIM, maxit = 3, silence = TRUE, ...))
  for (v in list(-0.5, 0, 1, 2, c(0.01, 0.02), NA_real_, "a")){
    expect_error(mmc(variance_low = v), "MMCLRTest: 'variance_low' must be one number greater than 0 and less than 1")
  }
  # the earlier name of the same setting is checked in the same way
  expect_error(mmc(variance_constraint = 0), "'variance_low' must be one number")
  for (v in list(-100, 0, NA_real_, Inf, "a", c(1, 2))){
    expect_error(mmc(lambda = v), "MMCLRTest: 'lambda' must be one positive number")
  }
  expect_error(DLMMCTest(y, p = 1, control = list(N = 19, maxit = 20, silence = TRUE, lambda = -100)),
               "DLMMCTest: 'lambda' must be one positive number")
  # MMC_bounds called directly
  m <- ARmdl(y, 1)
  con <- list(eps = 0.1, CI_union = FALSE, type = "pso", P_low = 0, P_upp = 1,
              phi_low = NULL, phi_upp = NULL, stationary_constraint = TRUE, variance_constraint = 0)
  expect_error(MMC_bounds(m, con), "MMC_bounds: 'variance_low' must be one number")
  # valid values run
  r <- mmc(variance_low = 0.05, lambda = 10)
  expect_true(r$pval >= 0 && r$pval <= 1)
})
