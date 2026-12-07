# Small corrections, each with a check that fails without it.

test_that("a two-sided Monte Carlo p-value is at most 1", {
  # N even and the observed statistic at the median of the N + 1 values: both
  # one-sided p-values are (N + 2) / (2 (N + 1)) > 1/2
  for (N in c(4, 10, 98)){
    null <- c(-(1:(N / 2)), 1:(N / 2))
    set.seed(1); expect_equal(MCpval(0, null, "two-tailed"), 1)
    set.seed(1); up <- MCpval(0, null, "geq"); set.seed(1); lo <- MCpval(0, null, "leq")
    expect_equal(up, (N + 2) / (2 * (N + 1))); expect_equal(lo, up)
  }
  # elsewhere it is twice the smaller one-sided p-value
  null <- c(-3, -2, -1, 1, 2, 3, 4, 5, 6)
  expect_equal(MCpval(5.5, null, "two-tailed"), 2 * 2 / 10)
  expect_equal(MCpval(-2.5, null, "two-tail"), 2 * 2 / 10)
  expect_equal(MCpval(0, c(-2, -1, 1), "two-tailed"), 1)            # N odd: exactly 1 at the middle
  # every value is a valid probability
  set.seed(2)
  for (i in 1:200){
    pv <- MCpval(rnorm(1), rnorm(sample(2:12, 1)), "two-tailed")
    expect_true(pv > 0 && pv <= 1)
  }
  # an observed statistic that is not a number has no p-value
  for (ty in c("geq", "leq", "two-tailed", "abs")) expect_warning(pv <- MCpval(NaN, c(1, 2, 3, 4), ty), "not a number")
  expect_true(is.na(pv))
  expect_equal(MCpval(Inf, c(1, 2, 3, 4), "geq"), 1 / 5)             # infinite values keep their rank
})

test_that("MSARXmdl reports 'beta' in agreement with 'phi' and 'betaZ' when the stationarity step changes the update", {
  set.seed(3)
  n <- 300; Z <- matrix(rnorm(n), n, 1)
  y <- simuAR(list(n = n, mu = 0, sigma = 1, phi = 0.95))$y + 0.5 * Z
  for (bi in c(TRUE, FALSE)){
    m <- suppressWarnings(MSARXmdl(y, p = 1, k = 2, Z = Z,
           control = list(getSE = FALSE, stationarity_constraint = 0.3, em_best_iterate = bi)))
    expect_true(isTRUE(m$phi_constraint_binding))                    # the margin binds
    for (j in 1:2) expect_equal(unname(m$beta[2:3, j]), c(m$phi, m$betaZ), tolerance = 1e-12)
  }
  # two lags: the branch that accepts or rejects a projected update
  for (sd in 1:3){
    set.seed(sd)
    n <- 250; Z <- matrix(rnorm(n), n, 1)
    y <- simuAR(list(n = n, mu = 0, sigma = 1, phi = c(0.6, 0.37)))$y + 0.5 * Z
    m <- suppressWarnings(MSARXmdl(y, p = 2, k = 2, Z = Z,
           control = list(getSE = FALSE, stationarity_constraint = 0.3, em_best_iterate = FALSE)))
    for (j in 1:2) expect_equal(unname(m$beta[2:4, j]), c(m$phi, m$betaZ), tolerance = 1e-12)
  }
})

test_that("the CHP test rejects a 'rho_b' or a number of simulations from which no grid or array can be built", {
  set.seed(4)
  y <- simuAR(list(n = 100, mu = 0, sigma = 1, phi = 0.3))$y
  m <- ARmdl(y, p = 1, control = list(getSE = FALSE))
  # These values are safe only because the functions check them before building
  # anything: on a build without the check they can exhaust memory or never
  # return, so this block must not be run against such a build.
  msg <- "'rho_b' must be a single number strictly between 0 and 1"
  for (rb in list(Inf, -Inf, NaN, NA_real_, -1, 0, 1, 2)){
    expect_error(chpStat(m, rb, FALSE), paste0("chpStat: ", msg), fixed = TRUE)
    expect_error(CHPbootCV(m, rb, 5, FALSE), paste0("CHPbootCV: ", msg), fixed = TRUE)
    expect_error(CHPTest(y, p = 1, control = list(N = 5, rho_b = rb)), paste0("CHPTest: ", msg), fixed = TRUE)
  }
  expect_error(CHPTest(y, p = 1, control = list(N = 5, rho_b = c(0.5, 0.7))), paste0("CHPTest: ", msg), fixed = TRUE)
  expect_error(CHPTest(y, p = 1, control = list(N = 5, rho_b = "0.7")), paste0("CHPTest: ", msg), fixed = TRUE)
  expect_error(CHPbootCV(m, 0.7, 0, FALSE), "'N' must be a whole number of at least 1")
  expect_error(CHPbootCV(m, 0.7, -3, FALSE), "'N' must be a whole number of at least 1")
  expect_error(CHPbootCV(m, 0.7, 5, FALSE, burnin = -1), "'burnin' must be 0 or more")
  for (bad in list(10.7, 0, -3, Inf, NA_real_, "5", c(5, 6)))
    expect_error(CHPTest(y, p = 1, control = list(N = bad)), "CHPTest: 'N' must be a single whole number >= 1", fixed = TRUE)
  # ordinary values are unaffected
  set.seed(5); cv <- CHPbootCV(m, 0.7, 5, FALSE)
  expect_equal(dim(cv), c(5L, 2L)); expect_true(all(is.finite(cv)))
  expect_true(all(is.finite(chpStat(m, 0.99, FALSE))))
})

test_that("VAR simulations start at the mean of the process", {
  # With no burn-in and errors set to zero, a series started at its mean stays
  # there.
  mu <- c(5, -3); phi <- cbind(matrix(c(0.5, 0.1, 0.0, 0.4), 2), diag(0.2, 2)); n <- 12
  eps0 <- matrix(0, n, 2)
  s <- simuVAR(list(n = n, p = 2, q = 2, mu = mu, sigma = diag(2), phi = phi, eps = eps0), burnin = 0)
  expect_equal(s$y, matrix(mu, n, 2, byrow = TRUE), tolerance = 1e-12)
  Z <- matrix(rnorm(2 * n), n, 2)
  sx <- simuVARX(list(n = n, p = 2, q = 2, mu = mu, sigma = diag(2), phi = phi, eps = eps0,
                      Z = Z, betaZ = matrix(0, 2, 2)), burnin = 0)
  expect_equal(sx$y, matrix(mu, n, 2, byrow = TRUE), tolerance = 1e-12)
  # the univariate simulator already does
  s1 <- simuAR(list(n = n, mu = 5, sigma = 1, phi = c(0.5, 0.2), eps = matrix(0, n, 1)), burnin = 0)
  expect_equal(c(s1$y), rep(5, n), tolerance = 1e-12)
})
