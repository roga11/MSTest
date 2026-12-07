# Results of the package on the two real GNP series it ships, compared with the
# values published for the same data:
#   hamilton84GNP  Hamilton (1989), Table I: estimates of the two-regime model
#                  with four lags and a switching mean;
#   both series    Dufour and Luger (2017), Table 5: moment-based tests;
#   both series    Carrasco, Hu and Ploberger (2014), Table III: p-values of the
#                  parameter stability test (the statistics are in test-chp.R).
# Estimates are compared to the precision of the published tables. Monte Carlo
# p-values depend on the random numbers, which differ from the papers', so they
# are compared within a stated distance, with the seed fixed.
# The slow part (bootstrap p-values of the switching mean and variance case) is
# in tests/extended/test-published-results-full.R.

# 'actual' is within the distance 'dist' of the published value (an absolute
# distance, entry by entry).
expect_within <- function(actual, published, dist){
  gap <- max(abs(c(actual) - c(published)))
  testthat::expect(gap <= dist,
                   sprintf("%s differs from the published value %s by %.4f (allowed: %s).",
                           paste(format(c(actual), digits = 5), collapse = ", "),
                           paste(c(published), collapse = ", "), gap, format(dist)))
}

# Hamilton (1989), Table I, sample 1952Q2-1984Q4.
ham89 <- list(mu_diff = 1.522, mu_low = -0.3577, p = 0.9049, q = 0.7550, sd = 0.7690,
              phi = c(0.014, -0.058, -0.247, -0.213))

# The estimates of a fit in the layout of Hamilton's table.
ham_layout <- function(m){
  hi <- which.max(m$mu)
  lo <- which.min(m$mu)
  list(mu_diff = m$mu[hi] - m$mu[lo], mu_low = m$mu[lo], p = m$P[hi, hi], q = m$P[lo, lo],
       sd = sqrt(m$sigma[1]), phi = c(m$phi))
}

test_that("maximum likelihood reproduces the estimates of Hamilton (1989)", {
  skip_on_cran()
  y <- as.matrix(hamilton84GNP$GNP_gr)
  set.seed(123)
  m <- suppressWarnings(MSARmdl(y, p = 4, k = 2,
         control = list(msmu = TRUE, msvar = FALSE, method = "MLE", use_diff_init = 5, getSE = FALSE)))
  expect_true(m$converged)
  est <- ham_layout(m)
  expect_within(est$mu_diff, ham89$mu_diff, 0.002)
  expect_within(est$mu_low,  ham89$mu_low, 0.002)
  expect_within(est$p,       ham89$p, 0.002)
  expect_within(est$q,       ham89$q, 0.002)
  expect_within(est$sd,      ham89$sd, 0.002)
  expect_within(est$phi,     ham89$phi, 0.002)
  # the fit is not its starting value
  expect_gt(max(abs(c(m$theta) - c(m$theta_0))), 0.5)
  expect_within(m$logLike, -181.2634, 0.001)
})

test_that("EM reaches the same model as Hamilton (1989)", {
  skip_on_cran()
  y <- as.matrix(hamilton84GNP$GNP_gr)
  set.seed(1)
  e <- suppressWarnings(MSARmdl(y, p = 4, k = 2,
         control = list(msmu = TRUE, msvar = FALSE, method = "EM", use_diff_init = 10, getSE = FALSE)))
  est <- ham_layout(e)
  # EM takes the stationary distribution of the first regime as given when it
  # updates the transition matrix, so its limit is close to the maximum of the
  # likelihood but not exactly at it: the distances allowed are wider.
  expect_within(est$mu_diff, ham89$mu_diff, 0.03)
  expect_within(est$mu_low,  ham89$mu_low, 0.03)
  expect_within(est$p,       ham89$p, 0.03)
  expect_within(est$q,       ham89$q, 0.03)
  expect_within(est$sd,      ham89$sd, 0.03)
  expect_within(est$phi,     ham89$phi, 0.03)
  # its log-likelihood is below the maximum, by little
  expect_lt(e$logLike, -181.2634 + 1e-4)
  expect_gt(e$logLike, -181.2634 - 0.02)
})

test_that("moment-based tests agree with Dufour and Luger (2017), Table 5", {
  skip_on_cran()
  y84 <- as.matrix(hamilton84GNP$GNP_gr)
  y10 <- as.matrix(chp10GNP$GNP_gr)
  # least squares estimates of the four lags, reported in the table
  expect_equal(round(c(ARmdl(y84, 4)$phi), 2), c(0.31, 0.13, -0.12, -0.09))
  expect_equal(round(c(ARmdl(y10, 4)$phi), 2), c(0.34, 0.12, -0.08, -0.07))
  # local tests: published p-values 0.57 and 0.57 (1984 sample), 0.01 and 0.01 (2010 sample)
  set.seed(1); l84 <- DLMCTest(y84, p = 4, control = list(N = 99))
  set.seed(1); l10 <- DLMCTest(y10, p = 4, control = list(N = 99))
  expect_within(l84$pval_min,  0.57, 0.15)
  expect_within(l84$pval_prod, 0.57, 0.15)
  expect_lte(l10$pval_min,  0.02)
  expect_lte(l10$pval_prod, 0.02)
  # maximized tests over two standard errors on each side of the estimates, as
  # in the paper: published p-values 1.00 and 1.00 (1984 sample), 0.05 and 0.06
  # (2010 sample)
  con <- list(N = 99, CI_union = TRUE, eps = 1e-6, silence = TRUE)
  set.seed(2); m84 <- suppressWarnings(DLMMCTest(y84, p = 4, control = con))
  set.seed(2); m10 <- suppressWarnings(DLMMCTest(y10, p = 4, control = con))
  expect_gte(m84$pval_min,  0.95)
  expect_gte(m84$pval_prod, 0.95)
  expect_gte(m10$pval_min,  0.01)
  expect_lte(m10$pval_min,  0.10)
  expect_gte(m10$pval_prod, 0.01)
  expect_lte(m10$pval_prod, 0.10)
  # the box is two standard errors on each side
  se <- ARmdl(y10, 4)$theta_se[2:5]
  expect_equal(c(m10$theta_upp) - c(m10$theta_low), 4 * c(se), tolerance = 1e-8)
})

test_that("parameter stability test with a switching mean agrees with Carrasco, Hu and Ploberger (2014), Table III", {
  skip_on_cran()
  y84 <- as.matrix(hamilton84GNP$GNP_gr)
  y10 <- as.matrix(chp10GNP$GNP_gr)
  con <- list(N = 3000, rho_b = 0.7, msvar = FALSE)
  set.seed(1); c84 <- CHPTest(y84, p = 4, control = con)
  set.seed(1); c10 <- CHPTest(y10, p = 4, control = con)
  # published: supTS 0.08 (p-value 0.84) and expTS 0.66 (0.72) for the 1984
  # sample; supTS 1.11 (0.25) and expTS 1.00 (0.23) for the 2010 sample
  expect_equal(round(c(c84$supTS, c84$expTS), 2), c(0.08, 0.66))
  expect_equal(round(c(c10$supTS, c10$expTS), 2), c(1.11, 1.00))
  expect_within(c84$pval_supTS, 0.84, 0.04)
  expect_within(c84$pval_expTS, 0.72, 0.04)
  expect_within(c10$pval_supTS, 0.25, 0.04)
  expect_within(c10$pval_expTS, 0.23, 0.04)
})
