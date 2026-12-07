# The slow part of tests/testthat/test-published-results.R: bootstrap p-values
# of the parameter stability test with a switching mean and variance, compared
# with Carrasco, Hu and Ploberger (2014), Table III. 3,000 bootstrap samples per
# series, as in the paper; about four minutes.

# 'actual' is within the distance 'dist' of the published value (an absolute
# distance, entry by entry).
expect_within <- function(actual, published, dist){
  gap <- max(abs(c(actual) - c(published)))
  testthat::expect(gap <= dist,
                   sprintf("%s differs from the published value %s by %.4f (allowed: %s).",
                           paste(format(c(actual), digits = 5), collapse = ", "),
                           paste(c(published), collapse = ", "), gap, format(dist)))
}

test_that("parameter stability test with a switching mean and variance agrees with Table III", {
  y84 <- as.matrix(hamilton84GNP$GNP_gr)
  y10 <- as.matrix(chp10GNP$GNP_gr)
  con <- list(N = 3000, rho_b = 0.7, msvar = TRUE)
  set.seed(1); c84 <- CHPTest(y84, p = 4, control = con)
  set.seed(1); c10 <- CHPTest(y10, p = 4, control = con)
  # published: supTS 1.93 (p-value 0.34) and expTS 1.12 (0.17) for the 1984
  # sample; supTS 14.34 (0.00) and expTS 230.61 (0.00) for the 2010 sample.
  # The statistics use 100 random directions, so they are compared within a
  # distance; expTS of the 2010 sample is an average of very large terms and
  # varies widely with the directions drawn.
  expect_within(c84$supTS, 1.93, 0.05)
  expect_within(c10$supTS, 14.34, 0.5)
  expect_within(c84$expTS, 1.12, 0.3)
  expect_gt(c10$expTS, 100)
  expect_within(c84$pval_supTS, 0.34, 0.05)
  # expTS varies with the directions drawn, and so does its p-value: a wider distance
  expect_within(c84$pval_expTS, 0.17, 0.08)
  expect_lt(c10$pval_supTS, 0.01)
  expect_lt(c10$pval_expTS, 0.01)
})
