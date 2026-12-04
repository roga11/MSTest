# Hansen (1992) likelihood ratio test: grid points and simulated statistics.

hlr_data <- function(seed){
  set.seed(seed)
  simuMSAR(list(n = 120, mu = c(5, 1), sigma = c(1, 1), phi = 0.5, k = 2,
                P = rbind(c(0.9, 0.1), c(0.1, 0.9))))$y
}
hlr_ctl <- function(...){
  utils::modifyList(list(ix = 1, gridsize = 3, pgrid_from = 0.2, pgrid_by = 0.3,
                         pgrid_to = 0.8, mugrid_by = 1, N = 200, nwband = 2), list(...))
}
# Runs HLRTest and also returns what the grid search produced.
hlr_run <- function(y, ctl){
  real <- MSTest::HLRparamSearch
  grid <- NULL
  local_mocked_bindings(HLRparamSearch = function(...){ grid <<- real(...); grid },
                        .package = "MSTest")
  set.seed(77)
  res <- suppressMessages(HLRTest(y, p = 1, control = ctl))
  list(res = res, grid = grid)
}

test_that("a grid point equal to the one-regime model is left out", {
  for (seed in c(1234, 3, 1)){
    r <- hlr_run(hlr_data(seed), hlr_ctl(mugrid_from = 0))
    cs <- as.numeric(r$grid$cs)
    zero <- r$grid$coefficients[, 4] == 0
    expect_true(any(zero))
    expect_true(all(cs[zero] == -Inf))
    expect_true(all(is.finite(cs[!zero])))
    expect_identical(r$res$LR0, max(cs[!zero]))
    expect_true(r$res$coef["const_1", 1] != 0)
    expect_false(anyNA(r$res$LRN))
    expect_identical(dim(r$res$LRN), c(200L, 3L))
    expect_true(all(r$res$pval >= 0 & r$res$pval <= 1))
  }
})

test_that("leaving the zero-shift point out equals a grid without it", {
  y <- hlr_data(5)
  # mean shifts 0, 1, 2 with the zero left out, against mean shifts 1, 2
  a <- hlr_run(y, hlr_ctl(mugrid_from = 0, gridsize = 3))
  b <- hlr_run(y, hlr_ctl(mugrid_from = 1, gridsize = 2))
  expect_equal(a$res$LR0, b$res$LR0)
  expect_equal(a$res$LRN, b$res$LRN)
  expect_equal(a$res$pval, b$res$pval)
})

test_that("a grid with no point of the alternative is an error", {
  expect_error(suppressMessages(HLRTest(hlr_data(1), p = 1,
               control = hlr_ctl(mugrid_from = 0, mugrid_by = 0, gridsize = 1))),
               "not defined at any grid point")
})

test_that("simulated statistics are maxima over the whole grid", {
  r <- hlr_run(hlr_data(8), hlr_ctl(mugrid_from = 0.5, mugrid_by = 3))
  last <- r$grid$draws[[length(r$grid$draws)]]
  expect_identical(unname(r$res$LRN), unname(apply(t(last), 2, sort)))
  # the observed maximum is not at the last grid point here, so the draws
  # kept at that point are a different (smaller) set
  at_max <- r$grid$draws[[which.max(r$grid$cs)]]
  expect_true(which.max(r$grid$cs) < length(r$grid$draws))
  expect_true(all(at_max <= last))
  expect_true(any(at_max < last))
  expect_identical(unname(r$res$pval[, 1]), unname(rowMeans(last > r$res$LR0)))
})
