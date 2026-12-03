# Bounds on the transition probabilities: the model control transition_constraint
# (EM and MLE; earlier name em_transition_constraint), the test-level settings
# transition_constraint_h0 / transition_constraint_h1, and their separation from
# the limits of the maximized Monte Carlo search set.

tb_P <- matrix(c(.9, .1, .1, .9), 2)
set.seed(12)
tb_h <- simuHMM(list(n = 150, q = 1, mu = as.matrix(c(-1, 1)), sigma = list(as.matrix(1), as.matrix(2)),
                     k = 2, P = tb_P))$y
tb_warn <- function(expr){
  w <- character(0)
  val <- withCallingHandlers(expr, warning = function(c){ w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
  list(val = val, w = w)
}

test_that("the bound has one meaning under its two names", {
  fit <- function(...) { set.seed(1); suppressWarnings(HMmdl(tb_h, 2, NULL, list(getSE = FALSE, use_diff_init = 3, ...))) }
  a <- fit(em_transition_constraint = 0.15)
  b <- fit(transition_constraint = 0.15)
  expect_identical(b$theta, a$theta)
  expect_identical(b$logLike, a$logLike)
  expect_true(any(b$P_constraint_binding))                 # the bound binds in this design
  expect_true(all(b$P >= 0.15))
  # the fitted model reports the bound under both names, in its outputs and in its stored control
  for (m in list(a, b)){
    expect_identical(c(m$transition_constraint, m$em_transition_constraint), c(0.15, 0.15))
    expect_identical(c(m$control$transition_constraint, m$control$em_transition_constraint), c(0.15, 0.15))
  }
  # refitting from the stored control (as the tests do for every simulated sample) works
  r <- suppressWarnings(HMmdl(tb_h, 2, NULL, modifyList(b$control, list(init_theta = as.numeric(b$theta), use_diff_init = 1, Z = NULL))))
  expect_equal(as.numeric(r$theta), as.numeric(b$theta), tolerance = 1e-2)
  expect_true(all(r$P >= 0.15))
  # both names: equal values are accepted, different values are an error
  expect_identical(fit(transition_constraint = 0.15, em_transition_constraint = 0.15)$theta, a$theta)
  expect_error(fit(transition_constraint = 0.15, em_transition_constraint = 0.05), "two names for the same bound")
  # wrong usage: negative, not a single number, or impossible for k regimes
  expect_error(fit(transition_constraint = -0.1), "non-negative")
  expect_error(fit(em_transition_constraint = -0.1), "non-negative")
  expect_error(fit(transition_constraint = c(0.1, 0.1)), "single non-negative number")
  expect_error(fit(transition_constraint = 0.5), "less than 1/k")
  # no bound: nothing is reported as binding
  expect_null(fit()$P_constraint_binding)
})

test_that("the bound is imposed under MLE", {
  skip_on_cran()
  fit <- function(...) { set.seed(2); suppressWarnings(HMmdl(tb_h, 2, NULL, list(method = "MLE", use_diff_init = 2, ...))) }
  u <- fit(getSE = FALSE)
  expect_null(u$P_constraint_binding)
  m <- fit(transition_constraint = 0.15)
  expect_true(all(m$P >= 0.15))
  expect_equal(colSums(m$P), c(1, 1), tolerance = 1e-10)
  expect_true(is.matrix(m$P_constraint_binding))
  bind <- as.vector(m$P_constraint_binding)
  expect_identical(bind, as.vector(m$P) == 0.15)            # an entry at the bound sits exactly on it
  expect_true(any(bind))                                    # the bound binds in this design
  # entries at the bound are held fixed by the standard-error routine
  Pind <- 5:8
  expect_true(all(m$se_fixed[Pind][bind]))
  expect_true(all(is.na(m$theta_se[Pind][bind])))
  # the starting-value path imposes the bound too
  mi <- suppressWarnings(HMmdl(tb_h, 2, NULL, list(method = "MLE", getSE = FALSE, transition_constraint = 0.15,
                                               init_theta = as.numeric(u$theta))))
  expect_true(all(mi$P >= 0.15))
  # limits supplied by the user are combined with the bound (the larger lower limit applies) ...
  lo <- rep(-Inf, 8); lo[5:8] <- 0.2
  mb <- fit(getSE = FALSE, transition_constraint = 0.15, mle_theta_low = lo)
  expect_true(all(mb$P >= 0.2 - 1e-8))
  # ... and are respected on the starting-value path as well (they used to be dropped there)
  mu <- suppressWarnings(HMmdl(tb_h, 2, NULL, list(method = "MLE", getSE = FALSE, mle_theta_low = lo,
                                               init_theta = as.numeric(u$theta))))
  expect_true(all(mu$P >= 0.2 - 1e-8))
})

test_that("an MLE fit that ends at the bound is recognized as such", {
  # The optimizer meets its limits only to a tolerance: entries it leaves a hair
  # above (or below) the bound are set exactly to it, the column still sums to 1.
  snap <- MSTest:::.mle_snap_P_bound
  P <- c(0.8 - 1.35e-9, 0.2 + 1.35e-9, 0.2 - 3e-9, 0.8 + 3e-9)       # vec(P), k = 2, bound 0.2
  out <- snap(P, 2, 0.2)
  expect_identical(out[c(2, 3)], c(0.2, 0.2))
  expect_identical(out[c(1, 4)], c(0.8, 0.8))
  expect_identical(snap(c(.7, .3, .4, .6), 2, 0.2), c(.7, .3, .4, .6))  # nothing near the bound: untouched
  P3 <- c(0.1 + 1e-8, 0.1 - 1e-8, 0.8, 0.3, 0.3, 0.4, 0.05, 0.25, 0.7)  # k = 3, bound 0.1
  o3 <- matrix(snap(P3, 3, 0.1), 3, 3)
  expect_identical(o3[1:2, 1], c(0.1, 0.1))
  expect_identical(o3[1, 3], 0.1)                           # an entry below the bound is raised to it
  expect_equal(colSums(o3), c(1, 1, 1), tolerance = 1e-15)
  expect_true(all(o3 >= 0.1))
  skip_on_cran()
  # a design in which the optimizer stops about 1e-9 above the bound: the entries
  # are flagged, and the other parameters keep their standard errors
  set.seed(31); y1 <- simuMSAR(list(n = 150, mu = c(-1, 1), sigma = c(1, 2), phi = 0.4, k = 2, P = tb_P))$y
  set.seed(32); Z <- matrix(rnorm(150), 150, 1); yx <- y1 + 0.5 * Z
  set.seed(1)
  m <- suppressWarnings(MSARXmdl(yx, 1, 2, Z, list(method = "MLE", use_diff_init = 2, transition_constraint = 0.2)))
  bind <- as.vector(m$P_constraint_binding)
  expect_true(any(bind))
  expect_identical(as.vector(m$P)[bind], rep(0.2, sum(bind)))
  expect_identical(m$se_status, "regular")
  expect_true(all(is.finite(m$theta_se[!m$se_fixed])))
})

test_that("test-level bounds reach the observed fits and every simulated fit", {
  skip_on_cran()
  # record the bound each estimation call receives, observed and simulated alike
  seen <- new.env(); seen$k <- integer(0); seen$b <- numeric(0)
  real_quiet <- MSTest:::.estimMdl_quiet
  local_mocked_bindings(.estimMdl_quiet = function(Y, p, q, k, Z = NULL, control = list()){
    b <- control[["transition_constraint"]]
    seen$k <- c(seen$k, k); seen$b <- c(seen$b, if (is.null(b)) NA_real_ else b)
    real_quiet(Y, p, q, k, Z, control)
  }, .package = "MSTest")
  r <- tb_warn(LMCLRTest(tb_h, p = 0, k0 = 2, k1 = 3,
                         control = list(N = 9, mc_seed = 4, transition_constraint_h0 = 0.05, transition_constraint_h1 = 0.02,
                                        mdl_h0_control = list(use_diff_init = 2, getSE = FALSE),
                                        mdl_h1_control = list(use_diff_init = 1, getSE = FALSE))))
  out <- r$val
  expect_identical(out$mdl_h0$transition_constraint, 0.05)
  expect_identical(out$mdl_h1$transition_constraint, 0.02)
  expect_true(all(out$mdl_h0$P >= 0.05) && all(out$mdl_h1$P >= 0.02))
  # every simulated null fit (k = 2) received 0.05 and every alternative fit (k = 3) received 0.02
  expect_true(sum(seen$k == 2) >= 9 && sum(seen$k == 3) >= 9)
  expect_true(all(seen$b[seen$k == 2] == 0.05))
  expect_true(all(seen$b[seen$k == 3] == 0.02))
  # a bound stated in a model control takes precedence over the test-level setting
  o2 <- suppressWarnings(LMCLRTest(tb_h, p = 0, k0 = 2, k1 = 3,
          control = list(N = 9, mc_seed = 4, transition_constraint_h0 = 0.05, transition_constraint_h1 = 0.02,
                         mdl_h0_control = list(use_diff_init = 2, getSE = FALSE, transition_constraint = 0.1),
                         mdl_h1_control = list(use_diff_init = 1, getSE = FALSE, em_transition_constraint = 0.03))))
  expect_identical(o2$mdl_h0$transition_constraint, 0.1)
  expect_identical(o2$mdl_h1$transition_constraint, 0.03)
  # wrong usage is reported by name
  expect_error(LMCLRTest(tb_h, p = 0, k0 = 2, k1 = 3, control = list(N = 9, transition_constraint_h1 = -0.01)),
               "transition_constraint_h1")
  expect_error(LMCLRTest(tb_h, p = 0, k0 = 2, k1 = 3, control = list(N = 9, transition_constraint_h1 = 0.4)),
               "LMCLRTest: 'transition_constraint_h1 = 0.4' cannot be met by a model with 3 regimes")
})

test_that("a one-regime null ignores its bound without warnings; the alternative is bounded", {
  skip_on_cran()
  set.seed(14)
  ya <- simuAR(list(n = 120, mu = 0, sigma = 1, phi = 0.6))$y
  r <- tb_warn(LMCLRTest(ya, p = 1, k0 = 1, k1 = 2,
                         control = list(N = 19, mc_seed = 3, transition_constraint_h0 = 0.05, transition_constraint_h1 = 0.05,
                                        mdl_h1_control = list(use_diff_init = 1, getSE = FALSE))))
  expect_false(any(grepl("unknown names", r$w)))
  expect_null(r$val$mdl_h0$transition_constraint)           # a linear model has no transition matrix
  expect_identical(r$val$mdl_h1$transition_constraint, 0.05)
  expect_true(all(r$val$mdl_h1$P >= 0.05))
  # with a one-regime null any feasible alternative bound keeps the models nested
  expect_false(any(grepl("observed LR statistic was negative", r$w)))
  expect_true(r$val$LRT_0 >= 0)
  # the same settings are accepted by the augmented tests
  a <- tb_warn(aURfixLMCTest(ya, p = 1, k0 = 1, k1 = 2,
                             control = list(N = 19, mc_seed = 3, transition_constraint_h1 = 0.05,
                                            mdl_h1_control = list(use_diff_init = 1, getSE = FALSE))))
  expect_false(any(grepl("unknown names", a$w)))
  expect_identical(a$val$mdl_h1$transition_constraint, 0.05)
  # a bound stated in the control of a one-regime null is accepted silently, on every simulated sample too
  l <- tb_warn(LMCLRTest(ya, p = 1, k0 = 1, k1 = 2,
                         control = list(N = 19, mc_seed = 3, mdl_h0_control = list(transition_constraint = 0.05),
                                        mdl_h1_control = list(use_diff_init = 1, getSE = FALSE))))
  expect_false(any(grepl("unknown names", l$w)))
})

test_that("the boundary test of the augmented family runs with a bounded null fit", {
  skip_on_cran()
  set.seed(41)
  yb <- as.matrix(simuMSAR(list(n = 150, k = 2, mu = c(0, 2), sigma = c(1, 2), phi = 0.3,
                                P = matrix(c(0.9, 0.1, 0, 1), 2, 2)), burnin = 0)$y)
  a <- suppressWarnings(aBfixLMCTest(yb, p = 1, k0 = 2, k1 = 3,
         control = list(N = 9, mc_seed = 5, transition_constraint_h0 = 0.05, transition_constraint_h1 = 0.02,
                        mdl_h0_control = list(use_diff_init = 2, getSE = FALSE),
                        mdl_h1_control = list(use_diff_init = 1, getSE = FALSE))))
  expect_identical(a$mdl_h0$transition_constraint, 0.05)
  expect_identical(a$mdl_h1$transition_constraint, 0.02)
  expect_true(all(a$mdl_h0$P >= 0.05))
  expect_true(a$pval > 0 && a$pval <= 1)
})

test_that("a bound on estimation does not limit the maximized Monte Carlo search set", {
  skip_on_cran()
  # the simulated p-value is replaced by a constant: only the construction of the search set is exercised
  local_mocked_bindings(MMCLRpval_fun = function(theta, mdl_h0, ...) 0.5,
                        MMCLRpval_fun_min = function(theta, mdl_h0, ...) -0.5, .package = "MSTest")
  ctl <- function(...) list(N = 9, mc_seed = 6, maxit = 3, silence = TRUE, eps = 0.3, CI_union = FALSE,
                            mdl_h0_control = list(use_diff_init = 2, getSE = TRUE, transition_constraint = 0.15),
                            mdl_h1_control = list(use_diff_init = 1, getSE = FALSE), ...)
  r <- tb_warn(MMCLRTest(tb_h, p = 0, k0 = 2, k1 = 3, control = ctl()))
  m <- r$val
  Pind <- which(m$mdl_h0$theta_P_ind == 1)
  expect_true(all(m$mdl_h0$P >= 0.15))                      # the fit is bounded
  expect_true(any(m$theta_low[Pind] < 0.15))                # the search set is not
  expect_equal(as.numeric(m$theta_low[Pind]), pmax(as.numeric(m$mdl_h0$theta[Pind]) - 0.3, 0))
  expect_equal(as.numeric(m$theta_upp[Pind]), pmin(as.numeric(m$mdl_h0$theta[Pind]) + 0.3, 1))
  expect_false(any(grepl("box_match_constraints", r$w)))    # and no warning says otherwise
  # the same holds with box_match_constraints = TRUE: that switch concerns the stationarity margin only
  on <- suppressWarnings(MMCLRTest(tb_h, p = 0, k0 = 2, k1 = 3, control = ctl(box_match_constraints = TRUE)))
  expect_equal(as.numeric(on$theta_low[Pind]), as.numeric(m$theta_low[Pind]))
  expect_equal(as.numeric(on$theta_upp[Pind]), as.numeric(m$theta_upp[Pind]))
  # the whole interval [0, 1] for the transition probabilities: a vector eps with 1 on those entries
  ev <- rep(0.1, length(m$mdl_h0$theta)); ev[Pind] <- 1
  full <- suppressWarnings(MMCLRTest(tb_h, p = 0, k0 = 2, k1 = 3, control = modifyList(ctl(), list(eps = ev))))
  expect_equal(as.numeric(full$theta_low[Pind]), rep(0, 4))
  expect_equal(as.numeric(full$theta_upp[Pind]), rep(1, 4))
  # the boundary procedures run with a bounded null fit
  bnd <- suppressWarnings(MMCLRTest(tb_h, p = 0, k0 = 2, k1 = 3, control = modifyList(ctl(), list(burnin = 0, box_boundary = "union"))))
  expect_true(all(bnd$mdl_h0$P >= 0.15))
  expect_true(max(bnd$theta_upp[Pind]) == 1)
})

test_that("the stationarity margin limits the search set only when box_match_constraints is set", {
  skip_on_cran()
  local_mocked_bindings(MMCLRpval_fun = function(theta, mdl_h0, ...) 0.5,
                        MMCLRpval_fun_min = function(theta, mdl_h0, ...) -0.5, .package = "MSTest")
  set.seed(15)
  ya <- simuAR(list(n = 120, mu = 0, sigma = 1, phi = 0.9))$y
  ctl <- function(...) list(N = 9, mc_seed = 7, maxit = 3, silence = TRUE, eps = 0.3, CI_union = FALSE,
                            mdl_h0_control = list(stationarity_constraint = 0.2, getSE = TRUE),
                            mdl_h1_control = list(use_diff_init = 1, getSE = FALSE), ...)
  off <- tb_warn(MMCLRTest(ya, p = 1, k0 = 1, k1 = 2, control = ctl()))
  on  <- tb_warn(MMCLRTest(ya, p = 1, k0 = 1, k1 = 2, control = ctl(box_match_constraints = TRUE)))
  expect_true(abs(off$val$mdl_h0$theta[2]) <= 0.8 + 1e-8)   # the fit obeys the margin either way
  expect_true(off$val$theta_upp[2] > 0.8)                   # default: the search set is not cut at the margin
  expect_equal(as.numeric(on$val$theta_upp[2]), 0.8)        # switch on: it is
  expect_false(any(grepl("box_match_constraints", off$w)))
})

test_that("the null's variance floor carries over to an alternative that states none", {
  h <- MSTest:::.inherit_variance_floor
  expect_identical(h(list(), list(em_variance_constraint = 0.05), 1), list())                 # one-regime null: nothing
  expect_identical(h(list(em_variance_constraint = 0.02), list(em_variance_constraint = 0.05), 2),
                   list(em_variance_constraint = 0.02))                                       # stated: respected
  expect_identical(h(list(), list(), 2), list())                                              # null silent: nothing
  expect_warning(v <- h(list(), list(em_variance_constraint = 0.05), 2), "applied to the alternative")
  expect_identical(v, list(em_variance_constraint = 0.05))
  expect_silent(v1 <- h(list(), list(em_variance_constraint = 0.01), 2))                      # equals the default: no warning
  expect_identical(v1, list(em_variance_constraint = 0.01))
  expect_warning(v2 <- h(list(), list(mle_variance_constraint = 0.05), 2), "mle_variance_constraint = 0.05")
  expect_identical(v2, list(mle_variance_constraint = 0.05))                                  # the MLE floor as well
  skip_on_cran()
  r <- tb_warn(LMCLRTest(tb_h, p = 0, k0 = 2, k1 = 3,
                         control = list(N = 9, mc_seed = 4,
                                        mdl_h0_control = list(use_diff_init = 2, getSE = FALSE, em_variance_constraint = 0.05),
                                        mdl_h1_control = list(use_diff_init = 1, getSE = FALSE))))
  expect_true(any(grepl("em_variance_constraint = 0.05", r$w)))
  expect_identical(r$val$mdl_h1$em_variance_constraint, 0.05)
})
