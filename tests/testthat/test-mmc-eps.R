# The 'eps' setting of MMC_bounds(): a single number (used for every parameter)
# or a vector with one entry per parameter, so the half-width of the search
# interval can differ by parameter. Most of what is tested is validation: a
# length other than 1 or length(theta_0) is an error, because a length that
# divides length(theta_0) evenly would otherwise be recycled without a warning.

.eps_mdl <- function(k0 = 2L, other_len = 3, seed = 1){
  set.seed(seed)
  theta <- c(round(stats::runif(other_len), 3), 0.9, 0.1, 0.1, 0.9)
  names(theta) <- c(paste0("x_", seq_len(other_len)), "P_11", "P_21", "P_12", "P_22")
  list(theta = theta, k = k0, p = 0L,
       theta_var_ind = c(rep(0, other_len), 0, 0, 0, 0),
       theta_P_ind   = c(rep(0, other_len), 1, 1, 1, 1),
       theta_se = NULL)
}
.eps_con <- function(eps){
  list(eps = eps, CI_union = FALSE, variance_constraint = 0.01, P_low = 0, P_upp = 1,
      phi_low = NULL, phi_upp = NULL)
}

test_that("a scalar eps reproduces the documented default behaviour, unchanged", {
  mdl <- .eps_mdl()
  out <- MMC_bounds(mdl, .eps_con(0.1))
  expect_equal(out$theta_low, as.numeric(mdl$theta) - 0.1)
  expect_equal(out$theta_upp, as.numeric(mdl$theta) + 0.1)
})

test_that("a vector eps produces hand-computed per-coordinate bounds", {
  mdl <- .eps_mdl()
  # Small enough on the P block (theta = ...,0.9,0.1,0.1,0.9) that the limits
  # P_low/P_upp = [0,1] never act; they are tested separately below.
  ev <- c(0.05, 0.2, 0.01, 0.03, 0.03, 0.03, 0.03)
  out <- MMC_bounds(mdl, .eps_con(ev))
  expect_equal(out$theta_low, as.numeric(mdl$theta) - ev)
  expect_equal(out$theta_upp, as.numeric(mdl$theta) + ev)
})

test_that("a vector of identical values equals the scalar case bitwise", {
  mdl <- .eps_mdl()
  out_scalar <- MMC_bounds(mdl, .eps_con(0.15))
  out_vector <- MMC_bounds(mdl, .eps_con(rep(0.15, length(mdl$theta))))
  expect_identical(out_scalar, out_vector)
})

test_that("eps of the wrong length errors, naming both lengths -- including lengths that merely divide length(theta_0)", {
  mdl <- .eps_mdl()   # length(theta) == 7
  expect_error(MMC_bounds(mdl, .eps_con(c(0.1, 0.2))), "length 1 or length\\(theta_0\\) = 7")
  # length 7 %% length 1 == 0 for any length, but note the DIVISOR case specifically:
  # length(theta) = 7 is prime here, so pick a model where a divisor actually exists.
  mdl9 <- .eps_mdl(other_len = 5)   # length(theta) == 9
  expect_error(MMC_bounds(mdl9, .eps_con(rep(0.1, 3))), "length 1 or length\\(theta_0\\) = 9")
})

test_that("non-finite or negative eps entries are rejected, not silently accepted", {
  mdl <- .eps_mdl()
  expect_error(MMC_bounds(mdl, .eps_con(NA_real_)), "finite")
  expect_error(MMC_bounds(mdl, .eps_con(Inf)), "finite")
  expect_error(MMC_bounds(mdl, .eps_con(-0.1)), "non-negative")
  ev <- rep(0.1, length(mdl$theta)); ev[3] <- -0.1
  expect_error(MMC_bounds(mdl, .eps_con(ev)), "non-negative")
  ev2 <- rep(0.1, length(mdl$theta)); ev2[3] <- NA_real_
  expect_error(MMC_bounds(mdl, .eps_con(ev2)), "finite")
})

test_that("eps = 0 is valid: a zero-width box with no optimizer specified, nudged for GenSA", {
  mdl <- .eps_mdl()
  # No 'type' in .eps_con(): eps = 0 gives a genuinely zero-width box, no error.
  out <- expect_silent(MMC_bounds(mdl, .eps_con(0)))
  expect_equal(out$theta_low, as.numeric(mdl$theta))
  expect_equal(out$theta_upp, as.numeric(mdl$theta))
  # A single zero entry in a vector behaves the same way, coordinate-wise.
  ev <- rep(0.1, length(mdl$theta)); ev[3] <- 0
  out2 <- expect_silent(MMC_bounds(mdl, .eps_con(ev)))
  expect_equal(out2$theta_low[3], as.numeric(mdl$theta)[3])
  expect_equal(out2$theta_upp[3], as.numeric(mdl$theta)[3])
  # type = "GenSA": a zero entry is nudged to 1e-8 (GenSA errors on a genuinely
  # zero-width bound; pso/GA do not, so they are left alone).
  con_gensa <- utils::modifyList(.eps_con(0), list(type = "GenSA"))
  out3 <- expect_silent(MMC_bounds(mdl, con_gensa))
  expect_equal(out3$theta_upp - out3$theta_low, rep(2e-8, length(mdl$theta)))
  con_pso <- utils::modifyList(.eps_con(0), list(type = "pso"))
  out4 <- expect_silent(MMC_bounds(mdl, con_pso))
  expect_equal(out4$theta_low, as.numeric(mdl$theta))   # pso: not nudged, stays zero-width
})

test_that("a vector eps composes correctly with the P clamp", {
  # P_low/P_upp are GLOBAL: they apply to every P entry, not just the one under
  # test. Since MMC_bounds also requires theta_0 to stay inside its own box (this
  # session's earlier pre-flight check), a P_low above any entry's own fitted value
  # would exclude that entry structurally, regardless of eps -- so this necessarily
  # targets an entry with a small fitted value (P_21 = 0.1) and a small P_low that
  # stays below every entry's fitted value (0.1 and 0.9), isolating eps's own
  # per-coordinate effect from that separate, expected constraint.
  mdl <- .eps_mdl()
  ev <- rep(0.2, length(mdl$theta)); ev[5] <- 0.05   # P_21's own eps: tight
  out <- MMC_bounds(mdl, utils::modifyList(.eps_con(ev), list(P_low = 0.08)))
  # P_21 = 0.1, eps = 0.05 gives [0.05, 0.15]; P_low = 0.08 raises only the lower end.
  P_21_pos <- which(names(mdl$theta) == "P_21")
  expect_equal(out$theta_low[P_21_pos], 0.08)
  expect_equal(out$theta_upp[P_21_pos], 0.1 + 0.05)
})

test_that("a vector eps composes correctly with the variance guard", {
  mdl <- .eps_mdl()
  mdl$theta["x_1"] <- 0.05
  names(mdl$theta_var_ind) <- names(mdl$theta)
  mdl$theta_var_ind[1] <- 1   # treat x_1 as a variance coordinate for this test
  ev <- rep(0.2, length(mdl$theta))
  ev[1] <- 0.2   # eps alone would take the lower bound to 0.05 - 0.2 = -0.15 (<=0)
  out <- MMC_bounds(mdl, .eps_con(ev))
  expect_equal(out$theta_low[1], 0.05 * 0.01)   # variance_constraint override, not eps
})

test_that("a vector eps composes correctly with the CI union and a per-coordinate NA SE", {
  mdl <- .eps_mdl()
  se <- rep(0.05, length(mdl$theta)); se[2] <- NA_real_   # one non-finite SE
  mdl$theta_se <- se
  ev <- rep(0.1, length(mdl$theta))
  con <- .eps_con(ev); con$CI_union <- TRUE
  out <- MMC_bounds(mdl, con)
  th <- as.numeric(mdl$theta)
  # coordinate 1: eps=0.1 vs 2*se=0.1 -- tied, union has no effect either way
  expect_equal(out$theta_low[1], th[1] - 0.1)
  # coordinate 2: NA SE contributes nothing (treated as 0), eps alone applies
  expect_equal(out$theta_low[2], th[2] - 0.1)
  expect_equal(out$theta_upp[2], th[2] + 0.1)
})

test_that("a non-finite phi_low/phi_upp/P_low/P_upp/variance_constraint errors by name, not with an opaque crash", {
  mdl <- .eps_mdl()
  expect_error(MMC_bounds(mdl, utils::modifyList(.eps_con(0.1), list(phi_low = NA_real_))),
               "'phi_low' must be finite")
  expect_error(MMC_bounds(mdl, utils::modifyList(.eps_con(0.1), list(phi_upp = NA_real_))),
               "'phi_upp' must be finite")
  expect_error(MMC_bounds(mdl, utils::modifyList(.eps_con(0.1), list(P_low = NA_real_))),
               "'P_low' must be finite")
  expect_error(MMC_bounds(mdl, utils::modifyList(.eps_con(0.1), list(P_upp = NA_real_))),
               "'P_upp' must be finite")
  expect_error(MMC_bounds(mdl, utils::modifyList(.eps_con(0.1), list(variance_constraint = NA_real_))),
               "'variance_constraint' must be finite")
  expect_error(MMC_bounds(mdl, utils::modifyList(.eps_con(0.1), list(variance_constraint = NULL))),
               "'variance_constraint' must not be NULL")
  # the phi_low/phi_upp checks above fire despite .eps_mdl() having p = 0L, where
  # phi_low/phi_upp would never otherwise be read downstream in this call -- proof
  # the validation is unconditional, not gated behind mdl_h0$p > 0
  expect_true(mdl$p == 0L)
})

test_that("phi_low/phi_upp/P_low/P_upp stay optional: NULL is not an error", {
  mdl <- .eps_mdl()
  out <- expect_silent(MMC_bounds(mdl, .eps_con(0.1)))
  expect_true(all(is.finite(out$theta_low)))
})

test_that("a non-finite theta_0 (a pathological upstream fit) errors informatively instead of crashing on if(NA)", {
  mdl <- .eps_mdl()
  mdl$theta["x_1"] <- NaN
  expect_error(MMC_bounds(mdl, .eps_con(0.1)),
               "MMC_bounds: the search box is non-finite for x_1")
})

test_that("MMCLRTest itself rejects a bad eps before any simulation or search", {
  skip_on_cran()
  set.seed(4141)
  y <- matrix(rnorm(150), 150, 1)
  expect_error(
    MMCLRTest(y, p = 1, k0 = 1, k1 = 2, control = list(N = 9, mc_seed = 4141, eps = c(0.1, 0.2))),
    "length 1 or length\\(theta_0\\)")
  expect_error(
    MMCLRTest(y, p = 1, k0 = 1, k1 = 2, control = list(N = 9, mc_seed = 4141, eps = -0.1)),
    "non-negative")
})

test_that("phi_low and phi_upp: one number applies to every coefficient, a vector to each", {
  set.seed(31)
  y <- as.matrix(stats::arima.sim(list(ar = c(0.4, 0.2)), 200))
  fit <- ARmdl(y, p = 2)
  est <- as.numeric(fit$theta); ph <- which(fit$theta_phi_ind == 1)
  con <- utils::modifyList(.eps_con(0.6), list(type = "pso"))
  free <- MMC_bounds(fit, con)
  one <- MMC_bounds(fit, utils::modifyList(con, list(phi_low = -0.1, phi_upp = 0.8)))
  expect_equal(one$theta_low[ph], pmax(est[ph] - 0.6, -0.1))
  expect_equal(one$theta_upp[ph], pmin(est[ph] + 0.6, 0.8))
  expect_identical(one$theta_low[-ph], free$theta_low[-ph])          # other parameters untouched
  expect_identical(one$theta_upp[-ph], free$theta_upp[-ph])
  expect_identical(one, MMC_bounds(fit, utils::modifyList(con, list(phi_low = c(-0.1, -0.1), phi_upp = c(0.8, 0.8)))))
  each <- MMC_bounds(fit, utils::modifyList(con, list(phi_low = c(0, -0.3), phi_upp = c(0.9, 0.7))))
  expect_equal(each$theta_low[ph], pmax(est[ph] - 0.6, c(0, -0.3)))
  expect_equal(each$theta_upp[ph], pmin(est[ph] + 0.6, c(0.9, 0.7)))
  expect_error(MMC_bounds(fit, utils::modifyList(con, list(phi_upp = c(0.9, 0.9, 0.9)))),
               "'phi_upp' must be one number or have one entry per autoregressive coefficient \\(2\\)")
  expect_error(MMC_bounds(fit, utils::modifyList(con, list(phi_low = rep(-0.9, 4)))), "'phi_low' must be one number")
})
