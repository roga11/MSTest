# Standard errors: the inversion rule, parameters held at a bound, and the
# output of MMCLRTest at the reported parameter value.

test_that("a singular information matrix is classified flat and returns at once", {
  ii <- MSTest:::.info_inverse
  setTimeLimit(elapsed = 30, transient = TRUE)
  on.exit(setTimeLimit(elapsed = Inf))
  expect_identical(ii(matrix(1, 2, 2))$status, "flat")
  set.seed(101)
  for (m in c(3, 5)){
    for (r in 1:50){
      E <- matrix(rnorm(m * m, sd = 1e-8), m); E <- (E + t(E)) / 2
      A <- rbind(cbind(matrix(1, m, m) + E, 0), c(rep(0, m), 4))
      inv <- ii(A)
      expect_identical(inv$status, "flat")
      id <- vapply(seq_len(m + 1), function(i) MSTest:::.info_identified(inv, diag(m + 1)[i, ]), TRUE)
      expect_identical(id, c(rep(FALSE, m), TRUE))
      expect_equal(inv$V[m + 1, m + 1], 0.25, tolerance = 1e-6)
    }
  }
})

test_that("flat directions: only the parameters involved lose their variance", {
  ii <- MSTest:::.info_inverse; id <- MSTest:::.info_identified
  # a row and column of zeros
  A <- matrix(c(2, 0, 1,  0, 0, 0,  1, 0, 3), 3)
  inv <- ii(A)
  expect_identical(inv$status, "flat")
  expect_identical(vapply(1:3, function(i) id(inv, diag(3)[i, ]), TRUE), c(TRUE, FALSE, TRUE))
  expect_equal(inv$V[c(1, 3), c(1, 3)], solve(A[-2, -2]))
  # information on (a + b, c): a and b are not identified, their sum is
  A <- matrix(c(4, 4, 0,  4, 4, 0,  0, 0, 1), 3)
  inv <- ii(A)
  expect_false(id(inv, c(1, 0, 0)))
  expect_false(id(inv, c(0, 1, 0)))
  expect_true(id(inv, c(-1, -1, 0)))
  cc <- c(-1, -1, 0)
  expect_equal(drop(t(cc) %*% inv$V %*% cc), 0.25)
})

test_that("a point that is not a maximum gets no variance, whatever the scaling", {
  ii <- MSTest:::.info_inverse
  expect_identical(ii(matrix(c(0, 1, 1, 1), 2))$status, "not_maximum")
  A <- matrix(c(1, .3, .3,  .3, 1, 1.2,  .3, 1.2, 1), 3)
  inv <- ii(A)
  expect_identical(inv$status, "not_maximum")
  expect_true(all(is.na(inv$V)))
  S <- diag(c(1e6, 1, 1e-3))
  expect_identical(ii(S %*% A %*% S)$status, "not_maximum")
  # a regular matrix is inverted by solve(), unchanged
  B <- matrix(c(2, .5, .5, 3), 2)
  expect_identical(ii(B)$V, solve(B))
  expect_identical(ii(S[1:2, 1:2] %*% B %*% S[1:2, 1:2])$status, "regular")
})

test_that("classification of a numerical Hessian does not depend on the units", {
  f <- function(x) -0.5 * (3 * (x[1] + x[2] - 1)^2 + 5 * (x[3] - 2)^2 + 0.7 * (x[1] + x[2]) * x[3])
  H <- numDeriv::hessian(f, c(.3, .7, 2))
  S <- diag(c(1e6, 1, 1e-3))
  for (A in list(-H, -(S %*% H %*% S))){
    inv <- MSTest:::.info_inverse(A)
    expect_identical(inv$status, "flat")
    expect_identical(vapply(1:3, function(i) MSTest:::.info_identified(inv, diag(3)[i, ]), TRUE),
                     c(FALSE, FALSE, TRUE))
  }
})

test_that("the finite-difference step keeps a transition probability inside (0, 1)", {
  m <- structure(list(theta = c(rep(0, 4), .9949, .0051, .02, .98), k = 2, n = 300), class = "MSARmdl")
  st <- MSTest:::.se_steps_full(m)
  x <- m$theta[5:8]; h <- abs(st$d[5:8] * x) + st$eps[5:8] * (abs(x) < MSTest:::.se_zero_tol())
  expect_true(all(x + h < 1) && all(x - h > 0))
  expect_identical(st$d[7:8], c(0.01, 0.01))
  expect_identical(st$d[1:4], rep(0.1, 4))
  # an entry below numDeriv's zero tolerance gets an absolute step smaller than itself
  m2 <- structure(list(theta = c(rep(0, 4), 1 - 1e-5, 1e-5, .5, .5), k = 2, n = 1e6), class = "MSARmdl")
  st2 <- MSTest:::.se_steps_full(m2)
  expect_identical(st2$d[6], 0)
  expect_true(st2$eps[6] < 1e-5)
})

test_that("transition entries within 1/n of a bound are fixed, and so is a column left with one entry", {
  fake <- function(P, n = 200){
    k <- nrow(P)
    structure(list(theta = c(rep(0, 4), as.vector(P)), k = k, n = n,
                   theta_P_ind = c(rep(0, 4), rep(1, k * k))), class = "MSARmdl")
  }
  fs <- function(P, ...) matrix(MSTest:::.se_fixed_set(fake(P, ...))[5:(4 + length(P))], nrow(P))
  # 1/n = 0.005: 0.004 is fixed, 0.006 is not
  expect_identical(fs(matrix(c(.9, .1, .004, .996), 2)), matrix(c(FALSE, FALSE, TRUE, TRUE), 2))
  expect_identical(fs(matrix(c(.9, .1, .006, .994), 2)), matrix(FALSE, 2, 2))
  expect_identical(fs(matrix(c(.9, .1, .006, .994), 2), n = 100), matrix(c(FALSE, FALSE, TRUE, TRUE), 2))
  # k = 3: two entries at the bound leave one entry, which the column sum determines
  P3 <- matrix(c(.6, .3, .1,  .004, .004, .992,  .2, .3, .5), 3)
  expect_identical(fs(P3)[, 2], c(TRUE, TRUE, TRUE))
  expect_identical(fs(P3)[, c(1, 3)], matrix(FALSE, 3, 2))
  # with one entry fixed, the free map does not depend on which entry is taken as dependent
  P3b <- matrix(c(.6, .3, .1,  .004, .396, .6,  .2, .3, .5), 3)
  m <- fake(P3b); fx <- MSTest:::.se_fixed_set(m)
  map <- MSTest:::.se_free_map(m, fx)
  expect_equal(as.numeric(map$J %*% map$x0 + map$b), m$theta)
  expect_identical(ncol(map$J), 4L + 5L)
  expect_true(all(map$J[fx, ] == 0))
})

test_that("with nothing at a bound the free map is the standard one", {
  m <- structure(list(theta = c(rep(0, 4), .9, .1, .2, .8), k = 2, n = 200), class = "MSARmdl")
  fx <- MSTest:::.se_fixed_set(m)
  expect_false(any(fx))
  expect_identical(MSTest:::.se_free_map(m, fx)$J, MSTest:::.reduced_P_setup(2, 8)$J)
})

test_that("a parameter at a bound is held fixed and the others get the restricted-model standard errors", {
  skip_on_cran()
  set.seed(7)
  y <- simuMSAR(list(n = 200, mu = c(-1, 1), sigma = c(1, 1), phi = 0.5, k = 2,
                     P = matrix(c(.9, .1, .1, .9), 2)))$y
  mdl <- suppressWarnings(MSARmdl(y, 1, 2, list(use_diff_init = 10)))
  fx <- mdl$se_fixed
  expect_true(any(fx))
  expect_identical(mdl$se_status, "regular")
  expect_true(all(is.na(mdl$theta_se[fx])))
  expect_true(all(is.finite(mdl$theta_se[!fx])))
  expect_null(mdl$louis_used)
  expect_false(mdl$nearPD_used)
  # independent computation: Hessian of the log-likelihood in the parameters
  # that are not fixed, moving along the column-sum constraint
  th <- as.numeric(mdl$theta); free <- which(!fx)
  Pcols <- split(5 + seq_len(4), rep(1:2, each = 2))
  dep <- unlist(lapply(Pcols, function(cl){ nf <- cl[!fx[cl]]; if (length(nf)) nf[length(nf)] else NULL }))
  xi <- setdiff(free, dep)
  fn <- function(x){ t2 <- th; t2[xi] <- x
    for (cl in Pcols){ nf <- cl[!fx[cl]]; if (length(nf)) t2[nf[length(nf)]] <- 1 - sum(t2[setdiff(cl, nf[length(nf)])]) }
    logLike_MSARmdl(t2, mdl, 2) }
  d <- rep(0.1, length(xi)); d[xi > 5] <- 0.005
  V <- solve(-numDeriv::hessian(fn, th[xi], method.args = list(d = d)))
  expect_equal(as.numeric(mdl$theta_se[xi]), sqrt(diag(V)), tolerance = 1e-3)
})

test_that("the complete-data standard errors are computed only on request", {
  skip_on_cran()
  set.seed(2)
  y <- simuMSAR(list(n = 300, mu = c(-2, 2), sigma = c(1, 1), phi = 0.3, k = 2,
                     P = matrix(c(.9, .1, .1, .9), 2)))$y
  m_h <- suppressWarnings(MSARmdl(y, 1, 2, list(use_diff_init = 5)))
  m_l <- suppressWarnings(MSARmdl(y, 1, 2, list(use_diff_init = 5, se_method = "louis", init_theta = m_h$theta)))
  expect_null(m_h$louis_used)
  expect_true(m_l$louis_used)
  ok <- is.finite(m_h$theta_se) & is.finite(m_l$theta_se)
  expect_true(any(ok))
  # usually smaller (in theory never larger); checked on the typical parameter
  expect_true(stats::median(m_l$theta_se[ok] / m_h$theta_se[ok]) <= 1)
})

test_that("an absorbing column does not hang the standard errors", {
  skip_on_cran()
  set.seed(11)
  y <- simuMSAR(list(n = 200, mu = c(-1, 1), sigma = c(1, 1), phi = 0.5, k = 2,
                     P = matrix(c(.9, .1, .1, .9), 2)))$y
  mdl <- suppressWarnings(MSARmdl(y, 1, 2, list(use_diff_init = 3, getSE = FALSE)))
  th <- mdl$theta; th[8:9] <- c(0, 1)
  edited <- mdledit(mdl, th, 1, 1, 2, FALSE)
  setTimeLimit(elapsed = 60, transient = TRUE)
  on.exit(setTimeLimit(elapsed = Inf))
  out <- suppressWarnings(thetaSE(edited))
  expect_true(all(out$se_fixed[8:9]))
  expect_true(all(is.na(out$theta_se[8:9])))
  # no automatic switch to the complete-data standard errors
  expect_null(out$louis_used)
  expect_false(out$nearPD_used)
})

test_that("MMCLRTest returns the reported parameter value as a plain list", {
  skip_on_cran()
  set.seed(5)
  y <- simuAR(list(n = 120, mu = 0, sigma = 1, phi = 0.4))$y
  out <- suppressWarnings(MMCLRTest(y, p = 1, k0 = 1, k1 = 2,
            control = list(N = 19, maxit = 5, mc_seed = 99, type = "GenSA", silence = TRUE,
                           mdl_h0_control = list(const = TRUE, getSE = TRUE),
                           mdl_h1_control = list(msmu = TRUE, msvar = TRUE, getSE = TRUE, use_diff_init = 2))))
  expect_identical(class(out$mdl_h0_mmc), "list")
  expect_identical(names(out$mdl_h0_mmc), c("theta", "logLike", "note"))
  expect_identical(out$mdl_h0_mmc$theta, out$theta_h0)
  expect_true(is.finite(out$mdl_h0_mmc$logLike))
  expect_true(out$mdl_h0_mmc$logLike <= out$mdl_h0$logLike + 1e-8)
})

test_that("relabeling regimes carries the standard-error fields along", {
  skip_on_cran()
  set.seed(7)
  y <- simuMSAR(list(n = 200, mu = c(-1, 1), sigma = c(1, 1), phi = 0.5, k = 2,
                     P = matrix(c(.9, .1, .1, .9), 2)))$y
  mdl <- suppressWarnings(MSARmdl(y, 1, 2, list(use_diff_init = 10)))
  cc  <- canonicalize_regimes(mdl)
  expect_identical(sum(cc$se_fixed), sum(mdl$se_fixed))
  expect_true(all(is.na(cc$theta_se[cc$se_fixed])))
  fresh <- suppressWarnings(thetaSE(cc))
  expect_equal(sort(as.numeric(cc$theta_se)), sort(as.numeric(fresh$theta_se)), tolerance = 1e-4)
})

test_that("the package does not import pracma", {
  imp <- utils::packageDescription("MSTest")$Imports
  expect_false(grepl("pracma", imp))
})

test_that("the finite-difference step keeps a covariance matrix positive definite", {
  q <- 2L
  fake <- function(S) structure(list(theta = c(0, 0, covar_vech(S)), q = q,
                                     theta_sig_ind = c(0, 0, 1, 1, 1)), class = "Nmdl")
  zt <- MSTest:::.se_zero_tol()
  all_pd <- function(S, d, eps){
    x <- covar_vech(S); h <- abs(d * x) + eps * (abs(x) < zt)
    for (i in 1:3) for (j in i:3){ e <- rep(0, 3); e[i] <- h[i]; if (j != i) e[j] <- e[j] + h[j]
      for (s in c(-1, 1)) if (min(eigen(covar_unvech(x + s * e, q), only.values = TRUE)$values) <= 0) return(FALSE) }
    TRUE
  }
  # a well-conditioned matrix keeps the default step (results unchanged)
  S1 <- matrix(c(1, .3, .3, 2), 2)
  st <- MSTest:::.se_cov_steps(fake(S1), 1:5, rep(0.1, 5), rep(1e-4, 5))
  expect_identical(st$d, rep(0.1, 5)); expect_identical(st$eps, rep(1e-4, 5))
  expect_identical(MSTest:::.se_linear_margs(fake(S1)), list())
  # a nearly singular one: only the covariance steps change, and all evaluations stay positive definite
  S2 <- matrix(c(2.577376, 1.640278, 1.640278, 1.098487), 2)
  expect_false(all_pd(S2, rep(0.1, 3), rep(1e-4, 3)))
  st <- MSTest:::.se_cov_steps(fake(S2), 1:5, rep(0.1, 5), rep(1e-4, 5))
  expect_identical(st$d[1:2], c(0.1, 0.1))
  expect_true(all(st$d[3:5] < 0.1))
  expect_true(all_pd(S2, st$d[3:5], st$eps[3:5]))
  # covariance entries below numDeriv's zero tolerance: the absolute step is reduced too
  S3 <- 1e-6 * diag(2)
  expect_false(all_pd(S3, rep(0.1, 3), rep(1e-4, 3)))
  st <- MSTest:::.se_cov_steps(fake(S3), 1:5, rep(0.1, 5), rep(1e-4, 5))
  expect_true(all_pd(S3, st$d[3:5], st$eps[3:5]))
})

test_that("standard errors do not depend on the units of the data when covariances are small", {
  set.seed(31)
  e <- matrix(rnorm(400), 200) %*% chol(matrix(c(1, .1, .1, 1), 2))
  m1 <- suppressWarnings(Nmdl(0.01 * e))
  m2 <- suppressWarnings(Nmdl(e))
  expect_identical(m1$se_status, "regular")
  expect_true(all(is.finite(m1$theta_se)))
  scale <- c(0.01, 0.01, 1e-4, 1e-4, 1e-4)
  expect_equal(as.numeric(m1$theta_se), as.numeric(m2$theta_se) * scale, tolerance = 1e-4)
})

# Standard errors computed independently: Hessian of the log-likelihood in the
# parameters that are not held fixed, with the last such entry of each
# transition column determined by the column sum, small steps inside the bounds.
.indep_se <- function(mdl, llf){
  th <- as.numeric(mdl$theta); fx <- mdl$se_fixed; npar <- length(th)
  k <- if (is.null(mdl$k)) 1L else mdl$k
  Pcols <- if (k > 1L) split((npar - k * k + 1L):npar, rep(seq_len(k), each = k)) else list()
  dep <- unlist(lapply(Pcols, function(cl){ nf <- cl[!fx[cl]]; if (length(nf) >= 2L) nf[which.max(th[nf])] else NULL }))
  xi <- setdiff(which(!fx), dep)
  fn <- function(x){ t2 <- th; t2[xi] <- x
    for (cl in Pcols){ nf <- cl[!fx[cl]]; if (length(nf) >= 2L){ dd <- nf[which.max(th[nf])]; t2[dd] <- 1 - sum(t2[setdiff(cl, dd)]) } }
    llf(t2) }
  d <- rep(0.02, length(xi)); isP <- xi %in% unlist(Pcols)
  d[isP] <- pmin(0.005, 0.2 * pmin(th[xi[isP]], 1 - th[xi[isP]]) / th[xi[isP]])
  V <- solve(-numDeriv::hessian(fn, th[xi], method.args = list(d = d)))
  out <- rep(NA_real_, npar); out[xi] <- sqrt(diag(V)); out
}

test_that("a variance at the floor is held fixed and the others match the restricted Hessian", {
  skip_on_cran()
  set.seed(5011)
  y <- simuAR(list(n = 200, p = 1, q = 1, mu = 1, sigma = 1, phi = 0.9, burnin = 100))$y
  set.seed(6011)
  m <- suppressWarnings(MSARmdl(y, p = 1, k = 2, control = list(use_diff_init = 20, maxit = 500)))
  expect_true(any(m$sigma_floor_binding))
  sig <- which(as.logical(m$theta_sig_ind))
  expect_true(all(m$se_fixed[sig[m$sigma_floor_binding]]))
  expect_identical(m$se_status, "regular")
  ref <- .indep_se(m, function(t) logLike_MSARmdl(t, m, 2))
  ok <- !m$se_fixed & is.finite(ref)
  expect_equal(as.numeric(m$theta_se[ok]), ref[ok], tolerance = 1e-3)
})

test_that("autoregressive coefficients at the stationarity margin are held fixed", {
  set.seed(80)
  m <- suppressWarnings(ARmdl(as.matrix(cumsum(rnorm(200))), 1, list(stationarity_constraint = 0.2)))
  expect_true(isTRUE(m$phi_constraint_binding))
  expect_identical(m$se_fixed, c(FALSE, TRUE, FALSE))
  ref <- .indep_se(m, function(t) logLike_ARmdl(t, m))
  expect_equal(as.numeric(m$theta_se[c(1, 3)]), ref[c(1, 3)], tolerance = 1e-3)
})

test_that("transition probabilities at a user bound are held fixed", {
  skip_on_cran()
  set.seed(10)   # a sample in which the bound binds
  y <- simuMSAR(list(n = 200, mu = c(-1, 1), sigma = c(1, 1), phi = 0.5, k = 2,
                     P = matrix(c(.97, .03, .03, .97), 2)))$y
  set.seed(19)
  m <- suppressWarnings(MSARmdl(y, 1, 2, list(use_diff_init = 5, em_transition_constraint = 0.05)))
  expect_true(any(m$P_constraint_binding))
  Pind <- which(as.logical(m$theta_P_ind))
  expect_true(all(m$se_fixed[Pind[as.vector(m$P_constraint_binding)]]))
  expect_true(all(is.na(m$theta_se[m$se_fixed])))
  expect_true(all(is.finite(m$theta_se[!m$se_fixed])))
})

test_that("an entry exactly at 0 is not differentiated across the bound", {
  skip_on_cran()
  set.seed(3)
  P3 <- matrix(c(.8, .1, .1, .1, .8, .1, .1, .1, .8), 3)
  y <- simuMSAR(list(n = 300, mu = c(-2, 0, 2), sigma = c(1, 1, 1), phi = 0.3, k = 3, P = P3))$y
  m <- suppressWarnings(MSARmdl(y, 1, 3, list(use_diff_init = 3, getSE = FALSE)))
  th <- m$theta; Pind <- which(as.logical(m$theta_P_ind))
  # the entry the fit puts closest to 0 is set exactly to 0 (its mass moved to
  # the largest entry of its column); the other two entries of that column stay free
  z <- which.min(th[Pind]); col <- ((z - 1) %/% 3) * 3 + 1:3
  big <- col[which.max(th[Pind[col]])]
  expect_true(th[Pind[z]] < 1e-3)
  th[Pind[big]] <- th[Pind[big]] + th[Pind[z]]; th[Pind[z]] <- 0
  e <- suppressWarnings(thetaSE(mdledit(m, th, 1, 1, 3, FALSE)))
  expect_true(e$se_fixed[Pind[z]])
  expect_false(any(e$se_fixed[Pind[setdiff(col, z)]]))
  expect_identical(e$se_status, "regular")
  mm <- mdledit(m, th, 1, 1, 3, FALSE)
  ref <- .indep_se(e, function(t) logLike_MSARmdl(t, mm, 3))
  ok <- !e$se_fixed & is.finite(ref)
  expect_equal(as.numeric(e$theta_se[ok]), ref[ok], tolerance = 2e-3)
})

test_that("bound flags are judged at the current parameter values", {
  skip_on_cran()
  set.seed(5011)
  y <- simuAR(list(n = 200, p = 1, q = 1, mu = 1, sigma = 1, phi = 0.9, burnin = 100))$y
  set.seed(6011)
  m <- suppressWarnings(MSARmdl(y, p = 1, k = 2, control = list(use_diff_init = 20, maxit = 500)))
  sig <- which(as.logical(m$theta_sig_ind))
  expect_true(any(m$se_fixed[sig]))
  th <- m$theta; th[sig] <- th[sig] * 4
  e <- suppressWarnings(thetaSE(mdledit(m, th, 1, 1, 2, FALSE)))
  expect_false(any(e$se_fixed[sig]))
})

test_that("the likelihood rising away from a bound is reported", {
  skip_on_cran()
  set.seed(2)
  y <- simuMSAR(list(n = 300, mu = c(-2, 2), sigma = c(1, 1), phi = 0.3, k = 2,
                     P = matrix(c(.9, .1, .1, .9), 2)))$y
  m <- suppressWarnings(MSARmdl(y, 1, 2, list(use_diff_init = 3, getSE = FALSE)))
  th <- m$theta; Pind <- which(as.logical(m$theta_P_ind))
  th[Pind[1:2]] <- c(1 - 1e-6, 1e-6)
  expect_warning(thetaSE(mdledit(m, th, 1, 1, 2, FALSE)), "move away from it")
})

test_that("relabeling a three-regime fit by a cycle keeps the stored Hessian exact", {
  skip_on_cran()
  set.seed(5)    # a sample whose fit has a parameter at a bound and regimes in a cyclic order
  P3 <- matrix(c(.8, .1, .1, .1, .8, .1, .1, .1, .8), 3)
  y <- simuMSAR(list(n = 300, mu = c(-2, 0, 2), sigma = c(1, 1, 1), phi = 0.3, k = 3, P = P3))$y
  set.seed(102)
  m <- suppressWarnings(MSARmdl(y, 1, 3, list(use_diff_init = 4, em_transition_constraint = 0.02)))
  perm <- order(diag(m$P))
  expect_false(all(perm[perm] == 1:3))
  expect_true(any(m$se_fixed))
  cc <- canonicalize_regimes(m)
  fresh <- suppressWarnings(thetaSE(cc))
  expect_equal(cc$Hess, fresh$Hess, tolerance = 1e-5)
  expect_equal(as.numeric(cc$theta_se), as.numeric(fresh$theta_se), tolerance = 1e-5)
})

test_that("the step for a mean is a tenth of its series' error standard deviation", {
  set.seed(7)
  y <- simuMSAR(list(n = 200, mu = c(-1, 1), sigma = c(1, 4), phi = 0.5, k = 2, P = matrix(c(.9, .1, .1, .9), 2)))$y
  m <- suppressWarnings(MSARmdl(y, 1, 2, list(use_diff_init = 5, getSE = FALSE)))
  st <- MSTest:::.se_steps_full(m)
  mu <- which(m$theta_mu_ind != 0)
  h <- abs(st$d[mu] * m$theta[mu]) + st$eps[mu] * (abs(m$theta[mu]) < MSTest:::.se_zero_tol())
  expect_equal(as.numeric(h), rep(0.1 * sqrt(min(m$theta[m$theta_var_ind != 0])), 2))
  # a mean exactly at 0 gets the same absolute step
  m0 <- m; m0$theta[mu[1]] <- 0
  st0 <- MSTest:::.se_steps_full(m0)
  expect_identical(st0$d[mu[1]], 0)
  expect_equal(st0$eps[mu[1]], 0.1 * sqrt(min(m$theta[m$theta_var_ind != 0])))
  # several series: each mean uses the smallest variance of its own series
  mv <- structure(list(theta = c(5, 50, 6, 60, 1, 0, 100, 4, 0, 400, .9, .1, .1, .9), q = 2, k = 2,
                       theta_mu_ind = c(1, 1, 1, 1, rep(0, 10)),
                       theta_var_ind = c(0, 0, 0, 0, 1, 0, 1, 1, 0, 1, 0, 0, 0, 0)), class = "MSVARmdl")
  sv <- MSTest:::.se_steps_full(mv)
  expect_equal(sv$d[1:4] * c(5, 50, 6, 60), c(0.1, 1, 0.1, 1))
})

test_that("standard errors do not change when a constant is added to the data", {
  # The fitted object is shifted exactly (data, lagged data and means move by c),
  # so the log-likelihood is unchanged and only the step rule can move the SEs.
  set.seed(11)
  y <- simuMSAR(list(n = 200, mu = c(-1, 1), sigma = c(1, 2), phi = 0.5, k = 2, P = matrix(c(.9, .1, .1, .9), 2)))$y
  m0 <- suppressWarnings(MSARmdl(y, 1, 2, list(use_diff_init = 10)))
  m1 <- m0; m1$y <- m0$y + 100; m1$x <- m0$x + 100
  mu <- m0$theta_mu_ind != 0; m1$theta[mu] <- m0$theta[mu] + 100
  expect_equal(MSTest:::logLike_MSARmdl(m1$theta, m1, m1$k),
               MSTest:::logLike_MSARmdl(m0$theta, m0, m0$k), tolerance = 1e-10)
  s0 <- MSTest:::thetaSE(m0); s1 <- MSTest:::thetaSE(m1)
  expect_identical(s1$se_status, "regular")
  expect_equal(as.numeric(s1$theta_se), as.numeric(s0$theta_se), tolerance = 1e-6)
  # Linear models: the conditional log-likelihood is exactly quadratic in the
  # mean, so their SEs cannot reveal the step; check the step itself.
  a <- ARmdl(y, 1)
  st <- MSTest:::.se_steps_full(a)
  expect_equal(as.numeric(st$d[1] * abs(a$theta[1])), as.numeric(0.1 * sqrt(a$theta[a$theta_var_ind != 0])))
})

test_that("HMmdl with starting values and no regressors keeps its parameter index vectors aligned", {
  P9 <- matrix(c(.9, .1, .1, .9), 2)
  set.seed(5)
  y1 <- simuHMM(list(n = 200, q = 1, mu = as.matrix(c(-1, 1)), sigma = list(as.matrix(1), as.matrix(2)), k = 2, P = P9))$y
  y2 <- simuHMM(list(n = 200, q = 2, mu = rbind(c(-1, 0), c(1, 1)), sigma = list(diag(2), 2 * diag(2)), k = 2, P = P9))$y
  for (y in list(y1, y2)){
    m0 <- suppressWarnings(HMmdl(y, 2, NULL, list(use_diff_init = 3, getSE = FALSE)))
    for (meth in c("EM", "MLE")){
      m1 <- suppressWarnings(HMmdl(y, 2, NULL, list(init_theta = as.numeric(m0$theta), method = meth, getSE = FALSE)))
      expect_null(m1$betaZ)
      for (nm in c("theta_mu_ind", "theta_x_ind", "theta_sig_ind", "theta_var_ind", "theta_P_ind")){
        expect_length(m1[[nm]], length(m1$theta))
        expect_identical(as.numeric(m1[[nm]]), as.numeric(m0[[nm]]))
      }
    }
  }
})
