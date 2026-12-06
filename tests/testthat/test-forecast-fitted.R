# Forecasts (predict), regime intercepts and fitted values of the model
# functions, each checked against a calculation that does not use the code
# under test: forecasts by iterating the model equation forward one period at
# a time, fitted values against the residuals returned by the estimation
# routine.

test_that("AR and VAR forecasts equal the model equation iterated forward", {
  set.seed(8101)
  y <- simuAR(list(n = 200, mu = 3, sigma = 1, phi = c(0.5, 0.2)))$y
  m <- ARmdl(y, p = 2, control = list(getSE = FALSE))
  f <- predict(m, h = 6)
  yy <- c(y); Tn <- length(yy)
  for (h in 1:6) yy <- c(yy, m$intercept + sum(m$phi * yy[length(yy) - 0:1]))
  expect_equal(c(f), yy[Tn + 1:6], tolerance = 1e-10)
  # h = 1 is the forecast of the first date after the sample, not the fitted
  # value of the last observation
  expect_gt(abs(f[1] - m$fitted[m$n]), 1e-6)

  Y <- simuVAR(list(n = 200, p = 2, q = 2, mu = c(1, -2), sigma = diag(2),
                    phi = cbind(matrix(c(0.4, 0.1, 0.0, 0.3), 2), diag(0.2, 2))))$y
  v <- VARmdl(Y, p = 2, control = list(getSE = FALSE))
  fv <- predict(v, h = 5)
  YY <- Y; Tn <- nrow(YY)
  for (h in 1:5){
    last <- nrow(YY)
    YY <- rbind(YY, c(v$intercept) + c(v$phi %*% c(YY[last, ], YY[last - 1, ])))
  }
  expect_equal(fv, unname(YY[Tn + 1:5, ]), tolerance = 1e-10)
})

test_that("hidden Markov forecasts use powers of the transition matrix", {
  set.seed(8102)
  S <- simuHMM(list(n = 300, q = 2, k = 3, mu = rbind(c(-2, 0), c(1, 3), c(5, 6)),
                    sigma = list(diag(2), diag(2), diag(2)),
                    P = cbind(c(.8, .1, .1), c(.2, .7, .1), c(.1, .2, .7))))
  m <- suppressWarnings(HMmdl(S$y, k = 3, control = list(getSE = FALSE, use_diff_init = 3)))
  f <- predict(m, h = 4)
  xi <- m$St[m$n, ]
  for (h in 1:4){
    xi <- c(m$P %*% xi)                                # one step at a time
    expect_equal(f$predictSt[h, ], xi, tolerance = 1e-10)
    expect_equal(f$predict[h, ], c(t(m$mu) %*% xi), tolerance = 1e-10)
  }
})

test_that("Markov switching AR forecasts equal the average over all regime paths", {
  # p = 1, k = 2: every path of the regimes from T to T + 3 is listed, the
  # model equation is iterated along it, and the paths are weighted by their
  # probabilities.
  set.seed(8103)
  y <- simuMSAR(list(n = 300, mu = c(-1, 3), sigma = c(1, 1), phi = 0.6, k = 2,
                     P = cbind(c(.9, .1), c(.2, .8))))$y
  m <- suppressWarnings(MSARmdl(y, p = 1, k = 2, control = list(getSE = FALSE, use_diff_init = 3)))
  f <- predict(m, h = 3)
  yT <- m$y[m$n]; xiT <- m$St[m$n, ]; mu <- c(m$mu); phi <- c(m$phi); P <- m$P
  want <- numeric(3)
  paths <- as.matrix(expand.grid(s0 = 1:2, s1 = 1:2, s2 = 1:2, s3 = 1:2))
  for (r in seq_len(nrow(paths))){
    s <- paths[r, ]
    pr <- xiT[s[1]] * P[s[2], s[1]] * P[s[3], s[2]] * P[s[4], s[3]]   # P[to, from]
    d <- yT - mu[s[1]]
    for (h in 1:3){ d <- phi * d; want[h] <- want[h] + pr * (mu[s[h + 1]] + d) }
  }
  expect_equal(c(f$predict), want, tolerance = 1e-10)
})

test_that("with two lags, each past observation is paired with the regime probabilities of its own date", {
  # Regimes known and never changing after T: s_T = 1, s_{T-1} = 2.
  set.seed(8104)
  y <- simuMSAR(list(n = 300, mu = c(-1, 3), sigma = c(1, 1), phi = c(0.5, 0.2), k = 2,
                     P = cbind(c(.9, .1), c(.2, .8))))$y
  m <- suppressWarnings(MSARmdl(y, p = 2, k = 2, control = list(getSE = FALSE, use_diff_init = 3)))
  n <- m$n
  m$P <- diag(2); m$St[n, ] <- c(1, 0); m$St[n - 1, ] <- c(0, 1)
  f <- predict(m, h = 4)
  mu <- c(m$mu); phi <- c(m$phi)
  d <- c(m$y[n] - mu[1], m$y[n - 1] - mu[2])            # most recent first
  want <- numeric(4)
  for (h in 1:4){ dn <- sum(phi * d); want[h] <- mu[1] + dn; d <- c(dn, d[1]) }
  expect_equal(c(f$predict), want, tolerance = 1e-10)
  expect_equal(f$predictSt, cbind(rep(1, 4), rep(0, 4)))

  # several series: a common mean makes the forecast that of a VAR
  Y <- simuMSVAR(list(n = 300, p = 2, q = 2, k = 2, mu = rbind(c(1, -2), c(1, -2)),
                      sigma = list(diag(2), 3 * diag(2)),
                      phi = cbind(diag(0.4, 2), diag(0.2, 2)), P = cbind(c(.9, .1), c(.2, .8))))$y
  v <- suppressWarnings(MSVARmdl(Y, p = 2, k = 2, control = list(getSE = FALSE, msmu = FALSE, use_diff_init = 2)))
  fv <- predict(v, h = 4)$predict
  YY <- Y; Tn <- nrow(YY)
  for (h in 1:4){
    last <- nrow(YY)
    YY <- rbind(YY, c(v$intercept[1, ]) + c(v$phi %*% c(YY[last, ], YY[last - 1, ])))
  }
  expect_equal(fv, unname(YY[Tn + 1:4, ]), tolerance = 1e-8)
})

test_that("intercept and fitted values of the switching VAR classes agree with the residuals of the estimation", {
  # With a common mean the model is linear in the mean, so that
  # observation = fitted value + residual must hold exactly, the residual being
  # the one returned by the estimation routine.
  set.seed(8105)
  n <- 250; P <- cbind(c(.9, .1), c(.2, .8)); Z <- matrix(rnorm(2 * n, mean = 2), n, 2)
  Y <- simuMSVAR(list(n = n, p = 2, q = 2, k = 2, mu = rbind(c(1, -2), c(1, -2)),
                      sigma = list(diag(2), 3 * diag(2)),
                      phi = cbind(diag(0.4, 2), diag(0.2, 2)), P = P))$y
  ct <- list(getSE = FALSE, msmu = FALSE, use_diff_init = 2)
  v <- suppressWarnings(MSVARmdl(Y, p = 2, k = 2, control = ct))
  expect_lt(max(abs(v$y - v$fitted - v$resid)), 1e-8)
  A <- diag(2) - v$phi[, 1:2] - v$phi[, 3:4]
  expect_equal(v$intercept[1, ], c(A %*% v$mu[1, ]), tolerance = 1e-10)
  expect_equal(v$beta[[2]][1, ], v$intercept[2, ])

  Yx <- Y + Z %*% matrix(c(0.5, -0.5, 1, 0), 2)
  vx <- suppressWarnings(MSVARXmdl(Yx, p = 2, k = 2, Z = Z, control = ct))
  expect_lt(max(abs(vx$y - vx$fitted - vx$resid)), 1e-8)
  Ax <- diag(2) - vx$phi[, 1:2] - vx$phi[, 3:4]
  Zbar <- colMeans(Z[3:n, ])
  expect_equal(vx$intercept[1, ], c(Ax %*% vx$mu[1, ]) - c(t(vx$betaZ) %*% Zbar), tolerance = 1e-10)
  expect_equal(vx$beta[[1]][1, ], vx$intercept[1, ])
  # a switching mean: the intercept formula regime by regime
  w <- suppressWarnings(MSVARmdl(Y + rep(c(0, 3), each = n / 2), p = 2, k = 2,
                                 control = list(getSE = FALSE, use_diff_init = 2)))
  Aw <- diag(2) - w$phi[, 1:2] - w$phi[, 3:4]
  for (j in 1:2) expect_equal(w$intercept[j, ], c(Aw %*% w$mu[j, ]), tolerance = 1e-10)
})

test_that("Nmdl names each regressor coefficient by its regressor and its series", {
  set.seed(8106)
  n <- 120; Z <- matrix(rnorm(3 * n), n, 3); B <- rbind(c(1, -1), c(0.5, 2), c(-3, 0.2))
  Y <- Z %*% B + matrix(rnorm(2 * n), n, 2)
  m <- Nmdl(Y, Z = Z, control = list(getSE = FALSE))
  for (i in 1:3) for (j in 1:2)
    expect_equal(unname(m$theta[paste0("x_", i, ",", j)]), m$betaZ[i, j])
  # the minimum derivative step of each coefficient uses the scales of its own
  # series and regressor
  Zs <- sweep(Z, 2, c(1, 100, 1e4), "*"); Ys <- sweep(Y, 2, c(1, 50), "*")
  ms <- Nmdl(Ys, Z = Zs, control = list(getSE = FALSE))
  ms$theta[ms$theta_x_ind == 1] <- 0                       # all at the minimum step
  pos <- which(ms$theta_x_ind == 1)
  st <- MSTest:::.se_coef_steps(ms, pos, rep(0.1, length(pos)), rep(1e-4, length(pos)))
  s_e <- sqrt(diag(ms$sigma)); s_z <- apply(Zs, 2, sd)
  want <- as.vector(t(outer(1:3, 1:2, function(i, j) 1e-3 * s_e[j] / s_z[i])))   # regressor by regressor
  expect_equal(st$eps, want, tolerance = 1e-8)
})

test_that("switching VAR forecasts with two lags and switching means equal the average over all regime paths", {
  # A short sample (9 dates), so that every regime path of the sample and of
  # the forecast dates can be listed. The path probabilities given the sample
  # are computed here from the model densities; the forecast is the model
  # equation iterated along each path, averaged with those probabilities.
  k <- 2; p <- 2; q <- 2; T0 <- 9; H <- 3
  mu <- rbind(c(0, 1), c(1.5, 0))          # close means: the regimes of the last dates stay uncertain
  Phi <- list(matrix(c(.4, .1, .2, .3), 2), matrix(c(.2, 0, -.1, .1), 2))
  Sig <- list(diag(2), matrix(c(2, .5, .5, 1), 2)); P <- cbind(c(.85, .15), c(.3, .7))
  phimat <- cbind(Phi[[1]], Phi[[2]])
  set.seed(8122)
  Y <- simuMSVAR(list(n = T0, p = p, q = q, k = k, mu = mu, sigma = Sig, phi = phimat, P = P))$y
  pi0 <- c(limP(P))
  dens <- function(x, m, S) -0.5 * (q * log(2 * pi) + log(det(S)) + c(t(x - m) %*% solve(S, x - m)))
  paths <- as.matrix(expand.grid(rep(list(1:k), T0)))
  lw <- apply(paths, 1, function(s){
    l <- log(pi0[s[1]]) + sum(log(P[cbind(s[-1], s[-T0])]))
    for (t in (p + 1):T0){
      m <- mu[s[t], ]
      for (j in 1:p) m <- m + Phi[[j]] %*% (Y[t - j, ] - mu[s[t - j], ])
      l <- l + dens(Y[t, ], c(m), Sig[[s[t]]])
    }
    l })
  w <- exp(lw - max(lw)); w <- w / sum(w)
  St <- sapply(1:k, function(j) colSums(w * (paths == j)))      # probabilities of each date
  fut <- as.matrix(expand.grid(rep(list(1:k), H))); want <- matrix(0, H, q)
  for (r in seq_len(nrow(paths))){
    s <- paths[r, ]
    for (f in seq_len(nrow(fut))){
      sf <- c(s, fut[f, ]); pf <- prod(P[cbind(sf[T0 + 1:H], sf[T0 + 0:(H - 1)])])
      d <- lapply(1:p, function(j) Y[T0 - j + 1, ] - mu[s[T0 - j + 1], ])
      for (h in 1:H){
        dn <- Reduce(`+`, lapply(1:p, function(j) Phi[[j]] %*% d[[j]]))
        want[h, ] <- want[h, ] + w[r] * pf * (mu[sf[T0 + h], ] + c(dn))
        d <- c(list(c(dn)), d)[1:p]
      }
    }
  }
  # a model object carrying these parameters and probabilities
  obj <- structure(list(y = Y[(p + 1):T0, ], x = cbind(Y[p:(T0 - 1), ], Y[(p - 1):(T0 - 2), ]),
                        n = T0 - p, p = p, q = q, k = k, mu = mu, phi = phimat,
                        Fmat = companionMat(phimat, p, q), P = P, St = St[(p + 1):T0, ]),
                   class = "MSVARmdl")
  expect_equal(predict(obj, h = H)$predict, want, tolerance = 1e-10)
  expect_gt(min(St[(T0 - 1):T0, ]), 0.2)        # the probabilities of the last two dates are not 0 or 1
})

test_that("forecasts and fitted values with regressors", {
  set.seed(8108)
  n <- 200; Z <- matrix(rnorm(2 * n, mean = 3), n, 2)
  y <- simuAR(list(n = n, mu = 1, sigma = 1, phi = c(0.5, 0.2)))$y + Z %*% c(1, -0.5)
  m <- ARXmdl(y, p = 2, Z = Z, control = list(getSE = FALSE))
  f <- predict(m, h = 5)
  # the model equation iterated forward with the regressors at their means over
  # the rows used in the estimation
  zb <- colMeans(Z[3:n, ]); yy <- c(y); Tn <- length(yy)
  for (h in 1:5) yy <- c(yy, m$intercept + sum(m$phi * yy[length(yy) - 0:1]) + sum(zb * m$betaZ))
  expect_equal(c(f), yy[Tn + 1:5], tolerance = 1e-10)

  # hidden Markov model with regressors and a common mean: linear in the mean,
  # so observation = fitted value + residual of the estimation routine
  Y <- cbind(rnorm(n), rnorm(n)) * rep(c(1, 3), each = n / 2) + Z %*% matrix(c(1, -1, 0.5, 2), 2)
  hm <- suppressWarnings(HMmdl(Y, k = 2, Z = Z, control = list(getSE = FALSE, msmu = FALSE, use_diff_init = 2)))
  expect_lt(max(abs(hm$y - hm$fitted - hm$resid)), 1e-8)

  # one-regime model without lags, several series: the mean at every horizon
  nm <- Nmdl(Y, control = list(getSE = FALSE))
  expect_equal(predict(nm, h = 3), matrix(nm$mu, 3, 2, byrow = TRUE))
  expect_equal(predict(Nmdl(Y, Z = Z, control = list(getSE = FALSE)), h = 2)[1, ], colMeans(Y), tolerance = 1e-10)
})

test_that("with a switching mean, fitted value plus residual is the observation, and equals the model equation averaged over the regimes", {
  set.seed(8109)
  n <- 240; P <- cbind(c(.9, .1), c(.2, .8)); Z <- matrix(rnorm(2 * n, mean = 2), n, 2)
  y1 <- simuMSAR(list(n = n, mu = c(-1, 3), sigma = c(1, 2), phi = c(0.5, 0.2), k = 2, P = P))$y
  Y2 <- simuMSVAR(list(n = n, p = 2, q = 2, k = 2, mu = rbind(c(-1, 2), c(3, 0)),
                       sigma = list(diag(2), 2 * diag(2)),
                       phi = cbind(diag(0.4, 2), diag(0.2, 2)), P = P))$y
  B1 <- c(1, -1); B2 <- matrix(c(1, -1, 0.5, 2), 2)
  # mean of each date given its past: the regime mean of the date plus the lag
  # coefficients times the lagged deviations, each date with its own smoothed
  # probabilities (and the regressors in deviation from their means). The
  # first p rows are left out: the probabilities of their lagged dates are
  # not stored.
  eq <- function(m, Zm = NULL){
    nn <- m$n; q <- m$q; t <- 3:nn; mu_t <- m$St %*% m$mu       # n x q
    phi <- if (q == 1) matrix(m$phi, nrow = 1) else m$phi
    dev <- m$y - mu_t
    out <- mu_t[t, , drop = FALSE] + dev[t - 1, , drop = FALSE] %*% t(phi[, 1:q, drop = FALSE]) +
           dev[t - 2, , drop = FALSE] %*% t(phi[, q + 1:q, drop = FALSE])
    if (!is.null(Zm)) out <- out + sweep(Zm, 2, colMeans(Zm))[t, , drop = FALSE] %*% m$betaZ
    out
  }
  for (meth in c("EM", "MLE")){
    ct <- list(getSE = FALSE, method = meth, use_diff_init = 2)
    fits <- list(suppressWarnings(MSARmdl(y1, p = 2, k = 2, control = ct)),
                 suppressWarnings(MSARXmdl(y1 + Z %*% B1, p = 2, k = 2, Z = Z, control = ct)),
                 suppressWarnings(MSVARmdl(Y2, p = 2, k = 2, control = ct)),
                 suppressWarnings(MSVARXmdl(Y2 + Z %*% B2, p = 2, k = 2, Z = Z, control = ct)))
    for (i in 1:4){
      m <- fits[[i]]
      expect_true(abs(diff(range(m$mu[, 1]))) > 0.5)                       # the mean does switch
      expect_lt(max(abs(m$y - m$fitted - m$resid)), 1e-10)
      expect_equal(unname(m$fitted[3:m$n, , drop = FALSE]),
                   unname(eq(m, if (i %in% c(2, 4)) Z[3:n, ] else NULL)), tolerance = 1e-8)
      expect_identical(fitted(m), m$fitted)
    }
  }
})
