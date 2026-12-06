# control$method must be exactly "EM" or "MLE" on the Markov-switching
# constructors; anything else errors by name before any estimation.

test_that("an invalid 'method' errors by constructor name, before estimation", {
  set.seed(3); y <- as.matrix(rnorm(60)); Y2 <- cbind(y, as.matrix(rnorm(60))); Z <- as.matrix(rnorm(60))
  expect_error(HMmdl(y, k = 2, control = list(method = "mle")),        "HMmdl: 'method' must be \"EM\" or \"MLE\" \\(received \"mle\"\\)")
  expect_error(MSARmdl(y, p = 1, k = 2, control = list(method = "em")), "MSARmdl: 'method' must be")
  expect_error(MSARXmdl(y, p = 1, k = 2, Z = Z, control = list(method = "Mle")), "MSARXmdl: 'method' must be")
  expect_error(MSVARmdl(Y2, p = 1, k = 2, control = list(method = "ML")), "MSVARmdl: 'method' must be")
  expect_error(MSVARXmdl(Y2, p = 1, k = 2, Z = Z, control = list(method = NULL)), "MSVARXmdl: 'method' must be .*received NULL")
  expect_error(MSARmdl(y, p = 1, k = 2, control = list(method = c("EM", "MLE"))), "MSARmdl: 'method' must be")
  expect_error(MSARmdl(y, p = 1, k = 2, control = list(method = NA_character_)), "MSARmdl: 'method' must be")
  # through the dispatcher too
  expect_error(estimMdl(y, p = 1, q = 1, k = 2, Z = NULL, control = list(method = "mle")), "MSARmdl: 'method' must be")
})

test_that("valid 'method' values are untouched: the explicit default reproduces the implicit one bitwise", {
  skip_on_cran()
  set.seed(4); y <- as.matrix(rnorm(120) + rep(c(0, 2), each = 60))
  set.seed(5); a <- suppressWarnings(MSARmdl(y, p = 1, k = 2, control = list(getSE = FALSE, use_diff_init = 2)))
  set.seed(5); b <- suppressWarnings(MSARmdl(y, p = 1, k = 2, control = list(getSE = FALSE, use_diff_init = 2, method = "EM")))
  expect_identical(a$theta, b$theta); expect_identical(a$logLike, b$logLike)
  m <- suppressWarnings(MSARmdl(y, p = 1, k = 2, control = list(getSE = FALSE, use_diff_init = 1, method = "MLE")))
  expect_true(is.finite(m$logLike))
  # string-equivalent representations that the previous dispatch accepted keep working
  set.seed(5); f <- suppressWarnings(MSARmdl(y, p = 1, k = 2, control = list(getSE = FALSE, use_diff_init = 2, method = factor("EM"))))
  expect_identical(f$theta, a$theta); expect_identical(f$control$method, "EM")
})

test_that("'use_diff_init' and 'maxit_converge' must each be one finite whole number of at least 1", {
  set.seed(6); y <- as.matrix(rnorm(60)); Y2 <- cbind(y, as.matrix(rnorm(60))); Z <- as.matrix(rnorm(60))
  fits <- list(HMmdl     = function(ct) HMmdl(y, k = 2, control = ct),
               MSARmdl   = function(ct) MSARmdl(y, p = 1, k = 2, control = ct),
               MSARXmdl  = function(ct) MSARXmdl(y, p = 1, k = 2, Z = Z, control = ct),
               MSVARmdl  = function(ct) MSVARmdl(Y2, p = 1, k = 2, control = ct),
               MSVARXmdl = function(ct) MSVARXmdl(Y2, p = 1, k = 2, Z = Z, control = ct))
  bad <- list(NULL, 0, -1, 2.5, Inf, NA_real_, NaN, "3", TRUE, c(2, 3), numeric(0))
  for (cls in names(fits)) for (nm in c("use_diff_init", "maxit_converge")) for (b in bad){
    ct <- list(getSE = FALSE); ct[nm] <- list(b)          # keeps a NULL entry in the list
    expect_error(fits[[cls]](ct), paste0(cls, ": '", nm, "' must be a single whole number >= 1"), fixed = TRUE)
  }
  # the check comes before the starting value is read, so it also holds with 'init_theta'
  th <- c(0, 1, 0.3, 1, 2, 0.9, 0.1, 0.1, 0.9)
  expect_error(MSARmdl(y, p = 1, k = 2, control = list(init_theta = th, use_diff_init = Inf)),
               "MSARmdl: 'use_diff_init' must be a single whole number >= 1", fixed = TRUE)
  # the testing functions' setting for the simulated samples is checked by its own name
  expect_error(suppressWarnings(LMCLRTest(y, p = 1, k0 = 1, k1 = 2, control = list(N = N_SIM, use_diff_init_sim = 2.5))),
               "LMCLRTest: 'use_diff_init_sim' must be a single whole number >= 1", fixed = TRUE)
  expect_error(suppressWarnings(MMCLRTest(y, p = 1, k0 = 1, k1 = 2, control = list(N = N_SIM, use_diff_init_sim = 0))),
               "MMCLRTest: 'use_diff_init_sim' must be a single whole number >= 1", fixed = TRUE)
  expect_error(suppressWarnings(aBfixLMCTest(y, p = 1, k0 = 2, k1 = 3, control = list(N = N_SIM, use_diff_init_sim = Inf))),
               "aBfixLMCTest: 'use_diff_init_sim' must be a single whole number >= 1", fixed = TRUE)
})

test_that("whole numbers stored as integer or double are accepted and give the same fit", {
  skip_on_cran()
  set.seed(4); y <- as.matrix(rnorm(120) + rep(c(0, 2), each = 60))
  set.seed(5); a <- suppressWarnings(MSARmdl(y, p = 1, k = 2, control = list(getSE = FALSE, use_diff_init = 2, maxit_converge = 3)))
  set.seed(5); b <- suppressWarnings(MSARmdl(y, p = 1, k = 2, control = list(getSE = FALSE, use_diff_init = 2L, maxit_converge = 3L)))
  expect_identical(a$theta, b$theta); expect_identical(a$logLike, b$logLike)
})
