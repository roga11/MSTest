# Settings shared by the test files (testthat reads files named helper-*.R
# before the tests).

# Number of simulated samples in tests that run a Monte Carlo test only to
# check how it works (same seed gives the same result, a component equals
# another function's output, settings reach every fit). It is far too small for
# inference: a test at the 5% level needs at least 19. No test in this folder
# compares a p-value with a level.
N_SIM <- 5

# Stand-in for the simulated p-value of MMCLRTest(): a fixed function of the
# candidate parameter vector, between 0.30 and 0.50, so that no sample is
# simulated. Used where a test is about the search box, the candidates or the
# returned fields, not about the simulation. With 'rec' (an environment), every
# candidate that reaches the p-value function is appended to rec$theta.
fake_pval <- function(rec = NULL, env = parent.frame()){
  fake <- function(theta, mdl_h0, ...){
    th <- as.numeric(theta)
    if (!is.null(rec)) rec$theta <- rbind(rec$theta, th)
    0.30 + 0.20 * abs(sin(sum(th * seq_along(th))))
  }
  testthat::local_mocked_bindings(MMCLRpval_fun = fake,
                                  MMCLRpval_fun_min = function(theta, mdl_h0, ...) -fake(theta, mdl_h0),
                                  .package = "MSTest", .env = env)
}
