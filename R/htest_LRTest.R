# Environment of the package where MMCLRTest() keeps its cluster of workers, so
# that the cluster is created once and not at every evaluation of the p-value
.MSTest_cluster_env <- new.env(parent = emptyenv())

#' @title Monte Carlo Likelihood Ratio Test sample distribution (parallel version)
#'
#' @description This function simulates the sample distribution under the null hypothesis using parallel workers.
#'
#' @param mdl_h0 List with restricted model properties.
#' @param k1 integer specifying the number of regimes under the alternative hypothesis.
#' @param N integer specifying the number of replications.
#' @param burnin integer specifying the number of observations to drop from beginning of simulation.
#' @param Z Exogenous regressors matrix or \code{NULL}.
#' @param mdl_h0_control List with controls/options used to estimate restricted model.
#' @param mdl_h1_control List with controls/options used to estimate unrestricted model.
#' @param workers Integer determining the number of parallel workers. If \code{workers > N}, the effective count is silently capped at \code{N} (more workers than simulations provides no speedup and can thin the pre-drawn buffer below its retry budget).
#' @param seed Optional integer seed for reproducible parallel RNG (L'Ecuyer-CMRG). Default is \code{NULL} (random but independent streams).
#' @param predrawn_eps Optional list of pre-drawn standard normal matrices for fixed-error simulation (Dufour 2006, Prop. 4.2). Each element is a \code{(T+burnin) x q} matrix. Default is \code{NULL} (draw fresh innovations).
#' @param predrawn_state_rand Optional matrix of pre-drawn U[0,1] for state transitions. Columns correspond to simulation draws. Default is \code{NULL} (only needed when null model has multiple regimes).
#'
#' @return vector of simulated LRT statistics
#'
#' @keywords internal
#'
#' @references Rodriguez-Rondon, G., & Dufour, J.-M. 2026a. "Monte Carlo Likelihood-Ratio Tests for Markov Switching Models." \emph{Bank of Canada Staff Working Paper}, No. 2026-23. doi: 10.34989/swp-2026-23.
#'
#' @export
LR_samp_dist_par <- function(mdl_h0, k1, N, burnin, Z, mdl_h0_control, mdl_h1_control,
                              workers, seed = NULL,
                              predrawn_eps = NULL, predrawn_state_rand = NULL){
  # ----- No more workers than simulations: more would be of no use, and each
  # worker needs enough pre-drawn samples for the simulations it may have to
  # repeat
  if (workers > N) workers <- N
  # ----- Use the stored cluster if it has this number of workers; otherwise
  # create one for this call and stop it at the end
  cl <- .MSTest_cluster_env$cl
  own_cluster <- FALSE
  if (is.null(cl) || length(cl) != workers) {
    cl <- parallel::makePSOCKcluster(workers)
    parallel::clusterEvalQ(cl, library(MSTest))
    own_cluster <- TRUE
  }
  if (own_cluster) on.exit(parallel::stopCluster(cl), add = TRUE)
  # ----- Random numbers of the workers (L'Ecuyer-CMRG streams). They are set
  # here from 'seed', except when pre-drawn errors are given without a seed:
  # that is the call made from the search of MMCLRTest(), which has already set
  # the streams of its cluster, and they are left as they are.
  if (is.null(predrawn_eps) || !is.null(seed)) {
    if (!is.null(seed)) {
      parallel::clusterSetRNGStream(cl, iseed = seed)
    } else {
      parallel::clusterSetRNGStream(cl)
    }
  }
  if (!is.null(predrawn_eps)) {
    # ----- Pre-drawn errors (the same simulated errors at every parameter value
    # of the search, Dufour 2006, Proposition 4.2): each worker receives its share
    N_buffer <- length(predrawn_eps)
    N_per <- diff(round(seq(0, N, length.out = workers + 1)))
    N_buf_per <- diff(round(seq(0, N_buffer, length.out = workers + 1)))
    buf_ends <- cumsum(N_buf_per)
    buf_starts <- c(0, buf_ends[-length(buf_ends)])
    # the share of each worker
    eps_slices <- lapply(seq_len(workers), function(w) {
      predrawn_eps[(buf_starts[w] + 1):buf_ends[w]]
    })
    sr_slices <- if (!is.null(predrawn_state_rand)) {
      lapply(seq_len(workers), function(w) {
        predrawn_state_rand[, (buf_starts[w] + 1):buf_ends[w], drop = FALSE]
      })
    } else {
      replicate(workers, NULL, simplify = FALSE)
    }
    LRN_all <- parallel::clusterMap(cl,
      function(n_i, eps_slice, sr_slice,
               mdl_h0, k1, burnin, Z, mdl_h0_control, mdl_h1_control) {
        LR_samp_dist(mdl_h0, k1, n_i, burnin, Z, mdl_h0_control, mdl_h1_control,
                     eps_slice, sr_slice)
      },
      N_per, eps_slices, sr_slices,
      MoreArgs = list(mdl_h0 = mdl_h0, k1 = k1, burnin = burnin, Z = Z,
                      mdl_h0_control = mdl_h0_control, mdl_h1_control = mdl_h1_control))
  } else {
    # ----- No pre-drawn errors: each worker draws its own
    N_per <- diff(round(seq(0, N, length.out = workers + 1)))
    LRN_all <- parallel::parLapply(cl, N_per,
      function(n_i, mdl_h0, k1, burnin, Z, mdl_h0_control, mdl_h1_control) {
        LR_samp_dist(mdl_h0, k1, n_i, burnin, Z, mdl_h0_control, mdl_h1_control)
      }, mdl_h0, k1, burnin, Z, mdl_h0_control, mdl_h1_control)
  }
  return(unlist(LRN_all))
}



#' @title Estimate model for likelihood ratio test
#' 
#' @description This function is used by the Monte Carlo testing procedures 
#' to estimate restricted and unrestricted models.
#' 
#' @param Y Series to be tested. Must be a (\code{T x q}) matrix.
#' @param p integer specifying the number of autoregressive lags.
#' @param q integer specifying the number of series.
#' @param k integer specifying the number of regimes.
#' @param Z exogenous regressors. Default is NULL.
#' @param control List with control options for model estimation. For default values, see description of model being estimated.
#' 
#' @return List with estimated model properties. 
#' 
#' @keywords internal
#' 
#' @export
estimMdl <- function(Y, p, q, k, Z = NULL, control = list()){
  if ((k==1) & (p==0)){
    # Normally distributed model
    control$const <- TRUE # the tests need a model with a constant
    mdl <- Nmdl(Y, Z, control)
    mdl$converged = TRUE
  }else if ((k>1) & (p==0)){
    # Hidden Markov model
    mdl <- HMmdl(Y, k, Z, control)
    # A fit that does not report whether it converged is judged by the change
    # of the parameters at its last iteration.
    if (is.null(mdl$converged)) mdl$converged = (mdl$deltath <= mdl$control$thtol)
  }else if ((k==1) & (q==1) & (p>0)){
    # Autoregressive model
    control$const <- TRUE # the tests need a model with a constant
    if (is.null(Z) | (length(Z)==0)){
      mdl <- ARmdl(Y, p, control)
      mdl$converged = TRUE 
    }else{
      mdl <- ARXmdl(Y, p, Z, control)
      mdl$converged = TRUE
    }
  }else if ((k>1) & (q==1) & (p>0)){
    # Markov switching model
    if (is.null(Z) | (length(Z)==0)){
      mdl <- MSARmdl(Y, p, k, control)
      # A fit that does not report whether it converged is judged by the change
      # of the parameters at its last iteration.
    if (is.null(mdl$converged)) mdl$converged = (mdl$deltath <= mdl$control$thtol)  
    }else{
      mdl <- MSARXmdl(Y, p, k, Z, control)
      # A fit that does not report whether it converged is judged by the change
      # of the parameters at its last iteration.
    if (is.null(mdl$converged)) mdl$converged = (mdl$deltath <= mdl$control$thtol)
    }
  }else if ((k==1) & (q>1) & (p>0)){
    # Vector autoregressive model
    control$const <- TRUE # the tests need a model with a constant
    if (is.null(Z) | (length(Z)==0)){
      mdl <- VARmdl(Y, p, control)
      mdl$converged = TRUE 
    }else{
      mdl <- VARXmdl(Y, p, Z, control)
      mdl$converged = TRUE 
    }
  }else if ((k>1) & (q>1) & (p>0)){
    # Vector autoregressive Markov switching model
    if (is.null(Z) | (length(Z)==0)){
      mdl <- MSVARmdl(Y, p, k, control)
      # A fit that does not report whether it converged is judged by the change
      # of the parameters at its last iteration.
    if (is.null(mdl$converged)) mdl$converged = (mdl$deltath <= mdl$control$thtol)
    }else{
      mdl <- MSVARXmdl(Y, p, k, Z, control)
      # A fit that does not report whether it converged is judged by the change
      # of the parameters at its last iteration.
    if (is.null(mdl$converged)) mdl$converged = (mdl$deltath <= mdl$control$thtol)
    }
  }
  return(mdl)
}


# Estimation of a simulated sample in the Monte Carlo tests. A fit that fails
# returns NULL instead of raising an R error; LR_samp_dist() then draws another
# sample. An R error raised inside the simulation loop would be absorbed there
# too, but only after every handler set by the caller had seen it, so that a
# caller recording conditions (a test framework, a logging wrapper) would
# record an error for each failed fit. tryCatch() stops the error here, before
# any handler of the caller.
.estimMdl_quiet <- function(Y, p, q, k, Z = NULL, control = list()){
  tryCatch(estimMdl(Y, p, q, k, Z, control), error = function(e) NULL)
}


# Observed side of a Monte Carlo likelihood ratio test, shared by LMCLRTest(),
# MMCLRTest() and the augmented tests: fit the null model, carry its restrictions
# over to the alternative, fit the alternative (with warm starts built from the
# null fit), check convergence if asked, and compute the observed statistic.
# The simulated samples are treated by the same rules in LR_samp_dist().
# 'canonical = TRUE' orders the regimes of the null fit by persistence (boundary
# procedures). Returns both fits, the settings with the model controls as used,
# and the observed statistic.
.lr_observed <- function(Y, p, q, k0, k1, Z, con, fn_name, canonical = FALSE){
  # ----- Random starting values of the fits are reproducible with mc_seed
  if (!is.null(con$mc_seed)) set.seed(con$mc_seed)
  # ----- Null model
  mdl_h0 <- estimMdl(Y, p, q, k0, Z, con$mdl_h0_control)
  # Regimes ordered by persistence: transient regimes first, absorbing regime
  # last. Everything after this point uses that order. No random numbers used.
  if (canonical){
    mdl_h0 <- canonicalize_regimes(mdl_h0, by = "persistence")
  }
  # ----- Alternative model. Restrictions stated for the null and not for the
  # alternative (switching of mean or variance, stationarity margin, variance
  # constraint) are carried over, so that the null is nested in the alternative.
  con$mdl_h1_control <- .inherit_ms_flags(con$mdl_h1_control, mdl_h0)
  con$mdl_h1_control <- .inherit_stationarity_margin(con$mdl_h1_control, con$mdl_h0_control, fn_name, p)
  con$mdl_h1_control <- .inherit_variance_floor(con$mdl_h1_control, con$mdl_h0_control, k0)
  if ((con$init_method == "warmstart") && (k1 > 1)){
    # Starting values built from the null fit (see warmstart_theta()) are
    # added to the random ones. They use no random numbers. LR_samp_dist()
    # does the same for every simulated sample.
    # `[[` and not `$`: `$` matches partial names, so a mistyped control name
    # would be read as the flag.
    con$mdl_h1_control$init_theta_extra <- warmstart_theta(mdl_h0, k1,
                                                           msmu = con$mdl_h1_control[["msmu"]],
                                                           msvar = con$mdl_h1_control[["msvar"]])
  }
  mdl_h1 <- estimMdl(Y, p, q, k1, Z, con$mdl_h1_control)
  # A warm start of the wrong length is not used by the fit; say so.
  ws_extra <- con$mdl_h1_control$init_theta_extra
  if (!is.null(ws_extra) && (length(ws_extra) > 0) &&
      any(vapply(ws_extra, length, 0L) != length(mdl_h1$theta))){
    warning("the warm starts did not match the alternative model's parameter vector ",
            "and were discarded.", call. = FALSE)
  }
  con$mdl_h0_control <- mdl_h0$control
  con$mdl_h1_control <- mdl_h1$control
  # With different stationarity margins the null is not nested in the
  # alternative.
  d0 <- con[["mdl_h0_control"]][["stationarity_constraint"]]
  d1 <- con[["mdl_h1_control"]][["stationarity_constraint"]]
  if (!is.null(d0) && !is.null(d1) && !isTRUE(all.equal(as.numeric(d0), as.numeric(d1)))){
    warning("'stationarity_constraint' differs between mdl_h0_control (", d0, ") and mdl_h1_control (", d1, "); the same margin is required on both sides for the statistic to be a constrained-likelihood ratio.", call. = FALSE)
  }
  # The warm starts of the observed fit are not kept in the stored control:
  # each simulated sample builds its own.
  con$mdl_h1_control$init_theta_extra <- NULL
  # ----- Convergence checks, if asked for
  if (is.null(con$converge_check)==FALSE){
    if ((con$converge_check=="null") & (mdl_h0$converged==FALSE)){
      stop("Model under null hypothesis did not converge. Run again to use different initial values and/or increase 'maxit' for restricted model.", call. = FALSE)
    }
    if ((con$converge_check=="alt") & (mdl_h1$converged==FALSE)){
      stop("Model under alternative hypothesis did not converge. Run again to use different initial values and/or increase 'maxit' for unrestricted model.", call. = FALSE)
    }
    if ((con$converge_check=="both") & ((mdl_h0$converged==FALSE) | (mdl_h1$converged==FALSE))){
      stop("Model did not converge. Run again to use different initial values and/or increase 'maxit' for each models.", call. = FALSE)
    }
  }
  # ----- Observed statistic
  logL0 <- mdl_h0$logLike
  logL1 <- mdl_h1$logLike
  if (k0 > 1){
    # The one-regime model belongs to the null model, so its log-likelihood
    # is a lower limit for the log-likelihood of the null fit. The stationarity
    # margin of the null fit, if any, applies to the one-regime fit as well.
    # LR_samp_dist() does the same for every simulated sample.
    mdl_lin_con <- list(getSE = FALSE)
    if (!is.null(con[["mdl_h0_control"]][["stationarity_constraint"]])){
      mdl_lin_con$stationarity_constraint <- con[["mdl_h0_control"]][["stationarity_constraint"]]
    }
    mdl_lin <- estimMdl(Y, p, q, 1, Z, mdl_lin_con)
    if (is.finite(mdl_lin$logLike) && (mdl_lin$logLike > logL0)) logL0 <- mdl_lin$logLike
  }
  LRT_0 <- -2*(logL0-logL1)
  if ((is.finite(LRT_0)==FALSE) | (any(is.finite(mdl_h0$theta)==FALSE)) | (any(is.finite(mdl_h1$theta)==FALSE))){
    stop("LRT_0 or model parameters are not finite. Run again to use different initial values", call. = FALSE)
  }
  if (LRT_0 < 0){
    # The statistic cannot be negative when the null is nested in the
    # alternative; a negative value comes from the optimization, or from
    # settings under which the null is not nested. It is set to 0, as for the
    # simulated statistics.
    if (LRT_0 < -1e-6){
      warning(sprintf("%s: the observed LR statistic was negative (%.3g) and was set to 0. This can come from the optimization (try a higher 'use_diff_init') or from settings under which the null model is not nested in the alternative (for example a larger transition bound or variance floor on the alternative than on the null).", fn_name, LRT_0), call. = FALSE)
    }
    LRT_0 <- 0
  }
  names(LRT_0) <- c("LRT_0")
  list(mdl_h0 = mdl_h0, mdl_h1 = mdl_h1, con = con, LRT_0 = LRT_0)
}

# Model controls for the fits of the simulated samples: the controls of the
# observed fits, with 'use_diff_init_sim' starting values if given, and the
# same warm-start rule as on the observed side.
.sim_fit_controls <- function(con, k0, fn_name){
  mdl_h0_null_cont <- con$mdl_h0_control
  mdl_h1_null_cont <- con$mdl_h1_control
  if (is.null(con$use_diff_init_sim)==FALSE){
    # Checked here, by name: inside the simulation a value the model functions
    # reject would make every simulated fit fail without saying why.
    .validate_count(con$use_diff_init_sim, "use_diff_init_sim", fn_name)
    # k0 = 1 nulls are linear models fitted in closed form and do not take
    # 'use_diff_init'; passing it there would warn once per simulated draw.
    if (k0>1) mdl_h0_null_cont$use_diff_init <- con$use_diff_init_sim
    mdl_h1_null_cont$use_diff_init <- con$use_diff_init_sim
  }
  # Tell LR_samp_dist to warm-start each draw's alternative fit from that draw's
  # own null fit (identical procedure to the observed-data side).
  mdl_h1_null_cont$init_method <- con$init_method
  list(h0 = mdl_h0_null_cont, h1 = mdl_h1_null_cont)
}

#' @title Monte Carlo Likelihood Ratio Test
#' 
#' @description This function performs the Local Monte Carlo likelihood ratio 
#' test (LMC-LRT) proposed in Rodriguez-Rondon & Dufour (2026a). As discussed in 
#' their work, this test can be applied in very general settings and can be used 
#' to compare various regimes under the null and under the alternative. 
#' 
#' @param Y  Series to be tested. Must be a (\code{T x q}) matrix where T is the number of time observations and q is the number of variables.
#' @param p  Number of autoregressive lags. Must be greater than or equal to 0. 
#' @param k0 Number of regimes under null hypothesis. Must be greater than or equal to 1.
#' @param k1 Number of regimes under alternative hypothesis. Must be greater than \code{k0}.
#' @param Z Exogenous regressors. Optional input and default is NULL. When used, it should be a (\code{T x qz}) matrix with one row per observation of \code{Y}, where T is the number of time observations and qz is the number of exogenous variables.
#' @param control List of settings. The entries are described briefly here; the sections after \sQuote{Value} explain when to change them.
#' \itemize{
#'   \item N: Number of simulated samples. Default is \code{99}. The smallest p-value the test can report is \code{1/(N + 1)}.
#'   \item burnin: Number of values simulated before each sample and discarded. Default is \code{100}. See \sQuote{Simulated samples}.
#'   \item Z_burnin: \code{"mean"} (the default) or \code{"first"}: the value of the regressors \code{Z} during the burn-in of each simulated sample. See \sQuote{Simulated samples}.
#'   \item sim_start: \code{"stationary"} (the default) or \code{"first"}: the rule for the regime of the first date of each simulated sample when \code{k0 > 1}. \code{"first"} requires \code{burnin = 0}. See \sQuote{Simulated samples}.
#'   \item mdl_h0_control, mdl_h1_control: Lists of settings for the fits of the null model (\code{k0} regimes) and of the alternative model (\code{k1} regimes); see \code{\link{ARmdl}}, \code{\link{VARmdl}}, \code{\link{HMmdl}}, \code{\link{MSARmdl}} and \code{\link{MSVARmdl}} for the entries.
#'     Default is \code{list()} for both, which uses the defaults of the model functions. See \sQuote{Model settings}.
#'   \item use_diff_init_sim: Optional whole number of at least 1: number of random starting values for the fits of the simulated samples. Default is \code{NULL}, which keeps \code{use_diff_init} of the model settings. See \sQuote{Model settings}.
#'   \item init_method: \code{"warmstart"} (the default) or \code{"random"}: whether the alternative model is also started from values built from the fit of the null model. See \sQuote{Model settings}.
#'   \item transition_constraint_h0, transition_constraint_h1: Lower bound on every transition probability of the fit of the null and of the alternative model, on the observed sample and on every simulated sample.
#'     A number of at least \code{0}, and below \code{1/k} for a model with \code{k} regimes; \code{0} (the default) means no bound. The asymptotic results of Rodriguez-Rondon and Dufour (2026) for this test are stated for fits with positive bounds on both models; the function does not require it, so to stay within those results set both bounds to positive values. See \sQuote{Model settings}.
#'   \item converge_check: \code{"null"}, \code{"alt"}, \code{"both"} or \code{NULL} (the default): which fits to the observed sample must have converged. A fit that has not converged is then an error. \code{NULL} checks nothing.
#'   \item mc_seed: Optional whole number. When given, the result is reproducible. Default is \code{NULL}. See \sQuote{Random numbers and reproducibility}.
#'   \item workers: Number of R processes that share the simulations; \code{0} (the default) runs them in the current session. A number above \code{N} is reduced to \code{N}, with a message.
#' }
#'
#'
#' @inheritSection MMCLRTest Model settings
#' @inheritSection MMCLRTest Simulated samples
#' @inheritSection MMCLRTest The likelihood ratio statistic
#'
#' @section Random numbers and reproducibility:
#' With \code{mc_seed}, the result is reproducible: the errors of the simulated samples are then drawn before the simulation, and the random numbers of the workers, if any, are set from \code{mc_seed}. Without it, all random numbers come from the current state of R's generator, so \code{set.seed()} before the call also makes the result reproducible.
#'
#' @return List of class \code{LMCLRTest} (\code{S3} object) with elements including:
#' \itemize{
#'   \item mdl_h0: List with restricted model attributes.
#'   \item mdl_h1: List with unrestricted model attributes.
#'   \item LRT_0: Value of test statistic from observed data.
#'   \item LRN: Statistics of the samples simulated under the null hypothesis, as a one-column matrix sorted in increasing order; samples whose fits failed are dropped, so it can have fewer than \code{N} rows.
#'   \item pval: P-value of Local Monte Carlo Likelihood Ratio Test.
#'   \item LRN_cv: Vector with 90\%, 95\%, and 99\% Monte Carlo simulated critical values (from vector \code{LRN}). These are not asymptotic critical values.
#'   \item sim_n, sim_start: Number of observations of each simulated sample (equal to that of the observed sample) and
#'     the rule for the regime of its first date (\code{"stationary"} or \code{"first"}); see the section on simulated samples.
#'   \item control: List with test procedure options used.
#' }
#'
#' @references Dufour, Jean-Marie. 2006. "Monte Carlo tests with nuisance parameters: A general approach to finite-sample inference and nonstandard asymptotics." \emph{Journal of Econometrics} 133 (2): 443-477.
#' @references Rodriguez-Rondon, G., & Dufour, J.-M. 2026a. "Monte Carlo Likelihood-Ratio Tests for Markov Switching Models." \emph{Bank of Canada Staff Working Paper}, No. 2026-23. doi: 10.34989/swp-2026-23.
#' @example /inst/examples/LMCLRTest_examples.R
#' @export
LMCLRTest <- function(Y, p, k0, k1, Z = NULL, control = list()){
  # ----- Set control values
  con <- list(N = 99,
              burnin = 100,
              converge_check = NULL,
              workers = 0,
              mc_seed = NULL,
              init_method = "warmstart",
              transition_constraint_h0 = 0,
              transition_constraint_h1 = 0,
              Z_burnin = "mean",
              sim_start = NULL,
              mdl_h0_control = list(),
              mdl_h1_control = list(),
              use_diff_init_sim = NULL)
  # ----- Perform some checks for controls
  nmsC <- names(con)
  con[(namc <- names(control))] <- control
  if (length(noNms <- namc[!namc %in% nmsC])){
    warning("unknown names in control: ", paste(noNms,collapse=", "))
  }
  con$init_method <- match.arg(con$init_method, c("warmstart", "random"))
  # ----- Perform other checks
  if (is.matrix(Y)){
    q <- ncol(Y)
  }else{
    stop("Observations Y must be a (T x q) matrix.")
  }
  if (k1 <= k0){
    stop("LMCLRTest: k1 must be greater than k0 (received k0 = ", k0, ", k1 = ", k1, ").")
  }
  .check_sim_inputs(Y, Z, con[["Z_burnin"]], "LMCLRTest")
  # ----- Rule for the regime of the first date of each simulated sample
  first_regime <- .resolve_sim_start(con[["sim_start"]], k0, con$burnin, "LMCLRTest")
  # ----- Transition bounds given at the level of the test: each is written into
  # the corresponding model control unless that control states a bound of its
  # own. The controls are then used for the observed fit and, unchanged, for
  # every simulated sample, so the same bound applies on both sides.
  con$mdl_h0_control <- .apply_test_transition_constraint(con$mdl_h0_control, con[["transition_constraint_h0"]], k0, "transition_constraint_h0", "LMCLRTest")
  con$mdl_h1_control <- .apply_test_transition_constraint(con$mdl_h1_control, con[["transition_constraint_h1"]], k1, "transition_constraint_h1", "LMCLRTest")
  # ----- Fit both models to the observed data and compute the observed statistic
  # With sim_start = "first" the regimes of the null fit are ordered by persistence.
  obs <- .lr_observed(Y, p, q, k0, k1, Z, con, "LMCLRTest", canonical = first_regime)
  mdl_h0 <- obs$mdl_h0
  mdl_h1 <- obs$mdl_h1
  con <- obs$con
  LRT_0 <- obs$LRT_0
  # ----- Simulate sample null distribution. Each simulated sample has as many
  # observations as the observed one (see .sim_null_model()), and its fits
  # receive the regressor rows of all dates.
  mdl_sim <- .sim_null_model(mdl_h0, Z, con[["Z_burnin"]], first_regime = first_regime)
  sim_con <- .sim_fit_controls(con, k0, "LMCLRTest")
  mdl_h0_null_cont <- sim_con$h0
  mdl_h1_null_cont <- sim_con$h1
  # ----- Pre-draw innovations for reproducibility when mc_seed is set
  predrawn_eps <- NULL
  predrawn_state_rand <- NULL
  if (!is.null(con$mc_seed)) {
    set.seed(con$mc_seed)
    N_buffer <- ceiling(con$N * 1.5) + 10
    Teps <- mdl_sim$n + con$burnin
    q_dim <- mdl_h0$q
    predrawn_eps <- lapply(seq_len(N_buffer), function(i) matrix(rnorm(Teps * q_dim), Teps, q_dim))
    if (k0 > 1) {
      predrawn_state_rand <- matrix(runif(Teps * N_buffer), Teps, N_buffer)
    }
  }
  # ----- Cap workers at N (no benefit to more workers than simulations)
  if (con$workers > 0 && con$workers > con$N) {
    message("LMCLRTest: capping workers at N = ", con$N,
            " (", con$workers, " requested).")
    con$workers <- con$N
  }
  if (con$workers>0){
    LRN <- LR_samp_dist_par(mdl_sim, k1, con$N, con$burnin, Z, mdl_h0_null_cont, mdl_h1_null_cont,
                              con$workers, seed = con$mc_seed,
                              predrawn_eps = predrawn_eps, predrawn_state_rand = predrawn_state_rand)
  }else{
    LRN <- LR_samp_dist(mdl_sim, k1, con$N, con$burnin, Z, mdl_h0_null_cont, mdl_h1_null_cont,
                          predrawn_eps, predrawn_state_rand)
  }
  # ----- Drop non-finite (failed) draws and check the null distribution is non-empty
  LRN <- LRN[is.finite(LRN)]
  if (length(LRN)==0){
    stop("LMCLRTest: the null distribution could not be simulated (all draws failed even after the re-draw safety); the p-value cannot be computed. Increase 'use_diff_init' or inspect the observed model fit.")
  }
  # ----- Compute p-value (before sorting, so the randomized tie-break in MCpval
  # pairs uniforms with draws in simulation order)
  pval <- MCpval(LRT_0, LRN, "geq")
  # ----- get critical values
  LRN     <- as.matrix(sort(LRN))
  LRN_cv  <- LRN[round(c(0.90,0.95,0.99)*nrow(LRN)),]
  names(LRN_cv)  <- paste0(c("0.90","0.95","0.99"), "%")
  # ----- Organize output
  MCLRTest_output <- list(mdl_h0 = mdl_h0, mdl_h1 = mdl_h1, LRT_0 = LRT_0, LRN = LRN,
                          pval = pval, LRN_cv = LRN_cv,
                          sim_n = mdl_sim$n, sim_start = if (first_regime) "first" else "stationary",
                          control = con)
  class(MCLRTest_output) <- "LMCLRTest"
  return(MCLRTest_output)
}


#' @title MMC nuisance parameter bounds
#'
#' @description This function is used to determine the lower and upper bounds for the MMC LRT parameter search.
#'
#' @param mdl_h0 List with restricted model properties.
#' @param con List with control options provided to MMC LRT procedure. \code{con$eps} may be a scalar, recycled to every coordinate, or a vector of length \code{length(mdl_h0$theta)} giving a different search half-width per parameter, in the same order as \code{names(mdl_h0$theta)}. Every entry must be finite and non-negative; with \code{eps = 0} an interval is widened only by \code{CI_union}, \code{box_include} and \code{box_boundary = "union"}, and when \code{con$type = "GenSA"} a zero entry is nudged to \code{1e-8} (GenSA treats a genuinely zero-width bound as invalid, unlike \code{pso}/\code{GA}). \code{con$phi_low}/\code{con$phi_upp}/\code{con$P_low}/\code{con$P_upp}, if not \code{NULL}, and \code{con$variance_low} (or its earlier name \code{con$variance_constraint}) must all be finite.
#'
#' @return List with \code{theta_low}, vector of parameter lower bounds, and \code{theta_upp}, vector of parameter upper bounds.
#'
#' @keywords internal
#'
#' @references Rodriguez-Rondon, G., & Dufour, J.-M. 2026a. "Monte Carlo Likelihood-Ratio Tests for Markov Switching Models." \emph{Bank of Canada Staff Working Paper}, No. 2026-23. doi: 10.34989/swp-2026-23.
#'
#' @export
MMC_bounds <- function(mdl_h0, con){
  # 'variance_low' is the name of the variance limit; 'variance_constraint' its
  # earlier name in this control list
  if (!is.null(con[["variance_low"]])) con[["variance_constraint"]] <- con[["variance_low"]]
  theta_0   <- mdl_h0$theta
  k0        <- mdl_h0$k
  eps <- .validate_mmc_eps(con$eps, length(theta_0), method = con$type)
  # phi_low and phi_upp: one number for all autoregressive coefficients, or one
  # per coefficient
  n_phi <- if (mdl_h0$p > 0) sum(mdl_h0$theta_phi_ind == 1) else NULL
  con$phi_low <- .validate_box_control(con$phi_low, "phi_low", "MMC_bounds", n = n_phi)
  con$phi_upp <- .validate_box_control(con$phi_upp, "phi_upp", "MMC_bounds", n = n_phi)
  con$P_low   <- .validate_box_control(con$P_low, "P_low", "MMC_bounds")
  con$P_upp   <- .validate_box_control(con$P_upp, "P_upp", "MMC_bounds")
  con$variance_constraint <- .validate_box_control(con$variance_constraint, "variance_constraint", "MMC_bounds", allow_null = FALSE)
  con$variance_constraint <- .validate_variance_low(con$variance_constraint, "MMC_bounds")
  # ----- Interval around the estimate: eps on each side, widened to two
  # standard errors on each side when CI_union is TRUE. A parameter without a
  # finite standard error (a variance at its lower limit, for example) keeps
  # its eps interval; the other parameters are not affected.
  theta_low = theta_0 - eps
  theta_upp = theta_0 + eps
  if (isTRUE(con$CI_union) && !is.null(mdl_h0$theta_se) &&
      length(c(mdl_h0$theta_se)) == length(c(theta_0))){
    se <- c(mdl_h0$theta_se)
    se[!is.finite(se)] <- 0
    theta_low <- pmin(c(theta_low), c(theta_0) - 2*se)
    theta_upp <- pmax(c(theta_upp), c(theta_0) + 2*se)
  }
  # ----- Values and ranges the box must contain ('box_include'), and whether
  # the interval around the estimate stays part of the box ('estim_union')
  box_inc <- .validate_box_include(con$box_include, length(theta_0), nm = names(theta_0))
  est_un <- .validate_estim_union(con$estim_union, length(theta_0), nm = names(theta_0))
  est_un <- .box_resolve_estim_union(est_un, length(con$estim_union) == 1L, box_inc, mdl_h0)
  if (!is.null(box_inc)){
    inc <- .box_apply_include(theta_low, theta_upp, box_inc, est_un, mdl_h0, con)
    theta_low <- inc$theta_low
    theta_upp <- inc$theta_upp
  }
  # ----- Admissible limits
  # a variance interval that reaches zero or below starts at variance_low times
  # the estimate
  sigma_ind <- mdl_h0$theta_var_ind
  if (any(theta_low[sigma_ind==1]<=0)==TRUE){
    theta_low[sigma_ind==1][theta_low[sigma_ind==1]<=0] = theta_0[sigma_ind==1][theta_low[sigma_ind==1]<=0]*con$variance_constraint  
  }
  # transition probabilities stay within [P_low, P_upp]
  if (k0>1){
    P_h0_ind <- mdl_h0$theta_P_ind
    theta_low[P_h0_ind==1][theta_low[P_h0_ind==1]<con$P_low] <- con$P_low
    theta_upp[P_h0_ind==1][theta_upp[P_h0_ind==1]>con$P_upp] <- con$P_upp
  }
  if (mdl_h0$p>0){
    # autoregressive coefficients stay within [phi_low, phi_upp], when given
    phi_ind <- mdl_h0$theta_phi_ind
    if (is.null(con$phi_low)==FALSE){
      theta_low[phi_ind==1] <- pmax(theta_low[phi_ind==1], con$phi_low)
    }
    if (is.null(con$phi_upp)==FALSE){
      theta_upp[phi_ind==1] <- pmin(theta_upp[phi_ind==1], con$phi_upp)
    }
  }
  # ----- Stretch to the boundary (box_boundary = "union"), made after the
  # limits above so that they cannot narrow it: the parameters of the transient
  # regimes cover at least the ranges of boundary_R, and the column of the
  # absorbing regime reaches the boundary (probability 1 of staying). The
  # other parameters keep the intervals built above. MMCLRTest() does not
  # accept P_low > 0 or P_upp < 1 together with this setting.
  if (isTRUE(con$box_boundary == "union")){
    con$boundary_R <- .validate_boundary_R(con$boundary_R, "MMC_bounds")
    if (k0 < 2){
      stop("MMC_bounds: box_boundary = \"union\" requires k0 >= 2 (a one-regime null has no transition matrix, so the boundary face is undefined).")
    }
    blocks <- .mmc_boundary_blocks(mdl_h0)
    # The regimes must be ordered with the absorbing regime (largest estimated
    # probability of staying) last. MMCLRTest() orders them before this call;
    # a fit passed here directly must be ordered with canonicalize_regimes().
    pjj_chk <- diag(matrix(c(theta_0)[as.numeric(mdl_h0$theta_P_ind) == 1], k0, k0))
    if (max(pjj_chk) > pjj_chk[k0]){
      stop("MMC_bounds: box_boundary = \"union\" requires the fit in canonical regime order ",
           "(absorbing regime last -- largest fitted persistence in the final position); ",
           "apply canonicalize_regimes() first.")
    }
    R  <- .mmc_R_ranges(mdl_h0, con$boundary_R)
    bnd <- .box_stretch_boundary(theta_low, theta_upp, theta_0, blocks, R, con$variance_constraint)
    theta_low <- bnd$theta_low
    theta_upp <- bnd$theta_upp
  }
  # ----- Final checks: requested values inside the box, finite limits, no
  # lower limit above its upper limit, estimate inside the box
  .box_final_checks(theta_0, theta_low, theta_upp, box_inc, est_un)
  mmc_bounds <- list(theta_low = as.numeric(theta_low), theta_upp = as.numeric(theta_upp))
  return(mmc_bounds)
}




#' @title Maximized Monte Carlo Likelihood Ratio Test
#'
#' @description This function performs the Maximized Monte Carlo likelihood ratio 
#' test (MMC-LRT) proposed in Rodriguez-Rondon & Dufour (2026a).
#' 
#' @param Y  Series to be tested. Must be a (\code{T x q}) matrix  where T is the number of time observations and q is the number of variables.
#' @param p  Number of autoregressive lags. Must be greater than or equal to 0. 
#' @param k0 Number of regimes under null hypothesis. Must be greater than or equal to 1.
#' @param k1 Number of regimes under alternative hypothesis. Must be greater than \code{k0}.
#' @param Z  Exogenous regressors. Optional input and default is NULL. When used, it should be a (\code{T x qz}) matrix with one row per observation of \code{Y}, where T is the number of time observations and qz is the number of exogenous variables.
#' @param control List of settings. The entries are described briefly here; the sections after \sQuote{Value} explain when to change them.
#' \itemize{
#'   \item N: Number of simulated samples at each parameter value. Default is \code{99}. The smallest p-value the test can report is \code{1/(N + 1)}.
#'   \item burnin: Number of values simulated before each sample and discarded. Default is \code{100}. It must be \code{0} with \code{box_boundary}. See \sQuote{Simulated samples}.
#'   \item Z_burnin: \code{"mean"} (the default) or \code{"first"}: the value of the regressors \code{Z} during the burn-in of each simulated sample. See \sQuote{Simulated samples}.
#'   \item sim_start: \code{"stationary"} (the default) or \code{"first"}: the rule for the regime of the first date of each simulated sample when \code{k0 > 1}. \code{"first"} requires \code{burnin = 0}. See \sQuote{Simulated samples}.
#'   \item mdl_h0_control, mdl_h1_control: Lists of settings for the fits of the null model (\code{k0} regimes) and of the alternative model (\code{k1} regimes); see \code{\link{ARmdl}}, \code{\link{VARmdl}}, \code{\link{HMmdl}}, \code{\link{MSARmdl}} and \code{\link{MSVARmdl}} for the entries.
#'     Default is \code{list(getSE = TRUE)} for both; a list given here keeps \code{getSE = TRUE} unless it says otherwise. See \sQuote{Model settings}.
#'   \item use_diff_init_sim: Optional whole number of at least 1: number of random starting values for the fits of the simulated samples. Default is \code{NULL}, which keeps \code{use_diff_init} of the model settings. See \sQuote{Model settings}.
#'   \item init_method: \code{"warmstart"} (the default) or \code{"random"}: whether the alternative model is also started from values built from the fit of the null model. See \sQuote{Model settings}.
#'   \item transition_constraint_h0, transition_constraint_h1: Lower bound on every transition probability of the fit of the null and of the alternative model, on the observed sample and on every simulated sample.
#'     A number of at least \code{0}, and below \code{1/k} for a model with \code{k} regimes; \code{0} (the default) means no bound. See \sQuote{Model settings}.
#'   \item converge_check: \code{"null"}, \code{"alt"}, \code{"both"} or \code{NULL} (the default): which fits to the observed sample must have converged. A fit that has not converged is then an error. \code{NULL} checks nothing.
#'   \item eps: Half-width of the interval around the estimate of each parameter: one number for all parameters, or one per parameter. Finite and at least \code{0}. Default is \code{0.1}. See \sQuote{The search box}.
#'   \item CI_union: Logical. If \code{TRUE} (the default), the interval of a parameter is widened to two standard errors on each side of the estimate when that is wider. See \sQuote{The search box}.
#'   \item phi_low, phi_upp: Optional lower and upper limits of the autoregressive coefficients in the box: one number, or one per coefficient. Default is \code{NULL} (no limit).
#'   \item P_low, P_upp: Lower and upper limits of the transition probabilities in the box. Default is \code{0} and \code{1}.
#'   \item variance_low: Fraction, between 0 and 1, of the estimate at which the interval of a variance starts when it would otherwise reach zero or below. Default is \code{0.01}. See \sQuote{The search box}.
#'   \item variance_constraint: Earlier name of \code{variance_low} in this list, still accepted; giving both names with different values is an error.
#'     It is a different setting from \code{variance_constraint} in the model settings, which bounds the variances during estimation.
#'   \item stationary_constraint: Logical. If \code{TRUE} (the default), a parameter value whose autoregressive part is not stationary is excluded from the search. See \sQuote{The search box}.
#'   \item box_include: Optional values or ranges that the box must contain, one per parameter of the null model. Default is \code{NULL}. See \sQuote{The search box}.
#'   \item estim_union: Logical, or a logical vector with one entry per parameter. Where it is \code{FALSE} and \code{box_include} gives a range, the interval of the parameter is exactly that range. Default is \code{TRUE}. See \sQuote{The search box}.
#'   \item box_match_constraints: Logical. If \code{TRUE}, the stationarity margin of the fit of the null model (\code{stationarity_constraint} in \code{mdl_h0_control}; one series only) also limits the box. Default is \code{FALSE}. See \sQuote{The search box}.
#'   \item box_boundary: \code{NULL} (the default), \code{"union"} or \code{"face"}: search sets for a null model with an absorbing regime. See \sQuote{Boundary of the parameter space}.
#'   \item boundary_R: List of ranges used with \code{box_boundary}, with entries \code{mu_mult} (default \code{5}), \code{sigma_mult} (default \code{4}) and \code{p_range} (default \code{c(0.05, 0.95)}). Default is \code{NULL}, which uses these values. See \sQuote{Boundary of the parameter space}.
#'   \item type: Optimizer used for the search: \code{"pso"} (the default), \code{"GenSA"} or \code{"GA"}. See \sQuote{The search}.
#'   \item maxit: Budget of the search. Default is \code{50}. Its meaning depends on \code{type}; see \sQuote{The search}.
#'   \item threshold_stop: P-value at which the search stops. Default is \code{1}, so the search stops early only at a p-value of 1. See \sQuote{The search}.
#'   \item optim_control: List of further settings passed to the optimizer (see \code{\link[pso]{psoptim}}, \code{\link[GenSA]{GenSA}}, \code{\link[GA]{ga}}). Default is \code{list()}. See \sQuote{The search}.
#'   \item lambda: Positive number. A parameter value excluded from the search receives \code{-lambda} in place of a p-value, so it is never the maximum. Default is \code{100}.
#'   \item silence: Logical. If \code{TRUE}, the progress of the optimizer and the messages of this function are not printed; warnings still are. Default is \code{FALSE}.
#'   \item crn: Logical. If \code{TRUE} (the default), the fits use the same random starting values at every parameter value of the search. See \sQuote{Random numbers and reproducibility}.
#'   \item mc_seed: Optional whole number. When given, the result is reproducible. Default is \code{NULL}. See \sQuote{Random numbers and reproducibility}.
#'   \item workers: Number of R processes that share the simulations; \code{0} (the default) runs them in the current session. A number above \code{N} is reduced to \code{N}, with a message unless \code{silence = TRUE}.
#' }
#'
#'
#' @section The search box:
#' The maximized Monte Carlo p-value is the largest Monte Carlo p-value over a box of values of the parameters of the null model. Each parameter has an interval: its estimate plus or minus \code{eps}. With \code{CI_union = TRUE} the interval is widened to two standard errors on each side where that is wider, so standard errors are then computed for the fits (a model setting \code{getSE = FALSE} is changed, with a warning). A parameter without a finite standard error (for example a variance at its lower bound in the estimation) keeps the \code{eps} interval, so with \code{eps = 0} it is held at its estimate.
#'
#' Limits are then applied. The interval of a variance that would reach zero starts at \code{variance_low} times the estimate; transition probabilities stay within \code{P_low} and \code{P_upp}, and autoregressive coefficients within \code{phi_low} and \code{phi_upp}. A limit that leaves the estimate outside its interval (except for a parameter with \code{estim_union = FALSE}, below), or that excludes a value or range requested in \code{box_include}, is an error. Inside the box, a value is used only if it satisfies the restrictions of the model: a stationary autoregressive part when \code{stationary_constraint = TRUE}, columns of the transition matrix that sum to 1, and positive definite covariance matrices.
#'
#' \code{box_include} gives values or ranges that the box must contain: a vector with one value per parameter, or a matrix with two rows (lower and upper end) and one column per parameter; \code{NA} leaves a parameter alone. The main use is a null model with a unit root: set \code{stationary_constraint = FALSE} and include the unit-root value of the autoregressive coefficients (\code{1} when \code{p = 1}; for \code{p > 1}, coefficients that sum to 1, such as the autoregressive entries of \code{theta_fix} returned by \code{\link{aURfixLMCTest}}), keeping the box narrow above it.
#'
#' With \code{estim_union = FALSE}, the interval of a parameter that has a range in \code{box_include} is exactly that range, and the estimate may lie outside the box; a single value in place of a range fixes the parameter. The guarantee of the test for that parameter then rests on its true value lying in the stated range. Use it for a parameter whose estimate does not become reliable as the sample grows, such as the coefficient of a dummy for a single date.
#'
#' Constraints in the model settings restrict the fits, not the box. With \code{box_match_constraints = TRUE}, a stationarity margin set for the fit of the null model also limits the box; use it when the margin is meant to define the null model itself. A transition bound never limits the box; use \code{P_low} and \code{P_upp} for that. To search the transition probabilities over all of [0, 1], give \code{eps} as a vector with \code{1} at every entry of their column.
#'
#' Vectors and matrices given per parameter (\code{eps}, \code{box_include}, \code{estim_union}) follow the order of \code{names(mdl_h0$theta)}. The transition probabilities are its last \code{k0 * k0} entries, column by column (the entry named \code{p_12} is in row 2, column 1). One entry of each column is computed from the others, so with \code{k0 >= 3} many values of a wide box are not valid and are skipped, which uses part of \code{maxit}.
#'
#' \code{summary()} prints the box that was searched.
#'
#' @section Boundary of the parameter space:
#' A null model with \code{k0 >= 2} regimes may have an absorbing regime, one that is never left once entered. Such a value lies on the boundary of the parameter space, and \code{box_boundary} gives search sets that contain it. The regimes of the fit of the null model are first ordered by increasing probability of staying (see \code{\link{canonicalize_regimes}}), so that the candidate absorbing regime is the last one, and every simulated sample starts in the first regime with no burn-in. \code{box_boundary} requires \code{k0 >= 2}, \code{burnin = 0}, \code{P_low = 0} and \code{P_upp = 1}.
#'
#' With \code{"union"}, the ordinary box is stretched: the parameters of the regimes before the last cover at least the ranges of \code{boundary_R}, and the last regime reaches probability 1 of staying. One search runs over the stretched box. With \code{"face"}, the search is on the boundary itself: the probability of staying in the last regime is fixed at 1, the parameters of the other regimes vary over the ranges of \code{boundary_R}, and every other parameter is held at its estimate. The p-value at the estimate moved to the boundary is then reported as \code{pval_proj} in place of \code{pval_0}. With \code{"face"}, \code{box_include} and \code{estim_union = FALSE} are errors; if no sample can be simulated at the estimate moved to the boundary, the function stops with an error of class \code{"MSTest_face_unsimulable"} (in a simulation study, record such a sample rather than drawing a new one).
#'
#' The ranges of \code{boundary_R} are computed from the observed sample: the mean of each regime before the last lies within \code{mu_mult} standard deviations of the sample mean, its variance is at most \code{sigma_mult} times the sample variance, and its transition probabilities lie within \code{p_range}. The test can reject too often when the true parameters lie outside these ranges, so widen them rather than narrow them.
#'
#' @section The search:
#' The observed statistic is computed once; only the simulated samples change with the parameter value. Before the search, the p-value at the estimate is computed (\code{pval_0}, a local Monte Carlo p-value computed as by \code{\link{LMCLRTest}} but with the random numbers of this function, so it can differ from the value of \code{LMCLRTest}); the reported \code{pval} is never below it.
#'
#' If \code{pval_0} (\code{pval_proj} with \code{"face"}) is at least \code{threshold_stop} the search is skipped; otherwise it ends once a value reaches \code{threshold_stop}. In both cases \code{pval} is a lower bound on the maximized p-value, which does not change a decision not to reject at a level below \code{threshold_stop}. For a test at level \code{alpha}, a \code{threshold_stop} slightly above \code{alpha} saves time without changing the decision.
#'
#' \code{maxit} limits the number of p-values computed, each of which simulates \code{N} samples. Under \code{"pso"} it is the number of evaluations, but its first set of \code{floor(10 + 2 * sqrt(d))} points, \code{d} being the number of parameters searched, is always evaluated. Under \code{"GenSA"} it is the number of calls, which GenSA can exceed when many parameters are searched. Under \code{"GA"} it is the number of generations, with a population of 10 unless \code{optim_control} gives another, so about \code{10 * maxit} evaluations. The output \code{optim_diagnostics} reports the number of evaluations made. \code{optim_control} is passed to the optimizer, except for the settings that this function sets itself (bounds, budget, stopping value and printing).
#'
#' @section Random numbers and reproducibility:
#' The errors of the simulated samples (and, with \code{k0 >= 2}, the uniform numbers that drive the regime paths) are drawn once, before the search, and used again at every parameter value (Dufour, 2006), so that the p-values at two parameter values differ only through the parameters. With \code{crn = TRUE}, the random starting values of the fits are also the same at every parameter value; the p-value is then a fixed function of the parameter value during the search.
#'
#' With \code{mc_seed}, the result is reproducible. Without it, all random numbers come from the current state of R's generator, so \code{set.seed()} before the call also makes the result reproducible. GenSA takes its own random numbers from its own fixed seed (entry \code{seed} of \code{optim_control}), not from R's generator; \code{mc_seed} still changes its result through the simulated samples.
#'
#' @section Model settings:
#' \code{mdl_h0_control} and \code{mdl_h1_control} are used for the fits to the observed sample and to every simulated sample; for the simulated samples no standard errors are computed, and \code{use_diff_init_sim}, when given, replaces \code{use_diff_init}. More starting values give fewer negative statistics and take longer.
#'
#' Restrictions stated for the null model and not for the alternative are carried over to the alternative, so that the null model is nested in it (with a warning, unless the value carried over is the default of the model settings): a mean or variance that does not switch (\code{msmu}, \code{msvar}), the stationarity margin (\code{stationarity_constraint}), and, when \code{k0 >= 2}, the variance bounds (\code{variance_constraint}, \code{variance_constraint_upp}, \code{variance_constraint_rule}). To fit the alternative differently, state the setting in \code{mdl_h1_control}.
#'
#' \code{transition_constraint_h0} and \code{transition_constraint_h1} are written into the model settings that do not state a transition bound themselves; a bound in the model settings takes precedence. Transition bounds are not carried over from the null to the alternative. With \code{k0 = 1} the null model is nested in the alternative whatever the bound. With \code{k0 >= 2} and \code{k1 = k0 + m}, it is nested when \code{(m + 1) * transition_constraint_h1 <= transition_constraint_h0} (which includes no bound on either model) and every parameter that switches under the null may switch under the alternative. Otherwise the statistic can be negative in a finite sample (see \sQuote{The likelihood ratio statistic}).
#'
#' With \code{init_method = "warmstart"}, the alternative is also started from values built from the fit of the null model (see \code{\link{warmstart_theta}}), in addition to its random starting values, on the observed sample and on every simulated sample. With \code{"random"}, only random starting values are used.
#'
#' @section Simulated samples:
#' Each simulated sample is generated from the null model at the parameter value considered (the estimate, for the local Monte Carlo p-value); no observed value of the series enters it. It has as many observations as the observed sample, and both models are fitted to it as they are to the observed sample. The regressors \code{Z} keep their observed values. The first \code{burnin} values are discarded; use a larger \code{burnin} when the autoregressive coefficients are close to a unit root. With \code{k0 > 1}, the regime of the first date is drawn from the stationary distribution of the transition matrix (see \code{\link{limP}}).
#' With \code{sim_start = "first"} the regimes of the fitted null are first put in order of persistence with \code{\link{canonicalize_regimes}} (smallest \code{P[j,j]} first, so an absorbing regime is last), the returned \code{mdl_h0} has that order, and every simulated sample starts in the first regime: with lags, the first \code{p} dates are in it; without lags, the regime of the first date is drawn as a transition out of it. In \code{MMCLRTest} the order is fixed by the fitted null and is the same at every candidate.
#' This setting requires \code{burnin = 0} and is meant for a null with an absorbing regime, where a stationary start would place the path in the absorbing regime from the first date. For a null without an absorbing regime keep the default: the simulated samples would start in a fixed regime while the observed series does not. \code{MMCLRTest} with \code{box_boundary} always uses it. The outputs \code{sim_n} and \code{sim_start} give the length of the samples and the rule for the first regime.
#'
#' \code{Z_burnin} sets the regressors during the burn-in. With \code{"mean"} they sit at their mean, so the regressor term is zero; this suits a regressor that varies over time. With \code{"first"} they are held at their value on the first date, which suits step dummies and other regressors that are constant at the start of the sample. The setting has no effect without regressors, when \code{p = 0}, or when \code{burnin = 0}.
#'
#' @section The likelihood ratio statistic:
#' When the null model is nested in the alternative, the likelihood ratio statistic cannot be negative, so a negative computed value comes from the optimization or from settings under which the null is not nested. The observed statistic and every simulated statistic are set to 0 when negative, by the same rule; a warning reports values below \code{-1e-6}, for the observed statistic and for the simulated ones. With \code{k0 >= 2}, the log-likelihood of the null model is replaced by that of the one-regime model fitted to the same sample when the latter is larger, on the observed sample and on every simulated sample; \code{LRT_0} can therefore differ from \code{-2 * (mdl_h0$logLike - mdl_h1$logLike)}. Ties between the observed and the simulated statistics are broken at random (see \code{\link{MCpval}}).
#'
#' The regime variances are bounded below during estimation (\code{variance_constraint} of the model settings), because the likelihood of a switching model is otherwise unbounded. The statistic is therefore a ratio of constrained likelihoods, computed by the same rule for the observed and the simulated samples, which is what the Monte Carlo p-value requires.
#'
#' @return List of class \code{MMCLRTest} (\code{S3} object) with elements including:
#' \itemize{
#'   \item mdl_h0: List with restricted model attributes.
#'   \item mdl_h1: List with unrestricted model attributes.
#'   \item mdl_h0_mmc: List describing the parameter value at which the maximized Monte Carlo p-value is attained (or, when \code{box_boundary = "face"}, the boundary projection): \code{theta} (the parameter value, also returned as \code{theta_h0}), \code{logLike} (the log-likelihood of the null model there) and \code{note}. This value is not an estimate, so no standard errors or fitted quantities are reported for it; the null estimate and its standard errors are in \code{mdl_h0}. To simulate from it, use \code{simuMdl(mdledit(mdl_h0, theta_h0, p, q, k0, exog), p, q, k0, burnin, exog)}, where \code{q} is the number of series, \code{exog} is \code{TRUE} when \code{Z} was supplied, and \code{burnin} is the burn-in length (\code{control$burnin}).
#'     This gives a sample from the model at that parameter value with as many observations as the fit used (the
#'     sample length minus \code{p}). The samples simulated inside the test are as long as the observed sample
#'     (\code{sim_n}) and are not returned. The recipe also draws the first regime from the stationary distribution and keeps the regressor term at zero during the burn-in, so with \code{box_boundary} or \code{Z_burnin = "first"} it differs from the simulation used inside the test.
#'   \item mdl_h1_mmc: List with unrestricted model attributes (same as \code{mdl_h1}).
#'   \item LRT_0: Value of test statistic from observed data.
#'   \item pval: Maximized p-value of the Maximized Monte Carlo Likelihood Ratio Test.
#'   \item theta_h0: Parameter value of the null model at which the reported \code{pval} was computed: the best point of the search, or the reference point (the estimate, or its projection on the boundary with \code{box_boundary = "face"}) when the search is skipped by \code{threshold_stop} or when the p-value at the reference point is larger than the best p-value of the search.
#'   \item theta_h1: Parameter vector of the unrestricted model.
#'   \item control: List with test procedure options used.
#'   \item mmc_optimout: Optimization output object returned by the selected optimizer (\code{pso}, \code{GenSA}, or \code{GA}). For \code{k0 >= 2} the search itself runs over a reduced parameter vector (the transition matrix contributes only its free entries), and the optimizer's reported solution (\code{$par} for \code{pso}/\code{GenSA}, \code{@solution} for \code{GA}) is mapped back to the full \code{theta} coordinates used everywhere else in the return value; other diagnostic fields inside \code{mmc_optimout} (e.g. \code{pso}'s \code{trace.stats$x}, \code{GenSA}'s \code{trace.mat}) are left in the reduced search coordinates.
#'     When the search is skipped by \code{threshold_stop}, it is instead a list with \code{early_stop = TRUE} and a \code{message}.
#'   \item pval_0: Monte Carlo p-value at the initial (estimated) nuisance parameter values \code{theta_0} -- the Local MC point of the search. Present for every estimate-centered search; the reported \code{pval} satisfies \code{pval >= pval_0} by construction (enforced directly, not merely relied on from the optimizer's own search). With \code{box_boundary = "face"} the fitted point lies outside the searched set, so this field is replaced by \code{pval_proj}: the evaluation at the unclamped boundary projection of the fitted parameters (reported as \code{theta_face_proj}), with \code{pval >= pval_proj} enforced the same way.
#'   \item theta_low, theta_upp: Lower and upper limits of the box of nuisance parameters that was searched, one named entry per parameter of the null model. The p-value is maximized over this box subject to the restrictions on the parameters: stationarity (if imposed), columns of the transition matrix summing to 1, and positive definite covariance matrices. \code{summary()} prints the box.
#'   \item sim_n, sim_start: Number of observations of each simulated sample (equal to that of the observed sample) and
#'     the rule for the regime of its first date (\code{"stationary"}, or \code{"first"} with \code{box_boundary} or \code{sim_start = "first"});
#'     see the section on simulated samples.
#'   \item optim_diagnostics: List with \code{type} (the optimizer, or \code{"early_stop"} when the search ended
#'     because of \code{threshold_stop}: either it was skipped, since the p-value at the starting point already met
#'     the threshold, or it ran and stopped once a candidate met it; in both cases the reported \code{pval} is a
#'     lower bound on the maximized p-value, which does not affect the decision not to reject at any level below
#'     \code{threshold_stop}; the optimizer used is in \code{control$type}, and \code{feval} tells whether a search
#'     ran), \code{convergence} (the exit code of pso, the number of generations run by GA, and \code{NA} under GenSA or when the search was skipped), \code{feval} (exact number of
#'     objective evaluations, counted directly), \code{optimizer_feval} (the optimizer's own reported call count
#'     where one exists, as a cross-check), \code{pd_penalty_hits} (number of candidates excluded because an
#'     assembled regime covariance was not positive definite; \code{NA} for univariate models),
#'     \code{margin_penalty_hits} (number of candidates excluded by the stationarity-margin gate of
#'     \code{box_match_constraints}; \code{NA} when no margin is in force), and \code{evaluated_range}
#'     (per-coordinate min/max of the candidates the optimizer evaluated, in the reduced search coordinates, named by
#'     the searched positions; \code{NULL} when the search was skipped by \code{threshold_stop}).
#'   \item boundary_mode, absorbing_regime, theta_face_proj, seed_repair: Present only when \code{box_boundary} is used -- the mode, the absorbing regime's index after canonical labeling (always \code{k0}), and (face mode) the unclamped boundary projection whose evaluation is \code{pval_proj} together with \code{seed_repair} (whether the clamped search seed's transient covariance needed the positive-definiteness repair, and the off-diagonal shrinkage factor applied). With \code{box_boundary} set, \code{mdl_h0} is returned in canonical regime order (see \code{\link{canonicalize_regimes}}).
#' }
#'
#' @references Dufour, Jean-Marie. 2006. "Monte Carlo tests with nuisance parameters: A general approach to finite-sample inference and nonstandard asymptotics." \emph{Journal of Econometrics} 133 (2): 443-477.
#' @references Rodriguez-Rondon, G., & Dufour, J.-M. 2026a. "Monte Carlo Likelihood-Ratio Tests for Markov Switching Models." \emph{Bank of Canada Staff Working Paper}, No. 2026-23. doi: 10.34989/swp-2026-23.
#' @example /inst/examples/MMCLRTest_examples.R
#' @export
MMCLRTest <- function(Y, p, k0, k1, Z = NULL, control = list()){
  # ----- Settings: defaults, values given by the user, checks before estimation
  set <- .mmc_settings(Y, Z, p, k0, k1, control)
  con <- set$con
  q <- set$q
  sc_delta <- set$sc_delta
  margin_active <- set$margin_active
  # ----- Fit both models to the observed data and compute the observed statistic.
  # The statistic is computed once and held fixed during the search (Dufour 2006,
  # eq. 4.22); only the simulated null distribution varies with the candidate.
  # The boundary procedures, and sim_start = "first", order the regimes of the
  # null fit by persistence and start every simulated sample in the first one.
  first_regime <- set$first_regime
  obs <- .lr_observed(Y, p, q, k0, k1, Z, con, "MMCLRTest", canonical = first_regime)
  mdl_h0 <- obs$mdl_h0
  mdl_h1 <- obs$mdl_h1
  con <- obs$con
  LRT_0 <- obs$LRT_0
  theta_0 <- mdl_h0$theta
  # ----- Search box. With box_boundary = "face" the box is the boundary face:
  # the parameters of the transient regimes vary over the ranges of boundary_R
  # and every other parameter is held fixed. Otherwise the box is built around
  # the estimate by MMC_bounds().
  is_face <- isTRUE(con$box_boundary == "face")
  if (is_face){
    blocks <- .mmc_boundary_blocks(mdl_h0)
    R <- .mmc_R_ranges(mdl_h0, con$boundary_R, fn_name = "MMCLRTest")
    fb <- .mmc_face_bounds(mdl_h0, con, blocks, R)
    theta_low <- fb$theta_low
    theta_upp <- fb$theta_upp
    pinned_idx  <- fb$pinned_idx
    pinned_vals <- fb$pinned_vals
  } else {
    mmc_bounds <- MMC_bounds(mdl_h0, con)
    theta_low <- mmc_bounds$theta_low
    theta_upp <- mmc_bounds$theta_upp
    fb <- NULL
    pinned_idx  <- integer(0)
    pinned_vals <- numeric(0)
  }
  # ----- The vector the optimizer searches over, and its starting point
  sv <- .mmc_search_vector(theta_0, theta_low, theta_upp, mdl_h0, k0, is_face, fb, pinned_idx)
  mmc_rp <- sv$rp
  reduced_idx <- sv$reduced_idx
  start_moved <- sv$start_moved
  theta_0_search <- sv$par
  theta_low_search <- sv$lower
  theta_upp_search <- sv$upper
  # ----- Model controls for the fits of the simulated samples
  sim_con <- .sim_fit_controls(con, k0, "MMCLRTest")
  mdl_h0_null_cont <- sim_con$h0
  mdl_h1_null_cont <- sim_con$h1
  # ----- Model used for simulation: samples of the same length as the observed
  # one, with the regressor rows of all dates (see .sim_null_model()).
  exog <- !is.null(Z)
  mdl_sim <- .sim_null_model(mdl_h0, Z, con[["Z_burnin"]], first_regime = first_regime)
  # ----- Internal seeds and the innovations drawn once for the whole search
  pre <- .mmc_predraw(con, mdl_h0, k0)
  need_early_seeds <- pre$need_early_seeds
  internal_seeds <- pre$internal_seeds
  predrawn_eps <- pre$eps
  predrawn_state_rand <- pre$state_rand
  # ----- No more workers than simulated samples
  if (con$workers > 0 && con$workers > con$N) {
    if (!isTRUE(con$silence))
      message("MMCLRTest: capping workers at N = ", con$N,
              " (", con$workers, " requested).")
    con$workers <- con$N
  }
  # ----- Workers: one cluster for the whole search, started before the p-value
  # at the starting point so that this evaluation and those of the optimizer use
  # the same workers. With crn = TRUE the worker streams are set again at every
  # evaluation; the streams set here matter only with crn = FALSE.
  if (con$workers > 0) {
    .MSTest_cluster_env$cl <- parallel::makePSOCKcluster(con$workers)
    parallel::clusterEvalQ(.MSTest_cluster_env$cl, library(MSTest))
    parallel::clusterSetRNGStream(.MSTest_cluster_env$cl, iseed = internal_seeds[2L])
    on.exit({
      parallel::stopCluster(.MSTest_cluster_env$cl)
      .MSTest_cluster_env$cl <- NULL
    }, add = TRUE)
  }
  # ----- Common random numbers (crn = TRUE): the same random starting values
  # of the fits at every candidate (see .mmc_crn_wrap()).
  crn_seed <- if (isTRUE(con$crn)) internal_seeds[3L] else NA_integer_
  obj_min <- .mmc_crn_wrap(MMCLRpval_fun_min, con$crn, crn_seed)   # pso / GenSA (minimize the negative p-value)
  obj_max <- .mmc_crn_wrap(MMCLRpval_fun, con$crn, crn_seed)       # GA (maximize the p-value), and the starting point
  # ----- Objective function seen by the optimizer: the p-value function with
  # checks added around it. At each candidate, in this order: the candidate is
  # recorded; with several regimes the full parameter vector is rebuilt from the
  # search vector; a candidate outside the stationarity margin is rejected
  # (box_match_constraints); a candidate covariance matrix that is not positive
  # definite is rejected (several series); then the p-value is simulated. A rejected
  # candidate gets the penalty lambda and uses no random numbers. mmc_rec holds
  # the record and the counts of rejections.
  mmc_rec <- new.env(parent = emptyenv())
  mmc_rec$n <- 0L; mmc_rec$X <- list(); mmc_rec$v <- numeric(0); mmc_rec$pd_hits <- 0L; mmc_rec$margin_hits <- 0L
  mmc_rec$pd_active <- q > 1
  mmc_rec$margin_active <- margin_active
  search_objective <- function(objfn, penalty){
    if (mmc_rec$pd_active){
      sig_pos <- which(as.numeric(mdl_h0$theta_sig_ind) == 1)
      Nsig <- q * (q + 1) / 2
      psd_blocks <- split(sig_pos, rep(seq_len(length(sig_pos) / Nsig), each = Nsig))
      objfn <- .mmc_admissible_wrap(objfn, psd_blocks, q, penalty, mmc_rec)
    }
    if (margin_active){
      phi_pos <- which(as.numeric(mdl_h0$theta_phi_ind) == 1)
      objfn <- .mmc_margin_wrap(objfn, phi_pos, 1 - sc_delta, penalty, mmc_rec)
    }
    if (k0 > 1){
      objfn <- .mmc_reduced_wrap(objfn, reduced_idx, mmc_rp$derived_full_idx,
                                 mmc_rp$pos_mat, length(theta_0), theta_low, theta_upp,
                                 con$P_low, con$P_upp, penalty_value = penalty,
                                 pinned_idx = pinned_idx, pinned_vals = pinned_vals)
    }
    .mmc_record_wrap(objfn, mmc_rec)
  }
  obj_min_search <- search_objective(obj_min, con$lambda)       # pso and GenSA minimize: penalty +lambda
  obj_max_search <- search_objective(obj_max, -(con$lambda))    # GA maximizes: penalty -lambda
  # ----- P-value at the reference point, before the search (p_ref). The
  # reference point is the estimate, and p_ref is then the Local Monte Carlo
  # p-value (pval_0). It must exist: the estimate is never penalized inside the
  # p-value function, so a null distribution that cannot be simulated there
  # would give the optimizer a non-finite value. With crn = TRUE the evaluation
  # uses the same random numbers and workers as the search, so the reported
  # p-value is never below it. It is computed before the optimizer's seed is set.
  ref_workers <- if (isTRUE(con$crn)) con$workers else 0L
  # With box_boundary = "face" the reference point is the estimate with the
  # absorbing column set exactly to the boundary (the point aBfixLMCTest() also
  # uses); it need not lie in the box, and it is not counted as a search
  # evaluation.
  ref_point <- if (is_face) fb$proj_unclamped else theta_0
  p_ref <- obj_max(ref_point, mdl_sim, k1, LRT_0, con$N, con$burnin, ref_workers, con$lambda,
                    con$stationary_constraint, mdl_h1$control$thtol, Z, exog,
                    mdl_h0_null_cont, mdl_h1_null_cont, predrawn_eps, predrawn_state_rand)
  if (is_face && is.finite(p_ref) && p_ref < 0){
    # This point can be penalized. The error has its own class so that a
    # simulation study can record the replication; drawing a new sample
    # instead would select on samples for which the point can be simulated.
    stop(errorCondition(
      "MMCLRTest: the evaluation at the boundary face projection was penalized (its null distribution failed even after the re-draw safety, or it violated a constraint), so the face-mode p-value is not defined for this fit. Record this outcome rather than redrawing the sample.",
      class = "MSTest_face_unsimulable"))
  }
  if (!is.finite(p_ref)) {
    stop("MMCLRTest: the null distribution could not be simulated at the initial parameter values (theta_0); the MMC p-value cannot be computed. Increase 'use_diff_init' or inspect the observed model fit.")
  }
  # ----- Seed of the optimizer's own random numbers (pso, GA; GenSA has none).
  # Not set when mc_seed is NULL, crn = FALSE and workers = 0: the run then
  # continues the random numbers of the calling script, as in version 0.1.9.
  if (need_early_seeds) set.seed(internal_seeds[1L])
  # is_early_stop is kept apart from mmc_out, whose type depends on the optimizer.
  is_early_stop <- FALSE
  if (p_ref >= con$threshold_stop){
    # The p-value at the reference point already reaches threshold_stop, so
    # the search cannot change the decision and is skipped. The reported
    # p-value and parameter are those of the reference point.
    theta   <- ref_point
    pval    <- p_ref
    ref_desc <- if (is_face) "the boundary face projection (pval_proj >= threshold_stop)" else "theta_0 (pval_0 >= threshold_stop)"
    mmc_out <- list(early_stop = TRUE,
                    message = paste0("threshold_stop reached at ", ref_desc, "; nuisance-parameter search skipped."))
    is_early_stop <- TRUE
    if (!isTRUE(con$silence)) message("MMCLRTest: threshold_stop reached at ", if (is_face) "the boundary face projection" else "theta_0", "; skipping the nuisance-parameter search.")
  }else{
    opt <- .mmc_run_optimizer(con, theta_0_search, theta_low_search, theta_upp_search,
                              obj_min_search, obj_max_search,
                              mdl_h0 = mdl_sim, k1 = k1, LRT_0 = LRT_0, N = con$N, burnin = con$burnin, workers = con$workers,
                              lambda = con$lambda, stationary_constraint = con$stationary_constraint,
                              thtol = mdl_h1$control$thtol, Z = Z, exog = exog, mdl_h0_control = mdl_h0_null_cont,
                              mdl_h1_control = mdl_h1_null_cont,
                              predrawn_eps = predrawn_eps, predrawn_state_rand = predrawn_state_rand)
    theta   <- opt$theta
    pval    <- opt$pval
    mmc_out <- opt$out
    con["optim_control"] <- list(opt$optim_control)   # keeps the entry when it is NULL
  }
  # ----- Back to the full parameter vector. Traces kept inside mmc_out by the
  # optimizer stay in search coordinates.
  if (k0 > 1 && !is_early_stop){
    theta <- .mmc_reassemble_theta(theta, reduced_idx, mmc_rp$derived_full_idx, mmc_rp$pos_mat, length(theta_0),
                                   pinned_idx, pinned_vals)
    if (con$type %in% c("pso", "GenSA")) mmc_out$par <- theta
    if (con$type == "GA") mmc_out@solution <- matrix(theta, nrow = 1)
  } else {
    theta <- as.numeric(theta)
  }
  # ----- Reported p-value and parameter. The maximized p-value is at least
  # p_ref; this is imposed here and not left to the optimizer. When p_ref is
  # strictly larger than the best p-value of the search, the reference point is
  # the reported parameter, so that the reported p-value is the one computed at
  # the reported parameter. This happens when the reference point lies outside
  # the box (face mode, or an estimate outside the box under
  # estim_union = FALSE), or with crn = FALSE, where the search can obtain a
  # smaller p-value at the estimate than p_ref.
  if (!is_early_stop && p_ref > pval){
    theta <- ref_point
  }
  pval <- max(pval, p_ref)
  if (pval < 0){
    stop("MMCLRTest: the nuisance-parameter search evaluated no admissible candidate (every candidate violated the transition-matrix or stationarity constraint, or could not be simulated), so no p-value is defined. Check that the search bounds admit the null model's parameter values.")
  }
  # The reported p-value must belong to the reported parameter vector.
  if (!all(is.finite(theta))){
    stop("MMCLRTest: the nuisance-parameter search returned a non-finite parameter vector, so the reported p-value would not correspond to it.")
  }
  if (k0>1){
    P_returned <- matrix(as.numeric(theta)[as.numeric(mdl_h0$theta_P_ind)==1], k0, k0)
    if (any(abs(colSums(P_returned) - 1) > min(mdl_h1$control$thtol, 1e-8))){
      stop("MMCLRTest: the nuisance-parameter search returned a transition matrix whose columns do not sum to 1, so the reported p-value would not correspond to it.")
    }
  }
  theta_h0 <- theta
  theta_h1 <- mdl_h1$theta
  names(theta_h0) <- names(mdl_h0$theta)
  names(theta_h1) <- names(mdl_h1$theta)
  # The maximizing point is not an estimate: it is returned as a plain list with
  # the parameter value and the log-likelihood there. The estimate and its
  # standard errors are in mdl_h0.
  mdl_h0_mmc <- list(theta = theta_h0,
                     logLike = as.numeric(logLik(mdledit(mdl_h0, theta_h0, p, q, k0, exog))),
                     note = "Parameter value at which the maximized Monte Carlo p-value is attained (or the boundary projection). It is not an estimate: no standard errors or fitted quantities are reported for it. The null estimate and its standard errors are in 'mdl_h0'.")
  # ----- What the search did (see .mmc_diagnostics())
  optim_diagnostics <- .mmc_diagnostics(mmc_rec, mmc_out, con, is_early_stop, pval,
                                        names(mdl_h0$theta)[reduced_idx])
  names(theta_low) <- names(mdl_h0$theta)
  names(theta_upp) <- names(mdl_h0$theta)
  # ----- Output
  MMCLRTest_output <- list(mdl_h0 = mdl_h0, mdl_h1 = mdl_h1, mdl_h0_mmc = mdl_h0_mmc, mdl_h1_mmc = mdl_h1,
                           LRT_0 = LRT_0, pval = pval,
                           theta_h0 = theta_h0, theta_h1 = theta_h1, control = con,
                           mmc_optimout = mmc_out,
                           theta_low = theta_low, theta_upp = theta_upp,
                           optim_diagnostics = optim_diagnostics,
                           sim_n = mdl_sim$n,
                           sim_start = if (first_regime) "first" else "stationary")
  # p_ref is reported as pval_0 when the reference point is the estimate and as
  # pval_proj when it is the boundary projection.
  if (is_face){
    MMCLRTest_output$pval_proj <- p_ref
  } else {
    MMCLRTest_output$pval_0 <- p_ref
  }
  if (!is.null(con$box_boundary)){
    MMCLRTest_output$boundary_mode <- con$box_boundary
    MMCLRTest_output$absorbing_regime <- k0
    if (is_face){
      MMCLRTest_output$theta_face_proj <- fb$proj_unclamped
      MMCLRTest_output$seed_repair <- fb$seed_repair
    }
  }
  class(MMCLRTest_output) <- "MMCLRTest"
  return(MMCLRTest_output)
}



