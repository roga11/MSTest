# Package-level environment for cluster caching (avoids repeated cluster creation in MMC)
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
  # ----- Cap workers at N (no benefit to more workers than simulations;
  # also prevents per-worker pre-drawn buffer slice from falling below retry budget)
  if (workers > N) workers <- N
  # ----- Get or create cluster
  cl <- .MSTest_cluster_env$cl
  own_cluster <- FALSE
  if (is.null(cl) || length(cl) != workers) {
    cl <- parallel::makePSOCKcluster(workers)
    parallel::clusterEvalQ(cl, library(MSTest))
    own_cluster <- TRUE
  }
  if (own_cluster) on.exit(parallel::stopCluster(cl), add = TRUE)
  # ----- Set reproducible parallel RNG (L'Ecuyer-CMRG)
  # When pre-drawn innovations are provided AND seed is NULL (MMC via C++),
  # skip RNG reset — workers keep their deterministic state from cluster setup
  # (seeded once in MMCLRTest). This ensures EM starting values within workers
  # are reproducible across optimizer iterations.
  # When seed is provided (LMCLRTest) or no predrawn innovations, always seed.
  if (is.null(predrawn_eps) || !is.null(seed)) {
    if (!is.null(seed)) {
      parallel::clusterSetRNGStream(cl, iseed = seed)
    } else {
      parallel::clusterSetRNGStream(cl)
    }
  }
  if (!is.null(predrawn_eps)) {
    # ----- Pre-drawn mode: slice innovations per worker (Dufour 2006, Prop. 4.2)
    N_buffer <- length(predrawn_eps)
    N_per <- diff(round(seq(0, N, length.out = workers + 1)))
    N_buf_per <- diff(round(seq(0, N_buffer, length.out = workers + 1)))
    buf_ends <- cumsum(N_buf_per)
    buf_starts <- c(0, buf_ends[-length(buf_ends)])
    # Per-worker slices (only send what each worker needs)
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
    # ----- Fresh-draw mode: existing parLapply with L'Ecuyer-CMRG streams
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
#' @param Z exogeneous regressors. Defualt is NULL.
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
    control$const <- TRUE # forced to be TRUE for hypothesis testing
    mdl <- Nmdl(Y, Z, control)
    mdl$converged = TRUE
  }else if ((k>1) & (p==0)){
    # Hidden Markov model
    mdl <- HMmdl(Y, k, Z, control)
    # EM fits report convergence per the criterion chosen by control$conv; MLE fits
    # do not set the flag, so fall back to the parameter-change test for them.
    if (is.null(mdl$converged)) mdl$converged = (mdl$deltath <= mdl$control$thtol)
  }else if ((k==1) & (q==1) & (p>0)){
    # Autoregressive model
    control$const <- TRUE # forced to be TRUE for hypothesis testing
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
      # EM fits report convergence per the criterion chosen by control$conv; MLE fits
    # do not set the flag, so fall back to the parameter-change test for them.
    if (is.null(mdl$converged)) mdl$converged = (mdl$deltath <= mdl$control$thtol)  
    }else{
      mdl <- MSARXmdl(Y, p, k, Z, control)
      # EM fits report convergence per the criterion chosen by control$conv; MLE fits
    # do not set the flag, so fall back to the parameter-change test for them.
    if (is.null(mdl$converged)) mdl$converged = (mdl$deltath <= mdl$control$thtol)
    }
  }else if ((k==1) & (q>1) & (p>0)){
    # Vector autoregressive model
    control$const <- TRUE # forced to be TRUE for hypothesis testing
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
      # EM fits report convergence per the criterion chosen by control$conv; MLE fits
    # do not set the flag, so fall back to the parameter-change test for them.
    if (is.null(mdl$converged)) mdl$converged = (mdl$deltath <= mdl$control$thtol)
    }else{
      mdl <- MSVARXmdl(Y, p, k, Z, control)
      # EM fits report convergence per the criterion chosen by control$conv; MLE fits
    # do not set the flag, so fall back to the parameter-change test for them.
    if (is.null(mdl$converged)) mdl$converged = (mdl$deltath <= mdl$control$thtol)
    }
  }
  return(mdl)
}


# Estimation for the SIMULATED side of the Monte Carlo tests, wrapped so a
# failed fit returns NULL instead of signaling an R error: the per-draw retry
# machinery in LR_samp_dist treats failure as "skip/retry", but an error
# raised through the C++ callback would still run every calling handler up
# the caller's stack before being absorbed, so condition-recording callers
# (testthat, logging harnesses built on withCallingHandlers) would record
# hundreds of phantom errors per penalized candidate. tryCatch's exiting
# handler pre-empts outer calling handlers, so nothing escapes.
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
.sim_fit_controls <- function(con, k0){
  mdl_h0_null_cont <- con$mdl_h0_control
  mdl_h1_null_cont <- con$mdl_h1_control
  if (is.null(con$use_diff_init_sim)==FALSE){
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
#' to compare varioous regimes under the null and under the alternative. 
#' 
#' @param Y  Series to be tested. Must be a (\code{T x q}) matrix where T is the number of time observations and q is the number of variables.
#' @param p  Number of autoregressive lags. Must be greater than or equal to 0. 
#' @param k0 Number of regimes under null hypothesis. Must be greater than or equal to 1.
#' @param k1 Number of regimes under alternative hypothesis. Must be greater than \code{k0}.
#' @param Z Exogenous regressors. Optional input and default is NULL. When used, it should be a (\code{T x qz}) matrix with one row per observation of \code{Y}, where T is the number of time observations and qz is the number of exogenous variables.
#' @param control List with test procedure options including: 
#' \itemize{
#'   \item N: Integer determining the number of Monte Carlo simulations. Default is set to \code{99} as in paper.
#'   \item burnin: Number of extra observations generated before each simulated sample and then discarded, so that
#'     the simulated series does not depend on its starting values. Default is \code{100}.
#'   \item Z_burnin: String, \code{"mean"} (default) or \code{"first"}: where the regressors \code{Z} sit during the
#'     burn-in of each simulated sample. With \code{"mean"} they sit at their mean over the dates used in the fit
#'     (the regressor term is zero during the burn-in), which suits a general stationary regressor. With
#'     \code{"first"} they are held at their value on the first date of the sample (the first row of \code{Z}),
#'     which suits step dummies and other regressors that are constant at the start of the sample: given a burn-in
#'     long enough for the series to settle, the simulated series is at its level for that value when the sample
#'     starts. For a regressor that varies from date to date, \code{"first"} treats its first value as
#'     permanent before the sample, which can start every simulated sample away from its typical level. The
#'     setting applies to all columns of \code{Z}; with regressors of both kinds, \code{"mean"} is the safer
#'     choice. It affects only how the simulated samples start, and has no effect without regressors, when
#'     \code{p = 0}, or when \code{burnin = 0}. When samples are simulated at parameter values with autoregressive roots
#'     at or above 1, \code{"first"} shifts their starting level by an amount that grows with the burn-in.
#'   \item converge_check: String or NULL determining if convergence of model(s) should be verified. Allowed inputs are: "null", "alt", "both", or \code{NULL}. If \code{NULL} (default) no model convergence is verified.
#'   \item workers: Integer determining the number of workers to use for parallel computing. Default is \code{0} (sequential). If \code{workers > N}, the effective count is capped at \code{N} and an informational message is printed.
#'   \item mc_seed: Integer seed for reproducible Monte Carlo simulations. When set, seeds the RNG before observed-data estimation and pre-draws innovations once, ensuring fully reproducible results (including the observed LRT statistic). When \code{workers > 0}, also sets L'Ecuyer-CMRG parallel RNG streams. Default is \code{NULL}, in which case all internal randomness is drawn from the ambient RNG state, so a script-level \code{set.seed()} placed before the call makes the procedure reproducible as well (sequential and parallel).
#'   \item init_method: String determining how the alternative (\code{k1}-regime) model is initialized. \code{"warmstart"} (the default) adds deterministic warm starts built by embedding the null-model fit into the \code{k1}-regime space (see \code{\link{warmstart_theta}}) to the \code{use_diff_init} random starts, applied identically to the observed data and to every simulated draw; combined with the LR >= 0 policy this makes negative LR statistics essentially impossible. \code{"random"} reproduces the legacy behavior (random starts only).
#'   \item transition_constraint_h0, transition_constraint_h1: Doubles bounding the transition probabilities of
#'     the null (\code{k0}-regime) and of the alternative (\code{k1}-regime) fit away from 0 and 1: every
#'     transition probability of that fit is at least the value given (see \code{transition_constraint} in
#'     \code{\link{MSARmdl}}). Each bound is applied identically to the fit on the observed data and to the
#'     corresponding fit on every simulated sample, under EM and under MLE. Default is \code{0} for both (no
#'     bound). Any non-negative values are accepted, and the null's bound may be larger or smaller than the
#'     alternative's; a negative value is an error, and so is a value of \code{1/k} or more for a \code{k}-regime
#'     model, because no transition matrix satisfies it. A bound stated in \code{mdl_h0_control} or
#'     \code{mdl_h1_control} (\code{transition_constraint}) takes precedence over the corresponding setting here.
#'     \code{transition_constraint_h0} has no effect when \code{k0 = 1} (a one-regime model has no transition
#'     matrix). Depending on the two bounds the null model need not be nested in the alternative, and the
#'     likelihood-ratio statistic can then be negative; it is set to 0, by the same rule for the observed and the
#'     simulated samples. For \code{k0 >= 2} and \code{k1 = k0 + m}, a sufficient condition for nesting is \code{(m
#'     + 1) * transition_constraint_h1 <= transition_constraint_h0}, with the same variance floor, stationarity
#'     margin and switching settings on both fits; with \code{k0 = 1} any alternative bound keeps the models
#'     nested. The asymptotic results of Rodriguez-Rondon and Dufour (2026) for this test are stated for fits with
#'     positive bounds; the function does not require it, so to stay within those results set both bounds to
#'     positive values.
#'   \item mdl_h0_control: List with restricted model options. See \code{\link{Nmdl}}, \code{\link{ARmdl}}, \code{\link{VARmdl}}, \code{\link{HMmdl}}, \code{\link{MSARmdl}}, or \code{\link{MSVARmdl}} documentation for available and default values.
#'   \item mdl_h1_control: List with unrestricted model options. See \code{\link{HMmdl}}, \code{\link{MSARmdl}}, or \code{\link{MSVARmdl}} documentation for available and default values.
#'   \item use_diff_init_sim: Value which determines the number of initial values to use when estimating models for null distribution. Default is set to use the same as specified in \code{mdl_h0_control} and \code{mdl_h1_control}.
#' }
#'
#' @section Simulated samples: Each simulated sample is generated entirely from the null model at the parameter
#'   value considered; no observed value of the series enters it. It has as many observations as the observed
#'   sample, and both models are fitted to it exactly as they are fitted to the observed sample (with \code{p}
#'   lags, a fit uses the first \code{p} values of the sample it is given as lags). Regressors \code{Z} are held
#'   at their observed values. For a null with \code{k0 > 1} regimes, the regime of the first simulated date is
#'   drawn from the stationary distribution of the transition matrix (the long-run share of time spent in each
#'   regime; see \code{\link{limP}}), so the regimes are in their long-run proportions from the first date. The
#'   first \code{p} values of each series are simple starting values (a mean plus an error), and the first
#'   \code{burnin} values are discarded. The observed series is thus treated as a stretch of a process that
#'   started long before the first date. Use a
#'   larger \code{burnin} when the autoregressive coefficients are close to a unit root, since the series then
#'   takes longer to settle. At a parameter value with an absorbing regime (a regime that is never left) the
#'   stationary distribution puts all its weight on that regime, so the simulated paths stay in it. If the
#'   transition matrix has several absorbing regimes the stationary distribution is not unique, and the one
#'   returned by \code{limP} is used (equal weights on the absorbing regimes when each is a single regime). The returned \code{sim_n} and \code{sim_start} record
#'   the length of the simulated samples and the start rule.
#'
#' @section Numerical policy for the LR statistic: For nested models the LR statistic is non-negative by
#' construction (the null fit embeds into the alternative parameter space with equal likelihood), so a negative
#' computed value is a numerical optimization artifact, unless the settings make the null model not nested in
#' the alternative (for example a larger transition bound or variance floor on the alternative than on the
#' null). Both the observed statistic and every simulated statistic are therefore floored at 0 (identically on
#' both sides, which preserves the exchangeability underlying the Monte Carlo p-value); a warning reports the
#' magnitude when it is non-negligible. For \code{k0 > 1}, the null log-likelihood is additionally floored at
#' the one-regime (linear) fit on both sides. Ties at 0 are handled by the randomized tie-breaking rule of
#' Dufour (2006) already implemented in \code{\link{MCpval}}; ties at the bottom of the support can only make
#' the test conservative. The regime variances are bounded away from zero
#'   during estimation (control \code{variance_constraint} of the model constructors, default \code{0.01} of the one-regime fit variance), because the Markov-switching likelihood is otherwise unbounded and degenerate solutions produce spurious likelihood-ratio spikes; the statistic is therefore a constrained-likelihood ratio, computed by the same rule for the observed and the simulated samples, which is all the Monte Carlo argument requires. Transition probabilities are not constrained unless a transition bound is set (\code{transition_constraint_h0}, \code{transition_constraint_h1}).
#'
#' @return List of class \code{LMCLRTest} (\code{S3} object) with attributes including:
#' \itemize{
#'   \item mdl_h0: List with restricted model attributes.
#'   \item mdl_h1: List with unrestricted model attributes.
#'   \item LRT_0: Value of test statistic from observed data.
#'   \item LRN: A (\code{N x 1}) vector of test statistics from data simulated under the null hypothesis.
#'   \item pval: P-value of Local Monte Carlo Likelihood Ratio Test.
#'   \item LRN_cv: Vector with 90\%, 95\%, and 99\% Monte Carlo simulated critical values (from vector \code{LRN}). These are not asymptotic critical values.
#'   \item sim_n, sim_start: Number of observations of each simulated sample (equal to that of the observed sample) and
#'     the rule for the regime of its first date (\code{"stationary"}); see the section on simulated samples.
#'   \item control: List with test procedure options used.
#' }
#'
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
  # ----- Transition bounds given at the level of the test: each is written into
  # the corresponding model control unless that control states a bound of its
  # own. The controls are then used for the observed fit and, unchanged, for
  # every simulated sample, so the same bound applies on both sides.
  con$mdl_h0_control <- .apply_test_transition_constraint(con$mdl_h0_control, con[["transition_constraint_h0"]], k0, "transition_constraint_h0", "LMCLRTest")
  con$mdl_h1_control <- .apply_test_transition_constraint(con$mdl_h1_control, con[["transition_constraint_h1"]], k1, "transition_constraint_h1", "LMCLRTest")
  # ----- Fit both models to the observed data and compute the observed statistic
  obs <- .lr_observed(Y, p, q, k0, k1, Z, con, "LMCLRTest")
  mdl_h0 <- obs$mdl_h0
  mdl_h1 <- obs$mdl_h1
  con <- obs$con
  LRT_0 <- obs$LRT_0
  # ----- Simulate sample null distribution. Each simulated sample has as many
  # observations as the observed one (see .sim_null_model()), and its fits
  # receive the regressor rows of all dates.
  mdl_sim <- .sim_null_model(mdl_h0, Z, con[["Z_burnin"]])
  sim_con <- .sim_fit_controls(con, k0)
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
                          sim_n = mdl_sim$n, sim_start = "stationary", control = con)
  class(MCLRTest_output) <- "LMCLRTest"
  return(MCLRTest_output)
}


#' @title MMC nuisance parameter bounds
#'
#' @description This function is used to determine the lower and upper bounds for the MMC LRT parameter search.
#'
#' @param mdl_h0 List with restricted model properties.
#' @param con List with control options provided to MMC LRT procedure. \code{con$eps} may be a scalar, recycled to every coordinate, or a vector of length \code{length(mdl_h0$theta)} giving a different search half-width per parameter, in the same order as \code{names(mdl_h0$theta)}. Every entry must be finite and non-negative; \code{eps = 0} relies entirely on \code{CI_union} to widen the box, and when \code{con$type = "GenSA"} a zero entry is nudged to \code{1e-8} (GenSA treats a genuinely zero-width bound as invalid, unlike \code{pso}/\code{GA}). \code{con$phi_low}/\code{con$phi_upp}/\code{con$P_low}/\code{con$P_upp}, if not \code{NULL}, and \code{con$variance_constraint} must all be finite.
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
  con$phi_low <- .validate_box_control(con$phi_low, "phi_low", "MMC_bounds")
  con$phi_upp <- .validate_box_control(con$phi_upp, "phi_upp", "MMC_bounds")
  con$P_low   <- .validate_box_control(con$P_low, "P_low", "MMC_bounds")
  con$P_upp   <- .validate_box_control(con$P_upp, "P_upp", "MMC_bounds")
  con$variance_constraint <- .validate_box_control(con$variance_constraint, "variance_constraint", "MMC_bounds", allow_null = FALSE)
  # ----- Define lower & upper bounds for search
  theta_low = theta_0 - eps
  theta_upp = theta_0 + eps
  # create ball around the union of eps and 2*standard error, per parameter; a parameter
  # without a finite standard error (e.g. a variance at the EM floor) contributes only its
  # eps band, without shrinking the other parameters' bounds
  if (isTRUE(con$CI_union) && !is.null(mdl_h0$theta_se) &&
      length(c(mdl_h0$theta_se)) == length(c(theta_0))){
    se <- c(mdl_h0$theta_se)
    se[!is.finite(se)] <- 0
    theta_low <- pmin(c(theta_low), c(theta_0) - 2*se)
    theta_upp <- pmax(c(theta_upp), c(theta_0) + 2*se)
  }
  # 'box_include': per-parameter values the box must contain (NA = untouched),
  # applied after the eps/CI union -- it only widens, and only where the union
  # does not already reach the value. The admissible-region clamps below keep
  # their existing semantics and can still remove an inadmissible value; that
  # contradiction is caught loudly after the clamps rather than silently
  # overridden (checked at the end of this function).
  box_inc <- .validate_box_include(con$box_include, length(theta_0), nm = names(theta_0))
  # 'estim_union': where FALSE and a range is given in 'box_include', the
  # interval of that parameter is the range itself; the interval around the
  # estimate (eps, CI_union) is not part of it, so the estimate can lie outside
  # the box. Without a range there is nothing to replace the interval around
  # the estimate with, and the setting has no effect for that parameter. A
  # single FALSE applies to the parameters that have a range; a warning is
  # given when it applies to none, and for each entry of a vector that is FALSE
  # without a range.
  est_un <- .validate_estim_union(con$estim_union, length(theta_0), nm = names(theta_0))
  if (any(!est_un)){
    has_range <- if (is.null(box_inc)) rep(FALSE, length(theta_0)) else !is.na(box_inc$low)
    no_range <- !est_un & !has_range
    if (length(con$estim_union) == 1L){
      if (!any(has_range)){
        warning("MMC_bounds: 'estim_union = FALSE' has no effect: 'box_include' gives no range, so every interval is the one built around the estimate ('eps', 'CI_union').",
                call. = FALSE)
      }
    } else if (any(no_range)){
      nm <- names(theta_0)[no_range]
      if (is.null(nm)) nm <- paste("position", which(no_range))
      warning("MMC_bounds: 'estim_union = FALSE' has no effect for ", paste(nm, collapse = ", "),
              ": no range is given for it in 'box_include', so its interval is the one built around the estimate ('eps', 'CI_union').",
              call. = FALSE)
    }
    est_un[no_range] <- TRUE
    # The entries of a column of the transition matrix sum to 1, so a range for
    # some of them is searched together with the intervals of the others. When
    # only part of a column has estim_union = FALSE, the intervals built around
    # the estimate for the rest can leave few or no valid columns.
    if (k0 > 1 && any(!est_un)){
      Ppos <- which(as.numeric(mdl_h0$theta_P_ind) == 1)
      part <- vapply(seq_len(k0), function(j){ o <- !est_un[Ppos[((j - 1) * k0 + 1):(j * k0)]]; any(o) && !all(o) }, logical(1))
      if (any(part)){
        warning("MMC_bounds: 'estim_union = FALSE' is set for some but not all transition probabilities of column ",
                paste(which(part), collapse = ", "), " of the transition matrix. The entries of a column sum to 1, so the other entries are still searched around their estimates and few candidates may be valid; give a range (with estim_union = FALSE) for every entry of the column.",
                call. = FALSE)
      }
    }
  }
  if (!is.null(box_inc)){
    inc_idx <- which(!is.na(box_inc$low))
    theta_low[inc_idx] <- pmin(c(theta_low)[inc_idx], box_inc$low[inc_idx])
    theta_upp[inc_idx] <- pmax(c(theta_upp)[inc_idx], box_inc$upp[inc_idx])
    off_idx <- which(!est_un)
    theta_low[off_idx] <- box_inc$low[off_idx]
    theta_upp[off_idx] <- box_inc$upp[off_idx]
    # A single value with estim_union = FALSE fixes the parameter at that
    # value. GenSA does not accept an interval of zero width, so for GenSA it
    # is widened by 1e-8 on each side, as a zero 'eps' is.
    if (isTRUE(con$type == "GenSA")){
      zero_w <- off_idx[box_inc$low[off_idx] == box_inc$upp[off_idx]]
      theta_low[zero_w] <- theta_low[zero_w] - 1e-8
      theta_upp[zero_w] <- theta_upp[zero_w] + 1e-8
    }
    # With the search set aligned to an estimation stationarity margin, a
    # requested autoregressive point outside the margin can never be searched
    # (the margin gate excludes it), so the request is contradictory and errors
    # like a requested value excluded by an admissible-region clamp.
    if (isTRUE(con$box_match_constraints) && mdl_h0$p > 0 && isTRUE(mdl_h0$q == 1)){
      sc_inc <- .validate_stationarity_constraint(con[["mdl_h0_control"]][["stationarity_constraint"]], "MMC_bounds")
      if (sc_inc > 0){
        phi_pos_inc <- which(as.numeric(mdl_h0$theta_phi_ind) == 1)
        # The largest radius over the corners of the requested autoregressive
        # range (coefficients without a request are held at the estimate). The
        # check is made at the corners only: for more than two coefficients a
        # point inside the range can have a slightly larger radius than every
        # corner, and such a point is excluded during the search by the margin
        # itself. With more than 12 coefficients given a range the corners are
        # too many to enumerate and only the two extreme ones are checked.
        phi_lo <- box_inc$low[phi_pos_inc]; phi_up <- box_inc$upp[phi_pos_inc]
        phi_at <- as.numeric(theta_0)[phi_pos_inc]
        phi_lo[is.na(phi_lo)] <- phi_at[is.na(phi_lo)]; phi_up[is.na(phi_up)] <- phi_at[is.na(phi_up)]
        if (sum(phi_lo != phi_up) <= 12){
          ends <- lapply(seq_along(phi_lo), function(j) unique(c(phi_lo[j], phi_up[j])))
          corners <- as.matrix(expand.grid(ends))
        } else {
          corners <- rbind(phi_lo, phi_up)
        }
        phi_rad <- max(apply(corners, 1, .phi_companion_radius))
        if (phi_rad > 1 - sc_inc + 1e-12){
          stop("MMC_bounds: 'box_include' asks the search box to contain an autoregressive point with companion spectral radius ", signif(phi_rad, 6),
               ", outside the stationarity margin (radius <= ", 1 - sc_inc, ") that 'stationarity_constraint' imposes on every fit -- contradictory controls. Set box_match_constraints = FALSE to search beyond the estimation constraint set.")
        }
      }
    }
  }
  # ----- Check that bounds respect admissible regions
  # correct lower bound of variances to be in admissible region
  sigma_ind <- mdl_h0$theta_var_ind
  if (any(theta_low[sigma_ind==1]<=0)==TRUE){
    theta_low[sigma_ind==1][theta_low[sigma_ind==1]<=0] = theta_0[sigma_ind==1][theta_low[sigma_ind==1]<=0]*con$variance_constraint  
  }
  # correct transition probability bounds to be in admissible region
  if (k0>1){
    P_h0_ind <- mdl_h0$theta_P_ind
    theta_low[P_h0_ind==1][theta_low[P_h0_ind==1]<con$P_low] <- con$P_low
    theta_upp[P_h0_ind==1][theta_upp[P_h0_ind==1]>con$P_upp] <- con$P_upp
  }
  if (mdl_h0$p>0){
    # correct lower and upper bounds for autoregressive parameters, if any
    phi_ind <- mdl_h0$theta_phi_ind
    if (is.null(con$phi_low)==FALSE){
      theta_low[phi_ind==1] <- apply(cbind(as.matrix(theta_low[phi_ind==1]),as.matrix(con$phi_low)), 1, function(x) max(x))
    }
    if (is.null(con$phi_upp)==FALSE){
      theta_upp[phi_ind==1] <- apply(cbind(as.matrix(theta_upp[phi_ind==1]),as.matrix(con$phi_upp)), 1, function(x) min(x))
    }
  }
  # Boundary "union" stretch (C^bound_T-MMC): applied AFTER every clamp above,
  # deliberately -- the moment-anchored ranges R are load-bearing for the size
  # bound (alpha + Pr[theta_r0 outside R]) and must never be narrowed by the
  # conditional variance rewrite or the P/phi clamps. A user clamp that
  # contradicts the stretch (P_upp < 1, P_low > 0) is rejected by the caller's
  # scope checks before this point. The rough block's ranges are the hull of
  # the ordinary box and R; the clean block keeps its ordinary box; the
  # absorbing column is stretched so the face (p_AA = 1, off-diagonals 0) is
  # reachable whichever entry the reduced-P search derives.
  if (isTRUE(con$box_boundary == "union")){
    con$boundary_R <- .validate_boundary_R(con$boundary_R, "MMC_bounds")
    if (k0 < 2){
      stop("MMC_bounds: box_boundary = \"union\" requires k0 >= 2 (a one-regime null has no transition matrix, so the boundary face is undefined).")
    }
    bb <- .mmc_boundary_blocks(mdl_h0)
    # The block split assumes canonical regime order (absorbing = largest
    # fitted persistence = LAST). MMCLRTest canonicalizes before calling here;
    # a direct caller on a raw fit would otherwise silently stretch the wrong
    # column as "absorbing".
    pjj_chk <- diag(matrix(c(theta_0)[as.numeric(mdl_h0$theta_P_ind) == 1], k0, k0))
    if (max(pjj_chk) > pjj_chk[k0]){
      stop("MMC_bounds: box_boundary = \"union\" requires the fit in canonical regime order ",
           "(absorbing regime last -- largest fitted persistence in the final position); ",
           "apply canonicalize_regimes() first.")
    }
    R  <- .mmc_R_ranges(mdl_h0, con$boundary_R)
    theta_low[bb$rough_mu] <- pmin(theta_low[bb$rough_mu], R$mu_low)
    theta_upp[bb$rough_mu] <- pmax(theta_upp[bb$rough_mu], R$mu_upp)
    sig_low_R <- if (all(is.finite(R$sig_low))) rep_len(R$sig_low, length(bb$rough_sig_diag))
                 else con$variance_constraint * c(theta_0)[bb$rough_sig_diag]
    theta_low[bb$rough_sig_diag] <- pmin(theta_low[bb$rough_sig_diag], sig_low_R)
    theta_upp[bb$rough_sig_diag] <- pmax(theta_upp[bb$rough_sig_diag], R$sig_upp)
    # Covariance off-diagonals: +/- sqrt(U_i * U_j) from the coupled
    # variances' REALIZED upper ends, resolved within each entry's own regime
    # segment, so any positive semi-definite matrix whose diagonals fit the
    # box has its off-diagonals inside it (Cauchy-Schwarz); built after the
    # diagonal ranges are final so per-coordinate widening propagates.
    if (length(bb$rough_sig_off) > 0){
      off_bound <- sqrt(theta_upp[bb$off_diag_i] * theta_upp[bb$off_diag_j])
      theta_low[bb$rough_sig_off] <- pmin(theta_low[bb$rough_sig_off], -off_bound)
      theta_upp[bb$rough_sig_off] <- pmax(theta_upp[bb$rough_sig_off],  off_bound)
    }
    theta_low[bb$trans_P_idx] <- pmin(theta_low[bb$trans_P_idx], R$p_low)
    theta_upp[bb$trans_P_idx] <- pmax(theta_upp[bb$trans_P_idx], R$p_upp)
    theta_upp[bb$abs_diag_idx] <- 1
    theta_low[bb$abs_off_idx]  <- 0
    # Loud post-assertion: the final box must contain R on every rough
    # coordinate and reach the face on the absorbing column.
    reach_ok <- all(theta_low[bb$rough_mu] <= R$mu_low, theta_upp[bb$rough_mu] >= R$mu_upp,
                    theta_low[bb$rough_sig_diag] <= sig_low_R, theta_upp[bb$rough_sig_diag] >= R$sig_upp,
                    theta_low[bb$trans_P_idx] <= R$p_low, theta_upp[bb$trans_P_idx] >= R$p_upp,
                    theta_upp[bb$abs_diag_idx] >= 1, theta_low[bb$abs_off_idx] <= 0)
    if (!isTRUE(reach_ok)){
      stop("MMC_bounds: the boundary-stretched box failed to cover its own R ranges or the face; ",
           "this indicates contradictory box controls.")
    }
  }
  # 'box_include' containment check: if an admissible-region clamp removed a
  # requested value, the caller's controls are contradictory -- error naming
  # the coordinate rather than silently searching a box that excludes the
  # point the caller asked for.
  if (!is.null(box_inc)){
    inc_idx <- which(!is.na(box_inc$low))
    out_inc <- inc_idx[box_inc$low[inc_idx] < c(theta_low)[inc_idx] - 1e-12 |
                       box_inc$upp[inc_idx] > c(theta_upp)[inc_idx] + 1e-12]
    if (length(out_inc) > 0){
      nm <- names(theta_0)[out_inc]
      if (is.null(nm)) nm <- paste("position", out_inc)
      stop("MMC_bounds: 'box_include' asks for ",
           paste(ifelse(box_inc$low[out_inc] == box_inc$upp[out_inc],
                        sprintf("%s = %.6g", nm, box_inc$low[out_inc]),
                        sprintf("%s in [%.6g, %.6g]", nm, box_inc$low[out_inc], box_inc$upp[out_inc])), collapse = ", "),
           " but an admissible-region control (variance_constraint / P_low / P_upp / ",
           "phi_low / phi_upp) excludes it from the box. The controls are contradictory; ",
           "relax the clamp or drop the box_include entry.")
    }
  }
  # ----- output
  # theta_low, theta_upp and theta_0 should all be finite by this point (eps and
  # every box-shaping control are validated above, and theta_0 comes from an
  # already-fitted model) -- but a pathological fit can still hand this function a
  # non-finite theta_0 having only triggered a warning upstream (the 'silent NaN
  # theta' check in the model constructors), and `if (any(NA > x))` throws R's own
  # generic "missing value where TRUE/FALSE needed" instead of an informative
  # message. Caught explicitly, once, so the failure names what's actually wrong;
  # the two checks below can then assume everything reaching them is finite.
  if (any(!is.finite(theta_low)) || any(!is.finite(theta_upp)) || any(!is.finite(theta_0))){
    bad <- which(!is.finite(theta_low) | !is.finite(theta_upp) | !is.finite(theta_0))
    nm  <- names(theta_0)[bad]
    if (is.null(nm)) nm <- paste("position", bad)
    stop("MMC_bounds: the search box is non-finite for ", paste(nm, collapse = ", "),
         " -- theta_0, theta_low, or theta_upp has a non-finite entry there. This ",
         "usually means the null model's own fit produced a non-finite parameter estimate.")
  }
  # A lower bound above its upper bound is unusable by any of the three optimizers:
  # GenSA errors, GA dies on a degenerate population, and pso silently searches the
  # inverted interval and returns a p-value for it. Reachable from 'eps' alone, and
  # more easily from an asymmetric 'phi_low'/'phi_upp'/'P_low'/'P_upp' clamp (only
  # one side of the pair is adjusted above), so this is caught here, once, right
  # after the box is built and before any simulation or search.
  if (any(theta_low > theta_upp)){
    bad <- which(theta_low > theta_upp)
    nm  <- names(theta_0)[bad]
    if (is.null(nm)) nm <- paste("position", bad)
    stop("MMC_bounds: the search box has a lower bound above its upper bound for ",
         paste(sprintf("%s (%.6g > %.6g)", nm, theta_low[bad], theta_upp[bad]), collapse = ", "),
         ". Widen 'eps', or check 'phi_low'/'phi_upp'/'P_low'/'P_upp'.")
  }
  # A fitted parameter outside its own search box means the observed fit is not a
  # point the search can return, so the reported p-value would not be a supremum
  # over a region containing theta_0 (and pso, whose 'par' seed must lie in the box,
  # would silently drop it). Reachable through 'phi_low'/'phi_upp' or
  # 'P_low'/'P_upp' set narrower than the fitted value, not just through 'eps'.
  # Not checked for a parameter whose interval is a stated range with
  # estim_union = FALSE: there the estimate may lie outside the box (it remains
  # a candidate through the p-value at the estimate, and the search starts at
  # the nearest point of the box).
  if (any((theta_0 < theta_low | theta_0 > theta_upp) & est_un)){
    bad <- which((theta_0 < theta_low | theta_0 > theta_upp) & est_un)
    nm  <- names(theta_0)[bad]
    if (is.null(nm)) nm <- paste("position", bad)
    stop("MMC_bounds: the fitted parameter vector falls outside the search box for ",
         paste(sprintf("%s (%.6g, box [%.6g, %.6g])", nm, theta_0[bad], theta_low[bad], theta_upp[bad]), collapse = ", "),
         ". Widen 'eps', or check 'phi_low'/'phi_upp'/'P_low'/'P_upp'.")
  }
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
#' @param control List with test procedure options including: 
#' \itemize{
#'   \item N: Integer determining the number of Monte Carlo simulations. Default is set to \code{99} as in paper.
#'   \item burnin: Number of extra observations generated before each simulated sample and then discarded, so that
#'     the simulated series does not depend on its starting values. Default is \code{100}.
#'   \item Z_burnin: String, \code{"mean"} (default) or \code{"first"}: where the regressors \code{Z} sit during the
#'     burn-in of each simulated sample. With \code{"mean"} they sit at their mean over the dates used in the fit
#'     (the regressor term is zero during the burn-in), which suits a general stationary regressor. With
#'     \code{"first"} they are held at their value on the first date of the sample (the first row of \code{Z}),
#'     which suits step dummies and other regressors that are constant at the start of the sample: given a burn-in
#'     long enough for the series to settle, the simulated series is at its level for that value when the sample
#'     starts. For a regressor that varies from date to date, \code{"first"} treats its first value as
#'     permanent before the sample, which can start every simulated sample away from its typical level. The
#'     setting applies to all columns of \code{Z}; with regressors of both kinds, \code{"mean"} is the safer
#'     choice. It affects only how the simulated samples start, and has no effect without regressors, when
#'     \code{p = 0}, or when \code{burnin = 0}. When samples are simulated at parameter values with autoregressive roots
#'     at or above 1, \code{"first"} shifts their starting level by an amount that grows with the burn-in.
#'   \item converge_check: String of NULL determining if convergence of model(s) should be verified. Allowed inputs are: "null", "alt", "both", or \code{NULL}. If \code{NULL} (default) no model convergence is verified.
#'   \item workers: Integer determining the number of workers to use for parallel computing. Default is \code{0} (sequential). If \code{workers > N}, the effective count is capped at \code{N} and an informational message is printed (unless \code{silence = TRUE}).
#'   \item mc_seed: Integer seed for reproducible Monte Carlo simulations and fixed-error MMC (Dufour 2006, Prop. 4.2). When set, seeds the RNG before observed-data estimation, pre-draws innovations once and holds them fixed across all optimizer evaluations, ensuring full reproducibility (including the observed LRT statistic) and theoretical size control. Internal seeds (optimizer trajectory, worker streams, CRN scheme) are drawn from the \code{mc_seed} stream rather than derived by arithmetic, so consecutive \code{mc_seed} values across replications of an outer simulation study do not produce colliding RNG streams; for studies with more than about 10^4 replications, well-separated seeds are still recommended. Default is \code{NULL}, in which case internal seeds are drawn from the ambient RNG state, so a script-level \code{set.seed()} placed before the call makes the procedure
#'     reproducible as well (sequential and parallel). Note: GenSA is deterministic given the fixed starting value used here, so its search trajectory does not depend on any seed; pso and GA use the optimizer seed.
#'   \item init_method: String determining how the alternative (\code{k1}-regime) model is initialized. \code{"warmstart"} (the default) adds deterministic warm starts built by embedding the null-model fit into the \code{k1}-regime space (see \code{\link{warmstart_theta}}) to the \code{use_diff_init} random starts, applied identically to the observed data and to every simulated draw. \code{"random"} reproduces the legacy behavior.
#'   \item crn: Boolean determining whether common random numbers are used across the nuisance-parameter search (default \code{TRUE}): an identical estimation-RNG stream (EM starting values; master and worker streams) is replayed at every candidate theta evaluation, so that together with the pre-drawn innovations the MC p-value is a deterministic function of theta (Dufour 2006, Prop. 4.2, with the estimation randomness folded into the fixed disturbance vector). This removes optimizer objective noise and guarantees \code{pval >= pval_0} exactly. Set to \code{FALSE} for the legacy behavior (estimation randomness evolves across evaluations; still valid, but the objective is noisy and the reported maximum tends to be conservative). Note: with \code{init_method = "random"}, \code{crn = FALSE}, \code{workers = 0} and no \code{mc_seed}, a script-seeded call reproduces version 0.1.9 bit-for-bit.
#'   \item type: String that determines the type of optimization algorithm used. Arguments allowed are: \code{"pso"}, \code{"GenSA"}, and \code{"GA"}. Default is \code{"pso"}.
#'   \item eps: Double, or a vector of length \code{length(mdl_h0$theta)}, determining the half-width of the
#'     search box around \code{theta_0} for each parameter (a scalar is recycled to every coordinate; a vector lets
#'     the search be narrower for some parameters, e.g. transition probabilities, and wider for others, e.g. means
#'     -- entries are matched to \code{names(mdl_h0$theta)} positionally, i.e. in \code{theta}'s own order, so mind
#'     that a transition-probability entry named \code{p_12} is matrix entry \code{P[2,1]}). Every entry must be
#'     finite and non-negative; a variance coordinate whose lower bound would reach zero is overridden by
#'     \code{variance_low} regardless of \code{eps}. \code{eps = 0} is valid and typically relies on
#'     \code{CI_union} to widen the box; with \code{type = "GenSA"} a zero entry is nudged to \code{1e-8} (GenSA
#'     errors on a genuinely zero-width bound; \code{pso}/\code{GA} do not). Default is \code{0.1}. To search a
#'     transition probability over the whole interval from 0 to 1, give \code{eps} as a vector with \code{1} in the
#'     positions of the transition probabilities (the last \code{k0 * k0} elements of \code{theta}; fit the null
#'     model first to see the order) and keep \code{P_low = 0} and \code{P_upp = 1} (their defaults). The
#'     transition matrix is searched through its free entries, one entry per column being determined by the column
#'     sum, so for \code{k0 >= 3} many candidates of such a wide box are not valid transition matrices and are
#'     discarded, which uses up part of the search budget. At a candidate with an absorbing regime the
#'     simulated paths start in that regime and stay in it (see the section on simulated samples).
#'   \item CI_union: Boolean determining if union of set determined by \code{eps} and confidence set should be used to define consistent set for search. Default is \code{TRUE}.
#'   \item lambda: Double determining penalty on nonlinear constraint. Default is \code{100}.
#'   \item stationary_constraint: Boolean determining if only stationary solutions are considered (if \code{TRUE}) or not (if \code{FALSE}). Default is \code{TRUE}.
#'   \item phi_low: Vector with lower bound for autoregressive parameters when optimizing. Default is \code{NULL}.
#'   \item phi_upp: Vector with upper bound for autoregressive parameters when optimizing. Default is \code{NULL}.
#'   \item P_low: Value with lower bound for transition probabilities when optimizing. Default is \code{0}.
#'   \item P_upp: Value with upper bound for transition probabilities when optimizing. Default is \code{1}.
#'   \item variance_low: Lower limit of a variance in the set of parameter values searched. When the interval around an estimated variance (from \code{eps} or \code{CI_union}) would reach zero or below, its lower end is set to \code{variance_low} times the estimate. Value between \code{0} and \code{1}; default is \code{0.01}. This is a limit of the search box only. It is separate from the floor imposed on the variances when a model is estimated, which is the setting \code{variance_constraint} of the model controls (\code{mdl_h0_control}, \code{mdl_h1_control}).
#'   \item variance_constraint: Earlier name of \code{variance_low} in this control list; still accepted, with the same meaning.
#'   \item box_include: Optional. Per parameter, a value or a range the search box must contain: either a numeric
#'     vector of length \code{length(mdl_h0$theta)} (one value per parameter), or a matrix with two rows (lower end,
#'     upper end of a range) and one column per parameter. \code{NA} entries (an \code{NA} column of the matrix)
#'     leave a parameter untouched. The parameters are in the order of the parameter vector of the null model,
#'     shown with its names by \code{names(mdl_h0$theta)} (fit the null model first, for example with
#'     \code{\link{estimMdl}} or \code{ARXmdl}, to see it). For example, for a null with parameters \code{mu},
#'     \code{phi_1}, \code{x_1}, \code{sig}, a range from -1 to 1 for the regressor coefficient \code{x_1} is
#'     \code{b <- matrix(NA_real_, 2, 4); b[, 3] <- c(-1, 1)}. With \code{estim_union = TRUE} (the default) it is applied after the
#'     \code{eps}/\code{CI_union} construction and only ever widens the box: the interval of the parameter becomes
#'     the smallest interval containing both the ordinary interval and the value or range, so the value is covered
#'     even when the fitted estimate lies entirely on its far side -- under a true unit root the fitted autoregressive coefficient exceeds 1 in a non-negligible fraction of samples, and raising only the upper endpoint would then leave the unit root outside the box. The admissible-region controls (\code{variance_low}, \code{P_low}/\code{P_upp},
#'     \code{phi_low}/\code{phi_upp}) keep their usual meaning; if one of them excludes a requested value the call errors (the controls are contradictory) rather than silently searching a box that misses the requested point. The main use is unit-root testing: with \code{stationary_constraint = FALSE} and \code{phi_upp} not binding below 1, setting the autoregressive coordinate(s) of \code{box_include} to the unit-root point guarantees the search set contains it in every sample, per Rodriguez-Rondon & Dufour (2026a); for \code{p > 1} pass the coefficients obtained by moving the long-run coefficient \code{sum(phi)} to 1 while holding the short-run (augmented Dickey-Fuller) coefficients fixed, as computed e.g. by \code{\link{aURfixLMCTest}}'s reported \code{theta_fix}. In this configuration keep the box tight above 1 (a small \code{eps}, e.g. \code{0.02}, or
#'     \code{phi_upp} slightly above 1, e.g. \code{1.02}): a box reaching far into the explosive region admits candidates whose simulated series overflow, so every one of their draws fails estimation and the candidate is only penalized after the full per-draw retry budget -- valid, but a large waste of computation per such candidate. Default is \code{NULL}.
#'   \item estim_union: Logical, or a logical vector with one entry per parameter: whether the interval built
#'     around the estimate (\code{eps}, \code{CI_union}) is part of the search box for that parameter. Default
#'     \code{TRUE} for all parameters: the ordinary box, in which the estimate always lies. Where it is \code{FALSE}
#'     and \code{box_include} gives a range for the parameter, the interval of that parameter is exactly that range:
#'     \code{eps} and \code{CI_union} are not applied to it, and the estimate may lie outside (to combine the range
#'     with the interval around the estimate, leave it \code{TRUE}). A single value in \code{box_include} in place
#'     of a range fixes the parameter at that value. This is meant for a parameter whose estimate
#'     does not become reliable as the sample grows, such as the coefficient of a dummy for a single date, when a
#'     range can be fixed in advance. The p-value at the estimate (\code{pval_0}) is always computed as well, and
#'     the reported p-value is never below it; the search starts at the point of the box nearest to the estimate.
#'     For that parameter the finite-sample guarantee of the test then rests on its true value lying in the stated
#'     range. A vector is given by position, in the order of \code{names(mdl_h0$theta)} (see
#'     \code{box_include}). A single \code{FALSE} applies to every parameter for which \code{box_include} gives a
#'     range. An entry that is \code{FALSE} for a parameter without a range has no effect, and a warning says so.
#'     For transition probabilities, give a range for every entry of a column: the entries of a column sum to 1,
#'     so a range for only some of them is searched together with the intervals around the estimates of the
#'     others, and a warning is given. Not available with \code{box_boundary = "face"} (an error); with \code{box_boundary = "union"} the boundary ranges are
#'     joined to the interval afterwards, so it can be wider than the stated range.
#'   \item box_boundary: Optional string enabling the boundary-setting search box for a null with \code{k0 >= 2} regimes, one of which may be absorbing. Requires \code{burnin = 0}: the boundary family simulates every candidate transient-start with no burn-in, and the regimes are relabeled canonically first via \code{\link{canonicalize_regimes}} so the absorbing regime is last. The family's initial condition is part of its definition: every candidate's chain is initialized in \strong{canonical state 1 of the fitted null} -- the least persistent transient regime at the fit -- and over the search box that initial state is inherited by index (candidates are never re-sorted, even where a candidate's persistence ordering differs from the fit's). With \code{k0 = 2} the transient regime is unique, so this pins the initial state with no choice made; with \code{k0 >= 3} it is a fixed-vertex
#'     family definition -- a maintained modeling statement about the data, on the same footing as transient-start itself -- and the procedure's finite-sample validity is conditional on it. At \code{p = 0} the chain is initialized in the transient regime at time 0 (the first observation's state is a draw from that state's transition distribution). Multivariate models are supported -- the transient block's ranges are built per series, and since a per-coordinate box cannot express positive definiteness, the search runs over the box intersected with the admissible parameter space (a candidate whose assembled regime covariance is not positive definite is excluded before simulation; see \code{pd_penalty_hits} in the output). Exogenous regressors are supported: their common coefficients belong to the clean block (identified by the whole sample, like the autoregressive
#'     coefficients), so they keep their ordinary range in \code{"union"} mode and are held at their estimates in \code{"face"} mode; \code{Z} must be fixed (deterministic) or strictly exogenous regressors -- dummy variables are deterministic and fully supported. One scope note for the clean-block ranges: the consistency argument behind them attaches per coefficient, to coefficients whose regressor's information grows with the sample; a coefficient identified only by a fixed observation window (e.g. a short-lived dummy) is instead covered through the maintained containment of its range, so widen that coordinate's range if it matters. \code{"union"} stretches the ordinary search box per coordinate: the transient (rough) block's ranges are widened to the moment-anchored ranges of \code{boundary_R}, and the absorbing regime's transition-matrix column is stretched so the
#'     boundary face (its diagonal equal to 1) is inside the box; one ordinary search runs over the stretched box. \code{"face"} searches the boundary face alone: the transient block over the \code{boundary_R} ranges with everything else fixed (the absorbing diagonal at exactly 1, the remaining parameters at their estimates); the reported \code{pval_proj} is then the evaluation at the (unclamped) boundary projection of the fitted parameters, and the search seed is that projection clamped into the box (for a multivariate model the clamped seed's transient covariance is repaired to positive definiteness by deterministic off-diagonal shrinkage when needed, reported in \code{seed_repair}). Default is \code{NULL} (off; the ordinary search).
#'   \item boundary_R: List of moment-anchored ranges for the transient block when \code{box_boundary} is used: \code{mu_mult} (default \code{5}; each transient mean searched over its own series' \code{mean(y_i) +/- mu_mult * sd(y_i)}), \code{sigma_mult} (default \code{4}; each transient variance up to \code{sigma_mult * var(y_i)} and down to the EM regime-variance floor; transient covariances range over \code{+/- sqrt(U_i * U_j)} with \code{U_i} the realized variance upper ends, so any positive semi-definite covariance matrix whose variances fit the box has its covariances inside it automatically), and \code{p_range} (default \code{c(0.05, 0.95)}; transient-column transition probabilities). These ranges do the theory's coverage work for the parameters the pre-absorption era identifies, so a too-narrow choice loosens the size control; widen rather than narrow them.
#'   \item box_match_constraints: Boolean. Estimation constraints and the limits of the search set are separate
#'     settings: a constraint in the model controls restricts the fits, on the observed data and on every simulated
#'     sample, and by itself leaves the set over which the p-value is maximized unchanged. If
#'     \code{box_match_constraints = TRUE}, a stationarity margin set for the null fit
#'     (\code{stationarity_constraint = delta} in \code{mdl_h0_control}) is also imposed on the search set: the
#'     autoregressive box is cut to \code{[-(1 - delta), 1 - delta]} at \code{p = 1}, and for any \code{p} a
#'     candidate whose companion spectral radius exceeds \code{1 - delta} is excluded before simulation (counted in
#'     \code{margin_penalty_hits}; the margin is defined for univariate models only). A \code{box_include}
#'     autoregressive point outside the margin, or \code{stationary_constraint = FALSE}, then contradicts the
#'     margin and is an error. Set it to \code{TRUE} when the constraint is meant to define the null parameter
#'     space itself, for example when comparing with a bootstrap test that assumes stationarity. A bound on the
#'     transition probabilities (\code{transition_constraint}) never limits the search set; use \code{P_low} and
#'     \code{P_upp} for that. Default is \code{FALSE}.
#'   \item silence: Boolean determining if optimization steps should be silenced (if \code{TRUE}) or not (if \code{FALSE}). Default is \code{FALSE}.
#'   \item threshold_stop: Double determining the p-value level at which the nuisance-parameter search stops early (the search seeks the maximum p-value, so once a candidate reaches this level the test decision at any smaller significance level is settled). If the p-value at the initial values already satisfies \code{pval_0 >= threshold_stop}, the optimizer is skipped entirely and \code{pval = pval_0} is returned (with \code{mmc_optimout} set to an early-stop marker). Default is \code{1}, the largest possible p-value, so the search ends early only if a candidate attains a p-value of 1.
#'   \item transition_constraint_h0, transition_constraint_h1: Doubles bounding the transition probabilities of
#'     the null and of the alternative fit away from 0 and 1, as in \code{\link{LMCLRTest}}: applied identically to
#'     the fits on the observed data and on every simulated sample, default \code{0} (no bound), a bound stated in
#'     \code{mdl_h0_control} or \code{mdl_h1_control} takes precedence. These bounds restrict estimation only. They
#'     do not limit the set over which the p-value is maximized: candidate values of the transition probabilities
#'     can lie outside the bounds, down to 0 and up to 1 (use \code{P_low} and \code{P_upp} to limit the search
#'     set).
#'   \item mdl_h0_control: List with restricted model options. See \code{\link{Nmdl}}, \code{\link{ARmdl}}, \code{\link{VARmdl}}, \code{\link{HMmdl}}, \code{\link{MSARmdl}}, or \code{\link{MSVARmdl}} documentation for available and default values.
#'   \item mdl_h1_control: List with unrestricted model options. See \code{\link{HMmdl}}, \code{\link{MSARmdl}}, or \code{\link{MSVARmdl}} documentation for available and default values.
#'   \item use_diff_init_sim: Value which determines the number of initial values to use when estimating models for null distribution. Default is set to use the same as specified in \code{mdl_h0_control} and \code{mdl_h1_control}.
#'   \item maxit: Int determining the budget of the nuisance-parameter search, as a cap on objective-function evaluations: passed as \code{maxf} to \code{pso} and as \code{max.call} to \code{GenSA} (both are evaluation counts, not iterations), and as \code{maxiter} to \code{GA} (generations, so roughly \code{popSize} times as many evaluations). Note that \code{GenSA} treats its cap as a soft bound and can substantially exceed it for higher-dimensional searches. Default is \code{50}.
#'   \item optim_control: List with optimization algorithm options. See \code{\link[pso]{psoptim}}, \code{\link[GenSA]{GenSA}}, \code{\link[GA]{ga}}. Default is \code{list()} (an empty list); the search budget is instead controlled by the separate \code{maxit} control above.
#' }
#'
#' @return List of class \code{MMCLRTest} (\code{S3} object) with attributes including:
#' \itemize{
#'   \item mdl_h0: List with restricted model attributes.
#'   \item mdl_h1: List with unrestricted model attributes.
#'   \item mdl_h0_mmc: List describing the parameter value at which the maximized Monte Carlo p-value is attained (or, when \code{box_boundary = "face"}, the boundary projection): \code{theta} (the parameter value, also returned as \code{theta_h0}), \code{logLike} (the log-likelihood of the null model there) and \code{note}. This value is not an estimate, so no standard errors or fitted quantities are reported for it; the null estimate and its standard errors are in \code{mdl_h0}. To simulate from it, use \code{simuMdl(mdledit(mdl_h0, theta_h0, p, q, k0, exog), p, q, k0, burnin, exog)}, where \code{q} is the number of series, \code{exog} is \code{TRUE} when \code{Z} was supplied, and \code{burnin} is the burn-in length (\code{control$burnin}).
#'     This gives a sample from the model at that parameter value with as many observations as the fit used (the
#'     sample length minus \code{p}). The samples simulated inside the test are as long as the observed sample
#'     (\code{sim_n}) and are not returned.
#'   \item mdl_h1_mmc: List with unrestricted model attributes (same as \code{mdl_h1}).
#'   \item LRT_0: Value of test statistic from observed data.
#'   \item pval: Maximized p-value of the Maximized Monte Carlo Likelihood Ratio Test.
#'   \item theta_h0: Maximizing nuisance parameter vector for the restricted model.
#'   \item theta_h1: Parameter vector of the unrestricted model.
#'   \item control: List with test procedure options used.
#'   \item mmc_optimout: Optimization output object returned by the selected optimizer (\code{pso}, \code{GenSA}, or \code{GA}). For \code{k0 >= 2} the search itself runs over a reduced parameter vector (the transition matrix contributes only its free entries), and the optimizer's reported solution (\code{$par} for \code{pso}/\code{GenSA}, \code{@solution} for \code{GA}) is mapped back to the full \code{theta} coordinates used everywhere else in the return value; other diagnostic fields inside \code{mmc_optimout} (e.g. \code{pso}'s \code{trace.stats$x}, \code{GenSA}'s \code{trace.mat}) are left in the reduced search coordinates.
#'   \item pval_0: Monte Carlo p-value at the initial (estimated) nuisance parameter values \code{theta_0} -- the Local MC point of the search. Present for every estimate-centered search; the reported \code{pval} satisfies \code{pval >= pval_0} by construction (enforced directly, not merely relied on from the optimizer's own search). With \code{box_boundary = "face"} the fitted point lies outside the searched set, so this field is replaced by \code{pval_proj}: the evaluation at the unclamped boundary projection of the fitted parameters (reported as \code{theta_face_proj}), with \code{pval >= pval_proj} enforced the same way.
#'   \item theta_low, theta_upp: The realized search box (full parameter coordinates, named) after every widening and clamp -- stored so it can be verified from saved output whether the box contained a target value.
#'   \item sim_n, sim_start: Number of observations of each simulated sample (equal to that of the observed sample) and
#'     the rule for the regime of its first date (\code{"stationary"}, or \code{"first"} with \code{box_boundary});
#'     see the section on simulated samples.
#'   \item optim_diagnostics: List with \code{type} (the optimizer, or \code{"early_stop"} when the search ended
#'     because of \code{threshold_stop}: either it was skipped, since the p-value at the starting point already met
#'     the threshold, or it ran and stopped once a candidate met it; in both cases the reported \code{pval} is a
#'     lower bound on the maximized p-value, which does not affect the decision not to reject at any level below
#'     \code{threshold_stop}; the optimizer used is in \code{control$type}, and \code{feval} tells whether a search
#'     ran), \code{convergence} (the optimizer's own exit code where it reports one), \code{feval} (exact number of
#'     objective evaluations, counted directly), \code{optimizer_feval} (the optimizer's own reported call count
#'     where one exists, as a cross-check), \code{pd_penalty_hits} (number of candidates excluded because an
#'     assembled regime covariance was not positive definite; \code{NA} when that gate is not active, i.e. for
#'     univariate models or when neither \code{box_boundary} nor \code{box_include} is in use),
#'     \code{margin_penalty_hits} (number of candidates excluded by the stationarity-margin gate of
#'     \code{box_match_constraints}; \code{NA} when no margin is in force), and \code{evaluated_range}
#'     (per-coordinate min/max of the candidates the optimizer evaluated, in the reduced search coordinates, named by
#'     the searched positions; \code{NULL} when the search was skipped by \code{threshold_stop}).
#'   \item boundary_mode, absorbing_regime, theta_face_proj, seed_repair: Present only when \code{box_boundary} is used -- the mode, the absorbing regime's index after canonical labeling (always \code{k0}), and (face mode) the unclamped boundary projection whose evaluation is \code{pval_proj} together with \code{seed_repair} (whether the clamped search seed's transient covariance needed the positive-definiteness repair, and the off-diagonal shrinkage factor applied). With \code{box_boundary} set, \code{mdl_h0} is returned in canonical regime order (see \code{\link{canonicalize_regimes}}).
#' }
#'
#' @section Simulated samples: Each simulated sample is generated entirely from the null model at the parameter
#'   value considered; no observed value of the series enters it. It has as many observations as the observed
#'   sample, and both models are fitted to it exactly as they are fitted to the observed sample (with \code{p}
#'   lags, a fit uses the first \code{p} values of the sample it is given as lags). Regressors \code{Z} are held
#'   at their observed values. For a null with \code{k0 > 1} regimes, the regime of the first simulated date is
#'   drawn from the stationary distribution of the transition matrix (the long-run share of time spent in each
#'   regime; see \code{\link{limP}}), so the regimes are in their long-run proportions from the first date. The
#'   first \code{p} values of each series are simple starting values (a mean plus an error), and the first
#'   \code{burnin} values are discarded. The observed series is thus treated as a stretch of a process that
#'   started long before the first date. Use a
#'   larger \code{burnin} when the autoregressive coefficients are close to a unit root, since the series then
#'   takes longer to settle. At a parameter value with an absorbing regime (a regime that is never left) the
#'   stationary distribution puts all its weight on that regime, so the simulated paths stay in it. If the
#'   transition matrix has several absorbing regimes the stationary distribution is not unique, and the one
#'   returned by \code{limP} is used (equal weights on the absorbing regimes when each is a single regime). With \code{box_boundary}, every path instead
#'   starts in the first regime with no burn-in (for a model without lags, \code{p = 0}, the regime of the first
#'   date is drawn as a transition out of the first regime); the regimes are ordered beforehand so that the first
#'   one is the regime with the smallest probability of staying. The returned \code{sim_n} and \code{sim_start} record the
#'   length of the simulated samples and the rule used for the first regime (\code{"stationary"} or
#'   \code{"first"}); the rule is set by the procedure, not by the user.
#'
#' @section Numerical policy for the LR statistic: For nested models the LR statistic is non-negative by
#' construction (the null fit embeds into the alternative parameter space with equal likelihood), so a negative
#' computed value is a numerical optimization artifact, unless the settings make the null model not nested in
#' the alternative (for example a larger transition bound or variance floor on the alternative than on the
#' null). Both the observed statistic and every simulated statistic are therefore floored at 0 (identically on
#' both sides, which preserves the exchangeability underlying the Monte Carlo p-value); a warning reports the
#' magnitude when it is non-negligible. For \code{k0 > 1}, the null log-likelihood is additionally floored at
#' the one-regime (linear) fit on both sides. Ties at 0 are handled by the randomized tie-breaking rule of
#' Dufour (2006) already implemented in \code{\link{MCpval}}; ties at the bottom of the support can only make
#' the test conservative. The regime variances are bounded away from zero
#'   during estimation (control \code{variance_constraint} of the model constructors, default \code{0.01} of the one-regime fit variance), because the Markov-switching likelihood is otherwise unbounded and degenerate solutions produce spurious likelihood-ratio spikes; the statistic is therefore a constrained-likelihood ratio, computed by the same rule for the observed and the simulated samples, which is all the Monte Carlo argument requires. Transition probabilities are not constrained unless a transition bound is set (\code{transition_constraint_h0}, \code{transition_constraint_h1}).
#'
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
  # The boundary procedures order the regimes of the null fit by persistence.
  obs <- .lr_observed(Y, p, q, k0, k1, Z, con, "MMCLRTest", canonical = !is.null(con$box_boundary))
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
    fb <- .mmc_face_bounds(mdl_h0, con)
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
  sim_con <- .sim_fit_controls(con, k0)
  mdl_h0_null_cont <- sim_con$h0
  mdl_h1_null_cont <- sim_con$h1
  # ----- Model used for simulation: samples of the same length as the observed
  # one, with the regressor rows of all dates (see .sim_null_model()).
  exog <- !is.null(Z)
  mdl_sim <- .sim_null_model(mdl_h0, Z, con[["Z_burnin"]], first_regime = !is.null(con$box_boundary))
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
  # definite is rejected (several series, and only when box_boundary or
  # box_include shapes the box); then the p-value is simulated. A rejected
  # candidate gets the penalty lambda and uses no random numbers. mmc_rec holds
  # the record and the counts of rejections.
  mmc_rec <- new.env(parent = emptyenv())
  mmc_rec$n <- 0L; mmc_rec$X <- list(); mmc_rec$v <- numeric(0); mmc_rec$pd_hits <- 0L; mmc_rec$margin_hits <- 0L
  mmc_rec$pd_active <- q > 1 && (!is.null(con$box_boundary) || !is.null(con$box_include))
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
  # p_ref; this is imposed here and not left to the optimizer. When the
  # reference point lies outside the box (face mode, or an estimate outside the
  # box under estim_union = FALSE) and p_ref is strictly larger than the best
  # p-value of the search, the reference point is the reported parameter.
  if ((is_face || start_moved) && !is_early_stop && p_ref > pval){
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
                           sim_start = if (is.null(con$box_boundary)) "stationary" else "first")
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



