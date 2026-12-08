# Helpers of MMCLRTest() and MMC_bounds(): first the helpers for the steps of
# MMCLRTest(), then the utilities for the search box and the search vector,
# then the helpers for the steps of MMC_bounds().

# Settings of MMCLRTest(): default values, the values given by the user, and
# every check that needs no estimation. Returns the settings, the number of
# series, the stationarity margin of the null fit, whether that margin also
# limits the search, and whether simulated samples start in the first regime.
.mmc_settings <- function(Y, Z, p, k0, k1, control){
  # ----- Default values
  con <- list(N = 99,
              burnin = 100,
              converge_check = NULL,
              workers = 0,
              mc_seed = NULL,
              type = "pso",
              eps = 0.1,
              CI_union = TRUE,
              lambda = 100,
              stationary_constraint = TRUE,
              phi_low = NULL,
              phi_upp = NULL,
              P_low = 0,
              P_upp = 1,
              variance_constraint = 0.01,
              variance_low = NULL,
              silence = FALSE,
              threshold_stop = 1,
              init_method = "warmstart",
              crn = TRUE,
              box_include = NULL,
              estim_union = TRUE,
              box_boundary = NULL,
              boundary_R = NULL,
              box_match_constraints = FALSE,
              transition_constraint_h0 = 0,
              transition_constraint_h1 = 0,
              Z_burnin = "mean",
              sim_start = NULL,
              mdl_h0_control = list(getSE = TRUE),
              mdl_h1_control = list(getSE = TRUE),
              use_diff_init_sim = NULL,
              maxit = 50,
              optim_control = list())
  # ----- Values given by the user
  nmsC <- names(con)
  con[(namc <- names(control))] <- control
  if(length(noNms <- namc[!namc %in% nmsC])){
    warning("unknown names in control: ", paste(noNms,collapse=", "), call. = FALSE)
  }
  con <- .resolve_variance_low(con, namc, "MMCLRTest")
  con$variance_low <- con$variance_constraint <- .validate_variance_low(con$variance_low, "MMCLRTest")
  con$lambda <- .validate_penalty(con$lambda, "MMCLRTest")
  con$init_method <- match.arg(con$init_method, c("warmstart", "random"))
  # A model control given by the user is merged with the defaults, so that a
  # control without 'getSE' keeps the default value.
  con$mdl_h0_control <- utils::modifyList(list(getSE = TRUE), con$mdl_h0_control)
  con$mdl_h1_control <- utils::modifyList(list(getSE = TRUE), con$mdl_h1_control)
  # ----- Checks on the data and the regime counts
  if (is.matrix(Y)){
    q <- ncol(Y)
  }else{
    stop("Observations Y must be a (T x q) matrix.", call. = FALSE)
  }
  if (k1 <= k0){
    stop("MMCLRTest: k1 must be greater than k0 (received k0 = ", k0, ", k1 = ", k1, ").", call. = FALSE)
  }
  .check_sim_inputs(Y, Z, con[["Z_burnin"]], "MMCLRTest")
  if (!is.null(con$estim_union) && (!is.logical(con$estim_union) || anyNA(con$estim_union) || length(con$estim_union) == 0L)){
    stop("MMCLRTest: 'estim_union' must be TRUE or FALSE, or a logical vector with one entry per parameter of the null model, without NA.", call. = FALSE)
  }
  # ----- Transition bounds given at the level of the test: each is written into
  # the corresponding model control unless that control states a bound of its
  # own. The controls are then used for the observed fit and, unchanged, for
  # every simulated sample, so the same bound applies on both sides.
  con$mdl_h0_control <- .apply_test_transition_constraint(con$mdl_h0_control, con[["transition_constraint_h0"]], k0, "transition_constraint_h0", "MMCLRTest")
  con$mdl_h1_control <- .apply_test_transition_constraint(con$mdl_h1_control, con[["transition_constraint_h1"]], k1, "transition_constraint_h1", "MMCLRTest")
  if ((con$CI_union==TRUE) & ((con$mdl_h0_control$getSE==FALSE) | (con$mdl_h1_control$getSE==FALSE))){
    con$mdl_h0_control$getSE <- TRUE
    con$mdl_h1_control$getSE <- TRUE
    warning("getSE was changed to be 'TRUE' because CI_union is 'TRUE'.", call. = FALSE)
  }
  # ----- box_match_constraints. A constraint in the model controls restricts
  # the fits (observed and simulated alike) and by itself leaves the search set
  # unchanged. With box_match_constraints = TRUE the stationarity margin of the
  # null fit also limits the search: through phi_low/phi_upp with one lag, and
  # by rejecting candidates outside the margin with two or more lags (see
  # .mmc_margin_wrap()). A bound on the transition probabilities never limits
  # the search set; P_low and P_upp do that.
  if (!is.logical(con$box_match_constraints) || length(con$box_match_constraints) != 1L || is.na(con$box_match_constraints)){
    stop("MMCLRTest: 'box_match_constraints' must be TRUE or FALSE.", call. = FALSE)
  }
  sc_delta <- .validate_stationarity_constraint(con$mdl_h0_control[["stationarity_constraint"]], "MMCLRTest")
  margin_active <- con$box_match_constraints && sc_delta > 0 && p > 0 && q == 1
  if (con$box_match_constraints){
    if (sc_delta > 0 && p > 0){
      if (!isTRUE(con$stationary_constraint)){
        stop("MMCLRTest: 'stationarity_constraint' in mdl_h0_control keeps every fit inside the stationarity margin, but 'stationary_constraint = FALSE' asks the search to leave the stationary region -- contradictory controls. Set box_match_constraints = FALSE to search beyond the estimation constraint set (the search set then no longer matches the maintained null space).", call. = FALSE)
      }
      if (p == 1 && q == 1){
        con$phi_upp <- if (is.null(con$phi_upp)) 1 - sc_delta else pmin(con$phi_upp, 1 - sc_delta)
        con$phi_low <- if (is.null(con$phi_low)) -(1 - sc_delta) else pmax(con$phi_low, -(1 - sc_delta))
      }
    }
  }
  # ----- box_boundary. The boundary procedures simulate every sample with the
  # regime path started in the first regime, without burn-in, and with the
  # regimes ordered by persistence. A call with settings that contradict this
  # is an error; the settings are not adjusted.
  if (!is.null(con$box_boundary)){
    con$box_boundary <- match.arg(con$box_boundary, c("union", "face"))
    if (k0 < 2){
      stop("MMCLRTest: 'box_boundary' requires a null with k0 >= 2 regimes (a one-regime null has no transition matrix, so the boundary face is undefined).", call. = FALSE)
    }
    if (con$burnin != 0){
      stop("MMCLRTest: 'box_boundary' requires burnin = 0 -- the boundary family simulates every candidate transient-start (the chain initialized in the transient regime), and a burnin would consume the transient era and compare against the wrong process. Set control$burnin = 0 explicitly.", call. = FALSE)
    }
    if (con$P_upp < 1 || con$P_low > 0){
      stop("MMCLRTest: 'box_boundary' requires P_low = 0 and P_upp = 1 -- the stretched box must reach the absorbing face (p = 1 and 0 entries), and a tighter clamp contradicts it.", call. = FALSE)
    }
    if (identical(con$box_boundary, "face") && !is.null(con$box_include)){
      stop("MMCLRTest: 'box_include' is not meaningful with box_boundary = \"face\" -- the face set is defined by the boundary_R ranges and the pinned coordinates, not by the eps/CI box that box_include stretches.", call. = FALSE)
    }
    if (identical(con$box_boundary, "face") && is.logical(con$estim_union) && any(!con$estim_union, na.rm = TRUE)){
      stop("MMCLRTest: 'estim_union = FALSE' is not meaningful with box_boundary = \"face\" -- the face set is defined by the boundary_R ranges and the pinned coordinates, not by intervals around the estimate or ranges given in box_include.", call. = FALSE)
    }
    con$boundary_R <- .validate_boundary_R(con$boundary_R)
  }
  # ----- Rule for the regime of the first date of each simulated sample
  first_regime <- .resolve_sim_start(con[["sim_start"]], k0, con$burnin, "MMCLRTest",
                                     boundary = !is.null(con$box_boundary))
  list(con = con, q = q, sc_delta = sc_delta, margin_active = margin_active,
       first_regime = first_regime)
}

# The vector the optimizer searches over in MMCLRTest(). Entries of the
# transition matrix that follow from the others, and entries held fixed, are
# left out; the starting point is the estimate, or the nearest point of the
# box when the estimate lies outside it. Returns the positions searched
# ('reduced_idx'), the description of the entries that follow from the others
# ('rp', see .mmc_derived_P_index()), whether the starting point was moved, and
# the starting point and limits in search coordinates.
.mmc_search_vector <- function(theta_0, theta_low, theta_upp, mdl_h0, k0, is_face, fb, pinned_idx){
  # With several regimes, one entry of each column of the transition matrix
  # follows from the others (the column sums to 1) and is not searched. Entries
  # held fixed (boundary face) are not searched either. With one regime every
  # position is searched.
  if (k0 > 1){
    mmc_rp <- .mmc_derived_P_index(theta_0, mdl_h0$theta_P_ind, k0, fixed_full_idx = pinned_idx)
    derived_nonNA <- mmc_rp$derived_full_idx[!is.na(mmc_rp$derived_full_idx)]
    reduced_idx <- setdiff(seq_along(theta_0), c(derived_nonNA, pinned_idx))
  } else {
    mmc_rp <- NULL
    reduced_idx <- seq_along(theta_0)
  }
  # The search starts at the estimate, which MMC_bounds() has checked to lie in
  # the box. On the boundary face it starts at the projection of the estimate
  # moved inside the box. With estim_union = FALSE the estimate can lie outside
  # the box; the search then starts at the nearest point of the box, and the
  # estimate is still evaluated once by MMCLRTest().
  theta_start      <- if (is_face) fb$proj_clamped else theta_0
  start_moved      <- !is_face && any(theta_0 < theta_low | theta_0 > theta_upp)
  if (start_moved){
    theta_start <- .mmc_project_start(theta_0, theta_low, theta_upp, mdl_h0$theta_P_ind, k0)
    names(theta_start) <- names(theta_0)
  }
  theta_0_search   <- theta_start[reduced_idx]
  theta_low_search <- theta_low[reduced_idx]
  theta_upp_search <- theta_upp[reduced_idx]
  if (length(theta_0_search) != length(theta_low_search) ||
      length(theta_0_search) != length(theta_upp_search)){
    # pso accepts vectors of different lengths without complaint.
    stop("MMCLRTest: internal error building the nuisance-parameter search vector -- ",
         "lengths differ (par ", length(theta_0_search), ", lower ", length(theta_low_search),
         ", upper ", length(theta_upp_search), ").", call. = FALSE)
  }
  list(rp = mmc_rp, reduced_idx = reduced_idx, start_moved = start_moved,
       par = theta_0_search, lower = theta_low_search, upper = theta_upp_search)
}

# Internal seeds and innovations of MMCLRTest(). The innovations are drawn once
# and reused at every candidate (Dufour 2006, Proposition 4.2). The order of
# the calls to the random number generator is part of the documented behaviour.
.mmc_predraw <- function(con, mdl_h0, k0){
  # ----- Three internal seeds: optimizer, workers, common random numbers. They
  # are drawn from the generator (after set.seed(mc_seed) when mc_seed is given)
  # and the generator is then set to mc_seed again (when given), so the
  # innovations below do not depend on them. Drawing them, instead of using mc_seed + 1, mc_seed + 2,
  # keeps the streams of consecutive values of mc_seed apart. With mc_seed =
  # NULL, crn = FALSE and no workers, no internal seed is drawn and the whole
  # run continues the random numbers of the calling script.
  need_early_seeds <- (!is.null(con$mc_seed)) || isTRUE(con$crn) || (con$workers > 0)
  if (need_early_seeds){
    if (!is.null(con$mc_seed)) set.seed(con$mc_seed)
    internal_seeds <- sample.int(.Machine$integer.max, 3L)
  }
  # ----- Innovations: a buffer of 1.5 N + 10 samples, each with one row per
  # simulated date (burn-in included) and one column per series
  N_buffer <- ceiling(con$N * 1.5) + 10
  Teps <- mdl_h0$n + mdl_h0$p + con$burnin   # T + burnin
  q_dim <- mdl_h0$q
  if (!is.null(con$mc_seed)) set.seed(con$mc_seed)
  predrawn_eps <- lapply(seq_len(N_buffer), function(i) matrix(rnorm(Teps * q_dim), Teps, q_dim))
  # uniform numbers for the regime path (several regimes only)
  predrawn_state_rand <- NULL
  if (k0 > 1) {
    predrawn_state_rand <- matrix(runif(Teps * N_buffer), Teps, N_buffer)
  }
  list(need_early_seeds = need_early_seeds,
       internal_seeds = if (need_early_seeds) internal_seeds else NULL,
       eps = predrawn_eps, state_rand = predrawn_state_rand)
}

# Common random numbers for MMCLRTest(). The returned function sets the
# generator (and the worker streams, if any) to the same seed before every
# evaluation of the p-value function, so that the random starting values of
# the fits are the same at every candidate. Together with the innovations
# drawn once, this makes the simulated p-value a fixed function of the
# candidate during the search (Dufour 2006, Proposition 4.2). The state of the
# generator is saved before and restored after each evaluation, so the
# optimizer's own random numbers are not affected.
.mmc_crn_wrap <- function(objfn, crn, crn_seed){
  force(objfn); force(crn); force(crn_seed)
  if (!isTRUE(crn)) return(objfn)
  function(...){
    if (!exists(".Random.seed", envir = globalenv(), inherits = FALSE)) stats::runif(1)
    old_seed <- get(".Random.seed", envir = globalenv())
    on.exit(assign(".Random.seed", old_seed, envir = globalenv()), add = TRUE)
    set.seed(crn_seed)
    cl <- .MSTest_cluster_env$cl   # looked up at call time (may be NULL)
    if (!is.null(cl)) parallel::clusterSetRNGStream(cl, iseed = crn_seed)
    objfn(...)
  }
}

# Runs the optimizer chosen in MMCLRTest() over the search vector. The
# arguments in '...' are those of the p-value function that stay the same at
# every candidate; they are passed on to it unchanged. Returns the best point (search coordinates), its p-value,
# the optimizer's own output and the optimizer settings as used.
.mmc_run_optimizer <- function(con, par, lower, upper, obj_min, obj_max, ...){
  if (con$type=="pso"){
    con$optim_control$trace.stats <- TRUE
    con$optim_control$trace <- as.numeric(con$silence==FALSE)
    con$optim_control$abstol <- -con$threshold_stop
    con$optim_control$maxf <- con$maxit
    con$optim_control$REPORT <- 1
    out   <- pso::psoptim(par = par, fn = obj_min, lower = lower, upper = upper,
                          gr = NULL, control = con$optim_control, ...)
    theta <- out$par
    pval  <- -out$value
  }else if(con$type=="GenSA"){
    con$optim_control$trace.mat <- TRUE
    con$optim_control$verbose <- con$silence==FALSE
    con$optim_control$threshold.stop <- -con$threshold_stop
    con$optim_control$max.call <- con$maxit
    out   <- GenSA::GenSA(par = par, fn = obj_min, lower = lower, upper = upper,
                          control = con$optim_control, ...)
    theta <- out$par
    pval  <- -out$value
  }else if(con$type=="GA"){
    # The population size defaults to 10 (GA's own default of 50 would cost
    # 50 simulated p-values per generation). Other GA settings given in
    # 'optim_control' are passed on; names used by the test itself are ignored.
    ga_ctrl <- con$optim_control
    if (is.null(ga_ctrl)) ga_ctrl <- list()
    if (is.null(ga_ctrl$popSize)) ga_ctrl$popSize <- 10
    ga_fixed <- c(list(type = "real-valued", fitness = obj_max), list(...),
                  list(lower = lower, upper = upper,
                       maxiter = con$maxit, maxFitness = con$threshold_stop,
                       monitor = (con$silence==FALSE),
                       suggestions = if (all(par >= lower) && all(par <= upper)) t(par) else NULL))
    ga_ctrl <- ga_ctrl[setdiff(names(ga_ctrl), names(ga_fixed))]
    out   <- do.call(GA::ga, c(ga_fixed, ga_ctrl))
    theta <- as.matrix(out@solution[1,])
    pval  <- out@fitnessValue
  }else{
    stop("'type' must be one of 'pso', 'GenSA', or 'GA'.", call. = FALSE)
  }
  list(theta = theta, pval = pval, out = out, optim_control = con$optim_control)
}

# What the search of MMCLRTest() did. The number of p-value evaluations and
# the range of the evaluated candidates come from the record kept during the
# search, so they are exact for every optimizer.
.mmc_diagnostics <- function(mmc_rec, mmc_out, con, is_early_stop, pval, search_names){
  eval_range <- NULL
  if (mmc_rec$n > 0){
    Xm <- do.call(rbind, mmc_rec$X)
    eval_range <- rbind(min = apply(Xm, 2, min), max = apply(Xm, 2, max))
    colnames(eval_range) <- search_names
  }
  optim_convergence <- if (is_early_stop) NA_integer_
    else if (con$type == "pso") mmc_out$convergence
    else if (con$type == "GA") as.integer(mmc_out@iter)
    else NA_integer_
  # The optimizer's own reported call count, where one exists, as a
  # cross-check against the recorder's exact count (GA reports iterations,
  # not calls, so it has none).
  optimizer_feval <- if (is_early_stop) 0L
    else if (con$type == "pso") as.integer(mmc_out$counts[["function"]])
    else if (con$type == "GenSA") as.integer(mmc_out$counts)
    else NA_integer_
  # "early_stop" marks every exit caused by threshold_stop: the search was
  # skipped (the p-value at the starting point already met the threshold), or it
  # ran and ended once a candidate met the threshold. In both cases the reported
  # p-value is a lower bound on the maximized p-value. Whether a search ran is
  # told by 'feval' (0 when it was skipped); the optimizer is in control$type.
  threshold_hit <- is_early_stop || isTRUE(pval >= con$threshold_stop)
  optim_diagnostics <- list(type = if (threshold_hit) "early_stop" else con$type,
                            convergence = optim_convergence,
                            feval = mmc_rec$n,
                            optimizer_feval = optimizer_feval,
                            pd_penalty_hits = if (isTRUE(mmc_rec$pd_active)) mmc_rec$pd_hits else NA_integer_,
                            margin_penalty_hits = if (isTRUE(mmc_rec$margin_active)) mmc_rec$margin_hits else NA_integer_,
                            evaluated_range = eval_range)
  optim_diagnostics
}


# ---------------------------------------------------------------------------- #
# Search over the transition matrix in MMCLRTest().
#
# Each column of the transition matrix P sums to 1. If the optimizer moved the
# k0^2 entries of P independently, almost no candidate would satisfy this and
# nearly every candidate would be rejected. So only k0 - 1 entries of each
# column are searched, and the remaining entry is computed as 1 minus their
# sum. The parameter vector, its indicators, the standard errors, the names
# and every reported output keep all k0^2 entries; only the vector given to
# the optimizer is shorter.
#
# In the code, the searched vector is theta_reduced, the computed entry of
# each column is 'derived' (derived_full_idx), and values held fixed by the
# caller are 'pinned' (pinned_idx, pinned_vals).

# For each column of P, the entry that is computed and not searched. It is
# chosen once, from the estimate, for the whole search: the largest entry of
# the column, which leaves the searched entries the most room before the
# computed entry leaves [0, 1]. Positions in 'fixed_full_idx' are held fixed
# by the caller (the search on the boundary face holds fixed the column of the
# absorbing regime and the parameters kept at their estimates) and cannot be
# chosen. A column whose entries are all held fixed needs no computed entry:
# it is marked NA and skipped when a candidate is rebuilt and checked; the
# caller checks once that its values sum to 1.
.mmc_derived_P_index <- function(theta_0, theta_P_ind, k0, fixed_full_idx = integer(0)){
  full_idx <- which(as.numeric(theta_P_ind) == 1)
  if (length(full_idx) != k0*k0){
    stop("MMC_bounds: theta_P_ind does not mark k0^2 entries of theta; cannot reduce the transition-matrix search.")
  }
  # vec(P) is stored column by column in theta, so a k0 x k0 matrix filled
  # column by column with these positions gives, in row i and column j, the
  # position in theta of that entry of P.
  pos_mat <- matrix(full_idx, k0, k0)
  derived_full_idx <- rep(NA_integer_, k0)
  for (j in seq_len(k0)){
    col_positions <- pos_mat[, j]
    eligible <- setdiff(col_positions, fixed_full_idx)
    if (length(eligible) > 0L){
      derived_full_idx[j] <- eligible[which.max(theta_0[eligible])]
    }
  }
  list(pos_mat = pos_mat, derived_full_idx = derived_full_idx, full_idx = full_idx)
}

# Full parameter vector from the search vector: the values held fixed are
# written first, the searched entries are copied into place, and the computed
# entry of each column of P is set to 1 minus the sum of the other entries of
# that column (fixed ones included). The column then sums to 1 up to rounding.
# A column without a computed entry (NA: every entry held fixed) is skipped.
# With the default arguments nothing is held fixed.
.mmc_reassemble_theta <- function(theta_reduced, reduced_idx, derived_full_idx, pos_mat, npar,
                                  pinned_idx = integer(0), pinned_vals = numeric(0)){
  theta_full <- numeric(npar)
  if (length(pinned_idx) > 0) theta_full[pinned_idx] <- pinned_vals
  theta_full[reduced_idx] <- as.numeric(theta_reduced)
  for (j in seq_len(ncol(pos_mat))){
    if (is.na(derived_full_idx[j])) next
    col_positions <- pos_mat[, j]
    free_in_col <- setdiff(col_positions, derived_full_idx[j])
    theta_full[derived_full_idx[j]] <- 1 - sum(theta_full[free_in_col])
  }
  theta_full
}

# Makes an objective that takes the full parameter vector (obj_min, which
# returns minus the p-value, or obj_max, which returns the p-value) accept the
# search vector. The full vector is rebuilt; if a computed entry of P falls
# outside [P_low, P_upp] or outside its interval of the search box, the
# candidate gets the penalty value (a value of the objective that can never be
# the maximum, so the candidate is never chosen) and the objective is not
# called, so no sample is simulated and no random number is used. Moving such
# an entry back into its interval would not be a remedy: the column would no
# longer sum to 1, and the simulators would reject the candidate after
# simulation draws were spent.
.mmc_reduced_wrap <- function(objfn_full, reduced_idx, derived_full_idx, pos_mat, npar,
                              theta_low, theta_upp, P_low, P_upp, penalty_value,
                              pinned_idx = integer(0), pinned_vals = numeric(0)){
  force(objfn_full); force(reduced_idx); force(derived_full_idx); force(pos_mat)
  force(npar); force(theta_low); force(theta_upp); force(P_low); force(P_upp); force(penalty_value)
  force(pinned_idx); force(pinned_vals)
  # Columns without a computed entry (NA: every entry held fixed) are not
  # checked here; their values are constants that sum to 1. Leaving the NA in
  # the index would put NA into the comparison below.
  derived_chk <- derived_full_idx[!is.na(derived_full_idx)]
  function(theta_reduced, ...){
    theta_full <- .mmc_reassemble_theta(theta_reduced, reduced_idx, derived_full_idx, pos_mat, npar,
                                        pinned_idx, pinned_vals)
    dv <- theta_full[derived_chk]
    infeasible <- any(dv < P_low) || any(dv > P_upp) ||
      any(dv < theta_low[derived_chk]) || any(dv > theta_upp[derived_chk])
    if (infeasible) return(penalty_value)
    objfn_full(theta_full, ...)
  }
}

# An interval for each parameter cannot express that a covariance matrix is
# positive definite. For a model with several series the search set is
# therefore the box intersected with the admissible parameter space: a
# candidate whose regime covariance matrix is not positive definite (smallest
# eigenvalue not above .mmc_psd_tol of the largest, see below) gets the
# penalty value, before any simulation and without using random numbers. The
# wrapped objective takes the full parameter vector, so the check sees
# complete covariance matrices. The p-values at the estimate and at the
# projection on the boundary face are computed without the search wrappers and
# are not subject to this check.
.mmc_admissible_wrap <- function(objfn, psd_blocks, q, penalty_value, count_env){
  force(objfn); force(psd_blocks); force(q); force(penalty_value); force(count_env)
  function(theta_full, ...){
    for (bidx in psd_blocks){
      Sig <- covar_unvech(as.numeric(theta_full)[bidx], q)
      # an entry that is not finite cannot belong to a covariance matrix
      if (!all(is.finite(Sig))){
        count_env$pd_hits <- count_env$pd_hits + 1L
        return(penalty_value)
      }
      lam <- eigen((Sig + t(Sig)) / 2, symmetric = TRUE, only.values = TRUE)$values
      if (min(lam) <= .mmc_psd_tol(max(lam))){
        count_env$pd_hits <- count_env$pd_hits + 1L
        return(penalty_value)
      }
    }
    objfn(theta_full, ...)
  }
}

# When the search is limited to the stationarity margin of the null fit
# (box_match_constraints = TRUE), the search set is the box intersected with
# the set where the spectral radius of the companion matrix is at most 1 -
# delta, where delta is the stationarity margin of the null fit
# (stationarity_constraint). With one lag the limits of the box already impose
# it; with two or more lags that set is not a box, so a candidate outside it
# gets the penalty value here, before any simulation and without using random
# numbers. The wrapped objective takes the full parameter vector. The p-value
# at the estimate is computed without this wrapper (a fit under the margin
# satisfies it).
.mmc_margin_wrap <- function(objfn, phi_idx, radius_bound, penalty_value, count_env){
  force(objfn); force(phi_idx); force(radius_bound); force(penalty_value); force(count_env)
  function(theta_full, ...){
    ph <- as.numeric(theta_full)[phi_idx]
    if (!all(is.finite(ph)) || .phi_companion_radius(ph) > radius_bound + 1e-12){
      count_env$margin_hits <- count_env$margin_hits + 1L
      return(penalty_value)
    }
    objfn(theta_full, ...)
  }
}

# Stores every candidate the optimizer evaluates (search vector) and its
# objective value in 'rec_env', then calls the objective. It uses no random
# numbers and changes no result, so it is always on, and the counts and ranges
# reported in optim_diagnostics are exact for every optimizer: pso stores
# candidates only when trace > 0 (never with silence = TRUE), and GenSA and GA
# do not store them.
.mmc_record_wrap <- function(objfn, rec_env){
  force(objfn); force(rec_env)
  function(theta_reduced, ...){
    val <- objfn(theta_reduced, ...)
    n <- rec_env$n + 1L
    rec_env$n <- n
    rec_env$X[[n]] <- as.numeric(theta_reduced)
    rec_env$v[n] <- as.numeric(val)[1L]
    val
  }
}
# ---------------------------------------------------------------------------- #

# 'eps' is one number (used for every parameter) or a vector with one entry
# per parameter. A length that divides length(theta_0) would be recycled by R
# without a warning, so only length 1 or length(theta_0) is accepted. eps = 0
# is valid (the interval around the estimate is then only as wide as CI_union
# and the other box settings make it; with CI_union = FALSE it has zero
# width), but GenSA does not accept an interval of zero width ("Lower and
# upper bounds are not consistent"), while pso and GA do. For GenSA a zero
# entry is therefore replaced by 1e-8. The value returned is the one to use.
.validate_mmc_eps <- function(eps, n_theta, fn_name = "MMC_bounds", method = NULL){
  if (!is.numeric(eps) || !(length(eps) %in% c(1L, n_theta))){
    stop(fn_name, ": 'eps' must have length 1 or length(theta_0) = ", n_theta,
         " (received length ", length(eps), "). A length that merely divides ",
         n_theta, " evenly is not accepted: it would recycle silently rather than ",
         "apply to the parameter block a user likely intended.")
  }
  if (any(!is.finite(eps))){
    stop(fn_name, ": 'eps' must be finite (received ",
         paste(eps[!is.finite(eps)], collapse = ", "), ").")
  }
  if (any(eps < 0)){
    stop(fn_name, ": 'eps' must be non-negative (received ",
         paste(eps[eps < 0], collapse = ", "), ").")
  }
  if (isTRUE(method == "GenSA") && any(eps == 0)){
    eps[eps == 0] <- 1e-8
  }
  eps
}

# A limit of the search box (phi_low, phi_upp, P_low, P_upp, variance_low)
# that is not finite, for example an NA typed by mistake, would enter the
# limits unnoticed and stop a later comparison with R's message about a
# missing value. It is reported here by name. allow_null = FALSE is for a
# setting that always has a value (the variance limit), where NULL is also a
# mistake. With 'n' given (phi_low, phi_upp), the length must be 1 or n.
.validate_box_control <- function(x, nm, fn_name, allow_null = TRUE, n = NULL){
  if (is.null(x)){
    if (allow_null) return(x)
    stop(fn_name, ": '", nm, "' must not be NULL.")
  }
  if (!is.numeric(x) || any(!is.finite(x))){
    stop(fn_name, ": '", nm, "' must be finite (received ",
         paste(x, collapse = ", "), ").")
  }
  if (!is.null(n) && !(length(x) %in% c(1L, n))){
    stop(fn_name, ": '", nm, "' must be one number or have one entry per autoregressive coefficient (",
         n, "); received ", length(x), " entries.")
  }
  x
}

# 'box_include' gives, per parameter, a value or a range the search box must
# contain (NA: nothing requested for that parameter): a vector with one value
# per parameter, or a matrix with 2 rows (lower end, upper end) and one column
# per parameter. The length (number of columns) must be exactly
# length(theta_0). Values are never recycled, because a value applied to the
# wrong parameter would go unnoticed. Every entry that is not NA must be
# finite. Returns the lower and upper ends as two vectors (equal for a single
# value).
.validate_box_include <- function(x, n_theta, fn_name = "MMC_bounds", nm = NULL){
  if (is.null(x)) return(x)
  who <- function(i) if (is.null(nm)) paste("position", i) else nm[i]
  par_list <- if (is.null(nm)) "" else paste0(": ", paste(nm, collapse = ", "))
  # rep(NA, n) is logical and is the natural way to write a vector of NAs; it
  # is accepted and means that nothing is requested.
  if (is.logical(x) && all(is.na(x))) storage.mode(x) <- "numeric"
  if (!is.numeric(x)){
    stop(fn_name, ": 'box_include' must be a numeric vector (received ",
         class(x)[1], "), with NA for coordinates that are not stretched.")
  }
  if (is.matrix(x)){
    # a range per parameter: row 1 = lower end, row 2 = upper end
    if (nrow(x) != 2L || ncol(x) != n_theta){
      stop(fn_name, ": 'box_include' given as a matrix must have 2 rows (lower end, upper end) and one column per parameter of the null model (",
           n_theta, par_list, "); it has ", nrow(x), " row(s) and ", ncol(x), " column(s). Use an NA column for a parameter that is left alone.")
    }
    lo <- as.numeric(x[1, ]); up <- as.numeric(x[2, ])
    half <- xor(is.na(lo), is.na(up))
    if (any(half)){
      stop(fn_name, ": 'box_include' gives only one end of the range for ",
           paste(who(which(half)), collapse = ", "), "; give both ends, or NA for both.")
    }
  } else {
    if (length(x) != n_theta){
      stop(fn_name, ": 'box_include' given as a vector must have one entry per parameter of the null model (",
           n_theta, par_list, "); it has ", length(x), ". Use NA for a parameter that is left alone.")
    }
    lo <- as.numeric(x); up <- lo
  }
  if (any(is.infinite(c(lo, up)) | is.nan(c(lo, up)))){
    bad <- unique(c(lo, up)[is.infinite(c(lo, up)) | is.nan(c(lo, up))])
    stop(fn_name, ": 'box_include' entries must be finite or NA (received ",
         paste(bad, collapse = ", "), ").")
  }
  inv <- which(!is.na(lo) & lo > up)
  if (length(inv) > 0){
    stop(fn_name, ": 'box_include' gives a range whose lower end is above its upper end for ",
         paste(who(inv), collapse = ", "), ".")
  }
  list(low = lo, upp = up)
}

# 'estim_union' says, per parameter, whether the interval built around the
# estimate (eps, CI_union) is part of the search box. TRUE (the default) for
# every parameter is the ordinary box. A single value is used for all
# parameters; otherwise one value per parameter.
.validate_estim_union <- function(x, n_theta, fn_name = "MMC_bounds", nm = NULL){
  if (is.null(x)) return(rep(TRUE, n_theta))
  if (!is.logical(x) || anyNA(x) || !(length(x) %in% c(1L, n_theta))){
    stop(fn_name, ": 'estim_union' must be TRUE or FALSE, or a logical vector with one entry per parameter of the null model (",
         n_theta, if (is.null(nm)) "" else paste0(": ", paste(nm, collapse = ", ")), "), without NA.")
  }
  if (length(x) == 1L) rep(x, n_theta) else as.logical(x)
}

# Starting point of the search when the estimate lies outside the box (possible
# only for parameters with estim_union = FALSE): each coordinate is moved to the
# nearest point of its interval. A transition column with an entry outside its
# interval is replaced by the point of {entries within their intervals, sum 1}
# closest to the estimated column (Euclidean projection: each entry of
# y - lambda moved into its interval, with lambda chosen so that the entries sum
# to 1), so that the start is a transition matrix.
.mmc_project_start <- function(theta_0, theta_low, theta_upp, P_ind, k){
  th <- pmin(pmax(as.numeric(theta_0), theta_low), theta_upp)
  if (isTRUE(k > 1)){
    Ppos <- which(as.numeric(P_ind) == 1)
    for (j in seq_len(k)){
      idx <- Ppos[((j - 1) * k + 1):(j * k)]
      y <- as.numeric(theta_0)[idx]; l <- theta_low[idx]; u <- theta_upp[idx]
      if (all(y >= l & y <= u)) next
      if (sum(l) > 1 + 1e-12 || sum(u) < 1 - 1e-12){
        stop("MMCLRTest: the search box leaves no admissible values for column ", j,
             " of the transition matrix (its intervals cannot sum to 1: lower ends sum to ",
             signif(sum(l), 6), ", upper ends to ", signif(sum(u), 6), ").", call. = FALSE)
      }
      g <- function(lam) sum(pmin(pmax(y - lam, l), u)) - 1
      lam_lo <- min(y - u); lam_hi <- max(y - l)
      lam <- if (g(lam_lo) <= 0) lam_lo else if (g(lam_hi) >= 0) lam_hi else
        stats::uniroot(g, c(lam_lo, lam_hi), tol = 1e-14)$root
      th[idx] <- pmin(pmax(y - lam, l), u)
    }
  }
  th
}

# The ranges 'boundary_R' for the parameters of the transient regimes in the
# boundary search, which are set from moments of the data. The user can change
# them; they are never narrowed automatically: the size of the boundary test
# is bounded by the level plus the probability that the true parameters of the
# transient regimes lie outside these ranges, so ranges that are too narrow
# can make the test reject too often.
.validate_boundary_R <- function(bR, fn_name = "MMCLRTest"){
  def <- list(mu_mult = 5, sigma_mult = 4, p_range = c(0.05, 0.95))
  if (is.null(bR)) bR <- list()
  if (!is.list(bR)) stop(fn_name, ": 'boundary_R' must be a list.")
  bad <- setdiff(names(bR), names(def))
  if (length(bad) > 0) stop(fn_name, ": unknown names in boundary_R: ", paste(bad, collapse = ", "))
  bR <- utils::modifyList(def, bR)
  if (!is.numeric(bR$mu_mult) || length(bR$mu_mult) != 1 || !is.finite(bR$mu_mult) || bR$mu_mult <= 0)
    stop(fn_name, ": boundary_R$mu_mult must be a single finite positive number.")
  if (!is.numeric(bR$sigma_mult) || length(bR$sigma_mult) != 1 || !is.finite(bR$sigma_mult) || bR$sigma_mult <= 0)
    stop(fn_name, ": boundary_R$sigma_mult must be a single finite positive number.")
  if (!is.numeric(bR$p_range) || length(bR$p_range) != 2 || any(!is.finite(bR$p_range)) ||
      bR$p_range[1] <= 0 || bR$p_range[2] >= 1 || bR$p_range[1] >= bR$p_range[2])
    stop(fn_name, ": boundary_R$p_range must be two increasing values strictly inside (0, 1).")
  bR
}

# Positions in theta of the groups of parameters used by the boundary search.
# The fit must have its regimes ordered by canonicalize_regimes(): transient
# regimes first, absorbing regime last. Two groups are distinguished, under
# these names in the code. 'rough': the parameters that only the observations
# before absorption identify, namely the entries of the switching parameters
# that belong to the transient regimes, and the columns of P of the transient
# regimes. 'clean': the parameters that the whole sample identifies, namely a
# mean or variance common to all regimes, the autoregressive coefficients, the
# coefficients of the regressors (which do not switch) and the mean and
# variance of the absorbing regime itself. The column of P of the absorbing
# regime belongs to neither group; it is returned separately (abs_diag_idx,
# abs_off_idx). With several series each regime has its own segment
# vech(Sigma) in theta; for the segments of the transient regimes the function
# also returns which entries are variances and which two series each
# covariance refers to, so that a range can be set for every entry.
.mmc_boundary_blocks <- function(mdl_h0){
  k0 <- mdl_h0$k
  q  <- mdl_h0$q
  Nsig <- q * (q + 1) / 2
  P_idx <- which(as.numeric(mdl_h0$theta_P_ind) == 1)
  pos_mat <- matrix(P_idx, k0, k0)
  mu_idx  <- which(as.numeric(mdl_h0$theta_mu_ind) == 1)
  sig_idx <- which(as.numeric(mdl_h0$theta_sig_ind) == 1)
  rough_mu <- integer(0); rough_sig <- integer(0); clean_idx <- integer(0)
  if (isTRUE(mdl_h0$msmu)){
    rough_mu  <- mu_idx[seq_len((k0 - 1) * q)]
    clean_idx <- c(clean_idx, mu_idx[((k0 - 1) * q + 1):(k0 * q)])
  } else {
    clean_idx <- c(clean_idx, mu_idx)
  }
  if (isTRUE(mdl_h0$msvar)){
    rough_sig <- sig_idx[seq_len((k0 - 1) * Nsig)]
    clean_idx <- c(clean_idx, sig_idx[((k0 - 1) * Nsig + 1):(k0 * Nsig)])
  } else {
    clean_idx <- c(clean_idx, sig_idx)
  }
  if (mdl_h0$p > 0){
    clean_idx <- c(clean_idx, which(as.numeric(mdl_h0$theta_phi_ind) == 1))
  }
  if (!is.null(mdl_h0$theta_x_ind)){
    clean_idx <- c(clean_idx, which(as.numeric(mdl_h0$theta_x_ind) == 1))
  }
  # vech(Sigma) stacks the lower triangle column by column (covar_vech), so
  # entry r of a regime's segment refers to the pair of series vech_pairs[r,
  # ]. theta_var_ind marks the variances (diagonal entries) within each
  # segment.
  #
  # For every covariance of a transient regime, the positions in theta of its
  # two variances are taken from the segment of the same regime, so the limits
  # +/- sqrt(U_i * U_j) set later (U_i, U_j: the upper limits of the two
  # variances) are specific to each regime, for any number of transient
  # regimes.
  vech_pairs <- which(lower.tri(diag(q), diag = TRUE), arr.ind = TRUE)
  vech_pairs <- vech_pairs[order(vech_pairs[, "col"], vech_pairs[, "row"]), , drop = FALSE]
  var_ind <- as.numeric(mdl_h0$theta_var_ind)
  rough_sig_diag <- rough_sig[var_ind[rough_sig] == 1]
  rough_sig_off  <- rough_sig[var_ind[rough_sig] == 0]
  diag_within <- which(vech_pairs[, 1] == vech_pairs[, 2])   # vech position of (i,i), i = 1..q
  off_within  <- which(vech_pairs[, 1] != vech_pairs[, 2])
  n_seg <- length(rough_sig) %/% Nsig
  off_diag_i <- integer(0); off_diag_j <- integer(0)
  for (m in seq_len(n_seg)){
    seg <- rough_sig[((m - 1) * Nsig + 1):(m * Nsig)]
    off_diag_i <- c(off_diag_i, seg[diag_within[vech_pairs[off_within, 1]]])
    off_diag_j <- c(off_diag_j, seg[diag_within[vech_pairs[off_within, 2]]])
  }
  list(rough_mu = rough_mu, rough_sig = rough_sig,
       rough_sig_diag = rough_sig_diag, rough_sig_off = rough_sig_off,
       off_diag_i = off_diag_i, off_diag_j = off_diag_j,
       Nsig = Nsig, n_transient_seg = n_seg, clean_idx = clean_idx,
       trans_P_idx = as.integer(pos_mat[, seq_len(k0 - 1)]),
       abs_diag_idx = pos_mat[k0, k0],
       abs_off_idx  = pos_mat[seq_len(k0 - 1), k0],
       pos_mat = pos_mat)
}

# The ranges themselves, computed per series from the observed sample: the
# mean of a transient regime within mu_mult standard deviations of the sample
# mean, its variance up to sigma_mult times the sample variance, its
# transition probabilities within p_range. The lower end of a variance range
# is the variance floor of the estimation. When the estimation has no floor,
# NA is returned for it and the caller uses variance_low times the estimate,
# as for the ordinary box. Ranges for covariances are not set here: they are
# +/- sqrt(U_i * U_j), with U_i and U_j the upper limits of the two variances
# in the final box, and the callers (.mmc_face_bounds, .box_stretch_boundary)
# set them once those limits are known. Every positive semi-definite matrix
# whose variances are within their ranges then has its covariances within
# theirs, so the assumption that the true parameters lie in the ranges only
# has to be stated for the variances.
.mmc_R_ranges <- function(mdl_h0, bR, fn_name = "MMC_bounds"){
  ym <- as.matrix(mdl_h0$y)
  ybar <- colMeans(ym)
  s_y  <- apply(ym, 2, stats::sd)
  # Lower end of each series' variance range: the smallest value a diagonal
  # entry can take under the variance floor of the estimation. Under the
  # "relative" rule that is c times the series' variance in the one-regime fit;
  # otherwise the floor itself.
  sc <- mdl_h0$sigma_con
  sig_low <- if (!is.null(sc) && isTRUE(sc$lo > 0)){
    if (isTRUE(sc$rel)) sc$lo * diag(as.matrix(sc$sigma_lin)) else rep(sc$lo, ncol(ym))
  }else if (is.null(sc) && isTRUE(mdl_h0$sigma_floor > 0)){
    rep(mdl_h0$sigma_floor, ncol(ym))
  }else{
    rep(NA_real_, ncol(ym))
  }
  sig_upp <- bR$sigma_mult * s_y^2
  if (all(is.finite(sig_low)) && any(sig_low > sig_upp)){
    stop(fn_name, ": the regime-variance floor (", paste(signif(sig_low, 6), collapse = ", "),
         ") exceeds a transient-variance range upper end (",
         paste(signif(sig_upp[sig_low > sig_upp], 6), collapse = ", "),
         "); the moment-anchored variance range is empty. This can only happen ",
         "on a degenerate sample or with a very small boundary_R$sigma_mult.")
  }
  list(mu_low = ybar - bR$mu_mult * s_y, mu_upp = ybar + bR$mu_mult * s_y,
       sig_low = sig_low, sig_upp = sig_upp,
       p_low = bR$p_range[1], p_upp = bR$p_range[2])
}

# The value that the smallest eigenvalue of a candidate covariance matrix must
# exceed for the candidate to be admitted: strictly positive and proportional
# to the largest eigenvalue, just large enough for a sample to be simulated
# from the matrix. Only matrices that are singular up to rounding are
# excluded. The variance floor of the estimation is deliberately not used
# here: the true covariance matrix need not satisfy it (a matrix with
# variances inside their ranges can have a much smaller smallest eigenvalue),
# and using it would exclude parameter values that the stated ranges allow.
.mmc_psd_tol <- function(lam_max){
  1e-12 * max(lam_max, .Machine$double.xmin)
}

# Makes a covariance matrix positive definite by shrinking its covariances:
# Sigma(s) = D + s * O, with D the diagonal part (positive variances) and O
# the off-diagonal part. The result must pass the check applied to candidates
# during the search (.mmc_admissible_wrap: smallest eigenvalue above
# .mmc_psd_tol of the largest), with a margin, so that the optimizer is not
# given a starting point that its first evaluation rejects. The smallest
# eigenvalue of Sigma(s) is concave in s and the largest is convex, so g(s) =
# lambda_min - margin * tol(lambda_max) is concave with g(0) > 0: the values
# of s that pass form an interval containing 0, and the largest one is found
# by bisection. Shrinking towards the diagonal keeps every entry inside its
# range (the covariance ranges are symmetric about 0 and the variances do not
# change), which changing the eigenvalues directly would not.
.psd_repair_shrink <- function(Sig, iter = 60L, margin = 10){
  D <- diag(diag(Sig))
  O <- Sig - D
  clears_gate <- function(s){
    m <- D + s * O
    lam <- eigen((m + t(m)) / 2, symmetric = TRUE, only.values = TRUE)$values
    min(lam) > margin * .mmc_psd_tol(max(lam))
  }
  if (clears_gate(1)) return(list(Sigma = Sig, s = 1))
  lo <- 0; hi <- 1
  for (i in seq_len(iter)){
    mid <- (lo + hi) / 2
    if (clears_gate(mid)) lo <- mid else hi <- mid
  }
  list(Sigma = D + lo * O, s = lo)
}

# Projection of the estimate (regimes in canonical order) on the boundary
# face: the probability of staying in the absorbing regime is set to exactly 1
# and the other entries of its column to exactly 0; every other parameter
# keeps its estimate. Used both for the reference point of the search on the
# boundary face and for the second p-value of aBfixLMCTest(), so that the two
# are the same point.
.theta_boundary_projection <- function(theta_0, blocks){
  th <- as.numeric(theta_0)
  th[blocks$abs_diag_idx] <- 1
  th[blocks$abs_off_idx]  <- 0
  names(th) <- names(theta_0)
  th
}

# Search box for box_boundary = "face": the boundary face only. The parameters
# of the transient regimes vary over the ranges R; the parameters that the
# whole sample identifies are held at their estimates; the column of the
# absorbing regime is held at probability 1 of staying and 0 elsewhere. The
# interval around the estimate (eps, CI_union) plays no role here. The limits
# are checked to be finite and ordered. The estimate lies outside the face, so
# the point that must be inside the box is the projection of the estimate on
# the face, moved into the ranges where it falls outside them (the starting
# point of the search). 'blocks' (.mmc_boundary_blocks) and 'R'
# (.mmc_R_ranges) are computed by the caller.
.mmc_face_bounds <- function(mdl_h0, con, blocks, R){
  theta_0 <- mdl_h0$theta
  theta_low <- as.numeric(theta_0)
  theta_upp <- as.numeric(theta_0)
  theta_low[blocks$rough_mu] <- R$mu_low
  theta_upp[blocks$rough_mu] <- R$mu_upp
  # con$variance_constraint is the same setting as variance_low (both names are
  # kept in the control).
  sig_low <- if (all(is.finite(R$sig_low))) rep_len(R$sig_low, length(blocks$rough_sig_diag))
             else con$variance_constraint * as.numeric(theta_0)[blocks$rough_sig_diag]
  theta_low[blocks$rough_sig_diag] <- sig_low
  theta_upp[blocks$rough_sig_diag] <- R$sig_upp
  # Covariances: +/- sqrt(U_i * U_j) from the upper limits of their two
  # variances in the same regime (Cauchy-Schwarz; see .mmc_R_ranges).
  if (length(blocks$rough_sig_off) > 0){
    off_bound <- sqrt(theta_upp[blocks$off_diag_i] * theta_upp[blocks$off_diag_j])
    theta_low[blocks$rough_sig_off] <- -off_bound
    theta_upp[blocks$rough_sig_off] <-  off_bound
  }
  theta_low[blocks$trans_P_idx] <- R$p_low
  theta_upp[blocks$trans_P_idx] <- R$p_upp
  pinned_idx  <- c(blocks$clean_idx, blocks$abs_diag_idx, blocks$abs_off_idx)
  pinned_vals <- c(as.numeric(theta_0)[blocks$clean_idx], 1, rep(0, length(blocks$abs_off_idx)))
  theta_low[pinned_idx] <- pinned_vals
  theta_upp[pinned_idx] <- pinned_vals
  # The column of the absorbing regime, held fixed, must sum to 1: the steps
  # that rebuild and check candidates rely on it and do not check it at each
  # evaluation, so it is checked once here, on the values just set.
  abs_col_sum <- sum(theta_low[c(blocks$abs_diag_idx, blocks$abs_off_idx)])
  if (abs(abs_col_sum - 1) > 1e-12){
    stop("MMCLRTest: internal error -- the pinned absorbing column does not sum to 1.")
  }
  proj_unclamped <- .theta_boundary_projection(theta_0, blocks)
  proj_clamped   <- pmin(pmax(proj_unclamped, theta_low), theta_upp)
  # Moving each entry into its range separately can give a covariance matrix
  # of a transient regime that is not positive definite, and pso drops a
  # starting point that is not admissible. The covariance matrices of the
  # starting point are therefore repaired by shrinking their covariances,
  # which keeps them inside the box. The projection itself is not changed: it
  # comes from an estimate and is admissible.
  seed_repair <- list(repaired = FALSE, shrink = 1)
  q <- mdl_h0$q
  if (q > 1 && length(blocks$rough_sig) > 0){
    for (m in seq_len(blocks$n_transient_seg)){
      seg <- blocks$rough_sig[((m - 1) * blocks$Nsig + 1):(m * blocks$Nsig)]
      Sig_seed <- covar_unvech(proj_clamped[seg], q)
      lam <- eigen((Sig_seed + t(Sig_seed)) / 2, symmetric = TRUE, only.values = TRUE)$values
      if (min(lam) <= .mmc_psd_tol(max(lam))){
        rep_out <- .psd_repair_shrink(Sig_seed)
        proj_clamped[seg] <- covar_vech(rep_out$Sigma)
        seed_repair <- list(repaired = TRUE,
                            shrink = min(seed_repair$shrink, rep_out$s))
      }
    }
  }
  names(proj_clamped) <- names(theta_0)
  if (any(!is.finite(theta_low)) || any(!is.finite(theta_upp))){
    bad <- which(!is.finite(theta_low) | !is.finite(theta_upp))
    nm  <- names(theta_0)[bad]; if (is.null(nm)) nm <- paste("position", bad)
    stop("MMCLRTest: the face search box is non-finite for ", paste(nm, collapse = ", "), ".")
  }
  if (any(theta_low > theta_upp)){
    bad <- which(theta_low > theta_upp)
    nm  <- names(theta_0)[bad]; if (is.null(nm)) nm <- paste("position", bad)
    stop("MMCLRTest: the face search box has a lower bound above its upper bound for ",
         paste(nm, collapse = ", "), "; check 'boundary_R'.")
  }
  if (any(proj_clamped < theta_low - 1e-12 | proj_clamped > theta_upp + 1e-12)){
    stop("MMCLRTest: internal error -- the clamped face projection falls outside the face box.")
  }
  list(theta_low = theta_low, theta_upp = theta_upp,
       pinned_idx = pinned_idx, pinned_vals = pinned_vals,
       proj_unclamped = proj_unclamped, proj_clamped = proj_clamped,
       seed_repair = seed_repair)
}

# ---------------------------------------------------------------------------- #
# Steps of MMC_bounds()
# ---------------------------------------------------------------------------- #

# 'estim_union' per parameter, after checking it against 'box_include'.
# estim_union = FALSE needs a range (or a value) in 'box_include' to replace
# the interval around the estimate; without one it has no effect for that
# parameter and is set back to TRUE. A single FALSE applies to the parameters
# that have a range, with a warning when there is none; in a vector, each
# FALSE without a range gives a warning.
.box_resolve_estim_union <- function(est_un, single_setting, box_inc, mdl_h0){
  if (all(est_un)) return(est_un)
  theta_0 <- mdl_h0$theta
  k0 <- mdl_h0$k
  has_range <- if (is.null(box_inc)) rep(FALSE, length(theta_0)) else !is.na(box_inc$low)
  no_range <- !est_un & !has_range
  if (single_setting){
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
  est_un
}

# Applies 'box_include' to the intervals around the estimate. A requested
# value or range widens the interval of its parameter where the interval does
# not already contain it. With estim_union = FALSE the interval is replaced
# by the range, so the estimate can lie outside the box. A requested
# autoregressive point is also checked against the stationarity margin of the
# null fit when the search is limited to that margin. Returns the two limits.
.box_apply_include <- function(theta_low, theta_upp, box_inc, est_un, mdl_h0, con){
  theta_0 <- mdl_h0$theta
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
  # When the search is limited to the stationarity margin of the null fit
  # (box_match_constraints = TRUE), a requested autoregressive point outside
  # the margin could never be searched, so the request is an error.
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
             ", outside the stationarity margin (radius <= ", 1 - sc_inc, ") that 'stationarity_constraint' imposes on every fit -- contradictory controls. Set box_match_constraints = FALSE to search beyond the estimation constraint set.", call. = FALSE)
      }
    }
  }
  list(theta_low = theta_low, theta_upp = theta_upp)
}

# Stretch to the boundary for box_boundary = "union". 'blocks' gives the
# positions of the parameters of the transient regimes and of the absorbing
# column (.mmc_boundary_blocks), 'R' the ranges of boundary_R
# (.mmc_R_ranges). Means, variances and transition probabilities of the
# transient regimes get the smallest interval containing both their interval
# so far and their range in R; where the estimation has no variance floor, the
# lower end of a variance range is variance_low times the estimate. The
# covariances of the transient regimes get the limits implied by the variance
# limits. The absorbing column is extended to reach probability 1 of staying
# and 0 of leaving. Returns the two limits.
.box_stretch_boundary <- function(theta_low, theta_upp, theta_0, blocks, R, variance_low){
  theta_low[blocks$rough_mu] <- pmin(theta_low[blocks$rough_mu], R$mu_low)
  theta_upp[blocks$rough_mu] <- pmax(theta_upp[blocks$rough_mu], R$mu_upp)
  sig_low_R <- if (all(is.finite(R$sig_low))) rep_len(R$sig_low, length(blocks$rough_sig_diag))
               else variance_low * c(theta_0)[blocks$rough_sig_diag]
  theta_low[blocks$rough_sig_diag] <- pmin(theta_low[blocks$rough_sig_diag], sig_low_R)
  theta_upp[blocks$rough_sig_diag] <- pmax(theta_upp[blocks$rough_sig_diag], R$sig_upp)
  # Covariances of the transient regimes: plus or minus sqrt(U_i * U_j), with
  # U_i and U_j the upper limits of the two variances as just set. Every
  # positive semi-definite matrix whose variances are inside the box then has
  # its covariances inside it (Cauchy-Schwarz).
  if (length(blocks$rough_sig_off) > 0){
    off_bound <- sqrt(theta_upp[blocks$off_diag_i] * theta_upp[blocks$off_diag_j])
    theta_low[blocks$rough_sig_off] <- pmin(theta_low[blocks$rough_sig_off], -off_bound)
    theta_upp[blocks$rough_sig_off] <- pmax(theta_upp[blocks$rough_sig_off],  off_bound)
  }
  theta_low[blocks$trans_P_idx] <- pmin(theta_low[blocks$trans_P_idx], R$p_low)
  theta_upp[blocks$trans_P_idx] <- pmax(theta_upp[blocks$trans_P_idx], R$p_upp)
  theta_upp[blocks$abs_diag_idx] <- 1
  theta_low[blocks$abs_off_idx]  <- 0
  # The box must now contain every range of R and reach the boundary.
  reach_ok <- all(theta_low[blocks$rough_mu] <= R$mu_low, theta_upp[blocks$rough_mu] >= R$mu_upp,
                  theta_low[blocks$rough_sig_diag] <= sig_low_R, theta_upp[blocks$rough_sig_diag] >= R$sig_upp,
                  theta_low[blocks$trans_P_idx] <= R$p_low, theta_upp[blocks$trans_P_idx] >= R$p_upp,
                  theta_upp[blocks$abs_diag_idx] >= 1, theta_low[blocks$abs_off_idx] <= 0)
  if (!isTRUE(reach_ok)){
    stop("MMC_bounds: the search box does not cover the ranges of 'boundary_R' or does not reach probability 1 of staying in the absorbing regime; ",
         "the settings of the box contradict each other.", call. = FALSE)
  }
  list(theta_low = theta_low, theta_upp = theta_upp)
}

# Final checks of the search box; each stops with a message naming the
# parameters concerned.
.box_final_checks <- function(theta_0, theta_low, theta_upp, box_inc, est_un){
  # A value or range requested in 'box_include' must still be inside the box
  # after the admissible limits were applied; if a limit removed it, the
  # settings contradict each other.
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
           " but a limit (variance_low, P_low, P_upp, phi_low or phi_upp) excludes it from the box. ",
           "The settings are contradictory; widen that limit or drop the 'box_include' entry.", call. = FALSE)
    }
  }
  # Every limit and the estimate must be finite. The settings were checked
  # before, so a non-finite entry comes from the fit of the null model; without
  # this check the comparisons below would stop with R's own message about a
  # missing value.
  if (any(!is.finite(theta_low)) || any(!is.finite(theta_upp)) || any(!is.finite(theta_0))){
    bad <- which(!is.finite(theta_low) | !is.finite(theta_upp) | !is.finite(theta_0))
    nm  <- names(theta_0)[bad]
    if (is.null(nm)) nm <- paste("position", bad)
    stop("MMC_bounds: the search box is non-finite for ", paste(nm, collapse = ", "),
         " -- theta_0, theta_low, or theta_upp has a non-finite entry there. This ",
         "usually means the null model's own fit produced a non-finite parameter estimate.", call. = FALSE)
  }
  # A lower limit above its upper limit cannot be searched: GenSA stops, GA
  # fails on its starting population, and pso searches the reversed interval
  # and returns a p-value for it. It arises from 'phi_low'/'phi_upp'/'P_low'/
  # 'P_upp', which each move one side only.
  if (any(theta_low > theta_upp)){
    bad <- which(theta_low > theta_upp)
    nm  <- names(theta_0)[bad]
    if (is.null(nm)) nm <- paste("position", bad)
    stop("MMC_bounds: the search box has a lower bound above its upper bound for ",
         paste(sprintf("%s (%.6g > %.6g)", nm, theta_low[bad], theta_upp[bad]), collapse = ", "),
         ". Widen 'eps', or check 'phi_low'/'phi_upp'/'P_low'/'P_upp'.", call. = FALSE)
  }
  # The estimate must lie inside the box: the search starts there, and the
  # reported p-value is a maximum over a set that contains it. Limits
  # ('phi_low'/'phi_upp', 'P_low'/'P_upp') narrower than the estimate cause
  # this. Not checked for a parameter whose interval is a stated range with
  # estim_union = FALSE: there the estimate may lie outside the box; its
  # p-value is still computed, and the search starts at the nearest point of
  # the box.
  if (any((theta_0 < theta_low | theta_0 > theta_upp) & est_un)){
    bad <- which((theta_0 < theta_low | theta_0 > theta_upp) & est_un)
    nm  <- names(theta_0)[bad]
    if (is.null(nm)) nm <- paste("position", bad)
    stop("MMC_bounds: the fitted parameter vector falls outside the search box for ",
         paste(sprintf("%s (%.6g, box [%.6g, %.6g])", nm, theta_0[bad], theta_low[bad], theta_upp[bad]), collapse = ", "),
         ". Widen 'eps', or check 'phi_low'/'phi_upp'/'P_low'/'P_upp'.", call. = FALSE)
  }
  invisible(NULL)
}
