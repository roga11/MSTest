#' @title Companion Matrix
#'
#' @description This function converts the (\code{q x 1})  vector of constants and (\code{q x qp}) matrix of autoregressive coefficients into (\code{qp x qp}) matrix belonging to the companion form
#'
#' @param phi matrix of dimension (\code{q x qp}) containing autoregressive coefficients.
#' @param p integer for number of autoregressive lags.
#' @param q integer for number of series.
#'
#' @return matrix of dimension (\code{qp x qp}) of companion form.
#' 
#' @keywords internal
#' 
#' @export
companionMat <- function(phi, p, q){
  interzero   <- matrix(0,q*(p-1), 1)
  F_tmp       <- phi
  diagmat     <- diag(q*(p-1))
  diagzero    <- matrix(0, q*(p-1), q)
  Mn          <- cbind(diagmat,diagzero)
  compMat     <- rbind(F_tmp,Mn)
  return(compMat)
}


#' @title Autoregressive transition matrix
#'
#' @description This function converts a transition matrix to the transition matrix consistent with a Markov-switching autoregressive model.
#'
#' @param P original transition matrix.
#' @param k integer determining the number of regimes.
#' @param ar number of autoregressive lags.
#'
#' @return transformed transition matrix.
#' 
#' @keywords internal
#' 
#' @export
arP <- function(P, k, ar){
  if (ar>0){
    Pnew_tmp <- matrix(0,k*k,k)
    for (xk in 1:k){
      ind <- rep(FALSE,k)
      ind[xk] <- TRUE
      Pnew_tmp[(1+(xk-1)*k):(1+(xk-1)*k+(k-1)),xk] <- P[,ind]
    }
    repmat <- k^(ar-1)
    Pnew <- do.call(cbind,replicate(k,kronecker(diag(repmat), Pnew_tmp),simplify=FALSE)) 
  }else{
    Pnew <- P
  }
  return(Pnew)  
}

#' @title Autoregressive moment grid
#'
#' @description This function creates a grid of mean and variance consistent with a Markov-switching autoregressive model.
#'
#' @param mu vector (\code{k x 1}) of mu in each regime.
#' @param sig vector (\code{k x 1}) of sigma in each regime.
#' @param k integer determining the number of regimes.
#' @param ar number of autoregressive lags.
#' @param msmu Boolean indicator. If \code{TRUE} mean is subject to change. If \code{FALSE} mean is constant across regimes.
#' @param msvar Boolean indicator. If \code{TRUE} variance is subject to change. If \code{FALSE} variance is constant across regimes.
#'
#' @return List with (\code{M x ar+1}) matrix of means for each regime \code{M} (where \code{M = k^(ar+1)}) and each time \code{t,... t-ar}, vector with variance for each regime \code{M}, and vector indicating the corresponded \code{1,..., k} regime. 
#' 
#' @keywords internal
#'
#' @export
argrid_MSARmdl <- function(mu, sig, k, ar, msmu, msvar){
  if (msmu==FALSE){
    mu <- rep(mu, k)
  }
  if (msvar==FALSE){
    sig <- rep(sig, k)
  }
  mu <- as.vector(mu)
  sig <- as.vector(sig)
  # create grid of regimes
  lx <-list()
  for (xi in 1:(ar+1)) lx[[xi]] <- 1:k
  mu_stategrid <- as.matrix(expand.grid(lx))
  sig_stategrid <- as.matrix(expand.grid(lx))
  state_indicator = mu_stategrid[,1]
  # get matrix of mu and sigma
  mu_stategrid[] <- mu[mu_stategrid]
  sig_stategrid[] <- sig[sig_stategrid]
  sig_stategrid <- sig_stategrid[,1] # variance depends on the current regime only
  musig_out <- list()
  musig_out[["mu"]] <- as.matrix(mu_stategrid)
  musig_out[["sig"]] <- as.matrix(sig_stategrid)
  musig_out[["state_ind"]] <- as.matrix(state_indicator)
  return(musig_out)
}


#' @title Vector autoregressive moment grid
#'
#' @description Creates grid of means and covariance matrices consistent with a Markov-switching vector autoregressive model.
#'
#' @param mu a (\code{k x q}) matrix of means in each regime (for \code{k} regimes and \code{q} time series).
#' @param sigma list with \code{k} regime specific (\code{q x q}) covariance matrices.
#' @param k integer determining the number of regimes.
#' @param ar number of autoregressive lags.
#' @param msmu Boolean indicator. If \code{TRUE} mean is subject to change. If \code{FALSE} mean is constant across regimes.
#' @param msvar Boolean indicator. If \code{TRUE} variance is subject to change. If \code{FALSE} variance is constant across regimes.
#'
#' @return List with M regime specific (\code{q x k}) matrices of means, List with \code{M} regime specific covariance matrices, and vector indicating the corresponded \code{1,..., k} regime. 
#' 
#' @keywords internal
#' 
#' @export
argrid_MSVARmdl <- function(mu, sigma, k, ar, msmu, msvar){
  # create grid of regimes
  lx <-list()
  for (xi in 1:(ar+1)) lx[[xi]] <- 1:k
  mu_stategrid <- as.matrix(expand.grid(lx))
  state_indicator <- mu_stategrid[,1]
  M <- k^(ar+1) 
  sig_stategrid <- list()
  muN_stategrid <- list()
  for (xm in 1:M){
    sig_stategrid[[xm]] <- sigma[[state_indicator[xm]]]
    muN_stategrid[[xm]] <- t(mu[mu_stategrid[xm,],])
  }
  musig_out <- list()
  musig_out[["mu"]] <- muN_stategrid
  musig_out[["sig"]] <- sig_stategrid
  musig_out[["state_ind"]] <- as.matrix(state_indicator)
  return(musig_out)
}




#' @title Standard errors of the parameters
#'
#' @description Computes standard errors of the parameters in \code{theta} from the
#' numerical Hessian of the log-likelihood (\code{\link[numDeriv]{hessian}}). All
#' model constructors and all test functions use this routine.
#'
#' \strong{Parameters estimated at a bound.} A parameter whose estimate sits at a
#' bound is treated as known and has no standard error (\code{NA}; \code{se_fixed}
#' is \code{TRUE}). This applies to
#' \itemize{
#'   \item a regime variance at the variance floor (\code{em_variance_constraint});
#'     for several series the whole covariance matrix of that regime;
#'   \item a transition probability at the bound set by
#'     \code{transition_constraint} (under EM or MLE), or within \code{1/n} of 0 or 1, where
#'     \code{n} is the number of observations used in estimation (fewer than one
#'     such transition is then expected in the sample, so the data cannot
#'     distinguish the estimate from the bound); a column of the transition matrix
#'     left with a single other entry is then fixed as well, since its columns sum
#'     to one;
#'   \item all autoregressive coefficients, when the constraint set by
#'     \code{stationarity_constraint} is binding.
#' }
#' The standard errors of the other parameters are computed as if these values
#' were known. They ignore the uncertainty about the parameters at a bound and
#' are never larger than the standard errors that would account for it, so they
#' can understate the uncertainty when the true value is near the bound. At a
#' bound the usual normal approximation does not hold, so no Wald inference is
#' available for those parameters (Self and Liang, 1987; Andrews, 1999). The Monte Carlo tests of
#' this package do not rely on these standard errors, except that
#' \code{\link{MMCLRTest}} uses them to build its search set when
#' \code{CI_union = TRUE}.
#'
#' \strong{The other parameters.} If minus the Hessian of the remaining parameters
#' is positive definite it is inverted (\code{se_status = "regular"}); a warning
#' is given when it is close to singular. If the log-likelihood is flat in some
#' direction (\code{"flat"}), the parameters involved in that direction are not
#' identified and get \code{NA}; the others keep their standard errors. If the
#' reported point is not a local maximum (\code{"not_maximum"}), no standard error
#' is reported and a warning suggests more starting values or a tighter
#' tolerance. If the log-likelihood cannot be evaluated near the estimate
#' (\code{"nonfinite"}), no standard error is reported. The Hessian is never
#' modified to make it invertible.
#'
#' \strong{Numerical derivatives.} The step used for a transition probability
#' close to 0 or 1, and for a covariance matrix close to singular, is reduced so
#' that the log-likelihood is evaluated only at valid parameter values
#' (probabilities in the unit interval, positive definite covariance matrices).
#' The step for a mean is one tenth of the error standard deviation of its
#' series (the smallest across regimes), so the standard errors do not change when a
#' constant is added to the data.
#'
#' For Markov switching models the columns of the transition matrix sum to one,
#' so one entry per column is a function of the others; the Hessian is taken with
#' respect to the free entries and the standard errors of all entries follow from
#' that linear relation (Krolzig, 1997, Sections 6.3.2 and 6.6).
#'
#' @param mdl List with model properties.
#'
#' @return List provided as input with additional elements:
#' \itemize{
#'   \item Hess: Hessian of the log-likelihood with respect to the free parameters
#'     (parameters at a bound excluded and, for Markov switching models, one
#'     transition probability per column excluded); see \code{se_free_map}.
#'   \item info_mat: covariance matrix of all of \code{theta} (despite its name,
#'     not the information matrix); \code{NA} for parameters without a standard error.
#'   \item theta_se: standard errors of \code{theta}.
#'   \item se_status: \code{"regular"}, \code{"flat"}, \code{"not_maximum"} or
#'     \code{"nonfinite"}, as described above.
#'   \item se_fixed: logical vector, \code{TRUE} for parameters at a bound.
#'   \item se_free_map: when some parameters are at a bound, the matrix \code{J}
#'     with \code{theta = J x + b} relating \code{theta} to the free parameters
#'     \code{x} of \code{Hess}. \code{NULL} when no parameter is at a bound:
#'     \code{Hess} is then taken with respect to all of \code{theta} for a model
#'     with one regime, and for a Markov switching model with respect to
#'     \code{theta} without one transition probability per column (the last
#'     entry of each column, the first entry of the last column), which the
#'     column sum determines.
#'   \item nearPD_used: always \code{FALSE}; kept for compatibility (it reported
#'     whether the Hessian had been modified, which no longer happens).
#' }
#'
#' @references Andrews, D. W. K. (1999). "Estimation When a Parameter Is on a Boundary." \emph{Econometrica}, 67(6), 1341-1383.
#' @references Krolzig, H.-M. (1997). \emph{Markov-Switching Vector Autoregressions}. Springer.
#' @references Self, S. G., & Liang, K.-Y. (1987). "Asymptotic Properties of Maximum Likelihood Estimators and Likelihood Ratio Tests under Nonstandard Conditions." \emph{Journal of the American Statistical Association}, 82(398), 605-610.
#'
#' @export
thetaSE <- function(mdl){
  .compute_se(mdl, "hessian")
}

# ============================================================================== #
# Free coordinates of the transition matrix (Krolzig 1997, Sec. 6.3.2)
# ============================================================================== #
#
# The k x k transition matrix P is column-stochastic, so only k(k-1) of its k^2
# entries are free. theta_full = J * theta_free + b is a LINEAR map, so the
# Hessian in free coordinates is J' H J (chain rule, exact) and the covariance
# of all entries is J V_free J' (exact for a linear map).
#
# Standard choice of the dependent entry (keeps every diagonal entry free):
#   Columns 1 to k-1: P[k, j] (last row);  Column k: P[1, k] (first row)
# ============================================================================== #

# Jacobian J and index maps for the standard free coordinates
.reduced_P_setup <- function(k, npar) {
  P_start <- npar - k * k + 1L
  # P[i,j] at block position (j-1)*k + i (column-major)
  drop_block <- sort(c(
    seq_len(k - 1L) * k,     # P[k, 1], ..., P[k, k-1]
    (k - 1L) * k + 1L        # P[1, k]
  ))
  free_block <- setdiff(seq_len(k * k), drop_block)
  drop_theta <- P_start + drop_block - 1L
  free_theta <- setdiff(seq_len(npar), drop_theta)
  nfree      <- length(free_theta)
  # Per-column info for Jacobian construction
  drop_col_info <- lapply(seq_len(k), function(j) {
    col_block  <- ((j - 1L) * k + 1L):(j * k)
    col_theta  <- P_start + col_block - 1L
    list(
      constrained_pos   = intersect(drop_theta, col_theta),
      free_pos_in_theta = setdiff(col_theta, drop_theta)
    )
  })
  # Build Jacobian J (npar x nfree): theta_full = J * theta_free + b
  J <- matrix(0, npar, nfree)
  for (idx in seq_len(nfree))
    J[free_theta[idx], idx] <- 1
  for (j in seq_along(drop_col_info)) {
    ci <- drop_col_info[[j]]
    free_in_col_idx <- match(ci$free_pos_in_theta, free_theta)
    J[ci$constrained_pos, free_in_col_idx] <- -1
  }
  list(
    J          = J,
    free_theta = free_theta,
    drop_theta = drop_theta,
    nfree      = nfree,
    drop_col_info = drop_col_info
  )
}

# ============================================================================== #
# Standard errors: one routine for every model class and every caller
# ============================================================================== #

# TRUE for a fitted Markov switching model (k > 1 regimes).
.se_is_ms <- function(mdl){
  k <- if (!is.null(mdl$k)) mdl$k else 1L
  k > 1L && inherits(mdl, c("HMmdl", "MSARmdl", "MSVARmdl"))
}

# Log-likelihood of the model as a function of theta alone.
.se_loglik_fn <- function(mdl){
  exog <- !is.null(mdl$control$Z)
  if (.se_is_ms(mdl)){
    k <- mdl$k
    if (inherits(mdl, "HMmdl"))   return(function(th) logLike_HMmdl(th, mdl, k))
    if (inherits(mdl, "MSARmdl")) return(if (exog) function(th) logLike_MSARXmdl(th, mdl, k)
                                         else function(th) logLike_MSARmdl(th, mdl, k))
    return(if (exog) function(th) logLike_MSVARXmdl(th, mdl, k)
           else function(th) logLike_MSVARmdl(th, mdl, k))
  }
  if (inherits(mdl, "Nmdl"))  return(function(th) logLike_Nmdl(th, mdl))
  if (inherits(mdl, "ARmdl")) return(if (exog) function(th) logLike_ARXmdl(th, mdl)
                                     else function(th) logLike_ARmdl(th, mdl))
  if (inherits(mdl, "VARmdl")) return(if (exog) function(th) logLike_VARXmdl(th, mdl)
                                      else function(th) logLike_VARmdl(th, mdl))
  stop("standard errors are not available for an object of class '", class(mdl)[1], "'.")
}

# Parameters estimated at a bound (logical, one per element of theta), judged
# from the current values in theta. These are held fixed: no standard error,
# and they are left out of the matrix that is inverted, so the other standard
# errors are those of the model with these parameters known.
#   - regime variance (covariance block) at the variance floor;
#   - transition probability at a user bound (transition_constraint);
#   - transition probability within 1/n of 0 or 1: fewer than one such
#     transition is expected in a sample of n observations, so the data cannot
#     tell the value from the bound;
#   - autoregressive coefficients at the stationarity margin (the margin is one
#     restriction on the whole block, so the block is held fixed);
#   - every entry of a transition-matrix column, when fewer than two of its
#     entries are left free: the remaining one is fixed by the column sum.
.se_fixed_set <- function(mdl){
  npar  <- length(mdl$theta)
  th    <- as.numeric(mdl$theta)
  fixed <- rep(FALSE, npar)
  ms    <- .se_is_ms(mdl)
  k     <- if (ms) mdl$k else 1L
  q     <- if (is.null(mdl$q)) 1L else mdl$q
  # Variance constraint: recomputed from theta with the stored constraint, so a
  # model whose parameters were edited (e.g. by mdledit()) is judged at its
  # current values. A covariance matrix at the floor or at the ceiling (a
  # restriction on some of its eigenvalues) is held fixed as a whole block,
  # which is conservative.
  sc <- mdl$sigma_con
  if (is.null(sc) && isTRUE(mdl$sigma_floor > 0)){
    sc <- list(lo = mdl$sigma_floor, hi = Inf, rel = FALSE, L = NULL)
  }
  # Index vectors whose length differs from theta cannot be mapped to
  # parameters; such entries are then not checked.
  ok_ind <- function(v) !is.null(v) && length(v) == npar
  if (!is.null(sc) && (isTRUE(sc$lo > 0) || is.finite(sc$hi)) && ok_ind(mdl$theta_sig_ind)){
    ind <- which(as.numeric(mdl$theta_sig_ind) == 1)
    bs  <- if (q > 1L) q * (q + 1L) / 2L else 1L
    if (length(ind) > 0L && length(ind) %% bs == 0L){
      for (b in seq_len(length(ind) / bs)){
        bp <- ind[((b - 1L) * bs + 1L):(b * bs)]
        v  <- th[bp]
        ev <- if (bs == 1L) v else {
          S <- covar_unvech(v, q)
          if (isTRUE(sc$rel)) .sigma_whiten_eig(S, sc$L)
          else eigen((S + t(S)) / 2, symmetric = TRUE, only.values = TRUE)$values
        }
        at_bound <- (isTRUE(sc$lo > 0) && min(ev) <= sc$lo * (1 + 1e-6)) ||
                    (is.finite(sc$hi) && max(ev) >= sc$hi * (1 - 1e-6))
        if (isTRUE(at_bound)) fixed[bp] <- TRUE
      }
    }
  }
  # Stationarity margin: recomputed from theta. A stored NA means the margin
  # could not be applied (unidentified autoregressive block): nothing is fixed.
  delta <- mdl$stationarity_constraint
  if (is.null(delta)) delta <- mdl$control[["stationarity_constraint"]]
  if (isTRUE(delta > 0) && ok_ind(mdl$theta_phi_ind) && !identical(mdl$phi_constraint_binding, NA)){
    phi_ind <- which(as.numeric(mdl$theta_phi_ind) == 1)
    if (length(phi_ind) > 0L && isTRUE(.phi_margin_binding(th[phi_ind], delta)))
      fixed[phi_ind] <- TRUE
  }
  if (ms){
    Pind <- (npar - k * k + 1L):npar
    Pv   <- th[Pind]
    fP   <- rep(FALSE, k * k)
    # user bound (transition_constraint), recomputed from theta
    if (!is.null(mdl$P_constraint_binding)){
      b <- .P_bound_binding(matrix(Pv, k, k), mdl$em_transition_constraint)
      if (!is.null(b)) fP <- fP | as.vector(b)
    }
    n <- mdl$n
    if (!is.null(n) && is.finite(n) && n > 0) fP <- fP | (pmin(Pv, 1 - Pv) < 1 / n)
    for (j in seq_len(k)){
      col <- ((j - 1L) * k + 1L):(j * k)
      if (sum(!fP[col]) < 2L) fP[col] <- TRUE
    }
    fixed[Pind] <- fP
  }
  fixed
}

# Linear map theta = J x + b from the free coordinates x (the parameters that
# are neither fixed nor determined by a column sum) to theta. In each
# transition-matrix column the dependent entry is the standard one when it is
# not fixed, otherwise the largest entry that is not fixed (the covariance of
# theta does not depend on this choice). With nothing fixed, J is the standard
# map of .reduced_P_setup(). Linear models have no dependent entries.
.se_free_map <- function(mdl, fixed){
  npar <- length(mdl$theta)
  th   <- as.numeric(mdl$theta)
  dep  <- integer(0)
  if (.se_is_ms(mdl)){
    k <- mdl$k
    if (!any(fixed)){
      setup <- .reduced_P_setup(k, npar)
      return(list(J = setup$J, free_theta = setup$free_theta, dep = setup$drop_theta,
                  x0 = th[setup$free_theta], b = th - as.numeric(setup$J %*% th[setup$free_theta])))
    }
    std_drop <- .reduced_P_setup(k, npar)$drop_theta
    P_start  <- npar - k * k + 1L
    cols <- lapply(seq_len(k), function(j) P_start + ((j - 1L) * k + 1L):(j * k) - 1L)
    dep_of <- vector("list", k)
    for (j in seq_len(k)){
      nf <- cols[[j]][!fixed[cols[[j]]]]
      if (length(nf) == 0L) next
      d <- intersect(std_drop, nf)
      if (length(d) == 0L) d <- nf[which.max(th[nf])]
      dep_of[[j]] <- list(dep = d, free = setdiff(nf, d))
      dep <- c(dep, d)
    }
  }
  free_theta <- setdiff(which(!fixed), dep)
  J <- matrix(0, npar, length(free_theta))
  for (idx in seq_along(free_theta)) J[free_theta[idx], idx] <- 1
  if (length(dep) > 0L){
    for (ci in dep_of){
      if (is.null(ci)) next
      J[ci$dep, match(ci$free, free_theta)] <- -1
    }
  }
  x0 <- th[free_theta]
  list(J = J, free_theta = free_theta, dep = dep, x0 = x0,
       b = th - as.numeric(J %*% x0))
}

# Finite-difference steps for numDeriv::hessian(). numDeriv uses, for each
# coordinate, h = |d x| + eps 1(|x| < zero.tol) (defaults d = 0.1, eps = 1e-4,
# zero.tol about 1.8e-5) and evaluates the log-likelihood at theta +/- h_i e_i
# and theta +/- (h_i e_i + h_j e_j). These functions return per-coordinate d
# and eps so that every evaluation stays inside the parameter space:
#   - a transition probability p uses h = 0.01 p, unless that is smaller than
#     1e-4 (the second difference is then dominated by rounding error) or
#     larger than half the distance to the nearer of 0 and 1, or than a quarter
#     of the dependent entry of the same column;
#   - a mean uses h = 0.1 s, with s the error standard deviation of its series
#     (the smallest across regimes), so the step does not depend on where the
#     data are located (see .se_mean_steps());
#   - a covariance matrix keeps the default step unless an evaluation would not
#     be positive definite (see .se_cov_steps()).
#   - an autoregressive or regressor coefficient keeps the default relative
#     step unless that is below a minimum in the units of the coefficient (see
#     .se_coef_steps()).
# Variances keep the default relative step, which does not depend on the
# location of the data and scales with their units.
.se_zero_tol <- function() sqrt(.Machine$double.eps / 7e-7)

# Step arguments for the means. The default relative step, 0.1 |mu|, depends on
# where the data are located: adding a constant c to the series moves every mean
# by c and leaves the likelihood otherwise unchanged, but changes the step. The
# step is set instead to 0.1 s, with s the error standard deviation of the
# mean's series (the square root of its variance parameter, the smallest across
# regimes): a step that does not depend on the location of the data and scales
# with their units. Means are stored regime by regime, each regime listing its
# q series in order (a single block when the mean does not switch), so the
# i-th mean belongs to series ((i - 1) mod q) + 1. 'pos' are the positions in
# theta of the perturbed coordinates; d and eps are their step arguments.
# Without a usable variance the default step is kept.
.se_mean_steps <- function(mdl, pos, d, eps){
  out <- list(d = d, eps = eps)
  mu_ind  <- as.numeric(mdl$theta_mu_ind)
  var_ind <- as.numeric(mdl$theta_var_ind)
  th <- as.numeric(mdl$theta)
  if (length(mu_ind) != length(th) || length(var_ind) != length(th)) return(out)
  q <- if (is.null(mdl$q)) 1L else as.integer(mdl$q)
  mu_pos  <- which(mu_ind != 0)
  var_val <- th[var_ind != 0]
  if (length(mu_pos) == 0L || length(var_val) == 0L || length(var_val) %% q != 0L) return(out)
  # Variances are stored block by block (one block per regime when they switch),
  # each block listing the q series in order.
  v <- apply(matrix(var_val, ncol = q, byrow = TRUE), 2, min)
  s <- ifelse(is.finite(v) & v > 0, sqrt(pmax(v, 0)), NA_real_)
  zt <- .se_zero_tol()
  for (i in seq_along(mu_pos)){
    m <- match(mu_pos[i], pos)
    if (is.na(m)) next
    h <- 0.1 * s[((i - 1L) %% q) + 1L]
    if (!is.finite(h) || h <= 0) next
    x <- abs(th[mu_pos[i]])
    if (!is.finite(x)) next
    if (x >= zt){ out$d[m] <- h / x }else{ out$d[m] <- 0; out$eps[m] <- h }
  }
  out
}

# Step arguments for autoregressive and regressor coefficients. The default
# relative step, 0.1 |x|, becomes very small in absolute terms for a
# coefficient close to zero, and the second difference of the log-likelihood is
# then dominated by rounding error. The step is therefore not allowed below a
# minimum expressed in the units of the coefficient:
#   coefficient of lagged series j in the equation of series i: 1e-3 s_i / sd(y_j);
#   coefficient of regressor m in the equation of series i:     1e-3 s_i / sd(z_m);
# with s_i the error standard deviation of series i (as in .se_mean_steps()).
# The minimum is about 1e-3 sqrt(n) standard errors of the coefficient. A
# coefficient whose default step is larger keeps the default step. The
# autoregressive coefficients are stored equation by equation: for each series,
# its q p coefficients, lag by lag, the q series within a lag. The regressor
# coefficients form a separate block, ordered as stated where they are handled
# below. Without usable scales the default step is kept.
.se_coef_steps <- function(mdl, pos, d, eps){
  out <- list(d = d, eps = eps)
  th <- as.numeric(mdl$theta)
  npar <- length(th)
  var_ind <- as.numeric(mdl$theta_var_ind)
  if (length(var_ind) != npar) return(out)
  q <- if (is.null(mdl$q)) 1L else as.integer(mdl$q)
  var_val <- th[var_ind != 0]
  if (length(var_val) == 0L || length(var_val) %% q != 0L) return(out)
  v <- apply(matrix(var_val, ncol = q, byrow = TRUE), 2, min)
  s_e <- ifelse(is.finite(v) & v > 0, sqrt(pmax(v, 0)), NA_real_)
  zt <- .se_zero_tol()
  set_min <- function(out, tpos, m){
    for (i in seq_along(tpos)){
      a <- match(tpos[i], pos)
      if (is.na(a)) next
      mi <- m[i]
      x <- abs(th[tpos[i]])
      if (!is.finite(mi) || mi <= 0 || !is.finite(x)) next
      if (x >= zt){
        if (mi > out$d[a] * x) out$d[a] <- mi / x
      }else{
        out$d[a] <- 0; out$eps[a] <- max(mi, 0.1 * x)
      }
    }
    out
  }
  # ----- variance of one series below numDeriv's zero tolerance (data on a very
  # small scale): the default step there is the fixed 1e-4, larger than the
  # variance itself, and the log-likelihood cannot be evaluated; the step is
  # made relative, 0.1 times the variance, as it is above the tolerance
  if (q == 1L){
    for (i in which(var_ind != 0)){
      a <- match(i, pos)
      x <- th[i]
      if (!is.na(a) && is.finite(x) && x > 0 && x < zt){ out$d[a] <- 0; out$eps[a] <- 0.1 * x }
    }
  }
  # ----- autoregressive coefficients
  phi_ind <- as.numeric(mdl$theta_phi_ind)
  if (length(phi_ind) == npar && any(phi_ind != 0) && !is.null(mdl$y)){
    phi_pos <- which(phi_ind != 0)
    s_y <- apply(as.matrix(mdl$y), 2, stats::sd)
    p <- length(phi_pos) / (q * q)
    if (length(s_y) == q && p >= 1 && p == round(p)){
      n0  <- seq_along(phi_pos) - 1L
      eq  <- n0 %/% (q * p) + 1L
      lag_series <- (n0 %% (q * p)) %% q + 1L
      out <- set_min(out, phi_pos, 1e-3 * s_e[eq] / s_y[lag_series])
    }
  }
  # ----- regressor coefficients
  x_ind <- as.numeric(mdl$theta_x_ind)
  Z <- if (!is.null(mdl$Z)) mdl$Z else mdl$control$Z
  if (length(x_ind) == npar && any(x_ind != 0) && !is.null(Z)){
    x_pos <- which(x_ind != 0)
    s_z <- apply(as.matrix(Z), 2, stats::sd)
    qz <- length(s_z)
    if (qz >= 1L && length(x_pos) == qz * q){
      n0 <- seq_along(x_pos) - 1L
      if (inherits(mdl, "Nmdl")){
        # Nmdl orders them regressor by regressor, one per series
        eq <- n0 %% q + 1L
        zm <- n0 %/% q + 1L
      }else{
        # the other classes order them series by series, one per regressor
        eq <- n0 %/% qz + 1L
        zm <- n0 %% qz + 1L
      }
      out <- set_min(out, x_pos, 1e-3 * s_e[eq] / s_z[zm])
    }
  }
  out
}

.se_P_step <- function(p, p_dep = NA_real_){
  cap <- min(0.5 * p, 0.5 * (1 - p), if (is.finite(p_dep)) 0.25 * p_dep else Inf)
  min(max(0.01 * p, 1e-4), cap)
}

# Step arguments (d, eps) for one transition probability p with step h.
.se_P_args <- function(p, h){
  if (!is.finite(p) || p <= 0 || p >= 1 || !is.finite(h)) return(c(0.01, 1e-4))
  if (p < .se_zero_tol()) return(c(0, h))
  c(if (identical(h, 0.01 * p)) 0.01 else h / p, 1e-4)
}

# Covariance blocks (q > 1). The largest evaluation points of each block
# (theta +/- (h_i e_i + h_j e_j) for every pair i <= j in the block, both
# signs) are checked; the smaller Richardson steps lie on the segments from
# theta to these points and stay inside the convex set of positive definite
# matrices. Pairs with coordinates outside the block move the block by a
# single-coordinate step, which is among the points checked. If any point is
# not positive definite, d and eps of that block are halved until all are,
# then reduced by a further factor of 4.
# 'pos' are the positions in theta of the perturbed coordinates; d and eps
# are their step arguments.
.se_cov_steps <- function(mdl, pos, d, eps){
  q <- if (is.null(mdl$q)) 1L else mdl$q
  out <- list(d = d, eps = eps)
  if (q <= 1L || is.null(mdl$theta_sig_ind) || length(mdl$theta_sig_ind) != length(mdl$theta)) return(out)
  th  <- as.numeric(mdl$theta)
  sig <- which(as.numeric(mdl$theta_sig_ind) == 1)
  bs  <- q * (q + 1L) / 2L
  if (length(sig) %% bs != 0L) return(out)
  zt <- .se_zero_tol()
  pd <- function(v) {
    S <- covar_unvech(v, q)
    ev <- eigen((S + t(S)) / 2, symmetric = TRUE, only.values = TRUE)$values
    all(is.finite(ev)) && min(ev) > 0
  }
  for (b in seq_len(length(sig) / bs)){
    bp <- sig[((b - 1L) * bs + 1L):(b * bs)]
    m  <- match(bp, pos)
    if (all(is.na(m))) next
    x  <- th[bp]
    if (!pd(x)) next
    mm <- m[!is.na(m)]
    for (it in seq_len(60L)){
      h <- rep(0, bs)
      h[!is.na(m)] <- abs(d[mm] * x[!is.na(m)]) + eps[mm] * (abs(x[!is.na(m)]) < zt)
      ok <- TRUE
      for (i in seq_len(bs)){
        for (j in i:bs){
          e <- rep(0, bs); e[i] <- h[i]; if (j != i) e[j] <- e[j] + h[j]
          if (!pd(x + e) || !pd(x - e)){ ok <- FALSE; break }
        }
        if (!ok) break
      }
      if (ok){
        # A step that only just keeps the evaluations positive definite still
        # lies where the log-likelihood changes rapidly (truncation error); once
        # a reduction was needed, the step is reduced by a further factor of 4.
        if (it > 1L){ d[mm] <- d[mm] / 4; eps[mm] <- eps[mm] / 4 }
        break
      }
      d[mm] <- d[mm] / 2
      eps[mm] <- eps[mm] / 2
    }
  }
  list(d = d, eps = eps)
}

# Step arguments for the Hessian with respect to every element of theta.
.se_steps_full <- function(mdl){
  th   <- as.numeric(mdl$theta)
  npar <- length(th)
  d    <- rep(0.1, npar)
  eps  <- rep(1e-4, npar)
  if (.se_is_ms(mdl)){
    P_start <- npar - mdl$k^2 + 1L
    for (i in P_start:npar){
      a <- .se_P_args(th[i], .se_P_step(th[i]))
      d[i] <- a[1]; eps[i] <- a[2]
    }
  }
  st <- .se_mean_steps(mdl, seq_len(npar), d, eps)
  st <- .se_coef_steps(mdl, seq_len(npar), st$d, st$eps)
  .se_cov_steps(mdl, seq_len(npar), st$d, st$eps)
}

# numDeriv method.args from step arguments: eps is passed only when it
# differs from the default.
.se_margs <- function(st){
  if (all(st$eps == 1e-4)) list(d = st$d) else list(d = st$d, eps = st$eps)
}

# Step arguments in the free coordinates of 'map' (see .se_free_map()).
.se_step_sizes <- function(mdl, map){
  th  <- as.numeric(mdl$theta)
  nf  <- length(map$free_theta)
  st  <- .se_mean_steps(mdl, map$free_theta, rep(0.1, nf), rep(1e-4, nf))
  st  <- .se_coef_steps(mdl, map$free_theta, st$d, st$eps)
  st  <- .se_cov_steps(mdl, map$free_theta, st$d, st$eps)
  if (!.se_is_ms(mdl)) return(st)
  npar <- length(th); k <- mdl$k
  P_start <- npar - k * k + 1L
  for (i in which(map$free_theta >= P_start)){
    pos <- map$free_theta[i]; p <- th[pos]
    col <- (pos - P_start) %/% k
    dep <- map$dep[(map$dep - P_start) %/% k == col]
    a <- .se_P_args(p, .se_P_step(p, if (length(dep) == 1L) th[dep] else NA_real_))
    st$d[i] <- a[1]; st$eps[i] <- a[2]
  }
  st
}

# Inverse of an information matrix A (minus the Hessian in free coordinates),
# with the status of the point:
#   "regular"     A is positive definite: ordinary inverse.
#   "flat"        A is positive semi-definite with a direction of zero
#                 curvature: generalized inverse on the remaining directions;
#                 a linear function of the parameters has a finite variance
#                 only if it does not load on a flat direction (see
#                 .info_identified()).
#   "not_maximum" A has a direction of negative curvature: the point is not a
#                 local maximum and no variance is defined.
#   "nonfinite"   A has non-finite entries.
# Classification uses A scaled to unit diagonal, whose eigenvalues do not depend
# on the units of the parameters; tau separates zero from non-zero given the
# accuracy of a numerical Hessian (relative error of order 1e-8). A direction
# below the threshold is dropped, never replaced by a small positive number.
.info_inverse <- function(A, tau = 1e-6){
  m <- nrow(A)
  out <- list(V = matrix(NA_real_, m, m), status = "nonfinite", null_basis = NULL,
              scale = rep(NA_real_, m), zero = rep(FALSE, m), min_eig = NA_real_)
  if (m == 0L){ out$status <- "regular"; return(out) }
  if (any(!is.finite(A))) return(out)
  As <- (A + t(A)) / 2
  d  <- diag(As)
  zero_row <- vapply(seq_len(m), function(i) all(As[i, ] == 0), TRUE)
  out$zero <- zero_row
  if (any(d == 0 & !zero_row)){ out$status <- "not_maximum"; return(out) }
  keep <- !zero_row
  if (!any(keep)){ out$status <- "flat"; return(out) }
  s   <- 1 / sqrt(abs(d[keep]))
  C   <- As[keep, keep, drop = FALSE] * outer(s, s)
  eig <- eigen(C, symmetric = TRUE)
  lam <- eig$values
  out$min_eig <- min(lam)
  out$scale[keep] <- s
  if (any(lam < -tau)){ out$status <- "not_maximum"; return(out) }
  if (all(lam > tau) && all(keep)){
    V <- tryCatch(solve(A), error = function(e) NULL)
    if (!is.null(V) && all(is.finite(V))){
      out$V <- V; out$status <- "regular"
      return(out)
    }
  }
  good <- lam > tau
  out$status <- if (all(good) && all(keep)) "regular" else "flat"
  if (any(good)){
    U  <- eig$vectors[, good, drop = FALSE]
    Cp <- U %*% (t(U) / lam[good])
    V  <- matrix(NA_real_, m, m)
    V[keep, keep] <- Cp * outer(s, s)
    out$V <- V
  }
  out$null_basis <- eig$vectors[, !good, drop = FALSE]
  out
}

# For status "flat": is the linear function c'x identified, i.e. does c have
# no component on a flat direction? In the scaled coordinates of
# .info_inverse() the test is ||U0' w||^2 / ||w||^2 <= tol with w = c * scale,
# U0 the discarded eigenvectors; c must also be zero on coordinates whose row
# of A is entirely zero.
.info_identified <- function(inv, cvec, tol = 1e-8){
  if (any(cvec[inv$zero] != 0)) return(FALSE)
  keep <- !inv$zero
  w <- cvec[keep] * inv$scale[keep]
  nw <- sum(w^2)
  if (nw == 0) return(TRUE)
  if (is.null(inv$null_basis) || ncol(inv$null_basis) == 0L) return(TRUE)
  sum(crossprod(inv$null_basis, w)^2) / nw <= tol
}

# For every element of theta that belongs to a covariance block: +1 when the
# block is at the variance floor (or at no bound), -1 when it is at the ceiling
# only, 0 when both bounds bind. Other elements are +1.
.se_var_bound_dir <- function(mdl){
  th <- as.numeric(mdl$theta); npar <- length(th)
  out <- rep(1, npar)
  sc <- mdl$sigma_con
  if (is.null(sc) || !is.finite(sc$hi) || is.null(mdl$theta_sig_ind) || length(mdl$theta_sig_ind) != npar) return(out)
  q   <- if (is.null(mdl$q)) 1L else mdl$q
  ind <- which(as.numeric(mdl$theta_sig_ind) == 1)
  bs  <- if (q > 1L) q * (q + 1L) / 2L else 1L
  if (length(ind) == 0L || length(ind) %% bs != 0L) return(out)
  for (b in seq_len(length(ind) / bs)){
    bp <- ind[((b - 1L) * bs + 1L):(b * bs)]
    ev <- if (bs == 1L) th[bp] else {
      S <- covar_unvech(th[bp], q)
      if (isTRUE(sc$rel)) .sigma_whiten_eig(S, sc$L)
      else eigen((S + t(S)) / 2, symmetric = TRUE, only.values = TRUE)$values
    }
    lo_b <- isTRUE(sc$lo > 0) && min(ev) <= sc$lo * (1 + 1e-6)
    hi_b <- max(ev) >= sc$hi * (1 - 1e-6)
    if (hi_b) out[bp] <- if (lo_b) 0 else -1
  }
  out
}

# A parameter held at a bound should have the likelihood falling as it moves
# into the interior. Returns the positions (in theta) of fixed parameters for
# which the likelihood RISES into the interior: the reported point is then not
# a maximum of the constrained problem in that coordinate. A fixed transition
# entry is moved up by a small step and the largest entry of its column down by
# the same step, so the column still sums to 1. The largest entry of a column
# and any entry above 0.5 are not checked. A fixed variance is moved up at the
# floor and down at the ceiling (not checked when both bounds bind in its
# covariance matrix); a fixed autoregressive block is shrunk towards zero as a
# whole.
.se_fixed_score_check <- function(mdl, fixed, ll_fn){
  th <- as.numeric(mdl$theta)
  l0 <- tryCatch(ll_fn(th), error = function(e) NA_real_)
  if (!is.finite(l0) || !any(fixed)) return(integer(0))
  npar <- length(th); bad <- integer(0)
  # absolute tolerance in log-likelihood units: a gain above 1e-4 for a move
  # of 1e-4 (probabilities) or of 0.01% (variances, autoregressive block)
  tol  <- 1e-4
  P_start <- if (.se_is_ms(mdl)) npar - mdl$k^2 + 1L else npar + 1L
  ind_pos <- function(v) if (!is.null(v) && length(v) == npar) which(as.numeric(v) == 1) else integer(0)
  var_ind <- ind_pos(mdl$theta_var_ind)
  phi_ind <- ind_pos(mdl$theta_phi_ind)
  try_pt <- function(tn) tryCatch(ll_fn(tn), error = function(e) NA_real_)
  # Direction into the interior for a variance held at a bound: upward at the
  # floor, downward at the ceiling; not checked when both bounds bind in the
  # same covariance matrix.
  var_dir <- .se_var_bound_dir(mdl)
  for (i in which(fixed)){
    tn <- th
    if (i >= P_start){
      k <- mdl$k
      col <- P_start + ((i - P_start) %/% k) * k + 0:(k - 1L)
      big <- col[which.max(th[col])]
      if (i == big || th[i] > 0.5) next
      h <- min(1e-4, 0.25 * th[big])
      tn[i] <- th[i] + h; tn[big] <- th[big] - h
    }else if (i %in% var_ind){
      dir_i <- if (length(var_dir) == npar) var_dir[i] else 1
      if (dir_i == 0) next
      tn[i] <- th[i] * (1 + dir_i * 1e-4)
    }else if (i %in% phi_ind){
      if (i != phi_ind[1]) next
      tn[phi_ind] <- th[phi_ind] * (1 - 1e-4)
    }else next
    l1 <- try_pt(tn)
    if (is.finite(l1) && (l1 - l0) > tol) bad <- c(bad, i)
  }
  bad
}

# Standard errors of theta for any model class. 'se_method' is "hessian"
# (observed information, the default) or, for Markov switching models only,
# "louis" (complete-data information; see thetaSE_louis()).
.compute_se <- function(mdl, se_method = "hessian"){
  theta <- as.numeric(mdl$theta)
  npar  <- length(theta)
  ms    <- .se_is_ms(mdl)
  louis <- identical(se_method, "louis") && ms
  na_out <- function(mdl, Hess, status){
    mdl$Hess <- Hess
    mdl$theta_se <- rep(NA_real_, npar)
    mdl$info_mat <- matrix(NA_real_, npar, npar)
    mdl$nearPD_used <- FALSE
    mdl$se_status <- status
    mdl
  }
  fixed <- .se_fixed_set(mdl)
  map   <- .se_free_map(mdl, fixed)
  mdl$se_fixed    <- fixed
  mdl$se_free_map <- if (any(fixed)) map$J else NULL
  if (louis) mdl$louis_used <- TRUE
  ll_fn <- .se_loglik_fn(mdl)

  # ----- information matrix in free coordinates
  if (louis){
    Q_full <- .louis_Q_hessian(mdl)
    if (is.null(Q_full)){
      mdl$louis_used <- NULL
      return(.compute_se(mdl, "hessian"))
    }
    inv_rows <- which(!fixed)
    Jr <- map$J[inv_rows, , drop = FALSE]
    Hess_free <- t(Jr) %*% Q_full[inv_rows, inv_rows, drop = FALSE] %*% Jr
  }else if (!any(fixed)){
    Hess_full <- getHessian(mdl)
    if (any(!is.finite(Hess_full))){
      warning("The log-likelihood could not be evaluated at parameter values close to the estimate (non-finite Hessian); no standard errors are reported.")
      # stored in the same (free) coordinates as for a computable Hessian
      return(na_out(mdl, if (ms) t(map$J) %*% Hess_full %*% map$J else Hess_full, "nonfinite"))
    }
    Hess_free <- if (ms) t(map$J) %*% Hess_full %*% map$J else Hess_full
  }else if (length(map$free_theta) == 0L){
    Hess_free <- matrix(0, 0, 0)
  }else{
    # With a parameter held at a bound the likelihood need not be smooth in
    # the direction of that parameter, so the Hessian of the others is taken
    # directly in the free coordinates.
    fn_free <- function(x) ll_fn(as.numeric(map$J %*% x) + map$b)
    Hess_free <- tryCatch(
      numDeriv::hessian(fn_free, map$x0, method = "Richardson",
                        method.args = .se_step_sizes(mdl, map)),
      error = function(e) matrix(NA_real_, length(map$x0), length(map$x0)))
  }
  if (any(!is.finite(Hess_free))){
    warning(if (louis) "The complete-data information could not be computed (non-finite values); no standard errors are reported."
            else "The log-likelihood could not be evaluated at parameter values close to the estimate (non-finite Hessian); no standard errors are reported.")
    return(na_out(mdl, Hess_free, "nonfinite"))
  }

  # ----- invert
  inv <- .info_inverse(-Hess_free)
  mdl$Hess        <- Hess_free
  mdl$nearPD_used <- FALSE
  mdl$se_status   <- inv$status
  se  <- rep(NA_real_, npar)
  V_full <- matrix(NA_real_, npar, npar)
  if (inv$status == "regular"){
    if (is.finite(inv$min_eig) && inv$min_eig < 1e-4)
      warning("Some parameters are weakly identified: the information matrix is close to singular (smallest eigenvalue ",
              format(inv$min_eig, digits = 2), " after scaling to unit diagonal). Their standard errors may be very large or unreliable.")
    V_full <- if (ms || any(fixed)) map$J %*% inv$V %*% t(map$J) else inv$V
    se <- sqrt(pmax(diag(V_full), 0))
    if (any(fixed)){
      se[fixed] <- NA_real_
      V_full[fixed, ] <- NA_real_; V_full[, fixed] <- NA_real_
    }
  }else if (inv$status == "flat"){
    warning("The likelihood is flat in some direction at the reported point: the parameters involved are not identified and have no standard error (NA in 'theta_se'). This often happens when a regime is nearly empty or two regimes are nearly identical; a model with fewer regimes may be more appropriate.")
    if (!all(is.na(inv$V))){
      Vz <- inv$V; Vz[is.na(Vz)] <- 0
      V_all <- map$J %*% Vz %*% t(map$J)
      ok <- vapply(seq_len(npar), function(i) !fixed[i] && .info_identified(inv, map$J[i, ]), TRUE)
      se[ok] <- sqrt(pmax(diag(V_all)[ok], 0))
      V_full[ok, ok] <- V_all[ok, ok]
    }
  }else{
    warning("The reported point is not a local maximum of the likelihood (or the curvature there cannot be measured accurately): no standard errors are reported. Try more starting values ('use_diff_init') or a tighter convergence tolerance ('thtol' or 'ltol').")
  }
  if (any(fixed) && !louis){
    bad <- .se_fixed_score_check(mdl, fixed, ll_fn)
    if (length(bad) > 0L)
      warning("The likelihood increases when ", length(bad), " parameter(s) estimated at a bound move away from it (",
              paste(if (is.null(names(mdl$theta))) bad else names(mdl$theta)[bad], collapse = ", "),
              "), so the estimate is not a maximum of the likelihood in that direction. Possible causes: (1) the estimation stopped ",
              "early: try more starting values ('use_diff_init') or a tighter tolerance ('thtol' or 'ltol'); (2) a ",
              "transition probability was estimated at exactly 0, and the EM algorithm cannot move it away from 0; (3) ",
              "the EM algorithm treats the distribution of the first regime as fixed, so it can stop slightly short of ",
              "the maximum. The estimates and the other standard errors are still reported; those standard errors treat ",
              "the parameters at a bound as known.")
  }
  mdl$theta_se <- se
  mdl$info_mat <- V_full
  mdl
}

# ---------------------------------------------------------------------------- #
# Canonical regime labeling.
#
# The likelihood does not change when the regime labels are permuted, so the
# labels of a fitted model are arbitrary. This orders the regimes from the least
# persistent (state 1) to the most persistent (last state), by the diagonal of
# the transition matrix. The boundary procedures of the tests call it on the
# null fit, because their simulations start the regime path in state 1; users
# may also call it directly.
# ---------------------------------------------------------------------------- #

# Index permutation of a full theta vector implementing a regime relabeling.
# All Markov switching classes store theta in the order: means, autoregressive
# coefficients, regressor coefficients, variances, vec(P) (see .theta_len_ms()).
# The means and the variances are permuted block by block, each block being one
# regime, but only when they switch (a mean or variance that does not switch
# has no regime to permute). The autoregressive and regressor coefficients do
# not depend on the regime and are unchanged. P is permuted on both its row and
# its column index, since a transition probability refers to two regimes.
.canon_theta_perm_idx <- function(k, q, p, qz, msmu, msvar, perm){
  msmu  <- isTRUE(as.logical(msmu))
  msvar <- isTRUE(as.logical(msvar))
  mu_len    <- q * (1 + msmu * (k - 1))
  phi_len   <- q * q * p
  betaZ_len <- qz * q
  Nsig      <- q * (q + 1) / 2
  sig_len   <- Nsig * (1 + msvar * (k - 1))
  P_len     <- k * k
  npar <- mu_len + phi_len + betaZ_len + sig_len + P_len
  idx <- seq_len(npar)
  off <- 0L
  if (msmu){
    for (j in seq_len(k)){
      new_pos <- (off + (j - 1L) * q + 1L):(off + j * q)
      old_pos <- (off + (perm[j] - 1L) * q + 1L):(off + perm[j] * q)
      idx[new_pos] <- old_pos
    }
  }
  off <- off + mu_len + phi_len + betaZ_len
  if (msvar){
    for (j in seq_len(k)){
      new_pos <- (off + (j - 1L) * Nsig + 1L):(off + j * Nsig)
      old_pos <- (off + (perm[j] - 1L) * Nsig + 1L):(off + perm[j] * Nsig)
      idx[new_pos] <- old_pos
    }
  }
  off <- off + sig_len
  for (j in seq_len(k)) for (i in seq_len(k)){
    new_pos <- off + (j - 1L) * k + i
    old_pos <- off + (perm[j] - 1L) * k + perm[i]
    idx[new_pos] <- old_pos
  }
  idx
}

# Scalar-per-regime sigma proxy for the ordering tie-break: the (1,1) entry of
# each regime's covariance, valid whether sigma is a list of q x q matrices
# (multivariate) or a k x 1 matrix of variances (univariate).
.canon_sigma_key <- function(sigma, k){
  if (is.list(sigma)) vapply(sigma, function(s) s[1, 1], numeric(1)) else as.numeric(sigma)[seq_len(k)]
}

# Permute a regime-indexed field by 'perm', dispatching on its shape: sigma/
# stdev/beta are a list of k matrices for multivariate classes but a plain
# matrix for univariate ones.
.canon_permute_field <- function(x, perm, along){
  if (is.null(x)) return(x)
  if (is.list(x) && !is.data.frame(x)) return(x[perm])
  if (along == "rows") return(if (is.matrix(x)) x[perm, , drop = FALSE] else x[perm])
  if (along == "cols") return(if (is.matrix(x)) x[, perm, drop = FALSE] else x[perm])
  if (along == "both") return(x[perm, perm, drop = FALSE])
  stop("canonicalize_regimes: internal error, unknown 'along' = ", along)
}

#' @title Canonical regime labeling
#'
#' @description Relabels the regimes of a fitted Markov-switching model in
#'   ascending order of fitted persistence (\code{P[j,j]}), so that state 1 is
#'   the least persistent (transient) regime and the last state is the most
#'   persistent. Estimation is invariant to regime relabeling, so a fitted
#'   model's labels are otherwise arbitrary; this makes them deterministic.
#'   Never called automatically by any estimation or testing function.
#'
#' @param mdl A fitted \code{HMmdl}, \code{MSARmdl} or \code{MSVARmdl} object
#'   (the exogenous variants \code{MSARXmdl}/\code{MSVARXmdl} return one of
#'   these base classes) with \code{k > 1} regimes.
#' @param by Character, the ordering rule. Currently only \code{"persistence"}
#'   (ascending fitted \code{P[j,j]}) is implemented.
#'
#' @return An object of the same class as \code{mdl}, with every field on the
#'   regime axis permuted to the canonical order (\code{theta}, \code{mu},
#'   \code{sigma}, \code{stdev}, \code{P}, \code{pinf}, \code{St},
#'   \code{intercept}, \code{beta}, standard errors when present, and the
#'   constraint-binding diagnostics). \code{logLike}, \code{AIC}, \code{BIC},
#'   \code{resid} and \code{fitted} are unchanged (a relabeling does not change
#'   the likelihood). Fields with no regime axis (\code{phi}, \code{betaZ},
#'   \code{y}, \code{Z}, \code{n}, \code{p}, \code{q}, \code{k}, \code{control},
#'   the \code{theta_*_ind} position maps, \code{theta_0}, \code{init_used},
#'   \code{trace}) are unchanged.
#'
#' @references Rodriguez-Rondon, G., & Dufour, J.-M. 2026a. "Monte Carlo Likelihood-Ratio Tests for Markov Switching Models." \emph{Bank of Canada Staff Working Paper}, No. 2026-23. doi: 10.34989/swp-2026-23.
#'
#' @export
canonicalize_regimes <- function(mdl, by = "persistence"){
  by <- match.arg(by, "persistence")
  cls <- class(mdl)[1]
  if (!(cls %in% c("HMmdl", "MSARmdl", "MSVARmdl")) || is.null(mdl$k) || mdl$k <= 1){
    stop("canonicalize_regimes: 'mdl' must be a fitted HMmdl, MSARmdl or MSVARmdl object (a k > 1 Markov-switching fit); calling it on a one-regime or non-switching-model object is not meaningful.")
  }
  k <- mdl$k; q <- mdl$q; p <- mdl$p
  qz <- if (is.null(mdl$Z)) 0L else NCOL(mdl$Z)
  npar <- length(mdl$theta)
  # Read P from theta, which defines the fitted parameters; a model whose theta
  # was edited by hand may carry an mdl$P that no longer matches it.
  P_ind  <- as.numeric(mdl$theta_P_ind)
  P_th   <- matrix(as.numeric(mdl$theta)[P_ind == 1], k, k)
  if (!is.null(mdl$P) && !isTRUE(all.equal(P_th, mdl$P, tolerance = 1e-8, check.attributes = FALSE))){
    warning("canonicalize_regimes: mdl$P disagrees with the transition matrix encoded in mdl$theta; using theta's, which is canonical.")
  }
  pjj <- diag(P_th)
  mu_mat  <- .theta_mu_kq(mdl$theta, k, q, mdl$msmu)
  sig_key <- .canon_sigma_key(mdl$sigma, k)
  # Order by persistence, then each series' mean, then sigma, then the original
  # index, so ties resolve deterministically.
  ord_args <- c(list(pjj), lapply(seq_len(ncol(mu_mat)), function(j) mu_mat[, j]),
                list(sig_key), list(seq_len(k)))
  perm <- do.call(order, ord_args)
  theta_idx <- .canon_theta_perm_idx(k, q, p, qz, mdl$msmu, mdl$msvar, perm)
  theta_new <- as.numeric(mdl$theta)[theta_idx]
  names(theta_new) <- names(mdl$theta)

  out <- mdl
  out$theta <- theta_new
  out$mu        <- .canon_permute_field(mdl$mu, perm, "rows")
  out$intercept <- .canon_permute_field(mdl$intercept, perm, "rows")
  out$sigma     <- .canon_permute_field(mdl$sigma, perm, "rows")
  out$stdev     <- .canon_permute_field(mdl$stdev, perm, "rows")
  out$beta      <- .canon_permute_field(mdl$beta, perm, "cols")
  out$P    <- mdl$P[perm, perm, drop = FALSE]
  # pinf is a k x 1 matrix and keeps that shape
  out$pinf <- .canon_permute_field(mdl$pinf, perm, "rows")
  out$St   <- mdl$St[, perm, drop = FALSE]
  if (!is.null(mdl$sigma_floor_binding)) out$sigma_floor_binding <- as.logical(mdl$sigma_floor_binding)[perm]
  if (!is.null(mdl$sigma_ceiling_binding)) out$sigma_ceiling_binding <- as.logical(mdl$sigma_ceiling_binding)[perm]
  if (!is.null(mdl$regime_empty)) out$regime_empty <- as.logical(mdl$regime_empty)[perm]
  if (!is.null(mdl$P_constraint_binding)) out$P_constraint_binding <- mdl$P_constraint_binding[perm, perm, drop = FALSE]
  if (!is.null(mdl$se_fixed)) out$se_fixed <- as.logical(mdl$se_fixed)[theta_idx]
  if (!is.null(mdl$theta_se)){
    v <- as.numeric(mdl$theta_se)[theta_idx]; names(v) <- names(mdl$theta_se)
    out$theta_se <- v
  }
  if (!is.null(mdl$info_mat)){
    out$info_mat <- mdl$info_mat[theta_idx, theta_idx, drop = FALSE]
    dimnames(out$info_mat) <- dimnames(mdl$info_mat)
  }
  if (!is.null(mdl$Hess)){
    # mdl$Hess is in free coordinates x, with theta = J x + b: the standard map
    # of .reduced_P_setup() (P's columns sum to 1, so one entry per column is a
    # function of the others), or mdl$se_free_map when parameters are held at
    # a bound. Pi_full maps the new parameter vector to the old one
    # (theta_old = Pi_full %*% theta_new), so Pi_full J_new = J_old A with
    # A = solve(t(J_old) J_old) t(J_old) Pi_full J_new, i.e. x_old = A x_new
    # up to a constant, and the Hessian transforms by the congruence A' Hess A.
    Pi_full <- diag(npar)[, theta_idx]
    if (is.null(mdl$se_free_map)){
      J_old <- .reduced_P_setup(k, npar)$J
      J_new <- J_old
    }else{
      J_old <- mdl$se_free_map
      J_new <- .se_free_map(out, out$se_fixed)$J
      out$se_free_map <- J_new
    }
    A <- solve(t(J_old) %*% J_old) %*% t(J_old) %*% Pi_full %*% J_new
    out$Hess <- t(A) %*% mdl$Hess %*% A
  }
  out
}

#' @title Complete-data standard errors for Markov switching models
#'
#' @description Computes the standard errors one would have if the regimes were
#' observed. In theory, at the maximum of the likelihood, they are no larger than
#' the usual (Hessian-based) standard errors (Louis, 1982); in practice they are
#' usually smaller, sometimes much smaller when the regimes are hard to tell
#' apart, and occasionally larger for transition probabilities, because the
#' estimate is not exactly that maximum. They also report finite values for parameters the data do not
#' identify. Use them only as a diagnostic, or when Hessian-based standard errors
#' are not available, and report them as complete-data standard errors. They are
#' computed only on request (\code{se_method = "louis"} in the model's
#' \code{control} list).
#'
#' Technically, the matrix inverted is \code{B = -Hessian(Q)}, where \code{Q} is
#' the expected complete-data log-likelihood (the function maximized at each EM
#' step) with the smoothed regime probabilities held fixed. Louis (1982) shows that
#' the observed information equals \code{B} minus the information lost by not
#' observing the regimes; that second term is not subtracted here, so, in theory,
#' \code{B^{-1}} is a lower bound on the covariance. Parameters at a bound are
#' treated as in \code{\link{thetaSE}}.
#'
#' @param mdl List with model properties (output from a Markov switching model
#'   constructor).
#'
#' @return The list \code{mdl} with the elements described in \code{\link{thetaSE}},
#'   and \code{louis_used = TRUE}.
#'
#' @references Louis, T. A. (1982). "Finding the Observed Information Matrix
#'   When Using the EM Algorithm." \emph{Journal of the Royal Statistical Society,
#'   Series B}, 44(2), 226-233.
#'
#' @export
thetaSE_louis <- function(mdl) {
  if (!.se_is_ms(mdl)) message("Complete-data standard errors apply to Markov switching models only; Hessian-based standard errors are reported.")
  .compute_se(mdl, "louis")
}

# Hessian of the expected complete-data log-likelihood Q with respect to theta
# (all elements), or NULL when Q cannot be built.
.louis_Q_hessian <- function(mdl) {
  theta  <- mdl$theta
  npar   <- length(theta)
  k      <- mdl$k

  # --- Recover extended-state smoothed probabilities ---
  # mdl$St is T x k (one column per regime). For MSAR and MSVAR models the
  # observation density depends on the regimes of the last p + 1 periods (the
  # extended state, M = k^(p+1) values), so the smoothing pass is run again to
  # obtain the T x M probabilities.
  xi   <- NULL
  exog <- FALSE

  if (inherits(mdl, "HMmdl")) {
    xi   <- mdl$St  # T x k (no extended state for HMM)
    exog <- isTRUE(mdl$exog)
  } else if (inherits(mdl, "MSARmdl")) {
    exog  <- !is.null(mdl$control$Z)
    em_fn <- if (exog) ExpectationM_MSARXmdl else ExpectationM_MSARmdl
    em_out <- tryCatch(em_fn(theta, mdl, k), error = function(e) NULL)
    if (!is.null(em_out)) xi <- em_out$xi_t_T_AR  # T x M
  } else if (inherits(mdl, "MSVARmdl")) {
    exog  <- !is.null(mdl$control$Z)
    em_fn <- if (exog) ExpectationM_MSVARXmdl else ExpectationM_MSVARmdl
    em_out <- tryCatch(em_fn(theta, mdl, k), error = function(e) NULL)
    if (!is.null(em_out)) xi <- em_out$xi_t_T_AR  # T x M
  }

  if (is.null(xi)) {
    warning("se_method = 'louis': the smoothed regime probabilities could not be recomputed; Hessian-based standard errors are reported instead.")
    return(NULL)
  }

  # --- Build Q function (expected complete-data log-likelihood) ---
  Q_fn <- tryCatch(.louis_build_Q(mdl, xi), error = function(e) {
    warning("se_method = 'louis': the complete-data log-likelihood could not be built (", e$message, "); Hessian-based standard errors are reported instead.")
    NULL
  })
  if (is.null(Q_fn)) return(NULL)

  # --- Hessian of Q with respect to every element of theta ---
  Q_Hess_full <- tryCatch(
    numDeriv::hessian(Q_fn, theta, method = "Richardson"),
    error = function(e) {
      warning("se_method = 'louis': the complete-data information could not be computed (", e$message, "); Hessian-based standard errors are reported instead.")
      NULL
    }
  )

  Q_Hess_full
}

# ============================================================================== #
# Louis (1982) Q-function builders (internal)
# ============================================================================== #

# Dispatcher: build Q(theta) closure for the appropriate model class
.louis_build_Q <- function(mdl, xi) {
  exog <- if (inherits(mdl, "HMmdl")) isTRUE(mdl$exog) else !is.null(mdl$control$Z)
  if (inherits(mdl, "HMmdl"))    return(.louis_Q_HM(mdl, xi, exog))
  if (inherits(mdl, "MSARmdl"))  return(.louis_Q_MSAR(mdl, xi, exog))
  if (inherits(mdl, "MSVARmdl")) return(.louis_Q_MSVAR(mdl, xi, exog))
  stop("Unsupported model class: ", class(mdl)[1])
}

# Q-function for HMmdl (no AR dynamics, k regimes, optional exogenous)
# Q(theta) = sum_t sum_k xi_{t|T}(k) * log N(y_t - mu_k - Z*beta; 0, Sigma_k)
#           + sum_{i,j} n_hat(j,i) * log P(j,i)
.louis_Q_HM <- function(mdl, xi, exog) {
  y     <- as.matrix(mdl$y)
  k     <- mdl$k
  q     <- ncol(y)
  Tsize <- nrow(y)
  msmu  <- mdl$msmu
  msvar <- mdl$msvar
  Zdm   <- NULL; qz <- 0L
  if (exog) {
    Z   <- as.matrix(mdl$Z)
    qz  <- ncol(Z)
    Zdm <- sweep(Z, 2, colMeans(Z))
  }
  # Expected transition counts (exact at EM convergence)
  xi_sum <- colSums(xi[seq_len(Tsize - 1L), , drop = FALSE])
  n_hat  <- mdl$P * matrix(xi_sum, k, k, byrow = TRUE)
  sigN   <- as.integer(q * (q + 1) / 2)

  function(th) {
    mu_end <- q + q * msmu * (k - 1)
    mu_vec <- th[1:mu_end]
    mu_k   <- matrix(0, k, q)
    if (msmu) {
      for (xk in seq_len(k)) mu_k[xk, ] <- mu_vec[((xk-1)*q + 1):(xk*q)]
    } else {
      for (xk in seq_len(k)) mu_k[xk, ] <- mu_vec[1:q]
    }
    pos <- mu_end + 1L
    betaZ_mat <- NULL
    if (exog) {
      betaZ_mat <- matrix(th[pos:(pos + qz*q - 1L)], qz, q)
      pos <- pos + qz*q
    }
    n_sig   <- sigN + sigN * msvar * (k - 1)
    sig_vec <- th[pos:(pos + n_sig - 1L)]
    pos     <- pos + n_sig
    P       <- matrix(th[pos:(pos + k*k - 1L)], k, k)

    Q_obs <- 0
    for (xk in seq_len(k)) {
      eps <- sweep(y, 2, mu_k[xk, ])
      if (exog) eps <- eps - Zdm %*% betaZ_mat
      sig_idx <- if (msvar) ((xk-1)*sigN + 1):(xk*sigN) else 1:sigN
      sigma_k <- covar_unvech(sig_vec[sig_idx], q)
      # Raise eigenvalues below 1e-10 so that sigma stays positive definite
      # when numDeriv perturbs it
      eig_s <- eigen(sigma_k, symmetric = TRUE)
      eig_s$values <- pmax(eig_s$values, 1e-10)
      sigma_k <- eig_s$vectors %*% diag(eig_s$values, nrow = q) %*% t(eig_s$vectors)
      ch <- tryCatch(chol(sigma_k), error = function(e) NULL)
      if (is.null(ch)) return(-Inf)
      log_det <- 2 * sum(log(diag(ch)))
      eps_std <- backsolve(ch, t(eps), transpose = TRUE)
      maha    <- colSums(eps_std^2)
      Q_obs   <- Q_obs + sum(xi[, xk] * (-0.5 * (q * log(2*pi) + log_det + maha)))
    }
    Q_obs + sum(n_hat * log(pmax(P, 1e-300)))
  }
}

# Q-function for MSARmdl / MSARXmdl (univariate, extended states M = k^(p+1))
# Uses T x M smoothed probabilities from ExpectationM.
# For extended state n = (i_0, ..., i_p), the observation density is:
#   N(y_t; mu_{i_0} + sum_j phi_j*(y_{t-j} - mu_{i_j}) + Zc*beta, sigma^2_{i_0})
# where i_j is the regime at lag j and Zc the regressors centred at their means.
.louis_Q_MSAR <- function(mdl, xi, exog) {
  y     <- as.vector(mdl$y)
  x     <- as.matrix(mdl$x)
  k     <- mdl$k
  p     <- mdl$p
  M     <- k^(p + 1)
  Tsize <- length(y)
  msmu  <- mdl$msmu
  msvar <- mdl$msvar
  # Extended state grid (expand.grid: first index = current regime, varies fastest)
  lx <- replicate(p + 1, seq_len(k), simplify = FALSE)
  sg <- as.matrix(expand.grid(lx))  # M x (p+1), 1-indexed
  Zdm <- NULL; qz <- 0L
  if (exog) {
    Z_orig <- as.matrix(mdl$control$Z)
    qz     <- ncol(Z_orig)
    Z      <- Z_orig[(p + 1):(Tsize + p), , drop = FALSE]
    Zdm    <- sweep(Z, 2, colMeans(Z))
  }
  # Expected transition counts: rows t = 2..T of the extended smoothed probabilities,
  # the same range as the EM transition-count update
  n_hat <- matrix(0, k, k)
  for (n in seq_len(M)) {
    n_hat[sg[n, 1], sg[n, 2]] <- n_hat[sg[n, 1], sg[n, 2]] + sum(xi[-1L, n])
  }

  function(th) {
    n_mu <- 1L + msmu * (k - 1L)
    mu   <- th[1:n_mu]
    phi  <- th[(n_mu + 1L):(n_mu + p)]
    pos  <- n_mu + p + 1L
    betaZ_v <- NULL
    if (exog) {
      betaZ_v <- th[pos:(pos + qz - 1L)]
      pos <- pos + qz
    }
    n_sig <- 1L + msvar * (k - 1L)
    sig   <- th[pos:(pos + n_sig - 1L)]
    pos   <- pos + n_sig
    P     <- matrix(th[pos:(pos + k*k - 1L)], k, k)
    if (!msmu)  mu  <- rep(mu, k)
    if (!msvar) sig <- rep(sig, k)
    zdm_eff <- if (exog) as.vector(Zdm %*% betaZ_v) else 0

    Q_obs <- 0
    for (n in seq_len(M)) {
      reg  <- sg[n, ]
      z    <- y - mu[reg[1]] - zdm_eff
      xz   <- rep(0, Tsize)
      for (j in seq_len(p)) xz <- xz + phi[j] * (x[, j] - mu[reg[j + 1]])
      eps_n <- z - xz
      s2    <- max(sig[reg[1]], 1e-10)
      Q_obs <- Q_obs + sum(xi[, n] * (-0.5 * (log(2*pi) + log(s2) + eps_n^2/s2)))
    }
    Q_obs + sum(n_hat * log(pmax(P, 1e-300)))
  }
}

# Q-function for MSVARmdl / MSVARXmdl (multivariate, extended states
# M = k^(ar+1)). Uses T x M smoothed probabilities from ExpectationM.
# For extended state n = (i_0, ..., i_ar), the observation density is:
#   N(y_t; mu_{i_0} + sum_j A_j*(y_{t-j} - mu_{i_j}) + Zc*beta, Sigma_{i_0})
# where i_j is the regime at lag j and Zc the regressors centred at their means.
.louis_Q_MSVAR <- function(mdl, xi, exog) {
  y     <- as.matrix(mdl$y)
  x     <- as.matrix(mdl$x)
  k     <- mdl$k
  ar    <- mdl$p
  q     <- ncol(y)
  M     <- k^(ar + 1)
  Tsize <- nrow(y)
  msmu  <- mdl$msmu
  msvar <- mdl$msvar
  lx <- replicate(ar + 1, seq_len(k), simplify = FALSE)
  sg <- as.matrix(expand.grid(lx))
  Zdm <- NULL; qz <- 0L
  if (exog) {
    Z_orig <- as.matrix(mdl$control$Z)
    qz     <- ncol(Z_orig)
    Z      <- Z_orig[(ar + 1):(Tsize + ar), , drop = FALSE]
    Zdm    <- sweep(Z, 2, colMeans(Z))
  }
  # Expected transition counts: rows t = 2..T of the extended smoothed probabilities,
  # the same range as the EM transition-count update
  n_hat <- matrix(0, k, k)
  for (n in seq_len(M)) {
    n_hat[sg[n, 1], sg[n, 2]] <- n_hat[sg[n, 1], sg[n, 2]] + sum(xi[-1L, n])
  }
  sigN <- as.integer(q * (q + 1) / 2)

  function(th) {
    n_mu   <- q + q * msmu * (k - 1)
    mu_vec <- th[1:n_mu]
    mu_k   <- matrix(0, k, q)
    if (msmu) {
      for (xk in seq_len(k)) mu_k[xk, ] <- mu_vec[((xk-1)*q + 1):(xk*q)]
    } else {
      for (xk in seq_len(k)) mu_k[xk, ] <- mu_vec[1:q]
    }
    pos     <- n_mu + 1L
    phi_vec <- th[pos:(pos + q*q*ar - 1L)]
    phi     <- t(matrix(phi_vec, q*ar, q))  # q x (q*ar): row i is equation i
    pos     <- pos + q*q*ar
    betaZ_mat <- NULL
    if (exog) {
      betaZ_mat <- matrix(th[pos:(pos + qz*q - 1L)], qz, q)
      pos <- pos + qz*q
    }
    n_sig   <- sigN + sigN * msvar * (k - 1)
    sig_vec <- th[pos:(pos + n_sig - 1L)]
    pos     <- pos + n_sig
    P       <- matrix(th[pos:(pos + k*k - 1L)], k, k)
    # Pre-compute Cholesky per regime
    chol_list  <- vector("list", k)
    logdet_vec <- numeric(k)
    for (xk in seq_len(k)) {
      sig_idx <- if (msvar) ((xk-1)*sigN + 1):(xk*sigN) else 1:sigN
      sigma_k <- covar_unvech(sig_vec[sig_idx], q)
      # Raise eigenvalues below 1e-10 so that sigma stays positive definite
      # when numDeriv perturbs it
      eig_s <- eigen(sigma_k, symmetric = TRUE)
      eig_s$values <- pmax(eig_s$values, 1e-10)
      sigma_k <- eig_s$vectors %*% diag(eig_s$values, nrow = q) %*% t(eig_s$vectors)
      ch <- tryCatch(chol(sigma_k), error = function(e) NULL)
      if (is.null(ch)) return(-Inf)
      chol_list[[xk]]  <- ch
      logdet_vec[xk]   <- 2 * sum(log(diag(ch)))
    }
    zdm_eff <- if (exog) Zdm %*% betaZ_mat else matrix(0, Tsize, q)

    Q_obs <- 0
    for (n in seq_len(M)) {
      reg    <- sg[n, ]
      y_tild <- sweep(y, 2, mu_k[reg[1], ]) - zdm_eff
      xz     <- matrix(0, Tsize, q*ar)
      for (j in seq_len(ar)) {
        cols <- ((j-1)*q + 1):(j*q)
        xz[, cols] <- sweep(x[, cols], 2, mu_k[reg[j+1], ])
      }
      eps_n   <- y_tild - xz %*% t(phi)
      xk      <- reg[1]
      eps_std <- backsolve(chol_list[[xk]], t(eps_n), transpose = TRUE)
      maha    <- colSums(eps_std^2)
      Q_obs   <- Q_obs + sum(xi[, n] * (-0.5 * (q * log(2*pi) + logdet_vec[xk] + maha)))
    }
    Q_obs + sum(n_hat * log(pmax(P, 1e-300)))
  }
}

#' @title Intercept from mu for MSARmdl
#' 
#' @description This function computes the intercept for each regime k for an Markov switching AR model
#'
#' @param mdl List with model properties
#'
#' @return a \code{(k x 1)} vector of intercepts
#' 
#' @keywords internal
#' 
#' @export
interMSARmdl <- function(mdl){
  inter <- matrix(0,mdl$k,1)
  for(xk in 1:mdl$k){
    inter[xk,] <- t(as.matrix(mdl$mu[xk,]))*(1-sum(mdl$phi))
  }
  return(inter)
}

#' @title Intercept from mu for MSVARmdl
#' 
#' @description This function computes the intercept for each regime k for an Markov switching VAR model
#'
#' @param mdl List with model properties
#'
#' @return a \code{(k x q)} vector of intercepts
#' 
#' @keywords internal
#' 
#' @export
interMSVARmdl <- function(mdl){
  inter <- matrix(0,mdl$k,mdl$q)
  for(xk in 1:mdl$k){
    nu_tmp <- (diag(mdl$q*mdl$p)-mdl$Fmat)%*%as.matrix(c(mdl$mu[xk,],rep(0,mdl$q*(mdl$p-1))))
    inter[xk,] <- nu_tmp[(1:(mdl$q))]
  }
  return(inter)
}

# Project an MLE starting vector into the user-supplied box [lo, up].
# nloptr::slsqp() stops with an error when the starting value is outside the
# box, which would cost one attempt of 'maxit_converge'. The last k*k entries
# (the transition matrix P, whose columns sum to 1) are then moved, column by
# column, so that each column sums to 1 while staying in the box: the shortfall
# or excess is spread over the entries in proportion to their room to move,
# and this is repeated a few times (clipping and rescaling alone can leave the
# box when k >= 3). Returns theta_0 unchanged when both bounds are NULL or
# their length does not match theta_0.
.mle_project_start <- function(theta_0, lo, up, k){
  n <- length(theta_0)
  if (is.null(lo) && is.null(up)) return(theta_0)
  if (is.null(lo)) lo <- rep(-Inf, n)
  if (is.null(up)) up <- rep(Inf, n)
  if (length(lo) != n || length(up) != n) return(theta_0)  # malformed: let slsqp report it
  th <- pmin(pmax(theta_0, lo), up)
  Pidx <- (n - k*k + 1L):n
  Plo <- matrix(lo[Pidx], k, k); Pup <- matrix(up[Pidx], k, k)
  Pm  <- matrix(th[Pidx], k, k)
  for (j in seq_len(k)){
    lj <- pmax(Plo[, j], 0); uj <- pmin(Pup[, j], 1)
    if (sum(lj) > 1 + 1e-12 || sum(uj) < 1 - 1e-12) next  # infeasible column box: keep clamped values
    pj <- pmin(pmax(Pm[, j], lj), uj)
    for (it in seq_len(3L*k)){
      d <- 1 - sum(pj)
      if (abs(d) < 1e-12) break
      slack <- if (d > 0) uj - pj else pj - lj
      tot <- sum(slack)
      if (tot <= 0) break
      pj <- pmin(pmax(pj + d*slack/tot, lj), uj)
    }
    Pm[, j] <- pj
  }
  th[Pidx] <- as.vector(Pm)
  th
}

# Box limits for the MLE optimizer with a transition-probability bound eps:
# the lower limit of every transition entry (the last k*k elements of theta) is
# raised to eps. The upper limit 1 - (k-1) eps is not added: it follows from the
# lower limits and the column sums, and stating it would give the optimizer a
# linearly dependent active constraint at a binding point. With eps = 0 the
# user's limits are returned untouched.
.mle_P_bound_box <- function(n, lo, up, k, eps){
  if (!isTRUE(eps > 0)) return(list(lo = lo, up = up))
  if (!is.null(lo) && length(lo) != n) return(list(lo = lo, up = up))   # malformed: let slsqp report it
  if (is.null(lo)) lo <- rep(-Inf, n)
  Pidx <- (n - k*k + 1L):n
  lo[Pidx] <- pmax(lo[Pidx], eps)
  list(lo = lo, up = up)
}

# Transition entries after an MLE fit with a bound eps. The optimizer meets its
# limits only to a tolerance, so an entry at the bound can come back slightly
# above or below it. Entries within 'tol' of eps (or below it) are set exactly
# to eps, and the largest remaining entry of the column takes up the difference
# so that the column still sums to 1. The fit is then recognized as being at
# the bound (see .P_bound_binding()), which the standard errors rely on.
# 'Pvec' is vec(P) (k*k entries, column-major).
.mle_snap_P_bound <- function(Pvec, k, eps, tol = 1e-6){
  Pm <- matrix(Pvec, k, k)
  for (j in seq_len(k)){
    pj <- Pm[, j]
    at <- pj <= eps + tol
    if (!any(at) || all(at)) next
    pj[at] <- eps
    big <- which(!at)[which.max(pj[!at])]
    pj[big] <- 1 - sum(pj[-big])
    if (pj[big] >= eps) Pm[, j] <- pj
  }
  as.vector(Pm)
}

# Variances after an MLE fit with a variance constraint. The optimizer meets
# its limits only to a tolerance, so a variance at a bound can come back
# slightly above or below it. A variance (an eigenvalue of the covariance
# matrix in the coordinates of the constraint) within relative 'tol' of a bound
# (on either side) is set exactly to it, so the fit is recognized as being at the bound, which
# the standard errors rely on. In every model class the variance block sits
# immediately before the k*k transition probabilities at the end of theta.
.mle_snap_var_bound <- function(par, k, q, msvar, sc, tol = 1e-5){
  if (is.null(sc) || !(isTRUE(sc$lo > 0) || is.finite(sc$hi))) return(par)
  n <- length(par); Nsig <- q * (q + 1L) / 2L
  nblk <- if (isTRUE(msvar)) k else 1L
  start <- n - k * k - Nsig * nblk + 1L
  if (start < 1L) return(par)
  # only values within the tolerance of a bound are moved; a larger violation
  # is left as the optimizer returned it
  snap <- function(ev){
    if (isTRUE(sc$lo > 0)) ev[abs(ev - sc$lo) <= tol * sc$lo] <- sc$lo
    if (is.finite(sc$hi)) ev[abs(ev - sc$hi) <= tol * sc$hi] <- sc$hi
    ev
  }
  for (b in seq_len(nblk)){
    idx <- (start + (b - 1L) * Nsig):(start + b * Nsig - 1L)
    if (any(!is.finite(par[idx]))) next
    if (q == 1L){
      par[idx] <- snap(par[idx])
    }else{
      S <- covar_unvech(par[idx], q); S <- (S + t(S)) / 2
      rel <- isTRUE(sc$rel)
      W <- if (rel) forwardsolve(sc$L, t(forwardsolve(sc$L, S))) else S
      e <- eigen((W + t(W)) / 2, symmetric = TRUE)
      ev <- snap(e$values)
      if (any(ev != e$values)){
        Wn <- e$vectors %*% (ev * t(e$vectors))
        Sn <- if (rel) sc$L %*% Wn %*% t(sc$L) else Wn
        par[idx] <- as.numeric(covar_vech((Sn + t(Sn)) / 2))
      }
    }
  }
  par
}

#' @title Hidden Markov model maximum likelihood estimation
#'
#' @description This function computes estimate a Hidden Markov model using MLE.
#'
#' @param theta_0 vector containing initial values to use in optimization
#' @param mdl_in List with model properties (can be obtained from estimating linear model i.e., using \code{\link{ARmdl}})
#' @param k integer determining the number of regimes
#' @param optim_options List containing 
#' \itemize{
#'  \item maxit: maximum number of iterations.
#'  \item thtol: convergence criterion.
#'}
#'
#' @return List with model attributes
#' 
#' @keywords internal
#' 
#' @export
HMmdl_mle <- function(theta_0, mdl_in, k, optim_options){
  if (isTRUE(mdl_in$mle_variance_constraint >= 0) && is.null(mdl_in$sigma)) {
    stop("mdl_in$sigma (one-regime fit covariance) is required when mle_variance_constraint >= 0.")
  }
  # ----- Define function environment
  HMmdl_mle_env <- rlang::env()
  # set environment variables
  HMmdl_mle_env$mdl_in <- mdl_in
  HMmdl_mle_env$k <- k
  HMmdl_mle_env$q <- mdl_in$q
  HMmdl_mle_env$msmu <- mdl_in$msmu
  HMmdl_mle_env$msvar <- mdl_in$msvar
  HMmdl_mle_env$var_k1 <- mdl_in$sigma
  HMmdl_mle_env$betaZ <- mdl_in$betaZ
  HMmdl_mle_env$mle_variance_constraint <- mdl_in$mle_variance_constraint
  # ----------- HMmdl_mle equality constraint functions
  loglik_const_eq_HMmdl <- function(theta){
    # ----- Load equality constraint parameters
    k <- get("k", envir = HMmdl_mle_env)
    # ----- constraint
    P = matrix(theta[(length(theta)-k*k+1):(length(theta))],k,k)
    constraint = colSums(P)-1
    return(constraint)
  }
  # ---------- HMmdl_mle inequality constraint functions
  loglik_const_ineq_HMmdl <- function(theta){
    # ----- Load inequality constraint parameters
    k <- get("k", envir = HMmdl_mle_env)
    q <- get("q", envir = HMmdl_mle_env)
    msmu <- get("msmu", envir = HMmdl_mle_env)
    msvar <- get("msvar", envir = HMmdl_mle_env)
    var_k1 <- get("var_k1", envir = HMmdl_mle_env)
    betaZ <- get("betaZ", envir = HMmdl_mle_env)
    mle_variance_constraint <- get("mle_variance_constraint", envir = HMmdl_mle_env)
    # ----- constraint
    # transition probabilities
    Pvec <- theta[(length(theta)-k*k+1):(length(theta))]
    ineq_constraint <- c(Pvec, 1-Pvec)
    if (mle_variance_constraint>=0){
      Nsig <- (q*(q+1))/2
      eigen_vals <- c()
      # theta layout: [mu, betaZ (if exog), vech(sigma) x regimes, vec(P)]; the
      # selector must skip betaZ and cover the full theta length (a short logical
      # mask would be recycled by R into the P block)
      sig <- theta[c(rep(0, q + q*(k-1)*msmu + length(betaZ)), rep(1, Nsig + Nsig*(k-1)*msvar), rep(0, k*k))==1]
      mats <- if (msvar==TRUE){
        lapply(1:k, function(xk) covar_unvech(sig[(Nsig*(xk-1)+1):(Nsig*(xk-1)+Nsig)], q))
      }else{
        list(covar_unvech(sig, q))
      }
      # variance constraint of the sample (floor, and ceiling when one is set);
      # var_k1 is the covariance of the one-regime fit
      ineq_constraint = c(.mle_var_ineq(mats, var_k1, mle_variance_constraint, mdl_in$sigma_con, q), ineq_constraint)
    }
    return(-ineq_constraint)
  }
  loglike_wrapper <- function(theta) logLike_HMmdl_min(theta, mdl_in, k)
  # Transition-probability bound (control transition_constraint): lower limits
  # on the transition entries, combined with any user-supplied box; with no
  # bound the user's limits are passed on unchanged. The starting values are
  # then moved into the box (nothing changes when there are no limits).
  P_eps <- if (isTRUE(mdl_in$P_bound > 0)) mdl_in$P_bound else 0
  bx <- .mle_P_bound_box(length(theta_0), optim_options$mle_theta_low, optim_options$mle_theta_upp, k, P_eps)
  theta_0 <- .mle_project_start(theta_0, bx$lo, bx$up, k)
  # slsqp minimizes minus the log-likelihood under the constraints above
  res <- nloptr::slsqp(x0 = theta_0,
                       fn = loglike_wrapper,
                       gr = NULL,
                       lower = bx$lo,
                       upper = bx$up,
                       hin = loglik_const_ineq_HMmdl,
                       heq = loglik_const_eq_HMmdl,
                       nl.info = FALSE,
                       control = list(maxeval = optim_options$maxit, xtol_rel = optim_options$thtol),
                       deprecatedBehavior = FALSE) 
  ok <- isTRUE(res$convergence > 0) && all(is.finite(res$par))
  if (!ok && all(is.finite(res$par))) {
    # slsqp reported failure but returned a finite iterate (e.g. NLOPT_ROUNDOFF_LIMITED):
    # keep it only if it improves on the starting value (objective is -logLike).
    v_res <- suppressWarnings(tryCatch(loglike_wrapper(res$par), error=function(e) Inf))
    v_0   <- suppressWarnings(tryCatch(loglike_wrapper(theta_0), error=function(e) Inf))
    feas  <- all(loglik_const_ineq_HMmdl(res$par) <= 1e-8) &&
             all(abs(loglik_const_eq_HMmdl(res$par)) <= 1e-6)
    if (is.finite(v_res) && v_res < v_0 && feas) ok <- TRUE
  }
  if (!ok) {
    warning("HMmdl MLE optimization failed (convergence=", res$convergence, "). Using initial values.")
    par_use <- theta_0
  } else {
    par_use <- res$par
    if (!isTRUE(res$convergence > 0)) {
      warning("HMmdl MLE optimization reported failure (convergence=", res$convergence,
              ") but its iterate improves on the starting value; keeping it.")
    }
  }
  # keep the transition block a valid column-stochastic matrix (slsqp honors its
  # constraints only to tolerance); conditional, so clean fits are untouched
  npar_use <- length(par_use); Pblk <- (npar_use - k*k + 1):npar_use
  Pm <- matrix(par_use[Pblk], k, k)
  if (any(Pm < 0) || any(Pm > 1) || any(abs(colSums(Pm) - 1) > 1e-8)) {
    Pm[Pm < 0] <- 0; Pm[Pm > 1] <- 1
    cs <- colSums(Pm); cs[cs <= 0] <- 1
    par_use[Pblk] <- as.numeric(sweep(Pm, 2, cs, "/"))
  }
  # with a transition bound, entries the optimizer left at the bound (to its
  # tolerance) are set exactly to it
  if (P_eps > 0) par_use[Pblk] <- .mle_snap_P_bound(par_use[Pblk], k, P_eps)
  par_use <- .mle_snap_var_bound(par_use, k, if (is.null(mdl_in$q)) 1L else as.integer(mdl_in$q),
                                 isTRUE(mdl_in$msvar), mdl_in$sigma_con)
  output <- tryCatch(ExpectationM_HMmdl(par_use, mdl_in, k), error=function(e) NULL)
  if (is.null(output)) return(NULL)
  output$iterations <- res$iter
  output$converged <- isTRUE(res$convergence %in% c(1, 2, 3, 4))
  output$convergence_code <- res$convergence
  output$St <- output$xi_t_T
  return(output)
}

#' @title Markov-switching autoregressive maximum likelihood estimation
#' 
#' @description This function computes estimate a Markov-switching autoregressive model using MLE.
#' 
#' @param theta_0 vector containing initial values to use in optimization
#' @param mdl_in List with model properties (can be obtained from estimating linear model i.e., using \code{\link{ARmdl}})
#' @param k integer determining the number of regimes
#' @param optim_options List containing 
#' \itemize{
#'  \item maxit: maximum number of iterations.
#'  \item thtol: convergence criterion.
#'}
#'
#' @return List with model attributes
#' 
#' @keywords internal
#' 
#' @export
MSARmdl_mle <- function(theta_0, mdl_in, k, optim_options){
  if (isTRUE(mdl_in$mle_variance_constraint >= 0) && is.null(mdl_in$sigma)) {
    stop("mdl_in$sigma (one-regime fit covariance) is required when mle_variance_constraint >= 0.")
  }
  # ----- Define function environment
  MSARmdl_mle_env         <- rlang::env()
  # set environment variables
  MSARmdl_mle_env$p       <- mdl_in$p
  MSARmdl_mle_env$k       <- k
  MSARmdl_mle_env$msmu    <- mdl_in$msmu
  MSARmdl_mle_env$msvar   <- mdl_in$msvar
  MSARmdl_mle_env$var_k1  <- mdl_in$sigma
  MSARmdl_mle_env$betaZ   <- mdl_in$betaZ
  MSARmdl_mle_env$mle_stationary_constraint <- mdl_in$mle_stationary_constraint
  MSARmdl_mle_env$mle_variance_constraint   <- mdl_in$mle_variance_constraint
  MSARmdl_mle_env$phi_margin                <- if (isTRUE(mdl_in$phi_margin > 0)) mdl_in$phi_margin else 0
  # ----------- MSARmdl_mle equality constraint functions
  loglik_const_eq_MSARmdl <- function(theta){
    # ----- Load equality constraint parameters
    k <- get("k", envir = MSARmdl_mle_env)
    # ----- constraint
    P <- matrix(theta[(length(theta)-k*k+1):(length(theta))],k,k)
    constraint <- colSums(P)-1
    return(constraint)
  }
  # ---------- MSARmdl_mle inequality constraint functions
  loglik_const_ineq_MSARmdl <- function(theta){
    # ----- Load inequality constraint parameters
    p       <- get("p", envir = MSARmdl_mle_env)
    k       <- get("k", envir = MSARmdl_mle_env)
    msmu    <- get("msmu", envir = MSARmdl_mle_env)
    msvar   <- get("msvar", envir = MSARmdl_mle_env)
    var_k1  <- get("var_k1", envir = MSARmdl_mle_env)
    betaZ   <- get("betaZ", envir = MSARmdl_mle_env)
    mle_stationary_constraint <- get("mle_stationary_constraint", envir = MSARmdl_mle_env)
    mle_variance_constraint   <- get("mle_variance_constraint", envir = MSARmdl_mle_env)
    phi_margin                <- get("phi_margin", envir = MSARmdl_mle_env)
    # ----- constraint
    # transition probabilities
    Pvec <- theta[(length(theta)-k*k+1):(length(theta))]
    ineq_constraint <- c(Pvec, 1-Pvec)
    # A stationarity margin implies the root constraint: it is enforced
    # whenever the margin is set, independently of mle_stationary_constraint,
    # so a fit cannot report a margin it did not impose.
    if (mle_stationary_constraint==TRUE || phi_margin > 0){
      # roots of characteristic function; with a stationarity margin set, the
      # minimum root modulus must reach 1/(1-delta) (equivalent to companion
      # spectral radius <= 1-delta; the characteristic roots are the
      # companion eigenvalues' reciprocals)
      n_p <- 2 + msmu*(k-1)
      poly_fun <- c(1,-theta[n_p:(n_p+p-1)])
      if (any(!is.finite(poly_fun))) return(rep(Inf, length(poly_fun) - 1))
      roots <- Mod(polyroot(poly_fun))
      root_floor <- if (phi_margin > 0) 1/(1 - phi_margin) else 1
      ineq_constraint = c((roots-root_floor), ineq_constraint)
    }
    if (mle_variance_constraint>=0){
      # variances: at least mle_variance_constraint times the one-regime
      # variance (and at most K times it when a ceiling K is set)
      vars_th <- theta[c(rep(0, 1+(k-1)*msmu+p+length(betaZ)), rep(1, 1 + (k-1)*msvar), rep(0, k*k))==1]
      vars <- vars_th - c(mle_variance_constraint*var_k1)
      ineq_constraint <- c(vars, ineq_constraint)
      # variance ceiling, when one is set
      if (is.finite(K_upp <- if (is.null(mdl_in$sigma_con)) Inf else mdl_in$sigma_con$K)){
        ineq_constraint <- c(c(K_upp*var_k1) - vars_th, ineq_constraint)
      }
    }
    return(-ineq_constraint)
  }
  
  loglike_wrapper <- function(theta) {
    k <- get("k", envir = MSARmdl_mle_env)
    mdl_in <- get("mdl_in", envir = MSARmdl_mle_env)
    if (length(mdl_in$betaZ)>0){
      logLike_MSARXmdl_min(theta, mdl_in, k) 
    }else{
      logLike_MSARmdl_min(theta, mdl_in, k)
    }
  }
  # Transition-probability bound (control transition_constraint): lower limits
  # on the transition entries, combined with any user-supplied box; with no
  # bound the user's limits are passed on unchanged. The starting values are
  # then moved into the box (nothing changes when there are no limits).
  P_eps <- if (isTRUE(mdl_in$P_bound > 0)) mdl_in$P_bound else 0
  bx <- .mle_P_bound_box(length(theta_0), optim_options$mle_theta_low, optim_options$mle_theta_upp, k, P_eps)
  theta_0 <- .mle_project_start(theta_0, bx$lo, bx$up, k)
  # slsqp minimizes minus the log-likelihood under the constraints above
  res <- nloptr::slsqp(x0 = theta_0,
                       fn = loglike_wrapper,
                       gr = NULL,
                       lower = bx$lo,
                       upper = bx$up,
                       hin = loglik_const_ineq_MSARmdl,
                       heq = loglik_const_eq_MSARmdl,
                       nl.info = FALSE,
                       control = list(maxeval = optim_options$maxit, xtol_rel = optim_options$thtol),
                       deprecatedBehavior = FALSE) 
  ok <- isTRUE(res$convergence > 0) && all(is.finite(res$par))
  if (!ok && all(is.finite(res$par))) {
    # slsqp reported failure but returned a finite iterate (e.g. NLOPT_ROUNDOFF_LIMITED):
    # keep it only if it improves on the starting value (objective is -logLike).
    v_res <- suppressWarnings(tryCatch(loglike_wrapper(res$par), error=function(e) Inf))
    v_0   <- suppressWarnings(tryCatch(loglike_wrapper(theta_0), error=function(e) Inf))
    feas  <- all(loglik_const_ineq_MSARmdl(res$par) <= 1e-8) &&
             all(abs(loglik_const_eq_MSARmdl(res$par)) <= 1e-6)
    if (is.finite(v_res) && v_res < v_0 && feas) ok <- TRUE
  }
  if (!ok) {
    warning("MSARmdl MLE optimization failed (convergence=", res$convergence, "). Using initial values.")
    par_use <- theta_0
  } else {
    par_use <- res$par
    if (!isTRUE(res$convergence > 0)) {
      warning("MSARmdl MLE optimization reported failure (convergence=", res$convergence,
              ") but its iterate improves on the starting value; keeping it.")
    }
  }
  # keep the transition block a valid column-stochastic matrix (slsqp honors its
  # constraints only to tolerance); conditional, so clean fits are untouched
  npar_use <- length(par_use); Pblk <- (npar_use - k*k + 1):npar_use
  Pm <- matrix(par_use[Pblk], k, k)
  if (any(Pm < 0) || any(Pm > 1) || any(abs(colSums(Pm) - 1) > 1e-8)) {
    Pm[Pm < 0] <- 0; Pm[Pm > 1] <- 1
    cs <- colSums(Pm); cs[cs <= 0] <- 1
    par_use[Pblk] <- as.numeric(sweep(Pm, 2, cs, "/"))
  }
  # with a transition bound, entries the optimizer left at the bound (to its
  # tolerance) are set exactly to it
  if (P_eps > 0) par_use[Pblk] <- .mle_snap_P_bound(par_use[Pblk], k, P_eps)
  par_use <- .mle_snap_var_bound(par_use, k, if (is.null(mdl_in$q)) 1L else as.integer(mdl_in$q),
                                 isTRUE(mdl_in$msvar), mdl_in$sigma_con)
  # With a stationarity margin, slsqp satisfies the root constraint only to
  # its tolerance, so a binding fit can sit a few 1e-9 outside the margin;
  # project the autoregressive block onto it (exact clip at p = 1, root
  # scaling otherwise) so the returned fit obeys the documented bound
  # literally. Conditional, so fits inside the margin are untouched.
  phi_margin_use <- get("phi_margin", envir = MSARmdl_mle_env)
  if (phi_margin_use > 0 && mdl_in$p > 0){
    n_p <- 2 + mdl_in$msmu*(k-1)
    phi_blk <- n_p:(n_p + mdl_in$p - 1)
    if (all(is.finite(par_use[phi_blk])) && .phi_companion_radius(par_use[phi_blk]) > 1 - phi_margin_use){
      par_use[phi_blk] <- as.numeric(phi_margin_project_cpp(par_use[phi_blk], phi_margin_use))
    }
  }
  if (length(mdl_in$betaZ)>0){
    output <- tryCatch(ExpectationM_MSARXmdl(par_use, mdl_in, k),
                       error=function(e) NULL)
  }else{
    output <- tryCatch(ExpectationM_MSARmdl(par_use, mdl_in, k),
                       error=function(e) NULL)
  }
  if (is.null(output)) return(NULL)
  output$iterations <- res$iter
  output$converged <- isTRUE(res$convergence %in% c(1, 2, 3, 4))
  output$convergence_code <- res$convergence
  output$St <- output$xi_t_T
  return(output)
}


#' @title Markov-switching vector autoregressive maximum likelihood estimation
#' 
#' @description This function computes estimate a Markov-switching vector autoregressive model using MLE.
#' 
#' @param theta_0 vector containing initial values to use in optimization
#' @param mdl_in List with model properties (can be obtained from estimating linear model i.e., using \code{\link{VARmdl}})
#' @param k integer determining the number of regimes
#' @param optim_options List containing 
#' \itemize{
#'  \item maxit: maximum number of iterations.
#'  \item thtol: convergence criterion.
#'}
#'
#' @return List with model attributes
#' 
#' @keywords internal
#' 
#' @export
MSVARmdl_mle <- function(theta_0, mdl_in, k, optim_options){
  if (isTRUE(mdl_in$mle_variance_constraint >= 0) && is.null(mdl_in$sigma)) {
    stop("mdl_in$sigma (one-regime fit covariance) is required when mle_variance_constraint >= 0.")
  }
  # ---------- Define function environment
  MSVARmdl_mle_env <- rlang::env()
  # set environment variables
  MSVARmdl_mle_env$mdl_in <- mdl_in
  MSVARmdl_mle_env$p <- mdl_in$p
  MSVARmdl_mle_env$k <- k
  MSVARmdl_mle_env$q <- mdl_in$q
  MSVARmdl_mle_env$msmu <- mdl_in$msmu
  MSVARmdl_mle_env$msvar <- mdl_in$msvar
  MSVARmdl_mle_env$betaZ   <- mdl_in$betaZ
  MSVARmdl_mle_env$mle_stationary_constraint <- mdl_in$mle_stationary_constraint
  MSVARmdl_mle_env$mle_variance_constraint <- mdl_in$mle_variance_constraint
  MSVARmdl_mle_env$var_k1 <- mdl_in$sigma
  # ---------- MSVARmdl_mle equality constraint functions
  loglik_const_eq_MSVARmdl <- function(theta){
    # ----- Load equality constraint parameters
    k <- get("k", envir = MSVARmdl_mle_env)
    # ----- constraint
    P <- matrix(theta[(length(theta)-k*k+1):(length(theta))],k,k)
    constraint <- colSums(P)-1
    return(constraint)
  }
  # ---------- MSVARmdl_mle inequality constraint functions
  loglik_const_ineq_MSVARmdl <- function(theta){
    # ----- Load inequality constraint parameters
    p <- get("p", envir = MSVARmdl_mle_env)
    k <- get("k", envir = MSVARmdl_mle_env)
    q <- get("q", envir = MSVARmdl_mle_env)
    msmu <- get("msmu", envir = MSVARmdl_mle_env)
    msvar <- get("msvar", envir = MSVARmdl_mle_env)
    betaZ   <- get("betaZ", envir = MSVARmdl_mle_env)
    mle_stationary_constraint <- get("mle_stationary_constraint", envir = MSVARmdl_mle_env)
    mle_variance_constraint <- get("mle_variance_constraint", envir = MSVARmdl_mle_env)
    var_k1 <- get("var_k1", envir = MSVARmdl_mle_env)
    Nsig <- (q*(q+1))/2
    phi_len <- q*p*q
    # ----- constraint 
    Pvec = theta[(length(theta)-k*k+1):(length(theta))]
    ineq_constraint = c(Pvec, 1-Pvec)
    if (mle_stationary_constraint==TRUE){
      # eigenvalues of the companion matrix: stationarity requires all of
      # them to have modulus at most 1.
      phi <- t(matrix(theta[c(rep(0, q + q*(k-1)*msmu), rep(1, phi_len), rep(0, length(theta) - (q + q*(k-1)*msmu)-phi_len))==1], q*p, q))
      Fmat <- companionMat(phi,p,q)
      eig_mod <- Mod(eigen(Fmat)[[1]])
      # a finite value keeps slsqp's numerical derivatives defined
      eig_mod[!is.finite(eig_mod)] <- 1e6
      ineq_constraint = c(1-eig_mod, ineq_constraint)
    }
    if (mle_variance_constraint>=0){
      # eigen values of covariance matrices
      eigen_vals <- c()
      sig <- theta[c(rep(0, q + q*(k-1)*msmu + phi_len + length(betaZ)), rep(1, Nsig + Nsig*(k-1)*msvar), rep(0, k*k))==1]
      mats <- if (msvar==TRUE){
        lapply(1:k, function(xk) covar_unvech(sig[(Nsig*(xk-1)+1):(Nsig*(xk-1)+Nsig)], q))
      }else{
        list(covar_unvech(sig, q))
      }
      # variance constraint of the sample (floor, and ceiling when one is set);
      # var_k1 is the covariance of the one-regime fit
      ineq_constraint = c(.mle_var_ineq(mats, var_k1, mle_variance_constraint, mdl_in$sigma_con, q), ineq_constraint)
    }
    return(-ineq_constraint)
  }
  # Wrapper for log-likelihood with additional arguments
  loglike_wrapper <- function(theta) {
    k <- get("k", envir = MSVARmdl_mle_env)
    mdl_in <- get("mdl_in", envir = MSVARmdl_mle_env)
    if (length(mdl_in$betaZ)>0){
      logLike_MSVARXmdl_min(theta, mdl_in, k) 
    }else{
      logLike_MSVARmdl_min(theta, mdl_in, k)
    }
  }
  # Transition-probability bound (control transition_constraint): lower limits
  # on the transition entries, combined with any user-supplied box; with no
  # bound the user's limits are passed on unchanged. The starting values are
  # then moved into the box (nothing changes when there are no limits).
  P_eps <- if (isTRUE(mdl_in$P_bound > 0)) mdl_in$P_bound else 0
  bx <- .mle_P_bound_box(length(theta_0), optim_options$mle_theta_low, optim_options$mle_theta_upp, k, P_eps)
  theta_0 <- .mle_project_start(theta_0, bx$lo, bx$up, k)
  # slsqp minimizes minus the log-likelihood under the constraints above
  res <- nloptr::slsqp(x0 = theta_0,
                       fn = loglike_wrapper,
                       gr = NULL,
                       lower = bx$lo,
                       upper = bx$up,
                       hin = loglik_const_ineq_MSVARmdl,
                       heq = loglik_const_eq_MSVARmdl,
                       nl.info = FALSE,
                       control = list(maxeval = optim_options$maxit, xtol_rel = optim_options$thtol),
                       deprecatedBehavior = FALSE) 
  ok <- isTRUE(res$convergence > 0) && all(is.finite(res$par))
  if (!ok && all(is.finite(res$par))) {
    # slsqp reported failure but returned a finite iterate (e.g. NLOPT_ROUNDOFF_LIMITED):
    # keep it only if it improves on the starting value (objective is -logLike).
    v_res <- suppressWarnings(tryCatch(loglike_wrapper(res$par), error=function(e) Inf))
    v_0   <- suppressWarnings(tryCatch(loglike_wrapper(theta_0), error=function(e) Inf))
    feas  <- all(loglik_const_ineq_MSVARmdl(res$par) <= 1e-8) &&
             all(abs(loglik_const_eq_MSVARmdl(res$par)) <= 1e-6)
    if (is.finite(v_res) && v_res < v_0 && feas) ok <- TRUE
  }
  if (!ok) {
    warning("MSVARmdl MLE optimization failed (convergence=", res$convergence, "). Using initial values.")
    par_use <- theta_0
  } else {
    par_use <- res$par
    if (!isTRUE(res$convergence > 0)) {
      warning("MSVARmdl MLE optimization reported failure (convergence=", res$convergence,
              ") but its iterate improves on the starting value; keeping it.")
    }
  }
  # keep the transition block a valid column-stochastic matrix (slsqp honors its
  # constraints only to tolerance); conditional, so clean fits are untouched
  npar_use <- length(par_use); Pblk <- (npar_use - k*k + 1):npar_use
  Pm <- matrix(par_use[Pblk], k, k)
  if (any(Pm < 0) || any(Pm > 1) || any(abs(colSums(Pm) - 1) > 1e-8)) {
    Pm[Pm < 0] <- 0; Pm[Pm > 1] <- 1
    cs <- colSums(Pm); cs[cs <= 0] <- 1
    par_use[Pblk] <- as.numeric(sweep(Pm, 2, cs, "/"))
  }
  # with a transition bound, entries the optimizer left at the bound (to its
  # tolerance) are set exactly to it
  if (P_eps > 0) par_use[Pblk] <- .mle_snap_P_bound(par_use[Pblk], k, P_eps)
  par_use <- .mle_snap_var_bound(par_use, k, if (is.null(mdl_in$q)) 1L else as.integer(mdl_in$q),
                                 isTRUE(mdl_in$msvar), mdl_in$sigma_con)
  if (length(mdl_in$betaZ)>0){
    output <- tryCatch(ExpectationM_MSVARXmdl(par_use, mdl_in, k), error=function(e) NULL)
  }else{
    output <- tryCatch(ExpectationM_MSVARmdl(par_use, mdl_in, k), error=function(e) NULL)
  }
  if (is.null(output)) return(NULL)
  output$iterations <- res$iter
  output$converged <- isTRUE(res$convergence %in% c(1, 2, 3, 4))
  output$convergence_code <- res$convergence
  output$St <- output$xi_t_T
  return(output)
}



# ============================================================================== #
# Warm-start embeddings for Monte Carlo LR tests (regime-duplication)
# ============================================================================== #

# Enumerate all ways to distribute `extra` clones among k0 regimes
# (weak compositions of `extra` into k0 non-negative parts).
.ws_compositions <- function(k0, extra){
  if (k0 == 1) return(list(extra))
  out <- list()
  for (e1 in 0:extra){
    for (rest in .ws_compositions(k0 - 1, extra - e1)){
      out[[length(out) + 1]] <- c(e1, rest)
    }
  }
  return(out)
}

# Half-vectorization in the order of the C++ covar_vech(): the upper triangle
# read row by row, which for a symmetric M is the lower triangle read column
# by column.
.ws_vech <- function(M){
  M <- as.matrix(M)
  return(M[lower.tri(M, diag = TRUE)])
}

# Extract regime-level parameters from a fitted model object (any estimMdl class)
# in normalized shapes: mu0 (k0 x q), sig0 (list of k0 q x q), phi0, betaZ0, P0.
.ws_extract <- function(mdl_h0){
  k0 <- mdl_h0$k
  if (is.null(k0)) k0 <- 1
  q  <- mdl_h0$q
  p  <- mdl_h0$p
  if (is.null(p)) p <- 0
  exog <- !is.null(mdl_h0$betaZ)
  # ----- means (k0 x q). A Markov switching fit has one row per regime
  # (repeated when the mean does not switch); the mean of a linear model is a
  # vector of length q and is reshaped to one row.
  mu_m <- as.matrix(mdl_h0$mu)
  if (nrow(mu_m) != k0) mu_m <- matrix(as.numeric(mu_m), k0, q, byrow = TRUE)
  # ----- covariances (list of k0 q x q; variances for q = 1)
  sig_raw <- mdl_h0$sigma
  if (is.list(sig_raw)){
    sig0 <- lapply(sig_raw, as.matrix)
  }else{
    sig_m <- as.matrix(sig_raw)
    if (q == 1){
      sig0 <- lapply(seq_len(k0), function(j) matrix(sig_m[min(j, nrow(sig_m)), 1], 1, 1))
    }else{
      sig0 <- replicate(k0, sig_m, simplify = FALSE)
    }
  }
  # ----- autoregressive coefficients
  phi0 <- NULL
  if (p > 0){
    phi0 <- if (q == 1) as.numeric(mdl_h0$phi) else as.matrix(mdl_h0$phi)
  }
  # ----- exogenous regressor coefficients (qz x q)
  betaZ0 <- if (exog) as.matrix(mdl_h0$betaZ) else NULL
  # ----- transition matrix
  P0 <- if (k0 > 1) as.matrix(mdl_h0$P) else NULL
  return(list(k0 = k0, q = q, p = p, exog = exog, mu0 = mu_m, sig0 = sig0,
              phi0 = phi0, betaZ0 = betaZ0, P0 = P0))
}

# Build one embedded (and optionally perturbed) k1-regime theta vector from a
# fitted k0-regime model, for the clone-count composition `extras` (length k0,
# extras[j] = number of extra clones of regime j; sum(extras) = k1 - k0).
.ws_build_theta <- function(src, k1, msmu, msvar, c_pert, extras){
  k0 <- src$k0; q <- src$q; p <- src$p
  nj <- 1 + extras
  # ----- per-regime split weights (equal; asymmetric if nothing else can
  # break the clone symmetry because neither mean nor variance switches)
  wts <- lapply(seq_len(k0), function(j){
    n <- nj[j]
    if (!msmu && !msvar && n > 1) return((n:1) / sum(n:1))
    return(rep(1 / n, n))
  })
  # ----- clone-level mean and covariance with antisymmetric perturbation
  mu_new  <- matrix(0, k1, q)
  sig_new <- vector("list", k1)
  r <- 0
  for (j in seq_len(k0)){
    n  <- nj[j]
    sdj <- sqrt(pmax(diag(src$sig0[[j]]), 0))
    for (a in seq_len(n)){
      r <- r + 1
      s <- if (n == 1) 0 else c_pert * (2 * a - n - 1) / (n - 1)
      mu_new[r, ]   <- src$mu0[j, ] + if (msmu) s * sdj else 0
      sig_new[[r]]  <- src$sig0[[j]] * (if (msvar) (1 + c_pert)^(if (n == 1) 0 else (2 * a - n - 1) / (n - 1)) else 1)
    }
  }
  # ----- transition matrix embedding
  if (k0 == 1){
    # identical clone emissions make the likelihood invariant to P; use a
    # persistent chain as the EM starting point
    P_new <- matrix(0.2 / max(1, k1 - 1), k1, k1)
    diag(P_new) <- 0.8
  }else{
    # exact expansion: P1[(i,a),(c,b)] = w_{i,a} * P0[i,c], where (i,a) is copy
    # a of regime i. Summing over the copies gives back P0, so the regime
    # process of the k0-regime fit is reproduced exactly (lumpability).
    Rm <- matrix(0, k1, k0)
    Cm <- matrix(0, k0, k1)
    r <- 0
    for (j in seq_len(k0)){
      for (a in seq_len(nj[j])){
        r <- r + 1
        Rm[r, j] <- wts[[j]][a]
        Cm[j, r] <- 1
      }
    }
    P_new <- Rm %*% src$P0 %*% Cm
  }
  # ----- assemble theta in the target class layout:
  # c(mu, phi, betaZ, sigma, vec(P)) with empty blocks dropped
  mu_block <- if (msmu){
    if (q == 1) mu_new[, 1] else as.vector(t(mu_new))
  }else{
    as.numeric(src$mu0[1, ])
  }
  phi_block <- if (p > 0){
    if (q == 1) src$phi0 else as.vector(t(src$phi0))
  }else{
    numeric(0)
  }
  x_block <- if (src$exog) as.vector(src$betaZ0) else numeric(0)
  sig_block <- if (q == 1){
    if (msvar) vapply(sig_new, function(m) m[1, 1], 0.0) else src$sig0[[1]][1, 1]
  }else{
    if (msvar) unlist(lapply(sig_new, .ws_vech)) else .ws_vech(src$sig0[[1]])
  }
  return(c(mu_block, phi_block, x_block, sig_block, as.vector(P_new)))
}

# Unperturbed embedding: a k1-regime theta whose likelihood equals that of the
# k0-regime fit, with all extra copies of regime 'split_regime'. Used by the
# tests of the package. When the constraints of the alternative admit this
# point, a fully maximized alternative has a likelihood at least that of the
# null fit, which is why the tests floor the statistic at 0.
.embed_theta <- function(mdl_h0, k1, msmu = NULL, msvar = NULL, split_regime = 1){
  src <- .ws_extract(mdl_h0)
  if (is.null(msmu))  msmu  <- if (!is.null(mdl_h0$msmu))  mdl_h0$msmu  else TRUE
  if (is.null(msvar)) msvar <- if (!is.null(mdl_h0$msvar)) mdl_h0$msvar else TRUE
  extras <- rep(0, src$k0)
  extras[split_regime] <- k1 - src$k0
  return(.ws_build_theta(src, k1, msmu, msvar, c_pert = 0, extras = extras))
}

#' @title Warm-start values for the alternative model of a Monte Carlo LR test
#'
#' @description Builds deterministic starting values for the \code{k1}-regime
#' (alternative) model by embedding a fitted \code{k0}-regime (null) model into
#' the larger parameter space. Each embedding duplicates one or more regimes of
#' the null fit (with the transition-matrix column split so that the likelihood
#' at the exact embedding equals the null model's log-likelihood) and then
#' applies a small deterministic antisymmetric perturbation to the duplicated
#' regimes (means shifted by \code{+/- c_pert} regime standard deviations when
#' the mean switches; variances scaled by \code{(1 + c_pert)^{+/-1}} when the
#' variance switches) so that the EM algorithm can leave the symmetric fixed
#' point. One starting vector is returned per way of distributing the
#' \code{k1 - k0} extra regimes among the \code{k0} regimes of the null fit.
#' These starts are used in addition to the random starting values when
#' \code{init_method = "warmstart"} in \code{\link{LMCLRTest}} and
#' \code{\link{MMCLRTest}}.
#'
#' @param mdl_h0 Fitted model under the null hypothesis (any model object
#' returned by \code{\link{estimMdl}}; a one-regime linear model or a Markov
#' switching model with \code{k0 > 1} regimes).
#' @param k1 integer specifying the number of regimes of the alternative model
#' (must exceed the number of regimes of \code{mdl_h0}).
#' @param msmu Boolean indicating whether the mean switches in the alternative
#' model. Default is \code{NULL}, in which case it is taken from \code{mdl_h0}
#' when available and \code{TRUE} otherwise.
#' @param msvar Boolean indicating whether the variance switches in the
#' alternative model. Default is \code{NULL} (as for \code{msmu}).
#' @param c_pert Double determining the size of the antisymmetric perturbation
#' in regime standard-deviation units. Default is \code{0.5}.
#'
#' @return List of numeric vectors, each a valid starting value for the
#' \code{k1}-regime model (in the parameter ordering used by the corresponding
#' model constructor). Starting vectors containing non-finite values are
#' dropped; the list may be empty if the null fit is degenerate.
#'
#' @references Kasahara, H. & Shimotsu, K. 2018. "Testing the number of regimes in Markov regime switching models." arXiv:1801.06862.
#' @references Dufour, J.-M. 2006. "Monte Carlo tests with nuisance parameters: A general approach to finite-sample inference and nonstandard asymptotics." \emph{Journal of Econometrics}, 133(2), 443-477.
#' @references Rodriguez-Rondon, G. & Dufour, J.-M. 2026. "Monte Carlo Likelihood-Ratio Tests for Markov Switching Models." Bank of Canada Staff Working Paper 2026-23.
#'
#' @export
warmstart_theta <- function(mdl_h0, k1, msmu = NULL, msvar = NULL, c_pert = 0.5){
  src <- .ws_extract(mdl_h0)
  if (k1 <= src$k0) stop("'k1' must exceed the number of regimes of 'mdl_h0'.")
  if (is.null(msmu))  msmu  <- if (!is.null(mdl_h0$msmu))  mdl_h0$msmu  else TRUE
  if (is.null(msvar)) msvar <- if (!is.null(mdl_h0$msvar)) mdl_h0$msvar else TRUE
  comps <- .ws_compositions(src$k0, k1 - src$k0)
  out <- lapply(comps, function(extras) .ws_build_theta(src, k1, msmu, msvar, c_pert, extras))
  out <- out[vapply(out, function(th) all(is.finite(th)), TRUE)]
  return(out)
}


# ============================================================================== #
# Empty regimes and the variance constraint (floor and optional ceiling)
# ============================================================================== #

# Per-regime indicator of an empty regime: the smoothed probabilities of the
# regime sum to less than 1e-6 n over the n observations, the weight below which
# the EM algorithm no longer updates that regime's variance and transition
# column (and, in a hidden Markov model, its mean); they keep their last
# values. The fit then has fewer regimes in use than it reports.
.regime_empty <- function(St){
  if (is.null(St)) return(NULL)
  St <- as.matrix(St)
  as.vector(colSums(St) < 1e-6 * nrow(St))
}

# ---------------------------------------------------------------------------- #
# Variance constraint (floor and optional ceiling on the regime variances)
# ---------------------------------------------------------------------------- #
# Names. The floor constant is set by the model control 'variance_constraint'
# for both estimation methods; 'em_variance_constraint' and
# 'mle_variance_constraint' are its earlier names, one per method, and remain
# accepted. 'stated' are the names the caller supplied. The floor is the value
# of the new name when it is supplied (it may not disagree with the earlier
# name of the method in use), otherwise the value of the earlier name of the
# method in use. The resolved value is stored under all three names, so a model
# refitted from its stored control, with either method, uses the same floor. A
# negative value of an earlier name (no floor under EM; no restriction at all
# under MLE) is honoured under that name only.
# The floor may not exceed 1 and the ceiling ('variance_constraint_upp') may not
# be below 1: either would exclude the one-regime model (whose variance is 1
# times the reference), and the hypotheses of a test of the number of regimes
# would no longer be nested.
.resolve_variance_constraint <- function(con, stated, fn_name){
  num1 <- function(v) is.numeric(v) && length(v) == 1L && is.finite(v)
  old <- if (identical(con[["method"]], "MLE")) "mle_variance_constraint" else "em_variance_constraint"
  for (nm in c("em_variance_constraint", "mle_variance_constraint")){
    if (nm %in% stated && !num1(con[[nm]])){
      stop(fn_name, ": '", nm, "' must be a single number.", call. = FALSE)
    }
  }
  has_new <- "variance_constraint" %in% stated && !is.null(con[["variance_constraint"]])
  used <- if (has_new) "variance_constraint" else old
  if (has_new){
    v <- con[["variance_constraint"]]
    if (!num1(v) || v < 0){
      stop(fn_name, ": 'variance_constraint' must be a single non-negative number (0 for no floor).", call. = FALSE)
    }
    if (old %in% stated && !isTRUE(all.equal(as.numeric(con[[old]]), as.numeric(v)))){
      stop(fn_name, ": 'variance_constraint' (", format(v), ") and '", old, "' (", format(con[[old]]),
           ") are two names for the same floor and were given different values; supply one of them ",
           "(the control stored in a fitted model holds every name: when reusing it, change all of them or remove the others).",
           call. = FALSE)
    }
  }else{
    v <- con[[old]]
  }
  if (num1(v) && v >= 0){
    # one floor for both methods, stored under every name, so the stored
    # control can be reused with either method
    con[["variance_constraint"]]     <- v
    con[["em_variance_constraint"]]  <- v
    con[["mle_variance_constraint"]] <- v
  }else{
    con["variance_constraint"] <- list(NULL)
  }
  cval <- con[["variance_constraint"]]
  if (!is.null(cval) && cval > 1){
    stop(fn_name, ": the variance floor ('", used, "' = ", format(cval), ") must be at most 1 ",
         "(it is normally far below 1; the default is 0.01). The floor is a multiple of the variance of the ",
         "one-regime model, and a value above 1 would exclude that model.", call. = FALSE)
  }
  rule <- con[["variance_constraint_rule"]]
  if (!(is.character(rule) && length(rule) == 1L && rule %in% c("relative", "trace"))){
    stop(fn_name, ": 'variance_constraint_rule' must be \"relative\" or \"trace\".", call. = FALSE)
  }
  K <- con[["variance_constraint_upp"]]
  if (!is.null(K)){
    if (!(is.numeric(K) && length(K) == 1L && !is.na(K) && K > 0)){
      stop(fn_name, ": 'variance_constraint_upp' must be a single positive number, or NULL for no ceiling.", call. = FALSE)
    }
    if (is.infinite(K)){
      con["variance_constraint_upp"] <- list(NULL)
    }else{
      if (K < 1){
        stop(fn_name, ": the variance ceiling ('variance_constraint_upp' = ", format(K), ") must be at least 1. ",
             "The ceiling is a multiple of the variance of the one-regime model, and a value below 1 would ",
             "exclude that model.", call. = FALSE)
      }
      if (!is.null(cval) && K <= cval){
        stop(fn_name, ": 'variance_constraint_upp' (", format(K), ") must be larger than the variance floor (",
             format(cval), ").", call. = FALSE)
      }
      if (is.null(cval)){
        stop(fn_name, ": a variance ceiling ('variance_constraint_upp') cannot be combined with a negative '",
             old, "', which removes every restriction on the variances; set 'variance_constraint' (0 for no floor).",
             call. = FALSE)
      }
    }
  }
  con
}

# The variance constraint of one sample, built from the covariance matrix of
# its one-regime fit ('sigma_lin') and the resolved control. With c the floor
# constant of the estimation method in use and K the ceiling constant (Inf when
# there is none):
#   one series           : c s2_lin <= sigma2_j <= K s2_lin;
#   rule "relative" (q>1): c Sigma_lin <= Sigma_j <= K Sigma_lin in the positive
#                          semidefinite order; with Sigma_lin = L L' (Cholesky)
#                          this bounds the eigenvalues of L^{-1} Sigma_j L^{-T}
#                          by c and K. The set is the same in any units of the
#                          series.
#   rule "trace" (q>1)   : smallest eigenvalue of Sigma_j >= c tr(Sigma_lin)/q
#                          (no ceiling is available with this rule).
# Returned: 'lo' and 'hi', the bounds in the coordinates in which eigenvalues
# are compared (those of Sigma_j itself, or of the matrix scaled by L when
# 'rel' is TRUE), 'L', and the constants. lo = 0 means no floor.
.sigma_constraint <- function(sigma_lin, con, fn_name){
  S <- as.matrix(sigma_lin)
  q <- ncol(S)
  if (any(!is.finite(S))){
    stop(fn_name, ": the covariance matrix of the one-regime fit has missing or non-finite entries; ",
         "check the data for missing or non-finite values.", call. = FALSE)
  }
  mle <- identical(con[["method"]], "MLE")
  c0 <- if (mle) con[["mle_variance_constraint"]] else con[["em_variance_constraint"]]
  if (!(is.numeric(c0) && length(c0) == 1L && is.finite(c0))) c0 <- 0
  K <- con[["variance_constraint_upp"]]
  if (is.null(K)) K <- Inf
  rule <- if (q == 1L) "scalar" else con[["variance_constraint_rule"]]
  if (identical(rule, "trace") && is.finite(K)){
    stop(fn_name, ": a variance ceiling ('variance_constraint_upp') is not available with ",
         "variance_constraint_rule = \"trace\"; use the default rule \"relative\".", call. = FALSE)
  }
  L <- NULL
  if (identical(rule, "relative")){
    if (c0 > 0 || is.finite(K) || (mle && c0 >= 0)){
      L <- tryCatch(t(chol((S + t(S)) / 2)), error = function(e) NULL)
      # numerically singular as well (judged on the correlation matrix, so the
      # check does not depend on the units of the series)
      if (!is.null(L) && all(is.finite(L))){
        rc <- tryCatch(rcond(stats::cov2cor((S + t(S)) / 2)), error = function(e) 0)
        if (!is.finite(rc) || rc < 1e-12) L <- NULL
      }
      if (is.null(L) || any(!is.finite(L))){
        stop(fn_name, ": the covariance matrix of the one-regime fit is singular (two or more series are ",
             "collinear, or nearly so). The variance constraint is defined relative to that matrix and ",
             "cannot be formed; remove the redundant series.", call. = FALSE)
      }
    }
    lo <- max(c0, 0)
    hi <- K
  }else{
    ref <- mean(diag(S))
    lo <- if (c0 > 0) c0 * ref else 0
    hi <- if (is.finite(K)) K * ref else Inf
  }
  list(rule = rule, c = c0, K = K, lo = lo, hi = hi, rel = !is.null(L), L = L, sigma_lin = S, q = q)
}

# The one-regime fit a Markov switching constructor starts from. With several
# series, a failure of that fit almost always means that the series are
# collinear; the error says so.
.fit_one_regime <- function(expr, fn_name, q){
  tryCatch(expr, error = function(e){
    if (isTRUE(q > 1)){
      stop(fn_name, ": the one-regime model could not be fitted. With several series this usually means ",
           "that two or more of them are collinear (their covariance matrix is singular); remove the ",
           "redundant series.", call. = FALSE)
    }
    stop(fn_name, ": the one-regime model could not be fitted (", conditionMessage(e), ").", call. = FALSE)
  })
}

# Eigenvalues of L^{-1} S L^{-T} (triangular solves; L lower triangular).
.sigma_whiten_eig <- function(S, L){
  S <- as.matrix(S)
  W <- forwardsolve(L, t(forwardsolve(L, (S + t(S)) / 2)))
  eigen((W + t(W)) / 2, symmetric = TRUE, only.values = TRUE)$values
}

# The floor and the ceiling as the user reads them: a number for one series (or
# the "trace" rule), the matrix c Sigma_lin or K Sigma_lin under "relative";
# 0 when there is no floor and Inf when there is no ceiling.
.sigma_bound_value <- function(sc, which = c("floor", "ceiling")){
  which <- match.arg(which)
  if (which == "floor"){
    if (!isTRUE(sc$lo > 0)) return(0)
    if (isTRUE(sc$rel)) sc$lo * sc$sigma_lin else sc$lo
  }else{
    if (!is.finite(sc$hi)) return(Inf)
    if (isTRUE(sc$rel)) sc$hi * sc$sigma_lin else sc$hi
  }
}

# Per-regime indicator of a fitted variance (covariance matrix) at the floor or
# at the ceiling, within relative tolerance 1e-6 of the bound.
.sigma_bound_binding <- function(sigma, sc, which = c("floor", "ceiling")){
  which <- match.arg(which)
  k <- if (is.list(sigma)) length(sigma) else nrow(as.matrix(sigma))
  if (is.null(sc)) return(rep(FALSE, k))
  if (which == "floor" && !isTRUE(sc$lo > 0)) return(rep(FALSE, k))
  if (which == "ceiling" && !is.finite(sc$hi)) return(rep(FALSE, k))
  at <- function(ev) if (which == "floor") min(ev) <= sc$lo * (1 + 1e-6) else max(ev) >= sc$hi * (1 - 1e-6)
  if (is.list(sigma)){
    vapply(sigma, function(S){
      at(if (isTRUE(sc$rel)) .sigma_whiten_eig(S, sc$L)
         else eigen(as.matrix(S), symmetric = TRUE, only.values = TRUE)$values)
    }, TRUE)
  }else{
    vapply(as.numeric(as.matrix(sigma)[, 1]), at, TRUE)
  }
}

# Inequality constraints of the variance constraint for the likelihood
# optimizer (values that must be non-negative). 'mats' are the regime covariance
# matrices at the candidate, 'cval' the floor constant, 'var_k1' the covariance
# of the one-regime fit and 'sc' the constraint of the sample (.sigma_constraint).
.mle_var_ineq <- function(mats, var_k1, cval, sc, q){
  if (isTRUE(sc$rel)){
    out <- c()
    for (S in mats){
      ev <- .sigma_whiten_eig(S, sc$L)
      out <- c(out, ev - cval, if (is.finite(sc$K)) sc$K - ev)
    }
    return(out)
  }
  ev <- c()
  for (S in mats) ev <- c(ev, eigen(S)[[1]])
  ref <- sum(diag(as.matrix(var_k1)))/q
  c(ev - cval * ref, if (!is.null(sc) && is.finite(sc$K)) sc$K * ref - ev)
}

# ---------------------------------------------------------------------------- #
# Checks of model settings and starting values
# ---------------------------------------------------------------------------- #
# Length of theta implied by a model's dimensions and switching flags. One
# expression covers all five Markov switching classes because they store theta
# in the same order: means, autoregressive coefficients, regressor
# coefficients, variances, vec(P). A univariate model has q = 1, a model
# without exogenous regressors has qz = 0, and a model without lags has p = 0.
.theta_len_ms <- function(k, q, p, qz, msmu, msvar){
  msmu  <- isTRUE(as.logical(msmu))
  msvar <- isTRUE(as.logical(msvar))
  Nsig  <- q * (q + 1) / 2
  return(q * (1 + msmu * (k - 1)) + qz * q + q * q * p +
         Nsig * (1 + msvar * (k - 1)) + k * k)
}

# A supplied starting vector must describe the model that was asked for. Without
# this a mismatch either dies inside the estimator with a dimension message that
# names no parameter, or, for the classes that read the transition block from the
# end of the vector, is silently misread as a different parameterization.
.validate_init_theta <- function(init_theta, k, q, p, qz, msmu, msvar){
  n_exp <- .theta_len_ms(k, q, p, qz, msmu, msvar)
  if (length(as.numeric(init_theta)) != n_exp){
    stop(sprintf(paste0("init_theta has %d entries but this model has %d parameters ",
                        "(k = %d, q = %d, p = %d, msmu = %s, msvar = %s). The order is ",
                        "mu, then the autoregressive terms, then any exogenous ",
                        "coefficients, then the variances, then vec(P)."),
                 length(as.numeric(init_theta)), n_exp, k, q, p,
                 isTRUE(as.logical(msmu)), isTRUE(as.logical(msvar))))
  }
  .validate_init_P(init_theta, k)
  invisible(TRUE)
}

# A model with k > 1 regimes must have a switching mean or a switching variance;
# otherwise no parameter depends on the regime.
.validate_switching <- function(k, msmu, msvar){
  if ((k > 1) && !isTRUE(as.logical(msmu)) && !isTRUE(as.logical(msvar))){
    stop("a ", k, "-regime model needs at least one regime-dependent parameter: ",
         "set 'msmu' or 'msvar' to TRUE, or estimate a one-regime model.",
         call. = FALSE)
  }
  invisible(TRUE)
}

# Checks the transition-matrix block of a user-supplied init_theta: the last
# k*k entries are vec(P), column by column. Entries must lie in [0, 1] and each
# column must sum to 1 within 1e-8. Raises an informative error otherwise.
.validate_init_P <- function(init_theta, k){
  th <- as.numeric(init_theta)
  if (length(th) < k*k){
    stop("init_theta is too short to contain the k x k transition matrix (its last k*k entries must be vec(P)).")
  }
  P <- matrix(th[(length(th)-k*k+1):length(th)], k, k)
  if (any(!is.finite(P)) || any(P < 0) || any(P > 1)){
    stop("init_theta transition probabilities (the last k*k entries, vec(P), column-major) must be finite and in [0,1].")
  }
  if (any(abs(colSums(P) - 1) > 1e-8)){
    stop("init_theta transition matrix columns must each sum to 1 (column-stochastic; the last k*k entries are vec(P), column-major).")
  }
  invisible(TRUE)
}

# Regime means as a (k x q) matrix with regimes in rows, read from the leading
# block of theta. When the mean does not switch, theta holds it once and the
# single row is repeated across regimes.
.theta_mu_kq <- function(theta, k, q, msmu){
  # The estimation code reads this flag as a C++ bool, so a numeric 1 means a
  # switching mean there; convert the same way rather than testing for TRUE.
  msmu   <- isTRUE(as.logical(msmu))
  mu_len <- q * (1 + msmu * (k - 1))
  mu_blk <- as.numeric(theta)[seq_len(mu_len)]
  if (msmu) t(matrix(mu_blk, q, k)) else matrix(mu_blk, k, q, byrow = TRUE)
}

# The alternative inherits a switching restriction stated for the null unless the
# flag is stated for the alternative too, so the test varies the regime count alone
# rather than the regime count and the switching structure together. Names are
# matched exactly: `$` partial matching would let a mistyped control name pass as
# the flag. A linear null carries no flags, so nothing is inherited there.
.inherit_ms_flags <- function(mdl_h1_control, mdl_h0){
  for (flag in c("msmu", "msvar")){
    if (flag %in% names(mdl_h1_control)) next
    # The estimation code reads this flag as a C++ bool, so a numeric 0 is a
    # restriction there; convert the same way rather than testing for FALSE.
    h0_flag <- suppressWarnings(as.logical(mdl_h0[[flag]]))
    if ((length(h0_flag) != 1L) || !isFALSE(h0_flag)) next
    mdl_h1_control[[flag]] <- FALSE
    warning(sprintf(paste0("'%s = FALSE' was specified for the null and has been ",
                           "applied to the alternative; set '%s' in 'mdl_h1_control' ",
                           "to fit the alternative differently."), flag, flag),
            call. = FALSE)
  }
  return(mdl_h1_control)
}

# Estimation-method control of the Markov-switching constructors: exactly "EM"
# or "MLE". Anything else (a misspelling, a lowercase variant, NULL) errors here
# by name instead of falling through the method dispatch to an undefined fit.
.validate_method <- function(method, fn_name){
  # A factor or a one-element list holding "EM" or "MLE" is accepted; the
  # character string is what is returned and stored.
  m <- if (is.null(method)) NULL else as.character(unlist(method))
  if (is.null(m) || length(m) != 1L || !(m %in% c("EM", "MLE"))){
    stop(fn_name, ": 'method' must be \"EM\" or \"MLE\" (received ",
         if (is.null(m) || length(m) == 0L) "NULL" else paste0("\"", paste(m, collapse = "\", \""), "\""), ").")
  }
  m
}

# A setting that counts something (starting values, attempts per starting
# value): one finite whole number of at least 1. Anything else (NULL, Inf, NA,
# 2.5, text, TRUE, several values) is an error naming the setting, raised before
# any estimation; such values otherwise fail inside the starting-value loop
# with an error that names no setting, or are silently read as another number.
.validate_count <- function(x, nm, fn_name){
  ok <- is.numeric(x) && (length(x) == 1L) && is.finite(x) && (x >= 1) && (x == round(x))
  if (!ok) stop(fn_name, ": '", nm, "' must be a single whole number >= 1.", call. = FALSE)
  invisible(NULL)
}

# When the null control carries a stationarity margin and the alternative
# control is silent about it, the alternative inherits the same margin: the
# statistic is a constrained-likelihood ratio only if both fits obey the same
# constraint. An explicit value in mdl_h1_control is left alone (a mismatch is
# warned about by the caller after the fits).
.inherit_stationarity_margin <- function(mdl_h1_control, mdl_h0_control, fn_name = "LMCLRTest", p = 1){
  if ("stationarity_constraint" %in% names(mdl_h1_control)) return(mdl_h1_control)
  if (!isTRUE(p > 0)) return(mdl_h1_control)   # no autoregressive block: the name is inert
  d0 <- .validate_stationarity_constraint(mdl_h0_control[["stationarity_constraint"]], fn_name)
  if (d0 <= 0) return(mdl_h1_control)
  mdl_h1_control[["stationarity_constraint"]] <- d0
  warning(sprintf(paste0("'stationarity_constraint = %s' was specified for the null and has been ",
                         "applied to the alternative; set 'stationarity_constraint' in ",
                         "'mdl_h1_control' to fit the alternative differently."), format(d0)),
          call. = FALSE)
  mdl_h1_control
}

# A transition bound must be a single non-negative number (0 means no bound).
.check_transition_bound <- function(value, name, fn_name){
  if (!(is.numeric(value) && length(value) == 1L && is.finite(value) && value >= 0)){
    stop(fn_name, ": '", name, "' must be a single non-negative number (0 for no bound).", call. = FALSE)
  }
  invisible(TRUE)
}

# The transition-probability bound of a Markov switching fit can be given as
# 'transition_constraint' or under its earlier name 'em_transition_constraint'.
# 'stated' are the names the caller supplied (not the defaults). The value used
# is the one supplied; if both are supplied they must agree. It is written under
# BOTH names, because a fitted model stores its complete control and the test
# functions refit from that stored control for every simulated sample: the
# refit must see one value, not a value and a default.
.resolve_transition_constraint <- function(con, stated, fn_name, k){
  has_new <- "transition_constraint" %in% stated
  has_old <- "em_transition_constraint" %in% stated
  eff <- function(v) if (is.numeric(v) && length(v) == 1L && isTRUE(v > 0)) as.numeric(v) else 0
  if (has_new) .check_transition_bound(con[["transition_constraint"]], "transition_constraint", fn_name)
  if (has_old) .check_transition_bound(con[["em_transition_constraint"]], "em_transition_constraint", fn_name)
  if (has_new && has_old && !isTRUE(all.equal(eff(con[["transition_constraint"]]), eff(con[["em_transition_constraint"]])))){
    stop(fn_name, ": 'transition_constraint' (", format(con[["transition_constraint"]]),
         ") and 'em_transition_constraint' (", format(con[["em_transition_constraint"]]),
         ") are two names for the same bound and were given different values; supply one of them ",
         "(the control stored in a fitted model holds both names: when reusing it, change both or remove one).", call. = FALSE)
  }
  val <- if (has_new) con[["transition_constraint"]] else if (has_old) con[["em_transition_constraint"]] else 0
  if (eff(val) >= 1/k){
    stop(fn_name, ": a transition bound of ", format(val), " cannot be met with k = ", k,
         " regimes: every entry of a column would be at least ", format(val),
         " and the ", k, " entries must sum to 1, so the bound must be less than 1/k = ",
         format(1/k, digits = 4), ". (The bound is set by 'transition_constraint' in the model control, ",
         "or by 'transition_constraint_h0' / 'transition_constraint_h1' in a test's control.)", call. = FALSE)
  }
  con[["transition_constraint"]] <- val
  con[["em_transition_constraint"]] <- val
  con
}

# The copy of the fitted null model that the testing functions hand to the
# simulation routines. A fit with p lags uses n = T - p observations, and a
# simulated sample is refitted in the same way, so the sample to simulate has
# T = n + p observations (with the regressor rows of all T dates): the refit
# then uses T - p observations, as the fit of the observed sample does.
# Nothing in the simulation is conditioned on the observed series. The copy
# also carries the simulation settings read by the simulation routines:
#   sim_Z_center: the regressor means the fit is centred at (rows p+1..T);
#   sim_Z_burnin: "first" when the regressors are held at their first value
#                 during the burn-in ('Z_burnin = "first"');
#   sim_init_regime: "first" for the boundary procedures, which start the
#                 regime path in the first (least persistent) regime.
# The copy is used for simulation only; likelihoods are evaluated on the
# fitted model itself.
.sim_null_model <- function(mdl_h0, Z, Z_burnin = "mean", first_regime = FALSE){
  mdl_sim <- mdl_h0
  p <- mdl_h0$p
  mdl_sim$n <- mdl_h0$n + p
  if (!is.null(Z)){
    Zf <- as.matrix(Z)
    mdl_sim$Z <- Zf
    mdl_sim$sim_Z_center <- as.numeric(colMeans(Zf[(p + 1):nrow(Zf), , drop = FALSE]))
    if (identical(Z_burnin, "first")) mdl_sim$sim_Z_burnin <- "first"
  }
  if (isTRUE(first_regime)) mdl_sim$sim_init_regime <- "first"
  mdl_sim
}

# Checks shared by the testing functions on the inputs of the simulation.
.check_sim_inputs <- function(Y, Z, Z_burnin, fn_name){
  if (!(is.character(Z_burnin) && length(Z_burnin) == 1L && Z_burnin %in% c("mean", "first"))){
    stop(fn_name, ": 'Z_burnin' must be \"mean\" or \"first\".", call. = FALSE)
  }
  if (!is.null(Z) && !(is.matrix(Z) && is.numeric(Z))){
    stop(fn_name, ": the regressors Z must be a numeric matrix with one row per observation of Y and one column per regressor (use as.matrix() or cbind()).",
         call. = FALSE)
  }
  if (!is.null(Z) && NROW(Z) != nrow(Y)){
    stop(fn_name, ": the regressors Z must have one row per observation of Y (Z has ", NROW(Z),
         " rows, Y has ", nrow(Y), ").", call. = FALSE)
  }
  invisible(TRUE)
}

# Test-level transition bounds: written into a model control that states no
# bound of its own (a bound in the model control wins). 'k' is the number of
# regimes of that model; a one-regime model has no transition matrix, so
# nothing is written. Called on the user's control lists, before any fit.
.apply_test_transition_constraint <- function(mdl_control, value, k, name, fn_name){
  .check_transition_bound(value, name, fn_name)
  if (isTRUE(k > 1) && isTRUE(value >= 1/k)){
    stop(fn_name, ": '", name, " = ", format(value), "' cannot be met by a model with ", k,
         " regimes: every entry of a column of its transition matrix would be at least ", format(value),
         " and the ", k, " entries must sum to 1, so the bound must be less than 1/k = ",
         format(1/k, digits = 4), ".", call. = FALSE)
  }
  if (!isTRUE(k > 1)) return(mdl_control)
  if (!isTRUE(value > 0)) return(mdl_control)
  if (any(c("transition_constraint", "em_transition_constraint") %in% names(mdl_control))) return(mdl_control)
  mdl_control[["transition_constraint"]] <- as.numeric(value)
  mdl_control
}

# 'variance_low' is the name of the lower limit of a variance in the search box
# of MMCLRTest(); 'variance_constraint' in the control of that function is its
# earlier name and remains accepted there. (In a MODEL control,
# 'variance_constraint' is the floor of the estimation, a different setting.)
.resolve_variance_low <- function(con, stated, fn_name){
  has_new <- "variance_low" %in% stated && !is.null(con[["variance_low"]])
  has_old <- "variance_constraint" %in% stated
  if (has_new && has_old && !isTRUE(all.equal(con[["variance_low"]], con[["variance_constraint"]]))){
    stop(fn_name, ": 'variance_low' and 'variance_constraint' are two names for the same search-box ",
         "limit and were given different values; supply one of them (the control returned by ",
         fn_name, " holds both names: when reusing it, change both or remove one).", call. = FALSE)
  }
  if (has_new) con[["variance_constraint"]] <- con[["variance_low"]]
  con[["variance_low"]] <- con[["variance_constraint"]]
  con
}

# The variance constraint of the null carries over to an alternative whose
# control does not state one, so both fits obey the same constraint (the null
# model is then nested in the alternative). The floor has three names
# ('variance_constraint' and one earlier name per estimation method), treated
# as one setting: if the alternative states any of them, no floor is
# inherited. The ceiling ('variance_constraint_upp') and the rule
# ('variance_constraint_rule') are inherited in the same way. Only for a null
# with k0 > 1 regimes: a one-regime null does not use the constraint. A warning
# is given only when this changes the alternative's setting from its default.
.inherit_variance_floor <- function(mdl_h1_control, mdl_h0_control, k0, default = 0.01){
  if (!isTRUE(k0 > 1)) return(mdl_h1_control)
  floor_nms <- c("variance_constraint", "em_variance_constraint", "mle_variance_constraint")
  note <- function(nm, val){
    warning(sprintf(paste0("'%s = %s' was specified for the null and has been ",
                           "applied to the alternative; set '%s' in ",
                           "'mdl_h1_control' to fit the alternative differently."), nm, format(val), nm),
            call. = FALSE)
  }
  if (!any(floor_nms %in% names(mdl_h1_control))){
    for (nm in floor_nms){
      if (!(nm %in% names(mdl_h0_control))) next
      c0 <- mdl_h0_control[[nm]]
      if (!(is.numeric(c0) && length(c0) == 1L && is.finite(c0))) next
      mdl_h1_control[[nm]] <- c0
      if (!isTRUE(all.equal(as.numeric(c0), default))) note(nm, c0)
    }
  }
  # (a ceiling is not available under the "trace" rule, so it is not passed to
  # an alternative that states that rule)
  if (!("variance_constraint_upp" %in% names(mdl_h1_control)) &&
      !identical(mdl_h1_control[["variance_constraint_rule"]], "trace") &&
      !is.null(K0 <- mdl_h0_control[["variance_constraint_upp"]])){
    mdl_h1_control[["variance_constraint_upp"]] <- K0
    if (is.numeric(K0) && length(K0) == 1L && is.finite(K0)) note("variance_constraint_upp", K0)
  }
  if (!("variance_constraint_rule" %in% names(mdl_h1_control)) &&
      !is.null(r0 <- mdl_h0_control[["variance_constraint_rule"]])){
    mdl_h1_control[["variance_constraint_rule"]] <- r0
    if (!identical(r0, "relative")) note("variance_constraint_rule", r0)
  }
  mdl_h1_control
}

# k x k logical matrix: TRUE where a fitted transition probability sits at the
# transition bound (boundary estimate). NULL when the bound is off.
.P_bound_binding <- function(P, eps){
  if (!isTRUE(eps > 0) || is.null(P)) return(NULL)
  Pm <- as.matrix(P)
  matrix(Pm <= eps + pmax(1e-12, eps * 1e-9), nrow(Pm), ncol(Pm))
}

# Stationarity margin (control stationarity_constraint): validation, the
# spectral radius of the companion matrix (the largest modulus of its
# eigenvalues), and the check of whether the margin binds (radius at least
# (1 - delta)(1 - 1e-6)). The margin is one restriction on the whole
# autoregressive block (radius at most 1 - delta), so when it binds the whole
# block is held fixed for the standard errors (see .se_fixed_set()).
.validate_stationarity_constraint <- function(delta, fn_name){
  if (is.null(delta)) return(0)
  if (!is.numeric(delta) || length(delta) != 1 || !is.finite(delta)){
    stop(fn_name, ": 'stationarity_constraint' must be a single finite number in [0, 1).")
  }
  if (delta >= 1){
    stop(fn_name, ": 'stationarity_constraint' must be less than 1 (it is a margin on the companion spectral radius, radius <= 1 - delta).")
  }
  if (delta <= 0) return(0)
  delta
}

.phi_companion_radius <- function(phi){
  p <- length(phi)
  if (p == 0) return(0)
  if (p == 1) return(abs(phi))
  F <- matrix(0, p, p); F[1, ] <- phi
  F[2:p, 1:(p - 1)] <- diag(p - 1)
  max(Mod(eigen(F, only.values = TRUE)$values))
}

.phi_margin_binding <- function(phi, delta){
  if (!isTRUE(delta > 0)) return(NULL)
  .phi_companion_radius(as.numeric(phi)) >= (1 - delta) * (1 - 1e-6)
}

# Constrained least-squares step for the linear AR classes: given the joint
# OLS coefficients, if the fitted AR block violates the margin, replace it by
# the constrained value and re-solve the remaining coefficients exactly by
# least squares of (y - x phi*) on them. For p = 1 the constrained value is the
# clipped coefficient, which is the exact constrained minimizer of the sum of
# squares (after the other coefficients are concentrated out, the objective is
# a strictly convex quadratic in phi with its minimum at the OLS value). For
# p >= 2 the roots are scaled onto the margin. Returns NULL when the constraint
# does not bind, so the caller keeps the ordinary fit unchanged, and
# list(applied = FALSE) when the coefficient is not identified.
.ols_stationarity_step <- function(y, x, W, phi, delta){
  if (!isTRUE(delta > 0)) return(NULL)
  phi <- as.numeric(phi)
  if (.phi_companion_radius(phi) <= 1 - delta) return(NULL)
  has_W <- !is.null(W) && ncol(W) > 0
  XW <- if (has_W) cbind(W, x) else x
  # Identifiability check on the column-scaled design: the raw cross-product's
  # condition number scales with the series level (a random walk far from
  # zero would otherwise trip it), whereas unit-norm columns isolate genuine
  # collinearity (the lagged series lying in the span of the other regressors).
  XWs <- XW / rep(sqrt(colSums(XW^2)), each = nrow(XW))
  if (rcond(crossprod(XWs)) < 1e-12){
    warning("stationarity_constraint: the regressors are numerically collinear (the lagged series may lie in the span of the other regressors), so the autoregressive coefficient is not identified and the constraint was not applied.")
    return(list(applied = FALSE))
  }
  phi_star <- as.numeric(phi_margin_project_cpp(phi, delta))
  if (has_W){
    y_adj  <- y - x %*% phi_star
    gamma  <- crossprod(solve(crossprod(W)), crossprod(W, y_adj))
    fitted <- W %*% gamma + x %*% phi_star
  } else {
    gamma  <- numeric(0)
    fitted <- x %*% phi_star
  }
  list(applied = TRUE, phi = phi_star, gamma = as.numeric(gamma), fitted = fitted, resid = y - fitted)
}
