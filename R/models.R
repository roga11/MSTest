#' @title Simulate normally distributed process
#' 
#' @description This function simulates a normally distributed process.
#' 
#' @param mdl_h0 List containing the following DGP parameters
#' \itemize{
#'   \item n: Length of series.
#'   \item mu: A (\code{q x 1}) vector of means.
#'   \item sigma: A (\code{q x q}) covariance matrix.
#'   \item q: Number of series.
#'   \item eps: An optional (\code{T+burnin x q}) matrix with standard normal errors to be used. Errors will be generated if not provided.
#'   \item Z: A (\code{T x qz}) matrix with exogenous regressors (Optional) and where qz is the number of exogenous variables.
#'   \item betaZ: A (\code{qz x q}) matrix  true coefficients on exogenous regressors (Optional) and where qz is the number of exogenous variables.
#'   }
#' @param burnin Number of simulated observations to remove from beginning. Default is \code{0}.
#'
#' @return List with simulated series and its DGP parameters.
#' 
#' @example /inst/examples/simuNorm_examples.R
#' @export
simuNorm <- function(mdl_h0, burnin = 0){
  exog <- (is.null(mdl_h0$Z)==F & is.null(mdl_h0$betaZ)==F)
  simu_output <- simuNorm_cpp(mdl_h0, burnin, exog)
  # Define class
  class(simu_output) <- "simuNorm"
  return(simu_output)
}


#' @title Simulate autoregressive process
#' 
#' @description This function simulates an autoregressive process.
#' 
#' @param mdl_h0 List containing the following DGP parameters
#' \itemize{
#'   \item n: Length of series.
#'   \item mu: Mean of process.
#'   \item sigma: Variance of process (the innovation standard deviation used in the simulation is \code{sqrt(sigma)}).
#'   \item phi: Vector of autoregressive coefficients.
#'   \item eps: An optional (\code{T+burnin x q}) matrix with standard normal errors to be used. Errors will be generated if not provided.
#' }
#' @param burnin Number of simulated observations to remove from beginning. Default is \code{100}.
#' 
#' @return List with simulated autoregressive series and its DGP parameters.
#' 
#' @example /inst/examples/simuAR_examples.R
#' @export
simuAR <- function(mdl_h0, burnin = 100){
  simu_output <- simuAR_cpp(mdl_h0, burnin)  
  # Define class
  class(simu_output) <- "simuAR"
  return(simu_output)
}

#' @title Simulate autoregressive X process
#' 
#' @description This function simulates an autoregressive X process.
#' 
#' @param mdl_h0 List containing the following DGP parameters
#' \itemize{
#'   \item n: Length of series.
#'   \item mu: Mean of process.
#'   \item sigma: Variance of process (the innovation standard deviation used in the simulation is \code{sqrt(sigma)}).
#'   \item phi: Vector of autoregressive coefficients.
#'   \item eps: An optional (\code{T+burnin x q}) matrix with standard normal errors to be used. Errors will be generated if not provided.
#'   \item Z: A (\code{T x qz}) matrix with exogenous regressors (Optional) and where qz is the number of exogenous variables.
#'   \item betaZ: A (\code{qz x 1}) matrix  true coefficients on exogenous regressors (Optional) and where qz is the number of exogenous variables.
#' }
#' @param burnin Number of simulated observations to remove from beginning. Default is \code{100}.
#' 
#' @return List with simulated autoregressive series and its DGP parameters.
#' 
#' @example /inst/examples/simuAR_examples.R
#' @export
simuARX <- function(mdl_h0, burnin = 100){
  simu_output <- simuARX_cpp(mdl_h0, burnin)  
  # Define class
  class(simu_output) <- "simuARX"
  return(simu_output)
}


#' @title Simulate VAR process
#' 
#' @description This function simulates a vector autoregressive process.
#' 
#' @param mdl_h0 List containing the following DGP parameters
#' \itemize{
#'   \item n: Length of series.
#'   \item mu: A (\code{q x 1}) vector of means.
#'   \item sigma: A (\code{q x q}) covariance matrix.
#'   \item phi:  A (\code{q x qp}) matrix of autoregressive coefficients.
#'   \item p: Number of autoregressive lags.
#'   \item q: Number of series.
#'   \item eps: An optional (\code{T+burnin x q}) matrix with standard normal errors to be used. Errors will be generated if not provided.
#' }
#' @param burnin Number of simulated observations to remove from beginning. Default is \code{100}.
#' 
#' @return List with simulated vector autoregressive series and its DGP parameters.
#'
#' @example /inst/examples/simuVAR_examples.R
#' @export
simuVAR <- function(mdl_h0, burnin = 100){
  simu_output <- simuVAR_cpp(mdl_h0, burnin)
  # Define class
  class(simu_output) <- "simuVAR"
  return(simu_output)
}

#' @title Simulate VARX process
#'
#' @description This function simulates a vector autoregressive process with exogenous regressors.
#'
#' @param mdl_h0 List containing the following DGP parameters
#' \itemize{
#'   \item n: Length of series.
#'   \item mu: A (\code{q x 1}) vector of means.
#'   \item sigma: A (\code{q x q}) covariance matrix.
#'   \item phi:  A (\code{q x (q x p)}) matrix of autoregressive coefficients.
#'   \item p: Number of autoregressive lags.
#'   \item q: Number of series.
#'   \item eps: An optional (\code{T+burnin x q}) matrix with standard normal errors to be used. Errors will be generated if not provided.
#'   \item Z: A (\code{T x qz}) matrix with exogenous regressors (Optional) and where qz is the number of exogenous variables.
#'   \item betaZ: A (\code{qz x q}) matrix  true coefficients on exogenous regressors (Optional) and where qz is the number of exogenous variables.
#' }
#' @param burnin Number of simulated observations to remove from beginning. Default is \code{100}.
#' 
#' @return List with simulated vector autoregressive series and its DGP parameters.
#'
#' @example /inst/examples/simuVAR_examples.R
#' @export
simuVARX <- function(mdl_h0, burnin = 100){
  simu_output <- simuVARX_cpp(mdl_h0, burnin)
  # Define class
  class(simu_output) <- "simuVARX"
  return(simu_output)
}


#' @title Simulate Hidden Markov model with normally distributed errors
#' 
#' @description This function simulates a Hidden Markov Model process.
#'
#' @details The regime of the first simulated date is drawn from the stationary distribution of the transition
#'   matrix \code{P} (see \code{\link{limP}}), so the simulated regime path is stationary from its first date.
#' 
#' @param mdl_h0 List containing the following DGP parameters
#' \itemize{
#'   \item n: Length of series.
#'   \item k: Number of regimes.
#'   \item mu: A (\code{k x q}) matrix of means.
#'   \item sigma: List with \code{k} (\code{q x q}) covariance matrices, one per regime.
#'   \item q: Number of series.
#'   \item P: A (\code{k x k}) transition matrix (columns must sum to one).
#'   \item eps: An optional (\code{T+burnin x q}) matrix with standard normal errors to be used. Errors will be generated if not provided.
#'   \item Z: A (\code{T x qz}) matrix with exogenous regressors (Optional) and where qz is the number of exogenous variables.
#'   \item betaZ: A (\code{qz x q}) matrix  true coefficients on exogenous regressors (Optional) and where qz is the number of exogenous variables.
#' }
#' @param burnin Number of simulated observations to remove from beginning. Default is \code{100}.
#' 
#' @return List with simulated series and its DGP parameters.
#' 
#' @example /inst/examples/simuHMM_examples.R
#' @export
simuHMM <- function(mdl_h0, burnin = 100){
  exog <- (is.null(mdl_h0$Z)==F & is.null(mdl_h0$betaZ)==F)
  simu_output <- simuHMM_cpp(mdl_h0, burnin, exog)
  # Define class
  class(simu_output) <- "simuHMM"
  return(simu_output)
}


#' @title Simulate Markov-switching autoregressive process
#' 
#' @description This function simulates a Markov-switching autoregressive process.
#'
#' @details The regime of the first simulated date is drawn from the stationary distribution of the transition
#'   matrix \code{P} (see \code{\link{limP}}), so the simulated regime path is stationary from its first date.
#' 
#' @param mdl_h0 List containing the following DGP parameters
#' \itemize{
#'   \item n: Length of series.
#'   \item k: Number of regimes.
#'   \item mu: A (\code{k x 1}) vector with mean of process in each regime.
#'   \item sigma: A (\code{k x 1}) vector with the variance of the process in each regime (the innovation standard deviations used in the simulation are \code{sqrt(sigma)}).
#'   \item phi: Vector of autoregressive coefficients.
#'   \item P: A (\code{k x k}) transition matrix (columns must sum to one).
#'   \item eps: An optional (\code{T+burnin x q}) matrix with standard normal errors to be used. Errors will be generated if not provided.
#' }
#' @param burnin Number of simulated observations to remove from beginning. Default is \code{100}.
#' 
#' @return List with simulated Markov-switching autoregressive process and its DGP properties.
#' 
#' @example /inst/examples/simuMSAR_examples.R
#' @export
simuMSAR <- function(mdl_h0, burnin = 100){
  simu_output <- simuMSAR_cpp(mdl_h0, burnin)
  # Define class
  class(simu_output) <- "simuMSAR"
  return(simu_output)
}

#' @title Simulate Markov-switching ARX process
#' 
#' @description This function simulates a Markov-switching autoregressive process with exogenous regressors.
#'
#' @details The regime of the first simulated date is drawn from the stationary distribution of the transition
#'   matrix \code{P} (see \code{\link{limP}}), so the simulated regime path is stationary from its first date.
#' 
#' @param mdl_h0 List containing the following DGP parameters
#' \itemize{
#'   \item n: Length of series.
#'   \item k: Number of regimes.
#'   \item mu: A (\code{k x 1}) vector with mean of process in each regime.
#'   \item sigma: A (\code{k x 1}) vector with the variance of the process in each regime (the innovation standard deviations used in the simulation are \code{sqrt(sigma)}).
#'   \item phi: Vector of autoregressive coefficients.
#'   \item P: A (\code{k x k}) transition matrix (columns must sum to one).
#'   \item eps: An optional (\code{T+burnin x q}) matrix with standard normal errors to be used. Errors will be generated if not provided.
#'   \item Z: A (\code{T x qz}) matrix with exogenous regressors (Optional) and where qz is the number of exogenous variables.
#'   \item betaZ: A (\code{qz x 1}) matrix  true coefficients on exogenous regressors (Optional) and where qz is the number of exogenous variables.
#' }
#' @param burnin Number of simulated observations to remove from beginning. Default is \code{100}.
#' 
#' @return List with simulated Markov-switching autoregressive process and its DGP properties.
#' 
#' @example /inst/examples/simuMSAR_examples.R
#' @export
simuMSARX <- function(mdl_h0, burnin = 100){
  simu_output <- simuMSARX_cpp(mdl_h0, burnin)
  # Define class
  class(simu_output) <- "simuMSARX"
  return(simu_output)
}


#' @title Simulate Markov-switching vector autoregressive process
#' 
#' @description This function simulates a Markov-switching vector autoregressive process.
#'
#' @details The regime of the first simulated date is drawn from the stationary distribution of the transition
#'   matrix \code{P} (see \code{\link{limP}}), so the simulated regime path is stationary from its first date.
#' 
#' @param mdl_h0 List containing the following DGP parameters
#' \itemize{
#'   \item n: Length of series.
#'   \item k: Number of regimes.
#'   \item mu: A (\code{k x q}) matrix of means.
#'   \item sigma: List with \code{k} (\code{q x q}) covariance matrices.
#'   \item phi: A (\code{q x qp}) matrix of autoregressive coefficients.
#'   \item p: Number of autoregressive lags.
#'   \item q: Number of series.
#'   \item P: A (\code{k x k}) transition matrix (columns must sum to one).
#'   \item eps: An optional (\code{T+burnin x q}) matrix with standard normal errors to be used. Errors will be generated if not provided.
#' }
#' @param burnin Number of simulated observations to remove from beginning. Default is \code{100}.
#' 
#' @return List with simulated vector autoregressive series and its DGP parameters.
#' 
#' @example /inst/examples/simuMSVAR_examples.R
#' @export
simuMSVAR <- function(mdl_h0, burnin = 100){
  simu_output <- simuMSVAR_cpp(mdl_h0, burnin)
  # Define class
  class(simu_output) <- "simuMSVAR"
  return(simu_output)
}


#' @title Simulate Markov-switching VARX process
#' 
#' @description This function simulates a Markov-switching VARX process.
#'
#' @details The regime of the first simulated date is drawn from the stationary distribution of the transition
#'   matrix \code{P} (see \code{\link{limP}}), so the simulated regime path is stationary from its first date.
#' 
#' @param mdl_h0 List containing the following DGP parameters
#' \itemize{
#'   \item n: Length of series.
#'   \item k: Number of regimes.
#'   \item mu: A (\code{k x q}) matrix of means.
#'   \item sigma: List with \code{k} (\code{q x q}) covariance matrices.
#'   \item phi: A (\code{q x qp}) matrix of autoregressive coefficients.
#'   \item p: Number of autoregressive lags.
#'   \item q: Number of series.
#'   \item P: A (\code{k x k}) transition matrix (columns must sum to one).
#'   \item eps: An optional (\code{T+burnin x q}) matrix with standard normal errors to be used. Errors will be generated if not provided.
#'   \item Z: A (\code{T x qz}) matrix with exogenous regressors (Optional) and where qz is the number of exogenous variables.
#'   \item betaZ: A (\code{qz x q}) matrix  true coefficients on exogenous regressors (Optional) and where qz is the number of exogenous variables.
#' }
#' @param burnin Number of simulated observations to remove from beginning. Default is \code{100}.
#' 
#' @return List with simulated vector autoregressive series and its DGP parameters.
#' 
#' @example /inst/examples/simuMSVAR_examples.R
#' @export
simuMSVARX <- function(mdl_h0, burnin = 100){
  simu_output <- simuMSVARX_cpp(mdl_h0, burnin)
  # Define class
  class(simu_output) <- "simuMSVARX"
  return(simu_output)
}


#' @title Normal distribution model
#' 
#' @description This function estimates a univariate or multivariate normally distributed model. This can be used for the null hypothesis of a linear model against an alternative hypothesis of a HMM with \code{k} regimes. 
#' 
#' @param Y a \code{(T x q)} matrix of observations. 
#' @param Z an optional \code{(T x qz)} matrix of exogenous regressors. Default is NULL.
#' @param control List with model options including:
#' \itemize{
#'   \item const: Boolean determining whether to estimate model with constant if \code{TRUE} or not if \code{FALSE}. Default is \code{TRUE}.
#'   \item getSE: Boolean determining whether to compute standard errors of parameters if \code{TRUE} or not if \code{FALSE}. Default is \code{TRUE}.
#' }
#' 
#' @return List of class \code{Nmdl} (\code{S3} object) with model attributes including:
#' \itemize{
#'   \item y: a \code{(T x q)} matrix of observations.
#'   \item fitted: a \code{(T x q)} matrix of fitted values.
#'   \item resid: a \code{(T x q)} matrix of residuals.
#'   \item mu: a \code{(1 x q)} vector of estimated means of each process.
#'   \item intercept: a \code{(1 x q)} vector of estimated intercept of each process. If Z is NULL, it is the same as mu. 
#'   \item beta: a \code{((1 + qz) x q)} matrix of estimated coefficients. 
#'   \item betaZ: a \code{(qz x q)} matrix of estimated exogenous regressor coefficients (If Z is provided). 
#'   \item stdev: a \code{(q x 1)} vector of estimated standard deviation of each process.
#'   \item sigma: a \code{(q x q)} estimated covariance matrix.
#'   \item theta: vector containing: the constants (one per series; they are \code{mu} when Z is NULL and \code{intercept} when Z is provided), \code{betaZ} (if matrix Z is provided; regressor by regressor, one entry per series), and \code{vech(sigma)}.
#'   \item theta_mu_ind: vector indicating location of the constants (the means when Z is NULL) with \code{1} and \code{0} otherwise.
#'   \item theta_sig_ind: vector indicating location of variance and covariances with \code{1} and \code{0} otherwise.
#'   \item theta_var_ind: vector indicating location of variances with \code{1} and \code{0} otherwise.
#'   \item n: number of observations (same as \code{T}).
#'   \item q: number of series.
#'   \item k: number of regimes. This is always \code{1} in \code{Nmdl}.
#'   \item control: List with model options used.
#'   \item logLike: log-likelihood.
#'   \item AIC: Akaike information criterion.
#'   \item BIC: Bayesian (Schwarz) information criterion.
#'   \item Hess: Hessian of the log-likelihood with respect to the free parameters (see \code{\link{thetaSE}}), approximated using \code{\link[numDeriv]{hessian}}. Only returned if \code{getSE=TRUE}.
#'   \item info_mat: Covariance matrix of \code{theta} (despite its name, not the information matrix), obtained from \code{Hess} (see \code{\link{thetaSE}}); \code{NA} for parameters without a standard error. Only returned if \code{getSE=TRUE}.
#'   \item se_status: \code{"regular"}, \code{"flat"} (the likelihood is flat in some direction: the parameters involved are not identified and have \code{NA}), \code{"not_maximum"} (the reported point is not a local maximum: all \code{NA}) or \code{"nonfinite"} (the log-likelihood could not be evaluated near the estimate: all \code{NA}). See \code{\link{thetaSE}}. Only returned if \code{getSE=TRUE}.
#'   \item se_fixed: Logical vector, \code{TRUE} for parameters estimated at a bound (a variance at the floor or at the ceiling, a transition probability at a user bound or within \code{1/n} of 0 or 1, with \code{n} the number of observations, the autoregressive coefficients when \code{stationarity_constraint} is binding). These have no standard error, and the standard errors of the other parameters are computed as if they were known (see \code{\link{thetaSE}}). Only returned if \code{getSE=TRUE}.
#'   \item nearPD_used: Deprecated; always \code{FALSE} (no repair of the Hessian is performed). Only returned if \code{getSE=TRUE}.
#'   \item theta_se: standard errors of parameters in \code{theta}.  Only returned if \code{getSE=TRUE}.
#' }
#' 
#' @example /inst/examples/Nmdl_examples.R
#' @export
Nmdl <- function(Y, Z = NULL, control = list()){
  # ----- Set control values
  con <- list(const = TRUE,
              getSE = TRUE)
  # Settings of the Markov switching models and the stationarity margin. The
  # testing functions pass one control list to the null model whatever its
  # class, so these names are accepted here without a warning. They have no
  # meaning for this model (one regime, no autoregressive part) and are dropped.
  ms_inert <- c("use_diff_init", "method", "em_variance_constraint", "mle_variance_constraint", "variance_constraint", "variance_constraint_upp", "variance_constraint_rule", "em_transition_constraint", "transition_constraint", "stationarity_constraint")
  # Check the names given in control
  # 'Z' is accepted in control because a fitted model stores the regressors
  # there; the argument Z is what is used (it replaces the entry below).
  nmsC <- c(names(con), ms_inert, "Z")
  con[(namc <- names(control))] <- control
  if(length(noNms <- namc[!namc %in% nmsC])){
    warning("unknown names in control: ", paste(noNms,collapse=", "))
  }
  con[names(con) %in% ms_inert] <- NULL
  con$Z <- Z
  # ----- Get process dimensions
  n <- nrow(Y)
  q <- ncol(Y)
  # ----- estimate model
  # explanatory variables
  if (con$const==TRUE){
    if (is.null(Z)==TRUE){
      zz <- matrix(1, n, 1)
    }else{
      zz <- cbind(1, Z)
    }
  }else{
    if (is.null(Z)==TRUE){
      zz <- matrix(0,n,1) # no constant and no regressors: the mean is set to 0
    }else{
      zz <- Z
    }
  }
  # regression
  if (all(zz==0)==FALSE){
    if (con$const==TRUE){
      beta <- crossprod(solve(crossprod(zz)),crossprod(zz,Y))
    }else{
      beta <- rbind(0,crossprod(solve(crossprod(zz)),crossprod(zz,Y)))
      zz <- cbind(1, zz)
    }
  }else{ # no constant and no regressors
    beta  <- matrix(0,1,q)
    zz    <- matrix(1, n, 1)
  }
  if (con$const==TRUE){
    if (is.null(Z)==TRUE){
      mu <- t(as.matrix(beta[1,]))
    }else{
      mu <- t(as.matrix(beta[1,])) + matrix(colMeans(Z),1,ncol(Z))%*%beta[2:nrow(beta),,drop=F]
    }
  }else{
    mu <- matrix(0,1,q)
  }
  npar <- length(beta)
  # ----- Obtain variables of interest
  fitted      <- zz%*%beta
  resid       <- Y - fitted
  sigma       <- crossprod(resid)/n # divided by n (maximum likelihood), as in the Markov switching models
  stdev       <- sqrt(diag(sigma))
  theta       <- c(c(t(beta)), covar_vech(sigma))
  # Position indicators: 0/1 vectors of the length of theta, one per group of
  # parameters. theta is ordered: constants (one per series), regressor
  # coefficients, covariance entries (lower triangle); 'mu' marks the constants.
  # With regressors the constants are intercepts (not out$mu), although they are
  # named mu_; the regressor coefficients follow regressor by regressor, one per
  # series.
  # 'beta' marks every parameter other than the covariance entries, 'sig' all
  # covariance entries and 'var' the variances among them.
  theta_beta_ind  <- c(rep(1,length(beta)),rep(0,length(covar_vech(sigma))))
  theta_x_ind     <- c(rep(0, q), rep(1,length(beta)-q),rep(0,length(covar_vech(sigma))))
  theta_mu_ind    <- c(rep(1, q), rep(0,length(theta)-q))
  theta_sig_ind   <- c(rep(0, length(beta)), rep(1,q*(q+1)/2))
  theta_var_ind   <- c(rep(0, length(beta)), t(covar_vech(diag(q))))
  betaZ <- NULL
  inter <- mu
  if (is.null(Z)==FALSE){
    betaZ <- beta[2:nrow(beta),,drop=F]
    inter <- beta[1,,drop=F]
  }
  # ----- Output
  out     <- list(y = Y, X = zz, Z = Z, fitted = fitted, resid = resid, 
                  mu = mu, intercept = inter, betaZ = betaZ, beta = beta, 
                  stdev = stdev, sigma = sigma, theta = theta, 
                  theta_mu_ind = theta_mu_ind, theta_x_ind = theta_x_ind, theta_beta_ind = theta_beta_ind,
                  theta_sig_ind = theta_sig_ind, theta_var_ind = theta_var_ind,
                  n = n, q = q, p = 0, k = 1, control = con)
  # Define class
  class(out) <- "Nmdl"
  # get log-likelihood
  out$logLike <- logLik(out)
  # get information criterion
  out$AIC <- stats::AIC(out)
  out$BIC <- stats::BIC(out)
  # names of the entries of theta
  if (is.null(Z)==TRUE){
    names(out$theta) <- c(paste0("mu_",(1:q)), paste0("sig_",covar_vech(t(matrix(as.double(sapply((1:q),  function(x) paste0(x, (1:q)))), q,q)))))
  }else{
    # in theta the regressor coefficients follow regressor by regressor, one per
    # series; the name is x_<regressor>,<series>
    betaZ_n_tmp <- expand.grid(1:q,1:ncol(Z))
    if (q==1){
      betaZ_names <- paste0("x_",1:(length(beta)-q))  
    }else{
      betaZ_names <- paste0("x_",paste0(betaZ_n_tmp[,2],",",betaZ_n_tmp[,1]))
    }
    names(out$theta) <- c(paste0("mu_",(1:q)), betaZ_names,paste0("sig_",covar_vech(t(matrix(as.double(sapply((1:q),  function(x) paste0(x, (1:q)))), q,q)))))  
  }
  # get standard errors if 'con$getSE' is 'TRUE'
  if (con$getSE==TRUE){
    out <- thetaSE(out)
  }
  return(out)
}

#' @title Autoregressive Model
#' 
#' @description This function estimates an autoregressive model with \code{p} lags. This can be used for the null hypothesis of a linear model against an alternative hypothesis of a Markov switching autoregressive model with \code{k} regimes. 
#' 
#' @param Y A \code{(T x 1)} matrix of observations.  
#' @param p Integer determining the number of autoregressive lags.
#' @param control List with model options including: 
#' \itemize{
#'   \item const: Boolean determining whether to estimate model with constant if \code{TRUE} or not if \code{FALSE}. Default is \code{TRUE}.
#'   \item getSE: Boolean determining whether to compute standard errors of parameters if \code{TRUE} or not if \code{FALSE}. Default is \code{TRUE}.
#'   \item stationarity_constraint: Double giving a stationarity margin \code{delta} on the autoregressive coefficients: the fitted process satisfies companion spectral radius \code{<= 1 - delta}. \code{0} (the default) or a negative value disables the constraint and reproduces the ordinary least-squares fit, including a nonstationary one. At \code{p = 1} the constrained fit is exact -- the clip of the unconstrained coefficient, with the remaining coefficients re-solved exactly at the constrained value; for \code{p >= 2} the autoregressive block is moved by a root-scaling projection of the offending companion eigenvalues (a projection, not the constrained least-squares optimizer). Intended for comparability with procedures whose validity theory assumes stationarity, such as parametric bootstrap tests (Basawa, Mallik, McCormick, Reeves and Taylor, 1991); the Monte Carlo likelihood-ratio tests
#'     themselves do not require it. Distinct from \code{MMCLRTest}'s \code{stationary_constraint} (the search's stationarity penalty); \code{MMCLRTest} imposes the margin on its nuisance search set as well only when its control \code{box_match_constraints} is set to \code{TRUE}. A binding fit is flagged in \code{phi_constraint_binding} and the autoregressive block's standard errors are set to \code{NA} (the constraint couples the whole block). Markov-switching estimation controls forwarded by the testing functions (\code{use_diff_init}, \code{method}, \code{variance_constraint}, \code{em_variance_constraint}, \code{mle_variance_constraint}, \code{variance_constraint_upp}, \code{variance_constraint_rule}, \code{transition_constraint}, \code{em_transition_constraint}) are accepted and ignored without a warning.
#' }
#' 
#' @return List of class \code{ARmdl} (\code{S3} object) with model attributes including:
#' \itemize{
#'   \item y: a \code{(T-p x 1)} matrix of observations.
#'   \item X: a \code{(T-p x (1 + p))} matrix: a leading column of \code{1}s (its coefficient is \code{0} when \code{const=FALSE}) and the lagged observations.
#'   \item x: a \code{(T-p x p)} matrix of lagged observations.
#'   \item fitted: a \code{(T-p x 1)} matrix of fitted values.
#'   \item resid: a \code{(T-p x 1)} matrix of residuals.
#'   \item mu: estimated mean of the process.
#'   \item beta: a \code{((1 + p) x 1)} matrix of estimated coefficients. 
#'   \item intercept: estimate of intercept.
#'   \item phi: estimates of autoregressive coefficients.
#'   \item stdev: estimated standard deviation of the process.
#'   \item sigma: estimated variance of the process.
#'   \item theta: vector containing: \code{mu}, \code{phi}, and \code{sigma}.
#'   \item theta_mu_ind: vector indicating location of mean with \code{1} and \code{0} otherwise.
#'   \item theta_sig_ind: vector indicating location of variance with \code{1} and \code{0} otherwise.
#'   \item theta_var_ind: vector indicating location of variance with \code{1} and \code{0} otherwise. This is the same as \code{theta_sig_ind} in \code{ARmdl}.
#'   \item theta_phi_ind: vector indicating location of autoregressive coefficients with \code{1} and \code{0} otherwise.
#'   \item stationary: Boolean indicating if process is stationary if \code{TRUE} or non-stationary if \code{FALSE}.
#'   \item n: number of observations after lag transformation (i.e., \code{n = T-p}).
#'   \item p: number of autoregressive lags.
#'   \item q: number of series. This is always \code{1} in \code{ARmdl}.
#'   \item k: number of regimes. This is always \code{1} in \code{ARmdl}.
#'   \item control: List with model options used.
#'   \item logLike: log-likelihood.
#'   \item AIC: Akaike information criterion.
#'   \item BIC: Bayesian (Schwarz) information criterion.
#'   \item Hess: Hessian of the log-likelihood with respect to the free parameters (see \code{\link{thetaSE}}), approximated using \code{\link[numDeriv]{hessian}}. Only returned if \code{getSE=TRUE}.
#'   \item info_mat: Covariance matrix of \code{theta} (despite its name, not the information matrix), obtained from \code{Hess} (see \code{\link{thetaSE}}); \code{NA} for parameters without a standard error. Only returned if \code{getSE=TRUE}.
#'   \item se_status: \code{"regular"}, \code{"flat"} (the likelihood is flat in some direction: the parameters involved are not identified and have \code{NA}), \code{"not_maximum"} (the reported point is not a local maximum: all \code{NA}) or \code{"nonfinite"} (the log-likelihood could not be evaluated near the estimate: all \code{NA}). See \code{\link{thetaSE}}. Only returned if \code{getSE=TRUE}.
#'   \item se_fixed: Logical vector, \code{TRUE} for parameters estimated at a bound (a variance at the floor or at the ceiling, a transition probability at a user bound or within \code{1/n} of 0 or 1, with \code{n} the number of observations, the autoregressive coefficients when \code{stationarity_constraint} is binding). These have no standard error, and the standard errors of the other parameters are computed as if they were known (see \code{\link{thetaSE}}). Only returned if \code{getSE=TRUE}.
#'   \item nearPD_used: Deprecated; always \code{FALSE} (no repair of the Hessian is performed). Only returned if \code{getSE=TRUE}.
#'   \item theta_se: standard errors of parameters in \code{theta}.  Only returned if \code{getSE=TRUE}.
#' }
#' 
#' @seealso \code{\link{MSARmdl}}
#' @example /inst/examples/ARmdl_examples.R
#' @references Basawa, I. V., Mallik, A. K., McCormick, W. P., Reeves, J. H., & Taylor, R. L. 1991. "Bootstrapping Unstable First-Order Autoregressive Processes." \emph{The Annals of Statistics} 19(2): 1098-1101.
#' @export
ARmdl <- function(Y, p, control = list()){
  # ----- Set control values
  con <- list(const = TRUE,
              getSE = TRUE,
              stationarity_constraint = 0)
  # Settings of the Markov switching models. The testing functions pass one
  # control list to the null model whatever its class, so these names are
  # accepted here without a warning. They have no meaning for a one-regime
  # model and are dropped.
  ms_inert <- c("use_diff_init", "method", "em_variance_constraint", "mle_variance_constraint", "variance_constraint", "variance_constraint_upp", "variance_constraint_rule", "em_transition_constraint", "transition_constraint")
  # Check the names given in control
  nmsC <- c(names(con), ms_inert)
  con[(namc <- names(control))] <- control
  if(length(noNms <- namc[!namc %in% nmsC])){
    warning("unknown names in control: ", paste(noNms,collapse=", "))
  }
  con[names(con) %in% ms_inert] <- NULL
  # ----- transform data
  lagged_vals <- ts_lagged(Y, p)
  y <- lagged_vals$y
  x <- lagged_vals$X
  n <- nrow(lagged_vals$y)
  q <- 1
  # ----- estimate model
  # explanatory variables
  if (con$const==TRUE){
    zz <- cbind(1, x)
  }else{
    zz <- x 
  }
  # regression
  beta <- crossprod(solve(crossprod(zz)),crossprod(zz,y))
  if (con$const==TRUE){
    inter <- beta[1,1]
    phi   <- beta[2:(p+1),1]
    betaZ <- NULL
    mu    <- inter/(1-sum(phi)) 
  }else{
    inter <- 0
    phi   <- beta[1:p,1]
    betaZ <- NULL
    mu    <- inter/(1-sum(phi))
    beta  <- as.matrix(c(inter,beta))
    zz    <- cbind(1,zz)
  }
  # Stationarity margin (control stationarity_constraint): when the fitted AR
  # block violates the margin, it is replaced by the constrained value (p = 1:
  # the exact constrained least-squares solution, a clip of the joint OLS
  # coefficient; p >= 2: the root-scaling projection) and the intercept is
  # re-solved exactly at the constrained value. Disabled (the default) leaves
  # the ordinary fit untouched, including a nonstationary one.
  sc <- .validate_stationarity_constraint(con[["stationarity_constraint"]], "ARmdl")
  sc_applied <- TRUE
  if (sc > 0){
    cs <- .ols_stationarity_step(y, x, if (con$const) matrix(1, n, 1) else NULL, phi, sc)
    if (!is.null(cs)){
      sc_applied <- cs$applied
      if (sc_applied){
        phi   <- cs$phi
        inter <- if (con$const) cs$gamma[1] else 0
        mu    <- inter/(1-sum(phi))
        beta  <- as.matrix(c(inter, phi))
      }
    }
  }
  npar <- length(beta)
  # ----- Obtain variables of interest
  fitted  <- zz%*%beta
  resid   <- y - fitted
  stdev   <- sqrt(crossprod(resid)/n)  # divided by n (maximum likelihood), as in the Markov switching models
  sigma   <- stdev^2
  theta   <- as.matrix(c(mu,phi,betaZ,sigma))
  # Position indicators: 0/1 vectors of the length of theta, one per group of
  # parameters. theta is ordered: mean, autoregressive coefficients, variance.
  # 'beta' marks every parameter other than the variance; 'sig' and 'var' both
  # mark the variance.
  theta_beta_ind  <- c(rep(1,length(beta)),0)
  theta_mu_ind    <- c(q, rep(0,length(theta)-q))
  theta_phi_ind   <- c(0, rep(1,p), rep(0,length(betaZ)),0)
  theta_x_ind     <- c(rep(0, p+1), rep(1,length(betaZ)),0)
  theta_sig_ind   <- c(rep(0, length(beta)), 1)
  theta_var_ind   <- c(rep(0, length(beta)), 1)
  stationary      <- all(Mod(as.complex(polyroot(c(1,-phi))))>1)
  # ----- Output
  out     <- list(y = y, X = zz, x = x, Z = NULL, fitted = fitted, resid = resid, 
                  mu = mu, intercept = inter, phi = phi, betaZ = betaZ, beta = beta,
                  stdev = stdev, sigma = sigma, theta = theta, 
                  theta_mu_ind = theta_mu_ind, theta_phi_ind = theta_phi_ind, theta_x_ind = theta_x_ind, theta_beta_ind = theta_beta_ind, 
                  theta_sig_ind = theta_sig_ind, theta_var_ind = theta_var_ind, 
                  stationary = stationary, n = n, q = q, p = p, k = 1, control = con)
  # Define class
  class(out) <- "ARmdl"
  # get log-likelihood
  out$logLike <- logLik(out)
  # get information criterion
  out$AIC <- stats::AIC(out)
  out$BIC <- stats::BIC(out)
  # names of the entries of theta
  names(out$theta) <- c("mu", paste0("phi_",(1:p)), "sig")
  # stationarity-margin reporting: the constraint couples the whole AR block,
  # so a binding fit sets every phi coordinate's SE to NA (boundary estimate);
  # NA when the constraint could not be applied (unidentified AR block)
  out$stationarity_constraint <- con[["stationarity_constraint"]]
  if (sc > 0) out$phi_constraint_binding <- if (sc_applied) .phi_margin_binding(out$phi, sc) else NA
  # get standard errors if 'con$getSE' is 'TRUE'
  if (con$getSE==TRUE){
    out <- thetaSE(out)
  }
  return(out)
}

#' @title Autoregressive X Model
#' 
#' @description This function estimates an ARX model with \code{p} lags. 
#' This can be used for the null hypothesis of a linear model against an 
#' alternative hypothesis of a Markov switching autoregressive model with \code{k} regimes. 
#' 
#' @param Y A \code{(T x 1)} matrix of observations.  
#' @param p Integer determining the number of autoregressive lags.
#' @param Z A  \code{(T x qz)} matrix of exogenous regressors. 
#' @param control List with model options including: 
#' \itemize{
#'   \item const: Boolean determining whether to estimate model with constant if \code{TRUE} or not if \code{FALSE}. Default is \code{TRUE}.
#'   \item getSE: Boolean determining whether to compute standard errors of parameters if \code{TRUE} or not if \code{FALSE}. Default is \code{TRUE}.
#'   \item stationarity_constraint: Double giving a stationarity margin \code{delta} on the autoregressive coefficients: the fitted process satisfies companion spectral radius \code{<= 1 - delta}. \code{0} (the default) or a negative value disables the constraint and reproduces the ordinary least-squares fit, including a nonstationary one. At \code{p = 1} the constrained fit is exact -- the clip of the unconstrained coefficient, with the remaining coefficients re-solved exactly at the constrained value; for \code{p >= 2} the autoregressive block is moved by a root-scaling projection of the offending companion eigenvalues (a projection, not the constrained least-squares optimizer). Intended for comparability with procedures whose validity theory assumes stationarity, such as parametric bootstrap tests (Basawa, Mallik, McCormick, Reeves and Taylor, 1991); the Monte Carlo likelihood-ratio tests
#'     themselves do not require it. Distinct from \code{MMCLRTest}'s \code{stationary_constraint} (the search's stationarity penalty); \code{MMCLRTest} imposes the margin on its nuisance search set as well only when its control \code{box_match_constraints} is set to \code{TRUE}. A binding fit is flagged in \code{phi_constraint_binding} and the autoregressive block's standard errors are set to \code{NA} (the constraint couples the whole block). Markov-switching estimation controls forwarded by the testing functions (\code{use_diff_init}, \code{method}, \code{variance_constraint}, \code{em_variance_constraint}, \code{mle_variance_constraint}, \code{variance_constraint_upp}, \code{variance_constraint_rule}, \code{transition_constraint}, \code{em_transition_constraint}) are accepted and ignored without a warning.
#' }
#' 
#' @return List of class \code{ARmdl} (\code{S3} object) with model attributes including:
#' \itemize{
#'   \item y: a \code{(T-p x 1)} matrix of observations.
#'   \item X: a \code{(T-p x (1 + p + qz))} matrix: a leading column of \code{1}s (its coefficient is \code{0} when \code{const=FALSE}), the lagged observations and the regressors.
#'   \item x: a \code{(T-p x p)} matrix of lagged observations.
#'   \item fitted: a \code{(T-p x 1)} matrix of fitted values.
#'   \item resid: a \code{(T-p x 1)} matrix of residuals.
#'   \item mu: estimated mean of the process.
#'   \item beta: a \code{((1 + p + qz) x 1)} matrix of estimated coefficients. 
#'   \item betaZ: a \code{(qz x q)} matrix of estimated exogenous regressor coefficients.
#'   \item intercept: estimate of intercept.
#'   \item phi: estimates of autoregressive coefficients.
#'   \item stdev: estimated standard deviation of the process.
#'   \item sigma: estimated variance of the process.
#'   \item theta: vector containing: \code{mu}, \code{phi}, \code{betaZ}, and \code{sigma}.
#'   \item theta_mu_ind: vector indicating location of mean with \code{1} and \code{0} otherwise.
#'   \item theta_sig_ind: vector indicating location of variance with \code{1} and \code{0} otherwise.
#'   \item theta_var_ind: vector indicating location of variance with \code{1} and \code{0} otherwise. This is the same as \code{theta_sig_ind} in \code{ARmdl}.
#'   \item theta_phi_ind: vector indicating location of autoregressive coefficients with \code{1} and \code{0} otherwise.
#'   \item stationary: Boolean indicating if process is stationary if \code{TRUE} or non-stationary if \code{FALSE}.
#'   \item n: number of observations after lag transformation (i.e., \code{n = T-p}).
#'   \item p: number of autoregressive lags.
#'   \item q: number of series. This is always \code{1} in \code{ARmdl}.
#'   \item k: number of regimes. This is always \code{1} in \code{ARmdl}.
#'   \item control: List with model options used.
#'   \item logLike: log-likelihood.
#'   \item AIC: Akaike information criterion.
#'   \item BIC: Bayesian (Schwarz) information criterion.
#'   \item Hess: Hessian of the log-likelihood with respect to the free parameters (see \code{\link{thetaSE}}), approximated using \code{\link[numDeriv]{hessian}}. Only returned if \code{getSE=TRUE}.
#'   \item info_mat: Covariance matrix of \code{theta} (despite its name, not the information matrix), obtained from \code{Hess} (see \code{\link{thetaSE}}); \code{NA} for parameters without a standard error. Only returned if \code{getSE=TRUE}.
#'   \item se_status: \code{"regular"}, \code{"flat"} (the likelihood is flat in some direction: the parameters involved are not identified and have \code{NA}), \code{"not_maximum"} (the reported point is not a local maximum: all \code{NA}) or \code{"nonfinite"} (the log-likelihood could not be evaluated near the estimate: all \code{NA}). See \code{\link{thetaSE}}. Only returned if \code{getSE=TRUE}.
#'   \item se_fixed: Logical vector, \code{TRUE} for parameters estimated at a bound (a variance at the floor or at the ceiling, a transition probability at a user bound or within \code{1/n} of 0 or 1, with \code{n} the number of observations, the autoregressive coefficients when \code{stationarity_constraint} is binding). These have no standard error, and the standard errors of the other parameters are computed as if they were known (see \code{\link{thetaSE}}). Only returned if \code{getSE=TRUE}.
#'   \item nearPD_used: Deprecated; always \code{FALSE} (no repair of the Hessian is performed). Only returned if \code{getSE=TRUE}.
#'   \item theta_se: standard errors of parameters in \code{theta}.  Only returned if \code{getSE=TRUE}.
#' }
#' 
#' @seealso \code{\link{MSARmdl}}
#' @example /inst/examples/ARmdl_examples.R
#' @references Basawa, I. V., Mallik, A. K., McCormick, W. P., Reeves, J. H., & Taylor, R. L. 1991. "Bootstrapping Unstable First-Order Autoregressive Processes." \emph{The Annals of Statistics} 19(2): 1098-1101.
#' @export
ARXmdl <- function(Y, p, Z, control = list()){
  # ----- Set control values
  con <- list(const = TRUE,
              getSE = TRUE,
              stationarity_constraint = 0)
  # Settings of the Markov switching models. The testing functions pass one
  # control list to the null model whatever its class, so these names are
  # accepted here without a warning. They have no meaning for a one-regime
  # model and are dropped.
  ms_inert <- c("use_diff_init", "method", "em_variance_constraint", "mle_variance_constraint", "variance_constraint", "variance_constraint_upp", "variance_constraint_rule", "em_transition_constraint", "transition_constraint")
  # Check the names given in control
  # 'Z' is accepted in control because a fitted model stores the regressors
  # there; the argument Z is what is used (it replaces the entry below).
  nmsC <- c(names(con), ms_inert, "Z")
  con[(namc <- names(control))] <- control
  if(length(noNms <- namc[!namc %in% nmsC])){
    warning("unknown names in control: ", paste(noNms,collapse=", "))
  }
  con[names(con) %in% ms_inert] <- NULL
  con$Z = Z
  # ----- transform data
  lagged_vals <- ts_lagged(Y, p)
  y <- lagged_vals$y
  x <- lagged_vals$X
  n <- nrow(lagged_vals$y)
  q <- 1
  # ----- estimate model
  # explanatory variables
  if (con$const==TRUE){
    zz <- cbind(1, x, Z[(p+1):(n+p),,drop=F])
  }else{
    zz <- cbind(x, Z[(p+1):(n+p),,drop=F])
  }
  # regression
  beta <- crossprod(solve(crossprod(zz)),crossprod(zz,y))
  if (con$const==TRUE){
    inter <- beta[1,1]
    phi   <- beta[2:(p+1),1]
    betaZ <- beta[(p+2):nrow(beta),1,drop=F]
    # regressor means over the rows used in the regression (p+1..T), the
    # centring of the likelihood and of the simulation routines
    Zbar  <- as.matrix(colMeans(Z[(p+1):(n+p),,drop=F]))
    mu    <- (inter+t(betaZ)%*%Zbar)/(1-sum(phi)) 
  }else{
    inter <- 0
    phi   <- beta[1:p,1]
    betaZ <- beta[(p+1):nrow(beta),1,drop=F]
    Zbar  <- as.matrix(colMeans(Z[(p+1):(n+p),,drop=F]))
    mu    <- (inter+t(betaZ)%*%Zbar)/(1-sum(phi))
    beta  <- as.matrix(c(inter,beta))
    zz    <- cbind(1,zz)
  }
  # Stationarity margin (control stationarity_constraint): as in ARmdl; here
  # the intercept and the regressor coefficients are re-estimated together at
  # the constrained autoregressive value (the regressor coefficients alone when
  # const = FALSE).
  sc <- .validate_stationarity_constraint(con[["stationarity_constraint"]], "ARXmdl")
  sc_applied <- TRUE
  if (sc > 0){
    Zsl <- Z[(p+1):(n+p),,drop=F]
    W   <- if (con$const) cbind(1, Zsl) else Zsl
    cs  <- .ols_stationarity_step(y, x, W, phi, sc)
    if (!is.null(cs)){
      sc_applied <- cs$applied
      if (sc_applied){
        phi   <- cs$phi
        inter <- if (con$const) cs$gamma[1] else 0
        betaZ <- matrix(if (con$const) cs$gamma[-1] else cs$gamma, ncol = 1)
        Zbar  <- as.matrix(colMeans(Z[(p+1):(n+p),,drop=F]))
        mu    <- (inter+t(betaZ)%*%Zbar)/(1-sum(phi))
        beta  <- as.matrix(c(inter, phi, betaZ))
      }
    }
  }
  npar <- length(beta)
  # ----- Obtain variables of interest
  fitted  <- zz%*%beta
  resid   <- y - fitted
  stdev   <- sqrt(crossprod(resid)/n)  # divided by n (maximum likelihood), as in the Markov switching models
  sigma   <- stdev^2
  theta   <- as.matrix(c(mu,phi,betaZ,sigma))
  # Position indicators: 0/1 vectors of the length of theta, one per group of
  # parameters. theta is ordered: mean, autoregressive coefficients,
  # regressor coefficients, variance.
  # 'beta' marks every parameter other than the variance; 'sig' and 'var' both
  # mark the variance.
  theta_beta_ind  <- c(rep(1,length(beta)),0)
  theta_mu_ind    <- c(q, rep(0,length(theta)-q))
  theta_phi_ind   <- c(0, rep(1,p),rep(0,length(betaZ)),0)
  theta_x_ind     <- c(rep(0, p+1), rep(1,length(betaZ)),0)
  theta_sig_ind   <- c(rep(0, length(beta)), 1)
  theta_var_ind   <- c(rep(0, length(beta)), 1)
  stationary      <- all(Mod(as.complex(polyroot(c(1,-phi))))>1)
  # ----- Output
  out     <- list(y = y, X = zz, x = x, Z = Z[(p+1):nrow(Z),,drop=F], fitted = fitted, resid = resid, 
                  mu = mu, intercept = inter, phi = phi, betaZ = betaZ, beta = beta,
                  stdev = stdev, sigma = sigma, theta = theta, 
                  theta_mu_ind = theta_mu_ind, theta_phi_ind = theta_phi_ind, theta_x_ind = theta_x_ind, theta_beta_ind = theta_beta_ind, 
                  theta_sig_ind = theta_sig_ind, theta_var_ind = theta_var_ind, 
                  stationary = stationary, n = n, q = q, p = p, k = 1, control = con)
  # Class "ARmdl": the log-likelihood and standard-error methods of that class
  # read the regressors from control$Z, so they also serve a fit with
  # regressors; predict() does not use the regressors.
  class(out) <- "ARmdl"
  # get log-likelihood
  out$logLike <- logLik(out)
  # get information criterion
  out$AIC <- stats::AIC(out)
  out$BIC <- stats::BIC(out)
  # names of the entries of theta
  names(out$theta) <- c("mu", paste0("phi_",(1:p)), paste0("x_",1:length(betaZ)),"sig")
  # stationarity-margin reporting (see ARmdl)
  out$stationarity_constraint <- con[["stationarity_constraint"]]
  if (sc > 0) out$phi_constraint_binding <- if (sc_applied) .phi_margin_binding(out$phi, sc) else NA
  # get standard errors if 'con$getSE' is 'TRUE'
  if (con$getSE==TRUE){
    out <- thetaSE(out)
  }
  return(out)
}

#' @title Vector autoregressive model
#' 
#' @description This function estimates a vector autoregressive model with \code{p} lags. This can be used for the null hypothesis of a linear model against an alternative hypothesis of a Markov switching vector autoregressive model with \code{k} regimes. 
#' 
#' @param Y a \code{(T x q)} matrix of observations.
#' @param p integer determining the number of autoregressive lags.
#' @param control List with model options including:
#' \itemize{
#'  \item const: Boolean determining whether to estimate model with constant if \code{TRUE} or not if \code{FALSE}. Default is \code{TRUE}.
#'  \item getSE: Boolean determining whether to compute standard errors of parameters if \code{TRUE} or not if \code{FALSE}. Default is \code{TRUE}.
#'   \item stationarity_constraint: Not implemented for multivariate models; a positive value is a loud error. Markov-switching estimation controls forwarded by the testing functions (\code{use_diff_init}, \code{method}, \code{variance_constraint}, \code{em_variance_constraint}, \code{mle_variance_constraint}, \code{variance_constraint_upp}, \code{variance_constraint_rule}, \code{transition_constraint}, \code{em_transition_constraint}) are accepted and ignored without a warning.
#' }
#' 
#' @return List of class \code{VARmdl} (\code{S3} object) with model attributes including:
#' \itemize{
#'   \item y: a \code{(T-p x q)} matrix of observations.
#'   \item X: a \code{(T-p x (1 + p*q))} matrix: a leading column of \code{1}s (its coefficient is \code{0} when \code{const=FALSE}) and the lagged observations.
#'   \item x: a \code{(T-p x p*q)} matrix of lagged observations.
#'   \item fitted: a \code{(T-p x q)} matrix of fitted values.
#'   \item resid: a \code{(T-p x q)} matrix of residuals.
#'   \item mu: a \code{(1 x q)} vector of estimated means of each process.
#'   \item beta: a \code{((1 + p*q) x q)} matrix of estimated coefficients.
#'   \item intercept: estimate of intercepts.
#'   \item phi: a \code{(q x p*q)} matrix of estimated autoregressive coefficients.
#'   \item Fmat: Companion matrix containing autoregressive coefficients.
#'   \item stdev: a \code{(q x 1)} vector of estimated standard deviation of each process.
#'   \item sigma: a \code{(q x q)} estimated covariance matrix.
#'   \item theta: vector containing: \code{mu}, \code{vec(t(phi))}, and \code{vech(sigma)}.
#'   \item theta_mu_ind: vector indicating location of mean with \code{1} and \code{0} otherwise.
#'   \item theta_sig_ind: vector indicating location of variance and covariances with \code{1} and \code{0} otherwise.
#'   \item theta_var_ind: vector indicating location of variances with \code{1} and \code{0} otherwise.
#'   \item theta_phi_ind: vector indicating location of autoregressive coefficients with \code{1} and \code{0} otherwise.
#'   \item stationary: Boolean indicating if process is stationary if \code{TRUE} or non-stationary if \code{FALSE}.
#'   \item n: number of observations after lag transformation (i.e., \code{n = T-p}).
#'   \item p: number of autoregressive lags.
#'   \item q: number of series.
#'   \item k: number of regimes. This is always \code{1} in \code{VARmdl}.
#'   \item Fmat: matrix from companion form. Used to determine is process is stationary.
#'   \item control: List with model options used.
#'   \item logLike: log-likelihood.
#'   \item AIC: Akaike information criterion.
#'   \item BIC: Bayesian (Schwarz) information criterion.
#'   \item Hess: Hessian of the log-likelihood with respect to the free parameters (see \code{\link{thetaSE}}), approximated using \code{\link[numDeriv]{hessian}}. Only returned if \code{getSE=TRUE}.
#'   \item info_mat: Covariance matrix of \code{theta} (despite its name, not the information matrix), obtained from \code{Hess} (see \code{\link{thetaSE}}); \code{NA} for parameters without a standard error. Only returned if \code{getSE=TRUE}.
#'   \item se_status: \code{"regular"}, \code{"flat"} (the likelihood is flat in some direction: the parameters involved are not identified and have \code{NA}), \code{"not_maximum"} (the reported point is not a local maximum: all \code{NA}) or \code{"nonfinite"} (the log-likelihood could not be evaluated near the estimate: all \code{NA}). See \code{\link{thetaSE}}. Only returned if \code{getSE=TRUE}.
#'   \item se_fixed: Logical vector, \code{TRUE} for parameters estimated at a bound (a variance at the floor or at the ceiling, a transition probability at a user bound or within \code{1/n} of 0 or 1, with \code{n} the number of observations, the autoregressive coefficients when \code{stationarity_constraint} is binding). These have no standard error, and the standard errors of the other parameters are computed as if they were known (see \code{\link{thetaSE}}). Only returned if \code{getSE=TRUE}.
#'   \item nearPD_used: Deprecated; always \code{FALSE} (no repair of the Hessian is performed). Only returned if \code{getSE=TRUE}.
#'   \item theta_se: standard errors of parameters in \code{theta}.  Only returned if \code{getSE=TRUE}.
#' }
#' 
#' @seealso \code{\link{MSVARmdl}}
#' @example /inst/examples/VARmdl_examples.R
#' @export
VARmdl <- function(Y, p, control = list()){
  # ----- Set control values
  con <- list(const = TRUE,
              getSE = TRUE,
              stationarity_constraint = 0)
  # Settings of the Markov switching models. The testing functions pass one
  # control list to the null model whatever its class, so these names are
  # accepted here without a warning. They have no meaning for a one-regime
  # model and are dropped.
  ms_inert <- c("use_diff_init", "method", "em_variance_constraint", "mle_variance_constraint", "variance_constraint", "variance_constraint_upp", "variance_constraint_rule", "em_transition_constraint", "transition_constraint")
  # Check the names given in control
  nmsC <- c(names(con), ms_inert)
  con[(namc <- names(control))] <- control
  if(length(noNms <- namc[!namc %in% nmsC])){
    warning("unknown names in control: ", paste(noNms,collapse=", "))
  }
  con[names(con) %in% ms_inert] <- NULL
  if (.validate_stationarity_constraint(con[["stationarity_constraint"]], "VARmdl") > 0){
    stop("VARmdl: 'stationarity_constraint' is not implemented for multivariate models (the VAR stationarity region requires its own constrained-update design); it is available for the univariate AR classes.")
  }
  # ----- transform data
  lagged_vals <- ts_lagged(Y, p)
  y <- lagged_vals$y
  x <- lagged_vals$X
  # ----- Get process dimensions
  n <- nrow(y)
  q <- ncol(y)
  # ----- estimate model
  # explanatory variables
  if (con$const==TRUE){
    zz <- cbind(1, x)
  }else{
    zz <- x # no constant: only the lagged values
  }
  # regression
  beta <- crossprod(solve(crossprod(zz)),crossprod(zz,y))
  if (con$const==TRUE){
    inter   <- beta[1,,drop=F]
    phi     <- t(beta[2:(p*q+1),,drop=F])
    Fmat    <- companionMat(phi,p,q)
    betaZ   <- NULL
    mu_tmp  <- solve(diag(q*p)-Fmat)%*%as.matrix(c(inter,rep(0,q*(p-1))))
    mu      <- t(mu_tmp[(1:(q)),,drop=F])
  }else{
    inter   <- matrix(0,1,q)
    phi     <- t(beta[1:(p*q),,drop=F])
    Fmat    <- companionMat(phi,p,q)
    betaZ   <- NULL
    mu_tmp  <- solve(diag(q*p)-Fmat)%*%as.matrix(c(inter,rep(0,q*(p-1))))
    mu      <- mu_tmp[(1:(q))]
    beta    <- rbind(inter,beta)
    zz      <- cbind(1,zz)
  }
  npar <- length(beta)
  # ----- Obtain variables of interest
  fitted  <- zz%*%beta
  resid   <- y - fitted
  sigma   <- crossprod(resid)/n # divided by n (maximum likelihood), as in the Markov switching models
  stdev   <- sqrt(diag(sigma))
  theta <- c(mu,c(t(phi)),covar_vech(sigma))
  # Position indicators: 0/1 vectors of the length of theta, one per group of
  # parameters. theta is ordered: means, autoregressive coefficients,
  # covariance entries (lower triangle).
  # 'beta' marks every parameter other than the covariance entries, 'sig' all
  # covariance entries and 'var' the variances among them.
  theta_beta_ind  <- c(rep(1,length(beta)),rep(0,length(covar_vech(sigma))))
  theta_mu_ind    <- c(rep(1,q),rep(0,length(theta)-q))
  theta_phi_ind   <- c(rep(0,q),rep(1,q*q*p),rep(0,length(betaZ)),rep(0,length(covar_vech(sigma))))
  theta_x_ind     <- c(rep(0, q+(q*q*p)), rep(1,length(betaZ)),rep(0,length(covar_vech(sigma))))
  theta_sig_ind   <- c(rep(0, q+(q*q*p)+length(betaZ)),rep(1,length(covar_vech(sigma))))
  theta_var_ind   <- c(rep(0, q+(q*q*p)+length(betaZ)),t(covar_vech(diag(q))))
  stationary      <- all(abs(eigen(Fmat)[[1]])<1)
  # ----- Output
  out     <- list(y = y, X = zz, x = x, Z = NULL, fitted = fitted, resid = resid, 
                  mu = mu, intercept = inter, phi = phi, betaZ = betaZ, beta = beta,
                  stdev = stdev, sigma = sigma, theta = theta, 
                  theta_mu_ind = theta_mu_ind, theta_phi_ind = theta_phi_ind, theta_x_ind = theta_x_ind, theta_beta_ind = theta_beta_ind, 
                  theta_sig_ind = theta_sig_ind, theta_var_ind = theta_var_ind, 
                  stationary = stationary, n = n, q = q, p = p, k = 1, Fmat = Fmat, control = con)
  # Define class
  class(out) <- "VARmdl"
  # get log-likelihood
  out$logLike <- logLik(out)
  # get information criterion
  out$AIC <- stats::AIC(out)
  out$BIC <- stats::BIC(out)
  # names of the entries of theta
  phi_n_tmp <- expand.grid((1:q),(1:p),(1:q))
  names(out$theta) <- c(paste0("mu_",(1:q)),
                        paste0("phi_",paste0(phi_n_tmp[,2],",",phi_n_tmp[,3],phi_n_tmp[,1])),
                        paste0("sig_",covar_vech(t(matrix(as.double(sapply((1:q),  function(x) paste0(x, (1:q)))), q,q)))))
  # get standard errors if 'con$getSE' is 'TRUE'
  if (con$getSE==TRUE){
    out <- thetaSE(out)
  }
  return(out)
}

#' @title Vector X autoregressive model
#' 
#' @description This function estimates a vector autoregressive model with \code{p} lags and exogenous regressors. This can be used for the null hypothesis of a linear model against an alternative hypothesis of a Markov switching vector autoregressive model with \code{k} regimes. 
#' 
#' @param Y a \code{(T x q)} matrix of observations.
#' @param p integer determining the number of autoregressive lags.
#' @param Z a \code{(T x qz)} matrix of exogenous regressors. 
#' @param control List with model options including:
#' \itemize{
#'  \item const: Boolean determining whether to estimate model with constant if \code{TRUE} or not if \code{FALSE}. Default is \code{TRUE}.
#'  \item getSE: Boolean determining whether to compute standard errors of parameters if \code{TRUE} or not if \code{FALSE}. Default is \code{TRUE}.
#'   \item stationarity_constraint: Not implemented for multivariate models; a positive value is a loud error. Markov-switching estimation controls forwarded by the testing functions (\code{use_diff_init}, \code{method}, \code{variance_constraint}, \code{em_variance_constraint}, \code{mle_variance_constraint}, \code{variance_constraint_upp}, \code{variance_constraint_rule}, \code{transition_constraint}, \code{em_transition_constraint}) are accepted and ignored without a warning.
#' }
#' 
#' @return List of class \code{VARmdl} (\code{S3} object) with model attributes including:
#' \itemize{
#'   \item y: a \code{(T-p x q)} matrix of observations.
#'   \item X: a \code{(T-p x (1 + p*q + qz))} matrix: a leading column of \code{1}s (its coefficient is \code{0} when \code{const=FALSE}), the lagged observations and the regressors.
#'   \item x: a \code{(T-p x p*q)} matrix of lagged observations.
#'   \item fitted: a \code{(T-p x q)} matrix of fitted values.
#'   \item resid: a \code{(T-p x q)} matrix of residuals.
#'   \item mu: a \code{(1 x q)} vector of estimated means of each process.
#'   \item beta: a \code{((1 + p*q + qz) x q)} matrix of estimated coefficients. 
#'   \item betaZ: a \code{(qz x q)} matrix of estimated exogenous regressor coefficients.
#'   \item intercept: estimate of intercepts.
#'   \item phi: a \code{(q x p*q)} matrix of estimated autoregressive coefficients.
#'   \item Fmat: Companion matrix containing autoregressive coefficients.
#'   \item stdev: a \code{(q x 1)} vector of estimated standard deviation of each process.
#'   \item sigma: a \code{(q x q)} estimated covariance matrix.
#'   \item theta: vector containing: \code{mu}, \code{vec(t(phi))}, \code{vec(betaZ)}, and \code{vech(sigma)}.
#'   \item theta_mu_ind: vector indicating location of mean with \code{1} and \code{0} otherwise.
#'   \item theta_sig_ind: vector indicating location of variance and covariances with \code{1} and \code{0} otherwise.
#'   \item theta_var_ind: vector indicating location of variances with \code{1} and \code{0} otherwise.
#'   \item theta_phi_ind: vector indicating location of autoregressive coefficients with \code{1} and \code{0} otherwise.
#'   \item stationary: Boolean indicating if process is stationary if \code{TRUE} or non-stationary if \code{FALSE}.
#'   \item n: number of observations after lag transformation (i.e., \code{n = T-p}).
#'   \item p: number of autoregressive lags.
#'   \item q: number of series.
#'   \item k: number of regimes. This is always \code{1} in \code{VARmdl}.
#'   \item Fmat: matrix from companion form. Used to determine is process is stationary.
#'   \item control: List with model options used.
#'   \item logLike: log-likelihood.
#'   \item AIC: Akaike information criterion.
#'   \item BIC: Bayesian (Schwarz) information criterion.
#'   \item Hess: Hessian of the log-likelihood with respect to the free parameters (see \code{\link{thetaSE}}), approximated using \code{\link[numDeriv]{hessian}}. Only returned if \code{getSE=TRUE}.
#'   \item info_mat: Covariance matrix of \code{theta} (despite its name, not the information matrix), obtained from \code{Hess} (see \code{\link{thetaSE}}); \code{NA} for parameters without a standard error. Only returned if \code{getSE=TRUE}.
#'   \item se_status: \code{"regular"}, \code{"flat"} (the likelihood is flat in some direction: the parameters involved are not identified and have \code{NA}), \code{"not_maximum"} (the reported point is not a local maximum: all \code{NA}) or \code{"nonfinite"} (the log-likelihood could not be evaluated near the estimate: all \code{NA}). See \code{\link{thetaSE}}. Only returned if \code{getSE=TRUE}.
#'   \item se_fixed: Logical vector, \code{TRUE} for parameters estimated at a bound (a variance at the floor or at the ceiling, a transition probability at a user bound or within \code{1/n} of 0 or 1, with \code{n} the number of observations, the autoregressive coefficients when \code{stationarity_constraint} is binding). These have no standard error, and the standard errors of the other parameters are computed as if they were known (see \code{\link{thetaSE}}). Only returned if \code{getSE=TRUE}.
#'   \item nearPD_used: Deprecated; always \code{FALSE} (no repair of the Hessian is performed). Only returned if \code{getSE=TRUE}.
#'   \item theta_se: standard errors of parameters in \code{theta}.  Only returned if \code{getSE=TRUE}.
#' }
#' 
#' @seealso \code{\link{MSVARmdl}}
#' @example /inst/examples/VARmdl_examples.R
#' @export
VARXmdl <- function(Y, p, Z, control = list()){
  # ----- Set control values
  con <- list(const = TRUE, 
              getSE = TRUE,
              stationarity_constraint = 0)
  # Settings of the Markov switching models. The testing functions pass one
  # control list to the null model whatever its class, so these names are
  # accepted here without a warning. They have no meaning for a one-regime
  # model and are dropped.
  ms_inert <- c("use_diff_init", "method", "em_variance_constraint", "mle_variance_constraint", "variance_constraint", "variance_constraint_upp", "variance_constraint_rule", "em_transition_constraint", "transition_constraint")
  # Check the names given in control
  # 'Z' is accepted in control because a fitted model stores the regressors
  # there; the argument Z is what is used (it replaces the entry below).
  nmsC <- c(names(con), ms_inert, "Z")
  con[(namc <- names(control))] <- control
  if(length(noNms <- namc[!namc %in% nmsC])){
    warning("unknown names in control: ", paste(noNms,collapse=", "))
  }
  con[names(con) %in% ms_inert] <- NULL
  if (.validate_stationarity_constraint(con[["stationarity_constraint"]], "VARXmdl") > 0){
    stop("VARXmdl: 'stationarity_constraint' is not implemented for multivariate models (the VAR stationarity region requires its own constrained-update design); it is available for the univariate AR classes.")
  }
  con$Z <- Z
  # ----- transform data
  lagged_vals <- ts_lagged(Y, p)
  y <- lagged_vals$y
  x <- lagged_vals$X
  # ----- Get process dimensions
  n <- nrow(y)
  q <- ncol(y)
  # ----- estimate model
  # explanatory variables
  if (con$const==TRUE){
    zz <- cbind(1, x, Z[(p+1):(n+p),,drop=F])
  }else{
    zz <- cbind(x, Z[(p+1):(n+p),,drop=F])
  }
  # regression
  beta <- crossprod(solve(crossprod(zz)),crossprod(zz,y))
  if (con$const==TRUE){
    inter   <- beta[1,,drop=F]
    phi     <- t(beta[2:(p*q+1),,drop=F])
    Fmat    <- companionMat(phi,p,q)
    betaZ   <- beta[(p*q+2):nrow(beta),,drop=F]
    # regressor means over the rows used in the regression (p+1..T)
    Zbar    <- as.matrix(colMeans(Z[(p+1):(n+p),,drop=F]))
    mu_tmp  <- solve(diag(q*p)-Fmat)%*%(as.matrix(c(inter,rep(0,q*(p-1)))) + 
                                          rbind(t(betaZ),matrix(0,(p-1)*ncol(betaZ),nrow(betaZ)))%*%Zbar)
    mu      <- t(mu_tmp[(1:(q)),,drop=F])
  }else{
    inter   <- matrix(0,1,q)
    phi     <- t(beta[1:(p*q),,drop=F])
    Fmat    <- companionMat(phi,p,q)
    betaZ   <- beta[(p*q+1):nrow(beta),,drop=F]
    Zbar    <- as.matrix(colMeans(Z[(p+1):(n+p),,drop=F]))
    mu_tmp  <- solve(diag(q*p)-Fmat)%*%(as.matrix(c(inter,rep(0,q*(p-1)))) + 
                                          rbind(t(betaZ),matrix(0,(p-1)*ncol(betaZ),nrow(betaZ)))%*%Zbar)
    mu      <- t(mu_tmp[(1:(q)),,drop=F])
    beta <- rbind(inter,beta)
    zz <- cbind(1,zz)
  }
  npar <- length(beta)
  # ----- Obtain variables of interest
  fitted  <- zz%*%beta
  resid   <- y - fitted
  sigma   <- crossprod(resid)/n # divided by n (maximum likelihood), as in the Markov switching models
  stdev   <- sqrt(diag(sigma))
  theta <- c(mu,c(t(phi)), c(betaZ),covar_vech(sigma))  
  # Position indicators: 0/1 vectors of the length of theta, one per group of
  # parameters. theta is ordered: means, autoregressive coefficients,
  # regressor coefficients, covariance entries (lower triangle).
  # 'beta' marks every parameter other than the covariance entries, 'sig' all
  # covariance entries and 'var' the variances among them.
  theta_beta_ind  <- c(rep(1,length(beta)),rep(0,length(covar_vech(sigma))))
  theta_mu_ind    <- c(rep(1,q),rep(0,length(theta)-q))
  theta_phi_ind   <- c(rep(0,q),rep(1,q*q*p),rep(0,length(betaZ)),rep(0,length(covar_vech(sigma))))
  theta_x_ind     <- c(rep(0, q+(q*q*p)), rep(1,length(betaZ)),rep(0,length(covar_vech(sigma))))
  theta_sig_ind   <- c(rep(0, q+(q*q*p)+length(betaZ)),rep(1,length(covar_vech(sigma))))
  theta_var_ind   <- c(rep(0, q+(q*q*p)+length(betaZ)),t(covar_vech(diag(q))))
  stationary      <- all(abs(eigen(Fmat)[[1]])<1)
  # ----- Output
  out     <- list(y = y, X = zz, x = x, Z = Z[(p+1):nrow(Z),,drop=F], fitted = fitted, resid = resid, 
                  mu = mu, intercept = inter, phi = phi, betaZ = betaZ, beta = beta,
                  stdev = stdev, sigma = sigma, theta = theta, 
                  theta_mu_ind = theta_mu_ind, theta_phi_ind = theta_phi_ind, theta_x_ind = theta_x_ind, theta_beta_ind = theta_beta_ind, 
                  theta_sig_ind = theta_sig_ind, theta_var_ind = theta_var_ind, 
                  stationary = stationary, n = n, q = q, p = p, k = 1, Fmat = Fmat, control = con)
  # Class "VARmdl": the log-likelihood and standard-error methods of that class
  # read the regressors from control$Z, so they also serve a fit with
  # regressors; predict() does not use the regressors.
  class(out) <- "VARmdl"
  # get log-likelihood
  out$logLike <- logLik(out)
  # get information criterion
  out$AIC <- stats::AIC(out)
  out$BIC <- stats::BIC(out)
  # names of the entries of theta
  phi_n_tmp <- expand.grid((1:q),(1:p),(1:q))
  betaZ_n_tmp <- expand.grid(1:ncol(Z),1:q)
  names(out$theta) <- c(paste0("mu_",(1:q)),
                        paste0("phi_",paste0(phi_n_tmp[,2],",",phi_n_tmp[,3],phi_n_tmp[,1])),
                        paste0("x_",paste0(betaZ_n_tmp[,1],",",betaZ_n_tmp[,2])),
                        paste0("sig_",covar_vech(t(matrix(as.double(sapply((1:q),  function(x) paste0(x, (1:q)))), q,q)))))
  # get standard errors if 'con$getSE' is 'TRUE'
  if (con$getSE==TRUE){
    out <- thetaSE(out)
  }
  return(out)
}


# Estimation of a Markov switching model from several starting values, used by
# HMmdl(), MSARmdl(), MSARXmdl(), MSVARmdl() and MSVARXmdl().
#
# The starting values are, in this order, the vectors in 'extra_starts' (for
# example the warm starts built from a fit of the null model) and then
# 'n_random' vectors drawn by draw_start(). Each is passed to fit_start(). When
# the estimation fails, a new vector is drawn and the estimation is repeated,
# up to 'max_tries' estimations for that starting value; an extra start that
# fails is thus replaced by a random one. Under "EM" an estimation fails when it
# stops with an error or returns a log-likelihood or a parameter that is not
# finite; under "MLE" when it stops with an error or returns NULL. The error
# messages of failed estimations are printed. If every estimation from a
# starting value fails, its last fit is kept (under "EM" possibly with a
# log-likelihood that is not finite); if the last estimation stopped with an
# error or returned NULL, the fit is recorded with log-likelihood -Inf.
#
# Returns 'best', the fit with the highest log-likelihood (with a single
# starting value, its fit; if no log-likelihood is a number, the first fit,
# with a warning), and 'all', the list of the fits of all starting values. Each
# fit records the starting vector of its last estimation (theta_0) and the
# number of estimations used (init_used).
.fit_from_starts <- function(extra_starts, n_random, max_tries, method, draw_start, fit_start){
  n_extra <- length(extra_starts)
  n_total <- n_extra + n_random
  fits <- list()
  loglik <- matrix(-Inf, n_total, 1)
  for (xi in 1:n_total){
    tries <- 0
    done <- FALSE
    while ((done==FALSE) & (tries<max_tries)){
      # the extra starting value at the first estimation, a random one afterwards
      if ((xi <= n_extra) && (tries == 0)){
        theta_0 <- extra_starts[[xi]]
      }else{
        theta_0 <- draw_start()
      }
      fit <- NULL
      try(
        fit <- fit_start(theta_0)
      )
      if (is.null(fit)){
        done <- FALSE
      }else if (method=="EM"){
        done <- ((is.finite(fit$logLike)) & (all(is.finite(fit$theta))))
      }else{
        done <- TRUE
      }
      tries <- tries + 1
    }
    if (is.null(fit)) fit <- list(logLike=-Inf, theta=rep(NA_real_, length(theta_0)))
    fit$theta_0 <- theta_0
    loglik[xi] <- fit$logLike
    fit$init_used <- tries
    fits[[xi]] <- fit
  }
  if (n_total==1){
    best <- fit
  }else{
    xl <- which.max(loglik)
    if (length(xl)==0){
      # warn as the model function that called this one (sys.call(-1L)), so that
      # the user sees, for example, "In MSARmdl(...)"
      warning(simpleWarning("Model(s) did not converge. Use higher 'use_diff_init' or 'maxit_converge'.", call = sys.call(-1L)))
      best <- fits[[1]]
    }else{
      best <- fits[[xl]]
    }
  }
  list(best = best, all = fits)
}


#' @title Hidden Markov model 
#' 
#' @description This function estimates a Hidden Markov model with \code{k} regimes.
#' 
#' @param Y a \code{(T x q)} matrix of observations.
#' @param k integer determining the number of regimes to use in estimation. Must be greater than or equal to \code{2}. 
#' @param Z an optional \code{(T x qz)} matrix of exogenous regressors. Default is NULL.
#' @param control List with model options including:
#' \itemize{
#'  \item getSE: Boolean. If \code{TRUE} standard errors are computed and returned. If \code{FALSE} standard errors are not computed. Default is \code{TRUE}.
#'  \item se_method: String determining the standard-error method. Options are \code{"hessian"} (default; see \code{\link{thetaSE}}) and \code{"louis"}: the standard errors one would have if the regimes were observed, which are usually smaller than the Hessian-based ones (in theory never larger); use them only as a diagnostic (see \code{\link{thetaSE_louis}}).
#'  \item msmu: Boolean. If \code{TRUE} model is estimated with switch in mean. If \code{FALSE} model is estimated with constant mean. Default is \code{TRUE}.
#'  \item msvar: Boolean. If \code{TRUE} model is estimated with switch in variance. If \code{FALSE} model is estimated with constant variance. Default is \code{TRUE}.
#'  \item init_theta: vector of initial values, in the order and with the length of \code{theta} (see \code{theta} under Value). This is optional. Default is \code{NULL}, in which case \code{\link{initVals_HMmdl}} is used to generate initial values. The last \code{k*k} entries must be \code{vec(P)} (column-major) with entries in [0,1] and columns summing to 1; invalid values raise an error.
#'  \item init_theta_extra: List of additional deterministic starting vectors (same parameter ordering as \code{theta}) that are attempted first and compete with the \code{use_diff_init} random starts on log-likelihood (used internally by the Monte Carlo LR tests for warm starts; see \code{\link{warmstart_theta}}). Unlike \code{init_theta}, these do not bypass the multi-start search. Non-finite vectors are dropped; a wrong-length vector falls back to a random start. Default is \code{NULL}.
#'  \item init_method: Passive marker used by the Monte Carlo LR testing functions (\code{"warmstart"} or \code{"random"}); it has no effect on direct estimation. Default is \code{NULL}.
#'  \item variance_constraint: Lower bound (floor) on the regime variances, as a fraction of the variance of the one-regime model fitted to the same sample. It is used by both estimation methods. Default is \code{0.01}; \code{0} means no floor; the value must be at most \code{1}. With one series, every regime variance is at least \code{variance_constraint} times the one-regime variance (so a regime standard deviation is at least 10\% of the one-regime standard deviation by default). With several series see \code{variance_constraint_rule}.
#'    The floor is needed because the likelihood of a Gaussian mixture or Markov switching model is unbounded: a regime variance driven to zero on a few observations sends the likelihood to infinity, so the unconstrained maximum likelihood estimate does not exist (Kiefer and Wolfowitz, 1956; Day, 1969; Hamilton, 1994, p. 689). Bounding the regime variances restores a well-defined maximizer (Hathaway, 1985, 1986, who bounds the ratios of the component scales); the data-dependent form used here follows Kasahara and Shimotsu (2018), on the variance scale.
#'    Under \code{method = "EM"} a variance update that falls outside the bounds is set to the nearest bound in each iteration, which is the exact maximization of that step subject to the bounds; under \code{method = "MLE"} the bounds are inequality constraints of the optimizer. Fitted variances that end at the floor are reported in \code{sigma_floor_binding} and their standard errors are \code{NA} (they are estimates at a bound). The floor itself is returned in \code{sigma_floor}: a number with one series, and with several series under the default rule the matrix \code{variance_constraint * S}, where \code{S} is the covariance matrix of the one-regime model.
#'  \item variance_constraint_upp: Optional upper bound (ceiling) on the regime variances, as a multiple of the variance of the one-regime model fitted to the same sample. Default is \code{NULL} (no ceiling). The value must be at least \code{1} and larger than \code{variance_constraint}. A ceiling is not needed to estimate a model; set one only when a procedure you use requires the variances to be bounded above.
#'    Choosing the value: if the least frequent regime occurs a share \code{w} of the time, its variance at the true parameter values is at most about \code{1/w} times the one-regime variance, so the ceiling should be several times larger than \code{1/w} (a ceiling of \code{10} is safe only if every regime holds well over 10\% of the sample; a smaller ceiling cuts off a rare regime with a large variance).
#'    Fitted variances that end at the ceiling are reported in \code{sigma_ceiling_binding} and their standard errors are \code{NA}. The ceiling itself is returned in \code{sigma_ceiling} (\code{Inf} when there is none). With several series a ceiling requires \code{variance_constraint_rule = "relative"}.
#'  \item variance_constraint_rule: Form of the bounds when there are several series; it has no effect with one series. With \code{S} the covariance matrix of the one-regime model and \code{Sigma} a regime covariance matrix: \code{"relative"} (default) requires \code{Sigma - variance_constraint * S} to be positive semidefinite, and \code{variance_constraint_upp * S - Sigma} to be positive semidefinite when a ceiling is set.
#'    In words: for every combination of the series, the variance of that combination in each regime is at least \code{variance_constraint} times (and at most \code{variance_constraint_upp} times) its variance in the one-regime model. These bounds do not depend on the units in which the series are measured, like the multivariate condition of Hathaway (1985); the estimates then do not depend on the units either, up to the convergence tolerance of the estimation (\code{ltol}, \code{thtol}).
#'    \code{"trace"} requires the smallest eigenvalue of \code{Sigma} to be at least \code{variance_constraint * trace(S)/q}. It depends on the units of the series (a series measured on a much smaller scale than the others is then held far above its own variance) and it has no ceiling.
#'  \item em_variance_constraint: Earlier name of \code{variance_constraint}; still accepted, and read only when \code{method = "EM"}. \code{0} or a negative value means no floor (\code{variance_constraint} itself may not be negative).
#'  \item transition_constraint: Double bounding the transition probabilities away from 0 and 1 during
#'    estimation: \code{p_ij >= transition_constraint} for every entry of the transition matrix. Because the
#'    columns sum to 1, this also bounds every entry from above: each entry is at most \code{1 -
#'    (k-1)*transition_constraint}, so at \code{k > 2} choose the bound with this cap in mind (a bound of 0.05
#'    caps the diagonal entries at 0.90 for \code{k = 3}). It must be less than \code{1/k} (otherwise no
#'    transition matrix satisfies it, which is an error); \code{0} (the default) means no bound, and a negative
#'    value is an error. The bound applies under both estimation methods. With \code{method = "EM"} the constrained
#'    update of the transition matrix is the exact maximizer of the expected complete-data log-likelihood over the
#'    bounded set (a water-filling solution), so the monotone-ascent property of the EM algorithm is preserved
#'    (Kim and Taylor, 1995), and starting values are projected onto the bounded set. With \code{method = "MLE"}
#'    the bound is imposed as lower limits on the transition probabilities in the optimizer, combined with any
#'    limits given in \code{mle_theta_low}. Intended for procedures whose theory requires transition probabilities
#'    bounded away from 0 and 1 (Kasahara and Shimotsu, 2018; Qu and Zhuo, 2021; Rodriguez-Rondon and Dufour,
#'    2026). Fitted entries at the bound are reported in \code{P_constraint_binding} and have no standard error
#'    (\code{NA}; see \code{\link{thetaSE}}). In the testing functions the same bound can be set for the null and
#'    the alternative model through \code{transition_constraint_h0} and \code{transition_constraint_h1} (see
#'    \code{\link{LMCLRTest}}).
#'  \item em_transition_constraint: Earlier name of \code{transition_constraint}, still accepted with the same
#'    meaning (it applies under both estimation methods). Supply one of the two names; supplying both with
#'    different values is an error. The fitted model reports the bound in force under both names, in its outputs
#'    and in its stored \code{control}; when reusing that stored control with a different bound, change both names
#'    or remove one.
#'  \item method: string determining which method to use. Options are \code{'EM'} for EM algorithm or \code{'MLE'} for Maximum Likelihood Estimation. Default is \code{'EM'}. Any other value is an error.
#'  \item maxit: integer determining the maximum number of EM iterations.
#'  \item thtol: double determining the convergence criterion for the relative change in the parameter estimates \code{theta} between iterations (used when \code{conv} is \code{"theta"}, \code{"both"}, or \code{"both-A"}). Default is \code{1e-6}.
#'  \item ltol: double determining the convergence criterion for the relative change in the log-likelihood between iterations (used when \code{conv} is \code{"loglik"}, \code{"both"}, \code{"loglik-A"}, or \code{"both-A"}). Default is \code{1e-7}.
#'  \item conv: string determining the EM convergence criterion. \code{"loglik"} (the default) stops on the relative change in the log-likelihood; \code{"theta"} stops on the relative change in the parameters (the convention of Hamilton, 1994); \code{"both"} requires both, following Krolzig (1997); \code{"loglik-A"} and \code{"both-A"} replace the log-likelihood test with the Aitken-accelerated criterion of Bohning et al. (1994) and McLachlan and Krishnan (2008). Default is \code{"loglik"}.
#'  \item em_best_iterate: Boolean. If \code{TRUE} (the default), the EM returns the iterate with the highest log-likelihood visited along the iteration path, with the smoothed probabilities, residuals, and log-likelihood evaluated at that iterate. The filter is initialized at the ergodic distribution implied by the transition matrix, whose dependence on the transition probabilities the EM update does not account for, so individual iterations can reduce the log-likelihood slightly; this option makes the returned fit the best one visited. If \code{FALSE}, the final iterate is returned. The output element \code{descents} reports the number of likelihood decreases observed along the path.
#'  \item maxit_converge: integer determining the maximum number of initial values attempted until solution is finite. For example, if parameters in \code{theta} or \code{logLike} are \code{NaN} another set of initial values (up to \code{maxit_converge}) is attempted until finite values are returned. This does not occur frequently for most types of data but may be useful in some cases. Once finite values are obtained, this counts as one iteration towards \code{use_diff_init}. Default is \code{10}.
#'  \item use_diff_init: integer determining how many different initial values to try (that do not return \code{NaN}; see \code{maxit_converge}). Default is \code{1}.
#'  \item mle_variance_constraint: Earlier name of \code{variance_constraint}; still accepted, and read only when \code{method = "MLE"}. A negative value removes every restriction on the variances under that method (\code{variance_constraint} itself may not be negative).
#'  \item mle_theta_low: Vector with lower bounds on parameters (Used only if method = "MLE"). Default is \code{NULL}.
#'  \item mle_theta_upp: Vector with upper bounds on parameters (Used only if method = "MLE"). Default is \code{NULL}.
#' }
#' 
#' @return List of class \code{HMmdl} (\code{S3} object) with model attributes including:
#' \itemize{
#'   \item y: a \code{(T x q)} matrix of observations.
#'   \item fitted: a \code{(T x q)} matrix of fitted values.
#'   \item resid: a \code{(T x q)} matrix of residuals.
#'   \item mu: a \code{(k x q)} matrix of estimated means of each process.
#'   \item beta: if \code{q=1}, this is a \code{((1 + qz) x k)} matrix of estimated coefficients. If \code{q>1}, this is a list containing \code{k} separate \code{((1 + qz) x q)} matrix of estimated coefficients for each regime.  
#'   \item betaZ: a \code{(qz x q)} matrix of estimated exogenous regressor coefficients.
#'   \item intercept: a \code{(k x q)} matrix of estimated intercept of each process. If Z is Null, this is the same as mu.
#'   \item stdev: If \code{q=1}, this is a \code{(k x 1)} matrix with estimated standard deviations. If \code{q>1}, this is a List with \code{k} \code{(q x q)} matrices with estimated standard deviation on the diagonal.
#'   \item sigma: If \code{q=1}, this is a List with \code{k} \code{(1 x 1)} matrices with the variances. If \code{q>1}, this is a List with \code{k} \code{(q x q)} estimated covariance matrix.
#'   \item theta: vector containing: the means (\code{q} entries per regime, regime by regime; one set when \code{msmu=FALSE}), \code{betaZ} (if Z is provided), \code{vech(sigma)} for each regime (one when \code{msvar=FALSE}), and \code{vec(P)} (the transition matrix, column by column).
#'   \item theta_mu_ind: vector indicating location of mean with \code{1} and \code{0} otherwise.
#'   \item theta_sig_ind: vector indicating location of variance and covariances with \code{1} and \code{0} otherwise.
#'   \item theta_var_ind: vector indicating location of variances with \code{1} and \code{0} otherwise.
#'   \item theta_P_ind: vector indicating location of transition matrix elements with \code{1} and \code{0} otherwise.
#'   \item n: number of observations (same as \code{T}).
#'   \item q: number of series.
#'   \item k: number of regimes in estimated model.
#'   \item P: a \code{(k x k)} transition matrix.
#'   \item pinf: a \code{(k x 1)} vector with limiting probabilities of each regime.
#'   \item St: a \code{(T x k)} matrix with smoothed probabilities of each regime at each time \code{t}.
#'   \item regime_empty: Logical vector of length \code{k}: \code{TRUE} for a regime whose smoothed probabilities sum to less than \code{1e-6} times the number of observations, that is, a regime to which the fit assigns essentially no observations. The fit then uses fewer regimes than \code{k}, although it can report \code{converged = TRUE}. The EM algorithm does not update the mean, the variance or the transition probabilities of such a regime: they keep the values they had when the regime emptied, so they are not estimates.
#'   \item deltath: double with the maximum relative change in vector \code{theta} on the last iteration.
#'   \item iterations: number of EM iterations performed to achieve convergence (if less than \code{maxit}).
#'   \item converged: Boolean. \code{TRUE} if the \code{conv} convergence criterion was met before \code{maxit} iterations, \code{FALSE} otherwise.
#'   \item theta_0: vector of initial values used.
#'   \item init_used: number of different initial values used to get a finite solution. See description of input \code{maxit_converge}.
#'   \item msmu: Boolean. If \code{TRUE} model was estimated with switch in mean. If \code{FALSE} model was estimated with constant mean.
#'   \item msvar: Boolean. If \code{TRUE} model was estimated with switch in variance. If \code{FALSE} model was estimated with constant variance.
#'   \item control: List with model options used.
#'   \item logLike: log-likelihood.
#'   \item AIC: Akaike information criterion.
#'   \item BIC: Bayesian (Schwarz) information criterion.
#'   \item Hess: Hessian of the log-likelihood with respect to the free parameters (see \code{\link{thetaSE}}), approximated using \code{\link[numDeriv]{hessian}}. Only returned if \code{getSE=TRUE}.
#'   \item info_mat: Covariance matrix of \code{theta} (despite its name, not the information matrix), obtained from \code{Hess} (see \code{\link{thetaSE}}); \code{NA} for parameters without a standard error. Only returned if \code{getSE=TRUE}.
#'   \item se_status: \code{"regular"}, \code{"flat"} (the likelihood is flat in some direction: the parameters involved are not identified and have \code{NA}), \code{"not_maximum"} (the reported point is not a local maximum: all \code{NA}) or \code{"nonfinite"} (the log-likelihood could not be evaluated near the estimate: all \code{NA}). See \code{\link{thetaSE}}. Only returned if \code{getSE=TRUE}.
#'   \item se_fixed: Logical vector, \code{TRUE} for parameters estimated at a bound (a variance at the floor or at the ceiling, a transition probability at a user bound or within \code{1/n} of 0 or 1, with \code{n} the number of observations, the autoregressive coefficients when \code{stationarity_constraint} is binding). These have no standard error, and the standard errors of the other parameters are computed as if they were known (see \code{\link{thetaSE}}). Only returned if \code{getSE=TRUE}.
#'   \item nearPD_used: Deprecated; always \code{FALSE} (no repair of the Hessian is performed). Only returned if \code{getSE=TRUE}.
#'   \item theta_se: standard errors of parameters in \code{theta}.  Only returned if \code{getSE=TRUE}.
#'   \item trace: List with Lists of estimation output for each initial value used due to \code{use_diff_init > 1}.
#' }
#' 
#' @references Dempster, A. P., N. M. Laird, and D. B. Rubin. 1977. “Maximum Likelihood from Incomplete Data via the EM Algorithm.” \emph{Journal of the Royal Statistical Society}. Series B 39 (1): 1–38..
#' @references Böhning, D., E. Dietz, R. Schaub, P. Schlattmann, and B. G. Lindsay. 1994. “The distribution of the likelihood ratio for mixtures of densities from the one-parameter exponential family.” \emph{Annals of the Institute of Statistical Mathematics} 46 (2): 373–388.
#' @references McLachlan, G. J., and T. Krishnan. 2008. \emph{The EM Algorithm and Extensions}. 2nd ed. Hoboken, New Jersey: John Wiley & Sons.
#' @references Hamilton, James D. 1990. “Analysis of time series subject to changes in regime.” \emph{Journal of econometrics}, 45 (1-2): 39–70.
#' @references Krolzig, Hans-Martin. 1997. “The markov-switching vector autoregressive model.”. Springer.
#' 
#' @seealso \code{\link{Nmdl}}
#' @example /inst/examples/HMmdl_examples.R
#' @export
HMmdl <- function(Y, k, Z = NULL, control = list()){
  # ----- Set control values
  con <- list(getSE = TRUE,
              se_method = "hessian",
              msmu = TRUE,
              msvar = TRUE,
              init_theta = NULL,
              init_theta_extra = NULL,
              em_variance_constraint = 0.01,
              variance_constraint = NULL,
              variance_constraint_upp = NULL,
              variance_constraint_rule = "relative",
              em_transition_constraint = 0,
              transition_constraint = 0,
              init_method = NULL,
              method = "EM",
              maxit = 1000,
              thtol = 1.e-6,
              ltol = 1.e-7,
              conv = "loglik",
              em_best_iterate = TRUE,
              maxit_converge = 10,
              use_diff_init = 1,
              mle_variance_constraint = 0.01,
              mle_theta_low = NULL,
              mle_theta_upp = NULL)
  # ----- Perform some checks for controls
  # The stationarity margin forwarded by the testing functions has nothing to
  # constrain in a hidden Markov model (no autoregressive block): recognized
  # and ignored so a shared control list does not warn.
  # 'Z' is accepted in control because a fitted model stores the regressors
  # there; the argument Z is what is used (it replaces the entry below).
  nmsC <- c(names(con), "stationarity_constraint", "Z")
  con[(namc <- names(control))] <- control
  if(length(noNms <- namc[!namc %in% nmsC])){
    warning("unknown names in control: ", paste(noNms,collapse=", "))
  }
  con$method <- .validate_method(con[["method"]], "HMmdl")
  # 'variance_constraint' and its earlier names 'em_variance_constraint' and
  # 'mle_variance_constraint' are brought to one value, stored under the three
  # names; different values are an error, and a negative earlier name (no
  # floor) is kept under that name only (see .resolve_variance_constraint())
  con <- .resolve_variance_constraint(con, namc, "HMmdl")
  con[names(con) == "stationarity_constraint"] <- NULL
  if (k<2){
    stop("value for 'k' must be greater than or equal to 2.")
  }
  con$Z = Z
  # ----- Settings of the estimation routines
  con$conv <- match.arg(con$conv, c("theta", "loglik", "both", "loglik-A", "both-A"))
  .validate_count(con[["use_diff_init"]], "use_diff_init", "HMmdl")
  .validate_count(con[["maxit_converge"]], "maxit_converge", "HMmdl")
  optim_options <- list(maxit = con$maxit, thtol = con$thtol, ltol = con$ltol, conv = con$conv,
                        em_best_iterate = con$em_best_iterate)
  # ----- One-regime fit of the same data. It has two roles. Its estimates
  # centre and scale the random starting values of the means and variances,
  # give the starting autoregressive and regressor coefficients, and are the
  # reference of the variance constraint. And its list (data, dimensions) is the object passed to
  # the estimation routines; the settings they read are added to it below
  # (msmu, msvar, exog, sigma_con, sigma_floor, P_bound, and under MLE
  # mle_variance_constraint).
  init_control <- list(const = TRUE, getSE = FALSE)
  init_mdl <- .fit_one_regime(Nmdl(Y, Z, init_control), "HMmdl", NCOL(Y))
  init_mdl$msmu <- con$msmu
  init_mdl$msvar <- con$msvar
  init_mdl$exog <- (!is.null(Z))
  # ----- Variance constraint, with c = variance_constraint (the floor) and
  # K = variance_constraint_upp (the ceiling, if set): every regime variance is
  # kept at or above c times the variance of the one-regime fit of this sample
  # and at or below K times it. For several series, under the default
  # "relative" rule c Sigma_lin <= Sigma_j <= K Sigma_lin, and under "trace" the
  # smallest eigenvalue of Sigma_j is at least c tr(Sigma_lin)/q (see
  # .sigma_constraint()). The floor rules out the degenerate fits in which a
  # regime variance collapses to zero and the likelihood is unbounded; the
  # estimator is constrained maximum likelihood.
  # 'sigma_con' holds the whole constraint and is what the estimation routines
  # read. 'sigma_floor' repeats the floor as one number (0 under the "relative"
  # rule with several series, where the floor is a matrix) for code that
  # receives a model list without 'sigma_con'. The output entry of the same
  # name, set further below, is the floor as reported to the user.
  init_mdl$sigma_con <- .sigma_constraint(init_mdl$sigma, con, "HMmdl")
  init_mdl$sigma_floor <- if (init_mdl$sigma_con$rel) 0 else init_mdl$sigma_con$lo
  # ----- Transition-probability bound: p_ij >= eps, with eps given by the
  # control transition_constraint (or its earlier name em_transition_constraint);
  # an absolute probability, 0 disables. Imposed by the EM M-step or, under
  # MLE, as lower limits in the optimizer. eps must be less than 1/k.
  con <- .resolve_transition_constraint(con, namc, "HMmdl", k)
  init_mdl$P_bound <- if (isTRUE(con$em_transition_constraint > 0)) con$em_transition_constraint else 0
  .validate_switching(k, con$msmu, con$msvar)
  if (!is.null(con$init_theta)){
    .validate_init_theta(con$init_theta, k, init_mdl$q, init_mdl$p,
                         if (is.null(init_mdl$Z)) 0L else ncol(init_mdl$Z),
                         con$msmu, con$msvar)
  }
  # ----- Extra starting values given by the caller (for example the warm
  # starts: the fitted null model written in the parameter space of the larger
  # model). They are tried before the random
  # starting values and compete with them on the log-likelihood (see
  # .fit_from_starts()). A single vector is put in a list; vectors with entries
  # that are not finite are dropped.
  if (!is.null(con$init_theta_extra) && !is.list(con$init_theta_extra)){
    con$init_theta_extra <- list(con$init_theta_extra)
  }
  con$init_theta_extra <- Filter(function(th) all(is.finite(th)), con$init_theta_extra)
  # ----- Settings read only by the MLE routine
  if (con$method=="MLE"){
    optim_options$mle_theta_low <- con$mle_theta_low
    optim_options$mle_theta_upp <- con$mle_theta_upp
    init_mdl$mle_variance_constraint <- con$mle_variance_constraint
  }
  output_all <- list()
  if (is.null(con$init_theta)==TRUE){
    # ----- Estimate from the extra starting values and from 'use_diff_init'
    # random ones, and keep the fit with the highest log-likelihood
    fit_start <- if (con$method=="EM") function(theta_0) HMmdl_em(theta_0, init_mdl, k, optim_options)
                 else function(theta_0) HMmdl_mle(theta_0, init_mdl, k, optim_options)
    fits <- .fit_from_starts(con$init_theta_extra, con$use_diff_init, con$maxit_converge, con$method,
                             draw_start = function() initVals_HMmdl(init_mdl, k), fit_start = fit_start)
    output <- fits$best
    output_all <- fits$all
  }else{
    # ----- Estimate from the starting values provided
    if (con$method=="EM"){
      output <- HMmdl_em(con$init_theta, init_mdl, k, optim_options)
    }else if (con$method=="MLE"){
      output <- HMmdl_mle(con$init_theta, init_mdl, k, optim_options)
    }
    output$theta_0 <- con$init_theta
    output$init_used <- 1
  }
  # Without regressors the estimation routines return a placeholder for the
  # regressor coefficients; it is dropped, otherwise the parameter index
  # vectors built below are too long and shifted.
  if (is.null(Z)){
    output$betaZ <- NULL
    output_all <- lapply(output_all, function(fit){ fit$betaZ <- NULL; fit })
  }
  # ----- Obtain variables of interest
  q <- ncol(Y)
  if (is.null(output$mu)) {
    stop("HMmdl estimation failed for every starting value (each start exhausted 'maxit_converge' attempts). ",
         "Verify the data or increase 'use_diff_init'/'maxit_converge'.")
  }
  # The regime means are read from the first block of theta, as mdledit()
  # does: one row per regime; a common mean is the same row repeated.
  # Intercept of each regime: the mean minus the regressor term at the mean of
  # the regressors.
  mu_kq  <- .theta_mu_kq(output$theta, k, q, con$msmu)
  inter  <- mu_kq
  if (!is.null(Z)){
    inter <- mu_kq - matrix(1,k,1)%*%(matrix(colMeans(Z),1,ncol(Z))%*%output$betaZ)
  }
  if (q>1){
    beta <- list()
    stdev <- list()
    for(xk in 1:k){
      if (!is.null(Z)){
        beta[[xk]] <- rbind(inter[xk,,drop=F],output$betaZ)
      }else{
        beta[[xk]] <- inter[xk,,drop=F]
      }
      stdev[[xk]] = diag(sqrt(diag(output$sigma[[xk]])))
    }  
  }else{
    stdev <- sqrt(as.matrix(unlist(output$sigma)))
    if (!is.null(Z)){
      beta <- rbind(t(inter),output$betaZ%*%matrix(1,1,k))
    }else{
      beta <- t(inter)
    }
  }
  # Position indicators: 0/1 vectors of the length of theta, one per group of
  # parameters. theta is ordered: means by regime, regressor coefficients
  # (if any), covariance entries by regime (lower triangle), transition matrix
  # by column.
  # Column j of the transition matrix holds the probabilities of moving from
  # regime j and sums to 1.
  # A block that does not switch has the size of one regime. 'beta' marks every
  # parameter other than the covariance entries and the transition
  # probabilities, 'sig' all covariance entries and 'var' the variances among
  # them.
  Nsig <- (q*(q+1))/2
  theta_beta_ind  <- c(rep(1, length(output$theta) - (Nsig + Nsig*(con$msvar*(k-1)) + k*k)), rep(0,Nsig + Nsig*(con$msvar*(k-1)) + k*k))
  theta_mu_ind    <- c(rep(1, q + q*(k-1)*con$msmu), rep(0, length(output$theta) - (q + q*(k-1)*con$msmu)))
  theta_x_ind     <- c(rep(0, q + q*(k-1)*con$msmu), rep(1,length(output$betaZ)), rep(0, length(output$theta) - (q + q*(k-1)*con$msmu) -length(output$betaZ)))
  theta_sig_ind   <- c(rep(0, q + q*(k-1)*con$msmu + length(output$betaZ)), rep(1, Nsig + Nsig*(k-1)*con$msvar), rep(0, k*k))
  theta_var_ind   <- c(rep(0, q + q*(k-1)*con$msmu + length(output$betaZ)), rep(t(covar_vech(diag(q))), 1+(k-1)*con$msvar), rep(0, k*k))
  theta_P_ind     <- c(rep(0, length(output$theta) - (k*k)), rep(1, k*k))
  # a common mean is reported with one row per regime (the same row repeated),
  # whatever shape the estimation routine returned
  if (con$msmu==FALSE){
    output$mu     <- .theta_mu_kq(output$theta, k, q, con$msmu)
  }
  # ----- Output
  out <- list(y = init_mdl$y, Z = Z, resid = output$resid, 
              mu = output$mu, intercept = inter, betaZ = output$betaZ, beta = beta,
              stdev = stdev, sigma = output$sigma, theta = output$theta, 
              theta_mu_ind = theta_mu_ind, theta_x_ind = theta_x_ind, theta_beta_ind = theta_beta_ind,
              theta_sig_ind = theta_sig_ind, theta_var_ind = theta_var_ind, theta_P_ind = theta_P_ind, 
              n = init_mdl$n, q = q, p = 0, k = k, control = con,
              P = output$P, pinf = output$pinf, St = output$St, logLike = output$logLike,  
              deltath = output$deltath, iterations = output$iterations, converged = output$converged, descents = output$descents, convergence_code = output$convergence_code, theta_0 = output$theta_0,
              init_used = output$init_used, msmu = con$msmu, msvar = con$msvar, exog = (!is.null(Z)))
  # Define class
  class(out) <- "HMmdl"
  # other output
  out$fitted  <- stats::fitted(out)
  out$AIC     <- stats::AIC(out)
  out$BIC     <- stats::BIC(out)
  # names of the entries of theta
  if (q>1){
    mu_n_tmp <- expand.grid((1:q),(1:k))
    sig_n_tmp <- expand.grid(covar_vech(t(matrix(as.double(sapply((1:q),  function(x) paste0(x, (1:q)))), q,q))),(1:k))
    if (is.null(Z)){
      names(out$theta) <- c(if (con$msmu==TRUE) paste0("mu_",mu_n_tmp[,1],",",mu_n_tmp[,2]) else  paste0("mu_",(1:q)),
                            if (con$msvar==TRUE) paste0("sig_",sig_n_tmp[,1],",",sig_n_tmp[,2]) else paste0("sig_",covar_vech(t(matrix(as.double(sapply((1:q),  function(x) paste0(x, (1:q)))), q,q)))),
                            paste0("p_",c(sapply((1:k),  function(x) paste0(x, (1:k)) ))))  
    }else{
      betaZ_n_tmp <- expand.grid(1:ncol(Z),1:q)  
      names(out$theta) <- c(if (con$msmu==TRUE) paste0("mu_",mu_n_tmp[,1],",",mu_n_tmp[,2]) else  paste0("mu_",(1:q)),
                            paste0("x_",paste0(betaZ_n_tmp[,1],",",betaZ_n_tmp[,2])),
                            if (con$msvar==TRUE) paste0("sig_",sig_n_tmp[,1],",",sig_n_tmp[,2]) else paste0("sig_",covar_vech(t(matrix(as.double(sapply((1:q),  function(x) paste0(x, (1:q)))), q,q)))),
                            paste0("p_",c(sapply((1:k),  function(x) paste0(x, (1:k)) ))))  
      
    }
  }else if (q==1){
    if (is.null(Z)){
      names(out$theta) <- c(if (con$msmu==TRUE) paste0("mu_", (1:k)) else "mu",
                            if (con$msvar==TRUE) paste0("sig_", (1:k)) else "sig",
                            paste0("p_",c(sapply((1:k),  function(x) paste0(x, (1:k)) ))))
    }else{
      names(out$theta) <- c(if (con$msmu==TRUE) paste0("mu_", (1:k)) else "mu",
                            paste0("x_",1:length(out$betaZ)),
                            if (con$msvar==TRUE) paste0("sig_", (1:k)) else "sig",
                            paste0("p_",c(sapply((1:k),  function(x) paste0(x, (1:k)) ))))
    }
  }
  # ----- Variance constraint: the settings, the bounds, and the regimes at a bound
  out$em_variance_constraint <- con$em_variance_constraint
  # (assigned as list elements so that the names exist even when a value is NULL)
  out["variance_constraint"] <- list(con[["variance_constraint"]])
  out["variance_constraint_upp"] <- list(con[["variance_constraint_upp"]])
  out$variance_constraint_rule <- con$variance_constraint_rule
  out$sigma_con <- init_mdl$sigma_con
  out$sigma_floor <- .sigma_bound_value(init_mdl$sigma_con, "floor")
  out$sigma_floor_binding <- .sigma_bound_binding(out$sigma, init_mdl$sigma_con, "floor")
  out$sigma_ceiling <- .sigma_bound_value(init_mdl$sigma_con, "ceiling")
  out$sigma_ceiling_binding <- .sigma_bound_binding(out$sigma, init_mdl$sigma_con, "ceiling")
  # ----- Regimes left without observations (see .regime_empty())
  out$regime_empty <- .regime_empty(out$St)
  out$em_transition_constraint <- con$em_transition_constraint
  out$transition_constraint <- con$transition_constraint
  out$P_constraint_binding <- .P_bound_binding(out$P, init_mdl$P_bound)
  if (con$getSE==TRUE){
    # Parameters at a binding constraint (variance floor, transition bound,
    # stationarity margin) are held fixed inside .compute_se(): they get NA and
    # the other standard errors are those of the model with them fixed.
    out <- .compute_se(out, if (identical(con$se_method, "louis")) "louis" else "hessian")
  }
  # the fits from all starting values (none with 'init_theta', which is one fit)
  if (is.null(con$init_theta)){
    out$trace <- output_all
  }
  return(out)
}



#' @title Markov-switching autoregressive model 
#' 
#' @description This function estimates a Markov-switching autoregressive model
#' 
#' @param Y (T x 1) vector with observational data. 
#' @param p integer for the number of lags to use in estimation. Must be greater than or equal to \code{1}. 
#' @param k integer for the number of regimes to use in estimation. Must be greater than or equal to \code{2}.
#' @param control List with model options including:
#' \itemize{
#'  \item getSE: Boolean. If \code{TRUE} standard errors are computed and returned. If \code{FALSE} standard errors are not computed. Default is \code{TRUE}.
#'  \item se_method: String determining the standard-error method. Options are \code{"hessian"} (default; see \code{\link{thetaSE}}) and \code{"louis"}: the standard errors one would have if the regimes were observed, which are usually smaller than the Hessian-based ones (in theory never larger); use them only as a diagnostic (see \code{\link{thetaSE_louis}}).
#'  \item msmu: Boolean. If \code{TRUE} model is estimated with switch in mean. If \code{FALSE} model is estimated with constant mean. Default is \code{TRUE}.
#'  \item msvar: Boolean. If \code{TRUE} model is estimated with switch in variance. If \code{FALSE} model is estimated with constant variance. Default is \code{TRUE}.
#'  \item init_theta: vector of initial values, in the order and with the length of \code{theta} (see \code{theta} under Value). This is optional. Default is \code{NULL}, in which case \code{\link{initVals_MSARmdl}} is used to generate initial values. The last \code{k*k} entries must be \code{vec(P)} (column-major) with entries in [0,1] and columns summing to 1; invalid values raise an error.
#'  \item init_theta_extra: List of additional deterministic starting vectors (same parameter ordering as \code{theta}) that are attempted first and compete with the \code{use_diff_init} random starts on log-likelihood (used internally by the Monte Carlo LR tests for warm starts; see \code{\link{warmstart_theta}}). Unlike \code{init_theta}, these do not bypass the multi-start search. Non-finite vectors are dropped; a wrong-length vector falls back to a random start. Default is \code{NULL}.
#'  \item init_method: Passive marker used by the Monte Carlo LR testing functions (\code{"warmstart"} or \code{"random"}); it has no effect on direct estimation. Default is \code{NULL}.
#'  \item variance_constraint: Lower bound (floor) on the regime variances, as a fraction of the variance of the one-regime model fitted to the same sample. It is used by both estimation methods. Default is \code{0.01}; \code{0} means no floor; the value must be at most \code{1}. With one series, every regime variance is at least \code{variance_constraint} times the one-regime variance (so a regime standard deviation is at least 10\% of the one-regime standard deviation by default). With several series see \code{variance_constraint_rule}.
#'    The floor is needed because the likelihood of a Gaussian mixture or Markov switching model is unbounded: a regime variance driven to zero on a few observations sends the likelihood to infinity, so the unconstrained maximum likelihood estimate does not exist (Kiefer and Wolfowitz, 1956; Day, 1969; Hamilton, 1994, p. 689). Bounding the regime variances restores a well-defined maximizer (Hathaway, 1985, 1986, who bounds the ratios of the component scales); the data-dependent form used here follows Kasahara and Shimotsu (2018), on the variance scale.
#'    Under \code{method = "EM"} a variance update that falls outside the bounds is set to the nearest bound in each iteration, which is the exact maximization of that step subject to the bounds; under \code{method = "MLE"} the bounds are inequality constraints of the optimizer. Fitted variances that end at the floor are reported in \code{sigma_floor_binding} and their standard errors are \code{NA} (they are estimates at a bound). The floor itself is returned in \code{sigma_floor}: a number with one series, and with several series under the default rule the matrix \code{variance_constraint * S}, where \code{S} is the covariance matrix of the one-regime model.
#'  \item variance_constraint_upp: Optional upper bound (ceiling) on the regime variances, as a multiple of the variance of the one-regime model fitted to the same sample. Default is \code{NULL} (no ceiling). The value must be at least \code{1} and larger than \code{variance_constraint}. A ceiling is not needed to estimate a model; set one only when a procedure you use requires the variances to be bounded above.
#'    Choosing the value: if the least frequent regime occurs a share \code{w} of the time, its variance at the true parameter values is at most about \code{1/w} times the one-regime variance, so the ceiling should be several times larger than \code{1/w} (a ceiling of \code{10} is safe only if every regime holds well over 10\% of the sample; a smaller ceiling cuts off a rare regime with a large variance).
#'    Fitted variances that end at the ceiling are reported in \code{sigma_ceiling_binding} and their standard errors are \code{NA}. The ceiling itself is returned in \code{sigma_ceiling} (\code{Inf} when there is none). With several series a ceiling requires \code{variance_constraint_rule = "relative"}.
#'  \item variance_constraint_rule: Form of the bounds when there are several series; it has no effect with one series. With \code{S} the covariance matrix of the one-regime model and \code{Sigma} a regime covariance matrix: \code{"relative"} (default) requires \code{Sigma - variance_constraint * S} to be positive semidefinite, and \code{variance_constraint_upp * S - Sigma} to be positive semidefinite when a ceiling is set.
#'    In words: for every combination of the series, the variance of that combination in each regime is at least \code{variance_constraint} times (and at most \code{variance_constraint_upp} times) its variance in the one-regime model. These bounds do not depend on the units in which the series are measured, like the multivariate condition of Hathaway (1985); the estimates then do not depend on the units either, up to the convergence tolerance of the estimation (\code{ltol}, \code{thtol}).
#'    \code{"trace"} requires the smallest eigenvalue of \code{Sigma} to be at least \code{variance_constraint * trace(S)/q}. It depends on the units of the series (a series measured on a much smaller scale than the others is then held far above its own variance) and it has no ceiling.
#'  \item em_variance_constraint: Earlier name of \code{variance_constraint}; still accepted, and read only when \code{method = "EM"}. \code{0} or a negative value means no floor (\code{variance_constraint} itself may not be negative).
#'  \item transition_constraint: Double bounding the transition probabilities away from 0 and 1 during
#'    estimation: \code{p_ij >= transition_constraint} for every entry of the transition matrix. Because the
#'    columns sum to 1, this also bounds every entry from above: each entry is at most \code{1 -
#'    (k-1)*transition_constraint}, so at \code{k > 2} choose the bound with this cap in mind (a bound of 0.05
#'    caps the diagonal entries at 0.90 for \code{k = 3}). It must be less than \code{1/k} (otherwise no
#'    transition matrix satisfies it, which is an error); \code{0} (the default) means no bound, and a negative
#'    value is an error. The bound applies under both estimation methods. With \code{method = "EM"} the constrained
#'    update of the transition matrix is the exact maximizer of the expected complete-data log-likelihood over the
#'    bounded set (a water-filling solution), so the monotone-ascent property of the EM algorithm is preserved
#'    (Kim and Taylor, 1995), and starting values are projected onto the bounded set. With \code{method = "MLE"}
#'    the bound is imposed as lower limits on the transition probabilities in the optimizer, combined with any
#'    limits given in \code{mle_theta_low}. Intended for procedures whose theory requires transition probabilities
#'    bounded away from 0 and 1 (Kasahara and Shimotsu, 2018; Qu and Zhuo, 2021; Rodriguez-Rondon and Dufour,
#'    2026). Fitted entries at the bound are reported in \code{P_constraint_binding} and have no standard error
#'    (\code{NA}; see \code{\link{thetaSE}}). In the testing functions the same bound can be set for the null and
#'    the alternative model through \code{transition_constraint_h0} and \code{transition_constraint_h1} (see
#'    \code{\link{LMCLRTest}}).
#'  \item em_transition_constraint: Earlier name of \code{transition_constraint}, still accepted with the same
#'    meaning (it applies under both estimation methods). Supply one of the two names; supplying both with
#'    different values is an error. The fitted model reports the bound in force under both names, in its outputs
#'    and in its stored \code{control}; when reusing that stored control with a different bound, change both names
#'    or remove one.
#'  \item stationarity_constraint: Double giving a stationarity margin \code{delta} on the (common, non-switching) autoregressive coefficients: the fitted process satisfies companion spectral radius \code{<= 1 - delta}. \code{0} (the default) or a negative value disables the constraint and gives the unconstrained update, in which an autoregressive update that would make the process nonstationary is rejected and the previous value kept. At \code{p = 1} the constrained EM update is exact (the clip of the weighted-least-squares solve is the constrained maximizer of the expected complete-data log-likelihood, with the exogenous coefficients -- when present -- re-solved exactly at the clipped value); for \code{p >= 2} the update uses a root-scaling projection accepted only when it does not lower the M-step objective, so the autoregressive step never lowers the expected complete-data log-likelihood. Starting values are projected into
#'    the margin region when the constraint is enabled. Intended for comparability with procedures whose validity theory assumes stationarity, such as parametric bootstrap tests (Basawa, Mallik, McCormick, Reeves and Taylor, 1991); the Monte Carlo likelihood-ratio tests themselves do not require it. Distinct from \code{MMCLRTest}'s \code{stationary_constraint} (the search's stationarity penalty); \code{MMCLRTest} imposes the margin on its nuisance search set as well only when its control \code{box_match_constraints} is set to \code{TRUE}. A binding fit is flagged in \code{phi_constraint_binding} and the autoregressive block's standard errors are set to \code{NA}. For \code{method = "MLE"} the margin imposes the characteristic-root bound moduli \code{>= 1/(1 - delta)} whenever it is set (independently of \code{mle_stationary_constraint}), and a fit the solver leaves marginally outside the bound
#'    (its constraint tolerance) is projected onto it.
#'  \item method: string determining which method to use. Options are \code{'EM'} for EM algorithm or \code{'MLE'} for Maximum Likelihood Estimation.  Default is \code{'EM'}. Any other value is an error.
#'  \item maxit: integer determining the maximum number of EM iterations.
#'  \item thtol: double determining the convergence criterion for the relative change in the parameter estimates \code{theta} between iterations (used when \code{conv} is \code{"theta"}, \code{"both"}, or \code{"both-A"}). Default is \code{1e-6}.
#'  \item ltol: double determining the convergence criterion for the relative change in the log-likelihood between iterations (used when \code{conv} is \code{"loglik"}, \code{"both"}, \code{"loglik-A"}, or \code{"both-A"}). Default is \code{1e-7}.
#'  \item conv: string determining the EM convergence criterion. \code{"loglik"} (the default) stops on the relative change in the log-likelihood; \code{"theta"} stops on the relative change in the parameters (the convention of Hamilton, 1994); \code{"both"} requires both, following Krolzig (1997); \code{"loglik-A"} and \code{"both-A"} replace the log-likelihood test with the Aitken-accelerated criterion of Bohning et al. (1994) and McLachlan and Krishnan (2008). Default is \code{"loglik"}.
#'  \item em_best_iterate: Boolean. If \code{TRUE} (the default), the EM returns the iterate with the highest log-likelihood visited along the iteration path, with the smoothed probabilities, residuals, and log-likelihood evaluated at that iterate. The filter is initialized at the ergodic distribution implied by the transition matrix, whose dependence on the transition probabilities the EM update does not account for, so individual iterations can reduce the log-likelihood slightly; this option makes the returned fit the best one visited. If \code{FALSE}, the final iterate is returned. The output element \code{descents} reports the number of likelihood decreases observed along the path.
#'  \item maxit_converge: integer determining the maximum number of initial values attempted until solution is finite. For example, if parameters in \code{theta} or \code{logLike} are \code{NaN} another set of initial values (up to \code{maxit_converge}) is attempted until finite values are returned. This does not occur frequently for most types of data but may be useful in some cases. Once finite values are obtained, this counts as one iteration towards \code{use_diff_init}. Default is \code{10}.
#'  \item use_diff_init: integer determining how many different initial values to try (that do not return \code{NaN}; see \code{maxit_converge}). Default is \code{1}.
#'  \item mle_stationary_constraint: Boolean determining if only stationary solutions are considered (if \code{TRUE}) or not (if \code{FALSE}). Default is \code{TRUE}.
#'  \item mle_variance_constraint: Earlier name of \code{variance_constraint}; still accepted, and read only when \code{method = "MLE"}. A negative value removes every restriction on the variances under that method (\code{variance_constraint} itself may not be negative).
#'  \item mle_theta_low: Vector with lower bounds on parameters (Used only if method = "MLE"). Default is \code{NULL}.
#'  \item mle_theta_upp: Vector with upper bounds on parameters (Used only if method = "MLE"). Default is \code{NULL}.
#' }
#' 
#' @return List of class \code{MSARmdl} (\code{S3} object) with model attributes including:
#' \itemize{
#'   \item y: a \code{(T-p x 1)} matrix of observations (the first \code{p} are used as lags only).
#'   \item X: a \code{(T-p x p + const)} matrix of lagged observations with a leading column of \code{1}s.
#'   \item x: a \code{(T-p x p)} matrix of lagged observations.
#'   \item fitted: a \code{(T-p x 1)} matrix of fitted values.
#'   \item resid: a \code{(T-p x 1)} matrix of residuals.
#'   \item intercept: a \code{(k x 1)} vector of estimated intercepts of each process.
#'   \item mu: a \code{(k x 1)} vector of estimated means of each process.
#'   \item beta: a \code{((1 + p) x k)} matrix of estimated coefficients. 
#'   \item phi: estimates of autoregressive coefficients.
#'   \item stdev: a \code{(k x 1)} vector of estimated standard deviation of each process.
#'   \item sigma: a \code{(k x 1)} matrix with the estimated variance of each regime.
#'   \item theta: vector containing: the means (one per regime; one when \code{msmu=FALSE}), \code{phi}, the variances (one per regime; one when \code{msvar=FALSE}), and \code{vec(P)} (the transition matrix, column by column).
#'   \item theta_mu_ind: vector indicating location of mean with \code{1} and \code{0} otherwise.
#'   \item theta_sig_ind: vector indicating location of variances with \code{1} and \code{0} otherwise.
#'   \item theta_var_ind: vector indicating location of variances with \code{1} and \code{0} otherwise. This is the same as \code{theta_sig_ind} in \code{MSARmdl}.
#'   \item theta_P_ind: vector indicating location of transition matrix elements with \code{1} and \code{0} otherwise.
#'   \item stationary: Boolean indicating if process is stationary if \code{TRUE} or non-stationary if \code{FALSE}.
#'   \item n: number of observations used in the fit (\code{T-p}).
#'   \item p: number of autoregressive lags.
#'   \item q: number of series. This is always \code{1} in \code{MSARmdl}.
#'   \item k: number of regimes in estimated model.
#'   \item P: a \code{(k x k)} transition matrix.
#'   \item pinf: a \code{(k x 1)} vector with limiting probabilities of each regime.
#'   \item St: a \code{(T-p x k)} matrix with smoothed probabilities of each regime at each time \code{t}.
#'   \item regime_empty: Logical vector of length \code{k}: \code{TRUE} for a regime whose smoothed probabilities sum to less than \code{1e-6} times the number of observations, that is, a regime to which the fit assigns essentially no observations. The fit then uses fewer regimes than \code{k}, although it can report \code{converged = TRUE}. The EM algorithm does not update the variance or the transition probabilities of such a regime: they keep the values they had when the regime emptied, so they are not estimates. When the mean switches, the means of all regimes are solved jointly, and with an empty regime that system cannot be solved: the means of every regime, including the regimes in use, can then stay at their previous values. A fit with an empty regime should therefore be re-estimated with fewer regimes or other starting values.
#'   \item deltath: double with the maximum relative change in vector \code{theta} on the last iteration.
#'   \item iterations: number of EM iterations performed to achieve convergence (if less than \code{maxit}).
#'   \item converged: Boolean. \code{TRUE} if the \code{conv} convergence criterion was met before \code{maxit} iterations, \code{FALSE} otherwise.
#'   \item theta_0: vector of initial values used.
#'   \item init_used: number of different initial values used to get a finite solution. See description of input \code{maxit_converge}.
#'   \item msmu: Boolean. If \code{TRUE} model was estimated with switch in mean. If \code{FALSE} model was estimated with constant mean.
#'   \item msvar: Boolean. If \code{TRUE} model was estimated with switch in variance. If \code{FALSE} model was estimated with constant variance.
#'   \item control: List with model options used.
#'   \item logLike: log-likelihood.
#'   \item AIC: Akaike information criterion.
#'   \item BIC: Bayesian (Schwarz) information criterion.
#'   \item Hess: Hessian of the log-likelihood with respect to the free parameters (see \code{\link{thetaSE}}), approximated using \code{\link[numDeriv]{hessian}}. Only returned if \code{getSE=TRUE}.
#'   \item info_mat: Covariance matrix of \code{theta} (despite its name, not the information matrix), obtained from \code{Hess} (see \code{\link{thetaSE}}); \code{NA} for parameters without a standard error. Only returned if \code{getSE=TRUE}.
#'   \item se_status: \code{"regular"}, \code{"flat"} (the likelihood is flat in some direction: the parameters involved are not identified and have \code{NA}), \code{"not_maximum"} (the reported point is not a local maximum: all \code{NA}) or \code{"nonfinite"} (the log-likelihood could not be evaluated near the estimate: all \code{NA}). See \code{\link{thetaSE}}. Only returned if \code{getSE=TRUE}.
#'   \item se_fixed: Logical vector, \code{TRUE} for parameters estimated at a bound (a variance at the floor or at the ceiling, a transition probability at a user bound or within \code{1/n} of 0 or 1, with \code{n} the number of observations, the autoregressive coefficients when \code{stationarity_constraint} is binding). These have no standard error, and the standard errors of the other parameters are computed as if they were known (see \code{\link{thetaSE}}). Only returned if \code{getSE=TRUE}.
#'   \item nearPD_used: Deprecated; always \code{FALSE} (no repair of the Hessian is performed). Only returned if \code{getSE=TRUE}.
#'   \item theta_se: standard errors of parameters in \code{theta}.  Only returned if \code{getSE=TRUE}.
#'   \item trace: List with Lists of estimation output for each initial value used due to \code{use_diff_init > 1}.
#' }
#' 
#' @references Dempster, A. P., N. M. Laird, and D. B. Rubin. 1977. “Maximum Likelihood from Incomplete Data via the EM Algorithm.” \emph{Journal of the Royal Statistical Society}. Series B 39 (1): 1–38..
#' @references Böhning, D., E. Dietz, R. Schaub, P. Schlattmann, and B. G. Lindsay. 1994. “The distribution of the likelihood ratio for mixtures of densities from the one-parameter exponential family.” \emph{Annals of the Institute of Statistical Mathematics} 46 (2): 373–388.
#' @references McLachlan, G. J., and T. Krishnan. 2008. \emph{The EM Algorithm and Extensions}. 2nd ed. Hoboken, New Jersey: John Wiley & Sons.
#' @references Hamilton, James D. 1990. “Analysis of time series subject to changes in regime.” \emph{Journal of econometrics}, 45 (1-2): 39–70.
#' 
#' @seealso \code{\link{ARmdl}}
#' @example /inst/examples/MSARmdl_examples.R
#' @references Basawa, I. V., Mallik, A. K., McCormick, W. P., Reeves, J. H., & Taylor, R. L. 1991. "Bootstrapping Unstable First-Order Autoregressive Processes." \emph{The Annals of Statistics} 19(2): 1098-1101.
#' @export
MSARmdl <- function(Y, p, k, control = list()){
  # ----- Set control values
  con <- list(getSE = TRUE,
              se_method = "hessian",
              msmu = TRUE,
              msvar = TRUE,
              init_theta = NULL,
              init_theta_extra = NULL,
              em_variance_constraint = 0.01,
              variance_constraint = NULL,
              variance_constraint_upp = NULL,
              variance_constraint_rule = "relative",
              em_transition_constraint = 0,
              transition_constraint = 0,
              stationarity_constraint = 0,
              init_method = NULL,
              method = "EM",
              maxit = 1000,
              thtol = 1.e-6,
              ltol = 1.e-7,
              conv = "loglik",
              em_best_iterate = TRUE,
              maxit_converge = 10,
              use_diff_init = 1,
              mle_stationary_constraint = TRUE,
              mle_variance_constraint = 0.01,
              mle_theta_low = NULL,
              mle_theta_upp = NULL)
  # ----- Perform some checks for controls
  nmsC <- names(con)
  con[(namc <- names(control))] <- control
  if(length(noNms <- namc[!namc %in% nmsC])){
    warning("unknown names in control: ", paste(noNms,collapse=", ")) 
  }
  con$method <- .validate_method(con[["method"]], "MSARmdl")
  # 'variance_constraint' and its earlier names 'em_variance_constraint' and
  # 'mle_variance_constraint' are brought to one value, stored under the three
  # names; different values are an error, and a negative earlier name (no
  # floor) is kept under that name only (see .resolve_variance_constraint())
  con <- .resolve_variance_constraint(con, namc, "MSARmdl")
  if (k<2){
    stop("value for 'k' must be greater than or equal to 2.")
  }
  # ----- Settings of the estimation routines
  con$conv <- match.arg(con$conv, c("theta", "loglik", "both", "loglik-A", "both-A"))
  .validate_count(con[["use_diff_init"]], "use_diff_init", "MSARmdl")
  .validate_count(con[["maxit_converge"]], "maxit_converge", "MSARmdl")
  optim_options <- list(maxit = con$maxit, thtol = con$thtol, ltol = con$ltol, conv = con$conv,
                        em_best_iterate = con$em_best_iterate)
  # ----- One-regime fit of the same data. It has two roles. Its estimates
  # centre and scale the random starting values of the means and variances,
  # give the starting autoregressive and regressor coefficients, and are the
  # reference of the variance constraint. And its list (data, lagged values, dimensions) is the object passed to
  # the estimation routines; the settings they read are added to it below
  # (msmu, msvar, sigma_con, sigma_floor, P_bound, phi_margin, and under MLE
  # mle_stationary_constraint and mle_variance_constraint).
  init_control <- list(const = TRUE, getSE = FALSE)
  init_mdl <- ARmdl(Y, p = p, control = init_control)
  init_mdl$msmu <- con$msmu
  init_mdl$msvar <- con$msvar
  # ----- Variance constraint, with c = variance_constraint (the floor) and
  # K = variance_constraint_upp (the ceiling, if set): every regime variance is
  # kept at or above c times the variance of the one-regime fit of this sample
  # and at or below K times it. For several series, under the default
  # "relative" rule c Sigma_lin <= Sigma_j <= K Sigma_lin, and under "trace" the
  # smallest eigenvalue of Sigma_j is at least c tr(Sigma_lin)/q (see
  # .sigma_constraint()). The floor rules out the degenerate fits in which a
  # regime variance collapses to zero and the likelihood is unbounded; the
  # estimator is constrained maximum likelihood.
  # 'sigma_con' holds the whole constraint and is what the estimation routines
  # read. 'sigma_floor' repeats the floor as one number (0 under the "relative"
  # rule with several series, where the floor is a matrix) for code that
  # receives a model list without 'sigma_con'. The output entry of the same
  # name, set further below, is the floor as reported to the user.
  init_mdl$sigma_con <- .sigma_constraint(init_mdl$sigma, con, "MSARmdl")
  init_mdl$sigma_floor <- if (init_mdl$sigma_con$rel) 0 else init_mdl$sigma_con$lo
  # ----- Transition-probability bound: p_ij >= eps, with eps given by the
  # control transition_constraint (or its earlier name em_transition_constraint);
  # an absolute probability, 0 disables. Imposed by the EM M-step or, under
  # MLE, as lower limits in the optimizer. eps must be less than 1/k.
  con <- .resolve_transition_constraint(con, namc, "MSARmdl", k)
  init_mdl$P_bound <- if (isTRUE(con$em_transition_constraint > 0)) con$em_transition_constraint else 0
  # ----- Stationarity margin delta (control stationarity_constraint): the
  # largest modulus of the eigenvalues of the companion matrix of the
  # autoregressive coefficients is kept at or below 1 - delta. With delta = 0
  # there is no margin (the EM still refuses an update of the autoregressive
  # coefficients outside the stationary region). Passed to the estimation
  # routines as an entry of init_mdl, like the variance constraint and the
  # transition bound.
  init_mdl$phi_margin <- .validate_stationarity_constraint(con[["stationarity_constraint"]], "MSARmdl")
  .validate_switching(k, con$msmu, con$msvar)
  if (!is.null(con$init_theta)){
    .validate_init_theta(con$init_theta, k, init_mdl$q, init_mdl$p,
                         if (is.null(init_mdl$Z)) 0L else ncol(init_mdl$Z),
                         con$msmu, con$msvar)
  }
  # ----- Extra starting values given by the caller (for example the warm
  # starts: the fitted null model written in the parameter space of the larger
  # model). They are tried before the random
  # starting values and compete with them on the log-likelihood (see
  # .fit_from_starts()). A single vector is put in a list; vectors with entries
  # that are not finite are dropped.
  if (!is.null(con$init_theta_extra) && !is.list(con$init_theta_extra)){
    con$init_theta_extra <- list(con$init_theta_extra)
  }
  con$init_theta_extra <- Filter(function(th) all(is.finite(th)), con$init_theta_extra)
  # ----- Settings read only by the MLE routine
  if (con$method=="MLE"){
    optim_options$mle_theta_low <- con$mle_theta_low
    optim_options$mle_theta_upp <- con$mle_theta_upp
    init_mdl$mle_stationary_constraint <- con$mle_stationary_constraint
    init_mdl$mle_variance_constraint <- con$mle_variance_constraint
  }
  output_all <- list()
  if (is.null(con$init_theta)==TRUE){
    # ----- Estimate from the extra starting values and from 'use_diff_init'
    # random ones, and keep the fit with the highest log-likelihood
    fit_start <- if (con$method=="EM") function(theta_0) MSARmdl_em(theta_0, init_mdl, k, optim_options)
                 else function(theta_0) MSARmdl_mle(theta_0, init_mdl, k, optim_options)
    fits <- .fit_from_starts(con$init_theta_extra, con$use_diff_init, con$maxit_converge, con$method,
                             draw_start = function() initVals_MSARmdl(init_mdl, k), fit_start = fit_start)
    output <- fits$best
    output_all <- fits$all
  }else{
    # ----- Estimate from the starting values provided
    if (con$method=="EM"){
      output <- MSARmdl_em(con$init_theta, init_mdl, k, optim_options)
    }else if (con$method=="MLE"){
      output <- MSARmdl_mle(con$init_theta, init_mdl, k, optim_options)
    }
    output$theta_0 <- con$init_theta
    output$init_used <- 1
  }
  if (is.null(output$mu)) {
    stop("MSARmdl estimation failed for every starting value (each start exhausted 'maxit_converge' attempts). ",
         "Verify the data or increase 'use_diff_init'/'maxit_converge'.")
  }
  if (!is.finite(output$logLike) || !all(is.finite(output$theta))) {
    warning("MSARmdl estimation produced non-finite parameters. ",
            "Try: higher 'use_diff_init', different starting values, ",
            "or verify data has no constant segments or NaN values.")
  }
  # a common mean or variance is repeated, so that mu and sigma always have one
  # row per regime
  if (con$msmu==FALSE){
    output$mu <- matrix(output$mu, nrow=k, ncol=1, byrow=TRUE) 
  }
  if (con$msvar==FALSE){
    output$sigma <- matrix(output$sigma, nrow=k, ncol=1, byrow=TRUE) 
  }
  # Intercept of each regime, the one the process would have if it stayed in
  # that regime: (1 - sum(phi)) mu_j. 'beta' has one column per regime:
  # intercept, then the autoregressive coefficients.
  inter <- (1-sum(output$phi))*output$mu
  beta  <- t(cbind(inter,matrix(1,k,1)%*%t(output$phi)))
  betaZ <- NULL
  # Position indicators: 0/1 vectors of the length of theta, one per group of
  # parameters. theta is ordered: means by regime, autoregressive
  # coefficients, variances by regime, transition matrix by column.
  # Column j of the transition matrix holds the probabilities of moving from
  # regime j and sums to 1.
  # A block that does not switch has the size of one regime. 'beta' marks every
  # parameter other than the covariance entries and the transition
  # probabilities, 'sig' all covariance entries and 'var' the variances among
  # them.
  theta_beta_ind  <- c(rep(1,1+(k-1)*con$msmu+p),rep(0,length(output$theta)-(1+(k-1)*con$msmu+p)))
  theta_mu_ind    <- c(rep(1,1+(k-1)*con$msmu),rep(0,length(output$theta)-(1+(k-1)*con$msmu)))
  theta_phi_ind   <- c(rep(0,1+(k-1)*con$msmu), rep(1,p), rep(0,length(output$theta)-(1+(k-1)*con$msmu+p)))
  theta_x_ind     <- c(rep(0, length(output$theta)))
  theta_sig_ind   <- c(rep(0,1+(k-1)*con$msmu+p), rep(1,1+(k-1)*con$msvar), rep(0, k*k))
  theta_var_ind   <- c(rep(0,1+(k-1)*con$msmu+p), rep(1,1+(k-1)*con$msvar), rep(0, k*k))
  theta_P_ind     <- c(rep(0,2+(k-1)*con$msmu+p+(k-1)*con$msvar), rep(1, k*k))
  # NULL when the roots cannot be computed (coefficients that are not finite)
  stationary <- NULL
  try(
    stationary    <- all(Mod(as.complex(polyroot(c(1,-output$phi))))>1)  
  )
  # ----- Output
  out <- list(y = init_mdl$y, X = init_mdl$X, x = init_mdl$x, resid = output$resid, 
              mu = output$mu, intercept = inter, phi = output$phi, betaZ = betaZ, beta = beta,
              stdev = sqrt(output$sigma), sigma = output$sigma, theta = output$theta, 
              theta_mu_ind = theta_mu_ind, theta_phi_ind = theta_phi_ind, theta_x_ind = theta_x_ind, theta_beta_ind = theta_beta_ind,
              theta_sig_ind = theta_sig_ind, theta_var_ind = theta_var_ind, theta_P_ind = theta_P_ind, 
              stationary = stationary, n = init_mdl$n, q = 1, p = p, k = k, control = con,
              P = output$P, pinf = output$pinf, St = output$St, logLike = output$logLike, 
              deltath = output$deltath, iterations = output$iterations, converged = output$converged, descents = output$descents, convergence_code = output$convergence_code, theta_0 = output$theta_0, 
              init_used = output$init_used, msmu = con$msmu, msvar = con$msvar)
  # Define class
  class(out) <- "MSARmdl"
  # other output
  out$fitted  <- stats::fitted(out)
  out$AIC     <- stats::AIC(out)
  out$BIC     <- stats::BIC(out)
  # names of the entries of theta
  names(out$theta) <- c(if (con$msmu==TRUE) paste0("mu_", (1:k)) else "mu",
                        paste0("phi_",(1:p)),
                        if (con$msvar==TRUE) paste0("sig_", (1:k)) else "sig",
                        paste0("p_",c(sapply((1:k),  function(x) paste0(x, (1:k)) ))))
  # ----- Variance constraint: the settings, the bounds, and the regimes at a bound
  out$em_variance_constraint <- con$em_variance_constraint
  # (assigned as list elements so that the names exist even when a value is NULL)
  out["variance_constraint"] <- list(con[["variance_constraint"]])
  out["variance_constraint_upp"] <- list(con[["variance_constraint_upp"]])
  out$variance_constraint_rule <- con$variance_constraint_rule
  out$sigma_con <- init_mdl$sigma_con
  out$sigma_floor <- .sigma_bound_value(init_mdl$sigma_con, "floor")
  out$sigma_floor_binding <- .sigma_bound_binding(out$sigma, init_mdl$sigma_con, "floor")
  out$sigma_ceiling <- .sigma_bound_value(init_mdl$sigma_con, "ceiling")
  out$sigma_ceiling_binding <- .sigma_bound_binding(out$sigma, init_mdl$sigma_con, "ceiling")
  # ----- Regimes left without observations (see .regime_empty())
  out$regime_empty <- .regime_empty(out$St)
  out$em_transition_constraint <- con$em_transition_constraint
  out$transition_constraint <- con$transition_constraint
  out$P_constraint_binding <- .P_bound_binding(out$P, init_mdl$P_bound)
  out$stationarity_constraint <- con[["stationarity_constraint"]]
  out$phi_constraint_binding <- if (isTRUE(init_mdl$phi_margin > 0)){
    .phi_margin_binding(out$phi, init_mdl$phi_margin)
  }else{
    NULL
  }
  if (con$getSE==TRUE){
    # Parameters at a binding constraint (variance floor, transition bound,
    # stationarity margin) are held fixed inside .compute_se(): they get NA and
    # the other standard errors are those of the model with them fixed.
    out <- .compute_se(out, if (identical(con$se_method, "louis")) "louis" else "hessian")
  }
  # the fits from all starting values (none with 'init_theta', which is one fit)
  if (is.null(con$init_theta)){
    out$trace <- output_all
  }
  return(out)
}


#' @title Markov-switching autoregressive model with exogenous regressors
#'
#' @description This function estimates a Markov-switching autoregressive model with exogenous regressors.
#'
#' @param Y a \code{(T x 1)} vector with observational data.
#' @param p integer for the number of lags to use in estimation. Must be greater than or equal to \code{1}.
#' @param k integer for the number of regimes to use in estimation. Must be greater than or equal to \code{2}.
#' @param Z a \code{(T x qz)} matrix of exogenous regressors.
#' @param control List with model options including:
#' \itemize{
#'  \item getSE: Boolean. If \code{TRUE} standard errors are computed and returned. If \code{FALSE} standard errors are not computed. Default is \code{TRUE}.
#'  \item se_method: String determining the standard-error method. Options are \code{"hessian"} (default; see \code{\link{thetaSE}}) and \code{"louis"}: the standard errors one would have if the regimes were observed, which are usually smaller than the Hessian-based ones (in theory never larger); use them only as a diagnostic (see \code{\link{thetaSE_louis}}).
#'  \item msmu: Boolean. If \code{TRUE} model is estimated with switch in mean. If \code{FALSE} model is estimated with constant mean. Default is \code{TRUE}.
#'  \item msvar: Boolean. If \code{TRUE} model is estimated with switch in variance. If \code{FALSE} model is estimated with constant variance. Default is \code{TRUE}.
#'  \item init_theta: vector of initial values, in the order and with the length of \code{theta} (see \code{theta} under Value). This is optional. Default is \code{NULL}, in which case \code{\link{initVals_MSARXmdl}} is used to generate initial values. The last \code{k*k} entries must be \code{vec(P)} (column-major) with entries in [0,1] and columns summing to 1; invalid values raise an error.
#'  \item init_theta_extra: List of additional deterministic starting vectors (same parameter ordering as \code{theta}) that are attempted first and compete with the \code{use_diff_init} random starts on log-likelihood (used internally by the Monte Carlo LR tests for warm starts; see \code{\link{warmstart_theta}}). Unlike \code{init_theta}, these do not bypass the multi-start search. Non-finite vectors are dropped; a wrong-length vector falls back to a random start. Default is \code{NULL}.
#'  \item init_method: Passive marker used by the Monte Carlo LR testing functions (\code{"warmstart"} or \code{"random"}); it has no effect on direct estimation. Default is \code{NULL}.
#'  \item variance_constraint: Lower bound (floor) on the regime variances, as a fraction of the variance of the one-regime model fitted to the same sample. It is used by both estimation methods. Default is \code{0.01}; \code{0} means no floor; the value must be at most \code{1}. With one series, every regime variance is at least \code{variance_constraint} times the one-regime variance (so a regime standard deviation is at least 10\% of the one-regime standard deviation by default). With several series see \code{variance_constraint_rule}.
#'    The floor is needed because the likelihood of a Gaussian mixture or Markov switching model is unbounded: a regime variance driven to zero on a few observations sends the likelihood to infinity, so the unconstrained maximum likelihood estimate does not exist (Kiefer and Wolfowitz, 1956; Day, 1969; Hamilton, 1994, p. 689). Bounding the regime variances restores a well-defined maximizer (Hathaway, 1985, 1986, who bounds the ratios of the component scales); the data-dependent form used here follows Kasahara and Shimotsu (2018), on the variance scale.
#'    Under \code{method = "EM"} a variance update that falls outside the bounds is set to the nearest bound in each iteration, which is the exact maximization of that step subject to the bounds; under \code{method = "MLE"} the bounds are inequality constraints of the optimizer. Fitted variances that end at the floor are reported in \code{sigma_floor_binding} and their standard errors are \code{NA} (they are estimates at a bound). The floor itself is returned in \code{sigma_floor}: a number with one series, and with several series under the default rule the matrix \code{variance_constraint * S}, where \code{S} is the covariance matrix of the one-regime model.
#'  \item variance_constraint_upp: Optional upper bound (ceiling) on the regime variances, as a multiple of the variance of the one-regime model fitted to the same sample. Default is \code{NULL} (no ceiling). The value must be at least \code{1} and larger than \code{variance_constraint}. A ceiling is not needed to estimate a model; set one only when a procedure you use requires the variances to be bounded above.
#'    Choosing the value: if the least frequent regime occurs a share \code{w} of the time, its variance at the true parameter values is at most about \code{1/w} times the one-regime variance, so the ceiling should be several times larger than \code{1/w} (a ceiling of \code{10} is safe only if every regime holds well over 10\% of the sample; a smaller ceiling cuts off a rare regime with a large variance).
#'    Fitted variances that end at the ceiling are reported in \code{sigma_ceiling_binding} and their standard errors are \code{NA}. The ceiling itself is returned in \code{sigma_ceiling} (\code{Inf} when there is none). With several series a ceiling requires \code{variance_constraint_rule = "relative"}.
#'  \item variance_constraint_rule: Form of the bounds when there are several series; it has no effect with one series. With \code{S} the covariance matrix of the one-regime model and \code{Sigma} a regime covariance matrix: \code{"relative"} (default) requires \code{Sigma - variance_constraint * S} to be positive semidefinite, and \code{variance_constraint_upp * S - Sigma} to be positive semidefinite when a ceiling is set.
#'    In words: for every combination of the series, the variance of that combination in each regime is at least \code{variance_constraint} times (and at most \code{variance_constraint_upp} times) its variance in the one-regime model. These bounds do not depend on the units in which the series are measured, like the multivariate condition of Hathaway (1985); the estimates then do not depend on the units either, up to the convergence tolerance of the estimation (\code{ltol}, \code{thtol}).
#'    \code{"trace"} requires the smallest eigenvalue of \code{Sigma} to be at least \code{variance_constraint * trace(S)/q}. It depends on the units of the series (a series measured on a much smaller scale than the others is then held far above its own variance) and it has no ceiling.
#'  \item em_variance_constraint: Earlier name of \code{variance_constraint}; still accepted, and read only when \code{method = "EM"}. \code{0} or a negative value means no floor (\code{variance_constraint} itself may not be negative).
#'  \item transition_constraint: Double bounding the transition probabilities away from 0 and 1 during
#'    estimation: \code{p_ij >= transition_constraint} for every entry of the transition matrix. Because the
#'    columns sum to 1, this also bounds every entry from above: each entry is at most \code{1 -
#'    (k-1)*transition_constraint}, so at \code{k > 2} choose the bound with this cap in mind (a bound of 0.05
#'    caps the diagonal entries at 0.90 for \code{k = 3}). It must be less than \code{1/k} (otherwise no
#'    transition matrix satisfies it, which is an error); \code{0} (the default) means no bound, and a negative
#'    value is an error. The bound applies under both estimation methods. With \code{method = "EM"} the constrained
#'    update of the transition matrix is the exact maximizer of the expected complete-data log-likelihood over the
#'    bounded set (a water-filling solution), so the monotone-ascent property of the EM algorithm is preserved
#'    (Kim and Taylor, 1995), and starting values are projected onto the bounded set. With \code{method = "MLE"}
#'    the bound is imposed as lower limits on the transition probabilities in the optimizer, combined with any
#'    limits given in \code{mle_theta_low}. Intended for procedures whose theory requires transition probabilities
#'    bounded away from 0 and 1 (Kasahara and Shimotsu, 2018; Qu and Zhuo, 2021; Rodriguez-Rondon and Dufour,
#'    2026). Fitted entries at the bound are reported in \code{P_constraint_binding} and have no standard error
#'    (\code{NA}; see \code{\link{thetaSE}}). In the testing functions the same bound can be set for the null and
#'    the alternative model through \code{transition_constraint_h0} and \code{transition_constraint_h1} (see
#'    \code{\link{LMCLRTest}}).
#'  \item em_transition_constraint: Earlier name of \code{transition_constraint}, still accepted with the same
#'    meaning (it applies under both estimation methods). Supply one of the two names; supplying both with
#'    different values is an error. The fitted model reports the bound in force under both names, in its outputs
#'    and in its stored \code{control}; when reusing that stored control with a different bound, change both names
#'    or remove one.
#'  \item stationarity_constraint: Double giving a stationarity margin \code{delta} on the (common, non-switching) autoregressive coefficients: the fitted process satisfies companion spectral radius \code{<= 1 - delta}. \code{0} (the default) or a negative value disables the constraint and gives the unconstrained update, in which an autoregressive update that would make the process nonstationary is rejected and the previous value kept. At \code{p = 1} the constrained EM update is exact (the clip of the weighted-least-squares solve is the constrained maximizer of the expected complete-data log-likelihood, with the exogenous coefficients -- when present -- re-solved exactly at the clipped value); for \code{p >= 2} the update uses a root-scaling projection accepted only when it does not lower the M-step objective, so the autoregressive step never lowers the expected complete-data log-likelihood. Starting values are projected into
#'    the margin region when the constraint is enabled. Intended for comparability with procedures whose validity theory assumes stationarity, such as parametric bootstrap tests (Basawa, Mallik, McCormick, Reeves and Taylor, 1991); the Monte Carlo likelihood-ratio tests themselves do not require it. Distinct from \code{MMCLRTest}'s \code{stationary_constraint} (the search's stationarity penalty); \code{MMCLRTest} imposes the margin on its nuisance search set as well only when its control \code{box_match_constraints} is set to \code{TRUE}. A binding fit is flagged in \code{phi_constraint_binding} and the autoregressive block's standard errors are set to \code{NA}. For \code{method = "MLE"} the margin imposes the characteristic-root bound moduli \code{>= 1/(1 - delta)} whenever it is set (independently of \code{mle_stationary_constraint}), and a fit the solver leaves marginally outside the bound
#'    (its constraint tolerance) is projected onto it.
#'  \item method: string determining which method to use. Options are \code{'EM'} for EM algorithm or \code{'MLE'} for Maximum Likelihood Estimation.  Default is \code{'EM'}. Any other value is an error.
#'  \item maxit: integer determining the maximum number of EM iterations.
#'  \item thtol: double determining the convergence criterion for the relative change in the parameter estimates \code{theta} between iterations (used when \code{conv} is \code{"theta"}, \code{"both"}, or \code{"both-A"}). Default is \code{1e-6}.
#'  \item ltol: double determining the convergence criterion for the relative change in the log-likelihood between iterations (used when \code{conv} is \code{"loglik"}, \code{"both"}, \code{"loglik-A"}, or \code{"both-A"}). Default is \code{1e-7}.
#'  \item conv: string determining the EM convergence criterion. \code{"loglik"} (the default) stops on the relative change in the log-likelihood; \code{"theta"} stops on the relative change in the parameters (the convention of Hamilton, 1994); \code{"both"} requires both, following Krolzig (1997); \code{"loglik-A"} and \code{"both-A"} replace the log-likelihood test with the Aitken-accelerated criterion of Bohning et al. (1994) and McLachlan and Krishnan (2008). Default is \code{"loglik"}.
#'  \item em_best_iterate: Boolean. If \code{TRUE} (the default), the EM returns the iterate with the highest log-likelihood visited along the iteration path, with the smoothed probabilities, residuals, and log-likelihood evaluated at that iterate. The filter is initialized at the ergodic distribution implied by the transition matrix, whose dependence on the transition probabilities the EM update does not account for, so individual iterations can reduce the log-likelihood slightly; this option makes the returned fit the best one visited. If \code{FALSE}, the final iterate is returned. The output element \code{descents} reports the number of likelihood decreases observed along the path.
#'  \item maxit_converge: integer determining the maximum number of initial values attempted until solution is finite. For example, if parameters in \code{theta} or \code{logLike} are \code{NaN} another set of initial values (up to \code{maxit_converge}) is attempted until finite values are returned. This does not occur frequently for most types of data but may be useful in some cases. Once finite values are obtained, this counts as one iteration towards \code{use_diff_init}. Default is \code{10}.
#'  \item use_diff_init: integer determining how many different initial values to try (that do not return \code{NaN}; see \code{maxit_converge}). Default is \code{1}.
#'  \item mle_stationary_constraint: Boolean determining if only stationary solutions are considered (if \code{TRUE}) or not (if \code{FALSE}). Default is \code{TRUE}.
#'  \item mle_variance_constraint: Earlier name of \code{variance_constraint}; still accepted, and read only when \code{method = "MLE"}. A negative value removes every restriction on the variances under that method (\code{variance_constraint} itself may not be negative).
#'  \item mle_theta_low: Vector with lower bounds on parameters (Used only if method = "MLE"). Default is \code{NULL}.
#'  \item mle_theta_upp: Vector with upper bounds on parameters (Used only if method = "MLE"). Default is \code{NULL}.
#' }
#' 
#' @return List of class \code{MSARmdl} (\code{S3} object) with model attributes including:
#' \itemize{
#'   \item y: a \code{(T-p x 1)} matrix of observations (the first \code{p} are used as lags only).
#'   \item X: a \code{(T-p x (1 + p + qz))} matrix of lagged observations and regressors, with a leading column of \code{1}s.
#'   \item x: a \code{(T-p x p)} matrix of lagged observations.
#'   \item fitted: a \code{(T-p x 1)} matrix of fitted values.
#'   \item resid: a \code{(T-p x 1)} matrix of residuals.
#'   \item intercept: a \code{(k x 1)} vector of estimated intercepts of each process.
#'   \item mu: a \code{(k x 1)} vector of estimated means of each process.
#'   \item beta: a \code{((1 + p + qz) x k)} matrix of estimated coefficients.
#'   \item betaZ: a \code{(qz x q)} matrix of estimated exogenous regressor coefficients.
#'   \item phi: estimates of autoregressive coefficients.
#'   \item stdev: a \code{(k x 1)} vector of estimated standard deviation of each process.
#'   \item sigma: a \code{(k x 1)} matrix with the estimated variance of each regime.
#'   \item theta: vector containing: the means (one per regime; one when \code{msmu=FALSE}), \code{phi}, \code{betaZ}, the variances (one per regime; one when \code{msvar=FALSE}), and \code{vec(P)} (the transition matrix, column by column).
#'   \item theta_mu_ind: vector indicating location of mean with \code{1} and \code{0} otherwise.
#'   \item theta_sig_ind: vector indicating location of variances with \code{1} and \code{0} otherwise.
#'   \item theta_var_ind: vector indicating location of variances with \code{1} and \code{0} otherwise. This is the same as \code{theta_sig_ind} in \code{MSARmdl}.
#'   \item theta_P_ind: vector indicating location of transition matrix elements with \code{1} and \code{0} otherwise.
#'   \item stationary: Boolean indicating if process is stationary if \code{TRUE} or non-stationary if \code{FALSE}.
#'   \item n: number of observations used in the fit (\code{T-p}).
#'   \item p: number of autoregressive lags.
#'   \item q: number of series. This is always \code{1} in \code{MSARmdl}.
#'   \item k: number of regimes in estimated model.
#'   \item P: a \code{(k x k)} transition matrix.
#'   \item pinf: a \code{(k x 1)} vector with limiting probabilities of each regime.
#'   \item St: a \code{(T-p x k)} matrix with smoothed probabilities of each regime at each time \code{t}.
#'   \item regime_empty: Logical vector of length \code{k}: \code{TRUE} for a regime whose smoothed probabilities sum to less than \code{1e-6} times the number of observations, that is, a regime to which the fit assigns essentially no observations. The fit then uses fewer regimes than \code{k}, although it can report \code{converged = TRUE}. The EM algorithm does not update the variance or the transition probabilities of such a regime: they keep the values they had when the regime emptied, so they are not estimates. When the mean switches, the means of all regimes are solved jointly, and with an empty regime that system cannot be solved: the means of every regime, including the regimes in use, can then stay at their previous values. A fit with an empty regime should therefore be re-estimated with fewer regimes or other starting values.
#'   \item deltath: double with the maximum relative change in vector \code{theta} on the last iteration.
#'   \item iterations: number of EM iterations performed to achieve convergence (if less than \code{maxit}).
#'   \item converged: Boolean. \code{TRUE} if the \code{conv} convergence criterion was met before \code{maxit} iterations, \code{FALSE} otherwise.
#'   \item theta_0: vector of initial values used.
#'   \item init_used: number of different initial values used to get a finite solution. See description of input \code{maxit_converge}.
#'   \item msmu: Boolean. If \code{TRUE} model was estimated with switch in mean. If \code{FALSE} model was estimated with constant mean.
#'   \item msvar: Boolean. If \code{TRUE} model was estimated with switch in variance. If \code{FALSE} model was estimated with constant variance.
#'   \item control: List with model options used.
#'   \item logLike: log-likelihood.
#'   \item AIC: Akaike information criterion.
#'   \item BIC: Bayesian (Schwarz) information criterion.
#'   \item Hess: Hessian of the log-likelihood with respect to the free parameters (see \code{\link{thetaSE}}), approximated using \code{\link[numDeriv]{hessian}}. Only returned if \code{getSE=TRUE}.
#'   \item info_mat: Covariance matrix of \code{theta} (despite its name, not the information matrix), obtained from \code{Hess} (see \code{\link{thetaSE}}); \code{NA} for parameters without a standard error. Only returned if \code{getSE=TRUE}.
#'   \item se_status: \code{"regular"}, \code{"flat"} (the likelihood is flat in some direction: the parameters involved are not identified and have \code{NA}), \code{"not_maximum"} (the reported point is not a local maximum: all \code{NA}) or \code{"nonfinite"} (the log-likelihood could not be evaluated near the estimate: all \code{NA}). See \code{\link{thetaSE}}. Only returned if \code{getSE=TRUE}.
#'   \item se_fixed: Logical vector, \code{TRUE} for parameters estimated at a bound (a variance at the floor or at the ceiling, a transition probability at a user bound or within \code{1/n} of 0 or 1, with \code{n} the number of observations, the autoregressive coefficients when \code{stationarity_constraint} is binding). These have no standard error, and the standard errors of the other parameters are computed as if they were known (see \code{\link{thetaSE}}). Only returned if \code{getSE=TRUE}.
#'   \item nearPD_used: Deprecated; always \code{FALSE} (no repair of the Hessian is performed). Only returned if \code{getSE=TRUE}.
#'   \item theta_se: standard errors of parameters in \code{theta}.  Only returned if \code{getSE=TRUE}.
#'   \item trace: List with Lists of estimation output for each initial value used due to \code{use_diff_init > 1}.
#' }
#' 
#' @references Dempster, A. P., N. M. Laird, and D. B. Rubin. 1977. “Maximum Likelihood from Incomplete Data via the EM Algorithm.” \emph{Journal of the Royal Statistical Society}. Series B 39 (1): 1–38..
#' @references Böhning, D., E. Dietz, R. Schaub, P. Schlattmann, and B. G. Lindsay. 1994. “The distribution of the likelihood ratio for mixtures of densities from the one-parameter exponential family.” \emph{Annals of the Institute of Statistical Mathematics} 46 (2): 373–388.
#' @references McLachlan, G. J., and T. Krishnan. 2008. \emph{The EM Algorithm and Extensions}. 2nd ed. Hoboken, New Jersey: John Wiley & Sons.
#' @references Hamilton, James D. 1990. “Analysis of time series subject to changes in regime.” \emph{Journal of econometrics}, 45 (1-2): 39–70.
#' 
#' @seealso \code{\link{ARmdl}}
#' @example /inst/examples/MSARmdl_examples.R
#' @references Basawa, I. V., Mallik, A. K., McCormick, W. P., Reeves, J. H., & Taylor, R. L. 1991. "Bootstrapping Unstable First-Order Autoregressive Processes." \emph{The Annals of Statistics} 19(2): 1098-1101.
#' @export
MSARXmdl <- function(Y, p, k, Z, control = list()){
  # ----- Set control values
  con <- list(getSE = TRUE,
              se_method = "hessian",
              msmu = TRUE,
              msvar = TRUE,
              init_theta = NULL,
              init_theta_extra = NULL,
              em_variance_constraint = 0.01,
              variance_constraint = NULL,
              variance_constraint_upp = NULL,
              variance_constraint_rule = "relative",
              em_transition_constraint = 0,
              transition_constraint = 0,
              stationarity_constraint = 0,
              init_method = NULL,
              method = "EM",
              maxit = 1000,
              thtol = 1.e-6,
              ltol = 1.e-7,
              conv = "loglik",
              em_best_iterate = TRUE,
              maxit_converge = 10,
              use_diff_init = 1,
              mle_stationary_constraint = TRUE,
              mle_variance_constraint = 0.01,
              mle_theta_low = NULL,
              mle_theta_upp = NULL)
  # ----- Perform some checks for controls
  # 'Z' is accepted in control because a fitted model stores the regressors
  # there; the argument Z is what is used (it replaces the entry below).
  nmsC <- c(names(con), "Z")
  con[(namc <- names(control))] <- control
  if(length(noNms <- namc[!namc %in% nmsC])){
    warning("unknown names in control: ", paste(noNms,collapse=", ")) 
  }
  con$method <- .validate_method(con[["method"]], "MSARXmdl")
  # 'variance_constraint' and its earlier names 'em_variance_constraint' and
  # 'mle_variance_constraint' are brought to one value, stored under the three
  # names; different values are an error, and a negative earlier name (no
  # floor) is kept under that name only (see .resolve_variance_constraint())
  con <- .resolve_variance_constraint(con, namc, "MSARXmdl")
  if (k<2){
    stop("value for 'k' must be greater than or equal to 2.")
  }
  con$Z = Z
  # ----- Settings of the estimation routines
  con$conv <- match.arg(con$conv, c("theta", "loglik", "both", "loglik-A", "both-A"))
  .validate_count(con[["use_diff_init"]], "use_diff_init", "MSARXmdl")
  .validate_count(con[["maxit_converge"]], "maxit_converge", "MSARXmdl")
  optim_options <- list(maxit = con$maxit, thtol = con$thtol, ltol = con$ltol, conv = con$conv,
                        em_best_iterate = con$em_best_iterate)
  # ----- One-regime fit of the same data. It has two roles. Its estimates
  # centre and scale the random starting values of the means and variances,
  # give the starting autoregressive and regressor coefficients, and are the
  # reference of the variance constraint. And its list (data, lagged values, dimensions) is the object passed to
  # the estimation routines; the settings they read are added to it below
  # (msmu, msvar, sigma_con, sigma_floor, P_bound, phi_margin, and under MLE
  # mle_stationary_constraint and mle_variance_constraint).
  init_control <- list(const = TRUE, getSE = FALSE)
  init_mdl <- ARXmdl(Y, p = p, Z = Z, control = init_control)
  init_mdl$msmu <- con$msmu
  init_mdl$msvar <- con$msvar
  # ----- Variance constraint, with c = variance_constraint (the floor) and
  # K = variance_constraint_upp (the ceiling, if set): every regime variance is
  # kept at or above c times the variance of the one-regime fit of this sample
  # and at or below K times it. For several series, under the default
  # "relative" rule c Sigma_lin <= Sigma_j <= K Sigma_lin, and under "trace" the
  # smallest eigenvalue of Sigma_j is at least c tr(Sigma_lin)/q (see
  # .sigma_constraint()). The floor rules out the degenerate fits in which a
  # regime variance collapses to zero and the likelihood is unbounded; the
  # estimator is constrained maximum likelihood.
  # 'sigma_con' holds the whole constraint and is what the estimation routines
  # read. 'sigma_floor' repeats the floor as one number (0 under the "relative"
  # rule with several series, where the floor is a matrix) for code that
  # receives a model list without 'sigma_con'. The output entry of the same
  # name, set further below, is the floor as reported to the user.
  init_mdl$sigma_con <- .sigma_constraint(init_mdl$sigma, con, "MSARXmdl")
  init_mdl$sigma_floor <- if (init_mdl$sigma_con$rel) 0 else init_mdl$sigma_con$lo
  # ----- Transition-probability bound: p_ij >= eps, with eps given by the
  # control transition_constraint (or its earlier name em_transition_constraint);
  # an absolute probability, 0 disables. Imposed by the EM M-step or, under
  # MLE, as lower limits in the optimizer. eps must be less than 1/k.
  con <- .resolve_transition_constraint(con, namc, "MSARXmdl", k)
  init_mdl$P_bound <- if (isTRUE(con$em_transition_constraint > 0)) con$em_transition_constraint else 0
  # ----- Stationarity margin delta (control stationarity_constraint): the
  # largest modulus of the eigenvalues of the companion matrix of the
  # autoregressive coefficients is kept at or below 1 - delta. With delta = 0
  # there is no margin (the EM still refuses an update of the autoregressive
  # coefficients outside the stationary region). Passed to the estimation
  # routines as an entry of init_mdl, like the variance constraint and the
  # transition bound.
  init_mdl$phi_margin <- .validate_stationarity_constraint(con[["stationarity_constraint"]], "MSARXmdl")
  .validate_switching(k, con$msmu, con$msvar)
  if (!is.null(con$init_theta)){
    .validate_init_theta(con$init_theta, k, init_mdl$q, init_mdl$p,
                         if (is.null(init_mdl$Z)) 0L else ncol(init_mdl$Z),
                         con$msmu, con$msvar)
  }
  # ----- Extra starting values given by the caller (for example the warm
  # starts: the fitted null model written in the parameter space of the larger
  # model). They are tried before the random
  # starting values and compete with them on the log-likelihood (see
  # .fit_from_starts()). A single vector is put in a list; vectors with entries
  # that are not finite are dropped.
  if (!is.null(con$init_theta_extra) && !is.list(con$init_theta_extra)){
    con$init_theta_extra <- list(con$init_theta_extra)
  }
  con$init_theta_extra <- Filter(function(th) all(is.finite(th)), con$init_theta_extra)
  # ----- Settings read only by the MLE routine
  if (con$method=="MLE"){
    optim_options$mle_theta_low <- con$mle_theta_low
    optim_options$mle_theta_upp <- con$mle_theta_upp
    init_mdl$mle_stationary_constraint <- con$mle_stationary_constraint
    init_mdl$mle_variance_constraint <- con$mle_variance_constraint
  }
  output_all <- list()
  if (is.null(con$init_theta)==TRUE){
    # ----- Estimate from the extra starting values and from 'use_diff_init'
    # random ones, and keep the fit with the highest log-likelihood
    # there is no MSARXmdl_mle(): MSARmdl_mle() is the MLE routine of both classes
    fit_start <- if (con$method=="EM") function(theta_0) MSARXmdl_em(theta_0, init_mdl, k, optim_options)
                 else function(theta_0) MSARmdl_mle(theta_0, init_mdl, k, optim_options)
    fits <- .fit_from_starts(con$init_theta_extra, con$use_diff_init, con$maxit_converge, con$method,
                             draw_start = function() initVals_MSARXmdl(init_mdl, k), fit_start = fit_start)
    output <- fits$best
    output_all <- fits$all
  }else{
    # ----- Estimate from the starting values provided
    if (con$method=="EM"){
      output <- MSARXmdl_em(con$init_theta, init_mdl, k, optim_options)
    }else if (con$method=="MLE"){
      output <- MSARmdl_mle(con$init_theta, init_mdl, k, optim_options)
    }
    output$theta_0 <- con$init_theta
    output$init_used <- 1
  }
  if (is.null(output$mu)) {
    stop("MSARXmdl estimation failed for every starting value (each start exhausted 'maxit_converge' attempts). ",
         "Verify the data or increase 'use_diff_init'/'maxit_converge'.")
  }
  # a common mean or variance is repeated, so that mu and sigma always have one
  # row per regime
  if (con$msmu==FALSE){
    output$mu <- matrix(output$mu, nrow=k, ncol=1, byrow=TRUE) 
  }
  if (con$msvar==FALSE){
    output$sigma <- matrix(output$sigma, nrow=k, ncol=1, byrow=TRUE) 
  }
  # Intercept of each regime, the one the process would have if it stayed in
  # that regime: (1 - sum(phi)) mu_j minus the regressor term at the mean of the
  # regressors (rows p+1..T, those used in the estimation).
  # 'beta' has one column per regime: intercept, autoregressive coefficients,
  # regressor coefficients.
  Zbar  <- as.matrix(colMeans(Z[(p+1):(init_mdl$n+p),,drop=F]))
  inter <- output$mu*(1-sum(output$phi)) - c(t(output$betaZ)%*%Zbar)
  beta  <- t(cbind(inter,matrix(1,k,1)%*%t(output$beta)))
  betaZ <- output$betaZ
  # Position indicators: 0/1 vectors of the length of theta, one per group of
  # parameters. theta is ordered: means by regime, autoregressive
  # coefficients, regressor coefficients, variances by regime, transition matrix
  # by column.
  # Column j of the transition matrix holds the probabilities of moving from
  # regime j and sums to 1.
  # A block that does not switch has the size of one regime. 'beta' marks every
  # parameter other than the covariance entries and the transition
  # probabilities, 'sig' all covariance entries and 'var' the variances among
  # them.
  theta_beta_ind  <- c(rep(1,1+(k-1)*con$msmu+p+ncol(Z)),rep(0,length(output$theta)-(1+(k-1)*con$msmu+p+ncol(Z))))
  theta_mu_ind    <- c(rep(1,1+(k-1)*con$msmu),rep(0,length(output$theta)-(1+(k-1)*con$msmu)))
  theta_phi_ind   <- c(rep(0,1+(k-1)*con$msmu), rep(1,p), rep(0,length(output$theta)-(1+(k-1)*con$msmu+p)))
  theta_x_ind     <- c(rep(0,1+(k-1)*con$msmu+p),rep(1,length(betaZ)),rep(0,1+(k-1)*con$msvar+k*k))
  theta_sig_ind   <- c(rep(0,1+(k-1)*con$msmu+p+ncol(Z)), rep(1,1+(k-1)*con$msvar), rep(0, k*k))
  theta_var_ind   <- c(rep(0,1+(k-1)*con$msmu+p+ncol(Z)), rep(1,1+(k-1)*con$msvar), rep(0, k*k))
  theta_P_ind     <- c(rep(0,2+(k-1)*con$msmu+p+ncol(Z)+(k-1)*con$msvar), rep(1, k*k))
  # NULL when the roots cannot be computed (coefficients that are not finite)
  stationary <- NULL
  try(
    stationary    <- all(Mod(as.complex(polyroot(c(1,-output$phi))))>1)  
  )
  # ----- Output
  out <- list(y = init_mdl$y, X = init_mdl$X, x = init_mdl$x, Z = Z[(p+1):nrow(Z),,drop=F], resid = output$resid, 
              mu = output$mu, intercept = inter, phi = output$phi, betaZ = betaZ, beta = beta,
              stdev = sqrt(output$sigma), sigma = output$sigma, theta = output$theta, 
              theta_mu_ind = theta_mu_ind, theta_phi_ind = theta_phi_ind, theta_x_ind = theta_x_ind, theta_beta_ind = theta_beta_ind,
              theta_sig_ind = theta_sig_ind, theta_var_ind = theta_var_ind, theta_P_ind = theta_P_ind, 
              stationary = stationary, n = init_mdl$n, q = 1, p = p, k = k, control = con,
              P = output$P, pinf = output$pinf, St = output$St, logLike = output$logLike, 
              deltath = output$deltath, iterations = output$iterations, converged = output$converged, descents = output$descents, convergence_code = output$convergence_code, theta_0 = output$theta_0, 
              init_used = output$init_used, msmu = con$msmu, msvar = con$msvar)
  # Define class
  class(out) <- "MSARmdl"
  # other output
  out$fitted  <- stats::fitted(out)
  out$AIC     <- stats::AIC(out)
  out$BIC     <- stats::BIC(out)
  # names of the entries of theta
  names(out$theta) <- c(if (con$msmu==TRUE) paste0("mu_", (1:k)) else "mu",
                        paste0("phi_",(1:p)),
                        paste0("x_",1:length(betaZ)),
                        if (con$msvar==TRUE) paste0("sig_", (1:k)) else "sig",
                        paste0("p_",c(sapply((1:k),  function(x) paste0(x, (1:k)) ))))
  # ----- Variance constraint: the settings, the bounds, and the regimes at a bound
  out$em_variance_constraint <- con$em_variance_constraint
  # (assigned as list elements so that the names exist even when a value is NULL)
  out["variance_constraint"] <- list(con[["variance_constraint"]])
  out["variance_constraint_upp"] <- list(con[["variance_constraint_upp"]])
  out$variance_constraint_rule <- con$variance_constraint_rule
  out$sigma_con <- init_mdl$sigma_con
  out$sigma_floor <- .sigma_bound_value(init_mdl$sigma_con, "floor")
  out$sigma_floor_binding <- .sigma_bound_binding(out$sigma, init_mdl$sigma_con, "floor")
  out$sigma_ceiling <- .sigma_bound_value(init_mdl$sigma_con, "ceiling")
  out$sigma_ceiling_binding <- .sigma_bound_binding(out$sigma, init_mdl$sigma_con, "ceiling")
  # ----- Regimes left without observations (see .regime_empty())
  out$regime_empty <- .regime_empty(out$St)
  out$em_transition_constraint <- con$em_transition_constraint
  out$transition_constraint <- con$transition_constraint
  out$P_constraint_binding <- .P_bound_binding(out$P, init_mdl$P_bound)
  out$stationarity_constraint <- con[["stationarity_constraint"]]
  out$phi_constraint_binding <- if (isTRUE(init_mdl$phi_margin > 0)){
    .phi_margin_binding(out$phi, init_mdl$phi_margin)
  }else{
    NULL
  }
  if (con$getSE==TRUE){
    # Parameters at a binding constraint (variance floor, transition bound,
    # stationarity margin) are held fixed inside .compute_se(): they get NA and
    # the other standard errors are those of the model with them fixed.
    out <- .compute_se(out, if (identical(con$se_method, "louis")) "louis" else "hessian")
  }
  # the fits from all starting values (none with 'init_theta', which is one fit)
  if (is.null(con$init_theta)){
    out$trace <- output_all
  }
  return(out)
}



#' @title Markov-switching vector autoregressive model 
#' 
#' @description This function estimates a Markov-switching vector autoregressive model 
#' 
#' @param Y (\code{T x q}) vector with observational data.
#' @param p integer for the number of lags to use in estimation. Must be greater than or equal to \code{1}.
#' @param k integer for the number of regimes to use in estimation. Must be greater than or equal to \code{2}.
#' @param control List with optimization options including:
#' \itemize{
#'  \item getSE: Boolean. If \code{TRUE} standard errors are computed and returned. If \code{FALSE} standard errors are not computed. Default is \code{TRUE}.
#'  \item se_method: String determining the standard-error method. Options are \code{"hessian"} (default; see \code{\link{thetaSE}}) and \code{"louis"}: the standard errors one would have if the regimes were observed, which are usually smaller than the Hessian-based ones (in theory never larger); use them only as a diagnostic (see \code{\link{thetaSE_louis}}).
#'  \item msmu: Boolean. If \code{TRUE} model is estimated with switch in mean. If \code{FALSE} model is estimated with constant mean. Default is \code{TRUE}.
#'  \item msvar: Boolean. If \code{TRUE} model is estimated with switch in variance. If \code{FALSE} model is estimated with constant variance. Default is \code{TRUE}.
#'  \item init_theta: vector of initial values, in the order and with the length of \code{theta} (see \code{theta} under Value). This is optional. Default is \code{NULL}, in which case \code{\link{initVals_MSVARmdl}} is used to generate initial values. The last \code{k*k} entries must be \code{vec(P)} (column-major) with entries in [0,1] and columns summing to 1; invalid values raise an error.
#'  \item init_theta_extra: List of additional deterministic starting vectors (same parameter ordering as \code{theta}) that are attempted first and compete with the \code{use_diff_init} random starts on log-likelihood (used internally by the Monte Carlo LR tests for warm starts; see \code{\link{warmstart_theta}}). Unlike \code{init_theta}, these do not bypass the multi-start search. Non-finite vectors are dropped; a wrong-length vector falls back to a random start. Default is \code{NULL}.
#'  \item init_method: Passive marker used by the Monte Carlo LR testing functions (\code{"warmstart"} or \code{"random"}); it has no effect on direct estimation. Default is \code{NULL}.
#'  \item variance_constraint: Lower bound (floor) on the regime variances, as a fraction of the variance of the one-regime model fitted to the same sample. It is used by both estimation methods. Default is \code{0.01}; \code{0} means no floor; the value must be at most \code{1}. With one series, every regime variance is at least \code{variance_constraint} times the one-regime variance (so a regime standard deviation is at least 10\% of the one-regime standard deviation by default). With several series see \code{variance_constraint_rule}.
#'    The floor is needed because the likelihood of a Gaussian mixture or Markov switching model is unbounded: a regime variance driven to zero on a few observations sends the likelihood to infinity, so the unconstrained maximum likelihood estimate does not exist (Kiefer and Wolfowitz, 1956; Day, 1969; Hamilton, 1994, p. 689). Bounding the regime variances restores a well-defined maximizer (Hathaway, 1985, 1986, who bounds the ratios of the component scales); the data-dependent form used here follows Kasahara and Shimotsu (2018), on the variance scale.
#'    Under \code{method = "EM"} a variance update that falls outside the bounds is set to the nearest bound in each iteration, which is the exact maximization of that step subject to the bounds; under \code{method = "MLE"} the bounds are inequality constraints of the optimizer. Fitted variances that end at the floor are reported in \code{sigma_floor_binding} and their standard errors are \code{NA} (they are estimates at a bound). The floor itself is returned in \code{sigma_floor}: a number with one series, and with several series under the default rule the matrix \code{variance_constraint * S}, where \code{S} is the covariance matrix of the one-regime model.
#'  \item variance_constraint_upp: Optional upper bound (ceiling) on the regime variances, as a multiple of the variance of the one-regime model fitted to the same sample. Default is \code{NULL} (no ceiling). The value must be at least \code{1} and larger than \code{variance_constraint}. A ceiling is not needed to estimate a model; set one only when a procedure you use requires the variances to be bounded above.
#'    Choosing the value: if the least frequent regime occurs a share \code{w} of the time, its variance at the true parameter values is at most about \code{1/w} times the one-regime variance, so the ceiling should be several times larger than \code{1/w} (a ceiling of \code{10} is safe only if every regime holds well over 10\% of the sample; a smaller ceiling cuts off a rare regime with a large variance).
#'    Fitted variances that end at the ceiling are reported in \code{sigma_ceiling_binding} and their standard errors are \code{NA}. The ceiling itself is returned in \code{sigma_ceiling} (\code{Inf} when there is none). With several series a ceiling requires \code{variance_constraint_rule = "relative"}.
#'  \item variance_constraint_rule: Form of the bounds when there are several series; it has no effect with one series. With \code{S} the covariance matrix of the one-regime model and \code{Sigma} a regime covariance matrix: \code{"relative"} (default) requires \code{Sigma - variance_constraint * S} to be positive semidefinite, and \code{variance_constraint_upp * S - Sigma} to be positive semidefinite when a ceiling is set.
#'    In words: for every combination of the series, the variance of that combination in each regime is at least \code{variance_constraint} times (and at most \code{variance_constraint_upp} times) its variance in the one-regime model. These bounds do not depend on the units in which the series are measured, like the multivariate condition of Hathaway (1985); the estimates then do not depend on the units either, up to the convergence tolerance of the estimation (\code{ltol}, \code{thtol}).
#'    \code{"trace"} requires the smallest eigenvalue of \code{Sigma} to be at least \code{variance_constraint * trace(S)/q}. It depends on the units of the series (a series measured on a much smaller scale than the others is then held far above its own variance) and it has no ceiling.
#'  \item em_variance_constraint: Earlier name of \code{variance_constraint}; still accepted, and read only when \code{method = "EM"}. \code{0} or a negative value means no floor (\code{variance_constraint} itself may not be negative).
#'  \item transition_constraint: Double bounding the transition probabilities away from 0 and 1 during
#'    estimation: \code{p_ij >= transition_constraint} for every entry of the transition matrix. Because the
#'    columns sum to 1, this also bounds every entry from above: each entry is at most \code{1 -
#'    (k-1)*transition_constraint}, so at \code{k > 2} choose the bound with this cap in mind (a bound of 0.05
#'    caps the diagonal entries at 0.90 for \code{k = 3}). It must be less than \code{1/k} (otherwise no
#'    transition matrix satisfies it, which is an error); \code{0} (the default) means no bound, and a negative
#'    value is an error. The bound applies under both estimation methods. With \code{method = "EM"} the constrained
#'    update of the transition matrix is the exact maximizer of the expected complete-data log-likelihood over the
#'    bounded set (a water-filling solution), so the monotone-ascent property of the EM algorithm is preserved
#'    (Kim and Taylor, 1995), and starting values are projected onto the bounded set. With \code{method = "MLE"}
#'    the bound is imposed as lower limits on the transition probabilities in the optimizer, combined with any
#'    limits given in \code{mle_theta_low}. Intended for procedures whose theory requires transition probabilities
#'    bounded away from 0 and 1 (Kasahara and Shimotsu, 2018; Qu and Zhuo, 2021; Rodriguez-Rondon and Dufour,
#'    2026). Fitted entries at the bound are reported in \code{P_constraint_binding} and have no standard error
#'    (\code{NA}; see \code{\link{thetaSE}}). In the testing functions the same bound can be set for the null and
#'    the alternative model through \code{transition_constraint_h0} and \code{transition_constraint_h1} (see
#'    \code{\link{LMCLRTest}}).
#'  \item em_transition_constraint: Earlier name of \code{transition_constraint}, still accepted with the same
#'    meaning (it applies under both estimation methods). Supply one of the two names; supplying both with
#'    different values is an error. The fitted model reports the bound in force under both names, in its outputs
#'    and in its stored \code{control}; when reusing that stored control with a different bound, change both names
#'    or remove one.
#'  \item method: string determining which method to use. Options are \code{'EM'} for EM algorithm or \code{'MLE'} for Maximum Likelihood Estimation.  Default is \code{'EM'}. Any other value is an error.
#'  \item maxit: integer determining the maximum number of EM iterations.
#'  \item thtol: double determining the convergence criterion for the relative change in the parameter estimates \code{theta} between iterations (used when \code{conv} is \code{"theta"}, \code{"both"}, or \code{"both-A"}). Default is \code{1e-6}.
#'  \item ltol: double determining the convergence criterion for the relative change in the log-likelihood between iterations (used when \code{conv} is \code{"loglik"}, \code{"both"}, \code{"loglik-A"}, or \code{"both-A"}). Default is \code{1e-7}.
#'  \item conv: string determining the EM convergence criterion. \code{"loglik"} (the default) stops on the relative change in the log-likelihood; \code{"theta"} stops on the relative change in the parameters (the convention of Hamilton, 1994); \code{"both"} requires both, following Krolzig (1997); \code{"loglik-A"} and \code{"both-A"} replace the log-likelihood test with the Aitken-accelerated criterion of Bohning et al. (1994) and McLachlan and Krishnan (2008). Default is \code{"loglik"}.
#'  \item em_best_iterate: Boolean. If \code{TRUE} (the default), the EM returns the iterate with the highest log-likelihood visited along the iteration path, with the smoothed probabilities, residuals, and log-likelihood evaluated at that iterate. The filter is initialized at the ergodic distribution implied by the transition matrix, whose dependence on the transition probabilities the EM update does not account for, so individual iterations can reduce the log-likelihood slightly; this option makes the returned fit the best one visited. If \code{FALSE}, the final iterate is returned. The output element \code{descents} reports the number of likelihood decreases observed along the path.
#'  \item maxit_converge: integer determining the maximum number of initial values attempted until solution is finite. For example, if parameters in \code{theta} or \code{logLike} are \code{NaN} another set of initial values (up to \code{maxit_converge}) is attempted until finite values are returned. This does not occur frequently for most types of data but may be useful in some cases. Once finite values are obtained, this counts as one iteration towards \code{use_diff_init}. Default is \code{10}.
#'  \item use_diff_init: integer determining how many different initial values to try (that do not return \code{NaN}; see \code{maxit_converge}). Default is \code{1}.
#'  \item mle_stationary_constraint: Boolean determining if only stationary solutions are considered (if \code{TRUE}) or not (if \code{FALSE}). Default is \code{TRUE}.
#'  \item mle_variance_constraint: Earlier name of \code{variance_constraint}; still accepted, and read only when \code{method = "MLE"}. A negative value removes every restriction on the variances under that method (\code{variance_constraint} itself may not be negative).
#'  \item mle_theta_low: Vector with lower bounds on parameters (Used only if method = "MLE"). Default is \code{NULL}.
#'  \item mle_theta_upp: Vector with upper bounds on parameters (Used only if method = "MLE"). Default is \code{NULL}.
#' }
#' 
#' @return List of class \code{MSVARmdl} (\code{S3} object) with model attributes including:
#' \itemize{
#'   \item y: a \code{(T-p x q)} matrix of observations.
#'   \item X: a \code{(T-p x p*q + const)} matrix of lagged observations with a leading column of \code{1}s.
#'   \item x: a \code{(T-p x p*q)} matrix of lagged observations.
#'   \item fitted: a \code{(T-p x q)} matrix of fitted values.
#'   \item resid: a \code{(T-p x q)} matrix of residuals.
#'   \item intercept: a \code{(k x q)} matrix of estimated intercepts of each process.
#'   \item mu: a \code{(k x q)} matrix of estimated means of each process.
#'   \item beta: a list containing \code{k} separate \code{((1 + p*q) x q)} matrix of estimated coefficients for each regime.  
#'   \item phi: estimates of autoregressive coefficients.
#'   \item Fmat: Companion matrix containing autoregressive coefficients.
#'   \item stdev: List with \code{k} \code{(q x q)} matrices with estimated standard deviation on the diagonal.
#'   \item sigma: List with \code{k} \code{(q x q)} matrices with estimated covariance matrix.
#'   \item theta: vector containing: the means (\code{q} entries per regime, regime by regime; one set when \code{msmu=FALSE}), \code{vec(t(phi))}, \code{vech(sigma)} for each regime (one when \code{msvar=FALSE}), and \code{vec(P)} (the transition matrix, column by column).
#'   \item theta_mu_ind: vector indicating location of mean with \code{1} and \code{0} otherwise.
#'   \item theta_sig_ind: vector indicating location of variance and covariances with \code{1} and \code{0} otherwise.
#'   \item theta_var_ind: vector indicating location of variances with \code{1} and \code{0} otherwise.
#'   \item theta_P_ind: vector indicating location of transition matrix elements with \code{1} and \code{0} otherwise.
#'   \item stationary: Boolean indicating if process is stationary if \code{TRUE} or non-stationary if \code{FALSE}.
#'   \item n: number of observations used in the fit (\code{T-p}).
#'   \item p: number of autoregressive lags.
#'   \item q: number of series.
#'   \item k: number of regimes in estimated model.
#'   \item P: a \code{(k x k)} transition matrix.
#'   \item pinf: a \code{(k x 1)} vector with limiting probabilities of each regime.
#'   \item St: a \code{(T-p x k)} matrix with smoothed probabilities of each regime at each time \code{t}.
#'   \item regime_empty: Logical vector of length \code{k}: \code{TRUE} for a regime whose smoothed probabilities sum to less than \code{1e-6} times the number of observations, that is, a regime to which the fit assigns essentially no observations. The fit then uses fewer regimes than \code{k}, although it can report \code{converged = TRUE}. The EM algorithm does not update the variance or the transition probabilities of such a regime: they keep the values they had when the regime emptied, so they are not estimates. When the mean switches, the means of all regimes are solved jointly, and with an empty regime that system cannot be solved: the means of every regime, including the regimes in use, can then stay at their previous values. A fit with an empty regime should therefore be re-estimated with fewer regimes or other starting values.
#'   \item deltath: double with the maximum relative change in vector \code{theta} on the last iteration.
#'   \item iterations: number of EM iterations performed to achieve convergence (if less than \code{maxit}).
#'   \item converged: Boolean. \code{TRUE} if the \code{conv} convergence criterion was met before \code{maxit} iterations, \code{FALSE} otherwise.
#'   \item theta_0: vector of initial values used.
#'   \item init_used: number of different initial values used to get a finite solution. See description of input \code{maxit_converge}.
#'   \item msmu: Boolean. If \code{TRUE} model was estimated with switch in mean. If \code{FALSE} model was estimated with constant mean.
#'   \item msvar: Boolean. If \code{TRUE} model was estimated with switch in variance. If \code{FALSE} model was estimated with constant variance.
#'   \item control: List with model options used.
#'   \item logLike: log-likelihood.
#'   \item AIC: Akaike information criterion.
#'   \item BIC: Bayesian (Schwarz) information criterion.
#'   \item Hess: Hessian of the log-likelihood with respect to the free parameters (see \code{\link{thetaSE}}), approximated using \code{\link[numDeriv]{hessian}}. Only returned if \code{getSE=TRUE}.
#'   \item info_mat: Covariance matrix of \code{theta} (despite its name, not the information matrix), obtained from \code{Hess} (see \code{\link{thetaSE}}); \code{NA} for parameters without a standard error. Only returned if \code{getSE=TRUE}.
#'   \item se_status: \code{"regular"}, \code{"flat"} (the likelihood is flat in some direction: the parameters involved are not identified and have \code{NA}), \code{"not_maximum"} (the reported point is not a local maximum: all \code{NA}) or \code{"nonfinite"} (the log-likelihood could not be evaluated near the estimate: all \code{NA}). See \code{\link{thetaSE}}. Only returned if \code{getSE=TRUE}.
#'   \item se_fixed: Logical vector, \code{TRUE} for parameters estimated at a bound (a variance at the floor or at the ceiling, a transition probability at a user bound or within \code{1/n} of 0 or 1, with \code{n} the number of observations, the autoregressive coefficients when \code{stationarity_constraint} is binding). These have no standard error, and the standard errors of the other parameters are computed as if they were known (see \code{\link{thetaSE}}). Only returned if \code{getSE=TRUE}.
#'   \item nearPD_used: Deprecated; always \code{FALSE} (no repair of the Hessian is performed). Only returned if \code{getSE=TRUE}.
#'   \item theta_se: standard errors of parameters in \code{theta}.  Only returned if \code{getSE=TRUE}.
#'   \item trace: List with Lists of estimation output for each initial value used due to \code{use_diff_init > 1}.
#' }
#'
#' @references Dempster, A. P., N. M. Laird, and D. B. Rubin. 1977. “Maximum Likelihood from Incomplete Data via the EM Algorithm.” \emph{Journal of the Royal Statistical Society}. Series B 39 (1): 1–38..
#' @references Böhning, D., E. Dietz, R. Schaub, P. Schlattmann, and B. G. Lindsay. 1994. “The distribution of the likelihood ratio for mixtures of densities from the one-parameter exponential family.” \emph{Annals of the Institute of Statistical Mathematics} 46 (2): 373–388.
#' @references McLachlan, G. J., and T. Krishnan. 2008. \emph{The EM Algorithm and Extensions}. 2nd ed. Hoboken, New Jersey: John Wiley & Sons.
#' @references Krolzig, Hans-Martin. 1997. “The markov-switching vector autoregressive model.”. Springer.
#'  
#' @seealso \code{\link{VARmdl}}
#' @example /inst/examples/MSVARmdl_examples.R
#' @export
MSVARmdl <- function(Y, p, k, control = list()){
  # ----- Set control values
  con <- list(getSE = TRUE,
              se_method = "hessian",
              msmu = TRUE,
              msvar = TRUE,
              init_theta = NULL,
              init_theta_extra = NULL,
              em_variance_constraint = 0.01,
              variance_constraint = NULL,
              variance_constraint_upp = NULL,
              variance_constraint_rule = "relative",
              em_transition_constraint = 0,
              transition_constraint = 0,
              stationarity_constraint = 0,
              init_method = NULL,
              method = "EM",
              maxit = 1000,
              thtol = 1.e-6,
              ltol = 1.e-7,
              conv = "loglik",
              em_best_iterate = TRUE,
              maxit_converge = 10,
              use_diff_init = 1,
              mle_stationary_constraint = TRUE,
              mle_variance_constraint = 0.01,
              mle_theta_low = NULL,
              mle_theta_upp = NULL)
  # ----- Perform some checks for controls
  nmsC <- names(con)
  con[(namc <- names(control))] <- control
  if(length(noNms <- namc[!namc %in% nmsC])){
    warning("unknown names in control: ", paste(noNms,collapse=", ")) 
  }
  con$method <- .validate_method(con[["method"]], "MSVARmdl")
  # 'variance_constraint' and its earlier names 'em_variance_constraint' and
  # 'mle_variance_constraint' are brought to one value, stored under the three
  # names; different values are an error, and a negative earlier name (no
  # floor) is kept under that name only (see .resolve_variance_constraint())
  con <- .resolve_variance_constraint(con, namc, "MSVARmdl")
  if (k<2){
    stop("value for 'k' must be greater than or equal to 2.")
  }
  # ----- Settings of the estimation routines
  con$conv <- match.arg(con$conv, c("theta", "loglik", "both", "loglik-A", "both-A"))
  .validate_count(con[["use_diff_init"]], "use_diff_init", "MSVARmdl")
  .validate_count(con[["maxit_converge"]], "maxit_converge", "MSVARmdl")
  optim_options <- list(maxit = con$maxit, thtol = con$thtol, ltol = con$ltol, conv = con$conv,
                        em_best_iterate = con$em_best_iterate)
  # ----- One-regime fit of the same data. It has two roles. Its estimates
  # centre and scale the random starting values of the means and variances,
  # give the starting autoregressive and regressor coefficients, and are the
  # reference of the variance constraint. And its list (data, lagged values, dimensions) is the object passed to
  # the estimation routines; the settings they read are added to it below
  # (msmu, msvar, sigma_con, sigma_floor, P_bound, and under MLE
  # mle_stationary_constraint and mle_variance_constraint).
  init_control <- list(const = TRUE, getSE = FALSE)
  init_mdl <- .fit_one_regime(VARmdl(Y, p = p, control = init_control), "MSVARmdl", NCOL(Y))
  init_mdl$msmu <- con$msmu
  init_mdl$msvar <- con$msvar
  # ----- Variance constraint, with c = variance_constraint (the floor) and
  # K = variance_constraint_upp (the ceiling, if set): every regime variance is
  # kept at or above c times the variance of the one-regime fit of this sample
  # and at or below K times it. For several series, under the default
  # "relative" rule c Sigma_lin <= Sigma_j <= K Sigma_lin, and under "trace" the
  # smallest eigenvalue of Sigma_j is at least c tr(Sigma_lin)/q (see
  # .sigma_constraint()). The floor rules out the degenerate fits in which a
  # regime variance collapses to zero and the likelihood is unbounded; the
  # estimator is constrained maximum likelihood.
  # 'sigma_con' holds the whole constraint and is what the estimation routines
  # read. 'sigma_floor' repeats the floor as one number (0 under the "relative"
  # rule with several series, where the floor is a matrix) for code that
  # receives a model list without 'sigma_con'. The output entry of the same
  # name, set further below, is the floor as reported to the user.
  init_mdl$sigma_con <- .sigma_constraint(init_mdl$sigma, con, "MSVARmdl")
  init_mdl$sigma_floor <- if (init_mdl$sigma_con$rel) 0 else init_mdl$sigma_con$lo
  # ----- Transition-probability bound: p_ij >= eps, with eps given by the
  # control transition_constraint (or its earlier name em_transition_constraint);
  # an absolute probability, 0 disables. Imposed by the EM M-step or, under
  # MLE, as lower limits in the optimizer. eps must be less than 1/k.
  con <- .resolve_transition_constraint(con, namc, "MSVARmdl", k)
  init_mdl$P_bound <- if (isTRUE(con$em_transition_constraint > 0)) con$em_transition_constraint else 0
  if (.validate_stationarity_constraint(con[["stationarity_constraint"]], "MSVARmdl") > 0){
    stop("MSVARmdl: 'stationarity_constraint' is not implemented for multivariate models (the VAR stationarity region requires its own constrained-update design); it is available for the univariate AR classes.")
  }
  .validate_switching(k, con$msmu, con$msvar)
  if (!is.null(con$init_theta)){
    .validate_init_theta(con$init_theta, k, init_mdl$q, init_mdl$p,
                         if (is.null(init_mdl$Z)) 0L else ncol(init_mdl$Z),
                         con$msmu, con$msvar)
  }
  # ----- Extra starting values given by the caller (for example the warm
  # starts: the fitted null model written in the parameter space of the larger
  # model). They are tried before the random
  # starting values and compete with them on the log-likelihood (see
  # .fit_from_starts()). A single vector is put in a list; vectors with entries
  # that are not finite are dropped.
  if (!is.null(con$init_theta_extra) && !is.list(con$init_theta_extra)){
    con$init_theta_extra <- list(con$init_theta_extra)
  }
  con$init_theta_extra <- Filter(function(th) all(is.finite(th)), con$init_theta_extra)
  # ----- Settings read only by the MLE routine
  if (con$method=="MLE"){
    optim_options$mle_theta_low <- con$mle_theta_low
    optim_options$mle_theta_upp <- con$mle_theta_upp
    init_mdl$mle_stationary_constraint <- con$mle_stationary_constraint
    init_mdl$mle_variance_constraint <- con$mle_variance_constraint
  }
  output_all <- list()
  if (is.null(con$init_theta)==TRUE){
    # ----- Estimate from the extra starting values and from 'use_diff_init'
    # random ones, and keep the fit with the highest log-likelihood
    fit_start <- if (con$method=="EM") function(theta_0) MSVARmdl_em(theta_0, init_mdl, k, optim_options)
                 else function(theta_0) MSVARmdl_mle(theta_0, init_mdl, k, optim_options)
    fits <- .fit_from_starts(con$init_theta_extra, con$use_diff_init, con$maxit_converge, con$method,
                             draw_start = function() initVals_MSVARmdl(init_mdl, k), fit_start = fit_start)
    output <- fits$best
    output_all <- fits$all
  }else{
    # ----- Estimate from the starting values provided
    if (con$method=="EM"){
      output <- MSVARmdl_em(con$init_theta, init_mdl, k, optim_options)
    }else if (con$method=="MLE"){
      output <- MSVARmdl_mle(con$init_theta, init_mdl, k, optim_options)
    }
    output$theta_0 <- con$init_theta
    output$init_used <- 1
  }
  q <- ncol(Y)
  if (is.null(output$mu)) {
    stop("MSVARmdl estimation failed for every starting value (each start exhausted 'maxit_converge' attempts). ",
         "Verify the data or increase 'use_diff_init'/'maxit_converge'.")
  }
  # a common mean is reported with one row per regime (the same row repeated),
  # whatever shape the estimation routine returned
  if (con$msmu==FALSE){
    output$mu     <- .theta_mu_kq(output$theta, k, q, con$msmu)
  }
  # Intercept of each regime, the one the process would have if it stayed in
  # that regime: (I - Phi_1 - ... - Phi_p) mu_j, computed as the first q entries
  # of (I - F) (mu_j', ..., mu_j')', with F the companion matrix. 'beta' has one
  # list entry per regime: intercept, then the autoregressive coefficients.
  output$Fmat    <- companionMat(output$phi, p, q)
  inter <- matrix(0,k,q)
  beta <- list()
  stdev <- list()
  for(xk in 1:k){
    nu_tmp <- (diag(q*p)-output$Fmat)%*%as.matrix(rep(output$mu[xk,],p))
    inter[xk,] <- nu_tmp[(1:(q))]
    beta[[xk]] <- rbind(inter[xk,],t(output$phi))
    stdev[[xk]] = diag(sqrt(diag(output$sigma[[xk]])))
  }
  betaZ <- NULL
  # Position indicators: 0/1 vectors of the length of theta, one per group of
  # parameters. theta is ordered: means by regime, autoregressive
  # coefficients, covariance entries by regime (lower triangle), transition
  # matrix by column.
  # Column j of the transition matrix holds the probabilities of moving from
  # regime j and sums to 1.
  # A block that does not switch has the size of one regime. 'beta' marks every
  # parameter other than the covariance entries and the transition
  # probabilities, 'sig' all covariance entries and 'var' the variances among
  # them.
  Nsig <- (q*(q+1))/2
  phi_len <- q*p*q 
  theta_beta_ind  <- c(rep(1, length(output$theta) - (Nsig + Nsig*(con$msvar*(k-1)) + k*k)), rep(0,Nsig + Nsig*(con$msvar*(k-1)) + k*k))
  theta_mu_ind    <- c(rep(1, q + q*(k-1)*con$msmu), rep(0, length(output$theta) - (q + q*(k-1)*con$msmu)))
  theta_phi_ind   <- c(rep(0, q + q*(k-1)*con$msmu), rep(1,phi_len), rep(0, k*k + Nsig + Nsig*(con$msvar*(k-1))))
  theta_x_ind     <- c(rep(0, length(output$theta)))
  theta_sig_ind   <- c(rep(0, q + q*(k-1)*con$msmu + phi_len), rep(1, Nsig + Nsig*(k-1)*con$msvar), rep(0, k*k))
  theta_var_ind   <- c(rep(0, q + q*(k-1)*con$msmu + phi_len), rep(t(covar_vech(diag(q))), 1+(k-1)*con$msvar), rep(0, k*k))
  theta_P_ind     <- c(rep(0, q + q*(k-1)*con$msmu + phi_len + Nsig + Nsig*(k-1)*con$msvar), rep(1, k*k))
  # NULL when the roots cannot be computed (coefficients that are not finite)
  stationary <- NULL
  try(
    stationary    <- all(Mod(eigen(output$Fmat)$values)<1)  
  )
  # ----- Output
  out <- list(y = init_mdl$y, X = init_mdl$X, x = init_mdl$x, resid = output$resid, 
              mu = output$mu, intercept = inter, phi = output$phi, betaZ = betaZ, beta = beta,
              stdev = stdev, sigma = output$sigma, theta = output$theta, 
              theta_mu_ind = theta_mu_ind, theta_phi_ind = theta_phi_ind, theta_x_ind = theta_x_ind, theta_beta_ind = theta_beta_ind,
              theta_sig_ind = theta_sig_ind, theta_var_ind = theta_var_ind, theta_P_ind = theta_P_ind, 
              stationary = stationary, n = init_mdl$n, q = q, p = p, k = k, control = con,
              P = output$P, pinf = output$pinf, St = output$St, logLike = output$logLike,  
              deltath = output$deltath, iterations = output$iterations, converged = output$converged, descents = output$descents, convergence_code = output$convergence_code, theta_0 = output$theta_0,
              init_used = output$init_used, msmu = con$msmu, msvar = con$msvar)
  # Define class
  class(out) <- "MSVARmdl"
  # other output
  out$Fmat    <- output$Fmat
  out$fitted  <- stats::fitted(out)
  out$AIC     <- stats::AIC(out)
  out$BIC     <- stats::BIC(out)
  # names of the entries of theta
  phi_n_tmp <- expand.grid((1:q),(1:p),(1:q))
  mu_n_tmp <- expand.grid((1:q),(1:k))
  sig_n_tmp <- expand.grid(covar_vech(t(matrix(as.double(sapply((1:q),  function(x) paste0(x, (1:q)))), q,q))),(1:k))
  names(out$theta) <- c(if (con$msmu==TRUE) paste0("mu_",mu_n_tmp[,1],",",mu_n_tmp[,2]) else  paste0("mu_",(1:q)),
                        paste0("phi_",paste0(phi_n_tmp[,2],",",phi_n_tmp[,3],phi_n_tmp[,1])),
                        if (con$msvar==TRUE) paste0("sig_",sig_n_tmp[,1],",",sig_n_tmp[,2]) else paste0("sig_",covar_vech(t(matrix(as.double(sapply((1:q),  function(x) paste0(x, (1:q)))), q,q)))),
                        paste0("p_",c(sapply((1:k),  function(x) paste0(x, (1:k)) ))))
  # ----- Variance constraint: the settings, the bounds, and the regimes at a bound
  out$em_variance_constraint <- con$em_variance_constraint
  # (assigned as list elements so that the names exist even when a value is NULL)
  out["variance_constraint"] <- list(con[["variance_constraint"]])
  out["variance_constraint_upp"] <- list(con[["variance_constraint_upp"]])
  out$variance_constraint_rule <- con$variance_constraint_rule
  out$sigma_con <- init_mdl$sigma_con
  out$sigma_floor <- .sigma_bound_value(init_mdl$sigma_con, "floor")
  out$sigma_floor_binding <- .sigma_bound_binding(out$sigma, init_mdl$sigma_con, "floor")
  out$sigma_ceiling <- .sigma_bound_value(init_mdl$sigma_con, "ceiling")
  out$sigma_ceiling_binding <- .sigma_bound_binding(out$sigma, init_mdl$sigma_con, "ceiling")
  # ----- Regimes left without observations (see .regime_empty())
  out$regime_empty <- .regime_empty(out$St)
  out$em_transition_constraint <- con$em_transition_constraint
  out$transition_constraint <- con$transition_constraint
  out$P_constraint_binding <- .P_bound_binding(out$P, init_mdl$P_bound)
  if (con$getSE==TRUE){
    # Parameters at a binding constraint (variance floor, transition bound,
    # stationarity margin) are held fixed inside .compute_se(): they get NA and
    # the other standard errors are those of the model with them fixed.
    out <- .compute_se(out, if (identical(con$se_method, "louis")) "louis" else "hessian")
  }
  # the fits from all starting values (none with 'init_theta', which is one fit)
  if (is.null(con$init_theta)){
    out$trace <- output_all
  }
  return(out)
}




#' @title Markov-switching vector autoregressive model with exogenous regressors
#'
#' @description This function estimates a Markov-switching vector autoregressive model with exogenous regressors.
#'
#' @param Y (\code{T x q}) vector with observational data.
#' @param p integer for the number of lags to use in estimation. Must be greater than or equal to \code{1}.
#' @param k integer for the number of regimes to use in estimation. Must be greater than or equal to \code{2}.
#' @param Z a \code{(T x qz)} matrix of exogenous regressors.
#' @param control List with optimization options including:
#' \itemize{
#'  \item getSE: Boolean. If \code{TRUE} standard errors are computed and returned. If \code{FALSE} standard errors are not computed. Default is \code{TRUE}.
#'  \item se_method: String determining the standard-error method. Options are \code{"hessian"} (default; see \code{\link{thetaSE}}) and \code{"louis"}: the standard errors one would have if the regimes were observed, which are usually smaller than the Hessian-based ones (in theory never larger); use them only as a diagnostic (see \code{\link{thetaSE_louis}}).
#'  \item msmu: Boolean. If \code{TRUE} model is estimated with switch in mean. If \code{FALSE} model is estimated with constant mean. Default is \code{TRUE}.
#'  \item msvar: Boolean. If \code{TRUE} model is estimated with switch in variance. If \code{FALSE} model is estimated with constant variance. Default is \code{TRUE}.
#'  \item init_theta: vector of initial values, in the order and with the length of \code{theta} (see \code{theta} under Value). This is optional. Default is \code{NULL}, in which case \code{\link{initVals_MSVARXmdl}} is used to generate initial values. The last \code{k*k} entries must be \code{vec(P)} (column-major) with entries in [0,1] and columns summing to 1; invalid values raise an error.
#'  \item init_theta_extra: List of additional deterministic starting vectors (same parameter ordering as \code{theta}) that are attempted first and compete with the \code{use_diff_init} random starts on log-likelihood (used internally by the Monte Carlo LR tests for warm starts; see \code{\link{warmstart_theta}}). Unlike \code{init_theta}, these do not bypass the multi-start search. Non-finite vectors are dropped; a wrong-length vector falls back to a random start. Default is \code{NULL}.
#'  \item init_method: Passive marker used by the Monte Carlo LR testing functions (\code{"warmstart"} or \code{"random"}); it has no effect on direct estimation. Default is \code{NULL}.
#'  \item variance_constraint: Lower bound (floor) on the regime variances, as a fraction of the variance of the one-regime model fitted to the same sample. It is used by both estimation methods. Default is \code{0.01}; \code{0} means no floor; the value must be at most \code{1}. With one series, every regime variance is at least \code{variance_constraint} times the one-regime variance (so a regime standard deviation is at least 10\% of the one-regime standard deviation by default). With several series see \code{variance_constraint_rule}.
#'    The floor is needed because the likelihood of a Gaussian mixture or Markov switching model is unbounded: a regime variance driven to zero on a few observations sends the likelihood to infinity, so the unconstrained maximum likelihood estimate does not exist (Kiefer and Wolfowitz, 1956; Day, 1969; Hamilton, 1994, p. 689). Bounding the regime variances restores a well-defined maximizer (Hathaway, 1985, 1986, who bounds the ratios of the component scales); the data-dependent form used here follows Kasahara and Shimotsu (2018), on the variance scale.
#'    Under \code{method = "EM"} a variance update that falls outside the bounds is set to the nearest bound in each iteration, which is the exact maximization of that step subject to the bounds; under \code{method = "MLE"} the bounds are inequality constraints of the optimizer. Fitted variances that end at the floor are reported in \code{sigma_floor_binding} and their standard errors are \code{NA} (they are estimates at a bound). The floor itself is returned in \code{sigma_floor}: a number with one series, and with several series under the default rule the matrix \code{variance_constraint * S}, where \code{S} is the covariance matrix of the one-regime model.
#'  \item variance_constraint_upp: Optional upper bound (ceiling) on the regime variances, as a multiple of the variance of the one-regime model fitted to the same sample. Default is \code{NULL} (no ceiling). The value must be at least \code{1} and larger than \code{variance_constraint}. A ceiling is not needed to estimate a model; set one only when a procedure you use requires the variances to be bounded above.
#'    Choosing the value: if the least frequent regime occurs a share \code{w} of the time, its variance at the true parameter values is at most about \code{1/w} times the one-regime variance, so the ceiling should be several times larger than \code{1/w} (a ceiling of \code{10} is safe only if every regime holds well over 10\% of the sample; a smaller ceiling cuts off a rare regime with a large variance).
#'    Fitted variances that end at the ceiling are reported in \code{sigma_ceiling_binding} and their standard errors are \code{NA}. The ceiling itself is returned in \code{sigma_ceiling} (\code{Inf} when there is none). With several series a ceiling requires \code{variance_constraint_rule = "relative"}.
#'  \item variance_constraint_rule: Form of the bounds when there are several series; it has no effect with one series. With \code{S} the covariance matrix of the one-regime model and \code{Sigma} a regime covariance matrix: \code{"relative"} (default) requires \code{Sigma - variance_constraint * S} to be positive semidefinite, and \code{variance_constraint_upp * S - Sigma} to be positive semidefinite when a ceiling is set.
#'    In words: for every combination of the series, the variance of that combination in each regime is at least \code{variance_constraint} times (and at most \code{variance_constraint_upp} times) its variance in the one-regime model. These bounds do not depend on the units in which the series are measured, like the multivariate condition of Hathaway (1985); the estimates then do not depend on the units either, up to the convergence tolerance of the estimation (\code{ltol}, \code{thtol}).
#'    \code{"trace"} requires the smallest eigenvalue of \code{Sigma} to be at least \code{variance_constraint * trace(S)/q}. It depends on the units of the series (a series measured on a much smaller scale than the others is then held far above its own variance) and it has no ceiling.
#'  \item em_variance_constraint: Earlier name of \code{variance_constraint}; still accepted, and read only when \code{method = "EM"}. \code{0} or a negative value means no floor (\code{variance_constraint} itself may not be negative).
#'  \item transition_constraint: Double bounding the transition probabilities away from 0 and 1 during
#'    estimation: \code{p_ij >= transition_constraint} for every entry of the transition matrix. Because the
#'    columns sum to 1, this also bounds every entry from above: each entry is at most \code{1 -
#'    (k-1)*transition_constraint}, so at \code{k > 2} choose the bound with this cap in mind (a bound of 0.05
#'    caps the diagonal entries at 0.90 for \code{k = 3}). It must be less than \code{1/k} (otherwise no
#'    transition matrix satisfies it, which is an error); \code{0} (the default) means no bound, and a negative
#'    value is an error. The bound applies under both estimation methods. With \code{method = "EM"} the constrained
#'    update of the transition matrix is the exact maximizer of the expected complete-data log-likelihood over the
#'    bounded set (a water-filling solution), so the monotone-ascent property of the EM algorithm is preserved
#'    (Kim and Taylor, 1995), and starting values are projected onto the bounded set. With \code{method = "MLE"}
#'    the bound is imposed as lower limits on the transition probabilities in the optimizer, combined with any
#'    limits given in \code{mle_theta_low}. Intended for procedures whose theory requires transition probabilities
#'    bounded away from 0 and 1 (Kasahara and Shimotsu, 2018; Qu and Zhuo, 2021; Rodriguez-Rondon and Dufour,
#'    2026). Fitted entries at the bound are reported in \code{P_constraint_binding} and have no standard error
#'    (\code{NA}; see \code{\link{thetaSE}}). In the testing functions the same bound can be set for the null and
#'    the alternative model through \code{transition_constraint_h0} and \code{transition_constraint_h1} (see
#'    \code{\link{LMCLRTest}}).
#'  \item em_transition_constraint: Earlier name of \code{transition_constraint}, still accepted with the same
#'    meaning (it applies under both estimation methods). Supply one of the two names; supplying both with
#'    different values is an error. The fitted model reports the bound in force under both names, in its outputs
#'    and in its stored \code{control}; when reusing that stored control with a different bound, change both names
#'    or remove one.
#'  \item method: string determining which method to use. Options are \code{'EM'} for EM algorithm or \code{'MLE'} for Maximum Likelihood Estimation.  Default is \code{'EM'}. Any other value is an error.
#'  \item maxit: integer determining the maximum number of EM iterations.
#'  \item thtol: double determining the convergence criterion for the relative change in the parameter estimates \code{theta} between iterations (used when \code{conv} is \code{"theta"}, \code{"both"}, or \code{"both-A"}). Default is \code{1e-6}.
#'  \item ltol: double determining the convergence criterion for the relative change in the log-likelihood between iterations (used when \code{conv} is \code{"loglik"}, \code{"both"}, \code{"loglik-A"}, or \code{"both-A"}). Default is \code{1e-7}.
#'  \item conv: string determining the EM convergence criterion. \code{"loglik"} (the default) stops on the relative change in the log-likelihood; \code{"theta"} stops on the relative change in the parameters (the convention of Hamilton, 1994); \code{"both"} requires both, following Krolzig (1997); \code{"loglik-A"} and \code{"both-A"} replace the log-likelihood test with the Aitken-accelerated criterion of Bohning et al. (1994) and McLachlan and Krishnan (2008). Default is \code{"loglik"}.
#'  \item em_best_iterate: Boolean. If \code{TRUE} (the default), the EM returns the iterate with the highest log-likelihood visited along the iteration path, with the smoothed probabilities, residuals, and log-likelihood evaluated at that iterate. The filter is initialized at the ergodic distribution implied by the transition matrix, whose dependence on the transition probabilities the EM update does not account for, so individual iterations can reduce the log-likelihood slightly; this option makes the returned fit the best one visited. If \code{FALSE}, the final iterate is returned. The output element \code{descents} reports the number of likelihood decreases observed along the path.
#'  \item maxit_converge: integer determining the maximum number of initial values attempted until solution is finite. For example, if parameters in \code{theta} or \code{logLike} are \code{NaN} another set of initial values (up to \code{maxit_converge}) is attempted until finite values are returned. This does not occur frequently for most types of data but may be useful in some cases. Once finite values are obtained, this counts as one iteration towards \code{use_diff_init}. Default is \code{10}.
#'  \item use_diff_init: integer determining how many different initial values to try (that do not return \code{NaN}; see \code{maxit_converge}). Default is \code{1}.
#'  \item mle_stationary_constraint: Boolean determining if only stationary solutions are considered (if \code{TRUE}) or not (if \code{FALSE}). Default is \code{TRUE}.
#'  \item mle_variance_constraint: Earlier name of \code{variance_constraint}; still accepted, and read only when \code{method = "MLE"}. A negative value removes every restriction on the variances under that method (\code{variance_constraint} itself may not be negative).
#'  \item mle_theta_low: Vector with lower bounds on parameters (Used only if method = "MLE"). Default is \code{NULL}.
#'  \item mle_theta_upp: Vector with upper bounds on parameters (Used only if method = "MLE"). Default is \code{NULL}.
#' }
#' 
#' @return List of class \code{MSVARmdl} (\code{S3} object) with model attributes including:
#' \itemize{
#'   \item y: a \code{(T-p x q)} matrix of observations.
#'   \item X: a \code{(T-p x (1 + p*q + qz))} matrix of lagged observations and regressors, with a leading column of \code{1}s.
#'   \item x: a \code{(T-p x p*q)} matrix of lagged observations.
#'   \item resid: a \code{(T-p x q)} matrix of residuals.
#'   \item fitted: a \code{(T-p x q)} matrix of fitted values.
#'   \item intercept: a \code{(k x q)} matrix of estimated intercepts of each process.
#'   \item mu: a \code{(k x q)} matrix of estimated means of each process.
#'   \item beta: a list containing \code{k} separate \code{((1 + p*q + qz) x q)} matrix of estimated coefficients for each regime.
#'   \item betaZ: a \code{(qz x q)} matrix of estimated exogenous regressor coefficients.
#'   \item phi: estimates of autoregressive coefficients.
#'   \item Fmat: Companion matrix containing autoregressive coefficients.
#'   \item stdev: List with \code{k} \code{(q x q)} matrices with estimated standard deviation on the diagonal.
#'   \item sigma: List with \code{k} \code{(q x q)} matrices with estimated covariance matrix.
#'   \item theta: vector containing: the means (\code{q} entries per regime, regime by regime; one set when \code{msmu=FALSE}), \code{vec(t(phi))}, \code{vec(betaZ)}, \code{vech(sigma)} for each regime (one when \code{msvar=FALSE}), and \code{vec(P)} (the transition matrix, column by column).
#'   \item theta_mu_ind: vector indicating location of mean with \code{1} and \code{0} otherwise.
#'   \item theta_sig_ind: vector indicating location of variance and covariances with \code{1} and \code{0} otherwise.
#'   \item theta_var_ind: vector indicating location of variances with \code{1} and \code{0} otherwise.
#'   \item theta_P_ind: vector indicating location of transition matrix elements with \code{1} and \code{0} otherwise.
#'   \item stationary: Boolean indicating if process is stationary if \code{TRUE} or non-stationary if \code{FALSE}.
#'   \item n: number of observations used in the fit (\code{T-p}).
#'   \item p: number of autoregressive lags.
#'   \item q: number of series.
#'   \item k: number of regimes in estimated model.
#'   \item P: a \code{(k x k)} transition matrix.
#'   \item pinf: a \code{(k x 1)} vector with limiting probabilities of each regime.
#'   \item St: a \code{(T-p x k)} matrix with smoothed probabilities of each regime at each time \code{t}.
#'   \item regime_empty: Logical vector of length \code{k}: \code{TRUE} for a regime whose smoothed probabilities sum to less than \code{1e-6} times the number of observations, that is, a regime to which the fit assigns essentially no observations. The fit then uses fewer regimes than \code{k}, although it can report \code{converged = TRUE}. The EM algorithm does not update the variance or the transition probabilities of such a regime: they keep the values they had when the regime emptied, so they are not estimates. When the mean switches, the means of all regimes are solved jointly, and with an empty regime that system cannot be solved: the means of every regime, including the regimes in use, can then stay at their previous values. A fit with an empty regime should therefore be re-estimated with fewer regimes or other starting values.
#'   \item deltath: double with the maximum relative change in vector \code{theta} on the last iteration.
#'   \item iterations: number of EM iterations performed to achieve convergence (if less than \code{maxit}).
#'   \item converged: Boolean. \code{TRUE} if the \code{conv} convergence criterion was met before \code{maxit} iterations, \code{FALSE} otherwise.
#'   \item theta_0: vector of initial values used.
#'   \item init_used: number of different initial values used to get a finite solution. See description of input \code{maxit_converge}.
#'   \item msmu: Boolean. If \code{TRUE} model was estimated with switch in mean. If \code{FALSE} model was estimated with constant mean.
#'   \item msvar: Boolean. If \code{TRUE} model was estimated with switch in variance. If \code{FALSE} model was estimated with constant variance.
#'   \item control: List with model options used.
#'   \item logLike: log-likelihood.
#'   \item AIC: Akaike information criterion.
#'   \item BIC: Bayesian (Schwarz) information criterion.
#'   \item Hess: Hessian of the log-likelihood with respect to the free parameters (see \code{\link{thetaSE}}), approximated using \code{\link[numDeriv]{hessian}}. Only returned if \code{getSE=TRUE}.
#'   \item info_mat: Covariance matrix of \code{theta} (despite its name, not the information matrix), obtained from \code{Hess} (see \code{\link{thetaSE}}); \code{NA} for parameters without a standard error. Only returned if \code{getSE=TRUE}.
#'   \item se_status: \code{"regular"}, \code{"flat"} (the likelihood is flat in some direction: the parameters involved are not identified and have \code{NA}), \code{"not_maximum"} (the reported point is not a local maximum: all \code{NA}) or \code{"nonfinite"} (the log-likelihood could not be evaluated near the estimate: all \code{NA}). See \code{\link{thetaSE}}. Only returned if \code{getSE=TRUE}.
#'   \item se_fixed: Logical vector, \code{TRUE} for parameters estimated at a bound (a variance at the floor or at the ceiling, a transition probability at a user bound or within \code{1/n} of 0 or 1, with \code{n} the number of observations, the autoregressive coefficients when \code{stationarity_constraint} is binding). These have no standard error, and the standard errors of the other parameters are computed as if they were known (see \code{\link{thetaSE}}). Only returned if \code{getSE=TRUE}.
#'   \item nearPD_used: Deprecated; always \code{FALSE} (no repair of the Hessian is performed). Only returned if \code{getSE=TRUE}.
#'   \item theta_se: standard errors of parameters in \code{theta}.  Only returned if \code{getSE=TRUE}.
#'   \item trace: List with Lists of estimation output for each initial value used due to \code{use_diff_init > 1}.
#' }
#'
#' @references Dempster, A. P., N. M. Laird, and D. B. Rubin. 1977. “Maximum Likelihood from Incomplete Data via the EM Algorithm.” \emph{Journal of the Royal Statistical Society}. Series B 39 (1): 1–38..
#' @references Böhning, D., E. Dietz, R. Schaub, P. Schlattmann, and B. G. Lindsay. 1994. “The distribution of the likelihood ratio for mixtures of densities from the one-parameter exponential family.” \emph{Annals of the Institute of Statistical Mathematics} 46 (2): 373–388.
#' @references McLachlan, G. J., and T. Krishnan. 2008. \emph{The EM Algorithm and Extensions}. 2nd ed. Hoboken, New Jersey: John Wiley & Sons.
#' @references Krolzig, Hans-Martin. 1997. “The markov-switching vector autoregressive model.”. Springer.
#'  
#' @seealso \code{\link{VARmdl}}
#' @example /inst/examples/MSVARmdl_examples.R
#' @export
MSVARXmdl <- function(Y, p, k, Z, control = list()){
  # ----- Set control values
  con <- list(getSE = TRUE,
              se_method = "hessian",
              msmu = TRUE,
              msvar = TRUE,
              init_theta = NULL,
              init_theta_extra = NULL,
              em_variance_constraint = 0.01,
              variance_constraint = NULL,
              variance_constraint_upp = NULL,
              variance_constraint_rule = "relative",
              em_transition_constraint = 0,
              transition_constraint = 0,
              stationarity_constraint = 0,
              init_method = NULL,
              method = "EM",
              maxit = 1000,
              thtol = 1.e-6,
              ltol = 1.e-7,
              conv = "loglik",
              em_best_iterate = TRUE,
              maxit_converge = 10,
              use_diff_init = 1,
              mle_stationary_constraint = TRUE,
              mle_variance_constraint = 0.01,
              mle_theta_low = NULL,
              mle_theta_upp = NULL)
  # ----- Perform some checks for controls
  # 'Z' is accepted in control because a fitted model stores the regressors
  # there; the argument Z is what is used (it replaces the entry below).
  nmsC <- c(names(con), "Z")
  con[(namc <- names(control))] <- control
  if(length(noNms <- namc[!namc %in% nmsC])){
    warning("unknown names in control: ", paste(noNms,collapse=", ")) 
  }
  con$method <- .validate_method(con[["method"]], "MSVARXmdl")
  # 'variance_constraint' and its earlier names 'em_variance_constraint' and
  # 'mle_variance_constraint' are brought to one value, stored under the three
  # names; different values are an error, and a negative earlier name (no
  # floor) is kept under that name only (see .resolve_variance_constraint())
  con <- .resolve_variance_constraint(con, namc, "MSVARXmdl")
  if (k<2){
    stop("value for 'k' must be greater than or equal to 2.")
  }
  con$Z = Z
  # ----- Settings of the estimation routines
  con$conv <- match.arg(con$conv, c("theta", "loglik", "both", "loglik-A", "both-A"))
  .validate_count(con[["use_diff_init"]], "use_diff_init", "MSVARXmdl")
  .validate_count(con[["maxit_converge"]], "maxit_converge", "MSVARXmdl")
  optim_options <- list(maxit = con$maxit, thtol = con$thtol, ltol = con$ltol, conv = con$conv,
                        em_best_iterate = con$em_best_iterate)
  # ----- One-regime fit of the same data. It has two roles. Its estimates
  # centre and scale the random starting values of the means and variances,
  # give the starting autoregressive and regressor coefficients, and are the
  # reference of the variance constraint. And its list (data, lagged values, dimensions) is the object passed to
  # the estimation routines; the settings they read are added to it below
  # (msmu, msvar, sigma_con, sigma_floor, P_bound, and under MLE
  # mle_stationary_constraint and mle_variance_constraint).
  init_control <- list(const = TRUE, getSE = FALSE)
  init_mdl <- .fit_one_regime(VARXmdl(Y, p = p, Z = Z, control = init_control), "MSVARXmdl", NCOL(Y))
  init_mdl$msmu <- con$msmu
  init_mdl$msvar <- con$msvar
  # ----- Variance constraint, with c = variance_constraint (the floor) and
  # K = variance_constraint_upp (the ceiling, if set): every regime variance is
  # kept at or above c times the variance of the one-regime fit of this sample
  # and at or below K times it. For several series, under the default
  # "relative" rule c Sigma_lin <= Sigma_j <= K Sigma_lin, and under "trace" the
  # smallest eigenvalue of Sigma_j is at least c tr(Sigma_lin)/q (see
  # .sigma_constraint()). The floor rules out the degenerate fits in which a
  # regime variance collapses to zero and the likelihood is unbounded; the
  # estimator is constrained maximum likelihood.
  # 'sigma_con' holds the whole constraint and is what the estimation routines
  # read. 'sigma_floor' repeats the floor as one number (0 under the "relative"
  # rule with several series, where the floor is a matrix) for code that
  # receives a model list without 'sigma_con'. The output entry of the same
  # name, set further below, is the floor as reported to the user.
  init_mdl$sigma_con <- .sigma_constraint(init_mdl$sigma, con, "MSVARXmdl")
  init_mdl$sigma_floor <- if (init_mdl$sigma_con$rel) 0 else init_mdl$sigma_con$lo
  # ----- Transition-probability bound: p_ij >= eps, with eps given by the
  # control transition_constraint (or its earlier name em_transition_constraint);
  # an absolute probability, 0 disables. Imposed by the EM M-step or, under
  # MLE, as lower limits in the optimizer. eps must be less than 1/k.
  con <- .resolve_transition_constraint(con, namc, "MSVARXmdl", k)
  init_mdl$P_bound <- if (isTRUE(con$em_transition_constraint > 0)) con$em_transition_constraint else 0
  if (.validate_stationarity_constraint(con[["stationarity_constraint"]], "MSVARXmdl") > 0){
    stop("MSVARXmdl: 'stationarity_constraint' is not implemented for multivariate models (the VAR stationarity region requires its own constrained-update design); it is available for the univariate AR classes.")
  }
  .validate_switching(k, con$msmu, con$msvar)
  if (!is.null(con$init_theta)){
    .validate_init_theta(con$init_theta, k, init_mdl$q, init_mdl$p,
                         if (is.null(init_mdl$Z)) 0L else ncol(init_mdl$Z),
                         con$msmu, con$msvar)
  }
  # ----- Extra starting values given by the caller (for example the warm
  # starts: the fitted null model written in the parameter space of the larger
  # model). They are tried before the random
  # starting values and compete with them on the log-likelihood (see
  # .fit_from_starts()). A single vector is put in a list; vectors with entries
  # that are not finite are dropped.
  if (!is.null(con$init_theta_extra) && !is.list(con$init_theta_extra)){
    con$init_theta_extra <- list(con$init_theta_extra)
  }
  con$init_theta_extra <- Filter(function(th) all(is.finite(th)), con$init_theta_extra)
  # ----- Settings read only by the MLE routine
  if (con$method=="MLE"){
    optim_options$mle_theta_low <- con$mle_theta_low
    optim_options$mle_theta_upp <- con$mle_theta_upp
    init_mdl$mle_stationary_constraint <- con$mle_stationary_constraint
    init_mdl$mle_variance_constraint <- con$mle_variance_constraint
  }
  output_all <- list()
  if (is.null(con$init_theta)==TRUE){
    # ----- Estimate from the extra starting values and from 'use_diff_init'
    # random ones, and keep the fit with the highest log-likelihood
    # there is no MSVARXmdl_mle(): MSVARmdl_mle() is the MLE routine of both classes
    fit_start <- if (con$method=="EM") function(theta_0) MSVARXmdl_em(theta_0, init_mdl, k, optim_options)
                 else function(theta_0) MSVARmdl_mle(theta_0, init_mdl, k, optim_options)
    fits <- .fit_from_starts(con$init_theta_extra, con$use_diff_init, con$maxit_converge, con$method,
                             draw_start = function() initVals_MSVARXmdl(init_mdl, k), fit_start = fit_start)
    output <- fits$best
    output_all <- fits$all
  }else{
    # ----- Estimate from the starting values provided
    if (con$method=="EM"){
      output <- MSVARXmdl_em(con$init_theta, init_mdl, k, optim_options)
    }else if (con$method=="MLE"){
      output <- MSVARmdl_mle(con$init_theta, init_mdl, k, optim_options)
    }
    output$theta_0 <- con$init_theta
    output$init_used <- 1
  }
  q <- ncol(Y)
  if (is.null(output$mu)) {
    stop("MSVARXmdl estimation failed for every starting value (each start exhausted 'maxit_converge' attempts). ",
         "Verify the data or increase 'use_diff_init'/'maxit_converge'.")
  }
  # a common mean is reported with one row per regime (the same row repeated),
  # whatever shape the estimation routine returned
  if (con$msmu==FALSE){
    output$mu     <- .theta_mu_kq(output$theta, k, q, con$msmu)
  }
  # Intercept of each regime, the one the process would have if it stayed in
  # that regime: (I - Phi_1 - ... - Phi_p) mu_j, computed as the first q entries
  # of (I - F) (mu_j', ..., mu_j')' with F the companion matrix, minus the
  # regressor term at the mean of the regressors (rows p+1..T, those used in
  # the estimation). 'beta' has one list entry per regime: intercept,
  # autoregressive coefficients, regressor coefficients.
  output$Fmat    <- companionMat(output$phi, p, q)
  Zbar  <- as.matrix(colMeans(Z[(p+1):(init_mdl$n+p),,drop=F]))
  inter <- matrix(0,k,q)
  beta <- list()
  stdev <- list()
  for(xk in 1:k){
    nu_tmp <- (diag(q*p)-output$Fmat)%*%as.matrix(rep(output$mu[xk,],p))
    inter[xk,] <- nu_tmp[(1:(q))] - c(crossprod(output$betaZ, Zbar))
    beta[[xk]] <- rbind(inter[xk,],t(output$phi),output$betaZ)
    stdev[[xk]] = diag(sqrt(diag(output$sigma[[xk]])))
  }
  betaZ <- output$betaZ
  # Position indicators: 0/1 vectors of the length of theta, one per group of
  # parameters. theta is ordered: means by regime, autoregressive
  # coefficients, regressor coefficients, covariance entries by regime (lower
  # triangle), transition matrix by column.
  # Column j of the transition matrix holds the probabilities of moving from
  # regime j and sums to 1.
  # A block that does not switch has the size of one regime. 'beta' marks every
  # parameter other than the covariance entries and the transition
  # probabilities, 'sig' all covariance entries and 'var' the variances among
  # them.
  Nsig <- (q*(q+1))/2
  phi_len <- q*p*q 
  theta_beta_ind  <- c(rep(1, length(output$theta) - (Nsig + Nsig*(con$msvar*(k-1)) + k*k)), rep(0,Nsig + Nsig*(con$msvar*(k-1)) + k*k))
  theta_mu_ind    <- c(rep(1, q + q*(k-1)*con$msmu), rep(0, length(output$theta) - (q + q*(k-1)*con$msmu)))
  theta_phi_ind   <- c(rep(0, q + q*(k-1)*con$msmu), rep(1,phi_len), rep(0, length(betaZ) + k*k + Nsig + Nsig*(con$msvar*(k-1))))
  theta_x_ind     <- c(rep(0, q + q*(k-1)*con$msmu + phi_len) , rep(1, length(betaZ)),rep(0, k*k + Nsig + Nsig*(con$msvar*(k-1))))
  theta_sig_ind   <- c(rep(0, q + q*(k-1)*con$msmu + phi_len + length(betaZ)), rep(1, Nsig + Nsig*(k-1)*con$msvar), rep(0, k*k))
  theta_var_ind   <- c(rep(0, q + q*(k-1)*con$msmu + phi_len + length(betaZ)), rep(t(covar_vech(diag(q))), 1+(k-1)*con$msvar), rep(0, k*k))
  theta_P_ind     <- c(rep(0, length(output$theta) - k*k) , rep(1, k*k))
  # NULL when the roots cannot be computed (coefficients that are not finite)
  stationary <- NULL
  try(
    stationary    <- all(Mod(eigen(output$Fmat)$values)<1)  
  )
  # ----- Output
  out <- list(y = init_mdl$y, X = init_mdl$X, x = init_mdl$x, Z = Z[(p+1):nrow(Z),,drop=F], resid = output$resid, 
              mu = output$mu, intercept = inter, phi = output$phi, betaZ = betaZ, beta = beta,
              stdev = stdev, sigma = output$sigma, theta = output$theta, 
              theta_mu_ind = theta_mu_ind, theta_phi_ind = theta_phi_ind, theta_x_ind = theta_x_ind, theta_beta_ind = theta_beta_ind,
              theta_sig_ind = theta_sig_ind, theta_var_ind = theta_var_ind, theta_P_ind = theta_P_ind, 
              stationary = stationary, n = init_mdl$n, q = q, p = p, k = k, control = con,
              P = output$P, pinf = output$pinf, St = output$St, logLike = output$logLike,  
              deltath = output$deltath, iterations = output$iterations, converged = output$converged, descents = output$descents, convergence_code = output$convergence_code, theta_0 = output$theta_0,
              init_used = output$init_used, msmu = con$msmu, msvar = con$msvar)
  # Define class
  class(out) <- "MSVARmdl"
  # other output
  out$Fmat    <- output$Fmat
  out$fitted  <- stats::fitted(out)
  out$AIC     <- stats::AIC(out)
  out$BIC     <- stats::BIC(out)
  # names of the entries of theta
  phi_n_tmp <- expand.grid((1:q),(1:p),(1:q))
  mu_n_tmp <- expand.grid((1:q),(1:k))
  betaZ_n_tmp <- expand.grid(1:ncol(Z),1:q)
  sig_n_tmp <- expand.grid(covar_vech(t(matrix(as.double(sapply((1:q),  function(x) paste0(x, (1:q)))), q,q))),(1:k))
  names(out$theta) <- c(if (con$msmu==TRUE) paste0("mu_",mu_n_tmp[,1],",",mu_n_tmp[,2]) else  paste0("mu_",(1:q)),
                        paste0("phi_",paste0(phi_n_tmp[,2],",",phi_n_tmp[,3],phi_n_tmp[,1])),
                        paste0("x_",paste0(betaZ_n_tmp[,1],",",betaZ_n_tmp[,2])),
                        if (con$msvar==TRUE) paste0("sig_",sig_n_tmp[,1],",",sig_n_tmp[,2]) else paste0("sig_",covar_vech(t(matrix(as.double(sapply((1:q),  function(x) paste0(x, (1:q)))), q,q)))),
                        paste0("p_",c(sapply((1:k),  function(x) paste0(x, (1:k)) ))))
  # ----- Variance constraint: the settings, the bounds, and the regimes at a bound
  out$em_variance_constraint <- con$em_variance_constraint
  # (assigned as list elements so that the names exist even when a value is NULL)
  out["variance_constraint"] <- list(con[["variance_constraint"]])
  out["variance_constraint_upp"] <- list(con[["variance_constraint_upp"]])
  out$variance_constraint_rule <- con$variance_constraint_rule
  out$sigma_con <- init_mdl$sigma_con
  out$sigma_floor <- .sigma_bound_value(init_mdl$sigma_con, "floor")
  out$sigma_floor_binding <- .sigma_bound_binding(out$sigma, init_mdl$sigma_con, "floor")
  out$sigma_ceiling <- .sigma_bound_value(init_mdl$sigma_con, "ceiling")
  out$sigma_ceiling_binding <- .sigma_bound_binding(out$sigma, init_mdl$sigma_con, "ceiling")
  # ----- Regimes left without observations (see .regime_empty())
  out$regime_empty <- .regime_empty(out$St)
  out$em_transition_constraint <- con$em_transition_constraint
  out$transition_constraint <- con$transition_constraint
  out$P_constraint_binding <- .P_bound_binding(out$P, init_mdl$P_bound)
  if (con$getSE==TRUE){
    # Parameters at a binding constraint (variance floor, transition bound,
    # stationarity margin) are held fixed inside .compute_se(): they get NA and
    # the other standard errors are those of the model with them fixed.
    out <- .compute_se(out, if (identical(con$se_method, "louis")) "louis" else "hessian")
  }
  # the fits from all starting values (none with 'init_theta', which is one fit)
  if (is.null(con$init_theta)){
    out$trace <- output_all
  }
  return(out)
}
