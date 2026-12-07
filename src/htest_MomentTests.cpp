#include <RcppArmadillo.h>
#include "methods.h"
//[[Rcpp::depends(RcppArmadillo)]]
using namespace Rcpp;
// ==============================================================================
//' @title Moment-based test statistics 
//'
//' @description This function computes the four moment-based test statistics (eq. \code{11} - \code{14}) discussed in Dufour & Luger 2017.
//'
//' @param ehat A (\code{T x 1}) vector of restricted model residuals.
//' 
//' @return Vector containing the four test statistics.
//' 
//' @keywords internal
//' 
//' @references Dufour, J. M., & Luger, R. 2017. "Identification-robust moment-based 
//' tests for Markov switching in autoregressive models." \emph{Econometric Reviews}, 36(6-9), 713-727.
//' 
//' @export
// [[Rcpp::export]]
arma::vec calc_DLmoments(arma::vec ehat){
  arma::vec stats(4, arma::fill::zeros);
  // Mean Moment  
  arma::vec idx1 = ehat.elem(find(ehat < 0));
  arma::vec idx2 = ehat.elem(find(ehat > 0));
  if (idx1.n_elem == 0 || idx2.n_elem == 0) {
    stats.fill(R_NaN);
    Rcpp::warning("calc_DLmoments: all residuals have the same sign; moment statistics undefined.");
    return(stats);
  }
  double m1 = sum(idx1)/idx1.n_elem;
  double m2 = sum(idx2)/idx2.n_elem;
  double s1 = sum( (idx1 - m1) % (idx1 - m1) )/ idx1.n_elem;
  double s2 = sum( (idx2 - m2) % (idx2 - m2) )/ idx2.n_elem;
  double denom_s = sqrt(s2 + s1);
  stats(0) = (denom_s > 1e-14) ? std::abs(m2 - m1)/denom_s : R_NaN;
  // Variance Moment
  arma::vec ehat2 = ehat % ehat;
  double var = mean(ehat2);
  if (var < 1e-14) {
    stats(1) = R_NaN; stats(2) = R_NaN; stats(3) = R_NaN;
    Rcpp::warning("calc_DLmoments: near-zero residual variance; higher moments undefined.");
    return(stats);
  }
  arma::vec idx3 = ehat2(find(ehat2 < var));
  arma::vec idx4 = ehat2(find(ehat2 > var));
  double v1 = (idx3.n_elem > 0) ? sum(idx3)/idx3.n_elem : R_NaN;
  double v2 = (idx4.n_elem > 0) ? sum(idx4)/idx4.n_elem : R_NaN;
  stats(1) = (std::isfinite(v1) && v1 > 1e-14) ? v2/v1 : R_NaN;
  // Skewness Moment
  arma::vec z = ehat/sqrt(var);
  stats(2) = std::abs( mean(z % z % z) ) ;
  // Kurtosis Moment
  stats(3) = std::abs( mean(z % z % z % z) - 3.0);
  // output 
  return(stats);
}

// ==============================================================================
//' @title Simulated moment-based test statistics
//'
//' @description This function computes the four moment-based test statistics (eq. \code{11} - \code{14}) discussed in Dufour & Luger 2017 for \code{N} different simulated series.
//' 
//' @param Tsize Length of sample size for simulation.
//' @param N Number of simulated samples.
//' 
//' @return A (\code{N x 4}) matrix with \code{N} different simulated moment-based test statistics.
//' 
//' @keywords internal
//' 
//' @references Dufour, J. M., & Luger, R. 2017. "Identification-robust moment-based 
//' tests for Markov switching in autoregressive models." \emph{Econometric Reviews}, 36(6-9), 713-727.
//' 
//' @export
// [[Rcpp::export]]
arma::mat sim_DLmoments(int Tsize, int N){
  arma::mat stats(N, 4, arma::fill::zeros);
  arma::mat esim(Tsize, N, arma::fill::randn);
  // loop and perform simulation each time 
  for (int isim = 0; isim <N; isim++){
    stats.row(isim) = trans(calc_DLmoments(esim.col(isim) - mean(esim.col(isim))));
  }
  return(stats);
}


// ==============================================================================
//' @title Combine p-values 
//'
//' @description This function is used to combine the four moment-based p-values as in eq. \code{17} and \code{18} of Dufour & Luger 2017.
//' 
//' @param stats A (\code{l x 4}) matrix where \code{l} is the number of moment-based test statistics.
//' @param params A (\code{2 x 4}) matrix with parameters to combine test statistics. See \code{\link{approxDistDL}}.
//' @param type String determining the type of method used to combine p-values. If set to "min" the min method of combining p-values 
//' is used as in Tippett 1931 and Wilkinson 1951. If set to "prod" the product of p-values is used as in Fisher 1932 and Pearson 1933.
//' 
//' @return A (\code{l x 1}) vector with one combined statistic per row of \code{stats}.
//' 
//' @keywords internal
//' 
//' @references Dufour, J. M., & Luger, R. 2017. "Identification-robust moment-based 
//' tests for Markov switching in autoregressive models." \emph{Econometric Reviews}, 36(6-9), 713-727.
//' @references Tippett, L. 1931. "The Method of Statistics". London: Williams & Norgate.
//' @references Wilkinson, B. 1951. "A statistical consideration in psychological research." \emph{Psychology Bulletin} 48:156–158.
//' @references Pearson, K. 1933. "On a method of determining whether a sample of size n
//'  supposed to have been drawn from a parent population having a known probability integral has probably been drawn at random". \emph{Biometrika} 25:379–410.
//' @references Fisher, R. 1932. "Statistical Methods for Research Workers." Edinburgh: Oliver and Boyd.
//' 
//' @export
// [[Rcpp::export]]
arma::vec combine_stat(arma::mat stats, arma::mat params, std::string type){
  int N = stats.n_rows;
  int nc = stats.n_cols;
  arma::mat Gx(N, nc, arma::fill::zeros);
  // Gx(i, m): approximate p-value of moment statistic m,
  // 1 - exp(a + b s) / (1 + exp(a + b s)), with (a, b) the m-th column of params
  // (see approxDistDL).
  for (int im = 0; im<nc; im++){
    Gx.col(im) = 1 - (exp(params(0,im)+params(1,im)*stats.col(im))/(1+exp(params(0,im)+params(1,im)*stats.col(im))));
  }
  if (type!="min" && type!="prod"){
    Rcpp::stop("combine_stat: type must be 'min' or 'prod'.");
  }
  arma::vec Fx(N, arma::fill::zeros);
  if (type=="min"){
    // Combined statistic: one minus the smallest of the four approximate p-values
    // (Tippett 1931; Wilkinson 1951).
    for (int isim = 0; isim<N; isim++){
      Fx(isim) = 1 - min(Gx.row(isim));
    }
  }
  if (type=="prod"){
    // Combined statistic: one minus the product of the four approximate p-values
    // (Fisher 1932; Pearson 1933).
    for (int isim = 0; isim<N; isim++){
      Fx(isim) = 1 - prod(Gx.row(isim));
    }
  }
  return(Fx);
}

// ==============================================================================
//' @title Loop for \code{\link{approxDistDL}}
//'
//' @description This function performs the loop required in \code{\link{approxDistDL}}. 
//' 
//' @param SN2 A (\code{N2 x 4}) matrix of simulated test statistics, one row per simulated sample.
//' 
//' @return A matrix of the size of \code{SN2}: entry (i, m) is the share of the values in column m that are smaller than \code{SN2[i, m]}. Used for NLS to get \code{params} needed to combine p-values.
//' 
//' @keywords internal
//' 
//' @references Dufour, J. M., & Luger, R. 2017. "Identification-robust moment-based 
//' tests for Markov switching in autoregressive models." \emph{Econometric Reviews}, 36(6-9), 713-727.
//' 
//' @export    
// [[Rcpp::export]]   
arma::mat approx_dist_loop(arma::mat SN2){
  double N2 = SN2.col(0).n_elem;
  double npar = SN2.row(0).n_elem;
  arma::mat Fx(N2,npar,arma::fill::ones);
  for (int ik = 0; ik<N2; ik++){
    for (int ikk =0; ikk<npar; ikk++){
      Fx(ik,ikk)=sum(SN2(ik,ikk)>SN2.col(ikk))/N2;
    }
  }
  return(Fx);
}

// ==============================================================================
//' @title Moment-based MMC test p-value 
//'
//' @description This function computes the Monte Carlo p-value at a candidate value \code{theta}; numerical optimization algorithms call it to find the maximum p-value.
//'
//' @param theta Candidate value of the autoregressive coefficients (the nuisance parameters), a point of the search box.
//' @param y series being tested.
//' @param x lagged values of series.
//' @param params A (\code{2 x 4}) matrix with parameters to combine test statistics. See \code{\link{approxDistDL}}.
//' @param sim_stats A (\code{N x 1}) vector with the simulated combined test statistics.
//' @param pval_type String determining the type of method used to combine p-values. If set to "min" the min method of combining p-values is used as in Tippett 1931 and Wilkinson 1951. If set to "prod" the product of p-values is used as in Fisher 1932 and Pearson 1933.
//' @param stationary_ind Boolean indicator determining if only stationary solutions should be considered if \code{TRUE} or any solution can be considered if \code{FALSE}. Default is \code{TRUE}.
//' @param lambda Numeric value for penalty on stationary constraint not being met. Default is \code{100}.
//' 
//' @return Monte Carlo p-value at \code{theta}, or \code{-lambda} for a candidate that is not stationary (when \code{stationary_ind = TRUE}).
//' 
//' @keywords internal
//' 
//' @references Dufour, J. M., & Luger, R. 2017. "Identification-robust moment-based 
//' tests for Markov switching in autoregressive models." \emph{Econometric Reviews}, 36(6-9), 713-727.
//' 
//' @export
// [[Rcpp::export]]
double DLMMCpval_fun(arma::vec theta, arma::vec y, arma::mat x,
                     arma::mat params, arma::vec sim_stats,
                     Rcpp::String pval_type, bool stationary_ind, double lambda){
  if (pval_type!="min" && pval_type!="prod"){
    Rcpp::stop("DLMMCpval_fun: pval_type must be 'min' or 'prod'.");
  }
  bool stationary_constraint = FALSE;
  double F0 = 0.0;
  double pval;
  // ----- Stationary constraint (i.e., only consider theta that result in stationary process) 
  if (stationary_ind==TRUE){
    if (!theta.is_finite()) return(-lambda);  // NaN theta: treat as non-stationary (negative penalty repels optimizer; see MMCLRpval_fun)
    Rcpp::Function polyroot("polyroot");
    Rcpp::Function Mod("Mod");
    int ar = theta.n_elem;
    arma::vec poly_fun(ar+1, arma::fill::ones);
    poly_fun.subvec(1,ar) = -theta;
    arma::vec roots = as<arma::vec>(Mod(wrap(as<ComplexVector>(polyroot(wrap(poly_fun))))));
    stationary_constraint = roots.min()<=1;
  }
  if (stationary_constraint){
    // Non-stationary theta: return a negative penalty so it is the worst (not best)
    // candidate for both the minimizer (pso/GenSA on -pval) and the maximizer (GA on pval).
    // Matches the convention in MMCLRpval_fun: pval = -(lambda*...).
    pval = -(lambda*stationary_constraint);
  }else{
    // Stationary theta, or no stationarity check: compute the p-value at theta
    // ----- Transform data
    arma::vec z = y - x*theta;
    // ----- Compute test stats
    arma::vec eps = z - mean(z);
    arma::mat S0 = trans(calc_DLmoments(eps));
    // combine moment stats
    if (pval_type=="prod"){
      F0 = arma::as_scalar(combine_stat(S0, params, "prod"));
    }else if (pval_type=="min"){
      F0 = arma::as_scalar(combine_stat(S0, params, "min"));   
    }
    // ----- Monte Carlo p-value of the combined statistic against the simulated ones
    pval = MCpval(F0, sim_stats, "geq");
  }
  return(pval);
}

// ==============================================================================
//' @title Moment-based MMC test (negative) p-value 
//'
//' @description This function returns minus the value of \code{\link{DLMMCpval_fun}} at \code{theta}, for optimizers that minimize.
//'
//' @param theta Candidate value of the autoregressive coefficients (the nuisance parameters), a point of the search box.
//' @param y series being tested.
//' @param x lagged values of series.
//' @param params A (\code{2 x 4}) matrix with parameters to combine test statistics. See \code{\link{approxDistDL}}.
//' @param sim_stats A (\code{N x 1}) vector with the simulated combined test statistics.
//' @param pval_type String determining the type of method used to combine p-values. If set to "min" the min method of combining p-values is used as in Tippett 1931 and Wilkinson 1951. If set to "prod" the product of p-values is used as in Fisher 1932 and Pearson 1933.
//' @param stationary_ind Boolean indicator determining if only stationary solutions should be considered if \code{TRUE} or any solution can be considered if \code{FALSE}. Default is \code{TRUE}.
//' @param lambda Numeric value for penalty on stationary constraint not being met. Default is \code{100}.
//'
//' @return Minus the value of \code{DLMMCpval_fun} at \code{theta}.
//' 
//' @keywords internal
//' 
//' @references Dufour, J. M., & Luger, R. 2017. "Identification-robust moment-based 
//' tests for Markov switching in autoregressive models." \emph{Econometric Reviews}, 36(6-9), 713-727.
//' 
//' @export
// [[Rcpp::export]]
double DLMMCpval_fun_min(arma::vec theta, arma::vec y, arma::mat x, 
                         arma::mat params, arma::vec sim_stats,
                         Rcpp::String pval_type, bool stationary_ind, double lambda){
  double pval = -DLMMCpval_fun(theta, y, x, params, sim_stats, pval_type, stationary_ind, lambda);
  return(pval);
}