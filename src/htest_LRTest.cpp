#include <RcppArmadillo.h>
#include "methods.h"
//[[Rcpp::depends(RcppArmadillo)]]
using namespace Rcpp;


//' @title Likelihood ratio test statistic sample distribution
//' 
//' @description This function is used by Monte Carlo Likelihood ratio testing 
//' procedures to simulate processes under the null hypothesis.
//' 
//' @param mdl_h0 List with restricted model properties.
//' @param p integer specifying the number of autoregressive lags.
//' @param q integer specifying the number of series.
//' @param k integer specifying the number of regimes.
//' @param burnin integer specifying the number of observations to drop from beginning of simulation.
//' @param exog Boolean, \code{TRUE} when the model has exogenous regressors.
//' 
//' @return List with simulated process properties. 
//' 
//' @keywords internal
//' 
//' @export
// [[Rcpp::export]]
List simuMdl(List mdl_h0, int p, int q, int k, int burnin, bool exog){
  List simu_mdl;
  if ((k==1) & (p==0)){
    simu_mdl = simuNorm_cpp(mdl_h0, burnin, exog);
  }else if ((k>1) & (p==0)){
    // Hidden Markov model
    simu_mdl = simuHMM_cpp(mdl_h0, burnin, exog);
  }else if ((k==1) & (q==1) & (p>0)){
    // Autoregressive model
    if (exog==FALSE){
      simu_mdl = simuAR_cpp(mdl_h0, burnin); 
    }else{
      simu_mdl = simuARX_cpp(mdl_h0, burnin);
    }
  }else if ((k>1) & (q==1) & (p>0)){
    // Markov switching model
    if (exog==FALSE){
      simu_mdl = simuMSAR_cpp(mdl_h0, burnin);
    }else{
      simu_mdl = simuMSARX_cpp(mdl_h0, burnin);
    }
  }else if ((k==1) & (q>1) & (p>0)){
    // Vector autoregressive model
    if (exog==FALSE){
      simu_mdl = simuVAR_cpp(mdl_h0, burnin); 
    }else{
      simu_mdl = simuVARX_cpp(mdl_h0, burnin); 
    }
  }else if ((k>1) & (q>1) & (p>0)){
    // Vector autoregressive Markov switching model
    if (exog==FALSE){
      simu_mdl = simuMSVAR_cpp(mdl_h0, burnin);
    }else{
      simu_mdl = simuMSVARX_cpp(mdl_h0, burnin);
    }
  }
  return(simu_mdl);
}




//' @title Change model List with new parameters
//' 
//' @description This function is used by the MMC LRT procedure. It makes a 
//' copy of the restricted model under the null hypothesis and changes the 
//' parameters used to simulate the process under the null with values being 
//' considered in the search/optimization. 
//' 
//' @param mdl_h0 List with restricted model properties.
//' @param theta_h0 vector of parameter values under null being considered.
//' @param p integer specifying the number of autoregressive lags.
//' @param q integer specifying the number of series.
//' @param k0 integer specifying the number of regimes.
//' @param exog Boolean, \code{TRUE} when the model has exogenous regressors.
//' 
//' @return List with model properties
//' 
//' @keywords internal
//' 
//' @export
// [[Rcpp::export]]
List mdledit(List mdl_h0, arma::vec theta_h0, int p, int q, int k0, bool exog){
  List mdl_h0_tmp = clone(mdl_h0);
  // edit theta vector
  mdl_h0_tmp["theta"] = theta_h0;
  arma::vec theta_mu_ind_h0 = mdl_h0["theta_mu_ind"];
  arma::vec theta_mu_h0 = theta_h0.elem(find(theta_mu_ind_h0));
  arma::vec theta_sig_ind_h0 = mdl_h0["theta_sig_ind"];
  arma::vec theta_sig_h0 = theta_h0.elem(find(theta_sig_ind_h0));
  bool msmu  = FALSE;
  bool msvar = FALSE;
  if (k0>1){
    msmu  = Rcpp::as<bool>(mdl_h0["msmu"]);
    msvar = Rcpp::as<bool>(mdl_h0["msvar"]);
  }
  if (exog==TRUE){
    arma::mat Z = mdl_h0["Z"];
    int qz = Z.n_cols;
    arma::vec theta_x_ind_h0 = mdl_h0["theta_x_ind"];
    arma::vec theta_x_h0 = theta_h0.elem(find(theta_x_ind_h0));
    mdl_h0_tmp["betaZ"] = reshape(theta_x_h0,qz,q);
  }
  // Set the fields the simulators read (mu, sigma, stdev, phi) from theta_h0
  if (q==1){
    if (k0==1){
      mdl_h0_tmp["mu"] = theta_mu_h0;
      mdl_h0_tmp["stdev"] = sqrt(theta_sig_h0);
      mdl_h0_tmp["sigma"] = theta_sig_h0;
    }else if (k0>1){
      if (msmu) {
        mdl_h0_tmp["mu"] = theta_mu_h0;
      } else {
        mdl_h0_tmp["mu"] = arma::vec(k0).fill(theta_mu_h0[0]);
      }  
      if (msvar) {
        mdl_h0_tmp["sigma"] = theta_sig_h0;
        mdl_h0_tmp["stdev"] = sqrt(theta_sig_h0);
      } else {
        double sig_scalar = theta_sig_h0[0];
        mdl_h0_tmp["sigma"] = arma::vec(k0).fill(sig_scalar);
        mdl_h0_tmp["stdev"] = arma::vec(k0).fill(std::sqrt(sig_scalar));
      }
    }
    if (p>0){
      arma::vec theta_phi_ind_h0 = mdl_h0["theta_phi_ind"];
      arma::vec phi_new = theta_h0.elem(find(theta_phi_ind_h0));
      mdl_h0_tmp["phi"] = phi_new;
    }else if (k0>1){
      // Hidden Markov route: the simulator reads sigma as a list of (q x q)
      // matrices for every q, matching how the fitted model stores it.
      arma::vec sig_uv = mdl_h0_tmp["sigma"];
      List sig_uv_list(k0);
      for (int xk = 0; xk<k0; xk++){
        arma::mat sig_uv_k(1, 1);
        sig_uv_k(0,0) = sig_uv(xk);
        sig_uv_list[xk] = sig_uv_k;
      }
      mdl_h0_tmp["sigma"] = sig_uv_list;
    }
  }else if (q>1){
    if (k0==1){
      arma::mat mu_new = trans(reshape(theta_mu_h0,q,k0));
      mdl_h0_tmp["mu"] = mu_new;
      mdl_h0_tmp["sigma"] = covar_unvech(theta_sig_h0,q);
    }else if (k0>1){
      if (msmu) {
        arma::mat mu_new = trans(reshape(theta_mu_h0,q,k0));
        mdl_h0_tmp["mu"] = mu_new;
      }else{
        arma::mat mu_new(q, k0);
        for (int j = 0; j < k0; ++j) {
          mu_new.col(j) = theta_mu_h0;
        }
        mu_new = mu_new.t();
        mdl_h0_tmp["mu"] = mu_new;
      }
      if (msvar) {
        arma::mat sig_new_tmp = trans(reshape(theta_sig_h0, (q*(q+1))/2, k0));
        List sig_new(k0);
        for (int xk = 0; xk<k0; xk++){
          arma::vec sig_tmp_k = trans(sig_new_tmp.row(xk));
          sig_new[xk] = covar_unvech(sig_tmp_k, q);
        }
        mdl_h0_tmp["sigma"] = sig_new;}
      else{
        arma::mat tmp_sig = covar_unvech(theta_sig_h0, q);
        List sig_new(k0);
        for (int xk = 0; xk < k0; xk++) {
          sig_new[xk] = tmp_sig;
        }
        mdl_h0_tmp["sigma"] = sig_new;
      }
    } 
    if (p>0){
      arma::vec theta_phi_ind_h0 = mdl_h0["theta_phi_ind"];
      // phi vectors
      arma::vec phi_vec_h0 = theta_h0.elem(find(theta_phi_ind_h0));
      // phi matrices
      arma::mat phi_h0 = trans(reshape(phi_vec_h0, q*p, q));
      mdl_h0_tmp["phi"] = phi_h0;
    } 
  }
  // Transition matrix: the simulators read the fields P and pinf, so both are set from
  // the candidate's transition probabilities (the theta entries flagged by
  // theta_P_ind, column-major).
  if (k0>1){
    arma::vec theta_P_ind_h0 = mdl_h0["theta_P_ind"];
    arma::vec theta_P_h0 = theta_h0.elem(find(theta_P_ind_h0));
    arma::mat P_h0_new = reshape(theta_P_h0, k0, k0);
    mdl_h0_tmp["P"] = P_h0_new;
    mdl_h0_tmp["pinf"] = limP(P_h0_new);
  }
  return(mdl_h0_tmp);
}

//' @title Computes test stat using new parameter vectors
//' 
//' @description This function computes the LRT statistic.
//' 
//' @param theta_h0 estimated parameter values for restricted model.
//' @param mdl_h0 List with restricted model properties.
//' @param LT_h1 Double specifying maximum log likelihood under alternative.
//' @param p integer specifying the number of autoregressive lags.
//' @param q integer specifying the number of series.
//' @param k0 integer specifying the number of regimes under the null hypothesis.
//' @param exog Boolean, \code{TRUE} when the model has exogenous regressors.
//' 
//' @return LRT statistic
//' 
//' @keywords internal
//' 
//' @export
// [[Rcpp::export]]
double compu_tstat(arma::vec theta_h0, List mdl_h0, double LT_h1, int p, int q, int k0, bool exog){
  double logL0;
  // compute test stat
  if ((k0==1) & (p==0)){
    // Nmdl under null & HMmdl under alternative hypothesis
    logL0 = logLike_Nmdl(theta_h0, mdl_h0);  
  }else if ((k0>1) & (p==0)){
    // HMmdl under null & alternative hypothesis
    logL0 = logLike_HMmdl(theta_h0, mdl_h0, k0);  
  }else if ((k0==1) & (q==1) & (p>0)){
    // ARmdl under null & MSARmdl under alternative hypothesis
    if (exog==FALSE){
      logL0 = logLike_ARmdl(theta_h0, mdl_h0);    
    }else{
      logL0 = logLike_ARXmdl(theta_h0, mdl_h0);    
    }
  }else if ((k0>1) & (q==1) & (p>0)){
    // MSARmdl under null & alternative hypothesis
    if (exog==FALSE){
      logL0 = logLike_MSARmdl(theta_h0, mdl_h0, k0);  
    }else{
      logL0 = logLike_MSARXmdl(theta_h0, mdl_h0, k0);  
    }
  }else if ((k0==1) & (q>1) & (p>0)){
    // VARmdl under null & MSVARmdl under alternative hypothesis
    if (exog==FALSE){
      logL0 = logLike_VARmdl(theta_h0, mdl_h0);  
    }else{
      logL0 = logLike_VARXmdl(theta_h0, mdl_h0);  
    }
  }else if ((k0>1) & (q>1) & (p>0)){
    // MSVARmdl under null & alternative hypothesis
    if (exog==FALSE){
      logL0 = logLike_MSVARmdl(theta_h0, mdl_h0, k0);  
    }else{
      logL0 = logLike_MSVARXmdl(theta_h0, mdl_h0, k0);  
    }
  }else{
    stop("Verify number of regimes under null and alternative");
  }
  double LRT_0 = -2.0*(logL0-LT_h1);
  return(LRT_0);
}




//' @title Likelihood Ratio Test Statistic Sample Distribution
//'
//' @description This function simulates the sample distribution under the null hypothesis.
//' When pre-drawn innovations are provided (for fixed-error MMC per Dufour 2006, Prop. 4.2),
//' uses a buffer loop where each innovation is tried once; failed draws skip to the next slot.
//' Falls back to fresh random draws if the buffer is exhausted.
//' When \code{init_method = "warmstart"} is present in \code{mdl_h1_control}, the alternative
//' model of each draw is warm-started from that draw's own null-model fit (regime-duplication
//' embedding; see \code{\link{warmstart_theta}}). Simulated LR statistics are non-negative by
//' construction: for \code{k0 > 1} the null log-likelihood is floored at the one-regime fit,
//' and negative values are set to 0, identically to the
//' treatment of the observed statistic.
//'
//' @param mdl_h0 List with restricted model properties.
//' @param k1 integer specifying the number of regimes under the alternative hypothesis.
//' @param N integer specifying the number of replications.
//' @param burnin integer specifying the number of observations to drop from beginning of simulation.
//' @param Z Matrix of exogenous regressors, or \code{NULL}.
//' @param mdl_h0_control List with controls/options used to estimate restricted model.
//' @param mdl_h1_control List with controls/options used to estimate unrestricted model.
//' @param predrawn_eps Optional list of pre-drawn standard normal matrices for fixed-error simulation.
//'   Each element is a \code{(T+burnin) x q} matrix. Default is \code{NULL} (generate fresh draws).
//' @param predrawn_state_rand Optional \code{(T+burnin) x N_buffer} matrix of pre-drawn U[0,1] values
//'   for state transitions (only used when null model has k > 1). Default is \code{NULL}.
//'
//' @return vector of simulated LRT statistics
//'
//' @keywords internal
//'
//' @references Rodriguez-Rondon, G., & Dufour, J.-M. 2026a. "Monte Carlo Likelihood-Ratio Tests for Markov Switching Models." \emph{Bank of Canada Staff Working Paper}, No. 2026-23. doi: 10.34989/swp-2026-23.
//' @references Dufour, Jean-Marie. 2006. "Monte Carlo Tests with Nuisance Parameters: A General Approach to Finite-Sample Inference and Nonstandard Asymptotics." \emph{Journal of Econometrics} 133(2): 443-477.
//'
//' @export
// [[Rcpp::export]]
arma::vec LR_samp_dist(List mdl_h0, int k1, int N, int burnin,
                       Rcpp::Nullable<arma::mat> Z, List mdl_h0_control, List mdl_h1_control,
                       Rcpp::Nullable<List> predrawn_eps = R_NilValue,
                       Rcpp::Nullable<Rcpp::NumericMatrix> predrawn_state_rand = R_NilValue){
  // ---------- R functions
  // Each fit is made through .estimMdl_quiet, which returns NULL when the fit fails,
  // rather than through estimMdl. An R error raised inside an Rcpp::Function call would
  // run the calling handlers of the R caller (for example testthat) before the catch
  // below absorbs it, so failed draws would be recorded as errors; jumping over C++
  // frames in that way is also unsafe. With the wrapper a failed fit is a NULL return,
  // turned below into a C++ exception that the per-draw catch handles.
  Rcpp::Environment mstest = Rcpp::Environment::namespace_env("MSTest");
  Rcpp::Function estimMdl_quiet = mstest[".estimMdl_quiet"];
  // ---------- Define required parameters
  int k0  = mdl_h0["k"];
  int p   = mdl_h0["p"];
  int q   = mdl_h0["q"];
  bool exog = Z.isNotNull();
  //  Fix 'getSE' options to be FALSE as it is not needed for simulated series and slows down computation
  bool getSE = FALSE;
  List mdl_h0_control_tmp = clone(mdl_h0_control);
  List mdl_h1_control_tmp = clone(mdl_h1_control);
  mdl_h0_control_tmp["getSE"] = getSE;
  mdl_h1_control_tmp["getSE"] = getSE;
  // ---------- Warm-start setup (init_method = "warmstart"): the alternative model of
  // each simulated draw is warm-started from that draw's own null-model fit via the
  // regime-duplication embedding (identical procedure to the observed-data side).
  bool do_warmstart = FALSE;
  if (mdl_h1_control_tmp.containsElementNamed("init_method")) {
    Rcpp::RObject im_obj = mdl_h1_control_tmp["init_method"];
    if (!im_obj.isNULL()) {
      std::string im = Rcpp::as<std::string>(im_obj);
      do_warmstart = (im == "warmstart");
    }
  }
  Rcpp::Function warmstart_theta_fun = mstest["warmstart_theta"];
  Rcpp::RObject ws_msmu = R_NilValue;
  Rcpp::RObject ws_msvar = R_NilValue;
  if (mdl_h1_control_tmp.containsElementNamed("msmu"))  ws_msmu  = mdl_h1_control_tmp["msmu"];
  if (mdl_h1_control_tmp.containsElementNamed("msvar")) ws_msvar = mdl_h1_control_tmp["msvar"];
  // Control for the one-regime fit used as a floor for the null log-likelihood when
  // k0 > 1 (see below). A stationarity margin set on the null control applies to this fit
  // too: it must lie in the same constrained parameter space as the other fits, otherwise
  // on near unit-root samples its likelihood can exceed that of the constrained
  // alternative fit and the statistic would be capped at 0 systematically. The observed
  // statistic is computed by the same rule.
  List mdl_lin_control = List::create(Rcpp::Named("getSE") = false);
  if (mdl_h0_control.containsElementNamed("stationarity_constraint")){
    mdl_lin_control["stationarity_constraint"] = mdl_h0_control["stationarity_constraint"];
  }
  // Diagnostics for the LR >= 0 cap
  int n_capped = 0;
  double worst_neg = 0.0;
  // ---------- Setup pre-drawn innovations (Dufour 2006, Prop. 4.2)
  int N_buffer = 0;
  bool has_predrawn = predrawn_eps.isNotNull();
  bool has_predrawn_sr = predrawn_state_rand.isNotNull();
  List eps_list;
  arma::mat sr_mat;
  if (has_predrawn) {
    eps_list = List(predrawn_eps);
    N_buffer = eps_list.size();
    if (has_predrawn_sr) {
      sr_mat = Rcpp::as<arma::mat>(Rcpp::NumericMatrix(predrawn_state_rand));
    }
  }
  // Copy mdl_h0 once; each draw writes its pre-drawn innovations into this copy (the
  // simulators copy their input and do not modify it).
  List mdl_h0_sim;
  if (has_predrawn) {
    mdl_h0_sim = clone(mdl_h0);
  }
  // One fit through the quiet wrapper; a NULL return (failed fit) is thrown as a C++
  // exception and caught by the per-draw catch below.
  auto fit_or_throw = [&](arma::mat& y, int kk, List& ctl) -> List {
    Rcpp::RObject fit_obj = estimMdl_quiet(y, p, q, kk, Z, ctl);
    if (fit_obj.isNULL()) throw std::runtime_error("estimation failed");
    return List(fit_obj);
  };
  // ---------- Simulate test statistic under null hypothesis
  double LRT_i;
  List mdl_h0_tmp;
  List mdl_h1_tmp;
  arma::vec LRT_N(N, arma::fill::zeros);
  int total_na = 0;
  int xn = 0;  // valid draw counter
  int b = 0;   // buffer index (pre-drawn mode)
  // ---------- Pre-drawn mode: each pre-drawn innovation set is used at most once; a
  // failed draw moves to the next set, so the number of sets supplied by the caller
  // (about 1.5 N) is the retry budget.
  while (has_predrawn && xn < N && b < N_buffer) {
    mdl_h0_sim["eps"] = eps_list[b];
    if (has_predrawn_sr) {
      mdl_h0_sim["state_rand"] = sr_mat.col(b);
    }
    b++;
    bool LRT_finite = FALSE;
    try {
      List simu_mdl = simuMdl(mdl_h0_sim, p, q, k0, burnin, exog);
      arma::mat y0 = simu_mdl["y"];
      mdl_h0_tmp = fit_or_throw(y0, k0, mdl_h0_control_tmp);
      if (do_warmstart) {
        mdl_h1_control_tmp["init_theta_extra"] = warmstart_theta_fun(mdl_h0_tmp, k1, ws_msmu, ws_msvar);
      }
      mdl_h1_tmp = fit_or_throw(y0, k1, mdl_h1_control_tmp);
      double l_0 = mdl_h0_tmp["logLike"];
      double l_1 = mdl_h1_tmp["logLike"];
      if (k0 > 1) {
        // Floor: the one-regime fit is a point of the k0-regime null model (all regimes
        // equal), so the null log-likelihood is at least its value; this guards against
        // a poor local optimum of the k0-regime fit. The observed statistic uses the
        // same rule.
        List mdl_lin_tmp = fit_or_throw(y0, 1, mdl_lin_control);
        double l_lin = mdl_lin_tmp["logLike"];
        if (std::isfinite(l_lin) && (l_lin > l_0)) l_0 = l_lin;
      }
      LRT_i = -2.0*(l_0 - l_1);
      LRT_finite = std::isfinite(LRT_i);
      if (LRT_finite && (LRT_i < 0.0)) {
        // LR >= 0 by construction for nested models (the null fit embeds into the
        // alternative space with equal likelihood); a negative value comes from
        // the optimization, or from settings under which the null is not nested
        // in the alternative.
        // Cap at 0, identically to the observed statistic on the R side.
        if (LRT_i < -1e-6) { n_capped++; if (LRT_i < worst_neg) worst_neg = LRT_i; }
        LRT_i = 0.0;
      }
    } catch (...) {
      LRT_finite = FALSE;
    }
    if (LRT_finite) {
      LRT_N(xn) = LRT_i;
      xn++;
    }
    // Failed draw: move to the next buffer slot; each innovation set is used once.
  }
  if (has_predrawn && xn < N) {
    Rcpp::warning("LR_samp_dist: pre-drawn buffer exhausted at draw %d/%d. Remaining %d draws use fresh randomness.", xn+1, N, N - xn);
  }
  // ---------- Fresh-draw mode: up to 200 attempts per draw. Used when no pre-drawn
  // innovations are given, or for the draws left when the buffer is exhausted.
  for (int xi = xn; xi < N; xi++){
    bool LRT_finite = FALSE;
    int max_retries = 200;
    int retries = 0;
    while (LRT_finite==FALSE && retries < max_retries){
      try {
        List simu_mdl = simuMdl(mdl_h0, p, q, k0, burnin, exog);
        arma::mat y0 = simu_mdl["y"];
        mdl_h0_tmp = fit_or_throw(y0, k0, mdl_h0_control_tmp);
        if (do_warmstart) {
          mdl_h1_control_tmp["init_theta_extra"] = warmstart_theta_fun(mdl_h0_tmp, k1, ws_msmu, ws_msvar);
        }
        mdl_h1_tmp = fit_or_throw(y0, k1, mdl_h1_control_tmp);
        double l_0 = mdl_h0_tmp["logLike"];
        double l_1 = mdl_h1_tmp["logLike"];
        if (k0 > 1) {
          // Floor at the one-regime fit (see the pre-drawn loop above)
          List mdl_lin_tmp = fit_or_throw(y0, 1, mdl_lin_control);
          double l_lin = mdl_lin_tmp["logLike"];
          if (std::isfinite(l_lin) && (l_lin > l_0)) l_0 = l_lin;
        }
        LRT_i = -2.0*(l_0 - l_1);
        LRT_finite = std::isfinite(LRT_i);
        if (LRT_finite && (LRT_i < 0.0)) {
          // Cap at 0 (see pre-drawn loop above)
          if (LRT_i < -1e-6) { n_capped++; if (LRT_i < worst_neg) worst_neg = LRT_i; }
          LRT_i = 0.0;
        }
      } catch (...) {
        LRT_finite = FALSE;
      }
      retries++;
    }
    if (!LRT_finite) {
      Rcpp::warning("LR_samp_dist: draw %d failed to produce a finite LRT statistic after %d attempts. Storing NA.", xi+1, max_retries);
      LRT_N(xi) = R_NaN;
      total_na++;
    } else {
      LRT_N(xi) = LRT_i;
    }
  }
  if (total_na > N * 0.05) {
    Rcpp::warning("LR_samp_dist: %.1f%% of MC draws produced non-finite LRT statistics. Null distribution may be unreliable.", 100.0*total_na/N);
  }
  if (n_capped > 0) {
    Rcpp::warning("LR_samp_dist: %d of %d simulated LR statistics were negative (largest magnitude %.3g) and were set to 0. This can come from the optimization (try a higher 'use_diff_init') or from settings under which the null model is not nested in the alternative (for example a larger transition bound or variance floor on the alternative than on the null).", n_capped, N, -worst_neg);
  }
  return(LRT_N);
}

//' @title Monte Carlo Likelihood Ratio Test P-value Function
//'
//' @description This function computes the Monte Carlo p-value at one candidate value \code{theta_h0} of the parameters of the null model; the maximization over candidates is done by the optimizer that calls it (see \code{\link{MMCLRTest}}).
//' When pre-drawn innovations are provided, the same fixed draws are used
//' for every theta evaluation (Dufour 2006, Proposition 4.2).
//'
//' @param theta_h0 vector of parameter values under the null being considered.
//' @param mdl_h0 List with restricted model properties.
//' @param k1 integer determining the number of regimes under the alternative.
//' @param LRT_0 double specifying the fixed observed likelihood ratio test statistic.
//' @param N integer specifying the number of replications.
//' @param burnin integer specifying the number of observations to drop from beginning of simulation.
//' @param workers Integer determining the number of workers to use for parallel computing.
//' @param lambda Double determining penalty on nonlinear constraint.
//' @param stationary_constraint Boolean. If \code{TRUE}, a candidate whose autoregressive part is not stationary is not simulated and receives the penalty \code{-lambda}.
//' @param thtol double determining the convergence criterion used during estimation.
//' @param Z Matrix of exogenous regressors, or \code{NULL}.
//' @param exog Boolean, \code{TRUE} when the model has exogenous regressors.
//' @param mdl_h0_control List with controls/options used to estimate restricted model.
//' @param mdl_h1_control List with controls/options used to estimate unrestricted model.
//' @param predrawn_eps Optional list of pre-drawn standard normal matrices (fixed across theta evaluations).
//' @param predrawn_state_rand Optional matrix of pre-drawn U[0,1] for state transitions.
//'
//' @return Monte Carlo p-value at \code{theta_h0}, or a negative penalty for a candidate that is rejected or cannot be simulated.
//'
//' @keywords internal
//'
//' @export
// [[Rcpp::export]]
double MMCLRpval_fun(arma::vec theta_h0, List mdl_h0, int k1, double LRT_0,
                     int N, int burnin, int workers, double lambda,
                     bool stationary_constraint, double thtol,
                     Rcpp::Nullable<arma::mat> Z, bool exog, List mdl_h0_control, List mdl_h1_control,
                     Rcpp::Nullable<List> predrawn_eps = R_NilValue,
                     Rcpp::Nullable<Rcpp::NumericMatrix> predrawn_state_rand = R_NilValue){
  Rcpp::Environment mstest = Rcpp::Environment::namespace_env("MSTest");
  Rcpp::Function LR_samp_dist_par = mstest["LR_samp_dist_par"];
  // ----- define required variables from inputs
  int k0 = mdl_h0["k"];
  int q = mdl_h0["q"];
  int p = mdl_h0["p"];
  // ----- initialize variables
  double pval;
  arma::mat P_h0;
  bool non_stationary_const = FALSE;
  bool P_h0_colsum_const = FALSE;
  // ----- Stationary constraint (i.e., only consider theta that result in stationary process)
  if ((stationary_constraint==TRUE) and (p>0) and (q==1)){
    Rcpp::Function polyroot("polyroot");
    Rcpp::Function Mod("Mod");
    arma::vec theta_phi_h0 = mdl_h0["theta_phi_ind"];
    arma::vec poly_fun_h0(p+1, arma::fill::ones);
    poly_fun_h0.subvec(1,p) =  -theta_h0(find(theta_phi_h0==1));
    arma::vec roots_h0 = as<arma::vec>(Mod(wrap(as<ComplexVector>(polyroot(wrap(poly_fun_h0))))));
    non_stationary_const = (roots_h0.min()<=1);
  }else if ((stationary_constraint==TRUE) and (p>0) and (q>1)){
    Rcpp::Function Mod("Mod");
    // phi indicators
    arma::vec theta_phi_ind_h0 = mdl_h0["theta_phi_ind"];
    // phi vectors
    arma::vec phi_vec_h0 = theta_h0.elem(find(theta_phi_ind_h0));
    // phi matrices
    arma::mat phi_h0 = reshape(phi_vec_h0, q*p, q);
    // companion matrices
    arma::mat F0_tmp = trans(phi_h0);
    arma::mat diagmat = arma::eye(q*(p-1),q*(p-1));
    arma::mat diagzero(q*(p-1), q, arma::fill::zeros);
    arma::mat Mn = join_rows(diagmat,diagzero);
    arma::mat F0 = join_cols(F0_tmp,Mn);
    // eigen values
    arma::cx_vec eig_0 = eig_gen(F0);
    bool stationary_0 = all(as<arma::vec>(Mod(eig_0))<1);
    non_stationary_const = (stationary_0==FALSE);
  }
  // ----- Checking that P matrix columns sum to 1
  if (k0>1){
    arma::vec theta_P_ind_h0 = mdl_h0["theta_P_ind"];
    arma::vec P_vec_h0 = theta_h0.elem(find(theta_P_ind_h0));
    P_h0 = reshape(P_vec_h0, k0, k0);
    // The simulators reject a transition matrix whose columns deviate from 1 by
    // more than 1e-8, so the constraint is at least that strict: a candidate that
    // passes here is simulable.
    P_h0_colsum_const = any(abs(arma::sum(P_h0,0)-1)>std::min(thtol, 1e-8));
  }
  // ----- Compute pval
  if ((P_h0_colsum_const==TRUE) or (non_stationary_const==TRUE)){
    // If either transition matrix columns do not sum to 1 OR (stationary_constraint == TRUE AND non_stationary_const == TRUE), pval is a negative constant
    pval = -(lambda*(P_h0_colsum_const + non_stationary_const));
  }else{
    // If constraints are met, compute pvalue
    List mdl_h0_simu  = mdledit(mdl_h0, theta_h0, p, q, k0, exog);
    // Dufour (2006, eq. 4.22): the observed test statistic LRT_0 is held FIXED across all
    // theta_h0 (passed in from the observed-data fits); only the simulated null distribution
    // below varies with the candidate theta_h0. Do NOT recompute LRT_0 from the candidate.
    // simulate under null hypothesis using SAME pre-drawn innovations for all theta (Dufour 2006)
    arma::vec LRN_tmp;
    if(workers>0){
      LRN_tmp = as<arma::vec>(LR_samp_dist_par(mdl_h0_simu, k1, N, burnin, Z, mdl_h0_control, mdl_h1_control, workers,
                                                R_NilValue, predrawn_eps, predrawn_state_rand));
    }else{
      LRN_tmp = LR_samp_dist(mdl_h0_simu, k1, N, burnin, Z, mdl_h0_control, mdl_h1_control,
                              predrawn_eps, predrawn_state_rand);
    }
    // ----- Candidates whose null distribution cannot be simulated. LRN_tmp has a
    // non-finite entry only if every attempt for that draw failed (the remaining
    // pre-drawn slots and then 200 fresh attempts in LR_samp_dist), so the candidate is
    // treated as unsimulable and gets the penalty -lambda, which repels the optimizer.
    // The exception is the estimate theta_hat_0 = mdl_h0["theta"], the point of the
    // local Monte Carlo (LMC) test: its p-value is computed over the finite draws, so
    // that the maximized p-value is not below the LMC p-value (Dufour 2006). Penalizing
    // any non-finite draw, rather than a share of them, means every other candidate's
    // p-value uses all N draws. A warning is issued in both cases.
    arma::uvec finite_idx = arma::find_finite(LRN_tmp);
    int n_bad = (int)LRN_tmp.n_elem - (int)finite_idx.n_elem;
    if (n_bad > 0) {
      arma::vec theta_hat_0 = mdl_h0["theta"];
      bool is_seed = arma::approx_equal(theta_h0, theta_hat_0, "absdiff", 1e-10);
      if (is_seed) {
        Rcpp::warning("MMCLRTest: the initial-value (theta_0) null distribution had %d of %d draws fail even after the re-draw safety; the p-value uses the surviving draws and MMC>=LMC may be affected. Increase use_diff_init or inspect the fit.", n_bad, N);
        pval = MCpval(LRT_0, LRN_tmp, "geq");   // exempt seed: compute over survivors (MCpval drops non-finite)
      } else {
        Rcpp::warning("MMCLRTest: a candidate parameter value produced an unsimulable null distribution (%d of %d draws failed even after the re-draw safety) and was penalized during the search.", n_bad, N);
        pval = -(lambda);                        // repel optimizer (same sign as the stationarity penalty above)
      }
    } else {
      pval = MCpval(LRT_0, LRN_tmp, "geq");
    }
  }
  return(pval);
}


//' @title Monte Carlo Likelihood Ratio Test P-value Function
//'
//' @description This function returns minus the value of \code{\link{MMCLRpval_fun}} at \code{theta}, for optimizers that minimize.
//'
//' @param theta vector of parameter values being considered.
//' @param mdl_h0 List with restricted model properties.
//' @param k1 integer determining the number of regimes under the alternative.
//' @param LRT_0 double specifying the fixed observed likelihood ratio test statistic.
//' @param N integer specifying the number of replications.
//' @param burnin integer specifying the number of observations to drop from beginning of simulation.
//' @param workers Integer determining the number of workers to use for parallel computing.
//' @param lambda Double determining penalty on nonlinear constraint.
//' @param stationary_constraint Boolean. If \code{TRUE}, a candidate whose autoregressive part is not stationary is not simulated and receives the penalty \code{-lambda}.
//' @param thtol double determining the convergence criterion used during estimation.
//' @param Z Matrix of exogenous regressors, or \code{NULL}.
//' @param exog Boolean, \code{TRUE} when the model has exogenous regressors.
//' @param mdl_h0_control List with controls/options used to estimate restricted model.
//' @param mdl_h1_control List with controls/options used to estimate unrestricted model.
//' @param predrawn_eps Optional list of pre-drawn standard normal matrices (fixed across theta evaluations).
//' @param predrawn_state_rand Optional matrix of pre-drawn U[0,1] for state transitions.
//'
//' @return Minus the value of \code{MMCLRpval_fun} at \code{theta}.
//'
//' @keywords internal
//'
//' @export
// [[Rcpp::export]]
double MMCLRpval_fun_min(arma::vec theta, List mdl_h0, int k1, double LRT_0, int N, int burnin, int workers,
                         double lambda, bool stationary_constraint, double thtol,
                         Rcpp::Nullable<arma::mat> Z, bool exog, List mdl_h0_control, List mdl_h1_control,
                         Rcpp::Nullable<List> predrawn_eps = R_NilValue,
                         Rcpp::Nullable<Rcpp::NumericMatrix> predrawn_state_rand = R_NilValue){
  double pval = -MMCLRpval_fun(theta, mdl_h0, k1, LRT_0, N, burnin, workers, lambda, stationary_constraint, thtol, Z, exog, mdl_h0_control, mdl_h1_control,
                               predrawn_eps, predrawn_state_rand);
  return(pval);
}


