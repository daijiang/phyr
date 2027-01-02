// -*- mode: C++; c-indent-level: 4; c-basic-offset: 4; indent-tabs-mode: nil; -*-

/*
 Prevents the warning "solve(): system is singular; attempting approx solution"
 */
#define ARMA_WARN_LEVEL 1

#include <RcppArmadillo.h>
#include <numeric>
#include <cmath>
#include <vector>

#include "cor_phylo.h"

using namespace Rcpp;


#define MAX_RETURN 10000000000.0






/*
 *******************************************************************************
 *******************************************************************************
 *******************************************************************************
 *******************************************************************************
 
 Log likelihood function
 
 *******************************************************************************
 *******************************************************************************
 *******************************************************************************
 *******************************************************************************
 */


// `cor_phylo` log likelihood function.
// 
//[[Rcpp::export]]
double cor_phylo_LL(NumericVector par,
                    const arma::mat& XX,
                    const arma::mat& UU,
                    const arma::mat& MM,
                    const arma::mat& Vphy,
                    const arma::mat& tau,
                    const bool& REML,
                    const bool& constrain_d,
                    const double& lower_d,
                    const bool& verbose,
                    const double& rcond_threshold) {

  bool return_max = false;
  
  uint_t n = Vphy.n_rows;
  uint_t p = XX.n_rows / n;
  
  // (a view of par, without a copy)
  const arma::vec parv(par.begin(), par.size(), false, true);
  arma::mat L = make_L(parv, p);
  
  arma::mat R = L.t() * L;
  
  arma::vec d = make_d(parv, p, constrain_d, lower_d, &return_max);
  if (return_max) return MAX_RETURN;
  
  // OU transform
  arma::mat C = make_C(n, p, tau, d, Vphy, R);
  
  arma::mat& V = C;
  V.diag() += arma::vectorise(MM);
  if (V.has_nan() || V.has_inf()) return MAX_RETURN;
  // one Cholesky factorization V = Lc Lc' for the condition number, the
  // determinant and the quadratic forms (instead of inverting V), in place
  arma::mat& Lc = V;
  double rcond_dbl = 0;
  if (!chol_rcond(Lc, rcond_dbl)) return MAX_RETURN;
  if (!std::isfinite(rcond_dbl) || rcond_dbl < rcond_threshold) return MAX_RETURN;
  
  // W = Lc^-1 UU and z = Lc^-1 XX, so that UU' iV UU = W'W, UU' iV XX = W'z
  arma::mat W = arma::solve(arma::trimatl(Lc), UU);
  arma::mat z = arma::solve(arma::trimatl(Lc), XX);
  arma::mat denom = W.t() * W;
  if (denom.has_nan() || denom.has_inf()) return MAX_RETURN;
  rcond_dbl = arma::rcond(denom);
  if (!std::isfinite(rcond_dbl) || rcond_dbl < rcond_threshold) return MAX_RETURN;
  
  arma::mat num = W.t() * z;
  arma::vec B0 = arma::solve(denom, num);
  // H' iV H, with H = XX - UU B0
  arma::vec r = z - W * B0;
  double quad = arma::dot(r, r);
  
  double logdetV = 2 * arma::sum(arma::log(Lc.diag()));
  if (!std::isfinite(logdetV)) return MAX_RETURN;
  
  double LL;
  if (REML) {
    double det_val, det_sign;
    arma::log_det(det_val, det_sign, denom);
    LL = 0.5 * (logdetV + det_val + quad);
  } else {
    LL = 0.5 * (logdetV + quad);
  }
  
  if (verbose) {
    Rcout << LL << ' ';
    for (uint_t i = 0; i < static_cast<uint_t>(par.size()); i++) Rcout << par[i] << ' ';
    Rcout << std::endl;
  }
  
  return LL;
}








/*
 Gradient of cor_phylo_LL() in par (the same arguments). With V = C + diag(MM),
 the fixed effects B0 profiled out and P = V^-1 (ML), or V^-1 minus its
 projection on UU (REML: P = V^-1 - V^-1 UU (UU' V^-1 UU)^-1 UU' V^-1), the
 derivative of the log-likelihood (as returned: 0.5 [log|V| (+ log|UU' V^-1 UU|)
 + quad]) in a parameter t is
   0.5 [tr(P dV/dt) - a' dV/dt a],   a = V^-1 (XX - UU B0)
 (the terms of B0 vanish at its optimum). Block (i, j) of C is R(i, j) H_ij,
 with H_ij the OU transform of make_C(), so that with
   K(i, j) = sum(P_ij % H_ij) - a_i' H_ij a_j
 the derivative in R(i, j) (each block counted once) is 0.5 K(i, j), and with
 R = L'L that in L is L K (lower triangle, in the order of par). The
 derivative of H_ij = x % y' % S in d_i is, elementwise (x = d_i^tau,
 y = d_j^tau, S = shared_factor(d_i d_j) and dS its derivative),
   x % y' % [tau / d_i % S + d_j dS]
 and that in d_j the same with tau', d_j and d_i swapped. The derivatives in
 d are multiplied by dd/dpar (make_d()). Where cor_phylo_LL() returns its
 huge value, the gradient is zero.
 */
//[[Rcpp::export]]
NumericVector cor_phylo_LL_grad(NumericVector par,
                                const arma::mat& XX,
                                const arma::mat& UU,
                                const arma::mat& MM,
                                const arma::mat& Vphy,
                                const arma::mat& tau,
                                const bool& REML,
                                const bool& constrain_d,
                                const double& lower_d,
                                const bool& verbose,
                                const double& rcond_threshold) {
  NumericVector out(par.size(), 0.0);
  bool return_max = false;
  uint_t n = Vphy.n_rows;
  uint_t p = XX.n_rows / n;
  const arma::vec parv(par.begin(), par.size(), false, true);
  arma::mat L = make_L(parv, p);
  arma::mat R = L.t() * L;
  arma::vec d = make_d(parv, p, constrain_d, lower_d, &return_max);
  if (return_max) return out;
  arma::mat V = make_C(n, p, tau, d, Vphy, R);
  V.diag() += arma::vectorise(MM);
  if (V.has_nan() || V.has_inf()) return out;
  arma::mat Lc = V;
  double rcond_dbl = 0;
  if (!chol_rcond(Lc, rcond_dbl)) return out;
  if (!std::isfinite(rcond_dbl) || rcond_dbl < rcond_threshold) return out;
  arma::mat Lt = arma::trimatl(Lc);
  arma::mat W = arma::solve(Lt, UU);
  arma::mat z = arma::solve(Lt, XX);
  arma::mat denom = W.t() * W;
  rcond_dbl = arma::rcond(denom);
  if (!std::isfinite(rcond_dbl) || rcond_dbl < rcond_threshold) return out;
  arma::vec B0 = arma::solve(denom, W.t() * z);
  arma::vec r = z - W * B0;
  // Linv = Lc^-1, V^-1 = Linv' Linv, a = Linv' r
  arma::mat Linv = arma::solve(Lt, arma::eye<arma::mat>(n * p, n * p));
  arma::mat P = Linv.t() * Linv;
  if (REML) {
    arma::mat Y = Linv.t() * W;
    P -= Y * arma::solve(denom, Y.t());
  }
  arma::vec a = Linv.t() * r;

  std::vector<arma::mat> dtau(p);
  for (uint_t i = 0; i < p; i++) dtau[i] = pow_mat(d(i), tau);
  arma::mat K(p, p, arma::fill::zeros);
  arma::vec gd(p, arma::fill::zeros);
  for (uint_t i = 0; i < p; i++) {
    for (uint_t j = i; j < p; j++) {
      const arma::mat& x = dtau[i];
      const arma::mat yt = dtau[j].t();
      const double dd = d(i) * d(j);
      arma::mat dS;
      const arma::mat S = shared_factor(dd, Vphy, &dS);
      const arma::mat xy = x % yt;
      const arma::mat H = xy % S;
      const arma::mat Pij = P.submat(n * i, n * j, n * i + n - 1, n * j + n - 1);
      const arma::vec ai = a.subvec(n * i, n * i + n - 1);
      const arma::vec aj = a.subvec(n * j, n * j + n - 1);
      const double kij = arma::accu(Pij % H) - arma::as_scalar(ai.t() * H * aj);
      K(i, j) = kij;
      K(j, i) = kij;
      // derivatives of H in d_i and d_j
      arma::mat Di = xy % (tau % S / d(i) + d(j) * dS);
      arma::mat Dj = xy % (tau.t() % S / d(j) + d(i) * dS);
      const double r_ij = R(i, j);
      if (i == j) {
        arma::mat D = Di + Dj;
        gd(i) += 0.5 * r_ij * (arma::accu(Pij % D) - arma::as_scalar(ai.t() * D * aj));
      } else {
        gd(i) += r_ij * (arma::accu(Pij % Di) - arma::as_scalar(ai.t() * Di * aj));
        gd(j) += r_ij * (arma::accu(Pij % Dj) - arma::as_scalar(ai.t() * Dj * aj));
      }
    }
  }
  arma::mat GL = L * K;
  if (par.size() == 2 * static_cast<int>(p)) {
    for (uint_t i = 0; i < p; i++) out[i] = GL(i, i);
  } else {
    for (uint_t i = 0, k = 0; i < p; i++) {
      for (uint_t row = i; row < p; row++) out[k++] = GL(row, i);
    }
  }
  const arma::vec x = parv.tail(p);
  for (uint_t i = 0; i < p; i++) {
    const double dd_dx = (constrain_d && x(i) > upper_d_par(lower_d)) ? 0 : std::exp(x(i));
    out[par.size() - p + i] = gd(i) * dd_dx;
  }
  return out;
}


/*
 Return reciprocal condition numbers for matrices in the log likelihood function.
 
 This function is largely a repeat of the first part of the likelihood function.
 It is used in the output to guide users wanting to change the `rcond_threshold`
 argument.
 */
std::vector<double> return_rcond_vals(const LogLikInfo& ll_info) {
  
  const arma::vec& par(ll_info.min_par);
  const arma::mat& XX(ll_info.XX);
  const arma::mat& UU(ll_info.UU);
  const arma::mat& MM(ll_info.MM);
  const arma::mat& Vphy(ll_info.Vphy);
  const arma::mat& tau(ll_info.tau);
  const bool& constrain_d(ll_info.constrain_d);
  const double& lower_d(ll_info.lower_d);
  
  std::vector<double> rconds_out(2);
  
  uint_t n = Vphy.n_rows;
  uint_t p = XX.n_rows / n;
  
  arma::mat L = make_L(par, p);
  
  arma::mat R = L.t() * L;
  
  arma::vec d = make_d(par, p, constrain_d, lower_d);

  // OU transform
  arma::mat C = make_C(n, p, tau, d, Vphy, R);
  
  arma::mat V = make_V(C, MM);
  arma::mat Lc = V;
  double rcond_dbl = arma::datum::nan;
  bool pd = !V.has_nan() && !V.has_inf() && chol_rcond(Lc, rcond_dbl);
  if (!pd && !V.has_nan() && !V.has_inf()) rcond_dbl = arma::rcond(V);
  rconds_out[0] = rcond_dbl;
  
  arma::mat denom;
  if (pd) {
    arma::mat W = arma::solve(arma::trimatl(Lc), UU);
    denom = W.t() * W;
  } else {
    denom = UU.t() * arma::inv(V) * UU;
  }
  if (denom.has_nan() || denom.has_inf()) {
    rcond_dbl = arma::datum::nan;
  } else {
    rcond_dbl = arma::rcond(denom);
  }
  rconds_out[1] = rcond_dbl;
  
  return rconds_out;
}







/*
 *******************************************************************************
 *******************************************************************************
 *******************************************************************************
 *******************************************************************************
 
 Fit using nlopt
 
 *******************************************************************************
 *******************************************************************************
 *******************************************************************************
 *******************************************************************************
 */

/*
 Fit cor_phylo model using nlopt.
 */
void fit_cor_phylo_nlopt(LogLikInfo& ll_info,
                         const double& rel_tol,
                         const int& max_iter,
                         const std::string& method) {
  
  Rcpp::Environment nloptr_pkg = Rcpp::Environment::namespace_env("nloptr");
  Rcpp::Function nloptr = nloptr_pkg["nloptr"];
  
  Rcpp::Environment phyr_pkg = Rcpp::Environment::namespace_env("phyr");
  Rcpp::Function cor_phylo_LL_fxn = phyr_pkg["cor_phylo_LL"];
  
  std::string nlopt_algor;
  
  if (method == "nelder-mead-nlopt") nlopt_algor = "NLOPT_LN_NELDERMEAD";
  if (method == "bobyqa") nlopt_algor = "NLOPT_LN_BOBYQA";
  if (method == "subplex") nlopt_algor = "NLOPT_LN_SBPLX";
  if (method == "lbfgs") nlopt_algor = "NLOPT_LD_LBFGS";
  
  List options = List::create(_["algorithm"] = nlopt_algor,
                              _["ftol_rel"] = rel_tol,
                              _["ftol_abs"] = rel_tol,
                              _["xtol_rel"] = 0.0001,
                              _["maxeval"] = max_iter);
  
  NumericVector par0(ll_info.par0.begin(), ll_info.par0.end());
  
  // (L-BFGS: with the analytic gradient, cor_phylo_LL_grad())
  SEXP grad_fxn = R_NilValue;
  if (method == "lbfgs") grad_fxn = phyr_pkg["cor_phylo_LL_grad"];
  // (constrain_d: the upper bound of d)
  NumericVector upper(par0.size(), R_PosInf);
  if (ll_info.constrain_d) {
    const int p = ll_info.XX.n_rows / ll_info.Vphy.n_rows;
    for (int i = par0.size() - p; i < par0.size(); i++) {
      upper[i] = upper_d_par(ll_info.lower_d);
      par0[i] = std::min(par0[i], upper[i]);
    }
  }
  List opt = nloptr(_["x0"] = par0,
                   _["ub"] = upper,
                   _["eval_f"] = cor_phylo_LL_fxn,
                   _["eval_grad_f"] = grad_fxn,
                   _["opts"] = options,
                   _["XX"] = ll_info.XX,
                   _["UU"] = ll_info.UU,
                   _["MM"] = ll_info.MM,
                   _["Vphy"] = ll_info.Vphy,
                   _["tau"] = ll_info.tau,
                   _["REML"] = ll_info.REML,
                   _["constrain_d"] = ll_info.constrain_d,
                   _["lower_d"] = ll_info.lower_d,
                   _["verbose"] = ll_info.verbose,
                   _["rcond_threshold"] = ll_info.rcond_threshold);
  
  ll_info.min_par = as<arma::vec>(opt["solution"]);
  
  ll_info.LL = as<double>(opt["objective"]);
  int convcode_ = as<int>(opt["status"]);
  
  if (convcode_ > 0) {
    if (convcode_ < 5) {
      ll_info.convcode = 0;
    } else {
      ll_info.convcode = 1;
    }
  } else {
    ll_info.convcode = -1 * convcode_ + 1;
  }

  ll_info.iters = as<arma::vec>(opt["iterations"])(0);
  
  if (ll_info.verbose) {
    Rcout << ll_info.LL << ' ';
    arma::vec& par(ll_info.min_par);
    for (uint_t i = 0; i < par.n_elem; i++) Rcout << par(i) << ' ';
    Rcout << std::endl;
  }
  
  return;
}


/*
 Fit `cor_phylo` model using R's `stats::optim`.
 
 Make sure this doesn't get run in parallel!

 */
void fit_cor_phylo_R(LogLikInfo& ll_info,
                     const double& rel_tol,
                     const int& max_iter,
                     const std::string& method,
                     const std::vector<double>& sann) {
  
  Rcpp::Environment stats = Rcpp::Environment::namespace_env("stats"); 
  Rcpp::Function optim = stats["optim"];
  
  Rcpp::Environment phyr_pkg = Rcpp::Environment::namespace_env("phyr");
  Rcpp::Function cor_phylo_LL_fxn = phyr_pkg["cor_phylo_LL"];
  
  Rcpp::List opt;

  NumericVector par0(ll_info.par0.begin(), ll_info.par0.end());
  
  if (method == "sann") {
    List sann_control;
    sann_control["maxit"] = sann[0];
    sann_control["temp"] = sann[1];
    sann_control["tmax"] = sann[2];
    sann_control["reltol"] = rel_tol;
    opt = optim(_["par"] = par0,
                _["fn"] = cor_phylo_LL_fxn,
                _["method"] = "SANN",
                _["control"] = sann_control,
                _["XX"] = ll_info.XX,
                _["UU"] = ll_info.UU,
                _["MM"] = ll_info.MM,
                _["Vphy"] = ll_info.Vphy,
                _["tau"] = ll_info.tau,
                _["REML"] = ll_info.REML,
                _["constrain_d"] = ll_info.constrain_d,
                _["lower_d"] = ll_info.lower_d,
                _["verbose"] = ll_info.verbose,
                _["rcond_threshold"] = ll_info.rcond_threshold);
    par0 = as<NumericVector>(opt["par"]);
  }
  
  List optim_control = List::create(_["maxit"] = max_iter, 
                                    _["reltol"] = rel_tol);
  
  opt = optim(_["par"] = par0,
              _["fn"] = cor_phylo_LL_fxn,
              _["method"] = "Nelder-Mead",
              _["control"] = optim_control,
              _["XX"] = ll_info.XX,
              _["UU"] = ll_info.UU,
              _["MM"] = ll_info.MM,
              _["Vphy"] = ll_info.Vphy,
              _["tau"] = ll_info.tau,
              _["REML"] = ll_info.REML,
              _["constrain_d"] = ll_info.constrain_d,
              _["lower_d"] = ll_info.lower_d,
              _["verbose"] = ll_info.verbose,
              _["rcond_threshold"] = ll_info.rcond_threshold);
  
  
  ll_info.min_par = as<arma::vec>(opt["par"]);
  
  ll_info.LL = as<double>(opt["value"]);
  ll_info.convcode = as<int>(opt["convergence"]);
  ll_info.iters = as<arma::vec>(opt["counts"])(0);
  
  if (ll_info.verbose) {
    Rcout << ll_info.LL << ' ';
    const arma::vec& par(ll_info.min_par);
    for (uint_t i = 0; i < par.n_elem; i++) Rcout << par(i) << ' ';
    Rcout << std::endl;
  }
  
  return;
  
}



/*
 Fit with `method`, and with `restart`, restart the optimizer from the solution,
 alternating between another method ("nelder-mead-r" for "bobyqa", "bobyqa"
 for the others) and `method` ("nelder-mead-r" for "sann"), until the
 log-likelihood improves by less than `rel_tol` (relative), each method having
 been restarted at least once. Derivative-free optimizers can stop far from
 the optimum on the ridges of this likelihood, and a restart resets the simplex
 or trust region; switching methods escapes where one of them stalls.
 `iters` is the total number of iterations; `convcode` is 0 if the last
 restart converged (without improving the fit), otherwise that of the best fit.
 */
void fit_one(LogLikInfo& ll_info, const double& rel_tol, const int& max_iter,
             const std::string& method, const std::vector<double>& sann) {
  if (method == "nelder-mead-r" || method == "sann") {
    fit_cor_phylo_R(ll_info, rel_tol, max_iter, method, sann);
  } else {
    fit_cor_phylo_nlopt(ll_info, rel_tol, max_iter, method);
  }
}

void fit_cor_phylo_start(LogLikInfo& ll_info, const double& rel_tol, const int& max_iter,
                   const std::string& method, const std::vector<double>& sann,
                   const bool& restart) {
  fit_one(ll_info, rel_tol, max_iter, method, sann);
  if (!restart) return;
  const std::string other = (method == "bobyqa") ? "nelder-mead-r" : "bobyqa";
  const std::string same = (method == "sann") ? "nelder-mead-r" : method;
  for (int k = 0; k < 20; k++) {
    Rcpp::checkUserInterrupt();
    LogLikInfo trial(ll_info);
    trial.par0 = ll_info.min_par;
    fit_one(trial, rel_tol, max_iter, (k % 2 == 0) ? other : same, sann);
    const uint_t iters = ll_info.iters + trial.iters;
    const bool better = trial.LL < ll_info.LL - rel_tol * std::abs(ll_info.LL);
    if (trial.LL < ll_info.LL) ll_info = trial;
    ll_info.iters = iters;
    if (!better && k > 0) {
      if (trial.convcode == 0) ll_info.convcode = 0;
      break;
    }
  }
}

/*
 The fit. With `constrain_d`, first without the upper bound of d: if all d are below it, this is also the
 constrained fit. Otherwise, the best of the constrained fits from the starting values and from the
 unconstrained solution with these d at the bound.
 */
void fit_cor_phylo(LogLikInfo& ll_info, const double& rel_tol, const int& max_iter,
                   const std::string& method, const std::vector<double>& sann,
                   const bool& restart) {
  if (!ll_info.constrain_d) {
    fit_cor_phylo_start(ll_info, rel_tol, max_iter, method, sann, restart);
    return;
  }
  LogLikInfo free_fit(ll_info);
  free_fit.constrain_d = false;
  fit_cor_phylo_start(free_fit, rel_tol, max_iter, method, sann, restart);
  const uint_t p = ll_info.XX.n_rows / ll_info.Vphy.n_rows;
  const double upper = upper_d_par(ll_info.lower_d);
  free_fit.constrain_d = true;
  const bool feasible = arma::all(free_fit.min_par.tail(p) <= upper);
  if (feasible && free_fit.LL < MAX_RETURN && free_fit.convcode == 0) {
    ll_info = free_fit;
    return;
  }
  LogLikInfo second(ll_info);
  second.par0 = free_fit.min_par;
  for (uint_t i = second.par0.n_elem - p; i < second.par0.n_elem; i++) {
    second.par0(i) = std::min(second.par0(i), upper);
  }
  fit_cor_phylo_start(ll_info, rel_tol, max_iter, method, sann, restart);
  fit_cor_phylo_start(second, rel_tol, max_iter, method, sann, restart);
  const uint_t iters = free_fit.iters + ll_info.iters + second.iters;
  if (second.LL < ll_info.LL) ll_info = second;
  if (feasible && free_fit.LL < ll_info.LL) ll_info = free_fit;
  ll_info.iters = iters;
}



/*
 *******************************************************************************
 *******************************************************************************
 *******************************************************************************
 *******************************************************************************
 
 Other functions
 
 *******************************************************************************
 *******************************************************************************
 *******************************************************************************
 *******************************************************************************
 */

/*-
 Standardize matrices in place.
 
 Makes each column of the `X` matrix have mean of zero and standard deviation of 1.
 If `U` isn't empty, this function makes each column in each matrix have
 mean of zero and standard deviation of 1, unless all values are the same, in which
 case it keeps the standard deviation at zero.
 Divides each column of `M` by the original standard deviation of that column in 
 `X`.
 */
void standardize_matrices(arma::mat& X,
                          std::vector<arma::mat>& U,
                          arma::mat& M) {
  
  uint_t p = X.n_cols;
  
  for (uint_t i = 0; i < p; i++) {
    double sd = arma::stddev(X.col(i));
    X.col(i) -= arma::mean(X.col(i));
    X.col(i) /= sd;
    M.col(i) /= sd;
  }
  
  for (uint_t i = 0; i < U.size(); i++) {
    arma::mat& Ui(U[i]);
    for (uint_t j = 0; j < Ui.n_cols; j++) {
      double sd = arma::stddev(Ui.col(j));
      Ui.col(j) -= arma::mean(Ui.col(j));
      if (sd > 0) Ui.col(j) /= sd;
    }
  }
  
  return;
}





/*
 Make an `LogLikInfo` object based on input matrices.
 The output `LogLikInfo` is used for model fitting.
 */
LogLikInfo::LogLikInfo(const arma::mat& X,
                 const std::vector<arma::mat>& U,
                 const arma::mat& M,
                 const arma::mat& Vphy_,
                 const bool& REML_,
                 const bool& no_corr_,
                 const bool& constrain_d_,
                 const double& lower_d_,
                 const bool& verbose_,
                 const double& rcond_threshold_) 
  : REML(REML_), no_corr(no_corr_), constrain_d(constrain_d_), lower_d(lower_d_),
    verbose(verbose_), rcond_threshold(rcond_threshold_), iters(0) {
  
  uint_t n = Vphy_.n_rows;
  
  Vphy = Vphy_;
  Vphy /= Vphy_.max();
  double val, sign;
  arma::log_det(val, sign, Vphy);
  val = std::exp(val / n);
  Vphy /= val;
  
  // tau(k, l): from the common ancestor of species k and l to species k (the
  // row), the time over which the variate of k (d_i in block (i, j), see
  // make_C()) evolves independently; it differs from tau(l, k) when the tips
  // have different heights
  tau = Vphy.diag() * arma::ones<arma::rowvec>(n) - Vphy;
  
  set_data(X, U, M, true, "model fitting");

}


/*
 Make an `LogLikInfo` object based on input matrices and another LogLikInfo object.
 
 The output `LogLikInfo` is used for model fitting.
 
 *Note:* This version is used for bootstrapping.
 It's different from the one above in that it doesn't re-normalize Vphy, UU, or tau.
 If you normalize Vphy and tau twice (which would happen if I used the previous
 version of this constructor), it can result in weird behavior.
 Notably, the bootstrap replicate will sometimes not converge, but when I output the
 same data and re-run cor_phylo on it, it'll converge.
 This is confusing, so I'm trying to avoid that.
 */
LogLikInfo::LogLikInfo(const arma::mat& X,
                 const std::vector<arma::mat>& U,
                 const arma::mat& M,
                 const LogLikInfo& other) 
  : UU(other.UU), Vphy(other.Vphy), tau(other.tau), REML(other.REML),
    no_corr(other.no_corr), constrain_d(other.constrain_d), lower_d(other.lower_d),
    verbose(other.verbose), rcond_threshold(other.rcond_threshold), iters(0) {

  set_data(X, U, M, false, "a bootstrap replicate");

}


/*
 The standardized data (XX, MM), the design matrix UU of the standardized
 covariates (when make_UU; the bootstrap replicates keep that of the data), and
 the starting values (par0, min_par) from the covariance of the residuals of
 the variates on their covariates. `task` names the step in the error of a
 failed Cholesky decomposition.
 */
void LogLikInfo::set_data(const arma::mat& X, const std::vector<arma::mat>& U,
                          const arma::mat& M, const bool& make_UU,
                          const std::string& task) {
  
  uint_t n = X.n_rows;
  uint_t p = X.n_cols;
  
  arma::mat Xs = X;
  std::vector<arma::mat> Us = U;
  arma::mat Ms = M;
  standardize_matrices(Xs, Us, Ms);
  
  XX = arma::reshape(Xs, Xs.n_elem, 1);
  MM = flex_pow(Ms, 2);
  MM.reshape(MM.n_elem, 1);
  
  if (make_UU) {
    UU = arma::kron(arma::eye<arma::mat>(p,p),
                    arma::mat(n, 1, arma::fill::ones));
    if (U.size() > 0) {
      arma::vec zeros(p, arma::fill::zeros);
      for (uint_t i = 0; i < p; i++) {
        arma::vec dd = zeros;
        dd[i] = 1;
        arma::mat u = arma::kron(dd, Us[i]);
        for (uint_t j = 0; j < u.n_cols; j++) {
          // constant covariates are dropped (as in make_B_B_cov)
          if (arma::stddev(U[i].col(j)) > 0) {
            UU.insert_cols(UU.n_cols,1);
            UU.col(UU.n_cols-1) = u.col(j);
          }
        }
      }
    }
  }
  
  arma::mat L;
  arma::mat eps = Xs;
  if (U.size() > 0) {
    for (uint_t i = 0; i < p; i++) {
      if (U[i].n_cols > 0) {
        const arma::mat& x(Us[i]);
        const arma::vec& y(Xs.col(i));
        arma::vec coef = arma::solve(x, y);
        arma::vec res = y - x * coef;
        eps.col(i) = res;
      } else {
        eps.col(i) = Xs.col(i) - arma::mean(Xs.col(i));
      }
    }
  }
  L = arma::cov(eps);
  safe_chol(L, task);
  L = L.t();
  
  par0 = make_par(p, L, no_corr);
  min_par = par0;
  
}




inline void main_output(arma::mat& corrs, arma::mat& B, arma::mat& B_cov, arma::vec& d,
                        const LogLikInfo& ll_info,
                        const arma::mat& X, const std::vector<arma::mat>& U) {
  
  uint_t n = X.n_rows;
  uint_t p = X.n_cols;
  
  arma::mat L = make_L(ll_info.min_par, p);
  
  arma::mat R = L.t() * L;
  
  corrs = make_corrs(R);
  
  d = make_d(ll_info.min_par, p, ll_info.constrain_d, ll_info.lower_d);
  
  // OU transform
  arma::mat C = make_C(n, p, ll_info.tau, d, ll_info.Vphy, R);
  
  arma::mat V = make_V(C, ll_info.MM);
  
  arma::mat iV = arma::inv(V);
  
  arma::mat denom = ll_info.UU.t() * iV * ll_info.UU;
  
  arma::mat num = ll_info.UU.t() * iV * ll_info.XX;
  
  arma::vec B0 = arma::solve(denom, num);
  
  make_B_B_cov(B, B_cov, B0, iV, ll_info.UU, X, U);
  
  return;
}


/*
 Retrieve objects for output `cor_phylo` object.
 
 Returns a list containing output information, to later be coerced to a `cor_phylo`
   object by the `cor_phylo` function.
 */
List cp_get_output(const arma::mat& X,
                   const std::vector<arma::mat>& U,
                   const arma::mat& M,
                   const LogLikInfo& ll_info) {

  
  uint_t n = X.n_rows;
  uint_t p = X.n_cols;
  
  /*
   Get the main output from cor_phylo: correlations, coefficient estimates, 
   coefficient covariances, and phylogenetic signals.
   The objects constructed below correspond to this information.
   */
  arma::mat corrs;
  arma::mat B;
  arma::mat B_cov;
  arma::vec d;
  main_output(corrs, B, B_cov, d, ll_info, X, U);
  
  // restricted log-likelihood: the likelihood integrated over the coefficients,
  // as in pglmm(), lme4, glmmTMB and nlme (ape::corphylo() adds
  // log(XX' XX) / 2, with XX the standardized variates)
  double logLik = -0.5 * std::log(2 * arma::datum::pi);
  if (ll_info.REML) {
    logLik *= (n * p - ll_info.UU.n_cols);
    logLik -= ll_info.LL;
  } else {
    logLik *= (n * p);
    logLik -= ll_info.LL;
  }
  // in the units of the data: LL is that of the standardized variates (each
  // divided by its standard deviation s_i), whose density is that of the data
  // times s_i^n for each variate; for REML, the restricted likelihood of
  // variate i has n - k_i dimensions (k_i: its intercept and covariates, the
  // columns of UU of its block), so that it is s_i^(n - k_i), and the
  // standardized covariates (divided by their standard deviations) add their
  // logarithms to log|U' V^-1 U| / 2. The log-likelihood was that of the
  // standardized data, which did not compare with other software.
  for (uint_t i = 0; i < p; i++) {
    double sd = arma::stddev(X.col(i));
    double ki = 0;
    if (ll_info.REML) {
      ki = 1;
      if (U.size() > 0) {
        for (uint_t j = 0; j < U[i].n_cols; j++) {
          double su = arma::stddev(U[i].col(j));
          if (su > 0) {
            ki += 1;
            logLik -= std::log(su);
          }
        }
      }
    }
    if (sd > 0) logLik -= (n - ki) * std::log(sd);
  }
  
  double k = ll_info.min_par.n_elem + ll_info.UU.n_cols;
  double AIC, BIC;
  AIC = -2 * logLik + 2 * k;
  BIC = -2 * logLik + k * std::log(static_cast<double>(n));
  
  std::vector<double> rcond_vals = return_rcond_vals(ll_info);
  
  // Now the final output list
  List out = List::create(
    _["corrs"] = corrs,
    _["d"] = d,
    _["B"] = B,
    _["B_cov"] = B_cov,
    _["logLik"] = logLik,
    _["AIC"] = AIC,
    _["BIC"] = BIC,
    _["niter"] = ll_info.iters,
    _["convcode"] = ll_info.convcode,
    _["rcond_vals"] = rcond_vals,
    _["min_par"] = ll_info.min_par,
    _["bootstrap"] = List::create()
  );
  
  return out;
}



//' Inner function to create necessary matrices and do model fitting.
//' 
//' @param X a n x p matrix with p columns containing the values for the n taxa.
//' @param U a list of p matrices corresponding to the p columns of `X`, with each 
//'   matrix containing independent variables for the corresponding column of `X`.
//' @param M a n x p matrix with p columns containing standard errors of the trait 
//'   values in `X`. 
//' @param Vphy_ phylogenetic variance-covariance matrix from the input phylogeny.
//' @inheritParams cor_phylo
//' @param method the `method` input to `cor_phylo`.
//' 
//' @return a list containing output information, to later be coerced to a 
//'   `cor_phylo` object by the `cor_phylo` function.
//' @noRd
//' @name cor_phylo_cpp
//' 
//[[Rcpp::export]]
List cor_phylo_cpp(const arma::mat& X,
                   const std::vector<arma::mat>& U,
                   const arma::mat& M,
                   const arma::mat& Vphy,
                   const bool& REML,
                   const bool& constrain_d,
                   const double& lower_d,
                   const bool& verbose,
                   const double& rcond_threshold,
                   const double& rel_tol,
                   const int& max_iter,
                   const std::string& method,
                   const bool& no_corr,
                   const std::vector<double>& sann,
                   const bool& restart) {
  

  // LogLikInfo is C++ class to use for organizing info for optimizing
  LogLikInfo ll_info(X, U, M, Vphy, REML, no_corr, constrain_d, 
                     lower_d, verbose, rcond_threshold);

  // Do the fitting (methods "nelder-mead-r" and "sann" use R's
  // `stats::optim`, the others nlopt)
  fit_cor_phylo(ll_info, rel_tol, max_iter, method, sann, restart);
  
  // (the likelihood could not be evaluated at any point)
  if (!(ll_info.LL < MAX_RETURN)) {
    stop("In `cor_phylo`, the likelihood could not be calculated: the covariance matrix of the species is "
         "(almost) singular, e.g. with species separated by very short branches. Give `meas_errors`, "
         "drop one of these species, or give a lower `rcond_threshold`.");
  }
  
  // Retrieve output from `ll_info` object and convert to list
  // Also do bootstrapping if desired
  List output = cp_get_output(X, U, M, ll_info);
  
  return output;
  
}

//' Inner function to do one bootstrapping rep.
//' 
//' The arguments before `X` are needed in this function but not in
//' `cor_phylo_cpp`, while the arguments starting at `X` are all those required
//' in `cor_phylo_cpp`.
//'
//' @noRd
//' 
//[[Rcpp::export]]
List one_boot_cpp(const arma::vec& rnd_vec,
                  const arma::vec& min_par,
                  const arma::mat& B,
                  const arma::vec& d,
                  const std::string& keep_boots,
                  const arma::mat& X,
                  const std::vector<arma::mat>& U,
                  const arma::mat& M,
                  const arma::mat& Vphy,
                  const bool& REML,
                  const bool& constrain_d,
                  const double& lower_d,
                  const bool& verbose,
                  const double& rcond_threshold,
                  const double& rel_tol,
                  const int& max_iter,
                  const std::string& method,
                  const bool& no_corr,
                  const std::vector<double>& sann,
                  const bool& restart) {
  
  uint_t n = X.n_rows;
  uint_t p = X.n_cols;
  
  LogLikInfo ll_info(X, U, M, Vphy, REML, no_corr, constrain_d, 
                     lower_d, verbose, rcond_threshold);
  ll_info.min_par = min_par;
  
  // Matrix to simulate error with phylogenetic signal
  arma::mat iD = make_iD(ll_info, p, d);
  
  // Predicted X values (i.e., without error) on the original scale: B holds the
  // intercept of each variate followed by its slopes (see make_B_B_cov)
  arma::mat pred_X(n, p);
  uint_t row = 0;
  for (uint_t i = 0; i < p; i++) {
    pred_X.col(i).fill(B(row++, 0));
    if (U.size() > 0 && U[i].n_cols > 0) {
      for (uint_t j = 0; j < U[i].n_cols; j++) {
        if (arma::stddev(U[i].col(j)) > 0) pred_X.col(i) += B(row++, 0) * U[i].col(j);
      }
    }
  }
  
  // Add error with phylogenetic signal (rnd_vec should be ~ N(0,1)):
  arma::mat rnd_X = iD * rnd_vec;
  rnd_X.reshape(n, p);
  for (uint_t i = 0; i < p; i++) {
    double sd_ = arma::stddev(X.col(i));
    rnd_X.col(i) *= sd_;
  }
  arma::mat new_X = pred_X + rnd_X;
  
  // Object to store info for new fit
  LogLikInfo ll_info_new(new_X, U, M, ll_info);
  
  // Do the fitting
  fit_cor_phylo(ll_info_new, rel_tol, max_iter, method, sann, restart);
  
  // (the likelihood could not be evaluated at any point: not a fit)
  if (!(ll_info_new.LL < MAX_RETURN) && ll_info_new.convcode == 0) ll_info_new.convcode = 2;
  
  // Primary output objects:
  arma::mat new_corrs;
  arma::mat new_B;
  arma::mat new_B_cov;
  arma::vec new_d;
  main_output(new_corrs, new_B, new_B_cov, new_d, ll_info_new, new_X, U);
  
  List boot_list = List::create(_["corrs"] = new_corrs, 
                                _["d"] = new_d,
                                _["B0"] = new_B.col(0), 
                                _["B_cov"] = new_B_cov,
                                _["convcodes"] = ll_info_new.convcode);
  
  // Determine whether convergence failed, and save simulated data if specified
  bool failed = ll_info_new.convcode != 0;
  if (keep_boots == "all" || (keep_boots == "fail" && failed)) {
    boot_list["mats"] = new_X;
  } else if (keep_boots == "fail" && !failed) {
    // Add filler matrix if only keeping failed reps and this one succeeded
    boot_list["mats"] = arma::mat(0,0);
  }
  
  return boot_list;
  
}


// Organize bootstrap output.
//[[Rcpp::export]]
List organize_boots(List orig_list) {
  
  uint_t n_boots = orig_list.size();
  
  // Get some basic info from the first bootstrap
  List front_boot(orig_list[0]);
  bool has_mats = front_boot.containsElementNamed("mats");
  uint_t p = as<NumericMatrix>(front_boot["corrs"]).nrow();
  uint_t B_rows = as<NumericVector>(front_boot["B0"]).size();
  
  arma::cube corrs(p, p, n_boots);
  arma::mat d(p, n_boots);
  arma::mat B0(B_rows, n_boots);
  arma::cube B_cov(B_rows, B_rows, n_boots);
  arma::Col<int> convcodes(n_boots);
  List mats;
  if (has_mats) mats = List(n_boots);
  
  arma::mat corrs_i;
  arma::vec B0_i;
  arma::mat B_cov_i;
  arma::vec d_i;
  NumericMatrix mats_i;
  
  for (uint_t i = 0; i < n_boots; i++) {
    
    List boot_i(orig_list[i]);
    
    corrs_i = as<arma::mat>(boot_i["corrs"]);
    B0_i = as<arma::vec>(boot_i["B0"]);
    B_cov_i = as<arma::mat>(boot_i["B_cov"]);
    d_i = as<arma::vec>(boot_i["d"]);
    
    corrs.slice(i) = corrs_i;
    B0.col(i) = B0_i;
    B_cov.slice(i) = B_cov_i;
    d.col(i) = d_i;
    convcodes(i) = as<int>(boot_i["convcodes"]);
    
    if (has_mats) {
      mats_i = as<NumericMatrix>(boot_i["mats"]);
      mats(i) = mats_i;
    }
    
  }
  
  List new_list = List::create(_["corrs"] = corrs,
                               _["d"] = d,
                               _["B0"] = B0, 
                               _["B_cov"] = B_cov,
                               _["convcodes"] = convcodes,
                               _["mats"] = mats);
  
  return new_list;
}

