#include <RcppEigen.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

using namespace Rcpp;
// [[Rcpp::depends(RcppEigen)]]

namespace {
double scad_derivative_one(double beta, double lambda, double gamma) {
  const double a = std::fabs(beta);
  if (a <= lambda) return lambda;
  if (a <= gamma*lambda) return (gamma*lambda-a)/(gamma-1.0);
  return 0.0;
}

double original_scad_objective(const NumericMatrix& H, const NumericVector& b,
                               const NumericVector& beta, double lambda,
                               double gamma, double constant) {
  double value = constant;
  for (int j = 0; j < beta.size(); ++j) {
    double hbeta = 0.0;
    for (int k = 0; k < beta.size(); ++k) hbeta += H(j,k)*beta[k];
    value += beta[j]*(0.5*hbeta-b[j]);
    const double a = std::fabs(beta[j]);
    if (a <= lambda) value += lambda*a;
    else if (a <= gamma*lambda)
      value += (-a*a+2.0*gamma*lambda*a-lambda*lambda)/(2.0*(gamma-1.0));
    else value += (gamma+1.0)*lambda*lambda/2.0;
  }
  return value;
}

NumericVector solve_lqa_system(const NumericMatrix& H, const NumericVector& D,
                               double rho_iter, const NumericVector& b,
                               double& residual, bool& solved) {
  const int p = H.nrow();
  Eigen::Map<const Eigen::MatrixXd> H_map(H.begin(),p,p);
  Eigen::Map<const Eigen::VectorXd> b_map(b.begin(),p);
  Eigen::MatrixXd A = H_map;
  for (int j = 0; j < p; ++j) A(j,j) += D[j]+rho_iter;
  Eigen::PartialPivLU<Eigen::MatrixXd> factor(A);
  Eigen::VectorXd beta = factor.solve(b_map);
  solved = beta.allFinite();
  residual = std::numeric_limits<double>::infinity();
  if (solved) {
    const double scale = A.cwiseAbs().rowwise().sum().maxCoeff()*beta.cwiseAbs().maxCoeff()
                       + b_map.cwiseAbs().maxCoeff();
    residual = (A*beta-b_map).cwiseAbs().maxCoeff()/
      std::max(scale,std::numeric_limits<double>::min());
  }
  NumericVector answer(p);
  for (int j = 0; j < p; ++j) answer[j] = beta[j];
  return answer;
}
} // namespace

// Fixed-ridge LINEAR LQA update in appendix.tex, Eq. (solution).
// The wrapper supplies the independent weighted-ridge or warm initial value.
// [[Rcpp::export]]
List fit_weighted_scad_lqa_cpp_core(NumericMatrix H, NumericVector b,
                                    NumericVector beta_init, double lambda,
                                    double gamma = 3.7, int max_iter = 3000,
                                    double eps_lqa = 1e-6, double tol_lqa = 1e-5,
                                    double rho_iter = 1e-8, double tol_kkt = 1e-4,
                                    double tol_zero = 1e-6,
                                    double objective_constant = 0.0,
                                    double linear_solve_tol = 1e-8) {
  const int p = H.nrow();
  const double infinity = std::numeric_limits<double>::infinity();
  NumericVector beta0 = clone(beta_init);
  NumericVector D(p);
  std::vector<double> objective_history, ridge_objective_history;
  double objective_max_increase = 0.0, ridge_objective_max_increase = 0.0;
  int objective_increase_count = 0, ridge_objective_increase_count = 0;
  double linear_residual_max = 0.0, step_size = infinity;
  double kkt_active = infinity, kkt_inactive = infinity;

  auto result = [&](bool success, int iterations, const char* reason) {
    List out = List::create(
      _["beta"] = success ? clone(beta0) : NumericVector(p,NA_REAL),
      _["scad_weight"] = success ? clone(D) : NumericVector(p,NA_REAL),
      _["success"] = success, _["iterations"] = iterations,
      _["kkt_active"] = kkt_active, _["kkt_inactive"] = kkt_inactive,
      _["rho_iter"] = rho_iter, _["ridge_eps"] = rho_iter,
      _["objective_history"] = wrap(objective_history),
      _["ridge_objective_history"] = wrap(ridge_objective_history),
      _["objective_max_increase"] = objective_max_increase,
      _["ridge_objective_max_increase"] = ridge_objective_max_increase,
      _["objective_increase_count"] = objective_increase_count,
      _["ridge_objective_increase_count"] = ridge_objective_increase_count,
      _["linear_residual_max"] = linear_residual_max, _["step_size"] = step_size,
      _["descent_backtracks"] = 0, _["ridge_reductions"] = 0
    );
    out["failure_reason"] = success ? CharacterVector::create(NA_STRING) : CharacterVector::create(reason);
    return out;
  };
  if (p < 1 || H.ncol() != p || b.size() != p || beta_init.size() != p)
    return result(false,0,"Invalid ridge initialization.");
  if (!std::isfinite(lambda) || lambda < 0 || !std::isfinite(gamma) || gamma <= 2 ||
      max_iter < 0 || !std::isfinite(eps_lqa) || eps_lqa <= 0 ||
      !std::isfinite(tol_lqa) || tol_lqa <= 0 || !std::isfinite(rho_iter) || rho_iter <= 0 ||
      !std::isfinite(tol_kkt) || tol_kkt < 0 || !std::isfinite(tol_zero) || tol_zero < 0 ||
      !std::isfinite(linear_solve_tol) || linear_solve_tol <= 0)
    return result(false,0,"Invalid LQA numerical settings.");
  for (int j = 0; j < p; ++j)
    if (!std::isfinite(beta0[j])) return result(false,0,"Invalid ridge initialization.");

  auto update_kkt = [&]() {
    kkt_active = 0.0;
    kkt_inactive = 0.0;
    for (int j = 0; j < p; ++j) {
      double gradient = -b[j];
      for (int k = 0; k < p; ++k) gradient += H(j,k)*beta0[k];
      const double derivative = scad_derivative_one(beta0[j],lambda,gamma);
      if (beta0[j] != 0.0)
        kkt_active = std::max(kkt_active,std::fabs(gradient+derivative*(beta0[j]>0.0?1.0:-1.0)));
      else kkt_inactive = std::max(kkt_inactive,std::max(0.0,std::fabs(gradient)-lambda));
    }
  };
  auto ridge_objective = [&](double q, const NumericVector& beta) {
    double squared = 0.0;
    for (int j = 0; j < p; ++j) squared += beta[j]*beta[j];
    return q+rho_iter*squared/2.0;
  };
  double old_q = original_scad_objective(H,b,beta0,lambda,gamma,objective_constant);
  double old_qr = ridge_objective(old_q,beta0);
  if (!std::isfinite(old_q) || !std::isfinite(old_qr))
    return result(false,0,"Non-finite initial SCAD objective.");
  objective_history.push_back(old_q);
  ridge_objective_history.push_back(old_qr);
  update_kkt();
  for (int iteration = 1; iteration <= max_iter; ++iteration) {
    for (int j = 0; j < p; ++j)
      D[j] = scad_derivative_one(beta0[j],lambda,gamma)/std::max(std::fabs(beta0[j]),eps_lqa);
    double residual;
    bool solved;
    NumericVector candidate = solve_lqa_system(H,D,rho_iter,b,residual,solved);
    if (!solved) return result(false,iteration,"C++ linear solve failed.");
    linear_residual_max = std::max(linear_residual_max,residual);
    if (!std::isfinite(residual) || residual > linear_solve_tol)
      return result(false,iteration,"Linear-system residual exceeds tolerance.");
    for (int j = 0; j < p; ++j)
      if (std::fabs(candidate[j]) < tol_zero) candidate[j] = 0.0;
    const double q = original_scad_objective(H,b,candidate,lambda,gamma,objective_constant);
    const double qr = ridge_objective(q,candidate);
    if (!std::isfinite(q) || !std::isfinite(qr))
      return result(false,iteration,"Non-finite LQA objective.");
    objective_max_increase = std::max(objective_max_increase,q-old_q);
    ridge_objective_max_increase = std::max(ridge_objective_max_increase,qr-old_qr);
    if (q-old_q > 1e-10*std::max(1.0,std::fabs(old_q))) ++objective_increase_count;
    if (qr-old_qr > 1e-10*std::max(1.0,std::fabs(old_qr))) ++ridge_objective_increase_count;
    objective_history.push_back(q);
    ridge_objective_history.push_back(qr);
    old_q = q;
    old_qr = qr;
    step_size = 0.0;
    for (int j = 0; j < p; ++j) step_size = std::max(step_size,std::fabs(candidate[j]-beta0[j]));
    beta0 = candidate;
    update_kkt();
    if (step_size < tol_lqa && std::isfinite(kkt_active) && std::isfinite(kkt_inactive) &&
        kkt_active <= tol_kkt && kkt_inactive <= tol_kkt) {
      for (int j = 0; j < p; ++j)
        D[j] = scad_derivative_one(beta0[j],lambda,gamma)/std::max(std::fabs(beta0[j]),eps_lqa);
      return result(true,iteration,nullptr);
    }
  }
  return result(false,max_iter,"Iteration limit reached before convergence and KKT acceptance.");
}
