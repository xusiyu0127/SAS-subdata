#include <RcppEigen.h>
#include <algorithm>
#include <cmath>
#include <limits>

// [[Rcpp::depends(RcppEigen)]]

namespace {

double scad_derivative_one(double beta, double lambda, double gamma) {
  const double magnitude = std::fabs(beta);
  if (magnitude <= lambda) return lambda;
  if (magnitude <= gamma * lambda) {
    return (gamma * lambda - magnitude) / (gamma - 1.0);
  }
  return 0.0;
}

} // namespace

// Keep Poisson's IRLS, clipping, step cap, intercept handling, and original
// objective KKT check in the same iteration order as the R reference.
// [[Rcpp::export]]
Rcpp::List fit_weighted_poisson_scad_cpp_core(
    const Rcpp::NumericMatrix& X,
    const Rcpp::NumericVector& y,
    const Rcpp::NumericVector& w,
    const Rcpp::NumericVector& beta_init,
    const Rcpp::LogicalVector& penalize,
    double lambda,
    double gamma,
    int max_iter,
    double tol,
    double eps_lqa,
    double ridge_eps,
    double zero_threshold,
    double eta_clip,
    double step_cap,
    double tol_kkt) {
  const int n = X.nrow();
  const int p = X.ncol();
  const double infinity = std::numeric_limits<double>::infinity();
  Eigen::Map<const Eigen::MatrixXd> X_map(X.begin(), n, p);
  Eigen::VectorXd beta(p);
  Eigen::VectorXd scad_weight(p);
  Eigen::VectorXd penalty_diag(p);
  double ridge_used = ridge_eps;
  double kkt_active = infinity;
  double kkt_inactive = infinity;
  double kkt_unpenalized = infinity;
  bool step_converged = false;
  bool kkt_passed = false;

  auto failure = [&](const char* reason, int iterations) {
    return Rcpp::List::create(
      Rcpp::_["beta"] = Rcpp::NumericVector(p, NA_REAL),
      Rcpp::_["scad_weight"] = Rcpp::NumericVector(p, NA_REAL),
      Rcpp::_["lambda"] = NA_REAL,
      Rcpp::_["best_id"] = NA_INTEGER,
      Rcpp::_["gcv_min"] = NA_REAL,
      Rcpp::_["df"] = NA_REAL,
      Rcpp::_["converged"] = false,
      Rcpp::_["step_converged"] = step_converged,
      Rcpp::_["kkt_passed"] = kkt_passed,
      Rcpp::_["iterations"] = iterations,
      Rcpp::_["kkt_active"] = kkt_active,
      Rcpp::_["kkt_inactive"] = kkt_inactive,
      Rcpp::_["kkt_unpenalized"] = kkt_unpenalized,
      Rcpp::_["ridge_eps"] = ridge_used,
      Rcpp::_["n_valid_lambda"] = 0,
      Rcpp::_["n_sample"] = 0,
      Rcpp::_["n_unique"] = 0,
      Rcpp::_["failure_reason"] = reason,
      Rcpp::_["diagnostics"] = Rcpp::DataFrame::create()
    );
  };
  if (n < 1 || p < 1 || y.size() != n || w.size() != n ||
      beta_init.size() != p || penalize.size() != p) {
    return failure("Invalid ridge initialization.", 0);
  }
  beta = Eigen::Map<const Eigen::VectorXd>(beta_init.begin(), p);
  if (!beta.allFinite()) return failure("Invalid ridge initialization.", 0);

  for (int iter = 1; iter <= max_iter; ++iter) {
    for (int j = 0; j < p; ++j) {
      scad_weight[j] = penalize[j] ?
        scad_derivative_one(beta[j], lambda, gamma) /
          std::max(std::fabs(beta[j]), eps_lqa) : 0.0;
      penalty_diag[j] = scad_weight[j] +
        (penalize[j] ? ridge_used : 0.0);
    }

    Eigen::VectorXd eta = X_map * beta;
    Eigen::VectorXd weighted_mu(n);
    Eigen::VectorXd weighted_residual(n);
    for (int i = 0; i < n; ++i) {
      const double mu = std::exp(std::max(-eta_clip, std::min(eta_clip, eta[i])));
      weighted_mu[i] = w[i] * mu;
      weighted_residual[i] = w[i] * (y[i] - mu);
    }
    Eigen::VectorXd gradient =
      (X_map.transpose() * weighted_residual) / n -
      penalty_diag.cwiseProduct(beta);
    Eigen::MatrixXd weighted_X = X_map;
    for (int i = 0; i < n; ++i) weighted_X.row(i) *= weighted_mu[i];
    Eigen::MatrixXd hessian = (X_map.transpose() * weighted_X) / n;
    hessian.diagonal() += penalty_diag;

    Eigen::PartialPivLU<Eigen::MatrixXd> decomposition(hessian);
    Eigen::VectorXd step = decomposition.solve(gradient);
    if (!step.allFinite() ||
        (hessian * step - gradient).norm() >
          1e-7 * std::max(1.0, gradient.norm())) {
      return failure("C++ linear solve failed.", iter);
    }
    const double max_step = step.cwiseAbs().maxCoeff();
    if (max_step > step_cap) step *= step_cap / max_step;
    Eigen::VectorXd beta_new = beta + step;
    for (int j = 0; j < p; ++j) {
      if (penalize[j] && std::fabs(beta_new[j]) < zero_threshold) {
        beta_new[j] = 0.0;
      }
    }
    step_converged = (beta_new - beta).cwiseAbs().maxCoeff() < tol;
    beta = beta_new;

    // The KKT check evaluates the unclipped original Poisson objective.
    eta.noalias() = X_map * beta;
    Eigen::VectorXd weighted_kkt_residual(n);
    bool valid_kkt = true;
    for (int i = 0; i < n; ++i) {
      const double original_mu = std::exp(eta[i]);
      if (!std::isfinite(eta[i]) || !std::isfinite(original_mu)) {
        valid_kkt = false;
        break;
      }
      weighted_kkt_residual[i] = w[i] * (original_mu - y[i]);
    }
    if (!valid_kkt) {
      return failure("Non-finite original-objective KKT evaluation.", iter);
    }
    Eigen::VectorXd kkt_gradient =
      (X_map.transpose() * weighted_kkt_residual) / n;
    if (!kkt_gradient.allFinite()) {
      return failure("Non-finite original-objective KKT evaluation.", iter);
    }
    kkt_active = 0.0;
    kkt_inactive = 0.0;
    kkt_unpenalized = 0.0;
    for (int j = 0; j < p; ++j) {
      if (!penalize[j]) {
        kkt_unpenalized =
          std::max(kkt_unpenalized, std::fabs(kkt_gradient[j]));
      } else if (beta[j] != 0.0) {
        const double sign_beta = beta[j] > 0.0 ? 1.0 : -1.0;
        kkt_active = std::max(
          kkt_active,
          std::fabs(kkt_gradient[j] +
                    scad_derivative_one(beta[j], lambda, gamma) * sign_beta)
        );
      } else {
        kkt_inactive = std::max(
          kkt_inactive, std::max(0.0, std::fabs(kkt_gradient[j]) - lambda)
        );
      }
    }
    kkt_passed = std::max(kkt_active,
      std::max(kkt_inactive, kkt_unpenalized)) <= tol_kkt;
    if (step_converged && kkt_passed) {
      Rcpp::NumericVector answer_beta(p);
      Rcpp::NumericVector answer_weight(p);
      for (int j = 0; j < p; ++j) {
        answer_beta[j] = beta[j];
        answer_weight[j] = penalize[j] ?
          scad_derivative_one(beta[j], lambda, gamma) /
            std::max(std::fabs(beta[j]), eps_lqa) : 0.0;
      }
      return Rcpp::List::create(
        Rcpp::_["beta"] = answer_beta,
        Rcpp::_["scad_weight"] = answer_weight,
        Rcpp::_["converged"] = true,
        Rcpp::_["step_converged"] = true,
        Rcpp::_["kkt_passed"] = true,
        Rcpp::_["iterations"] = iter,
        Rcpp::_["kkt_active"] = kkt_active,
        Rcpp::_["kkt_inactive"] = kkt_inactive,
        Rcpp::_["kkt_unpenalized"] = kkt_unpenalized,
        Rcpp::_["ridge_eps"] = ridge_used,
        Rcpp::_["failure_reason"] = Rcpp::CharacterVector::create(NA_STRING)
      );
    }
    if (step_converged && ridge_used > 1e-10) {
      ridge_used = std::max(1e-10, ridge_used / 10.0);
    }
  }
  return failure(
    "Iteration limit reached before convergence and KKT acceptance.",
    max_iter
  );
}
