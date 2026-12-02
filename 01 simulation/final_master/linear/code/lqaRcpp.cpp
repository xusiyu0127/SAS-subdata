#include <RcppEigen.h>
#include <algorithm>
#include <cmath>
#include <limits>

using namespace Rcpp;

// [[Rcpp::depends(RcppEigen)]]

namespace {

NumericVector solve_lqa_system(const NumericMatrix& H,
                               const NumericVector& diagonal,
                               double ridge,
                               const NumericVector& b,
                               bool& solved) {
  const int p = H.nrow();
  Eigen::Map<const Eigen::MatrixXd> H_map(H.begin(), p, p);
  Eigen::Map<const Eigen::VectorXd> b_map(b.begin(), p);
  Eigen::MatrixXd A = H_map;
  for (int j = 0; j < p; ++j) {
    A(j, j) += diagonal[j] + ridge;
  }

  Eigen::PartialPivLU<Eigen::MatrixXd> decomposition(A);
  Eigen::VectorXd solution = decomposition.solve(b_map);
  NumericVector answer(p);
  solved = true;
  for (int j = 0; j < p; ++j) {
    answer[j] = solution[j];
    if (!std::isfinite(answer[j])) {
      solved = false;
    }
  }
  return answer;
}

double scad_derivative_one(double beta, double lambda, double gamma) {
  const double abs_beta = std::fabs(beta);
  if (abs_beta <= lambda) {
    return lambda;
  }
  if (abs_beta <= gamma * lambda) {
    return (gamma * lambda - abs_beta) / (gamma - 1.0);
  }
  return 0.0;
}

} // namespace

// The R wrapper computes H, b and the common ridge initialization exactly as
// before.  This routine only moves the repeated LQA loop into compiled code.
// [[Rcpp::export]]
List fit_weighted_scad_lqa_cpp_core(NumericMatrix H,
                                    NumericVector b,
                                    NumericVector beta_init,
                                    double lambda,
                                    double gamma = 3.7,
                                    int max_iter = 300,
                                    double eps_lqa = 1e-6,
                                    double tol_lqa = 1e-5,
                                    double ridge_eps = 1e-4,
                                    double tol_kkt = 1e-4,
                                    double tol_zero = 1e-6) {
  const int p = H.nrow();
  const double infinity = std::numeric_limits<double>::infinity();

  auto failure = [&](const char* reason, int iterations,
                     double kkt_active, double kkt_inactive) {
    return List::create(
      _["beta"] = NumericVector(p, NA_REAL),
      _["scad_weight"] = NumericVector(p, NA_REAL),
      _["success"] = false,
      _["iterations"] = iterations,
      _["kkt_active"] = kkt_active,
      _["kkt_inactive"] = kkt_inactive,
      _["failure_reason"] = reason
    );
  };

  if (H.ncol() != p || b.size() != p || beta_init.size() != p) {
    return failure("Invalid ridge initialization.", 0, infinity, infinity);
  }
  for (int j = 0; j < p; ++j) {
    if (!std::isfinite(beta_init[j])) {
      return failure("Invalid ridge initialization.", 0, infinity, infinity);
    }
  }

  NumericVector beta0 = clone(beta_init);
  NumericVector scad_weight(p);
  NumericVector derivative(p);
  double ridge_used = ridge_eps;
  double kkt_active = infinity;
  double kkt_inactive = infinity;

  for (int lqa_iter = 1; lqa_iter <= max_iter; ++lqa_iter) {
    for (int j = 0; j < p; ++j) {
      derivative[j] = scad_derivative_one(beta0[j], lambda, gamma);
      scad_weight[j] = derivative[j] /
        std::max(std::fabs(beta0[j]), eps_lqa);
    }

    bool solved = false;
    NumericVector beta_new = solve_lqa_system(
      H, scad_weight, ridge_used, b, solved
    );
    if (!solved) {
      // The R wrapper retries this exceptional case with safe_inverse(),
      // including its existing qr.solve() fallback.
      return failure("C++ linear solve failed.", lqa_iter,
                     kkt_active, kkt_inactive);
    }

    double step_size = 0.0;
    for (int j = 0; j < p; ++j) {
      if (std::fabs(beta_new[j]) < tol_zero) {
        beta_new[j] = 0.0;
      }
      step_size = std::max(step_size, std::fabs(beta_new[j] - beta0[j]));
    }
    beta0 = beta_new;

    kkt_active = 0.0;
    kkt_inactive = 0.0;
    for (int j = 0; j < p; ++j) {
      double gradient = -b[j];
      for (int k = 0; k < p; ++k) {
        gradient += H(j, k) * beta0[k];
      }
      derivative[j] = scad_derivative_one(beta0[j], lambda, gamma);
      if (beta0[j] != 0.0) {
        const double sign_beta = beta0[j] > 0.0 ? 1.0 : -1.0;
        kkt_active = std::max(
          kkt_active,
          std::fabs(gradient + derivative[j] * sign_beta)
        );
      } else {
        kkt_inactive = std::max(
          kkt_inactive,
          std::max(0.0, std::fabs(gradient) - lambda)
        );
      }
    }

    if (step_size < tol_lqa &&
        std::isfinite(kkt_active) && std::isfinite(kkt_inactive) &&
        kkt_active <= tol_kkt && kkt_inactive <= tol_kkt) {
      for (int j = 0; j < p; ++j) {
        derivative[j] = scad_derivative_one(beta0[j], lambda, gamma);
        scad_weight[j] = derivative[j] /
          std::max(std::fabs(beta0[j]), eps_lqa);
      }
      return List::create(
        _["beta"] = beta0,
        _["scad_weight"] = scad_weight,
        _["success"] = true,
        _["iterations"] = lqa_iter,
        _["ridge_eps"] = ridge_used,
        _["kkt_active"] = kkt_active,
        _["kkt_inactive"] = kkt_inactive,
        _["failure_reason"] = CharacterVector::create(NA_STRING)
      );
    }

    if (step_size < tol_lqa && ridge_used > 1e-10) {
      ridge_used = std::max(1e-10, ridge_used / 10.0);
    }
  }

  return failure(
    "Iteration limit reached before convergence and KKT acceptance.",
    max_iter, kkt_active, kkt_inactive
  );
}
