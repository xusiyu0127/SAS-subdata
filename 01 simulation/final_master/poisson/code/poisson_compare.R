### Poisson SCAD comparison over second-step sample size r2 or full size n.
### Core solver follows poisson_scad_minimal_check.R.
### X distributions, SAS_A / SAS_L / IBOSS / LEV methods, and saved outputs follow poisson_compare.R.
### Iterations are parallelized following poisson_compare.R.

set.seed(20260529)

library(parallel)
library(Rcpp)

get_script_dir <- function() {
  # Prefer the innermost source()/sys.source() file over an outer Rscript driver.
  frames <- sys.frames()
  for (i in rev(seq_along(frames))) {
    for (key in c("ofile", "file")) {
      candidate <- tryCatch(get0(key, envir = frames[[i]], inherits = FALSE), error = function(e) NULL)
      if (is.character(candidate) && length(candidate) == 1L &&
          !is.na(candidate) && file.exists(candidate) && !dir.exists(candidate)) {
        return(dirname(normalizePath(candidate, winslash = "/", mustWork = TRUE)))
      }
    }
  }
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(file_arg) > 0L) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1L]),
                                 winslash = "/", mustWork = TRUE)))
  }
  # Interactive selection: open the existing .Rproj in this code directory.
  normalizePath(getwd(), winslash = "/", mustWork = TRUE)
}

script_dir <- get_script_dir()
sourceCpp(file.path(script_dir, "lqaRcpp.cpp"))

# label = 0: fixed n, varying r2; label = 1: fixed r1 = r2, varying n.
label <- 0L
if (length(label) != 1L || is.na(label) || !label %in% c(0L, 1L)) {
  stop("label must be 0 or 1.")
}
output_subdir <- if (label == 1L) "fixed_r2_vary_n" else ""
RESULT_DIR <- normalizePath(file.path(script_dir, "..", "data", output_subdir),
                            winslash = "/", mustWork = FALSE)
FIGURE_DIR <- normalizePath(file.path(script_dir, "..", "figure", output_subdir),
                            winslash = "/", mustWork = FALSE)
dir.create(RESULT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIGURE_DIR, recursive = TRUE, showWarnings = FALSE)

### Data and experiment settings. Change these at the top of the file.
# ---- Parameters ----
DATA_SEED <- 20260529
p <- 80
itr.max <- 300
n_seq <- if (label == 0L) 10000L else
  c(5000L, 10000L, 100000L, 500000L)
r1 <- if (label == 0L) 1000L else 2000L
r2_seq <- if (label == 0L) c(400L, 600L, 800L, 1000L, 2000L) else 2000L
n <- n_seq[1L]

DATA_N <- n
DATA_P <- p
DATA_R1 <- r1
ITR_MAX <- itr.max

DATA_BETA_SIGNAL <- c(0.35, -0.30, 0.25, -0.20, 0.15)
DATA_RHO <- 0.3
DATA_SIGNAL_CORR_TYPE <- "ar1"
DATA_ADD_INTERCEPT <- FALSE
DATA_INTERCEPT <- 0
DATA_ETA_WARNING_BOUND <- 8
SAVE_FULL_FIT <- TRUE

# ---- Data generating setup ----
all_noise_types <- c("normal", "uniform")
q_values <- c(5)
noise_types <- c("normal", "uniform")

unknown_noise_types <- setdiff(noise_types, all_noise_types)
if (length(unknown_noise_types) > 0L) {
  stop("Unknown noise type(s): ", paste(unknown_noise_types, collapse = ", "))
}

make_data_cases <- function(q_values, noise_types) {
  unlist(
    lapply(q_values, function(q_value) {
      paste0("q", q_value, "_noise_", noise_types)
    }),
    use.names = FALSE
  )
}

data_cases <- make_data_cases(q_values, noise_types)

initialize_worker <- function(delay, script_dir) {
  Sys.sleep(delay)
  suppressPackageStartupMessages(library(Rcpp))
  sourceCpp(file.path(script_dir, "lqaRcpp.cpp"))
  NULL
}

safe_solve <- function(A, b, ridge) {
  if (!is.null(b)) {
    out <- tryCatch(solve(A, b), error = function(e) NULL)
    if (!is.null(out)) {
      return(out)
    }
    return(qr.solve(A + diag(ridge, nrow(A)), b))
  }

  out <- tryCatch(solve(A), error = function(e) NULL)
  if (!is.null(out)) {
    return(out)
  }
  qr.solve(A + diag(ridge, nrow(A)))
}

poisson_mu <- function(eta, eta_clip) {
  exp(pmax(pmin(eta, eta_clip), -eta_clip))
}

standardize_x <- function(X) {
  center <- colMeans(X)
  scale <- apply(X, 2, sd)
  scale[!is.finite(scale) | scale <= 0] <- 1
  sweep(sweep(X, 2, center, "-"), 2, scale, "/")
}

make_signal_sigma <- function(q, rho = 0.5, type = c("ar1", "equi")) {
  type <- match.arg(type)
  if (type == "ar1") {
    id <- seq_len(q)
    return(outer(id, id, function(i, j) rho ^ abs(i - j)))
  }
  Sigma <- matrix(rho, q, q)
  diag(Sigma) <- 1
  Sigma
}

parse_data_case <- function(data_case) {
  parts <- strsplit(data_case, "_")[[1]]
  q <- as.integer(sub("^q", "", parts[1]))
  if (!is.finite(q) || q <= 0) {
    stop("Cannot parse q from data_case: ", data_case)
  }
  list(q = q, noise_type = paste(parts[-1], collapse = "_"))
}

normalize_noise_type <- function(noise_type) {
  sub("^poisson_", "", sub("^noise_", "", noise_type))
}

make_case_seed <- function(data_case, itr) {
  data_info <- parse_data_case(data_case)
  noise_type <- normalize_noise_type(data_info$noise_type)
  # Keep the seed IDs used by the saved 300-repetition manuscript results.
  noise_id <- unname(c(normal = 1L, uniform = 4L)[noise_type])
  if (is.na(noise_id)) {
    stop("Unknown noise type for seed: ", data_info$noise_type)
  }
  DATA_SEED + data_info$q * 1000000L + noise_id * 100000L + itr
}

generate_poisson_noise_x <- function(n, noise_dim, noise_type) {
  if (noise_dim <= 0) {
    return(matrix(numeric(0), nrow = n, ncol = 0))
  }
  if (noise_type %in% c("noise_normal", "normal")) {
    return(matrix(rnorm(n * noise_dim), nrow = n, ncol = noise_dim))
  }
  if (noise_type %in% c("noise_uniform", "uniform")) {
    return(matrix(runif(n * noise_dim, min = -1, max = 1), nrow = n, ncol = noise_dim))
  }
  stop("Unknown noise_type: ", noise_type)
}

generate_poisson_data <- function(n,
                                  p = DATA_P,
                                  data_case = data_cases[1],
                                  beta_signal = DATA_BETA_SIGNAL,
                                  rho = DATA_RHO,
                                  signal_corr_type = DATA_SIGNAL_CORR_TYPE,
                                  add_intercept = DATA_ADD_INTERCEPT,
                                  intercept = DATA_INTERCEPT,
                                  standardize_design = TRUE,
                                  eta_warning_bound = DATA_ETA_WARNING_BOUND) {
  data_info <- parse_data_case(data_case)
  s <- data_info$q
  if (s > p) {
    stop("q must be <= p for data_case: ", data_case)
  }
  if (length(beta_signal) < s) {
    beta_signal <- rep(beta_signal, length.out = s)
  }

  Sigma_s <- make_signal_sigma(q = s, rho = rho, type = signal_corr_type)
  X_signal <- matrix(rnorm(n * s), n, s) %*% chol(Sigma_s)
  X_noise <- generate_poisson_noise_x(n, noise_dim = p - s, noise_type = data_info$noise_type)
  X_raw <- cbind(X_signal, X_noise)
  X <- if (standardize_design) standardize_x(X_raw) else X_raw
  beta <- c(beta_signal[seq_len(s)], rep(0, p - s))

  if (add_intercept) {
    X_model <- cbind("(Intercept)" = 1, X)
    beta_model <- c(intercept, beta)
  } else {
    X_model <- X
    beta_model <- beta
  }

  eta <- drop(X_model %*% beta_model)
  if (max(abs(eta), na.rm = TRUE) > eta_warning_bound) {
    warning("Large |eta| in generated data. Consider smaller beta_signal.")
  }
  mu <- exp(eta)
  y <- rpois(n, lambda = mu)

  list(
    X = X_model,
    y = y,
    beta = beta_model,
    mu = mu,
    eta = eta,
    q = s,
    data_case = data_case,
    add_intercept = add_intercept
  )
}

scad_derivative <- function(theta_abs, lambda, a) {
  if (lambda < 0) {
    stop("lambda must be nonnegative.")
  }
  out <- numeric(length(theta_abs))
  out[theta_abs <= lambda] <- lambda
  mid <- theta_abs > lambda & theta_abs <= a * lambda
  out[mid] <- (a * lambda - theta_abs[mid]) / (a - 1)
  out
}

make_lambda_grid <- function(X, y, w,
                             nlambda,
                             lambda_min_ratio,
                             lambda_eps,
                             penalize) {
  n <- nrow(X)
  # Match the final linear grid rule using this fit's actual design size.
  if (is.null(lambda_min_ratio)) {
    lambda_min_ratio <- if (n > ncol(X)) 0.001 else 0.05
  }
  if (length(nlambda) != 1L || !is.finite(nlambda) ||
      nlambda < 2L || nlambda != floor(nlambda) ||
      length(lambda_min_ratio) != 1L || !is.finite(lambda_min_ratio) ||
      lambda_min_ratio <= 0 || lambda_min_ratio >= 1) {
    stop("Invalid SCAD lambda grid settings.")
  }
  mu0 <- rep(1, n)
  if (any(!penalize)) {
    # At lambda_max the penalized slopes are zero, while the intercept is free.
    mu0 <- rep(max(sum(w * y) / sum(w), .Machine$double.eps), n)
  }
  score0 <- as.numeric(crossprod(X, w * (y - mu0)) / n)
  score0[!penalize] <- 0
  lambda_max <- max(abs(score0), na.rm = TRUE)
  if (!is.finite(lambda_max) || lambda_max <= 0) {
    lambda_max <- lambda_eps
  }
  lambda_min <- lambda_min_ratio * lambda_max
  exp(seq(log(lambda_max), log(lambda_min), length.out = nlambda))
}

make_poisson_ridge_init <- function(X, y, w,
                                    penalize,
                                    ridge_eps,
                                    max_iter,
                                    tol,
                                    eta_clip,
                                    step_cap,
                                    safe_solve_ridge) {
  p <- ncol(X)
  n <- nrow(X)
  beta <- rep(0, p)
  penalty_diag <- ifelse(penalize, ridge_eps, 0)

  for (iter in seq_len(max_iter)) {
    eta <- drop(X %*% beta)
    mu <- poisson_mu(eta, eta_clip = eta_clip)
    gradient <- as.numeric(crossprod(X, w * (y - mu)) / n) - penalty_diag * beta
    hessian <- crossprod(X, X * (w * mu)) / n + diag(penalty_diag, p)
    step <- as.numeric(safe_solve(hessian, gradient, safe_solve_ridge))
    max_step <- max(abs(step), na.rm = TRUE)
    if (is.finite(max_step) && max_step > step_cap) {
      step <- step * step_cap / max_step
    }
    beta_new <- beta + step
    if (max(abs(beta_new - beta), na.rm = TRUE) < tol) {
      return(beta_new)
    }
    beta <- beta_new
  }
  beta
}

make_failed_poisson_fit <- function(p, reason) {
  list(beta = rep(NA_real_, p), scad_weight = rep(NA_real_, p),
       lambda = NA_real_, best_id = NA_integer_, gcv_min = NA_real_, df = NA_real_,
       converged = FALSE, step_converged = FALSE, kkt_passed = FALSE,
       iterations = 0L, kkt_active = NA_real_, kkt_inactive = NA_real_,
       kkt_unpenalized = NA_real_, ridge_eps = NA_real_, n_valid_lambda = 0L,
       n_sample = 0L, n_unique = 0L, failure_reason = reason,
       diagnostics = data.frame())
}

check_poisson_scad_kkt <- function(X, y, w, beta, lambda, penalize,
                                  gamma = 3.7, tol_kkt = 1e-4) {
  invalid <- list(valid = FALSE, passed = FALSE, active = Inf,
                  inactive = Inf, unpenalized = Inf)
  if (length(beta) != ncol(X) || any(!is.finite(beta))) return(invalid)
  eta <- drop(X %*% beta)
  # Check the original Poisson objective, without eta clipping or numerical ridge.
  mu <- exp(eta)
  if (any(!is.finite(eta)) || any(!is.finite(mu))) return(invalid)
  gradient <- as.numeric(crossprod(X, w * (mu - y)) / nrow(X))
  if (any(!is.finite(gradient))) return(invalid)
  derivative <- scad_derivative(abs(beta), lambda, a = gamma)
  active <- penalize & beta != 0
  inactive <- penalize & beta == 0
  ka <- max(c(0, abs(gradient[active] + derivative[active] * sign(beta[active]))))
  ki <- max(c(0, abs(gradient[inactive]) - lambda))
  ku <- max(c(0, abs(gradient[!penalize])))
  list(valid = TRUE, passed = max(ka, ki, ku) <= tol_kkt,
       active = ka, inactive = ki, unpenalized = ku)
}

fit_weighted_poisson_scad_r <- function(X, y, w,
                                      lambda,
                                      beta_init,
                                      penalize_intercept,
                                      gamma,
                                      max_iter,
                                      tol,
                                      eps_lqa,
                                      ridge_eps,
                                      zero_threshold,
                                      eta_clip,
                                      step_cap,
                                      ridge_init_max_iter,
                                      ridge_init_tol,
                                      safe_solve_ridge,
                                      tol_kkt = 1e-4) {
  n <- nrow(X)
  p <- ncol(X)
  if (length(y) != n || length(w) != n || n < 1L || p < 1L) {
    stop("Nonempty X and matching lengths of y and w are required.")
  }
  if (any(!is.finite(X)) || any(!is.finite(y)) || any(!is.finite(w)) ||
      any(w < 0) || !any(w > 0)) {
    return(make_failed_poisson_fit(p, "Invalid data or weights."))
  }
  penalize <- rep(TRUE, p)
  if (!penalize_intercept && all(abs(X[, 1] - 1) < 1e-12)) {
    penalize[1] <- FALSE
  }
  ridge_used <- ridge_eps
  step_converged <- FALSE
  kkt <- list(valid = FALSE, passed = FALSE, active = Inf,
              inactive = Inf, unpenalized = Inf)
  fail_result <- function(reason, iterations = 0L) {
    ans <- make_failed_poisson_fit(p, reason)
    ans$iterations <- iterations
    ans$step_converged <- step_converged
    ans$kkt_passed <- kkt$passed
    ans$kkt_active <- kkt$active
    ans$kkt_inactive <- kkt$inactive
    ans$kkt_unpenalized <- kkt$unpenalized
    ans$ridge_eps <- ridge_used
    ans
  }
  if (is.null(beta_init)) {
    beta <- tryCatch(make_poisson_ridge_init(
      X = X, y = y, w = w, penalize = penalize,
      ridge_eps = ridge_eps, max_iter = ridge_init_max_iter,
      tol = ridge_init_tol, eta_clip = eta_clip,
      step_cap = step_cap, safe_solve_ridge = safe_solve_ridge
    ), error = function(e) rep(NA_real_, p))
  } else {
    beta <- as.numeric(beta_init)
  }
  if (length(beta) != p || any(!is.finite(beta))) {
    return(fail_result("Invalid ridge initialization."))
  }

  for (iter in seq_len(max_iter)) {
    abs_beta <- abs(beta)
    scad_weight <- scad_derivative(abs_beta, lambda, a = gamma) / pmax(abs_beta, eps_lqa)
    scad_weight[!penalize] <- 0
    penalty_diag <- scad_weight + ifelse(penalize, ridge_used, 0)
    eta <- drop(X %*% beta)
    mu <- poisson_mu(eta, eta_clip = eta_clip)
    gradient <- as.numeric(crossprod(X, w * (y - mu)) / n) - penalty_diag * beta
    hessian <- crossprod(X, X * (w * mu)) / n + diag(penalty_diag, p)
    step <- tryCatch(as.numeric(safe_solve(hessian, gradient, safe_solve_ridge)),
                     error = function(e) rep(NA_real_, p))
    if (length(step) != p || any(!is.finite(step))) {
      return(fail_result("Non-finite LQA update.", iter))
    }
    max_step <- max(abs(step))
    if (max_step > step_cap) step <- step * step_cap / max_step
    beta_new <- beta + step
    beta_new[penalize & abs(beta_new) < zero_threshold] <- 0
    step_converged <- max(abs(beta_new - beta)) < tol
    beta <- beta_new
    kkt <- check_poisson_scad_kkt(X, y, w, beta, lambda, penalize, gamma, tol_kkt)
    if (!kkt$valid) return(fail_result("Non-finite original-objective KKT evaluation.", iter))
    if (step_converged && kkt$passed) {
      scad_weight <- scad_derivative(abs(beta), lambda, a = gamma) / pmax(abs(beta), eps_lqa)
      scad_weight[!penalize] <- 0
      return(list(beta = beta, scad_weight = scad_weight, converged = TRUE,
                  step_converged = TRUE, kkt_passed = TRUE, iterations = iter,
                  kkt_active = kkt$active, kkt_inactive = kkt$inactive,
                  kkt_unpenalized = kkt$unpenalized, ridge_eps = ridge_used,
                  failure_reason = NA_character_))
    }
    # As in the linear solver, reduce a stalled numerical ridge perturbation.
    if (step_converged && ridge_used > 1e-10) {
      ridge_used <- max(1e-10, ridge_used / 10)
    }
  }
  fail_result("Iteration limit reached before convergence and KKT acceptance.", max_iter)
}

fit_weighted_poisson_scad <- function(X, y, w,
                                      lambda,
                                      beta_init,
                                      penalize_intercept,
                                      gamma,
                                      max_iter,
                                      tol,
                                      eps_lqa,
                                      ridge_eps,
                                      zero_threshold,
                                      eta_clip,
                                      step_cap,
                                      ridge_init_max_iter,
                                      ridge_init_tol,
                                      safe_solve_ridge,
                                      tol_kkt = 1e-4) {
  args <- list(
    X = X, y = y, w = w, lambda = lambda, beta_init = beta_init,
    penalize_intercept = penalize_intercept, gamma = gamma,
    max_iter = max_iter, tol = tol, eps_lqa = eps_lqa,
    ridge_eps = ridge_eps, zero_threshold = zero_threshold,
    eta_clip = eta_clip, step_cap = step_cap,
    ridge_init_max_iter = ridge_init_max_iter,
    ridge_init_tol = ridge_init_tol, safe_solve_ridge = safe_solve_ridge,
    tol_kkt = tol_kkt
  )
  use_cpp <- isTRUE(getOption("scad.use_cpp_lqa", TRUE)) &&
    exists("fit_weighted_poisson_scad_cpp_core", mode = "function")
  if (!use_cpp) return(do.call(fit_weighted_poisson_scad_r, args))

  n <- nrow(X)
  p <- ncol(X)
  if (length(y) != n || length(w) != n || n < 1L || p < 1L) {
    stop("Nonempty X and matching lengths of y and w are required.")
  }
  if (any(!is.finite(X)) || any(!is.finite(y)) || any(!is.finite(w)) ||
      any(w < 0) || !any(w > 0)) {
    return(make_failed_poisson_fit(p, "Invalid data or weights."))
  }
  penalize <- rep(TRUE, p)
  if (!penalize_intercept && all(abs(X[, 1] - 1) < 1e-12)) {
    penalize[1] <- FALSE
  }
  if (is.null(beta_init)) {
    beta0 <- tryCatch(make_poisson_ridge_init(
      X = X, y = y, w = w, penalize = penalize,
      ridge_eps = ridge_eps, max_iter = ridge_init_max_iter,
      tol = ridge_init_tol, eta_clip = eta_clip,
      step_cap = step_cap, safe_solve_ridge = safe_solve_ridge
    ), error = function(e) rep(NA_real_, p))
  } else {
    beta0 <- as.numeric(beta_init)
  }
  if (length(beta0) != p || any(!is.finite(beta0))) {
    return(do.call(fit_weighted_poisson_scad_r, args))
  }

  cpp_fit <- tryCatch(fit_weighted_poisson_scad_cpp_core(
    X = X, y = y, w = w, beta_init = beta0, penalize = penalize,
    lambda = lambda, gamma = gamma, max_iter = max_iter,
    tol = tol, eps_lqa = eps_lqa, ridge_eps = ridge_eps,
    zero_threshold = zero_threshold, eta_clip = eta_clip,
    step_cap = step_cap, tol_kkt = tol_kkt
  ), error = function(e) NULL)
  if (is.null(cpp_fit) ||
      identical(cpp_fit$failure_reason, "C++ linear solve failed.")) {
    return(do.call(fit_weighted_poisson_scad_r, args))
  }
  if (identical(cpp_fit$failure_reason,
                "Iteration limit reached before convergence and KKT acceptance.")) {
    cpp_fit$iterations <- max_iter
  }
  cpp_fit
}

poisson_deviance <- function(y, mu, w) {
  log_mu <- log(pmax(mu, 1e-12))
  y_log_ratio <- ifelse(y > 0, y * (log(y) - log_mu), 0)
  2 * sum(w * (y_log_ratio - (y - mu)))
}

select_lambda_gcv <- function(X, y, w,
                              lambda_grid,
                              penalize_intercept,
                              nlambda,
                              lambda_min_ratio,
                              lambda_eps,
                              gamma,
                              active_threshold,
                              use_hat_df,
                              ridge_eps,
                              eta_clip,
                              step_cap,
                              scad_max_iter,
                              scad_tol,
                              eps_lqa,
                              zero_threshold,
                              ridge_init_max_iter,
                              ridge_init_tol,
                              safe_solve_ridge,
                              tol_kkt = 1e-4) {
  n <- nrow(X)
  p <- ncol(X)
  penalize <- rep(TRUE, p)
  if (!penalize_intercept && all(abs(X[, 1] - 1) < 1e-12)) penalize[1] <- FALSE
  if (is.null(lambda_grid)) {
    lambda_grid <- make_lambda_grid(
      X = X, y = y, w = w, nlambda = nlambda,
      lambda_min_ratio = lambda_min_ratio,
      lambda_eps = lambda_eps, penalize = penalize
    )
  }
  if (!length(lambda_grid) || any(!is.finite(lambda_grid)) || any(lambda_grid < 0)) {
    stop("lambda_grid must contain finite nonnegative candidates.")
  }
  gcv <- rep(Inf, length(lambda_grid))
  df <- rep(NA_real_, length(lambda_grid))
  fits <- vector("list", length(lambda_grid))
  diagnostics <- data.frame(
    lambda = lambda_grid, accepted = FALSE, iterations = 0L,
    step_converged = FALSE, kkt_passed = FALSE,
    kkt_active = NA_real_, kkt_inactive = NA_real_, kkt_unpenalized = NA_real_,
    ridge_eps = NA_real_, failure_reason = NA_character_
  )
  fail_result <- function(reason) {
    ans <- make_failed_poisson_fit(p, reason)
    ans$lambda_grid <- lambda_grid
    ans$gcv <- gcv
    ans$df <- df
    ans$diagnostics <- diagnostics
    ans
  }
  beta_init <- tryCatch(make_poisson_ridge_init(
    X = X, y = y, w = w, penalize = penalize,
    ridge_eps = ridge_eps, max_iter = ridge_init_max_iter,
    tol = ridge_init_tol, eta_clip = eta_clip,
    step_cap = step_cap, safe_solve_ridge = safe_solve_ridge
  ), error = function(e) rep(NA_real_, p))
  if (length(beta_init) != p || any(!is.finite(beta_init))) {
    diagnostics$failure_reason <- "Invalid ridge initialization."
    return(fail_result("Invalid ridge initialization."))
  }

  for (k in seq_along(lambda_grid)) {
    fit <- tryCatch(fit_weighted_poisson_scad(
      X = X, y = y, w = w, lambda = lambda_grid[k],
      beta_init = beta_init, penalize_intercept = penalize_intercept,
      gamma = gamma, max_iter = scad_max_iter, tol = scad_tol,
      eps_lqa = eps_lqa, ridge_eps = ridge_eps,
      zero_threshold = zero_threshold, eta_clip = eta_clip,
      step_cap = step_cap, ridge_init_max_iter = ridge_init_max_iter,
      ridge_init_tol = ridge_init_tol, safe_solve_ridge = safe_solve_ridge,
      tol_kkt = tol_kkt
    ), error = function(e) make_failed_poisson_fit(p, conditionMessage(e)))
    for (nm in c("iterations", "step_converged", "kkt_passed", "kkt_active",
                 "kkt_inactive", "kkt_unpenalized", "ridge_eps", "failure_reason")) {
      diagnostics[k, nm] <- fit[[nm]]
    }
    if (!isTRUE(fit$converged) || !isTRUE(fit$kkt_passed) ||
        !isTRUE(fit$step_converged) || any(!is.finite(fit$beta))) next

    beta_hat <- fit$beta
    # Use the original mean for GCV, matching the objective checked by KKT.
    mu_hat <- exp(drop(X %*% beta_hat))
    if (any(!is.finite(mu_hat))) {
      diagnostics$failure_reason[k] <- "Non-finite fitted Poisson mean."
      next
    }
    if (use_hat_df) {
      penalty_diag <- fit$scad_weight + ifelse(penalize, fit$ridge_eps, 0)
      H <- crossprod(X, X * (w * mu_hat)) / n
      A <- H + diag(penalty_diag, p)
      A_inv <- tryCatch(safe_solve(A, NULL, safe_solve_ridge), error = function(e) NULL)
      if (is.null(A_inv) || any(!is.finite(A_inv))) {
        diagnostics$failure_reason[k] <- "Cannot evaluate the GCV Hessian inverse."
        next
      }
      df_k <- sum(H * t(A_inv))
    } else {
      df_k <- sum(abs(beta_hat) > active_threshold)
    }
    dev <- poisson_deviance(y, mu_hat, w) / n
    denom <- (1 - df_k / n) ^ 2
    if (!is.finite(df_k) || df_k < 0 || df_k >= n ||
        !is.finite(dev) || dev < -1e-10 ||
        !is.finite(denom) || denom <= 1e-8) {
      diagnostics$failure_reason[k] <- "Invalid GCV deviance or effective degrees of freedom."
      next
    }
    score <- max(0, dev) / denom
    if (!is.finite(score)) {
      diagnostics$failure_reason[k] <- "Non-finite GCV value."
      next
    }
    gcv[k] <- score
    df[k] <- df_k
    fits[[k]] <- fit
    diagnostics$accepted[k] <- TRUE
    # Failed candidates never supply the next lambda's warm start.
    beta_init <- beta_hat
  }
  if (!any(is.finite(gcv))) {
    return(fail_result("No lambda passed convergence, KKT and GCV checks."))
  }
  best <- which.min(gcv)
  best_fit <- fits[[best]]
  best_fit$lambda <- lambda_grid[best]
  best_fit$lambda_grid <- lambda_grid
  best_fit$gcv <- gcv
  best_fit$df <- df
  best_fit$best_id <- best
  best_fit$n_valid_lambda <- sum(diagnostics$accepted)
  best_fit$diagnostics <- diagnostics
  best_fit
}

sample_uniform <- function(n, r, replace_sampling) {
  idx <- sample.int(n, size = r, replace = replace_sampling)
  list(index = idx, prob = rep(1 / n, n), weight = rep(1, length(idx)), method = "UNIF")
}

sample_iboss <- function(X, r) {
  n <- nrow(X)
  # A constant intercept has no extremes and must not consume an IBOSS axis.
  X_rank <- if (ncol(X) > 0L && all(abs(X[, 1L] - 1) < 1e-12)) {
    X[, -1L, drop = FALSE]
  } else X
  p <- ncol(X_rank)
  if (p == 0L) {
    idx <- sample.int(n, size = r, replace = FALSE)
    return(list(index = idx, prob = rep(NA_real_, n),
                weight = rep(1, r), method = "IBOSS"))
  }
  per_tail <- max(1L, floor(r / (2 * p)))
  idx <- integer(0)
  for (j in seq_len(p)) {
    ord <- order(X_rank[, j])
    idx <- c(idx, head(ord, per_tail), tail(ord, per_tail))
  }
  idx <- unique(idx)
  if (length(idx) > r) {
    idx <- idx[seq_len(r)]
  }
  if (length(idx) < r) {
    idx <- c(idx, sample(setdiff(seq_len(n), idx), size = r - length(idx), replace = FALSE))
  }
  list(index = idx, prob = rep(NA_real_, n), weight = rep(1, length(idx)), method = "IBOSS")
}

sample_leverage <- function(X, r, alpha_mix, prob_floor, replace_sampling, safe_solve_ridge) {
  if (!isTRUE(replace_sampling)) {
    stop("LEV inverse-probability weights require sampling with replacement.")
  }
  n <- nrow(X)
  XtX_inv <- safe_solve(crossprod(X), NULL, safe_solve_ridge)
  lev <- rowSums((X %*% XtX_inv) * X)
  prob <- pmax(lev, prob_floor)
  prob <- prob / sum(prob)
  prob <- (1 - alpha_mix) * prob + alpha_mix / n
  prob <- prob / sum(prob)
  idx <- sample.int(n, size = r, replace = replace_sampling, prob = prob)
  weight <- 1 / (n * prob[idx])
  list(index = idx, prob = prob, weight = weight, method = "LEV")
}

# SAS-L probability: |y_i - mu_i| * ||x_{i,S}|| (without J_S^{-1}).
make_sas_l_probability <- function(X, y, beta_pilot,
                                selected_vars,
                                alpha_mix,
                                eta_clip,
                                prob_floor) {
  n <- nrow(X)
  if (length(selected_vars) == 0) {
    return(rep(1 / n, n))
  }
  pilot_design <- X[, selected_vars, drop = FALSE]
  # Use the complete pilot estimate for residuals; support thresholding only
  # determines the coordinates used in the sampling norm.
  eta <- drop(X %*% beta_pilot)
  mu <- poisson_mu(eta, eta_clip = eta_clip)
  score_size <- abs(y - mu) * sqrt(rowSums(pilot_design ^ 2))
  prob <- pmax(score_size, prob_floor)
  prob <- prob / sum(prob)
  prob <- (1 - alpha_mix) * prob + alpha_mix / n
  prob / sum(prob)
}

# SAS-A probability: |y_i - mu_i| * ||J_S^{-1} x_{i,S}||.
make_sas_a_probability <- function(X, y, beta_pilot,
                                  selected_vars,
                                  alpha_mix,
                                  eta_clip,
                                  prob_floor,
                                  safe_solve_ridge,
                                  pilot_index) {
  n <- nrow(X)
  if (length(selected_vars) == 0) {
    return(rep(1 / n, n))
  }
  pilot_design <- X[, selected_vars, drop = FALSE]
  eta <- drop(X %*% beta_pilot)
  mu <- poisson_mu(eta, eta_clip = eta_clip)
  if (length(pilot_index) == 0L || any(!is.finite(pilot_index)) ||
      any(pilot_index < 1 | pilot_index > n | pilot_index != floor(pilot_index))) {
    stop("SAS-A requires valid first-stage pilot indices.")
  }
  # Hessian uses the original pilot draws; scores below still cover all n rows.
  X_pilot_sel <- pilot_design[pilot_index, , drop = FALSE]
  mu_pilot <- mu[pilot_index]
  J_hat <- crossprod(X_pilot_sel, X_pilot_sel * pmax(mu_pilot, prob_floor)) /
    nrow(X_pilot_sel)
  J_inv <- tryCatch(
    safe_solve(J_hat, NULL, safe_solve_ridge),
    # A repeated/low-rank pilot can trip qr.solve's rank tolerance.
    # Retain the configured numerical ridge and solve this local matrix directly.
    error = function(e) solve(J_hat + diag(safe_solve_ridge, ncol(J_hat)))
  )
  lev_active_j <- sqrt(rowSums((pilot_design %*% J_inv) ^ 2))
  prob <- abs(y - mu) * lev_active_j
  prob <- pmax(prob, prob_floor)
  prob <- prob / sum(prob)
  prob <- (1 - alpha_mix) * prob + alpha_mix / n
  prob / sum(prob)
}

fit_pilot <- function(X, y, control) {
  fit <- select_lambda_gcv(
    X = X, y = y, w = rep(1, nrow(X)), lambda_grid = NULL,
    penalize_intercept = !DATA_ADD_INTERCEPT,
    nlambda = control$nlambda,
    lambda_min_ratio = control$lambda_min_ratio,
    lambda_eps = control$lambda_eps,
    gamma = control$gamma,
    active_threshold = control$active_threshold,
    use_hat_df = control$use_hat_df,
    ridge_eps = control$ridge_eps,
    eta_clip = control$eta_clip,
    step_cap = control$step_cap,
    scad_max_iter = control$scad_max_iter,
    scad_tol = control$scad_tol,
    eps_lqa = control$eps_lqa,
    zero_threshold = control$zero_threshold,
    ridge_init_max_iter = control$ridge_init_max_iter,
    ridge_init_tol = control$ridge_init_tol,
    safe_solve_ridge = control$safe_solve_ridge,
    tol_kkt = control$tol_kkt
  )
  fit$selected_vars <- if (isTRUE(fit$converged)) {
    sort(unique(c(if (DATA_ADD_INTERCEPT) 1L else integer(),
                  which(abs(fit$beta) > control$threshold))))
  } else integer()
  fit$gcv_min <- if (isTRUE(fit$converged)) fit$gcv[fit$best_id] else NA_real_
  fit$df <- if (isTRUE(fit$converged)) fit$df[fit$best_id] else NA_real_
  fit
}

sample_sas_family <- function(X, y, r, r_pilot, method, control,
                              pilot_bundle = NULL) {
  if (!isTRUE(control$replace_sampling)) {
    stop("SAS inverse-probability weights require sampling with replacement.")
  }
  n <- nrow(X)
  if (is.null(pilot_bundle)) {
    idx_pilot <- sample.int(n, size = r_pilot, replace = control$replace_sampling)
    pilot <- fit_pilot(X[idx_pilot, , drop = FALSE], y[idx_pilot], control)
  } else {
    idx_pilot <- pilot_bundle$index
    pilot <- pilot_bundle$fit
  }
  if (!isTRUE(pilot$converged)) {
    return(list(index = integer(), prob = rep(NA_real_, n), weight = numeric(),
                method = method, pilot = pilot, fallback_uniform = FALSE))
  }
  if (method == "SAS_L") {
    prob <- make_sas_l_probability(
      X = X, y = y, beta_pilot = pilot$beta,
      selected_vars = pilot$selected_vars,
      alpha_mix = control$alpha_mix,
      eta_clip = control$eta_clip,
      prob_floor = control$prob_floor
    )
  } else if (method == "SAS_A") {
    prob <- make_sas_a_probability(
      X = X, y = y, beta_pilot = pilot$beta,
      selected_vars = pilot$selected_vars,
      alpha_mix = control$alpha_mix,
      eta_clip = control$eta_clip,
      prob_floor = control$prob_floor,
      safe_solve_ridge = control$safe_solve_ridge,
      pilot_index = idx_pilot
    )
  } else {
    stop("Unknown SAS family method: ", method)
  }

  idx <- sample.int(n, size = r, replace = control$replace_sampling, prob = prob)
  weight <- 1 / (n * prob[idx])
  list(
    index = idx,
    prob = prob,
    weight = weight,
    method = method,
    pilot = pilot,
    fallback_uniform = length(pilot$selected_vars) == 0
  )
}

fit_on_sample <- function(X, y, sample_obj, control, sample_data = NULL) {
  idx <- sample_obj$index
  if (!is.null(sample_obj$failure_reason)) {
    return(make_failed_poisson_fit(ncol(X), sample_obj$failure_reason))
  }
  if (!is.null(sample_obj$pilot) && !isTRUE(sample_obj$pilot$converged)) {
    return(make_failed_poisson_fit(ncol(X),
      paste("Pilot failed:", sample_obj$pilot$failure_reason)))
  }
  # Reuse the same subdata when extraction was timed in the sampling stage.
  if (is.null(sample_data)) {
    sample_data <- list(X = X[idx, , drop = FALSE], y = y[idx])
  }
  fit <- select_lambda_gcv(
    X = sample_data$X,
    y = sample_data$y,
    w = sample_obj$weight,
    lambda_grid = NULL,
    penalize_intercept = !DATA_ADD_INTERCEPT,
    nlambda = control$nlambda,
    lambda_min_ratio = control$lambda_min_ratio,
    lambda_eps = control$lambda_eps,
    gamma = control$gamma,
    active_threshold = control$active_threshold,
    use_hat_df = control$use_hat_df,
    ridge_eps = control$ridge_eps,
    eta_clip = control$eta_clip,
    step_cap = control$step_cap,
    scad_max_iter = control$scad_max_iter,
    scad_tol = control$scad_tol,
    eps_lqa = control$eps_lqa,
    zero_threshold = control$zero_threshold,
    ridge_init_max_iter = control$ridge_init_max_iter,
    ridge_init_tol = control$ridge_init_tol,
    safe_solve_ridge = control$safe_solve_ridge,
    tol_kkt = control$tol_kkt
  )
  # Preserve the exact GCV-selected, KKT-accepted coefficients.
  # control$threshold is used only for support selection and reporting.
  fit$gcv_min <- if (isTRUE(fit$converged)) fit$gcv[fit$best_id] else NA_real_
  fit$df <- if (isTRUE(fit$converged)) fit$df[fit$best_id] else NA_real_
  fit$n_sample <- length(idx)
  fit$n_unique <- length(unique(idx))
  fit
}

summarize_fit <- function(method, fit, beta_true, threshold) {
  valid <- isTRUE(fit$converged) && all(is.finite(fit$beta))
  selected <- which(abs(fit$beta) > threshold)
  true_active <- which(abs(beta_true) > threshold)
  data.frame(
    method = method,
    lambda = fit$lambda,
    gcv_min = fit$gcv_min,
    df = fit$df,
    best_id = fit$best_id,
    converged = valid,
    n_sample = fit$n_sample,
    n_unique = fit$n_unique,
    duplicate_rate = if (fit$n_sample > 0) 1 - fit$n_unique / fit$n_sample else NA_real_,
    mse_beta = if (valid) sum((fit$beta - beta_true) ^ 2) else NA_real_,
    mean_mse_beta = if (valid) mean((fit$beta - beta_true) ^ 2) else NA_real_,
    l2_error = if (valid) sqrt(sum((fit$beta - beta_true) ^ 2)) else NA_real_,
    selected_count = if (valid) length(selected) else NA_integer_,
    true_positive = if (valid) sum(selected %in% true_active) else NA_integer_,
    false_positive = if (valid) sum(!(selected %in% true_active)) else NA_integer_,
    false_negative = if (valid) sum(!(true_active %in% selected)) else NA_integer_
  )
}

make_diag_row <- function(sample_obj, fit, method, control) {
  pilot <- sample_obj$pilot
  has_pilot <- !is.null(pilot)
  prob <- sample_obj$prob
  prob_valid <- length(prob) > 0 && all(is.finite(prob))
  beta_valid <- isTRUE(fit$converged) && all(is.finite(fit$beta))
  data.frame(
    method = method,
    pilot_lambda = if (has_pilot) pilot$lambda else NA_real_,
    pilot_converged = if (has_pilot) pilot$converged else NA,
    pilot_selected_count = if (has_pilot && isTRUE(pilot$converged)) length(pilot$selected_vars) else NA_integer_,
    pilot_gcv_min = if (has_pilot) pilot$gcv_min else NA_real_,
    pilot_df = if (has_pilot) pilot$df else NA_real_,
    fallback_uniform = if (has_pilot) sample_obj$fallback_uniform else NA,
    prob_min = if (prob_valid) min(prob) else NA_real_,
    prob_q01 = if (prob_valid) as.numeric(quantile(prob, 0.01, names = FALSE)) else NA_real_,
    prob_median = if (prob_valid) median(prob) else NA_real_,
    prob_max = if (prob_valid) max(prob) else NA_real_,
    prob_ess = if (prob_valid) 1 / sum(prob ^ 2) else NA_real_,
    sample_unique = fit$n_unique,
    duplicate_rate = if (fit$n_sample > 0) 1 - fit$n_unique / fit$n_sample else NA_real_,
    final_selected_count = if (beta_valid) sum(abs(fit$beta) > control$threshold) else NA_integer_,
    success = isTRUE(fit$converged),
    max_abs_beta = if (beta_valid) max(abs(fit$beta)) else NA_real_,
    design_kappa = NA_real_,
    step_converged = fit$step_converged,
    kkt_passed = fit$kkt_passed,
    kkt_active = fit$kkt_active,
    kkt_inactive = fit$kkt_inactive,
    kkt_unpenalized = fit$kkt_unpenalized,
    iterations = fit$iterations,
    ridge_eps = fit$ridge_eps,
    n_valid_lambda = fit$n_valid_lambda,
    failure_reason = fit$failure_reason,
    pilot_kkt_passed = if (has_pilot) pilot$kkt_passed else NA,
    pilot_kkt_active = if (has_pilot) pilot$kkt_active else NA_real_,
    pilot_kkt_inactive = if (has_pilot) pilot$kkt_inactive else NA_real_,
    pilot_kkt_unpenalized = if (has_pilot) pilot$kkt_unpenalized else NA_real_,
    pilot_n_valid_lambda = if (has_pilot) pilot$n_valid_lambda else NA_integer_,
    pilot_failure_reason = if (has_pilot) pilot$failure_reason else NA_character_
  )
}

calc_active_kappa <- function(X, idx, selected_vars) {
  if (length(selected_vars) == 0) {
    return(NA_real_)
  }
  tryCatch(
    kappa(crossprod(X[idx, selected_vars, drop = FALSE])),
    error = function(e) NA_real_
  )
}

run_one_iteration <- function(n, r2, data_case, itr, control) {
  if (!isTRUE(control$replace_sampling)) {
    stop("LEV and SAS require replace_sampling = TRUE for valid weights.")
  }
  if (r2 > n) {
    stop("r2 must be less than or equal to n. Got r2 = ", r2, ", n = ", n)
  }
  if (control$r_pilot > n) {
    stop("r1 must be less than or equal to n. Got r1 = ", control$r_pilot, ", n = ", n)
  }
  set.seed(make_case_seed(data_case, itr))
  dat <- generate_poisson_data(n = n, data_case = data_case)
  X <- dat$X
  y <- dat$y
  beta_true <- dat$beta

  samples <- list()
  sampling_seconds <- list()
  failed_sample <- function(method, reason, pilot = NULL) {
    list(index = integer(), prob = rep(NA_real_, n), weight = numeric(),
         method = method, pilot = pilot, fallback_uniform = FALSE,
         failure_reason = reason)
  }
  if (SAVE_FULL_FIT) {
    sampling_start <- proc.time()[["elapsed"]]
    samples$FULL <- list(index = seq_len(n), prob = rep(1 / n, n), weight = rep(1, n), method = "FULL")
    sampling_seconds$FULL <- proc.time()[["elapsed"]] - sampling_start
  }
  sampling_start <- proc.time()[["elapsed"]]
  samples$UNIF <- sample_uniform(n, r2, control$replace_sampling)
  sampling_seconds$UNIF <- proc.time()[["elapsed"]] - sampling_start
  sampling_start <- proc.time()[["elapsed"]]
  samples$IBOSS <- sample_iboss(X, r2)
  sampling_seconds$IBOSS <- proc.time()[["elapsed"]] - sampling_start
  sampling_start <- proc.time()[["elapsed"]]
  samples$LEV <- tryCatch(
    sample_leverage(
      X = X, r = r2, alpha_mix = control$alpha_mix,
      prob_floor = control$prob_floor,
      replace_sampling = control$replace_sampling,
      safe_solve_ridge = control$safe_solve_ridge
    ),
    error = function(e) failed_sample("LEV", conditionMessage(e))
  )
  sampling_seconds$LEV <- proc.time()[["elapsed"]] - sampling_start

  # Use one uniform pilot for both SAS variants, as in the final linear code.
  pilot_sampling_start <- proc.time()[["elapsed"]]
  idx_pilot <- sample.int(n, size = control$r_pilot,
                          replace = control$replace_sampling)
  pilot_data <- tryCatch(
    list(X = X[idx_pilot, , drop = FALSE], y = y[idx_pilot]),
    error = function(e) e
  )
  pilot_sampling_seconds <- proc.time()[["elapsed"]] - pilot_sampling_start
  pilot_fit_start <- proc.time()[["elapsed"]]
  pilot <- tryCatch({
    if (inherits(pilot_data, "error")) stop(pilot_data)
    fit_pilot(pilot_data$X, pilot_data$y, control)
  },
    error = function(e) {
      failed <- make_failed_poisson_fit(ncol(X), conditionMessage(e))
      failed$selected_vars <- integer()
      failed
    }
  )
  pilot_fit_seconds <- proc.time()[["elapsed"]] - pilot_fit_start
  pilot_bundle <- list(index = idx_pilot, fit = pilot)
  # As in linear: pilot sampling belongs to sampling_time, pilot fitting to fit_time.
  # Each SAS method includes the full shared pilot cost in its standalone time.
  sampling_start <- proc.time()[["elapsed"]]
  samples[["SAS_L"]] <- tryCatch(
    sample_sas_family(
      X, y, r2, control$r_pilot, "SAS_L", control, pilot_bundle
    ),
    error = function(e) failed_sample("SAS_L", conditionMessage(e), pilot)
  )
  sampling_seconds$SAS_L <- pilot_sampling_seconds +
    proc.time()[["elapsed"]] - sampling_start
  sampling_start <- proc.time()[["elapsed"]]
  samples[["SAS_A"]] <- tryCatch(
    sample_sas_family(
      X, y, r2, control$r_pilot, "SAS_A", control, pilot_bundle
    ),
    error = function(e) failed_sample("SAS_A", conditionMessage(e), pilot)
  )
  sampling_seconds$SAS_A <- pilot_sampling_seconds +
    proc.time()[["elapsed"]] - sampling_start

  summary_rows <- list()
  diag_rows <- list()
  beta_rows <- list()
  for (method in names(samples)) {
    # Subdata extraction is part of sampling, matching the linear timing boundary.
    sample_obj <- samples[[method]]
    sample_data <- NULL
    extraction_seconds <- 0
    if (is.null(sample_obj$failure_reason) &&
        (is.null(sample_obj$pilot) || isTRUE(sample_obj$pilot$converged))) {
      extraction_start <- proc.time()[["elapsed"]]
      sample_data <- tryCatch(
        list(X = X[sample_obj$index, , drop = FALSE], y = y[sample_obj$index]),
        error = function(e) e
      )
      extraction_seconds <- proc.time()[["elapsed"]] - extraction_start
    }
    sampling_seconds[[method]] <- sampling_seconds[[method]] + extraction_seconds
    t0 <- proc.time()[["elapsed"]]
    fit <- tryCatch({
      if (inherits(sample_data, "error")) stop(sample_data)
      fit_on_sample(X, y, sample_obj, control, sample_data = sample_data)
    },
      error = function(e) {
        failed <- make_failed_poisson_fit(length(beta_true), conditionMessage(e))
        failed$n_sample <- length(samples[[method]]$index)
        failed$n_unique <- length(unique(samples[[method]]$index))
        failed
      }
    )
    fit_seconds <- proc.time()[["elapsed"]] - t0
    is_sas <- method %in% c("SAS_A", "SAS_L")
    method_pilot_sampling <- if (is_sas) pilot_sampling_seconds else 0
    method_pilot_fit <- if (is_sas) pilot_fit_seconds else 0
    fitting_seconds <- method_pilot_fit + fit_seconds
    summary_row <- summarize_fit(method, fit, beta_true, control$threshold)
    summary_row$sampling_time <- sampling_seconds[[method]]
    summary_row$fit_time <- fitting_seconds
    summary_row$time <- sampling_seconds[[method]] + fitting_seconds
    summary_rows[[method]] <- summary_row
    diag_row <- make_diag_row(samples[[method]], fit, method, control)
    diag_row$sampling_time <- sampling_seconds[[method]]
    diag_row$fit_time <- fitting_seconds
    # Save components without changing the summary/iteration CSV schemas.
    diag_row$pilot_sampling_time <- method_pilot_sampling
    diag_row$pilot_fit_time <- method_pilot_fit
    diag_row$selection_time <- sampling_seconds[[method]] - method_pilot_sampling
    diag_row$final_fit_time <- fit_seconds
    if (is_sas) {
      diag_row$design_kappa <- calc_active_kappa(X, samples[[method]]$index, samples[[method]]$pilot$selected_vars)
    }
    diag_rows[[method]] <- diag_row
    beta_rows[[method]] <- data.frame(
      variable = seq_along(beta_true),
      beta_true = beta_true,
      beta_hat = fit$beta,
      method = method
    )
  }

  summary_df <- do.call(rbind, summary_rows)
  diag_df <- do.call(rbind, diag_rows)
  beta_df <- do.call(rbind, beta_rows)
  # Reorder serialized rows only; the computation above remains SAS-L then SAS-A.
  output_method_order <- c("FULL", "UNIF", "IBOSS", "LEV", "SAS_A", "SAS_L")
  summary_df <- summary_df[order(match(summary_df$method, output_method_order)), , drop = FALSE]
  diag_df <- diag_df[order(match(diag_df$method, output_method_order)), , drop = FALSE]
  beta_df <- beta_df[order(match(beta_df$method, output_method_order)), , drop = FALSE]
  summary_df$n <- n
  summary_df$r <- r2
  summary_df$r1 <- control$r_pilot
  summary_df$r2 <- r2
  summary_df$data_case <- data_case
  summary_df$iteration <- itr
  diag_df$n <- n
  diag_df$r <- r2
  diag_df$r1 <- control$r_pilot
  diag_df$r2 <- r2
  diag_df$data_case <- data_case
  diag_df$iteration <- itr
  beta_df$n <- n
  beta_df$r <- r2
  beta_df$r1 <- control$r_pilot
  beta_df$r2 <- r2
  beta_df$data_case <- data_case
  beta_df$iteration <- itr

  list(summary = summary_df, diagnostics = diag_df, beta_table = beta_df)
}

run_r_experiment <- function(r2, data_case, control, cl = NULL, n = DATA_N) {
  cat(sprintf("\n--- Running r1 = %d, r2 = %d, n = %d ---\n", control$r_pilot, r2, n))
  pb <- txtProgressBar(max = ITR_MAX, style = 3)
  on.exit(close(pb), add = TRUE)
  results <- vector("list", ITR_MAX)

  if (!is.null(cl) && length(cl) > 0L) {
    export_names <- c(
        "DATA_SEED", "DATA_P", "DATA_BETA_SIGNAL", "DATA_RHO", "data_cases",
        "DATA_SIGNAL_CORR_TYPE", "DATA_ADD_INTERCEPT", "DATA_INTERCEPT",
        "DATA_ETA_WARNING_BOUND", "SAVE_FULL_FIT", "all_noise_types",
        "safe_solve", "poisson_mu", "standardize_x", "make_signal_sigma",
        "parse_data_case", "normalize_noise_type", "make_case_seed",
        "generate_poisson_noise_x", "generate_poisson_data",
        "scad_derivative", "make_lambda_grid", "make_poisson_ridge_init",
        "fit_weighted_poisson_scad_r", "fit_weighted_poisson_scad",
        "poisson_deviance", "select_lambda_gcv",
        "make_failed_poisson_fit", "check_poisson_scad_kkt",
        "sample_uniform", "sample_iboss", "sample_leverage",
        "make_sas_l_probability", "make_sas_a_probability", "fit_pilot",
        "sample_sas_family", "fit_on_sample", "summarize_fit",
        "make_diag_row", "calc_active_kappa", "run_one_iteration"
      )
    clusterExport(cl, varlist = export_names,
                   envir = environment(run_one_iteration))
    # Local sourcing must use the caller's settings; worker functions must
    # resolve the C++ pointer compiled in that worker, not a serialized pointer.
    invisible(clusterCall(
      cl,
      function(export_names, use_cpp) {
        for (nm in export_names) {
          value <- get(nm, envir = globalenv(), inherits = FALSE)
          if (is.function(value)) {
            environment(value) <- globalenv()
            assign(nm, value, envir = globalenv())
          }
        }
        options(scad.use_cpp_lqa = use_cpp)
        NULL
      },
      export_names, getOption("scad.use_cpp_lqa", TRUE)
    ))
    worker_run <- function(...) run_one_iteration(...)
    environment(worker_run) <- globalenv()

    next_itr <- 1L
    initial_jobs <- min(length(cl), ITR_MAX)

    for (worker in seq_len(initial_jobs)) {
      parallel:::sendCall(
        cl[[worker]],
        worker_run,
        list(n = n, r2 = r2, data_case = data_case, itr = next_itr, control = control),
        tag = next_itr
      )
      next_itr <- next_itr + 1L
    }

    completed <- 0L
    while (completed < ITR_MAX) {
      ans <- parallel:::recvOneResult(cl)
      results[[ans$tag]] <- ans$value
      completed <- completed + 1L
      setTxtProgressBar(pb, completed)

      if (next_itr <= ITR_MAX) {
        parallel:::sendCall(
          cl[[ans$node]],
          worker_run,
          list(n = n, r2 = r2, data_case = data_case, itr = next_itr, control = control),
          tag = next_itr
        )
        next_itr <- next_itr + 1L
      }
    }
  } else {
    for (itr in seq_len(ITR_MAX)) {
      results[[itr]] <- run_one_iteration(n = n, r2 = r2, data_case = data_case, itr = itr, control = control)
      setTxtProgressBar(pb, itr)
    }
  }

  list(
    summary = do.call(rbind, lapply(results, `[[`, "summary")),
    diagnostics = do.call(rbind, lapply(results, `[[`, "diagnostics")),
    beta_table = do.call(rbind, lapply(results, `[[`, "beta_table"))
  )
}

summarize_experiment <- function(iter_summary) {
  method_order <- c("UNIF", "SAS_A", "SAS_L", "IBOSS", "LEV", "FULL")
  method_order <- method_order[method_order %in% unique(iter_summary$method)]
  groups <- unique(iter_summary[, c("data_case", "n", "r1", "r2"),
                                drop = FALSE])
  groups <- groups[order(groups$data_case, groups$n, groups$r1,
                         groups$r2), , drop = FALSE]
  safe_mean <- function(x) {
    if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
  }

  rows <- lapply(seq_len(nrow(groups)), function(i) {
    data_case_value <- groups$data_case[i]
    n_value <- groups$n[i]
    r1_value <- groups$r1[i]
    r2_value <- groups$r2[i]
    df_r2 <- iter_summary[iter_summary$data_case == data_case_value &
                            iter_summary$n == n_value &
                            iter_summary$r1 == r1_value &
                            iter_summary$r2 == r2_value, , drop = FALSE]
    row <- data.frame(
      data_case = df_r2$data_case[1],
      n = df_r2$n[1],
      r1 = df_r2$r1[1],
      r2 = r2_value,
      r = r2_value
    )

    for (method in method_order) {
      df_method <- df_r2[df_r2$method == method, , drop = FALSE]
      valid <- !is.na(df_method$converged) & df_method$converged
      row[[paste0("mse_", method)]] <- safe_mean(df_method$mse_beta[valid])
      row[[paste0("success_", method)]] <- mean(valid)
      row[[paste0("n_success_", method)]] <- sum(valid)
      row[[paste0("n_failed_", method)]] <- sum(!valid)
      row[[paste0("time_", method)]] <- safe_mean(df_method$time)
      row[[paste0("sampling_time_", method)]] <- safe_mean(df_method$sampling_time)
      row[[paste0("fit_time_", method)]] <- safe_mean(df_method$fit_time)
      row[[paste0("n_", method)]] <- safe_mean(df_method$n_sample)
      row[[paste0("n_unique_", method)]] <- safe_mean(df_method$n_unique)
      row[[paste0("duplicate_rate_", method)]] <- safe_mean(df_method$duplicate_rate)
    }

    row
  })

  do.call(rbind, rows)
}

make_iter_summary <- function(iter_summary) {
  data.frame(
    data_case = iter_summary$data_case,
    n = iter_summary$n,
    r1 = iter_summary$r1,
    r2 = iter_summary$r2,
    r = iter_summary$r,
    iteration = iter_summary$iteration,
    Method = iter_summary$method,
    mse = iter_summary$mse_beta,
    success = iter_summary$converged,
    time = iter_summary$time,
    sampling_time = iter_summary$sampling_time,
    fit_time = iter_summary$fit_time,
    n_sample = iter_summary$n_sample,
    n_unique = iter_summary$n_unique,
    duplicate_rate = iter_summary$duplicate_rate,
    stringsAsFactors = FALSE
  )
}

write_outputs <- function(data_case, summary_all, iter_summary, diagnostics_all, beta_all, output_dir) {
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  safe_name <- gsub("[^A-Za-z0-9_]+", "_", data_case)
  write.csv(
    summary_all,
    file.path(output_dir, paste0("poisson_compare_r_summary_", safe_name, ".csv")),
    row.names = FALSE
  )
  write.csv(
    iter_summary,
    file.path(output_dir, paste0("poisson_compare_r_iter_summary_", safe_name, ".csv")),
    row.names = FALSE
  )
  write.csv(
    diagnostics_all,
    file.path(output_dir, paste0("poisson_compare_r_diagnostics_", safe_name, ".csv")),
    row.names = FALSE
  )
  write.csv(
    beta_all,
    file.path(output_dir, paste0("poisson_compare_r_beta_table_", safe_name, ".csv")),
    row.names = FALSE
  )
}

run_experiment <- function(
    nlambda = 100L,
    lambda_min_ratio = NULL,
    lambda_eps = 1e-8,
    gamma = 3.7,
    active_threshold = 1e-5,
    use_hat_df = TRUE,
    ridge_eps = 1e-4,
    eta_clip = 20,
    step_cap = 5,
    scad_max_iter = 300,
    scad_tol = 1e-5,
    eps_lqa = 1e-6,
    zero_threshold = 1e-6,
    ridge_init_max_iter = 30,
    ridge_init_tol = 1e-6,
    safe_solve_ridge = 1e-8,
    threshold = 1e-2,
    r_pilot = DATA_R1,
    alpha_mix = 0.5,
    replace_sampling = TRUE,
    prob_floor = 1e-8,
    output_dir = NULL,
    tol_kkt = 1e-4,
    figure_dir = NULL) {
  if (length(label) != 1L || is.na(label) || !label %in% c(0L, 1L)) {
    stop("label must be 0 or 1.")
  }
  if (!isTRUE(replace_sampling)) {
    stop("LEV and SAS require replace_sampling = TRUE for valid weights.")
  }
  if (length(alpha_mix) != 1L || !is.finite(alpha_mix) ||
      alpha_mix < 0 || alpha_mix > 1 ||
      length(prob_floor) != 1L || !is.finite(prob_floor) || prob_floor <= 0) {
    stop("alpha_mix must be in [0, 1] and prob_floor must be positive.")
  }
  if (length(r_pilot) != 1L || !is.finite(r_pilot) || r_pilot < 1L ||
      r_pilot != floor(r_pilot) ||
      (label == 0L && length(n_seq) != 1L) ||
      (label == 1L && length(r2_seq) != 1L)) {
    stop("Invalid r1 or experiment grid for the selected label.")
  }
  experiment_grid <- if (label == 0L) {
    data.frame(n = rep(n_seq[1L], length(r2_seq)), r2 = r2_seq)
  } else {
    data.frame(n = n_seq, r2 = rep(r2_seq[1L], length(n_seq)))
  }
  if (nrow(experiment_grid) == 0L ||
      any(!is.finite(as.matrix(experiment_grid))) ||
      any(as.matrix(experiment_grid) != floor(as.matrix(experiment_grid))) ||
      any(experiment_grid$n < 1L) || any(experiment_grid$r2 < 1L) ||
      any(experiment_grid$r2 > experiment_grid$n) ||
      any(r_pilot > experiment_grid$n)) {
    stop("Every configuration requires 1 <= r1, r2 <= n.")
  }
  if (label == 1L && r_pilot != r2_seq[1L]) {
    stop("For label = 1, r1 must equal the fixed r2.")
  }
  run_subdir <- if (label == 1L) "fixed_r2_vary_n" else ""
  if (is.null(output_dir)) output_dir <- file.path(script_dir, "..", "data", run_subdir)
  if (is.null(figure_dir)) figure_dir <- file.path(script_dir, "..", "figure", run_subdir)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
  output_dir <- normalizePath(output_dir, winslash = "/", mustWork = TRUE)
  figure_dir <- normalizePath(figure_dir, winslash = "/", mustWork = TRUE)
  control <- list(
    nlambda = nlambda,
    lambda_min_ratio = lambda_min_ratio,
    lambda_eps = lambda_eps,
    gamma = gamma,
    active_threshold = active_threshold,
    use_hat_df = use_hat_df,
    ridge_eps = ridge_eps,
    eta_clip = eta_clip,
    step_cap = step_cap,
    scad_max_iter = scad_max_iter,
    scad_tol = scad_tol,
    tol_kkt = tol_kkt,
    eps_lqa = eps_lqa,
    zero_threshold = zero_threshold,
    ridge_init_max_iter = ridge_init_max_iter,
    ridge_init_tol = ridge_init_tol,
    safe_solve_ridge = safe_solve_ridge,
    threshold = threshold,
    r_pilot = r_pilot,
    alpha_mix = alpha_mix,
    replace_sampling = replace_sampling,
    prob_floor = prob_floor
  )

  num_cores <- 20L
  cat(sprintf("Running %d iterations per configuration with %d worker(s).\n",
              ITR_MAX, num_cores))

  cl <- NULL
  if (num_cores > 1L) {
    cl <- makeCluster(num_cores)
    on.exit(stopCluster(cl), add = TRUE)

    invisible(clusterMap(
      cl,
      fun = initialize_worker,
      delay = seq(0, by = 0.5, length.out = num_cores),
      MoreArgs = list(script_dir = script_dir)
    ))
  }

  all_results <- list()
  for (data_case in data_cases) {
    cat("\n============================================================\n")
    cat("Running data_case:", data_case, "\n")
    cat("label:", label, "\n")
    cat("n values:", paste(experiment_grid$n, collapse = ", "), "\n")
    cat("r1:", r_pilot, "\n")
    cat("r2 values:", paste(experiment_grid$r2, collapse = ", "), "\n")
    cat("Iterations per configuration:", ITR_MAX, "\n")
    cat("============================================================\n")

    case_summary <- list()
    case_diag <- list()
    case_beta <- list()
    for (k in seq_len(nrow(experiment_grid))) {
      current_n <- experiment_grid$n[k]
      current_r2 <- experiment_grid$r2[k]
      ans <- run_r_experiment(r2 = current_r2, data_case = data_case,
                              control = control, cl = cl, n = current_n)
      case_summary[[k]] <- ans$summary
      case_diag[[k]] <- ans$diagnostics
      case_beta[[k]] <- ans$beta_table
    }

    detailed_iter_summary <- do.call(rbind, case_summary)
    diagnostics_all <- do.call(rbind, case_diag)
    beta_all <- do.call(rbind, case_beta)
    summary_all <- summarize_experiment(detailed_iter_summary)
    iter_summary <- make_iter_summary(detailed_iter_summary)
    write_outputs(data_case, summary_all, iter_summary, diagnostics_all, beta_all, output_dir)
    all_results[[data_case]] <- list(
      summary = summary_all,
      iter_summary = iter_summary,
      detailed_iter_summary = detailed_iter_summary,
      diagnostics = diagnostics_all,
      beta_table = beta_all
    )

    cat("\nCompleted data_case:", data_case, "\n")
    print(summary_all)
  }

  plot_shared_script <- file.path(script_dir, "plot_mse_boxplot_shared.R")
  if (!file.exists(plot_shared_script)) {
    stop("Missing plotting script: ", plot_shared_script)
  }
  source(plot_shared_script, local = TRUE)
  plot_x_var <- if (label == 1L) "n" else "r2"

  for (q_value in q_values) {
    output_layout <- paste0("1x", length(noise_types))
    output_name <- paste0(
      "poisson_compare_r_log_mse_boxplot_q",
      q_value,
      "_",
      output_layout,
      "_formatted"
    )
    if (
      length(q_values) == 1L &&
        q_value == 5L &&
        identical(noise_types, c("normal", "uniform"))
    ) {
      output_name <- "poisson_compare_r_log_mse_boxplot_1x2_formatted"
    }

    save_composite(
      q_values = q_value,
      ncol = length(noise_types),
      nrow = 1,
      show_q = FALSE,
      output_name = output_name,
      output_width = 10,
      output_height = 4.8,
      distribution_order = noise_types,
      data_dir = output_dir,
      output_dir = figure_dir,
      x_var = plot_x_var
    )
  }

  invisible(all_results)
}

{
  tb <- Sys.time()
  result <- run_experiment()
  cat(sprintf("\nTotal elapsed time: %.2f seconds\n", as.numeric(difftime(Sys.time(), tb, units = "secs"))))
}
