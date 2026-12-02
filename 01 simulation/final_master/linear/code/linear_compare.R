### Comparison: SCAD + SAS_A / SAS_L vs SCAD + UNIF / IBOSS / LEV
### SAS variants share the uniform pilot SCAD step, then use second-step probabilities mixed with uniform sampling.
### SAS_A uses |e_i| * ||J_S^{-1} x_{i,S}||; SAS_L uses |e_i| * ||x_{i,S}||.
set.seed(1)
rm(list = ls())
gc()

library(mvtnorm)
library(Rcpp)
library(ggplot2)
library(parallel)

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

# label = 0: fixed n, varying r2; label = 1: fixed r1 = r2, varying n.
label <- 1L
if (length(label) != 1L || is.na(label) || !label %in% c(0L, 1L)) {
  stop("label must be 0 or 1.")
}
output_subdir <- if (label == 1L) "fixed_r2_vary_n" else ""
RESULT_DIR <- normalizePath(file.path(script_dir, "..", "data", output_subdir), winslash = "/", mustWork = FALSE)
FIGURE_DIR <- normalizePath(file.path(script_dir, "..", "figure", output_subdir), winslash = "/", mustWork = FALSE)
dir.create(RESULT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIGURE_DIR, recursive = TRUE, showWarnings = FALSE)
sourceCpp(file.path(script_dir, "getIdxRcpp.cpp"))
sourceCpp(file.path(script_dir, "lqaRcpp.cpp"))

idx_IBOSS <- function(k, Z, d = ncol(Z)) {
  if (d < 1) {
    return(integer(0))
  }

  r <- max(1L, as.integer(k / d / 2))
  idx <- getIdx_cpp(r, Z[, 1])

  if (d >= 2) {
    for (j in 2:d) {
      tmp <- getIdxR_cpp(r, Z[, j], idx)
      idx <- c(idx, tmp)
    }
  }

  idx
}

# ---- Parameters ----
p <- 500
itr.max <- 300
if (label == 0L) {
  n_seq <- 10000L
  r1 <- 1000L
  r2_seq <- c(400L, 600L, 800L, 1000L, 2000L)
} else {
  n_seq <- c(5000L, 10000L, 100000L, 500000L)
  r1 <- 2000L
  r2_seq <- 2000L
}
n <- n_seq[1L]
n_test <- 100000L
test_chunk_size <- 5000L

tol_zero <- 1e-6

# ---- SCAD tuning controls ----
# Pilot uses a 0.01 lower-bound ratio; final fits use the Dsmooth extension
# based on the actual fitted row and column counts.
scad_gamma <- 3.7
lambda_grid_control <- list(
  pilot = list(nlambda = 100L),
  final = list(nlambda = 100L)
)
sas_uniform_mix <- 0.3

# Primary MSE/MSPE below always use the original penalized SCAD estimate.
# Post-selection refits are retained only as explicitly named diagnostics.
run_post_selection_diagnostic <- TRUE

for (stage in names(lambda_grid_control)) {
  control <- lambda_grid_control[[stage]]
  if (length(control$nlambda) != 1L || is.na(control$nlambda) ||
      control$nlambda < 2L) {
    stop("Invalid lambda grid control for stage: ", stage)
  }
}

# ---- Data generating setup ----
all_noise_types <- c("normal", "lognormal", "t5", "uniform")
# Use c(20L, 40L) to run both retained settings.
q_values <- 40L
noise_types <- all_noise_types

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
# For all cases: epsilon ~ N(0, 1). The first q variables are the true covariates.
# The remaining p - q variables are noise covariates and do not enter the true model.

make_case_seed <- function(data_case, itr) {
  data_info <- parse_data_case(data_case)
  noise_id <- match(data_info$noise_type, all_noise_types)
  if (is.na(noise_id)) {
    stop("Unknown noise type for seed: ", data_info$noise_type)
  }

  data_info$q * 1000000L + noise_id * 100000L + itr
}

make_test_seed <- function(data_case) {
  data_info <- parse_data_case(data_case)
  noise_id <- match(data_info$noise_type, all_noise_types)
  if (is.na(noise_id)) {
    stop("Unknown noise type for test seed: ", data_info$noise_type)
  }

  data_info$q * 1000000L + noise_id * 100000L + 99999L
}

standardize_linear_data <- function(X_raw, Y_raw, beta_raw) {
  x_center <- colMeans(X_raw)
  x_scale <- apply(X_raw, 2, sd)
  x_scale[!is.finite(x_scale) | x_scale <= 0] <- 1

  y_center <- mean(Y_raw)
  y_scale <- sd(Y_raw)
  if (!is.finite(y_scale) || y_scale <= 0) {
    y_scale <- 1
  }

  X <- sweep(sweep(X_raw, 2, x_center, "-"), 2, x_scale, "/")
  Y <- as.numeric((Y_raw - y_center) / y_scale)
  beta_current <- beta_raw * x_scale / y_scale

  list(
    X = X, Y = Y, beta = beta_current,
    x_center = x_center, x_scale = x_scale,
    y_center = y_center, y_scale = y_scale
  )
}

parse_data_case <- function(data_case) {
  q_match <- regmatches(data_case, regexpr("^q[0-9]+", data_case))
  if (length(q_match) == 0 || q_match == "") {
    stop("Unknown q in data_case: ", data_case)
  }
  q <- as.integer(sub("^q", "", q_match))

  noise_type <- sub("^q[0-9]+_noise_", "", data_case)
  list(q = q, noise_type = noise_type)
}

make_equicorr_sigma <- function(q, rho = 0.5) {
  Sigma <- matrix(rho, q, q)
  diag(Sigma) <- 1
  Sigma
}

generate_noise_X <- function(noise_type, noise_dim, sample_size = n) {
  if (noise_dim <= 0) {
    return(matrix(numeric(0), nrow = sample_size, ncol = 0))
  }

  if (noise_type == "normal") {
    return(matrix(rnorm(sample_size * noise_dim), nrow = sample_size, ncol = noise_dim))
  }

  if (noise_type == "lognormal") {
    return(matrix(exp(rnorm(sample_size * noise_dim)), nrow = sample_size, ncol = noise_dim))
  }

  if (noise_type == "t5") {
    return(matrix(rt(sample_size * noise_dim, df = 5), nrow = sample_size, ncol = noise_dim))
  }

  if (noise_type == "uniform") {
    return(matrix(
      runif(sample_size * noise_dim, min = -1, max = 1),
      nrow = sample_size, ncol = noise_dim
    ))
  }

  stop("Unknown noise_type: ", noise_type)
}

generate_linear_data <- function(data_case, sample_size = n) {
  data_info <- parse_data_case(data_case)
  q <- data_info$q
  if (q >= p) {
    stop("q must be smaller than p for data_case: ", data_case)
  }

  Sigma_q <- make_equicorr_sigma(q, rho = 0.5)
  X_signal <- rmvnorm(n = sample_size, mean = rep(0, q), sigma = Sigma_q)
  X_noise <- generate_noise_X(data_info$noise_type, p - q, sample_size = sample_size)
  X_raw <- cbind(X_signal, X_noise)

  beta_raw <- c(rep(1, q), rep(0, p - q))
  Y_raw <- as.numeric(X_signal %*% rep(1, q) + generate_error(sample_size))

  list(X = X_raw, Y = Y_raw, beta = beta_raw, q = q)
}

generate_error <- function(sample_size = n) {
  rnorm(sample_size, mean = 0, sd = 1)
}

# Generate one independent test sample per data case, as in Zhu et al. (2026).
# Only sufficient statistics are retained so the 100000 x 500 test matrix is
# never copied to the parallel workers.
make_test_moments <- function(data_case, n_test, chunk_size = 5000L) {
  data_info <- parse_data_case(data_case)
  q <- data_info$q
  if (q >= p) {
    stop("q must be smaller than p for data_case: ", data_case)
  }
  if (!is.finite(n_test) || n_test < 1 || !is.finite(chunk_size) || chunk_size < 1) {
    stop("n_test and chunk_size must be positive.")
  }

  n_test <- as.integer(n_test)
  chunk_size <- as.integer(chunk_size)
  set.seed(make_test_seed(data_case))

  Sigma_q <- make_equicorr_sigma(q, rho = 0.5)
  xx_sum <- matrix(0, nrow = p, ncol = p)
  xy_sum <- numeric(p)
  x_sum <- numeric(p)
  y_sum <- 0
  yy_sum <- 0
  generated <- 0L

  while (generated < n_test) {
    current_size <- min(chunk_size, n_test - generated)
    X_signal <- rmvnorm(n = current_size, mean = rep(0, q), sigma = Sigma_q)
    X_noise <- generate_noise_X(
      data_info$noise_type, p - q, sample_size = current_size
    )
    X_test <- cbind(X_signal, X_noise)
    Y_test <- as.numeric(
      X_signal %*% rep(1, q) + generate_error(current_size)
    )

    xx_sum <- xx_sum + crossprod(X_test)
    xy_sum <- xy_sum + as.numeric(crossprod(X_test, Y_test))
    x_sum <- x_sum + colSums(X_test)
    y_sum <- y_sum + sum(Y_test)
    yy_sum <- yy_sum + sum(Y_test ^ 2)
    generated <- generated + current_size
  }

  list(
    n_test = n_test,
    x_mean = x_sum / n_test,
    y_mean = y_sum / n_test,
    xx_mean = xx_sum / n_test,
    xy_mean = xy_sum / n_test,
    yy_mean = yy_sum / n_test
  )
}

restore_raw_linear_fit <- function(beta_standardized, x_center, x_scale,
                                   y_center, y_scale) {
  beta_standardized <- as.matrix(beta_standardized)
  beta_raw <- sweep(beta_standardized, 1, y_scale, "*") / x_scale
  intercept_raw <- y_center - rowSums(x_center * beta_raw)
  list(beta = beta_raw, intercept = intercept_raw)
}

calculate_test_mspe <- function(beta_raw, intercept_raw, test_moments) {
  beta_raw <- as.matrix(beta_raw)
  intercept_raw <- as.numeric(intercept_raw)
  out <- rep(NA_real_, nrow(beta_raw))
  valid <- rowSums(is.finite(beta_raw)) == ncol(beta_raw) &
    is.finite(intercept_raw)
  if (!any(valid)) {
    return(out)
  }

  beta_valid <- beta_raw[valid, , drop = FALSE]
  intercept_valid <- intercept_raw[valid]
  beta_x_mean <- as.numeric(beta_valid %*% test_moments$x_mean)
  beta_xy_mean <- as.numeric(beta_valid %*% test_moments$xy_mean)
  beta_xx_beta <- rowSums(
    (beta_valid %*% test_moments$xx_mean) * beta_valid
  )
  mspe <- test_moments$yy_mean -
    2 * (intercept_valid * test_moments$y_mean + beta_xy_mean) +
    intercept_valid ^ 2 + 2 * intercept_valid * beta_x_mean +
    beta_xx_beta
  out[valid] <- pmax(mspe, 0)
  out
}

# ---- Helper functions ----
fit_scad_gcv <- function(x_simp, y_simp, gamma = scad_gamma,
                         lambda_stage = c("final", "pilot")) {
  # Use the same scale, no-extra-intercept model, grid rule and trace GCV
  # as the weighted SAS/LEV fits; retain the selected fit without refitting.
  lambda_stage <- match.arg(lambda_stage)
  grid_control <- lambda_grid_control[[lambda_stage]]
  lambda_grid <- make_weighted_lqa_lambda_grid(
    X_sub = x_simp,
    y_sub = y_simp,
    w_sub = rep(1, nrow(x_simp)),
    nlambda = grid_control$nlambda,
    lambda_stage = lambda_stage
  )
  fit <- select_lambda_weighted_lqa_gcv(
    X_sub = x_simp,
    y_sub = y_simp,
    w_sub = rep(1, nrow(x_simp)),
    lambda_grid = lambda_grid,
    gamma = gamma
  )
  if (!isTRUE(fit$success)) {
    stop("SCAD GCV failed: ", fit$failure_reason)
  }
  fit
}

safe_inverse <- function(mat) {
  tryCatch(
    solve(mat),
    error = function(e) qr.solve(mat, diag(nrow(mat)))
  )
}

empty_fit_diagnostics <- function() {
  c(
    lambda = NA_real_, lambda_max = NA_real_, lambda_min = NA_real_,
    lambda_ratio = NA_real_, lambda_min_ratio = NA_real_,
    lambda_grid_size = NA_real_,
    best_id = NA_real_, gcv_min = NA_real_, df_gcv = NA_real_,
    gcv_relative_gap = NA_real_, accepted_lambda_count = NA_real_,
    lambda_boundary = NA_real_, scad_flat_threshold = NA_real_,
    beta_min_true = NA_real_, scad_threshold_ratio = NA_real_,
    sample_unique = NA_real_,
    sample_unique_ratio = NA_real_, sample_weight_ess = NA_real_,
    sample_weight_ess_ratio = NA_real_, sample_weight_cv = NA_real_,
    sample_weight_ratio = NA_real_
  )
}

post_selection_weighted_refit <- function(X_sub, y_sub, w_sub, beta_scad) {
  p <- ncol(X_sub)
  out <- rep(NA_real_, p)
  if (length(beta_scad) != p || any(!is.finite(beta_scad)) ||
      length(w_sub) != nrow(X_sub) || any(!is.finite(w_sub)) ||
      any(w_sub <= 0)) {
    return(out)
  }
  active <- which(abs(beta_scad) > tol_zero)
  if (length(active) == 0L) {
    return(rep(0, p))
  }
  X_active <- X_sub[, active, drop = FALSE]
  H_active <- crossprod(X_active, X_active * w_sub)
  b_active <- as.numeric(crossprod(X_active, y_sub * w_sub))
  beta_active <- tryCatch(
    as.numeric(solve(H_active, b_active)),
    error = function(e) tryCatch(
      as.numeric(qr.solve(H_active + 1e-10 * diag(length(active)), b_active)),
      error = function(e2) rep(NA_real_, length(active))
    )
  )
  if (any(!is.finite(beta_active))) {
    return(out)
  }
  out[] <- 0
  out[active] <- beta_active
  out
}

post_selection_diagnostic <- function(X_sub, y_sub, w_sub, beta_scad) {
  if (!isTRUE(run_post_selection_diagnostic)) {
    return(rep(NA_real_, ncol(X_sub)))
  }
  post_selection_weighted_refit(X_sub, y_sub, w_sub, beta_scad)
}

extract_fit_diagnostics <- function(fit, sample_index, sample_weights,
                                    beta_truth = NULL,
                                    gamma = scad_gamma) {
  out <- empty_fit_diagnostics()
  if (is.null(fit) || !isTRUE(fit$success)) {
    return(out)
  }
  finite_gcv <- sort(fit$gcv[is.finite(fit$gcv)])
  relative_gap <- if (length(finite_gcv) >= 2L) {
    (finite_gcv[2L] - finite_gcv[1L]) / max(abs(finite_gcv[1L]), .Machine$double.eps)
  } else {
    NA_real_
  }
  m <- length(sample_index)
  weight_ess <- sum(sample_weights) ^ 2 / sum(sample_weights ^ 2)
  weight_cv <- if (m > 1L) sd(sample_weights) / mean(sample_weights) else 0
  lambda_max <- max(fit$lambda_grid, na.rm = TRUE)
  lambda_min <- min(fit$lambda_grid, na.rm = TRUE)
  beta_min_true <- NA_real_
  if (!is.null(beta_truth)) {
    active_truth <- abs(beta_truth[is.finite(beta_truth)])
    active_truth <- active_truth[active_truth > tol_zero]
    if (length(active_truth) > 0L) {
      beta_min_true <- min(active_truth)
    }
  }
  scad_flat_threshold <- gamma * fit$lambda
  out[] <- c(
    lambda = fit$lambda,
    lambda_max = lambda_max,
    lambda_min = lambda_min,
    lambda_ratio = fit$lambda / lambda_max,
    lambda_min_ratio = lambda_min / lambda_max,
    lambda_grid_size = length(fit$lambda_grid),
    best_id = fit$best_id,
    gcv_min = min(fit$gcv, na.rm = TRUE),
    df_gcv = fit$df[fit$best_id],
    gcv_relative_gap = relative_gap,
    accepted_lambda_count = sum(is.finite(fit$gcv)),
    lambda_boundary = as.numeric(fit$best_id %in% c(1L, length(fit$lambda_grid))),
    scad_flat_threshold = scad_flat_threshold,
    beta_min_true = beta_min_true,
    scad_threshold_ratio = if (is.finite(beta_min_true) && beta_min_true > 0) {
      scad_flat_threshold / beta_min_true
    } else {
      NA_real_
    },
    sample_unique = length(unique(sample_index)),
    sample_unique_ratio = length(unique(sample_index)) / m,
    sample_weight_ess = weight_ess,
    sample_weight_ess_ratio = weight_ess / m,
    sample_weight_cv = weight_cv,
    sample_weight_ratio = max(sample_weights) / min(sample_weights)
  )
  out
}

empty_iteration_result <- function(p) {
  list(
    beta_UNIF = rep(NA_real_, p),
    beta_SAS_A = rep(NA_real_, p),
    beta_SAS_L = rep(NA_real_, p),
    beta_IBOSS = rep(NA_real_, p),
    beta_LEV = rep(NA_real_, p),
    beta_refit_UNIF = rep(NA_real_, p),
    beta_refit_SAS_A = rep(NA_real_, p),
    beta_refit_SAS_L = rep(NA_real_, p),
    beta_refit_IBOSS = rep(NA_real_, p),
    beta_refit_LEV = rep(NA_real_, p),
    diagnostics_UNIF = empty_fit_diagnostics(),
    diagnostics_SAS_A = empty_fit_diagnostics(),
    diagnostics_SAS_L = empty_fit_diagnostics(),
    diagnostics_IBOSS = empty_fit_diagnostics(),
    diagnostics_LEV = empty_fit_diagnostics(),
    diagnostics_PILOT = empty_fit_diagnostics(),
    bt_current = rep(NA_real_, p),
    x_center = rep(NA_real_, p),
    x_scale = rep(NA_real_, p),
    y_center = NA_real_,
    y_scale = NA_real_,
    sampling_time_UNIF = NA_real_,
    sampling_time_SAS_A = NA_real_,
    sampling_time_SAS_L = NA_real_,
    sampling_time_IBOSS = NA_real_,
    sampling_time_LEV = NA_real_,
    lqa_time_UNIF = NA_real_,
    lqa_time_SAS_A = NA_real_,
    lqa_time_SAS_L = NA_real_,
    lqa_time_IBOSS = NA_real_,
    lqa_time_LEV = NA_real_,
    time_UNIF = NA_real_,
    time_SAS_A = NA_real_,
    time_SAS_L = NA_real_,
    time_IBOSS = NA_real_,
    time_LEV = NA_real_,
    n_UNIF = NA_real_,
    n_SAS_A = NA_real_,
    n_SAS_L = NA_real_,
    n_IBOSS = NA_real_,
    n_LEV = NA_real_,
    pilot_selected = NA_real_,
    pilot_TP = NA_real_,
    pilot_FP = NA_real_,
    pilot_FN = NA_real_,
    pilot_exact = NA_real_,
    pilot_mse = NA_real_,
    pilot_signal_leakage_mse = NA_real_,
    pilot_residual_signal_correlation = NA_real_,
    sas_a_selected = NA_real_,
    sas_l_selected = NA_real_,
    sas_a_missed_true = NA_real_,
    sas_l_missed_true = NA_real_,
    sas_a_false_positive = NA_real_,
    sas_l_false_positive = NA_real_,
    sas_a_pi_min = NA_real_,
    sas_a_pi_max = NA_real_,
    sas_a_pi_ess = NA_real_,
    sas_a_weight_ratio = NA_real_,
    sas_l_pi_min = NA_real_,
    sas_l_pi_max = NA_real_,
    sas_l_pi_ess = NA_real_,
    sas_l_weight_ratio = NA_real_
  )
}

scad_final_lambda_floor <- function(m, p) {
  pmin(0.008, pmax(0.005, 0.008 * sqrt(p / m)))
}

scad_final_lambda_tail <- function(m, p) {
  # Keep the tail coordinates of the validated common grid.
  ratio <- m / p
  log_floor <- min(0.01, max(0.005, 0.008 * sqrt(400 * log(p) / (m * log(500)))))
  band_floor <- if (ratio <= 1) 0.008 else if (ratio <= 2) 0.006 else 0.005
  tail <- exp(seq(log(0.01), log(0.005), length.out = 21L))[-1L]
  tail[length(tail)] <- 0.005
  candidates <- sort(unique(c(tail, log_floor, band_floor, scad_final_lambda_floor(m, p))),
                     decreasing = TRUE)
  candidates <- candidates[candidates < 0.01]
  retained <- exp(log(0.01))
  for (candidate in candidates) {
    if (!any(abs(retained - candidate) <= 1e-12 * pmax(abs(retained), abs(candidate)))) {
      retained <- c(retained, candidate)
    }
  }
  tail <- retained[-1L]
  tail[tail >= scad_final_lambda_floor(m, p) - 1e-12]
}

make_weighted_lqa_lambda_grid <- function(X_sub, y_sub, w_sub,
                                          nlambda = 100L,
                                          min_ratio = NULL,
                                          lambda_stage = c("final", "pilot")) {
  m <- nrow(X_sub)
  lambda_stage <- match.arg(lambda_stage)
  extend_base <- is.null(min_ratio) && lambda_stage == "final"
  if (is.null(min_ratio)) min_ratio <- 0.01
  lambda_max <- max(abs(crossprod(X_sub, w_sub * y_sub) / m))
  if (!is.finite(lambda_max) || lambda_max <= 0) {
    return(0)
  }
  nlambda <- as.integer(nlambda)
  if (length(nlambda) != 1L || is.na(nlambda) || nlambda < 2L ||
      length(min_ratio) != 1L || !is.finite(min_ratio) ||
      min_ratio <= 0 || min_ratio >= 1) {
    stop("Invalid SCAD lambda grid settings.")
  }

  base <- exp(seq(log(lambda_max), log(min_ratio * lambda_max), length.out = nlambda))
  if (!extend_base) return(base)
  c(base, lambda_max * scad_final_lambda_tail(m, ncol(X_sub)))
}

fit_weighted_scad_lqa_given_lambda_r <- function(X_sub, y_sub, w_sub,
                                                 lambda,
                                                 gamma = 3.7,
                                                 max_iter = 300,
                                                 eps_lqa = 1e-6,
                                                 tol_lqa = 1e-5,
                                                 ridge_eps = 1e-4,
                                                 beta_init = NULL,
                                                 tol_kkt = 1e-4) {
  p <- ncol(X_sub)
  m <- nrow(X_sub)
  fail_result <- function(reason, iterations = 0L,
                          kkt = c(active = Inf, inactive = Inf)) {
    list(
      beta = rep(NA_real_, p),
      scad_weight = rep(NA_real_, p),
      success = FALSE,
      iterations = iterations,
      kkt_active = unname(kkt["active"]),
      kkt_inactive = unname(kkt["inactive"]),
      failure_reason = reason
    )
  }
  scad_derivative <- function(beta) {
    abs_beta <- abs(beta)
    ifelse(abs_beta <= lambda, lambda,
           ifelse(abs_beta <= gamma * lambda,
                  (gamma * lambda - abs_beta) / (gamma - 1), 0))
  }

  # These sufficient statistics are constant throughout the LQA iterations.
  H <- crossprod(X_sub, X_sub * w_sub) / m
  b_sub <- as.numeric(crossprod(X_sub, y_sub * w_sub) / m)
  kkt_residual <- function(beta) {
    # Check the paper's SCAD objective, excluding the numerical ridge term.
    gradient <- as.numeric(H %*% beta) - b_sub
    active <- beta != 0
    derivative <- scad_derivative(beta)
    c(
      active = max(c(0, abs(gradient[active] +
                            derivative[active] * sign(beta[active])))),
      inactive = max(c(0, abs(gradient[!active]) - lambda))
    )
  }

  if (is.null(beta_init)) {
    beta0 <- tryCatch(
      as.numeric(safe_inverse(H + ridge_eps * diag(p)) %*% b_sub),
      error = function(e) rep(NA_real_, p)
    )
  } else {
    beta0 <- as.numeric(beta_init)
  }
  if (length(beta0) != p || any(!is.finite(beta0))) {
    return(fail_result("Invalid ridge initialization."))
  }

  ridge_used <- ridge_eps
  kkt <- c(active = Inf, inactive = Inf)
  for (lqa_iter in seq_len(max_iter)) {
    scad_weight <- scad_derivative(beta0) / pmax(abs(beta0), eps_lqa)
    A_sub <- H + diag(scad_weight, nrow = p) + ridge_used * diag(p)
    beta_new <- tryCatch(
      as.numeric(safe_inverse(A_sub) %*% b_sub),
      error = function(e) rep(NA_real_, p)
    )
    if (length(beta_new) != p || any(!is.finite(beta_new))) {
      return(fail_result("Non-finite LQA update.", lqa_iter, kkt))
    }
    beta_new[abs(beta_new) < tol_zero] <- 0
    step_size <- max(abs(beta_new - beta0))
    beta0 <- beta_new
    kkt <- kkt_residual(beta0)

    # A small step alone is insufficient: continue until both checks pass.
    if (step_size < tol_lqa && all(is.finite(kkt)) && all(kkt <= tol_kkt)) {
      scad_weight <- scad_derivative(beta0) / pmax(abs(beta0), eps_lqa)
      return(list(
        beta = beta0,
        scad_weight = scad_weight,
        success = TRUE,
        iterations = lqa_iter,
        ridge_eps = ridge_used,
        kkt_active = unname(kkt["active"]),
        kkt_inactive = unname(kkt["inactive"]),
        failure_reason = NA_character_
      ))
    }
    # If numerical ridge prevents original-objective KKT acceptance,
    # reduce that perturbation and continue with the same SCAD lambda.
    if (step_size < tol_lqa && ridge_used > 1e-10) {
      ridge_used <- max(1e-10, ridge_used / 10)
    }
  }
  fail_result("Iteration limit reached before convergence and KKT acceptance.",
              max_iter, kkt)
}

fit_weighted_scad_lqa_given_lambda <- function(X_sub, y_sub, w_sub,
                                               lambda,
                                               gamma = 3.7,
                                               max_iter = 300,
                                               eps_lqa = 1e-6,
                                               tol_lqa = 1e-5,
                                               ridge_eps = 1e-4,
                                               beta_init = NULL,
                                               tol_kkt = 1e-4) {
  # Keep the original R implementation available as the reference engine and
  # as a safe fallback if compiled code is unavailable or its LAPACK solve
  # cannot be completed.  The option is also used by equivalence tests.
  use_cpp <- isTRUE(getOption("scad.use_cpp_lqa", TRUE)) &&
    exists("fit_weighted_scad_lqa_cpp_core", mode = "function")
  if (!use_cpp) {
    return(fit_weighted_scad_lqa_given_lambda_r(
      X_sub = X_sub, y_sub = y_sub, w_sub = w_sub,
      lambda = lambda, gamma = gamma, max_iter = max_iter,
      eps_lqa = eps_lqa, tol_lqa = tol_lqa, ridge_eps = ridge_eps,
      beta_init = beta_init, tol_kkt = tol_kkt
    ))
  }

  p <- ncol(X_sub)
  m <- nrow(X_sub)
  H <- crossprod(X_sub, X_sub * w_sub) / m
  b_sub <- as.numeric(crossprod(X_sub, y_sub * w_sub) / m)
  if (is.null(beta_init)) {
    beta0 <- tryCatch(
      as.numeric(safe_inverse(H + ridge_eps * diag(p)) %*% b_sub),
      error = function(e) rep(NA_real_, p)
    )
  } else {
    beta0 <- as.numeric(beta_init)
  }
  if (length(beta0) != p || any(!is.finite(beta0))) {
    return(fit_weighted_scad_lqa_given_lambda_r(
      X_sub = X_sub, y_sub = y_sub, w_sub = w_sub,
      lambda = lambda, gamma = gamma, max_iter = max_iter,
      eps_lqa = eps_lqa, tol_lqa = tol_lqa, ridge_eps = ridge_eps,
      beta_init = beta_init, tol_kkt = tol_kkt
    ))
  }

  cpp_fit <- tryCatch(
    fit_weighted_scad_lqa_cpp_core(
      H = H, b = b_sub, beta_init = beta0,
      lambda = lambda, gamma = gamma, max_iter = max_iter,
      eps_lqa = eps_lqa, tol_lqa = tol_lqa, ridge_eps = ridge_eps,
      tol_kkt = tol_kkt, tol_zero = tol_zero
    ),
    error = function(e) NULL
  )
  if (is.null(cpp_fit) ||
      identical(cpp_fit$failure_reason, "C++ linear solve failed.")) {
    return(fit_weighted_scad_lqa_given_lambda_r(
      X_sub = X_sub, y_sub = y_sub, w_sub = w_sub,
      lambda = lambda, gamma = gamma, max_iter = max_iter,
      eps_lqa = eps_lqa, tol_lqa = tol_lqa, ridge_eps = ridge_eps,
      beta_init = beta_init, tol_kkt = tol_kkt
    ))
  }
  # The R reference returns the caller's max_iter object on this failure path
  # (normally a double-valued 300), so retain that return type as well.
  if (identical(
    cpp_fit$failure_reason,
    "Iteration limit reached before convergence and KKT acceptance."
  )) {
    cpp_fit$iterations <- max_iter
  }
  cpp_fit
}

select_lambda_weighted_lqa_gcv <- function(X_sub, y_sub, w_sub,
                                           lambda_grid = NULL,
                                           gamma = 3.7,
                                           ridge_eps = 1e-4,
                                           max_iter = 300,
                                           eps_lqa = 1e-6,
                                           tol_lqa = 1e-5,
                                           tol_kkt = 1e-4) {
  m <- nrow(X_sub)
  p <- ncol(X_sub)
  if (is.null(lambda_grid)) {
    grid_control <- lambda_grid_control$final
    lambda_grid <- make_weighted_lqa_lambda_grid(
      X_sub, y_sub, w_sub,
      nlambda = grid_control$nlambda
    )
  }

  gcv_value <- rep(Inf, length(lambda_grid))
  beta_list <- vector("list", length(lambda_grid))
  scad_weight_list <- vector("list", length(lambda_grid))
  df_list <- rep(NA_real_, length(lambda_grid))
  diagnostics <- data.frame(
    lambda = lambda_grid,
    accepted = FALSE,
    iterations = 0L,
    ridge_eps = NA_real_,
    kkt_active = NA_real_,
    kkt_inactive = NA_real_,
    failure_reason = NA_character_
  )
  fail_result <- function(reason) {
    list(lambda = NA_real_, lambda_grid = lambda_grid,
         gcv = gcv_value, df = df_list,
         beta = rep(NA_real_, p), scad_weight = rep(NA_real_, p),
         success = FALSE, diagnostics = diagnostics,
         failure_reason = reason)
  }
  H <- crossprod(X_sub, X_sub * w_sub) / m
  beta_init <- tryCatch(
    as.numeric(safe_inverse(H + ridge_eps * diag(p)) %*%
                 (crossprod(X_sub, y_sub * w_sub) / m)),
    error = function(e) rep(NA_real_, p)
  )
  if (length(beta_init) != p || any(!is.finite(beta_init))) {
    diagnostics$failure_reason <- "Invalid ridge initialization."
    return(fail_result("Invalid ridge initialization."))
  }

  for (j in seq_along(lambda_grid)) {
    fit <- fit_weighted_scad_lqa_given_lambda(
      X_sub = X_sub, y_sub = y_sub, w_sub = w_sub,
      lambda = lambda_grid[j], gamma = gamma,
      max_iter = max_iter, eps_lqa = eps_lqa, tol_lqa = tol_lqa,
      ridge_eps = ridge_eps, beta_init = beta_init, tol_kkt = tol_kkt
    )
    diagnostics$iterations[j] <- fit$iterations
    diagnostics$kkt_active[j] <- fit$kkt_active
    diagnostics$kkt_inactive[j] <- fit$kkt_inactive
    diagnostics$failure_reason[j] <- fit$failure_reason
    if (!isTRUE(fit$success)) {
      next
    }

    beta_hat <- fit$beta
    scad_weight <- fit$scad_weight
    diagnostics$ridge_eps[j] <- fit$ridge_eps
    A <- H + diag(scad_weight, nrow = p) + fit$ridge_eps * diag(p)
    A_inv <- tryCatch(safe_inverse(A), error = function(e) NULL)
    if (is.null(A_inv) || any(!is.finite(A_inv))) {
      diagnostics$failure_reason[j] <- "Cannot evaluate the GCV Hessian inverse."
      next
    }

    # tr(H %*% A_inv); H and A_inv are symmetric.
    df_eff <- sum(H * t(A_inv))
    resid <- as.numeric(y_sub - X_sub %*% beta_hat)
    wrss <- sum(w_sub * resid ^ 2) / m
    denom <- (1 - df_eff / m) ^ 2
    if (!is.finite(df_eff) || !is.finite(wrss) ||
        !is.finite(denom) || denom <= 1e-8 || df_eff >= m) {
      diagnostics$failure_reason[j] <- "Invalid GCV value or effective degrees of freedom."
      next
    }
    gcv_value[j] <- wrss / denom
    beta_list[[j]] <- beta_hat
    scad_weight_list[[j]] <- scad_weight
    df_list[j] <- df_eff
    diagnostics$accepted[j] <- TRUE
  }

  if (!any(is.finite(gcv_value))) {
    return(fail_result("No lambda passed convergence, KKT and GCV checks."))
  }
  best_id <- which.min(gcv_value)
  list(
    lambda = lambda_grid[best_id], lambda_grid = lambda_grid,
    gcv = gcv_value, df = df_list,
    beta = beta_list[[best_id]], scad_weight = scad_weight_list[[best_id]],
    success = TRUE, best_id = best_id, diagnostics = diagnostics,
    ridge_eps = diagnostics$ridge_eps[best_id],
    failure_reason = NA_character_
  )
}

fit_sas_weighted_scad <- function(X, Y, pi_opt, r2, beta_truth = NULL) {
  p <- ncol(X)
  n <- nrow(X)

  sampling_start <- proc.time()[["elapsed"]]
  idx_sas <- sample.int(n, r2, replace = TRUE, prob = pi_opt)
  x_sas <- X[idx_sas, , drop = FALSE]
  y_sas <- Y[idx_sas]
  pi_sas <- pi_opt[idx_sas]

  ridge_eps <- 1e-4
  w_sas <- 1 / (n * pi_sas)
  weight_ratio <- max(w_sas, na.rm = TRUE) / min(w_sas, na.rm = TRUE)
  sampling_seconds <- proc.time()[["elapsed"]] - sampling_start

  lqa_start <- proc.time()[["elapsed"]]
  grid_control <- lambda_grid_control$final
  lambda_grid <- make_weighted_lqa_lambda_grid(
    X_sub = x_sas,
    y_sub = y_sas,
    w_sub = w_sas,
    nlambda = grid_control$nlambda
  )
  gcv_lambda <- select_lambda_weighted_lqa_gcv(
    X_sub = x_sas,
    y_sub = y_sas,
    w_sub = w_sas,
    lambda_grid = lambda_grid,
    gamma = scad_gamma,
    ridge_eps = ridge_eps
  )
  lqa_seconds <- proc.time()[["elapsed"]] - lqa_start
  fit_diagnostics <- extract_fit_diagnostics(
    gcv_lambda, idx_sas, w_sas,
    beta_truth = beta_truth,
    gamma = scad_gamma
  )

  if (!isTRUE(gcv_lambda$success)) {
    return(list(
      beta = rep(NA_real_, p),
      beta_refit = rep(NA_real_, p),
      diagnostics = fit_diagnostics,
      n_sub = length(idx_sas),
      n_selected = NA_real_,
      lambda = NA_real_,
      gcv_min = NA_real_,
      df_gcv = NA_real_,
      pi_min = min(pi_opt),
      pi_max = max(pi_opt),
      pi_ess = 1 / sum(pi_opt ^ 2),
      sample_unique = length(unique(idx_sas)),
      weight_ratio = weight_ratio,
      sampling_seconds = sampling_seconds,
      lqa_seconds = lqa_seconds,
      success = FALSE
    ))
  }

  best_beta_sas <- gcv_lambda$beta
  final_active <- which(abs(best_beta_sas) > tol_zero)
  beta_refit <- post_selection_diagnostic(
    x_sas, y_sas, w_sas, best_beta_sas
  )

  list(
    beta = best_beta_sas,
    beta_refit = beta_refit,
    diagnostics = fit_diagnostics,
    n_sub = length(idx_sas),
    n_selected = length(final_active),
    lambda = gcv_lambda$lambda,
    gcv_min = min(gcv_lambda$gcv),
    df_gcv = gcv_lambda$df[which.min(gcv_lambda$gcv)],
    pi_min = min(pi_opt),
    pi_max = max(pi_opt),
    pi_ess = 1 / sum(pi_opt ^ 2),
    sample_unique = length(unique(idx_sas)),
    weight_ratio = weight_ratio,
    sampling_seconds = sampling_seconds,
    lqa_seconds = lqa_seconds,
    success = TRUE
  )
}

initialize_worker <- function(delay, script_dir) {
  Sys.sleep(delay)
  suppressPackageStartupMessages({
    library(mvtnorm)
    library(Rcpp)
  })
  sourceCpp(file.path(script_dir, "getIdxRcpp.cpp"))
  sourceCpp(file.path(script_dir, "lqaRcpp.cpp"))
  NULL
}

run_single_iteration <- function(n, r2, itr) {
  set.seed(make_case_seed(data_case, itr))
  data_result <- tryCatch({
    generated_data <- generate_linear_data(data_case, sample_size = n)
    X_raw <- generated_data$X
    Y_raw <- generated_data$Y
    standardized_data <- standardize_linear_data(X_raw, Y_raw, generated_data$beta)
    list(
      X = standardized_data$X,
      Y = standardized_data$Y,
      bt_current = standardized_data$beta,
      x_center = standardized_data$x_center,
      x_scale = standardized_data$x_scale,
      y_center = standardized_data$y_center,
      y_scale = standardized_data$y_scale
    )
  }, error = function(e) {
    message(sprintf("Iteration %d data setup failed for r2=%d: %s", itr, r2, conditionMessage(e)))
    NULL
  })

  if (is.null(data_result)) {
    return(empty_iteration_result(p))
  }

  X <- data_result$X
  Y <- data_result$Y
  bt_current_itr <- data_result$bt_current

  beta_hat_UNIF_itr <- rep(NA_real_, p)
  beta_hat_SAS_A_itr <- rep(NA_real_, p)
  beta_hat_SAS_L_itr <- rep(NA_real_, p)
  beta_hat_IBOSS_itr <- rep(NA_real_, p)
  beta_hat_LEV_itr <- rep(NA_real_, p)
  beta_refit_UNIF_itr <- rep(NA_real_, p)
  beta_refit_SAS_A_itr <- rep(NA_real_, p)
  beta_refit_SAS_L_itr <- rep(NA_real_, p)
  beta_refit_IBOSS_itr <- rep(NA_real_, p)
  beta_refit_LEV_itr <- rep(NA_real_, p)
  diagnostics_UNIF_itr <- empty_fit_diagnostics()
  diagnostics_SAS_A_itr <- empty_fit_diagnostics()
  diagnostics_SAS_L_itr <- empty_fit_diagnostics()
  diagnostics_IBOSS_itr <- empty_fit_diagnostics()
  diagnostics_LEV_itr <- empty_fit_diagnostics()
  diagnostics_PILOT_itr <- empty_fit_diagnostics()
  sampling_time_UNIF_itr <- NA_real_
  sampling_time_SAS_A_itr <- NA_real_
  sampling_time_SAS_L_itr <- NA_real_
  sampling_time_IBOSS_itr <- NA_real_
  sampling_time_LEV_itr <- NA_real_
  lqa_time_UNIF_itr <- NA_real_
  lqa_time_SAS_A_itr <- NA_real_
  lqa_time_SAS_L_itr <- NA_real_
  lqa_time_IBOSS_itr <- NA_real_
  lqa_time_LEV_itr <- NA_real_
  time_UNIF_itr <- NA_real_
  time_SAS_A_itr <- NA_real_
  time_SAS_L_itr <- NA_real_
  time_IBOSS_itr <- NA_real_
  time_LEV_itr <- NA_real_
  n_UNIF_itr <- NA_real_
  n_SAS_A_itr <- NA_real_
  n_SAS_L_itr <- NA_real_
  n_IBOSS_itr <- NA_real_
  n_LEV_itr <- NA_real_
  pilot_selected_itr <- NA_real_
  pilot_TP_itr <- NA_real_
  pilot_FP_itr <- NA_real_
  pilot_FN_itr <- NA_real_
  pilot_exact_itr <- NA_real_
  pilot_mse_itr <- NA_real_
  pilot_signal_leakage_mse_itr <- NA_real_
  pilot_residual_signal_correlation_itr <- NA_real_
  sas_a_selected_itr <- NA_real_
  sas_l_selected_itr <- NA_real_
  sas_a_missed_true_itr <- NA_real_
  sas_l_missed_true_itr <- NA_real_
  sas_a_false_positive_itr <- NA_real_
  sas_l_false_positive_itr <- NA_real_
  sas_a_pi_min_itr <- NA_real_
  sas_a_pi_max_itr <- NA_real_
  sas_a_pi_ess_itr <- NA_real_
  sas_a_weight_ratio_itr <- NA_real_
  sas_l_pi_min_itr <- NA_real_
  sas_l_pi_max_itr <- NA_real_
  sas_l_pi_ess_itr <- NA_real_
  sas_l_weight_ratio_itr <- NA_real_

  tryCatch({
    sampling_start <- proc.time()[["elapsed"]]
    idx_unif <- sample.int(n, r2, replace = TRUE)
    x_unif <- X[idx_unif, , drop = FALSE]
    y_unif <- Y[idx_unif]
    sampling_time_UNIF_itr <- proc.time()[["elapsed"]] - sampling_start
    lqa_start <- proc.time()[["elapsed"]]
    fit_UNIF <- fit_scad_gcv(
      x_unif, y_unif,
      gamma = scad_gamma,
      lambda_stage = "final"
    )
    lqa_time_UNIF_itr <- proc.time()[["elapsed"]] - lqa_start
    beta_scad_UNIF <- fit_UNIF$beta
    beta_hat_UNIF_itr <- beta_scad_UNIF
    beta_refit_UNIF_itr <- post_selection_diagnostic(
      x_unif, y_unif, rep(1, length(idx_unif)), beta_scad_UNIF
    )
    diagnostics_UNIF_itr <- extract_fit_diagnostics(
      fit_UNIF, idx_unif, rep(1, length(idx_unif)),
      beta_truth = bt_current_itr,
      gamma = scad_gamma
    )
    n_UNIF_itr <- length(idx_unif)
    time_UNIF_itr <- sampling_time_UNIF_itr + lqa_time_UNIF_itr
  }, error = function(e) {
    message(sprintf("Iteration %d r2=%d UNIF failed: %s", itr, r2, conditionMessage(e)))
  })

  sas_pilot <- tryCatch({
    pilot_sampling_start <- proc.time()[["elapsed"]]
    idx.simp <- sample.int(n, r1, replace = TRUE)
    x.simp <- X[idx.simp, , drop = FALSE]
    y.simp <- Y[idx.simp]
    pilot_sampling_time_itr <- proc.time()[["elapsed"]] - pilot_sampling_start

    set.seed(itr * 100)
    pilot_lqa_start <- proc.time()[["elapsed"]]
    pilot_fit <- fit_scad_gcv(
      x.simp, y.simp,
      gamma = scad_gamma,
      lambda_stage = "pilot"
    )
    diagnostics_PILOT_itr <- extract_fit_diagnostics(
      pilot_fit, idx.simp, rep(1, length(idx.simp)),
      beta_truth = bt_current_itr,
      gamma = scad_gamma
    )
    pilot_lqa_time_itr <- proc.time()[["elapsed"]] - pilot_lqa_start
    beta_scad <- pilot_fit$beta

    selected_vars <- which(abs(beta_scad) > tol_zero)
    true_vars <- which(abs(bt_current_itr) > tol_zero)
    pilot_selected_itr <- length(selected_vars)
    pilot_TP_itr <- length(intersect(selected_vars, true_vars))
    pilot_FP_itr <- length(setdiff(selected_vars, true_vars))
    pilot_FN_itr <- length(setdiff(true_vars, selected_vars))
    pilot_exact_itr <- as.numeric(pilot_FP_itr == 0L && pilot_FN_itr == 0L)
    pilot_mse_itr <- sum((beta_scad - bt_current_itr) ^ 2)
    pilot_time_itr <- pilot_sampling_time_itr + pilot_lqa_time_itr
    sampling_time_SAS_A_itr <- pilot_sampling_time_itr
    sampling_time_SAS_L_itr <- pilot_sampling_time_itr
    lqa_time_SAS_A_itr <- pilot_lqa_time_itr
    lqa_time_SAS_L_itr <- pilot_lqa_time_itr
    time_SAS_A_itr <- pilot_time_itr
    time_SAS_L_itr <- pilot_time_itr
    list(
      beta_scad = beta_scad,
      selected_vars = selected_vars,
      pilot_index = idx.simp,
      pilot_sampling_time = pilot_sampling_time_itr,
      pilot_lqa_time = pilot_lqa_time_itr
    )
  }, error = function(e) {
    message(sprintf("Iteration %d r2=%d SAS pilot failed: %s", itr, r2, conditionMessage(e)))
    NULL
  })

  if (!is.null(sas_pilot)) {
    selected_vars <- sas_pilot$selected_vars
    beta_scad <- sas_pilot$beta_scad
    pilot_sampling_time_itr <- sas_pilot$pilot_sampling_time
    pilot_lqa_time_itr <- sas_pilot$pilot_lqa_time
    shared_prep_start <- proc.time()[["elapsed"]]
    X_sel <- X[, selected_vars, drop = FALSE]
    b_sel <- beta_scad[selected_vars]
    w_pred <- c(X_sel %*% b_sel)
    resid_full <- as.numeric(Y - w_pred)
    true_vars <- which(abs(bt_current_itr) > tol_zero)
    true_signal <- as.numeric(
      X[, true_vars, drop = FALSE] %*% bt_current_itr[true_vars]
    )
    signal_leakage <- true_signal - w_pred
    pilot_signal_leakage_mse_itr <- mean(signal_leakage ^ 2)
    pilot_residual_signal_correlation_itr <- if (
      sd(resid_full) > 0 && sd(true_signal) > 0
    ) {
      cor(resid_full, true_signal)
    } else {
      NA_real_
    }
    shared_prep_time <- proc.time()[["elapsed"]] - shared_prep_start
    alpha <- sas_uniform_mix

    # SAS_L: |e_i| * ||x_{i,S}|| (without J_S^{-1}).
    tryCatch({
      sas_l_prep_start <- proc.time()[["elapsed"]]
      if (length(selected_vars) == 0L) {
        pi_opt_au <- rep(1 / n, n)
      } else {
        score_active <- abs(resid_full) * sqrt(rowSums(X_sel ^ 2))
        if (any(!is.finite(score_active))) stop("Non-finite SAS-L sampling scores.")
        score_active <- pmax(score_active, 1e-8)
        if (!is.finite(sum(score_active))) stop("Non-finite SAS-L score sum.")
        pi_active <- score_active / sum(score_active)
        pi_opt_au <- (1 - alpha) * pi_active + alpha * (n ^ (-1))
      }
      sas_l_prep_time <- proc.time()[["elapsed"]] - sas_l_prep_start
      sas_l_fit <- fit_sas_weighted_scad(
        X, Y, pi_opt_au, r2,
        beta_truth = bt_current_itr
      )
      beta_hat_SAS_L_itr <- sas_l_fit$beta
      beta_refit_SAS_L_itr <- sas_l_fit$beta_refit
      diagnostics_SAS_L_itr <- sas_l_fit$diagnostics
      n_SAS_L_itr <- sas_l_fit$n_sub
      sas_l_selected_itr <- sas_l_fit$n_selected
      sas_l_pi_min_itr <- sas_l_fit$pi_min
      sas_l_pi_max_itr <- sas_l_fit$pi_max
      sas_l_pi_ess_itr <- sas_l_fit$pi_ess
      sas_l_weight_ratio_itr <- sas_l_fit$weight_ratio
      sampling_time_SAS_L_itr <- pilot_sampling_time_itr + shared_prep_time +
        sas_l_prep_time + sas_l_fit$sampling_seconds
      lqa_time_SAS_L_itr <- pilot_lqa_time_itr + sas_l_fit$lqa_seconds
      time_SAS_L_itr <- sampling_time_SAS_L_itr + lqa_time_SAS_L_itr
    }, error = function(e) {
      message(sprintf("Iteration %d r2=%d SAS_L failed: %s", itr, r2, conditionMessage(e)))
    })

    # SAS_A: |e_i| * ||J_S^{-1} x_{i,S}||.
    tryCatch({
      sas_a_prep_start <- proc.time()[["elapsed"]]
      if (length(selected_vars) == 0L) {
        pi_opt_j_au <- rep(1 / n, n)
      } else {
        # Regularization is restricted to the sampling-probability Hessian.
        X_pilot_sel <- X[sas_pilot$pilot_index, selected_vars, drop = FALSE]
        J_hat <- crossprod(X_pilot_sel) / nrow(X_pilot_sel)
        J_inv <- tryCatch(
          solve(J_hat),
          error = function(e) {
            J_regularized <- J_hat + diag(1e-8, nrow(J_hat))
            tryCatch(qr.solve(J_regularized),
                     error = function(e) solve(J_regularized))
          }
        )
        lev_active <- sqrt(rowSums((X_sel %*% J_inv) ^ 2))
        score_active_j <- abs(resid_full) * lev_active
        if (any(!is.finite(score_active_j))) stop("Non-finite SAS-A sampling scores.")
        score_active_j <- pmax(score_active_j, 1e-8)
        if (!is.finite(sum(score_active_j))) stop("Non-finite SAS-A score sum.")
        pi_active_j <- score_active_j / sum(score_active_j)
        pi_opt_j_au <- (1 - alpha) * pi_active_j + alpha * (n ^ (-1))
      }
      sas_a_prep_time <- proc.time()[["elapsed"]] - sas_a_prep_start
      sas_a_fit <- fit_sas_weighted_scad(
        X, Y, pi_opt_j_au, r2,
        beta_truth = bt_current_itr
      )
      beta_hat_SAS_A_itr <- sas_a_fit$beta
      beta_refit_SAS_A_itr <- sas_a_fit$beta_refit
      diagnostics_SAS_A_itr <- sas_a_fit$diagnostics
      n_SAS_A_itr <- sas_a_fit$n_sub
      sas_a_selected_itr <- sas_a_fit$n_selected
      sas_a_pi_min_itr <- sas_a_fit$pi_min
      sas_a_pi_max_itr <- sas_a_fit$pi_max
      sas_a_pi_ess_itr <- sas_a_fit$pi_ess
      sas_a_weight_ratio_itr <- sas_a_fit$weight_ratio
      sampling_time_SAS_A_itr <- pilot_sampling_time_itr + shared_prep_time +
        sas_a_prep_time + sas_a_fit$sampling_seconds
      lqa_time_SAS_A_itr <- pilot_lqa_time_itr + sas_a_fit$lqa_seconds
      time_SAS_A_itr <- sampling_time_SAS_A_itr + lqa_time_SAS_A_itr
    }, error = function(e) {
      message(sprintf("Iteration %d r2=%d SAS_A failed: %s", itr, r2, conditionMessage(e)))
    })
  }

  true_vars_itr <- which(abs(bt_current_itr) > tol_zero)
  if (all(is.finite(beta_hat_SAS_A_itr))) {
    sas_a_vars_itr <- which(abs(beta_hat_SAS_A_itr) > tol_zero)
    sas_a_missed_true_itr <- length(setdiff(true_vars_itr, sas_a_vars_itr))
    sas_a_false_positive_itr <- length(setdiff(sas_a_vars_itr, true_vars_itr))
  }
  if (all(is.finite(beta_hat_SAS_L_itr))) {
    sas_l_vars_itr <- which(abs(beta_hat_SAS_L_itr) > tol_zero)
    sas_l_missed_true_itr <- length(setdiff(true_vars_itr, sas_l_vars_itr))
    sas_l_false_positive_itr <- length(setdiff(sas_l_vars_itr, true_vars_itr))
  }

  tryCatch({
    if (r2 >= 2 * p) {
      sampling_start <- proc.time()[["elapsed"]]
      idx_iboss <- idx_IBOSS(r2, X, d = ncol(X))
      x_iboss <- X[idx_iboss, , drop = FALSE]
      y_iboss <- Y[idx_iboss]
      sampling_time_IBOSS_itr <- proc.time()[["elapsed"]] - sampling_start
      lqa_start <- proc.time()[["elapsed"]]
      fit_IBOSS <- fit_scad_gcv(
        x_iboss, y_iboss,
        gamma = scad_gamma,
        lambda_stage = "final"
      )
      lqa_time_IBOSS_itr <- proc.time()[["elapsed"]] - lqa_start
      beta_scad_IBOSS <- fit_IBOSS$beta
      beta_hat_IBOSS_itr <- beta_scad_IBOSS
      beta_refit_IBOSS_itr <- post_selection_diagnostic(
        x_iboss, y_iboss, rep(1, length(idx_iboss)), beta_scad_IBOSS
      )
      diagnostics_IBOSS_itr <- extract_fit_diagnostics(
        fit_IBOSS, idx_iboss, rep(1, length(idx_iboss)),
        beta_truth = bt_current_itr,
        gamma = scad_gamma
      )
      n_IBOSS_itr <- length(idx_iboss)
      time_IBOSS_itr <- sampling_time_IBOSS_itr + lqa_time_IBOSS_itr
    }
  }, error = function(e) {
    message(sprintf("Iteration %d r2=%d IBOSS failed: %s", itr, r2, conditionMessage(e)))
  })

  tryCatch({
    lev_prep_start <- proc.time()[["elapsed"]]
    XtX_inv <- safe_inverse(crossprod(X))
    leverage <- rowSums((X %*% XtX_inv) * X)
    pi_lev <- pmax(leverage, 1e-8)
    pi_lev <- pi_lev / sum(pi_lev)
    alpha_lev_mix <- 0.5
    pi_lev <- (1 - alpha_lev_mix) * pi_lev + alpha_lev_mix / n
    lev_prep_time <- proc.time()[["elapsed"]] - lev_prep_start
    lev_fit <- fit_sas_weighted_scad(
      X, Y, pi_lev, r2,
      beta_truth = bt_current_itr
    )
    beta_hat_LEV_itr <- lev_fit$beta
    beta_refit_LEV_itr <- lev_fit$beta_refit
    diagnostics_LEV_itr <- lev_fit$diagnostics
    n_LEV_itr <- lev_fit$n_sub
    sampling_time_LEV_itr <- lev_prep_time + lev_fit$sampling_seconds
    lqa_time_LEV_itr <- lev_fit$lqa_seconds
    time_LEV_itr <- sampling_time_LEV_itr + lqa_time_LEV_itr
  }, error = function(e) {
    message(sprintf("Iteration %d r2=%d LEV failed: %s", itr, r2, conditionMessage(e)))
  })

  list(
    beta_UNIF = beta_hat_UNIF_itr,
    beta_SAS_A = beta_hat_SAS_A_itr,
    beta_SAS_L = beta_hat_SAS_L_itr,
    beta_IBOSS = beta_hat_IBOSS_itr,
    beta_LEV = beta_hat_LEV_itr,
    beta_refit_UNIF = beta_refit_UNIF_itr,
    beta_refit_SAS_A = beta_refit_SAS_A_itr,
    beta_refit_SAS_L = beta_refit_SAS_L_itr,
    beta_refit_IBOSS = beta_refit_IBOSS_itr,
    beta_refit_LEV = beta_refit_LEV_itr,
    diagnostics_UNIF = diagnostics_UNIF_itr,
    diagnostics_SAS_A = diagnostics_SAS_A_itr,
    diagnostics_SAS_L = diagnostics_SAS_L_itr,
    diagnostics_IBOSS = diagnostics_IBOSS_itr,
    diagnostics_LEV = diagnostics_LEV_itr,
    diagnostics_PILOT = diagnostics_PILOT_itr,
    bt_current = bt_current_itr,
    x_center = data_result$x_center,
    x_scale = data_result$x_scale,
    y_center = data_result$y_center,
    y_scale = data_result$y_scale,
    sampling_time_UNIF = sampling_time_UNIF_itr,
    sampling_time_SAS_A = sampling_time_SAS_A_itr,
    sampling_time_SAS_L = sampling_time_SAS_L_itr,
    sampling_time_IBOSS = sampling_time_IBOSS_itr,
    sampling_time_LEV = sampling_time_LEV_itr,
    lqa_time_UNIF = lqa_time_UNIF_itr,
    lqa_time_SAS_A = lqa_time_SAS_A_itr,
    lqa_time_SAS_L = lqa_time_SAS_L_itr,
    lqa_time_IBOSS = lqa_time_IBOSS_itr,
    lqa_time_LEV = lqa_time_LEV_itr,
    time_UNIF = time_UNIF_itr,
    time_SAS_A = time_SAS_A_itr,
    time_SAS_L = time_SAS_L_itr,
    time_IBOSS = time_IBOSS_itr,
    time_LEV = time_LEV_itr,
    n_UNIF = n_UNIF_itr,
    n_SAS_A = n_SAS_A_itr,
    n_SAS_L = n_SAS_L_itr,
    n_IBOSS = n_IBOSS_itr,
    n_LEV = n_LEV_itr,
    pilot_selected = pilot_selected_itr,
    pilot_TP = pilot_TP_itr,
    pilot_FP = pilot_FP_itr,
    pilot_FN = pilot_FN_itr,
    pilot_exact = pilot_exact_itr,
    pilot_mse = pilot_mse_itr,
    pilot_signal_leakage_mse = pilot_signal_leakage_mse_itr,
    pilot_residual_signal_correlation = pilot_residual_signal_correlation_itr,
    sas_a_selected = sas_a_selected_itr,
    sas_l_selected = sas_l_selected_itr,
    sas_a_missed_true = sas_a_missed_true_itr,
    sas_l_missed_true = sas_l_missed_true_itr,
    sas_a_false_positive = sas_a_false_positive_itr,
    sas_l_false_positive = sas_l_false_positive_itr,
    sas_a_pi_min = sas_a_pi_min_itr,
    sas_a_pi_max = sas_a_pi_max_itr,
    sas_a_pi_ess = sas_a_pi_ess_itr,
    sas_a_weight_ratio = sas_a_weight_ratio_itr,
    sas_l_pi_min = sas_l_pi_min_itr,
    sas_l_pi_max = sas_l_pi_max_itr,
    sas_l_pi_ess = sas_l_pi_ess_itr,
    sas_l_weight_ratio = sas_l_weight_ratio_itr
  )
}

summarize_r2_results <- function(results, r2, test_moments) {
  beta_hat_UNIF <- t(vapply(results, function(x) x$beta_UNIF, numeric(p)))
  beta_hat_SAS_A <- t(vapply(results, function(x) x$beta_SAS_A, numeric(p)))
  beta_hat_SAS_L <- t(vapply(results, function(x) x$beta_SAS_L, numeric(p)))
  beta_hat_IBOSS <- t(vapply(results, function(x) x$beta_IBOSS, numeric(p)))
  beta_hat_LEV <- t(vapply(results, function(x) x$beta_LEV, numeric(p)))
  methods <- c("UNIF", "SAS_A", "SAS_L", "IBOSS", "LEV")
  beta_refit_by_method <- setNames(lapply(methods, function(method) {
    t(vapply(results, function(x) x[[paste0("beta_refit_", method)]], numeric(p)))
  }), methods)
  bt_current <- t(vapply(results, function(x) x$bt_current, numeric(p)))
  x_center <- t(vapply(results, function(x) x$x_center, numeric(p)))
  x_scale <- t(vapply(results, function(x) x$x_scale, numeric(p)))
  y_center <- vapply(results, function(x) x$y_center, numeric(1))
  y_scale <- vapply(results, function(x) x$y_scale, numeric(1))
  sampling_time_UNIF <- vapply(results, function(x) x$sampling_time_UNIF, numeric(1))
  sampling_time_SAS_A <- vapply(results, function(x) x$sampling_time_SAS_A, numeric(1))
  sampling_time_SAS_L <- vapply(results, function(x) x$sampling_time_SAS_L, numeric(1))
  sampling_time_IBOSS <- vapply(results, function(x) x$sampling_time_IBOSS, numeric(1))
  sampling_time_LEV <- vapply(results, function(x) x$sampling_time_LEV, numeric(1))
  lqa_time_UNIF <- vapply(results, function(x) x$lqa_time_UNIF, numeric(1))
  lqa_time_SAS_A <- vapply(results, function(x) x$lqa_time_SAS_A, numeric(1))
  lqa_time_SAS_L <- vapply(results, function(x) x$lqa_time_SAS_L, numeric(1))
  lqa_time_IBOSS <- vapply(results, function(x) x$lqa_time_IBOSS, numeric(1))
  lqa_time_LEV <- vapply(results, function(x) x$lqa_time_LEV, numeric(1))
  time_UNIF <- vapply(results, function(x) x$time_UNIF, numeric(1))
  time_SAS_A <- vapply(results, function(x) x$time_SAS_A, numeric(1))
  time_SAS_L <- vapply(results, function(x) x$time_SAS_L, numeric(1))
  time_IBOSS <- vapply(results, function(x) x$time_IBOSS, numeric(1))
  time_LEV <- vapply(results, function(x) x$time_LEV, numeric(1))
  n_UNIF <- vapply(results, function(x) x$n_UNIF, numeric(1))
  n_SAS_A <- vapply(results, function(x) x$n_SAS_A, numeric(1))
  n_SAS_L <- vapply(results, function(x) x$n_SAS_L, numeric(1))
  n_IBOSS <- vapply(results, function(x) x$n_IBOSS, numeric(1))
  n_LEV <- vapply(results, function(x) x$n_LEV, numeric(1))
  pilot_selected <- vapply(results, function(x) x$pilot_selected, numeric(1))
  pilot_TP <- vapply(results, function(x) x$pilot_TP, numeric(1))
  pilot_FP <- vapply(results, function(x) x$pilot_FP, numeric(1))
  pilot_FN <- vapply(results, function(x) x$pilot_FN, numeric(1))
  pilot_exact <- vapply(results, function(x) x$pilot_exact, numeric(1))
  pilot_mse <- vapply(results, function(x) x$pilot_mse, numeric(1))
  pilot_signal_leakage_mse <- vapply(
    results, function(x) x$pilot_signal_leakage_mse, numeric(1)
  )
  pilot_residual_signal_correlation <- vapply(
    results, function(x) x$pilot_residual_signal_correlation, numeric(1)
  )
  sas_a_selected <- vapply(results, function(x) x$sas_a_selected, numeric(1))
  sas_l_selected <- vapply(results, function(x) x$sas_l_selected, numeric(1))
  sas_a_missed_true <- vapply(results, function(x) x$sas_a_missed_true, numeric(1))
  sas_l_missed_true <- vapply(results, function(x) x$sas_l_missed_true, numeric(1))
  sas_a_false_positive <- vapply(results, function(x) x$sas_a_false_positive, numeric(1))
  sas_l_false_positive <- vapply(results, function(x) x$sas_l_false_positive, numeric(1))
  sas_a_pi_min <- vapply(results, function(x) x$sas_a_pi_min, numeric(1))
  sas_a_pi_max <- vapply(results, function(x) x$sas_a_pi_max, numeric(1))
  sas_a_pi_ess <- vapply(results, function(x) x$sas_a_pi_ess, numeric(1))
  sas_a_weight_ratio <- vapply(results, function(x) x$sas_a_weight_ratio, numeric(1))
  sas_l_pi_min <- vapply(results, function(x) x$sas_l_pi_min, numeric(1))
  sas_l_pi_max <- vapply(results, function(x) x$sas_l_pi_max, numeric(1))
  sas_l_pi_ess <- vapply(results, function(x) x$sas_l_pi_ess, numeric(1))
  sas_l_weight_ratio <- vapply(results, function(x) x$sas_l_weight_ratio, numeric(1))

  diff_UNIF <- beta_hat_UNIF - bt_current
  diff_SAS_A <- beta_hat_SAS_A - bt_current
  diff_SAS_L <- beta_hat_SAS_L - bt_current
  diff_IBOSS <- beta_hat_IBOSS - bt_current
  diff_LEV <- beta_hat_LEV - bt_current

  mse_iter_UNIF <- rowSums(diff_UNIF ^ 2)
  mse_iter_SAS_A <- rowSums(diff_SAS_A ^ 2)
  mse_iter_SAS_L <- rowSums(diff_SAS_L ^ 2)
  mse_iter_IBOSS <- rowSums(diff_IBOSS ^ 2)
  mse_iter_LEV <- rowSums(diff_LEV ^ 2)

  beta_by_method <- list(
    UNIF = beta_hat_UNIF,
    SAS_A = beta_hat_SAS_A,
    SAS_L = beta_hat_SAS_L,
    IBOSS = beta_hat_IBOSS,
    LEV = beta_hat_LEV
  )
  mspe_by_method <- lapply(beta_by_method, function(beta_hat) {
    raw_fit <- restore_raw_linear_fit(
      beta_hat, x_center, x_scale, y_center, y_scale
    )
    calculate_test_mspe(raw_fit$beta, raw_fit$intercept, test_moments)
  })
  mspe_iter_UNIF <- mspe_by_method$UNIF
  mspe_iter_SAS_A <- mspe_by_method$SAS_A
  mspe_iter_SAS_L <- mspe_by_method$SAS_L
  mspe_iter_IBOSS <- mspe_by_method$IBOSS
  mspe_iter_LEV <- mspe_by_method$LEV
  safe_mean <- function(x) {
    if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
  }

  mse_refit_by_method <- lapply(beta_refit_by_method, function(beta_refit) {
    rowSums((beta_refit - bt_current) ^ 2)
  })
  mspe_refit_by_method <- lapply(beta_refit_by_method, function(beta_refit) {
    raw_fit <- restore_raw_linear_fit(
      beta_refit, x_center, x_scale, y_center, y_scale
    )
    calculate_test_mspe(raw_fit$beta, raw_fit$intercept, test_moments)
  })
  refit_output <- list()
  for (method in methods) {
    refit_output[[paste0("mse_post_refit_iter_", method)]] <-
      mse_refit_by_method[[method]]
    refit_output[[paste0("mspe_post_refit_iter_", method)]] <-
      mspe_refit_by_method[[method]]
    refit_output[[paste0("mse_post_refit_", method)]] <-
      safe_mean(mse_refit_by_method[[method]])
    refit_output[[paste0("mspe_post_refit_", method)]] <-
      safe_mean(mspe_refit_by_method[[method]])
  }

  diagnostic_output <- list()
  diagnostic_names <- names(empty_fit_diagnostics())
  for (method in c(methods, "PILOT")) {
    for (field in diagnostic_names) {
      values <- vapply(results, function(x) {
        unname(x[[paste0("diagnostics_", method)]][field])
      }, numeric(1))
      diagnostic_output[[paste0(field, "_iter_", method)]] <- values
      diagnostic_output[[paste0(field, "_mean_", method)]] <- safe_mean(values)
    }
  }

  # Evaluate support recovery only after fitting; failed fits remain NA for
  # counts and count as failures in the exact-selection rate denominator.
  selection_by_method <- lapply(
    list(UNIF = beta_hat_UNIF, SAS_A = beta_hat_SAS_A,
         SAS_L = beta_hat_SAS_L, IBOSS = beta_hat_IBOSS, LEV = beta_hat_LEV),
    function(beta_hat) {
      valid <- rowSums(is.finite(beta_hat)) == p &
        rowSums(is.finite(bt_current)) == p
      estimated <- abs(beta_hat) > tol_zero
      truth <- abs(bt_current) > tol_zero
      selected <- rowSums(estimated)
      tp <- rowSums(estimated & truth)
      fp <- rowSums(estimated & !truth)
      fn <- rowSums(!estimated & truth)
      selected[!valid] <- tp[!valid] <- fp[!valid] <- fn[!valid] <- NA_real_
      exact <- as.numeric(fp == 0 & fn == 0)
      list(selected = selected, TP = tp, FP = fp, FN = fn, exact = exact)
    }
  )
  selection_output <- list()
  for (method in names(selection_by_method)) {
    metrics <- selection_by_method[[method]]
    for (metric in names(metrics)) {
      selection_output[[paste0(metric, "_iter_", method)]] <- metrics[[metric]]
    }
    selection_output[[paste0("selected_mean_", method)]] <- safe_mean(metrics$selected)
    selection_output[[paste0("TP_mean_", method)]] <- safe_mean(metrics$TP)
    selection_output[[paste0("FP_mean_", method)]] <- safe_mean(metrics$FP)
    selection_output[[paste0("FN_mean_", method)]] <- safe_mean(metrics$FN)
    selection_output[[paste0("exact_count_", method)]] <- sum(metrics$exact == 1, na.rm = TRUE)
    selection_output[[paste0("exact_rate_", method)]] <-
      sum(metrics$exact == 1, na.rm = TRUE) / length(results)
  }

  c(list(
    r2 = r2,
    mse_UNIF = safe_mean(mse_iter_UNIF),
    mse_SAS_A = safe_mean(mse_iter_SAS_A),
    mse_SAS_L = safe_mean(mse_iter_SAS_L),
    mse_IBOSS = safe_mean(mse_iter_IBOSS),
    mse_LEV = safe_mean(mse_iter_LEV),
    mspe_UNIF = safe_mean(mspe_iter_UNIF),
    mspe_SAS_A = safe_mean(mspe_iter_SAS_A),
    mspe_SAS_L = safe_mean(mspe_iter_SAS_L),
    mspe_IBOSS = safe_mean(mspe_iter_IBOSS),
    mspe_LEV = safe_mean(mspe_iter_LEV),
    success_UNIF = mean(is.finite(mse_iter_UNIF)),
    success_SAS_A = mean(is.finite(mse_iter_SAS_A)),
    success_SAS_L = mean(is.finite(mse_iter_SAS_L)),
    success_IBOSS = mean(is.finite(mse_iter_IBOSS)),
    success_LEV = mean(is.finite(mse_iter_LEV)),
    mse_iter_UNIF = mse_iter_UNIF,
    mse_iter_SAS_A = mse_iter_SAS_A,
    mse_iter_SAS_L = mse_iter_SAS_L,
    mse_iter_IBOSS = mse_iter_IBOSS,
    mse_iter_LEV = mse_iter_LEV,
    mspe_iter_UNIF = mspe_iter_UNIF,
    mspe_iter_SAS_A = mspe_iter_SAS_A,
    mspe_iter_SAS_L = mspe_iter_SAS_L,
    mspe_iter_IBOSS = mspe_iter_IBOSS,
    mspe_iter_LEV = mspe_iter_LEV,
    sampling_time_iter_UNIF = sampling_time_UNIF,
    sampling_time_iter_SAS_A = sampling_time_SAS_A,
    sampling_time_iter_SAS_L = sampling_time_SAS_L,
    sampling_time_iter_IBOSS = sampling_time_IBOSS,
    sampling_time_iter_LEV = sampling_time_LEV,
    lqa_time_iter_UNIF = lqa_time_UNIF,
    lqa_time_iter_SAS_A = lqa_time_SAS_A,
    lqa_time_iter_SAS_L = lqa_time_SAS_L,
    lqa_time_iter_IBOSS = lqa_time_IBOSS,
    lqa_time_iter_LEV = lqa_time_LEV,
    time_iter_UNIF = time_UNIF,
    time_iter_SAS_A = time_SAS_A,
    time_iter_SAS_L = time_SAS_L,
    time_iter_IBOSS = time_IBOSS,
    time_iter_LEV = time_LEV,
    sampling_time_UNIF = mean(sampling_time_UNIF, na.rm = TRUE),
    sampling_time_SAS_A = mean(sampling_time_SAS_A, na.rm = TRUE),
    sampling_time_SAS_L = mean(sampling_time_SAS_L, na.rm = TRUE),
    sampling_time_IBOSS = mean(sampling_time_IBOSS, na.rm = TRUE),
    sampling_time_LEV = mean(sampling_time_LEV, na.rm = TRUE),
    lqa_time_UNIF = mean(lqa_time_UNIF, na.rm = TRUE),
    lqa_time_SAS_A = mean(lqa_time_SAS_A, na.rm = TRUE),
    lqa_time_SAS_L = mean(lqa_time_SAS_L, na.rm = TRUE),
    lqa_time_IBOSS = mean(lqa_time_IBOSS, na.rm = TRUE),
    lqa_time_LEV = mean(lqa_time_LEV, na.rm = TRUE),
    time_UNIF = mean(time_UNIF, na.rm = TRUE),
    time_SAS_A = mean(time_SAS_A, na.rm = TRUE),
    time_SAS_L = mean(time_SAS_L, na.rm = TRUE),
    time_IBOSS = mean(time_IBOSS, na.rm = TRUE),
    time_LEV = mean(time_LEV, na.rm = TRUE),
    n_UNIF = mean(n_UNIF, na.rm = TRUE),
    n_SAS_A = mean(n_SAS_A, na.rm = TRUE),
    n_SAS_L = mean(n_SAS_L, na.rm = TRUE),
    n_IBOSS = mean(n_IBOSS, na.rm = TRUE),
    n_LEV = mean(n_LEV, na.rm = TRUE),
    pilot_selected_iter = pilot_selected,
    pilot_TP_iter = pilot_TP,
    pilot_FP_iter = pilot_FP,
    pilot_FN_iter = pilot_FN,
    pilot_exact_iter = pilot_exact,
    pilot_mse_iter = pilot_mse,
    pilot_signal_leakage_mse_iter = pilot_signal_leakage_mse,
    pilot_residual_signal_correlation_iter = pilot_residual_signal_correlation,
    pilot_selected_mean = mean(pilot_selected, na.rm = TRUE),
    pilot_TP_mean = safe_mean(pilot_TP),
    pilot_FP_mean = safe_mean(pilot_FP),
    pilot_FN_mean = safe_mean(pilot_FN),
    pilot_exact_count = sum(pilot_exact == 1, na.rm = TRUE),
    pilot_exact_rate = sum(pilot_exact == 1, na.rm = TRUE) / length(results),
    pilot_mse_mean = safe_mean(pilot_mse),
    pilot_signal_leakage_mse_mean = safe_mean(pilot_signal_leakage_mse),
    pilot_residual_signal_correlation_mean =
      safe_mean(pilot_residual_signal_correlation),
    sas_a_selected_mean = mean(sas_a_selected, na.rm = TRUE),
    sas_l_selected_mean = mean(sas_l_selected, na.rm = TRUE),
    sas_a_missed_true_mean = mean(sas_a_missed_true, na.rm = TRUE),
    sas_l_missed_true_mean = mean(sas_l_missed_true, na.rm = TRUE),
    sas_a_false_positive_mean = mean(sas_a_false_positive, na.rm = TRUE),
    sas_l_false_positive_mean = mean(sas_l_false_positive, na.rm = TRUE),
    sas_a_pi_min_mean = mean(sas_a_pi_min, na.rm = TRUE),
    sas_a_pi_max_mean = mean(sas_a_pi_max, na.rm = TRUE),
    sas_a_pi_ess_mean = mean(sas_a_pi_ess, na.rm = TRUE),
    sas_a_weight_ratio_mean = mean(sas_a_weight_ratio, na.rm = TRUE),
    sas_l_pi_min_mean = mean(sas_l_pi_min, na.rm = TRUE),
    sas_l_pi_max_mean = mean(sas_l_pi_max, na.rm = TRUE),
    sas_l_pi_ess_mean = mean(sas_l_pi_ess, na.rm = TRUE),
    sas_l_weight_ratio_mean = mean(sas_l_weight_ratio, na.rm = TRUE)
  ), refit_output, diagnostic_output, selection_output)
}

run_r2_experiment <- function(n, r2, cl = NULL, test_moments) {
  pb <- txtProgressBar(max = itr.max, style = 3)
  on.exit(close(pb), add = TRUE)

  results <- vector("list", itr.max)

  if (!is.null(cl) && length(cl) > 1L) {
    next_itr <- 1L
    initial_jobs <- min(length(cl), itr.max)

    for (worker in seq_len(initial_jobs)) {
      parallel:::sendCall(cl[[worker]], run_single_iteration, list(n = n, r2 = r2, itr = next_itr), tag = next_itr)
      next_itr <- next_itr + 1L
    }

    completed <- 0L
    while (completed < itr.max) {
      ans <- parallel:::recvOneResult(cl)
      results[[ans$tag]] <- ans$value
      completed <- completed + 1L
      setTxtProgressBar(pb, completed)

      if (next_itr <= itr.max) {
        parallel:::sendCall(cl[[ans$node]], run_single_iteration, list(n = n, r2 = r2, itr = next_itr), tag = next_itr)
        next_itr <- next_itr + 1L
      }
    }
  } else {
    for (itr in seq_len(itr.max)) {
      results[[itr]] <- run_single_iteration(n, r2, itr)
      setTxtProgressBar(pb, itr)
    }
  }

  summarize_r2_results(results, r2, test_moments)
}

run_data_case <- function(data_case) {
cat("\n============================================================\n")
cat("Running data case:", data_case, "\n")
cat("============================================================\n")

# ---- Main loop over the selected experiment grid ----
tb <- Sys.time()
cat(sprintf(
  "Generating independent test data with N_test = %d (chunk size %d).\n",
  n_test, test_chunk_size
))
test_moments <- make_test_moments(
  data_case = data_case,
  n_test = n_test,
  chunk_size = test_chunk_size
)
# A 500000 x 500 design matrix needs several GB per worker.
num_cores <- 50L
cat(sprintf("Running %d iterations per configuration with %d worker(s).\n", itr.max, num_cores))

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

  clusterExport(
    cl,
    varlist = c(
      "n", "p", "r1", "data_case", "all_noise_types", "tol_zero",
      "scad_gamma", "lambda_grid_control", "sas_uniform_mix",
      "run_post_selection_diagnostic",
      "idx_IBOSS", "fit_scad_gcv", "safe_inverse", "empty_iteration_result",
      "empty_fit_diagnostics", "post_selection_weighted_refit",
      "post_selection_diagnostic", "extract_fit_diagnostics",
      "make_case_seed", "standardize_linear_data",
      "parse_data_case", "make_equicorr_sigma", "generate_noise_X", "generate_linear_data", "generate_error",
      "make_weighted_lqa_lambda_grid", "scad_final_lambda_floor", "scad_final_lambda_tail",
      "fit_weighted_scad_lqa_given_lambda_r",
      "fit_weighted_scad_lqa_given_lambda",
      "select_lambda_weighted_lqa_gcv", "fit_sas_weighted_scad",
      "run_single_iteration"
    ),
    envir = environment()
  )
}

experiment_grid <- if (label == 0L) {
  data.frame(n = rep(n_seq[1L], length(r2_seq)), r2 = r2_seq)
} else {
  data.frame(n = n_seq, r2 = rep(r2_seq[1L], length(n_seq)))
}
n_results <- vector("list", nrow(experiment_grid))
for (k in seq_len(nrow(experiment_grid))) {
  current_n <- experiment_grid$n[k]
  current_r2 <- experiment_grid$r2[k]
  cat(sprintf("\n========== Running n = %d, r1 = %d, r2 = %d ==========\n",
              current_n, r1, current_r2))
  n_results[[k]] <- run_r2_experiment(current_n, current_r2, cl, test_moments)
  n_results[[k]]$n <- current_n
}

mse_UNIF_vec <- vapply(n_results, `[[`, numeric(1), "mse_UNIF")
mse_SAS_A_vec <- vapply(n_results, `[[`, numeric(1), "mse_SAS_A")
mse_SAS_L_vec <- vapply(n_results, `[[`, numeric(1), "mse_SAS_L")
mse_IBOSS_vec <- vapply(n_results, `[[`, numeric(1), "mse_IBOSS")
mse_LEV_vec <- vapply(n_results, `[[`, numeric(1), "mse_LEV")
mspe_UNIF_vec <- vapply(n_results, `[[`, numeric(1), "mspe_UNIF")
mspe_SAS_A_vec <- vapply(n_results, `[[`, numeric(1), "mspe_SAS_A")
mspe_SAS_L_vec <- vapply(n_results, `[[`, numeric(1), "mspe_SAS_L")
mspe_IBOSS_vec <- vapply(n_results, `[[`, numeric(1), "mspe_IBOSS")
mspe_LEV_vec <- vapply(n_results, `[[`, numeric(1), "mspe_LEV")
success_UNIF_vec <- vapply(n_results, `[[`, numeric(1), "success_UNIF")
success_SAS_A_vec <- vapply(n_results, `[[`, numeric(1), "success_SAS_A")
success_SAS_L_vec <- vapply(n_results, `[[`, numeric(1), "success_SAS_L")
success_IBOSS_vec <- vapply(n_results, `[[`, numeric(1), "success_IBOSS")
success_LEV_vec <- vapply(n_results, `[[`, numeric(1), "success_LEV")

sampling_time_UNIF_vec <- vapply(n_results, `[[`, numeric(1), "sampling_time_UNIF")
sampling_time_SAS_A_vec <- vapply(n_results, `[[`, numeric(1), "sampling_time_SAS_A")
sampling_time_SAS_L_vec <- vapply(n_results, `[[`, numeric(1), "sampling_time_SAS_L")
sampling_time_IBOSS_vec <- vapply(n_results, `[[`, numeric(1), "sampling_time_IBOSS")
sampling_time_LEV_vec <- vapply(n_results, `[[`, numeric(1), "sampling_time_LEV")
lqa_time_UNIF_vec <- vapply(n_results, `[[`, numeric(1), "lqa_time_UNIF")
lqa_time_SAS_A_vec <- vapply(n_results, `[[`, numeric(1), "lqa_time_SAS_A")
lqa_time_SAS_L_vec <- vapply(n_results, `[[`, numeric(1), "lqa_time_SAS_L")
lqa_time_IBOSS_vec <- vapply(n_results, `[[`, numeric(1), "lqa_time_IBOSS")
lqa_time_LEV_vec <- vapply(n_results, `[[`, numeric(1), "lqa_time_LEV")
time_UNIF_vec <- vapply(n_results, `[[`, numeric(1), "time_UNIF")
time_SAS_A_vec <- vapply(n_results, `[[`, numeric(1), "time_SAS_A")
time_SAS_L_vec <- vapply(n_results, `[[`, numeric(1), "time_SAS_L")
time_IBOSS_vec <- vapply(n_results, `[[`, numeric(1), "time_IBOSS")
time_LEV_vec <- vapply(n_results, `[[`, numeric(1), "time_LEV")
n_UNIF_vec <- vapply(n_results, `[[`, numeric(1), "n_UNIF")
n_SAS_A_vec <- vapply(n_results, `[[`, numeric(1), "n_SAS_A")
n_SAS_L_vec <- vapply(n_results, `[[`, numeric(1), "n_SAS_L")
n_IBOSS_vec <- vapply(n_results, `[[`, numeric(1), "n_IBOSS")
n_LEV_vec <- vapply(n_results, `[[`, numeric(1), "n_LEV")
pilot_selected_mean_vec <- vapply(n_results, `[[`, numeric(1), "pilot_selected_mean")
pilot_TP_mean_vec <- vapply(n_results, `[[`, numeric(1), "pilot_TP_mean")
pilot_FP_mean_vec <- vapply(n_results, `[[`, numeric(1), "pilot_FP_mean")
pilot_FN_mean_vec <- vapply(n_results, `[[`, numeric(1), "pilot_FN_mean")
pilot_exact_rate_vec <- vapply(n_results, `[[`, numeric(1), "pilot_exact_rate")
pilot_mse_mean_vec <- vapply(n_results, `[[`, numeric(1), "pilot_mse_mean")
pilot_signal_leakage_mse_mean_vec <- vapply(
  n_results, `[[`, numeric(1), "pilot_signal_leakage_mse_mean"
)
pilot_residual_signal_correlation_mean_vec <- vapply(
  n_results, `[[`, numeric(1), "pilot_residual_signal_correlation_mean"
)
sas_a_selected_mean_vec <- vapply(n_results, `[[`, numeric(1), "sas_a_selected_mean")
sas_l_selected_mean_vec <- vapply(n_results, `[[`, numeric(1), "sas_l_selected_mean")
sas_a_missed_true_mean_vec <- vapply(n_results, `[[`, numeric(1), "sas_a_missed_true_mean")
sas_l_missed_true_mean_vec <- vapply(n_results, `[[`, numeric(1), "sas_l_missed_true_mean")
sas_a_false_positive_mean_vec <- vapply(n_results, `[[`, numeric(1), "sas_a_false_positive_mean")
sas_l_false_positive_mean_vec <- vapply(n_results, `[[`, numeric(1), "sas_l_false_positive_mean")
sas_a_pi_min_mean_vec <- vapply(n_results, `[[`, numeric(1), "sas_a_pi_min_mean")
sas_a_pi_max_mean_vec <- vapply(n_results, `[[`, numeric(1), "sas_a_pi_max_mean")
sas_a_pi_ess_mean_vec <- vapply(n_results, `[[`, numeric(1), "sas_a_pi_ess_mean")
sas_a_weight_ratio_mean_vec <- vapply(n_results, `[[`, numeric(1), "sas_a_weight_ratio_mean")
sas_l_pi_min_mean_vec <- vapply(n_results, `[[`, numeric(1), "sas_l_pi_min_mean")
sas_l_pi_max_mean_vec <- vapply(n_results, `[[`, numeric(1), "sas_l_pi_max_mean")
sas_l_pi_ess_mean_vec <- vapply(n_results, `[[`, numeric(1), "sas_l_pi_ess_mean")
sas_l_weight_ratio_mean_vec <- vapply(n_results, `[[`, numeric(1), "sas_l_weight_ratio_mean")

for (res in n_results) {
  cat(sprintf("\nConfiguration: n=%d, r1=%d, r2=%d\n", res$n, r1, res$r2))
  cat(sprintf("\nr2=%d | MSE: UNIF=%.4f, SAS_A=%.4f, SAS_L=%.4f, IBOSS=%.4f, LEV=%.4f\n",
              res$r2, res$mse_UNIF, res$mse_SAS_A, res$mse_SAS_L, res$mse_IBOSS, res$mse_LEV))
  cat(sprintf("r2=%d | MSPE: UNIF=%.4f, SAS_A=%.4f, SAS_L=%.4f, IBOSS=%.4f, LEV=%.4f\n",
              res$r2, res$mspe_UNIF, res$mspe_SAS_A, res$mspe_SAS_L,
              res$mspe_IBOSS, res$mspe_LEV))
  cat(sprintf("r2=%d | Sampling time: UNIF=%.4f, SAS_A=%.4f, SAS_L=%.4f, IBOSS=%.4f, LEV=%.4f seconds\n",
              res$r2, res$sampling_time_UNIF, res$sampling_time_SAS_A,
              res$sampling_time_SAS_L, res$sampling_time_IBOSS, res$sampling_time_LEV))
  cat(sprintf("r2=%d | LQA time: UNIF=%.4f, SAS_A=%.4f, SAS_L=%.4f, IBOSS=%.4f, LEV=%.4f seconds\n",
              res$r2, res$lqa_time_UNIF, res$lqa_time_SAS_A,
              res$lqa_time_SAS_L, res$lqa_time_IBOSS, res$lqa_time_LEV))
  cat(sprintf("r2=%d | Time: UNIF=%.4f, SAS_A=%.4f, SAS_L=%.4f, IBOSS=%.4f, LEV=%.4f seconds\n",
              res$r2, res$time_UNIF, res$time_SAS_A, res$time_SAS_L, res$time_IBOSS, res$time_LEV))
  cat(sprintf("r2=%d | sample size: UNIF=%.1f, SAS_A=%.1f, SAS_L=%.1f, IBOSS=%.1f, LEV=%.1f\n",
              res$r2, res$n_UNIF, res$n_SAS_A, res$n_SAS_L, res$n_IBOSS, res$n_LEV))
  cat(sprintf("r2=%d | success: UNIF=%.2f, SAS_A=%.2f, SAS_L=%.2f, IBOSS=%.2f, LEV=%.2f\n",
              res$r2, res$success_UNIF, res$success_SAS_A, res$success_SAS_L,
              res$success_IBOSS, res$success_LEV))
}

te <- Sys.time()
cat("\nTotal time:", format(te - tb), "\n")

# ---- Summary table ----
summary_df <- data.frame(
  n = experiment_grid$n,
  n_test = rep(n_test, nrow(experiment_grid)),
  r1 = rep(r1, nrow(experiment_grid)),
  r2 = experiment_grid$r2,
  r = experiment_grid$r2,
  scad_gamma = rep(scad_gamma, nrow(experiment_grid)),
  pilot_lambda_grid_size = rep(
    lambda_grid_control$pilot$nlambda, nrow(experiment_grid)
  ),
  pilot_lambda_min_ratio_setting = rep(0.01, nrow(experiment_grid)),
  # This summary describes the nominal r2; method diagnostics use actual rows.
  final_lambda_grid_size = lambda_grid_control$final$nlambda +
    vapply(experiment_grid$r2, function(m) length(scad_final_lambda_tail(m, p)), integer(1L)),
  final_lambda_min_ratio_setting = scad_final_lambda_floor(experiment_grid$r2, p),
  sas_uniform_mix = rep(sas_uniform_mix, nrow(experiment_grid)),
  post_refit_is_diagnostic = rep(
    run_post_selection_diagnostic, nrow(experiment_grid)
  ),
  mse_UNIF = mse_UNIF_vec,
  `mse_SAS_A` = mse_SAS_A_vec,
  `mse_SAS_L` = mse_SAS_L_vec,
  mse_IBOSS = mse_IBOSS_vec,
  mse_LEV = mse_LEV_vec,
  mspe_UNIF = mspe_UNIF_vec,
  `mspe_SAS_A` = mspe_SAS_A_vec,
  `mspe_SAS_L` = mspe_SAS_L_vec,
  mspe_IBOSS = mspe_IBOSS_vec,
  mspe_LEV = mspe_LEV_vec,
  success_UNIF = success_UNIF_vec,
  `success_SAS_A` = success_SAS_A_vec,
  `success_SAS_L` = success_SAS_L_vec,
  success_IBOSS = success_IBOSS_vec,
  success_LEV = success_LEV_vec,
  sampling_time_UNIF = sampling_time_UNIF_vec,
  `sampling_time_SAS_A` = sampling_time_SAS_A_vec,
  `sampling_time_SAS_L` = sampling_time_SAS_L_vec,
  sampling_time_IBOSS = sampling_time_IBOSS_vec,
  sampling_time_LEV = sampling_time_LEV_vec,
  lqa_time_UNIF = lqa_time_UNIF_vec,
  `lqa_time_SAS_A` = lqa_time_SAS_A_vec,
  `lqa_time_SAS_L` = lqa_time_SAS_L_vec,
  lqa_time_IBOSS = lqa_time_IBOSS_vec,
  lqa_time_LEV = lqa_time_LEV_vec,
  time_UNIF = time_UNIF_vec,
  `time_SAS_A` = time_SAS_A_vec,
  `time_SAS_L` = time_SAS_L_vec,
  time_IBOSS = time_IBOSS_vec,
  time_LEV = time_LEV_vec,
  n_UNIF = n_UNIF_vec,
  `n_SAS_A` = n_SAS_A_vec,
  `n_SAS_L` = n_SAS_L_vec,
  n_IBOSS = n_IBOSS_vec,
  n_LEV = n_LEV_vec,
  pilot_selected_mean = pilot_selected_mean_vec,
  pilot_TP_mean = pilot_TP_mean_vec,
  pilot_FP_mean = pilot_FP_mean_vec,
  pilot_FN_mean = pilot_FN_mean_vec,
  pilot_exact_rate = pilot_exact_rate_vec,
  pilot_mse_mean = pilot_mse_mean_vec,
  pilot_signal_leakage_mse_mean = pilot_signal_leakage_mse_mean_vec,
  pilot_residual_signal_correlation_mean =
    pilot_residual_signal_correlation_mean_vec,
  sas_a_selected_mean = sas_a_selected_mean_vec,
  sas_l_selected_mean = sas_l_selected_mean_vec,
  sas_a_missed_true_mean = sas_a_missed_true_mean_vec,
  sas_l_missed_true_mean = sas_l_missed_true_mean_vec,
  sas_a_false_positive_mean = sas_a_false_positive_mean_vec,
  sas_l_false_positive_mean = sas_l_false_positive_mean_vec,
  sas_a_pi_min_mean = sas_a_pi_min_mean_vec,
  sas_a_pi_max_mean = sas_a_pi_max_mean_vec,
  sas_a_pi_ess_mean = sas_a_pi_ess_mean_vec,
  sas_a_weight_ratio_mean = sas_a_weight_ratio_mean_vec,
  sas_l_pi_min_mean = sas_l_pi_min_mean_vec,
  sas_l_pi_max_mean = sas_l_pi_max_mean_vec,
  sas_l_pi_ess_mean = sas_l_pi_ess_mean_vec,
  sas_l_weight_ratio_mean = sas_l_weight_ratio_mean_vec,
  check.names = FALSE
)
for (method in c("UNIF", "SAS_A", "SAS_L", "IBOSS", "LEV")) {
  for (metric in c("selected_mean", "TP_mean", "FP_mean", "FN_mean",
                   "exact_count", "exact_rate")) {
    field <- paste0(metric, "_", method)
    summary_df[[field]] <- vapply(n_results, `[[`, numeric(1), field)
  }
  for (metric in c("mse_post_refit", "mspe_post_refit")) {
    field <- paste0(metric, "_", method)
    summary_df[[field]] <- vapply(n_results, `[[`, numeric(1), field)
  }
  for (diagnostic in names(empty_fit_diagnostics())) {
    field <- paste0(diagnostic, "_mean_", method)
    summary_df[[field]] <- vapply(n_results, `[[`, numeric(1), field)
  }
}
for (diagnostic in names(empty_fit_diagnostics())) {
  field <- paste0(diagnostic, "_mean_PILOT")
  summary_df[[field]] <- vapply(n_results, `[[`, numeric(1), field)
}
print(summary_df)

# ---- Iteration-level MSE, MSPE and support-recovery table ----
iter_summary_df <- do.call(
  rbind,
  lapply(n_results, function(res) {
    do.call(rbind, lapply(c("UNIF", "SAS_A", "SAS_L", "IBOSS", "LEV"), function(method) {
      data.frame(
        data_case = data_case, n = res$n, n_test = n_test, r1 = r1,
        r2 = res$r2, r = res$r2,
        Method = method, mse = res[[paste0("mse_iter_", method)]],
        mspe = res[[paste0("mspe_iter_", method)]],
        primary_estimator = "penalized_SCAD",
        post_refit_is_diagnostic = run_post_selection_diagnostic,
        mse_post_refit = res[[paste0("mse_post_refit_iter_", method)]],
        mspe_post_refit = res[[paste0("mspe_post_refit_iter_", method)]],
        iteration = seq_along(res[[paste0("mse_iter_", method)]]),
        sampling_seconds = res[[paste0("sampling_time_iter_", method)]],
        lqa_seconds = res[[paste0("lqa_time_iter_", method)]],
        time_seconds = res[[paste0("time_iter_", method)]],
        selected = res[[paste0("selected_iter_", method)]],
        TP = res[[paste0("TP_iter_", method)]],
        FP = res[[paste0("FP_iter_", method)]],
        FN = res[[paste0("FN_iter_", method)]],
        exact = res[[paste0("exact_iter_", method)]],
        lambda = res[[paste0("lambda_iter_", method)]],
        lambda_max = res[[paste0("lambda_max_iter_", method)]],
        lambda_min = res[[paste0("lambda_min_iter_", method)]],
        lambda_ratio = res[[paste0("lambda_ratio_iter_", method)]],
        lambda_min_ratio = res[[paste0("lambda_min_ratio_iter_", method)]],
        lambda_grid_size = res[[paste0("lambda_grid_size_iter_", method)]],
        best_id = res[[paste0("best_id_iter_", method)]],
        gcv_min = res[[paste0("gcv_min_iter_", method)]],
        df_gcv = res[[paste0("df_gcv_iter_", method)]],
        gcv_relative_gap = res[[paste0("gcv_relative_gap_iter_", method)]],
        accepted_lambda_count = res[[paste0("accepted_lambda_count_iter_", method)]],
        lambda_boundary = res[[paste0("lambda_boundary_iter_", method)]],
        scad_flat_threshold = res[[paste0("scad_flat_threshold_iter_", method)]],
        beta_min_true = res[[paste0("beta_min_true_iter_", method)]],
        scad_threshold_ratio = res[[paste0("scad_threshold_ratio_iter_", method)]],
        sample_unique = res[[paste0("sample_unique_iter_", method)]],
        sample_unique_ratio = res[[paste0("sample_unique_ratio_iter_", method)]],
        sample_weight_ess = res[[paste0("sample_weight_ess_iter_", method)]],
        sample_weight_ess_ratio = res[[paste0("sample_weight_ess_ratio_iter_", method)]],
        sample_weight_cv = res[[paste0("sample_weight_cv_iter_", method)]],
        sample_weight_ratio = res[[paste0("sample_weight_ratio_iter_", method)]],
        pilot_selected = res$pilot_selected_iter,
        pilot_TP = res$pilot_TP_iter,
        pilot_FP = res$pilot_FP_iter,
        pilot_FN = res$pilot_FN_iter,
        pilot_exact = res$pilot_exact_iter,
        pilot_mse = res$pilot_mse_iter,
        pilot_signal_leakage_mse = res$pilot_signal_leakage_mse_iter,
        pilot_residual_signal_correlation =
          res$pilot_residual_signal_correlation_iter,
        pilot_lambda = res$lambda_iter_PILOT,
        pilot_lambda_min = res$lambda_min_iter_PILOT,
        pilot_lambda_ratio = res$lambda_ratio_iter_PILOT,
        pilot_lambda_min_ratio = res$lambda_min_ratio_iter_PILOT,
        pilot_lambda_grid_size = res$lambda_grid_size_iter_PILOT,
        pilot_scad_threshold_ratio = res$scad_threshold_ratio_iter_PILOT,
        pilot_gcv_relative_gap = res$gcv_relative_gap_iter_PILOT,
        pilot_lambda_boundary = res$lambda_boundary_iter_PILOT,
        pilot_sample_unique_ratio = res$sample_unique_ratio_iter_PILOT
      )
    }))
  })
)

# Plotting is deferred until every data case has finished and its CSV files
# have been saved. The final figures use the shared boxplot layout.

write.csv(summary_df,
          file = file.path(RESULT_DIR, paste0("scad_compare_summary_", data_case, ".csv")),
          row.names = FALSE)

write.csv(iter_summary_df,
          file = file.path(RESULT_DIR, paste0("scad_compare_iter_summary_", data_case, ".csv")),
          row.names = FALSE)
}

for (data_case in data_cases) {
  run_data_case(data_case)
}

# ---- Final composite figures: mean MSE/MSPE with iteration-level intervals ----
plot_shared_script <- file.path(script_dir, "plot_mse_boxplot_shared.R")
if (!file.exists(plot_shared_script)) {
  stop("Missing plotting script: ", plot_shared_script)
}
source(plot_shared_script)
plot_x_var <- if (label == 1L) "n" else "r2"

for (q_value in q_values) {
  output_layout <- paste0("1x", length(noise_types))
  save_composite(
    q_values = q_value,
    ncol = length(noise_types),
    nrow = 1,
    show_q = FALSE,
    metric = "mse",
    output_name = paste0(
      "linear_compare_log_mse_boxplot_q",
      q_value,
      "_",
      output_layout
    ),
    output_width = 16,
    output_height = 4.8,
    distribution_order = noise_types,
    data_dir = RESULT_DIR,
    output_dir = FIGURE_DIR,
    x_var = plot_x_var
  )

  save_composite(
    q_values = q_value,
    ncol = length(noise_types),
    nrow = 1,
    show_q = FALSE,
    metric = "mspe",
    output_name = paste0(
      "linear_compare_log_mspe_boxplot_q",
      q_value,
      "_",
      output_layout
    ),
    output_width = 16,
    output_height = 4.8,
    distribution_order = noise_types,
    data_dir = RESULT_DIR,
    output_dir = FIGURE_DIR,
    x_var = plot_x_var
  )
}

# ---- Cause diagnostics for SAS performance ----
diagnostic_script <- file.path(script_dir, "analyze_sas_diagnostics.R")
if (!file.exists(diagnostic_script)) {
  stop("Missing diagnostic analysis script: ", diagnostic_script)
}
source(diagnostic_script)
run_sas_diagnostic_analysis(RESULT_DIR, data_cases = data_cases)
