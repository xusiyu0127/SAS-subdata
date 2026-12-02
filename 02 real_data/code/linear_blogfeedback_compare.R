### Real data comparison: SCAD + SAS_A / SAS_L vs SCAD + UNIF / IBOSS / LEV
### Data: BlogFeedback. Use the official train/test files and report MSPE.
### SAS_A uses |e_i| * ||J_S^{-1} x_{i,S}||; SAS_L uses |e_i| * ||x_{i,S}||.
set.seed(1)
rm(list = ls())
gc()

library(Rcpp)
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
RESULT_DIR <- normalizePath(file.path(script_dir, "..", "data"), winslash = "/", mustWork = FALSE)
dir.create(RESULT_DIR, recursive = TRUE, showWarnings = FALSE)
sourceCpp(file.path(script_dir, "getIdxRcpp.cpp"))
sourceCpp(file.path(script_dir, "lqaRcpp.cpp"))

idx_IBOSS <- function(k, Z, d = ncol(Z)) {
  if (d < 1) {
    return(integer(0))
  }
  
  r <- max(1L, as.integer(k / d / 2))
  idx <- unique(getIdx_cpp(r, Z[, 1]))
  
  if (d >= 2) {
    for (j in 2:d) {
      tmp <- getIdxR_cpp(r, Z[, j], idx)
      idx <- unique(c(idx, tmp))
    }
  }
  
  idx
}

# ---- Parameters ----
n <- NA_integer_
p <- NA_integer_
itr.max <- 100
r1 <- 1000
r2_seq <- c(600, 800, 1000, 1500, 2000, 5000)

# Numerical settings for the real-data LQA implementation.
# rho_init constructs the common ridge initializer; rho_iter remains fixed
# throughout each paper-formula LQA fit and is also used in GCV.
lqa_control <- list(
  rho_init = 1e-4, rho_iter = 1e-8,
  eps_lqa = 1e-6, tol_zero = 1e-6,
  tol_lqa = 1e-5, tol_kkt = 1e-4,
  max_iter = 3000L, linear_solve_tol = 1e-8
)
tol_zero <- lqa_control$tol_zero
# The pilot uses a 0.01 lower-bound ratio. FULL and final subdata fits use
# the Dsmooth extension based on their actual fitting dimensions.
lambda_grid_control <- list(pilot = list(nlambda = 100L),
                            final = list(nlambda = 100L))
DATA_SEED <- 20260613
DATA_DIR <- RESULT_DIR
BLOG_TRAIN_FILE <- file.path(DATA_DIR, "blogData_train.csv")
BLOG_TEST_PATTERN <- "^blogData_test.*\\.csv$"

# ---- Real data setup ----
data_cases <- c("blogfeedback")

standardize_train_test_data <- function(X_train_raw, Y_train_raw, X_test_raw, Y_test_raw) {
  x_center <- colMeans(X_train_raw)
  x_scale <- apply(X_train_raw, 2, sd)
  x_scale[!is.finite(x_scale) | x_scale <= 0] <- 1
  
  y_center <- mean(Y_train_raw)
  y_scale <- sd(Y_train_raw)
  if (!is.finite(y_scale) || y_scale <= 0) {
    y_scale <- 1
  }
  
  X_train <- sweep(sweep(X_train_raw, 2, x_center, "-"), 2, x_scale, "/")
  X_test <- sweep(sweep(X_test_raw, 2, x_center, "-"), 2, x_scale, "/")
  Y_train <- as.numeric((Y_train_raw - y_center) / y_scale)
  Y_test <- as.numeric((Y_test_raw - y_center) / y_scale)
  
  list(
    X_train = X_train,
    Y_train = Y_train,
    X_test = X_test,
    Y_test = Y_test,
    x_center = x_center,
    x_scale = x_scale,
    y_center = y_center,
    y_scale = y_scale
  )
}

prepare_blogfeedback_data <- function(train_file = BLOG_TRAIN_FILE,
                                      test_pattern = BLOG_TEST_PATTERN) {
  train_dat <- read.csv(train_file, header = FALSE, check.names = FALSE)
  test_files <- list.files(DATA_DIR, pattern = test_pattern, full.names = TRUE)
  test_files <- sort(test_files)
  if (length(test_files) == 0L) {
    stop("Cannot find BlogFeedback test files.")
  }
  
  test_list <- lapply(test_files, read.csv, header = FALSE, check.names = FALSE)
  test_dat <- do.call(rbind, test_list)
  
  if (ncol(train_dat) != ncol(test_dat)) {
    stop("BlogFeedback train/test files have different numbers of columns.")
  }
  if (!all(complete.cases(train_dat)) || !all(complete.cases(test_dat))) {
    stop("BlogFeedback contains missing values.")
  }
  
  response_col <- ncol(train_dat)
  feature_cols <- paste0("x", seq_len(response_col - 1L))
  colnames(train_dat) <- c(feature_cols, "comments")
  colnames(test_dat) <- c(feature_cols, "comments")
  
  X_train_raw <- as.matrix(train_dat[, feature_cols, drop = FALSE])
  X_test_raw <- as.matrix(test_dat[, feature_cols, drop = FALSE])
  storage.mode(X_train_raw) <- "double"
  storage.mode(X_test_raw) <- "double"
  Y_train_raw <- as.numeric(train_dat$comments)
  Y_test_raw <- as.numeric(test_dat$comments)
  
  sd_train <- apply(X_train_raw, 2, sd)
  keep_cols <- is.finite(sd_train) & sd_train > 1e-8
  if (!any(keep_cols)) {
    stop("All feature columns have zero or invalid training variance.")
  }
  X_train_raw <- X_train_raw[, keep_cols, drop = FALSE]
  X_test_raw <- X_test_raw[, keep_cols, drop = FALSE]
  feature_cols <- feature_cols[keep_cols]
  
  standardized <- standardize_train_test_data(
    X_train_raw = X_train_raw,
    Y_train_raw = Y_train_raw,
    X_test_raw = X_test_raw,
    Y_test_raw = Y_test_raw
  )
  
  c(
    standardized,
    list(
      feature_cols = feature_cols,
      Y_train_raw = Y_train_raw,
      Y_test_raw = Y_test_raw,
      train_file = normalizePath(train_file, winslash = "/", mustWork = TRUE),
      test_files = normalizePath(test_files, winslash = "/", mustWork = TRUE)
    )
  )
}


# ---- Helper functions ----
fit_scad_gcv <- function(x_simp, y_simp, gamma = 3.7,
                         lambda_stage = c("final", "pilot"),
                         stop_on_failure = TRUE) {
  lambda_stage <- match.arg(lambda_stage)
  lambda_grid <- make_weighted_lqa_lambda_grid(
    x_simp, y_simp, rep(1, nrow(x_simp)),
    nlambda = lambda_grid_control[[lambda_stage]]$nlambda,
    lambda_stage = lambda_stage
  )
  fit <- select_lambda_weighted_lqa_gcv(
    X_sub = x_simp, y_sub = y_simp,
    w_sub = rep(1, nrow(x_simp)), lambda_grid = lambda_grid,
    gamma = gamma
  )
  if (stop_on_failure && !isTRUE(fit$success)) {
    stop("SCAD GCV failed: ", fit$failure_reason)
  }
  fit
}

fit_full_scad_benchmark <- function(X, Y, return_fit = FALSE) {
  full_fit <- fit_scad_gcv(X, Y, gamma = 3.7,
                            stop_on_failure = !return_fit)
  if (return_fit) return(full_fit)
  beta_full <- full_fit$beta
  
  if (length(beta_full) != ncol(X)) {
    stop("FULL benchmark beta length does not match the number of predictors.")
  }
  
  beta_full
}

compute_test_mspe <- function(beta_hat) {
  if (length(beta_hat) != ncol(X_test) || any(!is.finite(beta_hat))) {
    return(NA_real_)
  }
  
  pred_standardized <- as.numeric(X_test %*% beta_hat)
  pred_raw <- y_center + y_scale * pred_standardized
  mean((Y_test_raw - pred_raw) ^ 2)
}

safe_inverse <- function(mat) {
  tryCatch(
    solve(mat),
    error = function(e) qr.solve(mat, diag(nrow(mat)))
  )
}

# Real-data diagnostics describe the fitted model; FULL is not a known truth.
make_fit_diagnostics <- function(fit = NULL, sample_index = integer(0),
                                 sample_weights = numeric(0),
                                 failure_reason = NA_character_) {
  out <- list(
    success = isTRUE(fit$success), failure_reason = failure_reason,
    sampling_fallback = FALSE, sampling_fallback_reason = NA_character_,
    lambda = NA_real_, lambda_max = NA_real_, lambda_min = NA_real_,
    lambda_ratio = NA_real_, lambda_min_ratio = NA_real_,
    lambda_grid_size = 0L, best_id = NA_integer_, lambda_boundary = NA,
    gcv_min = NA_real_, df_gcv = NA_real_, gcv_relative_gap = NA_real_,
    accepted_lambda_count = 0L, iterations = NA_integer_,
    kkt_active = NA_real_, kkt_inactive = NA_real_, ridge_eps = NA_real_,
    initialization = NA_character_, objective = NA_real_,
    objective_max_increase = NA_real_, descent_backtracks = NA_integer_,
    ridge_reductions = NA_integer_,
    rho_init = lqa_control$rho_init, rho_iter = lqa_control$rho_iter,
    eps_lqa = lqa_control$eps_lqa, tol_zero = lqa_control$tol_zero,
    tol_lqa = lqa_control$tol_lqa, tol_kkt = lqa_control$tol_kkt,
    max_iter = lqa_control$max_iter, linear_solve_tol = lqa_control$linear_solve_tol,
    ridge_objective = NA_real_, ridge_objective_max_increase = NA_real_,
    objective_increase_count = NA_integer_, ridge_objective_increase_count = NA_integer_,
    linear_residual_max = NA_real_, step_size = NA_real_,
    total_path_iterations = 0L,
    selected_count = NA_integer_, sample_size = length(sample_index),
    sample_unique = length(unique(sample_index)),
    sample_unique_ratio = NA_real_, sample_weight_ess = NA_real_,
    sample_weight_ess_ratio = NA_real_, sample_weight_cv = NA_real_,
    sample_weight_ratio = NA_real_
  )
  if (length(sample_index) > 0L) {
    out$sample_unique_ratio <- out$sample_unique / length(sample_index)
  }
  if (length(sample_weights) > 0L && all(is.finite(sample_weights)) &&
      all(sample_weights > 0)) {
    m <- length(sample_weights)
    out$sample_weight_ess <- sum(sample_weights)^2 / sum(sample_weights^2)
    out$sample_weight_ess_ratio <- out$sample_weight_ess / m
    out$sample_weight_cv <- if (m > 1L) sd(sample_weights) / mean(sample_weights) else 0
    out$sample_weight_ratio <- max(sample_weights) / min(sample_weights)
  }
  if (is.null(fit)) return(out)
  if (!isTRUE(fit$success) && is.na(out$failure_reason)) {
    out$failure_reason <- fit$failure_reason
  }
  grid <- fit$lambda_grid
  out$lambda_grid_size <- length(grid)
  if (length(grid) > 0L && all(is.finite(grid))) {
    out$lambda_max <- max(grid)
    out$lambda_min <- min(grid)
    if (out$lambda_max > 0) out$lambda_min_ratio <- out$lambda_min / out$lambda_max
  }
  out$accepted_lambda_count <- sum(is.finite(fit$gcv))
  if (!is.null(fit$diagnostics$total_iterations)) {
    out$total_path_iterations <- sum(fit$diagnostics$total_iterations)
  }
  if (!isTRUE(fit$success)) return(out)
  j <- fit$best_id
  out$lambda <- fit$lambda
  out$best_id <- j
  out$lambda_boundary <- j %in% c(1L, length(grid))
  if (out$lambda_max > 0) out$lambda_ratio <- fit$lambda / out$lambda_max
  out$gcv_min <- fit$gcv[j]
  out$df_gcv <- fit$df[j]
  finite_gcv <- sort(fit$gcv[is.finite(fit$gcv)])
  if (length(finite_gcv) >= 2L) {
    out$gcv_relative_gap <- (finite_gcv[2L] - finite_gcv[1L]) /
      max(abs(finite_gcv[1L]), .Machine$double.eps)
  }
  for (field in c("iterations", "kkt_active", "kkt_inactive", "ridge_eps")) {
    out[[field]] <- fit$diagnostics[[field]][j]
  }
  for (field in c("initialization", "objective", "objective_max_increase",
                  "descent_backtracks", "ridge_reductions", "rho_init", "rho_iter",
                  "eps_lqa", "tol_zero", "tol_lqa", "tol_kkt", "max_iter", "linear_solve_tol",
                  "ridge_objective", "ridge_objective_max_increase", "objective_increase_count",
                  "ridge_objective_increase_count", "linear_residual_max", "step_size")) {
    if (!is.null(fit$diagnostics[[field]])) out[[field]] <- fit$diagnostics[[field]][j]
  }
  out$selected_count <- sum(abs(fit$beta) > tol_zero)
  out
}

make_lambda_diagnostics <- function(fit = NULL) {
  if (is.null(fit) || is.null(fit$diagnostics)) {
    return(data.frame(lambda = numeric(0), accepted = logical(0),
                      iterations = integer(0), ridge_eps = numeric(0),
                      kkt_active = numeric(0), kkt_inactive = numeric(0),
                      failure_reason = character(0),
                      initialization = character(0), objective = numeric(0),
                      objective_warm = numeric(0), objective_ridge = numeric(0),
                      warm_accepted = logical(0), ridge_accepted = logical(0),
                      warm_failure_reason = character(0), ridge_failure_reason = character(0),
                      total_iterations = integer(0),
                      objective_max_increase = numeric(0), descent_backtracks = integer(0),
                      ridge_reductions = integer(0),
                      rho_init = numeric(0), rho_iter = numeric(0),
                      eps_lqa = numeric(0), tol_zero = numeric(0), tol_lqa = numeric(0),
                      tol_kkt = numeric(0), max_iter = integer(0), linear_solve_tol = numeric(0),
                      ridge_objective = numeric(0), ridge_objective_max_increase = numeric(0),
                      objective_increase_count = integer(0), ridge_objective_increase_count = integer(0),
                      linear_residual_max = numeric(0), step_size = numeric(0),
                      gcv = numeric(0),
                      df_gcv = numeric(0), selected = logical(0)))
  }
  out <- fit$diagnostics
  out$gcv <- fit$gcv
  out$df_gcv <- fit$df
  out$selected <- FALSE
  if (isTRUE(fit$success)) out$selected[fit$best_id] <- TRUE
  out
}

build_diagnostic_tables <- function(records, lambda_records, phase_times,
                                     n, p, r1, r2, iteration,
                                     data_case = "blogfeedback") {
  metadata <- function(method) {
    data.frame(data_case = data_case, n = n, p = p, r1 = r1, r2 = r2,
               iteration = iteration, Method = method, stringsAsFactors = FALSE)
  }
  fit_rows <- lapply(names(records), function(method) {
    cbind(metadata(method), as.data.frame(records[[method]], stringsAsFactors = FALSE),
          data.frame(sampling_time = phase_times[method, "sampling"],
                     lqa_time = phase_times[method, "lqa"],
                     prediction_time = phase_times[method, "prediction"],
                     time = sum(phase_times[method, c("sampling", "lqa")])))
  })
  lambda_rows <- lapply(names(records), function(method) {
    rows <- lambda_records[[method]]
    if (is.null(rows) || nrow(rows) == 0L) return(NULL)
    cbind(metadata(method)[rep(1L, nrow(rows)), , drop = FALSE], rows)
  })
  lambda_table <- do.call(rbind, lambda_rows)
  if (is.null(lambda_table)) {
    lambda_table <- cbind(metadata(names(records)[1L])[FALSE, , drop = FALSE],
                          make_lambda_diagnostics())
  }
  list(fit = do.call(rbind, fit_rows), lambda = lambda_table)
}

scad_final_lambda_floor <- function(m, p) {
  pmin(0.008, pmax(0.005, 0.008 * sqrt(p / m)))
}

scad_final_lambda_tail <- function(m, p) {
  ratio <- m / p
  log_floor <- min(0.01, max(0.005, 0.008 * sqrt(400 * log(p) / (m * log(500)))))
  band_floor <- if (ratio <= 1) 0.008 else if (ratio <= 2) 0.006 else 0.005
  tail <- exp(seq(log(0.01), log(0.005), length.out = 21L))[-1L]
  tail[length(tail)] <- 0.005
  # Retain the same candidate boundaries as the frozen comparison path.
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
                                               lambda, gamma = 3.7,
                                               max_iter = lqa_control$max_iter,
                                               eps_lqa = lqa_control$eps_lqa,
                                               tol_lqa = lqa_control$tol_lqa,
                                               rho_init = lqa_control$rho_init,
                                               rho_iter = lqa_control$rho_iter,
                                               beta_init = NULL,
                                               tol_kkt = lqa_control$tol_kkt,
                                               tol_zero = lqa_control$tol_zero,
                                               linear_solve_tol = lqa_control$linear_solve_tol) {
  p <- ncol(X_sub)
  m <- nrow(X_sub)
  objective_history <- ridge_objective_history <- numeric(0)
  objective_max_increase <- ridge_objective_max_increase <- 0
  objective_increase_count <- ridge_objective_increase_count <- 0L
  linear_residual_max <- 0
  step_size <- Inf
  diagnostics <- function() list(
    rho_init = rho_init, rho_iter = rho_iter, ridge_eps = rho_iter,
    objective_history = objective_history,
    ridge_objective_history = ridge_objective_history,
    objective_max_increase = objective_max_increase,
    ridge_objective_max_increase = ridge_objective_max_increase,
    objective_increase_count = objective_increase_count,
    ridge_objective_increase_count = ridge_objective_increase_count,
    linear_residual_max = linear_residual_max, step_size = step_size,
    descent_backtracks = 0L, ridge_reductions = 0L
  )
  fail_result <- function(reason, iterations = 0L,
                          kkt = c(active = Inf, inactive = Inf)) {
    c(list(beta = rep(NA_real_, p), scad_weight = rep(NA_real_, p),
           success = FALSE, iterations = iterations,
           kkt_active = unname(kkt["active"]),
           kkt_inactive = unname(kkt["inactive"]), failure_reason = reason),
      diagnostics())
  }
  settings <- c(lambda, gamma, max_iter, eps_lqa, tol_lqa, rho_init,
                rho_iter, tol_kkt, tol_zero, linear_solve_tol)
  if (any(!is.finite(settings)) || lambda < 0 || gamma <= 2 ||
      max_iter < 0 || max_iter != floor(max_iter) || eps_lqa <= 0 ||
      tol_lqa <= 0 || rho_init < 0 || rho_iter <= 0 || tol_kkt < 0 ||
      tol_zero < 0 || linear_solve_tol <= 0) {
    return(fail_result("Invalid LQA numerical settings."))
  }
  H <- crossprod(X_sub, X_sub * w_sub) / m
  b_sub <- as.numeric(crossprod(X_sub, y_sub * w_sub) / m)
  constant <- sum(w_sub * y_sub^2) / (2 * m)
  scad_derivative <- function(beta) {
    a <- abs(beta)
    ifelse(a <= lambda, lambda,
           ifelse(a <= gamma * lambda, (gamma * lambda-a)/(gamma-1), 0))
  }
  metrics <- function(beta) {
    a <- abs(beta)
    penalty <- ifelse(a <= lambda, lambda*a,
      ifelse(a <= gamma*lambda, (-a^2+2*gamma*lambda*a-lambda^2)/(2*(gamma-1)),
             (gamma+1)*lambda^2/2))
    hbeta <- as.numeric(H %*% beta)
    value <- constant + sum(beta * (hbeta/2-b_sub)) + sum(penalty)
    gradient <- hbeta-b_sub
    active <- beta != 0
    derivative <- scad_derivative(beta)
    list(objective = value, ridge_objective = value+rho_iter*sum(beta^2)/2,
         kkt = c(active = max(c(0, abs(gradient[active] + derivative[active]*sign(beta[active])))),
                 inactive = max(c(0, abs(gradient[!active])-lambda))))
  }
  beta0 <- if (is.null(beta_init)) {
    tryCatch(as.numeric(solve(H + diag(rho_init, p), b_sub)),
             error = function(e) rep(NA_real_, p))
  } else as.numeric(beta_init)
  if (length(beta0) != p || any(!is.finite(beta0)))
    return(fail_result("Invalid ridge initialization."))
  old <- metrics(beta0)
  if (any(!is.finite(c(old$objective, old$ridge_objective))))
    return(fail_result("Non-finite initial SCAD objective."))
  objective_history <- old$objective
  ridge_objective_history <- old$ridge_objective
  kkt <- old$kkt
  for (lqa_iter in seq_len(max_iter)) {
    scad_weight <- scad_derivative(beta0)/pmax(abs(beta0), eps_lqa)
    A <- H + diag(scad_weight + rho_iter, p)
    # Literal linear-model reduction of the paper's LQA update. The original
    # objective is monitored, not used to force a different ridge or step.
    raw <- tryCatch(as.numeric(solve(A, b_sub)),
      error = function(e) tryCatch(as.numeric(qr.solve(A, b_sub)),
                                  error = function(e) rep(NA_real_, p)))
    if (length(raw) != p || any(!is.finite(raw)))
      return(fail_result("R linear solve failed.", lqa_iter, kkt))
    scale <- max(rowSums(abs(A))) * max(abs(raw)) + max(abs(b_sub))
    residual <- max(abs(as.numeric(A %*% raw)-b_sub))/max(scale, .Machine$double.xmin)
    linear_residual_max <- max(linear_residual_max, residual)
    if (!is.finite(residual) || residual > linear_solve_tol)
      return(fail_result("Linear-system residual exceeds tolerance.", lqa_iter, kkt))
    beta_new <- raw
    beta_new[abs(beta_new) < tol_zero] <- 0
    current <- metrics(beta_new)
    if (any(!is.finite(c(current$objective, current$ridge_objective))))
      return(fail_result("Non-finite LQA objective.", lqa_iter, kkt))
    increase <- current$objective-old$objective
    ridge_increase <- current$ridge_objective-old$ridge_objective
    objective_max_increase <- max(objective_max_increase, increase)
    ridge_objective_max_increase <- max(ridge_objective_max_increase, ridge_increase)
    # Counts exclude rises below a declared floating-point diagnostic threshold.
    objective_increase_count <- objective_increase_count + as.integer(increase > 1e-10*max(1, abs(old$objective)))
    ridge_objective_increase_count <- ridge_objective_increase_count + as.integer(ridge_increase > 1e-10*max(1, abs(old$ridge_objective)))
    objective_history <- c(objective_history, current$objective)
    ridge_objective_history <- c(ridge_objective_history, current$ridge_objective)
    step_size <- max(abs(beta_new-beta0))
    beta0 <- beta_new
    kkt <- current$kkt
    old <- current
    # A small step is necessary but never replaces the original-objective KKT.
    if (step_size < tol_lqa && all(is.finite(kkt)) && all(kkt <= tol_kkt)) {
      return(c(list(beta = beta0,
                    scad_weight = scad_derivative(beta0)/pmax(abs(beta0), eps_lqa),
                    success = TRUE, iterations = lqa_iter,
                    kkt_active = unname(kkt["active"]), kkt_inactive = unname(kkt["inactive"]),
                    failure_reason = NA_character_), diagnostics()))
    }
  }
  fail_result("Iteration limit reached before convergence and KKT acceptance.", max_iter, kkt)
}

fit_weighted_scad_lqa_given_lambda <- function(X_sub, y_sub, w_sub,
                                               lambda, gamma = 3.7,
                                               max_iter = lqa_control$max_iter,
                                               eps_lqa = lqa_control$eps_lqa,
                                               tol_lqa = lqa_control$tol_lqa,
                                               rho_init = lqa_control$rho_init,
                                               rho_iter = lqa_control$rho_iter,
                                               beta_init = NULL,
                                               tol_kkt = lqa_control$tol_kkt,
                                               tol_zero = lqa_control$tol_zero,
                                               linear_solve_tol = lqa_control$linear_solve_tol) {
  # Both engines receive identical settings and the same initial value.
  args <- list(X_sub = X_sub, y_sub = y_sub, w_sub = w_sub,
    lambda = lambda, gamma = gamma, max_iter = max_iter,
    eps_lqa = eps_lqa, tol_lqa = tol_lqa, rho_init = rho_init,
    rho_iter = rho_iter, beta_init = beta_init, tol_kkt = tol_kkt,
    tol_zero = tol_zero, linear_solve_tol = linear_solve_tol)
  settings <- c(lambda, gamma, max_iter, eps_lqa, tol_lqa, rho_init,
                rho_iter, tol_kkt, tol_zero, linear_solve_tol)
  if (any(!is.finite(settings)) || lambda < 0 || gamma <= 2 ||
      max_iter < 0 || max_iter != floor(max_iter) || eps_lqa <= 0 ||
      tol_lqa <= 0 || rho_init < 0 || rho_iter <= 0 || tol_kkt < 0 ||
      tol_zero < 0 || linear_solve_tol <= 0)
    return(do.call(fit_weighted_scad_lqa_given_lambda_r, args))
  use_cpp <- isTRUE(getOption("scad.use_cpp_lqa", TRUE)) &&
    exists("fit_weighted_scad_lqa_cpp_core", mode = "function")
  if (!use_cpp) return(do.call(fit_weighted_scad_lqa_given_lambda_r, args))
  p <- ncol(X_sub)
  m <- nrow(X_sub)
  H <- crossprod(X_sub, X_sub*w_sub)/m
  b_sub <- as.numeric(crossprod(X_sub, y_sub*w_sub)/m)
  beta0 <- if (is.null(beta_init)) {
    tryCatch(as.numeric(solve(H + diag(rho_init, p), b_sub)),
             error = function(e) rep(NA_real_, p))
  } else as.numeric(beta_init)
  if (length(beta0) != p || any(!is.finite(beta0)))
    return(do.call(fit_weighted_scad_lqa_given_lambda_r, args))
  args$beta_init <- beta0
  cpp_fit <- tryCatch(fit_weighted_scad_lqa_cpp_core(
    H = H, b = b_sub, beta_init = beta0, lambda = lambda, gamma = gamma,
    max_iter = max_iter, eps_lqa = eps_lqa, tol_lqa = tol_lqa,
    rho_iter = rho_iter, tol_kkt = tol_kkt, tol_zero = tol_zero,
    objective_constant = sum(w_sub*y_sub^2)/(2*m), linear_solve_tol = linear_solve_tol),
    error = function(e) NULL)
  if (is.null(cpp_fit) || identical(cpp_fit$failure_reason, "C++ linear solve failed.") ||
      identical(cpp_fit$failure_reason, "Linear-system residual exceeds tolerance."))
    return(do.call(fit_weighted_scad_lqa_given_lambda_r, args))
  cpp_fit$rho_init <- rho_init
  if (identical(cpp_fit$failure_reason, "Iteration limit reached before convergence and KKT acceptance."))
    cpp_fit$iterations <- max_iter
  cpp_fit
}

select_lambda_weighted_lqa_gcv <- function(X_sub, y_sub, w_sub,
                                           lambda_grid = NULL,
                                           gamma = 3.7,
                                           rho_init = lqa_control$rho_init,
                                           rho_iter = lqa_control$rho_iter,
                                           max_iter = lqa_control$max_iter,
                                           eps_lqa = lqa_control$eps_lqa,
                                           tol_lqa = lqa_control$tol_lqa,
                                           tol_kkt = lqa_control$tol_kkt,
                                           tol_zero = lqa_control$tol_zero,
                                           linear_solve_tol = lqa_control$linear_solve_tol) {
  m <- nrow(X_sub)
  p <- ncol(X_sub)
  if (is.null(lambda_grid)) {
    lambda_grid <- make_weighted_lqa_lambda_grid(
      X_sub, y_sub, w_sub, nlambda = lambda_grid_control$final$nlambda
    )
  }

  gcv_value <- rep(Inf, length(lambda_grid))
  beta_list <- vector("list", length(lambda_grid))
  scad_weight_list <- vector("list", length(lambda_grid))
  df_list <- rep(NA_real_, length(lambda_grid))
  fit_history <- vector("list", length(lambda_grid))
  diagnostics <- data.frame(
    lambda = lambda_grid,
    accepted = FALSE,
    iterations = 0L,
    ridge_eps = NA_real_,
    kkt_active = NA_real_,
    kkt_inactive = NA_real_,
    failure_reason = NA_character_,
    initialization = NA_character_, objective = NA_real_,
    objective_warm = NA_real_, objective_ridge = NA_real_,
    warm_accepted = FALSE, ridge_accepted = FALSE,
    warm_failure_reason = NA_character_, ridge_failure_reason = NA_character_,
    total_iterations = 0L,
    objective_max_increase = 0, descent_backtracks = 0L, ridge_reductions = 0L,
    rho_init = rho_init, rho_iter = rho_iter, eps_lqa = eps_lqa, tol_zero = tol_zero,
    tol_lqa = tol_lqa, tol_kkt = tol_kkt, max_iter = max_iter, linear_solve_tol = linear_solve_tol,
    ridge_objective = NA_real_, ridge_objective_max_increase = 0,
    objective_increase_count = 0L, ridge_objective_increase_count = 0L,
    linear_residual_max = 0, step_size = NA_real_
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
    as.numeric(solve(H + rho_init * diag(p),
                     crossprod(X_sub, y_sub * w_sub) / m)),
    error = function(e) rep(NA_real_, p)
  )
  if (length(beta_init) != p || any(!is.finite(beta_init))) {
    diagnostics$failure_reason <- "Invalid ridge initialization."
    return(fail_result("Invalid ridge initialization."))
  }

  # Keep two independent initializations. The warm path starts at zero and
  # follows decreasing lambda; the original ridge start is retained at every
  # lambda. A ridge winner must not overwrite the separate warm path.
  warm_beta <- rep(0, p)
  for (j in order(lambda_grid, decreasing = TRUE)) {
    starts <- list(warm = warm_beta, ridge = beta_init)
    candidates <- vector("list", length(starts))
    objectives <- rep(Inf, length(starts))
    for (s in seq_along(starts)) {
      start_name <- names(starts)[s]
      fit <- fit_weighted_scad_lqa_given_lambda(
        X_sub = X_sub, y_sub = y_sub, w_sub = w_sub,
        lambda = lambda_grid[j], gamma = gamma,
        max_iter = max_iter, eps_lqa = eps_lqa, tol_lqa = tol_lqa,
        rho_init = rho_init, rho_iter = rho_iter, beta_init = starts[[s]],
        tol_kkt = tol_kkt, tol_zero = tol_zero, linear_solve_tol = linear_solve_tol
      )
      diagnostics$total_iterations[j] <- diagnostics$total_iterations[j] + fit$iterations
      diagnostics$objective_max_increase[j] <- max(diagnostics$objective_max_increase[j], fit$objective_max_increase)
      diagnostics$descent_backtracks[j] <- diagnostics$descent_backtracks[j] + fit$descent_backtracks
      diagnostics$ridge_reductions[j] <- diagnostics$ridge_reductions[j] + fit$ridge_reductions
      # Rise counts and maxima cover both initializations at this lambda.
      diagnostics$ridge_objective_max_increase[j] <- max(diagnostics$ridge_objective_max_increase[j], fit$ridge_objective_max_increase)
      diagnostics$objective_increase_count[j] <- diagnostics$objective_increase_count[j] + fit$objective_increase_count
      diagnostics$ridge_objective_increase_count[j] <- diagnostics$ridge_objective_increase_count[j] + fit$ridge_objective_increase_count
      diagnostics$linear_residual_max[j] <- max(diagnostics$linear_residual_max[j], fit$linear_residual_max)
      diagnostics[[paste0(start_name, "_failure_reason")]][j] <- fit$failure_reason
      # Retain solver diagnostics even when neither initialization is accepted.
      diagnostics$iterations[j] <- fit$iterations
      diagnostics$kkt_active[j] <- fit$kkt_active
      diagnostics$kkt_inactive[j] <- fit$kkt_inactive
      if (!isTRUE(fit$success)) next
      if (start_name == "warm") warm_beta <- fit$beta

      beta_hat <- fit$beta
      scad_weight <- fit$scad_weight
      resid <- as.numeric(y_sub - X_sub %*% beta_hat)
      wrss <- sum(w_sub * resid ^ 2) / m
      abs_beta <- abs(beta_hat)
      lambda <- lambda_grid[j]
      scad_penalty <- ifelse(
        abs_beta <= lambda, lambda * abs_beta,
        ifelse(abs_beta <= gamma * lambda,
               (-abs_beta ^ 2 + 2 * gamma * lambda * abs_beta - lambda ^ 2) /
                 (2 * (gamma - 1)),
               (gamma + 1) * lambda ^ 2 / 2)
      )
      # Compare the original SCAD objective at this lambda, without numerical
      # ridge. GCV continues to select across lambda values, never across starts.
      objective <- wrss / 2 + sum(scad_penalty)
      diagnostics[[paste0("objective_", start_name)]][j] <- objective
      if (!is.finite(objective)) {
        diagnostics[[paste0(start_name, "_failure_reason")]][j] <- "Non-finite SCAD objective."
        next
      }
      A <- H + diag(scad_weight, nrow = p) + fit$ridge_eps * diag(p)
      A_inv <- tryCatch(safe_inverse(A), error = function(e) NULL)
      if (is.null(A_inv) || any(!is.finite(A_inv))) {
        diagnostics[[paste0(start_name, "_failure_reason")]][j] <-
          "Cannot evaluate the GCV Hessian inverse."
        next
      }

      # Same GCV and effective-df formula as before this path change.
      df_eff <- sum(H * t(A_inv))
      denom <- (1 - df_eff / m) ^ 2
      if (!is.finite(df_eff) || !is.finite(wrss) ||
          !is.finite(denom) || denom <= 1e-8 || df_eff >= m) {
        diagnostics[[paste0(start_name, "_failure_reason")]][j] <-
          "Invalid GCV value or effective degrees of freedom."
        next
      }
      candidates[[s]] <- list(fit = fit, gcv = wrss / denom, df = df_eff)
      objectives[s] <- objective
      diagnostics[[paste0(start_name, "_accepted")]][j] <- TRUE
    }

    if (!any(is.finite(objectives))) {
      diagnostics$failure_reason[j] <- paste0(
        "warm: ", diagnostics$warm_failure_reason[j],
        "; ridge: ", diagnostics$ridge_failure_reason[j]
      )
      next
    }
    best_objective <- min(objectives)
    # Prefer the warm branch for a numerical tie; this avoids switching paths
    # solely because R and C++ round the same objective differently.
    objective_tol <- 1e-12 * max(1, abs(best_objective))
    best_start <- which(objectives <= best_objective + objective_tol)[1L]
    candidate <- candidates[[best_start]]
    fit <- candidate$fit
    for (field in c("iterations", "kkt_active", "kkt_inactive", "ridge_eps")) {
      diagnostics[[field]][j] <- fit[[field]]
    }
    diagnostics$initialization[j] <- names(starts)[best_start]
    diagnostics$objective[j] <- objectives[best_start]
    diagnostics$ridge_objective[j] <- objectives[best_start] + rho_iter*sum(fit$beta^2)/2
    diagnostics$step_size[j] <- fit$step_size
    diagnostics$failure_reason[j] <- NA_character_
    gcv_value[j] <- candidate$gcv
    beta_list[[j]] <- fit$beta
    scad_weight_list[[j]] <- fit$scad_weight
    df_list[j] <- candidate$df
    fit_history[[j]] <- list(objective_history = fit$objective_history,
                            ridge_objective_history = fit$ridge_objective_history)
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
    ridge_eps = diagnostics$ridge_eps[best_id], rho_init = rho_init, rho_iter = rho_iter,
    objective_history = fit_history[[best_id]]$objective_history,
    ridge_objective_history = fit_history[[best_id]]$ridge_objective_history,
    failure_reason = NA_character_
  )
}

fit_sas_weighted_scad <- function(X, Y, pi_opt, r2,
                                  phase_timer = function(phase, expr) force(expr),
                                  sample_recorder = NULL) {
  p <- ncol(X)
  n <- nrow(X)
  
  phase_timer("sampling", {
    idx_sas <- sample.int(n, r2, replace = TRUE, prob = pi_opt)
    x_sas <- X[idx_sas, , drop = FALSE]
    y_sas <- Y[idx_sas]
    pi_sas <- pi_opt[idx_sas]
  
    w_sas <- 1 / (n * pi_sas)
    weight_ratio <- max(w_sas, na.rm = TRUE) / min(w_sas, na.rm = TRUE)
  
  })

  # Retain the actual draws even if the subsequent LQA call throws an error.
  if (!is.null(sample_recorder)) sample_recorder(idx_sas, w_sas)
  gcv_lambda <- phase_timer("lqa", select_lambda_weighted_lqa_gcv(
    X_sub = x_sas,
    y_sub = y_sas,
    w_sub = w_sas,
    gamma = 3.7,
    rho_init = lqa_control$rho_init, rho_iter = lqa_control$rho_iter
  ))
  fit_diagnostics <- make_fit_diagnostics(gcv_lambda, idx_sas, w_sas)
  lambda_diagnostics <- make_lambda_diagnostics(gcv_lambda)
  
  if (!isTRUE(gcv_lambda$success)) {
    return(list(
      beta = rep(NA_real_, p),
      diagnostics = fit_diagnostics,
      lambda_diagnostics = lambda_diagnostics,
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
      success = FALSE
    ))
  }
  
  best_beta_sas <- gcv_lambda$beta
  final_active <- which(abs(best_beta_sas) > tol_zero)
  
  list(
    beta = best_beta_sas,
    diagnostics = fit_diagnostics,
    lambda_diagnostics = lambda_diagnostics,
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
    success = TRUE
  )
}

initialize_worker <- function(delay, script_dir, use_cpp_lqa = TRUE) {
  Sys.sleep(delay)
  options(scad.use_cpp_lqa = use_cpp_lqa)
  suppressPackageStartupMessages(library(Rcpp))
  sourceCpp(file.path(script_dir, "getIdxRcpp.cpp"))
  sourceCpp(file.path(script_dir, "lqaRcpp.cpp"))
  NULL
}

run_single_iteration <- function(r2, itr) {
  set.seed(DATA_SEED + itr)
  X <- X_train
  Y <- Y_train
  bt_current_itr <- beta_full
  
  beta_hat_UNIF_itr <- rep(NA_real_, p)
  beta_hat_SAS_L_itr <- rep(NA_real_, p)
  beta_hat_SAS_A_itr <- rep(NA_real_, p)
  beta_hat_IBOSS_itr <- rep(NA_real_, p)
  beta_hat_LEV_itr <- rep(NA_real_, p)
  mspe_UNIF_itr <- NA_real_
  mspe_SAS_L_itr <- NA_real_
  mspe_SAS_A_itr <- NA_real_
  mspe_IBOSS_itr <- NA_real_
  mspe_LEV_itr <- NA_real_
  n_UNIF_itr <- NA_real_
  n_SAS_L_itr <- NA_real_
  n_SAS_A_itr <- NA_real_
  n_IBOSS_itr <- NA_real_
  n_LEV_itr <- NA_real_
  pilot_selected_itr <- NA_real_
  sas_l_selected_itr <- NA_real_
  sas_a_selected_itr <- NA_real_
  sas_l_missed_true_itr <- NA_real_
  sas_a_missed_true_itr <- NA_real_
  sas_l_false_positive_itr <- NA_real_
  sas_a_false_positive_itr <- NA_real_
  sas_l_pi_min_itr <- NA_real_
  sas_l_pi_max_itr <- NA_real_
  sas_l_pi_ess_itr <- NA_real_
  sas_l_weight_ratio_itr <- NA_real_
  sas_a_pi_min_itr <- NA_real_
  sas_a_pi_max_itr <- NA_real_
  sas_a_pi_ess_itr <- NA_real_
  sas_a_weight_ratio_itr <- NA_real_
  
  method_names <- c("UNIF", "PILOT", "SAS_L", "SAS_A", "IBOSS", "LEV")
  phase_times <- matrix(0, nrow = length(method_names) + 1L, ncol = 3L,
                        dimnames = list(c(method_names, "SHARED"),
                                        c("sampling", "lqa", "prediction")))
  fit_records <- setNames(lapply(method_names, function(x) {
    make_fit_diagnostics(failure_reason = "Method was not run.")
  }), method_names)
  lambda_records <- setNames(vector("list", length(method_names)), method_names)
  sas_fallback_reason <- setNames(rep(NA_character_, 2L), c("SAS_L", "SAS_A"))
  measure_phase <- function(method, phase, expr) {
    started <- proc.time()[["elapsed"]]
    on.exit({
      phase_times[method, phase] <<- phase_times[method, phase] +
        proc.time()[["elapsed"]] - started
    }, add = TRUE)
    force(expr)
  }
  record_fit <- function(method, fit, index, weights) {
    fit_records[[method]] <<- make_fit_diagnostics(fit, index, weights)
    lambda_records[[method]] <<- make_lambda_diagnostics(fit)
  }
  record_failure <- function(method, reason) {
    fit_records[[method]]$success <<- FALSE
    fit_records[[method]]$failure_reason <<- reason
  }

  tryCatch({
    measure_phase("UNIF", "sampling", {
      idx_unif <- sample.int(n, r2, replace = TRUE)
      x_unif <- X[idx_unif, , drop = FALSE]
      y_unif <- Y[idx_unif]
    })
    record_fit("UNIF", NULL, idx_unif, rep(1, length(idx_unif)))
    fit_UNIF <- measure_phase("UNIF", "lqa", fit_scad_gcv(
      x_unif, y_unif, gamma = 3.7, stop_on_failure = FALSE
    ))
    record_fit("UNIF", fit_UNIF, idx_unif, rep(1, length(idx_unif)))
    if (!isTRUE(fit_UNIF$success)) stop(fit_UNIF$failure_reason)
    beta_scad_UNIF <- fit_UNIF$beta
    beta_hat_UNIF_itr <- beta_scad_UNIF
    mspe_UNIF_itr <- measure_phase("UNIF", "prediction",
      compute_test_mspe(beta_hat_UNIF_itr))
    n_UNIF_itr <- length(idx_unif)
  }, error = function(e) {
    record_failure("UNIF", conditionMessage(e))
    message(sprintf("Iteration %d r2=%d UNIF failed: %s", itr, r2, conditionMessage(e)))
  })
  
  sas_pilot <- tryCatch({
    measure_phase("PILOT", "sampling", {
      idx.simp <- sample.int(n, r1, replace = TRUE)
      x.simp <- X[idx.simp, , drop = FALSE]
      y.simp <- Y[idx.simp]
    })
    record_fit("PILOT", NULL, idx.simp, rep(1, length(idx.simp)))
    
    set.seed(itr * 100)
    pilot_fit <- measure_phase("PILOT", "lqa", fit_scad_gcv(
      x.simp, y.simp, gamma = 3.7, lambda_stage = "pilot",
      stop_on_failure = FALSE
    ))
    record_fit("PILOT", pilot_fit, idx.simp, rep(1, length(idx.simp)))
    if (!isTRUE(pilot_fit$success)) stop(pilot_fit$failure_reason)
    beta_scad <- pilot_fit$beta
    
    selected_vars <- which(abs(beta_scad) > tol_zero)
    pilot_selected_itr <- length(selected_vars)
    list(
      beta_scad = beta_scad,
      selected_vars = selected_vars,
      pilot_index = idx.simp
    )
  }, error = function(e) {
    record_failure("PILOT", conditionMessage(e))
    message(sprintf("Iteration %d r2=%d SAS pilot failed: %s", itr, r2, conditionMessage(e)))
    NULL
  })
  
  if (!is.null(sas_pilot)) {
    selected_vars <- sas_pilot$selected_vars
    beta_scad <- sas_pilot$beta_scad
    measure_phase("SHARED", "sampling", {
      X_sel <- X[, selected_vars, drop = FALSE]
      b_sel <- beta_scad[selected_vars]
      w_pred <- c(X_sel %*% b_sel)
      resid_full <- as.numeric(Y - w_pred)
    })
    alpha <- 0.5
    uniform_sas_probability <- function(method, reason) {
      sas_fallback_reason[method] <<- reason
      rep(1 / n, n)
    }
    make_sas_probability <- function(score, method) {
      if (any(!is.finite(score))) stop("Non-finite SAS sampling scores.")
      # Check the paper denominator before the existing numerical score floor.
      if (isTRUE(sum(score) == 0)) {
        reason <- if (length(selected_vars) == 0L) {
          "Pilot selected no variables; sampling probability denominator is zero."
        } else {
          "Sampling probability denominator is zero."
        }
        return(uniform_sas_probability(method, reason))
      }
      score <- pmax(score, 1e-8)
      if (!is.finite(sum(score))) stop("Non-finite SAS score sum.")
      pi_active <- score / sum(score)
      (1 - alpha) * pi_active + alpha * (n ^ (-1))
    }
    
    # SAS_L: |e_i| * ||x_{i,S}|| (without J_S^{-1}).
    tryCatch({
      measure_phase("SAS_L", "sampling", {
        score_active <- abs(resid_full) * sqrt(rowSums(X_sel ^ 2))
        pi_opt_au <- make_sas_probability(score_active, "SAS_L")
      })
      sas_l_fit <- fit_sas_weighted_scad(
        X, Y, pi_opt_au, r2,
        phase_timer = function(phase, expr) measure_phase("SAS_L", phase, expr),
        sample_recorder = function(index, weights) record_fit("SAS_L", NULL, index, weights)
      )
      fit_records[["SAS_L"]] <- sas_l_fit$diagnostics
      lambda_records[["SAS_L"]] <- sas_l_fit$lambda_diagnostics
      beta_hat_SAS_L_itr <- sas_l_fit$beta
      mspe_SAS_L_itr <- measure_phase("SAS_L", "prediction",
        compute_test_mspe(beta_hat_SAS_L_itr))
      n_SAS_L_itr <- sas_l_fit$n_sub
      sas_l_selected_itr <- sas_l_fit$n_selected
      sas_l_pi_min_itr <- sas_l_fit$pi_min
      sas_l_pi_max_itr <- sas_l_fit$pi_max
      sas_l_pi_ess_itr <- sas_l_fit$pi_ess
      sas_l_weight_ratio_itr <- sas_l_fit$weight_ratio
    }, error = function(e) {
      record_failure("SAS_L", conditionMessage(e))
      message(sprintf("Iteration %d r2=%d SAS-L failed: %s", itr, r2, conditionMessage(e)))
    })
    
    # SAS_A: |e_i| * ||J_S^{-1} x_{i,S}||.
    tryCatch({
      measure_phase("SAS_A", "sampling", {
        if (length(selected_vars) == 0L) {
          pi_opt_j_au <- uniform_sas_probability("SAS_A",
            "Pilot selected no variables; sampling probability denominator is zero.")
        } else {
          # Use the original pilot draws, including repeated rows, for the Hessian.
          X_pilot_sel <- X[sas_pilot$pilot_index, selected_vars, drop = FALSE]
          J_hat <- crossprod(X_pilot_sel) / nrow(X_pilot_sel)
          # Regularization is restricted to the sampling-probability Hessian.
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
          pi_opt_j_au <- make_sas_probability(score_active_j, "SAS_A")
        }
      })
      sas_a_fit <- fit_sas_weighted_scad(
        X, Y, pi_opt_j_au, r2,
        phase_timer = function(phase, expr) measure_phase("SAS_A", phase, expr),
        sample_recorder = function(index, weights) record_fit("SAS_A", NULL, index, weights)
      )
      fit_records[["SAS_A"]] <- sas_a_fit$diagnostics
      lambda_records[["SAS_A"]] <- sas_a_fit$lambda_diagnostics
      beta_hat_SAS_A_itr <- sas_a_fit$beta
      mspe_SAS_A_itr <- measure_phase("SAS_A", "prediction",
        compute_test_mspe(beta_hat_SAS_A_itr))
      n_SAS_A_itr <- sas_a_fit$n_sub
      sas_a_selected_itr <- sas_a_fit$n_selected
      sas_a_pi_min_itr <- sas_a_fit$pi_min
      sas_a_pi_max_itr <- sas_a_fit$pi_max
      sas_a_pi_ess_itr <- sas_a_fit$pi_ess
      sas_a_weight_ratio_itr <- sas_a_fit$weight_ratio
    }, error = function(e) {
      record_failure("SAS_A", conditionMessage(e))
      message(sprintf("Iteration %d r2=%d SAS-A failed: %s", itr, r2, conditionMessage(e)))
    })
  }
  
  true_vars_itr <- which(abs(bt_current_itr) > tol_zero)
  if (all(is.finite(beta_hat_SAS_L_itr))) {
    sas_l_vars_itr <- which(abs(beta_hat_SAS_L_itr) > tol_zero)
    sas_l_missed_true_itr <- length(setdiff(true_vars_itr, sas_l_vars_itr))
    sas_l_false_positive_itr <- length(setdiff(sas_l_vars_itr, true_vars_itr))
  }
  if (all(is.finite(beta_hat_SAS_A_itr))) {
    sas_a_vars_itr <- which(abs(beta_hat_SAS_A_itr) > tol_zero)
    sas_a_missed_true_itr <- length(setdiff(true_vars_itr, sas_a_vars_itr))
    sas_a_false_positive_itr <- length(setdiff(sas_a_vars_itr, true_vars_itr))
  }
  
  tryCatch({
    if (r2 >= 2 * p) {
      measure_phase("IBOSS", "sampling", {
        idx_iboss <- idx_IBOSS(r2, X, d = ncol(X))
        x_iboss <- X[idx_iboss, , drop = FALSE]
        y_iboss <- Y[idx_iboss]
      })
      record_fit("IBOSS", NULL, idx_iboss, rep(1, length(idx_iboss)))
      fit_IBOSS <- measure_phase("IBOSS", "lqa", fit_scad_gcv(
        x_iboss, y_iboss, gamma = 3.7, stop_on_failure = FALSE
      ))
      record_fit("IBOSS", fit_IBOSS, idx_iboss, rep(1, length(idx_iboss)))
      if (!isTRUE(fit_IBOSS$success)) stop(fit_IBOSS$failure_reason)
      beta_scad_IBOSS <- fit_IBOSS$beta
      beta_hat_IBOSS_itr <- beta_scad_IBOSS
      mspe_IBOSS_itr <- measure_phase("IBOSS", "prediction",
        compute_test_mspe(beta_hat_IBOSS_itr))
      n_IBOSS_itr <- length(idx_iboss)
    }
  }, error = function(e) {
    record_failure("IBOSS", conditionMessage(e))
    message(sprintf("Iteration %d r2=%d IBOSS failed: %s", itr, r2, conditionMessage(e)))
  })
  
  tryCatch({
    measure_phase("LEV", "sampling", {
      XtX_inv <- safe_inverse(crossprod(X))
      leverage <- rowSums((X %*% XtX_inv) * X)
      pi_lev <- pmax(leverage, 1e-8)
      pi_lev <- pi_lev / sum(pi_lev)
      alpha_lev_mix <- 0.5
      pi_lev <- (1 - alpha_lev_mix) * pi_lev + alpha_lev_mix / n
    })
    lev_fit <- fit_sas_weighted_scad(
      X, Y, pi_lev, r2,
      phase_timer = function(phase, expr) measure_phase("LEV", phase, expr),
      sample_recorder = function(index, weights) record_fit("LEV", NULL, index, weights)
    )
    fit_records[["LEV"]] <- lev_fit$diagnostics
    lambda_records[["LEV"]] <- lev_fit$lambda_diagnostics
    beta_hat_LEV_itr <- lev_fit$beta
    mspe_LEV_itr <- measure_phase("LEV", "prediction",
      compute_test_mspe(beta_hat_LEV_itr))
    n_LEV_itr <- lev_fit$n_sub
  }, error = function(e) {
    record_failure("LEV", conditionMessage(e))
    message(sprintf("Iteration %d r2=%d LEV failed: %s", itr, r2, conditionMessage(e)))
  })
  
  result <- list(
    beta_UNIF = beta_hat_UNIF_itr,
    beta_SAS_L = beta_hat_SAS_L_itr,
    beta_SAS_A = beta_hat_SAS_A_itr,
    beta_IBOSS = beta_hat_IBOSS_itr,
    beta_LEV = beta_hat_LEV_itr,
    bt_current = bt_current_itr,
    time_UNIF = sum(phase_times["UNIF", c("sampling", "lqa")]),
    time_SAS_L = sum(phase_times["SAS_L", c("sampling", "lqa")]),
    time_SAS_A = sum(phase_times["SAS_A", c("sampling", "lqa")]),
    time_IBOSS = sum(phase_times["IBOSS", c("sampling", "lqa")]),
    time_LEV = sum(phase_times["LEV", c("sampling", "lqa")]),
    mspe_UNIF = mspe_UNIF_itr,
    mspe_SAS_L = mspe_SAS_L_itr,
    mspe_SAS_A = mspe_SAS_A_itr,
    mspe_IBOSS = mspe_IBOSS_itr,
    mspe_LEV = mspe_LEV_itr,
    n_UNIF = n_UNIF_itr,
    n_SAS_L = n_SAS_L_itr,
    n_SAS_A = n_SAS_A_itr,
    n_IBOSS = n_IBOSS_itr,
    n_LEV = n_LEV_itr,
    pilot_selected = pilot_selected_itr,
    sas_l_selected = sas_l_selected_itr,
    sas_a_selected = sas_a_selected_itr,
    sas_l_missed_true = sas_l_missed_true_itr,
    sas_a_missed_true = sas_a_missed_true_itr,
    sas_l_false_positive = sas_l_false_positive_itr,
    sas_a_false_positive = sas_a_false_positive_itr,
    sas_l_pi_min = sas_l_pi_min_itr,
    sas_l_pi_max = sas_l_pi_max_itr,
    sas_l_pi_ess = sas_l_pi_ess_itr,
    sas_l_weight_ratio = sas_l_weight_ratio_itr,
    sas_a_pi_min = sas_a_pi_min_itr,
    sas_a_pi_max = sas_a_pi_max_itr,
    sas_a_pi_ess = sas_a_pi_ess_itr,
    sas_a_weight_ratio = sas_a_weight_ratio_itr
  )
  # Each SAS method bears the full pilot cost, as when run on its own.
  for (method in c("SAS_L", "SAS_A")) {
    phase_times[method, c("sampling", "lqa")] <-
      phase_times[method, c("sampling", "lqa")] +
      phase_times["PILOT", c("sampling", "lqa")] +
      c(phase_times["SHARED", "sampling"], 0)
    if (is.null(sas_pilot)) {
      record_failure(method, paste0("Pilot failed: ", fit_records$PILOT$failure_reason))
    }
    # Preserve fallback status even if the second-stage fit fails or throws.
    fit_records[[method]]$sampling_fallback <- !is.na(sas_fallback_reason[[method]])
    fit_records[[method]]$sampling_fallback_reason <- unname(sas_fallback_reason[method])
  }
  if (r2 < 2 * p) record_failure("IBOSS", "IBOSS requires r2 >= 2 * p.")
  for (method in setdiff(method_names, "PILOT")) {
    result[[paste0("sampling_time_", method)]] <- phase_times[method, "sampling"]
    result[[paste0("lqa_time_", method)]] <- phase_times[method, "lqa"]
    result[[paste0("prediction_time_", method)]] <- phase_times[method, "prediction"]
    result[[paste0("time_", method)]] <- sum(phase_times[method, c("sampling", "lqa")])
  }
  tables <- build_diagnostic_tables(fit_records, lambda_records, phase_times,
                                   n = n, p = p, r1 = r1, r2 = r2, iteration = itr)
  result$diagnostics <- tables$fit
  result$lambda_diagnostics <- tables$lambda
  result
}

summarize_r2_results <- function(results, r2) {
  beta_hat_UNIF <- t(vapply(results, function(x) x$beta_UNIF, numeric(p)))
  beta_hat_SAS_L <- t(vapply(results, function(x) x$beta_SAS_L, numeric(p)))
  beta_hat_SAS_A <- t(vapply(results, function(x) x$beta_SAS_A, numeric(p)))
  beta_hat_IBOSS <- t(vapply(results, function(x) x$beta_IBOSS, numeric(p)))
  beta_hat_LEV <- t(vapply(results, function(x) x$beta_LEV, numeric(p)))
  bt_current <- t(vapply(results, function(x) x$bt_current, numeric(p)))
  time_UNIF <- vapply(results, function(x) x$time_UNIF, numeric(1))
  time_SAS_L <- vapply(results, function(x) x$time_SAS_L, numeric(1))
  time_SAS_A <- vapply(results, function(x) x$time_SAS_A, numeric(1))
  time_IBOSS <- vapply(results, function(x) x$time_IBOSS, numeric(1))
  time_LEV <- vapply(results, function(x) x$time_LEV, numeric(1))
  mspe_UNIF <- vapply(results, function(x) x$mspe_UNIF, numeric(1))
  mspe_SAS_L <- vapply(results, function(x) x$mspe_SAS_L, numeric(1))
  mspe_SAS_A <- vapply(results, function(x) x$mspe_SAS_A, numeric(1))
  mspe_IBOSS <- vapply(results, function(x) x$mspe_IBOSS, numeric(1))
  mspe_LEV <- vapply(results, function(x) x$mspe_LEV, numeric(1))
  n_UNIF <- vapply(results, function(x) x$n_UNIF, numeric(1))
  n_SAS_L <- vapply(results, function(x) x$n_SAS_L, numeric(1))
  n_SAS_A <- vapply(results, function(x) x$n_SAS_A, numeric(1))
  n_IBOSS <- vapply(results, function(x) x$n_IBOSS, numeric(1))
  n_LEV <- vapply(results, function(x) x$n_LEV, numeric(1))
  pilot_selected <- vapply(results, function(x) x$pilot_selected, numeric(1))
  sas_l_selected <- vapply(results, function(x) x$sas_l_selected, numeric(1))
  sas_a_selected <- vapply(results, function(x) x$sas_a_selected, numeric(1))
  sas_l_missed_true <- vapply(results, function(x) x$sas_l_missed_true, numeric(1))
  sas_a_missed_true <- vapply(results, function(x) x$sas_a_missed_true, numeric(1))
  sas_l_false_positive <- vapply(results, function(x) x$sas_l_false_positive, numeric(1))
  sas_a_false_positive <- vapply(results, function(x) x$sas_a_false_positive, numeric(1))
  sas_l_pi_min <- vapply(results, function(x) x$sas_l_pi_min, numeric(1))
  sas_l_pi_max <- vapply(results, function(x) x$sas_l_pi_max, numeric(1))
  sas_l_pi_ess <- vapply(results, function(x) x$sas_l_pi_ess, numeric(1))
  sas_l_weight_ratio <- vapply(results, function(x) x$sas_l_weight_ratio, numeric(1))
  sas_a_pi_min <- vapply(results, function(x) x$sas_a_pi_min, numeric(1))
  sas_a_pi_max <- vapply(results, function(x) x$sas_a_pi_max, numeric(1))
  sas_a_pi_ess <- vapply(results, function(x) x$sas_a_pi_ess, numeric(1))
  sas_a_weight_ratio <- vapply(results, function(x) x$sas_a_weight_ratio, numeric(1))
  
  diff_UNIF <- beta_hat_UNIF - bt_current
  diff_SAS_L <- beta_hat_SAS_L - bt_current
  diff_SAS_A <- beta_hat_SAS_A - bt_current
  diff_IBOSS <- beta_hat_IBOSS - bt_current
  diff_LEV <- beta_hat_LEV - bt_current
  
  mse_iter_UNIF <- rowSums(diff_UNIF ^ 2)
  mse_iter_SAS_L <- rowSums(diff_SAS_L ^ 2)
  mse_iter_SAS_A <- rowSums(diff_SAS_A ^ 2)
  mse_iter_IBOSS <- rowSums(diff_IBOSS ^ 2)
  mse_iter_LEV <- rowSums(diff_LEV ^ 2)
  safe_mean <- function(x) {
    if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
  }
  
  summary <- list(
    r2 = r2,
    mse_UNIF = safe_mean(mse_iter_UNIF),
    mse_SAS_L = safe_mean(mse_iter_SAS_L),
    mse_SAS_A = safe_mean(mse_iter_SAS_A),
    mse_IBOSS = safe_mean(mse_iter_IBOSS),
    mse_LEV = safe_mean(mse_iter_LEV),
    success_UNIF = mean(is.finite(mse_iter_UNIF)),
    success_SAS_L = mean(is.finite(mse_iter_SAS_L)),
    success_SAS_A = mean(is.finite(mse_iter_SAS_A)),
    success_IBOSS = mean(is.finite(mse_iter_IBOSS)),
    success_LEV = mean(is.finite(mse_iter_LEV)),
    mse_iter_UNIF = mse_iter_UNIF,
    mse_iter_SAS_L = mse_iter_SAS_L,
    mse_iter_SAS_A = mse_iter_SAS_A,
    mse_iter_IBOSS = mse_iter_IBOSS,
    mse_iter_LEV = mse_iter_LEV,
    mspe_UNIF = safe_mean(mspe_UNIF),
    mspe_SAS_L = safe_mean(mspe_SAS_L),
    mspe_SAS_A = safe_mean(mspe_SAS_A),
    mspe_IBOSS = safe_mean(mspe_IBOSS),
    mspe_LEV = safe_mean(mspe_LEV),
    mspe_iter_UNIF = mspe_UNIF,
    mspe_iter_SAS_L = mspe_SAS_L,
    mspe_iter_SAS_A = mspe_SAS_A,
    mspe_iter_IBOSS = mspe_IBOSS,
    mspe_iter_LEV = mspe_LEV,
    time_UNIF = mean(time_UNIF, na.rm = TRUE),
    time_SAS_L = mean(time_SAS_L, na.rm = TRUE),
    time_SAS_A = mean(time_SAS_A, na.rm = TRUE),
    time_IBOSS = mean(time_IBOSS, na.rm = TRUE),
    time_LEV = mean(time_LEV, na.rm = TRUE),
    n_UNIF = mean(n_UNIF, na.rm = TRUE),
    n_SAS_L = mean(n_SAS_L, na.rm = TRUE),
    n_SAS_A = mean(n_SAS_A, na.rm = TRUE),
    n_IBOSS = mean(n_IBOSS, na.rm = TRUE),
    n_LEV = mean(n_LEV, na.rm = TRUE),
    pilot_selected_mean = mean(pilot_selected, na.rm = TRUE),
    sas_l_selected_mean = mean(sas_l_selected, na.rm = TRUE),
    sas_a_selected_mean = mean(sas_a_selected, na.rm = TRUE),
    sas_l_missed_true_mean = mean(sas_l_missed_true, na.rm = TRUE),
    sas_a_missed_true_mean = mean(sas_a_missed_true, na.rm = TRUE),
    sas_l_false_positive_mean = mean(sas_l_false_positive, na.rm = TRUE),
    sas_a_false_positive_mean = mean(sas_a_false_positive, na.rm = TRUE),
    sas_l_pi_min_mean = mean(sas_l_pi_min, na.rm = TRUE),
    sas_l_pi_max_mean = mean(sas_l_pi_max, na.rm = TRUE),
    sas_l_pi_ess_mean = mean(sas_l_pi_ess, na.rm = TRUE),
    sas_l_weight_ratio_mean = mean(sas_l_weight_ratio, na.rm = TRUE),
    sas_a_pi_min_mean = mean(sas_a_pi_min, na.rm = TRUE),
    sas_a_pi_max_mean = mean(sas_a_pi_max, na.rm = TRUE),
    sas_a_pi_ess_mean = mean(sas_a_pi_ess, na.rm = TRUE),
    sas_a_weight_ratio_mean = mean(sas_a_weight_ratio, na.rm = TRUE)
  )
  for (method in c("UNIF", "SAS_L", "SAS_A", "IBOSS", "LEV")) {
    for (phase in c("sampling", "lqa", "prediction")) {
      field <- paste0(phase, "_time_", method)
      summary[[field]] <- safe_mean(vapply(results, `[[`, numeric(1), field))
    }
  }
  summary$diagnostics <- do.call(rbind, lapply(results, `[[`, "diagnostics"))
  summary$lambda_diagnostics <- do.call(rbind, lapply(results, `[[`, "lambda_diagnostics"))
  summary
}

run_r2_experiment <- function(r2, cl = NULL) {
  pb <- txtProgressBar(max = itr.max, style = 3)
  on.exit(close(pb), add = TRUE)
  
  results <- vector("list", itr.max)
  
  if (!is.null(cl) && length(cl) > 1L) {
    next_itr <- 1L
    initial_jobs <- min(length(cl), itr.max)
    
    for (worker in seq_len(initial_jobs)) {
      parallel:::sendCall(cl[[worker]], run_single_iteration, list(r2 = r2, itr = next_itr), tag = next_itr)
      next_itr <- next_itr + 1L
    }
    
    completed <- 0L
    while (completed < itr.max) {
      ans <- parallel:::recvOneResult(cl)
      results[[ans$tag]] <- ans$value
      completed <- completed + 1L
      setTxtProgressBar(pb, completed)
      
      if (next_itr <= itr.max) {
        parallel:::sendCall(cl[[ans$node]], run_single_iteration, list(r2 = r2, itr = next_itr), tag = next_itr)
        next_itr <- next_itr + 1L
      }
    }
  } else {
    for (itr in seq_len(itr.max)) {
      results[[itr]] <- run_single_iteration(r2, itr)
      setTxtProgressBar(pb, itr)
    }
  }
  
  summarize_r2_results(results, r2)
}

run_data_case <- function(data_case) {
  cat("\n============================================================\n")
  cat("Running data case:", data_case, "\n")
  cat("============================================================\n")
  
  tb <- Sys.time()
  real_data <- prepare_blogfeedback_data()
  X_train <- real_data$X_train
  Y_train <- real_data$Y_train
  X_test <- real_data$X_test
  Y_test <- real_data$Y_test
  Y_test_raw <- real_data$Y_test_raw
  y_center <- real_data$y_center
  y_scale <- real_data$y_scale
  n <- nrow(X_train)
  p <- ncol(X_train)
  
  assign("X_train", X_train, envir = .GlobalEnv)
  assign("Y_train", Y_train, envir = .GlobalEnv)
  assign("X_test", X_test, envir = .GlobalEnv)
  assign("Y_test", Y_test, envir = .GlobalEnv)
  assign("Y_test_raw", Y_test_raw, envir = .GlobalEnv)
  assign("y_center", y_center, envir = .GlobalEnv)
  assign("y_scale", y_scale, envir = .GlobalEnv)
  assign("n", n, envir = .GlobalEnv)
  assign("p", p, envir = .GlobalEnv)
  
  cat(sprintf("Training file: %s\n", real_data$train_file))
  cat(sprintf("Official test files: %d files.\n", length(real_data$test_files)))
  cat(sprintf("Official split: train n=%d, test n=%d.\n",
              nrow(X_train), nrow(X_test)))
  cat(sprintf("Model matrix: n_train=%d, n_test=%d, p=%d.\n",
              nrow(X_train), nrow(X_test), p))
  # Persist the settings and source identity beside this run's CSVs.
  solver_config <- cbind(as.data.frame(lqa_control), data.frame(
    solver_mode = "paper_fixed_ridge", objective_diagnostic_relative_tol = 1e-10,
    initialization = "independent warm-zero path and weighted ridge",
    within_lambda_selection = "lowest original SCAD objective after checks",
    across_lambda_selection = "weighted GCV", repetitions = itr.max,
    rho_is_fixed = TRUE, mse_definition = "sum((beta_hat-beta_FULL)^2)",
    r_source_md5 = unname(tools::md5sum(file.path(script_dir, "linear_blogfeedback_compare.R"))),
    cpp_source_md5 = unname(tools::md5sum(file.path(script_dir, "lqaRcpp.cpp"))),
    stringsAsFactors = FALSE
  ))
  write.csv(solver_config, file.path(RESULT_DIR,
    paste0("scad_compare_no_class_solver_config_", data_case, ".csv")), row.names = FALSE)
  cat(sprintf("LQA: fixed rho_iter=%g, rho_init=%g, step tol=%g, KKT tol=%g.\n",
              lqa_control$rho_iter, lqa_control$rho_init, lqa_control$tol_lqa, lqa_control$tol_kkt))
  cat("Fitting FULL benchmark on training data.\n")
  full_started <- proc.time()[["elapsed"]]
  full_fit <- fit_full_scad_benchmark(X_train, Y_train, return_fit = TRUE)
  full_lqa_time <- proc.time()[["elapsed"]] - full_started
  full_times <- matrix(c(0, full_lqa_time, 0), nrow = 1L,
                       dimnames = list("FULL", c("sampling", "lqa", "prediction")))
  full_tables <- build_diagnostic_tables(
    list(FULL = make_fit_diagnostics(full_fit, seq_len(n), rep(1, n))),
    list(FULL = make_lambda_diagnostics(full_fit)), full_times,
    n = n, p = p, r1 = r1, r2 = NA_integer_, iteration = 0L,
    data_case = data_case
  )
  diagnostics_df <- full_tables$fit
  lambda_diagnostics_df <- full_tables$lambda
  diagnostic_file <- file.path(RESULT_DIR, paste0("scad_compare_no_class_diagnostics_", data_case, ".csv"))
  lambda_diagnostic_file <- file.path(RESULT_DIR, paste0("scad_compare_no_class_lambda_diagnostics_", data_case, ".csv"))
  write.csv(diagnostics_df, diagnostic_file, row.names = FALSE)
  write.csv(lambda_diagnostics_df, lambda_diagnostic_file, row.names = FALSE)
  if (!isTRUE(full_fit$success)) stop("SCAD GCV failed: ", full_fit$failure_reason)
  beta_full <- full_fit$beta
  if (length(beta_full) != p) stop("FULL benchmark beta length does not match the number of predictors.")
  assign("beta_full", beta_full, envir = .GlobalEnv)
  
  num_cores <- 20
  cat(sprintf("Running %d iterations per n with %d worker(s).\n", itr.max, num_cores))
  
  cl <- NULL
  if (num_cores > 1L) {
    cl <- makeCluster(num_cores)
    on.exit(stopCluster(cl), add = TRUE)
    
    invisible(clusterMap(
      cl,
      fun = initialize_worker,
      delay = seq(0, by = 0.5, length.out = num_cores),
      MoreArgs = list(script_dir = script_dir,
                      use_cpp_lqa = isTRUE(getOption("scad.use_cpp_lqa", TRUE)))
    ))
    
    clusterExport(
      cl,
      varlist = c(
        "n", "p", "r1", "tol_zero", "DATA_SEED",
        "lambda_grid_control", "lqa_control",
        "X_train", "Y_train", "X_test", "Y_test_raw", "y_center", "y_scale", "beta_full",
        "idx_IBOSS", "fit_scad_gcv",
        "compute_test_mspe", "safe_inverse",
        "make_weighted_lqa_lambda_grid", "scad_final_lambda_floor", "scad_final_lambda_tail",
        "fit_weighted_scad_lqa_given_lambda",
        "fit_weighted_scad_lqa_given_lambda_r", "make_fit_diagnostics",
        "make_lambda_diagnostics", "build_diagnostic_tables",
        "select_lambda_weighted_lqa_gcv", "fit_sas_weighted_scad",
        "run_single_iteration"
      ),
      envir = environment()
    )
  }
  
  r2_values <- r2_seq
  n_results <- vector("list", length(r2_values))
  for (k in seq_along(r2_values)) {
    r2 <- r2_values[k]
    cat("\n========== Running r2 =", r2, "==========\n")
    n_results[[k]] <- run_r2_experiment(r2, cl)
    diagnostics_df <- rbind(diagnostics_df, n_results[[k]]$diagnostics)
    lambda_diagnostics_df <- rbind(lambda_diagnostics_df, n_results[[k]]$lambda_diagnostics)
    write.csv(diagnostics_df, diagnostic_file, row.names = FALSE)
    write.csv(lambda_diagnostics_df, lambda_diagnostic_file, row.names = FALSE)
  }
  
  mse_UNIF_vec <- vapply(n_results, `[[`, numeric(1), "mse_UNIF")
  mse_SAS_L_vec <- vapply(n_results, `[[`, numeric(1), "mse_SAS_L")
  mse_SAS_A_vec <- vapply(n_results, `[[`, numeric(1), "mse_SAS_A")
  mse_IBOSS_vec <- vapply(n_results, `[[`, numeric(1), "mse_IBOSS")
  mse_LEV_vec <- vapply(n_results, `[[`, numeric(1), "mse_LEV")
  success_UNIF_vec <- vapply(n_results, `[[`, numeric(1), "success_UNIF")
  success_SAS_L_vec <- vapply(n_results, `[[`, numeric(1), "success_SAS_L")
  success_SAS_A_vec <- vapply(n_results, `[[`, numeric(1), "success_SAS_A")
  success_IBOSS_vec <- vapply(n_results, `[[`, numeric(1), "success_IBOSS")
  success_LEV_vec <- vapply(n_results, `[[`, numeric(1), "success_LEV")
  
  time_UNIF_vec <- vapply(n_results, `[[`, numeric(1), "time_UNIF")
  time_SAS_L_vec <- vapply(n_results, `[[`, numeric(1), "time_SAS_L")
  time_SAS_A_vec <- vapply(n_results, `[[`, numeric(1), "time_SAS_A")
  time_IBOSS_vec <- vapply(n_results, `[[`, numeric(1), "time_IBOSS")
  time_LEV_vec <- vapply(n_results, `[[`, numeric(1), "time_LEV")
  mspe_UNIF_vec <- vapply(n_results, `[[`, numeric(1), "mspe_UNIF")
  mspe_SAS_L_vec <- vapply(n_results, `[[`, numeric(1), "mspe_SAS_L")
  mspe_SAS_A_vec <- vapply(n_results, `[[`, numeric(1), "mspe_SAS_A")
  mspe_IBOSS_vec <- vapply(n_results, `[[`, numeric(1), "mspe_IBOSS")
  mspe_LEV_vec <- vapply(n_results, `[[`, numeric(1), "mspe_LEV")
  n_UNIF_vec <- vapply(n_results, `[[`, numeric(1), "n_UNIF")
  n_SAS_L_vec <- vapply(n_results, `[[`, numeric(1), "n_SAS_L")
  n_SAS_A_vec <- vapply(n_results, `[[`, numeric(1), "n_SAS_A")
  n_IBOSS_vec <- vapply(n_results, `[[`, numeric(1), "n_IBOSS")
  n_LEV_vec <- vapply(n_results, `[[`, numeric(1), "n_LEV")
  pilot_selected_mean_vec <- vapply(n_results, `[[`, numeric(1), "pilot_selected_mean")
  sas_l_selected_mean_vec <- vapply(n_results, `[[`, numeric(1), "sas_l_selected_mean")
  sas_a_selected_mean_vec <- vapply(n_results, `[[`, numeric(1), "sas_a_selected_mean")
  sas_l_missed_true_mean_vec <- vapply(n_results, `[[`, numeric(1), "sas_l_missed_true_mean")
  sas_a_missed_true_mean_vec <- vapply(n_results, `[[`, numeric(1), "sas_a_missed_true_mean")
  sas_l_false_positive_mean_vec <- vapply(n_results, `[[`, numeric(1), "sas_l_false_positive_mean")
  sas_a_false_positive_mean_vec <- vapply(n_results, `[[`, numeric(1), "sas_a_false_positive_mean")
  sas_l_pi_min_mean_vec <- vapply(n_results, `[[`, numeric(1), "sas_l_pi_min_mean")
  sas_l_pi_max_mean_vec <- vapply(n_results, `[[`, numeric(1), "sas_l_pi_max_mean")
  sas_l_pi_ess_mean_vec <- vapply(n_results, `[[`, numeric(1), "sas_l_pi_ess_mean")
  sas_l_weight_ratio_mean_vec <- vapply(n_results, `[[`, numeric(1), "sas_l_weight_ratio_mean")
  sas_a_pi_min_mean_vec <- vapply(n_results, `[[`, numeric(1), "sas_a_pi_min_mean")
  sas_a_pi_max_mean_vec <- vapply(n_results, `[[`, numeric(1), "sas_a_pi_max_mean")
  sas_a_pi_ess_mean_vec <- vapply(n_results, `[[`, numeric(1), "sas_a_pi_ess_mean")
  sas_a_weight_ratio_mean_vec <- vapply(n_results, `[[`, numeric(1), "sas_a_weight_ratio_mean")
  
  for (res in n_results) {
    cat(sprintf("\nr2=%d | MSE: UNIF=%.4f, SAS_L=%.4f, SAS_A=%.4f, IBOSS=%.4f, LEV=%.4f\n",
                res$r2, res$mse_UNIF, res$mse_SAS_L, res$mse_SAS_A, res$mse_IBOSS, res$mse_LEV))
    cat(sprintf("r2=%d | Time: UNIF=%.4f, SAS_L=%.4f, SAS_A=%.4f, IBOSS=%.4f, LEV=%.4f seconds\n",
                res$r2, res$time_UNIF, res$time_SAS_L, res$time_SAS_A, res$time_IBOSS, res$time_LEV))
    cat(sprintf("r2=%d | MSPE: UNIF=%.4f, SAS_L=%.4f, SAS_A=%.4f, IBOSS=%.4f, LEV=%.4f\n",
                res$r2, res$mspe_UNIF, res$mspe_SAS_L, res$mspe_SAS_A,
                res$mspe_IBOSS, res$mspe_LEV))
    cat(sprintf("r2=%d | sample size: UNIF=%.1f, SAS_L=%.1f, SAS_A=%.1f, IBOSS=%.1f, LEV=%.1f\n",
                res$r2, res$n_UNIF, res$n_SAS_L, res$n_SAS_A, res$n_IBOSS, res$n_LEV))
    cat(sprintf("r2=%d | success: UNIF=%.2f, SAS_L=%.2f, SAS_A=%.2f, IBOSS=%.2f, LEV=%.2f\n",
                res$r2, res$success_UNIF, res$success_SAS_L, res$success_SAS_A,
                res$success_IBOSS, res$success_LEV))
  }
  
  te <- Sys.time()
  cat("\nTotal time:", format(te - tb), "\n")
  
  # ---- Summary table ----
  summary_df <- data.frame(
    n = rep(n, length(r2_values)),
    r2 = r2_values,
    r = r2_values,
    mse_UNIF = mse_UNIF_vec,
    `mse_SAS_L` = mse_SAS_L_vec,
    `mse_SAS_A` = mse_SAS_A_vec,
    mse_IBOSS = mse_IBOSS_vec,
    mse_LEV = mse_LEV_vec,
    success_UNIF = success_UNIF_vec,
    `success_SAS_L` = success_SAS_L_vec,
    `success_SAS_A` = success_SAS_A_vec,
    success_IBOSS = success_IBOSS_vec,
    success_LEV = success_LEV_vec,
    time_UNIF = time_UNIF_vec,
    `time_SAS_L` = time_SAS_L_vec,
    `time_SAS_A` = time_SAS_A_vec,
    time_IBOSS = time_IBOSS_vec,
    time_LEV = time_LEV_vec,
    mspe_UNIF = mspe_UNIF_vec,
    `mspe_SAS_L` = mspe_SAS_L_vec,
    `mspe_SAS_A` = mspe_SAS_A_vec,
    mspe_IBOSS = mspe_IBOSS_vec,
    mspe_LEV = mspe_LEV_vec,
    n_UNIF = n_UNIF_vec,
    `n_SAS_L` = n_SAS_L_vec,
    `n_SAS_A` = n_SAS_A_vec,
    n_IBOSS = n_IBOSS_vec,
    n_LEV = n_LEV_vec,
    pilot_selected_mean = pilot_selected_mean_vec,
    sas_l_selected_mean = sas_l_selected_mean_vec,
    sas_a_selected_mean = sas_a_selected_mean_vec,
    sas_l_missed_true_mean = sas_l_missed_true_mean_vec,
    sas_a_missed_true_mean = sas_a_missed_true_mean_vec,
    sas_l_false_positive_mean = sas_l_false_positive_mean_vec,
    sas_a_false_positive_mean = sas_a_false_positive_mean_vec,
    sas_l_pi_min_mean = sas_l_pi_min_mean_vec,
    sas_l_pi_max_mean = sas_l_pi_max_mean_vec,
    sas_l_pi_ess_mean = sas_l_pi_ess_mean_vec,
    sas_l_weight_ratio_mean = sas_l_weight_ratio_mean_vec,
    sas_a_pi_min_mean = sas_a_pi_min_mean_vec,
    sas_a_pi_max_mean = sas_a_pi_max_mean_vec,
    sas_a_pi_ess_mean = sas_a_pi_ess_mean_vec,
    sas_a_weight_ratio_mean = sas_a_weight_ratio_mean_vec,
    check.names = FALSE
  )
  for (method in c("UNIF", "SAS_L", "SAS_A", "IBOSS", "LEV")) {
    for (phase in c("sampling", "lqa", "prediction")) {
      field <- paste0(phase, "_time_", method)
      summary_df[[field]] <- vapply(n_results, `[[`, numeric(1), field)
    }
  }
  print(summary_df)

  # ---- Iteration-level MSPE and coefficient-distance MSE table ----
  iter_summary_df <- do.call(
    rbind,
    lapply(n_results, function(res) {
      rbind(
        data.frame(data_case = data_case, n = n, r2 = res$r2, r = res$r2, Method = "UNIF", iteration = seq_along(res$mspe_iter_UNIF), mspe = res$mspe_iter_UNIF, mse = res$mse_iter_UNIF),
        data.frame(data_case = data_case, n = n, r2 = res$r2, r = res$r2, Method = "SAS_L", iteration = seq_along(res$mspe_iter_SAS_L), mspe = res$mspe_iter_SAS_L, mse = res$mse_iter_SAS_L),
        data.frame(data_case = data_case, n = n, r2 = res$r2, r = res$r2, Method = "SAS_A", iteration = seq_along(res$mspe_iter_SAS_A), mspe = res$mspe_iter_SAS_A, mse = res$mse_iter_SAS_A),
        data.frame(data_case = data_case, n = n, r2 = res$r2, r = res$r2, Method = "IBOSS", iteration = seq_along(res$mspe_iter_IBOSS), mspe = res$mspe_iter_IBOSS, mse = res$mse_iter_IBOSS),
        data.frame(data_case = data_case, n = n, r2 = res$r2, r = res$r2, Method = "LEV", iteration = seq_along(res$mspe_iter_LEV), mspe = res$mspe_iter_LEV, mse = res$mse_iter_LEV)
      )
    })
  )

  # Save the result tables before drawing the MSPE boxplot.
  write.csv(summary_df,
            file = file.path(RESULT_DIR, paste0("scad_compare_no_class_summary_", data_case, ".csv")),
            row.names = FALSE)

  write.csv(iter_summary_df,
            file = file.path(RESULT_DIR, paste0("scad_compare_no_class_iter_summary_", data_case, ".csv")),
            row.names = FALSE)

  # Keep the plotting script's variables isolated from the simulation.
  plot_script <- file.path(script_dir, "linear_blogfeedback_plot_results_only.R")
  if (!file.exists(plot_script)) {
    stop("Cannot find plotting script: ", plot_script)
  }
  sys.source(
    plot_script,
    envir = new.env(parent = globalenv())
  )
}

for (data_case in data_cases) {
  run_data_case(data_case)
}
