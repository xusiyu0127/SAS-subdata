safe_mean_diag <- function(x) {
  x <- as.numeric(x)
  if (all(!is.finite(x))) NA_real_ else mean(x[is.finite(x)])
}

safe_cor_diag <- function(x, y) {
  x <- as.numeric(x)
  y <- as.numeric(y)
  keep <- is.finite(x) & is.finite(y)
  if (sum(keep) < 5L || sd(x[keep]) == 0 || sd(y[keep]) == 0) {
    return(NA_real_)
  }
  cor(x[keep], y[keep])
}

safe_column_mean <- function(df, name) {
  if (!name %in% names(df)) {
    return(NA_real_)
  }
  safe_mean_diag(df[[name]])
}

run_sas_diagnostic_analysis <- function(data_dir, data_cases = NULL) {
  files <- list.files(
    data_dir,
    pattern = "^scad_compare_iter_summary_.*\\.csv$",
    full.names = TRUE
  )
  if (length(files) == 0L) {
    stop("No iteration-level result files found in: ", data_dir)
  }

  if (!is.null(data_cases)) {
    files <- file.path(
      data_dir, paste0("scad_compare_iter_summary_", data_cases, ".csv")
    )
    missing_files <- files[!file.exists(files)]
    if (length(missing_files) > 0L) {
      stop("Missing iteration-level result file(s): ",
           paste(basename(missing_files), collapse = ", "))
    }
  }

  required <- c(
    "data_case", "n", "r1", "r2", "Method", "iteration", "mse", "mspe",
    "mse_post_refit", "mspe_post_refit", "exact", "lambda_ratio",
    "gcv_relative_gap", "lambda_boundary", "sample_unique_ratio",
    "sample_weight_ess_ratio", "sample_weight_cv", "sample_weight_ratio",
    "pilot_lambda_ratio", "pilot_gcv_relative_gap",
    "pilot_lambda_boundary", "pilot_sample_unique_ratio"
  )
  all_data <- do.call(rbind, lapply(files, function(path) {
    x <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
    missing <- setdiff(required, names(x))
    if (length(missing) > 0L) {
      stop(
        basename(path), " is missing diagnostic column(s): ",
        paste(missing, collapse = ", "),
        ". Rerun linear_compare.R with diagnostics enabled."
      )
    }
    x
  }))

  group_key <- interaction(
    all_data$data_case, all_data$n, all_data$r1, all_data$r2,
    all_data$Method, drop = TRUE, lex.order = TRUE
  )
  groups <- split(all_data, group_key)

  rows <- lapply(groups, function(df) {
    unif <- all_data[
      all_data$data_case == df$data_case[1L] &
        all_data$n == df$n[1L] &
        all_data$r1 == df$r1[1L] &
        all_data$r2 == df$r2[1L] &
        all_data$Method == "UNIF",
      c("iteration", "mse", "mspe"), drop = FALSE
    ]
    paired <- merge(
      df[, c("iteration", "mse", "mspe"), drop = FALSE],
      unif, by = "iteration", suffixes = c("", "_UNIF")
    )

    mse_mean <- safe_mean_diag(df$mse)
    mspe_mean <- safe_mean_diag(df$mspe)
    mse_refit_mean <- safe_mean_diag(df$mse_post_refit)
    mspe_refit_mean <- safe_mean_diag(df$mspe_post_refit)
    refit_ratio <- mse_refit_mean / mse_mean
    ess_ratio <- safe_mean_diag(df$sample_weight_ess_ratio)
    unique_ratio <- safe_mean_diag(df$sample_unique_ratio)
    weight_cv <- safe_mean_diag(df$sample_weight_cv)
    gcv_gap <- safe_mean_diag(df$gcv_relative_gap)
    boundary_rate <- safe_mean_diag(df$lambda_boundary)
    exact_rate <- safe_mean_diag(df$exact)
    pilot_gap <- safe_mean_diag(df$pilot_gcv_relative_gap)
    pilot_boundary_rate <- safe_mean_diag(df$pilot_lambda_boundary)
    scad_threshold_ratio <- safe_column_mean(df, "scad_threshold_ratio")
    pilot_scad_threshold_ratio <- safe_column_mean(
      df, "pilot_scad_threshold_ratio"
    )
    pilot_exact_rate <- safe_column_mean(df, "pilot_exact")
    pilot_mse <- safe_column_mean(df, "pilot_mse")
    pilot_signal_leakage_mse <- safe_column_mean(
      df, "pilot_signal_leakage_mse"
    )
    pilot_residual_signal_correlation <- safe_column_mean(
      df, "pilot_residual_signal_correlation"
    )

    signals <- character(0)
    if (is.finite(exact_rate) && exact_rate < 0.9) {
      signals <- c(signals, "support_selection")
    }
    if (is.finite(refit_ratio) && refit_ratio < 0.95) {
      signals <- c(signals, "SCAD_GCV_shrinkage")
    }
    if (is.finite(refit_ratio) && refit_ratio > 1.05) {
      signals <- c(signals, "penalty_is_helping")
    }
    if (is.finite(ess_ratio) && ess_ratio < 0.75) {
      signals <- c(signals, "weight_variability")
    }
    if (is.finite(unique_ratio) && unique_ratio < 0.85) {
      signals <- c(signals, "duplicate_sampling")
    }
    if (is.finite(gcv_gap) && gcv_gap < 0.01) {
      signals <- c(signals, "flat_GCV_minimum")
    }
    if (is.finite(boundary_rate) && boundary_rate > 0.2) {
      signals <- c(signals, "lambda_grid_boundary")
    }
    if (is.finite(scad_threshold_ratio) && scad_threshold_ratio >= 1) {
      signals <- c(signals, "SCAD_active_coefficients_penalized")
    }
    if (df$Method[1L] %in% c("SAS_A", "SAS_L") &&
        is.finite(pilot_gap) && pilot_gap < 0.01) {
      signals <- c(signals, "flat_pilot_GCV_minimum")
    }
    if (df$Method[1L] %in% c("SAS_A", "SAS_L") &&
        is.finite(pilot_boundary_rate) && pilot_boundary_rate > 0.2) {
      signals <- c(signals, "pilot_lambda_grid_boundary")
    }
    if (df$Method[1L] %in% c("SAS_A", "SAS_L") &&
        is.finite(pilot_scad_threshold_ratio) &&
        pilot_scad_threshold_ratio >= 1) {
      signals <- c(signals, "pilot_active_coefficients_penalized")
    }
    if (length(signals) == 0L) {
      signals <- "no_single_strong_signal"
    }

    data.frame(
      data_case = df$data_case[1L],
      n = df$n[1L], r1 = df$r1[1L], r2 = df$r2[1L],
      Method = df$Method[1L], valid_iterations = sum(is.finite(df$mse)),
      mse_mean = mse_mean, mspe_mean = mspe_mean,
      mse_ratio_to_UNIF = safe_mean_diag(paired$mse) /
        safe_mean_diag(paired$mse_UNIF),
      mspe_ratio_to_UNIF = safe_mean_diag(paired$mspe) /
        safe_mean_diag(paired$mspe_UNIF),
      mse_post_refit_mean = mse_refit_mean,
      mspe_post_refit_mean = mspe_refit_mean,
      mse_post_refit_ratio = refit_ratio,
      mspe_post_refit_ratio = mspe_refit_mean / mspe_mean,
      exact_selection_rate = exact_rate,
      lambda_ratio_mean = safe_mean_diag(df$lambda_ratio),
      lambda_min_ratio_mean = safe_column_mean(df, "lambda_min_ratio"),
      lambda_grid_size_mean = safe_column_mean(df, "lambda_grid_size"),
      scad_threshold_ratio_mean = scad_threshold_ratio,
      gcv_relative_gap_mean = gcv_gap,
      lambda_boundary_rate = boundary_rate,
      sample_unique_ratio_mean = unique_ratio,
      sample_weight_ess_ratio_mean = ess_ratio,
      sample_weight_cv_mean = weight_cv,
      sample_weight_ratio_mean = safe_mean_diag(df$sample_weight_ratio),
      pilot_lambda_ratio_mean = safe_mean_diag(df$pilot_lambda_ratio),
      pilot_lambda_min_ratio_mean = safe_column_mean(
        df, "pilot_lambda_min_ratio"
      ),
      pilot_lambda_grid_size_mean = safe_column_mean(
        df, "pilot_lambda_grid_size"
      ),
      pilot_scad_threshold_ratio_mean = pilot_scad_threshold_ratio,
      pilot_gcv_relative_gap_mean = pilot_gap,
      pilot_lambda_boundary_rate = pilot_boundary_rate,
      pilot_sample_unique_ratio_mean = safe_mean_diag(df$pilot_sample_unique_ratio),
      pilot_exact_selection_rate = pilot_exact_rate,
      pilot_mse_mean = pilot_mse,
      pilot_signal_leakage_mse_mean = pilot_signal_leakage_mse,
      pilot_residual_signal_correlation_mean =
        pilot_residual_signal_correlation,
      cor_mse_lambda_ratio = safe_cor_diag(df$mse, df$lambda_ratio),
      cor_mse_pilot_lambda_ratio = safe_cor_diag(df$mse, df$pilot_lambda_ratio),
      cor_mse_gcv_gap = safe_cor_diag(df$mse, df$gcv_relative_gap),
      cor_mse_unique_ratio = safe_cor_diag(df$mse, df$sample_unique_ratio),
      cor_mse_weight_ess_ratio = safe_cor_diag(df$mse, df$sample_weight_ess_ratio),
      cor_mse_weight_cv = safe_cor_diag(df$mse, df$sample_weight_cv),
      diagnostic_signal = paste(unique(signals), collapse = ";"),
      stringsAsFactors = FALSE
    )
  })

  diagnostic_df <- do.call(rbind, rows)
  diagnostic_df <- diagnostic_df[
    order(diagnostic_df$data_case, diagnostic_df$n, diagnostic_df$Method),
    , drop = FALSE
  ]
  output_file <- file.path(data_dir, "scad_sas_diagnostic_summary.csv")
  write.csv(diagnostic_df, output_file, row.names = FALSE)
  message("Saved diagnostic summary: ", output_file)
  invisible(diagnostic_df)
}
