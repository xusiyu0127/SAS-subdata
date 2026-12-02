# Read saved results using the same plotting functions as run_experiment().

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

source(file.path(get_script_dir(), "plot_mse_boxplot_shared.R"), local = TRUE)

# Read just the plotting defaults from the main file, without running or
# compiling the simulation. Explicit options still select older saved runs.
plot_settings <- new.env(parent = baseenv())
for (expr in parse(file.path(script_dir, "poisson_compare.R"),
                   encoding = "UTF-8")) {
  if (is.call(expr) && identical(expr[[1L]], as.name("<-")) &&
      is.symbol(expr[[2L]]) &&
      as.character(expr[[2L]]) %in% c("label", "all_noise_types", "q_values", "noise_types")) {
    eval(expr, envir = plot_settings)
  }
}
plot_label <- getOption("poisson.plot.label", plot_settings$label)
if (length(plot_label) != 1L || is.na(plot_label) ||
    !plot_label %in% c(0L, 1L)) {
  stop("poisson.plot.label must be 0 or 1.")
}
plot_subdir <- if (plot_label == 1L) "fixed_r2_vary_n" else ""
plot_data_dir <- getOption(
  "poisson.plot.data_dir", file.path(default_data_dir, plot_subdir)
)
plot_output_dir <- getOption(
  "poisson.plot.output_dir", file.path(default_output_dir, plot_subdir)
)
plot_x_var <- if (plot_label == 1L) "n" else "r2"
plot_q_values <- getOption("poisson.plot.q_values", plot_settings$q_values)
plot_distributions <- getOption("poisson.plot.distributions", plot_settings$noise_types)
for (q_value in plot_q_values) {
  output_name <- paste0("poisson_compare_r_log_mse_boxplot_q", q_value,
                        "_1x", length(plot_distributions), "_formatted")
  if (length(plot_q_values) == 1L && q_value == 5L &&
      identical(plot_distributions, c("normal", "uniform"))) {
    output_name <- "poisson_compare_r_log_mse_boxplot_1x2_formatted"
  }
  save_composite(
    q_values = q_value,
    ncol = length(plot_distributions),
    nrow = 1,
    show_q = FALSE,
    output_name = output_name,
    output_width = 10,
    output_height = 4.8,
    distribution_order = plot_distributions,
    data_dir = plot_data_dir,
    output_dir = plot_output_dir,
    x_var = plot_x_var
  )
}
