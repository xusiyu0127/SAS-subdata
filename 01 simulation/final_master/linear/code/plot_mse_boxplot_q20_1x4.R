#!/usr/bin/env Rscript

# Read saved results using the same plotting functions as the main experiment.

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

save_composite(
  q_values = 20,
  ncol = 4,
  nrow = 1,
  show_q = FALSE,
  output_name = "linear_compare_log_mse_boxplot_q20_1x4",
  output_width = 16,
  output_height = 4.8
)
