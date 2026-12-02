### Shared plotting functions for the Poisson simulation MSE figures.
### Source this file from a thin entry script, then call save_composite().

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

resolve_plot_directory <- function(sibling_name) {
  normalizePath(file.path(script_dir, "..", sibling_name),
                winslash = "/", mustWork = FALSE)
}

default_data_dir <- resolve_plot_directory("data")
default_output_dir <- resolve_plot_directory("figure")
prefix_candidates <- list(
  list(
    summary = "poisson_compare_r_summary_",
    iter = "poisson_compare_r_iter_summary_"
  ),
  list(
    summary = "poisson_minimal_compare_r_summary_",
    iter = "poisson_minimal_compare_r_iter_summary_"
  )
)

method_levels <- c("UNIF", "LEV", "IBOSS", "FULL", "SAS_A", "SAS_L")
drop_full_for_plot <- TRUE

if (!requireNamespace("ggplot2", quietly = TRUE)) {
  stop("Package 'ggplot2' is required for plotting.")
}
if (!requireNamespace("patchwork", quietly = TRUE)) {
  stop("Package 'patchwork' is required for the composite figure.")
}

save_plot_pdf <- function(filename, plot, width, height) {
  tryCatch(
    ggplot2::ggsave(
      filename,
      plot,
      width = width,
      height = height,
      device = grDevices::cairo_pdf
    ),
    error = function(e) {
      warning(
        "cairo_pdf failed for ",
        basename(filename),
        "; retrying with grDevices::pdf. Original error: ",
        conditionMessage(e)
      )
      ggplot2::ggsave(
        filename,
        plot,
        width = width,
        height = height,
        device = grDevices::pdf
      )
    }
  )
}

method_labels <- c(
  UNIF = "UNIF",
  LEV = "LEV",
  `SAS_A` = "SAS[A]",
  `SAS_L` = "SAS[L]",
  IBOSS = "IBOSS",
  FULL = "FULL"
)
method_label_values <- function(methods) {
  parse(text = unname(method_labels[methods]))
}
method_colors <- c(
  UNIF = "#0000FF",
  `SAS_A` = "#FF0000",
  `SAS_L` = "#000000",
  IBOSS = "#CC79A7",
  LEV = "#BDBDBD",
  FULL = "#000000"
)

method_shapes <- c(
  UNIF = 16,
  LEV = 18,
  `SAS_A` = 4,
  `SAS_L` = 17,
  IBOSS = 15,
  FULL = 8
)
method_linetypes <- c(
  UNIF = "dotted",
  LEV = "dotted",
  `SAS_A` = "solid",
  `SAS_L` = "solid",
  IBOSS = "dotdash",
  FULL = "dashed"
)
method_mse_columns <- list(
  UNIF = "mse_UNIF",
  LEV = "mse_LEV",
  IBOSS = "mse_IBOSS",
  FULL = "mse_FULL",
  `SAS_A` = "mse_SAS_A",
  `SAS_L` = "mse_SAS_L"
)

cap_width <- 0.18
drop_r2_values <- numeric(0)

safe_mse_log10 <- function(x) {
  log10(pmax(x, .Machine$double.eps))
}

canonical_plot_methods <- function() {
  if (drop_full_for_plot) setdiff(method_levels, "FULL") else method_levels
}

validate_canonical_methods <- function(x, context) {
  values <- as.character(x)
  present_methods <- unique(values)
  missing_methods <- setdiff(
    canonical_plot_methods(),
    present_methods
  )
  if (length(missing_methods) > 0L) {
    stop(
      context,
      " is missing canonical Method value(s): ",
      paste(missing_methods, collapse = ", ")
    )
  }
  unknown_methods <- setdiff(present_methods, method_levels)
  if (length(unknown_methods) > 0L) {
    stop(
      context,
      " contains unsupported Method value(s): ",
      paste(unknown_methods, collapse = ", ")
    )
  }
  values
}

make_data_case_from_file <- function(path, prefix) {
  name <- basename(path)
  sub("\\.csv$", "", sub(paste0("^", prefix), "", name))
}

normalize_method_order <- function(df) {
  plot_methods <- canonical_plot_methods()
  method_col <- if ("Method" %in% names(df)) "Method" else "method"
  extra_methods <- setdiff(unique(as.character(df[[method_col]])), plot_methods)
  df[[method_col]] <- factor(
    as.character(df[[method_col]]),
    levels = c(plot_methods, extra_methods)
  )
  df
}

summarize_from_iter <- function(iter_summary) {
  method_col <- if ("Method" %in% names(iter_summary)) "Method" else "method"
  mse_col <- if ("mse" %in% names(iter_summary)) "mse" else "mse_beta"
  iter_summary[[method_col]] <- validate_canonical_methods(
    iter_summary[[method_col]],
    "Iteration data"
  )
  plot_r <- if ("r2" %in% names(iter_summary)) iter_summary$r2 else iter_summary$r
  if (!"r1" %in% names(iter_summary)) iter_summary$r1 <- NA_real_
  # Preserve unknown legacy r1 as a group rather than dropping its rows.
  pilot_key <- ifelse(is.na(iter_summary$r1), "unknown", as.character(iter_summary$r1))
  status_col <- intersect(c("success", "converged"), names(iter_summary))
  if (length(status_col)) {
    valid <- !is.na(iter_summary[[status_col[1L]]]) & iter_summary[[status_col[1L]]]
    iter_summary[[mse_col]][!valid] <- NA_real_
  }
  split_key <- interaction(iter_summary$data_case, iter_summary$n, pilot_key, plot_r,
                           iter_summary[[method_col]], drop = TRUE)
  long_summary <- lapply(split(iter_summary, split_key), function(df) {
    data.frame(
      data_case = df$data_case[1],
      n = df$n[1],
      r1 = df$r1[1],
      r2 = if ("r2" %in% names(df)) df$r2[1] else df$r[1],
      Method = as.character(df[[method_col]][1]),
      mean_mse = if (all(is.na(df[[mse_col]]))) NA_real_ else
        mean(df[[mse_col]], na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })
  long_summary <- do.call(rbind, long_summary)
  grid <- unique(long_summary[, c("data_case", "n", "r1", "r2"), drop = FALSE])
  grid <- grid[order(grid$data_case, grid$n, grid$r1, grid$r2), , drop = FALSE]
  rows <- lapply(seq_len(nrow(grid)), function(i) {
    same_r1 <- if (is.na(grid$r1[i])) is.na(long_summary$r1) else
      !is.na(long_summary$r1) & long_summary$r1 == grid$r1[i]
    df_r2 <- long_summary[long_summary$data_case == grid$data_case[i] &
                            long_summary$n == grid$n[i] &
                            same_r1 &
                            long_summary$r2 == grid$r2[i], , drop = FALSE]
    row <- data.frame(
      data_case = df_r2$data_case[1],
      n = df_r2$n[1],
      r1 = df_r2$r1[1],
      r2 = grid$r2[i],
      r = grid$r2[i]
    )
    for (method in unique(as.character(df_r2$Method))) {
      row[[paste0("mse_", method)]] <- df_r2$mean_mse[df_r2$Method == method][1]
    }
    row
  })
  do.call(rbind, rows)
}

make_mean_long <- function(summary_all, x_var = "r2") {
  x_var <- match.arg(x_var, c("r2", "n"))
  if ("method" %in% names(summary_all) && "mse_beta" %in% names(summary_all)) {
    plot_x <- if (x_var == "r2" && !"r2" %in% names(summary_all)) {
      summary_all$r
    } else summary_all[[x_var]]
    return(data.frame(
      x_value = plot_x,
      Method = validate_canonical_methods(summary_all$method, "Summary data"),
      mean_mse = summary_all$mse_beta,
      stringsAsFactors = FALSE
    ))
  }

  required_summary_columns <- unlist(
    method_mse_columns[canonical_plot_methods()],
    use.names = FALSE
  )
  missing_summary_columns <- setdiff(
    required_summary_columns,
    names(summary_all)
  )
  if (length(missing_summary_columns) > 0L) {
    stop(
      "Summary data is missing canonical column(s): ",
      paste(missing_summary_columns, collapse = ", ")
    )
  }

  pieces <- lapply(method_levels, function(method) {
    mse_col <- method_mse_columns[[method]]
    if (!mse_col %in% names(summary_all)) {
      return(NULL)
    }
    data.frame(
      x_value = if (x_var == "r2" && !"r2" %in% names(summary_all)) {
        summary_all$r
      } else summary_all[[x_var]],
      Method = method,
      mean_mse = summary_all[[mse_col]],
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, pieces[!vapply(pieces, is.null, logical(1))])
}

make_iter_long <- function(iter_summary, x_var = "r2") {
  x_var <- match.arg(x_var, c("r2", "n"))
  plot_x <- if (x_var == "r2" && !"r2" %in% names(iter_summary)) {
    iter_summary$r
  } else iter_summary[[x_var]]
  if ("Method" %in% names(iter_summary) && "mse" %in% names(iter_summary)) {
    out <- data.frame(
      x_value = plot_x,
      Method = as.character(iter_summary$Method),
      mse = iter_summary$mse,
      stringsAsFactors = FALSE
    )
  } else {
    out <- data.frame(
      x_value = plot_x,
      Method = as.character(iter_summary$method),
      mse = iter_summary$mse_beta,
      stringsAsFactors = FALSE
    )
  }
  out$Method <- validate_canonical_methods(out$Method, "Iteration data")
  status_col <- intersect(c("success", "converged"), names(iter_summary))
  if (length(status_col)) {
    valid <- !is.na(iter_summary[[status_col[1L]]]) & iter_summary[[status_col[1L]]]
    out$mse[!valid] <- NA_real_
  }
  out
}

plot_one_case <- function(
  data_case,
  summary_all,
  iter_summary,
  case_number,
  distribution_label,
  x_var = "r2"
) {
  x_var <- match.arg(x_var, c("r2", "n"))
  fixed_vars <- if (x_var == "n") c("r1", "r2") else c("n", "r1")
  for (df in list(summary_all, iter_summary)) {
    if (!x_var %in% names(df) && !(x_var == "r2" && "r" %in% names(df))) {
      stop("Plot data is missing the x-axis column: ", x_var)
    }
    for (nm in intersect(fixed_vars, names(df))) {
      if (length(unique(df[[nm]][!is.na(df[[nm]])])) > 1L) {
        stop("Plotting by ", x_var, " requires a fixed ", nm,
             "; select one experiment configuration.")
      }
    }
  }
  if (drop_full_for_plot) {
    if ("method" %in% names(summary_all)) {
      summary_all <- subset(summary_all, method != "FULL")
    }
    if ("Method" %in% names(iter_summary)) {
      iter_summary <- subset(iter_summary, Method != "FULL")
    } else {
      iter_summary <- subset(iter_summary, method != "FULL")
    }
  }

  mean_df <- make_mean_long(summary_all, x_var = x_var)
  iter_long <- make_iter_long(iter_summary, x_var = x_var)
  if (drop_full_for_plot) {
    mean_df <- subset(mean_df, Method != "FULL")
    iter_long <- subset(iter_long, Method != "FULL")
  }
  if (x_var == "r2") {
    mean_df <- mean_df[!mean_df$x_value %in% drop_r2_values, , drop = FALSE]
    iter_long <- iter_long[!iter_long$x_value %in% drop_r2_values, , drop = FALSE]
  }
  mean_df <- normalize_method_order(mean_df)

  box_df <- iter_long[
    is.finite(iter_long$mse) & iter_long$mse > 0,
    c("x_value", "Method", "mse"),
    drop = FALSE
  ]
  box_df$Value <- safe_mse_log10(box_df$mse)
  box_df <- normalize_method_order(box_df)

  lower_df <- aggregate(
    Value ~ x_value + Method,
    data = box_df,
    FUN = function(x) unname(quantile(x, probs = 0.25, na.rm = TRUE))
  )
  upper_df <- aggregate(
    Value ~ x_value + Method,
    data = box_df,
    FUN = function(x) unname(quantile(x, probs = 0.75, na.rm = TRUE))
  )
  names(lower_df)[names(lower_df) == "Value"] <- "lower"
  names(upper_df)[names(upper_df) == "Value"] <- "upper"
  interval_df <- merge(
    lower_df,
    upper_df,
    by = c("x_value", "Method"),
    all = TRUE,
    sort = FALSE
  )
  interval_df <- normalize_method_order(interval_df)

  x_levels <- sort(unique(c(mean_df$x_value, interval_df$x_value)))
  mean_df$x_factor <- factor(mean_df$x_value, levels = x_levels)
  interval_df$x_factor <- factor(interval_df$x_value, levels = x_levels)

  plot_methods <- levels(mean_df$Method)
  plot_methods <- plot_methods[plot_methods %in% method_levels]

  ggplot2::ggplot(
    interval_df,
    ggplot2::aes(
      x = x_factor,
      color = Method,
      linetype = Method,
      group = interaction(x_factor, Method)
    )
  ) +
    ggplot2::geom_errorbar(
      ggplot2::aes(ymin = lower, ymax = upper),
      width = cap_width,
      linewidth = 0.55,
      linetype = "solid",
      na.rm = TRUE
    ) +
    ggplot2::geom_line(
      data = mean_df,
      ggplot2::aes(
        x = x_factor,
        y = safe_mse_log10(mean_mse),
        color = Method,
        linetype = Method,
        group = Method
      ),
      inherit.aes = FALSE,
      linewidth = 0.65,
      na.rm = TRUE
    ) +
    ggplot2::geom_point(
      data = mean_df,
      ggplot2::aes(
        x = x_factor,
        y = safe_mse_log10(mean_mse),
        color = Method,
        shape = Method,
        group = Method
      ),
      inherit.aes = FALSE,
      size = 1.8,
      stroke = 0.5,
      na.rm = TRUE
    ) +
    ggplot2::scale_color_manual(
      values = method_colors[plot_methods],
      breaks = plot_methods,
      labels = method_label_values(plot_methods),
      drop = FALSE
    ) +
    ggplot2::scale_shape_manual(
      values = method_shapes[plot_methods],
      breaks = plot_methods,
      labels = method_label_values(plot_methods),
      drop = FALSE
    ) +
    ggplot2::scale_linetype_manual(
      values = method_linetypes[plot_methods],
      breaks = plot_methods,
      labels = method_label_values(plot_methods),
      drop = FALSE
    ) +
    ggplot2::scale_x_discrete(
      labels = function(x) {
        format(
          as.numeric(as.character(x)),
          scientific = FALSE,
          trim = TRUE
        )
      },
      expand = ggplot2::expansion(add = 0.10)
    ) +
    ggplot2::labs(
      x = if (x_var == "n") "n" else expression(r[2]),
      y = expression(log[10] * "(MSE)"),
      title = sprintf("(%s) Case %d: %s", letters[case_number], case_number, distribution_label),
      color = "Method",
      linetype = NULL,
      shape = NULL
    ) +
    ggplot2::guides(
      shape = "none",
      linetype = "none",
      color = ggplot2::guide_legend(
        override.aes = list(
          shape = unname(method_shapes[plot_methods]),
          linetype = unname(method_linetypes[plot_methods]),
          linewidth = 0.65
        )
      )
    ) +
    ggplot2::theme_bw(base_size = 12, base_family = "Arial") +
    ggplot2::theme(
      panel.grid.major = ggplot2::element_line(
        color = "#C8C8C8",
        linewidth = 0.55,
        linetype = "dashed"
      ),
      panel.grid.minor = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(
        color = "#8C8C8C",
        linewidth = 0.9
      ),
      axis.title = ggplot2::element_text(
        size = 13,
        color = "black"
      ),
      axis.text = ggplot2::element_text(
        size = 11,
        color = "black"
      ),
      plot.title = ggplot2::element_text(
        hjust = 0.5,
        size = 12,
        color = "black",
        margin = ggplot2::margin(b = 4)
      ),
      plot.title.position = "panel",
      legend.position = "right",
      legend.title = ggplot2::element_text(face = "bold", size = 12),
      legend.text = ggplot2::element_text(size = 10),
      legend.key.width = grid::unit(1.5, "cm"),
      legend.box.spacing = grid::unit(0.15, "cm"),
      plot.margin = ggplot2::margin(7, 8, 5, 7)
    )
}

parse_plot_data_case <- function(data_case) {
  parts <- strsplit(data_case, "_")[[1]]
  q <- as.integer(sub("^q", "", parts[1]))
  distribution <- sub("^noise_", "", paste(parts[-1], collapse = "_"))
  list(q = q, distribution = distribution)
}

save_composite <- function(
  q_values,
  ncol,
  nrow,
  show_q,
  output_name,
  output_width,
  output_height,
  distribution_order = c("normal", "uniform"),
  data_dir = getOption("poisson.plot.data_dir", default_data_dir),
  output_dir = getOption("poisson.plot.output_dir", default_output_dir),
  x_var = "r2"
) {
  x_var <- match.arg(x_var, c("r2", "n"))
  data_dir <- normalizePath(data_dir, winslash = "/", mustWork = TRUE)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  output_dir <- normalizePath(output_dir, winslash = "/", mustWork = TRUE)

  selected_prefix <- NULL
  iter_files <- character(0)
  for (prefix_pair in prefix_candidates) {
    candidate_files <- list.files(
      data_dir,
      pattern = paste0("^", prefix_pair$iter, ".*\\.csv$"),
      full.names = TRUE
    )
    if (length(candidate_files) > 0) {
      selected_prefix <- prefix_pair
      iter_files <- candidate_files
      break
    }
  }

  if (length(iter_files) == 0) {
    stop("No iter_summary CSV files found in: ", data_dir)
  }

  data_cases <- vapply(
    iter_files,
    make_data_case_from_file,
    character(1),
    prefix = selected_prefix$iter
  )
  case_info <- do.call(
    rbind,
    lapply(data_cases, function(data_case) {
      info <- parse_plot_data_case(data_case)
      data.frame(
        data_case = data_case,
        q = info$q,
        distribution = info$distribution,
        stringsAsFactors = FALSE
      )
    })
  )

  keep <- case_info$q %in% q_values &
    case_info$distribution %in% distribution_order
  iter_files <- iter_files[keep]
  case_info <- case_info[keep, , drop = FALSE]

  case_order <- order(
    match(case_info$q, q_values),
    match(case_info$distribution, distribution_order),
    case_info$distribution,
    na.last = TRUE
  )
  iter_files <- iter_files[case_order]
  case_info <- case_info[case_order, , drop = FALSE]

  if (length(iter_files) == 0) {
    stop("No selected Poisson result files found in: ", data_dir)
  }

  panel_plots <- lapply(seq_along(iter_files), function(i) {
    iter_file <- iter_files[i]
    data_case <- case_info$data_case[i]
    summary_file <- file.path(data_dir, paste0(selected_prefix$summary, data_case, ".csv"))

    iter_summary <- read.csv(
      iter_file,
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
    if (anyDuplicated(names(iter_summary))) {
      stop(basename(iter_file), " contains duplicate column names.")
    }
    if (file.exists(summary_file)) {
      summary_all <- read.csv(summary_file, stringsAsFactors = FALSE, check.names = FALSE)
      if (anyDuplicated(names(summary_all))) {
        stop(basename(summary_file), " contains duplicate column names.")
      }
    } else {
      summary_all <- summarize_from_iter(iter_summary)
    }

    plot_one_case(
      data_case = data_case,
      summary_all = summary_all,
      iter_summary = iter_summary,
      case_number = i,
      distribution_label = case_info$distribution[i],
      x_var = x_var
    )
  })

  composite_plot <- (
    patchwork::wrap_plots(
      panel_plots,
      ncol = ncol,
      nrow = nrow,
      byrow = TRUE,
      guides = "collect"
    )
  ) & ggplot2::theme(legend.position = "right")

  output_stem <- file.path(output_dir, output_name)
  png_file <- paste0(output_stem, ".png")
  pdf_file <- paste0(output_stem, ".pdf")

  ggplot2::ggsave(
    png_file,
    composite_plot,
    width = output_width,
    height = output_height,
    dpi = 600
  )
  save_plot_pdf(pdf_file, composite_plot, width = output_width, height = output_height)

  cat("Saved composite plots:\n")
  cat("-", basename(png_file), "\n")
  cat("-", basename(pdf_file), "\n")

  invisible(composite_plot)
}
