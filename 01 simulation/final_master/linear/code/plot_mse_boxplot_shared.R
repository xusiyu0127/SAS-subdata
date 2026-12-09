#!/usr/bin/env Rscript

# Shared plotting functions for the linear simulation MSE/MSPE figures.
# Source this file from a thin entry script, then call save_composite().

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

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

# Current method order and visual settings.
method_order <- c("UNIF", "LEV", "IBOSS", "SAS_A", "SAS_L")
method_labels <- c(
  UNIF = "UNIF",
  `SAS_A` = "SAS[A]",
  `SAS_L` = "SAS[L]",
  IBOSS = "IBOSS",
  LEV = "LEV"
)
method_label_values <- function(methods) {
  parse(text = unname(method_labels[methods]))
}
method_colors <- c(
  UNIF = "#0000FF",
  `SAS_A` = "#FF0000",
  `SAS_L` = "#000000",
  IBOSS = "#CC79A7",
  LEV = "#BDBDBD"
)
method_shapes <- c(
  UNIF = 16,
  `SAS_A` = 4,
  `SAS_L` = 17,
  IBOSS = 15,
  LEV = 18
)
method_linetypes <- c(
  UNIF = "dotted",
  `SAS_A` = "solid",
  `SAS_L` = "solid",
  IBOSS = "dotdash",
  LEV = "dotted"
)
method_metric_columns <- list(
  mse = c(
    UNIF = "mse_UNIF",
    LEV = "mse_LEV",
    IBOSS = "mse_IBOSS",
    `SAS_A` = "mse_SAS_A",
    `SAS_L` = "mse_SAS_L"
  ),
  mspe = c(
    UNIF = "mspe_UNIF",
    LEV = "mspe_LEV",
    IBOSS = "mspe_IBOSS",
    `SAS_A` = "mspe_SAS_A",
    `SAS_L` = "mspe_SAS_L"
  )
)

cap_width <- 0.18
drop_r2_values <- numeric(0)

make_mean_long <- function(summary_df, metric = c("mse", "mspe"), x_var = "r2",
                           methods = method_order) {
  metric <- match.arg(metric)
  method_columns <- method_metric_columns[[metric]]
  pieces <- lapply(methods, function(method) {
    column_name <- method_columns[[method]]

    data.frame(
      x_value = summary_df[[x_var]],
      Method = method,
      mean_metric = summary_df[[column_name]],
      stringsAsFactors = FALSE
    )
  })

  mean_long <- do.call(rbind, pieces)
  mean_long <- mean_long[
    is.finite(mean_long$mean_metric) & mean_long$mean_metric > 0,
    ,
    drop = FALSE
  ]
  mean_long$Value <- log10(mean_long$mean_metric)
  mean_long$Method <- factor(mean_long$Method, levels = method_order)
  if (x_var == "r2") {
    mean_long <- mean_long[!mean_long$x_value %in% drop_r2_values, , drop = FALSE]
  }
  mean_long
}

make_case_plot <- function(
  data_case,
  case_number,
  q_value,
  distribution_label,
  show_q,
  metric = c("mse", "mspe"),
  data_dir = getOption("linear.plot.data_dir", default_data_dir),
  x_var = "r2"
) {
  metric <- match.arg(metric)
  x_var <- match.arg(x_var, c("r2", "n"))
  if (q_value == 40 && metric == "mse" && x_var == "r2") {
    method_order <- setdiff(method_order, "IBOSS")
  }
  method_columns <- method_metric_columns[[metric]]
  iter_file <- file.path(
    data_dir,
    paste0("scad_compare_iter_summary_", data_case, ".csv")
  )
  summary_file <- file.path(
    data_dir,
    paste0("scad_compare_summary_", data_case, ".csv")
  )

  missing_files <- c(iter_file, summary_file)[
    !file.exists(c(iter_file, summary_file))
  ]
  if (length(missing_files) > 0L) {
    stop(
      "Missing result file(s) for ", data_case, ": ",
      paste(basename(missing_files), collapse = ", ")
    )
  }

  iter_df <- read.csv(
    iter_file,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  summary_df <- read.csv(summary_file, stringsAsFactors = FALSE, check.names = FALSE)

  if (anyDuplicated(names(iter_df))) {
    stop(basename(iter_file), " contains duplicate column names.")
  }
  if (anyDuplicated(names(summary_df))) {
    stop(basename(summary_file), " contains duplicate column names.")
  }

  required_iter <- c(x_var, "Method", metric)
  required_summary <- c(
    x_var,
    unname(method_columns[method_order])
  )
  missing_iter <- setdiff(required_iter, names(iter_df))
  missing_summary <- setdiff(required_summary, names(summary_df))

  if (length(missing_iter) > 0L) {
    stop(
      basename(iter_file),
      " is missing column(s): ",
      paste(missing_iter, collapse = ", ")
    )
  }
  if (length(missing_summary) > 0L) {
    stop(
      basename(summary_file),
      " is missing column(s): ",
      paste(missing_summary, collapse = ", ")
    )
  }

  missing_iter_methods <- setdiff(
    method_order,
    unique(as.character(iter_df$Method))
  )
  if (length(missing_iter_methods) > 0L) {
    stop(
      basename(iter_file),
      " is missing canonical Method value(s): ",
      paste(missing_iter_methods, collapse = ", ")
    )
  }

  known_iter_methods <- c(method_order, "IBOSS")
  unknown_iter_methods <- setdiff(
    unique(as.character(iter_df$Method)),
    known_iter_methods
  )
  if (length(unknown_iter_methods) > 0L) {
    stop(
      basename(iter_file),
      " contains unsupported Method value(s): ",
      paste(unknown_iter_methods, collapse = ", ")
    )
  }

  metric_values <- iter_df[[metric]]
  keep <- iter_df$Method %in% method_order &
    is.finite(metric_values) & metric_values > 0
  box_df <- data.frame(
    x_value = iter_df[[x_var]][keep],
    Method = iter_df$Method[keep],
    metric_value = metric_values[keep],
    stringsAsFactors = FALSE
  )
  box_df$Value <- log10(box_df$metric_value)
  box_df$Method <- factor(
    box_df$Method,
    levels = method_order
  )
  if (x_var == "r2") {
    box_df <- box_df[!box_df$x_value %in% drop_r2_values, , drop = FALSE]
  }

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
  interval_df$Method <- factor(interval_df$Method, levels = method_order)

  mean_df <- make_mean_long(summary_df, metric = metric, x_var = x_var, methods = method_order)
  x_levels <- sort(unique(c(box_df$x_value, mean_df$x_value)))
  interval_df$x_factor <- factor(interval_df$x_value, levels = x_levels)
  mean_df$x_factor <- factor(mean_df$x_value, levels = x_levels)

  case_caption <- if (show_q) {
    sprintf(
      "(%s) Case %d: q = %d (%s)",
      letters[case_number],
      case_number,
      q_value,
      distribution_label
    )
  } else {
    sprintf("(%s) Case %d: %s", letters[case_number], case_number, distribution_label)
  }

  title_margin <- margin(b = 4)
  if (identical(distribution_label, "t5")) {
    # Change only the display label; retain "t5" as the CSV identifier.
    plain_caption <- case_caption
    case_caption <- if (show_q) {
      prefix <- sprintf("(%s) Case %d: q = %d (", letters[case_number], case_number, q_value)
      bquote(.(prefix) * italic(t)[5] * ")")
    } else {
      prefix <- sprintf("(%s) Case %d: ", letters[case_number], case_number)
      bquote(.(prefix) * italic(t)[5])
    }
    # Preserve the original title height so the panels do not move or shrink.
    title_gp <- grid::gpar(fontfamily = "Arial", fontsize = 12)
    title_margin[3] <- title_margin[3] +
      grid::grobHeight(grid::textGrob(plain_caption, gp = title_gp)) -
      grid::grobHeight(grid::textGrob(case_caption, gp = title_gp))
  }

  ggplot(
    interval_df,
    aes(
      x = x_factor,
      color = Method,
      linetype = Method,
      group = interaction(x_factor, Method)
    )
  ) +
    geom_errorbar(
      aes(ymin = lower, ymax = upper),
      width = cap_width,
      linewidth = 0.55,
      linetype = "solid",
      na.rm = TRUE
    ) +
    geom_line(
      data = mean_df,
      aes(
        x = x_factor,
        y = Value,
        color = Method,
        linetype = Method,
        group = Method
      ),
      inherit.aes = FALSE,
      linewidth = 0.65,
      na.rm = TRUE
    ) +
    geom_point(
      data = mean_df,
      aes(
        x = x_factor,
        y = Value,
        color = Method,
        shape = Method,
        group = Method
      ),
      inherit.aes = FALSE,
      size = 1.8,
      stroke = 0.5,
      na.rm = TRUE
    ) +
    scale_color_manual(
      values = method_colors[method_order],
      breaks = method_order,
      labels = method_label_values(method_order),
      drop = FALSE
    ) +
    scale_shape_manual(
      values = method_shapes[method_order],
      breaks = method_order,
      labels = method_label_values(method_order),
      drop = FALSE
    ) +
    scale_linetype_manual(
      values = method_linetypes[method_order],
      breaks = method_order,
      labels = method_label_values(method_order),
      drop = FALSE
    ) +
    scale_x_discrete(
      expand = expansion(add = 0.10)
    ) +
    labs(
      x = if (x_var == "n") "n" else expression(r[2]),
      y = if (metric == "mse") {
        expression(log[10] * "(MSE)")
      } else {
        expression(log[10] * "(MSPE)")
      },
      title = case_caption,
      color = "Method",
      linetype = NULL,
      shape = NULL
    ) +
    guides(
      shape = "none",
      linetype = "none",
      color = guide_legend(
        override.aes = list(
          shape = unname(method_shapes[method_order]),
          linetype = unname(method_linetypes[method_order]),
          linewidth = 0.65
        )
      )
    ) +
    theme_bw(base_size = 12, base_family = "Arial") +
    theme(
      panel.grid.major = element_line(
        color = "#C8C8C8",
        linewidth = 0.55,
        linetype = "dashed"
      ),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "#8C8C8C", linewidth = 0.9),
      axis.title = element_text(
        size = 13,
        color = "black"
      ),
      axis.text = element_text(
        size = 11,
        color = "black"
      ),
      plot.title = element_text(
        hjust = 0.5,
        size = 12,
        color = "black",
        margin = title_margin
      ),
      plot.title.position = "panel",
      legend.position = "right",
      legend.title = element_text(face = "bold", size = 12),
      legend.text = element_text(size = 10),
      legend.key.width = grid::unit(1.5, "cm"),
      legend.box.spacing = grid::unit(0.15, "cm"),
      plot.margin = margin(7, 8, 5, 7)
    )
}

make_figure_spec <- function(
  q_values,
  distribution_order = c("normal", "lognormal", "t5", "uniform")
) {
  data.frame(
    case_number = seq_len(length(q_values) * length(distribution_order)),
    q = rep(q_values, each = length(distribution_order)),
    distribution = rep(distribution_order, times = length(q_values)),
    stringsAsFactors = FALSE
  )
}

save_plot_pdf <- function(filename, plot, width, height) {
  tryCatch(
    ggsave(
      filename,
      plot = plot,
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
      ggsave(
        filename,
        plot = plot,
        width = width,
        height = height,
        device = grDevices::pdf
      )
    }
  )
}

save_composite <- function(
  q_values,
  ncol,
  nrow,
  show_q,
  output_name,
  output_width,
  output_height,
  metric = c("mse", "mspe"),
  distribution_order = c("normal", "lognormal", "t5", "uniform"),
  data_dir = getOption("linear.plot.data_dir", default_data_dir),
  output_dir = getOption("linear.plot.output_dir", default_output_dir),
  x_var = "r2"
) {
  metric <- match.arg(metric)
  x_var <- match.arg(x_var, c("r2", "n"))
  data_dir <- normalizePath(data_dir, winslash = "/", mustWork = TRUE)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  output_dir <- normalizePath(output_dir, winslash = "/", mustWork = TRUE)
  spec <- make_figure_spec(q_values, distribution_order)
  spec$data_case <- paste0(
    "q", spec$q, "_noise_", spec$distribution
  )

  panel_plots <- lapply(seq_len(nrow(spec)), function(i) {
    make_case_plot(
      data_case = spec$data_case[i],
      case_number = spec$case_number[i],
      q_value = spec$q[i],
      distribution_label = spec$distribution[i],
      show_q = show_q,
      metric = metric,
      data_dir = data_dir,
      x_var = x_var
    )
  })

  composite <- (
    wrap_plots(
      panel_plots,
      ncol = ncol,
      nrow = nrow,
      byrow = TRUE,
      guides = "collect"
    )
  ) & theme(legend.position = "right")

  output_stem <- file.path(output_dir, output_name)
  save_plot_pdf(
    paste0(output_stem, ".pdf"),
    composite,
    output_width,
    output_height
  )
  ggsave(
    paste0(output_stem, ".png"),
    plot = composite,
    width = output_width,
    height = output_height,
    dpi = 600
  )

  message("Saved: ", basename(output_stem), ".pdf/.png")
  invisible(composite)
}
