### Draw the BlogFeedback log10(MSPE) boxplot from saved iteration-level results.

rm(list = ls())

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
data_case <- "blogfeedback"
data_dir <- getOption("blogfeedback.plot.data_dir", resolve_plot_directory("data"))
output_dir <- getOption("blogfeedback.plot.output_dir", resolve_plot_directory("figure"))
data_dir <- normalizePath(data_dir, winslash = "/", mustWork = TRUE)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir <- normalizePath(output_dir, winslash = "/", mustWork = TRUE)

if (!requireNamespace("ggplot2", quietly = TRUE)) {
  stop("Package 'ggplot2' is required for plotting.")
}

safe_log10 <- function(x) {
  log10(pmax(x, .Machine$double.eps))
}

method_order <- c("UNIF", "IBOSS", "SAS_A", "SAS_L")
method_labels <- c(
  UNIF = "'UNIF'",
  "SAS_A" = "SAS[A]",
  "SAS_L" = "SAS[L]",
  IBOSS = "'IBOSS'"
)
method_colors <- c(
  UNIF = "#3C5488",
  "SAS_A" = "#E64B35",
  "SAS_L" = "#4DBBD5",
  IBOSS = "#D81AD9"
)
method_line_colors <- c(
  UNIF = "#303030",
  "SAS_A" = "#303030",
  "SAS_L" = "#303030",
  IBOSS = unname(method_colors["IBOSS"])
)
iter_summary_file <- file.path(
  data_dir,
  paste0("scad_compare_no_class_iter_summary_", data_case, ".csv")
)

if (!file.exists(iter_summary_file)) {
  stop(
    "Iteration-level CSV is missing; boxplot cannot be generated: ",
    iter_summary_file
  )
}

iter_df <- read.csv(
  iter_summary_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

if (anyDuplicated(names(iter_df))) {
  stop(basename(iter_summary_file), " contains duplicate column names.")
}

required_iter <- c("r2", "Method", "mspe")
missing_iter <- setdiff(required_iter, names(iter_df))
if (length(missing_iter) > 0L) {
  stop(
    basename(iter_summary_file),
    " is missing column(s): ",
    paste(missing_iter, collapse = ", ")
  )
}

missing_iter_methods <- setdiff(
  method_order,
  unique(as.character(iter_df$Method))
)
if (length(missing_iter_methods) > 0L) {
  stop(
    basename(iter_summary_file),
    " is missing canonical Method value(s): ",
    paste(missing_iter_methods, collapse = ", ")
  )
}

known_iter_methods <- c(method_order, "LEV")
unknown_iter_methods <- setdiff(
  unique(as.character(iter_df$Method)),
  known_iter_methods
)
if (length(unknown_iter_methods) > 0L) {
  stop(
    basename(iter_summary_file),
    " contains unsupported Method value(s): ",
    paste(unknown_iter_methods, collapse = ", ")
  )
}

iter_long <- iter_df[
  iter_df$Method %in% method_order &
    is.finite(iter_df$mspe) &
    iter_df$mspe > 0,
  c("r2", "Method", "mspe"),
  drop = FALSE
]
if (nrow(iter_long) == 0L) {
  stop("No finite, positive MSPE values are available for plotting.")
}
iter_long$Method <- factor(iter_long$Method, levels = method_order)
r2_levels <- sort(unique(iter_long$r2))
iter_long$r2_factor <- factor(iter_long$r2, levels = r2_levels)
iter_long$Value <- safe_log10(iter_long$mspe)

legend_labels <- parse(text = unname(method_labels[method_order]))
box_dodge <- ggplot2::position_dodge(width = 0.7)

# Traditional boxplots without outliers.
p_box <- ggplot2::ggplot(
  iter_long,
  ggplot2::aes(
    r2_factor,
    Value,
    color = Method,
    fill = Method,
    group = interaction(r2_factor, Method)
  )
) +
  ggplot2::stat_boxplot(
    geom = "errorbar",
    position = box_dodge,
    width = 0.35,
    linewidth = 0.55,
    na.rm = TRUE
  ) +
  ggplot2::geom_boxplot(
    position = box_dodge,
    width = 0.55,
    linewidth = 0.55,
    outliers = FALSE,
    na.rm = TRUE
  ) +
  ggplot2::scale_color_manual(
    values = method_line_colors[method_order],
    breaks = method_order,
    labels = legend_labels,
    drop = FALSE
  ) +
  ggplot2::scale_fill_manual(
    values = method_colors[method_order],
    breaks = method_order,
    labels = legend_labels,
    drop = FALSE
  ) +
  ggplot2::scale_x_discrete(
    expand = ggplot2::expansion(add = 0.60)
  ) +
  ggplot2::scale_y_continuous(
    expand = ggplot2::expansion(mult = c(0.05, 0.22))
  ) +
  ggplot2::labs(
    x = expression(r[2]),
    y = expression(log[10] * "(MSPE)"),
    color = "Method",
    fill = "Method"
  ) +
  ggplot2::guides(color = "none") +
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
      face = "plain",
      size = 13,
      color = "black"
    ),
    axis.text = ggplot2::element_text(
      face = "plain",
      size = 11,
      color = "black"
    ),
    legend.position = "right",
    legend.title = ggplot2::element_text(face = "bold", size = 12),
    legend.text = ggplot2::element_text(face = "plain", size = 10),
    plot.margin = ggplot2::margin(7, 8, 5, 7)
  )

output_stem <- file.path(output_dir, paste0("linear_compare_log_mspe_boxplot_", data_case))
png_file <- paste0(output_stem, ".png")
pdf_file <- paste0(output_stem, ".pdf")
ggplot2::ggsave(png_file, p_box, width = 11, height = 5, dpi = 300)
ggplot2::ggsave(pdf_file, p_box, width = 11, height = 5, device = grDevices::cairo_pdf)
cat("Saved MSPE boxplot:
")
cat("-", basename(png_file), "
")
cat("-", basename(pdf_file), "
")
