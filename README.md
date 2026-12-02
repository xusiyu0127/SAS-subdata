# Optimal Subdata Selection for Massive High-Dimensional Data

This repository contains the R and C++ implementation accompanying the manuscript by **Siyu Xu, Jiaqing Zhu, and Fasheng Sun**, prepared for submission to *Statistics and Computing*.

## Introduction

- `01 simulation/final_master/linear/`: linear regression simulations. Run `code/linear_compare.R`; `code/plot_mse_boxplot_shared.R` provides plotting functions.
- `01 simulation/final_master/poisson/`: Poisson regression simulations for **normal and uniform** inactive covariates. Run `code/poisson_compare.R`; `code/poisson_compare_plot_results_only.R` plots saved results.
- `02 real_data/`: BlogFeedback analysis. Run `code/linear_blogfeedback_compare.R`; `code/linear_blogfeedback_plot_results_only.R` plots saved results.

Each experiment directory contains `code/` (programs), `data/` (inputs and saved results), and `figure/` (PDF/PNG outputs). Keep this structure unchanged. The code implements SCAD-based SAS_A and SAS_L and compares them with UNIF, LEV, and IBOSS.

## Reproducibility

### Requirements

Tested with R 4.5.1 on Windows, Rcpp 1.1.0, RcppEigen 0.3.4.0.2, mvtnorm 1.3-3, ggplot2 3.5.2, and patchwork 1.3.2. Install the dependencies in R:

```r
install.packages(c("Rcpp", "RcppEigen", "mvtnorm", "ggplot2", "patchwork"))
```

Full experiments compile C++ code and require an R-compatible compiler (Rtools45 for R 4.5.x on Windows). Plotting saved results requires no compilation. PDF plots use Cairo and Arial. Set the working directory to the folder containing this README.

### Run the experiments

Edit the settings in the corresponding main script, then run it in a fresh R session:

```sh
Rscript --vanilla "01 simulation/final_master/linear/code/linear_compare.R"
Rscript --vanilla "01 simulation/final_master/poisson/code/poisson_compare.R"
Rscript --vanilla "02 real_data/code/linear_blogfeedback_compare.R"
```

- **Linear:** `itr.max = 300`, `p = 500`; use `q_values = 40L` for the main text and `20L` for the appendix, or `c(20L, 40L)` for both. All four inactive-covariate distributions are included.
- **Poisson:** `itr.max = 300`, `p = 80`, `q_values = c(5)`; only normal and uniform cases are included.
- **Both simulations:** `label = 0L` varies r2 over 400, 600, 800, 1000, 2000 with n = 10000 and r1 = 1000. `label = 1L` varies n over 5000, 10000, 100000, 500000 with r1 = r2 = 2000. Run both labels to cover both designs. Current defaults are label 1, q = 40 for linear and label 0, q = 5 for Poisson. In the code, q corresponds to s in the manuscript.
- **BlogFeedback:** `itr.max = 100`, r1 = 1000, and r2 = 600, 800, 1000, 1500, 2000, 5000. The supplied `blogData_train.csv` and 60 `blogData_test*.csv` files provide 52,397 training and 7,624 test observations. The original split is retained; 276 predictors remain after removing constant columns. Dataset: [Buza (2014), BlogFeedback, UCI](https://doi.org/10.24432/C58S3F), licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

Main scripts save results to `data/` and plots to `figure/`; label 1 uses their `fixed_r2_vary_n/` subfolders. Reruns overwrite matching outputs, so use a separate copy to retain the supplied results. Adjust `num_cores` to available memory; defaults are 50 (linear) and 20 (Poisson/BlogFeedback).

The supplied simulation results contain these repetition counts per setting and method:

| Study and results directory | normal | lognormal | t5 | uniform |
| --- | ---: | ---: | ---: | ---: |
| Linear, `data/`, q = 20 and 40 | 300 | 300 | 300 | 300 |
| Linear, `data/fixed_r2_vary_n/`, q = 20 and 40 | 300 | 300 | 300 | 300 |
| Poisson, `data/`, q = 5 | 300 | - | - | 300 |
| Poisson, `data/fixed_r2_vary_n/`, q = 5 | 300 | - | - | 300 |

`-` denotes a case outside this study. BlogFeedback results contain 100 repetitions. `NA` denotes unavailable results, not zero error; successful fits can be fewer than attempted repetitions. Keep the existing CSV filenames, including the `poisson_compare_r_` prefix.

### Reproduce the figures from saved results

The following R code generates the nine manuscript figures as PDF/PNG pairs under `reproduced_figures/`, without refitting models. Linear Figures 1–2 use q = 40; appendix Figures 6–9 use q = 20. Poisson Figures 3–4 use q = 5; Figure 5 is BlogFeedback. Simulation plots show log10 mean errors with interquartile intervals. The real-data boxplot shows log10 MSPE distributions; outliers are omitted from the display but retained in numerical summaries.

```r
root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
linear <- file.path(root, "01 simulation", "final_master", "linear")
lin <- new.env(parent = globalenv())
source(file.path(linear, "code", "plot_mse_boxplot_shared.R"), local = lin)
spec <- data.frame(figure = c(1, 2, 6, 7, 8, 9),
                   q = c(40, 40, 20, 20, 20, 20),
                   label = c(0, 1, 0, 0, 1, 1),
                   metric = c("mse", "mse", "mse", "mspe", "mse", "mspe"))
for (i in seq_len(nrow(spec))) {
  s <- spec[i, ]
  lin$save_composite(
    q_values = s$q, ncol = 4, nrow = 1, show_q = FALSE,
    output_name = sprintf("Fig%d", s$figure),
    output_width = 16, output_height = 4.8, metric = s$metric,
    data_dir = file.path(linear, "data", if (s$label == 1) "fixed_r2_vary_n" else ""),
    output_dir = file.path(root, "reproduced_figures"),
    x_var = if (s$label == 1) "n" else "r2")
}
local({
  old <- options("poisson.plot.label", "poisson.plot.q_values", "poisson.plot.distributions",
                 "poisson.plot.output_dir", "blogfeedback.plot.output_dir")
  on.exit(options(old))
  for (label in 0:1) {
    options(poisson.plot.label = label,
            poisson.plot.q_values = 5L,
            poisson.plot.distributions = c("normal", "uniform"),
            poisson.plot.output_dir = file.path(root, "reproduced_figures",
                                                paste0("figure-0", label + 3)))
    source(file.path(root, "01 simulation", "final_master", "poisson", "code",
                     "poisson_compare_plot_results_only.R"), local = new.env())
    for (ext in c("pdf", "png")) {
      source_file <- file.path(getOption("poisson.plot.output_dir"),
                               paste0("poisson_compare_r_log_mse_boxplot_1x2_formatted.", ext))
      target_file <- file.path(root, "reproduced_figures", paste0("Fig", label + 3, ".", ext))
      stopifnot(file.copy(source_file, target_file, overwrite = TRUE))
    }
  }
  options(blogfeedback.plot.output_dir = file.path(root, "reproduced_figures", "figure-05"))
  source(file.path(root, "02 real_data", "code", "linear_blogfeedback_plot_results_only.R"),
         local = new.env())
  for (ext in c("pdf", "png")) {
    source_file <- file.path(getOption("blogfeedback.plot.output_dir"),
                             paste0("linear_compare_log_mspe_boxplot_blogfeedback.", ext))
    target_file <- file.path(root, "reproduced_figures", paste0("Fig5.", ext))
    stopifnot(file.copy(source_file, target_file, overwrite = TRUE))
  }
})
```

The final figure pairs are named `Fig1` through `Fig9` directly under `reproduced_figures/`. Multi-panel figures retain the manuscript case descriptions and include lowercase panel labels `(a)` through `(d)` (or `(a)` and `(b)` for Poisson). The single-panel BlogFeedback figure has no panel label.

The appendix MSE table uses the four linear q = 40 summary CSVs in `data/`, selecting r2 = 1000 and 2000. The computing-time table uses `sampling_time_*` columns from the normal-case summary CSVs: linear q = 40 under both designs and Poisson q = 5 under varying n, each based on 300 repetitions. Table formatting is not generated automatically. Validation covers saved-results plotting, not a complete rerun of all experiments.

## Citation

Please cite the associated manuscript when using this code:

> Xu, S., Zhu, J., and Sun, F. *Optimal Subdata Selection for Massive High-Dimensional Data*. Manuscript prepared for submission to Statistics and Computing.

Contact: Siyu Xu (<xusiyu@nenu.edu.cn>) or corresponding author Fasheng Sun (<sunfs359@nenu.edu.cn>). A public repository URL and code license have not yet been assigned.
