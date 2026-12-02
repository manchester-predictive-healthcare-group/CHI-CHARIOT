### 'Main' simulation is simulation 1 from the manuscript.
### This program will prepare all the plots and tables for the supplementary material, small sample simulation.

### Plot the pointwise median calibration curves against the true curves, and show
### pointwise SDs separately. Rows show outcome DGMs; columns show fitted models.
### Annotate the median curves with median ICBI and CB90, and save the median
### and SD of each metric across simulation replicates for separate tables.

### Set the directory containing the simulation and reference RDS files.
project_dir <- "PATH/TO/ROOT"

### Work relative to the project directory.
setwd(project_dir)

### Set output resolution, calibration-grid width and histogram-to-panel height ratio.
args <- commandArgs(trailingOnly = TRUE)
dpi <- if (length(args)) as.numeric(args[1]) else 96
figure_width <- 12
histogram_ratio <- 1 / 5
figure_height <- figure_width * (1 + histogram_ratio) + 0.8
stopifnot(is.finite(dpi), dpi > 0)
base_text_size <- 12
size_annotate <- 5
title_text_size <- 14

### Set the image directory and optionally reuse previously prepared numerical summaries.
### reuse_summaries allows recreation of plots, without having to read re-calculate all the data which populates the plots.
### If no summary file exists, the summaries are recalculated.
figure_dir <- "figures/main_small"
summary_file <- "data/results_main_small_summaries.rds"
reuse_summaries <- FALSE
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

### Map saved calibration method identifiers to their display names.
method_labels <- c("PH" = "PH", "PV" = "PV-group-risk", "PV-binder" = "PV-IPCW", "IPCW-flex" = "IPCW-flex", "IPCW-x1" = "IPCW-x1")

### Translate the metric-list names to the same labels.
metric_labels <- c("ph" = "PH", "pv" = "PV-group-risk", "pv.binder" = "PV-IPCW", "ipcw.flex" = "IPCW-flex", "ipcw.x1" = "IPCW-x1")

### Use consistent method colours across every figure.
method_colours <- c("PH" = "#0072B2", "PV-group-risk" = "#D55E00", "PV-IPCW" = "#009E73", "IPCW-flex" = "#CC79A7", "IPCW-x1" = "#E69F00", "True" = "grey55")

### Define the common nine-panel grid for each censoring mechanism.
base_grid <- tidyr::expand_grid(DGM.y = 1:3, DGM.cens = 1:4, model = 1:3)

### Hold development censoring absent and set the reference-setting parameters.
base_grid <- dplyr::mutate(base_grid, model.type = 1, splitdat = 2, t.cens = 2, t.eval = 1, coef.sizes = 1, un.c = 1)

### Assemble the six scenario sections, varying one setting at a time.
scenario_grid <- dplyr::bind_rows(
  dplyr::mutate(base_grid, section = "Reference settings", contrast = "Reference"),
  dplyr::mutate(base_grid, t.cens = 1, section = "Without stopped Cox", contrast = "Not stopped"),
  dplyr::mutate(base_grid, coef.sizes = 2, section = "Larger coefficients", contrast = "Larger coefficients"),
  dplyr::mutate(base_grid, splitdat = 1, section = "Censoring in development", contrast = "Censoring in development"),
  dplyr::mutate(base_grid, t.eval = 2, section = "Evaluation at 0.5", contrast = "t = 0.5"),
  dplyr::mutate(base_grid, model.type = 2, section = "Weibull prediction", contrast = "Weibull")
)

### Present every selected scenario at N = 250, 500 and 1,000 only.
selected <- tidyr::crossing(
  scenario_grid,
  m.valid = c(250, 500, 1000)
)

### Build the scenario suffix shared by the reference and histogram files.
selected$suffix <- with(selected, paste0("_b", coef.sizes, "_y", DGM.y, "_c", DGM.cens, "_model", model, "_modeltype", model.type, "_split", splitdat, "_tcens", t.cens, "_teval", t.eval, "_unc", un.c))

### Build the simulation filename, including validation size only for small samples.
selected$file <- with(selected, paste0("data/simulation_small_sample_b", coef.sizes, "_mval", m.valid, "_y", DGM.y, "_c", DGM.cens, "_model", model, "_modeltype", model.type, "_split", splitdat, "_tcens", t.cens, "_teval", t.eval, "_unc", un.c, ".rds"))

### Reuse numerical summaries when only changing figure appearance.
if (reuse_summaries && file.exists(summary_file)){
  
  summaries <- readRDS(summary_file)
  stopifnot(identical(as.character(summaries$selected$suffix), as.character(selected$suffix)),
            identical(summaries$selected$m.valid, selected$m.valid))
  curve_summary <- summaries$curve_summary
  true_curves <- summaries$true_curves
  histograms <- summaries$histograms
  metric_summary <- summaries$metric_summary
  selected <- summaries$selected
  
} else {
  
  ### Allocate compact curve summaries for the selected scenarios.
  curve_list <- vector("list", nrow(selected))
  
  ### Allocate the DGP-based reference plotting curves.
  true_list <- vector("list", nrow(selected))
  
  ### Allocate compact histogram bins rather than storing individual predictions.
  hist_list <- vector("list", nrow(selected))
  
  ### Allocate one lsit etry per scenario for the metric summaries
  metric_list <- vector("list", nrow(selected))
  
  ### Read and summarise each selected scenario.
  for (i in seq_len(nrow(selected))){
    
    ### Print progress while preparing the cached report.
    cat("Scenario", i, "of", nrow(selected), "\n")
    
    ### Read the saved simulation results.
    result <- readRDS(selected$file[i])
    
    ### Read the shared million-person reference curve and metrics.
    reference <- readRDS(paste0("data/simulation_true_calibration", selected$suffix[i], ".rds"))
    
    ### Read the corresponding large-sample survival predictions for the histogram.
    survival_risks <- readRDS(paste0("data/simulation_large_sample_surv_valid", selected$suffix[i], ".rds"))
    
    ### Select at most 50,000 predictions without changing the RNG state.
    hist_rows <- unique(round(seq(1, length(survival_risks), length.out = min(50000, length(survival_risks)))))
    
    ### Convert the saved survival predictions to event risks.
    risks <- 1 - survival_risks[hist_rows]
    
    ### Bin predicted risks over a fixed probability range.
    histogram <- graphics::hist(risks, breaks = seq(0, 1, length.out = 41), plot = FALSE)
    
    ### Retain bin boundaries and relative heights for the histogram strip.
    hist_list[[i]] <- data.frame(scenario_id = i, xmin = head(histogram$breaks, -1), xmax = tail(histogram$breaks, -1), height = histogram$counts / max(histogram$counts))
    
    ### Combine the saved calibration points across iterations.
    curves <- dplyr::bind_rows(result$plotdata)
    
    ### Apply manuscript method labels.
    curves$method <- unname(method_labels[curves$Calibration])
    
    ### Summarise repeated estimates at each fixed predicted-risk grid point.
    curve_list[[i]] <- dplyr::group_by(curves, method, pred) |>
      
      ### Retain finite-point counts, pointwise medians and pointwise variances.
      dplyr::summarise(n = sum(is.finite(pred.obs)), 
                       median = stats::median(pred.obs[is.finite(pred.obs)]), 
                       sd = stats::sd(pred.obs[is.finite(pred.obs)]), 
                       variance = stats::var(pred.obs[is.finite(pred.obs)]), 
                       .groups = "drop")
    
    ### Identify the scenario for later panel assembly.
    curve_list[[i]]$scenario_id <- i
    
    ### Retain the saved reference curve and label it True.
    true_list[[i]] <- dplyr::mutate(reference$plotdata, scenario_id = i, method = "True")
    
    ### Allocate Allocate one list entry per iteration for the metric estiamtes
    metric_rows <- vector("list", length(result$ICBI))
    
    ### Extract all three metrics from each saved iteration.
    for (j in seq_along(result$ICBI)){
      
      ### Align metric values using their saved method names.
      method_names <- names(result$ICBI[[j]])
      
      ### Collect the estimates.
      estimates <- data.frame(method = unname(metric_labels[method_names]), ICBI = as.numeric(result$ICBI[[j]]), E50 = as.numeric(result$E50[[j]][method_names]), CB90 = as.numeric(result$CB90[[j]][method_names]))
      
      ### Stack metrics.
      estimates <- tidyr::pivot_longer(estimates, c(ICBI, E50, CB90), names_to = "metric", values_to = "estimate")
      
      ### Store the metric estimates for this iteration
      metric_rows[[j]] <- estimates
    }
    
    ### Combine the iteration-level results for this scenario.
    metric_data <- dplyr::bind_rows(metric_rows)
    
    ### Count iterations and calculate the median and SD of finite estimates by method and metric
    metric_list[[i]] <- dplyr::group_by(metric_data, method, metric) |>
      
      ### Retain median estimates and sd
      dplyr::summarise(iterations = dplyr::n(),
                       finite_iterations = sum(is.finite(estimate)),
                       sd_estimate = stats::sd(estimate[is.finite(estimate)]),
                       estimate = median(estimate[is.finite(estimate)]),
                       .groups = "drop")
    
    ### Identify the source scenario.
    metric_list[[i]]$scenario_id <- i
  }
  
  ### Add a unique scenario key for joins.
  selected$scenario_id <- seq_len(nrow(selected))
  
  ### Combine curve summaries and attach scenario settings.
  curve_summary <- dplyr::left_join(dplyr::bind_rows(curve_list), selected, by = "scenario_id")
  
  ### Combine the reference curves and attach scenario settings.
  true_curves <- dplyr::left_join(dplyr::bind_rows(true_list), selected, by = "scenario_id")
  
  ### Combine histogram bins and attach scenario settings.
  histograms <- dplyr::left_join(dplyr::bind_rows(hist_list), selected, by = "scenario_id")
  
  ### Combine the metric summaries and attach scenario settings.
  metric_summary <- dplyr::left_join(dplyr::bind_rows(metric_list), selected, by = "scenario_id")
  
  ### Save numerical summaries before rendering any figures.
  saveRDS(list(curve_summary = curve_summary, true_curves = true_curves,
               histograms = histograms, metric_summary = metric_summary, selected = selected),
          summary_file)
}

### Define model and outcome labels, the legend order, and curve line types.
model_names <- c("Model-SL", "Model-ML", "Model-flex")
outcome_names <- c("O-SL", "O-ML", "O-poly")
method_order <- c("True", "PH", "PV-group-risk", "PV-IPCW", "IPCW-x1", "IPCW-flex")
method_linetypes <- c("True" = "solid", "PH" = "dashed", "PV-group-risk" = "longdash",
                      "PV-IPCW" = "dotdash", "IPCW-x1" = "dotted", "IPCW-flex" = "twodash")

### Allocate figure metadata for the presentation-only Rmd.
figure_groups <- dplyr::distinct(dplyr::select(selected, section, contrast, DGM.cens, m.valid))
plots <- list()
for (g in seq_len(nrow(figure_groups))){
  ### Order the nine panels by outcome row, then model column.
  panel_settings <- dplyr::filter(selected,
                                  section == figure_groups$section[g],
                                  contrast == figure_groups$contrast[g],
                                  DGM.cens == figure_groups$DGM.cens[g],
                                  m.valid == figure_groups$m.valid[g]) |>
    dplyr::arrange(DGM.y, model)
  stopifnot(nrow(panel_settings) == 9)
  
  ### Calculate the maximum pointwise variance and SD across the nine panels.
  figure_curves <- dplyr::filter(curve_summary, scenario_id %in% panel_settings$scenario_id)
  variance_max <- max(c(figure_curves$variance[is.finite(figure_curves$variance)], .Machine$double.eps))
  sd_max <- max(c(figure_curves$sd[is.finite(figure_curves$sd)], .Machine$double.eps))
  
  ### Save both pointwise summaries as separate nine-panel PNGs.
  for (plot_type in c("Median calibration curve", "SD of calibration curve")){
    
    panel_plots <- vector("list", 9)
    histogram_plots <- vector("list", 9)
    
    for (k in seq_len(nrow(panel_settings))){
      
      ### Select the current scenario and its plotting data.
      panel_id <- panel_settings$scenario_id[k]
      row_id <- panel_settings$DGM.y[k]
      col_id <- panel_settings$model[k]
      curve_data <- dplyr::filter(curve_summary, scenario_id == panel_id)
      true_data <- dplyr::filter(true_curves, scenario_id == panel_id)
      histogram_data <- dplyr::filter(histograms, scenario_id == panel_id)
      
      ### Prepare ICBI and CB90 annotations, excluding the true reference curve.
      panel_metrics <- dplyr::filter(metric_summary, scenario_id == panel_id)
      annotations <- dplyr::select(panel_metrics, method, metric, estimate)
      annotation_order <- setdiff(method_order, "True")
      
      annotations <- annotations |>
        dplyr::filter(method %in% annotation_order) |>
        dplyr::mutate(
          position = match(method, annotation_order),
          label = paste0(
            method,
            ": ",
            formatC(estimate, digits = 3, format = "f")
          )
        )
      
      ici_text <- annotations |>
        dplyr::filter(metric == "ICBI") |>
        dplyr::mutate(
          y = 0.91 - 0.045 * (position - 1)
        )
      
      e90_text <- annotations |>
        dplyr::filter(metric == "CB90") |>
        dplyr::mutate(
          y = 0.045 +
              0.045 * (length(annotation_order) - position)
        )
      
      ### Include true curve for median calibration curves, but not for SD plots.
      legend_methods <- if (plot_type == "Median calibration curve") method_order else setdiff(method_order, "True")
      ### Create plot
      if (plot_type == "Median calibration curve"){
        ### Draw the diagonal and true curve behind the median curves, and add median ICBI and CB90.
        panel_plot <- ggplot2::ggplot() +
          ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey65") +
          ggplot2::geom_line(data = true_data,
                             ggplot2::aes(pred, pred.obs, colour = method, linetype = method), linewidth = 0.8) +
          ggplot2::geom_line(data = curve_data,
                             ggplot2::aes(pred, median, colour = method, linetype = method), linewidth = 1) +
          ggplot2::geom_text(data = ici_text,
                             ggplot2::aes(x = 0.025, y = y, label = label, colour = method),
                             hjust = 0, size = size_annotate, show.legend = FALSE) +
          ggplot2::geom_text(data = e90_text,
                             ggplot2::aes(x = 0.975, y = y, label = label, colour = method),
                             hjust = 1, size = size_annotate, show.legend = FALSE) +
          ggplot2::annotate("text", x = 0.025, y = 0.97, label = "Median ICBI", hjust = 0, size = size_annotate) +
          ggplot2::annotate("text", x = 0.975, y = 0.285, label = "Median CB90", hjust = 1, size = size_annotate)
      } else {
        
        ### Plot pointwise sd only; there is no True SD curve or calibration-metric annotation.
        panel_plot <- ggplot2::ggplot() +
          ggplot2::geom_line(data = curve_data,
                             ggplot2::aes(pred, sd, colour = method, linetype = method), linewidth = 1)
      }
      
      ### Keep colours, line types, panel dimensions and outer labels consistent between both figures.
      panel_plot <- panel_plot +
        ggplot2::scale_colour_manual(values = method_colours, limits = legend_methods, drop = FALSE) +
        ggplot2::scale_linetype_manual(values = method_linetypes, limits = legend_methods, drop = FALSE) +
        ggplot2::scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), expand = c(0, 0)) +
        ggplot2::scale_y_continuous(breaks = if (plot_type == "Median calibration curve") seq(0, 1, 0.25) else pretty(c(0, sd_max), n = 4), expand = c(0, 0)) +
        ggplot2::coord_cartesian(ylim = c(0, if (plot_type == "Median calibration curve") 1 else sd_max)) +
        ggplot2::labs(x = if (row_id == 3) paste0("Predicted risk\n(", model_names[col_id], ")") else NULL,
                      y = if (col_id == 1) paste0("(", outcome_names[row_id], ")\n",
                                                  if (plot_type == "Median calibration curve") "Median estimated-observed risk" else "SD of estimated-observed risk") else NULL,
                      colour = NULL, linetype = NULL) +
        ggplot2::theme_bw(base_size = base_text_size) +
        ggplot2::theme(aspect.ratio = 1,
                       panel.grid.minor = ggplot2::element_blank(),
                       legend.position = "bottom",
                       plot.margin = ggplot2::margin(2, 5, 3, 5))
      
      ### Keep axis titles only on the outer left and bottom edges.
      if (row_id != 3){
        panel_plot <- panel_plot + ggplot2::theme(axis.text.x = ggplot2::element_blank(),
                                                  axis.ticks.x = ggplot2::element_blank())
      }
      if (col_id != 1){
        panel_plot <- panel_plot + ggplot2::theme(axis.text.y = ggplot2::element_blank(),
                                                  axis.ticks.y = ggplot2::element_blank())
      }
      
      ### Create histogram
      histogram_plot <- ggplot2::ggplot(histogram_data) +
        ggplot2::geom_rect(ggplot2::aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = height),
                           fill = "grey65", colour = "white", linewidth = 0.3) +
        ggplot2::scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
        ggplot2::scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
        ggplot2::labs(x = NULL, y = NULL) +
        ggplot2::theme_bw(base_size = base_text_size) +
        ggplot2::theme(aspect.ratio = histogram_ratio,
                       panel.border = ggplot2::element_blank(),
                       panel.grid = ggplot2::element_blank(),
                       axis.text = ggplot2::element_blank(),
                       axis.ticks = ggplot2::element_blank(),
                       plot.margin = ggplot2::margin(3, 5, 0, 5))
      
      panel_plots[[k]] <- panel_plot
      histogram_plots[[k]] <- histogram_plot
    }
    
    ### Alternate histogram rows and square calibration rows in one aligned patchwork.
    plot_list <- list()
    for (r in 1:3){
      row_panels <- ((r - 1) * 3 + 1):(r * 3)
      plot_list <- c(plot_list, histogram_plots[row_panels], panel_plots[row_panels])
    }
    combined_plot <- patchwork::wrap_plots(plot_list, ncol = 3, nrow = 6,
                                           heights = rep(c(histogram_ratio, 1), 3), guides = "collect") &
      ggplot2::theme(legend.position = "bottom",
                     legend.text = ggplot2::element_text(size = 11))
    
    ### Define censoring labels
    censoring_names <- c("C-I", "C-SL", "C-ML", "C-poly")
    
    ### Identify the small-sample size and pointwise summary in each title.
    caption <- paste(figure_groups$contrast[g], "|", censoring_names[figure_groups$DGM.cens[g]],
                     "| n =", figure_groups$m.valid[g], "|", plot_type)
    combined_plot <- combined_plot + patchwork::plot_annotation(title = caption,
      theme = ggplot2::theme(
        plot.title = ggplot2::element_text(
          size = title_text_size,
          face = "bold"
        )))
    
    ### Render a taller-than-wide PNG, allowing for histogram rows and the legend.
    image_file <- file.path(figure_dir, paste0(sprintf("%03d", g), "_",
                                               if (plot_type == "Median calibration curve") "median_calibration_ICI_E90" else "sd_calibration", ".png"))
    ggplot2::ggsave(filename = image_file, plot = combined_plot, device = ragg::agg_png,
                    width = figure_width, height = figure_height, units = "in",
                    dpi = dpi, bg = "white", limitsize = FALSE)
    plots[[length(plots) + 1]] <- list(section = figure_groups$section[g], 
                                       caption = caption,
                                       un.c = unique(panel_settings$un.c),
                                       file = image_file)
    cat("Saved", image_file, "\n")
  }
}

### Save PNG metadata and tables for the existing presentation-only Rmd.
report <- list(plots = plots, metrics = metric_summary, selected = selected,
               metric_plot = c("ICBI", "CB90"), dpi = dpi)
saveRDS(report, "data/results_main_small_prepared.rds")
cat("Saved data/results_main_small_prepared.rds\n")
