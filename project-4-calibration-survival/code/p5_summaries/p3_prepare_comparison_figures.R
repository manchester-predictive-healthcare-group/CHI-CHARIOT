### Prepare direct-comparison figures from the saved summaries of Simulations 1 and 2.

### Compare selected settings side by side to show the effect of changing one input
### setting at a time, and compare development and validation correlations in Simulation 2.

### Show calibration curves and, for small samples, their pointwise SDs.
### Save the figures and their metadata for the supplementary report; no separate tables.

### Set working directory and clear workspace
rm(list = ls())
project_dir <- "PATH/TO/ROOT"
setwd(project_dir)
options(scipen = 999)

### Packages
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(ragg)
})

### Figure settings
args <- commandArgs(trailingOnly = TRUE)
dpi <- if (length(args)) as.numeric(args[1]) else 96
stopifnot(is.finite(dpi), dpi > 0)
figure_dir <- "figures/comparisons"
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
prepared_file <- "data/results_comparison_figures_prepared.rds"

### The four preparation scripts must have been run first
summary_files <- c(
  s1_small = "data/results_main_small_summaries.rds",
  s1_large = "data/results_main_large_summaries.rds",
  s2_small = "data/results_extended_small_summaries.rds",
  s2_large = "data/results_extended_large_summaries.rds"
)
stopifnot(all(file.exists(summary_files)))

### Define the method colours, line types and legend order for each simulation.
method_colours_s1 <- c("PH" = "#0072B2", "PV-group-risk" = "#D55E00",
                       "PV-IPCW" = "#009E73", "IPCW-x1" = "#E69F00",
                       "IPCW-flex" = "#CC79A7", "True" = "grey55")
method_order_s1 <- c("True", "PH", "PV-group-risk", "PV-IPCW", "IPCW-x1", "IPCW-flex")
method_linetypes_s1 <- c("True" = "solid", "PH" = "dashed", "PV-group-risk" = "longdash",
                         "PV-IPCW" = "dotdash", "IPCW-x1" = "dotted", "IPCW-flex" = "twodash")
method_colours_s2 <- method_colours_s1[c("PH", "PV-group-risk", "PV-IPCW", "IPCW-flex", "True")]
method_order_s2 <- c("True", "PH", "PV-group-risk", "PV-IPCW", "IPCW-flex")
method_linetypes_s2 <- method_linetypes_s1[method_order_s2]
model_names_s1 <- c("Model-SL", "Model-ML", "Model-flex")
model_names_s2 <- c("Omit strong", "Omit medium", "Omit weak", "All predictors")

### Normalise each source before combining summaries with different saved schemas
read_summary <- function(file, source){
  ### Load the saved summary.
  x <- readRDS(file)
  ### Identify the required summary components.
  required <- c("curve_summary", "true_curves", "histograms", "metric_summary", "selected")
  ### Stop if any required component is absent.
  if (!all(required %in% names(x))) stop("Missing summary components in ", file, call. = FALSE)
  ### Process each component separately.
  for (name in required){
    ### Extract the current component.
    d <- x[[name]]
    ### Check that it is a data frame with scenario identifiers.
    if (!is.data.frame(d) || !"scenario_id" %in% names(d)) stop("Invalid ", name, " in ", file, call. = FALSE)
    ### Rename the sample-size column when necessary.
    if ("m.valid" %in% names(d)) d$m_valid <- d$m.valid
    ### Ensure each calibration-curve summary has median and SD columns.
    if (name == "curve_summary"){
      ### Use the saved curve values when there is only one large-sample estimate.
      if (!"median" %in% names(d)){
        ### Stop if the curve estimates are missing.
        if (!"pred.obs" %in% names(d)) stop("No calibration values in ", file, call. = FALSE)
        ### Treat the single large-sample curve as the value to plot.
        d$median <- d$pred.obs
      }
      ### Calculate SD from variance if an SD column is absent.
      if (!"sd" %in% names(d)){
        d$sd <- if ("variance" %in% names(d)) sqrt(d$variance) else NA_real_
      }
    }
    ### Record which simulation summary the data came from.
    d$source <- source
    ### Give each scenario a unique key across the four summaries.
    d$scenario_key <- paste(source, d$scenario_id, sep = "_")
    ### Store the standardised component.
    x[[name]] <- d
  }
  ### Return
  x
}

### Read the small- and large-sample summaries for Simulation 1.
s1_small <- read_summary(summary_files["s1_small"], "s1_small")
s1_large <- read_summary(summary_files["s1_large"], "s1_large")
### Read the small- and large-sample summaries for Simulation 2.
s2_small <- read_summary(summary_files["s2_small"], "s2_small")
s2_large <- read_summary(summary_files["s2_large"], "s2_large")

### Standardise sample-size names before combining small- and large-sample summaries
standardise_n <- function(x){
  if ("m.valid" %in% names(x)) x$m_valid <- x$m.valid
  x
}

### Combine a component across the two sample-size settings.
combine_component <- function(a, b, component){
  bind_rows(standardise_n(a[[component]]), standardise_n(b[[component]]))
}

### Combine Simulation 1 curves, references, metrics and histograms.
s1_curves <- combine_component(s1_small, s1_large, "curve_summary")
s1_true <- combine_component(s1_small, s1_large, "true_curves")
s1_metrics <- combine_component(s1_small, s1_large, "metric_summary")
s1_histograms <- combine_component(s1_small, s1_large, "histograms")
### Combine Simulation 2 curves, references, metrics and histograms.
s2_curves <- combine_component(s2_small, s2_large, "curve_summary")
s2_true <- combine_component(s2_small, s2_large, "true_curves")
s2_metrics <- combine_component(s2_small, s2_large, "metric_summary")
s2_histograms <- combine_component(s2_small, s2_large, "histograms")

### Add labels used in comparison panels
s1_curves$model_name <- factor(model_names_s1[s1_curves$model], levels = model_names_s1)
s1_true$model_name <- factor(model_names_s1[s1_true$model], levels = model_names_s1)
s1_metrics$model_name <- factor(model_names_s1[s1_metrics$model], levels = model_names_s1)
s1_histograms$model_name <- factor(model_names_s1[s1_histograms$model], levels = model_names_s1)
### Label fitted models in all Simulation 2 components.
s2_curves$model_name <- factor(model_names_s2[s2_curves$model], levels = model_names_s2)
s2_true$model_name <- factor(model_names_s2[s2_true$model], levels = model_names_s2)
s2_metrics$model_name <- factor(model_names_s2[s2_metrics$model], levels = model_names_s2)
s2_histograms$model_name <- factor(model_names_s2[s2_histograms$model], levels = model_names_s2)
### Combine histograms from both simulations for panel lookup.
all_histograms <- dplyr::bind_rows(s1_histograms, s2_histograms)

### Create comparison figures showing calibration curves or pointwise SDs.
plot_comparison <- function(curves, true_curves, metrics, row_levels, row_title,
                            plot_type = c("median", "sd"), methods, colours, linetypes,
                            x_limit = 1, y_limit = NULL, annotate_metrics = TRUE){
                                            
  # Define settings
  plot_type <- match.arg(plot_type)
  legend_methods <- if (plot_type == "median") methods else setdiff(methods, "True")
  simulation_1 <- "IPCW-x1" %in% methods
  base_text_size <- if (simulation_1) 10 else 12
  size_annotate <- if (simulation_1) 4 else 3.2
  legend_text_size <- if (simulation_1) 11 else 12
  panel_width <- if (simulation_1) 4 else 3.5
  histogram_ratio <- 1 / 5

  ### Order comparison rows in the curves, reference and metrics.
  curves$row_label <- factor(curves$row_label, levels = row_levels)
  true_curves$row_label <- factor(true_curves$row_label, levels = row_levels)
  metrics$row_label <- factor(metrics$row_label, levels = row_levels)
  ### Stop if no calibration curves were selected.
  if (nrow(curves) == 0L){
    stop("No calibration curves were selected for comparison rows: ",
         paste(row_levels, collapse = ", "), call. = FALSE)
  }
  ### Keep the fitted-model levels that are present, in their original order.
  model_levels <- if (is.factor(curves$model_name)){
    intersect(levels(curves$model_name), unique(as.character(curves$model_name)))
  } else {
    unique(as.character(curves$model_name))
  }
  
  ### Remove missing or empty model labels.
  model_levels <- model_levels[!is.na(model_levels) & nzchar(model_levels)]
  
  ### Stop if no valid fitted-model labels remain.
  if (length(model_levels) == 0L){
    stop("The selected comparison curves do not contain any valid model labels.", call. = FALSE)
  }
  
  ### Check that pointwise SD estimates are available when plotting SD curves.
  if (plot_type == "sd" && !any(is.finite(curves$sd))){
    stop("No replicate SD estimates are available for this comparison.", call. = FALSE)
  }
  
  ### Set the y-axis limit if not supplied.
  ### For calibration curves, use the x-axis limit.
  ### For SD curves, find the largest finite SD, add 5% headroom and round upwards to a readable limit.
  if (is.null(y_limit)) y_limit <- if (plot_type == "median") x_limit else max(pretty(c(0, max(curves$sd[is.finite(curves$sd)], .Machine$double.eps) * 1.05), n = 4))
  if (!is.finite(y_limit) || y_limit <= 0) stop("Invalid comparison y-axis limit.", call. = FALSE)
  ### Set the x-axis tick positions
  axis_breaks <- if (x_limit == 0.5) seq(0, 0.5, 0.1) else seq(0, 1, 0.25)
  ### Set the SD-axis tick positions.
  sd_breaks <- pretty(c(0, y_limit), n = 4)
  ### Check that the row labels match the requested comparison settings.
  if (anyNA(curves$row_label) || anyNA(true_curves$row_label) || anyNA(metrics$row_label)){
    stop("Comparison labels do not match the requested row levels.", call. = FALSE)
  }
  
  ### Initialise plot lists
  panel_plots <- vector("list", length(row_levels) * length(model_levels))
  histogram_plots <- vector("list", length(row_levels) * length(model_levels))

  ### Loop over comparison rows and fitted models.
  for (r in seq_along(row_levels)){
    for (c in seq_along(model_levels)){
      ### Select the current row and model.
      row_value <- row_levels[r]
      model_value <- model_levels[c]
      ### Extract the calibration curves, true curve and metrics for this panel.
      panel_curves <- dplyr::filter(curves, row_label == row_value, model_name == model_value)
      panel_true <- dplyr::filter(true_curves, row_label == row_value, model_name == model_value)
      panel_metrics <- dplyr::filter(metrics, row_label == row_value, model_name == model_value)
      ### Label SDs, large-sample curves and small-sample median curves separately.
      y_label <- if (plot_type == "sd") {
        "SD of estimated-observed risk"
      } else if (all(panel_curves$source %in% c("s1_large", "s2_large"))) {
        "Estimated observed risk"
      } else {
        "Median estimated-observed risk"
      }
      ### Stop if any required panel data is missing.
      if (nrow(panel_curves) == 0L || nrow(panel_true) == 0L || nrow(panel_metrics) == 0L){
        stop("Incomplete comparison panel: ", row_value, "; ", model_value, call. = FALSE)
      }
      ### Require finite SD estimates for an SD panel.
      if (plot_type == "sd" && !any(is.finite(panel_curves$sd))){
        stop("No replicate SD estimates for panel: ", row_value, "; ", model_value, call. = FALSE)
      }
      ### Create panel key
      panel_keys <- unique(panel_curves$scenario_key)
      ### Extract the histogram for the selected scenario.
      histogram_data <- dplyr::filter(all_histograms, scenario_key %in% panel_keys)
      if (length(panel_keys) != 1L || nrow(histogram_data) == 0L){
        stop("Expected one available histogram for row '", row_value, "' and model '", model_value, "'.", call. = FALSE)
      }

      ### Create plots
      if (plot_type == "median"){
        ### Draw the diagonal, true curve and estimated calibration curves.
	panel_plot <- ggplot2::ggplot() +
          ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey65") +
          ggplot2::geom_line(data = panel_true, ggplot2::aes(pred, pred.obs, colour = method, linetype = method), linewidth = 0.8) +
          ggplot2::geom_line(data = panel_curves, ggplot2::aes(pred, median, colour = method, linetype = method), linewidth = 1)

        if (annotate_metrics){
          ### Prepare ICBI and CB90 annotations, excluding the true reference curve.
          annotation_order <- setdiff(methods, "True")
          annotations <- dplyr::select(panel_metrics, method, metric, estimate) |>
            dplyr::filter(method %in% annotation_order, metric %in% c("ICBI", "CB90")) |>
            dplyr::mutate(position = match(method, annotation_order),
                          label = paste0(method, ": ", formatC(estimate, digits = 3, format = "f")))
          ### Calculate the vertical positions of the ICBI and CB90 annotations.
	  ici_text <- annotations |>
            dplyr::filter(metric == "ICBI") |>
            dplyr::mutate(y = x_limit * (0.925 - 0.045 * (position - 1)))
          cb90_text <- annotations |>
            dplyr::filter(metric == "CB90") |>
            dplyr::mutate(y = x_limit * (0.06 + 0.045 * (length(annotation_order) - position)))
          cb90_heading_y <- x_limit * (0.06 + 0.045 * length(annotation_order))
          ### Add the annotations
          panel_plot <- panel_plot +
            ggplot2::geom_text(data = ici_text, ggplot2::aes(x = 0.025 * x_limit, y = y, label = label, colour = method),
                               hjust = 0, size = size_annotate, show.legend = FALSE) +
            ggplot2::geom_text(data = cb90_text, ggplot2::aes(x = 0.975 * x_limit, y = y, label = label, colour = method),
                               hjust = 1, size = size_annotate, show.legend = FALSE) +
            ggplot2::annotate("text", x = 0.025 * x_limit, y = 0.97 * x_limit, label = if (all(panel_curves$source %in% c("s1_small", "s2_small"))) "Median ICBI" else "ICBI",
                              hjust = 0, size = size_annotate) +
            ggplot2::annotate("text", x = 0.975 * x_limit, y = cb90_heading_y, label = if (all(panel_curves$source %in% c("s1_small", "s2_small"))) "Median CB90" else "CB90",
                              hjust = 1, size = size_annotate)
        }
      } else {
      ### Draw the pointwise SD curve for each estimated method, SD plot has not annotations
        panel_plot <- ggplot2::ggplot() +
          ggplot2::geom_line(data = panel_curves, ggplot2::aes(pred, sd, colour = method, linetype = method), linewidth = 1)
      }

      ### Apply the method colours, line types and axis settings.
      panel_plot <- panel_plot +
        # Line types and colours
        ggplot2::scale_colour_manual(values = colours, limits = legend_methods, drop = FALSE) +
        ggplot2::scale_linetype_manual(values = linetypes, limits = legend_methods, drop = FALSE) +
        # Plotting range
        ggplot2::scale_x_continuous(limits = c(0, x_limit), breaks = axis_breaks, expand = c(0, 0)) +
        ggplot2::scale_y_continuous(limits = c(0, y_limit),
                                    breaks = if (plot_type == "median") axis_breaks else sd_breaks,
                                    expand = c(0, 0)) +
        ggplot2::coord_cartesian(xlim = c(0, x_limit), ylim = c(0, y_limit)) +
        # Axis Labels
        ggplot2::labs(
          x = if (r == length(row_levels)) paste0("Predicted risk\n(", model_value, ")") else NULL,
          y = if (c == 1L) paste0(row_value, "\n", y_label) else NULL,
          colour = NULL, linetype = NULL
        ) +
        # Theme
        ggplot2::theme_bw(base_size = base_text_size) +
        ggplot2::theme(aspect.ratio = 1, panel.grid.minor = ggplot2::element_blank(),
                       legend.position = "bottom", plot.margin = ggplot2::margin(2, 5, 3, 5))
      ### Hide x and y -axis labels and ticks outside the bottom row or left column.
      if (r != length(row_levels)) panel_plot <- panel_plot + ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank())
      if (c != 1L) panel_plot <- panel_plot + ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank())
      ### Calculate the position of this panel in the figure.
      panel_index <- (r - 1L) * length(model_levels) + c
      ### Store the calibration or SD panel.
      panel_plots[[panel_index]] <- panel_plot
      ### Draw the corresponding predicted-risk histogram.
      histogram_plots[[panel_index]] <- ggplot2::ggplot(histogram_data) +
        ggplot2::geom_rect(
          ggplot2::aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = height),
          fill = "grey65", colour = "white", linewidth = 0.3
        ) +
        ggplot2::scale_x_continuous(limits = c(0, x_limit), breaks = axis_breaks, expand = c(0, 0)) +
        ggplot2::scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
        ggplot2::theme_bw(base_size = base_text_size) +
        ggplot2::theme(
          aspect.ratio = histogram_ratio,
          panel.border = ggplot2::element_blank(),
          axis.title = ggplot2::element_blank(),
          axis.text = ggplot2::element_blank(),
          axis.ticks = ggplot2::element_blank(),
          panel.grid = ggplot2::element_blank(),
          plot.margin = ggplot2::margin(3, 5, 0, 5)
        )
    }
  }

  ### Alternate complete histogram and calibration rows as in the main preparation scripts
  panel_index_matrix <- matrix(
    seq_len(length(row_levels) * length(model_levels)),
    nrow = length(row_levels),
    ncol = length(model_levels),
    byrow = TRUE
  )
  ### Allocate the ordered list of histograms and curve panels.
  plot_list <- vector("list", 2L * length(panel_plots))
  plot_position <- 1L
  ### Add the histogram panels followed by their corresponding curve panels.
  for (r in seq_len(nrow(panel_index_matrix))){
    row_panels <- panel_index_matrix[r, ]
    plot_list[plot_position:(plot_position + length(row_panels) - 1L)] <- histogram_plots[row_panels]
    plot_position <- plot_position + length(row_panels)
    plot_list[plot_position:(plot_position + length(row_panels) - 1L)] <- panel_plots[row_panels]
    plot_position <- plot_position + length(row_panels)
  }
  ### Check that every assembled panel is a plot.
  valid_plot <- vapply(plot_list, function(x) inherits(x, "ggplot") || inherits(x, "grob"), logical(1))
  if (!all(valid_plot)){
    stop("Comparison panel assembly produced a non-ggplot object at position(s): ",
         paste(which(!valid_plot), collapse = ", "), call. = FALSE)
  }
  
  ### Combine all panels into one figure and collect the legends.
  combined_plot <- patchwork::wrap_plots(
    plot_list,
    ncol = length(model_levels),
    nrow = 2L * length(row_levels),
    heights = rep(c(histogram_ratio, 1), length(row_levels)),
    guides = "collect"
  ) &
    ggplot2::theme(legend.position = "bottom", legend.text = ggplot2::element_text(size = legend_text_size))
  ### Record the figure dimensions for saving.
  attr(combined_plot, "comparison_width") <- panel_width * length(model_levels)
  attr(combined_plot, "comparison_height") <- panel_width * length(row_levels) * (1 + histogram_ratio) + 0.8
  ### Return the combined comparison figure.
  combined_plot
}

### Save a figure and record its presentation metadata
plots <- list()
save_plot <- function(plot, file_name, title, simulation, width, height){
  ### Build the output filename.
  file <- file.path(figure_dir, file_name)
  ### Read the dimensions stored with the plot.
  plot_width <- attr(plot, "comparison_width")
  plot_height <- attr(plot, "comparison_height")
  ### Use the supplied dimensions if the plot has none.
  if (is.null(plot_width)) plot_width <- width
  if (is.null(plot_height)) plot_height <- height
  ### Save the figure as a PNG.
  ggsave(file, plot, device = ragg::agg_png, width = plot_width, height = plot_height,
         units = "in", dpi = dpi, bg = "white", limitsize = FALSE)
  ### Record the figure path, title and simulation.
  plots[[length(plots) + 1]] <<- list(file = file, title = title, simulation = simulation)
  cat("Saved", file, "\n")
}

### Filter Simulation 1 to O-poly and C-poly
s1_filter <- function(data, n, section){
  data |>
    filter(DGM.y == 3, DGM.cens == 4, m_valid %in% .env$n, .data$section %in% .env$section)
}

### Simulation 1: sample-size comparison under reference settings
for (type in c("median", "sd")){
  ### Select the reference scenarios and label rows by sample size.
  curves <- s1_filter(s1_curves, c(250, 500, 1000), "Reference settings") |>
    mutate(row_label = paste0("N = ", format(m_valid, big.mark = ",", trim = TRUE)))
  true <- s1_filter(s1_true, c(250, 500, 1000), "Reference settings") |>
    mutate(row_label = paste0("N = ", format(m_valid, big.mark = ",", trim = TRUE)))
  metrics <- s1_filter(s1_metrics, c(250, 500, 1000), "Reference settings") |>
    mutate(row_label = paste0("N = ", format(m_valid, big.mark = ",", trim = TRUE)))
  ### Set the sample-size row order.
  rows <- c("N = 250", "N = 500", "N = 1,000")
  ### Build the comparison figure.
  p <- plot_comparison(curves, true, metrics, rows, "Sample size", type,
                       method_order_s1, method_colours_s1, method_linetypes_s1,
                       annotate_metrics = type == "median")
  ### Save the figure and its title.
  save_plot(p, paste0("s1_sample_size_", type, ".png"),
            paste("Simulation 1: sample-size comparison,", if (type == "median") "median calibration curves" else "SD of calibration curves"),
            "Simulation 1", 13, 11)
}

### Simulation 1: one-at-a-time sensitivity comparisons
sensitivities <- c(
  "Larger coefficients" = "Increased coefficient magnitude",
  "Evaluation at 0.5" = "Evaluation time = 0.5",
  "Without stopped Cox" = "No administrative censoring",
  "Weibull prediction" = "Parametric prediction model",
  "Censoring in development" = "Censoring in development dataset"
)

### Compare each alternative setting against the reference.
for (section_name in names(sensitivities)){
  sensitivity_label <- unname(sensitivities[section_name])
  file_stub <- gsub("[^a-z0-9]+", "_", tolower(sensitivity_label))

  ### Select the reference and alternative settings for the large-sample comparison.
  sections <- c("Reference settings", section_name)
  # Extract estimated calibration curves
  curves <- s1_filter(s1_curves, 1000000, sections) |>
    mutate(row_label = ifelse(section == "Reference settings", "Reference", sensitivity_label))
  # Extract true calibration curve
  true <- s1_filter(s1_true, 1000000, sections) |>
    mutate(row_label = ifelse(section == "Reference settings", "Reference", sensitivity_label))
  # Extract metrics
  metrics <- s1_filter(s1_metrics, 1000000, sections) |>
    mutate(row_label = ifelse(section == "Reference settings", "Reference", sensitivity_label))
  rows <- c("Reference", sensitivity_label)
  # Create plot
  p <- plot_comparison(curves, true, metrics, rows, "Setting", "median",
                       method_order_s1, method_colours_s1, method_linetypes_s1)
  # Save plot                    
  save_plot(p, paste0("s1_large_", file_stub, ".png"),
            paste0("Simulation 1: reference versus ", tolower(sensitivity_label), ", N = 1,000,000"),
            "Simulation 1", 13, 8)

  ### N = 500: reference/sensitivity medians followed by their SDs
  
  # Extract estimated calibration curves
  curves500 <- s1_filter(s1_curves, 500, sections)
  # Extract true calibration curve
  true500 <- s1_filter(s1_true, 500, sections)
  # Extract metrics
  metrics500 <- s1_filter(s1_metrics, 500, sections)
  # Label the reference and alternative settings for the median calibration plots.
  median_curves <- curves500 |> mutate(row_label = ifelse(section == "Reference settings", "Reference: median", paste0(sensitivity_label, ": median")))
  median_true <- true500 |> mutate(row_label = ifelse(section == "Reference settings", "Reference: median", paste0(sensitivity_label, ": median")))
  median_metrics <- metrics500 |> mutate(row_label = ifelse(section == "Reference settings", "Reference: median", paste0(sensitivity_label, ": median")))
  # Label the reference and alternative settings for the sd plots.
  sd_curves <- curves500 |> mutate(row_label = ifelse(section == "Reference settings", "Reference: SD", paste0(sensitivity_label, ": SD")))
  sd_true <- true500 |> mutate(row_label = ifelse(section == "Reference settings", "Reference: SD", paste0(sensitivity_label, ": SD")))
  sd_metrics <- metrics500 |> mutate(row_label = ifelse(section == "Reference settings", "Reference: SD", paste0(sensitivity_label, ": SD")))
  # Set row orders
  median_rows <- c("Reference: median", paste0(sensitivity_label, ": median"))
  sd_rows <- c("Reference: SD", paste0(sensitivity_label, ": SD"))
  # Create plots
  p_median <- plot_comparison(median_curves, median_true, median_metrics, median_rows, "Setting", "median",
                              method_order_s1, method_colours_s1, method_linetypes_s1)
  p_sd <- plot_comparison(sd_curves, sd_true, sd_metrics, sd_rows, "Setting", "sd",
                          method_order_s1, method_colours_s1, method_linetypes_s1,
                          y_limit = max(sd_curves$sd, na.rm = TRUE) * 1.05, annotate_metrics = FALSE)
  # Create combined figure
  p <- p_median / p_sd + plot_layout(guides = "collect") & theme(legend.position = "bottom")
  attr(p, "comparison_width") <- 12
  attr(p, "comparison_height") <- 20
  # Save
  save_plot(p, paste0("s1_n500_", file_stub, ".png"),
            paste0("Simulation 1: reference versus ", tolower(sensitivity_label), ", N = 500"),
            "Simulation 1", 13, 15)
}

### Simulation 2 comparison setting
### DGP form 4; outcome probability 0.25; latent censoring probability 0.50;
### censoring multiplier 0.5; development and validation correlations 0.1; N = 10,000.
s2_base_filter <- function(data, varying = character()){
  ### Equal correlation varies both underlying correation settings together
  if ("equal_rho" %in% varying) varying <- union(varying, c("rho_devel", "rho_valid"))
  settings <- list(dgp_form = 4, event_prop = 0.25, censoring_prop = 0.50,
                   cens_multiplier_value = 0.5, rho_devel = 0.1, rho_valid = 0.1)
  for (variable in setdiff(names(settings), varying)){
    data <- data[data[[variable]] %in% settings[[variable]], , drop = FALSE]
  }
  data
}

### Build a combined median/SD figure for a two-level Simulation 2 comparison
save_s2_two_level <- function(variable, values, labels, file_stub, title){
  ### Select the N = 10,000 scenarios at the requested levels.
  filter_variable <- rlang::sym(variable)
  curves <- s2_base_filter(s2_curves, varying = variable) |> filter(!!filter_variable %in% values, m_valid == 10000)
  true <- s2_base_filter(s2_true, varying = variable) |> filter(!!filter_variable %in% values, m_valid == 10000)
  metrics <- s2_base_filter(s2_metrics, varying = variable) |> filter(!!filter_variable %in% values, m_valid == 10000)
  ### Map setting values to display labels.
  label_map <- setNames(labels, as.character(values))
  ### Label the median rows for both settings.
  median_curves <- curves |> mutate(row_label = paste0(label_map[as.character(!!filter_variable)], ": median"))
  median_true <- true |> mutate(row_label = paste0(label_map[as.character(!!filter_variable)], ": median"))
  median_metrics <- metrics |> mutate(row_label = paste0(label_map[as.character(!!filter_variable)], ": median"))
  ### Label the SD rows for both settings.
  sd_curves <- curves |> mutate(row_label = paste0(label_map[as.character(!!filter_variable)], ": SD"))
  sd_true <- true |> mutate(row_label = paste0(label_map[as.character(!!filter_variable)], ": SD"))
  sd_metrics <- metrics |> mutate(row_label = paste0(label_map[as.character(!!filter_variable)], ": SD"))
  ### Define the row order for each plot type.
  median_rows <- paste0(labels, ": median")
  sd_rows <- paste0(labels, ": SD")
  ### Create plots
  p_median <- plot_comparison(median_curves, median_true, median_metrics, median_rows, "Setting", "median",
                              method_order_s2, method_colours_s2, method_linetypes_s2)
  p_sd <- plot_comparison(sd_curves, sd_true, sd_metrics, sd_rows, "Setting", "sd",
                          method_order_s2, method_colours_s2, method_linetypes_s2,
                          y_limit = max(sd_curves$sd, na.rm = TRUE) * 1.05, annotate_metrics = FALSE)
  ### Combine
  p <- p_median / p_sd + plot_layout(guides = "collect") & theme(legend.position = "bottom")
  attr(p, "comparison_width") <- 14
  attr(p, "comparison_height") <- 17.6
  ### Save plot
  save_plot(p, paste0("s2_", file_stub, ".png"), title, "Simulation 2", 14, 14.8)
}

### Simulation 2: impact of sample size
# Extract estimated calibration curves, true calibration curve, and metrics
curves <- s2_base_filter(s2_curves) |> filter(m_valid %in% c(5000, 10000, 1000000)) |>
  mutate(row_label = paste0("N = ", format(m_valid, big.mark = ",", trim = TRUE)))
true <- s2_base_filter(s2_true) |> filter(m_valid %in% c(5000, 10000, 1000000)) |>
  mutate(row_label = paste0("N = ", format(m_valid, big.mark = ",", trim = TRUE)))
metrics <- s2_base_filter(s2_metrics) |> filter(m_valid %in% c(5000, 10000, 1000000)) |>
  mutate(row_label = paste0("N = ", format(m_valid, big.mark = ",", trim = TRUE)))
# Define row order 
rows <- c("N = 5,000", "N = 10,000", "N = 1,000,000")
# Create plot
p <- plot_comparison(curves, true, metrics, rows, "Sample size", "median",
                     method_order_s2, method_colours_s2, method_linetypes_s2)
# Save plot
save_plot(p, "s2_sample_size_median.png", "Simulation 2: impact of sample size, median calibration curves", "Simulation 2", 15, 11)

# Extract data for sd plots (N =5000 and 10000 only)
curves_sd <- filter(curves, m_valid %in% c(5000, 10000))
true_sd <- filter(true, m_valid %in% c(5000, 10000))
metrics_sd <- filter(metrics, m_valid %in% c(5000, 10000))
# Create plot
p <- plot_comparison(curves_sd, true_sd, metrics_sd, rows[1:2], "Sample size", "sd",
                     method_order_s2, method_colours_s2, method_linetypes_s2,
                     y_limit = max(curves_sd$sd, na.rm = TRUE) * 1.05, annotate_metrics = FALSE)
# Save plot
save_plot(p, "s2_sample_size_sd.png", "Simulation 2: impact of sample size, SD of calibration curves", "Simulation 2", 15, 8)

### Simulation 2: one-at-a-time comparisons from the selected setting

### Outcome proportion comparison

### Unlike the other comparisons, the outcome-proportion comparison first
### selects scenarios without restricting event_prop to its reference value.
### This allows both outcome proportions to be compared using save_s2_two_level().

# Select scenarios varying the outcome proportion, holding other settings fixed.
outcome_curves <- s2_curves |> filter(dgp_form == 4, censoring_prop == 0.50, cens_multiplier_value == 0.5,
                                      rho_devel == 0.1, rho_valid == 0.1)
outcome_true <- s2_true |> filter(dgp_form == 4, censoring_prop == 0.50, cens_multiplier_value == 0.5,
                                  rho_devel == 0.1, rho_valid == 0.1)
outcome_metrics <- s2_metrics |> filter(dgp_form == 4, censoring_prop == 0.50, cens_multiplier_value == 0.5,
                                        rho_devel == 0.1, rho_valid == 0.1)

# Preserve the small-sample results for subsequent comparisons.
old_curves <- dplyr::filter(s2_curves, source == "s2_small"); old_true <- dplyr::filter(s2_true, source == "s2_small"); old_metrics <- dplyr::filter(s2_metrics, source == "s2_small")

# Temporarily use the outcome-proportion scenarios in the comparison function.
s2_curves <- outcome_curves; s2_true <- outcome_true; s2_metrics <- outcome_metrics

# Create the comparison plot
save_s2_two_level("event_prop", c(0.25, 0.05), c("Outcome probability = 0.25", "Outcome probability = 0.05"),
                  "outcome_probability", "Simulation 2: impact of outcome probability")

### Censoring probability comparison
# Extract plot data
s2_curves <- old_curves |> filter(dgp_form == 4, event_prop == 0.25, cens_multiplier_value == 0.5,
                                  rho_devel == 0.1, rho_valid == 0.1)
s2_true <- old_true |> filter(dgp_form == 4, event_prop == 0.25, cens_multiplier_value == 0.5,
                              rho_devel == 0.1, rho_valid == 0.1)
s2_metrics <- old_metrics |> filter(dgp_form == 4, event_prop == 0.25, cens_multiplier_value == 0.5,
                                    rho_devel == 0.1, rho_valid == 0.1)
# Create the comparison plot                                 
save_s2_two_level("censoring_prop", c(0.50, 0.10), c("Latent censoring probability = 0.50", "Latent censoring probability = 0.10"),
                  "censoring_probability", "Simulation 2: impact of latent censoring probability")

### Censoring multiplier comparison
# Extract plot data
s2_curves <- old_curves |> filter(dgp_form == 4, event_prop == 0.25, censoring_prop == 0.50,
                                  rho_devel == 0.1, rho_valid == 0.1)
s2_true <- old_true |> filter(dgp_form == 4, event_prop == 0.25, censoring_prop == 0.50,
                              rho_devel == 0.1, rho_valid == 0.1)
s2_metrics <- old_metrics |> filter(dgp_form == 4, event_prop == 0.25, censoring_prop == 0.50,
                                    rho_devel == 0.1, rho_valid == 0.1)
# Create the comparison plot
save_s2_two_level("cens_multiplier_value", c(0.5, 1), c("Censoring multiplier = 0.5", "Censoring multiplier = 1"),
                  "censoring_multiplier", "Simulation 2: impact of censoring multiplier")

### Equal predictor-correlation comparison
# Extract plot data
s2_curves <- old_curves |> filter(dgp_form == 4, event_prop == 0.25, censoring_prop == 0.50,
                                  cens_multiplier_value == 0.5, rho_devel == rho_valid) |> mutate(equal_rho = rho_devel)
s2_true <- old_true |> filter(dgp_form == 4, event_prop == 0.25, censoring_prop == 0.50,
                              cens_multiplier_value == 0.5, rho_devel == rho_valid) |> mutate(equal_rho = rho_devel)
s2_metrics <- old_metrics |> filter(dgp_form == 4, event_prop == 0.25, censoring_prop == 0.50,
                                    cens_multiplier_value == 0.5, rho_devel == rho_valid) |> mutate(equal_rho = rho_devel)
# Create the comparison plot
save_s2_two_level("equal_rho", c(0.1, 0.25), c("Correlation = 0.1 in both datasets", "Correlation = 0.25 in both datasets"),
                  "equal_predictor_correlation", "Simulation 2: impact of predictor correlation without distributional shift")

### Predictor-correlation shift: all four development-validation combinations
# Extract plot data
s2_curves <- old_curves |> filter(dgp_form == 4, event_prop == 0.25, censoring_prop == 0.50,
                                  cens_multiplier_value == 0.5, m_valid == 10000) |>
  mutate(row_label = paste0("Development ", rho_devel, "; validation ", rho_valid))
s2_true <- old_true |> filter(dgp_form == 4, event_prop == 0.25, censoring_prop == 0.50,
                              cens_multiplier_value == 0.5, m_valid == 10000) |>
  mutate(row_label = paste0("Development ", rho_devel, "; validation ", rho_valid))
s2_metrics <- old_metrics |> filter(dgp_form == 4, event_prop == 0.25, censoring_prop == 0.50,
                                    cens_multiplier_value == 0.5, m_valid == 10000) |>
  mutate(row_label = paste0("Development ", rho_devel, "; validation ", rho_valid))
### Set the order of the four correlation combinations.
rows <- c("Development 0.1; validation 0.1", "Development 0.1; validation 0.25",
          "Development 0.25; validation 0.1", "Development 0.25; validation 0.25")
### Create separate median calibration and pointwise SD comparisons.
for (type in c("median", "sd")){
  # Create plot
  p <- plot_comparison(s2_curves, s2_true, s2_metrics, rows, "Predictor correlation", type,
                       method_order_s2, method_colours_s2, method_linetypes_s2,
                       y_limit = if (type == "sd") max(s2_curves$sd, na.rm = TRUE) * 1.05 else NULL,
                       annotate_metrics = type == "median")
  # Save plot
  save_plot(p, paste0("s2_predictor_correlation_shift_", type, ".png"),
            paste("Simulation 2: predictor-correlation shift,", if (type == "median") "median calibration curves" else "SD of calibration curves"),
            "Simulation 2", 15, 14)
}

### Save metadata for the presentation file
report <- list(
  plots = plots,
  comparison_setting_s2 = list(dgp_form = "Nonlinear and interactions", outcome_probability = 0.25,
                               latent_censoring_probability = 0.50, censoring_multiplier = 0.5,
                               development_correlation = 0.1, validation_correlation = 0.1,
                               validation_sample_size = 10000),
  dpi = dpi
)
saveRDS(report, prepared_file)
cat("Saved", prepared_file, "\n")
