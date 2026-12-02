###
### Create manuscript Figures 1-8 from existing numerical summaries.
###

### Set working directory
project_dir <- "PATH/TO/ROOT"
setwd(project_dir)

### Packages
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(ragg)
})

### Output settings
dpi <- 120
figure_dir <- "figures"

### Read the numerical summaries used to draw the figures.
main_large <- readRDS("data/results_main_large_summaries.rds")
main_small <- readRDS("data/results_main_small_summaries.rds")
extended_large <- readRDS("data/results_extended_large_summaries.rds")
extended_small <- readRDS("data/results_extended_small_summaries.rds")

### Simulation 1: select the reference settings.
select_main <- function(summaries, censoring, sample_size) {
  summaries$selected |>
    filter(section == "Reference settings", contrast == "Reference",
           DGM.cens == .env$censoring, m.valid == .env$sample_size) |>
    arrange(DGM.y, model)
}

### Simulation 2: match actual metadata values rather than reusing old scenario codes.
select_extended <- function(summaries, event, multiplier, sample_size) {
  summaries$selected |>
    filter(near(event_prop, .env$event), near(censoring_prop, 0.50),
           near(cens_multiplier_value, .env$multiplier), near(rho_devel, 0.10), near(rho_valid, 0.10),
           m_valid == .env$sample_size) |>
    arrange(dgp_form, model)
}

### Figures 1 and 4: Simulation 1 large sample, C-R and C-poly.
selected_main_random <- select_main(main_large, 1, 1000000)
selected_main_poly <- select_main(main_large, 4, 1000000)

### Figures 2 and 3: compare censoring multipliers of 1 and 0.5, holding other settings fixed.
selected_extended_strong <- select_extended(extended_large, 0.25, 1, 1000000)
selected_extended_weaker <- select_extended(extended_large, 0.25, 0.5, 1000000)

### Figures 5 and 7 (use outcome-censoring dependence = 1 for bias, as was to showcase most biased scenario) 
### Use outcome-censoring dependence = 0.5 for sd, to not always showcase most extreme example
selected_extended_small_sd <- select_extended(extended_small, 0.25, 0.5, 10000) # fig 5
selected_extended_small_bias <- select_extended(extended_small, 0.25, 1, 10000) # fig 7
### Figures 6 and 8 share one Simulation 1 selection.
selected_main_small <- select_main(main_small, 4, 500)

### Keep the original line types, colours and method order.
method_colours <- c("PH" = "#0072B2", "PV-group-risk" = "#D55E00", "PV-IPCW" = "#009E73",
                    "IPCW-x1" = "#E69F00", "IPCW-flex" = "#CC79A7", "True" = "grey55")
method_linetypes <- c("True" = "solid", "PH" = "dashed", "PV-group-risk" = "longdash",
                      "PV-IPCW" = "dotdash", "IPCW-x1" = "dotted", "IPCW-flex" = "twodash")
method_order_main <- names(method_linetypes)
method_order_extended <- setdiff(method_order_main, "IPCW-x1")

### Define the exact figure order and saved curve column to plot.
figure_specs <- list(
  list(summaries = main_large, selected = selected_main_random, simulation = 1L, curve_column = "median"),
  list(summaries = extended_large, selected = selected_extended_strong, simulation = 2L, curve_column = "pred.obs"),
  list(summaries = extended_large, selected = selected_extended_weaker, simulation = 2L, curve_column = "pred.obs"),
  list(summaries = main_large, selected = selected_main_poly, simulation = 1L, curve_column = "median"),
  list(summaries = extended_small, selected = selected_extended_small_sd, simulation = 2L, curve_column = "sd"),
  list(summaries = main_small, selected = selected_main_small, simulation = 1L, curve_column = "sd"),
  list(summaries = extended_small, selected = selected_extended_small_bias, simulation = 2L, curve_column = "median"),
  list(summaries = main_small, selected = selected_main_small, simulation = 1L, curve_column = "median")
)

### Use the original plotting settings for both simulations.
render_figure <- function(summaries, selected, simulation, curve_column, figure_number) {
  main <- simulation == 1L
  sd_plot <- curve_column == "sd"
  small <- figure_number >= 5L
  panel_n <- if (main) 3L else 4L
  figure_width <- if (main) 12 else 15
  histogram_ratio <- 1 / 5
  figure_height <- figure_width * (1 + histogram_ratio) + 0.8
  size_annotate <- if (main) 5 else 5
  base_text_size <- if (main) 12 else 12
  legend_text_size <- if (main) 12 else 12
  method_order <- if (main) method_order_main else method_order_extended
  annotation_order <- setdiff(method_order, "True")
  legend_methods <- if (sd_plot) annotation_order else method_order
  model_names <- if (main) c("Model-SL", "Model-ML", "Model-flex") else
    c("Omit strong", "Omit medium", "Omit weak", "All predictors")
  outcome_names <- if (main) c("(O-SL)", "(O-ML)", "(O-poly)") else
    c("Linear DGM", "Nonlinear DGM", "Interactions in DGM", "Nonlinear and interactions in DGM")

  ### Requested calibration panels retain the 0-1 axes; SD scales remain figure-specific.
  axis_breaks <- seq(0, 1, 0.25)
  y_upper <- 1
  y_breaks <- axis_breaks
  figure_curves <- filter(summaries$curve_summary, scenario_id %in% selected$scenario_id,
                          method %in% annotation_order)
  if (sd_plot) {
    sd_max <- max(c(figure_curves$sd[is.finite(figure_curves$sd)], .Machine$double.eps))
    y_upper <- if (main) sd_max else max(pretty(c(0, sd_max * 1.05), n = 4))
    y_breaks <- pretty(c(0, y_upper), n = 4)
  }
  y_label <- if (main) {
    if (sd_plot) "SD of estimated observed risk" else if (small) "Median estimated observed risk" else "Estimated observed risk"
  } else {
    if (sd_plot) "SD of observed risk" else if (small) "Median observed risk" else "Observed risk"
  }
  panel_plots <- vector("list", nrow(selected))
  histogram_plots <- vector("list", nrow(selected))

  for (k in seq_len(nrow(selected))) {
    ### Select the matched scenario's curves and predicted-risk histogram.
    panel_id <- selected$scenario_id[k]
    row_id <- selected[[if (main) "DGM.y" else "dgp_form"]][k]
    col_id <- selected$model[k]
    curve_data <- filter(figure_curves, scenario_id == .env$panel_id)
    histogram_data <- filter(summaries$histograms, scenario_id == .env$panel_id)

    ### Draw the True curve beneath the estimated methods; SD plots have no True curve.
    panel_plot <- ggplot2::ggplot()
    if (!sd_plot) {
      true_data <- filter(summaries$true_curves, scenario_id == .env$panel_id)
      panel_plot <- panel_plot +
        ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey65") +
        ggplot2::geom_line(data = true_data,
                           ggplot2::aes(pred, pred.obs, colour = method, linetype = method), linewidth = 0.8)
    }
    panel_plot <- panel_plot +
      ggplot2::geom_line(data = curve_data,
                         ggplot2::aes(pred, .data[[curve_column]], colour = method, linetype = method), linewidth = 1)

    ### Use saved metrics for estimated methods only, as in the pasted plotting code.
    if (!sd_plot) {
      annotations <- summaries$metric_summary |>
        filter(scenario_id == .env$panel_id, method %in% annotation_order, metric %in% c("ICBI", "CB90")) |>
        mutate(position = match(method, annotation_order),
               label = paste0(method, ": ", formatC(estimate, digits = 3, format = "f")))
      # set vertical spacing between annotation rows
      annotation_step <- 0.05
      ici_text <- annotations |> filter(metric == "ICBI") |> mutate(y = 0.925 - annotation_step * (position - 1))
      cb90_text <- annotations |> filter(metric == "CB90") |>
        mutate(y = 0.06 + annotation_step * (length(annotation_order) - position))
      panel_plot <- panel_plot +
        ggplot2::geom_text(data = ici_text, ggplot2::aes(x = 0.025, y = y, label = label, colour = method),
                           hjust = 0, size = size_annotate, show.legend = FALSE) +
        ggplot2::geom_text(data = cb90_text, ggplot2::aes(x = 0.975, y = y, label = label, colour = method),
                           hjust = 1, size = size_annotate, show.legend = FALSE) +
        ggplot2::annotate("text", x = 0.025, y = 0.97, 
                          label = if (small) "Median ICBI" else "ICBI", hjust = 0, size = size_annotate) +
        ggplot2::annotate("text", x = 0.975, y = 0.06 + annotation_step * length(annotation_order),
                          label = if (small) "Median CB90" else "CB90", hjust = 1, size = size_annotate)
    }

    ### Retain the original panel scales, outer labels and margins.
    panel_plot <- panel_plot +
      ggplot2::scale_colour_manual(values = method_colours, limits = legend_methods, drop = FALSE) +
      ggplot2::scale_linetype_manual(values = method_linetypes, limits = legend_methods, drop = FALSE) +
      ggplot2::scale_x_continuous(limits = if (main || !small) c(0, 1) else NULL, breaks = axis_breaks, expand = c(0, 0)) +
      ggplot2::scale_y_continuous(limits = if (!main && !small) c(0, 1) else NULL, breaks = y_breaks, expand = c(0, 0)) +
      ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, y_upper)) +
      ggplot2::labs(x = if (row_id == panel_n) paste0("Predicted risk\n(", model_names[col_id], ")") else NULL,
                    y = if (col_id == 1L) paste0(outcome_names[row_id], "\n", y_label) else NULL,
                    colour = NULL, linetype = NULL) +
      ggplot2::theme_bw(base_size = base_text_size) +
      ggplot2::theme(aspect.ratio = 1, panel.grid.minor = ggplot2::element_blank(),
                     legend.position = "bottom", plot.margin = ggplot2::margin(2, 5, 3, 5))
    if (row_id != panel_n) {
      panel_plot <- panel_plot + ggplot2::theme(axis.text.x = ggplot2::element_blank(), 
                                                axis.ticks.x = ggplot2::element_blank())
    }
    if (col_id != 1L) {
      panel_plot <- panel_plot + ggplot2::theme(axis.text.y = ggplot2::element_blank(), 
                                                axis.ticks.y = ggplot2::element_blank())
    }

    ### Keep the grey histogram strip above each panel.
    histogram_plot <- ggplot2::ggplot(histogram_data) +
      ggplot2::geom_rect(ggplot2::aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = height),
                         fill = "grey65", colour = "white", linewidth = 0.3) +
      ggplot2::scale_x_continuous(limits = if (main) c(0, 1) else NULL, breaks = axis_breaks, expand = c(0, 0)) +
      ggplot2::scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
      ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
      ggplot2::labs(x = NULL, y = NULL) +
      ggplot2::theme_bw(base_size = base_text_size) +
      ggplot2::theme(aspect.ratio = histogram_ratio, panel.border = ggplot2::element_blank(),
                     panel.grid = ggplot2::element_blank(), axis.text = ggplot2::element_blank(),
                     axis.ticks = ggplot2::element_blank(), plot.margin = ggplot2::margin(3, 5, 0, 5))

    panel_plots[[k]] <- panel_plot
    histogram_plots[[k]] <- histogram_plot
  }

  ### Alternate histogram and calibration/SD rows in one patchwork.
  plot_list <- list()
  for (r in seq_len(panel_n)) {
    row_panels <- ((r - 1) * panel_n + 1):(r * panel_n)
    plot_list <- c(plot_list, histogram_plots[row_panels], panel_plots[row_panels])
  }
  combined_plot <- patchwork::wrap_plots(plot_list, ncol = panel_n, nrow = 2L * panel_n,
                                         heights = rep(c(histogram_ratio, 1), panel_n), guides = "collect") &
    ggplot2::theme(legend.position = "bottom", legend.text = ggplot2::element_text(size = legend_text_size))

  ### Save the manuscript figure.
  image_file <- file.path(figure_dir, paste0("figure", figure_number, ".png"))
  ggplot2::ggsave(filename = image_file, plot = combined_plot, device = ragg::agg_png,
                  width = figure_width, height = figure_height, units = "in",
                  dpi = dpi, bg = "white", limitsize = FALSE)
  cat("Saved", image_file, "\n")
}

### Render Figures 1-8 in manuscript order.
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
for (j in seq_along(figure_specs)) {
  do.call(render_figure, c(figure_specs[[j]], list(figure_number = j)))
}
