### 'Extended simulation is simulation 2 from the manuscript.
### This program will prepare all the plots and tables for the supplementary material, small sample simulation.

### Plot the pointwise median calibration curves against the true curves, and show
### pointwise SDs separately. Rows show DGM forms; columns show fitted models
### that omit strong, medium or weak predictors, or include all predictors.
### Annotate the median curves with median ICBI and CB90, and save the median
### and SD of each metric across simulation replicates for separate tables.

### Set the directory containing the simulation and reference RDS files.
project_dir <- "PATH/TO/ROOT"

### Work relative to the project directory.
setwd(project_dir)

### Remove scientific notation
options(scipen = 999)

### Set output resolution and plot dimensions.
args <- commandArgs(trailingOnly = TRUE)
dpi <- if (length(args)) as.numeric(args[1]) else 96
figure_width <- 15
histogram_ratio <- 1 / 5
figure_height <- figure_width * (1 + histogram_ratio) + 0.8
size_annotate <- 5
base_text_size <- 12
legend_text_size <- 12
title_text_size <- 14
stopifnot(is.finite(dpi), dpi > 0)

### Set output paths and control numerical-summary reuse.
### reuse_summaries allows recreation of plots, without having to read re-calculate all the data which populates the plots.
### If no summary file exists, the summaries are recalculated.
figure_dir <- "figures/extended_small"
summary_file <- "data/results_extended_small_summaries.rds"
prepared_file <- "data/results_extended_small_prepared.rds"
reuse_summaries <- FALSE
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

### Map saved calibration method identifiers to their display names.
method_labels <- c("PH" = "PH", "PV" = "PV-group-risk", "PV-binder" = "PV-IPCW",
                   "IPCW-flex" = "IPCW-flex")
metric_labels <- c("ph" = "PH", "pv" = "PV-group-risk", "pv.binder" = "PV-IPCW",
                   "ipcw.flex" = "IPCW-flex")
method_colours <- c("PH" = "#0072B2", "PV-group-risk" = "#D55E00",
                    "PV-IPCW" = "#009E73", "IPCW-flex" = "#CC79A7", "True" = "grey55")
method_order <- c("True", "PH", "PV-group-risk", "PV-IPCW", "IPCW-flex")
method_linetypes <- c("True" = "solid", "PH" = "dashed", "PV-group-risk" = "longdash",
                      "PV-IPCW" = "dotdash", "IPCW-flex" = "twodash")

### Define display labels for fitted models, DGP forms and correlation levels.
model_names <- c("Omit strong", "Omit medium", "Omit weak", "All predictors")
dgp_form_names <- c("Linear DGM", "Nonlinear DGM", "Interactions in DGM", "Nonlinear and interactions in DGM")
correlation_names <- c("0", "0.1", "0.25")

### Define the extended-simulation scenarios included in the report.
selected <- tidyr::expand_grid(
  pred_p = 20,
  corr_devel = 2:3,
  corr_valid = 2:3,
  model = 1:4,
  dgp_form = 1:4,
  target_ep = 1:2,
  target_cens = 1:2,
  cens_multiplier = 1:2,
  m_valid = c(5000, 10000)
)

### Add interpretable values used in figures and tables.
selected <- dplyr::mutate(
  selected,
  rho_devel = c(0, 0.1, 0.25)[corr_devel],
  rho_valid = c(0, 0.1, 0.25)[corr_valid],
  event_prop = c(0.05, 0.25)[target_ep],
  censoring_prop = c(0.10, 0.50)[target_cens],
  cens_multiplier_value = c(0.5, 1)[cens_multiplier],
  dgp_form_name = factor(dgp_form_names[dgp_form], levels = dgp_form_names),
  model_name = factor(model_names[model], levels = model_names)
)

### Build suffixes shared by simulation, reference and histogram files.
selected$suffix <- with(selected, paste0("_p", pred_p,
                                         "_corrd", corr_devel,
                                         "_corrv", corr_valid,
                                         "_model", model,
                                         "_dgp_form", dgp_form,
                                         "_target_ep", target_ep,
                                         "_target_cens", target_cens,
                                         "_censmult", cens_multiplier))
selected$file <- with(selected, paste0("data/simulation_extended_small_sample", suffix, "_m", m_valid, ".rds"))

### Assign stable scenario identifiers.
selected$scenario_id <- seq_len(nrow(selected))

### Reuse numerical summaries when only changing figure appearance.
if (reuse_summaries && file.exists(summary_file)){
  
  summaries <- readRDS(summary_file)
  stopifnot(identical(as.character(summaries$selected$suffix), as.character(selected$suffix)),
            identical(summaries$selected$m_valid, selected$m_valid))
  curve_summary <- summaries$curve_summary
  true_curves <- summaries$true_curves
  histograms <- summaries$histograms
  metric_summary <- summaries$metric_summary
  selected <- summaries$selected
  
} else {
  
  ### Allocate compact summaries for every selected scenario.
  curve_list <- vector("list", nrow(selected))
  true_list <- vector("list", nrow(selected))
  hist_list <- vector("list", nrow(selected))
  metric_list <- vector("list", nrow(selected))
  
  for (i in seq_len(nrow(selected))){
    
    cat("Scenario", i, "of", nrow(selected), "\n")
    
    ### Read the simulation result and matched million-person reference objects.
    result <- readRDS(selected$file[i])
    reference <- readRDS(paste0("data/simulation_extended_true_calibration", selected$suffix[i], "_m1000000.rds"))
    survival_risks <- readRDS(paste0("data/simulation_extended_large_sample_surv_valid",
                                     selected$suffix[i], "_m1000000.rds"))
    
    ### Create compact histogram bins from at most 50,000 large-sample predictions.
    hist_rows <- unique(round(seq(1, length(survival_risks),
                                  length.out = min(50000, length(survival_risks)))))
    risks <- 1 - survival_risks[hist_rows]
    histogram <- graphics::hist(risks, breaks = seq(0, 1, length.out = 41), plot = FALSE)
    hist_list[[i]] <- data.frame(
      scenario_id = i,
      xmin = head(histogram$breaks, -1),
      xmax = tail(histogram$breaks, -1),
      height = histogram$counts / max(histogram$counts)
    )
    
    ### Summarise calibration curves at each saved predicted-risk grid point.
    curves <- dplyr::bind_rows(result$plotdata)
    curves$method <- unname(method_labels[curves$Calibration])
    curve_list[[i]] <- dplyr::group_by(curves, method, pred) |>
      dplyr::summarise(
        n = sum(is.finite(pred.obs)),
        median = stats::median(pred.obs[is.finite(pred.obs)]),
        sd = stats::sd(pred.obs[is.finite(pred.obs)]),
        .groups = "drop"
      )
    curve_list[[i]]$scenario_id <- i
    
    ### Retain the independently saved DGP-based reference curve.
    true_list[[i]] <- dplyr::mutate(reference$plotdata, scenario_id = i, method = "True")
    
    ### Extract iteration-level ICBI, E50 and CB90 estimates.
    metric_rows <- vector("list", length(result$ICBI))
    for (j in seq_along(result$ICBI)){
      ### Align metric values using their saved method names.
      method_names <- names(result$ICBI[[j]])
      ### Collect the estimates.
      estimates <- data.frame(
        method = unname(metric_labels[method_names]),
        ICBI = as.numeric(result$ICBI[[j]]),
        E50 = as.numeric(result$E50[[j]][method_names]),
        CB90 = as.numeric(result$CB90[[j]][method_names])
      )
      ### Stack metrics.
      estimates <- tidyr::pivot_longer(estimates, c(ICBI, E50, CB90),
                                       names_to = "metric", values_to = "estimate")
      ### Store the metric estimates for this iteration
      metric_rows[[j]] <- estimates
    }
    
    ### Calculate the median and SD of each metric across finite replicates for each method.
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
  
  ### Combine summaries with their complete scenario settings.
  curve_summary <- dplyr::left_join(dplyr::bind_rows(curve_list), selected, by = "scenario_id")
  ### Combine the reference curves and attach scenario settings.
  true_curves <- dplyr::left_join(dplyr::bind_rows(true_list), selected, by = "scenario_id")
  ### Combine histogram bins and attach scenario settings.
  histograms <- dplyr::left_join(dplyr::bind_rows(hist_list), selected, by = "scenario_id")
  ### Combine the metric summaries and attach scenario settings.
  metric_summary <- dplyr::left_join(dplyr::bind_rows(metric_list), selected, by = "scenario_id")
  
  ### Cache compact numerical summaries before rendering figures.
  saveRDS(list(curve_summary = curve_summary, true_curves = true_curves,
               histograms = histograms, metric_summary = metric_summary, selected = selected),
          summary_file)
}

### Assign DGM and fitted-model labels and their display order
selected <- selected |>
  dplyr::mutate(
    ### Label DGM forms
    dgp_form_name = factor(
      dgp_form_names[dgp_form],
      levels = dgp_form_names
    ),
    ### Label fiited models
    model_name = factor(
      model_names[model],
      levels = model_names
    )
  )

### Use the same DGM and fitted model labels in the metric summaries
metric_summary <- metric_summary |>
  dplyr::mutate(
    dgp_form_name = factor(
      dgp_form_names[dgp_form],
      levels = dgp_form_names
    ),
    model_name = factor(
      model_names[model],
      levels = model_names
    )
  )

### Define one figure for each target combination, sample size and correlation.
figure_groups <- dplyr::distinct(
  dplyr::select(
    selected,
    target_ep,
    target_cens,
    cens_multiplier,
    event_prop,
    censoring_prop,
    cens_multiplier_value,
    m_valid,
    corr_devel,
    corr_valid,
    rho_devel,
    rho_valid
  )
)
plots <- list()

for (g in seq_len(nrow(figure_groups))){
  
  ### Select and order the 16 panels by DGP form and fitted model.
  panel_settings <- dplyr::filter(
    selected,
    target_ep == figure_groups$target_ep[g],
    target_cens == figure_groups$target_cens[g],
    cens_multiplier == figure_groups$cens_multiplier[g],
    m_valid == figure_groups$m_valid[g],
    corr_devel == figure_groups$corr_devel[g],
    corr_valid == figure_groups$corr_valid[g]
  ) |>
    dplyr::arrange(dgp_form, model)
  
  stopifnot(
    nrow(panel_settings) == 16L,
    length(unique(panel_settings$dgp_form)) == 4L,
    length(unique(panel_settings$model)) == 4L
  )
  
  ### Restrict both axes to 0.5 when the event proportion is 0.05.
  ### Retain the full 0-to-1 range for higher event proportions.
  plot_limit <- if (figure_groups$event_prop[g] == 0.05) {0.5} else {1}
  axis_breaks <- if (plot_limit == 0.5) {seq(0, 0.5, 0.1)} else {seq(0, 1, 0.25)}
  
  ### Select the curve summaries for all 16 panels in this figure.
  figure_curves <- dplyr::filter(curve_summary, scenario_id %in% panel_settings$scenario_id)
  ### Find the largest finite pointwise SD for the shared y-axis, with a positive fallback.
  sd_max <- max(c(figure_curves$sd[is.finite(figure_curves$sd)], .Machine$double.eps))
  
  ### Define a common, rounded SD-axis limit across all 16 panels.
  ### Add modest headroom, then round upwards to a readable axis value.
  sd_upper <- max(pretty(c(0, sd_max * 1.05), n = 4))
  sd_breaks <- pretty(c(0, sd_upper), n = 4)
  
  for (plot_type in c("Calibration", "SD")){
    
    ### Initialise output objects
    panel_plots <- vector("list", 16)
    histogram_plots <- vector("list", 16)
    
    for (k in seq_len(nrow(panel_settings))){
      
      ### Define pane lsettings
      panel_id <- panel_settings$scenario_id[k]
      row_id <- panel_settings$dgp_form[k]
      col_id <- panel_settings$model[k]
      curve_data <- dplyr::filter(curve_summary, scenario_id == panel_id)
      true_data <- dplyr::filter(true_curves, scenario_id == panel_id)
      histogram_data <- dplyr::filter(histograms, scenario_id == panel_id)
      
      legend_methods <- if (plot_type == "Calibration") method_order else setdiff(method_order, "True")
      
      ### Create panel
      if (plot_type == "Calibration"){
        
        ### Draw the diagonal and true curve behind the median curves, and add median ICBI and CB90.
      
        ### Prepare ICBI and CB90 annotations, excluding the true reference curve.
        panel_metrics <- dplyr::filter(metric_summary, scenario_id == panel_id)
        annotations <- dplyr::select(panel_metrics, method, metric, estimate)
        
        ### Set the order of the annotated methods, excluding the true reference curve. 
        ### The positions themselves are calculated later, in ici_text and e90_text.
        annotation_order <- setdiff(method_order, "True")
        
        ### Prepare annotation text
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
        
        ### Position text
        ici_text <- annotations |>
          dplyr::filter(metric == "ICBI") |>
          dplyr::mutate(y = plot_limit * (0.925 - 0.045 * (position - 1)))
        
        e90_text <- annotations |>
          dplyr::filter(metric == "CB90") |>
          dplyr::mutate(y = plot_limit * (0.045 + 0.045 * (length(annotation_order) - position)))
        
        ### Create panel
        panel_plot <- ggplot2::ggplot() +
          # Diagonal line for perfect calibration
          ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey65") +
          # True calibration curve
          ggplot2::geom_line(data = true_data,
                             ggplot2::aes(pred, pred.obs, colour = method, linetype = method), linewidth = 0.8) +
          # Median calibration curve for each method
          ggplot2::geom_line(data = curve_data,
                             ggplot2::aes(pred, median, colour = method, linetype = method), linewidth = 1) +
          # Add median ICBI, aligned top left
          ggplot2::geom_text(
            data = ici_text,
            ggplot2::aes(
              x = 0.025 * plot_limit,
              y = y,
              label = label,
              colour = method
            ),
            hjust = 0,
            size = size_annotate,
            show.legend = FALSE
          ) +
          # Add median CB90, aligned bottom right
          ggplot2::geom_text(
            data = e90_text,
            ggplot2::aes(
              x = 0.975 * plot_limit,
              y = y,
              label = label,
              colour = method
            ),
            hjust = 1,
            size = size_annotate,
            show.legend = FALSE
          ) +
          # Add annotate titles
          ggplot2::annotate(
            "text",
            x = 0.025 * plot_limit,
            y = 0.97 * plot_limit,
            label = "Median ICBI",
            hjust = 0,
            size = size_annotate
          ) +
          ggplot2::annotate(
            "text",
            x = 0.975 * plot_limit,
            y = 0.24 * plot_limit,
            label = "Median CB90",
            hjust = 1,
            size = size_annotate
          )
      } else {
        ### Draw the pointwise SD curves for the estimated methods only.
        panel_plot <- ggplot2::ggplot() +
          ggplot2::geom_line(data = curve_data,
                             ggplot2::aes(pred, sd, colour = method, linetype = method), linewidth = 1)
      }
      
      ### Set method colours and line types, label the outer panels, and apply the panel theme.
      panel_plot <- panel_plot +
        # Line colour
        ggplot2::scale_colour_manual(
          values = method_colours,
          limits = legend_methods,
          drop = FALSE
        ) +
        # Line type
        ggplot2::scale_linetype_manual(
          values = method_linetypes,
          limits = legend_methods,
          drop = FALSE
        ) +
        # Row and column labels
        ggplot2::labs(
          x = if (row_id == 4L) {
            paste0(
              "Predicted risk\n(",
              model_names[col_id],
              ")"
            )
          } else {
            NULL
          },
          
          y = if (col_id == 1L) {
            paste0(
              dgp_form_names[row_id],
              "\n",
              if (plot_type == "Calibration") {
                "Median estimated-observed risk"
              } else {
                "SD of estimated-observed risk"
              }
            )
          } else {
            NULL
          },
          
          colour = NULL,
          linetype = NULL
        ) +
        # Add themes
        ggplot2::theme_bw(
          base_size = base_text_size
        ) +
        ggplot2::theme(
          aspect.ratio = 1,
          panel.grid.minor = ggplot2::element_blank(),
          legend.position = "bottom",
          plot.margin = ggplot2::margin(2, 5, 3, 5)
        )
      
      ### Apply the event-proportion-specific x-axis range to both plot types.
      panel_plot <- panel_plot +
        ggplot2::scale_x_continuous(
          breaks = axis_breaks,
          expand = c(0, 0)
        )
      
      ### Use matching x-axis and y-axis ranges for median calibration curves.
      if (plot_type == "Calibration") {
        
        panel_plot <- panel_plot +
          ggplot2::scale_y_continuous(breaks = axis_breaks, expand = c(0, 0)) +
          ggplot2::coord_cartesian(xlim = c(0, plot_limit), ylim = c(0, plot_limit))
        
        ### Give SD curves a separate data-driven y-axis range.
      } else {
        
        panel_plot <- panel_plot +
          ggplot2::scale_y_continuous(
            breaks = sd_breaks,
            expand = c(0, 0)
          ) +
          ggplot2::coord_cartesian(
            xlim = c(0, plot_limit),
            ylim = c(0, sd_upper))
      }
      
      ### Add axis-ticks and text only to edge plots
      if (row_id != 4){
        panel_plot <- panel_plot + ggplot2::theme(axis.text.x = ggplot2::element_blank(),
                                                  axis.ticks.x = ggplot2::element_blank())
      }
      if (col_id != 1){
        panel_plot <- panel_plot + ggplot2::theme(axis.text.y = ggplot2::element_blank(),
                                                  axis.ticks.y = ggplot2::element_blank())
      }
      
      ### Create visible histogram bars from matched large-sample predicted risks.
      histogram_plot <- ggplot2::ggplot(histogram_data) +
        ggplot2::geom_rect(ggplot2::aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = height),
                           fill = "grey65", colour = "white", linewidth = 0.3) +
        ggplot2::scale_x_continuous(breaks = axis_breaks, expand = c(0, 0)) +
        ggplot2::coord_cartesian(xlim = c(0, plot_limit), ylim = c(0, 1)) +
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
    
    ### Alternate histogram and square calibration rows in a four-by-four grid.
    plot_list <- list()
    for (r in 1:4){
      row_panels <- ((r - 1) * 4 + 1):(r * 4)
      plot_list <- c(plot_list, histogram_plots[row_panels], panel_plots[row_panels])
    }
    combined_plot <- patchwork::wrap_plots(plot_list, ncol = 4, nrow = 8,
                                           heights = rep(c(histogram_ratio, 1), 4), guides = "collect") &
      ggplot2::theme(legend.position = "bottom", legend.text = ggplot2::element_text(size = legend_text_size))
    
    ### State plot type, correlation and simulation settings.
    figure_type_title <- if (plot_type == "Calibration") {"Median calibration curve" } else {"SD of calibration curves"}
    
    ### Create plot caption
    caption <- paste0(
      figure_type_title,
      " | Development correlation = ",
      figure_groups$rho_devel[g],
      " | Validation correlation = ",
      figure_groups$rho_valid[g],
      " | Event = ",
      figure_groups$event_prop[g],
      " |\nCensoring = ",
      figure_groups$censoring_prop[g],
      " | Censoring multiplier = ",
      figure_groups$cens_multiplier_value[g],
      " | N = ",
      format(
        figure_groups$m_valid[g],
        big.mark = ","
      )
    )
    
    ### Add plot caption
    combined_plot <- combined_plot +
      patchwork::plot_annotation(
        title = caption,
        theme = ggplot2::theme(
          plot.title = ggplot2::element_text(
            size = title_text_size,
            face = "bold"
          )
        )
      )
    
    ### Save the figure as a PNG and record its settings and path for the presentation Rmd.
    image_file <- file.path(
      figure_dir,
      paste0(
        sprintf("%03d", g),
        "_corr", figure_groups$corr_devel[g],
        "_",
        if (plot_type == "Calibration") "median_calibration_ICI_E90" else "sd_calibration",
        ".png"
      )
    )
    
    ### Save plot
    ggplot2::ggsave(filename = image_file, plot = combined_plot, device = ragg::agg_png,
                    width = figure_width, height = figure_height, units = "in",
                    dpi = dpi, bg = "white", limitsize = FALSE)
    
    ### Record settings and filepath
    plots[[length(plots) + 1]] <- list(
      event_prop = figure_groups$event_prop[g],
      censoring_prop = figure_groups$censoring_prop[g],
      cens_multiplier_value = figure_groups$cens_multiplier_value[g],
      m_valid = figure_groups$m_valid[g],
      correlation = figure_groups$rho_devel[g],
      corr_devel = figure_groups$corr_devel[g],
      corr_valid = figure_groups$corr_valid[g],
      plot_type = plot_type,
      caption = caption,
      file = image_file
    )
    cat("Saved", image_file, "\n")
  }
}

### Save image metadata and metric tables for the presentation-only Rmd.
report <- list(plots = plots, metrics = metric_summary, selected = selected, dpi = dpi)
saveRDS(report, prepared_file)
cat("Saved", prepared_file, "\n")
