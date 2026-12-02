#######################################
### Functions for optimism adjusted ###
#######################################

###
### Each of the functions beginning "boot_func_..." estimate a calibration curve in the original dataset, 
### for a model fitted in a bootstrapped dataset. The calibration curves are estimated using one of the four 
### methods (ph, pv, pv-ipcw or ipcw). They call on other functions to estimate the calibration curves (see functions.R),
### but are written to be compatible with the boot::boot function for bootstrapping.
###
### These functions implement the simple bootstrap approach to estimating
### calibration performance in new data, rather than explicitly subtracting optimism.
###
### See "A Practical Approach to Development, Validation and Updating. 2019" 
### Section 5.3.3 "Bootstrapping for Prediction: Optimism Correction.
###
### Note, this is described as a 'simple approach' for estimating calibration performance in new data. An more 'accurate' approach
### described by Steyerberg is to explicitly estimate and subtract optimism. The process is to resample the data, fit the prediction 
### model in the resampled data (including all data driven model development steps), calculate performance in the resampled data and 
### in the original data, calculate the average difference between these two quantities across all bootstrap resamples to estimate
###  optimism, then subtract the estimated optimism from the internal performance to get an optimism adjusted estimate. This approach 
### is more commonly implemented for single-value performance metrics.
###
### Thes functions below (beginning "boot_func_...") output a vector of predicted-observed values. It is important to
### specify pred.plot.range, so the vector of predicted-observed values, corresponds to the same vector
### of predicted values for each bootstrap iteration, meaning we can calculate the mean over the bootstrapped
### curves.
###

####################################
### Proportional Hazards approach ###
####################################
boot_func_for_optimism_adjusted_ph <- function(data, indices, fit, t, nk, pred.plot.range = NULL){
  
  ### Create bootstrapped data
  data.b <- data[indices, ]
  
  ### Fit model in bootstrapped dataset
  fit.b <- coxph(fit$formula, data = data.b, model = TRUE)
  ### Estimate cumulative baseline hazard
  bhaz.b <- basehaz(fit.b, centered = TRUE)
  
  ### Assess calibration of model in original dataset using existing function
  calib_object <- est_calib_ph(data = data, 
                               fit = fit.b, 
                               bhaz = bhaz.b, 
                               t = t, 
                               nk = nk, 
                               pred.plot.range = pred.plot.range)
  
  ### Extract the plot data which is of interest (predicted observed values)
  pred.obs <- calib_object[["calib_data_plot"]]$pred.obs
  
  ### Return
  return(pred.obs)
  
}


#############################
### Pseudo-value approach ###
#############################
boot_func_for_optimism_adjusted_pv <- function(data, indices, fit, t, nk, pred.plot.range, split.n.groups = 1){
  
  ### Create bootstrapped data
  data.b <- data[indices, ]
  
  ### Fit model in bootstrapped dataset
  fit.b <- coxph(fit$formula, data = data.b, model = TRUE)
  ### Estimate cumulative baseline hazard
  bhaz.b <- basehaz(fit.b, centered = TRUE)
  
  ### Assess calibration of model in original dataset using existing function
  calib_object <- est_calib_pv(data = data, 
                               fit = fit.b, 
                               bhaz = bhaz.b, 
                               t = t,  
                               nk = nk, 
                               group.by = "predrisk",
                               split.n.groups = split.n.groups, 
                               pred.plot.range = pred.plot.range)
  
  ### Extract the plot data which is of interest (predicted observed values)
  pred.obs <- calib_object[["calib_data_plot"]]$pred.obs
  
  ### Return
  return(pred.obs)
  
}

###################################################################
### Pseudo-value approach (with IPC weighting, binder approach) ###
###################################################################
boot_func_for_optimism_adjusted_pv_ipcw <- function(data, indices, fit, t, nk, ipcw.formula, pred.plot.range = NULL){
  
  ### Create bootstrapped data
  data.b <- data[indices, ]
  
  ### Fit model in bootstrapped dataset
  fit.b <- coxph(fit$formula, data = data.b, model = TRUE)
  ### Estimate cumulative baseline hazard
  bhaz.b <- basehaz(fit.b, centered = TRUE)
  
  ### Assess calibration of model in original dataset using existing function
  calib_object <- est_calib_pv_ipcw(data = data,
                                    fit  = fit.b, 
                                    bhaz = bhaz.b, 
                                    t = t, 
                                    nk = nk, 
                                    ipcw.formula = ipcw.formula,
                                    pred.plot.range = pred.plot.range,
                                    eventglm.pv.method = "binder")
  
  ### Extract the plot data which is of interest (predicted observed values)
  pred.obs <- calib_object[["calib_data_plot"]]$pred.obs
  
  ### Return
  return(pred.obs)
  
}

#####################
### IPCW approach ###
#####################
boot_func_for_optimism_adjusted_ipcw <- function(data, indices, fit, t, nk, ipcw.formula, pred.plot.range){
  
  ### Create bootstrapped data
  data.b <- data[indices, ]
  
  ### Fit model in bootstrapped dataset
  fit.b <- coxph(fit$formula, data = data.b, model = TRUE)
  ### Estimate cumulative baseline hazard
  bhaz.b <- basehaz(fit.b, centered = TRUE)
  
  ### Assess calibration of model in original dataset using existing function
  calib_object <- est_calib_ipcw(data = data,
                                 fit  = fit.b, 
                                 bhaz = bhaz.b, 
                                 t = t, 
                                 nk = nk,
                                 ipcw.formula = ipcw.formula,
                                 pred.plot.range = pred.plot.range)
  
  ### Extract the plot data which is of interest (predicted observed values)
  pred.obs <- calib_object[["calib_data_plot"]]$pred.obs
  
  ### Return
  return(pred.obs)
  
}

#############################################################################################
### Wrapper function to estimate a bootstrap-adjusted calibration curve by averaging
### the curves from bootstrap-fitted prediction models evaluated in the original dataset.                                                       ###
#############################################################################################
est_calib_optimism_adjusted_boot_wrapper <- function(calib.method = c("ph", "pv", "pv_ipcw", "ipcw"), 
                                                     data, 
                                                     fit, 
                                                     t, 
                                                     nk = 4, 
                                                     pred.plot.range, 
                                                     pv.split.n.groups = 1,
                                                     ipcw.formula, 
                                                     CI, 
                                                     R.boot){
  
  ### Match.arg
  calib.method <- match.arg(calib.method)
  
  ### Run bootstrapping
  if (calib.method == "ph"){
    boot.pred.obs <- boot::boot(data = data, 
                                statistic = boot_func_for_optimism_adjusted_ph, 
                                R = R.boot, fit = fit, t = t, nk = nk, 
                                pred.plot.range = pred.plot.range)
  } else if (calib.method == "pv"){
    boot.pred.obs <- boot::boot(data = data, 
                                statistic = boot_func_for_optimism_adjusted_pv, 
                                R = R.boot, fit = fit, t = t, nk = nk,
                                split.n.groups = pv.split.n.groups,
                                pred.plot.range = pred.plot.range)
  } else if (calib.method == "pv_ipcw"){
    boot.pred.obs <- boot::boot(data = data, 
                                statistic = boot_func_for_optimism_adjusted_pv_ipcw, 
                                R = R.boot, fit = fit, t = t, nk = nk,
                                ipcw.formula = ipcw.formula,
                                pred.plot.range = pred.plot.range)
  } else if (calib.method == "ipcw"){
    boot.pred.obs <- boot::boot(data = data, 
                                statistic = boot_func_for_optimism_adjusted_ipcw, 
                                R = R.boot, fit = fit, t = t, nk = nk,
                                ipcw.formula = ipcw.formula,
                                pred.plot.range = pred.plot.range)
  } 
  
  ### Get the p.025 and p975
  # alpha <- (1-CI/100)/2
  # lower <- apply(boot.pred.obs$t, 2, quantile, probs = alpha, na.rm = TRUE)
  # upper <- apply(boot.pred.obs$t, 2, quantile, probs = 1 - alpha, na.rm = TRUE)
  
  ### Get the mean
  pred.obs.mean <- apply(boot.pred.obs$t, 2, mean, na.rm = TRUE)
  
  ### Create output object
  plot.data <- data.frame("pred" = pred.plot.range, "pred.obs" =  pred.obs.mean
                          #"pred.obs.lower" = lower, "pred.obs.upper" = upper)
  )
  
  ### Create plot
  plot <- ggplot2::ggplot(data = plot.data) +
    ggplot2::geom_line(ggplot2::aes(x = pred, y = pred.obs), color = "red") +
    ggplot2::geom_abline(slope = 1, intercept = 0, lty = "dashed") + 
    ggplot2::ggtitle(calib.method) + 
    ggplot2::xlab("Predicted risk") + ggplot2::ylab("Predicted-observed risk")
  
  ### Create output.object
  output.object <- list("plot" = plot,
                        "plotdata" = plot.data)
  
  return(output.object)
  
}