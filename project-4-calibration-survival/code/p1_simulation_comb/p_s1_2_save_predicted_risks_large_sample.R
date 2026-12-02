###
### Fit model and save predicted risks to be used for histograms in plots
###
rm(list=ls())
setwd("PATH/TO/ROOT")
options(scipen = 999)

### Load functions
source("R/functions.R")
library(survival)

###
### Set seed. 
### Note the validation datasets will be simulated with a seed dependent on iteration
###
set.seed(505)

### Set sample size for development dataset
m <- 1000000

###
### Define all simulation scenario inputs
### 

### Define list elements to cycle through for b = 0.3
crossing1 <- tidyr::expand_grid("DGM.y" = c(1,2,3), # O-DGM
                                "DGM.cens" = c(1,2,3,4), # C-DGM
                                "model" = c(1,2,3), # Model fitted (SL, ML, flex)
                                "model.type" = c(1), # Model type: cox/flexible parametric/pseudo-values
                                "splitdat" = c(1,2), # Censoring in development or not
                                "t.cens" = c(1,2), # Stop Cox No/Yes
                                "t.eval" = c(1,2), # Time to evaluate calibration, 0.25 or 0.5
                                "coef.sizes" = c(1), # Coefficients 0.3 or 0.5
                                "un.c" = c(1)) # Unmeasured confounding levels

### Define list elements to cycle through for b = 0.5
crossing2 <- tidyr::expand_grid("DGM.y" = c(1,2,3), # O-DGM
                                "DGM.cens" = c(1,2,3,4), # C-DGM
                                "model" = c(1,2,3), # Model fitted (SL, ML, flex)
                                "model.type" = c(1), # Model type: cox/flexible parametric/pseudo-values
                                "splitdat" = c(2), # Censoring in development or not
                                "t.cens" = c(2), # Stop Cox No/Yes
                                "t.eval" = c(1), # Time to evaluate calibration, 0.25 or 0.5
                                "coef.sizes" = c(2), # Coefficients 0.3 or 0.5
                                "un.c" = c(1)) # Unmeasured confounding levels

### Define list elements to cycle through when there is unmeasured confounding
crossing3 <- tidyr::expand_grid("DGM.y" = c(1,2,3), # O-DGM
                                "DGM.cens" = c(1,2,3,4), # C-DGM
                                "model" = c(1,2,3), # Model fitted (SL, ML, flex)
                                "model.type" = c(1), # Model type: cox/flexible parametric/pseudo-values
                                "splitdat" = c(2), # Censoring in development or not
                                "t.cens" = c(2), # Stop Cox No/Yes
                                "t.eval" = c(1), # Time to evaluate calibration, 0.25 or 0.5
                                "coef.sizes" = c(1), # Coefficients 0.3 or 0.5
                                "un.c" = c(2,3,4)) # Unmeasured confounding levels

### Define list elements to cycle through for flexible parametric or pseudo-value prediction models
crossing4 <- tidyr::expand_grid("DGM.y" = c(1,2,3), # O-DGM
                                "DGM.cens" = c(1,2,3,4), # C-DGM
                                "model" = c(1,2,3), # Model fitted (SL, ML, flex)
                                "model.type" = c(2), # Model type: cox/flexible parametric/pseudo-values
                                "splitdat" = c(2), # Censoring in development or not
                                "t.cens" = c(2), # Stop Cox No/Yes
                                "t.eval" = c(1), # Time to evaluate calibration, 0.25 or 0.5
                                "coef.sizes" = c(1), # Coefficients 0.3 or 0.5
                                "un.c" = c(1)) # Unmeasured confounding levels

### Combine
crossing <- rbind(crossing1, crossing2, crossing3, crossing4)

### Extract scenario from command line
row <- as.numeric(commandArgs(trailingOnly = T)[1])
print(crossing[row,])

### Define variables that change from scenario to scenario

### Assign model
model <- as.numeric(crossing[row, "model"])
print(paste("model = ", model))

### Extract model type (Cox/Flexible parametric/pseudo-value)
model.type <- as.numeric(crossing[row, "model.type"])
print(paste("model.type = ", model.type))

### Assign split
splitdat <- as.numeric(crossing[row, "splitdat"])
print(paste("splitdat = ", splitdat))

### Extract t cens (this is whether stopped cox is applied or not, censoring at time t.evak)
t.cens <- c(FALSE, TRUE)[as.numeric(crossing[row, "t.cens"])]
print(paste("t.cens = ", t.cens))

### Extract time point
t.eval <- c(0.25, 0.5)[as.numeric(crossing[row, "t.eval"])]
print(paste("t.eval = ", t.eval))

### Extract coefficient sizes
coef.size <- as.numeric(crossing[row, "coef.sizes"])
print(paste("coef.size = ", c(0.3, 0.5)[coef.size]))

### Extract level of unmeasured confounding
un.c <- as.numeric(crossing[row, "un.c"])
print(paste("unmeasured confounding = ", c(0, 0.33, 0.66, 1)[un.c]))

### Define coefficients for data simulation
if (coef.size == 1){
  
  ### Input parameters for O-DGM
  b.x1 <- 0.3
  b.x2 <- c(0,0.3,0.3)[as.numeric(crossing[row, "DGM.y"])]
  b.x3 <- c(0,0.3,0.3)[as.numeric(crossing[row, "DGM.y"])]
  b.x2sq <- c(0,0,0.3)[as.numeric(crossing[row, "DGM.y"])]
  b.x3log <- c(0,0,0.12)[as.numeric(crossing[row, "DGM.y"])]
  
  ### Input parameters for C-DGM
  b.cens.x1 <- c(0,0.3,0.3,0.3)[as.numeric(crossing[row, "DGM.cens"])]
  b.cens.x2 <- c(0,0,0.3,0.3)[as.numeric(crossing[row, "DGM.cens"])]
  b.cens.x3 <- c(0,0,0.3,0.3)[as.numeric(crossing[row, "DGM.cens"])]
  b.cens.x2sq <- c(0,0,0,0.3)[as.numeric(crossing[row, "DGM.cens"])]
  b.cens.x3log <- c(0,0,0,0.12)[as.numeric(crossing[row, "DGM.cens"])]
  
} else if (coef.size == 2){
  
  ### Input parameters for O-DGM
  b.x1 <- 0.5
  b.x2 <- c(0,0.5,0.5)[as.numeric(crossing[row, "DGM.y"])]
  b.x3 <- c(0,0.5,0.5)[as.numeric(crossing[row, "DGM.y"])]
  b.x2sq <- c(0,0,0.3)[as.numeric(crossing[row, "DGM.y"])]
  b.x3log <- c(0,0,0.12)[as.numeric(crossing[row, "DGM.y"])]
  
  ### Input parameters for C-DGM
  b.cens.x1 <- c(0,0.5,0.5,0.5)[as.numeric(crossing[row, "DGM.cens"])]
  b.cens.x2 <- c(0,0,0.5,0.5)[as.numeric(crossing[row, "DGM.cens"])]
  b.cens.x3 <- c(0,0,0.5,0.5)[as.numeric(crossing[row, "DGM.cens"])]
  b.cens.x2sq <- c(0,0,0,0.3)[as.numeric(crossing[row, "DGM.cens"])]
  b.cens.x3log <- c(0,0,0,0.12)[as.numeric(crossing[row, "DGM.cens"])]
  
}

### Input parameters for unmeasured confounding
b.x4 <- c(0, 0.33, 0.66, 1)[un.c]
b.cens.x4 <- c(0, 0.33, 0.66, 1)[un.c]

### Assign model
model <- as.numeric(crossing[row, "model"])

### Assign split
splitdat <- as.numeric(crossing[row, "splitdat"])

### Read in development dataset (already simulated)
dat.devel <- readRDS(paste("data/df_devel_small_sample",
                           "_b", as.numeric(crossing[row, "coef.sizes"]),
                           "_y", as.numeric(crossing[row, "DGM.y"]),
                           "_c", as.numeric(crossing[row, "DGM.cens"]),
                           "_split", as.numeric(crossing[row, "splitdat"]), ".rds", sep = ""))

### Define required variables (matching naming conventions from run_sim_mc, where following code is taken from
cumhaz.t = t.eval
m.valid = 1000000
nk.fit = 5
sim.type = "standard"
cutoff.value <- 3

### Apply cut-off, to stop individuals with massive observed follow-up times, which cause errors.
### Default of 3 is approx 12 times or 6 times bigger than event time of interest (non-extended simulation), so still well beyond follow-up.
### Note, this is not the same as applying stopped cox, which censores at the event time itself.
if (!is.null(cutoff.value)){
  after.cutoff <- dat.devel$time > cutoff.value
  dat.devel$status[after.cutoff] <- 0
  dat.devel$time[after.cutoff] <- cutoff.value
}

### Assign the model formula
if (sim.type == "standard"){
  if (model == 1){
    formula.rhs <- "x1"
  } else if (model == 2){
    formula.rhs <- "x1 + x2 + x3"
  } else if (model == 3){
    formula.rhs <- paste0("rms::rcs(x1,", nk.fit, ") + ", 
                          "rms::rcs(x2,", nk.fit, ") + ", 
                          "rms::rcs(x3,", nk.fit, ")")
  } else if (model == "supplementary"){
    formula.rhs <- "x1 + x2 + x3 + x4 + x5"
  }
} else if (sim.type == "extended"){
  if (model == 1){
    formula.rhs <- paste("x", 8:20, sep = "", collapse = "+")
  } else if (model == 2){
    formula.rhs <- paste("x", c(1:7,15:20), sep = "", collapse = "+")
  } else if (model == 3){
    formula.rhs <- paste("x", 1:14, sep = "", collapse = "+")
  } else if (model == 4){
    formula.rhs <- paste("x", 1:20, sep = "", collapse = "+")
  }
}

### Fit a model
if (model.type == 1){
  fit1 <- coxph(as.formula(paste("Surv(time, status) ~ ", formula.rhs, sep = "")), data = dat.devel)
  bhaz1 <- basehaz(fit1, centered = TRUE)
} else if (model.type == 2){
  fit1 <- flexsurv::flexsurvreg(as.formula(paste("Surv(time, status) ~ ", formula.rhs, sep = "")), 
                                data = dat.devel,
                                dist = "Weibull")
} else if (model.type == 3){
  ## Pseudo-value should go here
}

### Estimate risks to get interval over which to plot curves
if (model.type == 1){
  pred_devel <- 1 - as.numeric(est_surv(newdata = dat.devel, fit = fit1, bhaz = bhaz1, t = t.eval))
} else if (model.type == 2){
  pred_devel <- 1 - as.numeric(predict(fit1, newdata = dat.devel, times = t.eval, type = "survival")$.pred_survival)
}

### Get range over which to estimate calibration curves (want this consistent across each iteration for calculating
### variance in the calibration curves).
if (m.valid < 20000){
  pred_range <- seq(from = as.numeric(quantile(pred_devel, 0.05)), 
                    to = as.numeric(quantile(pred_devel, 0.95)), 
                    length.out = 250)
} else {
  pred_range <- seq(from = as.numeric(quantile(pred_devel, 0.01)), 
                    to = as.numeric(quantile(pred_devel, 0.99)), 
                    length.out = 250)
}


### Define iter = 1, as only 1 iteration for large sample
iter <- 1

### Update and set seed
print(paste("iter = ", iter, Sys.time()))
set.seed(iter)

### Simulate baseline covariates
cov <- data.frame("x1" = rnorm(m.valid, 0, 1),
                  "x2" = rnorm(m.valid, 0, 1),
                  "x3" = rnorm(m.valid, 0, 1),
                  "x4" = rnorm(m.valid, 0, 1))

### Simulate validation dataset
### NB: all these inputs should be defined within the file where this function is ran: Either the betas (for sim.type = "standard),
### or the object bisection_tuned_devel_cens
if (sim.type == "standard"){
  dat.valid <- simulate_DGM(m = m.valid, cov = cov,
                            lambda.y = 1, gamma.y = 1, lambda.cens = 1, gamma.cens = 1,
                            b.x1 = b.x1, b.x2 = b.x2, b.x3 = b.x3, b.x2sq = b.x2sq, b.x3log = b.x3log, b.x4 = b.x4,
                            b.cens.x1 = b.cens.x1, b.cens.x2 = b.cens.x2, b.cens.x3 = b.cens.x3, b.cens.x2sq = b.cens.x2sq, b.cens.x3log = b.cens.x3log, b.cens.x4 = b.cens.x4)
} else if (sim.type == "extended"){
  dat.valid <- simulate_from_dgp_params(m.valid, bisection_tuned_devel_cens, keep_latent = TRUE)
}

### Censor validation data at time t if specified
### Some methods have had problems if not doing this
if (t.cens == TRUE){
  dat.valid <- dplyr::mutate(dat.valid, 
                             status = dplyr::case_when(time > t.eval ~ 0,
                                                       TRUE ~ status),
                             time = dplyr::case_when(time > t.eval ~ t.eval,
                                                     TRUE ~ time))
}

###
### Estimate survival probabilities in the validation dataset
###
if (model.type == 1){
  surv_valid <- as.numeric(est_surv(newdata = dat.valid, fit = fit1, bhaz = bhaz1, t = t.eval))
} else if (model.type == 2){
  surv_valid <- as.numeric(predict(fit1, newdata = dat.valid, times = t.eval, type = "survival")$.pred_survival)
} else if (model.type == 3){
  ## Pseudo-value can go here if wanted
}

### Fix boundaries issues
surv_valid[surv_valid == 0] <- 0.00001
surv_valid[surv_valid == 1] <- 0.99999

### Save object as rds file
saveRDS(surv_valid, paste0("data/simulation_large_sample_surv_valid", 
                           "_b", as.numeric(crossing[row, "coef.sizes"]),
                           "_y", as.numeric(crossing[row, "DGM.y"]),
                           "_c", as.numeric(crossing[row, "DGM.cens"]),
                           "_model", as.numeric(crossing[row, "model"]),
                           "_modeltype", as.numeric(crossing[row, "model.type"]),
                           "_split", as.numeric(crossing[row, "splitdat"]),  
                           "_tcens", as.numeric(crossing[row, "t.cens"]),
                           "_teval", as.numeric(crossing[row, "t.eval"]), 
                           "_unc", as.numeric(crossing[row, "un.c"]), ".rds"))


###
### Calculate the DGP-based reference calibration curve (true calibration curve)
###
calib.true.object <- est_calib_true(data = dat.valid,
                             t = t.eval,
                             surv = surv_valid,
                             true.lp = dat.valid$true.lp,
                             cumhaz.t = cumhaz.t,
                             nk = 5)

### Extract the model and the data
calib.true <- calib.true.object[["true.dat"]]
calib.model.true <- calib.true.object[["calib.model.true"]]

### Calculate absolute miscalibration using the reference curve.
abs.diff.true <- abs(calib.true$pred.obs - calib.true$pred)

### Calculate reference ICI, E50 and E90 over all validation individuals.
metrics.true <- c("ICI" = mean(abs.diff.true),
                  "E50" = stats::median(abs.diff.true),
                  "E90" = as.numeric(stats::quantile(abs.diff.true, probs = 0.9)))

### Order the reference curve by the fitted model's predicted risk.
calib.true <- calib.true[order(calib.true$pred), ]

### Retain 1,000 evenly spaced rows for plotting, reducing file size.
plot.rows <- unique(round(seq(from = 1,
                              to = nrow(calib.true),
                              length.out = 1000)))

### Save the plotting curve without individual IDs.
plot.data.true <- calib.true[plot.rows, c("pred", "pred.obs", "Calibration")]

### Combine the reference curve and its calibration metrics.
output.true <- list("plotdata" = plot.data.true,
                    "ICI" = unname(metrics.true["ICI"]),
                    "E50" = unname(metrics.true["E50"]),
                    "E90" = unname(metrics.true["E90"]),
                    "nk" = 5)

### Save the reference object using the existing scenario naming convention.
saveRDS(output.true,
        paste0("data/simulation_true_calibration",
               "_b", as.numeric(crossing[row, "coef.sizes"]),
               "_y", as.numeric(crossing[row, "DGM.y"]),
               "_c", as.numeric(crossing[row, "DGM.cens"]),
               "_model", as.numeric(crossing[row, "model"]),
               "_modeltype", as.numeric(crossing[row, "model.type"]),
               "_split", as.numeric(crossing[row, "splitdat"]),
               "_tcens", as.numeric(crossing[row, "t.cens"]),
               "_teval", as.numeric(crossing[row, "t.eval"]),
               "_unc", as.numeric(crossing[row, "un.c"]),
               ".rds"))

### Save the calibration model, in order to calculate ICBI, CB50 and CB90 in simulation runs
saveRDS(calib.model.true,
        paste0("data/simulation_true_calibration_model",
               "_b", as.numeric(crossing[row, "coef.sizes"]),
               "_y", as.numeric(crossing[row, "DGM.y"]),
               "_c", as.numeric(crossing[row, "DGM.cens"]),
               "_model", as.numeric(crossing[row, "model"]),
               "_modeltype", as.numeric(crossing[row, "model.type"]),
               "_split", as.numeric(crossing[row, "splitdat"]),
               "_tcens", as.numeric(crossing[row, "t.cens"]),
               "_teval", as.numeric(crossing[row, "t.eval"]),
               "_unc", as.numeric(crossing[row, "un.c"]),
               ".rds"))
print("FINISHED")
