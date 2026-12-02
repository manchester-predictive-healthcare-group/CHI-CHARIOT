###
### Simulated data example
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
                                "splitdat" = c(1,2), # Censoring in development or not (1 = Y, 2 = N)
                                "t.cens" = c(1,2), # Stop Cox No/Yes
                                "t.eval" = c(1,2), # Time to evaluate calibration, 0.25 or 0.5
                                "coef.sizes" = c(1), # Coefficients 0.3 or 0.5
                                "un.c" = c(1), # Uneasmured confounding levels
                                "m.valid" = c(250, 500, 1000, 2500)) # validation sample size

### Define list elements to cycle through for b = 0.5
crossing2 <- tidyr::expand_grid("DGM.y" = c(1,2,3), # O-DGM
                                "DGM.cens" = c(1,2,3,4), # C-DGM
                                "model" = c(1,2,3), # Model fitted (SL, ML, flex)
                                "model.type" = c(1), # Model type: cox/flexible parametric/pseudo-values
                                "splitdat" = c(2), # Censoring in development or not
                                "t.cens" = c(2), # Stop Cox No/Yes
                                "t.eval" = c(1), # Time to evaluate calibration, 0.25 or 0.5
                                "coef.sizes" = c(2), # Coefficients 0.3 or 0.5
                                "un.c" = c(1), # Uneasmured confounding levels
                                "m.valid" = c(250, 500, 1000, 2500)) # validation sample size

### Define list elements to cycle through when there is unmeasured confounding
crossing3 <- tidyr::expand_grid("DGM.y" = c(1,2,3), # O-DGM
                                "DGM.cens" = c(1,2,3,4), # C-DGM
                                "model" = c(1,2,3), # Model fitted (SL, ML, flex)
                                "model.type" = c(1), # Model type: cox/flexible parametric/pseudo-values
                                "splitdat" = c(2), # Censoring in development or not
                                "t.cens" = c(2), # Stop Cox No/Yes
                                "t.eval" = c(1), # Time to evaluate calibration, 0.25 or 0.5
                                "coef.sizes" = c(1), # Coefficients 0.3 or 0.5
                                "un.c" = c(2,3,4), # Uneasmured confounding levels
                                "m.valid" = c(250, 500, 1000, 2500)) # validation sample size

### Define list elements to cycle through for flexible parametric or pseudo-value prediction models
crossing4 <- tidyr::expand_grid("DGM.y" = c(1,2,3), # O-DGM
                                "DGM.cens" = c(1,2,3,4), # C-DGM
                                "model" = c(1,2,3), # Model fitted (SL, ML, flex)
                                "model.type" = c(2), # Model type: cox/flexible parametric/pseudo-values
                                "splitdat" = c(2), # Censoring in development or not
                                "t.cens" = c(2), # Stop Cox No/Yes
                                "t.eval" = c(1), # Time to evaluate calibration, 0.25 or 0.5
                                "coef.sizes" = c(1), # Coefficients 0.3 or 0.5
                                "un.c" = c(1), # Uneasmured confounding levels
                                "m.valid" = c(250, 500, 1000, 2500)) # validation sample size

### Combine
crossing <- rbind(crossing1, crossing2, crossing3, crossing4)

### Extract scenario from command line
row <- as.numeric(commandArgs(trailingOnly = T)[1])
print(crossing[row,])

### Define variables that change from scenario to scenario

### Extract sample size for validation dataset
m.valid <- as.numeric(crossing[row, "m.valid"])
print(paste("m.valid = ", m.valid))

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

### Read the reference calibration model for this scenario
calib.model.true <- readRDS(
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
         ".rds")
)

### Run the simulation
sim.out <- run_sim_mc(dat.devel, 
                      t.eval = t.eval, 
                      cumhaz.t = t.eval, 
                      t.cens = t.cens, 
                      model = model, 
                      model.type = model.type, 
                      m.valid = m.valid,
                      nk.valid = 3,
                      n.iter = 1000,
                      calib.model.true = calib.model.true)

### Save object as rds file
saveRDS(sim.out, paste0("data/simulation_small_sample", 
                        "_b", as.numeric(crossing[row, "coef.sizes"]),
                        "_mval", as.numeric(crossing[row, "m.valid"]),
                        "_y", as.numeric(crossing[row, "DGM.y"]),
                        "_c", as.numeric(crossing[row, "DGM.cens"]),
                        "_model", as.numeric(crossing[row, "model"]),
                        "_modeltype", as.numeric(crossing[row, "model.type"]),
                        "_split", as.numeric(crossing[row, "splitdat"]),  
                        "_tcens", as.numeric(crossing[row, "t.cens"]),
                        "_teval", as.numeric(crossing[row, "t.eval"]), 
                        "_unc", as.numeric(crossing[row, "un.c"]), ".rds"))

print("FINISHED")
