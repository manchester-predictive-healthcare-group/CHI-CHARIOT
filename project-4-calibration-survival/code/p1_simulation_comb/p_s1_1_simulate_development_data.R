###
### The development dataset will be the same across every scenario in the small sample simulation.
### Simulate here and save it
###
rm(list=ls())
setwd("PATH/TO/ROOT")
options(scipen = 999)

### Load functions
source("R/functions.R")
library(survival)

### Set seed. 
### Note the validation datasets will be simulated with a seed dependent on iteration
###
set.seed(505)

### Set m
m <- 1000000

### Define list elements to cycle through
crossing <- tidyr::expand_grid("DGM.y" = c(1,2,3), # O-DGM
                                "DGM.cens" = c(1,2,3,4), # C-DGM
                                "splitdat" = c(1,2), # Censoring in development or not (1 = Y, 2 = N)
                                "coef.sizes" = c(1,2)) # Coefficients 0.3 or 0.5

### Extract scenario from command line
row <- as.numeric(commandArgs(trailingOnly = T)[1])
print(crossing[row,])

### Extract coefficient sizes
coef.size <- as.numeric(crossing[row, "coef.sizes"])
print(paste("coef.size = ", c(0.3, 0.5)[coef.size]))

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

### Input parameters for unmeasured confounding (always zero in development dataset)
b.x4 <- 0
b.cens.x4 <- 0

### Generate baseline data
cov <- data.frame("x1" = rnorm(m, 0, 1),
                  "x2" = rnorm(m, 0, 1),
                  "x3" = rnorm(m, 0, 1),
                  "x4" = rnorm(m, 0, 1))

### Simulate data
print("sim dat")

### Assign split
splitdat <- as.numeric(crossing[row, "splitdat"])

### Assign development and validation datasets
if (splitdat == 1){
  ### Development and validation both have censoring
  dat.devel <- simulate_DGM(m = m, cov = cov,
                            lambda.y = 1, gamma.y = 1, lambda.cens = 1, gamma.cens = 1,
                            b.x1 = b.x1, b.x2 = b.x2, b.x3 = b.x3, b.x2sq = b.x2sq, b.x3log = b.x3log, b.x4 = b.x4,
                            b.cens.x1 = b.cens.x1, b.cens.x2 = b.cens.x2, b.cens.x3 = b.cens.x3, b.cens.x2sq = b.cens.x2sq, b.cens.x3log = b.cens.x3log, b.cens.x4 = b.cens.x4, 
                            seed = 101)
} else if (splitdat == 2){
  ### Development has no censoring
  dat.devel <- simulate_DGM(m = m, cov = cov,
                            lambda.y = 1, gamma.y = 1, lambda.cens = 1, gamma.cens = 1,
                            b.x1 = b.x1, b.x2 = b.x2, b.x3 = b.x3, b.x2sq = b.x2sq, b.x3log = b.x3log, b.x4 = b.x4,
                            b.cens.x1 = b.cens.x1, b.cens.x2 = b.cens.x2, b.cens.x3 = b.cens.x3, b.cens.x2sq = b.cens.x2sq, b.cens.x3log = b.cens.x3log, b.cens.x4 = b.cens.x4, 
                            seed = 101,
                            cens = FALSE)
}

### Save object as rds file
saveRDS(dat.devel, paste("data/df_devel_small_sample",
                         "_b", as.numeric(crossing[row, "coef.sizes"]),
                         "_y", as.numeric(crossing[row, "DGM.y"]),
                         "_c", as.numeric(crossing[row, "DGM.cens"]),
                         "_split", as.numeric(crossing[row, "splitdat"]), ".rds", sep = ""))

print("FINISHED")
