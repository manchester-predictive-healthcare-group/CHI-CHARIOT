# run_all_rmds.R
# Knits all .Rmd files in a specified directory

# Set wd
setwd("PATH/TO/ROOT")
getwd()

# ---- Locate pandoc
Sys.setenv(RSTUDIO_PANDOC="/opt/gridware/apps/binapps/rstudio/0.98.1103/bin/pandoc")

# ---- Run Rmds ----
source("code/p5_summaries/p1.1_prepare_main_large.R")
source("code/p5_summaries/p1.2_prepare_main_small.R")
source("code/p5_summaries/p2.1_prepare_extended_large.R")
source("code/p5_summaries/p2.2_prepare_extended_small.R")
source("code/p5_summaries/p3_prepare_comparison_figures.R")
