# run_all_rmds.R
# Knits all .Rmd files in a specified directory

# Set wd
setwd("PATH/TO/ROOT")
getwd()

# ---- Locate pandoc
Sys.setenv(RSTUDIO_PANDOC="/opt/gridware/apps/binapps/rstudio/0.98.1103/bin/pandoc")

# ---- Run Rmds ----
rmarkdown::render("code/p5_summaries/p1.3_present_main_small.Rmd", envir = new.env())
rmarkdown::render("code/p5_summaries/p1.3_present_main_small_compressed.Rmd", envir = new.env())
rmarkdown::render("code/p5_summaries/p1.4_present_main_large.Rmd", envir = new.env())
rmarkdown::render("code/p5_summaries/p1.4_present_main_large_compressed.Rmd", envir = new.env())
rmarkdown::render("code/p5_summaries/p2.3_present_extended_small.Rmd", envir = new.env())
rmarkdown::render("code/p5_summaries/p2.3_present_extended_small_compressed.Rmd", envir = new.env())
rmarkdown::render("code/p5_summaries/p2.4_present_extended_large.Rmd", envir = new.env())
rmarkdown::render("code/p5_summaries/p2.4_present_extended_large_compressed.Rmd", envir = new.env())
rmarkdown::render("code/p5_summaries/p3_present_comparison_figures.Rmd", envir = new.env())
rmarkdown::render("code/p5_summaries/p3_present_comparison_figures_compressed.Rmd", envir = new.env())