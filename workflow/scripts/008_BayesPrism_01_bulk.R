# AIM ---------------------------------------------------------------------
# run the deconvolution

# logging -----------------------------------------------------------------
log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con, type = "output")
sink(log_con, type = "message")

# renv integration --------------------------------------------------------
Sys.setenv(RENV_PROJECT = snakemake@params$renv_project)
source(file.path(snakemake@params$renv_project, "renv/activate.R"))

library(BayesPrism)

my_prism <- readRDS(snakemake@input$myPrism)
bp_results <- run.prism(prism = my_prism, n.cores = snakemake@threads)

saveRDS(bp_results, snakemake@output$BPres)
sessionInfo()
