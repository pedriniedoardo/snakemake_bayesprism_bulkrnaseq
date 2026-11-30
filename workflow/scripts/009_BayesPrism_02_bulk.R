# AIM ---------------------------------------------------------------------
# extract fractions and cell type specific expression

# logging -----------------------------------------------------------------
log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con, type = "output")
sink(log_con, type = "message")

# renv integration --------------------------------------------------------
Sys.setenv(RENV_PROJECT = snakemake@params$renv_project)
source(file.path(snakemake@params$renv_project, "renv/activate.R"))

library(BayesPrism)

bp_results <- readRDS(snakemake@input$BPres)

write_tab <- function(mat, file, id) {
  df <- data.frame(rownames(mat), mat, check.names = FALSE)
  colnames(df)[1] <- id
  write.table(df, file, sep = "\t", quote = FALSE, row.names = FALSE)
}

# fractions (samples x cell types) ----------------------------------------
theta <- get.fraction(bp = bp_results, which.theta = "final", state.or.type = "type")
write_tab(theta, snakemake@output$theta, "sample")
write_tab(bp_results@posterior.theta_f@theta.cv, snakemake@output$theta_cv, "sample")

# cell type specific expression (genes x samples) -------------------------
cell_types <- colnames(theta)
list_expected <- setNames(lapply(cell_types, function(x) {
  t(get.exp(bp = bp_results, state.or.type = "type", cell.name = x))
}), cell_types)

# rounded integers for DESeq2, no further normalisation
# https://github.com/Danko-Lab/BayesPrism/issues/121
list_integer <- lapply(list_expected, function(x) {
  x <- round(x)
  storage.mode(x) <- "integer"
  x
})

saveRDS(list(expected = list_expected, integer = list_integer), snakemake@output$expression)

dir_expression <- snakemake@output$dir_expression
dir.create(dir_expression, recursive = TRUE, showWarnings = FALSE)
file_names <- make.unique(gsub("[^A-Za-z0-9_.-]+", "_", cell_types))
for (i in seq_along(cell_types)) {
  con <- gzfile(file.path(dir_expression, paste0(file_names[i], "_counts.tsv.gz")), "w")
  write_tab(list_integer[[i]], con, "gene")
  close(con)
}
sessionInfo()
