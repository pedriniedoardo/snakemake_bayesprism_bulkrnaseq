# AIM ---------------------------------------------------------------------
# build the prism object from a bulk count matrix and a sc/sn reference

# logging -----------------------------------------------------------------
log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con, type = "output")
sink(log_con, type = "message")

# renv integration --------------------------------------------------------
Sys.setenv(RENV_PROJECT = snakemake@params$renv_project)
source(file.path(snakemake@params$renv_project, "renv/activate.R"))

# libraries ---------------------------------------------------------------
library(SeuratObject)
library(BayesPrism)
library(Matrix)

ref <- snakemake@params$ref
gene_id_type <- match.arg(snakemake@params$gene_id_type, c("symbol", "ensembl"))
LUT <- readRDS(snakemake@input$LUT)[, c("gene_id", "gene_name", "gene_biotype")]

# bulk counts -------------------------------------------------------------
# tsv/csv (optionally gzipped): first column = gene id, other columns = samples
# extra annotation columns (e.g. from featureCounts) must be removed beforehand
file_counts <- snakemake@input$counts
sep <- if (grepl("\\.csv(\\.gz)?$", file_counts)) "," else "\t"
tab <- read.table(file_counts, sep = sep, header = TRUE, check.names = FALSE,
                  comment.char = "#", quote = "\"")
if (!all(vapply(tab[-1], is.numeric, logical(1)))) {
  stop("all columns after the first one must be numeric sample counts")
}
genes <- as.character(tab[[1]])
bulk <- as.matrix(tab[-1])

if (ncol(bulk) < 2) stop("at least 2 bulk samples are required")
if (anyDuplicated(colnames(bulk))) stop("duplicated sample names")
if (anyNA(bulk) || any(bulk < 0)) stop("counts contain NA or negative values")
if (max(bulk) < 100) stop("values look normalised/log-transformed: raw counts are required")
if (any(bulk != round(bulk))) {
  message("non-integer values (e.g. salmon estimated counts): rounding")
  bulk <- round(bulk)
}

# convert Ensembl ids to symbols, to match the reference
if (gene_id_type == "ensembl") {
  genes <- LUT$gene_name[match(sub("\\.[0-9]+$", "", genes), LUT$gene_id)]
}
keep <- !is.na(genes) & genes != ""
message("bulk genes with a symbol: ", sum(keep), " / ", length(keep))
# collapse duplicated symbols by summing the counts
bulk <- rowsum(bulk[keep, , drop = FALSE], group = genes[keep])
bk.dat <- t(bulk)
message("bulk matrix (samples x genes): ", paste(dim(bk.dat), collapse = " x "))

# reference ---------------------------------------------------------------
seurat_ref <- readRDS(snakemake@input$sce)
missing_cols <- setdiff(c(ref$col_type, ref$col_state), colnames(seurat_ref@meta.data))
if (length(missing_cols) > 0) {
  stop("columns not in the reference metadata: ", paste(missing_cols, collapse = ", "))
}
cell_types <- as.character(seurat_ref@meta.data[[ref$col_type]])
cell_states <- as.character(seurat_ref@meta.data[[ref$col_state]])
if (anyNA(cell_types) || anyNA(cell_states)) stop("NA in the reference cell labels")

# sparse input is supported: https://github.com/Danko-Lab/BayesPrism/issues/58
sc.dat <- t(GetAssayData(seurat_ref, assay = ref$assay, layer = "counts"))
rm(seurat_ref); invisible(gc())
message("reference matrix (cells x genes): ", paste(dim(sc.dat), collapse = " x "))
print(table(cell_types))

# gene filtering ----------------------------------------------------------
sc.dat.filtered <- cleanup.genes(input = sc.dat,
                                 input.type = "count.matrix",
                                 species = snakemake@params$species,
                                 gene.group = unlist(snakemake@params$gene_groups_remove),
                                 exp.cells = snakemake@params$exp_cells)

genes_biotype <- LUT$gene_name[LUT$gene_biotype %in% unlist(snakemake@params$gene_biotypes_keep)]
sc.dat.filtered <- sc.dat.filtered[, colnames(sc.dat.filtered) %in% genes_biotype]

n_common <- length(intersect(colnames(sc.dat.filtered), colnames(bk.dat)))
message("genes shared by filtered reference and bulk: ", n_common)
if (n_common < 1000) stop("fewer than 1000 shared genes: check gene_id_type, species and LUT")

# prism object ------------------------------------------------------------
my_prism <- new.prism(reference = sc.dat.filtered,
                      mixture = bk.dat,
                      input.type = "count.matrix",
                      cell.type.labels = cell_types,
                      cell.state.labels = cell_states,
                      key = ref$key)

saveRDS(my_prism, snakemake@output$myPrism)
sessionInfo()
