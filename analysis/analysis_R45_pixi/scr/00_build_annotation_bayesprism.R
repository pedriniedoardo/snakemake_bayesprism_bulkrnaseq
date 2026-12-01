# AIM ---------------------------------------------------------------------
# this interective script also serve as template to generate the LUT_input: LUT_genes_GRCh38_AH119325.rds

# renv integration --------------------------------------------------------
# to load the packages
# source(".Rprofile")

# libraries ---------------------------------------------------------------
library(Seurat)
library(tidyverse)
library(AnnotationHub)

# -------------------------------------------------------------------------
# pull the human gene annotation
ah <- AnnotationHub()

# unique(ah$species) %>% unique() %>% str_subset(pattern = "usc")
human_ens <- query(ah, c("Homo sapiens", "EnsDb"))
human_ens <- human_ens[["AH119325"]]

LUT_genes_human <- genes(human_ens, return.type = "data.frame")  %>%
  dplyr::select(gene_id, gene_name, entrezid, gene_biotype)

# save the object for future usage
saveRDS(LUT_genes_human,"../../data//LUT_genes_GRCh38_AH119325.rds")

# do the same for the mouse annotation
mouse_ens <- query(ah, c("Mus musculus", "EnsDb"))
mouse_ens <- mouse_ens[["AH119358"]]

LUT_genes_mouse <- genes(mouse_ens, return.type = "data.frame")  %>%
  dplyr::select(gene_id, gene_name, entrezid, gene_biotype)

# save the object for future usage
saveRDS(LUT_genes_mouse,"../../data//LUT_genes_GRCm39_AH119358.rds")
