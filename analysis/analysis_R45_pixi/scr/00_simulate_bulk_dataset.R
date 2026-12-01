# AIM ---------------------------------------------------------------------
# simulate a bulk dataset per sample to test the tool

# libraries ---------------------------------------------------------------
library(tidyverse)
library(Seurat)

# read in the data --------------------------------------------------------
# read in the source human dataset
sobj <- readRDS("/beegfs/scratch/ric.cosr/pedrini.edoardo/project_edoardo/240531_scRNAseq_MSSpinal_Absinta/out/object/analysis_R45_pixi/03_sobj_integrated_cleanup_manualAnnotation_subclusterFiltered_v2.rds")
DimPlot(sobj,group.by = "cell_id")

# read in the source mouse dataset
sobj2 <- readRDS("/beegfs/scratch/ric.cosr/ric.bonanomi/edoardo_pedrini/scRNA_SOD_3rd/out/object/R_analysis_R45_pixi/23b_seurat_obj_cleanup_manualAnnotation_subclusterFiltered_reprocessed_collabAnno_RNAnorm.rds")
DimPlot(sobj2,group.by = "anno_l0")

# wrangling human dataset -------------------------------------------------
# save the meta
full_meta <- sobj@meta.data

# simulate the aggregation per sample and add it
test_full <- AggregateExpression(object = sobj,group.by = "sample_id")$RNA

# save the table
saveRDS(test_full,file = "../../data/sample/00_pBulk_sample_human.rds")

# save also a regular expression table
write_tsv(as.data.frame(test_full) %>% rownames_to_column("gene"),file = "../../data/sample/00_pBulk_sample_human.tsv")

# save also the version to compare the deconvolution result
sobj$test_bayesprism <- paste(full_meta$sample_id,full_meta$cell_id,sep = "|")
# Idents(sobj) <- "sample_id"

# save the expected values per sample
test_full_test <- AggregateExpression(object = sobj,group.by = "test_bayesprism")$RNA
saveRDS(test_full_test,file = "../../data/sample/00_pBulk_sample_human_validation.rds")

# save the expected prop of cell types per sample
test_meta <- full_meta %>%
  group_by(sample_id,cell_id) %>%
  summarise(n = n(),.groups = "drop",
            tot_umi = sum(nCount_RNA)) %>%
  group_by(sample_id) %>%
  mutate(tot = sum(n),
         sum_umi = sum(tot_umi),
         prop_cell = n/tot,
         prop_umi = tot_umi/sum_umi)

# test_meta %>% print(n = 20)
write_tsv(test_meta,file = "../../data/sample/00_meta_sample_human_validation.tsv")


# wrangling mouse dataset -------------------------------------------------
# save the meta
full_meta2 <- sobj2@meta.data

# simulate the aggregation per sample and add it
test_full2 <- AggregateExpression(object = sobj2,group.by = "orig.ident")$RNA

# save the table
saveRDS(test_full2,file = "../../data/sample/00_pBulk_sample_mouse.rds")

# save also a regular expression table
write_tsv(as.data.frame(test_full2) %>% rownames_to_column("gene"),file = "../../data/sample/00_pBulk_sample_mouse.tsv")

# save also the version to compare the deconvolution result
sobj2$test_bayesprism <- paste(full_meta2$orig.ident,full_meta2$anno_l0,sep = "|")
# Idents(sobj) <- "sample_id"

# save the expected values per sample
test_full_test2 <- AggregateExpression(object = sobj2,group.by = "test_bayesprism")$RNA
saveRDS(test_full_test2,file = "../../data/sample/00_pBulk_sample_mouse_validation.rds")

# save the expected prop of cell types per sample
test_meta2 <- full_meta2 %>%
  group_by(orig.ident,anno_l0) %>%
  summarise(n = n(),.groups = "drop",
            tot_umi = sum(nCount_RNA)) %>%
  group_by(orig.ident) %>%
  mutate(tot = sum(n),
         sum_umi = sum(tot_umi),
         prop_cell = n/tot,
         prop_umi = tot_umi/sum_umi)

# test_meta %>% print(n = 20)
write_tsv(test_meta2,file = "../../data/sample/00_meta_sample_mouse_validation.tsv")

