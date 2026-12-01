# AIM ---------------------------------------------------------------------
# compare the pipeline output on the simulated pseudobulk with the expected
# values saved by 00_simulate_bulk_dataset.R
# 1. cell type fractions
# 2. cell type specific expression
#
# NB the reference and the simulated bulk come from the same cells: this is a
# sanity check of the pipeline, not an estimate of the accuracy on real bulk data
#
# run from the folder analysis/analysis_R45_pixi

# libraries ---------------------------------------------------------------
library(tidyverse)
library(Matrix)
library(pals)
library(scales)

# settings ----------------------------------------------------------------
# names as in config/datasets.yaml and config/config.yaml
dataset <- "testMouse"
reference <- "mouse_ref_01"

dir_data <- "../../data/sample"
dir_results <- file.path("../../results", dataset, reference)
dir_out <- file.path("../../results/validation", dataset, reference)
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

# helpers -----------------------------------------------------------------
# AggregateExpression replaces "_" with "-" in the sample names AND in the cell
# types (e.g. EC_Lym -> EC-Lym), while the metadata table and the pipeline output
# keep the original names
fix_names <- function(x) gsub("_", "-", x)

# read in the data --------------------------------------------------------
# pipeline output
theta <- read_tsv(file.path(dir_results, "theta_fraction.tsv"), show_col_types = FALSE)
theta_cv <- read_tsv(file.path(dir_results, "theta_cv.tsv"), show_col_types = FALSE)
# integer counts (rounded estimates), same values as expression/*_counts.tsv.gz
list_expression <- readRDS(file.path(dir_results, "list_expression.rds"))$integer

# expected values
truth_meta <- read_tsv(file.path(dir_data, "00_meta_sample_mouse_validation.tsv"),
                       show_col_types = FALSE) %>%
  # the mouse metadata uses orig.ident and anno_l0 instead of sample_id and cell_id
  dplyr::rename(sample_id = orig.ident, cell_id = anno_l0) %>%
  mutate(sample = fix_names(sample_id))
# genes x "sample|cell type"
truth_expression <- readRDS(file.path(dir_data, "00_pBulk_sample_mouse_validation.rds"))

# matching checks ---------------------------------------------------------
cell_types <- setdiff(colnames(theta), "sample")
samples <- theta$sample

stopifnot(
  "samples differ between pipeline and expected values" =
    setequal(samples, truth_meta$sample),
  "cell types differ between pipeline and expected values" =
    setequal(cell_types, truth_meta$cell_id),
  "cell types differ between fractions and expression" =
    setequal(cell_types, names(list_expression))
)

# cell type names as in the aggregated matrix -> original names
cell_name_lookup <- setNames(cell_types, fix_names(cell_types))

# genes used by the deconvolution (after the filtering of the pipeline)
genes_used <- rownames(list_expression[[1]])
genes_common <- intersect(genes_used, rownames(truth_expression))
message("genes compared: ", length(genes_common), " / ", length(genes_used))

# 1. cell type fractions --------------------------------------------------
# BayesPrism estimates the fraction of reads and not of cells, therefore the
# expected value to compare against is based on the UMI:
# - prop_umi: from 00_meta_sample_mouse_validation.tsv.
#   UMI of the cell type / total UMI of the sample, counting ALL the genes
# - prop_umi_filtered: calculated here from 00_pBulk_sample_mouse_validation.rds.
#   Same ratio, but both the numerator and the total count ONLY the genes used by
#   the deconvolution, i.e. after the pipeline filtering (gene_groups_remove,
#   exp_cells, gene_biotypes_keep, genes shared with the bulk). It cannot be
#   derived from the metadata table, which has no counts per gene
# - prop_cell: from the metadata table, fraction of cells. Differences here
#   include the cell size effect
# The two UMI fractions differ only if the cell types lose a different share of
# their UMI with the gene filtering (see fraction_gene_set_difference*.tsv)

# UMI per "sample|cell type" restricted to the genes used by the deconvolution
truth_filtered <- tibble(id = colnames(truth_expression),
                         umi = Matrix::colSums(truth_expression[genes_common, ])) %>%
  separate(id, into = c("sample", "cell_id"), sep = "\\|") %>%
  # restore the original cell type names (EC-Lym -> EC_Lym)
  mutate(sample = fix_names(sample),
         cell_id = unname(cell_name_lookup[cell_id])) %>%
  group_by(sample) %>%
  mutate(prop_umi_filtered = umi / sum(umi)) %>%
  ungroup() %>%
  dplyr::rename(umi_filtered = umi)

# difference between the two UMI based expected values
df_gene_set <- truth_meta %>%
  dplyr::select(sample, cell_id, tot_umi, prop_umi) %>%
  left_join(truth_filtered, by = c("sample", "cell_id")) %>%
  mutate(frac_umi_kept = umi_filtered / tot_umi,
         diff_prop = prop_umi_filtered - prop_umi)

stat_gene_set_cell_type <- df_gene_set %>%
  group_by(cell_id) %>%
  summarise(frac_umi_kept = sum(umi_filtered) / sum(tot_umi),
            mean_abs_diff = mean(abs(diff_prop)),
            max_abs_diff = max(abs(diff_prop)),
            .groups = "drop")

message("fraction of UMI kept by the gene filtering: ",
        round(sum(df_gene_set$umi_filtered) / sum(df_gene_set$tot_umi), 3))
print(stat_gene_set_cell_type, n = Inf)

write_tsv(df_gene_set, file.path(dir_out, "fraction_gene_set_difference.tsv"))
write_tsv(stat_gene_set_cell_type,
          file.path(dir_out, "fraction_gene_set_difference_cell_type.tsv"))

estimate <- theta %>%
  pivot_longer(-sample, names_to = "cell_id", values_to = "estimate") %>%
  left_join(theta_cv %>%
              pivot_longer(-sample, names_to = "cell_id", values_to = "cv"),
            by = c("sample", "cell_id"))

# keep all the sample x cell type pairs: cell types absent in a sample are 0
df_prop <- estimate %>%
  left_join(truth_meta %>% dplyr::select(sample, cell_id, n, prop_cell, prop_umi),
            by = c("sample", "cell_id")) %>%
  left_join(truth_filtered %>% dplyr::select(sample, cell_id, prop_umi_filtered),
            by = c("sample", "cell_id")) %>%
  mutate(across(c(n, prop_cell, prop_umi, prop_umi_filtered), ~ replace_na(.x, 0))) %>%
  pivot_longer(c(prop_umi_filtered, prop_umi, prop_cell),
               names_to = "truth_type", values_to = "expected") %>%
  mutate(truth_type = factor(truth_type,
                             levels = c("prop_umi_filtered", "prop_umi", "prop_cell")),
         error = estimate - expected)

# overall
stat_prop_global <- df_prop %>%
  group_by(truth_type) %>%
  summarise(n_obs = n(),
            pearson = cor(expected, estimate),
            spearman = cor(expected, estimate, method = "spearman"),
            rmse = sqrt(mean(error^2)),
            mae = mean(abs(error)),
            bias = mean(error),
            .groups = "drop")

# per cell type
stat_prop_cell_type <- df_prop %>%
  group_by(truth_type, cell_id) %>%
  summarise(n_obs = n(),
            pearson = cor(expected, estimate),
            spearman = cor(expected, estimate, method = "spearman"),
            rmse = sqrt(mean(error^2)),
            mae = mean(abs(error)),
            bias = mean(error),
            .groups = "drop")

# per sample
stat_prop_sample <- df_prop %>%
  group_by(truth_type, sample) %>%
  summarise(n_obs = n(),
            pearson = cor(expected, estimate),
            spearman = cor(expected, estimate, method = "spearman"),
            rmse = sqrt(mean(error^2)),
            mae = mean(abs(error)),
            bias = mean(error),
            .groups = "drop")

print(stat_prop_global)
print(stat_prop_cell_type, n = Inf)

write_tsv(df_prop, file.path(dir_out, "fraction_long.tsv"))
write_tsv(stat_prop_global, file.path(dir_out, "fraction_stat_global.tsv"))
write_tsv(stat_prop_cell_type, file.path(dir_out, "fraction_stat_cell_type.tsv"))
write_tsv(stat_prop_sample, file.path(dir_out, "fraction_stat_sample.tsv"))

# scatter plot, all the cell types together
p_global <- ggplot(df_prop, aes(x = expected, y = estimate, color = cell_id)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
  geom_point() +
  geom_text(data = stat_prop_global, inherit.aes = FALSE,
            aes(label = sprintf("r = %.3f\nRMSE = %.3f", pearson, rmse)),
            x = -Inf, y = Inf, hjust = -0.1, vjust = 1.2) +
  facet_wrap(~truth_type) +
  coord_fixed() +
  theme_bw() +
  theme(strip.background = element_blank()) +
  labs(x = "expected fraction", y = "estimated fraction", color = "cell type")
ggsave(file.path(dir_out, "fraction_scatter_global.pdf"), plot = p_global, width = 13, height = 5)

# scatter plot per cell type, one file per expected value
# type <- "prop_umi"
walk(levels(df_prop$truth_type), function(type) {
  p_cell_type <- df_prop %>%
    filter(truth_type == type) %>%
    ggplot(aes(x = expected, y = estimate)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
    geom_point() +
    geom_text(data = filter(stat_prop_cell_type, truth_type == type),
              inherit.aes = FALSE,
              aes(label = sprintf("r = %.3f\nbias = %.3f", pearson, bias)),
              x = -Inf, y = Inf, hjust = -0.1, vjust = 1.2, size = 3) +
    facet_wrap(~cell_id, scales = "free") +
    theme_bw() +
    theme(strip.background = element_blank()) +
    labs(title = type, x = "expected fraction", y = "estimated fraction")
  ggsave(file.path(dir_out, paste0("fraction_scatter_cell_type_", type, ".pdf")),
         plot = p_cell_type, width = 12, height = 8)
})

# composition per sample, expected and estimated side by side
# define the color palette
color_id <- tableau20(length(unique(df_prop$cell_id)))
names(color_id) <- unique(df_prop$cell_id %>% unlist())

# show_col(color_id)

p_bar <- bind_rows(
  df_prop %>% transmute(sample, cell_id, source = as.character(truth_type), prop = expected),
  estimate %>% transmute(sample, cell_id, source = "estimate", prop = estimate)
) %>%
  mutate(source = factor(source, levels = c("estimate", levels(df_prop$truth_type)))) %>%
  ggplot(aes(x = source, y = prop, fill = cell_id)) +
  geom_col() +
  scale_fill_manual(values = color_id) +
  facet_wrap(~sample, ncol = 5) +
  theme_bw() +
  theme(strip.background = element_blank()) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = NULL, y = "fraction", fill = "cell type")
ggsave(file.path(dir_out, "fraction_barplot_sample.pdf"), plot = p_bar, width = 14, height = 14)

# 2. cell type specific expression ----------------------------------------
# estimated and expected values are both counts, compared per sample x cell type
# on the log2(x + 1) scale. Pairs absent in the simulation have no expected
# profile and are skipped. Pearson on raw counts is driven by the top genes
# cell_type <- "EC_Lym"
stat_expression <- map_dfr(cell_types, function(cell_type) {
  # check the progress
  print(cell_type)
  
  mat <- list_expression[[cell_type]]
  # s <- "CT-1st"
  map_dfr(samples, function(s) {
    # check the progress
    # print(s)
    
    id <- paste(s, fix_names(cell_type), sep = "|")
    if (!id %in% colnames(truth_expression)) return(NULL)

    est <- mat[genes_common, s]
    exp_val <- as.numeric(truth_expression[genes_common, id])
    # drop the genes that are zero in both, they inflate the correlation
    keep <- est > 0 | exp_val > 0
    log_est <- log2(est[keep] + 1)
    log_exp <- log2(exp_val[keep] + 1)

    tibble(sample = s,
           cell_id = cell_type,
           n_genes = sum(keep),
           pearson_log = cor(log_exp, log_est),
           spearman = cor(log_exp, log_est, method = "spearman"),
           rmse_log = sqrt(mean((log_est - log_exp)^2)),
           tot_estimate = sum(est),
           tot_expected = sum(exp_val))
  })
})

# add the number of cells and the expected fraction: rare cell types are
# expected to perform worse
stat_expression <- stat_expression %>%
  left_join(truth_meta %>% select(sample, cell_id, n_cells = n, prop_umi),
            by = c("sample", "cell_id"))

stat_expression_cell_type <- stat_expression %>%
  group_by(cell_id) %>%
  summarise(n_samples = n(),
            across(c(pearson_log, spearman, rmse_log, n_cells), function(x){
              median(x, na.rm = TRUE)
              },
              .names = "median_{.col}"),
            .groups = "drop")

print(stat_expression_cell_type, n = Inf)

write_tsv(stat_expression, file.path(dir_out, "expression_stat_sample_cell_type.tsv"))
write_tsv(stat_expression_cell_type, file.path(dir_out, "expression_stat_cell_type.tsv"))

p_cor <- ggplot(stat_expression, aes(x = reorder(cell_id, pearson_log, FUN = median, na.rm = TRUE),
                                     y = pearson_log)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.6) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = NULL, y = "Pearson r, log2(counts + 1)")
ggsave(file.path(dir_out, "expression_correlation_cell_type.pdf"), plot = p_cor, width = 7, height = 5)

p_cor_cells <- ggplot(stat_expression, aes(x = n_cells, y = pearson_log, color = cell_id)) +
  geom_point() +
  scale_x_log10() +
  theme_bw() +
  labs(x = "number of cells in the simulated sample",
       y = "Pearson r, log2(counts + 1)", color = "cell type")
ggsave(file.path(dir_out, "expression_correlation_vs_n_cells.pdf"), plot = p_cor_cells, width = 8, height = 5)

# gene level scatter, counts summed across the samples where the cell type is present
# cell_type <- "EC_Lym"
df_gene <- map_dfr(cell_types, function(cell_type) {
  present <- stat_expression$sample[stat_expression$cell_id == cell_type]
  ids <- paste(present, fix_names(cell_type), sep = "|")
  tibble(gene = genes_common,
         cell_id = cell_type,
         estimate = rowSums(list_expression[[cell_type]][genes_common, present, drop = FALSE]),
         expected = Matrix::rowSums(truth_expression[genes_common, ids, drop = FALSE]))
})

p_gene <- ggplot(df_gene, aes(x = log2(expected + 1), y = log2(estimate + 1))) +
  geom_point(alpha = 0.1,shape = 1) +
  geom_bin2d(bins = 100) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "red") +
  scale_fill_viridis_c(trans = "log10",option = "turbo") +
  facet_wrap(~cell_id) +
  theme_bw() +
  theme(strip.background = element_blank()) +
  labs(x = "expected, log2(counts + 1)", y = "estimated, log2(counts + 1)", fill = "genes")
ggsave(file.path(dir_out, "expression_scatter_gene.pdf"), plot = p_gene, width = 12, height = 9)
