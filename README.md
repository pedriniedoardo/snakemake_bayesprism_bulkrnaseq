# BayesPrism deconvolution of bulk RNA-seq (draft)

Adapted from the BayesPrism rules of `260216_visium_brain_absinta/analysis/analysis_R45_pixi`.

## Steps (per dataset x reference)
1. `runBayesPrism00`: gene harmonisation and filtering, `new.prism`
2. `runBayesPrism01`: `run.prism`
3. `runBayesPrism02`: fractions, CV, cell type specific expression

## Configuration files

| File | Content |
|---|---|
| `config/datasets.yaml` | bulk count matrices to deconvolve |
| `config/config.yaml` | references, organism, gene annotation, gene filtering, output folder |
| `config/templates/{human,mouse}/` | ready-made versions of the two files above (not read by the pipeline) |
| `profiles/default/config.v8+.yaml` | SLURM settings and resources |

## Input datasets (`config/datasets.yaml`)
```yaml
datasets:
  cohort1: "data/cohort1_raw_counts.tsv"
  cohort2: "data/cohort2_raw_counts.tsv.gz"
```
- One line per **count matrix**, not per sample. Samples of the same cohort are columns of the same matrix,
  and are run together.
- Indent with spaces. Dataset names: letters, numbers, `_`, `.`, `-`. Start them with a letter.
- Names must be unique: a repeated name can silently replace the earlier path.
- Matrix: raw counts, genes x samples, `.tsv` or `.csv` (optionally `.gz`). Gene id in the first column,
  every other column is a sample (remove other annotation columns). At least 2 samples, with unique names.
- Relative paths are relative to the repository folder, where `snakemake` is run.

## References (`config/config.yaml`)
```yaml
references:
  l2:                          # reference name, used in the output path
    sce: "/path/to/seurat_reference.rds"
    assay: "RNA"               # assay with the raw counts
    col_type: "cell_id"        # metadata column with the cell type labels
    col_state: "cell_id"       # cell state labels (same as col_type if no substates)
    key: null                  # malignant cell type label, for tumour data only
```
- `sce`: Seurat object saved with `saveRDS`. The `counts` layer of `assay` must contain raw counts.
  Set `assay` explicitly: the default assay of the object (e.g. `SCT`) is not used.
- `col_type` and `col_state`: metadata columns, without missing values. Labels in `col_type` become the
  columns of `theta_fraction.tsv`.

## Changing organism
The organism settings are **global**: all datasets and references of a run must come from the same organism.

### Checklist
| File | Field | Human | Mouse |
|---|---|---|---|
| `datasets.yaml` | `datasets` | human matrices only | mouse matrices only |
| `config.yaml` | `species` | `"hs"` | `"mm"` |
| `config.yaml` | `LUT_input` | human gene annotation | mouse gene annotation |
| `config.yaml` | `gene_groups_remove` | with `"MALAT1"` | without `"MALAT1"` |
| `config.yaml` | `references` | human reference | mouse reference |

Also check that `gene_id_type` matches your bulk matrices, and that `assay`, `col_type`, `col_state`
and `key` match your reference object.

### Ready-made versions
Complete human and mouse versions of both files are in `config/templates/`:
```
config/templates/human/{config.yaml,datasets.yaml}
config/templates/mouse/{config.yaml,datasets.yaml}
```
The pipeline reads only `config/config.yaml` and `config/datasets.yaml`: copy the version to use over them.
This **overwrites the active files**: save your own changes first, and do it only when no run is active.
```bash
cp config/templates/human/*.yaml config/    # or: config/templates/mouse/*.yaml
snakemake -n -p
```
The templates point to the pseudobulk test data and their references (`human_ref_01`, `mouse_ref_01`).
For a new project, edit the dataset and reference entries after copying.

The blocks below are the complete files, with generic paths: replace the paths in `LUT_input`, `sce`
and `datasets`, the `<cell_type_column>` and `<cell_state_column>` placeholders, and the names with your own.

### Human
`config/config.yaml`
```yaml
# human configuration (see "Changing organism" in README.md)
# the bulk count matrices are listed in config/datasets.yaml

# ======================================================================
# == organism settings: all of them must refer to the same organism ==
# ======================================================================

# gene id used in the bulk matrices: "symbol" or "ensembl" (depends on the matrices)
gene_id_type: "symbol"
species: "hs"                    # "hs" or "mm"
# gene annotation table (data.frame with gene_id, gene_name, gene_biotype)
LUT_input: "/path/to/human_gene_annotation.rds"
# gene groups removed before the deconvolution
# human: "MALAT1" is included in the list
# remove "chrX"/"chrY" from the list (keep the genes) only if sex is matched between reference and bulk
gene_groups_remove: ["Rb", "Mrp", "other_Rb", "chrM", "MALAT1", "chrX", "chrY"]

# sc/snRNA-seq references: every dataset is run against every entry
references:
  human_ref_01:                       # reference name, used in the output path
    sce: "/path/to/human_reference.rds"
    assay: "RNA"               # assay with the raw counts
    col_type: "<cell_type_column>"    # cell type labels
    col_state: "<cell_state_column>"  # cell state labels (same as col_type if no substates)
    key: null                  # malignant cell type label, for tumour data only

# ======================================================================
# == settings that do not depend on the organism ==
# ======================================================================
exp_cells: 5
gene_biotypes_keep: ["protein_coding", "IG_C_gene", "TR_C_gene", "TR_J_gene"]
dir_output: "results/"
```
`config/datasets.yaml`
```yaml
# input bulk count matrices (human only)
# one line per count matrix (NOT per sample); use a unique name for each.
# matrix: raw counts, gene id in the first column, one column per sample (at least 2).
# more samples of the same cohort go in the same matrix as extra columns.
datasets:
  human_cohort: "/path/to/human_raw_counts.tsv"
  # <dataset_name>: "<path/to/raw_counts.tsv>"
```

### Mouse
`config/config.yaml`
```yaml
# mouse configuration (see "Changing organism" in README.md)
# the bulk count matrices are listed in config/datasets.yaml

# ======================================================================
# == organism settings: all of them must refer to the same organism ==
# ======================================================================

# gene id used in the bulk matrices: "symbol" or "ensembl" (depends on the matrices)
gene_id_type: "symbol"
species: "mm"                    # "hs" or "mm"
# gene annotation table (data.frame with gene_id, gene_name, gene_biotype)
LUT_input: "/path/to/mouse_gene_annotation.rds"
# gene groups removed before the deconvolution
# mouse: "MALAT1" must NOT be in the list (https://github.com/Danko-Lab/BayesPrism/issues/89)
# remove "chrX"/"chrY" from the list (keep the genes) only if sex is matched between reference and bulk
gene_groups_remove: ["Rb", "Mrp", "other_Rb", "chrM", "chrX", "chrY"]

# sc/snRNA-seq references: every dataset is run against every entry
references:
  mouse_ref_01:                       # reference name, used in the output path
    sce: "/path/to/mouse_reference.rds"
    assay: "RNA"               # assay with the raw counts
    col_type: "<cell_type_column>"    # cell type labels
    col_state: "<cell_state_column>"  # cell state labels (same as col_type if no substates)
    key: null                  # malignant cell type label, for tumour data only

# ======================================================================
# == settings that do not depend on the organism ==
# ======================================================================
exp_cells: 5
gene_biotypes_keep: ["protein_coding", "IG_C_gene", "TR_C_gene", "TR_J_gene"]
dir_output: "results/"
```
`config/datasets.yaml`
```yaml
# input bulk count matrices (mouse only)
# one line per count matrix (NOT per sample); use a unique name for each.
# matrix: raw counts, gene id in the first column, one column per sample (at least 2).
# more samples of the same cohort go in the same matrix as extra columns.
datasets:
  mouse_cohort: "/path/to/mouse_raw_counts.tsv"
  # <dataset_name>: "<path/to/raw_counts.tsv>"
```

### Notes on gene filtering
- **`MALAT1`**: include it for human, leave it out for mouse. The mouse gene list of the installed
  BayesPrism has no `MALAT1` group and no `Malat1` entry, so the mouse list does not remove `Malat1`.
  See also https://github.com/Danko-Lab/BayesPrism/issues/89
- **`chrX`, `chrY`**: listing them removes these genes. Take them out of the list (i.e. keep the genes)
  only if sex is matched between reference and bulk.

### Notes on gene ids
- The reference must use gene **symbols** that are compatible with the annotation in `LUT_input`.
  Genes whose symbol is not in the table with a biotype in `gene_biotypes_keep` are dropped.
- With `gene_id_type: "ensembl"` only the bulk ids are converted to symbols (using `LUT_input`).
  Ensembl version suffixes are removed.
- Annotation tables are created with `analysis/analysis_R45_pixi/scr/00_build_annotation_bayesprism.R`
  (run from `analysis/analysis_R45_pixi/`). `data/` is not tracked by git.

### Verify the setup
1. Dry run (`snakemake -n -p`): check that the datasets, reference names, reference object and annotation
   listed are the expected ones. It does **not** check `species`, `gene_groups_remove`, the metadata
   columns, or whether the gene names match.
2. After step 00, check the number of retained and shared genes:
   ```bash
   grep -E 'bulk genes|reference matrix|genes shared' logs/<dataset>/<reference>/runBayesPrism00.log
   ```
   Step 00 stops if fewer than 1000 genes are shared between the filtered reference and the bulk matrix.
   Passing this check does not guarantee that all settings are right.

## Multiple references
Add one entry per reference under `references:`, each with a **unique name** (letters, numbers, `_`, `.`, `-`).
Every entry needs all five fields. Example with two resolutions of the same object:
```yaml
references:
  l1:
    sce: "/path/to/seurat_reference.rds"
    assay: "RNA"
    col_type: "cell_id"
    col_state: "cell_id"
    key: null
  l2:
    sce: "/path/to/seurat_reference.rds"
    assay: "RNA"
    col_type: "cell_id_subcluster"    # example column name
    col_state: "cell_id_subcluster"
    key: null
```
To keep broad cell types and estimate them with finer states, BayesPrism also allows
`col_type` (broad labels) and `col_state` (fine labels) in a single entry.

- **Every dataset is run against every reference**: 2 datasets x 2 references = 4 runs.
  There is no option to pair a dataset with a specific reference.
- Results are kept apart in `results/<dataset>/<reference>/`.
- All references share `species`, `LUT_input`, `gene_groups_remove`, `exp_cells` and `gene_biotypes_keep`,
  so human and mouse references cannot be in the same run.

## Switching between projects or organisms
- Edit both `config.yaml` and `datasets.yaml`, and comment out the datasets that do not belong to the run.
- Use dataset and reference names that identify the data (e.g. `mouse_l2`). If a dataset is run again
  with different settings under the same dataset and reference names, the output paths are the same and
  **previous results can be overwritten**. Alternatively, change `dir_output`.
- Do not edit the configuration or workflow files while a run is active: SLURM jobs read them when they start.

## Environment
`r-seurat` is needed to read reference objects containing Seurat specific classes (e.g. an `SCT` assay).

R packages: conda env `workflow/envs/bayesprism.yaml`, created by snakemake on first run.
`bayesprism.post-deploy.sh` then installs NMF 0.28 (CRAN) and BayesPrism 2.2.2 (GitHub, pinned commit),
so internet access is needed at env creation. The pipeline does not use the pixi/renv library.

## Run (from this folder)
```bash
conda activate env_snakemake9
snakemake -n -p                      # dry run
snakemake --conda-create-envs-only   # build the env (from a node with internet)
snakemake -p                         # SLURM, using profiles/default (default target: decon)
```
- Add `--slurm-keep-successful-logs` to keep the SLURM logs of successful jobs (`.snakemake/slurm_logs/`).
- Add `--verbose` to print the `sbatch` call.
- R logs: `logs/<dataset>/<reference>/`.

## Resources
- **Cores of `runBayesPrism01`**: one per bulk sample, up to 70. They are computed from the header of each
  matrix (`count_samples()` in `workflow/rules/BayesPrism.smk`). Do not add `runBayesPrism01` to
  `set-threads` in the profile, as it would override this.
- Dry runs can show fewer threads than are submitted: add `--cores 100` to the dry run.
- **Other threads**: `set-threads` in the profile.
- **Memory**: `set-resources` in the profile, `min(64000 * attempt, 250000)` MB. With `retries: 3`
  in each rule. Jobs are retried after any failure, not only when they run out of memory.
  **Caveat (observed with the SLURM executor):** the step is first retried inside the same SLURM job,
  where the logged `mem_mb` increases but the SLURM allocation does not. Only a newly submitted job gets
  more memory, and it retries internally too. Check the allocation with `sacct`.
- Check a submitted job:
  ```bash
  scontrol show job <jobid>                                       # requested resources
  sacct -j <jobid> -o JobID,State,ReqCPUS,AllocCPUS,ReqMem,MaxRSS,Elapsed
  ```

## Outputs: `results/{dataset}/{reference}/`
- `theta_fraction.tsv`, `theta_cv.tsv`: samples x cell types. Fractions refer to the share of
  reads/UMIs of each cell type, not to the share of cells.
- `list_expression.rds`: per cell type genes x samples matrices (`expected`, `integer`)
- `expression/*_counts.tsv.gz`: integer matrices
- `008_BPres.rds`: full BayesPrism object

## Test with pseudobulk data
`analysis/analysis_R45_pixi/scr/00_simulate_bulk_dataset.R` builds human and mouse pseudobulk matrices
and the expected values from single-cell objects.
- Compare `theta_fraction.tsv` with `prop_umi` (not `prop_cell`).
- `AggregateExpression` replaces `_` with `-` in names (e.g. sample `SOD_3rd_1`, cell type `EC_Lym`):
  harmonise sample and cell type names before comparing.
- If the same cells are used for the pseudobulk and the reference, the test is a proof of principle only:
  accuracy is expected to be optimistic compared with independent data.
