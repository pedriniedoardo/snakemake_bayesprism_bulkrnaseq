# BayesPrism deconvolution of bulk RNA-seq (draft)

Adapted from the BayesPrism rules of `260216_visium_brain_absinta/analysis/analysis_R45_pixi`.

## Steps (per dataset x reference)
1. `runBayesPrism00`: gene harmonisation and filtering, `new.prism`
2. `runBayesPrism01`: `run.prism`
3. `runBayesPrism02`: fractions, CV, cell type specific expression

## Setup
- `config/datasets.tsv`: one row per cohort (`dataset`, `counts`). Each matrix is raw counts,
  genes x samples, tsv/csv(.gz), gene id in the first column and no other annotation columns.
  All samples of a matrix are run together.
- `config/config.yaml`: gene id type, references, filtering options.
  The defaults (human, MS brain snRNA-seq reference) come from the reference project: check them.
- R packages come from the reference project's pixi env and renv library (`conda_env`, `renv_project`).

## Run (from this folder)
```bash
conda activate env_snakemake9
snakemake -n     # dry run
snakemake        # SLURM, using profiles/default
```

## Outputs: `results/{dataset}/{reference}/`
- `theta_fraction.tsv`, `theta_cv.tsv`: samples x cell types
- `list_expression.rds`: per cell type genes x samples matrices (`expected`, `integer`)
- `expression/*_counts.tsv.gz`: integer matrices
- `008_BPres.rds`: full BayesPrism object
