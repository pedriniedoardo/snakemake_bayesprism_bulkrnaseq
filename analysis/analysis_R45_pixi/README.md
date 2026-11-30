# R 4.5 + pixi + renv template

Base environment for R 4.5 analyses on the cluster (conda-forge via pixi, packages via renv).

## Use for a new project
```
cp -r R45_pixi_renv_template/. /path/to/new_project/    # note the trailing /.
cd /path/to/new_project
# edit name in pixi.toml
pixi install                      # rebuilds env from pixi.lock
pixi run R                        # run from project root so .Rprofile activates renv
renv::init(bioconductor = TRUE)   # or renv::restore() if you copy a renv.lock
```
Don't copy `.pixi/` or `renv/library/` between projects (absolute paths).

## What is in it
- `pixi.toml` / `pixi.lock`: R 4.5.2, compilers, system libs (gdal, hdf5, arrow, cairo/fontconfig via `expat`, ...).
- `.R/Makevars`: compile flags (freetype2 + cairo includes), loaded via `R_MAKEVARS_USER`.
- `.Rprofile`, `renv/activate.R`, `renv/settings.json`: renv bootstrap (Bioconductor 3.22).

## Notes
- `expat` was added so `gdtools >= 0.5.2` (fontconfig/cairo-ft) builds from source.
- `freetype` + `fontconfig` were added (2026-11-16) so `systemfonts` 1.3.3 builds from source (needs `ft2build.h`); `renv.lock` records systemfonts 1.3.3.
- Avoid a bare `pixi update`: it can bump libstdcxx/cairo/r-base and break compiled packages in the renv cache (fix: `renv::rebuild()`).
- Back up `pixi.toml` and `pixi.lock` before changing the env.
- Source: 261030_BulkRNAseq_MG_Aletta/analysis/analysis_R45_pixi (2026-11-02).
