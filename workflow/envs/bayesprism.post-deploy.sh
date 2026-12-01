#!/usr/bin/env bash
# run once by snakemake after creating bayesprism.yaml (needs internet access)
# installs the packages not available on conda channels in the required version
set -euo pipefail

Rscript --vanilla - <<'RSCRIPT'
options(timeout = 600)
lib <- .Library

install_source <- function(url, subdir = "") {
  tarball <- tempfile(fileext = ".tar.gz")
  download.file(url, tarball, mode = "wb")
  dir_src <- tempfile()
  untar(tarball, exdir = dir_src)
  path <- file.path(list.files(dir_src, full.names = TRUE)[1], subdir)
  install.packages(path, repos = NULL, type = "source", lib = lib)
}

# NMF 0.28: the url moves to the CRAN archive once a newer version is released
tarball <- tempfile(fileext = ".tar.gz")
ok <- tryCatch(download.file("https://cloud.r-project.org/src/contrib/NMF_0.28.tar.gz",
                             tarball, mode = "wb") == 0,
               error = function(e) FALSE, warning = function(w) FALSE)
if (!ok) {
  download.file("https://cloud.r-project.org/src/contrib/Archive/NMF/NMF_0.28.tar.gz",
                tarball, mode = "wb")
}
install.packages(tarball, repos = NULL, type = "source", lib = lib)

# BayesPrism 2.2.2, pinned commit
install_source(paste0("https://github.com/Danko-Lab/BayesPrism/archive/",
                      "1b693a9660ee4e1cd615c37c72f12ac4ec6dd496.tar.gz"),
               subdir = "BayesPrism")

# install.packages only warns on failure: check explicitly
stopifnot(packageVersion("NMF", lib.loc = lib) == "0.28",
          packageVersion("BayesPrism", lib.loc = lib) == "2.2.2")
suppressPackageStartupMessages(library(BayesPrism))
RSCRIPT
