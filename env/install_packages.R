# Bootstrap R packages for the analysis pipeline. Run once per environment.
# Tested with R >= 4.4.
#
# Installs into the default user R library (.libPaths()[1]). To install into an
# isolated project library instead, set PROJECT_R_LIB, e.g.:
#   PROJECT_R_LIB=R_libs Rscript env/install_packages.R

lib <- Sys.getenv("PROJECT_R_LIB", unset = "")
if (nzchar(lib)) {
  dir.create(lib, recursive = TRUE, showWarnings = FALSE)
  lib <- normalizePath(lib)
  .libPaths(c(lib, .libPaths()))
} else {
  lib <- .libPaths()[1]
}
cat("Target R library:", lib, "\n")
cat(".libPaths():\n")
print(.libPaths())

cran_pkgs <- c(
  "here", "data.table", "clubSandwich", "metafor",
  "MatchIt", "cobalt", "FNN", "dplyr", "tidyr", "tibble",
  "ggplot2", "patchwork", "scales", "gtable", "ggrastr", "plot3D",
  "ggtext", "survminer", "svglite", "ragg", "systemfonts", "digest", "cowplot",
  "DBI", "duckdb", "EmpiricalCalibration",
  "readr", "readxl", "httr", "Matrix", "survival", "R.utils",
  "jsonlite", "Seurat", "hdf5r", "coloc"
)

bioc_pkgs <- c(
  "SummarizedExperiment", "limma", "rhdf5", "infercnv"
)

# Install BiocManager if missing; let it auto-select the matching Bioconductor
# release for the active R version (R >= 4.4).
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager",
                   lib = lib,
                   repos = "https://cloud.r-project.org")
}

# CRAN packages: install only those missing from the target library
present_in_lib <- rownames(installed.packages(lib.loc = lib))
need_cran <- setdiff(cran_pkgs, present_in_lib)
if (length(need_cran)) {
  cat("Installing CRAN:", paste(need_cran, collapse = ", "), "\n")
  install.packages(need_cran,
                   lib = lib,
                   repos = "https://cloud.r-project.org")
}

# Bioconductor packages (auto-selects matching Bioconductor release)
present_in_lib <- rownames(installed.packages(lib.loc = lib))
need_bioc <- setdiff(bioc_pkgs, present_in_lib)
if (length(need_bioc)) {
  cat("Installing Bioc:", paste(need_bioc, collapse = ", "), "\n")
  BiocManager::install(need_bioc, ask = FALSE, update = FALSE, lib = lib)
}

cat("All packages installed into:", lib, "\n")
