# Assemble within-section Spearman correlations across the 97 E-MTAB-17164
# GBM-Space Visium sections (pooled across donors in 03_spatial_hierarchy.R).
# Output: 03_tissue_plausibility/data_aggregates/emtab17164_gbmspace/per_section_rho.csv
suppressPackageStartupMessages({
  library(dplyr); library(readr)
})

script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
ROOT <- Sys.getenv("EMTAB17164_ROOT",
                   normalizePath(file.path(dirname(script), "..", "..", "..")))
PER_SECTION_DIR <- Sys.getenv("EMTAB17164_OUT", file.path(ROOT, "data", "interim", "emtab17164_per_section"))
OUT  <- Sys.getenv("OUT_DIR", file.path(ROOT, "03_tissue_plausibility", "data_aggregates", "emtab17164_gbmspace"))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

fs <- list.files(PER_SECTION_DIR, pattern = "_rho\\.csv$", full.names = TRUE)
if (!length(fs)) stop("no *_rho.csv in ", PER_SECTION_DIR, " -- run 01 first")
rho <- bind_rows(lapply(fs, read_csv, show_col_types = FALSE))

SDRF <- file.path(ROOT, "data", "spatial", "emtab17164_gbmspace", "E-MTAB-17164.sdrf.txt")
if (!file.exists(SDRF))
  stop("missing ", SDRF)
sdrf <- read_tsv(SDRF, show_col_types = FALSE, name_repair = "minimal")
ddf  <- which(names(sdrf) == "Derived Array Data File")
h5col <- ddf[vapply(ddf, function(i) any(grepl("\\.h5ad$", sdrf[[i]])), logical(1))][1]
meta_sec <- tibble(
  section = sub("\\.h5ad$", "", sdrf[[h5col]]),
  donor   = sdrf$`Characteristics[individual]`) %>% distinct()
stopifnot(nrow(meta_sec) == 97, all(rho$section %in% meta_sec$section))

rho <- rho %>% left_join(meta_sec, by = "section") %>%
  select(section, axis, n, rho, donor)
write_csv(rho %>% arrange(axis, section), file.path(OUT, "per_section_rho.csv"))
cat(sprintf("[done] 02_assemble_section_rho.R (%d sections -> %s)\n", n_distinct(rho$section), OUT))
