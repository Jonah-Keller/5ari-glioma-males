# CPTAC glioblastoma global TMT proteomics detection panel for seven proteins
# (Wang et al., Cancer Cell 2021; n = 99 treatment-naive glioblastomas; ED7b).
# Output: 03_tissue_plausibility/data_aggregates/cptac/protein_detection_panel.csv
suppressPackageStartupMessages({library(here); library(data.table)})

RAW <- Sys.getenv("CPTAC_RAW", here::here("data", "reference", "cptac"))
OUT <- Sys.getenv("OUT_DIR", here::here("03_tissue_plausibility", "data_aggregates", "cptac"))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

N_GBM <- 99L

PANEL_GENES <- c("ACTB", "AKR1C2", "AKR1C3", "AKR1D1", "HSD11B1", "SRD5A1", "SRD5A3")

gene_map <- fread(file.path(RAW, "00_gene_map.csv"))
prot     <- fread(file.path(RAW, "01_gbm_protein.csv"), colClasses = list(character = "value"))

stopifnot(nrow(gene_map) == length(unique(gene_map$symbol)))
stopifnot(all(PANEL_GENES %in% gene_map$symbol))

detected <- prot[symbol %in% PANEL_GENES & !value %in% c("", "NA"),
                 .(n_detected = uniqueN(sampleId)), by = .(gene = symbol)]
panel <- merge(data.table(gene = PANEL_GENES), detected, by = "gene", all.x = TRUE)
panel[is.na(n_detected), n_detected := 0L]
panel[, `:=`(n_samples = N_GBM,
             pct_detected = round(100 * n_detected / N_GBM, 1))]
setorder(panel, gene)
setcolorder(panel, c("gene", "n_detected", "n_samples", "pct_detected"))

fwrite(panel, file.path(OUT, "protein_detection_panel.csv"))
cat(sprintf("[done] 01_protein_detection.R (%d rows -> %s)\n", nrow(panel), OUT))
