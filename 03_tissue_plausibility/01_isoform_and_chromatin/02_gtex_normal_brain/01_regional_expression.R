# GTEx v10 normal-brain isoform expression across 13 brain regions with
# prostate and liver positive controls (Fig. 2a, ED6a, ST11D).
# Output: 03_tissue_plausibility/data_aggregates/gtex_v10/isoform_by_tissue.csv
suppressPackageStartupMessages({library(here); library(data.table)})

IN_DIR <- Sys.getenv("GTEX_IN_DIR", here::here("data", "reference", "gtex_v10"))
OUT    <- Sys.getenv("OUT_DIR", here::here("03_tissue_plausibility", "data_aggregates", "gtex_v10"))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

d <- fread(file.path(IN_DIR, "00_panel_long.csv"))
d <- d[grepl("^brain", tissue) | tissue %in% c("prostate", "liver")]

iso <- d[symbol %in% c("SRD5A1", "SRD5A2", "SRD5A3", "AR"),
         .(n_donors      = .N,
           median_tpm    = round(median(tpm), 3),
           q25           = round(quantile(tpm, .25), 3),
           q75           = round(quantile(tpm, .75), 3),
           max_tpm       = round(max(tpm), 2),
           pct_over_1tpm = round(100 * mean(tpm > 1), 1),
           n_over_1tpm   = sum(tpm > 1)),
         by = .(symbol, tissue)]
iso[, compartment := fifelse(grepl("^brain", tissue), "brain", "non-brain")]
setorder(iso, symbol, -median_tpm)
fwrite(iso, file.path(OUT, "isoform_by_tissue.csv"))
cat(sprintf("[done] 01_regional_expression.R (%d rows -> %s)\n", nrow(iso), OUT))
