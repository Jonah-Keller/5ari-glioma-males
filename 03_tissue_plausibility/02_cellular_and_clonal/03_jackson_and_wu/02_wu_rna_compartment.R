# Wu et al. 2025 10x Multiome RNA (GSE274986, n = 6 donors): donor-by-compartment
# pseudobulk cp10k and detection rates for SRD5A1, SRD5A2, and AR (ED8d),
# plus Multiome nucleus labels for 03_wu_atac_accessibility.R.
suppressPackageStartupMessages({
  library(here); library(data.table)
})

INT <- Sys.getenv("WU_INT", here::here("data", "interim", "wu2025"))
OUT <- Sys.getenv("OUT_DIR", here::here("03_tissue_plausibility", "data_aggregates", "wu2025"))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

PANEL_GENES <- c("SRD5A1", "SRD5A2", "AR")
KEEP_COMP   <- c("Malignant", "Astrocyte", "OPC", "Oligodendrocyte", "Myeloid", "Neuron")
MIN_NUC     <- 25L

x     <- readRDS(file.path(INT, "rna_panel.rds"))
panel <- x$panel
meta  <- as.data.table(x$meta)

for (cn in c("CellClass_L1", "Sample", "Patient", "Region", "Platform", "barcode"))
  stopifnot(cn %in% names(meta))

meta <- meta[as.character(Platform) == "Multiome"]
meta[, `:=`(sample_id   = as.character(Sample),
            donor       = as.character(Patient),
            region      = as.character(Region),
            compartment = as.character(CellClass_L1))]

# Donor-by-compartment pseudobulk summary for ED8d.
meta_sub <- meta[compartment %in% KEEP_COMP]
pmm      <- panel[intersect(PANEL_GENES, rownames(panel)), meta_sub$cell, drop = FALSE]

pbl <- rbindlist(lapply(rownames(pmm), function(g) {
  d <- meta_sub[, .(donor, compartment, umi = n_umi_total)]
  d[, cnt := pmm[g, ]]
  d[, .(gene = g, n_nuclei = .N,
        cp10k = 1e4 * sum(cnt) / sum(umi),
        pct_detected = 100 * mean(cnt > 0)),
    by = .(donor, compartment)]
}))
pbl <- pbl[n_nuclei >= MIN_NUC]
setorder(pbl, gene, compartment, donor)
fwrite(pbl, file.path(OUT, "rna_pseudobulk_donor.csv"))

# Multiome nucleus labels joined by 03_wu_atac_accessibility.R.
lab <- meta[, .(cell, sample = sample_id, barcode = as.character(barcode),
                donor, region, compartment, celltype = as.character(CellClass_L2))]
stopifnot(!any(duplicated(lab[, .(sample, barcode)])),
          all(grepl("^[ACGT]+-[0-9]+$", lab$barcode)))
fwrite(lab, file.path(INT, "cell_labels.tsv.gz"), sep = "\t")
cat(sprintf("[done] 02_wu_rna_compartment.R (%d pseudobulk rows, %d labeled nuclei)\n",
            nrow(pbl), nrow(lab)))
