# Wu et al. 2025 10x Multiome ATAC (GSE274986, n = 6 donors): malignant-nucleus
# promoter accessibility (cp10k) for SRD5A1, SRD5A2, SRD5A3, and ACTB (ED6c).
# Output: 03_tissue_plausibility/data_aggregates/wu2025/atac_malignant_promoter.csv
suppressPackageStartupMessages({
  library(here); library(data.table)
})

INT <- Sys.getenv("WU_INT", here::here("data", "interim", "wu2025"))
MM  <- file.path(INT, "multiome")
OUT <- Sys.getenv("OUT_DIR", here::here("03_tissue_plausibility", "data_aggregates", "wu2025"))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

LOCI    <- c("SRD5A1", "SRD5A2", "SRD5A3", "ACTB")
MIN_NUC <- 25L

labs <- fread(file.path(INT, "cell_labels.tsv.gz"), colClasses = "character")
stopifnot(all(c("sample", "barcode", "donor", "compartment") %in% names(labs)))
labs <- labs[compartment == "Malignant"]
labs[, donor := as.character(donor)]
setkey(labs, sample, barcode)

samples <- sort(unique(sub("_rows\\.tsv\\.gz$", "",
                           basename(Sys.glob(file.path(MM, "*_rows.tsv.gz"))))))
stopifnot(length(samples) > 0)

acc <- list(); denoms <- list()
for (smp in samples) {
  rows <- fread(file.path(MM, paste0(smp, "_rows.tsv.gz")),
                col.names = c("row", "gene", "class", "chr", "start", "end"))
  rows <- rows[class == "peak_promoter" & gene %in% LOCI]
  tot  <- fread(file.path(MM, paste0(smp, "_totals.tsv.gz")))
  bcs  <- fread(file.path(MM, paste0(smp, "_barcodes.tsv.gz")), header = FALSE)$V1
  ent  <- fread(file.path(MM, paste0(smp, "_targets.tsv.gz")),
                col.names = c("row", "col", "value"))
  stopifnot(length(bcs) == nrow(tot))
  tot[, barcode := bcs[cell_index]]

  cells <- merge(tot, labs[sample == smp, .(barcode, donor)], by = "barcode")
  cells <- cells[n_count_peak > 0]
  if (!nrow(cells)) next

  denoms[[smp]] <- cells[, .(n_nuclei = .N, peak_total = sum(n_count_peak)), by = donor]

  if (nrow(rows)) {
    e <- merge(ent, rows[, .(row, gene, class)], by = "row", allow.cartesian = TRUE)
    e <- e[, .(count = sum(value)), by = .(col, gene, class)]
    e[, barcode := bcs[col]]
    e <- merge(e, cells[, .(barcode, donor)], by = "barcode")
    acc[[smp]] <- e[, .(locus_count = sum(count)), by = .(donor, gene, class)]
  }
}

den_d <- rbindlist(denoms)[, .(n_nuclei = sum(n_nuclei), peak_total = sum(peak_total)), by = donor]
num_d <- if (length(acc)) rbindlist(acc)[, .(locus_count = sum(locus_count)), by = .(donor, gene, class)] else
  data.table(donor = character(), gene = character(), class = character(), locus_count = numeric())

grid <- CJ(donor = den_d$donor, gene = LOCI, class = "peak_promoter", unique = TRUE)
pb <- merge(grid, den_d, by = "donor")
pb <- merge(pb, num_d, by = c("donor", "gene", "class"), all.x = TRUE)
pb[is.na(locus_count), locus_count := 0]
pb <- pb[n_nuclei >= MIN_NUC]
pb[, malignant_cp10k := 1e4 * locus_count / peak_total]

out <- pb[, .(donor, gene, malignant_cp10k)]
setorder(out, donor, gene)
fwrite(out, file.path(OUT, "atac_malignant_promoter.csv"))
cat(sprintf("[done] 03_wu_atac_accessibility.R (%d rows -> %s)\n", nrow(out), OUT))
