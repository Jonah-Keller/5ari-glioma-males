# Pai et al. 2025 GBM snATAC-seq (GSE286415, n = 6 donors): malignant-nucleus
# Tn5 promoter insertion density for SRD5A1, SRD5A2, SRD5A3, and ACTB
# (Extended Data Fig. 6c).
suppressPackageStartupMessages({
  library(here); library(data.table)
})

REF <- Sys.getenv("PAI_ATAC_REF", here::here("data", "reference", "gse286415_atac"))
FRAG_DIR <- file.path(REF, "frag")
OUT <- Sys.getenv("OUT_DIR", here::here("03_tissue_plausibility", "data_aggregates", "pai2025_snatac"))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

MIN_NUCLEI <- 50L
MIN_FRAGS  <- 5e5
GENES_KEEP <- c("SRD5A1", "SRD5A2", "SRD5A3", "ACTB")

# Barcode-verified mapping between GEO fragment library names and metadata Sample IDs.
LIBMAP <- data.table(
  lib    = c("GBM1C","GBM1M","GBM2C","GBM2M","GBM3A","GBM3B",
             "GBM4C","GBM4M","GBM5A","GBM5B","GBM6C","GBM6M"),
  sample = c("GBM1C","GBM1I","GBM2C","GBM2I","GBM3C","GBM3I",
             "GBM4C","GBM4I","GBM5C","GBM5I","GBM6C","GBM6I"),
  donor  = c("GBM1","GBM1","GBM2","GBM2","GBM3","GBM3",
             "GBM4","GBM4","GBM5","GBM5","GBM6","GBM6"),
  region = c("Core","Margin","Core","Margin","Core","Margin",
             "Core","Margin","Core","Margin","Core","Margin")
)

# Regions and malignant nucleus metadata.
reg <- fread(file.path(REF, "regions.tsv"))
reg <- reg[class == "promoter" & gene %in% GENES_KEEP]
reg[, width_kb := (end - start) / 1000]
setkey(reg, chrom, start, end)

md <- fread(file.path(REF, "GSE286415_allGBM_Metadata_snATACseq.csv.gz"))
setnames(md, 1, "row_id")
md[, barcode := tstrsplit(row_id, "#", fixed = TRUE)[[2]]]
md <- merge(md, LIBMAP, by.x = "Sample", by.y = "sample", all.x = TRUE)
stopifnot(!anyNA(md$lib), uniqueN(md$donor) == 6L)

md <- md[CellType == "GBM" & TumorStatus == "Tumor"]

# Convert fragments to Tn5 insertions and count promoter overlaps per donor.
count_library_insertions <- function(lib_id) {
  f <- file.path(FRAG_DIR, sprintf("%s_loci.bed.gz", lib_id))
  if (!file.exists(f)) stop("missing staged locus fragments for ", lib_id, " at ", f)
  fr  <- fread(f, col.names = c("chrom", "start", "end", "barcode"))
  key <- md[md$lib == lib_id, .(barcode, donor)]
  fr  <- merge(fr, key, by = "barcode")
  ins <- rbind(fr[, .(donor, chrom, pos = start)],
               fr[, .(donor, chrom, pos = end - 1L)])
  ins[, `:=`(s = pos, e = pos)]
  setkey(ins, chrom, s, e)
  ov <- foverlaps(ins, reg, by.x = c("chrom", "s", "e"), type = "within", nomatch = NULL)
  ov[, .(n_ins = .N), by = .(donor, region_id, gene, width_kb)]
}

ins_counts <- rbindlist(lapply(LIBMAP$lib, count_library_insertions))

# Pool Core + Margin per donor and complete zero-count windows.
donor_denom <- md[, .(n_nuclei = .N, tot_frag = sum(as.numeric(nFrags))), by = .(donor)]
promoter_acc <- ins_counts[, .(n_ins = sum(n_ins)), by = .(donor, region_id)]
grid <- CJ(donor = donor_denom$donor, region_id = reg$region_id, unique = TRUE)
promoter_acc <- merge(grid, promoter_acc, by = c("donor", "region_id"), all.x = TRUE)
promoter_acc[is.na(n_ins), n_ins := 0L]
promoter_acc <- merge(promoter_acc, reg[, .(region_id, gene, width_kb)], by = "region_id")
promoter_acc <- merge(promoter_acc, donor_denom, by = "donor")
promoter_acc <- promoter_acc[n_nuclei >= MIN_NUCLEI & tot_frag >= MIN_FRAGS]
promoter_acc[, ins_per_kb_per_Mfrag := n_ins / width_kb / (tot_frag / 1e6)]

promoter_summary <- promoter_acc[, .(donor, gene, n_nuclei,
                                     ins_per_kb_per_Mfrag = round(ins_per_kb_per_Mfrag, 2))]
setorder(promoter_summary, gene, donor)
fwrite(promoter_summary, file.path(OUT, "malignant_promoter_accessibility.csv"))
cat(sprintf("[done] 01_malignant_promoter_accessibility.R (%d rows -> %s)\n", nrow(promoter_summary), OUT))
