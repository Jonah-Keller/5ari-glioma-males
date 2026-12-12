# Terekhanova / HTAN GBM snATAC-seq (GSE240822, n = 18 donors): malignant-nucleus
# promoter accessibility enrichment over 100 matched background windows for SRD5A1,
# SRD5A2, SRD5A3, and ACTB (Extended Data Fig. 6c).
suppressPackageStartupMessages({ library(here); library(data.table) })

INT <- here::here("data", "interim", "terekhanova2023")
REF <- here::here("data", "reference", "terekhanova2023")
OUT <- Sys.getenv("OUT_DIR", here::here("03_tissue_plausibility", "data_aggregates", "terekhanova2023"))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

TARGETS <- c("SRD5A1", "SRD5A2", "SRD5A3", "ACTB")
N_BG    <- 100L

regions <- fread(file.path(REF, "regions_annotated.csv"))
coords  <- fread(file.path(REF, "gene_coords.csv"))

# Export promoter window coordinates for the 4 panel loci (also read by TCGA bulk ATAC).
prom_reg <- merge(coords[, .(symbol, chrom, tss, strand)],
                  regions[class == "target" & window == "promoter" & symbol %in% TARGETS,
                          .(symbol, chrom, start, end)],
                  by = c("symbol", "chrom"), sort = FALSE)
fwrite(prom_reg[, .(symbol, chrom, tss, strand, start, end)],
       file.path(OUT, "promoter_regions.csv"))

cases <- sub("_ct\\.tsv$", "", basename(Sys.glob(file.path(INT, "*_ct.tsv"))))
stopifnot(length(cases) > 0)

# Load malignant nuclei and promoter-window fragment counts.
tot <- rbindlist(lapply(cases, function(cs) {
  d <- fread(file.path(INT, paste0(cs, "_tot.tsv")), sep = "\t",
             col.names = c("barcode", "cell_type", "n_frag", "n_chr7", "n_chr10"))
  d[cell_type == "Tumor", .(case_id = cs, barcode)]
}))

ctc <- rbindlist(lapply(cases, function(cs) {
  d <- fread(file.path(INT, paste0(cs, "_ct.tsv")), sep = "\t",
             col.names = c("cell_type", "rid", "n"))
  d[cell_type == "Tumor", .(case_id = cs, rid, n)]
}))

ctc <- merge(ctc, regions[window == "promoter", .(rid, symbol, window, class, rep)], by = "rid")
ctc <- ctc[, .(n = sum(n)), by = .(case_id, rid, symbol, window, class, rep)]

# Depth floor is total malignant background fragments across all promoter nulls.
depth <- ctc[class == "background", .(bg_depth = sum(n)), by = .(case_id)]
nuc   <- tot[, .(n_nuclei = .N), by = .(case_id)]

ctc_t <- ctc[symbol %in% TARGETS]
key2  <- c("case_id", "symbol", "window")
tg2   <- ctc_t[class == "target", .(obs = sum(n)), by = key2]
bg2   <- ctc_t[class == "background", {
  v <- c(n, rep(0L, N_BG - .N))
  .(bg_median = as.numeric(median(v)))
}, by = key2]

prim <- merge(tg2, bg2, by = key2, all = TRUE)
prim[is.na(obs), obs := 0]
prim[, enrichment := (obs + 1) / (bg_median + 1)]

prim <- merge(prim, depth, by = "case_id", all.x = TRUE)
prim <- merge(prim, nuc,   by = "case_id", all.x = TRUE)
prim <- prim[!is.na(n_nuclei) & n_nuclei >= 100 & !is.na(bg_depth) & bg_depth >= 200]
setorder(prim, symbol, case_id)

fwrite(prim[, .(case_id, symbol, enrichment)], file.path(OUT, "per_donor_promoter.csv"))
cat(sprintf("[done] 01_locus_accessibility.R (%d rows -> %s)\n", nrow(prim), OUT))
