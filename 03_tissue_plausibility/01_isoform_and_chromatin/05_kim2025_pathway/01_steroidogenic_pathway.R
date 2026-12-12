# Kim et al. 2025 snRNA-seq (GSE217892): donor-resolved nuclear detection of
# de novo versus terminal steroidogenic enzymes in paired SVZ and tumor (P1-P5).
# Output: 03_tissue_plausibility/data_aggregates/kim2025/steroidogenic_pathway.csv
suppressPackageStartupMessages({
  library(here); library(data.table); library(Matrix)
})

RAW <- here::here("data", "reference", "kim2025", "human")
OUT <- here::here("03_tissue_plausibility", "data_aggregates", "kim2025")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

PATHWAY <- c(
  STAR    = "import",
  CYP11A1 = "side-chain cleavage",
  CYP17A1 = "17,20-lyase",
  HSD3B1  = "3b-HSD",
  HSD3B2  = "3b-HSD",
  HSD17B3 = "17b-HSD",
  AKR1C3  = "17b-HSD",
  SRD5A1  = "5a-reductase",
  SRD5A2  = "5a-reductase",
  AR      = "receptor",
  CYP19A1 = "aromatase (contrast)"
)

# Enumerate paired non-infiltrated P1-P5 SVZ/Tumor libraries directly from RAW.
libs <- unique(sub("_(barcodes|features|matrix)\\..*$", "", list.files(RAW)))
meta <- data.table(lib = libs)
meta[, tag    := sub("^GSM[0-9]+_", "", lib)]
meta[, tissue := fifelse(grepl("_SVZ$", tag), "SVZ", "Tumor")]
meta[, donor  := sub("_(SVZ|Tumor)$", "", tag)]
meta <- meta[donor != "Infiltrated"]
setorder(meta, donor, tissue)

res <- list()
for (i in seq_len(nrow(meta))) {
  l <- meta$lib[i]
  m <- readMM(gzfile(file.path(RAW, paste0(l, "_matrix.mtx.gz"))))
  f <- fread(file.path(RAW, paste0(l, "_features.tsv.gz")), header = FALSE)
  rownames(m) <- make.unique(f$V2)
  m <- as(m, "CsparseMatrix")
  for (g in names(PATHWAY)) {
    v <- if (g %in% rownames(m)) m[g, ] else NULL
    res[[paste(l, g)]] <- data.table(
      meta[i, .(donor, tissue)], gene = g, step = PATHWAY[[g]],
      n_nuclei   = ncol(m),
      n_detected = if (is.null(v)) NA_integer_ else sum(v > 0),
      pct        = if (is.null(v)) NA_real_    else round(100 * mean(v > 0), 3)
    )
  }
}

res <- rbindlist(res)
fwrite(res, file.path(OUT, "steroidogenic_pathway.csv"))
cat(sprintf("[done] 01_steroidogenic_pathway.R (%d rows)\n", nrow(res)))
