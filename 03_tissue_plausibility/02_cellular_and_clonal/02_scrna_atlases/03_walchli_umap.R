# Export Seurat log-normalized SRD5A1 expression per barcode for
# Walchli unsorted GBM cells (joined onto published UMAP coordinates in Fig. 2c).
# Output: 03_tissue_plausibility/outputs/walchli_unsorted/walchli_gbm_umap.csv
suppressPackageStartupMessages({
  library(here); library(Seurat); library(Matrix); library(readr)
})

IN_RDS  <- Sys.getenv("WALCHLI_RDS", here::here("data", "scrna_seq", "walchli_unsorted", "adult_malignant_unsorted.rds"))
OUT_DIR <- Sys.getenv("OUT_DIR", here::here("03_tissue_plausibility", "outputs", "walchli_unsorted"))
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
OUT_CSV <- file.path(OUT_DIR, "walchli_gbm_umap.csv")

obj  <- readRDS(IN_RDS)
mat  <- obj$counts
meta <- obj$meta

path_col <- intersect(c("PATH", "PATH2", "PATH3", "condition"), colnames(meta))[1]
if (is.na(path_col)) stop("No condition column found in meta.")

keep <- which(meta[[path_col]] == "GBM")
mat  <- mat[, keep, drop = FALSE]
meta <- meta[keep, , drop = FALSE]

so <- CreateSeuratObject(counts = mat, meta.data = meta,
                         min.cells = 3, min.features = 200)
so <- NormalizeData(so, verbose = FALSE)

ndata  <- GetAssayData(so, layer = "data")
srd5a1 <- if ("SRD5A1" %in% rownames(ndata)) as.numeric(ndata["SRD5A1", ]) else NA_real_

out <- tibble::tibble(
  barcode = colnames(so),
  SRD5A1  = srd5a1
)
write_csv(out, OUT_CSV)
cat(sprintf("[done] 03_walchli_umap.R (%d cells x %d cols -> %s)\n", nrow(out), ncol(out), OUT_CSV))
