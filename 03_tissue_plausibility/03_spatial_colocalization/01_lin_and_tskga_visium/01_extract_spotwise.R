# Extract per-spot androgen-axis (SRD5A1, AR, diffusion composite) and curated
# transcriptional module scores (ST15) on one Lin et al. Visium section.
# Output: 03_tissue_plausibility/outputs/lin_visium/<sample>_spotwise.csv
suppressPackageStartupMessages({
  library(here); library(Matrix); library(cytosignal)
})
source(here::here("03_tissue_plausibility", "helpers", "module_scoring.R"))

args <- commandArgs(trailingOnly = TRUE)
SAMPLE_ID <- if (length(args) >= 1) args[1] else Sys.getenv("SAMPLE_ID", "GBM_2")

CACHE_RDS <- file.path(Sys.getenv("CYTOSIGNAL_CACHE_DIR", here::here("data", "interim", "cytosignal")),
                       SAMPLE_ID, "cs_obj_postinfer.rds")
OUT_DIR   <- Sys.getenv("OUT_DIR", here::here("03_tissue_plausibility", "outputs", "lin_visium"))
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
OUT_CSV   <- file.path(OUT_DIR, paste0(SAMPLE_ID, "_spotwise.csv"))

if (!file.exists(CACHE_RDS)) stop("cached cs object not found: ", CACHE_RDS)
cs <- readRDS(CACHE_RDS)

# Post-QC spot universe in the CytoSignal object.
cells <- colnames(cs@raw.counts)
locs  <- as.data.frame(cs@cells.loc[cells, , drop = FALSE])
colnames(locs) <- c("x", "y")
clust <- as.character(cs@clusters[cells])

# Androgen axis: diffusion-smoothed SRD5A1 and raw AR.
data(g_to_u, package = "cytosignal", envir = environment())
symbol_to_uniprot <- function(sym) {
  hit <- names(g_to_u)[g_to_u == sym]
  if (length(hit) == 0) NA_character_ else hit[1]
}
u_srd5a1 <- symbol_to_uniprot("SRD5A1")
imp_diff <- tryCatch(cs@imputation[["diffusion"]]@imp.data, error = function(e) NULL)
l_smoothed <- NULL
if (!is.null(imp_diff) && !is.na(u_srd5a1) && (u_srd5a1 %in% rownames(imp_diff))) {
  l_smoothed <- setNames(as.numeric(imp_diff[u_srd5a1, ]), colnames(imp_diff))[cells]
}
raw_gene <- function(sym) {
  if (sym %in% rownames(cs@raw.counts)) as.numeric(cs@raw.counts[sym, cells])
  else rep(NA_real_, length(cells))
}
srd5a1_raw <- raw_gene("SRD5A1")
ar_raw     <- raw_gene("AR")
if (is.null(l_smoothed)) l_smoothed <- srd5a1_raw
srd5a1_ar_score <- sqrt(pmax(l_smoothed, 0) * pmax(ar_raw, 0))
if (!all(c("SRD5A1", "AR") %in% rownames(cs@raw.counts))) {
  srd5a1_ar_score[] <- NA_real_
}

# Pathway module scores (ST15 Seurat AddModuleScore).
cnt    <- cs@raw.counts[, cells, drop = FALSE]
scores <- score_spots(cnt)
rownames(scores) <- scores$barcode
scores <- scores[cells, , drop = FALSE]

out <- data.frame(
  sample           = SAMPLE_ID,
  barcode          = cells,
  x                = locs$x,
  y                = locs$y,
  cluster          = clust,
  SRD5A1           = srd5a1_raw,
  AR               = ar_raw,
  SRD5A1_available = "SRD5A1" %in% rownames(cs@raw.counts),
  AR_available     = "AR" %in% rownames(cs@raw.counts),
  composite_status = if (all(is.na(srd5a1_raw)) || all(is.na(ar_raw)))
    "target_unavailable_after_processing" else "targets_available",
  srd5a1_ar_score  = srd5a1_ar_score,
  stringsAsFactors = FALSE
)
score_cols <- setdiff(colnames(scores), "barcode")
for (nm in score_cols) out[[nm]] <- scores[[nm]]

write.csv(out, OUT_CSV, row.names = FALSE)
cat(sprintf("[done] 01_extract_spotwise.R (%s: %d spots -> %s)\n", SAMPLE_ID, nrow(out), OUT_CSV))
