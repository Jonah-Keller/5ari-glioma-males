# Jackson et al. (Science 2025, GSE278456): donor-paired myeloid versus
# malignant SRD5A1 pseudobulk cp10k contrast in IDH-wild-type glioblastoma,
# checked against PTPRC lineage identity control (Supplementary Table 11B).
suppressPackageStartupMessages({
  library(here); library(data.table); library(Matrix)
})

INT <- Sys.getenv("JACKSON_INT", here::here("data", "interim", "jackson2025"))
OUT <- Sys.getenv("OUT_DIR", here::here("03_tissue_plausibility", "data_aggregates", "jackson2025"))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

MIN_CELLS    <- 20L
TARGET       <- "SRD5A1"
MYELOID_MARK <- "PTPRC"
PANEL_GENES  <- c(MYELOID_MARK, TARGET)

load_compartment_panel <- function(w) {
  p <- readRDS(file.path(INT, sprintf("%s_panel.rds", w)))
  m <- p$meta
  stopifnot("active_ident" %in% names(m), "nCount_RNA" %in% names(m))
  list(mat = p$panel, meta = m)
}
mye <- load_compartment_panel("myeloid")
tum <- load_compartment_panel("tumor")

pseudobulk <- function(side, groupcol) {
  m <- side$meta; M <- side$mat
  stopifnot(identical(ncol(M), nrow(m)))
  g <- m[[groupcol]]
  keep <- g %in% c("myeloid", "malignant") & !is.na(m$Patient)
  key  <- paste(m$Patient[keep], g[keep], sep = "||")
  libs  <- tapply(m$nCount_RNA[keep], key, sum)
  ncell <- tapply(rep(1L, sum(keep)), key, sum)
  genes <- intersect(PANEL_GENES, rownames(M))
  rbindlist(lapply(genes, function(gn) {
    v <- as.numeric(M[gn, keep])
    s <- tapply(v, key, sum)
    d <- tapply(v > 0, key, mean)
    data.table(grp_key = names(s), gene = gn,
               cp10k = 1e4 * as.numeric(s) / as.numeric(libs[names(s)]),
               pct_detected = 100 * as.numeric(d),
               n_cells = as.integer(ncell[names(s)]))
  }))[, c("Patient", "group") := tstrsplit(grp_key, "\\|\\|")][, grp_key := NULL][]
}

mye$meta[, compartment := "myeloid"]
tum$meta[, compartment := fifelse(grepl("^T[0-9]+$|^Cycling", active_ident), "malignant", "stroma")]

pb <- rbind(pseudobulk(mye, "compartment"), pseudobulk(tum, "compartment"))
clin <- unique(rbind(mye$meta[, .(Patient, IDH.status, Pathology)],
                     tum$meta[, .(Patient, IDH.status, Pathology)]))
if (anyDuplicated(clin$Patient))
  stop("Conflicting donor-level clinical metadata; resolve sample history before pooling")
pb <- merge(pb, clin, by = "Patient", all.x = TRUE)
pb <- pb[n_cells >= MIN_CELLS & Pathology == "GBM" & IDH.status == "wild type"]

paired_compartment_test <- function(dt, gn, a, b) {
  w <- dcast(dt[gene == gn & group %in% c(a, b)], Patient ~ group, value.var = "cp10k")
  w <- w[complete.cases(w)]
  if (nrow(w) < 5) return(NULL)
  tt <- suppressWarnings(wilcox.test(w[[a]], w[[b]], paired = TRUE))
  data.table(gene = gn, contrast = paste(a, "vs", b), n_patients = nrow(w),
             median_a = round(median(w[[a]]), 4), median_b = round(median(w[[b]]), 4),
             ratio = round(median(w[[a]]) / max(median(w[[b]]), 1e-9), 2),
             p = signif(tt$p.value, 3))
}

CT <- rbindlist(lapply(PANEL_GENES, function(g) paired_compartment_test(pb, g, "myeloid", "malignant")), fill = TRUE)

ptprc <- CT[gene == MYELOID_MARK]
if (!(nrow(ptprc) && ptprc$ratio > 3 && ptprc$p < 0.05))
  stop("POSITIVE CONTROL FAILED: PTPRC does not separate myeloid from malignant.", call. = FALSE)

fwrite(CT[gene == TARGET], file.path(OUT, "myeloid_vs_malignant.csv"))
cat(sprintf("[done] 01_jackson_myeloid_vs_malignant.R -> %s/myeloid_vs_malignant.csv\n", OUT))
