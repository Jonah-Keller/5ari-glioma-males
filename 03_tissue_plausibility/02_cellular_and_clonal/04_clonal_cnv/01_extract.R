# Per-donor raw-count matrices (malignant candidates and internal reference)
# and autosomal-arm gene order for clonal SRD5A1 CNV analysis (Wu 2025 Multiome
# and Oh 2026 primary GBM; Supplementary Table 13, Supplementary Fig. 3).
source(here::here("03_tissue_plausibility", "02_cellular_and_clonal", "04_clonal_cnv", "helpers_clonal.R"))
suppressPackageStartupMessages({library(SeuratObject); library(rhdf5)})

# Gene order by autosomal arm.
pm <- fread(here::here("data", "reference", "xena_pancan",
                       "gencode.v23.annotation.gene.probemap"))
pm <- pm[!duplicated(gene)]
cyto <- fread(cmd = paste("gzip -dc", shQuote(here::here("data", "reference",
              "ucsc_hg38", "cytoBand.txt.gz"))), header = FALSE,
              col.names = c("chrom", "start", "end", "band", "stain"))
acen <- cyto[stain == "acen", .(cen_start = min(start), cen_end = max(end)), by = chrom]
go <- merge(pm[, .(gene, chrom, chromStart, chromEnd)], acen, by = "chrom")
go <- go[chrom %in% paste0("chr", 1:22)]
go[, arm := fifelse(chromEnd <= cen_start, paste0(chrom, "p"),
            fifelse(chromStart >= cen_end,  paste0(chrom, "q"), NA_character_))]
go <- go[!is.na(arm)]
go[, chrn := as.integer(sub("chr", "", chrom))]
go <- go[order(chrn, chromStart)]

subsample_indices <- function(idx, n) { if (length(idx) <= n) return(idx); set.seed(SEED); sort(sample(idx, n)) }
save_donor <- function(set, donor, m, cells) {
  saveRDS(m, donor_file(set, donor, "counts.rds"), compress = FALSE)
  fwrite(cells, donor_file(set, donor, "cells.tsv.gz"), sep = "\t")
}
cohort <- list()

# Wu 2025 Multiome.
o <- readRDS(here::here("data", "reference", "wu2025", "GSE274986_gbm_regional_RNA.rds"))
M <- LayerData(o, assay = "RNA", layer = "counts")
chk <- M[, seq_len(min(5000, ncol(M)))]@x
if (!length(chk) || any(chk != round(chk)))
  stop("Wu 2025 Multiome counts layer is not integer counts.", call. = FALSE)
md <- as.data.table(o@meta.data, keep.rownames = "cell")
rm(o); gc()

WU_REF_TYPES <- c("Oligodendrocyte", "Myeloid", "T_cell", "Endothelial")
set <- "wu_multiome"
for (d in sort(unique(md[Platform == "Multiome", Patient]))) {
  sub  <- md[Platform == "Multiome" & Patient == d]
  cand <- which(sub$CellClass_L1 == "Malignant")
  ref  <- which(sub$CellClass_L1 %in% WU_REF_TYPES)
  cand <- subsample_indices(cand, CAP_MALIGNANT); ref <- subsample_indices(ref, CAP_REFERENCE)
  cells <- sub[c(cand, ref), .(cell,
                               role = ifelse(CellClass_L1 == "Malignant", "candidate", "reference"))]
  m <- M[, cells$cell, drop = FALSE]
  save_donor(set, d, m, cells)
  cohort[[length(cohort) + 1]] <- data.table(set = set, donor = d)
}
rm(M); gc()

# Oh 2026 primary GBM.
OH  <- here::here("data", "reference", "oh2026_snrna")
ann <- fread(file.path(OH, "annotations", "S7_gbm_patient_nuclei.tsv"))
setnames(ann, "Cluster name", "cluster")
ann <- ann[sample_type == "GBMP"]
OH_MALIGNANT_CLUSTERS <- c("NSC-like", "AC-like", "OPC-like", "MES-like", "Cycle cell")
OH_REF_CLUSTERS       <- c("Oligodendrocyte", "Microglia", "TAM", "T cell")
read_cellranger_h5 <- function(p) {
  g <- rhdf5::h5read(p, "/matrix"); rhdf5::h5closeAll()
  m <- sparseMatrix(i = as.integer(g$indices) + 1L, p = as.integer(g$indptr),
                    x = as.numeric(g$data), dims = as.integer(g$shape), index1 = TRUE)
  rownames(m) <- make.unique(as.character(g$features$name))
  colnames(m) <- as.character(g$barcodes); m
}
h5s <- list.files(file.path(OH, "h5"), "\\.h5$", full.names = TRUE)
for (d in sort(unique(ann$patient_barcode))) {
  a <- ann[patient_barcode == d & cluster %in% c(OH_MALIGNANT_CLUSTERS, OH_REF_CLUSTERS)]
  libs <- unique(a$sample_barcode)
  ms <- list()
  for (lib in libs) {
    f <- grep(paste0("_", lib, "-filtered"), h5s, value = TRUE, fixed = TRUE)
    if (length(f) != 1L) next
    m <- read_cellranger_h5(f); colnames(m) <- paste0(lib, "_", colnames(m))
    ms[[lib]] <- m[, intersect(colnames(m), a$cell), drop = FALSE]
  }
  if (!length(ms)) next
  g <- Reduce(intersect, lapply(ms, rownames))
  m <- do.call(cbind, lapply(ms, function(x) x[g, , drop = FALSE]))
  a <- a[cell %in% colnames(m)]
  cand <- which(a$cluster %in% OH_MALIGNANT_CLUSTERS); ref <- which(a$cluster %in% OH_REF_CLUSTERS)
  cand <- subsample_indices(cand, CAP_MALIGNANT); ref <- subsample_indices(ref, CAP_REFERENCE)
  cells <- a[c(cand, ref), .(cell,
                             role = ifelse(cluster %in% OH_MALIGNANT_CLUSTERS, "candidate", "reference"))]
  m <- m[, cells$cell, drop = FALSE]
  save_donor("oh_gbmp", d, m, cells)
  cohort[[length(cohort) + 1]] <- data.table(set = "oh_gbmp", donor = d)
}

COH <- rbindlist(cohort)
fwrite(COH, file.path(OUT, "cohort.csv"))
fwrite(go[, .(gene, arm, chromStart, chromEnd)],
       file.path(INT, "gene_order_arms.txt"), sep = "\t", col.names = FALSE)
cat(sprintf("[done] 01_extract.R (%d donors -> %s)\n", nrow(COH), OUT))
